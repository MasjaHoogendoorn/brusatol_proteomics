"""Core of the brusatol proteomics workflow: loading, alignment, statistics.

One module for everything that reads the ProteoFlux outputs and computes a
scientific quantity. Figures live in `pfxfig.py`; the four workflow scripts
contain orchestration and reporting only.

Nothing here recomputes a ProteoFlux statistic or writes to an input file.

Field semantics follow the ProteoFlux docs (docs/RESULTS.md, v1.10.4):

  X                      normalized log2, imputed where configured
  layers['normalized']   after normalization, BEFORE imputation
  layers['lognorm']      log2 of `raw`, before normalization
  layers['raw']          filtered, censored, directLFQ rolled-up, linear.
                         NOT instrument-level measurements.
  layers['qvalue']       identification confidence, NOT differential significance
  layers['centered']     the separate QC matrix the stored PCA was built on
  varm[...]              features x contrasts, ordered by uns['contrast_names']

The imputation mask is derived the way the docs prescribe: there is no exported
mask layer, so a cell is an analysis fill where `normalized` is NaN and `X` is
finite.
"""
from __future__ import annotations

import datetime as _dt
import platform
import warnings
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

TIER_ORDER = ["not_significant", "full", "weak", "imputation_only"]


# --------------------------------------------------------------------------- #
# configuration
# --------------------------------------------------------------------------- #
def load_config(path: str | Path = None) -> dict:
    """Read config.yaml and resolve every path relative to the analysis dir."""
    here = Path(__file__).resolve().parent
    cfg_path = Path(path).resolve() if path else here / "config.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())

    def _res(p: str) -> Path:
        q = Path(p)
        return q if q.is_absolute() else (cfg_path.parent / q).resolve()

    cfg["inputs"] = {k: _res(v) for k, v in cfg["inputs"].items()}
    cfg["output_dir"] = _res(cfg["output_dir"])
    cfg["_config_path"] = cfg_path
    return cfg


def ensure_outdir(cfg: dict, sub: str = "") -> Path:
    d = cfg["output_dir"] / sub if sub else cfg["output_dir"]
    d.mkdir(parents=True, exist_ok=True)
    return d


# --------------------------------------------------------------------------- #
# loading
# --------------------------------------------------------------------------- #
def load_h5ad(cfg: dict) -> ad.AnnData:
    return ad.read_h5ad(cfg["inputs"]["h5ad"])


def load_summary_sheet(cfg: dict, adata: ad.AnnData | None = None) -> pd.DataFrame:
    """Read the workbook 'Summary' sheet.

    The sheet's row order does NOT match ``adata.var_names``, so when `adata` is
    given the frame is reindexed onto the h5ad feature order. Aligning these two
    by position silently mismatches every protein.
    """
    df = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name="Summary")
    df["UNIPROT_AC"] = df["UNIPROT_AC"].astype(str)
    if adata is not None:
        ids = pd.Index(adata.var_names.astype(str))
        missing = ids.difference(pd.Index(df["UNIPROT_AC"]))
        if len(missing):
            raise ValueError(f"{len(missing)} h5ad features absent from the Summary sheet")
        df = df.set_index("UNIPROT_AC").loc[ids].reset_index()
    return df


def contrast_index(adata: ad.AnnData) -> dict[str, int]:
    """Map contrast name -> column index in every ``varm`` array."""
    return {str(c): i for i, c in enumerate(adata.uns["contrast_names"])}


# --------------------------------------------------------------------------- #
# evidence derivation
# --------------------------------------------------------------------------- #
def matrices(adata: ad.AnnData) -> dict[str, np.ndarray]:
    out = {"X": np.asarray(adata.X, dtype=float)}
    for k in ("raw", "normalized", "lognorm", "qvalue", "spectral_counts", "centered"):
        if k in adata.layers:
            out[k] = np.asarray(adata.layers[k], dtype=float)
    return out


def imputation_mask(adata: ad.AnnData) -> np.ndarray:
    """Cells filled for the analysis matrix: `normalized` NaN and `X` finite."""
    m = matrices(adata)
    if "normalized" not in m:
        raise ValueError("layers['normalized'] missing; cannot derive the imputation mask")
    return np.isnan(m["normalized"]) & np.isfinite(m["X"])


def observed_counts(adata: ad.AnnData, conditions: list[str]) -> pd.DataFrame:
    """Per-condition count of non-missing RAW intensities, features x conditions."""
    raw = matrices(adata)["raw"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    return pd.DataFrame(
        {c: (~np.isnan(raw[cond == c])).sum(axis=0) for c in conditions},
        index=adata.var_names.astype(str),
    )


def replicates_per_condition(adata: ad.AnnData, conditions: list[str]) -> dict[str, int]:
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    return {c: int((cond == c).sum()) for c in conditions}


def evidence_tiers(adata: ad.AnnData, cfg: dict) -> pd.DataFrame:
    """Per-feature, per-contrast evidence tier and the counts behind it.

    `min_observed` is the SMALLER of the two per-condition observed counts, i.e.
    the weaker side of the comparison. Tiers:

      imputation_only  one side has 0 observed raw values -> fully imputed there
      weak             the weaker side has 1..`weak_max` observed values
      full             both sides exceed `weak_max`

    Significance is taken from the ProteoFlux q-values as exported; the tier is
    an independent evidence label and does not alter any statistic.
    """
    conds = cfg["conditions"]
    obs = observed_counts(adata, conds)
    ci = contrast_index(adata)
    q = np.asarray(adata.varm["q_ebayes"], dtype=float)
    lfc = np.asarray(adata.varm["log2fc"], dtype=float)
    thr = float(cfg["qvalue_threshold"])
    imp_max = int(cfg["evidence"]["imputation_only_max"])
    weak_max = int(cfg["evidence"]["weak_max"])

    rows = []
    for name in cfg["contrasts"]:
        a, b = name.split("_vs_")
        j = ci[name]
        oa, ob = obs[a].to_numpy(), obs[b].to_numpy()
        lo = np.minimum(oa, ob)
        sig = q[:, j] < thr
        tier = np.where(lo <= imp_max, "imputation_only",
                        np.where(lo <= weak_max, "weak", "full"))
        tier = np.where(sig, tier, "not_significant")
        rows.append(pd.DataFrame({
            "feature": adata.var_names.astype(str),
            "contrast": name,
            f"observed_num": oa, f"observed_den": ob,
            "min_observed": lo, "max_observed": np.maximum(oa, ob),
            "log2fc": lfc[:, j], "qvalue": q[:, j],
            "pvalue": np.asarray(adata.varm["p_ebayes"], dtype=float)[:, j],
            "q_unmoderated": np.asarray(adata.varm["q_raw"], dtype=float)[:, j],
            "se_ebayes": np.asarray(adata.varm["se_ebayes"], dtype=float)[:, j],
            "nrsc": np.asarray(adata.varm["nrsc"], dtype=float)[:, j],
            "nrsc_misalignment": np.asarray(adata.varm["nrsc_misalignment"], dtype=float)[:, j],
            "significant": sig, "evidence_tier": tier,
        }))
    out = pd.concat(rows, ignore_index=True)
    out["evidence_tier"] = pd.Categorical(out["evidence_tier"], TIER_ORDER, ordered=True)
    return out


# --------------------------------------------------------------------------- #
# provenance
# --------------------------------------------------------------------------- #
def _ver(pkg: str) -> str:
    from importlib.metadata import version, PackageNotFoundError
    try:
        return version(pkg)
    except PackageNotFoundError:
        return "?"


def provenance(cfg: dict, adata: ad.AnnData | None = None) -> dict:
    """Software versions and the settings ProteoFlux recorded in the h5ad."""
    import matplotlib, scipy, sklearn
    import openpyxl
    info = {
        "generated_at_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "config": str(cfg["_config_path"]),
        "host": platform.node(),
        "python": sys.version.split()[0],
        "packages": {
            "anndata": _ver("anndata"), "numpy": np.__version__, "pandas": pd.__version__,
            "scipy": scipy.__version__, "scikit-learn": sklearn.__version__,
            "matplotlib": matplotlib.__version__, "openpyxl": openpyxl.__version__,
            "pyyaml": yaml.__version__,
        },
        "inputs": {k: {"path": str(v), "bytes": v.stat().st_size} for k, v in cfg["inputs"].items()},
        "settings": {"qvalue_threshold": cfg["qvalue_threshold"], "evidence": cfg["evidence"]},
    }
    if adata is not None:
        pf = dict(adata.uns.get("proteoflux", {}))
        info["proteoflux"] = {
            "pf_version": str(pf.get("pf_version", "?")),
            "created_at": str(pf.get("created_at", "?")),
            "preprocessing": _plain(adata.uns.get("preprocessing", {}), drop_bulk=True),
            "analysis": _plain(adata.uns.get("analysis", {})),
            "pilot_study_mode": bool(adata.uns.get("pilot_study_mode", False)),
            "missingness_source": str(adata.uns.get("missingness_source", "?")),
            "n_fully_imputed_cells": int(adata.uns.get("n_fully_imputed_cells", -1)),
        }
    return info


def _plain(obj, drop_bulk: bool = False):
    """Make uns payloads JSON/YAML-serialisable, dropping bulk value arrays."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if drop_bulk and k in ("raw_values", "distributions", "values_count"):
                continue
            out[k] = _plain(v, drop_bulk)
        return out
    if isinstance(obj, np.ndarray):
        return obj.tolist() if obj.size <= 32 else f"<ndarray {obj.shape} {obj.dtype}>"
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


# --------------------------------------------------------------------------- #
# PCA / missingness diagnostics (phase 2)
#
# These answer a single question: how much of the apparent separation between
# conditions is a property of measured abundance, and how much is a property of
# which cells are missing. Nothing here recomputes a ProteoFlux statistic.
# --------------------------------------------------------------------------- #
def complete_case_mask(adata: ad.AnnData, samples: np.ndarray | None = None) -> np.ndarray:
    """Features with an observed (pre-imputation) value in every included sample."""
    norm = matrices(adata)["normalized"]
    if samples is not None:
        norm = norm[samples]
    return ~np.isnan(norm).any(axis=0)


def coverage_mask(adata: ad.AnnData, conditions: list[str], min_obs: int) -> np.ndarray:
    """Features observed at least `min_obs` times in *every* condition."""
    obs = observed_counts(adata, conditions)
    return (obs[conditions] >= min_obs).all(axis=1).to_numpy()


def permanova(dist: np.ndarray, groups: np.ndarray, n_perm: int = 9999,
              seed: int = 0) -> tuple[float, float]:
    """One-way PERMANOVA pseudo-F on a square distance matrix, with its
    permutation p-value. Used instead of a parametric test because n = 15."""
    n = len(groups)
    d2 = np.asarray(dist, dtype=float) ** 2

    def _ss(g):
        total = d2.sum() / (2 * n)
        within = 0.0
        for u in np.unique(g):
            idx = np.flatnonzero(g == u)
            within += d2[np.ix_(idx, idx)].sum() / (2 * len(idx))
        return total - within, within

    k = len(np.unique(groups))
    sb, sw = _ss(groups)
    f_obs = (sb / (k - 1)) / (sw / (n - k))
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        b, w = _ss(rng.permutation(groups))
        if (b / (k - 1)) / (w / (n - k)) >= f_obs:
            hits += 1
    return float(f_obs), (hits + 1) / (n_perm + 1)


def pca_summary(mat: np.ndarray, groups: np.ndarray, missingness: np.ndarray,
                label: str, n_perm: int = 9999, seed: int = 0) -> tuple[dict, np.ndarray]:
    """PCA of a complete samples x features matrix, plus how much its leading
    axis tracks per-sample missingness and how well conditions separate.

    `silhouette` and the PERMANOVA are computed on the first two PCs, which is
    what a reader looking at the published PCA plot actually sees.
    """
    from scipy.spatial.distance import pdist, squareform
    from scipy.stats import pearsonr
    from sklearn.decomposition import PCA
    from sklearn.metrics import silhouette_score

    if np.isnan(mat).any():
        raise ValueError(f"{label}: matrix still contains NaN; PCA needs a complete matrix")
    n_comp = min(mat.shape[0] - 1, 10)
    pca = PCA(n_components=n_comp, svd_solver="full").fit(mat)
    scores = pca.transform(mat)
    r1, p1 = pearsonr(scores[:, 0], missingness)
    r2, _ = pearsonr(scores[:, 1], missingness)
    f_stat, p_perm = permanova(squareform(pdist(scores[:, :2])), groups,
                               n_perm=n_perm, seed=seed)
    return {
        "analysis": label,
        "n_proteins": int(mat.shape[1]),
        "n_samples": int(mat.shape[0]),
        "pc1_var_pct": 100 * pca.explained_variance_ratio_[0],
        "pc2_var_pct": 100 * pca.explained_variance_ratio_[1],
        "pc3_var_pct": 100 * pca.explained_variance_ratio_[2],
        "r_pc1_missingness": r1,
        "p_pc1_missingness": p1,
        "r_pc2_missingness": r2,
        "silhouette_condition": silhouette_score(scores[:, :2], groups),
        "permanova_F": f_stat,
        "permanova_p": p_perm,
    }, scores


def renormalise_on_common_set(adata: ad.AnnData, common: np.ndarray) -> np.ndarray:
    """Median-equalise every sample over the SAME set of features.

    ProteoFlux equalises each sample's median over that sample's own observed
    features. When samples differ in which features they detect, the reference
    set differs between samples and the equalisation itself becomes a function
    of missingness. Re-normalising over one shared feature set removes that
    particular bias; it assumes the shared set is not itself systematically
    shifted by the treatment, which is an assumption, not a result.
    """
    log2_raw = np.log2(matrices(adata)["raw"])
    offset = np.nanmedian(log2_raw[:, common], axis=1, keepdims=True)
    return log2_raw - offset + np.nanmedian(log2_raw[:, common])


def detection_by_abundance(adata: ad.AnnData, conditions: list[str],
                           reference: str = "WT", n_bins: int = 10) -> pd.DataFrame:
    """Detection rate per condition against a reference-condition abundance bin.

    Abundance is estimated from the reference condition only, so the bin a
    protein falls into is not itself a function of detection in the condition
    being scored.
    """
    norm = matrices(adata)["normalized"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        # a feature unobserved in the whole reference condition has no mean, by design
        warnings.simplefilter("ignore", RuntimeWarning)
        ref = np.nanmean(norm[cond == reference], axis=0)
    ok = np.isfinite(ref)
    edges = np.nanquantile(ref[ok], np.linspace(0, 1, n_bins + 1))
    rows = []
    for i in range(n_bins):
        hi = ref <= edges[i + 1] if i == n_bins - 1 else ref < edges[i + 1]
        sel = ok & (ref >= edges[i]) & hi
        if not sel.any():
            continue
        row = {"bin": i + 1, "ref_low": edges[i], "ref_high": edges[i + 1],
               "ref_mid": 0.5 * (edges[i] + edges[i + 1]), "n_proteins": int(sel.sum())}
        for c in conditions:
            row[f"detected_pct_{c}"] = 100 * np.isfinite(norm[cond == c][:, sel]).mean()
        rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Export for PRONE (Bioconductor), which evaluates normalisation methods
#
# PRONE's load_data() expects proteins x samples, takes the sample columns by the
# names listed in md$Column, replaces 0 with NA, and applies log2() itself. The
# input must therefore be LINEAR, un-normalised and un-imputed, which is exactly
# what layers['raw'] is.
#
# Sample columns are renamed with an "S" prefix because R's read.csv() runs
# make.names() on the header by default, which turns "001_NS001_B26" into
# "X001_NS001_B26" while the same string inside md$Column is left alone. The
# resulting mismatch breaks data[, md$Column]. Prefixing keeps the identifier
# traceable (strip the S) and stable under make.names().
# --------------------------------------------------------------------------- #
def prone_sample_name(run: str) -> str:
    """ProteoFlux run id -> an identifier R will not rewrite."""
    return "S" + str(run)


def prone_tables(adata: ad.AnnData, cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (protein intensities, sample metadata) in PRONE's input format.

    Intensities are `layers['raw']` transposed to proteins x samples, linear,
    with genuine missing measurements left as NaN. Nothing is normalised,
    imputed, filtered or reordered.
    """
    raw = matrices(adata)["raw"]
    runs = [str(s) for s in adata.obs_names.astype(str)]
    cols = [prone_sample_name(r) for r in runs]
    if len(set(cols)) != len(cols):
        raise ValueError("sample names are not unique after prefixing")

    ids = adata.var_names.astype(str)
    if not pd.Index(ids).is_unique:
        raise ValueError("protein group ids are not unique")

    intensities = pd.DataFrame(raw.T, columns=cols)
    intensities.insert(0, "Protein.IDs", ids)
    intensities.insert(1, "Gene.Names", adata.var["GENE_NAMES"].astype(str).to_numpy())
    intensities.insert(2, "Protein.Description",
                       adata.var["PROTEIN_DESCRIPTIONS"].astype(str).to_numpy())

    metadata = pd.DataFrame({
        "Column": cols,
        "Condition": adata.obs["CONDITION"].astype(str).to_numpy(),
    })
    return intensities, metadata


# --------------------------------------------------------------------------- #
# Protein filtering: coverage and the PI's biological exclusion list
# --------------------------------------------------------------------------- #
def coverage_mask_per_condition(adata: ad.AnnData, cfg: dict) -> np.ndarray:
    """True where a protein is observed >= k times in EVERY condition.

    Uses observed raw intensities only. The same mask is applied to all three
    contrasts so the analysed population does not change between them.
    """
    k = int(cfg["filtering"]["min_observed_per_condition"])
    obs = observed_counts(adata, cfg["conditions"])
    return (obs[cfg["conditions"]] >= k).all(axis=1).to_numpy()


def _pi_rules(cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split the PI worksheet into explicit-name rules and keyword rules."""
    pi = pd.read_excel(cfg["inputs"]["pi_exclusions"], header=0).dropna(subset=["Name"])
    pi["Name"] = pi["Name"].astype(str)
    is_kw = pi["Name"].str.startswith("All proteins with the word")
    kw = pi[is_kw].copy()
    kw["pattern"] = kw["Name"].str.extract(r'word "([^"]+)"')[0]
    named = pi[~is_kw].copy()
    named["pattern"] = named["Name"]
    return named, kw


def biological_exclusions(adata: ad.AnnData, cfg: dict) -> pd.DataFrame:
    """Match the PI's exclusion list against protein descriptions.

    Returns one row per (protein, rule) match so every exclusion is auditable:
    which rule fired, the PI's stated reason, and the description text that
    matched. A protein may match several rules; the union is the exclusion set.
    """
    field = cfg["filtering"]["biological_match_field"]
    desc = adata.var[field].astype(str)
    low = desc.str.lower()
    ids = adata.var_names.astype(str)
    named, kw = _pi_rules(cfg)

    rows = []
    for kind, tab in (("explicit name", named), ("keyword", kw)):
        for _, r in tab.iterrows():
            # a couple of rows list synonyms separated by ';'
            parts = [p.strip().lower() for p in str(r["pattern"]).split(";") if p.strip()]
            hit = low.apply(lambda s: any(p in s for p in parts)).to_numpy()
            for i in np.flatnonzero(hit):
                matched = next((seg for seg in desc.iloc[i].split(";")
                                if any(p in seg.lower() for p in parts)), desc.iloc[i])
                rows.append({
                    "protein_id": ids[i], "rule_kind": kind,
                    "rule": str(r["Name"]), "reason": str(r["Reason"]),
                    "expected_count": int(r["Number of times appearing"]),
                    "matched_description": matched.strip()[:120],
                })
    out = pd.DataFrame(rows)
    if out.empty:
        raise ValueError("no biological exclusions matched; check the worksheet")
    return out


def biological_mask(adata: ad.AnnData, cfg: dict,
                    matches: pd.DataFrame | None = None) -> np.ndarray:
    """True for proteins to KEEP (i.e. not on the PI exclusion list)."""
    if matches is None:
        matches = biological_exclusions(adata, cfg)
    excluded = set(matches["protein_id"])
    return ~np.isin(adata.var_names.astype(str), list(excluded))


def filter_sets(adata: ad.AnnData, cfg: dict,
                matches: pd.DataFrame | None = None) -> dict[str, np.ndarray]:
    """The four strategies, as boolean keep-masks over all protein groups."""
    cov = coverage_mask_per_condition(adata, cfg)
    bio = biological_mask(adata, cfg, matches)
    return {
        "original": np.ones(adata.n_vars, dtype=bool),
        "coverage": cov,
        "biology": bio,
        "combined": cov & bio,
    }


def median_normalisation_offsets(adata: ad.AnnData,
                                 subset: np.ndarray | None = None) -> np.ndarray:
    """ProteoFlux's median equalisation, estimated on a protein subset.

    offset_i = -median over that sample's OBSERVED cells within `subset`,
    centred so the mean offset is zero. Centring only fixes the arbitrary
    reference level, which cancels in every contrast, and makes offsets from
    different subsets directly comparable.

    Verified against the shipped result: the per-cell difference
    `Processed_log2 - log2(raw)` is constant within each sample to 5e-07, and
    matches these offsets to 8e-08 once the common constant is removed.
    """
    ln = matrices(adata)["lognorm"]
    if subset is not None:
        ln = ln[:, subset]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(ln, axis=1)
    return float(np.mean(med)) - med


# --------------------------------------------------------------------------- #
# Contrast-specific filtering                                                  #
#                                                                              #
# The global filter asks for coverage in all three conditions at once, which   #
# drops a protein from B vs WT because it is missing in A. A contrast only     #
# involves two conditions, so only those two should decide eligibility.        #
# --------------------------------------------------------------------------- #
def contrast_conditions(contrast: str) -> tuple[str, str]:
    """'A_vs_WT' -> ('A', 'WT'). The first is the numerator of the fold change."""
    if "_vs_" not in contrast:
        raise ValueError(f"contrast {contrast!r} is not '<A>_vs_<B>'")
    a, b = contrast.split("_vs_", 1)
    return a, b


def contrast_coverage_mask(adata: ad.AnnData, cfg: dict, contrast: str,
                           obs: pd.DataFrame | None = None) -> np.ndarray:
    """Keep-mask for one contrast: >= k observed values in EACH of its two
    conditions, counted on raw (pre-imputation) intensities. The third
    condition is not consulted."""
    k = int(cfg["filtering"]["min_observed_per_condition"])
    a, b = contrast_conditions(contrast)
    if obs is None:
        obs = observed_counts(adata, cfg["conditions"])
    for c in (a, b):
        if c not in obs.columns:
            raise ValueError(f"condition {c!r} of contrast {contrast!r} is not in the data")
    return ((obs[a] >= k) & (obs[b] >= k)).to_numpy()


def contrast_filter_sets(adata: ad.AnnData, cfg: dict,
                         matches: pd.DataFrame | None = None,
                         ) -> dict[str, dict[str, np.ndarray]]:
    """{contrast: {strategy: keep-mask}} for the four strategies.

    'coverage' is contrast-specific; 'biology' is the same protein list for
    every contrast, so any difference between contrasts under 'biology' comes
    from the data and not from the rule.
    """
    obs = observed_counts(adata, cfg["conditions"])
    bio = biological_mask(adata, cfg, matches)
    out = {}
    for cn in cfg["contrasts"]:
        cov = contrast_coverage_mask(adata, cfg, cn, obs)
        out[cn] = {
            "original": np.ones(adata.n_vars, dtype=bool),
            "coverage": cov,
            "biology": bio,
            "combined": cov & bio,
        }
    return out


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg over the finite p-values given. The caller decides the
    testing universe by choosing what to pass in; NaNs stay NaN."""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    v = p[ok]
    n = v.size
    o = np.argsort(v)
    adj = np.empty(n)
    adj[o] = np.minimum.accumulate((v[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    q[ok] = np.clip(adj, 0, 1)
    return q


# --------------------------------------------------------------------------- #
# The 2 x 2 (stage 7): one definition of the four analyses.                    #
#                                                                              #
# Named for their two axes rather than lettered, because the conditions in     #
# this experiment are already called A and B: "analysis A" beside "condition   #
# A" is a misreading waiting to happen.                                        #
#                                                                              #
#   all / cc     which proteins define the normalisation reference - every     #
#                observed cell, or the 2117 measured in all 15 runs            #
#   impute/proDA lc_conmed + limma/eBayes, or proDA's dropout model            #
#                                                                              #
# The key is the safe form used in column names and filenames; `display` is    #
# what a reader sees.                                                          #
# --------------------------------------------------------------------------- #
TWO_BY_TWO = {
    "all_impute": {"display": "all·impute", "norm": "all-observed",
                   "model": "lc_conmed + limma", "matrix": "all",
                   "note": "the delivered Biozentrum analysis"},
    "cc_impute":  {"display": "cc·impute", "norm": "complete-case",
                   "model": "lc_conmed + limma", "matrix": "cc", "note": ""},
    "all_proda":  {"display": "all·proDA", "norm": "all-observed",
                   "model": "proDA", "matrix": "all", "note": ""},
    "cc_proda":   {"display": "cc·proDA", "norm": "complete-case",
                   "model": "proDA", "matrix": "cc", "note": ""},
}
TBT_ORDER = ["all_impute", "cc_impute", "all_proda", "cc_proda"]


def tbt_display(key: str) -> str:
    return TWO_BY_TWO[key]["display"]
