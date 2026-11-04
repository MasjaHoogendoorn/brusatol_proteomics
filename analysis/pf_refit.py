#!/usr/bin/env python
"""Refit after filtering: redo normalisation, imputation and limma after contrast-specific
filtering, using ProteoFlux v1.10.4's own code.

Run under the ProteoFlux environment (see README). Called by 04_filtering.py;
can also be run directly:  python pf_refit.py [config.yaml]

What is reproduced, and how faithfully
--------------------------------------
Everything here is ProteoFlux's own implementation, not a description of it:

  normalisation  the `median_equalization` branch of
                 proteoflux/workflow/preprocessing.py  (4 lines, inlined below
                 because that method is embedded in the Preprocessor class)
  imputation     proteoflux.workflow.imputers.lc_conmed_imputer.LC_ConMedImputer
                 imported and called directly, with this run's settings
  model          inmoose limma lmFit / contrasts_fit / eBayes, as in
                 proteoflux/analysis/limma_pipeline.py
  BH             proteoflux.analysis.stats_ops.bh_qvalues
  masking        the fully-imputed neutralisation of limma_pipeline.py

`control_full` refits the shipped analysis unchanged; stage 4 asserts that it
reproduces the shipped statistics before any filtered fit is believed.

Why separate pairwise fits are necessary
----------------------------------------
uns['analysis']['separate_contrasts'] is False for this dataset, and in
ProteoFlux that flag only reaches _build_limma_fit_plan - the design matrix and
the eBayes fit. Normalisation and imputation happen earlier, in Preprocessor,
over the whole matrix. Selecting a contrast therefore does NOT restrict
preprocessing to its two conditions, so per-contrast normalisation requires
running the pipeline separately per pair, which is what this script does.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import patsy

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx

from inmoose import limma as imo
from proteoflux.analysis.stats_ops import bh_qvalues
from proteoflux.workflow.imputers.lc_conmed_imputer import LC_ConMedImputer

STRATEGIES = ["original", "coverage", "biology", "combined"]


# --------------------------------------------------------------------------- #
# the three ProteoFlux steps                                                   #
# --------------------------------------------------------------------------- #
def median_equalize(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """preprocessing.py, branch m == 'median_equalization'. mat is features x samples.

    Returns the normalised matrix and the per-sample shift that was applied.
    The reference is the global median of all observed cells, so the shifts are
    not centred on zero; that is ProteoFlux's convention and it cancels in any
    contrast.
    """
    global_median = np.nanmedian(mat)
    medians = np.nanmedian(mat, axis=0, keepdims=True)
    shift = global_median - medians
    out = mat + np.where(np.isfinite(medians), shift, 0.0)
    return out, shift.ravel()


def lc_conmed(mat: np.ndarray, samples: list[str], conditions: np.ndarray,
              imp_cfg: dict) -> np.ndarray:
    """ProteoFlux's own imputer, on features x samples as Preprocessor passes it."""
    cmap = pd.DataFrame({"Sample": samples, "CONDITION": conditions})
    imputer = LC_ConMedImputer(
        condition_map=cmap,
        sample_index=samples,
        lod_k=int(imp_cfg.get("lc_conmed_lod_k", 10)),
        in_min_obs=int(imp_cfg.get("lc_conmed_in_min_obs", 1)),
        random_state=int(imp_cfg.get("random_state", 42)),
    )
    return imputer.fit_transform(mat)


def limma_fit(mat: np.ndarray, ids: np.ndarray, samples: list[str],
              conditions: np.ndarray, contrast_defs: list[str],
              fully: np.ndarray | None) -> dict:
    """limma_pipeline._fit_limma_with_contrasts, plus the neutralisation step."""
    levels = sorted(set(conditions))
    obs = pd.DataFrame({"CONDITION": conditions}, index=samples)
    for lvl in levels:
        obs[lvl] = (obs["CONDITION"] == lvl).astype(float)
    design = patsy.dmatrix("0 + " + " + ".join(levels), obs, return_type="dataframe")
    contrasts = imo.makeContrasts(contrast_defs, levels=design)

    df = pd.DataFrame(mat, index=ids, columns=samples)
    fit = imo.lmFit(df, design=design)
    # inmoose renames design columns positionally; realign by position, which is
    # safe because makeContrasts was built from the same design in the same order.
    contrasts.index = fit.coefficients.columns
    fit = imo.contrasts_fit(fit, contrasts=contrasts)

    coefs = np.array(fit.coefficients.values, dtype=float, copy=True)
    fitE = imo.eBayes(fit)
    p = np.array(fitE.p_value.values, dtype=float, copy=True)
    t = np.array(fitE.t.values, dtype=float, copy=True)
    se = np.array(fit.stdev_unscaled.values, dtype=float, copy=True) * np.sqrt(
        fitE.s2_post.to_numpy()[:, None])

    if fully is not None and np.any(fully):
        p[fully] = 1.0
        coefs[fully] = 0.0
        t[fully] = 0.0
        se[fully] = np.inf
    q = np.array(bh_qvalues(p), dtype=float, copy=True)
    if fully is not None and np.any(fully):
        q[fully] = 1.0
    return {"log2fc": coefs, "p_ebayes": p, "q_ebayes": q, "t_ebayes": t,
            "se_ebayes": se, "df_residual": float(np.unique(fit.df_residual)[0])}


def fully_imputed_mask(raw: np.ndarray, conditions: np.ndarray,
                       contrast_defs: list[str]) -> np.ndarray:
    """limma_pipeline._fully_imputed_mask_from_layer: True where BOTH sides of the
    contrast are entirely missing in raw. raw is features x samples."""
    out = np.zeros((raw.shape[0], len(contrast_defs)), dtype=bool)
    for j, d in enumerate(contrast_defs):
        a, b = [s.strip() for s in d.split(" - ", 1)]
        out[:, j] = (np.all(np.isnan(raw[:, conditions == a]), axis=1)
                     & np.all(np.isnan(raw[:, conditions == b]), axis=1))
    return out


# --------------------------------------------------------------------------- #
# one full pipeline run on a chosen block of samples and proteins              #
# --------------------------------------------------------------------------- #
def run_block(adata, cfg, keep: np.ndarray, samples_mask: np.ndarray,
              contrast_defs: list[str]) -> dict:
    """log2 -> median equalisation -> lc_conmed -> limma, on this block alone."""
    imp_cfg = {k: v for k, v in adata.uns["preprocessing"]["imputation"].items()}
    lognorm = np.asarray(adata.layers["lognorm"], dtype=float).T   # features x samples
    raw = np.asarray(adata.layers["raw"], dtype=float).T
    ids = adata.var_names.astype(str).to_numpy()[keep]
    samples = list(adata.obs_names.astype(str)[samples_mask])
    conditions = adata.obs["CONDITION"].astype(str).to_numpy()[samples_mask]

    block = lognorm[np.ix_(keep, samples_mask)]
    normed, shift = median_equalize(block)
    imputed = lc_conmed(normed, samples, conditions, imp_cfg)
    fully = fully_imputed_mask(raw[np.ix_(keep, samples_mask)], conditions, contrast_defs)
    res = limma_fit(imputed, ids, samples, conditions, contrast_defs, fully)
    res.update(ids=ids, samples=samples, conditions=conditions, shift=shift,
               n_proteins=int(keep.sum()), n_fully=int(fully.sum()))
    return res


def main(cfgarg: str | None = None) -> None:
    cfg = pfx.load_config(cfgarg)
    adata = pfx.load_h5ad(cfg)
    out = pfx.ensure_outdir(cfg, "filtering/refit")
    ids_all = adata.var_names.astype(str).to_numpy()
    matches = pfx.biological_exclusions(adata, cfg)
    sets = pfx.contrast_filter_sets(adata, cfg, matches)
    shipped_names = [str(x) for x in adata.uns["contrast_names"]]

    rows, offsets, meta = [], [], {}

    # ---------------------------------------------------------------- control
    # The shipped analysis, refit from layers['lognorm']: all 15 samples, all
    # proteins, one design. Any disagreement here is a defect in this script.
    defs_all = [f"{a} - {b}" for a, b in (pfx.contrast_conditions(c) for c in shipped_names)]
    ctrl = run_block(adata, cfg, np.ones(adata.n_vars, bool),
                     np.ones(adata.n_obs, bool), defs_all)
    agree = {}
    for key in ("log2fc", "p_ebayes", "q_ebayes"):
        shipped = np.asarray(adata.varm[key], dtype=float)
        agree[key] = float(np.nanmax(np.abs(ctrl[key] - shipped)))
    agree["significant_refit"] = [int(x) for x in (ctrl["q_ebayes"] < cfg["qvalue_threshold"]).sum(axis=0)]
    agree["significant_shipped"] = [int(x) for x in
                                    (np.asarray(adata.varm["q_ebayes"], float)
                                     < cfg["qvalue_threshold"]).sum(axis=0)]
    agree["contrast_order"] = shipped_names
    agree["df_residual"] = ctrl["df_residual"]
    meta["control_full"] = agree
    print("control vs shipped: " + ", ".join(f"{k}={v:.2e}" for k, v in agree.items()
                                             if isinstance(v, float)))

    # --------------------------------------------------- per contrast, per set
    for cn in cfg["contrasts"]:
        a, b = pfx.contrast_conditions(cn)
        smask = adata.obs["CONDITION"].astype(str).isin([a, b]).to_numpy()
        defs = [f"{a} - {b}"]
        for strategy in STRATEGIES:
            keep = sets[cn][strategy]
            r = run_block(adata, cfg, keep, smask, defs)
            rows.append(pd.DataFrame({
                "contrast": cn, "strategy": strategy, "protein_id": r["ids"],
                "log2fc_refit": r["log2fc"][:, 0], "p_refit": r["p_ebayes"][:, 0],
                "q_refit": r["q_ebayes"][:, 0], "se_refit": r["se_ebayes"][:, 0],
            }))
            offsets.append(pd.DataFrame({
                "contrast": cn, "strategy": strategy,
                "sample": [s.split("_")[0] for s in r["samples"]],
                "condition": r["conditions"], "shift": r["shift"],
                "n_proteins": r["n_proteins"],
            }))
            meta[f"{cn}|{strategy}"] = {
                "n_proteins": r["n_proteins"], "n_samples": int(smask.sum()),
                "df_residual": r["df_residual"], "n_fully_imputed": r["n_fully"],
                "significant": int((r["q_ebayes"][:, 0] < cfg["qvalue_threshold"]).sum()),
            }
            print(f"  {cn:9s} {strategy:9s} n={r['n_proteins']:5d} "
                  f"df={r['df_residual']:.0f} sig={meta[f'{cn}|{strategy}']['significant']}")

    long = pd.concat(rows, ignore_index=True)
    long.to_csv(out / "refit_long.csv.gz", index=False)
    pd.concat(offsets, ignore_index=True).to_csv(out / "refit_offsets.csv", index=False)
    meta["versions"] = {"proteoflux": _pf_version(), "inmoose": _mod_version("inmoose"),
                        "patsy": _mod_version("patsy"), "numpy": np.__version__,
                        "pandas": pd.__version__}
    meta["imputation_settings"] = {k: _plain(v) for k, v in
                                   adata.uns["preprocessing"]["imputation"].items()}
    meta["separate_contrasts_in_shipped_run"] = bool(
        adata.uns["analysis"]["separate_contrasts"])
    (out / "refit_meta.json").write_text(json.dumps(meta, indent=2))
    print("wrote", out / "refit_long.csv.gz")


def _plain(v):
    return v.item() if hasattr(v, "item") and np.ndim(v) == 0 else (
        v.tolist() if hasattr(v, "tolist") else v)


def _mod_version(name: str) -> str:
    import importlib.metadata as md
    try:
        return md.version(name)
    except Exception:
        return "unknown"


def _pf_version() -> str:
    try:
        import proteoflux
        return getattr(proteoflux, "__version__", "source checkout")
    except Exception:
        return "source checkout"


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
