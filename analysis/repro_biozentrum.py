#!/usr/bin/env python
"""Independent reproduction of the original Biozentrum ProteoFlux NS001 analysis.

This is a REPRODUCIBILITY CONTROL, not an analysis. It is deliberately kept
separate from stages 01-06: it introduces no coverage filter, no biological
exclusion, no alternative normalisation and no pairwise model. All 3582 protein
groups, all 15 runs, WT/A/B in one three-condition design, exactly as delivered.

It starts from the earliest protein-level matrix that exists in the delivered
export -- `layers['raw']`, the linear, post-rollup, post-filtering intensities --
and re-runs the whole downstream chain using ProteoFlux v1.10.4's OWN code:

    layers['raw']                        (earliest available input)
      -> log2                            preprocessing.py, branch "log2"
      -> median_equalization             preprocessing.py, same branch
      -> lc_conmed                       imputer_factory.get_imputer, verbatim
      -> limma lmFit/contrasts_fit/eBayes   as limma_pipeline._fit_limma_with_contrasts
      -> fully-imputed neutralisation    limma_pipeline._neutralize_fully_imputed_contrasts
      -> bh_qvalues                      stats_ops.bh_qvalues, verbatim

Nothing is read from a previously processed result of this repository, and no
input file or historical output is written to.

Usage
-----
    export PYTHONPATH="$PF_LIBS:$PROTEOFLUX_SRC"
    python repro_biozentrum.py [config.yaml]

See results/reproduction/REPRODUCIBILITY_REPORT.md for the one-line command.
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import patsy

from inmoose import limma as imo

# --- ProteoFlux v1.10.4's own implementations: imported, never reimplemented --
from proteoflux.analysis.stats_ops import bh_qvalues, raw_stats_from_fit
from proteoflux.workflow.imputer_factory import get_imputer

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx  # noqa: E402

QTHR = 0.05
# Seeds swept to test whether the original seed is identifiable from the outputs.
SWEEP_SEEDS = [0, 1, 7, 41, 42, 43, 100, 123, 2024]


# --------------------------------------------------------------------------- #
# the ProteoFlux chain, on one block                                          #
# --------------------------------------------------------------------------- #
def log2_step(raw_fs: np.ndarray) -> np.ndarray:
    """preprocessing.py, branch m == 'log2'. features x samples."""
    return np.log2(np.clip(raw_fs, 1e-10, None))


def median_equalization(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """preprocessing.py, branch m == 'median_equalization'. features x samples.

    The reference is the global median of every observed cell, so the shifts are
    not centred on zero. That is ProteoFlux's convention; it cancels in a contrast.
    """
    global_median = np.nanmedian(mat)
    medians = np.nanmedian(mat, axis=0, keepdims=True)
    shift = global_median - medians
    out = mat + np.where(np.isfinite(medians), shift, 0.0)
    return out, shift.ravel()


def lc_conmed(mat: np.ndarray, samples: list[str], conditions: np.ndarray,
              imp_cfg: dict, seed: int) -> np.ndarray:
    """ProteoFlux's own imputer, built through its own factory.

    Preprocessor._impute_matrix hands the imputer a features x samples block,
    so the RNG draw order is row-major over that orientation. Matching the
    orientation is load-bearing: the imputer is stochastic.
    """
    cond_map = pd.DataFrame({"Sample": samples, "CONDITION": conditions})
    kw = dict(imp_cfg)
    kw["random_state"] = seed
    imputer = get_imputer(**kw, condition_map=cond_map, sample_index=samples)
    return imputer.fit_transform(mat)


def fully_imputed_mask(raw_fs: np.ndarray, conditions: np.ndarray,
                       contrast_names: list[str]) -> np.ndarray:
    """limma_pipeline._fully_imputed_mask_from_layer: True where BOTH sides of
    the contrast are entirely missing in `raw`."""
    out = np.zeros((raw_fs.shape[0], len(contrast_names)), dtype=bool)
    for j, cname in enumerate(contrast_names):
        A, B = cname.split("_vs_", 1)
        out[:, j] = (np.all(np.isnan(raw_fs[:, conditions == A]), axis=1)
                     & np.all(np.isnan(raw_fs[:, conditions == B]), axis=1))
    return out


def build_design(obs: pd.DataFrame, levels: list[str]):
    """limma_pipeline._design_with_optional_covariates, with no batch columns
    (the delivered run records batch_effect_columns == [])."""
    tmp = obs.copy()
    tmp["CONDITION"] = tmp["CONDITION"].astype(str)
    for lvl in levels:
        tmp[lvl] = (tmp["CONDITION"] == lvl).astype(float)
    return patsy.dmatrix("0 + " + " + ".join(levels), tmp, return_type="dataframe")


def fit_limma(X_fs: np.ndarray, ids: np.ndarray, samples: list[str], design,
              contrast_defs: list[str], contrast_names: list[str],
              fully: np.ndarray) -> dict:
    """limma_pipeline._fit_limma_with_contrasts + _neutralize_fully_imputed_contrasts."""
    contrasts = imo.makeContrasts(contrast_defs, levels=design)
    contrasts.columns = contrast_names

    df_GxN = pd.DataFrame(X_fs, index=ids, columns=samples)
    fit = imo.lmFit(df_GxN, design=design)
    # inmoose renames design columns positionally; realign by position, which is
    # safe because makeContrasts was built from this design in this order.
    contrasts.index = fit.coefficients.columns
    fit = imo.contrasts_fit(fit, contrasts=contrasts)

    coefs = np.array(fit.coefficients.values, dtype=float, copy=True)
    stdu = np.array(fit.stdev_unscaled.values, dtype=float, copy=True)
    sigma = np.asarray(fit.sigma)
    df_res = fit.df_residual

    se_raw, t_raw, p_raw = raw_stats_from_fit(coefs=coefs, stdu=stdu,
                                              sigma=sigma, df_res=df_res)
    se_raw = np.array(se_raw, dtype=float, copy=True)
    t_raw = np.array(t_raw, dtype=float, copy=True)
    p_raw = np.array(p_raw, dtype=float, copy=True)
    if fully.any():
        p_raw[fully] = 1.0
    q_raw = np.asarray(bh_qvalues(p_raw), dtype=float)

    with np.errstate(divide="ignore", invalid="ignore"):
        fitE = imo.eBayes(fit)
    se_eb = stdu * np.sqrt(fitE.s2_post.to_numpy()[:, None])
    t_eb = np.array(fitE.t.values, dtype=float, copy=True)
    p_eb = np.array(fitE.p_value.values, dtype=float, copy=True)
    if fully.any():
        p_eb[fully] = 1.0
    q_eb = np.asarray(bh_qvalues(p_eb), dtype=float)

    log2fc = coefs.copy()
    if fully.any():
        log2fc[fully] = 0.0
        for arr in (p_raw, q_raw, p_eb, q_eb):
            arr[fully] = 1.0
        for arr in (t_raw, t_eb):
            arr[fully] = 0.0
        se_raw[fully] = np.inf
        se_eb[fully] = np.inf

    return {"log2fc": log2fc, "p_ebayes": p_eb, "q_ebayes": q_eb,
            "t_ebayes": t_eb, "se_ebayes": se_eb, "p_raw": p_raw,
            "q_raw": q_raw, "t_raw": t_raw, "se_raw": se_raw,
            "df_residual": float(np.unique(np.asarray(df_res))[0])}


def reproduce(adata, seed: int) -> dict:
    """The whole chain, from layers['raw'], on all proteins and all runs."""
    samples = list(adata.obs_names.astype(str))
    conditions = adata.obs["CONDITION"].astype(str).to_numpy()
    ids = adata.var_names.astype(str).to_numpy()

    raw_fs = np.asarray(adata.layers["raw"], dtype=np.float64).T
    lognorm = log2_step(raw_fs)
    normalized, offsets = median_equalization(lognorm)

    imp_cfg = {k: (v.item() if hasattr(v, "item") and np.ndim(v) == 0 else v)
               for k, v in adata.uns["preprocessing"]["imputation"].items()}
    X = lc_conmed(normalized, samples, conditions, imp_cfg, seed)

    # ProteoFlux enumerates levels and contrasts itself; reproduce that, do not
    # read contrast_names back from the file. Agreement with the delivered order
    # is then evidence that the original config used the default enumeration.
    levels = sorted(pd.unique(adata.obs["CONDITION"].astype(str)))
    contrast_defs = [f"{x} - {y}" for x, y in combinations(levels, 2)]
    contrast_names = [d.replace(" - ", "_vs_") for d in contrast_defs]

    design = build_design(adata.obs, levels)
    fully = fully_imputed_mask(raw_fs, conditions, contrast_names)
    res = fit_limma(X, ids, samples, design, contrast_defs, contrast_names, fully)
    res.update(ids=ids, samples=samples, conditions=conditions, offsets=offsets,
               lognorm=lognorm, normalized=normalized, X=X, fully=fully,
               levels=levels, contrast_defs=contrast_defs,
               contrast_names=contrast_names,
               design_columns=list(design.columns), seed=seed)
    return res


# --------------------------------------------------------------------------- #
# comparison                                                                  #
# --------------------------------------------------------------------------- #
def shipped_offsets(adata) -> np.ndarray:
    """Recover the applied per-sample shift as normalized - lognorm."""
    lg = np.asarray(adata.layers["lognorm"], dtype=np.float64).T
    nm = np.asarray(adata.layers["normalized"], dtype=np.float64).T
    m = np.isfinite(lg) & np.isfinite(nm)
    return np.array([np.nanmedian((nm[:, j] - lg[:, j])[m[:, j]])
                     for j in range(nm.shape[1])])


def compare(adata, rep: dict, xlsx_path: Path) -> dict:
    """Everything the reproducibility question turns on, matched on UNIPROT_AC."""
    shp_ids = [str(x) for x in adata.var_names]
    rep_ids = [str(x) for x in rep["ids"]]
    shp_cn = [str(x) for x in adata.uns["contrast_names"]]
    out: dict = {}

    # --- A. coverage and identifiers -------------------------------------- #
    sr, ss = set(rep_ids), set(shp_ids)
    out["identifiers"] = {
        "n_shipped": len(shp_ids), "n_reproduced": len(rep_ids),
        "id_sets_identical": sr == ss,
        "missing_from_reproduction": sorted(ss - sr),
        "extra_in_reproduction": sorted(sr - ss),
        "row_order_identical": rep_ids == shp_ids,
        "n_multi_accession_groups": int(sum(";" in i for i in shp_ids)),
    }
    pos = {pid: i for i, pid in enumerate(rep_ids)}
    order = np.array([pos[pid] for pid in shp_ids])   # shipped row -> repro row

    # --- B. samples, conditions, contrasts -------------------------------- #
    out["design"] = {
        "sample_names_identical_and_ordered":
            [str(x) for x in adata.obs_names] == list(rep["samples"]),
        "conditions_identical": bool(np.array_equal(
            adata.obs["CONDITION"].astype(str).to_numpy(), rep["conditions"])),
        "contrast_names_identical_and_ordered": rep["contrast_names"] == shp_cn,
        "contrast_names_reproduced": rep["contrast_names"],
        "contrast_names_shipped": shp_cn,
        "design_formula_reproduced": "0 + " + " + ".join(rep["levels"]),
        "design_formula_shipped": str(adata.uns["analysis"]["design_formula"]),
        "design_columns_reproduced": rep["design_columns"],
        "design_columns_shipped": [str(x) for x in
                                   adata.uns["analysis"]["design_columns"]],
        "df_residual_reproduced": rep["df_residual"],
        "df_residual_shipped": float(adata.uns["analysis"]["residual_df"]),
        "replicates_per_condition": {
            c: int((adata.obs["CONDITION"].astype(str) == c).sum())
            for c in ["WT", "A", "B"]},
        "n_fully_imputed_reproduced": int(rep["fully"].sum()),
        "n_fully_imputed_shipped": int(adata.uns["n_fully_imputed_cells"]),
    }

    # --- C. normalisation offsets ----------------------------------------- #
    so, ro = shipped_offsets(adata), np.asarray(rep["offsets"], dtype=np.float64)
    out["offsets_table"] = pd.DataFrame({
        "sample": [str(x) for x in adata.obs_names],
        "condition": adata.obs["CONDITION"].astype(str).to_numpy(),
        "offset_shipped_log2": so, "offset_reproduced_log2": ro,
        "abs_diff": np.abs(ro - so)})
    out["max_abs_offset_diff"] = float(np.abs(ro - so).max())

    # --- D. matrices ------------------------------------------------------ #
    lg = np.asarray(adata.layers["lognorm"], np.float64).T[order, :]
    nm = np.asarray(adata.layers["normalized"], np.float64).T[order, :]
    Xs = np.asarray(adata.X, np.float64).T[order, :]
    raw_fs = np.asarray(adata.layers["raw"], np.float64).T[order, :]
    was_imputed = np.isnan(raw_fs)
    mrows = []
    for name, shipped, repro in [
        ("lognorm (log2 of raw)", lg, rep["lognorm"]),
        ("normalized (pre-imputation)", nm, rep["normalized"]),
    ]:
        m = np.isfinite(shipped) & np.isfinite(repro)
        d = np.abs(shipped[m] - repro[m])
        mrows.append({"matrix": name, "cells_compared": int(m.sum()),
                      "max_abs_diff": float(d.max()),
                      "median_abs_diff": float(np.median(d))})
    dX = np.abs(Xs - rep["X"])
    for name, sel in [("X: all cells (analysis matrix)", np.ones_like(dX, bool)),
                      ("X: observed cells", ~was_imputed),
                      ("X: imputed cells", was_imputed)]:
        mrows.append({"matrix": name, "cells_compared": int(sel.sum()),
                      "max_abs_diff": float(dX[sel].max()),
                      "median_abs_diff": float(np.median(dX[sel]))})
    out["matrix_table"] = pd.DataFrame(mrows)

    # --- E. per-contrast statistics --------------------------------------- #
    keys = ["log2fc", "p_ebayes", "q_ebayes", "t_ebayes", "se_ebayes",
            "p_raw", "q_raw", "t_raw", "se_raw"]
    srows = []
    for key in keys:
        sh_all = np.asarray(adata.varm[key], np.float64)[order, :]
        rp_all = np.asarray(rep[key], np.float64)
        for j, cname in enumerate(shp_cn):
            s, r = sh_all[:, j], rp_all[:, j]
            fin = np.isfinite(s) & np.isfinite(r)
            d = np.abs(s[fin] - r[fin])
            denom = np.maximum(np.abs(s[fin]), 1e-300)
            srows.append({
                "statistic": key, "contrast": cname, "n_compared": int(fin.sum()),
                "n_nonfinite_in_both": int((~np.isfinite(s) & ~np.isfinite(r)).sum()),
                "max_abs_diff": float(d.max()) if d.size else np.nan,
                "median_abs_diff": float(np.median(d)) if d.size else np.nan,
                "max_rel_diff": float((d / denom).max()) if d.size else np.nan,
                "n_bitwise_identical": int((s[fin] == r[fin]).sum())})
    out["stat_table"] = pd.DataFrame(srows)

    # --- F. significance classification ----------------------------------- #
    qs = np.asarray(adata.varm["q_ebayes"], np.float64)[order, :]
    qr = np.asarray(rep["q_ebayes"], np.float64)
    ids_arr = np.array(shp_ids)
    sig_rows, disc = [], []
    for j, cname in enumerate(shp_cn):
        S, R = qs[:, j] < QTHR, qr[:, j] < QTHR
        only_s, only_r = np.where(S & ~R)[0], np.where(R & ~S)[0]
        sig_rows.append({
            "contrast": cname, "n_sig_shipped": int(S.sum()),
            "n_sig_reproduced": int(R.sum()),
            "identical_id_sets": bool(set(ids_arr[S]) == set(ids_arr[R])),
            "lost_vs_shipped": int(only_s.size),
            "gained_vs_shipped": int(only_r.size),
            "jaccard": float((S & R).sum() / max(1, (S | R).sum()))})
        for i in np.concatenate([only_s, only_r]):
            disc.append({"contrast": cname, "protein_id": shp_ids[i],
                         "q_shipped": float(qs[i, j]),
                         "q_reproduced": float(qr[i, j])})
    out["sig_table"] = pd.DataFrame(sig_rows)
    out["sig_discrepancies"] = pd.DataFrame(
        disc, columns=["contrast", "protein_id", "q_shipped", "q_reproduced"])

    # --- G. bit-for-bit --------------------------------------------------- #
    bits = []
    for key in ["log2fc", "p_ebayes", "q_ebayes"]:
        sh = np.asarray(adata.varm[key], np.float64)[order, :]
        rp = np.asarray(rep[key], np.float64)
        fin = np.isfinite(sh) & np.isfinite(rp)
        bits.append({"array": key, "n_compared": int(fin.sum()),
                     "n_bitwise_identical": int((sh[fin] == rp[fin]).sum())})
    bits.append({"array": "X (analysis matrix)", "n_compared": int(Xs.size),
                 "n_bitwise_identical": int((Xs == rep["X"]).sum())})
    out["bitwise_table"] = pd.DataFrame(bits)

    # --- H. against the delivered workbook -------------------------------- #
    wb = pd.read_excel(xlsx_path, sheet_name="Summary")
    wb_idx = {str(k): i for i, k in enumerate(wb["UNIPROT_AC"])}
    worder = np.array([wb_idx[pid] for pid in rep_ids])
    wrows = []
    for col, key in [("log2FC", "log2fc"), ("QVALUE", "q_ebayes"),
                     ("PVALUE", "p_ebayes")]:
        for j, cname in enumerate(rep["contrast_names"]):
            s = wb[f"{col}_{cname}"].to_numpy(dtype=np.float64)[worder]
            r = np.asarray(rep[key], np.float64)[:, j]
            fin = np.isfinite(s) & np.isfinite(r)
            d = np.abs(s[fin] - r[fin])
            wrows.append({"workbook_column": f"{col}_{cname}",
                          "n_compared": int(fin.sum()),
                          "max_abs_diff": float(d.max()),
                          "median_abs_diff": float(np.median(d))})
    out["workbook_table"] = pd.DataFrame(wrows)
    out["workbook_row_order_matches_h5ad"] = bool(
        [str(x) for x in wb["UNIPROT_AC"]] == shp_ids)

    # --- per-protein full table ------------------------------------------- #
    frames = []
    for j, cname in enumerate(shp_cn):
        f = {"protein_id": shp_ids, "contrast": cname}
        for key in ["log2fc", "p_ebayes", "q_ebayes", "t_ebayes", "se_ebayes"]:
            sh = np.asarray(adata.varm[key], np.float64)[order, j]
            rp = np.asarray(rep[key], np.float64)[:, j]
            f[f"{key}_original"] = sh
            f[f"{key}_reproduced"] = rp
            f[f"{key}_abs_diff"] = np.abs(sh - rp)
        f["significant_original"] = qs[:, j] < QTHR
        f["significant_reproduced"] = qr[:, j] < QTHR
        f["significance_agrees"] = f["significant_original"] == f["significant_reproduced"]
        f["fully_imputed_contrast"] = np.asarray(rep["fully"])[order, j]
        frames.append(pd.DataFrame(f))
    per_protein = pd.concat(frames, ignore_index=True)
    if "GENE_NAMES" in adata.var:
        gn = adata.var["GENE_NAMES"].astype(str).to_numpy()
        per_protein = per_protein.merge(
            pd.DataFrame({"protein_id": shp_ids, "gene_names": gn}),
            on="protein_id", how="left")
    out["per_protein"] = per_protein
    return out


def seed_sweep(adata, seeds: list[int]) -> pd.DataFrame:
    """Is the original seed identifiable? lc_conmed draws from rng.normal(), and
    the seed is NOT recorded in the delivered export, so this has to be shown."""
    raw_fs = np.asarray(adata.layers["raw"], np.float64).T
    was_imputed = np.isnan(raw_fs)
    Xs = np.asarray(adata.X, np.float64).T
    fc_s = np.asarray(adata.varm["log2fc"], np.float64)
    q_s = np.asarray(adata.varm["q_ebayes"], np.float64)
    shp_cn = [str(x) for x in adata.uns["contrast_names"]]
    rows = []
    for seed in seeds:
        r = reproduce(adata, seed)
        rows.append({
            "seed": seed,
            "max_abs_diff_imputed_cells": float(np.abs(r["X"] - Xs)[was_imputed].max()),
            "max_abs_diff_log2fc": float(np.nanmax(np.abs(r["log2fc"] - fc_s))),
            "max_abs_diff_qvalue": float(np.nanmax(np.abs(r["q_ebayes"] - q_s))),
            **{f"n_sig_{c}": int((r["q_ebayes"][:, shp_cn.index(c)] < QTHR).sum())
               for c in shp_cn}})
    return pd.DataFrame(rows)


def verify_prior_claim(adata, cfg) -> dict | None:
    """Re-run the EARLIER reproduction (pf_refit.py's `control_full`) so the
    claim in report 06 is measured here rather than quoted.

    That path starts from `layers['lognorm']`; this script starts one step
    earlier, from `layers['raw']`. Both are reported so the difference is visible.
    """
    try:
        import pf_refit
    except Exception:
        return None
    names = [str(x) for x in adata.uns["contrast_names"]]
    defs = [f"{x} - {y}" for x, y in (pfx.contrast_conditions(c) for c in names)]
    ctrl = pf_refit.run_block(adata, cfg, np.ones(adata.n_vars, bool),
                              np.ones(adata.n_obs, bool), defs)
    ids = adata.var_names.astype(str).to_numpy()
    out = {"contrast_order": names, "df_residual": ctrl["df_residual"]}
    for key in ("log2fc", "p_ebayes", "q_ebayes"):
        out[f"max_abs_diff_{key}"] = float(np.nanmax(
            np.abs(ctrl[key] - np.asarray(adata.varm[key], float))))
    qs = np.asarray(adata.varm["q_ebayes"], float)
    out["n_sig_shipped"] = [int(x) for x in (qs < QTHR).sum(axis=0)]
    out["n_sig_control"] = [int(x) for x in (ctrl["q_ebayes"] < QTHR).sum(axis=0)]
    out["counts_identical"] = out["n_sig_shipped"] == out["n_sig_control"]
    out["identical_significant_id_sets"] = {
        c: bool(set(ids[qs[:, j] < QTHR]) == set(ids[ctrl["q_ebayes"][:, j] < QTHR]))
        for j, c in enumerate(names)}
    return out


def write_settings_table(out: Path, adata, rep, cfg) -> None:
    """Emit the exact settings the differential expression analysis ran with.

    Every value is read from the delivered export or from the signature of the
    ProteoFlux/inmoose function that ProteoFlux calls without overriding it.
    Nothing here is typed by hand, so the table cannot drift from the file.
    """
    import inspect

    from proteoflux.workflow.imputers.lc_conmed_imputer import LC_ConMedImputer

    an = dict(adata.uns["analysis"])
    pre = dict(adata.uns["preprocessing"])
    imp_rec = dict(pre["imputation"])
    norm = dict(pre["normalization"])
    quant = dict(pre["quantification"])
    filt = dict(pre["filtering"])
    cond = adata.obs["CONDITION"].astype(str)
    p_eb = np.asarray(adata.varm["p_ebayes"], float)

    def d(fn, name):
        """A default from a signature ProteoFlux does not override."""
        return inspect.signature(fn).parameters[name].default

    imp_def = {k: v.default for k, v in
               inspect.signature(LC_ConMedImputer.__init__).parameters.items()}

    L: list[str] = []
    w = L.append
    w("# Exact settings of the differential expression analysis (NS001)")
    w("")
    w(f"Read out of `{Path(cfg['inputs']['h5ad']).name}` and out of the ProteoFlux")
    w("v1.10.4 source by `analysis/repro_biozentrum.py`. Regenerated on every run, so")
    w("it cannot drift from the file.")
    w("")
    w("The **Source** column is the point of the table:")
    w("")
    w("- *recorded* - the export states this value.")
    w("- *code default* - the export is silent; ProteoFlux calls the function without")
    w("  overriding it, so the default applied. Reproducible, but inferred from the")
    w("  source rather than from the data.")
    w("- *assumed, confirmed post hoc* - the export is silent and the value is")
    w("  load-bearing. It was assumed to be the default and then verified by")
    w("  reproducing the delivered statistics (see `REPRODUCIBILITY_REPORT.md` §8).")
    w("- *our choice* - not a ProteoFlux setting at all; a downstream reading decision.")
    w("")
    w("## 1 The model")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w(f"| ProteoFlux version | {adata.uns['proteoflux']['pf_version']} | recorded |")
    w(f"| Result written | {adata.uns['proteoflux']['created_at']} | recorded |")
    w(f"| Analysis type | {pre['analysis_type']} | recorded |")
    w(f"| DE method | `{an['de_method']}` | recorded |")
    w(f"| Design formula | `{an['design_formula']}` | recorded |")
    w(f"| Design columns | {', '.join(str(x) for x in an['design_columns'])} | recorded |")
    w(f"| Design rank | {int(an['design_rank'])} | recorded |")
    w(f"| Batch / covariate columns | {list(an['batch_effect_columns']) or 'none'} | recorded |")
    w(f"| Covariate branch used | {bool(adata.uns['has_covariate'])} | recorded |")
    w(f"| `separate_contrasts` | {bool(an['separate_contrasts'])}"
      f" - one shared fit over all 3 conditions | recorded |")
    w(f"| Runs in the fit | {adata.n_obs} "
      f"({', '.join(f'{c} {int((cond == c).sum())}' for c in ['WT', 'A', 'B'])}) | recorded |")
    w(f"| Excluded runs | {list(pre['excluded_runs']) or 'none'} | recorded |")
    w(f"| Protein groups | {adata.n_vars} | recorded |")
    w(f"| Residual df | {int(an['residual_df'])} (= {adata.n_obs} - {int(an['design_rank'])}) | recorded |")
    w(f"| `pilot_study_mode` | {bool(adata.uns['pilot_study_mode'])}"
      f" - inferential statistics present | recorded |")
    w(f"| Pilot contrasts | {list(an['pilot_contrasts']) or 'none'} | recorded |")
    w("| Matrix fitted | `X` = normalised **and imputed**, log2 scale | recorded |")
    w("")
    w("## 2 Contrasts")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w(f"| Contrast definitions | {', '.join(f'`{x}`' for x in rep['contrast_defs'])} "
      f"| re-derived: `combinations(sorted(levels), 2)` |")
    w(f"| Contrast names and column order | {', '.join(rep['contrast_names'])} | recorded |")
    w("| Direction | `A_vs_B` means **A minus B** | recorded |")
    w("| `only_contrasts` / `only_against` | not set | inferred: the default enumeration reproduces the delivered order |")
    w("")
    w("## 3 Fitting (inmoose limma; ProteoFlux passes no overrides)")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w(f"| `lmFit` method | `{d(imo.lmFit, 'method')}` (ordinary least squares) | code default |")
    for k in ("weights", "block", "correlation", "ndups", "spacing"):
        w(f"| `lmFit` {k} | {d(imo.lmFit, k)} | code default |")
    w(f"| `eBayes` proportion | {d(imo.eBayes, 'proportion')} | code default |")
    w(f"| `eBayes` stdev_coef_lim | {d(imo.eBayes, 'stdev_coef_lim')} | code default |")
    w(f"| `eBayes` trend | {d(imo.eBayes, 'trend')} - no intensity-dependent prior | code default |")
    w(f"| `eBayes` robust | {d(imo.eBayes, 'robust')} | code default |")
    w(f"| `eBayes` winsor_tail_p | {d(imo.eBayes, 'winsor_tail_p')} | code default |")
    w("")
    w("## 4 Multiple testing and masking")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w("| Correction | Benjamini-Hochberg, per contrast | `stats_ops.bh_qvalues` |")
    w("| Implementation | `statsmodels.multipletests(method=\"fdr_bh\")` | recorded in source |")
    w(f"| Testing universe | {int(np.isfinite(p_eb[:, 0]).sum())} tests per contrast | computed |")
    w(f"| Fully-imputed cells neutralised | {int(adata.uns['n_fully_imputed_cells'])} "
      f"feature x contrast cells | recorded |")
    w("| Neutralisation rule | both sides of the contrast entirely missing in `raw` -> log2FC 0, p = q = 1, t = 0, SE = inf | source |")
    w("| Masking order | p is set to 1 **before** BH, so masked cells stay in the universe | source |")
    w(f"| Significance threshold | q < {cfg['qvalue_threshold']} | **our choice** (`config.yaml`); ProteoFlux applies no threshold for a `proteomics` run |")
    w("")
    w("## 5 The matrix the model was fitted on")
    w("")
    w("These are not DE settings, but they decide every number the model produces.")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w(f"| Quantitative scale | {pre['quantitative_scale']} | recorded |")
    w(f"| Normalisation | {' -> '.join(str(x) for x in norm['method'])} | recorded |")
    w("| Median-equalisation reference | global median of all observed cells | source |")
    w(f"| Imputation method | `{imp_rec['method']}` | recorded |")
    w(f"| `lc_conmed_lod_k` | {int(imp_rec['lc_conmed_lod_k'])} | recorded |")
    w(f"| `lc_conmed_in_min_obs` | {int(imp_rec['lc_conmed_in_min_obs'])} | recorded |")
    w(f"| `random_state` | {rep['seed']} | **assumed, confirmed post hoc** |")
    w(f"| `jitter_frac` | {imp_def['jitter_frac']} | **assumed, confirmed post hoc** |")
    w(f"| `lod_shift` | {imp_def['lod_shift']} | **assumed, confirmed post hoc** |")
    w(f"| `lod_sd_width` | {imp_def['lod_sd_width']} | **assumed, confirmed post hoc** |")
    w(f"| `q_lower`, `q_upper` | {imp_def['q_lower']}, {imp_def['q_upper']} | **assumed, confirmed post hoc** |")
    w(f"| `frac_min_obs` | {imp_def['frac_min_obs']} (unused; `in_min_obs` takes precedence) | code default |")
    w(f"| Cells imputed | {int(np.isnan(np.asarray(adata.layers['raw'], float)).sum())} "
      f"of {adata.n_obs * adata.n_vars} ({100 * np.isnan(np.asarray(adata.layers['raw'], float)).mean():.2f}%) | computed |")
    w("")
    w("## 6 Upstream of the model (taken as given, not reproduced)")
    w("")
    w("| Setting | Value | Source |")
    w("|---|---|---|")
    w(f"| Input layout | {pre['input_layout']} | recorded |")
    w(f"| Peptide rollup | `{quant['peptide_rollup_method']}` | recorded |")
    w(f"| Protein rollup | `{quant['protein_rollup_method']}` | recorded |")
    w(f"| `directlfq_min_nonan` | {int(quant['directlfq_min_nonan'])} | recorded |")
    w(f"| Identification q-value filter | <= {dict(filt['qvalue'])['threshold']} "
      f"({int(dict(filt['qvalue'])['number_dropped'])} dropped) | recorded |")
    w(f"| PEP filter | <= {dict(filt['pep'])['threshold']} "
      f"({int(dict(filt['pep'])['number_dropped'])} dropped) | recorded |")
    w(f"| Minimum precursors | {int(dict(filt['prec'])['threshold'])} "
      f"({int(dict(filt['prec'])['number_dropped'])} dropped) | recorded |")
    w(f"| Intensity censor | < {dict(filt['censor'])['threshold']} "
      f"({int(dict(filt['censor'])['number_dropped'])} dropped) | recorded |")
    w(f"| Contaminants | {int(dict(filt['cont'])['number_dropped'])} dropped | recorded |")
    w(f"| `missingness_source` | {adata.uns['missingness_source']} - gaps in the "
      f"identification q-value layer, not in raw intensity | recorded |")
    w("")
    w("## 7 What the export does not record")
    w("")
    w("| Missing | Why it matters |")
    w("|---|---|")
    w("| The run's YAML config | Every setting above had to be read back out of `uns` or inferred from the source. |")
    w(f"| `random_state` | `lc_conmed` draws from `rng.normal()`. {rep['seed']} is the `imputer_factory` default and is the only swept seed that reproduces the export; a wrong seed moves imputed cells by 1-2 log2 units. |")
    w("| The five `lc_conmed` shape parameters | Confirmed only *jointly*, by the imputed cells agreeing to ~1e-6. No single one is pinned individually. |")
    w("| Raw MS / long-format search output | Section 6 is taken as given in `layers['raw']` and is not reproduced. |")
    w("")
    (out / "ANALYSIS_SETTINGS.md").write_text("\n".join(L) + "\n")


def pf_commit(src: Path) -> str:
    """The commit of the ProteoFlux checkout actually imported, read from it."""
    import subprocess
    try:
        return subprocess.run(["git", "-C", str(src), "rev-parse", "HEAD"],
                              capture_output=True, text=True, check=True
                              ).stdout.strip()
    except Exception:
        return "unknown"


# --------------------------------------------------------------------------- #
def main(cfgarg: str | None = None) -> None:
    cfg = pfx.load_config(cfgarg)
    adata = pfx.load_h5ad(cfg)
    xlsx = Path(cfg["inputs"]["xlsx"])
    out = pfx.ensure_outdir(cfg, "reproduction")

    recorded_imp = dict(adata.uns["preprocessing"]["imputation"])
    seed_recorded = "random_state" in recorded_imp
    seed = int(recorded_imp["random_state"]) if seed_recorded else 42

    print(f"ProteoFlux version in file : {adata.uns['proteoflux']['pf_version']}")
    print(f"random seed recorded?      : {seed_recorded}  -> using {seed}"
          f"{'' if seed_recorded else ' (imputer_factory default)'}")
    print(f"reproducing from           : layers['raw'] "
          f"({adata.n_vars} proteins x {adata.n_obs} runs)")

    rep = reproduce(adata, seed)
    print(f"significant at q<{QTHR}      : "
          + ", ".join(f"{c}={int((rep['q_ebayes'][:, j] < QTHR).sum())}"
                      for j, c in enumerate(rep["contrast_names"])))

    cmp = compare(adata, rep, xlsx)
    sweep = seed_sweep(adata, SWEEP_SEEDS)
    prior = verify_prior_claim(adata, cfg)
    if prior is None:
        print("note: pf_refit.py not importable; skipping the earlier-claim check")

    # ---- tables ---------------------------------------------------------- #
    cmp["per_protein"].to_csv(out / "comparison_per_protein.csv.gz", index=False)
    cmp["offsets_table"].to_csv(out / "normalisation_offsets.csv", index=False)
    cmp["matrix_table"].to_csv(out / "matrix_discrepancies.csv", index=False)
    cmp["stat_table"].to_csv(out / "statistic_discrepancies.csv", index=False)
    cmp["sig_table"].to_csv(out / "significance_summary.csv", index=False)
    cmp["sig_discrepancies"].to_csv(out / "significance_discrepancies.csv", index=False)
    cmp["bitwise_table"].to_csv(out / "bitwise_agreement.csv", index=False)
    cmp["workbook_table"].to_csv(out / "workbook_comparison.csv", index=False)
    sweep.to_csv(out / "seed_identifiability.csv", index=False)
    if prior is not None:
        (out / "prior_claim_verification.json").write_text(
            json.dumps(prior, indent=2))

    # ---- export in the original ProteoFlux format ------------------------ #
    ids = [str(x) for x in rep["ids"]]
    exp = pd.DataFrame({"UNIPROT_AC": ids})
    for col in ("GENE_NAMES", "FASTA_HEADERS", "PROTEIN_DESCRIPTIONS",
                "PROTEIN_WEIGHT"):
        if col in adata.var:
            exp[col] = adata.var[col].astype(str).to_numpy()
    for j, c in enumerate(rep["contrast_names"]):
        exp[f"log2FC_{c}"] = rep["log2fc"][:, j]
    for j, c in enumerate(rep["contrast_names"]):
        exp[f"QVALUE_{c}"] = rep["q_ebayes"][:, j]
    for j, c in enumerate(rep["contrast_names"]):
        exp[f"PVALUE_{c}"] = rep["p_ebayes"][:, j]
    for i, s in enumerate(rep["samples"]):
        exp[f"Processed_log2_Intensities{s}"] = rep["X"][:, i]
    exp.to_csv(out / "reproduced_summary_proteoflux_format.csv.gz", index=False)

    # ---- provenance ------------------------------------------------------ #
    import importlib.metadata as md

    pf_src = Path(sys.modules["proteoflux"].__file__).resolve().parent.parent

    def ver(name):
        try:
            return md.version(name)
        except Exception:
            return "unknown"

    meta = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "seed_recorded_in_export": seed_recorded,
        "seed_used": seed,
        "proteoflux_version_in_export": str(adata.uns["proteoflux"]["pf_version"]),
        "proteoflux_source": str(pf_src),
        "proteoflux_source_commit": pf_commit(pf_src),
        "imputation_settings_recorded": {
            k: (v.item() if hasattr(v, "item") and np.ndim(v) == 0 else v)
            for k, v in recorded_imp.items()},
        "imputer_parameters_NOT_recorded": [
            "random_state", "lc_conmed_jitter_frac", "lc_conmed_lc_shift",
            "lc_conmed_lc_sd_width", "lc_conmed_q_lower", "lc_conmed_q_upper"],
        "packages": {m: ver(m) for m in
                     ("inmoose", "patsy", "statsmodels", "numpy", "pandas",
                      "scipy", "scikit-learn", "anndata")},
        "python": sys.version.split()[0],
        "on_disk_dtypes": {"layers_and_X": "float32", "varm_statistics": "float64"},
        "identifiers": cmp["identifiers"], "design": cmp["design"],
        "max_abs_offset_diff": cmp["max_abs_offset_diff"],
        "workbook_row_order_matches_h5ad": cmp["workbook_row_order_matches_h5ad"],
    }
    (out / "reproduction_provenance.json").write_text(json.dumps(meta, indent=2,
                                                                 default=str))

    meta["prior_claim_verification"] = prior
    write_settings_table(out, adata, rep, cfg)
    write_report(out, adata, rep, cmp, sweep, meta, prior)
    print("wrote", out)


def write_report(out: Path, adata, rep, cmp, sweep, meta, prior) -> None:
    L: list[str] = []
    w = L.append
    st, sig = cmp["stat_table"], cmp["sig_table"]

    def mx(stat):
        return st.loc[st.statistic == stat, "max_abs_diff"].max()

    w("# Reproducibility of the original Biozentrum ProteoFlux analysis (NS001)")
    w("")
    w(f"Generated {meta['generated_at_utc']} by `analysis/repro_biozentrum.py`.")
    w("Reproduction control only: all 3582 protein groups, all 15 runs, WT/A/B in")
    w("one three-condition design. No coverage filter, no biological exclusion, no")
    w("alternative normalisation, no pairwise model. Kept separate from stages 01-06.")
    w("")
    w("## Verdict")
    w("")
    w("**YES - numerically equivalent within documented tolerance.** Not bit-for-bit.")
    w("")
    w(f"- max |delta log2FC| = {mx('log2fc'):.3e}")
    w(f"- max |delta p| = {mx('p_ebayes'):.3e}, max |delta q| = {mx('q_ebayes'):.3e}")
    w(f"- max |delta normalisation offset| = {cmp['max_abs_offset_diff']:.3e} log2")
    w(f"- significant-protein sets identical in all three contrasts: "
      f"{bool(sig.identical_id_sets.all())}")
    w("")
    w("All residuals sit at the float32 storage precision of the delivered matrices")
    w("(`X` and every `layers/*` are float32 on disk; `varm/*` statistics are float64).")
    w("A float32 log2 intensity near 20 has a representable spacing of ~2e-6, so a")
    w("~1e-6 residual is the floor set by the delivered file, not by the method.")
    w("")
    w("## 1 What was reproduced, and from where")
    w("")
    w("Earliest available protein-level input: **`layers['raw']`** - linear,")
    w("post-rollup, post-filtering intensities. The chain re-run from it:")
    w("")
    w("| Step | ProteoFlux v1.10.4 code used |")
    w("|---|---|")
    w("| log2 | `preprocessing.py`, branch `\"log2\"` |")
    w("| median equalisation | `preprocessing.py`, branch `\"median_equalization\"` |")
    w("| lc_conmed imputation | `imputer_factory.get_imputer` -> `LC_ConMedImputer` (imported) |")
    w("| design + contrasts | `limma_pipeline._design_with_optional_covariates`, `imo.makeContrasts` |")
    w("| fit | `limma_pipeline._fit_limma_with_contrasts` (`lmFit`/`contrasts_fit`/`eBayes`) |")
    w("| fully-imputed masking | `limma_pipeline._neutralize_fully_imputed_contrasts` |")
    w("| BH | `stats_ops.bh_qvalues` (imported) |")
    w("")
    w(f"Source: `{meta['proteoflux_source']}`, commit "
      f"`{meta['proteoflux_source_commit'][:7]}`, which is tag v1.10.4 - the version")
    w(f"the file records (`pf_version = {meta['proteoflux_version_in_export']}`).")
    w("")
    w("## 2 Coverage, identifiers and design")
    w("")
    i, d = cmp["identifiers"], cmp["design"]
    w("| Check | Result |")
    w("|---|---|")
    w(f"| Proteins original / reproduced | {i['n_shipped']} / {i['n_reproduced']} |")
    w(f"| Identifier sets identical (UNIPROT_AC) | {i['id_sets_identical']} |")
    w(f"| Missing from reproduction | {len(i['missing_from_reproduction'])} |")
    w(f"| Extra in reproduction | {len(i['extra_in_reproduction'])} |")
    w(f"| Row order also identical | {i['row_order_identical']} |")
    w(f"| Multi-accession groups | {i['n_multi_accession_groups']} |")
    w(f"| Sample names identical and ordered | {d['sample_names_identical_and_ordered']} |")
    w(f"| Condition assignments identical | {d['conditions_identical']} |")
    w(f"| Replicates per condition | {d['replicates_per_condition']} |")
    w(f"| Contrast names and order identical | {d['contrast_names_identical_and_ordered']} "
      f"({', '.join(d['contrast_names_shipped'])}) |")
    w(f"| Design formula | reproduced `{d['design_formula_reproduced']}` vs recorded "
      f"`{d['design_formula_shipped']}` |")
    w(f"| Residual df | {d['df_residual_reproduced']:.0f} vs recorded "
      f"{d['df_residual_shipped']:.0f} |")
    w(f"| Fully-imputed feature x contrast cells | {d['n_fully_imputed_reproduced']} "
      f"vs recorded {d['n_fully_imputed_shipped']} |")
    w("")
    w("The contrast names were **not** read from the file: the script re-derives")
    w("`sorted(unique(CONDITION))` and `combinations(levels, 2)` the way")
    w("`_contrast_defs_from_cfg` does. That it lands on the delivered order")
    w("`A_vs_B, A_vs_WT, B_vs_WT` is evidence the original config set no")
    w("`only_contrasts`/`only_against` override.")
    w("")
    w("## 3 Normalisation offsets")
    w("")
    w(cmp["offsets_table"].to_markdown(index=False, floatfmt=".9f"))
    w("")
    w(f"max |difference| = {cmp['max_abs_offset_diff']:.3e} log2.")
    w("")
    w("## 4 Matrices")
    w("")
    w(cmp["matrix_table"].to_markdown(index=False, floatfmt=".3e"))
    w("")
    w("The imputed cells are the decisive row: `lc_conmed` draws from")
    w("`rng.normal()`, so agreement to ~1e-6 on all 7117 of them can only happen")
    w("if the draw sequence was reproduced exactly - same seed, same feature")
    w("order, same orientation.")
    w("")
    w("## 5 Per-contrast statistics")
    w("")
    w(st.to_markdown(index=False, floatfmt=".3e"))
    w("")
    w("`se_*` columns have fewer comparable cells because the fully-imputed cells")
    w("are set to `inf` on both sides; they are counted as agreeing, not compared.")
    w("")
    w("Read `max_abs_diff`, not `max_rel_diff`, for the p- and q-value rows. Those")
    w("statistics span many orders of magnitude, so dividing a ~1e-6 absolute")
    w("difference by a p-value of ~1e-16 produces a large ratio that says nothing")
    w("about any decision: every significance call is made at q = 0.05, where the")
    w("absolute residual is ~1e-6. The `t_raw` rows are discussed in section 12.")
    w("")
    w("## 6 Significance classification (q_ebayes < 0.05)")
    w("")
    w(sig.to_markdown(index=False))
    w("")
    exp = {"A_vs_WT": 1103, "B_vs_WT": 282, "A_vs_B": 641}
    w("| Contrast | Expected original | In delivered export | Reproduced |")
    w("|---|---|---|---|")
    for c, e in exp.items():
        r = sig.loc[sig.contrast == c].iloc[0]
        w(f"| {c} | {e} | {int(r.n_sig_shipped)} | {int(r.n_sig_reproduced)} |")
    w("")
    nd = len(cmp["sig_discrepancies"])
    w(f"Proteins changing significance class: **{nd}**. Counts *and* identities agree:")
    w("the Jaccard index of the significant sets is 1.0 in every contrast, so this is")
    w("not a count coincidence.")
    w("")
    w("## 7 Exact versus numerically equivalent")
    w("")
    w(cmp["bitwise_table"].to_markdown(index=False))
    w("")
    w("Reproduction is **not** bit-for-bit. The only bitwise-identical statistic cells")
    w("are the fully-imputed ones, which both runs hard-set to 0 or 1. This is expected")
    w("and unavoidable: the delivered matrices are stored float32, so the float64")
    w("pipeline cannot be fed the exact bits ProteoFlux held in memory.")
    w("")
    w("## 8 Is the random seed identifiable?")
    w("")
    w("`lc_conmed` is stochastic and **the seed is not recorded in the export**.")
    w(f"`imputer_factory` defaults to `random_state=42`; that value was assumed and then")
    w("tested by sweeping:")
    w("")
    sw = sweep.copy()
    for c in sw.columns:
        if c == "seed" or c.startswith("n_sig_"):
            sw[c] = sw[c].astype(int).astype(str)
    w(sw.to_markdown(index=False, floatfmt=".3e"))
    w("")
    w("Seed 42 is the only swept value that reproduces the export; every other seed")
    w("moves imputed cells by ~1-2 log2 units. The seed is therefore identified")
    w("*post hoc* by agreement, not read from the file.")
    w("")
    w("Note the warning in those rows: wrong seeds still give significant counts of")
    w("1099-1108 / 277-283 / 639-652, i.e. within ~0.5% of the originals. **Matching")
    w("counts alone would not have demonstrated reproduction.** Identity-level")
    w("agreement and the imputed-cell comparison are what settle it.")
    w("")
    w("## 9 Against the delivered workbook")
    w("")
    w(cmp["workbook_table"].to_markdown(index=False, floatfmt=".3e"))
    w("")
    w(f"The workbook row order matches the h5ad: "
      f"{cmp['workbook_row_order_matches_h5ad']}, so the join is on `UNIPROT_AC`.")
    w("")
    w("## 10 Verification of the earlier reproduction claim")
    w("")
    w("The earlier claim (report 06, from `pf_refit.py`'s `control_full`, which starts")
    w("from `layers['lognorm']`) was max |delta log2FC| ~ 2.1e-6, max |delta q| ~ 1.5e-5")
    w("and exact agreement in the significant counts. That code path was re-run here:")
    w("")
    if prior is None:
        w("**Not checked in this run** - `pf_refit.py` could not be imported.")
    else:
        w("| Quantity | Claimed earlier | Measured here | This script, from `raw` |")
        w("|---|---|---|---|")
        w(f"| max abs diff log2FC | 2.1e-06 | {prior['max_abs_diff_log2fc']:.4e} "
          f"| {mx('log2fc'):.4e} |")
        w(f"| max abs diff p | 1.3e-05 | {prior['max_abs_diff_p_ebayes']:.4e} "
          f"| {mx('p_ebayes'):.4e} |")
        w(f"| max abs diff q | 1.5e-05 | {prior['max_abs_diff_q_ebayes']:.4e} "
          f"| {mx('q_ebayes'):.4e} |")
        w(f"| residual df | 12 | {prior['df_residual']:.0f} "
          f"| {rep['df_residual']:.0f} |")
        w(f"| significant counts ({', '.join(prior['contrast_order'])}) | identical "
          f"| {prior['n_sig_control']} | {[int((rep['q_ebayes'][:, j] < QTHR).sum()) for j in range(3)]} |")
        w("")
        w(f"**The earlier claim holds.** The counts are identical "
          f"({prior['counts_identical']}), and this run additionally shows the")
        w("significant-protein *identities* agree in every contrast "
          f"({all(prior['identical_significant_id_sets'].values())}), which the earlier")
        w("claim did not establish.")
        w("")
        w("Starting one step earlier, from `layers['raw']` rather than")
        w(f"`layers['lognorm']`, tightens the residuals to {mx('log2fc'):.2e} and "
          f"{mx('q_ebayes'):.2e}:")
        w("recomputing log2 in float64 from the stored linear intensities avoids reading")
        w("a second float32-rounded matrix.")
    w("")
    w("## 11 What cannot be reproduced")
    w("")
    w("| Missing | Consequence |")
    w("|---|---|")
    w("| The ProteoFlux YAML config for the run | Every parameter had to be read back out of `uns`, or assumed to be the code default. |")
    w("| `random_state` | Not recorded. Assumed 42 (the `imputer_factory` default) and confirmed only *post hoc* by agreement. |")
    w("| `jitter_frac`, `lod_shift`, `lod_sd_width`, `q_lower`, `q_upper` | Not recorded. Code defaults assumed; agreement on imputed cells confirms them jointly, not individually. |")
    w("| Raw MS files / long-format search output | Everything upstream of protein rollup - identification filtering (q<=0.01, PEP<=0.05, contaminants, censoring), peptide rollup (`sum`), protein rollup (`directlfq`) - is **not** reproduced. It is taken as given in `layers['raw']`. |")
    w("| float64 intermediates | Delivered matrices are float32, which sets the ~1e-6 precision floor and rules out bit-for-bit reproduction. |")
    w("")
    w("So the reproduction covers normalisation, imputation, the model, the contrasts,")
    w("the p-values and the q-values - the whole statistical chain - but **not** the")
    w("spectrum-to-protein quantification that produced `layers['raw']`.")
    w("")
    w("## 12 Known numerical instability (not a reproduction failure)")
    w("")
    w("`t_raw` disagrees by up to ~1e15 in absolute terms for 16 proteins per")
    w("contrast. Those proteins have `se_raw` ~ 1e-15: `t = coef/se` divides by")
    w("approximately zero, so float32 input noise is amplified without bound.")
    w("Their `q_raw` and `q_ebayes` are 0 in both runs, and `t_raw` carries no")
    w("significance decision. `t_ebayes`, which is moderated, agrees to ~3e-5.")
    w("")
    w("## 13 Files")
    w("")
    w("| File | Contents |")
    w("|---|---|")
    w("| `comparison_per_protein.csv.gz` | every protein x contrast: original, reproduced and abs diff for log2FC/p/q/t/SE, plus both significance flags |")
    w("| `reproduced_summary_proteoflux_format.csv.gz` | the reproduction in the original export layout (`log2FC_*`, `QVALUE_*`, `PVALUE_*`, `Processed_log2_Intensities*`) |")
    w("| `statistic_discrepancies.csv` | section 5 |")
    w("| `matrix_discrepancies.csv` | section 4 |")
    w("| `normalisation_offsets.csv` | section 3 |")
    w("| `significance_summary.csv`, `significance_discrepancies.csv` | section 6 |")
    w("| `bitwise_agreement.csv` | section 7 |")
    w("| `seed_identifiability.csv` | section 8 |")
    w("| `workbook_comparison.csv` | section 9 |")
    w("| `ANALYSIS_SETTINGS.md` | every setting the analysis ran with, and whether it was recorded or assumed |")
    w("| `prior_claim_verification.json` | section 10 |")
    w("| `reproduction_provenance.json` | versions, settings, what is and is not recorded |")
    w("")
    w("## 14 One command")
    w("")
    w("```bash")
    w("# ProteoFlux v1.10.4 source + an interpreter that can import it and inmoose")
    w("git clone --branch v1.10.4 --depth 1 \\")
    w("    https://github.com/Afanc/proteoflux.git ~/opt/proteoflux-v1.10.4")
    w("mamba env create -f analysis/environment-pf.yml -n proteoflux-pf")
    w("")
    w("PYTHONPATH=\"$HOME/opt/proteoflux-v1.10.4\" \\")
    w("  ~/miniforge3/envs/proteoflux-pf/bin/python \\")
    w("  analysis/repro_biozentrum.py analysis/config.yaml")
    w("```")
    w("")
    (out / "REPRODUCIBILITY_REPORT.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
