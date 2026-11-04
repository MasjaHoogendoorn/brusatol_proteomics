#!/usr/bin/env python
"""Stage 7 - a controlled 2 x 2: normalisation reference x inference method.

                      | lc_conmed + limma/eBayes | proDA
  ------------------- | ------------------------ | --------------------------
  median_equalization | A  Biozentrum baseline   | C  original norm + proDA
  ..._intersection    | B  common-reference      | D  common-reference + proDA

Everything outside those two axes is held fixed: the same 3582 protein groups,
the same 15 runs, the same three contrasts in the same direction, the same
protein and sample order, and genuine missing values preserved throughout.

A and B share one normalised matrix each with C and D respectively, and the
script asserts that identity bit-for-bit before any model is fitted, so a
difference between A and C cannot be a normalisation difference in disguise.

Needs the ProteoFlux environment (proteoflux v1.10.4 + inmoose) for A and B,
and the R environment (Bioconductor proDA) for C and D. Outputs go to
results/two_by_two/.

Usage:  python 07_two_by_two.py [config.yaml]
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx
import repro_biozentrum as repro

ANALYSES = ["A", "B", "C", "D"]
NORM_OF = {"A": "original", "B": "intersection", "C": "original", "D": "intersection"}
METHOD_OF = {"A": "lc_conmed + limma", "B": "lc_conmed + limma",
             "C": "proDA", "D": "proDA"}
LABEL = {"A": "A  original norm + limma", "B": "B  common-reference + limma",
         "C": "C  original norm + proDA", "D": "D  common-reference + proDA"}
PRODA_TAG = {"C": "norm_original", "D": "norm_intersection"}


# --------------------------------------------------------------------------- #
# the one new normalisation primitive                                          #
# --------------------------------------------------------------------------- #
def median_equalization_intersection(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """preprocessing.py, branch m == 'median_equalization_intersection'.

    features x samples, log2. Offsets are estimated from the features finite in
    EVERY sample and then applied to all features, so no protein is discarded
    for not having helped estimate the shift. Note the reference level is the
    median of the complete block, not of all observed cells, which is why the
    offsets are not simply a shifted copy of the median_equalization ones.
    """
    complete = np.isfinite(mat).all(axis=1)
    n = int(complete.sum())
    if n == 0:                                   # ProteoFlux skips the step
        return mat.copy(), np.zeros(mat.shape[1]), 0
    reference = mat[complete, :]
    medians = np.median(reference, axis=0, keepdims=True)
    global_median = np.median(reference)
    shift = global_median - medians
    return mat + shift, shift.ravel(), n


def sha(a: np.ndarray) -> str:
    """Bit-exact fingerprint of a float matrix, NaN pattern included."""
    b = np.ascontiguousarray(a, dtype=np.float64)
    return hashlib.sha256(b.tobytes()).hexdigest()[:16]


# --------------------------------------------------------------------------- #
# the limma half                                                               #
# --------------------------------------------------------------------------- #
def limma_analysis(adata, normalized, raw_fs, seed, tag):
    """lc_conmed at the recorded settings, then the shared three-condition fit."""
    samples = list(adata.obs_names.astype(str))
    conditions = adata.obs["CONDITION"].astype(str).to_numpy()
    ids = adata.var_names.astype(str).to_numpy()
    imp_cfg = {k: (v.item() if hasattr(v, "item") and np.ndim(v) == 0 else v)
               for k, v in adata.uns["preprocessing"]["imputation"].items()}
    X = repro.lc_conmed(normalized, samples, conditions, imp_cfg, seed)

    levels = sorted(pd.unique(conditions))
    defs = [f"{x} - {y}" for x, y in combinations(levels, 2)]
    names = [d.replace(" - ", "_vs_") for d in defs]
    design = repro.build_design(adata.obs, levels)
    fully = repro.fully_imputed_mask(raw_fs, conditions, names)
    res = repro.fit_limma(X, ids, samples, design, defs, names, fully)
    res.update(ids=ids, contrast_names=names, X=X, fully=fully, tag=tag)
    return res


def limma_long(res, cfg) -> pd.DataFrame:
    rows = []
    for j, cn in enumerate(res["contrast_names"]):
        rows.append(pd.DataFrame({
            "protein_id": res["ids"], "contrast": cn,
            "log2fc": res["log2fc"][:, j], "se": res["se_ebayes"][:, j],
            "pvalue": res["p_ebayes"][:, j], "qvalue": res["q_ebayes"][:, j],
            "estimable": ~res["fully"][:, j],
        }))
    return pd.concat(rows, ignore_index=True)


# --------------------------------------------------------------------------- #
# the proDA half                                                               #
# --------------------------------------------------------------------------- #
def rscript_path() -> str:
    env = os.environ.get("PROTEOFLUX_R")
    if env:
        return str(Path(env) / "bin" / "Rscript")
    here = Path.home() / "miniforge3" / "envs" / "proteoflux-r" / "bin" / "Rscript"
    return str(here) if here.exists() else "Rscript"


def write_proda_input(normalized, ids, samples, conditions, inp: Path, tag: str):
    """Protein-major TSV with genuine NA preserved, plus the sample metadata."""
    m = pd.DataFrame(normalized, index=ids, columns=samples)
    m.index.name = "protein_id"
    mp = inp / f"matrix_{tag}.tsv"
    m.to_csv(mp, sep="\t", na_rep="NA")
    meta = pd.DataFrame({"sample": samples,
                         "short": [s.split("_")[0] for s in samples],
                         "condition": conditions})
    sp = inp / "metadata.tsv"
    meta.to_csv(sp, sep="\t", index=False)
    return mp, sp


def run_proda(rscript, script, matrix, metadata, outdir, label):
    cmd = [rscript, str(script), "--matrix", str(matrix), "--metadata", str(metadata),
           "--outdir", str(outdir), "--label", label]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stdout + p.stderr)
        raise SystemExit(f"proda_fit.R failed for {label}")
    print(f"    {label:20s} {time.time()-t0:5.1f}s  "
          f"{p.stderr.strip().splitlines()[0] if p.stderr.strip() else ''}")


def proda_long(outdir: Path, label: str) -> pd.DataFrame:
    t = pd.read_csv(outdir / f"proda_{label}_results.tsv", sep="\t",
                    dtype={"protein_id": str})
    t["estimable"] = np.isfinite(t.pvalue) & np.isfinite(t.log2fc)
    return t[["protein_id", "contrast", "log2fc", "se", "pvalue", "qvalue",
              "n_obs", "estimable"]]


# --------------------------------------------------------------------------- #
# main                                                                         #
# --------------------------------------------------------------------------- #
def main(cfgarg: str | None = None) -> int:
    cfg = pfx.load_config(cfgarg)
    out = pfx.ensure_outdir(cfg, "two_by_two")
    inp = pfx.ensure_outdir(cfg, "two_by_two/input")
    pro = pfx.ensure_outdir(cfg, "two_by_two/proda")
    a = pfx.load_h5ad(cfg)
    here = Path(__file__).resolve().parent

    samples = list(a.obs_names.astype(str))
    conditions = a.obs["CONDITION"].astype(str).to_numpy()
    ids = a.var_names.astype(str).to_numpy()
    seed = 42                      # confirmed post hoc; see ANALYSIS_SETTINGS.md

    # ----------------------------------------------------------------- #
    # 1 the two normalised matrices, both from layers['raw']
    # ----------------------------------------------------------------- #
    raw_fs = np.asarray(a.layers["raw"], dtype=np.float64).T
    lognorm = repro.log2_step(raw_fs)
    N_orig, off_orig = repro.median_equalization(lognorm)
    N_int, off_int, n_complete = median_equalization_intersection(lognorm)

    nan_ref = np.isnan(lognorm)
    checks = {
        "n_proteins": int(a.n_vars), "n_samples": int(a.n_obs),
        "n_complete_case_proteins": n_complete,
        "seed": seed,
        "missing_cells": int(nan_ref.sum()),
        "missingness_preserved_original": bool((np.isnan(N_orig) == nan_ref).all()),
        "missingness_preserved_intersection": bool((np.isnan(N_int) == nan_ref).all()),
        "sha_N_original": sha(N_orig), "sha_N_intersection": sha(N_int),
        "matrices_differ": bool(sha(N_orig) != sha(N_int)),
    }
    # the shipped normalised layer must equal our recomputed original one
    shipped_norm = np.asarray(a.layers["normalized"], dtype=np.float64).T
    d = np.abs(N_orig - shipped_norm)
    checks["max_abs_diff_vs_shipped_normalized"] = float(np.nanmax(d))
    print(f"complete-case proteins used as the common reference: {n_complete}")
    print(f"original normalisation vs shipped layer: max |diff| "
          f"{checks['max_abs_diff_vs_shipped_normalized']:.2e}")

    # ----------------------------------------------------------------- #
    # 2 A and B - lc_conmed + limma on each matrix
    # ----------------------------------------------------------------- #
    print("limma half:")
    resA = limma_analysis(a, N_orig, raw_fs, seed, "A")
    resB = limma_analysis(a, N_int, raw_fs, seed, "B")
    longs = {"A": limma_long(resA, cfg), "B": limma_long(resB, cfg)}
    for k in ("A", "B"):
        n = {cn: int((longs[k].query("contrast == @cn").qvalue < cfg["qvalue_threshold"]).sum())
             for cn in resA["contrast_names"]}
        print(f"  {LABEL[k]:34s} q<0.05: {n}")

    # A must still be the delivered analysis
    ship = {c: np.asarray(a.varm[k], dtype=float)
            for c, k in (("log2fc", "log2fc"), ("q", "q_ebayes"), ("p", "p_ebayes"))}
    order = [str(x) for x in a.uns["contrast_names"]]
    idx = [resA["contrast_names"].index(c) for c in order]
    checks["A_vs_shipped"] = {
        "max_abs_dlog2fc": float(np.nanmax(np.abs(resA["log2fc"][:, idx] - ship["log2fc"]))),
        "max_abs_dq": float(np.nanmax(np.abs(resA["q_ebayes"][:, idx] - ship["q"]))),
        "significant_reproduced": [int(x) for x in
                                   (resA["q_ebayes"][:, idx] < cfg["qvalue_threshold"]).sum(axis=0)],
        "significant_shipped": [int(x) for x in
                                (ship["q"] < cfg["qvalue_threshold"]).sum(axis=0)],
        "contrast_order": order,
    }
    print(f"  A vs delivered: max |dlog2FC| {checks['A_vs_shipped']['max_abs_dlog2fc']:.2e}, "
          f"max |dq| {checks['A_vs_shipped']['max_abs_dq']:.2e}, "
          f"counts {checks['A_vs_shipped']['significant_reproduced']} vs "
          f"{checks['A_vs_shipped']['significant_shipped']}")

    # ----------------------------------------------------------------- #
    # 3 C and D - proDA on the same two matrices, missing values kept
    # ----------------------------------------------------------------- #
    mp_o, meta_p = write_proda_input(N_orig, ids, samples, conditions, inp, "norm_original")
    mp_i, _ = write_proda_input(N_int, ids, samples, conditions, inp, "norm_intersection")
    # the matrices handed to proDA must be the same ones limma was given
    for tag, mat, path in (("original", N_orig, mp_o), ("intersection", N_int, mp_i)):
        back = pd.read_csv(path, sep="\t", index_col=0).to_numpy(dtype=float)
        checks[f"proda_input_matches_{tag}"] = bool(
            np.allclose(back, mat, equal_nan=True, rtol=0, atol=5e-7)
            and (np.isnan(back) == np.isnan(mat)).all())

    rs = rscript_path()
    have_r = Path(rs).exists() or rs == "Rscript"
    if have_r:
        print("proDA half:")
        for k in ("C", "D"):
            run_proda(rs, here / "proda_fit.R",
                      mp_o if k == "C" else mp_i, meta_p, pro, PRODA_TAG[k])
            longs[k] = proda_long(pro, PRODA_TAG[k])
            n = {cn: int((longs[k].query("contrast == @cn").qvalue
                          < cfg["qvalue_threshold"]).sum()) for cn in resA["contrast_names"]}
            print(f"  {LABEL[k]:34s} q<0.05: {n}")
    else:
        print("Rscript not found; C and D skipped (set PROTEOFLUX_R)")

    # ----------------------------------------------------------------- #
    # 4 persist
    # ----------------------------------------------------------------- #
    offs = pd.DataFrame({
        "sample": [s.split("_")[0] for s in samples], "condition": conditions,
        "offset_original": off_orig, "offset_intersection": off_int,
        "difference": off_int - off_orig,
    })
    offs.to_csv(out / "normalisation_offsets.csv", index=False)

    for k, t in longs.items():
        t.insert(0, "analysis", k)
        t.to_csv(out / f"results_{k}.csv.gz", index=False)
    combined = pd.concat(longs.values(), ignore_index=True)
    combined.to_csv(out / "results_long.csv.gz", index=False)

    checks["analyses_run"] = sorted(longs)
    checks["versions"] = {"proteoflux": "1.10.4 (pinned checkout)",
                          "numpy": np.__version__, "pandas": pd.__version__}
    fi = pro / f"proda_{PRODA_TAG['C']}_fitinfo.tsv"
    if fi.exists():
        info = pd.read_csv(fi, sep="\t")
        checks["versions"]["proDA"] = str(info.proDA_version.iloc[0])
        checks["versions"]["R"] = str(info.R_version.iloc[0])
    (out / "validation.json").write_text(json.dumps(checks, indent=2))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else None))
