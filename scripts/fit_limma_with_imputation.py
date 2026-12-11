#!/usr/bin/env python
"""Re-run the Biozentrum's statistical analysis (limma with imputation) under both median
normalisations. Used only in the methodological evaluation.

The steps are those of ProteoFlux 1.10.4, the software the Biozentrum used, and call
ProteoFlux's own code: log2, median normalisation, `lc_conmed` imputation with the settings
stored in the result file (seed 42), one limma/eBayes model of WT, A and B, and
Benjamini-Hochberg adjustment within each comparison. A comparison in which the protein is
measured in no run of either condition is set to log2 fold change 0 and q = 1, as in
ProteoFlux (estimable = False).

Needs ProteoFlux 1.10.4 and inmoose (envs/environment-limma.yml):
    PYTHONPATH=/path/to/proteoflux-v1.10.4 python scripts/fit_limma_with_imputation.py [--to DIR]

Writes limma_with_imputation_all_proteins.csv.gz and limma_with_imputation_common_reference.csv.gz
to output/statistics/ (or DIR). With all-proteins normalisation the result matches the
Biozentrum's result file (largest differences 1.4e-6 in log2 fold change and 5.9e-6 in q when
the stored files were made); the script checks this.
"""
from __future__ import annotations

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
from inmoose import limma as imo
from proteoflux.analysis.stats_ops import bh_qvalues
from proteoflux.workflow.imputer_factory import get_imputer

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ns001 import config as C, inputs, normalisation as N  # noqa: E402

SEED = 42   # the Biozentrum's imputation seed (identified by reproducing their result)


def impute(m: np.ndarray, samples, conditions, settings) -> np.ndarray:
    """ProteoFlux's lc_conmed imputer on a proteins x runs block (the orientation matters:
    the imputer is random and draws in this order)."""
    kw = dict(settings, random_state=SEED)
    imputer = get_imputer(**kw, condition_map=pd.DataFrame({"Sample": samples, "CONDITION": conditions}),
                          sample_index=samples)
    return imputer.fit_transform(m)


def fit(x: np.ndarray, ids, samples, conditions, measured: np.ndarray) -> pd.DataFrame:
    """One limma/eBayes model of the three conditions (ProteoFlux limma_pipeline)."""
    levels = sorted(set(conditions))
    obs = pd.DataFrame({lv: (conditions == lv).astype(float) for lv in levels})
    design = patsy.dmatrix("0 + " + " + ".join(levels), obs, return_type="dataframe")
    defs = [f"{a} - {b}" for a, b in combinations(levels, 2)]
    names = [d.replace(" - ", "_vs_") for d in defs]
    contrasts = imo.makeContrasts(defs, levels=design)
    contrasts.columns = names
    f = imo.lmFit(pd.DataFrame(x, index=ids, columns=samples), design=design)
    contrasts.index = f.coefficients.columns
    f = imo.contrasts_fit(f, contrasts=contrasts)
    with np.errstate(divide="ignore", invalid="ignore"):
        e = imo.eBayes(f)
    coef = f.coefficients.to_numpy(float).copy()
    se = f.stdev_unscaled.to_numpy(float) * np.sqrt(e.s2_post.to_numpy()[:, None])
    p = e.p_value.to_numpy(float).copy()
    rows = []
    for j, cn in enumerate(names):
        a, b = cn.split("_vs_")
        none = ~measured[:, conditions == a].any(axis=1) & ~measured[:, conditions == b].any(axis=1)
        pj = np.where(none, 1.0, p[:, j])
        q = np.asarray(bh_qvalues(pj[:, None]), float).ravel()
        rows.append(pd.DataFrame({"protein_id": ids, "contrast": cn, "log2fc": np.where(none, 0.0, coef[:, j]),
                                  "se": np.where(none, np.inf, se[:, j]), "pvalue": pj,
                                  "qvalue": np.where(none, 1.0, q), "estimable": ~none}))
    return pd.concat(rows, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--to", type=Path, default=C.STATISTICS)
    out = ap.parse_args().to.resolve()
    out.mkdir(parents=True, exist_ok=True)
    a = inputs.h5ad()
    settings = {k: (v.item() if hasattr(v, "item") else v) for k, v in a.uns["preprocessing"]["imputation"].items()}
    meta = inputs.metadata()
    samples, conditions = meta["sample"].tolist(), meta.condition.to_numpy()
    lg = N.log2(inputs.raw())[samples]
    ids = lg.index.to_numpy()
    measured = lg.notna().to_numpy()
    for name, (norm, *_) in (("all_proteins", N.all_proteins_median(lg)),
                             ("common_reference", N.common_reference_median(lg))):
        x = impute(norm.to_numpy(), samples, conditions, settings)
        res = fit(x, ids, samples, conditions, measured)
        if name == "all_proteins":   # must match the Biozentrum's result file
            names = [str(c) for c in a.uns["contrast_names"]]
            for j, cn in enumerate(names):
                r = res[res.contrast == cn].set_index("protein_id").reindex(a.var_names.astype(str))
                dfc = np.nanmax(np.abs(r.log2fc.to_numpy() - np.asarray(a.varm["log2fc"])[:, j]))
                dq = np.nanmax(np.abs(r.qvalue.to_numpy() - np.asarray(a.varm["q_ebayes"])[:, j]))
                print(f"{cn}: largest difference from the Biozentrum file: log2FC {dfc:.1e}, q {dq:.1e}")
                assert dfc < 1e-4 and dq < 1e-4
        res.to_csv(out / f"limma_with_imputation_{name}.csv.gz", index=False)
        print(f"wrote {out / f'limma_with_imputation_{name}.csv.gz'}")


if __name__ == "__main__":
    main()
