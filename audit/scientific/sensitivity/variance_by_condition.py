#!/usr/bin/env python
"""Within-condition variance on the 2117 complete-case proteins (observed values
only, no model): tests the equal-variance assumption behind pooling all three
conditions in one proDA fit. Writes variance_by_condition.csv."""
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; RES = HERE.parents[2] / "results"
meta = pd.read_csv(RES / "two_by_two/input/metadata.tsv", sep="\t", dtype=str)
rows = []
for norm in ("all", "cc"):
    X = pd.read_csv(RES / f"two_by_two/input/matrix_{norm}.tsv", sep="\t", index_col=0)
    X = X[X.notna().all(axis=1)]
    for drop in (None, "008"):
        for c in ("WT", "A", "B"):
            cols = [s for s, k, cc in zip(meta["sample"], meta["short"], meta.condition) if cc == c and k != drop]
            v = X[cols].var(axis=1, ddof=1)
            rows.append(dict(normalisation=norm, run_008=("dropped" if drop else "kept"), condition=c,
                             n_runs=len(cols), n_proteins=len(X), median_variance=round(v.median(), 4),
                             mean_variance=round(v.mean(), 4)))
d = pd.DataFrame(rows); d.to_csv(HERE / "variance_by_condition.csv", index=False)
print(d.to_string(index=False))

# leave-one-run-out within each condition: is the WT excess one run?
lo = []
for norm in ("all", "cc"):
    X = pd.read_csv(RES / f"two_by_two/input/matrix_{norm}.tsv", sep="\t", index_col=0)
    X = X[X.notna().all(axis=1)]
    for c in ("WT", "A", "B"):
        runs = [s for s, cc in zip(meta["sample"], meta.condition) if cc == c]
        for r in runs:
            v = X[[s for s in runs if s != r]].var(axis=1, ddof=1)
            lo.append(dict(normalisation=norm, condition=c, run_left_out=r[:3], median_variance=round(v.median(), 4)))
lo = pd.DataFrame(lo); lo.to_csv(HERE / "variance_leave_one_run_out.csv", index=False)
print(lo.pivot_table(index=["condition", "run_left_out"], columns="normalisation", values="median_variance").to_string())
