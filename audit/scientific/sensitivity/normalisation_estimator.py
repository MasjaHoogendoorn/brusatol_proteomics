#!/usr/bin/env python
"""Compare ProteoFlux median_equalization_intersection (the project's `cc`
normalisation, as stored in results/two_by_two/input/matrix_cc.tsv) with
proDA::median_normalization(spike_in_rows = the same complete-case proteins).
Reads the h5ad and existing matrices read-only; normalises nothing in place.
Only differences between samples matter for fold changes, so shifts are compared
after centring each estimator's shifts on their mean."""
import subprocess, tempfile, sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RS = Path.home() / "miniforge3/envs/proteoflux-r/bin/Rscript"
a = ad.read_h5ad(ROOT / "20261014-145614_NS001_proteoflux_results.h5ad", backed="r")
L = pd.DataFrame(np.asarray(a.layers["lognorm"], dtype=float), index=a.obs_names, columns=a.var_names).T
cc = pd.read_csv(ROOT / "results/two_by_two/input/matrix_cc.tsv", sep="\t", index_col=0)
cc.columns = [c for c in cc.columns]
L.columns = [str(c) for c in L.columns]
assert list(L.columns) == list(cc.columns), (L.columns[:3], cc.columns[:3])
L = L.loc[cc.index]
complete = L.notna().all(axis=1)
# shift ProteoFlux applied (cc - lognorm, constant per column on observed cells)
pf = (cc - L).median(axis=0)
assert ((cc - L).sub(pf, axis=1).abs().max().max()) < 1e-4
with tempfile.TemporaryDirectory() as td:
    p = Path(td) / "lognorm.tsv"; o = Path(td) / "off.tsv"
    L.reset_index().rename(columns={"index": "protein_id"}).to_csv(p, sep="\t", index=False, na_rep="NA")
    subprocess.run([str(RS), str(HERE / "normalisation_estimator.R"), str(p), str(o)], check=True)
    pr = pd.read_csv(o, sep="\t").set_index("sample").proda_shift
cond = pd.read_csv(ROOT / "results/two_by_two/input/metadata.tsv", sep="\t").set_index("sample").condition
t = pd.DataFrame({"condition": cond, "proteoflux_cc_shift": pf, "proda_spikein_shift": pr})
t["proteoflux_centred"] = t.proteoflux_cc_shift - t.proteoflux_cc_shift.mean()
t["proda_centred"] = t.proda_spikein_shift - t.proda_spikein_shift.mean()
t["difference"] = t.proda_centred - t.proteoflux_centred
t["n_reference"] = int(complete.sum())
t.round(5).to_csv(HERE / "normalisation_estimator_offsets.csv")
g = t.groupby("condition").difference.mean()
fc = pd.Series({"A_vs_WT": g["A"] - g["WT"], "B_vs_WT": g["B"] - g["WT"], "A_vs_B": g["A"] - g["B"]})
# exact for every protein: an additive per-sample shift changes a condition mean
# of fully observed proteins by the mean shift of its runs
summ = pd.DataFrame({"contrast": fc.index, "log2fc_shift_fully_observed_proteins": fc.values.round(4)})
summ["max_abs_sample_difference"] = round(t.difference.abs().max(), 4)
summ["sd_sample_difference"] = round(t.difference.std(), 4)
summ.to_csv(HERE / "normalisation_estimator_summary.csv", index=False)
print(t.round(3).to_string()); print(summ.to_string(index=False))
