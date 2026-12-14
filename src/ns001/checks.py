"""Checks that the numbers written in the notebook's text still match the data.
The notebook calls verify() once; it is silent when everything matches and stops with an
error naming the number that no longer matches. Nothing here changes any result."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C, inputs
from .results import RESULT_LABELS, counts, exclusion_rules_matched, result_table, runs_measured


def _first(ids):
    return sorted(g.split(";")[0] for g in ids)


def verify(d) -> None:
    from . import figures as F
    assert C.NORMALISATION == "common_reference"
    r = d.results
    x = r.set_index(["protein_id", "comparison"])

    # ---- 02, Figure 1: coverage and quality (input data)
    assert len(d.proteins) == 3582 and int(d.complete.sum()) == 2117
    per_run = d.detected.sum()
    assert {c: round(per_run[d.runs(c)].mean()) for c in C.CONDITIONS} == {"WT": 3266, "A": 2790, "B": 3267}
    assert d.run_of[per_run.idxmin()] == "008" and per_run.min() == 2195
    _, f1 = F.figure1(d)
    assert f1["proteins_per_decile"] == [358, 359]
    assert {c: round(v) for c, v in f1["measured_share_lowest_decile"].items()} == {"WT": 59, "A": 22, "B": 54}
    assert all(v == 100 for v in f1["measured_share_highest_decile"].values())
    assert [round(f1["run_difference_median"][f"within {c}"], 2) for c in C.CONDITIONS] == [0.87, 0.45, 0.32]
    md = pd.Series(f1["mean_difference_per_run"])
    assert (round(md["001"], 2), round(md["002"], 2)) == (0.85, 1.05)
    rest = md.drop(["001", "002"])
    assert (round(rest.min(), 2), round(rest.max(), 2)) == (0.44, 0.64)
    fx = r[r.comparison == "A vs WT"].set_index("protein_id").log2fc
    fy = r[r.comparison == "B vs WT"].set_index("protein_id").log2fc.reindex(fx.index)

    # ---- 03.1, Figure 2: sample profiles under both normalisations
    shifts = pd.read_csv(C.STATISTICS / "normalisation_shifts.csv").set_index("sample")
    diff = (shifts.shift_common_reference - shifts.shift_all_proteins).rename(index=d.run_of)
    assert (round(diff["008"], 2), round(diff["010"], 2)) == (1.04, 0.54)
    assert diff[[d.run_of[s] for s in d.runs("WT") + d.runs("B")]].abs().max() <= 0.2
    _, f2 = F.figure2(d)
    ri, ra, rc = (pd.Series(f2[f"reference_median_{k}"]) for k in ("input", "all_proteins", "common_reference"))
    assert (round(ri.min(), 1), ri.idxmin(), round(ri.max(), 1), ri.idxmax()) == (15.9, "008", 19.5, "003")
    assert (round(ra.min(), 1), ra.idxmin(), round(ra.max(), 1)) == (17.7, "008", 19.0)
    assert list(ra.sort_values().index[:2]) == ["008", "010"]
    assert np.allclose(rc, rc.iloc[0]) and round(rc.iloc[0], 1) == 18.8
    a_ = d.norm["all_proteins"].loc[d.complete, d.samples]; c_ = d.norm["common_reference"].loc[d.complete, d.samples]
    assert np.allclose((a_ - c_).std(), 0)              # the two PCA inputs differ only by one constant per run
    run = lambda idx: [d.run_of[s] for s in idx]
    sa, va, n = F.pca(d, "all_proteins")
    sc, vc, n2 = F.pca(d, "common_reference")
    assert n == n2 == 2117
    assert [round(float(v) * 100) for v in va[:2]] == [44, 26] and [round(float(v) * 100) for v in vc[:2]] == [44, 24]
    assert run(sa[0].abs().sort_values(ascending=False).index[:2]) == ["008", "010"]
    assert run(sa[1].abs().sort_values(ascending=False).index[:2]) == ["002", "001"]
    assert run(sc[0].abs().sort_values(ascending=False).index[:2]) == ["002", "001"]
    top2 = sc[1].sort_values(ascending=False).index[:2]
    assert run(top2) == ["001", "011"] and np.sign(sc.loc[top2[0], 1]) != np.sign(sc[1].min())
    assert run([sc[1].idxmin()]) == ["002"]
    si, vi, n3 = F.pca(d, "input")
    assert n3 == 2117 and [round(float(v) * 100) for v in vi[:2]] == [85, 7]
    m_in = d.log2.loc[d.complete, d.samples].median(); m_all = a_.median()
    assert round(np.corrcoef(si[0], m_in)[0, 1], 3) == 0.998 and round(np.corrcoef(sa[0], m_all)[0, 1], 3) == 0.997
    assert run(si[0].sort_values().index[:3]) == ["008", "010", "009"]
    assert run(si[1].abs().sort_values(ascending=False).index[:2]) == ["002", "001"]
    assert run(m_in.sort_values().index[:3]) == ["008", "010", "009"]     # the lowest input medians
    assert run(sa[0].sort_values().index[:2]) == ["008", "010"]
    assert [sorted(f2[f"pca_labelled_{k}"]) for k in ("input", "all_proteins", "common_reference")] == [
        ["001", "002", "008", "009", "010"], ["001", "002", "008", "010"], ["001", "002", "011"]]
    runs_csv = pd.read_csv(C.TABLES / "runs.csv", dtype={"run": str}).set_index("run")
    assert np.allclose(runs_csv.loc[run(si.index), "pc1_input"], si[0])   # all runs' scores are in the table

    # ---- 03.2, Figure 3: fold changes under both normalisations
    stats = {}
    for n in C.NORMALISATIONS:
        for cn in C.CONTRASTS:
            t = F.ma_table(d, n, cn)
            q = pd.qcut(t.x, 5, labels=False)
            stats[n, cn] = (round(float(t.y.median()), 2), round(float(t[t["cov"] == 5].y.median()), 2),
                            t.groupby(q).y.median().to_numpy(), len(t))
    assert [stats["all_proteins", cn][0] for cn in C.CONTRASTS] == [-0.42, 0.01, -0.46]
    assert [stats["all_proteins", cn][1] for cn in ("A_vs_WT", "A_vs_B")] == [-0.38, -0.49]
    assert [abs(stats["common_reference", cn][0]) for cn in C.CONTRASTS] == [0.03, 0.03, 0.0]
    assert stats["common_reference", "A_vs_WT"][0] < 0 and stats["common_reference", "B_vs_WT"][0] < 0
    for cn in ("A_vs_WT", "A_vs_B"):
        assert (stats["all_proteins", cn][2] < 0).all()             # the shift runs along all intensities
    pa, pc = F.ma_table(d, "all_proteins", "A_vs_WT"), F.ma_table(d, "common_reference", "A_vs_WT")
    j = pa.join(pc, rsuffix="_c", how="inner")
    gap = (j.y_c - j.y).groupby(pd.qcut(j.x_c, 5, labels=False)).median().to_numpy()
    assert (round(gap[0], 2), round(gap[-1], 2)) == (0.26, 0.46) and (np.diff(gap) > 0).all()
    qc = stats["common_reference", "A_vs_WT"][2]
    assert (round(qc.min(), 2), round(qc.max(), 2)) == (-0.21, 0.19)
    assert [3582 - stats[C.NORMALISATION, cn][3] for cn in C.CONTRASTS] == [8, 0, 37]
    assert [stats["common_reference", cn][1] for cn in C.CONTRASTS] == [0.08, 0.01, 0.02]
    # the diagonal bands: proteins quantified in WT but in no A run; the model's A mean is nearly constant
    runs_awt = r[r.comparison == "A vs WT"].set_index("protein_id").loc[pc.index]
    only = pc[((runs_awt.runs_A == 0) & (runs_awt.runs_WT > 0)).to_numpy()]
    implied_a = only.x + only.y
    assert len(only) == 217
    assert (round(implied_a.median(), 2), round(implied_a.quantile(.25), 2), round(implied_a.quantile(.75), 2)) == (13.59, 13.55, 13.62)
    assert -1.1 < np.polyfit(only.x, only.y, 1)[0] < -0.8

    # ---- 04.1: model and reporting criteria
    assert int((r.drop_duplicates("protein_id").biological_exclusion != "").sum()) == 152
    v = d.norm[C.NORMALISATION].loc["Q7KQL7;Q9U8K3"]          # measured means vs the model's fold change
    assert round(float(v[d.runs("A")].mean() - v[d.runs("B")].mean()), 2) == -1.24
    assert round(float(x.loc[("Q7KQL7;Q9U8K3", "A vs B"), "log2fc"]), 2) == -1.30
    sdc = F.within_condition_sd(d).median()
    assert [round(float(sdc[c]), 2) for c in C.CONDITIONS] == [0.52, 0.20, 0.25]
    from . import comparison as K                               # PF3D7_0401900 in all six analyses
    w = K.wide(K.load_results(), K.protein_table())
    e6 = w[(w.contrast == "A_vs_B") & (w.protein_id == "Q8I0V8")].iloc[0]
    assert all(e6[f"status_{k}"] in (K.SIG_UP, K.SIG_DOWN) for k in K.ANALYSES)

    # ---- 04.2-04.3, Figure 4, Supplementary Figure 1, Table 1: differential abundance
    s = counts(r)
    expect = {"significant": [13, 18, 10], "few measurements": [2, 8, 5], "well quantified": [11, 10, 5],
              "well quantified, higher in first condition": [1, 3, 2],
              "well quantified, higher in second condition": [10, 7, 3],
              "well quantified, not excluded": [7, 3, 1]}
    for col, v in expect.items():
        assert s[col].tolist() == v, (col, s[col].tolist())
    mq = r.groupby("comparison").qvalue.min()
    assert (round(mq["A vs WT"], 3), round(mq["B vs WT"], 5), round(mq["A vs B"], 5)) == (0.017, 0.00036, 0.00011)
    f = F.findings(d)
    keys = set(zip(f.protein_id, f.comparison))
    assert len(f) == 11 and f.protein_id.nunique() == 8
    gene = d.proteins.gene_names.map(lambda g: str(g).split(";")[0])
    by = {c: _first(gene[f[f.comparison == c].protein_id]) for c in ("A vs WT", "B vs WT", "A vs B")}
    assert by["A vs WT"] == _first(["PF3D7_0409500", "PF3D7_1102500", "PF3D7_0316200", "PF3D7_0406200",
                                    "PF3D7_0215000", "PF3D7_0422000", "PF3D7_0927200"])
    assert by["B vs WT"] == _first(["PF3D7_0401900", "PF3D7_1102500", "PF3D7_0406200"])
    assert by["A vs B"] == ["PF3D7_0401900"]
    assert (f[f.comparison == "B vs WT"].log2fc < 0).all() and np.allclose(f[f.comparison == "B vs WT"].qvalue.round(4), 0.0497)
    assert f[f.comparison != "A vs B"].qvalue.min() >= 0.017
    lower_a = f[(f.comparison == "A vs WT") & (f.log2fc < 0)].protein_id
    assert len(lower_a) == 6 and (fy[lower_a] < 0).all()
    o = x.loc[("O77393", "A vs WT")]
    assert gene["O77393"] == "PF3D7_0316200" and o.log2fc > 0 and [o.runs_WT, o.runs_A, o.runs_B] == [5, 3, 2]
    assert set(d.proteins.description[d.proteins.gene_names.str.contains("PF3D7_0406200")]) == {"Sexual stage-specific protein"}
    for pid in ("Q8I0V8",):
        assert fx[pid] > 0 and fy[pid] < 0
    sig_table = r[r.significant & (r.comparison != "A vs B")]
    gam = sig_table[sig_table.description.str.contains("Male development gene 1|P45/48")]
    assert len(gam) == 4 and (gam.log2fc < 0).all() and (gam.biological_exclusion != "").all()

    sig = r[r.significant]
    assert len(sig) == 41 and int((~sig.well_quantified).sum()) == 15
    assert int((sig.well_quantified & (sig.biological_exclusion != "")).sum()) == 15
    nf = sig[~(sig.well_quantified & (sig.biological_exclusion == ""))]
    assert (round(nf.log2fc.abs().median(), 2), round(f.log2fc.abs().median(), 2)) == (2.25, 1.62)
    assert f[f.comparison != "A vs B"].qvalue.max() < 0.0498
    # Figure 4 and Supplementary Figure 1: same fits, filtered and unfiltered
    T = F.design_table(d)
    p = T["pairwise"]
    assert np.allclose(T["three_condition"].set_index(["protein_id", "comparison"]).loc[x.index, "qvalue"], x.qvalue)
    _, f4 = F.figure4(d)
    _, s1 = F.supplementary_figure1(d)
    shown = {"three_condition": [2723, 3102, 2721], "pairwise": [2723, 3102, 2721]}
    want4 = {"three_condition": [7, 3, 1], "pairwise": [0, 0, 3]}
    want1 = {"three_condition": [13, 18, 10], "pairwise": [0, 1, 17]}
    for design in F.DESIGNS:
        assert [f4[design, cn]["shown"] for cn in C.CONTRASTS] == shown[design]
        assert [f4[design, cn]["significant"] for cn in C.CONTRASTS] == want4[design]
        assert [s1[design, cn]["shown"] for cn in C.CONTRASTS] == [3582] * 3
        assert [s1[design, cn]["significant"] for cn in C.CONTRASTS] == want1[design]
    assert (f4["span"], f4["top"]) == (s1["span"], s1["top"])
    pf = p[p.significant & p.well_quantified & (p.biological_exclusion == "")]
    assert sorted(zip(pf.protein_id, pf.comparison)) == sorted(
        [("Q8I0V8", "A vs B"), ("Q7KQL7;Q9U8K3", "A vs B"), ("Q8I2D5", "A vs B")])
    assert gene["Q8I2D5"] == "PF3D7_0114500" and d.proteins.description["Q8I2D5"] == "Uncharacterized protein"
    assert list(np.sign(pf.set_index("protein_id").log2fc.loc[["Q8I0V8", "Q7KQL7;Q9U8K3", "Q8I2D5"]])) == [1, -1, 1]
    pi = p.set_index(["protein_id", "comparison"])
    assert round(float((pi.loc[list(keys), "log2fc"] - x.loc[list(keys), "log2fc"]).abs().max()), 2) <= 0.02
    pq = pi.loc[[k for k in keys if k[1] != "A vs B"], "qvalue"]
    assert (round(pq.min(), 2), round(pq.max(), 2)) == (0.14, 0.33)
    se3 = d.three_condition[d.three_condition.normalisation == C.NORMALISATION].groupby("contrast").se.median()
    sep = d.pairwise[d.pairwise.normalisation == C.NORMALISATION].groupby("contrast").se.median()
    assert [round(se3[cn], 2) for cn in C.CONTRASTS] == [0.28, 0.27, 0.28]
    assert [round(sep[cn], 2) for cn in C.CONTRASTS] == [0.31, 0.29, 0.18]

    # ---- patterns of the findings (no longer shown as a figure; the checks are kept)
    ids, groups = F.pattern_order(d, f)
    assert [gene[i] for i in ids] == ["PF3D7_0409500", "PF3D7_1102500", "PF3D7_0406200", "PF3D7_0215000",
                                      "PF3D7_0422000", "PF3D7_0927200", "PF3D7_0316200", "PF3D7_0401900"]
    assert groups.tolist() == [0] * 6 + [1, 2]
    z = F.zscores(d, ids)
    mz = pd.DataFrame({c: z[d.runs(c)].mean(axis=1) for c in C.CONDITIONS})
    assert ((mz.WT > mz.B) & (mz.B > mz.A))[lower_a].all()
    assert mz.loc["Q8I0V8"].idxmax() == "A" and mz.loc["Q8I0V8"].idxmin() == "B"
    assert int(z.isna().sum().sum()) == 14 and int(z[d.runs("A")[2]].isna().sum()) == 5
    desc = d.proteins.description.loc[ids].str.split(";").str[0].value_counts()
    assert (desc["Uncharacterized protein"], desc["Acyl-CoA synthetase"]) == (3, 2)
    marks = F.reporting_marks(d, ids)                     # * findings, \u2020 significant but not retained
    assert {(p, C.LABEL[cn]) for (p, cn), m in marks.items() if m == "*"} == set(zip(f.protein_id, f.comparison))
    assert [(gene[p], cn) for (p, cn), m in marks.items() if m == "\u2020"] == [("PF3D7_0316200", "A_vs_B")]
    o = r[(r.protein_id == "O77393") & (r.comparison == "A vs B")].iloc[0]
    assert o.significant and not o.well_quantified and (o.runs_A, o.runs_B) == (3, 2)
    assert (round(o.log2fc, 2), round(o.qvalue, 3)) == (1.93, 0.046)

    # ---- 05, Figure 5, Table 2: acyl-CoA synthetases
    acs = r[r.description.str.lower().str.contains("acyl[- ]coa synthetase", regex=True)]
    assert acs.protein_id.nunique() == 11
    assert int(acs.groupby("protein_id").significant.any().sum()) == 2       # PF3D7_0401900, PF3D7_0215000
    expect = {("Q8I0V8", "A vs WT"): (1.30, 0.11, False), ("Q8I0V8", "B vs WT"): (-1.68, 0.0497, True),
              ("Q8I0V8", "A vs B"): (2.98, 0.0019, True), ("Q7KQL7;Q9U8K3", "A vs WT"): (-0.54, 0.36, False),
              ("Q7KQL7;Q9U8K3", "B vs WT"): (0.76, 0.39, False), ("Q7KQL7;Q9U8K3", "A vs B"): (-1.30, 0.13, False),
              ("O96230", "A vs WT"): (-1.54, 0.041, True), ("O96230", "B vs WT"): (-0.94, 0.20, False),
              ("O96230", "A vs B"): (-0.60, 0.78, False)}
    for key, (fc, q, sig) in expect.items():
        e = x.loc[key]
        digits = len(f"{q}".split(".")[1])
        assert (round(e.log2fc, 2), round(e.qvalue, digits), bool(e.significant)) == (fc, q, sig), key
    assert x.loc[("Q8I0V8", "A vs B"), ["runs_WT", "runs_A", "runs_B"]].tolist() == [5, 4, 3]
    assert x.loc[("Q7KQL7;Q9U8K3", "A vs B"), ["runs_WT", "runs_A", "runs_B"]].tolist() == [5, 3, 5]
    assert x.loc[("O96230", "A vs WT"), ["runs_WT", "runs_A", "runs_B"]].tolist() == [5, 4, 5]
    pep = d.peptides_per_run
    assert pep.loc["Q8I0V8", d.runs("A")].tolist() == [7, 7, 0, 7, 6]
    assert pep.loc["Q8I0V8", d.runs("B")].tolist() == [2, 0, 0, 3, 1]
    assert pep.loc["Q7KQL7;Q9U8K3", d.runs("A")].tolist() == [0, 4, 1, 1, 0]
    assert sorted(set(pep.loc["Q7KQL7;Q9U8K3", d.runs("WT") + d.runs("B")])) == [9, 11, 12, 13, 14]
    assert sorted(pep.loc["O96230", d.runs("A")])[1:] == [11, 13, 15, 18]
    wb = pep.loc["O96230", d.runs("WT") + d.runs("B")]
    assert (int(wb.min()), int(wb.max())) == (16, 21)
    for pid in ("Q8I0V8", "Q7KQL7;Q9U8K3", "O96230"):
        assert ((pep.loc[pid, d.samples] == 0) == ~d.detected.loc[pid, d.samples]).all()
    # peptide counts: distinct peptides (sequence with modifications) with an intensity in the run;
    # the peptide table covers every run and every protein, so a 0 is a real zero
    pt = inputs.h5ad().uns["peptides"]
    assert list(pt["cols"]) == d.samples and set(pt["protein_index"]) >= set(d.results.protein_id)
    assert len(set(pt["rows"])) == len(pt["rows"])
    total = pd.Series(np.asarray(pt["protein_index"])).value_counts()
    assert (int(total["Q8I0V8"]), int(total["Q7KQL7;Q9U8K3"])) == (8, 14)

    assert (round(pi.loc[("Q8I0V8", "B vs WT"), "qvalue"], 2), round(pi.loc[("O96230", "A vs WT"), "qvalue"], 2)) == (0.26, 0.25)
    e = pi.loc[("Q7KQL7;Q9U8K3", "A vs B")]
    assert (round(e.log2fc, 2), round(e.qvalue, 3), bool(e.significant)) == (-1.26, 0.019, True)

    # ---- 03.2 (consequences) and 04.2: the all-protein normalisation (existing fits only)
    t = d.three_condition
    old = result_table(t[t.normalisation == "all_proteins"], d.proteins, runs_measured(d.detected, d.meta),
                       exclusion_rules_matched(d.proteins, inputs.biological_exclusion_rules()))
    so = counts(old)
    assert so["significant"].tolist() == [18, 2, 8] and so["well quantified, not excluded"].tolist() == [11, 0, 2]
    of = old[(old.result == RESULT_LABELS[0]) & (old.biological_exclusion == "")]
    okeys = set(zip(of.protein_id, of.comparison))
    assert len(keys & okeys) == 7 and len(keys - okeys) == 4 and len(okeys - keys) == 6
    assert ("Q7KQL7;Q9U8K3", "A vs B") in okeys - keys and ("Q8I0V8", "A vs B") in keys & okeys
    assert sum(c == "A vs WT" for _, c in keys & okeys) == 6
    oq = old.set_index(["protein_id", "comparison"]).loc[("Q7KQL7;Q9U8K3", "A vs B")]
    assert (round(oq.log2fc, 2), round(oq.qvalue, 3)) == (-1.82, 0.017)
    se = t[t.contrast == "B_vs_WT"].groupby("normalisation").se.median().round(2)
    assert (se["all_proteins"], se["common_reference"]) == (0.31, 0.27)

    # ---- statements added in the explanatory text (04 and 05)
    assert len(r) == 3 * 3582 and r.qvalue.notna().all()              # q for every protein and comparison
    assert round(0.05 * 3582) == 179 and round(-np.log10(0.05), 1) == 1.3
    assert s["well quantified, biological exclusion"].tolist() == [4, 7, 4]
    assert (s["significant"] - s["few measurements"] - s["well quantified, biological exclusion"]
            == s["well quantified, not excluded"]).all()
    e3 = x.loc[("Q7KQL7;Q9U8K3", "A vs B")]                            # PF3D7_1479000: same estimate, different SE
    pw = d.pairwise[d.pairwise.normalisation == C.NORMALISATION].set_index(["protein_id", "contrast"])
    assert (round(e3.se, 2), round(pw.loc[("Q7KQL7;Q9U8K3", "A_vs_B"), "se"], 2)) == (0.27, 0.16)
    for fit, dof in ((d.three_condition, 12), (d.pairwise, 8)):      # residual degrees of freedom
        f_ = fit[fit.normalisation == C.NORMALISATION]
        assert f_.df.median() == dof
    e7 = w[(w.contrast == "A_vs_B") & (w.protein_id == "Q7KQL7;Q9U8K3")].iloc[0]
    assert [e7[f"status_{k}"] in (K.SIG_UP, K.SIG_DOWN) for k in K.ANALYSES] == [True, True, True, False, True, True]
    assert gene["Q7KQL7;Q9U8K3"] == "PF3D7_1479000" and gene["O96230"] == "PF3D7_0215000" and gene["Q8I0V8"] == "PF3D7_0401900"

    # the figures drawn above were only needed for their numbers: do not display them here
    import matplotlib.pyplot as plt
    plt.close("all")
