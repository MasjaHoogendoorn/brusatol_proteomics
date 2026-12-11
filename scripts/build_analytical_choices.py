#!/usr/bin/env python
"""Write output/methodological_evaluation/Analytical_choices.docx.

The text is src/ns001/templates/analytical_choices.md. Every {placeholder} in it is filled
with a number calculated here from input/ and output/statistics/ (nothing is fitted), the
three figures come from src/ns001/evaluation.py, and pandoc turns the result into a Word
document with a simple house style.

    python scripts/build_analytical_choices.py

Needs pandoc: on PATH, or named by the environment variable NS001_PANDOC.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from ns001 import comparison as K, config as C, data, evaluation as E, inputs, style as S  # noqa: E402

TEMPLATE = ROOT / "src" / "ns001" / "templates" / "analytical_choices.md"
OUT = C.EVALUATION / "Analytical_choices.docx"
ACS_1, ACS_2 = "Q8I0V8", "Q7KQL7;Q9U8K3"     # PF3D7_0401900, PF3D7_1479000


def pandoc() -> str:
    for p in (os.environ.get("NS001_PANDOC"), shutil.which("pandoc"),
              str(Path.home() / "miniforge3" / "envs" / "prone-check" / "bin" / "pandoc")):
        if p and Path(p).exists():
            return p
    raise SystemExit("pandoc not found: install it or set NS001_PANDOC")


def f2(x):
    return "0.00" if round(x, 2) == 0 else f"{x:+.2f}".replace("-", "−")


def q(x):
    return f"{x:.2g}" if x >= 0.01 else f"{x:.1e}"


def md_table(df: pd.DataFrame) -> str:
    lines = ["| " + " | ".join(df.columns) + " |", "|" + "|".join([" --- "] * df.shape[1]) + "|"]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def values(d, w, fig_numbers) -> dict:
    v = {}
    n_prot, n_complete = len(d.proteins), int(d.complete.sum())
    v.update(n_prot=f"{n_prot:,}", n_prot_round=f"{round(n_prot, -2):,}", n_complete=f"{n_complete:,}",
             pct_complete=f"{100 * n_complete / n_prot:.0f}", min_runs=C.MIN_RUNS)
    per_run = d.detected.sum()
    for c in C.CONDITIONS:
        v[f"runs_{c}"] = f"{per_run[d.runs(c)].mean():,.0f}"
    # abundance tenths, as in Figure 1B of the notebook
    abundance = d.norm[C.NORMALISATION].mean(axis=1)
    tenth = pd.qcut(abundance, 10, labels=False)
    for c in C.CONDITIONS:
        v[f"low_{c}"] = f"{100 * d.detected[d.runs(c)].mean(axis=1)[tenth == 0].mean():.0f}"
    nf = fig_numbers["normalisation"]
    v.update(shift_all_A=f"{nf['shift_all_proteins']['A']:.2f}", shift_cr_A=f"{nf['shift_common_reference']['A']:.2f}",
             med_A=f"{nf['median_all_proteins']['A']:.2f}", med_WT=f"{nf['median_all_proteins']['WT']:.2f}",
             med_B=f"{nf['median_all_proteins']['B']:.2f}")
    t = d.three_condition
    for cn, key in (("A_vs_WT", "AWT"), ("A_vs_B", "AB"), ("B_vs_WT", "BWT")):
        for norm, tag in (("all_proteins", "all"), ("common_reference", "cr")):
            v[f"off_{key}_{tag}"] = f2(t[(t.normalisation == norm) & (t.contrast == cn)].log2fc.median())
    ab = t[t.contrast == "A_vs_B"].set_index(["protein_id", "normalisation"])
    for pid, tag in ((ACS_1, "acs1"), (ACS_2, "acs2")):
        for norm, nt in (("all_proteins", "all"), ("common_reference", "cr")):
            v[f"{tag}_fc_{nt}"], v[f"{tag}_q_{nt}"] = f2(ab.loc[(pid, norm), "log2fc"]), q(ab.loc[(pid, norm), "qvalue"])
    mv = fig_numbers["missing_values"]
    s = w[w.contrast == "A_vs_WT"]
    v.update(n_zero=int((s.min_runs == 0).sum()), diff_zero=f"{abs(mv['median_difference_by_runs'][0]):.1f}")
    for cn, key in (("A_vs_WT", "AWT"), ("B_vs_WT", "BWT"), ("A_vs_B", "AB")):
        x = w[w.contrast == cn]
        sig = x.status_A.isin([K.SIG_UP, K.SIG_DOWN])
        v[f"bz_all_{key}"], v[f"bz_few_{key}"] = int(sig.sum()), int((sig & ~x.passes_coverage).sum())
        v[f"bzq_{key}"] = f"{int(((x.q_A < C.Q_CUTOFF) & x.estimable_A).sum()):,}"
        for k in "CE":
            v[f"n_{k}_{key}"] = int(x[f"status_{k}"].isin([K.SIG_UP, K.SIG_DOWN]).sum())
    x = w[w.contrast == "A_vs_WT"]
    v["lim_wq_AWT"] = int((x.status_B.isin([1, 2]) & x.passes_coverage).sum())
    v["proda_wq_AWT"] = int((x.status_D.isin([1, 2]) & x.passes_coverage).sum())
    for cn, key in (("A_vs_WT", "AWT"), ("B_vs_WT", "BWT"), ("A_vs_B", "AB")):
        x = w[w.contrast == cn]
        for k in "DF":
            v[f"n_{k}_{key}"] = int(x[f"status_{k}"].isin([K.SIG_UP, K.SIG_DOWN]).sum())
        rr = d.results[d.results.comparison == C.LABEL[cn]]
        v[f"sig_{key}"], v[f"few_{key}"] = int(rr.significant.sum()), int((rr.significant & ~rr.well_quantified).sum())
    shifts = pd.read_csv(C.STATISTICS / "normalisation_shifts.csv").set_index("sample")
    diff = (shifts.shift_common_reference - shifts.shift_all_proteins).rename(index=d.run_of)
    v.update(diff_008=f"{diff['008']:.2f}", diff_010=f"{diff['010']:.2f}",
             diff_wtb_max=f"{diff[[d.run_of[s] for s in d.runs('WT') + d.runs('B')]].abs().max():.2f}")
    dn = fig_numbers["model_design"]
    v.update({f"sd_{c}": f"{dn['median_sd'][c]:.2f}" for c in C.CONDITIONS})
    v.update(ratio_AWT=f"{dn['median_se_ratio']['A vs WT']:.2f}", ratio_BWT=f"{dn['median_se_ratio']['B vs WT']:.2f}",
             ratio_AB=f"{dn['median_se_ratio']['A vs B']:.2f}")
    pr = pd.read_csv(C.STATISTICS / "proda_three_condition_priors.tsv", sep="\t").set_index("normalisation")
    v.update(prior_three_scale=f"{pr.loc[C.NORMALISATION, 'variance_prior_scale']:.2f}",
             prior_three_df=f"{pr.loc[C.NORMALISATION, 'variance_prior_df']:.1f}")
    rules = inputs.biological_exclusion_rules()
    v.update(n_rules=len(rules), n_excluded=int((d.results.drop_duplicates("protein_id").biological_exclusion != "").sum()))
    v["proda_version"] = (C.STATISTICS / "software_versions.txt").read_text().split()[1]

    # Table 1: six analyses
    ct = E.counts_table(w)
    note = {"A": " (Biozentrum)", "D": " (primary)", "F": " (sensitivity)"}
    ct.insert(0, "", [f"**{k}**{note.get(k, '')}" for k in ct.analysis])
    v["table_counts"] = md_table(ct.drop(columns="analysis"))

    # Table 2: findings of the primary analysis across the six analyses
    r = d.results
    f = r[r.significant & r.well_quantified & (r.biological_exclusion == "")]
    rows = []
    for _, x in f.iterrows():
        cn = x.comparison.replace(" vs ", "_vs_")
        sw = w[(w.contrast == cn) & (w.protein_id == x.protein_id)].iloc[0]
        rows.append({"comparison": x.comparison, "protein": x.gene_names.split(";")[0],
                     "description": x.description.split(";")[0].replace("Uncharacterized", "Uncharacterised"),
                     "log2 FC": f2(x.log2fc), "q": f"{x.qvalue:.3g}",
                     **{k: "yes" if sw[f"status_{k}"] in (K.SIG_UP, K.SIG_DOWN) else "–" for k in K.ANALYSES}})
    order = {C.LABEL[cn]: k for k, cn in enumerate(C.CONTRASTS)}
    tf = (pd.DataFrame(rows).assign(_o=f.comparison.map(order).to_numpy(), _q=f.qvalue.to_numpy())
          .sort_values(["_o", "_q"]).drop(columns=["_o", "_q"]))
    v["table_findings"] = md_table(tf)
    v["n_findings"], v["n_finding_proteins"] = len(tf), f.protein_id.nunique()
    v["n_dep_norm"] = int((tf.C == "–").sum())
    v["n_awt_C"] = int((tf[tf.comparison == "A vs WT"].C == "yes").sum())

    # the fixed statements in the text
    assert C.NORMALISATION == "common_reference"
    sm = r[r.significant].groupby("comparison").well_quantified.agg(["size", "sum"])
    assert sm.loc[["A vs WT", "B vs WT", "A vs B"]].values.tolist() == [[13, 11], [18, 10], [10, 5]]
    assert len(tf) == 11 and (tf.D == "yes").all()
    ab = tf[tf.comparison == "A vs B"]
    assert ab.protein.tolist() == ["PF3D7_0401900"] and ab[list("ABCDEF")].eq("yes").all().all()
    other = tf[tf.comparison != "A vs B"]
    assert (other[["A", "B"]] == "yes").all().all() and (other[["E", "F"]] == "–").all().all()
    dep = tf[tf.C == "–"]
    assert sorted(dep.comparison + " " + dep.protein) == sorted(
        ["A vs WT PF3D7_0316200", "B vs WT PF3D7_0401900", "B vs WT PF3D7_1102500", "B vs WT PF3D7_0406200"])
    acs2 = w[(w.contrast == "A_vs_B") & (w.protein_id == ACS_2)].iloc[0]
    assert ["yes" if acs2[f"status_{k}"] in (K.SIG_UP, K.SIG_DOWN) else "–" for k in "ABCDEF"] == ["yes"] * 3 + ["–"] + ["yes"] * 2
    rw = r[r.significant & r.well_quantified & (r.comparison == "A vs WT")]
    assert (rw.log2fc < 0).sum() == 10 and len(rw) == 11
    assert int(r[(r.comparison == "A vs WT") & r.significant & r.well_quantified].shape[0]) == 11
    assert float(v["sd_A"]) < float(v["sd_WT"]) / 2 and float(v["sd_B"]) < float(v["sd_WT"]) / 2
    assert float(v["ratio_AWT"]) > 1 and float(v["ratio_BWT"]) > 1 and float(v["ratio_AB"]) < 1
    allp = d.three_condition[(d.three_condition.normalisation == "all_proteins")]
    assert v["n_C_AWT"] == 18 and v["n_E_AWT"] == 0 and len(allp)
    return v


def reference_docx(pandoc_bin: str, folder: Path) -> Path:
    """pandoc's default reference document with a plain house style (Arial, dark headings)."""
    ref = folder / "reference.docx"
    ref.write_bytes(subprocess.run([pandoc_bin, "--print-default-data-file", "reference.docx"],
                                   check=True, capture_output=True).stdout)
    with zipfile.ZipFile(ref) as z:
        files = {n: z.read(n) for n in z.namelist()}
    st = files["word/styles.xml"].decode()
    font = '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="Arial" w:cs="Arial" />'
    st = re.sub(r"<w:rFonts [^>]*/>", font, st)
    st = st.replace('<w:sz w:val="24" />\n        <w:szCs w:val="24" />', '<w:sz w:val="21" />\n        <w:szCs w:val="21" />', 1)
    st = st.replace('<w:spacing w:after="200" />', '<w:spacing w:after="120" w:line="276" w:lineRule="auto" />', 1)
    st = re.sub(r'<w:color w:val="[0-9A-F]{6}" w:themeColor="accent1"\s*w:themeShade="BF" />', '<w:color w:val="1F2A36" />', st)
    for sid, size in (("Heading1", 30), ("Heading2", 24), ("Heading3", 22), ("Title", 40), ("Subtitle", 24)):
        st = re.sub(r'(<w:style [^>]*w:styleId="%s".*?<w:sz w:val=")\d+(" />\s*<w:szCs w:val=")\d+' % sid,
                    lambda m: f"{m.group(1)}{size}{m.group(2)}{size}", st, count=1, flags=re.S)
    # captions: small, not italic
    st = re.sub(r'(<w:style [^>]*w:styleId="Caption".*?<w:rPr>)(.*?)(</w:rPr>)',
                lambda m: m.group(1) + '<w:sz w:val="18" /><w:szCs w:val="18" />' + m.group(3), st, count=1, flags=re.S)
    # tables: small text, lines above and below
    st = st.replace('<w:tblStylePr w:type="firstRow">',
                    '<w:rPr><w:sz w:val="17" /><w:szCs w:val="17" /></w:rPr>'
                    '<w:tblStylePr w:type="firstRow"><w:rPr><w:b /></w:rPr>', 1)
    st = st.replace('<w:tblInd w:w="0" w:type="dxa" />',
                    '<w:tblInd w:w="0" w:type="dxa" /><w:tblBorders><w:top w:val="single" w:sz="6" w:color="1F2A36" />'
                    '<w:bottom w:val="single" w:sz="6" w:color="1F2A36" /></w:tblBorders>', 1)
    files["word/styles.xml"] = st.encode()
    with zipfile.ZipFile(ref, "w", zipfile.ZIP_DEFLATED) as z:
        for n, b in files.items():
            z.writestr(n, b)
    return ref


def main():
    S.use_style()
    d = data.load()
    w = E.wide()
    pandoc_bin = pandoc()
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        numbers, paths = {}, {}
        for name, draw in E.FIGURES.items():
            fig, numbers[name] = draw(w if name == "missing_values" else d)
            paths[name] = tmp / f"{name}.png"
            fig.savefig(paths[name], dpi=300, bbox_inches="tight", pad_inches=0.05)
            plt.close(fig)
        text = TEMPLATE.read_text(encoding="utf-8").format_map(values(d, w, numbers))
        for name, p in paths.items():
            text = text.replace(f"FIG_{name}", str(p))
        assert "FIG_" not in text and not re.search(r"\{[A-Za-z0-9_]+\}", text), "unfilled placeholder"
        src = tmp / "analytical_choices.md"
        src.write_text(text, encoding="utf-8")
        OUT.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([pandoc_bin, str(src), "-o", str(OUT), "--reference-doc", str(reference_docx(pandoc_bin, tmp)),
                        "--resource-path", str(tmp)], check=True)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
