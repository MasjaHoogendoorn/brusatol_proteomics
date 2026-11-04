#!/usr/bin/env python
"""Stage 7b - evaluate the 2 x 2.

Reads what stage 7 fitted and answers, in this order, the questions the design
was built to separate:

  1. normalisation      A vs B   - does the reference set move the offsets, and
                                   does that move the fold changes?
  2. missingness/model  A vs C and B vs D, split by how much each protein was
                                   actually measured.
  3. everything at once  one per-protein table across all four analyses.

No analysis is called better than another here; the comparisons are reported on
matched protein sets so that a difference in the tested universe is never read
as a difference in the estimates.

Usage:  python 07b_two_by_two_compare.py [config.yaml]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx

ANALYSES = pfx.TBT_ORDER
LABEL = {k: pfx.TWO_BY_TWO[k]["display"] for k in ANALYSES}
NORM = {k: pfx.TWO_BY_TWO[k]["norm"] for k in ANALYSES}
MODEL = {k: pfx.TWO_BY_TWO[k]["model"] for k in ANALYSES}
PAIRS = [("all_impute", "cc_impute"),      # normalisation, holding the model
         ("all_proda", "cc_proda"),
         ("all_impute", "all_proda"),      # model, holding the normalisation
         ("cc_impute", "cc_proda")]
EVIDENCE = ["both >=3/5", "1-2/5 in one", "0/5 in one"]


def evidence_class(obs: pd.DataFrame, cn: str, conds) -> np.ndarray:
    """Measurement evidence for THIS contrast, from observed raw values only."""
    a, b = pfx.contrast_conditions(cn)
    x, y = obs[a].to_numpy(), obs[b].to_numpy()
    lo = np.minimum(x, y)
    out = np.full(len(lo), EVIDENCE[1], dtype=object)
    out[lo >= 3] = EVIDENCE[0]
    out[lo == 0] = EVIDENCE[2]
    return out


def wide(long: pd.DataFrame) -> pd.DataFrame:
    """One row per protein x contrast, one column block per analysis."""
    keep = ["protein_id", "contrast", "log2fc", "pvalue", "qvalue", "estimable"]
    w = None
    for k in [a for a in ANALYSES if a in set(long.analysis)]:
        t = long[long.analysis == k][keep].rename(columns={
            "log2fc": f"log2fc_{k}", "pvalue": f"p_{k}",
            "qvalue": f"q_{k}", "estimable": f"estimable_{k}"})
        w = t if w is None else w.merge(t, on=["protein_id", "contrast"], how="outer")
    return w


def agreement(w: pd.DataFrame, x: str, y: str, thr: float, fcthr: float,
              group: np.ndarray | None = None) -> pd.DataFrame:
    """Fold-change and significance agreement between two analyses, on the
    proteins estimable in BOTH - stated, never silently dropped."""
    rows = []
    g = np.full(len(w), "all", dtype=object) if group is None else group
    for cn in sorted(w.contrast.unique()):
        for lab in (list(dict.fromkeys(g)) if group is not None else ["all"]):
            m = (w.contrast == cn).to_numpy() & (g == lab)
            sub = w[m]
            ok = sub[f"estimable_{x}"].fillna(False) & sub[f"estimable_{y}"].fillna(False)
            s = sub[ok]
            dx, dy = s[f"log2fc_{x}"].to_numpy(), s[f"log2fc_{y}"].to_numpy()
            fin = np.isfinite(dx) & np.isfinite(dy)
            dx, dy = dx[fin], dy[fin]
            sx = (s[f"q_{x}"] < thr).to_numpy()[fin]
            sy = (s[f"q_{y}"] < thr).to_numpy()[fin]
            rows.append({
                "contrast": cn, "evidence": lab, "comparison": f"{x} vs {y}",
                "n_in_group": int(m.sum()),
                "n_estimable_both": int(len(dx)),
                "n_not_estimable_" + x: int((~sub[f"estimable_{x}"].fillna(False)).sum()),
                "n_not_estimable_" + y: int((~sub[f"estimable_{y}"].fillna(False)).sum()),
                "pearson_r": float(np.corrcoef(dx, dy)[0, 1]) if len(dx) > 2 else np.nan,
                "median_abs_dlog2fc": float(np.median(np.abs(dx - dy))) if len(dx) else np.nan,
                "median_signed_dlog2fc": float(np.median(dy - dx)) if len(dx) else np.nan,
                "sign_changes": int(np.sum(np.sign(dx) != np.sign(dy))),
                f"significant_{x}": int(sx.sum()), f"significant_{y}": int(sy.sum()),
                "significant_both": int((sx & sy).sum()),
                f"only_{x}": int((sx & ~sy).sum()), f"only_{y}": int((sy & ~sx).sum()),
                "jaccard": float((sx & sy).sum() / max(1, (sx | sy).sum())),
            })
    return pd.DataFrame(rows)


def main(argv) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    out = pfx.ensure_outdir(cfg, "two_by_two")
    a = pfx.load_h5ad(cfg)
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg.get("log2fc_threshold", 1.0))
    conds, contrasts = cfg["conditions"], cfg["contrasts"]

    long = pd.read_csv(out / "results_long.csv.gz", dtype={"protein_id": str})
    have = [k for k in ANALYSES if k in set(long.analysis)]
    print("analyses present:", have)
    w = wide(long)

    ids = pd.Index(a.var_names.astype(str))
    obs = pfx.observed_counts(a, conds)
    matches = pfx.biological_exclusions(a, cfg)
    excluded = np.isin(ids.to_numpy(), sorted(set(matches["protein_id"])))
    csets = pfx.contrast_filter_sets(a, cfg, matches)

    # evidence class per row, from measurements only
    ev = np.empty(len(w), dtype=object)
    cov = np.zeros(len(w), dtype=bool)
    pos = {p: i for i, p in enumerate(ids)}
    row_idx = w.protein_id.map(pos).to_numpy()
    for cn in contrasts:
        m = (w.contrast == cn).to_numpy()
        ev[m] = evidence_class(obs, cn, conds)[row_idx[m]]
        cov[m] = csets[cn]["coverage"][row_idx[m]]
    w["evidence"] = ev
    w["passes_contrast_coverage"] = cov

    # ----------------------------------------------------------------- #
    # 1 normalisation: A vs B
    # ----------------------------------------------------------------- #
    offs = pd.read_csv(out / "normalisation_offsets.csv", dtype={"sample": str})
    by_cond = (offs.groupby("condition")[["offset_all", "offset_cc",
                                          "difference"]].agg(["mean", "median"]))
    by_cond.to_csv(out / "normalisation_by_condition.csv")

    norm_rows = []
    if "cc_impute" in have and "all_impute" in have:
        for cn in contrasts:
            s = w[w.contrast == cn]
            d = (s.log2fc_cc_impute - s.log2fc_all_impute).to_numpy()
            d = d[np.isfinite(d)]
            mean_ab = np.nanmean(np.asarray(a.layers["lognorm"], float), axis=0)[
                s.protein_id.map(pos).to_numpy()]
            lo = obs[conds].min(axis=1).to_numpy()[s.protein_id.map(pos).to_numpy()]
            fin = np.isfinite(d)
            norm_rows.append({
                "contrast": cn, "n": int(len(d)),
                "median_dlog2fc_cc_minus_all": float(np.median(d)),
                "sd_dlog2fc": float(np.std(d)),
                "max_abs_dlog2fc": float(np.max(np.abs(d))),
                "n_abs_shift_gt_0.1": int((np.abs(d) > 0.1).sum()),
                "sign_changes": int((np.sign(s.log2fc_all_impute.to_numpy()[fin])
                                     != np.sign(s.log2fc_cc_impute.to_numpy()[fin])).sum()),
                "corr_shift_with_abundance": float(np.corrcoef(
                    np.abs(d), mean_ab[fin])[0, 1]) if len(d) > 2 else np.nan,
                "corr_shift_with_min_observed": float(np.corrcoef(
                    np.abs(d), lo[fin])[0, 1]) if len(d) > 2 else np.nan,
            })
    norm_fc = pd.DataFrame(norm_rows)
    norm_fc.to_csv(out / "normalisation_effect_on_foldchange.csv", index=False)

    # ----------------------------------------------------------------- #
    # 2 agreement, overall and by measurement evidence
    # ----------------------------------------------------------------- #
    pairs = [(x, y) for x, y in PAIRS if x in have and y in have]
    agree_all = pd.concat([agreement(w, x, y, thr, fcthr) for x, y in pairs],
                          ignore_index=True)
    agree_ev = pd.concat([agreement(w, x, y, thr, fcthr, w.evidence.to_numpy())
                          for x, y in pairs], ignore_index=True)
    agree_all.to_csv(out / "agreement_overall.csv", index=False)
    agree_ev.to_csv(out / "agreement_by_evidence.csv", index=False)

    # ----------------------------------------------------------------- #
    # 3 significance counts, whole universe and matched estimable set
    # ----------------------------------------------------------------- #
    est_all = np.ones(len(w), bool)
    for k in have:
        est_all &= w[f"estimable_{k}"].fillna(False).to_numpy()
    w["estimable_in_all"] = est_all
    rows = []
    for cn in contrasts:
        m = (w.contrast == cn).to_numpy()
        for k in have:
            s = w[m]
            q = s[f"q_{k}"].to_numpy()
            fc = s[f"log2fc_{k}"].to_numpy()
            mm = s.estimable_in_all.to_numpy()
            rows.append({
                "contrast": cn, "analysis": k, "label": LABEL[k],
                "normalisation": NORM[k], "model": MODEL[k],
                "n_tested": int(np.isfinite(q).sum()),
                "n_not_estimable": int((~s[f"estimable_{k}"].fillna(False)).sum()),
                "significant_q": int(np.nansum(q < thr)),
                "significant_q_and_fc": int(np.nansum((q < thr) & (np.abs(fc) >= fcthr))),
                "significant_q_matched": int(np.nansum((q < thr) & mm)),
                "n_matched_universe": int(mm.sum()),
            })
    counts = pd.DataFrame(rows)
    counts.to_csv(out / "significance_counts.csv", index=False)

    # ----------------------------------------------------------------- #
    # 4 integrated per-protein table
    # ----------------------------------------------------------------- #
    var = a.var
    meta = pd.DataFrame({"protein_id": ids.to_numpy()})
    for col, name in (("GENE_NAMES", "gene_names"),
                      ("PROTEIN_DESCRIPTIONS", "description")):
        if col in var:
            meta[name] = var[col].to_numpy()
    for c in conds:
        meta[f"observed_{c}"] = obs[c].to_numpy()
    meta["biologically_excluded"] = excluded
    rule = (matches.groupby("protein_id").rule
            .apply(lambda s: "; ".join(sorted(set(s)))).rename("exclusion_rules"))
    meta = meta.merge(rule.reset_index(), on="protein_id", how="left")

    integrated = meta.merge(w, on="protein_id", how="right")
    sig_cols = []
    for k in have:
        integrated[f"significant_{k}"] = integrated[f"q_{k}"] < thr
        sig_cols.append(f"significant_{k}")
    fcs = integrated[[f"log2fc_{k}" for k in have]].to_numpy(dtype=float)
    with np.errstate(invalid="ignore"):
        same_sign = (np.nanmin(np.sign(fcs), axis=1) == np.nanmax(np.sign(fcs), axis=1))
    integrated["same_direction_in_all"] = same_sign & integrated.estimable_in_all
    integrated["significant_in_all"] = integrated[sig_cols].all(axis=1)
    integrated["significant_in_any"] = integrated[sig_cols].any(axis=1)
    integrated["robust"] = (integrated.significant_in_all
                            & integrated.same_direction_in_all
                            & (integrated[[f"log2fc_{k}" for k in have]].abs().min(axis=1)
                               >= fcthr)
                            & integrated.passes_contrast_coverage)
    integrated = integrated.sort_values(["contrast", "protein_id"])
    integrated.to_csv(out / "integrated_per_protein.csv.gz", index=False)

    robust = integrated[integrated.robust]
    robust.to_csv(out / "robust_proteins.csv", index=False)
    print(f"robust (significant and same direction in all {len(have)}, "
          f"|log2FC|>={fcthr:g}, coverage-passing): {len(robust)}")

    with pd.ExcelWriter(out / "TWO_BY_TWO.xlsx", engine="openpyxl") as xw:
        counts.to_excel(xw, sheet_name="Significance counts", index=False)
        offs.to_excel(xw, sheet_name="Normalisation offsets", index=False)
        norm_fc.to_excel(xw, sheet_name="Normalisation on log2FC", index=False)
        agree_all.to_excel(xw, sheet_name="Agreement overall", index=False)
        agree_ev.to_excel(xw, sheet_name="Agreement by evidence", index=False)
        robust.to_excel(xw, sheet_name="Robust proteins", index=False)
        integrated.head(100000).to_excel(xw, sheet_name="Integrated", index=False)

    report(cfg, out, counts, offs, by_cond, norm_fc, agree_all, agree_ev,
           integrated, robust, have, thr, fcthr)
    print("wrote", out / "TWO_BY_TWO.xlsx")
    return 0


def report(cfg, out, counts, offs, by_cond, norm_fc, agree_all, agree_ev,
           integrated, robust, have, thr, fcthr):
    L, w = [], None
    w = L.append
    val = json.loads((out / "validation.json").read_text())
    w("# The 2 x 2: normalisation reference x inference method\n")
    w("Generated by `07_two_by_two.py` and `07b_two_by_two_compare.py`.\n")
    w("\n## 0 Controls\n")
    w(f"- complete-case proteins defining the common reference: "
      f"**{val['n_complete_case_proteins']}** of {val['n_proteins']}\n"
      f"- missing-value mask preserved by both normalisations: "
      f"{val['missingness_preserved_all']} / "
      f"{val['missingness_preserved_cc']}\n"
      f"- the two normalised matrices differ: {val['matrices_differ']} "
      f"(sha {val['sha_N_all']} vs {val['sha_N_cc']})\n"
      f"- each row's two analyses were handed the same matrix: "
      f"{val.get('proda_input_matches_all')} / "
      f"{val.get('proda_input_matches_cc')}\n")
    av = val["baseline_vs_shipped"]
    w(f"- **all\u00b7impute still reproduces the delivered analysis**: max |dlog2FC| "
      f"{av['max_abs_dlog2fc']:.1e}, max |dq| {av['max_abs_dq']:.1e}, "
      f"significant {av['significant_reproduced']} vs delivered "
      f"{av['significant_shipped']} for {av['contrast_order']}.\n")

    w("\n## 1 Significant proteins\n")
    w("`significant_q_matched` restricts to proteins estimable in every analysis, "
      "so a change there is a change in the estimates and not in the universe.\n")
    w(counts.drop(columns=["label"]).to_markdown(index=False))

    w("\n\n## 2 Normalisation (all\u00b7impute vs cc\u00b7impute)\n")
    w("Per-sample offsets, log2:\n")
    w(offs.to_markdown(index=False))
    w("\n\nBy condition:\n")
    w(by_cond.round(4).to_markdown())
    w("\n\nEffect on the fold changes:\n")
    w(norm_fc.round(4).to_markdown(index=False))

    w("\n\n## 3 Agreement between analyses\n")
    w(agree_all.round(4).to_markdown(index=False))
    w("\n\n### Split by measurement evidence\n")
    w("Evidence is the smaller observed count of the contrast's two conditions, "
      "taken from `layers['raw']`. It annotates; it filters nothing.\n")
    w(agree_ev.round(4).to_markdown(index=False))

    w("\n\n## 4 Robust proteins\n")
    w(f"Significant at q < {thr} in all {len(have)} analyses, same fold-change "
      f"direction in all, |log2FC| >= {fcthr:g} in all, and passing the "
      f"contrast-specific >=3/5 coverage check: **{len(robust)}**.\n")
    if len(robust):
        cols = ["protein_id", "gene_names", "contrast", "observed_WT", "observed_A",
                "observed_B"] + [f"log2fc_{k}" for k in have] + ["biologically_excluded"]
        cols = [c for c in cols if c in robust.columns]
        w(robust[cols].round(3).to_markdown(index=False))
    (out / "TWO_BY_TWO_REPORT.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
