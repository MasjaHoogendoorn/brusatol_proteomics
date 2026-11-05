#!/usr/bin/env python
"""Stage 4b - contrast-specific filtering.

The global filter of stage 4 asks for >= k observed values in all three
conditions at once. A contrast involves only two, so a protein measured well in
WT and B is dropped from B vs WT merely because it is missing in A. This stage
replaces that rule with a per-contrast one and reports what changes.

Two analyses are kept strictly apart, because they answer different questions:

  the descriptive analysis
              Filter the shipped ProteoFlux results. The fold changes, p-values,
              BH q-values and the model are ProteoFlux's own and are NOT
              recomputed: the filter changes only which proteins are reported.
              This is the CURRENT definition, and the one S5 and F3 draw
              (`q_original`, `significant_original_q`).
              -> which published results meet the new coverage requirement.
              `q_recomputed` / `significant_recomputed_bh` re-apply BH inside
              each new testing universe. EXPLORATORY sensitivity check only,
              retained for reference and drawn in no figure.

  the refit  Refit: normalisation, lc_conmed imputation and limma are redone on
              the filtered protein set and on the two conditions' samples alone,
              using ProteoFlux v1.10.4's own code (see pf_refit.py).
              -> which results survive an analysis built for the comparison.

the refit needs the ProteoFlux environment, so it runs as a subprocess; if that
environment is absent this stage still produces the filtered analysis and says so.

Outputs -> results/filtering/contrast/
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx

STRATEGIES = ["original", "coverage", "biology", "combined"]
LABEL = {"original": "Original", "coverage": "Contrast-specific >=3/5",
         "biology": "Biological exclusions", "combined": "Combined"}


def run_refit(cfg, out: Path, argv: list[str]) -> dict | None:
    """the refit, in the ProteoFlux environment. Returns its metadata or None."""
    py = os.environ.get("PROTEOFLUX_PY", cfg.get("refit", {}).get("python", ""))
    src = os.environ.get("PROTEOFLUX_SRC", cfg.get("refit", {}).get("source", ""))
    meta_path = cfg["output_dir"] / "filtering" / "refit" / "refit_meta.json"
    if not py or not Path(py).exists():
        print("  PROTEOFLUX_PY not set or missing; skipping refit")
        return json.loads(meta_path.read_text()) if meta_path.exists() else None
    env = dict(os.environ)
    if src:
        env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
    cmd = [py, str(Path(__file__).resolve().parent / "pf_refit.py")] + argv
    print("  running the refit:", " ".join(cmd))
    r = subprocess.run(cmd, env=env, text=True, capture_output=True)
    sys.stdout.write("".join(f"    {l}\n" for l in r.stdout.strip().splitlines()))
    if r.returncode != 0:
        sys.stderr.write(r.stderr[-3000:])
        raise SystemExit("pf_refit.py failed; the refit not produced")
    return json.loads(meta_path.read_text())


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    out = pfx.ensure_outdir(cfg, "filtering/contrast")
    a = pfx.load_h5ad(cfg)
    conds, contrasts = cfg["conditions"], cfg["contrasts"]
    ids = pd.Index(a.var_names.astype(str), name="protein_id")
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg.get("log2fc_threshold", 1.0))
    kmin = int(cfg["filtering"]["min_observed_per_condition"])
    obs = pfx.observed_counts(a, conds)

    matches = pfx.biological_exclusions(a, cfg)
    global_sets = pfx.filter_sets(a, cfg, matches)
    sets = pfx.contrast_filter_sets(a, cfg, matches)
    excluded = np.isin(ids.to_numpy(), sorted(set(matches["protein_id"])))
    ev = pfx.evidence_tiers(a, cfg)

    # ----------------------------------------------------------------- #
    # 1 - global versus contrast-specific coverage
    # ----------------------------------------------------------------- #
    rows = []
    for cn in contrasts:
        ca, cb = pfx.contrast_conditions(cn)
        g, c = global_sets["coverage"], sets[cn]["coverage"]
        sig = ev[ev.contrast == cn].set_index("feature").loc[ids].significant.to_numpy()
        rows.append({
            "contrast": cn, "conditions_used": f"{ca}, {cb}",
            "total_protein_groups": int(a.n_vars),
            "pass_global_filter": int(g.sum()),
            "pass_contrast_filter": int(c.sum()),
            "rescued_by_contrast_filter": int((c & ~g).sum()),
            "lost_versus_global": int((g & ~c).sum()),
            "originally_significant": int(sig.sum()),
            "originally_significant_retained": int((sig & c).sum()),
            "originally_significant_excluded": int((sig & ~c).sum()),
            "originally_significant_rescued_vs_global": int((sig & c & ~g).sum()),
        })
    comparison = pd.DataFrame(rows)
    comparison.to_csv(out / "global_vs_contrast_filter.csv", index=False)

    # which proteins are rescued, and why
    resc = []
    for cn in contrasts:
        ca, cb = pfx.contrast_conditions(cn)
        other = [c for c in conds if c not in (ca, cb)][0]
        m = sets[cn]["coverage"] & ~global_sets["coverage"]
        sub = ev[ev.contrast == cn].set_index("feature").loc[ids]
        resc.append(pd.DataFrame({
            "contrast": cn, "protein_id": ids[m],
            "gene_names": a.var["GENE_NAMES"].to_numpy()[m]
            if "GENE_NAMES" in a.var else "",
            "observed_" + ca: obs[ca].to_numpy()[m],
            "observed_" + cb: obs[cb].to_numpy()[m],
            "blocking_condition": other,
            "observed_blocking": obs[other].to_numpy()[m],
            "log2fc": sub.log2fc.to_numpy()[m],
            "q_original": sub.qvalue.to_numpy()[m],
            "significant_original": sub.significant.to_numpy()[m],
            "biologically_excluded": excluded[m],
        }))
    rescued = pd.concat(resc, ignore_index=True)
    rescued.to_csv(out / "rescued_proteins.csv", index=False)

    # ----------------------------------------------------------------- #
    # 2 - the descriptive analysis: filter the shipped results, statistics untouched.
    #     significant_original_q is the current headline; the recomputed-BH
    #     columns beside it are an exploratory sensitivity check.
    # ----------------------------------------------------------------- #
    a_rows, a_long = [], []
    for cn in contrasts:
        sub = ev[ev.contrast == cn].set_index("feature").loc[ids]
        p = sub.pvalue.to_numpy()
        big = np.abs(sub.log2fc.to_numpy()) >= fcthr
        for s in STRATEGIES:
            keep = sets[cn][s]
            q = np.full(a.n_vars, np.nan)
            q[keep] = pfx.bh(p[keep])
            a_rows.append({
                "contrast": cn, "strategy": s, "testing_universe": int(keep.sum()),
                "significant_original_q": int((sub.significant.to_numpy() & keep).sum()),
                "significant_recomputed_bh": int(np.nansum(q < thr)),
                "significant_q_and_fc": int(np.nansum((q < thr) & big)),
                "lost_by_removal": int((sub.significant.to_numpy() & ~keep).sum()),
                "gained_by_smaller_universe": int(np.nansum(
                    (q < thr) & ~sub.significant.to_numpy())),
            })
            a_long.append(pd.DataFrame({
                "protein_id": ids, "contrast": cn, "strategy": s, "retained": keep,
                "log2fc": sub.log2fc.to_numpy(), "pvalue": p,
                "q_original": sub.qvalue.to_numpy(), "q_recomputed": q,
                "passes_fc_threshold": big,
            }))
    analysis_a = pd.DataFrame(a_rows)
    analysis_a.to_csv(out / "analysis_a_by_strategy.csv", index=False)
    a_per_protein = pd.concat(a_long, ignore_index=True)
    a_per_protein.to_csv(out / "analysis_a_per_protein.csv.gz", index=False)

    # ----------------------------------------------------------------- #
    # 3 - normalisation under contrast-specific filtering
    # ----------------------------------------------------------------- #
    noff = []
    for cn in contrasts:
        ca, cb = pfx.contrast_conditions(cn)
        smask = a.obs["CONDITION"].astype(str).isin([ca, cb]).to_numpy()
        base = pfx.median_normalisation_offsets(a, None)
        for s in STRATEGIES:
            off = pfx.median_normalisation_offsets(a, sets[cn][s])
            noff.append(pd.DataFrame({
                "contrast": cn, "strategy": s,
                "sample": [x.split("_")[0] for x in a.obs_names.astype(str)],
                "condition": a.obs["CONDITION"].astype(str).to_numpy(),
                "in_contrast": smask,
                "offset": off, "delta_vs_unfiltered": off - base,
                "n_proteins": int(sets[cn][s].sum()),
            }))
    norm = pd.concat(noff, ignore_index=True)
    norm.to_csv(out / "normalisation_by_contrast.csv", index=False)

    # ----------------------------------------------------------------- #
    # 4 - biological-exclusion reconciliation (one authoritative count)
    # ----------------------------------------------------------------- #
    recon = reconcile(cfg, a, matches, excluded, global_sets, sets, contrasts)
    recon.to_csv(out / "exclusion_reconciliation.csv", index=False)

    # ----------------------------------------------------------------- #
    # 5 - the refit
    # ----------------------------------------------------------------- #
    meta = run_refit(cfg, out, argv)
    refit_path = cfg["output_dir"] / "filtering" / "refit" / "refit_long.csv.gz"
    refit = pd.read_csv(refit_path) if refit_path.exists() else None
    analysis_b = None
    if refit is not None:
        analysis_b = (refit.assign(
                          significant=lambda d: d.q_refit < thr,
                          significant_fc=lambda d: (d.q_refit < thr)
                          & (d.log2fc_refit.abs() >= fcthr))
                      .groupby(["contrast", "strategy"])
                      .agg(tested=("protein_id", "size"),
                           significant_refit=("significant", "sum"),
                           significant_refit_q_and_fc=("significant_fc", "sum"))
                      .reset_index())
        analysis_b.to_csv(out / "analysis_b_by_strategy.csv", index=False)

    # ----------------------------------------------------------------- #
    # 6 - integrated workbook
    # ----------------------------------------------------------------- #
    master = build_master(a, cfg, ids, obs, conds, contrasts, sets, global_sets,
                          excluded, ev, refit, thr)
    master.to_csv(out / "integrated_results.csv.gz", index=False)
    with pd.ExcelWriter(out / "CONTRAST_FILTERING.xlsx", engine="openpyxl") as xw:
        comparison.to_excel(xw, sheet_name="Filter comparison", index=False)
        analysis_a.to_excel(xw, sheet_name="the filtered analysis counts", index=False)
        if analysis_b is not None:
            analysis_b.to_excel(xw, sheet_name="the refit counts", index=False)
        rescued.to_excel(xw, sheet_name="Rescued proteins", index=False)
        norm.to_excel(xw, sheet_name="Normalisation", index=False)
        recon.to_excel(xw, sheet_name="Exclusion reconciliation", index=False)
        master.to_excel(xw, sheet_name="Integrated results", index=False)

    report(cfg, a, out, comparison, analysis_a, analysis_b, rescued, norm, recon,
           meta, kmin, thr, fcthr)
    print(f"wrote {out/'CONTRAST_FILTERING.xlsx'} and 7 tables")
    return 0


def reconcile(cfg, a, matches, excluded, global_sets, sets, contrasts) -> pd.DataFrame:
    """One table that explains every biological-exclusion count that appears in
    any output, so the numbers can be checked against each other."""
    named, kw = pfx._pi_rules(cfg)
    pi = pd.concat([named, kw], ignore_index=True)
    rows = [
        {"quantity": "rules on the worksheet", "value": int(len(pi)),
         "definition": f"rows of Sheet1 with a Name ({len(named)} explicit names, "
                       f"{len(kw)} keyword rules)"},
        {"quantity": "occurrences the worksheet expects", "value": int(pi["Number of times appearing"].sum()),
         "definition": "sum of the worksheet's own 'Number of times appearing' column"},
        {"quantity": "protein x rule matches found", "value": int(len(matches)),
         "definition": "one row per (protein, rule) hit; a protein can match two rules"},
        {"quantity": "distinct proteins excluded", "value": int(excluded.sum()),
         "definition": "the only count that changes the protein set"},
        {"quantity": "proteins retained after exclusion", "value": int(a.n_vars - excluded.sum()),
         "definition": f"{a.n_vars} total minus the distinct excluded proteins"},
        {"quantity": "excluded proteins passing the global filter", "value":
         int((excluded & global_sets["coverage"]).sum()),
         "definition": "removed by biology although coverage would have kept them"},
    ]
    for cn in contrasts:
        rows.append({"quantity": f"excluded proteins passing the {cn} filter",
                     "value": int((excluded & sets[cn]["coverage"]).sum()),
                     "definition": "contrast-specific coverage would have kept them"})
    df = pd.DataFrame(rows)
    df["note"] = ""
    dup = int(len(matches) - excluded.sum())
    df.loc[df.quantity == "protein x rule matches found", "note"] = (
        f"exceeds the distinct-protein count by {dup}, which is the number of "
        "proteins matching more than one rule")
    return df


def build_master(a, cfg, ids, obs, conds, contrasts, sets, global_sets, excluded,
                 ev, refit, thr) -> pd.DataFrame:
    """One row per protein group: evidence, filter status, original and refit stats."""
    var = a.var
    m = pd.DataFrame({"protein_id": ids.to_numpy()})
    for col, name in (("GENE_NAMES", "gene_names"),
                      ("PROTEIN_DESCRIPTIONS", "description"),
                      ("PRECURSORS_USED", "precursors_used")):
        if col in var:
            m[name] = var[col].to_numpy()
    for c in conds:
        m[f"observed_{c}"] = obs[c].to_numpy()
    m["passes_global_filter"] = global_sets["coverage"]
    m["biologically_excluded"] = excluded
    for cn in contrasts:
        m[f"passes_{cn}"] = sets[cn]["coverage"]
    # reason for exclusion, per contrast
    k = int(cfg["filtering"]["min_observed_per_condition"])
    for cn in contrasts:
        ca, cb = pfx.contrast_conditions(cn)
        why = np.where(
            sets[cn]["coverage"], "",
            np.where((obs[ca].to_numpy() < k) & (obs[cb].to_numpy() < k),
                     f"<{k} observed in {ca} and {cb}",
                     np.where(obs[ca].to_numpy() < k, f"<{k} observed in {ca}",
                              f"<{k} observed in {cb}")))
        m[f"exclusion_reason_{cn}"] = np.where(excluded & (why == ""),
                                               "biological exclusion",
                                               np.where(excluded, why + "; biological exclusion", why))
    for cn in contrasts:
        sub = ev[ev.contrast == cn].set_index("feature").loc[ids]
        m[f"log2fc_{cn}"] = sub.log2fc.to_numpy()
        m[f"q_original_{cn}"] = sub.qvalue.to_numpy()
        m[f"significant_original_{cn}"] = sub.significant.to_numpy()
        m[f"passes_fc_threshold_{cn}"] = np.abs(sub.log2fc.to_numpy()) >= float(
            cfg.get("log2fc_threshold", 1.0))
    if refit is not None:
        for cn in contrasts:
            for s in ("coverage", "combined"):
                r = refit[(refit.contrast == cn) & (refit.strategy == s)]
                r = r.set_index("protein_id").reindex(ids)
                m[f"log2fc_refit_{s}_{cn}"] = r.log2fc_refit.to_numpy()
                m[f"q_refit_{s}_{cn}"] = r.q_refit.to_numpy()
            d = m[f"log2fc_refit_coverage_{cn}"] - m[f"log2fc_{cn}"]
            m[f"delta_log2fc_{cn}"] = d
            m[f"significant_refit_coverage_{cn}"] = m[f"q_refit_coverage_{cn}"] < thr
    return m


def report(cfg, a, out, comparison, analysis_a, analysis_b, rescued, norm, recon,
           meta, kmin, thr, fcthr):
    L = []
    w = L.append
    prov = pfx.provenance(cfg, a)
    w("# Contrast-specific filtering - results\n")
    w(f"Generated by `04b_contrast_filtering.py` from `{Path(prov['inputs']['h5ad']['path']).name}`.\n")
    w(f"A protein is eligible for a contrast when it has at least **{kmin} observed "
      "values in each of that contrast's two conditions**, counted on "
      "`layers['raw']` before imputation. The third condition is not consulted.\n")

    w("\n## 1 Global versus contrast-specific coverage\n")
    w(comparison.to_markdown(index=False))

    w("\n\n## 2 the descriptive analysis - filtering the shipped ProteoFlux results\n")
    w("**Current definition.** Fold changes, p-values, BH q-values and the model are "
      "ProteoFlux's own and are not recomputed; the filter changes only which "
      "proteins are reported. `significant_original_q` is therefore the headline "
      "column, and it is what S5 and F3 draw.\n\n"
      "**Exploratory, not current.** `significant_recomputed_bh` re-applies "
      "Benjamini-Hochberg to the original p-values inside each strategy's testing "
      "universe, and `significant_q_and_fc` is that column plus "
      f"|log2 fold change| >= {fcthr:g}. Both are kept as a sensitivity check on the "
      "multiple-testing correction and are drawn in no figure.\n")
    w(analysis_a.to_markdown(index=False))

    if analysis_b is not None:
        w("\n\n## 3 the refit - refit after filtering\n")
        c = (meta or {}).get("control_full", {})
        if c:
            w("Control: refitting the shipped analysis unchanged (15 samples, all "
              f"{a.n_vars} proteins, one design) reproduces the shipped statistics to "
              f"max |dlog2fc| = {c['log2fc']:.1e}, max |dq| = {c['q_ebayes']:.1e}, "
              f"and the same significant counts {c['significant_refit']} "
              f"for {c['contrast_order']}. The refit code is therefore ProteoFlux's "
              "own behaviour, not an approximation of it.\n")
        w("\nEach refit below uses only its contrast's 10 samples, so the residual "
          "df is 8 rather than 12 and the eBayes prior is estimated from that pair "
          "alone. The `original` row is the control for that change: it applies no "
          "protein filter, so the difference between `original` and `coverage` is "
          "the filtering effect, and the difference between `original` and the "
          "shipped result is the pairwise-model effect.\n")
        w(analysis_b.to_markdown(index=False))

    w("\n\n## 4 Normalisation\n")
    g = (norm[norm.strategy != "original"]
         .groupby(["contrast", "strategy", "condition"]).delta_vs_unfiltered
         .median().round(4).reset_index())
    w(g.pivot(index=["contrast", "strategy"], columns="condition",
              values="delta_vs_unfiltered").to_markdown())

    w("\n\n## 5 Biological-exclusion reconciliation\n")
    w(recon.to_markdown(index=False))

    w("\n\n## 6 Rescued proteins\n")
    for cn in cfg["contrasts"]:
        r = rescued[rescued.contrast == cn]
        w(f"\n- **{cn}**: {len(r)} proteins rescued; "
          f"{int(r.significant_original.sum())} of them were significant in the "
          f"shipped results.")
    (out / "CONTRAST_FILTERING_REPORT.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
