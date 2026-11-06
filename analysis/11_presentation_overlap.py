#!/usr/bin/env python
"""Stage 11 - presentation slides: which proteins survive every approach?

Three slides, one per contrast. Each holds five volcano plots - the five
analytical configurations as they EXIST in this project - and a summary of the
protein groups significant in all five.

The five configurations, and the filter actually applied to each:

  A  original normalisation + lc_conmed + limma      no filter   (as delivered)
  B  common-reference normalisation + same model     coverage + biology
  C  original normalisation + same model             coverage + biology
  D  original normalisation + proDA                  NO FILTER AVAILABLE
  E  common-reference normalisation + proDA          NO FILTER AVAILABLE

Two things a reader has to know, and the figure says both:

  * the filter on B and C is DESCRIPTIVE - it removes protein groups and
    changes no statistic - so A and C carry identical numbers and differ only
    in which groups are shown. Within the overlap-eligible set they are the
    same analysis, so the five-way intersection is effectively four-way.
  * no coverage- or biology-filtered proDA fit exists anywhere in this project.
    D and E are therefore unfiltered, and the five panels do not share one
    tested universe. Overlap is assessed only among groups with a valid result
    in all five, and that count is reported.

Nothing is fitted or recomputed; everything is read from stage 7's validated
table.

Outputs -> results/figures/presentation/  PDF, SVG, PNG and a hoverable HTML
           results/presentation/          the overlap and the counts, as CSV

Usage:  python 11_presentation_overlap.py [config.yaml]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pfx
import pfxfig as F


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    src = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    if not src.exists():
        raise SystemExit(f"{src} absent; run 07_two_by_two.py and 07b first")
    long = pd.read_csv(src, dtype={"protein_id": str})
    F.style()
    figdir = pfx.ensure_outdir(cfg, "figures/presentation")
    tabdir = pfx.ensure_outdir(cfg, "presentation")
    thr = float(cfg["qvalue_threshold"])

    manifest, summary = [], []
    print("presentation slides ->", figdir)
    for cn in cfg["contrasts"]:
        s, uni, sig, eligible, shared, agree = F.five_overlap_slide(
            cfg, figdir, manifest, long, cn, pfx)
        pretty = cn.replace("_vs_", " vs ")
        for name, k, filt, label, note in F.FIVE:
            summary.append({
                "contrast": pretty, "configuration": name,
                "normalisation+model": label, "filter": note,
                "protein groups tested": len(uni[name]),
                "significant": len(sig[name]),
                "significant but not in all five": len(sig[name] - shared),
            })
        summary.append({
            "contrast": pretty, "configuration": "— eligible for overlap",
            "normalisation+model": "valid result in all five", "filter": "",
            "protein groups tested": len(eligible), "significant": "",
            "significant but not in all five": ""})
        summary.append({
            "contrast": pretty, "configuration": "— significant in all five",
            "normalisation+model": "", "filter": "",
            "protein groups tested": "", "significant": len(shared),
            "significant but not in all five": ""})
        summary.append({
            "contrast": pretty, "configuration": "— same direction in all five",
            "normalisation+model": "", "filter": "",
            "protein groups tested": "", "significant": len(agree),
            "significant but not in all five": ""})

        # the overlapping groups, with every approach's numbers. The columns
        # are built up front so a contrast with no overlap still writes a
        # readable header rather than a zero-byte file.
        cols = ["protein_id", "gene_names", "description"]
        for name, _, _, label, note in F.FIVE:
            cols += [f"{name}_{label} [{note}] log2FC",
                     f"{name}_{label} [{note}] q"]
        cols += ["same_direction_in_all_five", "higher_in"]
        rows = []
        for pid in sorted(shared):
            r = {"protein_id": pid,
                 "gene_names": s.loc[pid, "gene_names"],
                 "description": s.loc[pid, "description"]}
            fcs = []
            for name, k, _, label, note in F.FIVE:
                fc = float(s.loc[pid, f"log2fc_{k}"])
                fcs.append(fc)
                r[f"{name}_{label} [{note}] log2FC"] = fc
                r[f"{name}_{label} [{note}] q"] = float(s.loc[pid, f"q_{k}"])
            r["same_direction_in_all_five"] = bool(
                np.all(np.sign(fcs) == np.sign(fcs[0])))
            r["higher_in"] = (pfx.contrast_conditions(cn)[0] if fcs[0] > 0
                              else pfx.contrast_conditions(cn)[1])
            rows.append(r)
        pd.DataFrame(rows, columns=cols).to_csv(
            tabdir / f"overlap_five_{cn}.csv", index=False)

        try:
            import plotly  # noqa: F401
        except ImportError:
            print("  plotly absent; skipping the interactive slide")
        else:
            F.five_overlap_interactive(cfg, figdir, long, cn, pfx)

    pd.DataFrame(summary).to_csv(tabdir / "overlap_summary.csv", index=False)
    cap = figdir / "CAPTIONS.md"
    L = ["# Presentation slides: overlap across five analytical approaches\n",
         "Five configurations per contrast, as they exist in this project. The filter "
         "on B and C is descriptive and changes no statistic; no coverage- or "
         "biology-filtered proDA fit exists, so D and E are unfiltered. Nothing is "
         "recomputed. Drawn by `11_presentation_overlap.py` through `pfxfig.py`; "
         "checked by `tests/test_presentation_overlap.py`.\n",
         f"Significance is q < {thr:g} throughout, each approach against its own "
         "q-value.\n"]
    for name, caption in manifest:
        L += [f"\n## `{name}`\n", caption, "\n"]
    cap.write_text("\n".join(L))
    print(f"wrote {cap}")
    print(f"wrote {tabdir}/overlap_summary.csv and overlap_five_<contrast>.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
