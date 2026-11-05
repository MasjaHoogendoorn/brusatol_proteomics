#!/usr/bin/env python
"""Stage 10 - the conclusion figure: filtered Biozentrum against proDA.

One protein set, two methods, and what they agree on. Three panels per
contrast: the delivered ProteoFlux result on the coverage-filtered set, proDA
on exactly the same proteins, and the overlap of the two hit lists.

Nothing is fitted or recomputed. Both panels read stage 7's validated table,
each method keeping its own log2 fold change and its own q-value. The coverage
filter is the contrast-specific >=3/5 rule applied DESCRIPTIVELY - it changes
only which proteins are drawn, so the Biozentrum counts here reproduce stage
4b's descriptive numbers exactly.

Outputs -> results/figures/conclusion/   PDF, SVG, PNG and a hoverable HTML
           results/conclusion/           the agreed proteins, per contrast

Usage:  python 10_conclusion.py [config.yaml]
"""
from __future__ import annotations

import sys
from pathlib import Path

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
    figdir = pfx.ensure_outdir(cfg, "figures/conclusion")
    tabdir = pfx.ensure_outdir(cfg, "conclusion")

    manifest, summary = [], []
    print("conclusion figures ->", figdir)
    for cn in cfg["contrasts"]:
        s, sets = F.conclusion_figure(cfg, figdir, manifest, long, cn, pfx)
        B, P = sets["all_impute"], sets["all_proda"]
        shared = B & P
        summary.append({
            "contrast": cn.replace("_vs_", " vs "),
            "protein groups after the >=3/5 coverage filter": len(s),
            "Biozentrum significant": len(B),
            "proDA significant": len(P),
            "significant in both": len(shared),
            "Biozentrum only": len(B - P),
            "proDA only": len(P - B),
        })
        t = s.loc[sorted(shared)] if shared else s.iloc[:0]
        keep = ["gene_names", "description",
                *[f"observed_{c}" for c in cfg["conditions"]],
                "log2fc_all_impute", "q_all_impute",
                "log2fc_all_proda", "q_all_proda", "biologically_excluded"]
        t[keep].to_csv(tabdir / f"agreed_{cn}.csv")

        try:
            import plotly  # noqa: F401
        except ImportError:
            print("  plotly absent; skipping the interactive conclusion")
        else:
            F.conclusion_interactive(cfg, figdir, long, cn, pfx)

    pd.DataFrame(summary).to_csv(tabdir / "agreement_summary.csv", index=False)
    cap = figdir / "CAPTIONS.md"
    L = ["# Conclusion figures\n",
         "The delivered Biozentrum analysis and proDA on one coverage-filtered "
         "protein set, per contrast. Every statistic is the named method's own; the "
         "filter is descriptive and nothing is recomputed. Drawn by `10_conclusion.py` "
         "through `pfxfig.py`; checked by `tests/test_conclusion.py`.\n"]
    for name, caption in manifest:
        L += [f"\n## `{name}`\n", caption, "\n"]
    cap.write_text("\n".join(L))
    print(f"wrote {cap}")
    print(f"wrote {tabdir}/agreement_summary.csv and agreed_<contrast>.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
