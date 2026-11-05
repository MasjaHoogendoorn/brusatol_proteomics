#!/usr/bin/env python
"""Stage 8 - the delivered analysis against two alternatives, per contrast.

Three of the 2x2's four analyses, for a reader who needs to see why the
delivered hit list is so much longer than proDA's:

  Biozentrum                       original median normalisation + lc_conmed + limma
  Common-reference normalisation   median over the 2117 complete-case proteins,
                                   same imputation and same limma fit
  proDA                            original normalisation, proDA's dropout model

The fourth, common-reference + proDA, stays a supplementary sensitivity column:
it is in the workbook and in the hover, not in the three-panel figure.

NOTHING IS REFITTED HERE. Every statistic is read from
results/two_by_two/integrated_per_protein.csv.gz, which stage 7 produced and
tests/test_two_by_two.py validates. Each method keeps its own log2FC and its own
q-value; no BH is re-applied for plotting; no protein is filtered out before
plotting; the PI biological exclusions and the >=3/5 coverage rule annotate and
filter nothing.

Outputs -> results/figures/method_comparison/
           results/method_comparison/method_comparison.xlsx

Usage:  python 08_method_comparison.py [config.yaml]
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
    F.check_palette(cfg)

    figdir = pfx.ensure_outdir(cfg, "figures/method_comparison")
    tabdir = pfx.ensure_outdir(cfg, "method_comparison")
    manifest, per_contrast = [], {}

    print("method-comparison figures ->", figdir)
    for cn in cfg["contrasts"]:
        sets, rows = F.method_comparison_figure(cfg, figdir, manifest, long, cn, pfx)
        per_contrast[cn] = (sets, rows)

    try:
        import plotly  # noqa: F401
    except ImportError:
        print("plotly absent; skipping the interactive comparisons")
    else:
        for cn in cfg["contrasts"]:
            F.method_comparison_interactive(cfg, figdir, long, cn, pfx)

    xl = F.method_comparison_workbook(cfg, tabdir, long, per_contrast, pfx)
    print(f"  {xl.name}")

    cap = figdir / "CAPTIONS.md"
    L = ["# Method-comparison figures\n",
         "Three of the four analyses of the 2x2 (stage 7), per contrast. Every "
         "statistic is that analysis's own; nothing is recomputed, filtered or "
         "re-corrected for plotting. Drawn by `08_method_comparison.py` through "
         "`pfxfig.py`, and checked by `tests/test_method_comparison.py`.\n",
         f"All files are {cfg['figures'].get('width_mm', 180)}-mm-contract figures "
         "widened to 240 mm for A4-landscape reading, exported as "
         f"{', '.join(cfg['figures']['formats'])} (PNG at "
         f"{cfg['figures']['png_dpi']} dpi) with editable text, plus a "
         "self-contained interactive HTML each.\n"]
    for name, caption in manifest:
        L += [f"\n## `{name}`\n", caption, "\n"]
    cap.write_text("\n".join(L))
    print(f"wrote {cap}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
