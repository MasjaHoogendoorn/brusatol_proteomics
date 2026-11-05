#!/usr/bin/env python
"""Stage 9 - how often each protein was detected, by condition.

An exploratory view of measurement coverage. It fits nothing, tests nothing and
changes no existing result: it counts, per protein and per contrast, how many
replicates carried a quantified intensity in each of the two conditions, and
lays those counts out as a grid.

Detection = a finite value in `layers['raw']`, the unimputed protein-level
matrix. That layer holds 7117 missing cells and NO exact zeros, so "not
measured" and "measured as zero" cannot be confused. `layers['X']` is fully
imputed and is never read here. The definition is `pfx.observed_counts`, the
same one stages 4, 4b and 7 use.

Every protein group in the analysis universe (all 3582) lands in exactly one
cell of each contrast, including those detected in neither of a contrast's two
conditions - they were quantified in the third condition, and they occupy the
0,0 cell rather than being dropped.

Outputs -> results/figures/detection/   PDF, SVG, PNG and a clickable HTML
           results/detection/           one CSV per contrast

Usage:  python 09_detection_heatmap.py [config.yaml]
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
    a = pfx.load_h5ad(cfg)
    F.style()
    figdir = pfx.ensure_outdir(cfg, "figures/detection")
    tabdir = pfx.ensure_outdir(cfg, "detection")

    src = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    stats = (pd.read_csv(src, dtype={"protein_id": str}) if src.exists()
             else pd.DataFrame(columns=["protein_id", "contrast"]))
    if not src.exists():
        print("  2x2 table absent; the table will carry detection only, no statistics")

    manifest = []
    print("detection heatmaps ->", figdir)
    for cn in cfg["contrasts"]:
        cells = F.detection_cells(a, cfg, cn, pfx)
        M = F.detection_heatmap(cfg, figdir, manifest, cells, cn, pfx)
        assert int(M.sum()) == a.n_vars, f"{cn}: cells do not cover the universe"

        # machine-readable: every protein, its counts, its cell
        out = cells.copy()
        out.insert(1, "gene_names", a.var["GENE_NAMES"].astype(str)
                   .reindex(out.protein_id).to_numpy())
        out.to_csv(tabdir / f"detection_cells_{cn}.csv", index=False)

        try:
            import plotly  # noqa: F401
        except ImportError:
            print("  plotly absent; skipping the interactive heatmap")
        else:
            F.detection_heatmap_interactive(cfg, figdir, a, cells, stats, cn, pfx)

    cap = figdir / "CAPTIONS.md"
    L = ["# Detection heatmaps\n",
         "Exploratory measurement coverage, one figure per contrast. Detection is a "
         "quantified intensity in the unimputed `layers['raw']`; imputed values are "
         "never consulted and that layer contains no zeros. Nothing here is a test of "
         "differential abundance. Drawn by `09_detection_heatmap.py` through "
         "`pfxfig.py`; checked by `tests/test_detection.py`.\n"]
    for name, caption in manifest:
        L += [f"\n## `{name}`\n", caption, "\n"]
    cap.write_text("\n".join(L))
    print(f"wrote {cap}")
    print(f"wrote {tabdir}/detection_cells_<contrast>.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
