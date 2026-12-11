#!/usr/bin/env python
"""Write the figures and tables without running the notebook.

Reads input/ and output/statistics/ (fits nothing) and writes the same files as
NS001_brusatol.ipynb:
  output/figures/Figure1-6                    PDF, SVG, EPS and 600 dpi PNG
  output/supplementary/Supplementary_Figure1  the same formats
  output/figures/volcano_interactive.html     Figure 4a-c as an interactive page
  output/tables/*.csv        see README.md

    python scripts/make_figures_and_tables.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ns001 import config as C, data, figures as F, inputs, interactive, results as R, style as S  # noqa: E402


def main():
    S.use_style()
    d = data.load()
    for registry, directory in ((F.FIGURES, C.FIGURES), (F.SUPPLEMENTARY, C.SUPPLEMENTARY)):
        for name, draw in registry.items():
            fig, _ = draw(d)
            S.save(fig, name, directory)
            plt.close(fig)
            print(f"{name} written")
    interactive.write(d, inputs.biological_exclusion_rules(), C.FIGURES / "volcano_interactive.html")
    print("volcano_interactive.html written")
    C.TABLES.mkdir(parents=True, exist_ok=True)
    for name, table in R.tables(d).items():
        table.to_csv(C.TABLES / f"{name}.csv", index=False)
        print(f"tables/{name}.csv written")


if __name__ == "__main__":
    main()
