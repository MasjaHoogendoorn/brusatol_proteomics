#!/usr/bin/env python
"""Run NS001_brusatol.ipynb from top to bottom and save it with its outputs
(the same as "Restart kernel and run all" in Jupyter).

    python scripts/run_notebook.py

Takes about a minute. Fits nothing: the model fits come from output/statistics/.
"""
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NB = ROOT / "NS001_brusatol.ipynb"

if __name__ == "__main__":
    nb = nbformat.read(NB, as_version=4)
    NotebookClient(nb, timeout=1800, kernel_name="python3",
                   resources={"metadata": {"path": str(ROOT)}}).execute()
    nbformat.write(nb, NB)
    print(f"ran and saved {NB.name}")
