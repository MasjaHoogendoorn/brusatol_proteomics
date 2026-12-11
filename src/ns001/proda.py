"""Run the proDA fits in R (src/ns001/R/proda.R) from Python."""
from __future__ import annotations

import subprocess
from pathlib import Path

from . import config as C


def run(design: str, folder: Path) -> None:
    """design: 'three_condition' or 'pairwise'. The R script reads metadata.tsv and the
    normalised matrices in `folder` and writes its results there."""
    cmd = [C.RSCRIPT, str(C.R_SCRIPT), design, str(folder)]
    with open(Path(folder) / f"proda_{design}.log", "w") as fh:
        res = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        raise RuntimeError(f"proDA ({design}) failed; see proda_{design}.log in {folder}")
