#!/usr/bin/env python
"""Normalise the data and fit the proDA models, from input/ only.

    python scripts/fit_models.py              writes output/statistics/ (about 5 minutes)
    python scripts/fit_models.py --to DIR     writes to DIR instead (to check reproducibility)

Writes:
  metadata.tsv                      the 15 runs and their conditions
  matrix_all_proteins.tsv           log2 intensities, median normalisation over all proteins
  matrix_common_reference.tsv       the same with the common-reference median normalisation
  normalisation_shifts.csv          the constant added to each run by each normalisation
  proda_three_condition.tsv.gz      one model of WT, A and B, both normalisations
  proda_pairwise.tsv.gz             one model per comparison, both normalisations
  proda_*_priors.tsv, software_versions.txt, proda_*.log

The primary analysis is proda_three_condition.tsv.gz with normalisation = common_reference.
The other fits are used only in the methodological evaluation. The two limma result files
in output/statistics/ are not made here (see README.md).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ns001 import config as C, inputs, normalisation as N, proda  # noqa: E402


def normalise(out: Path) -> None:
    lg = N.log2(inputs.raw())
    norm_all, shift_all = N.all_proteins_median(lg)
    norm_cc, shift_cc, n_ref = N.common_reference_median(lg)
    assert (norm_all.isna() == lg.isna()).all().all() and (norm_cc.isna() == lg.isna()).all().all()
    # our all-proteins normalisation must equal the Biozentrum's (stored in single precision)
    diff = float(np.nanmax(np.abs(norm_all - inputs.biozentrum_normalised()).to_numpy()))
    assert diff < 1e-5, diff
    out.mkdir(parents=True, exist_ok=True)
    inputs.metadata().to_csv(out / "metadata.tsv", sep="\t", index=False)
    for name, m in (("all_proteins", norm_all), ("common_reference", norm_cc)):
        m.rename_axis("protein_id").to_csv(out / f"matrix_{name}.tsv", sep="\t", na_rep="NA")
    pd.DataFrame({"sample": lg.columns, "shift_all_proteins": shift_all.values,
                  "shift_common_reference": shift_cc.values}).to_csv(out / "normalisation_shifts.csv", index=False)
    print(f"normalised {len(lg)} protein groups x {lg.shape[1]} runs; common reference: {n_ref} proteins; "
          f"difference from the Biozentrum's normalisation: {diff:.1e}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--to", type=Path, default=C.STATISTICS)
    out = ap.parse_args().to.resolve()
    normalise(out)
    for design in ("three_condition", "pairwise"):
        t0 = time.time()
        proda.run(design, out)
        print(f"proDA {design.replace('_', '-')}: {time.time() - t0:.0f} s")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
