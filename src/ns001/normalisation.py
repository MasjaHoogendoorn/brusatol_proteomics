"""The two median normalisations, on log2 intensities. Both add one constant to each run;
missing values stay missing. The arithmetic is that of ProteoFlux v1.10.4, the software
the Biozentrum used.

* common reference (primary analysis): each run is shifted so that the median of the proteins
  measured in all 15 runs (2,117 here) is the same in every run; the shift is applied to
  every protein in the run.
* all proteins (the Biozentrum's setting; methodological evaluation): each run is shifted so
  that the median of all proteins measured in that run is the same in every run.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def log2(raw: pd.DataFrame) -> pd.DataFrame:
    """log2 of the linear quantities (floored at 1e-10, as in ProteoFlux)."""
    return pd.DataFrame(np.log2(np.clip(raw.to_numpy(), 1e-10, None)), index=raw.index, columns=raw.columns)


def all_proteins_median(log2_matrix: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Returns the normalised matrix and the shift added to each run."""
    m = log2_matrix.to_numpy()
    medians = np.nanmedian(m, axis=0, keepdims=True)
    shift = np.nanmedian(m) - medians
    out = m + np.where(np.isfinite(medians), shift, 0.0)
    return (pd.DataFrame(out, index=log2_matrix.index, columns=log2_matrix.columns),
            pd.Series(shift.ravel(), index=log2_matrix.columns))


def common_reference_median(log2_matrix: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series, int]:
    """Returns the normalised matrix, the shift added to each run and the number of
    reference proteins."""
    m = log2_matrix.to_numpy()
    complete = np.isfinite(m).all(axis=1)
    n = int(complete.sum())
    if n == 0:
        raise ValueError("no protein is measured in every run, so there is no common reference")
    reference = m[complete, :]
    shift = np.median(reference) - np.median(reference, axis=0, keepdims=True)
    return (pd.DataFrame(m + shift, index=log2_matrix.index, columns=log2_matrix.columns),
            pd.Series(shift.ravel(), index=log2_matrix.columns), n)
