"""Load the data and the model fits that the notebook, figures and analysis comparison use.
Reads input/ and output/statistics/; fits nothing."""
from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from . import config as C, inputs, normalisation as N, results as R


@dataclass
class NS001:
    meta: pd.DataFrame            # sample, run, condition (15 runs, in WT, A, B order)
    proteins: pd.DataFrame        # gene_names, description per protein group
    detected: pd.DataFrame        # protein x run: measured or not
    log2: pd.DataFrame            # log2 intensities before normalisation (measured values only)
    norm: dict                    # normalisation name -> normalised log2 matrix
    peptides_per_run: pd.DataFrame
    three_condition: pd.DataFrame  # proDA, WT, A and B in one model, both normalisations
    pairwise: pd.DataFrame        # proDA, one model per comparison, both normalisations
    results: pd.DataFrame         # primary analysis with the reporting criteria (results.py)

    @property
    def samples(self):
        return self.meta["sample"].tolist()

    @property
    def condition_of(self):
        return dict(zip(self.meta["sample"], self.meta.condition))

    @property
    def run_of(self):
        return dict(zip(self.meta["sample"], self.meta.run))

    @property
    def complete(self):
        """Protein groups measured in all 15 runs."""
        return self.detected.all(axis=1)

    def runs(self, condition):
        return [s for s in self.samples if self.condition_of[s] == condition]


def _statistics(name, **kw):
    path = C.STATISTICS / name
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing: run `python scripts/fit_models.py` first")
    return pd.read_csv(path, **kw)


def load() -> NS001:
    meta = _statistics("metadata.tsv", sep="\t", dtype=str)
    if inputs.metadata()["sample"].tolist() != meta["sample"].tolist():
        raise ValueError("input/ and output/statistics/ describe different runs: rerun scripts/fit_models.py")
    detected = inputs.detected()
    norm = {}
    for name in C.NORMALISATIONS:
        m = _statistics(f"matrix_{name}.tsv", sep="\t", index_col=0).reindex(detected.index)
        assert list(m.columns) == meta["sample"].tolist() and (m.notna() == detected).all().all()
        norm[name] = m
    proteins = inputs.proteins()
    three = _statistics("proda_three_condition.tsv.gz", sep="\t", dtype={"protein_id": str})
    pairwise = _statistics("proda_pairwise.tsv.gz", sep="\t", dtype={"protein_id": str})
    exclusion = R.exclusion_rules_matched(proteins, inputs.biological_exclusion_rules())
    results = R.result_table(three[three.normalisation == C.NORMALISATION], proteins,
                             R.runs_measured(detected, meta), exclusion)
    return NS001(meta, proteins, detected, N.log2(inputs.raw()).where(detected), norm,
                 inputs.peptides_per_run(), three, pairwise, results)

