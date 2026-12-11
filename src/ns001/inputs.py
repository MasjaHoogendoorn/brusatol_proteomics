"""Read the data in input/: the ProteoFlux result from the Biozentrum (h5ad) and the PI's
list of biological exclusions. Nothing is written. Tables are indexed by protein group
(rows) and MS run (columns), in the order of the h5ad file.
"""
from __future__ import annotations

from functools import lru_cache

import anndata as ad
import numpy as np
import pandas as pd

from . import config as C


@lru_cache(maxsize=1)
def h5ad() -> ad.AnnData:
    if not C.H5AD.exists():
        raise FileNotFoundError(f"{C.H5AD} not found: put the ProteoFlux result in input/")
    return ad.read_h5ad(C.H5AD)


def _layer(x, dtype=None) -> pd.DataFrame:
    a = h5ad()
    x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
    return pd.DataFrame(np.asarray(x, dtype=dtype).T, index=a.var_names.astype(str),
                        columns=a.obs_names.astype(str))


def metadata() -> pd.DataFrame:
    """sample, run (number) and condition of the 15 MS runs."""
    a = h5ad()
    samples = a.obs_names.astype(str)
    return pd.DataFrame({"sample": samples, "run": [s.split("_")[0] for s in samples],
                         "condition": a.obs["CONDITION"].astype(str).to_numpy()})


def raw() -> pd.DataFrame:
    """Protein quantities on the linear scale; NaN = not measured in that run."""
    return _layer(h5ad().layers["raw"], np.float64)


def detected() -> pd.DataFrame:
    """True where the protein was measured (quantified) in the run."""
    r = raw()
    return r.notna() & (r > 0)


def biozentrum_normalised() -> pd.DataFrame:
    """The Biozentrum's own normalised values; used only to check our normalisation."""
    return _layer(h5ad().layers["normalized"], np.float64)


def proteins() -> pd.DataFrame:
    """Gene names and descriptions per protein group."""
    v = h5ad().var
    return pd.DataFrame({"gene_names": v["GENE_NAMES"].astype(object).fillna("").astype(str).to_numpy(),
                         "description": v["PROTEIN_DESCRIPTIONS"].astype(object).fillna("").astype(str).to_numpy()},
                        index=v.index.astype(str))


def peptides_per_run() -> pd.DataFrame:
    """Number of peptides measured per protein group and run."""
    a = h5ad()
    pep = a.uns["peptides"]
    det = pd.DataFrame(np.asarray(pep["raw"]), columns=list(pep["cols"])).notna()
    det["protein_id"] = np.asarray(pep["protein_index"])
    out = det.groupby("protein_id").sum().reindex(a.var_names).fillna(0).astype(int)
    return out[list(a.obs_names.astype(str))]


def biological_exclusion_rules() -> pd.DataFrame:
    """The PI's list as matching rules: an explicit protein name, or every protein whose
    name contains a word. Columns: rule, reason, patterns (lower case)."""
    pi = pd.read_excel(C.BIOLOGICAL_EXCLUSIONS, header=0).dropna(subset=["Name"])
    pi["Name"] = pi["Name"].astype(str)
    is_word = pi["Name"].str.startswith("All proteins with the word")
    pattern = np.where(is_word, pi["Name"].str.extract(r'word "([^"]+)"')[0], pi["Name"])
    pi["patterns"] = [[p.strip().lower() for p in str(s).split(";") if p.strip()] for s in pattern]
    return pi.rename(columns={"Name": "rule", "Reason": "reason"})[["rule", "reason", "patterns"]]
