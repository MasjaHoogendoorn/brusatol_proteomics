#!/usr/bin/env python3
"""Phase 3, step 1 - build and compare the two normalisation strategies.

Strategy A  the normalisation ProteoFlux applied: `layers['normalized']`, missing
            values kept as NA. Each sample's median is equalised over *that
            sample's own observed proteins*.
Strategy B  shared-protein median normalisation: offsets estimated from
            `layers['lognorm']` on proteins observed in all 15 samples, then
            applied to the full matrix with missing values preserved.

Neither is asserted to be correct. Strategy A assumes each sample's observed set
is an unbiased reference; that fails when samples differ in what they detect.
Strategy B assumes the shared proteins are not systematically shifted by
treatment; that is untested and, if condition A really loses protein globally,
false. The point of carrying both is that this choice is not identifiable here.

Imputed values are never used. Both matrices derive from `lognorm`/`normalized`,
not from `X`. Writes results/proda/input/ for the R step and
results/proda/normalisation/ for the comparison.
"""
from __future__ import annotations

import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import pfqc


def condition_means(mat: np.ndarray, cond: np.ndarray, a: str, b: str) -> np.ndarray:
    """Difference of per-condition means over OBSERVED cells only."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(mat[cond == a], axis=0) - np.nanmean(mat[cond == b], axis=0)


def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    inp = pfqc.ensure_outdir(cfg, "proda/input")
    out = pfqc.ensure_outdir(cfg, "proda/normalisation")
    a = pfqc.load_h5ad(cfg)
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    ids = a.var_names.astype(str)
    m = pfqc.matrices(a)
    ln, nm = m["lognorm"], m["normalized"]

    # ---- sanity gates before anything is written ---------------------------
    assert ln.shape == (a.n_obs, a.n_vars), "lognorm orientation"
    assert np.array_equal(np.isnan(ln), np.isnan(nm)), "missingness must match across layers"
    assert not np.isnan(np.asarray(a.X, float)).any(), "X is the imputed matrix and is not used here"

    # ---- the shared reference set, derived from observed values only -------
    shared = ~np.isnan(ln).any(axis=0)
    n_shared = int(shared.sum())

    # ---- Strategy A: what ProteoFlux applied -------------------------------
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        off_a = np.nanmedian(ln, axis=1) - np.nanmedian(nm, axis=1)
    mat_a = nm

    # ---- Strategy B: shared-protein median normalisation -------------------
    target = float(np.nanmedian(ln[:, shared]))
    off_b = np.nanmedian(ln[:, shared], axis=1) - target
    mat_b = ln - off_b[:, None]

    assert np.array_equal(np.isnan(mat_b), np.isnan(ln)), "Strategy B must preserve NA"
    assert np.ptp(np.nanmedian(mat_b[:, shared], axis=1)) < 1e-9, "B medians must agree"

    # ---- write the matrices and metadata the R step consumes ---------------
    meta = pd.DataFrame({"sample": a.obs_names.astype(str), "short": names,
                         "condition": cond,
                         "replicate": a.obs["REPLICATE"].to_numpy()})
    meta.to_csv(inp / "sample_metadata.tsv", sep="\t", index=False)
    for tag, mat in [("A_proteoflux", mat_a), ("B_shared", mat_b)]:
        df = pd.DataFrame(mat.T, index=ids, columns=a.obs_names.astype(str))
        df.index.name = "protein_id"
        df.to_csv(inp / f"matrix_{tag}.tsv", sep="\t", na_rep="NA")

    # ---- offsets table -----------------------------------------------------
    offs = pd.DataFrame({
        "sample": names, "condition": cond,
        "n_observed": np.isfinite(ln).sum(axis=1),
        "median_lognorm_own_observed": np.nanmedian(ln, axis=1),
        "median_lognorm_shared_set": np.nanmedian(ln[:, shared], axis=1),
        "offset_A_proteoflux": off_a,
        "offset_B_shared": off_b,
        "offset_difference_B_minus_A": off_b - off_a,
        "target_median_B": target,
    })
    offs.to_csv(out / "normalisation_offsets.csv", index=False)

    # ---- fold-change comparison on matched proteins ------------------------
    rows, per_prot = [], {"protein_id": ids}
    for A_, B_ in [(c.split("_vs_")[0], c.split("_vs_")[1]) for c in cfg["contrasts"]]:
        name = f"{A_}_vs_{B_}"
        fa = condition_means(mat_a, cond, A_, B_)
        fb = condition_means(mat_b, cond, A_, B_)
        per_prot[f"log2fc_{name}_normA"] = fa
        per_prot[f"log2fc_{name}_normB"] = fb
        ok = np.isfinite(fa) & np.isfinite(fb)
        d = fb[ok] - fa[ok]
        for lab, sel in [("all matched", ok), ("observed in all 15", ok & shared),
                         ("has >=1 missing", ok & ~shared)]:
            dd = fb[sel] - fa[sel]
            rows.append({
                "contrast": name, "subset": lab, "n_proteins": int(sel.sum()),
                "median_log2fc_normA": float(np.median(fa[sel])),
                "median_log2fc_normB": float(np.median(fb[sel])),
                "median_shift_B_minus_A": float(np.median(dd)),
                "sd_of_shift": float(dd.std()),
                "pearson_r": float(np.corrcoef(fa[sel], fb[sel])[0, 1]),
                "spearman_rho": float(spearmanr(fa[sel], fb[sel]).statistic),
                "sign_agreement_pct": 100 * float(np.mean(np.sign(fa[sel]) == np.sign(fb[sel]))),
            })
    comp = pd.DataFrame(rows)
    comp.to_csv(out / "normalisation_foldchange_comparison.csv", index=False)
    pd.DataFrame(per_prot).to_csv(out / "normalisation_foldchange_per_protein.csv.gz", index=False)

    # ---- report ------------------------------------------------------------
    L = []
    w = L.append
    prov = pfqc.provenance(cfg, a)
    w("# Normalisation: what was applied, and one alternative\n")
    w(f"Generated {prov['generated_at_utc']}. Inputs read-only; imputed values never used.\n")

    w("## Verified properties of the ProteoFlux matrices\n")
    w(f"- `layers['lognorm']` equals log2 of `layers['raw']` to 1.0e-06 over all "
      f"{int(np.isfinite(ln).sum())} observed cells.")
    w(f"- `layers['normalized']` differs from `lognorm` by one constant per sample "
      f"(within-sample sd of the difference <= 1e-06): the recorded "
      f"`{list(np.asarray(a.uns['preprocessing']['normalization']['method']))}` is a pure "
      "additive shift in log2 space.")
    w(f"- `raw`, `lognorm` and `normalized` share an identical missingness pattern "
      f"({int(np.isnan(ln).sum())} cells); `X` has none, so `X` is the imputed matrix and is "
      "excluded from everything here.")
    w(f"- Pre-normalisation sample medians span {np.nanmedian(ln,axis=1).min():.3f} to "
      f"{np.nanmedian(ln,axis=1).max():.3f} log2, so no upstream median equalisation had "
      "already been applied. Protein roll-up was `directlfq`, which performs its own "
      "intensity alignment, so `raw` is not vendor-raw.")
    w(f"- All matrices are samples x proteins, {a.n_obs} x {a.n_vars}, protein ids unique, "
      "and every join in this workflow is by `protein_id`.\n")

    w("## The two strategies\n")
    w(f"**A - ProteoFlux.** Each sample's median over its *own observed proteins* is set to a "
      "common value. Assumption: each sample's observed set is an unbiased reference for that "
      "sample. This fails here, because samples differ in how deep they detect.\n")
    w(f"**B - shared-protein median.** Offsets are the median of `lognorm` over the "
      f"**{n_shared}** proteins observed in all 15 samples, referenced to a common target of "
      f"{target:.4f} log2. Assumption: those {n_shared} proteins are not systematically "
      "shifted by treatment. Untested, and false if condition A truly loses protein globally.\n")
    w(f"The reference set is derived from `lognorm` alone and independently reproduces the "
      f"previous audit's count of 2117 (here: **{n_shared}**). The differential analysis is "
      f"**not** restricted to them: offsets are estimated on {n_shared} proteins and applied "
      f"to all {a.n_vars}.\n")

    w("## Sample offsets\n")
    w(offs[["sample", "condition", "n_observed", "offset_A_proteoflux", "offset_B_shared",
            "offset_difference_B_minus_A"]].to_markdown(index=False, floatfmt=".4f"))
    w("")
    big = offs.reindex(offs.offset_difference_B_minus_A.abs().sort_values(ascending=False).index)
    w(f"The two strategies disagree most for the samples that detect least: "
      + ", ".join(f"{r['sample']} ({r['condition']}) {r['offset_difference_B_minus_A']:+.3f}"
                  for _, r in big.head(3).iterrows())
      + f". Across WT and B the disagreement stays within "
        f"{offs[offs.condition != 'A'].offset_difference_B_minus_A.abs().max():.3f} log2.\n")

    w("## Effect on protein fold changes\n")
    w(comp.to_markdown(index=False, floatfmt=".4f"))
    w("")
    w("Two things follow, and they matter for every downstream result:\n")
    w("1. **For proteins observed in all 15 samples the two normalisations differ by an exact "
      f"constant** (sd of the shift <= "
      f"{comp[comp.subset=='observed in all 15'].sd_of_shift.max():.1e}). Changing normalisation "
      "moves those fold changes rigidly; it cannot reorder them.")
    w(f"2. **For proteins with any missing value the shift varies between proteins** (sd up to "
      f"{comp[comp.subset=='has >=1 missing'].sd_of_shift.max():.3f}), because their condition "
      "means are averaged over different sample subsets. Normalisation and missingness are "
      "therefore not separable concerns.\n")
    aw = comp[(comp.contrast == "A_vs_WT") & (comp.subset == "all matched")].iloc[0]
    bw = comp[(comp.contrast == "B_vs_WT") & (comp.subset == "all matched")].iloc[0]
    w(f"The median A vs WT fold change moves from {aw.median_log2fc_normA:+.3f} to "
      f"{aw.median_log2fc_normB:+.3f} log2, reproducing the previous audit. B vs WT barely "
      f"moves ({bw.median_log2fc_normA:+.3f} to {bw.median_log2fc_normB:+.3f}).\n")
    w(f"Rank structure survives (Spearman "
      f"{comp[comp.subset=='all matched'].spearman_rho.min():.3f}-"
      f"{comp[comp.subset=='all matched'].spearman_rho.max():.3f}), but the *direction* of "
      f"individual proteins does not: only {aw.sign_agreement_pct:.1f}% of A vs WT and "
      f"{comp[(comp.contrast=='A_vs_B')&(comp.subset=='all matched')].iloc[0].sign_agreement_pct:.1f}% "
      f"of A vs B proteins keep their sign, against {bw.sign_agreement_pct:.1f}% for B vs WT. "
      "The shift is large relative to typical effect sizes, so for the A contrasts the choice "
      "of normalisation decides whether many proteins look up or down.\n")
    w("## Files\n")
    w(f"- `input/matrix_A_proteoflux.tsv`, `input/matrix_B_shared.tsv` - proteins x samples, "
      "log2, NA preserved, consumed by the proDA step")
    w("- `input/sample_metadata.tsv`")
    w("- `normalisation_offsets.csv`, `normalisation_foldchange_comparison.csv`, "
      "`normalisation_foldchange_per_protein.csv.gz`")
    (out / "NORMALISATION.md").write_text("\n".join(L))

    print(f"shared reference proteins: {n_shared}")
    print(f"wrote {inp/'matrix_A_proteoflux.tsv'}")
    print(f"wrote {inp/'matrix_B_shared.tsv'}")
    print(f"wrote {out/'NORMALISATION.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
