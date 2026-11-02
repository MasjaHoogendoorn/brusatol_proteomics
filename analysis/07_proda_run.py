#!/usr/bin/env python3
"""Phase 3, step 2 - run proDA.

Four primary analyses (2 normalisations x 008 in/out) plus an optional
leave-one-sample-out influence pass, each a separate call to proda_fit.R.

The 008 exclusions are sensitivity analyses, not a judgement that 008 is bad.
The shared-protein reference set is fixed once on all 15 samples and reused for
the 14-sample fits, so the reference universe never changes; the Strategy B
offsets are per-sample medians over that fixed set, so dropping a column cannot
alter the offsets of the samples that remain. The global target median cancels
in every contrast, so its value is immaterial.

  python 07_proda_run.py [config.yaml] [--loo] [--rscript PATH]
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

import pfqc

ANALYSES = [
    # label,             matrix tag,      dropped sample
    ("1_normA_all15",    "A_proteoflux",  None),
    ("2_normA_no008",    "A_proteoflux",  "008"),
    ("3_normB_all15",    "B_shared",      None),
    ("4_normB_no008",    "B_shared",      "008"),
]


def rscript_path(explicit: str | None) -> str:
    if explicit:
        return explicit
    env = os.environ.get("PROTEOFLUX_R")
    if env:
        return str(Path(env) / "bin" / "Rscript")
    here = Path.home() / "miniforge3" / "envs" / "proteoflux-r" / "bin" / "Rscript"
    if here.exists():
        return str(here)
    return "Rscript"


def run_fit(rscript, script, matrix, metadata, outdir, label, drop=None):
    cmd = [rscript, str(script), "--matrix", str(matrix), "--metadata", str(metadata),
           "--outdir", str(outdir), "--label", label]
    if drop:
        cmd += ["--drop", drop]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stdout + p.stderr)
        raise SystemExit(f"proda_fit.R failed for {label}")
    print(f"  {label:18s} {time.time()-t0:5.1f}s  {p.stderr.strip().splitlines()[0]}")
    return p.stderr


def main(argv: list[str]) -> int:
    cfgarg = next((x for x in argv if not x.startswith("--")), None)
    cfg = pfqc.load_config(cfgarg)
    do_loo = "--loo" in argv
    rs = rscript_path(next((argv[i + 1] for i, x in enumerate(argv) if x == "--rscript"), None))
    here = Path(__file__).resolve().parent
    inp = cfg["output_dir"] / "proda" / "input"
    out = pfqc.ensure_outdir(cfg, "proda/fits")
    meta_path = inp / "sample_metadata.tsv"
    for tag in ("A_proteoflux", "B_shared"):
        if not (inp / f"matrix_{tag}.tsv").exists():
            raise SystemExit("run 06_normalisation.py first")

    print(f"Rscript: {rs}")
    print("primary analyses:")
    for label, tag, drop in ANALYSES:
        run_fit(rs, here / "proda_fit.R", inp / f"matrix_{tag}.tsv", meta_path,
                out, label, drop)

    # dropped_sample holds codes like "008"; without dtype pandas turns that into 8
    info = pd.concat([pd.read_csv(out / f"proda_{l}_fitinfo.tsv", sep="\t",
                                  dtype={"dropped_sample": str})
                      for l, _, _ in ANALYSES], ignore_index=True)
    info.to_csv(cfg["output_dir"] / "proda" / "fit_info.csv", index=False)
    print(f"wrote {cfg['output_dir']/'proda'/'fit_info.csv'}")

    if do_loo:
        loo_dir = pfqc.ensure_outdir(cfg, "proda/loo")
        meta = pd.read_csv(meta_path, sep="\t", dtype=str)
        print("leave-one-sample-out (Strategy A, all proteins):")
        for s in meta["short"]:
            run_fit(rs, here / "proda_fit.R", inp / "matrix_A_proteoflux.tsv", meta_path,
                    loo_dir, f"loo_{s}", s)
        print(f"wrote {loo_dir}")
    else:
        print("leave-one-out skipped (pass --loo)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
