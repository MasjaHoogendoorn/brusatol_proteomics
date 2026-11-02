#!/usr/bin/env bash
# Slurm submission for the audit. Usage:
#   sbatch submit_hpc.sbatch [config.yaml]
# Single node, single task. The dataset is 15 samples; the only slow part is the
# 19 proDA fits (~50 s each), which are sequential R calls, so there is nothing
# worth parallelising across nodes.
#SBATCH --job-name=proteoflux-qc
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

# Point PROTEOFLUX_QC_ENV at the conda/mamba env prefix (see environment.yml).
ENV_PREFIX="${PROTEOFLUX_QC_ENV:-$HOME/miniforge3/envs/proteoflux-qc}"
if [[ ! -x "$ENV_PREFIX/bin/python" ]]; then
  echo "No interpreter at $ENV_PREFIX/bin/python - set PROTEOFLUX_QC_ENV" >&2
  exit 1
fi
export PYTHON="$ENV_PREFIX/bin/python"

# Phase 3 needs R with Bioconductor proDA (environment-r.yml).
export PROTEOFLUX_R="${PROTEOFLUX_R:-$HOME/miniforge3/envs/proteoflux-r}"
if [[ ! -x "$PROTEOFLUX_R/bin/Rscript" ]]; then
  echo "No Rscript at $PROTEOFLUX_R/bin/Rscript - set PROTEOFLUX_R" >&2
  exit 1
fi
# The 15 leave-one-out refits add roughly 13 minutes; on by default on the cluster.
export PRODA_LOO="${PRODA_LOO:-1}"

export MPLBACKEND=Agg
# Keep BLAS single-threaded per task; the work is I/O bound, not compute bound.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

./run.sh "${1:-config.yaml}"
