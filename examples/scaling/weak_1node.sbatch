#!/bin/bash
#SBATCH --job-name=ieti-weak-1n
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --output=ieti-weak-1n-%j.out
#
# IETI-DP elasticity, weak scaling inside one node.
# Submit from this directory, passing the account and the partition:
#   sbatch --account=$ACCOUNT --partition=$PARTITION weak_1node.sbatch
set -euo pipefail

# ---- site variables ------------------------------------------------------
# Module names differ per site. Leave them empty to keep the current
# environment. The build directory defaults to $HOME/gismo-build.
MODULES_TOOLCHAIN="${MODULES_TOOLCHAIN:-}"
MODULES_EXTRA="${MODULES_EXTRA:-}"
GISMO_BUILD_DIR="${GISMO_BUILD_DIR:-$HOME/gismo-build}"
# -------------------------------------------------------------------------

if [ -n "$MODULES_TOOLCHAIN" ] || [ -n "$MODULES_EXTRA" ]; then
  module purge
  module load $MODULES_TOOLCHAIN $MODULES_EXTRA
fi

export OMP_NUM_THREADS=1
export OMP_PROC_BIND=close
EXE="$GISMO_BUILD_DIR/bin/ieti_elasticity_mpi_example"
OUTDIR="$SLURM_SUBMIT_DIR/results-ieti-weak-1n-$SLURM_JOB_ID"
mkdir -p "$OUTDIR"
test -x "$EXE"
export EXE OUTDIR

source "$SLURM_SUBMIT_DIR/common.sh"

# Weak scaling on one node: eight patches per rank, about 24 thousand unknowns
# per rank, ranks 1, 2, 4, ..., 128, 192.
for R in 1 2 4 8 16 32 64 128 192; do
  run_case "weak_n1_r${R}" "$R" "$(weak_grid "$R")"
done
