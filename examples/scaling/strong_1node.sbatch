#!/bin/bash
#SBATCH --job-name=ieti-strong-1n
#SBATCH --time=09:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --output=ieti-strong-1n-%j.out
#
# IETI-DP elasticity, strong scaling inside one node.
# Submit from this directory, passing the account and the partition:
#   sbatch --account=$ACCOUNT --partition=$PARTITION strong_1node.sbatch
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
OUTDIR="$SLURM_SUBMIT_DIR/results-ieti-strong-1n-$SLURM_JOB_ID"
mkdir -p "$OUTDIR"
test -x "$EXE"
export EXE OUTDIR

source "$SLURM_SUBMIT_DIR/common.sh"

# Strong scaling on one node: 512 patches (8x8x8), degree 3, 3 refinements,
# 1.57 million unknowns, ranks 1, 2, 4, ..., 128, 192.
# The serial time of the 1-rank run is the longest; single repeats up to 8
# ranks (override the list with RANKS="16 32 ...").
RANKS=${RANKS:-"1 2 4 8 16 32 64 128 192"}
for R in $RANKS; do
  if [ "$R" -le 8 ]; then reps=1; else reps=$REPEATS; fi
  run_case "strong_n1_r${R}" "$R" 8,8,8 "$reps"
done
