#!/bin/bash
#SBATCH --job-name=ieti-strong-4n
#SBATCH --time=01:00:00
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --output=ieti-strong-4n-%j.out
#
# IETI-DP elasticity, strong scaling on four nodes.
# Submit from this directory, passing the account and the partition:
#   sbatch --account=$ACCOUNT --partition=$PARTITION strong_4node.sbatch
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
OUTDIR="$SLURM_SUBMIT_DIR/results-ieti-strong-4n-$SLURM_JOB_ID"
mkdir -p "$OUTDIR"
test -x "$EXE"
export EXE OUTDIR

source "$SLURM_SUBMIT_DIR/common.sh"

# Strong scaling, four nodes: the 512-patch problem on 512 ranks (128 per node,
# one patch per rank; 768 ranks would exceed the number of patches).
run_case "strong_n4_r512" 512 8,8,8
