#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=48G
#SBATCH --account=compmech
#SBATCH --job-name=fk_torus_mms
#SBATCH --output=%x-%j.out
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-type=REQUEUE

# Fisher-Kolmogorov on the solid torus: convergence study with a manufactured
# solution (MMS), body-fitted vs immersed.
#   u_ex = c0 + c1 (1 - t/2T) cos(pi s/r) cos(m phi), zero flux on the torus,
#   linear in time (see examples/fischerkolmogrov_torus_mms_*.cpp).
#
# Parameter sets (each with its own horizon T; always 10 steps, dt = T/10):
#   paper     D = 1.26e-3 mm^2/day, rho = 1.86e-3 1/day, T = 730 days: the
#             paper's median values AND horizon. du/dt ~ 2.7e-4, D Lap u ~ 9e-5,
#             rho u(1-u) ~ 4.7e-4 [1/day]: all three terms of the same order.
#   balanced  D = 1, rho = 0.1, T = 1 day (code defaults): same balance, with
#             larger numbers (diffusion slightly dominant)
# u_ex is linear in time, so 10 steps suffice for any T: the time error is
# O(dt^2) times the spatial error. Checked on the finest level with dt/2.
#
# Usage:  sbatch run_fk_torus_mms.sh                  # paper set (default)
#         sbatch run_fk_torus_mms.sh paper balanced   # also the balanced set
#
# Per set: body-fitted r1..r5 (--refTor 1) and immersed r3..r6 (quadDepth 2),
# ONE LEVEL PER RUN (so a failed/heavy level does not lose the others),
# 10 steps over the horizon T of the set.
# Time-step check: the finest level of each method again with dt/2, 20 steps
# (same T); its errors must equal those of the finest level to 2-3 digits.
# At the end, all levels are merged into <set>/convergence_all.csv with the
# observed orders vs h and vs DoFs (h_eff = DoFs^(-1/3)).
#
# Two lanes at the same time (BF and IM), each an srun step with half the CPUs.

set -eo pipefail

source /opt/intel/oneapi/setvars.sh --force
set -u

ROOT_DIR=/home/lucasventa/gismo_tumor
BF_EXE="$ROOT_DIR/build/bin/fischerkolmogrov_torus_mms_bodyfitted"
IM_EXE="$ROOT_DIR/build/bin/fischerkolmogrov_torus_mms_immersed"
RESULTS_ROOT="$ROOT_DIR/00_results_fk_torus_mms"

LANE_CPU=20          # CPUs per lane (2 lanes)
BF_MEM=16G
IM_MEM=32G           # im r6 with quadDepth 2: ~5 GB cache + matrices

BF_LEVELS=(1 2 3 4 5)
IM_LEVELS=(3 4 5 6)

SETS=("$@")
if [[ ${#SETS[@]} -eq 0 ]]; then SETS=(paper); fi

# set name -> "-D <D> -p <rho>"
params_of() {
  case "$1" in
    balanced) echo "-D 1 -p 0.1" ;;
    paper)    echo "-D 1.26e-3 -p 1.86e-3" ;;
    *)        echo "Unknown parameter set: $1" >&2; return 1 ;;
  esac
}
# set name -> time stepping "<dt> <steps>" (dt1: 10 steps, dt2: halved, 20 steps)
dt1_of() { case "$1" in paper) echo "-t 73 -N 10" ;;   *) echo "-t 0.1 -N 10" ;;  esac; }
dt2_of() { case "$1" in paper) echo "-t 36.5 -N 20" ;; *) echo "-t 0.05 -N 20" ;; esac; }
for s in "${SETS[@]}"; do params_of "$s" > /dev/null; done

# Identical for every case
COMMON=(-L 50 --solver cgdiag --cgTol 1e-12)

for exe in "$BF_EXE" "$IM_EXE"; do
  if [[ ! -x "$exe" ]]; then
    echo "Error: executable not found or not executable: $exe (rerun cmake, then make it)" >&2
    exit 1
  fi
done

# run_case <set> <name> <mem> <executable> [extra arguments...]
#   output: $RESULTS_ROOT/<set>/<name>, log <name>.log / <name>.err
run_case() {
  local set=$1 name=$2 mem=$3 exe=$4
  shift 4
  local dir="$RESULTS_ROOT/$set"
  local phys
  read -r -a phys <<< "$(params_of "$set")"
  mkdir -p "$dir"
  echo "[$(date '+%F %T')] Starting $set/$name: $(basename "$exe") ${phys[*]} $*"
  rm -rf "$dir/$name"
  if OMP_NUM_THREADS=$LANE_CPU srun --exact --ntasks=1 --cpus-per-task=$LANE_CPU \
       --mem="$mem" "$exe" \
       "${phys[@]}" "${COMMON[@]}" "$@" \
       -o "$dir/$name" \
       > "$dir/$name.log" 2> "$dir/$name.err"; then
    echo "[$(date '+%F %T')] Finished $set/$name"
  else
    echo "[$(date '+%F %T')] FAILED $set/$name (exit $?), see $dir/$name.err" >&2
  fi
}

# Lane BF: body-fitted, coarse -> fine, then the dt check on the finest level
lane_bf() {
  local last=${BF_LEVELS[${#BF_LEVELS[@]}-1]}
  for s in "${SETS[@]}"; do
    read -r -a DT1 <<< "$(dt1_of "$s")"; read -r -a DT2 <<< "$(dt2_of "$s")"
    for r in "${BF_LEVELS[@]}"; do
      run_case "$s" "bf_r$r" "$BF_MEM" "$BF_EXE" --rmin "$r" --rmax "$r" --refTor 1 "${DT1[@]}"
    done
    run_case "$s" "bf_r${last}_dt2" "$BF_MEM" "$BF_EXE" --rmin "$last" --rmax "$last" --refTor 1 "${DT2[@]}"
  done
}

# Lane IM: immersed, coarse -> fine, then the dt check on the finest level
lane_im() {
  local last=${IM_LEVELS[${#IM_LEVELS[@]}-1]}
  for s in "${SETS[@]}"; do
    read -r -a DT1 <<< "$(dt1_of "$s")"; read -r -a DT2 <<< "$(dt2_of "$s")"
    for r in "${IM_LEVELS[@]}"; do
      run_case "$s" "im_r$r" "$IM_MEM" "$IM_EXE" --rmin "$r" --rmax "$r" "${DT1[@]}"
    done
    run_case "$s" "im_r${last}_dt2" "$IM_MEM" "$IM_EXE" --rmin "$last" --rmax "$last" "${DT2[@]}"
  done
}

# merge <set>: one table of all levels (dt1 runs) with the observed orders
#   rate_*_h    = log(e_{k-1}/e_k) / log(h_{k-1}/h_k)
#   rate_*_dofs = log(e_{k-1}/e_k) / log((DoFs_k/DoFs_{k-1})^(1/3))
# Columns of convergence.csv (both codes): 1 method, 2 level, 4 h_mm, 5 DoFs,
# 8 eL2_rel, 9 eH1_rel, 12 eL2max_rel, 13 eL2_IC_rel, 18 time_s.
merge() {
  local set=$1
  local dir="$RESULTS_ROOT/$set"
  local outf="$dir/convergence_all.csv"
  echo "method,level,h_mm,DoFs,eL2_rel,eH1_rel,eL2max_rel,eL2_IC_rel,rate_L2_h,rate_H1_h,rate_L2_dofs,rate_H1_dofs,time_s" > "$outf"
  for m in bf im; do
    local levels
    if [[ $m == bf ]]; then levels=("${BF_LEVELS[@]}"); else levels=("${IM_LEVELS[@]}"); fi
    for r in "${levels[@]}"; do
      local f="$dir/${m}_r$r/convergence.csv"
      if [[ -f $f ]]; then tail -n +2 "$f"; else echo "Missing $f" >&2; fi
    done | awk -F, -v OFS=, '
      { h=$4; n=$5; e0=$8; e1=$9
        rl=""; rh=""; dl=""; dh=""
        if (NR > 1) {
          rl = log(pe0/e0)/log(ph/h);  rh = log(pe1/e1)/log(ph/h)
          dl = log(pe0/e0)/(log(n/pn)/3); dh = log(pe1/e1)/(log(n/pn)/3)
        }
        print $1,$2,h,n,e0,e1,$12,$13,rl,rh,dl,dh,$18
        ph=h; pn=n; pe0=e0; pe1=e1 }' >> "$outf"
  done
  # dt check: finest level, dt vs dt/2
  for m in bf im; do
    local last
    if [[ $m == bf ]]; then last=${BF_LEVELS[${#BF_LEVELS[@]}-1]}; else last=${IM_LEVELS[${#IM_LEVELS[@]}-1]}; fi
    local f1="$dir/${m}_r$last/convergence.csv" f2="$dir/${m}_r${last}_dt2/convergence.csv"
    if [[ -f $f1 && -f $f2 ]]; then
      echo "dt check $m r$last (eL2_rel, eH1_rel): dt = $(tail -1 "$f1" | cut -d, -f8,9), dt/2 = $(tail -1 "$f2" | cut -d, -f8,9)" \
        | tee -a "$dir/dt_check.txt"
    fi
  done
  echo "Merged: $outf"
  column -s, -t < "$outf" || true
}

mkdir -p "$RESULTS_ROOT"
echo "[$(date '+%F %T')] Parameter sets: ${SETS[*]}"
TAG=$(IFS=_; echo "${SETS[*]}")

lane_bf > "$RESULTS_ROOT/lane_bf_$TAG.txt" 2>&1 &
pid_bf=$!
lane_im > "$RESULTS_ROOT/lane_im_$TAG.txt" 2>&1 &
pid_im=$!
echo "[$(date '+%F %T')] Lanes started (BF pid $pid_bf, IM pid $pid_im)"

wait "$pid_bf" || true
echo "[$(date '+%F %T')] Lane BF done"
wait "$pid_im" || true
echo "[$(date '+%F %T')] Lane IM done"

for s in "${SETS[@]}"; do merge "$s"; done
echo "[$(date '+%F %T')] Done. Results in $RESULTS_ROOT/<set>/convergence_all.csv"
