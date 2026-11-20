#!/bin/bash
# ksz_mstar.sh: the production kSZ stacking (make_ksz_selection_stacks.py; v2 filter, ksz_uniformweight, 10,000
# bootstraps, 200 velocity shuffles) on the stellar-mass thirds of the five samples (configs/tsz/ksz_mstar_*.yaml,
# selections $TSZ/selections/data/full_no_src_with_cluster_mask/{cat}/mstar-bin{k}of3.npz), for the tSZ/kSZ ratio
# (tsz_ksz_ratio.py), then the checks, in one allocation. From a login node:
#   salloc -q interactive -C cpu -N 1 -t 01:20:00 -A desi -J ksz-mstar bash <worktree>/desi/spec_Y3/slurm/ksz_mstar.sh [STAGE ...] > LOG 2>&1
# Stages (default all, in this order): stack, check, joint.
#   stack: preflight (checks/ksz_mstar_check.py --preflight: configs, selections, distinct and empty output folders),
#          then three lanes of 84 CPUs (make_stacks_yaml.py runs 128 processes; fewer CPUs only oversubscribe), a
#          sample's thirds one after the other (ThumbStack's figure folder is keyed on the catalogue name):
#          BGS | LRG bins 1 and 4 | LRG bins 2 and 3. Outputs in ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing_mstar/.
#   check: checks/ksz_mstar_check.py. Passes on (1) the offline estimator with each third's own mean vR removed
#          equal to the production masscut stacks (LRG bin 1 and BGS) and (2) every selection run equal to the
#          offline estimator with the whole catalogue's mean removed. The selection runs differ from the production
#          masscut stacks by that convention: reported (with the leakage table for all 15), not failed.
#   joint: checks/tsz_ksz_joint_resampling.py (LRG bin 1, nilc-fid, 10,000 joint resamples).
# Time, scaled from job 61505638 (LRG selection stacks 4-5.5 min, BGS ~10 min each, at 128 CPUs): about 40 min for
# the BGS lane, 25-35 min for the LRG lanes, then 5-10 min of checks: about 50 min; 1 h 20 requested.
# ThumbStack writes ./figures under $KSZ_WORKDIR (default $TSZ/thumbstack_cwd). Logs in $TSZ_LOGDIR
# (default /pscratch/sd/r/rhliu/logs): ksz_mstar_{sample}_{k}of3_$JOB.log, ksz_mstar_{check,joint}_$JOB.log.
set -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
TSZ=/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI
SEL="$TSZ/selections/data/full_no_src_with_cluster_mask"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
WORK="${KSZ_WORKDIR:-$TSZ/thumbstack_cwd}"
STAGES=("$@"); [[ ${#STAGES[@]} -eq 0 ]] && STAGES=(stack check joint)
module load python
eval "$(conda shell.bash hook)"
conda activate rhliu_tSZ
set -u
PY="$(which python)"; echo "python: $PY"
[[ "${CONDA_DEFAULT_ENV:-}" == "rhliu_tSZ" && "$PY" == "$CONDA_PREFIX/bin/python" ]] || { echo "ERROR: rhliu_tSZ is not active" >&2; exit 2; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JOB="${SLURM_JOB_ID:-nojob}"
mkdir -p "$WORK" "$LOGDIR"; cd "$WORK" || exit 2
has() { local s; for s in "${STAGES[@]}"; do [[ "$s" == "$1" ]] && return 0; done; return 1; }
date
rc=0

run() {  # sample, k
    local name="${1}_${2}of3"
    srun -n 1 -c 84 --exact --mem=150G /usr/bin/time -v python -u "$SPEC/make_ksz_selection_stacks.py" \
        --selection "$SEL/DESIY3_$1/mstar-bin${2}of3.npz" -p "$CFG/ksz_mstar_${name}.yaml" \
        > "$LOGDIR/ksz_mstar_${name}_${JOB}.log" 2>&1
    local s=$?; echo "$(date +%T) $name exit $s"; return $s
}
lane() {  # samples, each one's three thirds in turn
    local r=0 s k
    for s in "$@"; do
        for k in 0 1 2; do run "$s" "$k" || r=1; done
    done
    return $r
}

if has stack; then
    (cd "$SPEC" && python -u checks/ksz_mstar_check.py --preflight) || { echo "ERROR: preflight failed" >&2; exit 2; }
    lane BGS & a=$!
    lane LRG_z1 LRG_z4 & b=$!
    lane LRG_z2 LRG_z3 & c=$!
    wait $a || rc=1; wait $b || rc=1; wait $c || rc=1
    date
fi
if has check; then
    (cd "$SPEC" && srun -n 1 -c 32 --exact --mem=100G python -u checks/ksz_mstar_check.py) \
        > "$LOGDIR/ksz_mstar_check_${JOB}.log" 2>&1
    s=$?; echo "$(date +%T) check exit $s"; [[ $s -eq 0 ]] || rc=1
    tail -n 25 "$LOGDIR/ksz_mstar_check_${JOB}.log"
fi
if has joint; then
    (cd "$SPEC" && OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 srun -n 1 -c 32 --exact --mem=100G \
        python -u checks/tsz_ksz_joint_resampling.py --n-boot 10000) > "$LOGDIR/ksz_mstar_joint_${JOB}.log" 2>&1
    s=$?; echo "$(date +%T) joint exit $s"; [[ $s -eq 0 ]] || rc=1
    tail -n 6 "$LOGDIR/ksz_mstar_joint_${JOB}.log"
fi
date
exit $rc
