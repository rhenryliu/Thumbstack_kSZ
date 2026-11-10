#!/bin/bash
# tsz_phase1_stack.sh: the Phase 1 offline stacks (five samples, full sample on 28 maps and the
# selections on 11 maps) and the Phase 1 summary, in one allocation.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work
# is in srun steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 01:20:00 -A desi -J tsz-phase1-stack \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_phase1_stack.sh > LOG 2>&1
#
# Needs: the Phase 1 per-object filtering at data and random-s1 (configs/tsz/phase1_*.yaml) and the
# selection files (tsz_selections.py, tsz_radio.py). A sample whose random filtering or random
# selection files are missing gets its data outputs and exits non-zero (tsz_stack.py); the summary
# skips what is missing.
#
# Four lanes run side by side, each -c 64 (32 bootstrap workers); memory per step is an
# extrapolation from the T15 BGS stack (job 61086566: 34 min with 64 workers, 24 GB, for 648
# columns x 3 outlier labels x 2 positions at 2.22 M catalogue rows), scaled by columns x positions x
# rows; it was not measured for these configs:
#   lane 1: BGS selections (891 + 594 columns)          ~26 min, ~35 GB      --mem 60G
#   lane 2: BGS full (252 x 2), then LRG z2 selections  ~9 + ~11 min, <= 25 GB  --mem 60G
#   lane 3: LRG z3, z1, z4 selections                   ~9 + 7 + 3 min, <= 15 GB  --mem 40G
#   lane 4: LRG z1, z2, z3, z4 full                     ~2-4 min each, <= 12 GB   --mem 30G
# plus a few minutes per step for loading, k-means and the sidecar Hankel transforms. Then the summary
# (-c 64, --mem 40G, a few minutes). Expected wall time about 45-55 min.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"

module load python
eval "$(conda shell.bash hook)"
conda activate rhliu_tSZ
set -u
PY="$(which python)"
echo "python: $PY"
if [[ "${CONDA_DEFAULT_ENV:-}" != "rhliu_tSZ" || "$PY" != "$CONDA_PREFIX/bin/python" ]]; then
    echo "ERROR: rhliu_tSZ is not the active python ($PY)" >&2
    exit 2
fi
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JOB="${SLURM_JOB_ID:-nojob}"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}"; date
cd "$SPEC" || exit 2

stack() {  # config name (without stack_ and .yaml), memory [G]
    local name="$1" m="$2"
    echo "$(date +%T) start $name"
    srun -n 1 -c 64 --exact --mem="${m}G" /usr/bin/time -v \
        python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_$name.yaml" --nproc 32 \
        > "$LOGDIR/tsz_stack_${name}_${JOB}.log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s) -> $LOGDIR/tsz_stack_${name}_${JOB}.log"
    return $s
}

lane() {  # memory [G], configs...
    local m="$1"; shift
    local r=0
    for name in "$@"; do
        stack "$name" "$m" || r=1
    done
    return $r
}

lane 60 phase1_sel_BGS & l1=$!
lane 60 phase1_BGS phase1_sel_LRG_z2 & l2=$!
lane 40 phase1_sel_LRG_z3 phase1_sel_LRG_z1 phase1_sel_LRG_z4 & l3=$!
lane 30 phase1_LRG_z1 phase1_LRG_z2 phase1_LRG_z3 phase1_LRG_z4 & l4=$!

rc=0
for p in $l1 $l2 $l3 $l4; do
    wait "$p" || rc=1
done
date
echo "summary -> $LOGDIR/tsz_phase1_summary_${JOB}.log"
srun -n 1 -c 64 --exact --mem=40G /usr/bin/time -v \
    python -u "$SPEC/tsz_phase1_summary.py" -p "$CFG/stack_phase1_summary.yaml" \
    > "$LOGDIR/tsz_phase1_summary_${JOB}.log" 2>&1 || { echo "ERROR: summary failed" >&2; rc=1; }
date
exit $rc
