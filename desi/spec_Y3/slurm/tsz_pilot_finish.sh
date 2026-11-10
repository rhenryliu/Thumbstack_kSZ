#!/bin/bash
# tsz_pilot_finish.sh: the rest of the tSZ pilot (Phase 0) in one allocation, after the data filtering.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work
# is in srun steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 01:45:00 -A desi -J tsz-pilot-finish \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_pilot_finish.sh > LOG 2>&1
#
# In the background, for the whole run (64 logical CPUs each):
#   Phase 0a, the mean filtered hILC temperature of the production kSZ per-object filtering, with
#   the EXISTING make_stacks_yaml.py (restack_hilc_meanT_{LRG,BGS}.yaml), run from $TSZ/hilc_meanT.
# In the foreground (128 logical CPUs):
#   1. random-position filtering of the four deprojected y maps (indices 4-7 of the random configs),
#      LRG z1 then BGS, so that every pilot map has a null;
#   2. offline stacks (tsz_stack.py) of both samples;
#   3. summary tables and figures (tsz_pilot_summary.py).
# Per-step logs go to $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if any
# step failed. Every step can be rerun on its own; the filtering takes -s to skip finished maps.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
TSZ="${TSZ_ROOT:-/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI}"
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
mkdir -p "$LOGDIR" "$TSZ/hilc_meanT/figures/thumbstack"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}"; date
rc=0

# Phase 0a in the background (the existing driver hardcodes nProc=128 and 10,000 bootstraps)
pids=()
for s in LRG BGS; do
    ( cd "$TSZ/hilc_meanT" && srun -n 1 -c 64 --exact --mem=130G /usr/bin/time -v \
        python -u "$SPEC/make_stacks_yaml.py" -p "$CFG/restack_hilc_meanT_$s.yaml" \
        > "$LOGDIR/tsz_0a_${s}_${JOB}.log" 2>&1 ) &
    pids+=($!)
    echo "started Phase 0a $s -> $LOGDIR/tsz_0a_${s}_${JOB}.log"
done

# 1. randoms on the deprojected y maps
for s in LRG_z1 BGS; do
    bash "$HERE/tsz_pilot_filter.sh" -k 4 -c 32 -m 40 -s "$CFG/pilot_random_$s.yaml" 4 5 6 7 || {
        echo "ERROR: random filtering $s failed" >&2; rc=1; }
done
date

# 2. offline stacks, 3. summary
for s in LRG_z1 BGS; do
    echo "stack $s -> $LOGDIR/tsz_stack_${s}_${JOB}.log"
    srun -n 1 -c 128 --exact --mem=150G /usr/bin/time -v \
        python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_pilot_$s.yaml" --nproc 64 \
        > "$LOGDIR/tsz_stack_${s}_${JOB}.log" 2>&1 || { echo "ERROR: stack $s failed" >&2; rc=1; }
    date
    srun -n 1 -c 16 --exact --mem=40G python -u "$SPEC/tsz_pilot_summary.py" -p "$CFG/stack_pilot_$s.yaml" \
        > "$LOGDIR/tsz_summary_${s}_${JOB}.log" 2>&1 || { echo "ERROR: summary $s failed" >&2; rc=1; }
done
date

for pid in "${pids[@]}"; do
    wait "$pid" || { echo "ERROR: a Phase 0a step failed" >&2; rc=1; }
done
date
exit $rc
