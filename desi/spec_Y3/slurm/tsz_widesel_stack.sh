#!/bin/bash
# tsz_widesel_stack.sh: the stacks of the wide-aperture subset test at 1-6' (tsz_stack.py,
# configs/tsz/widesel_stack_{sample}_{v2,hole1.96}.yaml: the full sample, wide-kept and wide-dropped of
# make_tsz_wide_selections.py, with random corrections A and B and the joint group 'wide'). Outputs:
# $TSZ/stacks/widesel_*/ (new folders; nothing existing is overwritten). Comparison afterwards, on a login node:
# checks/tsz_wide_subset_check.py.
#
# Runs inside an allocation only (it refuses otherwise); this script runs on the login node of the allocation and
# all work is in srun steps on the compute node:
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-widesel \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_widesel_stack.sh > LOG 2>&1
#
# Four lanes of 64 CPUs and 32 bootstrap processes each (as tsz_massdiff_stack.sh): BGS v2; BGS hole1.96;
# LRG z2 + z4; LRG z1 + z3. Cost (extrapolated from the massdiff stacks of job 61903746, 61905096 and 61911619 at 32
# processes, not measured with these configs): the data step has fewer columns, a random-s1 step of about one data
# step is added; per config BGS <~ 16 min, LRG <~ 3-11 min; the LRG lanes <~ 30 min; memory BGS < 50 GB, LRG < 20 GB.
# Every config is dry-run first: a config with a missing input is not run (reported; the lane then fails).
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs): tsz_widesel_{step}_{jobid}_{time}.log.
set -o pipefail

if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    echo "ERROR: run this inside an allocation: salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-widesel bash $0" >&2
    exit 2
fi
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
JOB="$SLURM_JOB_ID"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}"; date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_widesel_${name}_${JOB}_$(date +%Y%m%d-%H%M%S).log"   # a rerun never overwrites a log
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

inputs_ok() {  # config name (without widesel_stack_ and .yaml): every input of its dry run exists
    local out
    out="$(python "$SPEC/tsz_stack.py" -p "$CFG/widesel_stack_$1.yaml" --dry-run 2>&1)" || { echo "$out" >&2; return 1; }
    if grep -q "(missing)" <<< "$out"; then
        echo "ERROR: widesel_stack_$1.yaml: $(grep -c '(missing)' <<< "$out") inputs missing; not run:" >&2
        grep "(missing)" <<< "$out" >&2
        return 1
    fi
}

lane() {  # memory [G], config names...
    local m="$1"; shift
    local r=0
    for c in "$@"; do
        inputs_ok "$c" || { r=1; continue; }
        step "stack_$c" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/widesel_stack_$c.yaml" --nproc 32 || r=1
    done
    return $r
}

lane 50 BGS_v2 & p1=$!
lane 50 BGS_hole1.96 & p2=$!
lane 20 LRG_z2_v2 LRG_z2_hole1.96 LRG_z4_v2 LRG_z4_hole1.96 & p3=$!
lane 20 LRG_z1_v2 LRG_z1_hole1.96 LRG_z3_v2 LRG_z3_hole1.96 & p4=$!
status=0
for p in $p1 $p2 $p3 $p4; do wait "$p" || status=1; done
date
echo "tsz_widesel_stack.sh: exit $status"
exit $status
