#!/bin/bash
# tsz_more_randoms_finish.sh: after the random-s2 filtering (tsz_more_randoms_filter.sh), the random-s2 selections,
# the more-randoms stacks and their summaries, in one allocation.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work is in srun
# steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 01:45:00 -A desi -J tsz-more-randoms \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_more_randoms_finish.sh [STAGE ...] > LOG 2>&1
#
# Needs: random-s2 drawn and filtered on the nine maps; data and random-s1 filtered on the same nine maps (maps 5-8,
# the route-N common-beam y maps: configs/tsz/ymaps_cb_{LRG,BGS}.yaml and ymaps_cb_random_{LRG,BGS}.yaml, another
# unit); the existing data and random-s1 selections. A stack whose inputs are missing writes what it can and exits
# non-zero (tsz_stack.py); the summary skips what is missing.
#
# Stages, in order (default: all):
#   sel      random-s2 selections, four steps side by side: radio and field for LRG and BGS
#            (selections_more_randoms_{LRG,BGS}.yaml), hsc-paired and des-paired for LRG
#            (selections_more_randoms_{hsc,des}_lens_LRG.yaml; they stream the lensing's random precompute tables and
#            read the random-s2 nilc-fid filtering)
#   stack    the ten stack_more_randoms_*.yaml stacks, four lanes (-c 64, 32 bootstrap workers)
#   summary  tsz_phase1_summary.py on stack_more_randoms_summary.yaml and stack_more_randoms_lens_summary.yaml
# Not measured for these steps; estimates scaled from the Phase 1 jobs (61098529, 61108180: bootstrap time and memory
# scale with the stacked rows x columns, BGS selections stack 14 min for 1.63 M x 891 columns) and job 61449266:
#   sel      ~15-25 min (NVSS match of 10.2 M LRG and 8.9 M BGS positions; the HSC tables of LRG bin 1 are three
#            5.9 M-row files)
#   stack    BGS ~35-45 min (data 1.63 M x 405 columns, union 8.3 M x 162, random-s1 1.7 M x 162, random-s2
#            6.6 M x 162; ~40 GB); LRG z2 + z4 and z1 + z3 ~20-25 min each; the five lensing stacks ~3 min each
#   summary  ~5-10 min
# so about 1 h 10 - 1 h 20 in all; -t 01:45:00 leaves the margin (under the 1 h 50 of a background salloc).
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). A failed stage stops the later ones.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
(( ${#STAGES[@]} )) || STAGES=(sel stack summary)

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
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; stages ${STAGES[*]}"; date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_more_randoms_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

stack_lane() {  # memory [G], config names (without stack_more_randoms_ and .yaml)...
    local m="$1"; shift
    local r=0
    for s in "$@"; do
        step "stack_$s" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_more_randoms_$s.yaml" --nproc 32 || r=1
    done
    return $r
}

has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" ]] && return 0; done; return 1; }

if has sel; then
    pids=()
    for s in LRG BGS hsc_lens_LRG des_lens_LRG; do
        [[ "$s" == BGS && -n "${TSZ_SKIP_BGS:-}" ]] && continue   # TSZ_SKIP_BGS=1: BGS random-s2 not filtered yet
        step "sel_$s" 64 100 python -u "$SPEC/tsz_selections.py" -p "$CFG/selections_more_randoms_$s.yaml" --workers 32 &
        pids+=($!)
    done
    rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
    (( rc == 0 )) || { echo "ERROR: stage sel failed" >&2; exit 1; }
fi
if has stack; then
    if [[ -n "${TSZ_SKIP_BGS:-}" ]]; then true & l1=$!; else stack_lane 140 BGS & l1=$!; fi
    stack_lane 100 LRG_z2 LRG_z4 & l2=$!
    stack_lane 100 LRG_z1 LRG_z3 & l3=$!
    stack_lane 60 hsc_lens_LRG_z1 hsc_lens_LRG_z2 hsc_lens_LRG_z3 hsc_lens_LRG_z4 des_lens_LRG_z1 & l4=$!
    rc=0; for p in $l1 $l2 $l3 $l4; do wait "$p" || rc=1; done
    (( rc == 0 )) || { echo "ERROR: stage stack failed" >&2; exit 1; }
fi
if has summary; then
    rc=0
    step summary 64 60 python -u "$SPEC/tsz_phase1_summary.py" -p "$CFG/stack_more_randoms_summary.yaml" || rc=1
    step summary_lens 64 60 python -u "$SPEC/tsz_phase1_summary.py" -p "$CFG/stack_more_randoms_lens_summary.yaml" || rc=1
    (( rc == 0 )) || { echo "ERROR: stage summary failed" >&2; exit 1; }
fi
date
exit 0
