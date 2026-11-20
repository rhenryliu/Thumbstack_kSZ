#!/bin/bash
# tsz_ymaps_cb.sh: the y maps on the route S common beams and the like-for-like route comparison (docs/STATUS.md,
# "Next", item 1), in one or more allocations.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work is in srun
# steps on the compute nodes):
#   salloc -q interactive -C cpu -N NODES -t HH:MM:SS -A desi -J tsz-ymaps-cb \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_ymaps_cb.sh [STAGE ...] > LOG 2>&1
#
# Stages, in order (default: all):
#   maps     the four route N common-beam maps (configs/tsz/common_beam_ymaps.yaml, tsz_common_beam.sh, four steps
#            of 64 CPUs and 110 GB), then --compare-sidecars: their B_out against the route S night sidecars
#            (exact; a difference stops the later stages)
#   filter   the four maps at data and random-s1 positions, five samples (ymaps_cb_{LRG,BGS}.yaml and
#            ymaps_cb_random_{LRG,BGS}.yaml through tsz_pilot_filter.sh -k 4 -c 64 -m 110 -s); one config per node at
#            a time, so -N 2 runs two at once and -N 4 all four
#   stack    the five stack_ymaps_cb_*.yaml stacks (tsz_stack.py), two lanes
#   summary  tsz_phase1_summary.py on stack_ymaps_cb_summary.yaml (tables in $TSZ/ymaps_cb/summary/), then
#            checks/tsz_ymaps_cb_reproduce.py (nilc-fid and the night variants against Phase 1; its failure is
#            reported, it does not fail the stage)
# Estimates from comparable steps, not measured for these configs (docs/tsz_decision_tests.md "Measured costs"; jobs
# 61088773, 61094823, 61098529, 61108180 in docs/STATUS.md):
#   maps     about 2 min (61088773: 30 s and 8.5 GB per map step at l_max 11400-15000, 64 CPUs)
#   filter   one config = four map steps at once on one node, each the map's catalogues one after the other at a
#            quarter node: LRG (bins 1-4, 2.54 M rows) 21-22 min, BGS (2.22 M rows) 18-19 min (Phase 1 logs of
#            61094823 and 61098529, peak 8.8 and 12.9 GB); the four configs: about 80 min on 1 node, 45 min on 2,
#            25 min on 4
#   stack    at most 12 min (61108180, 28 maps: 2.5-4.5 min and up to 8 GB per LRG bin, 8.5 min and 19 GB for BGS;
#            11 maps here)
#   summary  at most 5 min (61108180: 5 min for the Phase 1 summary, more variants and the selections)
# The 1 h 50 limit of the background salloc: run filter on -N 2 or more, or on its own.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed; a failed
# stage stops the later ones.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
(( ${#STAGES[@]} )) || STAGES=(maps filter stack summary)
for s in "${STAGES[@]}"; do
    [[ "$s" =~ ^(maps|filter|stack|summary)$ ]] || { echo "ERROR: unknown stage $s" >&2; exit 2; }
done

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
NN="${SLURM_JOB_NUM_NODES:-1}"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?} ($NN nodes); stages ${STAGES[*]}"; date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_ymaps_cb_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    srun -N 1 -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

stack_lane() {  # memory [G], samples...
    local m="$1"; shift
    local r=0
    for s in "$@"; do
        step "stack_$s" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_ymaps_cb_$s.yaml" --nproc 32 || r=1
    done
    return $r
}

has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" ]] && return 0; done; return 1; }

if has maps; then
    TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_common_beam.sh" -k 4 "$CFG/common_beam_ymaps.yaml" 0 1 2 3 \
        || { echo "ERROR: stage maps failed" >&2; exit 1; }
    step compare_sidecars 2 8 python -u "$SPEC/make_tsz_common_beam_maps.py" -p "$CFG/common_beam_ymaps.yaml" \
        --compare-sidecars || { echo "ERROR: the route N output beams differ from the route S ones" >&2; exit 1; }
fi
if has filter; then
    P=$(( NN < 4 ? NN : 4 ))   # configs at once, one node each
    rc=0; running=0
    for c in ymaps_cb_LRG ymaps_cb_BGS ymaps_cb_random_LRG ymaps_cb_random_BGS; do
        if (( running >= P )); then wait -n || rc=1; running=$((running - 1)); fi
        echo "$(date +%T) start filter $c"
        TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_pilot_filter.sh" -k 4 -c 64 -m 110 -s "$CFG/$c.yaml" 0 1 2 3 \
            > "$LOGDIR/tsz_ymaps_cb_filter_${c}_${JOB}.log" 2>&1 &
        running=$((running + 1))
    done
    while (( running > 0 )); do wait -n || rc=1; running=$((running - 1)); done
    (( rc == 0 )) || { echo "ERROR: stage filter failed; see $LOGDIR/tsz_ymaps_cb_filter_*_${JOB}.log" >&2; exit 1; }
fi
if has stack; then
    stack_lane 60 BGS LRG_z4 & a=$!
    stack_lane 40 LRG_z2 LRG_z1 LRG_z3 & b=$!
    rc=0; wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage stack failed" >&2; exit 1; }
fi
if has summary; then
    step summary 64 40 python -u "$SPEC/tsz_phase1_summary.py" -p "$CFG/stack_ymaps_cb_summary.yaml" \
        || { echo "ERROR: stage summary failed" >&2; exit 1; }
    step reproduce 2 16 python -u "$SPEC/checks/tsz_ymaps_cb_reproduce.py" \
        || echo "WARNING: nilc-fid or the night variants do not reproduce Phase 1; see the reproduce log" >&2
fi
date
exit 0
