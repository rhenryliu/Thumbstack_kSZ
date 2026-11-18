#!/bin/bash
# tsz_hsc_lens.sh: the tSZ stack on the HSC lensing galaxies (docs/STATUS.md, "Next", item 6), in one allocation.
# With TSZ_LENS=des the same stages run the DES configs (des_lens_*, selections_des_lens_*; samples LRG bin 1 and BGS).
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work is in srun
# steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 01:30:00 -A desi -J tsz-hsc-lens \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_hsc_lens.sh [STAGE ...] > LOG 2>&1
#
# Stages, in order (default: all):
#   source   the lensing's BGS random set with HSC pairs as a ThumbStack source catalogue
#            (make_tsz_lensing_random_source.py; reads three 23 GB tables), and, side by side, the LRG
#            hsc-paired selections at data and random-s1 positions (tsz_selections.py)
#   filter   draw random-lenshsc-s1 for BGS (144,163 positions) and filter it on the 28 maps
#            (tsz_pilot_filter.sh, four steps at once)
#   sel      the BGS hsc-paired selections at data and random-lenshsc-s1 positions
#   stack    the five stack_hsc_lens_*.yaml stacks (tsz_stack.py), two lanes
#   summary  tsz_phase1_summary.py on stack_hsc_lens_summary.yaml and tsz_hsc_lens_figures.py
# Not measured for these steps; estimates from the Phase 1 jobs (61098529, 61108180): source ~10 min, filter
# ~20-25 min (28 maps x 144 k positions, map loading dominates), sel ~10 min, stack ~10 min, summary ~5 min.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed; a
# failed stage stops the later ones.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
LENS="${TSZ_LENS:-hsc}"   # config prefix: hsc (default) or des
[[ "$LENS" == hsc || "$LENS" == des ]] || { echo "ERROR: TSZ_LENS must be hsc or des" >&2; exit 2; }
(( ${#STAGES[@]} )) || STAGES=(source filter sel stack summary)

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
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; lensing $LENS; stages ${STAGES[*]}"; date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_${LENS}_lens_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

stack_lane() {  # memory [G], samples...
    local m="$1"; shift
    local r=0
    for s in "$@"; do
        step "stack_$s" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_${LENS}_lens_$s.yaml" --nproc 32 || r=1
    done
    return $r
}

has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" ]] && return 0; done; return 1; }

if has source; then
    step source_BGS 32 120 python -u "$SPEC/make_tsz_lensing_random_source.py" -p "$CFG/${LENS}_lens_random_source_BGS.yaml" & a=$!
    step sel_LRG 32 120 python -u "$SPEC/tsz_selections.py" -p "$CFG/selections_${LENS}_lens_LRG.yaml" --workers 32 & b=$!
    rc=0; wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage source failed" >&2; exit 1; }
fi
if has filter; then
    TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_pilot_filter.sh" -k 4 -s "$CFG/${LENS}_lens_random_BGS.yaml" $(seq 0 27) \
        || { echo "ERROR: stage filter failed" >&2; exit 1; }
fi
if has sel; then
    step sel_BGS 32 120 python -u "$SPEC/tsz_selections.py" -p "$CFG/selections_${LENS}_lens_BGS.yaml" --workers 32 \
        || { echo "ERROR: stage sel failed" >&2; exit 1; }
fi
if has stack; then
    if [[ "$LENS" == hsc ]]; then
        stack_lane 120 BGS LRG_z4 & a=$!
        stack_lane 100 LRG_z2 LRG_z1 LRG_z3 & b=$!
    else
        stack_lane 120 BGS & a=$!
        stack_lane 100 LRG_z1 & b=$!
    fi
    rc=0; wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage stack failed" >&2; exit 1; }
fi
if has summary; then
    rc=0
    step summary 64 60 python -u "$SPEC/tsz_phase1_summary.py" -p "$CFG/stack_${LENS}_lens_summary.yaml" || rc=1
    step figures 64 60 python -u "$SPEC/tsz_hsc_lens_figures.py" -p "$CFG/${LENS}_lens_figures.yaml" || rc=1
    (( rc == 0 )) || { echo "ERROR: stage summary failed" >&2; exit 1; }
fi
date
exit 0
