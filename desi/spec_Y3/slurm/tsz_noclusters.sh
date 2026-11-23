#!/bin/bash
# tsz_noclusters.sh: the data side of the mass-tail test ("Unit N"): DESI objects far from ACT DR5 clusters, restacked
# in tSZ and kSZ on the existing per-object filtering (nothing is refiltered).
#
# From a login node, two allocations (each under 1 h 30):
#   salloc -q interactive -C cpu -N 1 -t 01:10:00 -A desi -J tsz-nocl-a \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_noclusters.sh sel stack > LOG_A 2>&1
#   salloc -q interactive -C cpu -N 1 -t 01:00:00 -A desi -J tsz-nocl-b \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_noclusters.sh ksz kszoff summary > LOG_B 2>&1
#
# Stages, in order (no default: name them):
#   sel      make_tsz_cluster_selections.py (configs/tsz/selections_noclusters.yaml): 8 selections x 5 samples x
#            (data, random-s1, random-s2); reads the catalogues' RA, Dec (up to 9 M rows for BGS random-s2).
#            Estimate 5-10 min, about 20 GB.
#   stack    tsz_stack.py on noclusters_stack_{BGS,LRG_z1..z4}.yaml (5 maps, full sample + 8 selections, data and the
#            union random-s1+s2, n_boot 2,000, jackknife 100 patches), three lanes: BGS | LRG z1, z4 | LRG z2, z3.
#            Estimate 30-45 min (the more-randoms stacks of 9 maps x 5 selections took 21 min for the four LRG bins
#            and 28 min for BGS, selections included: job 61619405, 61621674); BGS about 120 GB (8.2 M union rows x
#            45 map-selection columns, shared by the forked workers), LRG lanes 100 GB each.
#   ksz      make_ksz_selection_stacks.py (production driver, catalogue-mean convention) on nocl-all-r10 and
#            nocl-all-dz0.1-r10 for the five samples (configs/tsz/ksz_noclusters_*.yaml), three lanes as above.
#            Estimate 25-35 min (job 61505638: LRG 4-5.5 min, BGS about 10 min per run at 128 CPUs).
#   kszoff   tsz_cluster_cut_ksz.py (configs/tsz/ksz_noclusters_offline.yaml): all 8 selections, both conventions,
#            10,000 joint bootstraps, checked against the production and driver profiles. Estimate 10-15 min, 60 GB.
#   summary  tsz_cluster_cut_summary.py (configs/tsz/noclusters_summary.yaml). Under 1 min.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs): tsz_nocl_{step}_$JOB.log. Exit code non-zero if a
# step failed; a failed stage stops the later ones. ThumbStack writes ./figures under $KSZ_WORKDIR
# (default $TSZ/thumbstack_cwd).

set -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
TSZ=/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI
SEL="$TSZ/selections/data/full_no_src_with_cluster_mask"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
WORK="${KSZ_WORKDIR:-$TSZ/thumbstack_cwd}"
STAGES=("$@")
(( ${#STAGES[@]} )) || { echo "usage: $0 sel|stack|ksz|kszoff|summary ..." >&2; exit 2; }

module load python
eval "$(conda shell.bash hook)"
conda activate rhliu_tSZ
set -u
PY="$(which python)"; echo "python: $PY"
[[ "${CONDA_DEFAULT_ENV:-}" == "rhliu_tSZ" && "$PY" == "$CONDA_PREFIX/bin/python" ]] || { echo "ERROR: rhliu_tSZ is not active" >&2; exit 2; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JOB="${SLURM_JOB_ID:-nojob}"
mkdir -p "$LOGDIR" "$WORK"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; stages ${STAGES[*]}"; date
has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" ]] && return 0; done; return 1; }

step() {  # name, cpus, memory [G], command... (run from desi/spec_Y3)
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_nocl_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    (cd "$SPEC" && srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@") > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

stack_lane() {  # memory [G], samples...
    local m="$1"; shift
    local r=0 s
    for s in "$@"; do
        step "stack_$s" 84 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/noclusters_stack_$s.yaml" --nproc 42 || r=1
    done
    return $r
}

ksz_lane() {  # samples...
    local r=0 s sel
    for s in "$@"; do
        for sel in nocl-all-r10 nocl-all-dz0.1-r10; do
            local log="$LOGDIR/tsz_nocl_ksz_${s}_${sel}_${JOB}.log"
            echo "$(date +%T) start ksz $s $sel -> $log"
            (cd "$WORK" && srun -n 1 -c 84 --exact --mem=140G /usr/bin/time -v python -u "$SPEC/make_ksz_selection_stacks.py" \
                --selection "$SEL/DESIY3_$s/$sel.npz" -p "$CFG/ksz_noclusters_${s}_${sel}.yaml") > "$log" 2>&1
            local st=$?; echo "$(date +%T) end ksz $s $sel (exit $st)"; (( st == 0 )) || r=1
        done
    done
    return $r
}

if has sel; then
    step sel 16 60 python -u "$SPEC/make_tsz_cluster_selections.py" -p "$CFG/selections_noclusters.yaml" \
        || { echo "ERROR: stage sel failed" >&2; exit 1; }
fi
if has stack; then
    rc=0
    stack_lane 150 BGS & a=$!
    stack_lane 120 LRG_z1 LRG_z4 & b=$!
    stack_lane 120 LRG_z2 LRG_z3 & c=$!
    wait $a || rc=1; wait $b || rc=1; wait $c || rc=1
    (( rc == 0 )) || { echo "ERROR: stage stack failed" >&2; exit 1; }
fi
if has ksz; then
    rc=0
    ksz_lane BGS & a=$!
    ksz_lane LRG_z1 LRG_z4 & b=$!
    ksz_lane LRG_z2 LRG_z3 & c=$!
    wait $a || rc=1; wait $b || rc=1; wait $c || rc=1
    (( rc == 0 )) || { echo "ERROR: stage ksz failed" >&2; exit 1; }
fi
if has kszoff; then
    step kszoff 64 200 python -u "$SPEC/tsz_cluster_cut_ksz.py" -p "$CFG/ksz_noclusters_offline.yaml" --nproc 32 \
        || { echo "ERROR: stage kszoff failed" >&2; exit 1; }
fi
if has summary; then
    step summary 4 16 python -u "$SPEC/tsz_cluster_cut_summary.py" -p "$CFG/noclusters_summary.yaml" \
        || { echo "ERROR: stage summary failed" >&2; exit 1; }
fi
date
exit 0
