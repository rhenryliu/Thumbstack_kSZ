#!/bin/bash
# tsz_ycheck.sh: the known-answer test of the tSZ amplitude on ACT DR5 clusters ("Unit I"), in one allocation.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work is in srun
# steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 00:30:00 -A desi -J tsz-ycheck \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_ycheck.sh [STAGE ...] > LOG 2>&1
#
# Stages, in order (default: clusters, i.e. all four):
#   catalog  ACT DR5 clusters -> ThumbStack catalogue, sidecar, selections (make_tsz_cluster_catalog.py; kept if it
#            exists from the same FITS file)
#   filter   the v2 filter (DSigma_lensing) at the clusters: nilc-fid and nilc-cib_b1.6_T24.0 with the wide mask
#            without cluster holes (clusters_widemask.yaml), nilc-fid with the kSZ mask (clusters_kszmask.yaml),
#            three srun steps at once (tsz_pilot_filter.sh)
#   model    the Arnaud et al. (2010) prediction per cluster and variant (tsz_cluster_model.py)
#   check    data against model, tables and figures in $TSZ/cluster_check/ (tsz_cluster_check.py)
#   clusters all four
# The photometric pz1 CAP cross-check (STATUS "Next", item 8) has no stage: it was stopped because the published
# profile could not be identified (the Zenodo fig4.csv of 2502.08850 has identical columns for every bin and map).
# Not measured; estimates from docs/tsz_decision_tests.md "Measured costs" (LRG bin 1, 597k objects: 4.7 min per
# map at a quarter node, map loading included; 4,195 clusters are negligible next to the map and mask reads): catalog
# < 1 min, filter ~3-5 min, model ~3-5 min (timed on a login node: 40 clusters x 8 variants in 5 s), check ~2 min.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed; a failed
# stage stops the later ones.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
(( ${#STAGES[@]} )) || STAGES=(clusters)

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
    local log="$LOGDIR/tsz_ycheck_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" || "$x" == clusters ]] && return 0; done; return 1; }

if has catalog; then
    step catalog 2 8 python -u "$SPEC/make_tsz_cluster_catalog.py" -p "$CFG/clusters_act_dr5_catalog.yaml" \
        || { echo "ERROR: stage catalog failed" >&2; exit 1; }
fi
if has filter; then
    rc=0
    TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_pilot_filter.sh" -k 2 -c 64 -m 120 "$CFG/clusters_widemask.yaml" 0 1 & a=$!
    TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_pilot_filter.sh" -k 1 -c 64 -m 120 "$CFG/clusters_kszmask.yaml" 0 & b=$!
    wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage filter failed" >&2; exit 1; }
fi
if has model; then
    step model 4 16 python -u "$SPEC/tsz_cluster_model.py" -p "$CFG/cluster_model_act_dr5.yaml" \
        || { echo "ERROR: stage model failed" >&2; exit 1; }
fi
if has check; then
    step check 32 60 python -u "$SPEC/tsz_cluster_check.py" -p "$CFG/cluster_check_act_dr5.yaml" --nproc 32 \
        || { echo "ERROR: stage check failed" >&2; exit 1; }
fi
date
exit 0
