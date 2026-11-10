#!/bin/bash
# tsz_pilot_filter.sh: tSZ per-object filtering of several maps of one config as parallel job steps.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; each map
# is one srun step on the compute node):
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-filter \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_pilot_filter.sh [options] CONFIG IDX [IDX ...] > LOG 2>&1
#
#   CONFIG     a configs/tsz/*.yaml
#   IDX ...    map indices (0-based, the config's maps list) to filter, one srun step each
#   -k K       steps running at once (default 4)
#   -c C       logical CPUs per step, also the pool size --nproc (default 256 x nodes / K)
#   -m MEM     memory per step in GB (default 440 x nodes / K)
# With an allocation of several nodes (salloc -N n) the steps spread over the nodes: K up to 4 n
# at 64 CPUs each.
#   -l LIMIT   pass --limit LIMIT (smoke tests)
#   -s         pass --skip-existing (rerun after a partial failure)
#
# For a random-positions config, the random catalogues are drawn first (make_tsz_random_catalog.py
# --if-needed, one step). Each map step writes its own log, under $TSZ_LOGDIR (default
# /pscratch/sd/r/rhliu/logs), timed with /usr/bin/time -v. The exit code is non-zero if any step failed.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
DRIVER="$SPEC/make_tsz_stacks_yaml.py"
RANDOM_HELPER="$SPEC/make_tsz_random_catalog.py"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"

K=4; C=""; MEM=""; LIMIT=""; SKIP=""
usage() { sed -n '2,22p' "$0"; exit 2; }
while getopts "k:c:m:l:sh" opt; do
    case "$opt" in
        k) K="$OPTARG" ;;
        c) C="$OPTARG" ;;
        m) MEM="$OPTARG" ;;
        l) LIMIT="$OPTARG" ;;
        s) SKIP="--skip-existing" ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -ge 2 ]] || usage
CONFIG="$(realpath "$1")"; shift
IDX=("$@")
NN="${SLURM_JOB_NUM_NODES:-1}"   # nodes of the allocation: each step runs on one node
C="${C:-$((256 * NN / K))}"
(( C > 256 )) && C=256
MEM="${MEM:-$((440 * NN / K))}"
(( MEM > 440 )) && MEM=440
if (( K * C > 256 * NN )); then echo "ERROR: $K steps x $C CPUs > $((256 * NN)) ($NN nodes)" >&2; exit 2; fi
EXTRA=()
[[ -n "$LIMIT" ]] && EXTRA+=(--limit "$LIMIT")
[[ -n "$SKIP" ]] && EXTRA+=("$SKIP")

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
export OMP_NUM_THREADS=1
mkdir -p "$LOGDIR"
JOB="${SLURM_JOB_ID:-nojob}"
NAME="$(basename "$CONFIG" .yaml)"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; config $CONFIG; maps ${IDX[*]}; $K at once, -c $C, ${MEM}G each; ${EXTRA[*]}"
date

srun -N 1 -n 1 -c 2 --exact --mem=8G python -u "$RANDOM_HELPER" -p "$CONFIG" --if-needed || {
    echo "ERROR: random catalogue step failed" >&2; exit 1; }

rc=0
running=0
for idx in "${IDX[@]}"; do
    if (( running >= K )); then
        wait -n || rc=1
        running=$((running - 1))
    fi
    log="$LOGDIR/tsz_filter_${NAME}_map${idx}_${JOB}.log"
    echo "start map $idx -> $log"; date
    srun -N 1 -n 1 -c "$C" --exact --mem="${MEM}G" /usr/bin/time -v \
        python -u "$DRIVER" -p "$CONFIG" --map-index "$idx" --nproc "$C" ${EXTRA[@]+"${EXTRA[@]}"} > "$log" 2>&1 &
    running=$((running + 1))
done
while (( running > 0 )); do
    wait -n || rc=1
    running=$((running - 1))
done
date
if (( rc != 0 )); then echo "ERROR: at least one map step failed; see $LOGDIR/tsz_filter_${NAME}_map*_${JOB}.log" >&2; fi
exit $rc
