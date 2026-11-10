#!/bin/bash
# tsz_common_beam.sh: common-beam maps (make_tsz_common_beam_maps.py), one srun step per map.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; each map
# is one srun step on the compute node):
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-cb \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_common_beam.sh [options] CONFIG IDX [IDX ...] > LOG 2>&1
#
#   CONFIG     a configs/tsz/common_beam_*.yaml
#   IDX ...    map indices (0-based, the config's maps list), one srun step each
#   -k K       steps running at once (default 5)
#   -c C       logical CPUs per step, also OMP_NUM_THREADS of the libsharp transforms (default 256 / K)
#   -m MEM     memory per step in GB (default 440 / K; one 0.5' map needs about 10-15 GB)
#   -s         pass --skip-existing (rerun after a partial failure)
#   -V         run --validate on the maps instead of making them (bright-source profiles)
#
# Each step writes its own log under $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs), timed with
# /usr/bin/time -v. The exit code is non-zero if any step failed. A --dry-run of the whole config
# runs first, on the login node, and stops the job if an input is missing.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
MAKER="$SPEC/make_tsz_common_beam_maps.py"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"

K=5; C=""; MEM=""; SKIP=""; MODE=""
usage() { sed -n '2,20p' "$0"; exit 2; }
while getopts "k:c:m:sVh" opt; do
    case "$opt" in
        k) K="$OPTARG" ;;
        c) C="$OPTARG" ;;
        m) MEM="$OPTARG" ;;
        s) SKIP="--skip-existing" ;;
        V) MODE="--validate" ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -ge 2 ]] || usage
CONFIG="$(realpath "$1")"; shift
IDX=("$@")
C="${C:-$((256 / K))}"
MEM="${MEM:-$((440 / K))}"
if (( K * C > 256 )); then echo "ERROR: $K steps x $C CPUs > 256" >&2; exit 2; fi
if (( K * MEM > 476 )); then echo "ERROR: $K steps x ${MEM} GB > 476 GB" >&2; exit 2; fi
EXTRA=()
[[ -n "$SKIP" ]] && EXTRA+=("$SKIP")
[[ -n "$MODE" ]] && EXTRA+=("$MODE")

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
mkdir -p "$LOGDIR"
JOB="${SLURM_JOB_ID:-nojob}"
NAME="$(basename "$CONFIG" .yaml)"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; config $CONFIG; maps ${IDX[*]}; $K at once, -c $C (OMP_NUM_THREADS), ${MEM}G each; ${EXTRA[*]:-}"
date

OMP_NUM_THREADS=1 python -u "$MAKER" -p "$CONFIG" --map-index "${IDX[@]}" --dry-run || {
    echo "ERROR: dry run failed (missing input?)" >&2; exit 1; }

rc=0
running=0
for idx in "${IDX[@]}"; do
    if (( running >= K )); then
        wait -n || rc=1
        running=$((running - 1))
    fi
    log="$LOGDIR/tsz_common_beam_${NAME}${MODE:+_validate}_map${idx}_${JOB}.log"
    echo "start map $idx -> $log"; date
    OMP_NUM_THREADS="$C" srun -n 1 -c "$C" --exact --mem="${MEM}G" /usr/bin/time -v \
        python -u "$MAKER" -p "$CONFIG" --map-index "$idx" ${EXTRA[@]+"${EXTRA[@]}"} > "$log" 2>&1 &
    running=$((running + 1))
done
while (( running > 0 )); do
    wait -n || rc=1
    running=$((running - 1))
done
date
if (( rc != 0 )); then echo "ERROR: at least one map step failed; see $LOGDIR/tsz_common_beam_${NAME}*_${JOB}.log" >&2; fi
exit $rc
