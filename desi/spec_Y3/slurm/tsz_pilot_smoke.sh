#!/bin/bash
# tsz_pilot_smoke.sh: smoke test of the tSZ per-object filtering (make_tsz_stacks_yaml.py), one node.
#
# Meant to run inside an interactive allocation, from a login node (this script runs on the login
# node; every step that does work is an srun step on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 00:45:00 -A desi -J tsz-smoke \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_pilot_smoke.sh [CONFIG] [LIMIT] [NPROC] > LOG 2>&1
#
# Steps, one after the other:
#   1. --dry-run of CONFIG (every input EXISTS);
#   2. --limit LIMIT filtering of CONFIG's catalogues on nilc-fid;
#   3. the same on sf-actplanck-daynight-f150-srcfree-coadd (an IQU file: Stokes I only);
# steps 2-3 under /usr/bin/time -v (wall time, "Maximum resident set size" = peak memory of the
# parent process; the sharedmem workers are forked children, see the log for their count).
# Defaults: CONFIG = configs/tsz/pilot_LRG_z1.yaml, LIMIT = 20000, NPROC = 64.
# Outputs land under output.root/.../{field}_{filter_cut}_limit{LIMIT}/, apart from full runs.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
DRIVER="$SPEC/make_tsz_stacks_yaml.py"
CONFIG="$(realpath "${1:-$SPEC/configs/tsz/pilot_LRG_z1.yaml}")"
LIMIT="${2:-20000}"
NPROC="${3:-64}"
TAGS=(nilc-fid sf-actplanck-daynight-f150-srcfree-coadd)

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
echo "job ${SLURM_JOB_ID:-none} on ${SLURM_JOB_NODELIST:-?}; config $CONFIG; limit $LIMIT; nproc $NPROC"
date

srun -n 1 -c 4 --mem=8G python -u "$DRIVER" -p "$CONFIG" --dry-run || { echo "ERROR: dry run failed" >&2; exit 1; }

rc=0
for tag in "${TAGS[@]}"; do
    echo "=== smoke: $tag, --limit $LIMIT, --nproc $NPROC"; date
    srun -n 1 -c "$NPROC" /usr/bin/time -v \
        python -u "$DRIVER" -p "$CONFIG" --map-tag "$tag" --limit "$LIMIT" --nproc "$NPROC" || {
        echo "ERROR: smoke step $tag failed" >&2; rc=1; }
done
date
exit $rc
