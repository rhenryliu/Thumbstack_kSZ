#!/bin/bash
# tsz_tests_stack.sh: stacks and comparisons of decision tests T7-T9 and T15, in one allocation.
#
# Meant to run inside an allocation, from a login node (this script runs on the login node; all work
# is in srun steps on the compute node):
#   salloc -q interactive -C cpu -N 1 -t 01:45:00 -A desi -J tsz-tests-stack \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_tests_stack.sh > LOG 2>&1
#
# Needs: the T7-T9 per-object filtering (configs/tsz/tests_T7T8T9_*.yaml) and the selection files
# (tsz_selections.py). Steps:
#   background (128 logical CPUs): T15 for BGS, the longest (stack_tests_T15_BGS.yaml: stack, compare);
#   foreground (128 logical CPUs), in order:
#     0. recheck: the pilot LRG stack redone with the current code into $TSZ/stacks_recheck/ and
#        compared array by array with the committed pilot stack (must be identical);
#     1. T7-T9 for LRG bin 1 and BGS (stack_tests_T7T8T9_*.yaml: stack, compare);
#     2. T15 for LRG bin 1.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed.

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
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}"; date
rc=0
cd "$SPEC" || exit 2

stack_and_compare() {  # name, cpus, mem[G]
    local name="$1" c="$2" m="$3"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v \
        python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_tests_$name.yaml" --nproc $((c / 2)) \
        > "$LOGDIR/tsz_stack_tests_${name}_${JOB}.log" 2>&1 || return 1
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v \
        python -u "$SPEC/tsz_compare.py" -p "$CFG/stack_tests_$name.yaml" \
        > "$LOGDIR/tsz_compare_tests_${name}_${JOB}.log" 2>&1 || return 1
}

( stack_and_compare T15_BGS 128 200 ) &
bg=$!
echo "started T15 BGS in the background -> $LOGDIR/tsz_{stack,compare}_tests_T15_BGS_${JOB}.log"

# 0. the pilot LRG stack with the current code against the committed outputs
srun -n 1 -c 128 --exact --mem=60G python -u - > "$LOGDIR/tsz_recheck_pilot_LRG_z1_${JOB}.log" 2>&1 <<EOF || { echo "ERROR: recheck stack failed" >&2; rc=1; }
import sys, yaml
sys.path.insert(0, "$SPEC")
import tsz_stack as ts
c = yaml.safe_load(open("$CFG/stack_pilot_LRG_z1.yaml"))
c['paths']['output_dir'] = '{tsz_root}/stacks_recheck/{stack_tag}'
ts.run(c, nproc=64)
EOF
n_same=0; n_diff=0
for f in "$TSZ"/stacks/pilot_LRG_z1_DSigma_lensing/*.npz; do
    g="$TSZ/stacks_recheck/pilot_LRG_z1_DSigma_lensing/$(basename "$f")"
    if python "$SPEC/tsz_compare.py" --identical "$f" "$g" >> "$LOGDIR/tsz_recheck_pilot_LRG_z1_${JOB}.log" 2>&1; then
        n_same=$((n_same + 1))
    else
        n_diff=$((n_diff + 1)); echo "DIFFERS: $(basename "$f")"
    fi
done
echo "recheck of the pilot LRG stack: $n_same identical, $n_diff different"
(( n_diff == 0 && n_same > 0 )) || { echo "ERROR: the pilot stack is not reproduced" >&2; rc=1; }
date

for name in T7T8T9_LRG_z1 T7T8T9_BGS T15_LRG_z1; do
    echo "stack and compare $name -> $LOGDIR/tsz_{stack,compare}_tests_${name}_${JOB}.log"
    stack_and_compare "$name" 128 150 || { echo "ERROR: $name failed" >&2; rc=1; }
    date
done

wait "$bg" || { echo "ERROR: T15 BGS failed" >&2; rc=1; }
date
exit $rc
