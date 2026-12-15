#!/bin/bash
# tsz_radio21_stack.sh: the stacks of the radio-clean restack with the 2.1' NVSS cut at 1-6' (tsz_stack.py,
# configs/tsz/radio21_stack_{sample}_{v2,hole1.96,hole2.59}.yaml: the full sample, radio-clean_nvss_r1.0,
# radio-clean_nvss_r2.1 and radio-matched_nvss_r2.1, with the full sample's random-s1+s2 (joint group 'radio') and with
# random-s1+s2 under the same cut (random-s1+s2-cut: differences and double differences)). Outputs: $TSZ/stacks/radio21_*/
# (new folders, so nothing existing is overwritten; a rerun refuses to replace its own stacks unless RADIO21_REPLACE=1). Comparison afterwards, on a login node: checks/tsz_radio21_check.py.
#
# Runs inside an allocation only (it refuses otherwise); this script runs on the login node of the allocation and
# all work is in srun steps on the compute node:
#   salloc -q interactive -C cpu -N 1 -t 01:20:00 -A desi -J tsz-radio21 \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_radio21_stack.sh > LOG 2>&1
#
# Four lanes of 64 CPUs and 32 bootstrap processes each (as tsz_widesel_stack.sh); 15 configs.
# Cost: EXTRAPOLATED from the widesel stacks of job 62221132 (32 processes; /pscratch/sd/r/rhliu/logs/
# tsz_widesel_stack_*_62221132_*.log), not measured with these configs. There the bootstrap time per stack went as
# rows x (intercept + slope x columns): BGS data 1.63 M rows x 135 columns 97 s, random-s1 1.65 M x 90 / 70 columns
# 86 / 77 s, random-s1+s2 8.26 M x 45 columns 322 s; whole config BGS 10.7 min, LRG 1.3-4.6 min. Here each config
# stacks the data (4 selections: 180 columns for the v2 filter, 140 / 120 for the 1.96' / 2.59' hole), the full union
# (1 selection) and the cut union (4 selections over the same 5 x N_data rows): BGS bootstrap about 110 + 320 + 550 s,
# about 20 min per BGS config with loading and writing; LRG about 1.6-1.8 x the widesel config: z1 ~7, z2 ~8, z3 ~6.5,
# z4 ~2.5 min. Lanes: ~28 / ~34 / ~33 / ~38 min, so ~40 min wall; request 1 h 20 min (under the 2-h limit of a
# background salloc). Memory: widesel BGS peak RSS 13.5 GB of the parent with a 3 GB union value matrix; the cut union's
# is 8.26 M x 180 x 8 B = 11.9 GB, plus 32 workers' count batches (8 x 8.26 M x 8 B = 0.53 GB each, 17 GB): BGS ~45 GB
# expected, 110 G requested per BGS lane; LRG < 20 GB expected (LRG z2 union 3.4 M rows), 60 G for the LRG lane.
# Total 390 G of the ~476 G Slurm allows on a CPU node.
# Every config is dry-run first: a config with a missing input is not run (reported; the lane then fails).
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs): tsz_radio21_{step}_{jobid}_{time}.log.
# Rehearsed (LRG z4, two y maps, 16 bootstraps) on the login node on 2026-12-14 under $TSZ/radio21_rehearsal/;
# run once as job 63199405 (2026-12-14, interactive, COMPLETED 0:0, 33 min 47 s wall; BGS configs 17.5-20 min and up
# to 45.7 GB MaxRSS, LRG configs 2-8 min and up to 21.5 GB).
set -o pipefail

if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    echo "ERROR: run this inside an allocation: salloc -q interactive -C cpu -N 1 -t 01:20:00 -A desi -J tsz-radio21 bash $0" >&2
    exit 2
fi
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
TSZ_ROOT="${TSZ_ROOT:-/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI}"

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
    local log="$LOGDIR/tsz_radio21_${name}_${JOB}_$(date +%Y%m%d-%H%M%S).log"   # a rerun never overwrites a log
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

inputs_ok() {  # config name (without radio21_stack_ and .yaml): every input of its dry run exists
    local out
    out="$(python "$SPEC/tsz_stack.py" -p "$CFG/radio21_stack_$1.yaml" --dry-run 2>&1)" || { echo "$out" >&2; return 1; }
    if grep -q "(missing)" <<< "$out"; then
        echo "ERROR: radio21_stack_$1.yaml: $(grep -c '(missing)' <<< "$out") inputs missing; not run:" >&2
        grep "(missing)" <<< "$out" >&2
        return 1
    fi
}

lane() {  # memory [G], config names...
    local m="$1"; shift
    local r=0
    for c in "$@"; do
        inputs_ok "$c" || { r=1; continue; }
        # the stacks are the recorded inputs of checks/tsz_radio21_check.py: never replaced unless asked
        local tag; tag="$(sed -n 's/^stack_tag: *//p' "$CFG/radio21_stack_$c.yaml" | tr -d "'\"")"
        if [[ -z "$tag" ]]; then echo "ERROR: radio21_stack_$c.yaml: no stack_tag" >&2; r=1; continue; fi
        if compgen -G "$TSZ_ROOT/stacks/$tag/*.npz" > /dev/null && [[ "${RADIO21_REPLACE:-0}" != 1 ]]; then
            echo "ERROR: $TSZ_ROOT/stacks/$tag holds stacks; set RADIO21_REPLACE=1 to replace them" >&2; r=1; continue
        fi
        step "stack_$c" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/radio21_stack_$c.yaml" --nproc 32 || r=1
    done
    return $r
}

lane 110 BGS_v2 LRG_z4_v2 LRG_z4_hole1.96 LRG_z4_hole2.59 & p1=$!
lane 110 BGS_hole1.96 LRG_z1_v2 LRG_z1_hole1.96 & p2=$!
lane 110 BGS_hole2.59 LRG_z3_v2 LRG_z3_hole1.96 & p3=$!
lane 60 LRG_z2_v2 LRG_z2_hole1.96 LRG_z2_hole2.59 LRG_z1_hole2.59 LRG_z3_hole2.59 & p4=$!
status=0
for p in $p1 $p2 $p3 $p4; do wait "$p" || status=1; done
date
echo "tsz_radio21_stack.sh: exit $status"
exit $status
