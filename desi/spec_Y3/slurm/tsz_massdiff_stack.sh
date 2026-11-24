#!/bin/bash
# tsz_massdiff_stack.sh: the stacks of the mass-differential and dust-split tests: the tSZ stacks with joint groups
# (tsz_stack.py, configs/tsz/massdiff_stack_{sample}_{v2,hole1.96,hole2.59}.yaml: selections full, stellar-mass thirds,
# six stellar-mass bins and, for LRG, the -m40- dust splits; one joint file per group) and the kSZ stacks with the same
# selections (tsz_hole_ksz.py, configs/tsz/massdiff_ksz_{LRG,BGS}.yaml). Outputs: $TSZ/stacks/massdiff_*/ and
# $TSZ/massdiff/ksz/ (new folders; nothing existing is overwritten).
#
# Runs inside an allocation only (it refuses otherwise); this script runs on the login node of the allocation and
# all work is in srun steps on the compute node:
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-massdiff \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_massdiff_stack.sh STAGE [STAGE ...] > LOG 2>&1
#
# Stages (run in the order given; a failed stage stops the later ones):
#   v2            the v2 filter (`DSigma_lensing`), five samples, three lanes (BGS; LRG z2 + z4; LRG z1 + z3), and in a
#                 fourth lane the kSZ: LRG bins 1-4 with the three filters, then BGS with the v2 filter only
#   ksz           the kSZ lane alone
#   hole-lrg1     the central-hole v2 filters (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`), LRG bin 1
#   hole-lrg234   the same for LRG bins 2-4 (needs the random-s2 hole filtering: tsz_hole_filter.sh lrg234-s2a/b)
#   hole-bgs      the same for BGS (needs the BGS hole filtering: bgs-data, bgs-s1, bgs-s2a/b/c)
# Every tSZ config is dry-run first: a config with a missing input is not run (reported; the stage then fails).
#
# Cost (estimates from measured runs, not run with these configs): bootstrap time ~ N_u x columns x n_boot / processes
# with N_u the stacked objects and columns = selections x maps x bins; a smoke run of massdiff_stack_LRG_z4_v2.yaml
# (24 selections, 1080 columns, 300 resamples) took 6.0 s for the data bootstrap with 4 processes, i.e. 3.4e-10 s per
# object x column x resample-process; the random union (one selection, 45 columns) is dominated by the draws
# (LRG z1 hole stack, job 61898469: 120 s for 2.2 M objects at 32 processes). Per config at 32 processes: LRG z4 ~3 min,
# z1 ~4-5, z3 ~5, z2 ~6-7, BGS ~12-15 (data 1.63 M x 450 columns, union 8.3 M objects); memory LRG < 20 GB, BGS
# < 50 GB (the more_randoms stacks with 9 maps used 11.5-17.6 GB for LRG and 42 GB for BGS). The kSZ: LRG ~2-3 min
# per sample, BGS ~3 min. Stage v2 ~20-25 min in all with contention; hole-lrg1 ~6 min; hole-lrg234 ~15 min;
# hole-bgs ~15-20 min.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs): tsz_massdiff_{step}_{jobid}_{time}.log (a stage
# rerun in the same allocation writes new logs). The kSZ runs one step per sample, each after a check of its inputs
# (filtering of every filter, production text files, selections, catalogue); a sample with a missing input is skipped
# and the lane exits non-zero.

set -o pipefail

if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    echo "ERROR: run this inside an allocation: salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-massdiff bash $0 STAGE ..." >&2
    exit 2
fi
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
if (( ${#STAGES[@]} == 0 )); then
    echo "ERROR: name the stages: v2 ksz hole-lrg1 hole-lrg234 hole-bgs" >&2
    exit 2
fi
for s in "${STAGES[@]}"; do
    case "$s" in v2|ksz|hole-lrg1|hole-lrg234|hole-bgs) ;; *) echo "ERROR: unknown stage $s" >&2; exit 2 ;; esac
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
JOB="$SLURM_JOB_ID"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; stages ${STAGES[*]}"; date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_massdiff_${name}_${JOB}_$(date +%Y%m%d-%H%M%S).log"   # a rerun never overwrites a log
    echo "$(date +%T) start $name -> $log"
    srun -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    return $s
}

inputs_ok() {  # config name (without massdiff_stack_ and .yaml): every input of its dry run exists
    local out
    out="$(python "$SPEC/tsz_stack.py" -p "$CFG/massdiff_stack_$1.yaml" --dry-run 2>&1)" || { echo "$out" >&2; return 1; }
    if grep -q "(missing)" <<< "$out"; then
        echo "ERROR: massdiff_stack_$1.yaml: $(grep -c '(missing)' <<< "$out") inputs missing; not run:" >&2
        grep "(missing)" <<< "$out" >&2
        return 1
    fi
}

tsz_lane() {  # memory [G], config names...
    local m="$1"; shift
    local r=0
    for c in "$@"; do
        inputs_ok "$c" || { r=1; continue; }
        step "stack_$c" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/massdiff_stack_$c.yaml" --nproc 32 || r=1
    done
    return $r
}

ksz_inputs_ok() {  # kSZ config, sample: the filtering of every filter, the production files, selections, catalogue
    python - "$1" "$2" <<'PYEOF'
import os, sys, yaml
sys.path.insert(0, os.getcwd())
import tsz_hole_ksz as H
cfg = yaml.safe_load(open(sys.argv[1])); s = sys.argv[2]; spec = cfg['samples'][s]
need = [spec['catalogue']]
for fn in cfg['filters']:
    if (cfg.get('filter_sources') or {}).get(fn, 'npz') == 'production':
        d = H.production_dir(cfg, spec)
        need += [os.path.join(d, f'{fn}_{x}') for x in ('filtmap.txt', 'filtmask.txt', 'ksz_uniformweight_measured.txt')]
    else:
        need.append(H.filtering_path(cfg, spec, fn))
need += [cfg['selection_template'].format(tsz_root=cfg['output']['root'], cat=spec['cat'], sel=x)
         for x in cfg.get('selections') or []]
miss = [p for p in need if not os.path.exists(p)]
for p in miss:
    print(f"ERROR: {os.path.basename(sys.argv[1])} {s}: missing {p}", file=sys.stderr)
sys.exit(1 if miss else 0)
PYEOF
}

ksz_lane() {  # one step per sample, each pre-checked: a sample with a missing input is skipped (non-zero exit kept)
    local r=0 kind s m
    for kind in LRG BGS; do
        m=$([[ $kind == BGS ]] && echo 64 || echo 48)
        for s in $(python -c "import yaml; print(' '.join(yaml.safe_load(open('$CFG/massdiff_ksz_$kind.yaml'))['samples']))"); do
            ksz_inputs_ok "$CFG/massdiff_ksz_$kind.yaml" "$s" || { r=1; continue; }
            step "ksz_$s" 64 "$m" python -u "$SPEC/tsz_hole_ksz.py" -p "$CFG/massdiff_ksz_$kind.yaml" --samples "$s" \
                --nproc 32 || r=1
        done
    done
    return $r
}

wait_all() {  # stage name, pids...
    local name="$1"; shift
    local rc=0 p
    for p in "$@"; do wait "$p" || rc=1; done
    (( rc == 0 )) || { echo "ERROR: stage $name failed" >&2; exit 1; }
}

for stage in "${STAGES[@]}"; do
    echo "$(date +%T) stage $stage"
    case "$stage" in
        v2)
            tsz_lane 96 BGS_v2 & l1=$!
            tsz_lane 48 LRG_z2_v2 LRG_z4_v2 & l2=$!
            tsz_lane 48 LRG_z1_v2 LRG_z3_v2 & l3=$!
            ksz_lane & l4=$!
            wait_all v2 $l1 $l2 $l3 $l4 ;;
        ksz)
            ksz_lane & l1=$!
            wait_all ksz $l1 ;;
        hole-lrg1)
            tsz_lane 48 LRG_z1_hole1.96 & l1=$!
            tsz_lane 48 LRG_z1_hole2.59 & l2=$!
            wait_all hole-lrg1 $l1 $l2 ;;
        hole-lrg234)
            tsz_lane 48 LRG_z2_hole1.96 LRG_z2_hole2.59 & l1=$!
            tsz_lane 48 LRG_z3_hole1.96 LRG_z3_hole2.59 & l2=$!
            tsz_lane 48 LRG_z4_hole1.96 LRG_z4_hole2.59 & l3=$!
            wait_all hole-lrg234 $l1 $l2 $l3 ;;
        hole-bgs)
            tsz_lane 96 BGS_hole1.96 & l1=$!
            tsz_lane 96 BGS_hole2.59 & l2=$!
            wait_all hole-bgs $l1 $l2 ;;
    esac
done
date
exit 0
