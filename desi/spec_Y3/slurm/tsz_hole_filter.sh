#!/bin/bash
# tsz_hole_filter.sh: per-object filtering with the central-hole v2 filter (DSigma_lensing_hole, hole radii at the
# lensing bin edges 2 and 3 in one pass over the stamps; configs/tsz/hole_*.yaml), as parallel srun steps inside ONE
# interactive allocation (one node), one stage per allocation (each sized to finish well under 1 h 50).
#
# Run from a login node (the script runs there; each map step is one srun step on the compute node):
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J NAME \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_hole_filter.sh STAGE > LOG 2>&1
#
# Stages (config, map indices, catalogues; steps at once x CPUs x memory per step). Measured costs of the v2 filter
# (DSigma_lensing) alone: ~127k objects/min per 64-CPU step (LRG bin 1 data 4.7 min, BGS 17.5 min per map; docs/
# tsz_decision_tests.md), LRG random-s2 24.6 min per bin-1 map step at 50 CPUs, BGS random-s2 56 min per map step at
# 100 CPUs and ~155 GB (jobs 61607222, 61617454). The two hole radii in one pass cost ~1.05 x the v2 filter alone
# (analyzeObject's family fast path; login-node timing). Estimates include map and catalogue reads.
#   smoke       hole_smoke_LRG.yaml 0 1, DESIY3_LRG_z1, --limit 20000 (2 x 64 CPUs x 100G)            ~10-15 min
#   pilot       more_randoms_hole_LRG 0-4, hole_LRG 0-5, hole_random_LRG 0-4, DESIY3_LRG_z1 (4 x 64 x 110G) ~50 min
#   lrg234      hole_LRG 0-5, hole_random_LRG 0-4, DESIY3_LRG_z2-z4 (4 x 64 x 110G)                    ~60 min
#   lrg234-s2a  more_randoms_hole_LRG 0-4, DESIY3_LRG_z2 (5 x 50 x 88G, the measured random-s2 shape)  ~50-60 min
#   lrg234-s2b  more_randoms_hole_LRG 0-4, DESIY3_LRG_z3 z4 (5 x 50 x 88G)                             ~50 min
#   bgs-data    hole_BGS 0-5, DESIY3_BGS (4 x 64 x 110G)                                               ~45 min
#   bgs-s1      hole_random_BGS 0-4, DESIY3_BGS (4 x 64 x 110G)                                        ~45 min
#   bgs-s2a     more_randoms_hole_BGS 0 1, DESIY3_BGS (2 x 100 x 230G, the measured random-s2 shape)   ~60 min
#   bgs-s2b     more_randoms_hole_BGS 2 3, DESIY3_BGS (2 x 100 x 230G)                                 ~60 min
#   bgs-s2c     more_randoms_hole_BGS 4, DESIY3_BGS (1 x 100 x 230G)                                   ~60 min
# Random-s2 memory is not linear in the objects (BGS 1 x N_data ~13 GB, 4 x N_data ~155 GB per step), so its stages
# keep the step shapes measured with the v2 filter; the hole pass adds a few GB of per-object results.
# Outputs that already match are skipped (--skip-existing: only if every output of a pass exists and matches), so a
# stage can be rerun after a partial failure. The random catalogues (random-s1, random-s2) exist already;
# make_tsz_random_catalog.py --if-needed keeps them (and refuses a mismatch) before the random stages.
#
# Options: -k K, -c C, -m MEM override the stage's steps at once, CPUs and memory [GB] per step.
# Per-step logs: $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs)/tsz_hole_{stage}_{config}_map{i}_{job}.log, timed
# with /usr/bin/time -v. The exit code is non-zero if any step failed.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
DRIVER="$SPEC/make_tsz_stacks_yaml.py"
RANDOM_HELPER="$SPEC/make_tsz_random_catalog.py"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"

usage() { sed -n '2,33p' "$0"; exit 2; }
K=""; C=""; MEM=""
while getopts "k:c:m:h" opt; do
    case "$opt" in
        k) K="$OPTARG" ;;
        c) C="$OPTARG" ;;
        m) MEM="$OPTARG" ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 1 ]] || usage
STAGE="$1"

LIMIT=""
LRG234="DESIY3_LRG_z2 DESIY3_LRG_z3 DESIY3_LRG_z4"
# TASKS: "config map_index" pairs, longest first
case "$STAGE" in
    smoke)      CATS="DESIY3_LRG_z1"; LIMIT=20000; k=2; c=64; mem=100
                TASKS=("hole_smoke_LRG 0" "hole_smoke_LRG 1") ;;
    pilot)      CATS="DESIY3_LRG_z1"; k=4; c=64; mem=110
                TASKS=("more_randoms_hole_LRG 0" "more_randoms_hole_LRG 1" "more_randoms_hole_LRG 2"
                       "more_randoms_hole_LRG 3" "more_randoms_hole_LRG 4"
                       "hole_LRG 0" "hole_LRG 1" "hole_LRG 2" "hole_LRG 3" "hole_LRG 4" "hole_LRG 5"
                       "hole_random_LRG 0" "hole_random_LRG 1" "hole_random_LRG 2" "hole_random_LRG 3" "hole_random_LRG 4") ;;
    lrg234)     CATS="$LRG234"; k=4; c=64; mem=110
                TASKS=("hole_LRG 0" "hole_LRG 1" "hole_LRG 2" "hole_LRG 3" "hole_LRG 4" "hole_LRG 5"
                       "hole_random_LRG 0" "hole_random_LRG 1" "hole_random_LRG 2" "hole_random_LRG 3" "hole_random_LRG 4") ;;
    lrg234-s2a) CATS="DESIY3_LRG_z2"; k=5; c=50; mem=88
                TASKS=("more_randoms_hole_LRG 0" "more_randoms_hole_LRG 1" "more_randoms_hole_LRG 2"
                       "more_randoms_hole_LRG 3" "more_randoms_hole_LRG 4") ;;
    lrg234-s2b) CATS="DESIY3_LRG_z3 DESIY3_LRG_z4"; k=5; c=50; mem=88
                TASKS=("more_randoms_hole_LRG 0" "more_randoms_hole_LRG 1" "more_randoms_hole_LRG 2"
                       "more_randoms_hole_LRG 3" "more_randoms_hole_LRG 4") ;;
    bgs-data)   CATS="DESIY3_BGS"; k=4; c=64; mem=110
                TASKS=("hole_BGS 0" "hole_BGS 1" "hole_BGS 2" "hole_BGS 3" "hole_BGS 4" "hole_BGS 5") ;;
    bgs-s1)     CATS="DESIY3_BGS"; k=4; c=64; mem=110
                TASKS=("hole_random_BGS 0" "hole_random_BGS 1" "hole_random_BGS 2" "hole_random_BGS 3" "hole_random_BGS 4") ;;
    bgs-s2a)    CATS="DESIY3_BGS"; k=2; c=100; mem=230
                TASKS=("more_randoms_hole_BGS 0" "more_randoms_hole_BGS 1") ;;
    bgs-s2b)    CATS="DESIY3_BGS"; k=2; c=100; mem=230
                TASKS=("more_randoms_hole_BGS 2" "more_randoms_hole_BGS 3") ;;
    bgs-s2c)    CATS="DESIY3_BGS"; k=1; c=100; mem=230
                TASKS=("more_randoms_hole_BGS 4") ;;
    *) echo "ERROR: unknown stage $STAGE" >&2; usage ;;
esac
K="${K:-$k}"; C="${C:-$c}"; MEM="${MEM:-$mem}"
NN="${SLURM_JOB_NUM_NODES:-1}"
if (( K * C > 256 * NN || K * MEM > 476 * NN )); then
    echo "ERROR: $K steps x $C CPUs / ${MEM}G do not fit on $NN node(s)" >&2; exit 2
fi
EXTRA=(--skip-existing)
[[ -n "$LIMIT" ]] && EXTRA+=(--limit "$LIMIT")
read -r -a CATARR <<< "$CATS"
[[ -n "${SLURM_JOB_ID:-}" ]] || { echo "ERROR: run inside salloc" >&2; exit 2; }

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
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; stage $STAGE; catalogues ${CATARR[*]}; ${#TASKS[@]} steps, $K at once," \
     "-c $C, ${MEM}G each; ${EXTRA[*]}"
date
cd "$SPEC" || exit 2

# the random catalogues of the configs used: kept if their sidecars match (--if-needed), refused otherwise
for cfg in $(printf '%s\n' "${TASKS[@]}" | cut -d' ' -f1 | sort -u); do
    srun -N 1 -n 1 -c 2 --exact --mem=8G python -u "$RANDOM_HELPER" -p "$CFG/$cfg.yaml" --if-needed || {
        echo "ERROR: random catalogue step failed for $cfg" >&2; exit 1; }
done

rc=0
running=0
for task in "${TASKS[@]}"; do
    read -r cfg idx <<< "$task"
    if (( running >= K )); then
        wait -n || rc=1
        running=$((running - 1))
    fi
    log="$LOGDIR/tsz_hole_${STAGE}_${cfg}_map${idx}_${JOB}.log"
    echo "start $cfg map $idx -> $log"; date
    srun -N 1 -n 1 -c "$C" --exact --mem="${MEM}G" /usr/bin/time -v \
        python -u "$DRIVER" -p "$CFG/$cfg.yaml" --map-index "$idx" --cat-names "${CATARR[@]}" --nproc "$C" \
        "${EXTRA[@]}" > "$log" 2>&1 &
    running=$((running + 1))
done
while (( running > 0 )); do
    wait -n || rc=1
    running=$((running - 1))
done
date
if (( rc != 0 )); then echo "ERROR: at least one step failed; see $LOGDIR/tsz_hole_${STAGE}_*_${JOB}.log" >&2; fi
exit $rc
