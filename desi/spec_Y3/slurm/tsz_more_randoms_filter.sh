#!/bin/bash
#SBATCH --account=desi
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --nodes=4
#SBATCH --time=03:00:00
#SBATCH --licenses=scratch,cfs
#SBATCH --job-name=tsz-more-randoms
#SBATCH --output=/pscratch/sd/r/rhliu/logs/%x-%j.out
#SBATCH --error=/pscratch/sd/r/rhliu/logs/%x-%j.err
# tsz_more_randoms_filter.sh: draw the random-s2 catalogues (4 x N_data per sample, disjoint from random-s1;
# make_tsz_random_catalog.py --if-needed) and filter them on the nine maps of configs/tsz/more_randoms_{LRG,BGS}.yaml
# (tsz_pilot_filter.sh, LRG and BGS side by side, -s: outputs that already match are skipped).
#
# Batch job (run from anywhere; the worktree is TSZ_SPEC, default below, because sbatch runs a copy of this script):
#   smoke test, debug QOS, one node, the first 20,000 rows of each catalogue (outputs under ..._limit20000/; the
#   draw itself is the full one, kept by --if-needed afterwards):
#     sbatch -q debug -N 1 -t 00:30:00 desi/spec_Y3/slurm/tsz_more_randoms_filter.sh -l 20000 [-m "0 1 2 3 4"]
#   production:
#     sbatch desi/spec_Y3/slurm/tsz_more_randoms_filter.sh
#   Regular QOS, not interactive: about 6 node-hours (~1 h 50 on 4 nodes), while background salloc runs are limited
#   to under 2 h and this session has one interactive node.
#
# Options:
#   -l LIMIT   pass --limit LIMIT to the filtering (smoke test)
#   -m "IDX"   map indices to filter (default "0 1 2 3 4 5 6 7 8"; 5-8 are the route-N common-beam y maps, which
#              must exist under $TSZ/maps/common_beam/ first)
#   -c C       logical CPUs per map step (default 50: 25 cores, five steps per node)
#   -M MEM     memory per map step in GB (default 88: five steps per node within the ~476 GB Slurm allows)
#   -S "TYPES" sample types to filter (default "LRG BGS"; one type alone gets every slot). BGS at 4 x N_data needs
#              more than 88 GB per step (job 61607222: all nine BGS steps OOM-killed at 92 GB, 65% through), so
#              BGS is run as: sbatch -N 5 -t 03:00:00 ... -S BGS -c 100 -M 230   (two steps per node)
# The steps per sample type follow from the nodes: 5 per node, shared between LRG and BGS, at most one per map, so
# with 4 nodes all 18 steps (9 maps x LRG, BGS) run at once.
#
# Cost (from job 61098529 and the Phase 1 per-step logs, 1 x N_data at 64 CPUs: LRG bins 1-4 ~20.5 min per map,
# BGS ~17.5 min per map, linear in the rows): at 4 x N_data and 50 CPUs, LRG ~105 min and BGS ~90 min per map step,
# all 18 at once on 4 nodes, plus ~2-5 min for the draws: ~1 h 50 wall, ~7.5 node-hours charged (~5.6 node-hours
# of filtering work: 9 maps x 4 x 4.77 M positions at ~1.9 node-min per million). Not measured at 4 x N_data or at
# 50 CPUs per step; the 3 h limit is the margin. Peak memory per step at 1 x N_data was 9 GB (LRG) and 13 GB (BGS);
# at 4 x N_data it is not measured (88 GB requested). Disk: ~4 x (65 MB x 4 LRG bins + 240 MB BGS) per map, ~18 GB.
# Smoke test (-l 20000, one node): ~10-15 min, map reads dominate.
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if any step failed.

set -o pipefail

SPEC="${TSZ_SPEC:-/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz/desi/spec_Y3}"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
[[ -f "$SPEC/make_tsz_random_catalog.py" && -f "$CFG/more_randoms_LRG.yaml" ]] || {
    echo "ERROR: TSZ_SPEC=$SPEC is not the tsz worktree's desi/spec_Y3" >&2; exit 2; }

LIMIT=""; MAPS="0 1 2 3 4 5 6 7 8"; C=50; MEM=88; TYPES="LRG BGS"
while getopts "l:m:c:M:S:h" opt; do
    case "$opt" in
        l) LIMIT="$OPTARG" ;;
        m) MAPS="$OPTARG" ;;
        c) C="$OPTARG" ;;
        M) MEM="$OPTARG" ;;
        S) TYPES="$OPTARG" ;;
        *) sed -n '11,30p' "$SPEC/slurm/tsz_more_randoms_filter.sh"; exit 2 ;;
    esac
done
read -r -a IDX <<< "$MAPS"
NMAPS=${#IDX[@]}
NN="${SLURM_JOB_NUM_NODES:-1}"
CORES=$(( (C + 1) / 2 ))                      # Slurm allocates whole cores (2 logical CPUs each)
PER_NODE=$(( 128 / CORES ))
(( PER_NODE > 476 / MEM )) && PER_NODE=$(( 476 / MEM ))
(( PER_NODE >= 1 )) || { echo "ERROR: -c $C / -M $MEM do not fit on a node" >&2; exit 2; }
SLOTS=$(( PER_NODE * NN ))
case "$TYPES" in
    "LRG BGS"|"BGS LRG") K_LRG=$(( (SLOTS + 1) / 2 )); K_BGS=$(( SLOTS - K_LRG )) ;;
    LRG) K_LRG=$SLOTS; K_BGS=0 ;;
    BGS) K_LRG=0; K_BGS=$SLOTS ;;
    *) echo "ERROR: -S takes LRG, BGS or \"LRG BGS\", got $TYPES" >&2; exit 2 ;;
esac
[[ "$TYPES" == *BGS* ]] && (( K_BGS < 1 )) && K_BGS=1
(( K_LRG > NMAPS )) && K_LRG=$NMAPS
(( K_BGS > NMAPS )) && K_BGS=$NMAPS
EXTRA=(-s)
[[ -n "$LIMIT" ]] && EXTRA+=(-l "$LIMIT")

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
JOB="${SLURM_JOB_ID:-nojob}"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?} ($NN nodes); maps ${IDX[*]}; LRG $K_LRG and BGS $K_BGS steps at once," \
     "-c $C, ${MEM}G each; ${EXTRA[*]}"; date
cd "$SPEC" || exit 2

# 1. the draws, LRG and BGS side by side (each keeps a catalogue whose sidecar matches, and refuses one that does not)
rc=0
for st in LRG BGS; do
    srun -N 1 -n 1 -c 2 --exact --mem=16G /usr/bin/time -v python -u "$SPEC/make_tsz_random_catalog.py" \
        -p "$CFG/more_randoms_$st.yaml" --if-needed > "$LOGDIR/tsz_more_randoms_draw_${st}_${JOB}.log" 2>&1 &
done
wait -n || rc=1
wait -n || rc=1
date
(( rc == 0 )) || { echo "ERROR: a draw failed; see $LOGDIR/tsz_more_randoms_draw_*_${JOB}.log" >&2; exit 1; }
grep -h "^wrote\|^kept" "$LOGDIR"/tsz_more_randoms_draw_*_"${JOB}".log

# 2. the filtering, LRG and BGS side by side
pids=()
for st in $TYPES; do
    k=$K_LRG; [[ "$st" == BGS ]] && k=$K_BGS
    TSZ_LOGDIR="$LOGDIR" bash "$SPEC/slurm/tsz_pilot_filter.sh" -k "$k" -c "$C" -m "$MEM" "${EXTRA[@]}" \
        "$CFG/more_randoms_$st.yaml" "${IDX[@]}" & pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid" || rc=1; done
date
(( rc == 0 )) || echo "ERROR: a filtering step failed; see $LOGDIR/tsz_filter_more_randoms_*_${JOB}.log" >&2
exit $rc
