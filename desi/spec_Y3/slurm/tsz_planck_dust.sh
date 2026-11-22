#!/bin/bash
# tsz_planck_dust.sh: Planck-anchored dust for the tSZ stacks (Planck 353/545/857 GHz on the ACT geometry, eight maps on
# a 5' common beam, CAP filtering at R = 5-15', stacks, the six-band tSZ + dust fit and its use), in allocations.
#
# Runs inside an allocation; all work is in srun steps. Either interactively (this script runs on the login node):
#   salloc -q interactive -C cpu -N NODES -t HH:MM:SS -A desi -J tsz-planck-dust \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_planck_dust.sh STAGE [STAGE ...] > LOG 2>&1
# or as a batch job (this script then runs in the batch step on the first node; give its absolute path, so that it finds
# the worktree; the node count comes from SLURM_JOB_NUM_NODES in both cases):
#   sbatch -q regular -C cpu -N NODES -t HH:MM:SS -A desi -J tsz-planck-dust -o /pscratch/sd/r/rhliu/logs/%x-%j.out \
#       --wrap "bash <worktree>/desi/spec_Y3/slurm/tsz_planck_dust.sh STAGE ..."
# In a batch job the filter steps take FILTER_CPUS = 60 CPUs each (4 x 60 per node, room for the batch step), 64 otherwise.
#
# Environment: MAPS (filter, default "0 1 2 3 4 5 6 7"), CONFIGS (filter, default the four planck_dust configs), BEAM_MAPS
# (beam, default "0 1 2 3 4 5 6 7"), FILTER_CPUS. Indices 8-10 (the ACT night trio WITH sources, an optional check of the
# source treatment) are in the configs but not in the defaults: BEAM_MAPS="8 9 10" ... beam, then MAPS="8 9 10" ... filter.
#
# Stages, in order (no default: name them):
#   reproject  make_tsz_planck_car.py -p configs/tsz/planck_car.yaml: f353 ALONE first (its log gives the time and peak
#              memory of one map: the script's own lines and /usr/bin/time -v), then f545 and f857 as two parallel
#              steps; each step 64 CPUs (OMP_NUM_THREADS of healpy and libsharp) and 120 GB; validation included: a
#              failed validation exits 3, which stops the stage before f545 and f857 start
#   beam       the eight 5' common-beam maps (configs/tsz/common_beam_planck_dust.yaml, tsz_common_beam.sh -k 4 -c 60
#              -m 100; BEAM_MAPS), then --compare-sidecars (B_out of the Planck and y maps against the ACT ones; must be exact)
#   filter     CAP filtering of the maps in $MAPS (default "0 1 2 3 4 5 6 7") for the configs in $CONFIGS (default
#              "planck_dust_LRG planck_dust_BGS planck_dust_random_LRG planck_dust_random_BGS"), each config through
#              tsz_pilot_filter.sh -k 4 -c $FILTER_CPUS -m 110 -s (four maps at once on one node), one config per node at a time
#   stack      the five stack_planck_dust_*.yaml stacks (tsz_stack.py), two lanes
#   fit        tsz_planck_dust.py -p configs/tsz/planck_dust_fit.yaml (tables, cap5_data_*.npz, figures and their copy
#              to the main checkout's desi/figures/YYYY-MM/MM-DD/)
#
# Estimates (not measured for these steps; from comparable ones):
#   reproject  per map: read + map2alm (nside 2048, l_max 6143, 3 iterations) a few minutes; healpy rotate_alm is single
#              threaded, 5-25 min at l_max 6143 (login-node timings at l_max 1500-2000 scaled as l^3); synthesis on
#              the ACT geometry 1-2 min (the common-beam maps took 30 s per map at l_max 11400); validation a few
#              minutes. So f353 alone 10-35 min, then f545 and f857 together as long: under 1 h 15. Memory estimated
#              10-20 GB per step (0.5' map in float64, the HEALPix map, alm, two ACT maps read for the validation).
#   beam       about 3 min (job 61088773: 30 s and 8.5 GB per map at l_max 11400-15000)
#   filter     per map step at a quarter node: the 1-6' v2-filter steps took 21-22 min (LRG config, 2.54 M rows) and
#              18-19 min (BGS, 2.22 M rows) (job 61606919); the 43' stamps and 6 radii of this grid cost 1.3 times the
#              1-6' v2 filter per object (login-node timing, 300 objects: 21.1 against 16.1 ms; 11 radii would be 1.9
#              times), so about 28 and 25 min. One config with four maps: about 30 min on one node; eight maps: two
#              rounds, about 60 min. All four configs x eight maps: about 3.6 node-hours. Ways to fit the 1 h 50 limit:
#                - -N 4, all maps: the four configs at once, two rounds: about 60 min (one invocation);
#                - -N 2, MAPS="0 1 2 3" then MAPS="4 5 6 7": two invocations of about 60 min each;
#                - -N 1: four invocations of about 60 min, e.g. MAPS="0 1 2 3" and "4 5 6 7" each with
#                  CONFIGS="planck_dust_LRG planck_dust_BGS" and with CONFIGS="planck_dust_random_LRG
#                  planck_dust_random_BGS" (two configs one after the other on the node).
#              -s skips outputs already written for the same map and catalogue, so a rerun after a timeout resumes.
#              Exact invocations (W=/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz/desi/spec_Y3/slurm):
#              (i) one interactive node, chunk by chunk (about 60 min each; run them in any order, one at a time):
#                salloc -q interactive -C cpu -N 1 -t 01:45:00 -A desi -J tsz-pd-filter env MAPS="0 1 2 3" \
#                  CONFIGS="planck_dust_LRG planck_dust_BGS" bash $W/tsz_planck_dust.sh filter > LOG1 2>&1
#                ... the same with CONFIGS="planck_dust_random_LRG planck_dust_random_BGS" (LOG2), then both with
#                MAPS="4 5 6 7" (LOG3, LOG4)
#              (ii) the chunks not yet done as one regular batch job on several nodes (one config per node at a time;
#                -s skips what the interactive chunks already wrote), e.g. the last three chunks on 3 nodes:
#                sbatch -q regular -C cpu -N 3 -t 01:45:00 -A desi -J tsz-pd-filter -o /pscratch/sd/r/rhliu/logs/%x-%j.out \
#                  --wrap "MAPS='4 5 6 7' bash $W/tsz_planck_dust.sh filter"
#                (four configs on 3 nodes: three at once, the fourth after one of them ends: about 2 x 32 min with 60
#                CPUs per step; all eight maps of all four configs: -N 4 -t 01:45:00, two rounds of about 32 min)
#              The smoke-test tiers of the nersc-slurm skill apply before a regular submission: a filter chunk run
#              interactively first is that test.
#   stack      at most 15 min (job 61614227: 11 maps, 9 radii; here 8 maps, 6 radii, 200 jackknife patches)
#   fit        a few minutes (login-node test of the ACT refit: 0.2 s per sample; the six-band grids are 201 x 225)
# Per-step logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs). Exit code non-zero if a step failed; a failed stage
# stops the later ones.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
STAGES=("$@")
(( ${#STAGES[@]} )) || { sed -n '2,/^set -o pipefail/p' "$0" | head -n -1; exit 2; }
for s in "${STAGES[@]}"; do
    [[ "$s" =~ ^(reproject|beam|filter|stack|fit)$ ]] || { echo "ERROR: unknown stage $s" >&2; exit 2; }
done
read -r -a BEAM_IDX <<< "${BEAM_MAPS:-0 1 2 3 4 5 6 7}"
if [[ -n "${SLURMD_NODENAME:-}" ]]; then FCPU="${FILTER_CPUS:-60}"; else FCPU="${FILTER_CPUS:-64}"; fi   # batch step or not
read -r -a MAP_IDX <<< "${MAPS:-0 1 2 3 4 5 6 7}"
read -r -a FILTER_CONFIGS <<< "${CONFIGS:-planck_dust_LRG planck_dust_BGS planck_dust_random_LRG planck_dust_random_BGS}"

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
NN="${SLURM_JOB_NUM_NODES:-1}"
mkdir -p "$LOGDIR"
echo "job $JOB on ${SLURM_JOB_NODELIST:-?} ($NN nodes); stages ${STAGES[*]}; maps ${MAP_IDX[*]}; configs ${FILTER_CONFIGS[*]}; beam maps ${BEAM_IDX[*]}; filter CPUs per step $FCPU; batch step: ${SLURMD_NODENAME:-no}"
date
cd "$SPEC" || exit 2

step() {  # name, cpus, memory [G], command...   (OMP_NUM_THREADS = $STEP_OMP, default 1)
    local name="$1" c="$2" m="$3"; shift 3
    local log="$LOGDIR/tsz_planck_dust_${name}_${JOB}.log"
    echo "$(date +%T) start $name -> $log"
    OMP_NUM_THREADS="${STEP_OMP:-1}" srun -N 1 -n 1 -c "$c" --exact --mem="${m}G" /usr/bin/time -v "$@" > "$log" 2>&1
    local s=$?
    echo "$(date +%T) end $name (exit $s)"
    grep -E "Elapsed \(wall clock\)|Maximum resident set size" "$log" | sed "s/^/    $name: /"
    return $s
}

has() { local x; for x in "${STAGES[@]}"; do [[ "$x" == "$1" ]] && return 0; done; return 1; }

if has reproject; then
    OMP_NUM_THREADS=1 python -u "$SPEC/make_tsz_planck_car.py" -p "$CFG/planck_car.yaml" --dry-run \
        || { echo "ERROR: reproject dry run: missing inputs" >&2; exit 1; }
    STEP_OMP=64 step reproject_f353 64 120 python -u "$SPEC/make_tsz_planck_car.py" -p "$CFG/planck_car.yaml" --freq f353 \
        || { echo "ERROR: stage reproject failed (f353)" >&2; exit 1; }
    STEP_OMP=64 step reproject_f545 64 120 python -u "$SPEC/make_tsz_planck_car.py" -p "$CFG/planck_car.yaml" --freq f545 & a=$!
    STEP_OMP=64 step reproject_f857 64 120 python -u "$SPEC/make_tsz_planck_car.py" -p "$CFG/planck_car.yaml" --freq f857 & b=$!
    rc=0; wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage reproject failed (f545 or f857)" >&2; exit 1; }
fi
if has beam; then
    TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_common_beam.sh" -k 4 -c 60 -m 100 "$CFG/common_beam_planck_dust.yaml" "${BEAM_IDX[@]}" \
        || { echo "ERROR: stage beam failed" >&2; exit 1; }
    step compare_sidecars 2 8 python -u "$SPEC/make_tsz_common_beam_maps.py" -p "$CFG/common_beam_planck_dust.yaml" \
        --compare-sidecars || { echo "ERROR: the output beams of the route N/P maps differ from the route S ones" >&2; exit 1; }
fi
if has filter; then
    P=$(( NN < ${#FILTER_CONFIGS[@]} ? NN : ${#FILTER_CONFIGS[@]} ))   # configs at once, one node each
    rc=0; running=0
    for c in "${FILTER_CONFIGS[@]}"; do
        [[ -f "$CFG/$c.yaml" ]] || { echo "ERROR: no config $CFG/$c.yaml" >&2; exit 2; }
        if (( running >= P )); then wait -n || rc=1; running=$((running - 1)); fi
        echo "$(date +%T) start filter $c maps ${MAP_IDX[*]}"
        TSZ_LOGDIR="$LOGDIR" bash "$HERE/tsz_pilot_filter.sh" -k 4 -c "$FCPU" -m 110 -s "$CFG/$c.yaml" "${MAP_IDX[@]}" \
            > "$LOGDIR/tsz_planck_dust_filter_${c}_${JOB}.log" 2>&1 &
        running=$((running + 1))
    done
    while (( running > 0 )); do wait -n || rc=1; running=$((running - 1)); done
    (( rc == 0 )) || { echo "ERROR: stage filter failed; see $LOGDIR/tsz_planck_dust_filter_*_${JOB}.log" >&2; exit 1; }
fi
if has stack; then
    lane() {  # memory [G], samples...
        local m="$1"; shift
        local r=0
        for s in "$@"; do
            step "stack_$s" 64 "$m" python -u "$SPEC/tsz_stack.py" -p "$CFG/stack_planck_dust_$s.yaml" --nproc 32 || r=1
        done
        return $r
    }
    lane 80 BGS LRG_z4 & a=$!
    lane 50 LRG_z2 LRG_z1 LRG_z3 & b=$!
    rc=0; wait $a || rc=1; wait $b || rc=1
    (( rc == 0 )) || { echo "ERROR: stage stack failed" >&2; exit 1; }
fi
if has fit; then
    STEP_OMP=8 step fit 8 32 python -u "$SPEC/tsz_planck_dust.py" -p "$CFG/planck_dust_fit.yaml" \
        || { echo "ERROR: stage fit failed" >&2; exit 1; }
fi
date
exit 0
