#!/bin/bash
# tsz_wide_hole_filter.sh: per-object filtering for the wide apertures at ACT resolution with a central hole: the CAP
# (diskring) and the central-hole CAP (diskring_hole, hole radii 1.96' and 2.59', the lensing bin edges 2 and 3 of the
# v2 filter's grid) in one pass over the stamps, R = 5, 7, ..., 15' (configs/tsz/wide_hole_*.yaml), as parallel srun
# steps inside ONE interactive allocation (one node), one stage per allocation (each sized to finish under 1 h 50).
#
# Run from a login node (the script runs there; each map step is one srun step on the compute node):
#   salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J NAME \
#       bash <worktree>/desi/spec_Y3/slurm/tsz_wide_hole_filter.sh STAGE > LOG 2>&1
#
# Stages (config map indices; steps at once x CPUs x memory per step), with estimates. Costs: the CAP alone on this
# grid took 32-36 min per LRG map step (DESIY3_LRG_z1-z4 in one step, 2.54 M rows) and 28-31 min per BGS map step
# (2.22 M rows) at 64 CPUs, maximum RSS 8.7 GB (LRG) and 12.9 GB (BGS) (job 61784385, logs
# /pscratch/sd/r/rhliu/logs/tsz_filter_planck_dust_*_61784385.log); the three-filter pass costs 1.21 times the CAP alone
# per object (login-node timing, 300 LRG z1 objects on nilc-fid with the kSZ mask: 24.2 against 20.0 ms), so about
# 39-44 min per LRG map step and 34-38 min per BGS map step, map and catalogue reads included. Two rounds of four steps:
# about 80-90 min. Output: about 72 bytes per object, filter and map (183 MB per LRG and 160 MB per BGS file set),
# about 11 GB for all stages.
#   smoke   wide_hole_smoke_LRG 0 1, DESIY3_LRG_z1, --limit 20000, under $TSZ/wide_hole_smoke (2 x 64 x 60G)   ~5-10 min
#   a       wide_hole_LRG 0-5, wide_hole_random_LRG 0 1 (4 x 64 x 110G, two rounds)                          ~80-90 min
#   b       wide_hole_random_LRG 2 3 4, wide_hole_BGS 0 1 2 3 4 (4 x 64 x 110G, two rounds)                   ~80-90 min
#   c       wide_hole_BGS 5, wide_hole_random_BGS 0-4 (4 x 64 x 110G, two rounds)                             ~75-80 min
#   a1 a2 b1 b2 c1 c2   the same steps, one round each (a1 = the first four steps of a, a2 = the last four; c2 has
#           two steps): ~40-45 min each, for when the smoke's timing says two rounds do not fit
# Request -t 01:45:00 for a, b and c, -t 01:00:00 for a1 ... c2 (00:20:00 for smoke). The smoke stage ends by printing
# the family pass's measured cost on the compute node (ms per object at its CPU count, from the outputs' elapsed_s,
# and the map/catalogue read time from the step logs) and the implied time of every stage; the estimates above are
# from a 300-object login-node timing. Every stage writes new outputs only (the dry runs list all
# 165 as new); --skip-existing (always on) skips a pass whose three outputs exist and match, so a stage can be rerun
# after a timeout or a failure; the driver refuses to overwrite an output written by another run. The random
# catalogues (random-s1) exist already; make_tsz_random_catalog.py --if-needed keeps them (and refuses a mismatch).
#
# Options: -k K, -c C, -m MEM override the stage's steps at once, CPUs and memory [GB] per step.
# Per-step logs: $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs)/tsz_wide_hole_{stage}_{config}_map{i}_{job}.log, timed
# with /usr/bin/time -v. The exit code is non-zero if any step failed.

set -o pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
DRIVER="$SPEC/make_tsz_stacks_yaml.py"
RANDOM_HELPER="$SPEC/make_tsz_random_catalog.py"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"

usage() { sed -n '2,35p' "$0"; exit 2; }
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
LRG="DESIY3_LRG_z1 DESIY3_LRG_z2 DESIY3_LRG_z3 DESIY3_LRG_z4"
# TASKS: "config map_index catalogues", longest first
A_TASKS=("wide_hole_LRG 0 $LRG" "wide_hole_LRG 1 $LRG" "wide_hole_LRG 2 $LRG" "wide_hole_LRG 3 $LRG"
         "wide_hole_LRG 4 $LRG" "wide_hole_LRG 5 $LRG" "wide_hole_random_LRG 0 $LRG" "wide_hole_random_LRG 1 $LRG")
B_TASKS=("wide_hole_random_LRG 2 $LRG" "wide_hole_random_LRG 3 $LRG" "wide_hole_random_LRG 4 $LRG"
         "wide_hole_BGS 0 DESIY3_BGS" "wide_hole_BGS 1 DESIY3_BGS" "wide_hole_BGS 2 DESIY3_BGS"
         "wide_hole_BGS 3 DESIY3_BGS" "wide_hole_BGS 4 DESIY3_BGS")
C_TASKS=("wide_hole_BGS 5 DESIY3_BGS" "wide_hole_random_BGS 0 DESIY3_BGS" "wide_hole_random_BGS 1 DESIY3_BGS"
         "wide_hole_random_BGS 2 DESIY3_BGS" "wide_hole_random_BGS 3 DESIY3_BGS" "wide_hole_random_BGS 4 DESIY3_BGS")
k=4; c=64; mem=110
case "$STAGE" in
    smoke) LIMIT=20000; k=2; c=64; mem=60
           TASKS=("wide_hole_smoke_LRG 0 DESIY3_LRG_z1" "wide_hole_smoke_LRG 1 DESIY3_LRG_z1") ;;
    a)     TASKS=("${A_TASKS[@]}") ;;
    a1)    TASKS=("${A_TASKS[@]:0:4}") ;;
    a2)    TASKS=("${A_TASKS[@]:4:4}") ;;
    b)     TASKS=("${B_TASKS[@]}") ;;
    b1)    TASKS=("${B_TASKS[@]:0:4}") ;;
    b2)    TASKS=("${B_TASKS[@]:4:4}") ;;
    c)     TASKS=("${C_TASKS[@]}") ;;
    c1)    TASKS=("${C_TASKS[@]:0:4}") ;;
    c2)    TASKS=("${C_TASKS[@]:4:2}") ;;
    *) echo "ERROR: unknown stage $STAGE" >&2; usage ;;
esac
K="${K:-$k}"; C="${C:-$c}"; MEM="${MEM:-$mem}"
NN="${SLURM_JOB_NUM_NODES:-1}"
if (( K * C > 256 * NN || K * MEM > 476 * NN )); then
    echo "ERROR: $K steps x $C CPUs / ${MEM}G do not fit on $NN node(s)" >&2; exit 2
fi
EXTRA=(--skip-existing)
[[ -n "$LIMIT" ]] && EXTRA+=(--limit "$LIMIT")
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
echo "job $JOB on ${SLURM_JOB_NODELIST:-?}; stage $STAGE; ${#TASKS[@]} steps, $K at once, -c $C, ${MEM}G each; ${EXTRA[*]}"
date
cd "$SPEC" || exit 2

# the random catalogues of the configs used: kept if their sidecars match (--if-needed), refused otherwise
for cfg in $(printf '%s\n' "${TASKS[@]}" | cut -d' ' -f1 | sort -u | grep random); do
    srun -N 1 -n 1 -c 2 --exact --mem=8G python -u "$RANDOM_HELPER" -p "$CFG/$cfg.yaml" --if-needed || {
        echo "ERROR: random catalogue step failed for $cfg" >&2; exit 1; }
done

rc=0
running=0
for task in "${TASKS[@]}"; do
    read -r cfg idx cats <<< "$task"
    read -r -a CATARR <<< "$cats"
    if (( running >= K )); then
        wait -n || rc=1
        running=$((running - 1))
    fi
    log="$LOGDIR/tsz_wide_hole_${STAGE}_${cfg}_map${idx}_${JOB}.log"
    echo "start $cfg map $idx (${CATARR[*]}) -> $log"; date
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
if (( rc != 0 )); then echo "ERROR: at least one step failed; see $LOGDIR/tsz_wide_hole_${STAGE}_*_${JOB}.log" >&2; fi

# smoke: the measured cost of the family pass on the compute node and the implied stage times (login side, light)
if [[ "$STAGE" == smoke && $rc -eq 0 ]]; then
    python - "$CFG" "$LOGDIR" "$JOB" "$C" <<'PY' || echo "WARNING: smoke timing report failed (the filtering itself succeeded)"
import json, os, re, sys
import numpy as np
import yaml
cfgdir, logdir, job, ncpu = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
smoke = yaml.safe_load(open(os.path.join(cfgdir, 'wide_hole_smoke_LRG.yaml')))
root, tags = smoke['output']['root'], ['nilc-fid', 'hilc-fullres-tt-17000']
def rows(cfgname):
    c = yaml.safe_load(open(os.path.join(cfgdir, cfgname)))
    d = c['data']
    fn = d['cat_fn'].format(field=d['field'], filter_cut=d['filter_cut'])
    return sum(sum(1 for ln in open(os.path.join(d['cat_dir'], n, fn)) if ln.strip() and not ln.startswith('#'))
               for n in d['cat_names'])
def wall(path):
    m = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([0-9:.]+)', open(path).read())
    parts = [float(x) for x in m.group(1).split(':')]
    return sum(p * 60 ** (len(parts) - 1 - i) for i, p in enumerate(parts))
per_obj, over = [], []
for i, tag in enumerate(tags):
    p = os.path.join(root, 'spec_Y3_diskring_r5-15-n6', tag, 'kszmask', 'data',
                     'full_no_src_with_cluster_mask_limit20000', 'DESIY3_LRG_z1', 'diskring_filtering.npz')
    with np.load(p) as f:
        meta = json.loads(str(f['meta']))
    s_obj = meta['elapsed_s'] / meta['n_obj']
    w = wall(os.path.join(logdir, f'tsz_wide_hole_smoke_wide_hole_smoke_LRG_map{i}_{job}.log'))
    per_obj.append(s_obj)
    over.append(w - meta['elapsed_s'])
    print(f"[smoke timing] {tag}: pass over {meta['n_obj']} objects in {meta['elapsed_s']:.1f} s at {meta['nproc']} "
          f"processes = {1e3 * s_obj:.3f} ms/object wall ({1e3 * s_obj * meta['nproc']:.1f} CPU-ms/object); "
          f"reads and set-up {w - meta['elapsed_s']:.0f} s (step wall {w:.0f} s)")
s_obj, ov = max(per_obj), max(over)
n_lrg, n_bgs = rows('wide_hole_LRG.yaml'), rows('wide_hole_BGS.yaml')
t_lrg, t_bgs = (n_lrg * s_obj + ov) / 60., (n_bgs * s_obj + ov) / 60.
print(f"[smoke timing] implied map step (the larger per-object cost, {ncpu} CPUs): LRG {n_lrg} rows {t_lrg:.0f} min, "
      f"BGS {n_bgs} rows {t_bgs:.0f} min (random-s1 steps: the same rows; reads and set-up counted once, as in the "
      f"smoke, though an LRG step reads four catalogues)")
stages = {'a': 2 * t_lrg, 'b': t_lrg + t_bgs, 'c': 2 * t_bgs, 'a1': t_lrg, 'a2': t_lrg, 'b1': t_lrg, 'b2': t_bgs,
          'c1': t_bgs, 'c2': t_bgs}
print('[smoke timing] implied stage wall times [min] (rounds of 4 steps; 2 smoke steps ran at once, production runs 4, '
      'so memory-bandwidth contention may add): ' + ', '.join(f"{k} {v:.0f}" for k, v in stages.items()))
print('[smoke timing] a two-round stage over ~95 min does not fit -t 01:45:00 with margin: use its one-round variants')
PY
fi
exit $rc
