#!/bin/bash
# ksz_lens_selection.sh: the production kSZ stacking on the lensing-galaxy selections (make_ksz_selection_stacks.py;
# configs/tsz/ksz_{des,hsc}_lens_{LRG_z1,BGS}.yaml) and its reproduction check (--selection none on LRG bin 1,
# configs/tsz/ksz_selcheck_LRG_z1.yaml, compared with the production profile), in one allocation. From a login node:
#   salloc -q interactive -C cpu -N 1 -t 01:50:00 -A desi -J ksz-lens-sel bash <worktree>/desi/spec_Y3/slurm/ksz_lens_selection.sh > LOG 2>&1
# Two lanes of 128 CPUs (make_stacks_yaml.py runs 128 processes): LRG bin 1 (the check first, then DES and HSC) and
# BGS (DES, HSC). The run time was not measured beforehand; the check is the first step. ThumbStack writes ./figures under the working folder $KSZ_WORKDIR
# (default $TSZ/thumbstack_cwd). Logs in $TSZ_LOGDIR (default /pscratch/sd/r/rhliu/logs).
set -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPEC="$(dirname "$HERE")"
CFG="$SPEC/configs/tsz"
TSZ=/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI
SEL="$TSZ/selections/data/full_no_src_with_cluster_mask"
LOGDIR="${TSZ_LOGDIR:-/pscratch/sd/r/rhliu/logs}"
WORK="${KSZ_WORKDIR:-$TSZ/thumbstack_cwd}"
module load python
eval "$(conda shell.bash hook)"
conda activate rhliu_tSZ
set -u
PY="$(which python)"; echo "python: $PY"
[[ "${CONDA_DEFAULT_ENV:-}" == "rhliu_tSZ" && "$PY" == "$CONDA_PREFIX/bin/python" ]] || { echo "ERROR: rhliu_tSZ is not active" >&2; exit 2; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JOB="${SLURM_JOB_ID:-nojob}"
mkdir -p "$WORK" "$LOGDIR"; cd "$WORK" || exit 2
KSZ=/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI
REF="$KSZ/spec_Y3_DSigma_lensing/full_no_src_with_cluster_mask_zeroV/DESIY3_LRG_z1/DSigma_lensing_ksz_uniformweight_measured.txt"
date
run() {  # name, config, selection
    srun -n 1 -c 128 --exact --mem=220G /usr/bin/time -v python -u "$SPEC/make_ksz_selection_stacks.py" \
        --selection "$3" -p "$CFG/$2.yaml" > "$LOGDIR/ksz_lens_sel_${1}_${JOB}.log" 2>&1
    local s=$?; echo "$(date +%T) $1 exit $s"; return $s
}
lane() {  # sample, run the check first (yes/no)
    local s="$1" r=0
    if [[ "$2" == yes ]]; then
        run check_LRG_z1 ksz_selcheck_LRG_z1 none || r=1
        if cmp -s "$REF" "${REF/spec_Y3_DSigma_lensing\//spec_Y3_DSigma_lensing_selcheck/}"; then
            echo "$(date +%T) check: the no-selection profile is byte-identical to production"
        else
            echo "ERROR: the no-selection profile differs from production" >&2; r=1
        fi
    fi
    for lens in des hsc; do
        run "${lens}_$s" "ksz_${lens}_lens_$s" "$SEL/DESIY3_$s/${lens}-paired.npz" || r=1
    done
    return $r
}
lane LRG_z1 yes & a=$!
lane BGS no & b=$!
rc=0
wait $a || rc=1; wait $b || rc=1
date
exit $rc
