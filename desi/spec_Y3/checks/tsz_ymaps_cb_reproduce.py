"""
tsz_ymaps_cb_reproduce.py
Check that the like-for-like route comparison (configs/tsz/stack_ymaps_cb_*.yaml) reproduces Phase 1 where the two
share inputs: the nilc-fid profile and its covariance blocks (bootstrap and jackknife) at data, random-s1 and data
minus random, and the route_s_amplitude rows of the night tapered and night f090-beam variants against nilc-fid.

Reads only the stack outputs and the two summaries; writes nothing. Run from desi/spec_Y3/ in rhliu_tSZ after the
ymaps_cb stacks and summary (slurm/tsz_ymaps_cb.sh stack summary):
    python checks/tsz_ymaps_cb_reproduce.py [--tsz-root $TSZ]
Exit code 1 if anything differs. Not run yet (written 2026-11-19, before the maps exist).
"""
import argparse
import csv
import os
import sys
from typing import Dict, List, Optional

import numpy as np

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
SAMPLES = ('LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS')
POSITIONS = ('data', 'random-s1', 'data-minus-random-s1')
VARIANTS = ('night-cb1.6', 'night-cbf090')
AMP_COLUMNS = ('s', 's_err_stat_beta_fixed', 's_sys_halfrange')


def map_block(path: str, tag: str) -> Dict[str, np.ndarray]:
    """Profile and covariance blocks of one map in a tsz_stack output."""
    with np.load(path, allow_pickle=False) as f:
        tags = [str(t) for t in f['map_tags']]
        k = tags.index(tag)
        n = f['profile'].shape[1]
        sl = slice(k * n, (k + 1) * n)
        return {'profile': f['profile'][k], 'cov_boot': f['cov_boot'][sl, sl], 'cov_jk': f['cov_jk'][sl, sl]}


def compare_stacks(tsz_root: str, tag: str = 'nilc-fid') -> List[str]:
    """Rows 'sample positions array max|diff| identical' for every sample and position set."""
    out = []
    for s in SAMPLES:
        for pos in POSITIONS:
            name = f"DESIY3_{s}_{pos}_none.npz"
            a = os.path.join(tsz_root, 'stacks', f'phase1_{s}_DSigma_lensing', name)
            b = os.path.join(tsz_root, 'stacks', f'ymaps_cb_{s}_DSigma_lensing', name)
            if not (os.path.isfile(a) and os.path.isfile(b)):
                out.append(f"{s} {pos}: MISSING {a if not os.path.isfile(a) else b}")
                continue
            A, B = map_block(a, tag), map_block(b, tag)
            for key in A:
                d = float(np.max(np.abs(A[key] - B[key])))
                out.append(f"{s} {pos} {tag} {key}: max |diff| {d:.3g} {'identical' if np.array_equal(A[key], B[key]) else 'DIFFERS'}")
    return out


def read_rows(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def compare_amplitudes(tsz_root: str, reference: str = 'nilc-fid') -> List[str]:
    """route_s_amplitude of VARIANTS against the reference map: Phase 1 against ymaps_cb (CSV text, 6 digits)."""
    a = os.path.join(tsz_root, 'phase1', 'summary', 'route_s_amplitude.csv')
    b = os.path.join(tsz_root, 'ymaps_cb', 'summary', 'route_s_amplitude.csv')
    if not (os.path.isfile(a) and os.path.isfile(b)):
        return [f"route_s_amplitude: MISSING {a if not os.path.isfile(a) else b}"]
    key = lambda r: (r['sample'], r['variant'], r['reference_map'])  # noqa: E731
    A = {key(r): r for r in read_rows(a)}
    out = []
    for r in read_rows(b):
        if r['variant'] not in VARIANTS or r['reference_map'] != reference:
            continue
        p = A.get(key(r))
        if p is None:
            out.append(f"{key(r)}: not in Phase 1")
            continue
        same = all(p[c] == r[c] for c in AMP_COLUMNS)
        out.append(f"{' '.join(key(r))}: " + ', '.join(f"{c} {p[c]} / {r[c]}" for c in AMP_COLUMNS)
                   + (' identical' if same else ' DIFFERS'))
    return out


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('--tsz-root', default=TSZ)
    args = ap.parse_args(argv)
    rows = compare_stacks(args.tsz_root) + compare_amplitudes(args.tsz_root)
    print('\n'.join(rows))
    bad = [r for r in rows if 'DIFFERS' in r or 'MISSING' in r or 'not in Phase 1' in r]
    print(f"{len(rows)} comparisons, {len(bad)} differ or are missing")
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
