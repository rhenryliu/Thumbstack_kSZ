"""Smoke-test check of the central-hole v2 filter (`DSigma_lensing_hole`): the one-pass filtering of
configs/tsz/hole_smoke_LRG.yaml (DESIY3_LRG_z1, the first 20,000 rows, nilc-fid and the production kSZ hILC map; the v2
filter, `DSigma_lensing`, with alsoStandard and the hole radii at bin edges 2 and 3), written under its own root
$TSZ/hole_smoke. Check kept as a record; login node (reads a few small .npz files and one production .npz).

Recorded run: smoke job 61895488 (slurm/tsz_hole_filter.sh smoke), 2026-11-23: the nilc-fid v2-filter block equals the
production rows (max relative difference 0, i.e. identical), filtmask identical; for nilc-fid and the hILC map the hole
files' filtmask and filtarea equal the v2 filter's and the bins inside the hole are exactly 0; 14,654 of 20,000 objects
pass the point-source test.

1. The v2 filter's block of the multi-filter pass equals the production tSZ filtering of the same objects: the driver's
   --limit N keeps the first N catalogue rows (Catalog(nObj=N), catalog.py), so the smoke rows are rows [:N] of
   $TSZ/spec_Y3_DSigma_lensing/nilc-fid/kszmask/data/full_no_src_with_cluster_mask/DESIY3_LRG_z1/DSigma_lensing_filtering.npz.
   filtmap within 1e-12 relative (an exact zero must be an exact zero), filtmask exactly; the same catalogue file
   (path, size, mtime) in both metas. nilc-fid only (no production tSZ filtering of the hILC map exists).
2. For every map of the smoke run: the hole files' filtmask equal the v2 filter's exactly (the same objects masked),
   the bins inside the hole are exactly 0, and valid_bins / r_hole_arcmin / hole_edge_index are consistent with the
   bin edges.
3. Per valid bin, over the objects with abs(filtmask[:, -1]) < 1 and finite values (the stack's point-source test,
   outlier cut 'none'): the mean and scatter of the hole and v2 values, their correlation, and a ROUGH FORECAST of the
   hole filter's stacked signal-to-noise relative to the v2 filter's, from these objects alone: S/N = mean /
   (scatter / sqrt(N)), data positions only (no random subtracted, so any mean background enters the "signal"). For
   the hILC map (kSZ) the plain mean has no signal without the velocities: only the scatter ratio (the noise of the
   hole filter relative to the v2 filter) is meaningful there.

    python checks/tsz_hole_smoke_check.py [--smoke-root PATH] [--limit 20000]
Exits non-zero if check 1 or 2 fails.
"""
import argparse
import json
import os
import sys

import numpy as np

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
LEAF = 'kszmask/data/full_no_src_with_cluster_mask'
HOLES = ('DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59')
MAPS = ('nilc-fid', 'hilc-fullres-tt-17000')
RTOL = 1e-12


def path(root, filt, map_tag, cat, limit=None):
    leaf = LEAF + (f'_limit{limit}' if limit else '')
    return os.path.join(root, f'spec_Y3_{filt}', map_tag, leaf, cat, f'{filt}_filtering.npz')


def load(p):
    with np.load(p) as f:
        out = {k: f[k] for k in f.files}
    out['meta'] = json.loads(str(out['meta']))
    return out


def rel_equal(a, b, rtol=RTOL):
    """Elementwise |a - b| <= rtol |b| on the finite entries, so an exact zero must be an exact zero; a non-finite
    entry must be non-finite at the same place in both (NaN with NaN, inf with the same inf).
    Returns (ok, max relative difference over the finite entries, exactly equal)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    fa, fb = np.isfinite(a), np.isfinite(b)
    same_nonfinite = np.array_equal(fa, fb) and bool(np.all((a[~fa] == b[~fb]) | (np.isnan(a[~fa]) & np.isnan(b[~fb]))))
    af, bf = a[fa & fb], b[fa & fb]
    ok = same_nonfinite and bool(np.all(np.abs(af - bf) <= rtol * np.abs(bf)))
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(bf != 0, np.abs(af - bf) / np.abs(bf), np.where(af == bf, 0., np.inf))
    exact = same_nonfinite and bool(np.array_equal(af, bf))
    return ok, float(r.max()) if r.size else 0., exact


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--smoke-root', default=TSZ + '/hole_smoke')
    ap.add_argument('--prod-root', default=TSZ)
    ap.add_argument('--cat', default='DESIY3_LRG_z1')
    ap.add_argument('--limit', type=int, default=20000)
    args = ap.parse_args(argv)
    fails = []

    # 1. the v2 filter's block against the production rows
    std = load(path(args.smoke_root, 'DSigma_lensing', 'nilc-fid', args.cat, args.limit))
    prod = load(path(args.prod_root, 'DSigma_lensing', 'nilc-fid', args.cat))
    n = args.limit
    print(f"[1] nilc-fid DSigma_lensing: smoke {std['filtmap'].shape}, production {prod['filtmap'].shape}")
    if std['meta'].get('n_obj') != n or std['meta'].get('limit') != n:
        fails.append(f"smoke meta n_obj/limit {std['meta'].get('n_obj')}/{std['meta'].get('limit')} != {n}")
    for k in ('catalogue_file', 'catalogue_size', 'catalogue_mtime', 'mask_path', 'map_path'):
        if std['meta'].get(k) != prod['meta'].get(k):
            fails.append(f"meta {k}: smoke {std['meta'].get(k)!r}, production {prod['meta'].get(k)!r}")
    ok, rmax, exact = rel_equal(std['filtmap'], prod['filtmap'][:n])
    print(f"    filtmap rows [:{n}]: " + ('identical (exact equality, NaN at the same places)' if exact else
          f"{'equal' if ok else 'DIFFER'} to {RTOL:g} relative (max relative difference {rmax:.3g})"))
    if not ok:
        fails.append(f"filtmap differs from production (max relative {rmax:.3g})")
    okm = np.array_equal(std['filtmask'], prod['filtmask'][:n])
    print(f"    filtmask rows [:{n}]: {'identical' if okm else 'DIFFER'}")
    if not okm:
        fails.append("filtmask differs from production")
    for k in ('RApArcmin', 'RApEdgesArcmin', 'filtarea'):
        if not np.array_equal(std[k], prod[k]):
            fails.append(f"{k} differs from production")

    # 2 and 3, per map
    for m in MAPS:
        v2 = load(path(args.smoke_root, 'DSigma_lensing', m, args.cat, args.limit))
        edges = v2['RApEdgesArcmin']
        keep = (np.abs(v2['filtmask'][:, -1]) < 1.) & np.all(np.isfinite(v2['filtmap']), axis=1)
        print(f"\n[2,3] {m} ({v2['meta'].get('map_unit')}): {keep.sum()} of {len(keep)} objects pass the point-source test")
        for h in HOLES:
            d = load(path(args.smoke_root, h, m, args.cat, args.limit))
            valid, i0, rh = d['valid_bins'].astype(bool), int(d['hole_edge_index']), float(d['r_hole_arcmin'])
            checks = {
                'filtmask == v2 filtmask': np.array_equal(d['filtmask'], v2['filtmask']),
                'filtarea == v2 filtarea': np.array_equal(d['filtarea'], v2['filtarea']),
                'bins inside the hole exactly 0': bool(np.all(d['filtmap'][:, ~valid] == 0.)),
                'r_hole = bin edge': rh == edges[i0] and np.array_equal(valid, np.arange(len(valid)) >= i0),
                'meta matches arrays': (d['meta'].get('valid_bins') == valid.tolist()
                                        and d['meta'].get('r_hole_arcmin') == rh and d['meta'].get('hole_edge_index') == i0),
            }
            for name, good in checks.items():
                if not good:
                    fails.append(f"{m} {h}: {name} FAILS")
            print(f"  {h} (r_h = {rh:.4f}', valid bins {i0}-{len(valid) - 1}): "
                  + ', '.join(f"{k}: {'ok' if v else 'FAIL'}" for k, v in checks.items()))
            x, y = d['filtmap'][keep], v2['filtmap'][keep]
            nk = keep.sum()
            print("    ROUGH FORECAST from these objects only (data positions, no random subtracted; for the hILC map only"
                  " the scatter ratio is meaningful):")
            print(f"    {'R0':>6} {'mean hole':>11} {'sd hole':>11} {'mean v2':>11} {'sd v2':>11} {'corr':>6} "
                  f"{'sd h/v2':>8} {'S/N hole':>9} {'S/N v2':>8} {'ratio':>7}")
            for i in np.flatnonzero(valid):
                mh, sh, mv, sv = x[:, i].mean(), x[:, i].std(ddof=1), y[:, i].mean(), y[:, i].std(ddof=1)
                c = np.corrcoef(x[:, i], y[:, i])[0, 1]
                snh, snv = mh / (sh / np.sqrt(nk)), mv / (sv / np.sqrt(nk))
                print(f"    {d['RApArcmin'][i]:6.3f} {mh:11.4g} {sh:11.4g} {mv:11.4g} {sv:11.4g} {c:6.3f} "
                      f"{sh / sv:8.3f} {snh:9.2f} {snv:8.2f} {snh / snv if snv else np.nan:7.3f}")
    print()
    if fails:
        print("FAILED:\n  " + '\n  '.join(fails))
        return 1
    print("checks 1 and 2 passed")
    return 0


if __name__ == '__main__':
    sys.exit(main())
