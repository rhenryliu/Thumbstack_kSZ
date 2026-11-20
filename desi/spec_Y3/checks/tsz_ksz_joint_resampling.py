"""Joint resampling of the tSZ and kSZ stacks of one sample (default LRG bin 1, full sample, nilc-fid), for the
cross-covariance of the two probes in the tSZ/kSZ ratio (tsz_ksz_ratio.py treats them as independent unless given
the correlation matrix written here). Check kept as a record; run in a job (the login node only with --limit).

1. Row alignment: the tSZ per-object filtering (make_tsz_stacks_yaml.py; its meta records catalogue_file, size,
   mtime and n_obj) and the kSZ per-object filtering of the production stack (ThumbStack's
   DSigma_lensing_filtmap.txt / _filtmask.txt) must be on the same catalogue file (real path, size and mtime as now
   on disk), with the same number of rows as the catalogue. The point-source flags of the two (the same mask file)
   are compared row by row and the number of differing rows reported.
2. kSZ offline: ThumbStack's ksz_uniformweight (thumbstack.py:1259, 1338-1344; catalogMask's point-source and
   5-sigma outlier cuts, thumbstack.py:955-1015) from the per-object filtering and the catalogue velocities
   (column 15, zeroV over the whole catalogue as make_stacks_yaml.py), modelled on DESIxHSC-Lensing
   src/ksz_reconstruct.py (re-implemented here, not imported). Compared with the production profile (max relative
   difference; the reconstruction is exact to ~1e-13 if the inputs are those of the production run).
   tSZ: the plain mean over the objects tsz_stack.py keeps with outlier 'none' (point-source flag, finite rows),
   compared with the Phase 1 data stack of the same map; the filtering file and the data stack are resolved from
   the Phase 1 stack config (--stack-config: its filtering template and mask tag, kszmask for LRG bin 1).
   Outside --limit the script exits non-zero, before the bootstrap, unless the kSZ reproduces production to a max
   relative difference of 1e-10 and the tSZ mean the Phase 1 data profile to max |difference| / max |profile| of
   1e-10 (relative to the largest bin, as a bin near zero would inflate an elementwise ratio).
3. Joint bootstrap over objects: each resample draws N objects with replacement from the N objects kept by either
   probe and recomputes both statistics on their own keep masks through the multiplicity counts (the tSZ mean,
   and std(v) sum v T / sum v^2 over the resampled kSZ objects, as ThumbStack's bootstrap). Writes the 18 x 18
   covariance of (tSZ data mean, kSZ), the 9 x 9 block Cov(y_i, kSZ_j) and the correlation matrix corr_y_ksz,
   with the bootstrap errors sigma_y_data_boot and sigma_ksz_boot. tsz_ksz_ratio.py (config key cross_cov) uses
   cov_y_ksz itself [y uK]: the ratio uses the tSZ data minus random, and the random catalogue is independent of
   the data objects, so Cov(y_d - y_r, kSZ) = Cov(y_d, kSZ).
   The kSZ diagonal of the joint bootstrap is compared with the production bootstrap errors (they differ only in
   that the number of kSZ objects varies between resamples here).

    python checks/tsz_ksz_joint_resampling.py [--n-boot 10000] [--limit N]   (from desi/spec_Y3/, rhliu_tSZ)
Outputs in $TSZ/ksz_ratio/joint_resampling/ (with --limit N: a _limitN suffix, and the comparisons with the
production profiles are not made: the outlier cut and the stacked set change with N). Full run: reading the
inputs takes about a minute and the bootstrap a few minutes of one node; --limit 20000 --n-boot 200 runs in
seconds.
"""
import argparse
import datetime
import json
import os
import sys
import time
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, special

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
KSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI'
DEFAULTS = {
    'cat': 'DESIY3_LRG_z1',
    'map': 'nilc-fid',
    'ksz_dir': KSZ + '/spec_Y3_DSigma_lensing/full_no_src_with_cluster_mask_zeroV/{cat}/',
    'catalogue': '/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3/LRG_catalogues_zeroV/{cat}/'
                 'catalog_full_no_src_with_cluster_mask.txt',
    # the Phase 1 stack config: its filtering template, mask tag and output folder give the tSZ inputs
    'stack_config': os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'configs', 'tsz',
                                 'stack_phase1_LRG_z1.yaml'),
    'out_dir': TSZ + '/ksz_ratio/joint_resampling',
}
C_THUMBSTACK = 3.e5      # thumbstack.py:1259 (cancels in the estimator)
REPRO_TOL = 1e-10        # the offline estimates reproduce the production files to ~1e-14 on the same inputs
VR_COLUMN = 15           # catalog.py:149


##################################################################################
# The kSZ estimator, offline

def outlier_nsigma(n_obj: int) -> float:
    """ThumbStack's outlier threshold (n_obj erfc(n/sqrt 2) = erfc(5/sqrt 2)), thumbstack.py:986-1005."""
    return optimize.brentq(lambda n: n_obj * special.erfc(n / np.sqrt(2.)) - special.erfc(5. / np.sqrt(2.)),
                           0., 1.e2)


def ksz_mask(filtmap: np.ndarray, filtmask: np.ndarray, extra: Optional[np.ndarray] = None) -> np.ndarray:
    """ThumbStack.catalogMask for the kSZ: point-source flag, an optional selection, then the outlier cut.

    Args:
        filtmap: (N, nRAp) per-object filtered temperatures.
        filtmask: (N, nRAp) per-object masked-pixel values (the last aperture is tested).
        extra: Optional (N,) boolean selection, applied before the outlier cut (extraSelection).

    Returns:
        (N,) boolean keep mask.
    """
    m = np.abs(filtmask[:, -1]) < 1.
    if extra is not None:
        m &= np.asarray(extra, bool)
    n = int(m.sum())
    if n:
        sig = np.std(filtmap[m], axis=0)
        m &= np.all(np.abs(filtmap) <= outlier_nsigma(n) * sig[None, :], axis=1)
    return m


def velocities(vR: np.ndarray, zero_mean: bool = True) -> np.ndarray:
    """v = -(vR - <vR>) / 3e5 over the whole catalogue (make_stacks_yaml.py zeroV, thumbstack.py:1259)."""
    v = np.asarray(vR, float)
    if zero_mean:
        v = v - v.mean()
    return -v / C_THUMBSTACK


def ksz_estimator(t: np.ndarray, v: np.ndarray) -> np.ndarray:
    """ksz_uniformweight with rV = 1: std(v) sum_i v_i T_i / sum_i v_i^2 over the stacked objects.

    Args:
        t: (n, nRAp) filtered temperatures of the stacked objects [uK].
        v: (n,) their velocities v = -vR / c.

    Returns:
        (nRAp,) profile [uK].
    """
    v = np.asarray(v, float)
    return np.std(v) * np.sum(t * v[:, None], axis=0) / np.sum(v ** 2)


ZERO_V = ('subset_mean', 'catalogue_mean')


def ksz_two_conventions(fm: np.ndarray, fk: np.ndarray, vR: np.ndarray,
                        keep: np.ndarray) -> Tuple[np.ndarray, Dict[str, np.ndarray], Dict[str, float]]:
    """The kSZ estimator of a row selection under both mean-velocity conventions.

    'catalogue_mean': vR minus its mean over the whole catalogue (make_stacks_yaml.py zeroV before a selection, as
    make_ksz_selection_stacks.py does); 'subset_mean': vR minus its mean over the selection's catalogue rows (the
    production masscut convention: make_stacks_yaml.py applies the mass cut, then zeroV). The stacked objects are
    the same (point-source flag, the selection, then the outlier cut, as catalogMask with extraSelection); the two
    profiles differ by the monopole leakage of a non-zero mean velocity of the stacked set, ~ <T> sum v / sum v^2.

    Args:
        fm, fk: (N, nRAp) per-object filtering and mask values of the whole catalogue.
        vR: (N,) catalogue velocities [km/s].
        keep: (N,) boolean selection.

    Returns:
        The stacked mask, {convention: profile [uK]} and {convention: the mean vR removed [km/s]}.
    """
    keep = np.asarray(keep, bool)
    m = ksz_mask(fm, fk, extra=keep)
    means = {'catalogue_mean': float(np.mean(vR)), 'subset_mean': float(np.mean(vR[keep]))}
    prof = {k: ksz_estimator(fm[m], -(vR[m] - mu) / C_THUMBSTACK) for k, mu in means.items()}
    return m, prof, means


def ksz_from_counts(c: np.ndarray, tv: np.ndarray, v: np.ndarray) -> np.ndarray:
    """The kSZ estimator of resamples given by multiplicity counts.

    Args:
        c: (B, n) counts of each stacked object in each resample.
        tv: (n, nRAp) products v_i T_i.
        v: (n,) velocities.

    Returns:
        (B, nRAp) profiles: sigma_c(v) sum_i c_i v_i T_i / sum_i c_i v_i^2, sigma_c the std over the resample.
    """
    n = c.sum(axis=1)
    s1, s2 = c @ v, c @ (v ** 2)
    sig = np.sqrt(np.maximum(s2 / n - (s1 / n) ** 2, 0.))
    return (sig / s2)[:, None] * (c @ tv)


##################################################################################
# Inputs and checks

def read_ksz_products(ksz_dir: str, limit: Optional[int] = None) -> Tuple[np.ndarray, np.ndarray]:
    """ThumbStack's per-object DSigma_lensing_filtmap.txt and _filtmask.txt (first *limit* rows if given)."""
    out = []
    for kind in ('filtmap', 'filtmask'):
        out.append(pd.read_csv(os.path.join(ksz_dir, f'DSigma_lensing_{kind}.txt'), sep=r'\s+', header=None,
                               nrows=limit, engine='c').to_numpy(dtype=float))
    if out[0].shape != out[1].shape:
        raise ValueError(f"{ksz_dir}: filtmap {out[0].shape} and filtmask {out[1].shape} differ")
    return out[0], out[1]


def read_velocities(catalogue: str) -> np.ndarray:
    """Column 15 (vR, km/s) of the ThumbStack catalogue, every row."""
    return pd.read_csv(catalogue, sep=r'\s+', header=None, usecols=[VR_COLUMN], engine='c').to_numpy()[:, 0]


def read_tsz_filtering(path: str) -> Dict:
    """filtmap, filtmask, radii and meta of a make_tsz_stacks_yaml.py filtering file."""
    with np.load(path, allow_pickle=False) as f:
        return {'filtmap': np.asarray(f['filtmap'], float), 'filtmask': np.asarray(f['filtmask']),
                'radii': f['RApArcmin'].copy(), 'meta': json.loads(str(f['meta']))}


def tsz_inputs(stack_config: str, cat: str, map_tag: str) -> Tuple[str, str, str]:
    """The tSZ filtering file and the Phase 1 data stack of one map, from the stack config that made them.

    Args:
        stack_config: A tsz_stack.py config (paths.filtering_template, paths.output_dir, data.mask_tag, ...).
        cat: Catalogue name (must be in data.cat_names); map_tag: map (must be in maps).

    Returns:
        (filtering path at the data positions, data stack .npz with outlier label 'none', mask tag).
    """
    import yaml
    with open(stack_config) as f:
        cfg = yaml.safe_load(f)
    pth, d = cfg['paths'], cfg['data']
    if cat not in d['cat_names'] or map_tag not in [m['tag'] for m in cfg['maps']]:
        raise ValueError(f"{stack_config} does not stack {cat} on {map_tag}")
    if 'none' not in cfg['selection']['outlier']:
        raise ValueError(f"{stack_config}: no outlier label 'none'")
    root = pth['tsz_root']
    filt = pth['filtering_template'].format(tsz_root=root, filterType=d['filterType'], map_tag=map_tag,
                                            mask_tag=d['mask_tag'], positions=d['positions'][0], field=d['field'],
                                            filter_cut=d['filter_cut'], cat_name=cat)
    out = pth['output_dir'].format(tsz_root=root, stack_tag=cfg['stack_tag'])
    return filt, os.path.join(out, f"{cat}_{d['positions'][0]}_none.npz"), d['mask_tag']


def check_alignment(tsz_meta: Dict, catalogue: str, n_cat: int, n_ksz: int, n_tsz: int) -> Dict:
    """Refuse unless the tSZ filtering was made on this catalogue file, unchanged, and every row count agrees.

    Args:
        tsz_meta: Meta of the tSZ filtering (catalogue_file, catalogue_size, catalogue_mtime, n_obj).
        catalogue: The catalogue the kSZ stack read (the production config's cat_dir / cat_name / cat_fn).
        n_cat: Rows of that catalogue; n_ksz, n_tsz: rows of the kSZ and tSZ per-object files.

    Returns:
        A record of what was compared.

    Raises:
        ValueError: On any mismatch.
    """
    st = os.stat(catalogue)
    rec = {'catalogue': os.path.realpath(catalogue), 'size': st.st_size, 'mtime': st.st_mtime, 'n_catalogue': n_cat,
           'n_ksz_rows': n_ksz, 'n_tsz_rows': n_tsz, 'tsz_catalogue_file': tsz_meta.get('catalogue_file'),
           'tsz_catalogue_size': tsz_meta.get('catalogue_size'), 'tsz_catalogue_mtime': tsz_meta.get('catalogue_mtime'),
           'tsz_n_obj': tsz_meta.get('n_obj')}
    bad = []
    if os.path.realpath(tsz_meta.get('catalogue_file', '')) != rec['catalogue']:
        bad.append('catalogue file')
    if tsz_meta.get('catalogue_size') != st.st_size:
        bad.append('size')
    if tsz_meta.get('catalogue_mtime') is None or abs(float(tsz_meta['catalogue_mtime']) - st.st_mtime) > 1e-3:
        bad.append('mtime')
    if not (n_cat == n_ksz == n_tsz == tsz_meta.get('n_obj')):
        bad.append('row counts')
    if bad:
        raise ValueError(f"tSZ and kSZ per-object files are not row aligned ({', '.join(bad)}): {rec}")
    return rec


##################################################################################
# Joint bootstrap

def joint_bootstrap(y: np.ndarray, keep_y: np.ndarray, t: np.ndarray, v: np.ndarray, keep_k: np.ndarray,
                    n_boot: int, seed: int, batch: int = 64) -> np.ndarray:
    """Bootstrap of (tSZ mean, kSZ estimator) over the objects kept by either probe.

    Resample b draws N indices uniformly with replacement (PCG64(SeedSequence(seed, spawn_key=(b,)))) from the
    N objects of the union and evaluates both statistics on their own keep masks with the multiplicity counts.

    Args:
        y: (N_all, nRAp) tSZ per-object values; keep_y (N_all,) its keep mask.
        t: (N_all, nRAp) kSZ per-object temperatures; v (N_all,) velocities; keep_k (N_all,) its keep mask.
        n_boot: Number of resamples.
        seed: Seed of the SeedSequence.
        batch: Resamples per matrix product.

    Returns:
        (n_boot, 2 nRAp) samples: the tSZ mean, then the kSZ profile.
    """
    u = np.where(keep_y | keep_k)[0]
    N = len(u)
    my, mk = keep_y[u].astype(float), keep_k[u].astype(float)
    Y = np.where(keep_y[u][:, None], y[u], 0.)
    Tv = np.where(keep_k[u][:, None], t[u] * v[u][:, None], 0.)
    vk = v[u] * mk
    nrap = y.shape[1]
    out = np.empty((n_boot, 2 * nrap))
    for b0 in range(0, n_boot, batch):
        bs = range(b0, min(b0 + batch, n_boot))
        C = np.empty((len(bs), N))
        for j, b in enumerate(bs):
            rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed, spawn_key=(b,))))
            C[j] = np.bincount(rng.integers(0, N, size=N), minlength=N)
        out[b0:b0 + len(bs), :nrap] = (C @ Y) / (C @ my)[:, None]
        Ck = C * mk[None, :]
        out[b0:b0 + len(bs), nrap:] = ksz_from_counts(Ck, Tv, vk)
    return out


def corr_from_cov(C: np.ndarray, n: int) -> np.ndarray:
    """Cross-correlation block Corr(a_i, b_j) of a (2n, 2n) covariance of (a, b)."""
    e = np.sqrt(np.diag(C))
    return C[:n, n:] / (e[:n, None] * e[None, n:])


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--cat', default=DEFAULTS['cat'])
    p.add_argument('--map', default=DEFAULTS['map'], help='tSZ map tag')
    p.add_argument('--ksz-dir', default=DEFAULTS['ksz_dir'])
    p.add_argument('--catalogue', default=DEFAULTS['catalogue'], help='the catalogue the kSZ stack read')
    p.add_argument('--stack-config', default=DEFAULTS['stack_config'],
                   help='Phase 1 tSZ stack config (filtering template, mask tag, data stack folder)')
    p.add_argument('--out-dir', default=DEFAULTS['out_dir'])
    p.add_argument('--n-boot', type=int, default=10000)
    p.add_argument('--seed', type=int, default=20261119)
    p.add_argument('--batch', type=int, default=64)
    p.add_argument('--limit', type=int, default=None, help='use the first N rows only (smoke test)')
    a = p.parse_args(argv)
    kw = dict(cat=a.cat, map=a.map)
    ksz_dir, cat_path = a.ksz_dir.format(**kw), a.catalogue.format(**kw)
    tsz_path, tsz_stack_path, mask_tag = tsz_inputs(a.stack_config, a.cat, a.map)
    print(f"[joint] tSZ inputs from {a.stack_config}: mask tag {mask_tag}; {tsz_path}; {tsz_stack_path}", flush=True)
    t0 = time.time()

    # 1. inputs and row alignment (full files, also with --limit)
    vR = read_velocities(cat_path)
    tz = read_tsz_filtering(tsz_path)
    fm, fk = read_ksz_products(ksz_dir)
    align = check_alignment(tz['meta'], cat_path, len(vR), len(fm), len(tz['filtmap']))
    ps_k, ps_t = np.abs(fk[:, -1]) < 1., np.abs(tz['filtmask'][:, -1]) < 1.
    align['ps_flag_rows_differing'] = int(np.sum(ps_k ^ ps_t))
    print(f"[joint] row aligned: {align['n_catalogue']} rows, {align['catalogue']}; point-source flags differ on "
          f"{align['ps_flag_rows_differing']} rows ({time.time() - t0:.0f} s)", flush=True)
    v = velocities(vR)                       # zeroV over the whole catalogue, before any limit
    y = tz['filtmap']
    if a.limit:
        sl = slice(0, a.limit)
        fm, fk, y, v, ps_t = fm[sl], fk[sl], y[sl], v[sl], ps_t[sl]
    keep_k = ksz_mask(fm, fk)
    keep_y = ps_t & np.all(np.isfinite(y), axis=1)

    # 2. the two point estimates, against the production files
    ksz = ksz_estimator(fm[keep_k], v[keep_k])
    ysz = y[keep_y].mean(axis=0)
    checks = {'n_keep_ksz': int(keep_k.sum()), 'n_keep_tsz': int(keep_y.sum()),
              'n_keep_both': int((keep_k & keep_y).sum()), 'ksz_keep_subset_of_tsz': bool(np.all(keep_y[keep_k]))}
    if not a.limit:
        ref = np.loadtxt(os.path.join(ksz_dir, 'DSigma_lensing_ksz_uniformweight_measured.txt'))
        checks['ksz_vs_production_max_rel'] = float(np.max(np.abs(ksz / ref[:, 1] - 1.)))
        with np.load(tsz_stack_path, allow_pickle=False) as f:
            tags = [str(x) for x in f['map_tags']]
            yref = f['profile'][tags.index(a.map)]
        checks['tsz_vs_phase1_data_max_rel'] = float(np.max(np.abs(ysz / yref - 1.)))
        # the tSZ tolerance is relative to the largest |bin| (a bin near zero would inflate the elementwise ratio)
        checks['tsz_vs_phase1_data_max_over_max_abs'] = float(np.max(np.abs(ysz - yref)) / np.max(np.abs(yref)))
    print(f"[joint] {checks}", flush=True)
    if not a.limit:
        bad = []
        if not checks['ksz_vs_production_max_rel'] <= REPRO_TOL:
            bad.append(f"offline kSZ vs production max rel {checks['ksz_vs_production_max_rel']:.3g}")
        if not checks['tsz_vs_phase1_data_max_over_max_abs'] <= REPRO_TOL:
            bad.append(f"tSZ mean vs Phase 1 data max |diff| / max |profile| "
                       f"{checks['tsz_vs_phase1_data_max_over_max_abs']:.3g}")
        if bad:
            print('[joint] FAILED (tolerance %g): ' % REPRO_TOL + '; '.join(bad), file=sys.stderr)
            return 1

    # 3. joint bootstrap
    t1 = time.time()
    S = joint_bootstrap(y, keep_y, fm, v, keep_k, a.n_boot, a.seed, a.batch)
    nrap = y.shape[1]
    C = np.cov(S, rowvar=False)
    corr = corr_from_cov(C, nrap)
    checks['bootstrap_minutes'] = (time.time() - t1) / 60.
    if not a.limit:
        cprod = np.loadtxt(os.path.join(ksz_dir, 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt'))
        checks['ksz_err_joint_over_production'] = (np.sqrt(np.diag(C)[nrap:]) / np.sqrt(np.diag(cprod))).tolist()
    print(f"[joint] {a.n_boot} resamples in {checks['bootstrap_minutes']:.2f} min; Corr(y_i, kSZ_i) = "
          f"{np.round(np.diag(corr), 3).tolist()}; max |Corr(y_i, kSZ_j)| = {np.abs(corr).max():.3f}", flush=True)

    os.makedirs(a.out_dir, exist_ok=True)
    stem = os.path.join(a.out_dir, f"{a.cat}_{a.map}_joint_boot{a.n_boot}" + (f"_limit{a.limit}" if a.limit else ''))
    meta = {'cat': a.cat, 'map': a.map, 'ksz_dir': os.path.realpath(ksz_dir), 'tsz_filtering': os.path.realpath(tsz_path),
            'alignment': align, 'checks': checks, 'n_boot': a.n_boot, 'seed': a.seed, 'limit': a.limit,
            'what': 'samples: (tSZ data mean over keep_tsz [y], kSZ ksz_uniformweight over keep_ksz [uK]); '
                    'cov_y_ksz[i, j] = Cov(y_data_i, kSZ_j) [y uK] (equals Cov(y_data - y_random, kSZ_j)); '
                    'corr_y_ksz[i, j] = Corr(y_data_i, kSZ_j); sigma_y_data_boot, sigma_ksz_boot',
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    tmp = stem + f'.tmp{os.getpid()}.npz'
    np.savez(tmp, cov_joint=C, cov_y_ksz=C[:nrap, nrap:], corr_y_ksz=corr, profile_y=ysz, profile_ksz=ksz,
             sigma_y_data_boot=np.sqrt(np.diag(C)[:nrap]), sigma_ksz_boot=np.sqrt(np.diag(C)[nrap:]),
             RApArcmin=tz['radii'], meta=json.dumps(meta, default=str))
    os.replace(tmp, stem + '.npz')
    with open(stem + '.json.tmp', 'w') as f:
        json.dump(meta, f, indent=1, default=str)
    os.replace(stem + '.json.tmp', stem + '.json')
    print(f"[joint] wrote {stem}.npz and .json ({(time.time() - t0) / 60:.1f} min in all)")
    return 0


if __name__ == '__main__':
    sys.exit(main())
