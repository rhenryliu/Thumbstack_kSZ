"""
tsz_ksz_zeroing.py
How the kSZ stack (estimator ``ksz_uniformweight``) of the v2 filter (`DSigma_lensing`) depends on how the mean
reconstructed velocity is removed (the "zeroing"), offline on the PRODUCTION per-object text files
(DSigma_lensing_filtmap.txt / _filtmask.txt, read only), for BGS and, as a control, LRG bins 1-4.

Background. The estimator is T = std(v) sum_i v_i T_i / sum_i v_i^2 with v_i = -(vR_i - mu_i) / c over the stacked
objects (thumbstack.py; checks/tsz_ksz_joint_resampling.ksz_estimator), with no re-centring: a residual mean velocity
of the stacked objects picks up their mean filtered temperature. The LRG catalogues are zeroed per Galactic cap and
per redshift bin at catalogue preparation (prepare_cat_LRG_zeroV.yaml); the production BGS catalogue (DESIY3_BGS,
CIGALE, 0.01 < z < 0.5) is not: only the whole-catalogue mean is removed by make_stacks_yaml.py (zeroV).

Schemes (config ``schemes``; each removes, from every row, the mean vR of its group, taken over reference rows):
  groups: none, the Galactic cap (NGC/SGC, from the field-NGC/field-SGC selection files: Galactic latitude b > 0 /
      b < 0, verified per sample against a GC column), or cap x redshift slice of width dz from ``origin`` (default
      the sample's nominal lower edge z_lo; the last slice is closed at z_hi);
  reference rows: ``catalogue`` (every catalogue row; the production convention), ``subset`` (the selection's
      catalogue rows) or ``stacked`` (the set's stacked objects, after the point-source and outlier cuts).
  Names: catalogue (production; catalogue_mean for a selection), cap, cap_dz0.1, cap_dz0.05, stacked, stacked_cap,
  stacked_cap_dz0.1, stacked_cap_dz0.05 for every set; subset_mean (the production masscut convention) and
  subset_cap_dz0.1 for the selections (stellar-mass thirds mstar-bin{k}of3, six bins mstar-pct*). The stacked
  objects (ThumbStack.catalogMask, tsz_hole_ksz.stacked_mask) do not depend on the scheme.

Guard (non-zero exit): the full sample under ``catalogue`` reproduces the production
DSigma_lensing_ksz_uniformweight_measured.txt to production.tol (1e-10, relative); the thirds under catalogue /
subset_mean reproduce the existing selection-driver / masscut stacks where they exist; the weighted-sums route of the
bootstrap reproduces every direct profile (1e-10); the leakage identity below holds (1e-10); the caps cover every
row once and agree with the reference GC column; for samples zeroed per cap (LRG) the per-cap catalogue means are 0.

Errors.
- Bootstrap: one set of object resamples shared by every set and scheme (tsz_hole_ksz.joint_bootstrap: resample b
  draws N_u indices with replacement from the union of stacked objects, PCG64(SeedSequence(seed, spawn_key=(b,))));
  the sets are bootstrapped in passes (config boot_passes) that only bound the memory: the draws depend on (seed, b,
  N_u) alone, and N_u is fixed per sample. As production (ThumbStack resamples velocities that were zeroed before),
  the group means are held FIXED in the primary bootstrap; the significance of a difference between two schemes is
  the difference over the bootstrap standard deviation of the difference (same draws). For one scheme (config
  recompute.scheme, stacked_cap_dz0.1) the group means are also recomputed inside every resample (from the
  resample's objects), to show the effect.
- Velocity shuffles (n_vshuffle, 200): ThumbStack's vshuffle (permutation i: np.random.seed(seed0 + i); permutation
  of the stacked objects), the same permutations for every scheme of a set. tsz_hole_ksz.shuffle_null: the chi2 of
  the shuffle mean against zero with C_shuffle / n (Hartlap) and its PTE. The expected shuffle mean is exactly
  norm_k n vbar_k Tbar (norm = std(v) / sum v^2, vbar, Tbar the stacked objects' means): reported next to it, with
  the chi2 of the measured mean against it over every bin (if the mean velocity explains a non-null mean, this
  chi2 is consistent with its dof).

Mechanism (the leakage decomposition, an identity checked at 1e-10). For a scheme k with group means mu_g and the
production velocities v0 (whole-catalogue mean mu_cat removed), v_k = v0 + delta_g / c with delta_g = mu_g - mu_cat,
so sum v_k T = sum v0 T + L with L = (1/c) sum_g delta_g N_g Tbar_g (N_g, Tbar_g: stacked objects of the group) and
    p_k - p_0 = norm_0 L  [leak: mean v x mean T, summed]  +  (norm_k - norm_0)(sum v0 T + L)  [normalisation].
Diagnostics per cap x slice (diagnostic_dz from z_lo): N stacked, the mean of vR - mu_cat over the stacked objects
and over the catalogue (and selection) rows [km/s], the mean filtered temperature per bin [uK].

Outputs (output.dir, default {tsz_root}/ksz_zeroing; nothing else is written): {sample}/ksz_zeroing.npz,
{sample}/{summary,profiles,group_means,diagnostics,leakage,recompute}.{csv,md} (tsz_pilot_summary.write_table),
README.md, figures/ksz_zeroing_{sample}_{profiles,sums,shuffle}.{png,pdf} (copied to output.figure_copy_dir).

    python -u desi/spec_Y3/tsz_ksz_zeroing.py -p desi/spec_Y3/configs/tsz/ksz_zeroing.yaml --samples LRG_z1 --nproc 4
    [--n-boot N --n-vshuffle M --preview: tables under {output.dir}/preview/, no figures]

Measured costs (login node, 2026-11-23): LRG_z1 (597,109 rows, 436,690 stacked; 10,000 resamples, 200 shuffles)
161 s at nproc 4, 1.2 GB; BGS preview (2,224,546 rows; 400 resamples, 200 shuffles) 269 s at nproc 2, 4.5 GB.
BGS with 10,000 resamples and LRG bins 2-4 belong on a compute node (the script never calls srun itself):
    salloc -q interactive -C cpu -N 1 -t 01:00:00 -A desi -J ksz_zeroing srun python -u desi/spec_Y3/tsz_ksz_zeroing.py \
        -p desi/spec_Y3/configs/tsz/ksz_zeroing.yaml --samples BGS LRG_z2 LRG_z3 LRG_z4 --nproc 32 > LOG 2>&1
"""

import os
import sys

if 'numpy' not in sys.modules:   # one BLAS thread per process (as tsz_hole_ksz.py)
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

import argparse  # noqa: E402
import datetime  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import shutil  # noqa: E402
import time  # noqa: E402
from typing import Dict, List, Optional, Sequence, Tuple  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'checks'))

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import tsz_hole_ksz as H  # noqa: E402  (production reader, joint bootstrap, sums route, shuffles' null statistic)

J = H.J                                      # checks/tsz_ksz_joint_resampling (ksz_mask, ksz_estimator, readers)
C = J.C_THUMBSTACK
FULL = 'full'
REF_ROWS = ('catalogue', 'subset', 'stacked')
TOL = 1e-10
_SH: Dict = {}


##################################################################################
# Schemes

def scheme_list(cfg: Dict, spec: Dict) -> List[Dict]:
    """The config's schemes plus the sample's extra_schemes, validated."""
    out = [dict(s) for s in cfg['schemes']] + [dict(s) for s in (spec.get('extra_schemes') or [])]
    names = [s['name'] for s in out]
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate scheme names {names}")
    if 'catalogue' not in names:
        raise ValueError("the production scheme 'catalogue' must be among the schemes")
    for s in out:
        if s.get('ref') not in REF_ROWS:
            raise ValueError(f"{s['name']}: ref must be one of {REF_ROWS}")
        if s.get('sets', 'all') not in ('all', 'subsets'):
            raise ValueError(f"{s['name']}: sets must be all or subsets")
        if s['ref'] == 'subset' and s.get('sets', 'all') != 'subsets':
            raise ValueError(f"{s['name']}: ref subset needs sets: subsets")
    return out


def applies(scheme: Dict, set_name: str) -> bool:
    return scheme.get('sets', 'all') == 'all' or set_name != FULL


def describe(scheme: Dict, z_lo: float) -> str:
    g = []
    if scheme.get('cap'):
        g.append('cap')
    if scheme.get('dz') is not None:
        o = scheme.get('origin')
        g.append(f"dz {scheme['dz']:g} from z = {z_lo if o is None else o:g}")
    return f"mean per {' x '.join(g) if g else 'set'} over {scheme['ref']} rows"


def slice_index(z: np.ndarray, dz: float, origin: float, z_hi: float) -> Tuple[np.ndarray, int]:
    """Redshift slice of each row: floor((z - origin) / dz), clipped to [0, n - 1], n = ceil((z_hi - origin) / dz).

    Returns:
        (index (N,) int, number of slices n).
    """
    n = int(np.ceil((z_hi - origin) / dz - 1e-9))
    if n < 1:
        raise ValueError(f"no slice between {origin} and {z_hi}")
    idx = np.floor((np.asarray(z, float) - origin) / dz + 1e-9).astype(np.int64)
    return np.clip(idx, 0, n - 1), n


def group_labels(ngc: np.ndarray, z: np.ndarray, scheme: Dict, z_lo: float, z_hi: float
                 ) -> Tuple[np.ndarray, List[Tuple[str, float, float]]]:
    """Group of each row under a scheme: (labels (N,) int, [(cap, z_min, z_max) per label]).

    Args:
        ngc: (N,) bool, True in the north Galactic cap.
        z: (N,) redshifts.
        scheme: cap (bool), dz (None or width), origin (None: z_lo).
    """
    n = len(z)
    caps = ['NGC', 'SGC'] if scheme.get('cap') else ['all']
    capi = (~np.asarray(ngc, bool)).astype(np.int64) if scheme.get('cap') else np.zeros(n, np.int64)
    if scheme.get('dz') is None:
        return capi, [(c, z_lo, z_hi) for c in caps]
    o = z_lo if scheme.get('origin') is None else float(scheme['origin'])
    sl, ns = slice_index(z, float(scheme['dz']), o, z_hi)
    desc = [(c, max(o + k * scheme['dz'], z_lo) if k == 0 else o + k * scheme['dz'],
             min(o + (k + 1) * scheme['dz'], z_hi)) for c in caps for k in range(ns)]
    return capi * ns + sl, desc


def group_means(vR: np.ndarray, labels: np.ndarray, ref: np.ndarray, n_groups: int) -> Tuple[np.ndarray, np.ndarray]:
    """Mean vR per group over the reference rows: (means (G,) NaN where empty, counts (G,))."""
    cnt = np.bincount(labels[ref], minlength=n_groups).astype(float)
    s = np.bincount(labels[ref], weights=vR[ref], minlength=n_groups)
    with np.errstate(invalid='ignore', divide='ignore'):
        mu = np.where(cnt > 0, s / np.where(cnt > 0, cnt, 1.), np.nan)
    return mu, cnt


def scheme_velocity(vR: np.ndarray, ngc: np.ndarray, z: np.ndarray, scheme: Dict, keep: Optional[np.ndarray],
                    mask: np.ndarray, z_lo: float, z_hi: float) -> Dict:
    """vR minus its group mean under a scheme, for one set.

    Args:
        keep: The selection's rows (None for the full sample). mask: The set's stacked objects.

    Returns:
        {'vRz': (n_stacked,) km/s and 'labels': (n_stacked,) group, both for the stacked objects only (memory),
        'desc', 'mu' (G,), 'n_ref' (G,)}.

    Raises:
        ValueError: If a stacked object has no group mean.
    """
    labels, desc = group_labels(ngc, z, scheme, z_lo, z_hi)
    ref = {'catalogue': np.ones(len(vR), bool), 'subset': np.ones(len(vR), bool) if keep is None else keep,
           'stacked': mask}[scheme['ref']]
    mu, cnt = group_means(vR, labels, np.asarray(ref, bool), len(desc))
    lab = labels[mask]
    vRz = vR[mask] - mu[lab]
    if not np.all(np.isfinite(vRz)):
        raise ValueError(f"{scheme['name']}: a stacked object's group has no reference row")
    return {'vRz': vRz, 'labels': lab, 'desc': desc, 'mu': mu, 'n_ref': cnt}


##################################################################################
# Weighted sums (the bootstrap route)

def ncols(nv: int, K: int) -> int:
    return 1 + nv + K * (2 + nv)


def block_matrix(T: np.ndarray, vs: Sequence[np.ndarray]) -> np.ndarray:
    """Per stacked object: [1, T (nv), then per scheme v, v^2, v T (nv)] (v in estimator units, -vR/c).

    The weighted column sums with multiplicity counts give every scheme's estimator (scheme_sums).
    """
    n, nv = T.shape
    V = np.empty((n, ncols(nv, len(vs))))
    V[:, 0] = 1.
    V[:, 1:1 + nv] = T
    for k, v in enumerate(vs):
        o = 1 + nv + k * (2 + nv)
        V[:, o] = v
        V[:, o + 1] = v * v
        np.multiply(T, v[:, None], out=V[:, o + 2:o + 2 + nv])
    return V


def scheme_sums(S: np.ndarray, k: int, nv: int) -> np.ndarray:
    """Scheme k's sums in tsz_hole_ksz.profiles_from_sums' layout [n, s1, s2, sT (nv), svT (nv)]."""
    o = 1 + nv + k * (2 + nv)
    return np.concatenate([S[..., 0:1], S[..., o:o + 2], S[..., 1:1 + nv], S[..., o + 2:o + 2 + nv]], axis=-1)


def scheme_profiles(S: np.ndarray, k: int, nv: int) -> np.ndarray:
    return H.profiles_from_sums(scheme_sums(S, k, nv), 0.)


def group_values(T: np.ndarray, v0: np.ndarray) -> np.ndarray:
    """Per object: [1, v0, v0^2, T (nv), v0 T (nv)]; summed over one group's objects (group_sums)."""
    return np.column_stack([np.ones(len(v0)), v0, v0 * v0, T, T * v0[:, None]])


def group_sums(parts: Dict[int, np.ndarray], n_groups: int, nv: int) -> np.ndarray:
    """Concatenate per-group sums (..., 3 + 2 nv) into (..., n_groups (3 + 2 nv)), zeros for absent groups."""
    w = 3 + 2 * nv
    shape = next(iter(parts.values())).shape[:-1]
    S = np.zeros(shape + (n_groups * w,))
    for g, x in parts.items():
        S[..., g * w:(g + 1) * w] = x
    return S


def profiles_recomputed(S: np.ndarray, n_groups: int, nv: int) -> np.ndarray:
    """The estimator with each group's mean velocity recomputed from the (weighted) objects of the resample.

    Args:
        S: (..., n_groups (3 + 2 nv)) weighted sums of group_values per group (group_sums).

    Returns:
        (..., nv): with v' = v0 - vbar_g, sum v' = 0, so std(v') = sqrt(sum v'^2 / n) and
        profile = std(v') sum v' T / sum v'^2. Groups with no object in a resample contribute nothing.
    """
    w = 3 + 2 * nv
    G = S.reshape(S.shape[:-1] + (n_groups, w))
    n, s1, s2 = G[..., 0], G[..., 1], G[..., 2]
    sT, svT = G[..., 3:3 + nv], G[..., 3 + nv:]
    mean = np.where(n > 0, s1 / np.where(n > 0, n, 1.), 0.)
    S2 = np.sum(s2 - s1 * mean, axis=-1)
    SvT = np.sum(svT - mean[..., None] * sT, axis=-2)
    N = np.sum(n, axis=-1)
    sig = np.sqrt(np.maximum(S2 / N, 0.))
    return (sig / S2)[..., None] * SvT


##################################################################################
# Shuffles

def _shuffle_task(name: str) -> Tuple[str, np.ndarray]:
    T, Vk = _SH['T'][name], _SH['V'][name]
    return name, shuffle_profiles(T, Vk, _SH['n'], _SH['seed0'])


def shuffle_profiles(T: np.ndarray, Vk: np.ndarray, n_shuffle: int, seed0: int = 0) -> np.ndarray:
    """ThumbStack's vshuffle for several velocity vectors of the same stacked objects, the same permutations.

    Args:
        T: (n, nv) stacked objects' temperatures. Vk: (K, n) their velocities under K schemes (estimator units).

    Returns:
        (K, n_shuffle, nv): permutation i = tsz_hole_ksz.thumbstack_permutation(n, seed0 + i) applied to every row.
    """
    K, n = Vk.shape
    norm = np.std(Vk, axis=1) / np.sum(Vk ** 2, axis=1)
    out = np.empty((K, n_shuffle, T.shape[1]))
    for i in range(n_shuffle):
        p = H.thumbstack_permutation(n, seed0 + i)
        out[:, i] = norm[:, None] * (Vk[:, p] @ T)
    return out


def all_shuffles(T: Dict[str, np.ndarray], V: Dict[str, np.ndarray], n_shuffle: int, seed0: int,
                 nproc: int) -> Dict[str, np.ndarray]:
    names = sorted(T, key=lambda s: -len(T[s]))
    _SH.update(T=T, V=V, n=int(n_shuffle), seed0=int(seed0))
    try:
        if nproc <= 1:
            res = dict(map(_shuffle_task, names))
        else:
            with mp.get_context('fork').Pool(min(nproc, len(names))) as pool:
                res = dict(pool.imap_unordered(_shuffle_task, names))
    finally:
        _SH.clear()
    return res


##################################################################################
# Inputs

def read_positions(catalogue: str) -> Dict[str, np.ndarray]:
    """RA, Dec, Z (columns 0, 1, 2) of a ThumbStack catalogue (tsz_stack.read_catalogue)."""
    import tsz_stack
    return tsz_stack.read_catalogue(catalogue, {'ra': 0, 'dec': 1, 'z': 2})


def verify_caps(ngc: np.ndarray, pos: Dict[str, np.ndarray], reference: Optional[str]) -> Dict:
    """Compare the caps with the GC column of a reference CSV, rows matched on (RA, Dec, Z) rounded to 1e-9.

    Raises:
        ValueError: If a matched row disagrees, or fewer than 99.9% of the rows are matched.
    """
    if not reference:
        return {'status': 'no reference'}
    import pandas as pd
    ref = pd.read_csv(reference, usecols=['RA', 'DEC', 'Z', 'GC'], engine='c')
    gc = ref['GC'].astype(str).str.replace("b'", '', regex=False).str.strip("'\" ")
    if not set(gc.unique()) <= {'NGC', 'SGC'}:
        raise ValueError(f"{reference}: GC values {sorted(set(gc.unique()))[:5]}")
    key = lambda ra, dec, z: pd.MultiIndex.from_arrays([np.round(ra, 9), np.round(dec, 9), np.round(z, 9)])
    r = pd.Series((gc == 'NGC').to_numpy(), index=key(ref['RA'].to_numpy(), ref['DEC'].to_numpy(),
                                                     ref['Z'].to_numpy()))
    dup = r.index.duplicated(keep=False)
    if dup.any():
        g = r[dup].groupby(level=[0, 1, 2]).nunique()
        if (g > 1).any():
            raise ValueError(f"{reference}: duplicated positions with different GC")
        r = r[~r.index.duplicated()]
    got = r.reindex(key(pos['ra'], pos['dec'], pos['z'])).to_numpy()
    hit = pd.notna(got)
    frac = float(hit.mean())
    agree = int(np.sum(got[hit].astype(bool) == ngc[hit]))
    rec = {'reference': os.path.realpath(reference), 'n_rows': int(len(ngc)), 'n_matched': int(hit.sum()),
           'frac_matched': frac, 'n_disagree': int(hit.sum() - agree), 'n_NGC': int(ngc.sum()),
           'n_SGC': int((~ngc).sum())}
    if rec['n_disagree'] or frac < 0.999:
        raise ValueError(f"caps against {reference}: {rec}")
    rec['status'] = 'exact on the matched rows'
    return rec


def load_inputs(cfg: Dict, sample: str, spec: Dict) -> Dict:
    """Everything one sample needs, from files (all read only)."""
    from tsz_selections import load_selection
    t0 = time.time()
    vR = J.read_velocities(spec['catalogue'])
    f = H.production_filter(cfg, spec)
    if len(f['filtmap']) != len(vR):
        raise ValueError(f"{sample}: {len(vR)} catalogue rows, {len(f['filtmap'])} per-object rows")
    pos = read_positions(spec['catalogue'])
    root = cfg['output']['root']
    sel_path = lambda s: cfg['selection_template'].format(tsz_root=root, cat=spec['cat'], sel=s)
    caps, cap_meta = {}, {}
    for cap, s in cfg['caps'].items():
        keep, meta, _ = load_selection(sel_path(s), spec['catalogue'], n_obj=len(vR))
        if int(keep.sum()) != int(meta['n_keep']):
            raise ValueError(f"{s}: {int(keep.sum())} rows kept, meta n_keep {meta['n_keep']}")
        caps[cap] = np.asarray(keep, bool)
        cap_meta[cap] = {'path': os.path.realpath(sel_path(s)), 'n_keep': int(keep.sum()),
                         'definition': meta.get('definition'), 'verification': meta.get('verification')}
    if set(caps) != {'NGC', 'SGC'}:
        raise ValueError(f"caps must be NGC and SGC, got {list(caps)}")
    if np.any(caps['NGC'] & caps['SGC']) or not np.all(caps['NGC'] | caps['SGC']):
        raise ValueError(f"{sample}: the cap selections overlap or miss rows")
    keeps, sel_info = {}, {}
    for s in cfg.get('selections') or []:
        keep, meta, _ = load_selection(sel_path(s), spec['catalogue'], n_obj=len(vR))
        keeps[s] = np.asarray(keep, bool)
        sel_info[s] = {'path': os.path.realpath(sel_path(s)), 'n_keep': int(keep.sum()),
                       'definition': meta.get('definition')}
    kdir = H.production_dir(cfg, spec)
    prod = np.loadtxt(os.path.join(kdir, f'{H.STANDARD}_ksz_uniformweight_measured.txt'))
    prod_cov = np.loadtxt(os.path.join(kdir, f'cov_{H.STANDARD}_ksz_uniformweight_bootstrap.txt'))
    drivers = {}
    ck = cfg.get('check') or {}
    proot = cfg['production']['root']
    for s in keeps:
        if ck.get('selection_driver'):
            d = ck['selection_driver'].format(ksz_root=proot, sel=s, sub=spec.get('sub', ''), cat=spec['cat'])
            p = os.path.join(d, f'{H.STANDARD}_ksz_uniformweight_measured.txt')
            if os.path.isfile(p):
                drivers[(s, 'catalogue')] = (p, np.loadtxt(p)[:, 1])
        name = (ck.get('subset_mean_driver_names') or {}).get(s)
        if ck.get('subset_mean_driver') and name:
            d = ck['subset_mean_driver'].format(ksz_root=proot, name=name, sub=spec.get('sub', ''), cat=spec['cat'])
            p = os.path.join(d, f'{H.STANDARD}_ksz_uniformweight_measured.txt')
            if os.path.isfile(p):
                drivers[(s, 'subset_mean')] = (p, np.loadtxt(p)[:, 1])
    cap_check = verify_caps(caps['NGC'], pos, spec.get('cap_reference'))
    print(f"[ksz-zeroing] {sample}: inputs read in {time.time() - t0:.0f} s; caps {cap_check}", flush=True)
    return {'vR': vR, 'z': pos['z'], 'ra': pos['ra'], 'dec': pos['dec'], 'filtmap': f['filtmap'],
            'filtmask': f['filtmask'], 'radii': f['radii'], 'ngc': caps['NGC'], 'keeps': keeps,
            'production_profile': prod[:, 1], 'production_radii': prod[:, 0], 'production_cov': prod_cov,
            'drivers': drivers, 'records': {'production_dir': kdir, 'caps': cap_meta, 'cap_check': cap_check,
                                            'selections': sel_info, 'catalogue': H.file_info(spec['catalogue'])}}


##################################################################################
# Analysis

def analyse(cfg: Dict, sample: str, spec: Dict, inp: Dict, n_boot: int, n_shuffle: int, nproc: int = 1) -> Dict:
    """Every set and scheme of one sample (module docstring). inp: load_inputs' dict (or a synthetic one)."""
    t0 = time.time()
    vR, z, ngc, T_all = inp['vR'], inp['z'], inp['ngc'], inp['filtmap']
    N, nv = T_all.shape
    z_lo, z_hi = float(spec['z_lo']), float(spec['z_hi'])
    schemes = scheme_list(cfg, spec)
    names = [s['name'] for s in schemes]
    radii = np.asarray(inp['radii'], float)
    outer = radii >= float(cfg.get('outer_r_min', 2.875)) - 1e-9
    if cfg.get('outer_n_bins') is not None and int(outer.sum()) != int(cfg['outer_n_bins']):
        raise ValueError(f"{int(outer.sum())} bins with R0 >= {cfg.get('outer_r_min')}, expected {cfg['outer_n_bins']}")
    o6 = outer.astype(float)
    mu_cat = float(np.mean(vR))
    checks = {'z_out_of_range': int(np.sum((z < z_lo - 1e-9) | (z > z_hi + 1e-9)))}
    if checks['z_out_of_range']:
        raise ValueError(f"{sample}: {checks['z_out_of_range']} rows outside z_lo, z_hi = {z_lo}, {z_hi}")
    # caps already zeroed at catalogue preparation (LRG): the cap means of the catalogue rows must vanish
    cap_mu = {c: float(np.mean(vR[s])) for c, s in (('NGC', ngc), ('SGC', ~ngc))}
    checks['cap_means_catalogue_km_s'] = cap_mu
    if spec.get('expect_cap_zeroed') and max(abs(x) for x in cap_mu.values()) > float(spec.get('cap_zero_tol', 0.01)):
        raise RuntimeError(f"{sample}: catalogue zeroed per cap, but the cap means are {cap_mu} km/s: the cap "
                           "definition differs from the catalogue preparation's")

    # sets and their stacked objects (catalogMask on the production files; scheme independent)
    fdict = {'filtmap': T_all, 'filtmask': inp['filtmask'], 'valid': np.ones(nv, bool)}
    sets = {FULL: {'keep': None, 'mask': H.stacked_mask(fdict)}}
    for s, keep in inp['keeps'].items():
        sets[s] = {'keep': keep, 'mask': H.stacked_mask(fdict, keep)}
    for name, st in sets.items():
        st['schemes'] = [k for k in schemes if applies(k, name)]
        st['vel'] = {}
        for k in st['schemes']:
            st['vel'][k['name']] = scheme_velocity(vR, ngc, z, k, st['keep'], st['mask'], z_lo, z_hi)
        m = st['mask']
        st['rows'] = np.flatnonzero(m)
        st['T'] = T_all[m]
        st['v'] = {k: -sv['vRz'] / C for k, sv in st['vel'].items()}
        st['profile'] = {k: J.ksz_estimator(st['T'], v) for k, v in st['v'].items()}

    # guard: the production convention reproduces production
    prod = inp['production_profile']
    if not np.allclose(radii, inp['production_radii'], rtol=1e-12, atol=0):
        raise ValueError(f"{sample}: radii differ from production")
    dev = float(np.max(np.abs(sets[FULL]['profile']['catalogue'] / prod - 1.)))
    checks['production_full_max_rel'] = dev
    print(f"[ksz-zeroing] {sample}: full sample, scheme catalogue, vs production: max rel {dev:.3g}", flush=True)
    if not dev <= float(cfg['production'].get('tol', TOL)):
        raise RuntimeError(f"{sample}: the catalogue scheme differs from production by {dev:.3g}")
    for (s, k), (path, ref) in inp.get('drivers', {}).items():
        if s in sets and k in sets[s]['profile']:
            d = float(np.max(np.abs(sets[s]['profile'][k] / ref - 1.)))
            checks[f'driver_{s}_{k}_max_rel'] = d
            if not d <= float(cfg['production'].get('tol', TOL)):
                raise RuntimeError(f"{sample}: {s} {k} differs from {path} by {d:.3g}")

    # bootstrap: one union, shared draws, passes bound the memory
    union = np.zeros(N, bool)
    for st in sets.values():
        union |= st['mask']
    U = np.flatnonzero(union)
    pos_in_U = np.full(N, -1, np.int64)
    pos_in_U[U] = np.arange(len(U))
    seed, batch = int(cfg['seed']), int(cfg.get('boot_batch', 32))
    passes = [list(p) for p in (cfg.get('boot_passes') or [list(sets)])]
    missing = [s for s in sets if not any(s in p for p in passes)]
    passes = [[s for s in p if s in sets] for p in passes] + ([missing] if missing else [])
    boot = {s: {} for s in sets}
    worst = 0.
    t1 = time.time()
    for p in passes:
        if not p:
            continue
        blocks = {}
        for s in p:
            st = sets[s]
            V = block_matrix(st['T'], [st['v'][k['name']] for k in st['schemes']])
            S1 = V.sum(axis=0)
            for i, k in enumerate(st['schemes']):           # the sums route at unit counts
                pk = scheme_profiles(S1, i, nv)
                d = float(np.max(np.abs(pk - st['profile'][k['name']])) / np.max(np.abs(st['profile'][k['name']])))
                worst = max(worst, d)
                if not d <= TOL:
                    raise RuntimeError(f"{sample} {s} {k['name']}: sums route differs by {d:.3g}")
            blocks[s] = {'rows': pos_in_U[st['rows']], 'V': V}
        raw = H.joint_bootstrap(len(U), blocks, n_boot, seed, nproc, batch)
        del blocks
        for s in p:
            for i, k in enumerate(sets[s]['schemes']):
                boot[s][k['name']] = scheme_profiles(raw[s], i, nv)
        del raw
    checks['sums_route_max_rel'] = worst
    t_boot = time.time() - t1
    print(f"[ksz-zeroing] {sample}: {n_boot} shared resamples over {len(U)} objects, {len(passes)} passes, "
          f"in {t_boot:.0f} s", flush=True)

    # bootstrap with the means recomputed inside each resample (one stacked_* scheme)
    rc = cfg.get('recompute') or {}
    rec_boot = {}
    t2 = time.time()
    if rc.get('scheme') and rc.get('sets'):
        ks = next((k for k in schemes if k['name'] == rc['scheme']), None)
        if ks is None or ks['ref'] != 'stacked':
            raise ValueError(f"recompute.scheme {rc.get('scheme')} must be a stacked_* scheme of the config")
        blocks, ng = {}, {}
        for s in [s for s in rc['sets'] if s in sets]:     # one block per (set, group): rows of that group only
            st = sets[s]
            lab = st['vel'][ks['name']]['labels']
            G = len(st['vel'][ks['name']]['desc'])
            V = group_values(st['T'], -(vR[st['rows']] - mu_cat) / C)
            unit = {}
            for g in np.unique(lab):
                sel = lab == g
                blocks[(s, int(g))] = {'rows': pos_in_U[st['rows'][sel]], 'V': V[sel]}
                unit[int(g)] = V[sel].sum(axis=0)
            p1 = profiles_recomputed(group_sums(unit, G, nv), G, nv)
            d = float(np.max(np.abs(p1 - st['profile'][ks['name']])) / np.max(np.abs(st['profile'][ks['name']])))
            checks[f'recompute_unit_counts_{s}_max_rel'] = d
            if not d <= TOL:
                raise RuntimeError(f"{sample} {s}: recomputed-means route at unit counts differs by {d:.3g}")
            ng[s] = G
        raw = H.joint_bootstrap(len(U), blocks, n_boot, seed, nproc, batch)
        del blocks
        rec_boot = {s: profiles_recomputed(group_sums({g: x for (s2, g), x in raw.items() if s2 == s}, ng[s], nv),
                                           ng[s], nv) for s in ng}
        del raw
    t_rec = time.time() - t2

    # shuffles
    t3 = time.time()
    shuf = {}
    if n_shuffle:
        Tm = {s: st['T'] for s, st in sets.items()}
        Vm = {s: np.stack([st['v'][k['name']] for k in st['schemes']]) for s, st in sets.items()}
        raw = all_shuffles(Tm, Vm, n_shuffle, int(cfg.get('vshuffle_seed0', 0)), nproc)
        for s, st in sets.items():
            shuf[s] = {k['name']: raw[s][i] for i, k in enumerate(st['schemes'])}
    t_sh = time.time() - t3
    print(f"[ksz-zeroing] {sample}: recomputed-means bootstrap {t_rec:.0f} s, {n_shuffle} shuffles {t_sh:.0f} s",
          flush=True)

    res = {'sample': sample, 'spec': spec, 'schemes': schemes, 'names': names, 'sets': sets, 'boot': boot,
           'rec_boot': rec_boot, 'shuffle': shuf, 'radii': radii, 'outer': outer, 'o6': o6, 'mu_cat': mu_cat,
           'n_boot': n_boot, 'n_shuffle': n_shuffle, 'n_union': len(U), 'checks': checks, 'z_lo': z_lo,
           'z_hi': z_hi, 'tau_per_uK': H.tau_factor(cfg, spec), 'inp_records': inp.get('records', {}),
           'production_cov': inp.get('production_cov'),
           'timing_s': {'bootstrap': t_boot, 'recompute': t_rec, 'shuffles': t_sh}}
    res['tables'] = tables(cfg, res, vR, z, ngc)
    res['timing_s']['total'] = time.time() - t0
    return res


##################################################################################
# Statistics and tables

def leakage(T: np.ndarray, v0: np.ndarray, vk: np.ndarray, labels: np.ndarray, delta: np.ndarray) -> Dict:
    """The decomposition p_k - p_0 = norm_0 L + (norm_k - norm_0)(sum v0 T + L) (module docstring).

    Args:
        T: (n, nv) stacked temperatures. v0, vk: (n,) production and scheme velocities (estimator units).
        labels: (n,) the scheme's group of each object. delta: (G,) group mean minus mu_cat [km/s].

    Returns:
        leak, norm (nv,) and the identity's largest relative deviation from the direct difference.
    """
    G = len(delta)
    Ng = np.bincount(labels, minlength=G).astype(float)
    Tsum = np.zeros((G, T.shape[1]))
    np.add.at(Tsum, labels, T)
    with np.errstate(invalid='ignore'):
        L = np.nansum(np.where(Ng[:, None] > 0, delta[:, None] * Tsum, 0.), axis=0) / C   # sum_g delta_g N_g Tbar_g / c
    norm0 = np.std(v0) / np.sum(v0 ** 2)
    normk = np.std(vk) / np.sum(vk ** 2)
    X0 = T.T @ v0
    p0, pk = J.ksz_estimator(T, v0), J.ksz_estimator(T, vk)
    pred = normk * (X0 + L)
    ident = float(np.max(np.abs(pred - pk)) / np.max(np.abs(pk)))
    return {'leak': norm0 * L, 'norm': (normk - norm0) * (X0 + L), 'delta': pk - p0, 'identity_max_rel': ident}


def tables(cfg: Dict, res: Dict, vR: np.ndarray, z: np.ndarray, ngc: np.ndarray) -> Dict[str, List[Dict]]:
    """summary, profiles, group_means, diagnostics, leakage and recompute rows (module docstring)."""
    import tsz_stack
    sample, sets, boot, o6, nv = res['sample'], res['sets'], res['boot'], res['o6'], len(res['radii'])
    fac, mu_cat, nb = res['tau_per_uK'], res['mu_cat'], res['n_boot']
    refs = list(cfg.get('references') or ['catalogue', 'subset_mean'])
    out = {k: [] for k in ('summary', 'profiles', 'group_means', 'diagnostics', 'leakage', 'recompute')}
    for s, st in sets.items():
        m = st['mask']
        for k in st['schemes']:
            kn = k['name']
            p, B = st['profile'][kn], boot[s][kn]
            cov = np.cov(B, rowvar=False)
            err = np.sqrt(np.diag(cov))
            b6 = B @ o6
            sig = tsz_stack.significance(p, cov, nb)
            row = {'sample': sample, 'set': s, 'scheme': kn, 'definition': describe(k, res['z_lo']),
                   'n_rows_set': int(len(vR) if st['keep'] is None else st['keep'].sum()), 'n_stacked': int(m.sum()),
                   'mean_vR_residual_stacked_km_s': float(np.mean(st['vel'][kn]['vRz'])),
                   'ksz_sum_outer6_uK': float(o6 @ p), 'ksz_sum_outer6_err_boot_uK': float(np.std(b6, ddof=1)),
                   'tau_sum_outer6': float(o6 @ p * fac), 'tau_sum_outer6_err_boot': float(np.std(b6, ddof=1) * fac),
                   'snr_total_boot': sig['snr_total'], 'chi2_boot': sig['chi2'], 'pte_boot': sig['pte']}
            for r in refs:
                if r not in st['profile'] or r == kn:
                    continue
                pr, Br = st['profile'][r], boot[s][r]
                d6 = float(o6 @ (p - pr))
                e6 = float(np.std((B - Br) @ o6, ddof=1))
                W = np.linalg.inv(np.cov(Br, rowvar=False))
                row.update({f'ratio_outer6_vs_{r}': float((o6 @ p) / (o6 @ pr)),
                            f'diff_outer6_vs_{r}_uK': d6, f'diff_outer6_vs_{r}_err_boot_uK': e6,
                            # identical profiles (e.g. cap on a catalogue zeroed per cap): no significance
                            f'diff_outer6_vs_{r}_signif': d6 / e6 if e6 > 1e-10 * abs(o6 @ pr) else np.nan,
                            f'ratio_outer6_vs_{r}_err': e6 / abs(o6 @ pr),
                            f'A_vs_{r}_bootcov': float(pr @ W @ p / (pr @ W @ pr))})
            if s == FULL and res.get('production_cov') is not None:
                W = np.linalg.inv(res['production_cov'])
                pr = st['profile']['catalogue']
                row['A_vs_production_prodcov_all9'] = float(pr @ W @ p / (pr @ W @ pr))
                # its error relative to catalogue's: std over the shared draws of A_b - A_catalogue,b (fixed template)
                Ab = (B - boot[s]['catalogue']) @ (W @ pr) / (pr @ W @ pr)
                row['A_vs_production_prodcov_all9_diff_err'] = float(np.std(Ab, ddof=1))
            if s in res['shuffle']:
                S = res['shuffle'][s][kn]
                sh = H.shuffle_null(p, S, err)
                v = st['v'][kn]
                pred = np.std(v) / np.sum(v ** 2) * len(v) * np.mean(v) * st['T'].mean(axis=0)
                m6 = S @ o6
                # the measured shuffle mean against its exact expectation, every bin (C_shuffle / n, Hartlap)
                ns, nvb = S.shape
                dm = S.mean(axis=0) - pred
                hs = (ns - nvb - 2.) / (ns - 1.) if ns > nvb + 2 else np.nan
                c_mp = float(hs * ns * dm @ np.linalg.solve(np.cov(S, rowvar=False).reshape(nvb, nvb), dm))
                row.update({'shuffle_null_chi2': sh['null_chi2'], 'shuffle_null_pte': sh['null_pte'],
                            'shuffle_mean_vs_pred_chi2': c_mp, 'shuffle_mean_vs_pred_pte': float(chi2_sf(c_mp, nvb)),
                            'shuffle_null_max_mean_over_sigma': sh['null_max_mean_over_sigma'],
                            'shuffle_mean_outer6_uK': float(np.mean(m6)),
                            'shuffle_mean_outer6_err_uK': float(np.std(m6, ddof=1) / np.sqrt(len(m6))),
                            'shuffle_mean_outer6_pred_uK': float(o6 @ pred),
                            'shuffle_mean_outer6_over_sum_err': float(np.mean(m6) / np.std(b6, ddof=1)),
                            'chi2_vs_shuffle': sh['chi2_vs_shuffle'], 'pte_vs_shuffle': sh['pte_vs_shuffle'],
                            'n_shuffle': res['n_shuffle']})
            out['summary'].append(row)
            for j in range(nv):
                pr_row = {'sample': sample, 'set': s, 'scheme': kn, 'R0': res['radii'][j], 'outer6': bool(res['outer'][j]),
                          'profile_uK': p[j], 'err_boot_uK': err[j], 'tau': p[j] * fac, 'err_tau_boot': err[j] * fac}
                for r in refs:
                    if r in st['profile'] and r != kn:
                        dd = B[:, j] - boot[s][r][:, j]
                        pr_row[f'diff_vs_{r}_uK'] = p[j] - st['profile'][r][j]
                        pr_row[f'diff_vs_{r}_err_boot_uK'] = float(np.std(dd, ddof=1))
                if s in res['shuffle']:
                    pr_row['shuffle_mean_uK'] = float(res['shuffle'][s][kn][:, j].mean())
                out['profiles'].append(pr_row)
            # group means of the scheme and the leakage against the production convention
            vel = st['vel'][kn]
            lab = vel['labels']
            Ng = np.bincount(lab, minlength=len(vel['desc']))
            Tg = np.zeros((len(vel['desc']), nv))
            np.add.at(Tg, lab, st['T'])
            for g, (cap, zl, zh) in enumerate(vel['desc']):
                out['group_means'].append({'sample': sample, 'set': s, 'scheme': kn, 'cap': cap, 'z_min': zl,
                                           'z_max': zh, 'n_ref_rows': int(vel['n_ref'][g]),
                                           'mean_vR_km_s': vel['mu'][g], 'delta_vs_mu_cat_km_s': vel['mu'][g] - mu_cat,
                                           'n_stacked': int(Ng[g]),
                                           'Tbar_outer6_sum_uK': float(o6 @ Tg[g] / Ng[g]) if Ng[g] else np.nan})
            if kn != 'catalogue':
                lk = leakage(st['T'], st['v']['catalogue'], st['v'][kn], lab, vel['mu'] - mu_cat)
                if not lk['identity_max_rel'] <= TOL:
                    raise RuntimeError(f"{sample} {s} {kn}: leakage identity off by {lk['identity_max_rel']:.3g}")
                dm = float(o6 @ lk['delta'])
                out['leakage'].append({'sample': sample, 'set': s, 'scheme': kn,
                                       'diff_outer6_measured_uK': dm, 'leak_outer6_pred_uK': float(o6 @ lk['leak']),
                                       'norm_outer6_uK': float(o6 @ lk['norm']),
                                       'leak_over_measured': float(o6 @ lk['leak']) / dm if dm else np.nan,
                                       'diff_outer6_err_boot_uK': row.get('diff_outer6_vs_catalogue_err_boot_uK'),
                                       'max_abs_diff_over_err_boot_bin': float(np.max(
                                           np.abs(lk['delta']) / np.std(boot[s]['catalogue'], axis=0, ddof=1))),
                                       'identity_max_rel': lk['identity_max_rel']})
        # diagnostics per cap x slice (diagnostic_dz from z_lo), production velocities
        dsch = {'name': 'diag', 'cap': True, 'dz': float(cfg.get('diagnostic_dz', 0.1)), 'ref': 'catalogue'}
        lab_all, desc = group_labels(ngc, z, dsch, res['z_lo'], res['z_hi'])
        vRp = vR - mu_cat
        for g, (cap, zl, zh) in enumerate(desc):
            gs = lab_all == g
            ms = gs & m
            row = {'sample': sample, 'set': s, 'cap': cap, 'z_min': zl, 'z_max': zh, 'n_stacked': int(ms.sum()),
                   'n_catalogue_rows': int(gs.sum()),
                   'mean_v_stacked_km_s': float(vRp[ms].mean()) if ms.any() else np.nan,
                   'mean_v_catalogue_rows_km_s': float(vRp[gs].mean()) if gs.any() else np.nan}
            if st['keep'] is not None:
                ks = gs & st['keep']
                row['mean_v_subset_rows_km_s'] = float(vRp[ks].mean()) if ks.any() else np.nan
            Tb = T_mean(st['T'], lab_all[m] == g)
            for j in range(nv):
                row[f'Tbar_R{res["radii"][j]:g}_uK'] = Tb[j]
            row['Tbar_outer6_sum_uK'] = float(o6 @ Tb)
            row['N_vbar_Tbar_outer6_uK_km_s'] = row['n_stacked'] * row['mean_v_stacked_km_s'] * row['Tbar_outer6_sum_uK'] \
                if ms.any() else np.nan
            out['diagnostics'].append(row)
        if s in res['rec_boot']:
            rc = cfg['recompute']['scheme']
            Bf, Br, Bc = boot[s][rc], res['rec_boot'][s], boot[s]['catalogue']
            ef, er = np.std(Bf, axis=0, ddof=1), np.std(Br, axis=0, ddof=1)
            p, pc = st['profile'][rc], st['profile']['catalogue']
            out['recompute'].append({
                'sample': sample, 'set': s, 'scheme': rc, 'ksz_sum_outer6_uK': float(o6 @ p),
                'err_outer6_fixed_means_uK': float(np.std(Bf @ o6, ddof=1)),
                'err_outer6_recomputed_means_uK': float(np.std(Br @ o6, ddof=1)),
                'err_ratio_recomputed_over_fixed_outer6': float(np.std(Br @ o6, ddof=1) / np.std(Bf @ o6, ddof=1)),
                'err_ratio_per_bin_min': float(np.min(er / ef)), 'err_ratio_per_bin_max': float(np.max(er / ef)),
                'mean_boot_shift_outer6_over_err': float((np.mean(Br @ o6) - np.mean(Bf @ o6)) / np.std(Bf @ o6, ddof=1)),
                'diff_outer6_vs_catalogue_uK': float(o6 @ (p - pc)),
                'diff_err_fixed_means_uK': float(np.std((Bf - Bc) @ o6, ddof=1)),
                'diff_err_recomputed_means_uK': float(np.std((Br - Bc) @ o6, ddof=1)),
                'diff_signif_fixed': float(o6 @ (p - pc)) / float(np.std((Bf - Bc) @ o6, ddof=1)),
                'diff_signif_recomputed': float(o6 @ (p - pc)) / float(np.std((Br - Bc) @ o6, ddof=1))})
    return out


def chi2_sf(x: float, dof: int) -> float:
    from scipy import stats
    return float(stats.chi2.sf(x, dof)) if np.isfinite(x) else np.nan


def exact_ints(rows: List[Dict]) -> List[Dict]:
    """Integer (and boolean) values as strings, so that write_table's '.6g' does not round the counts."""
    return [{k: (str(v) if isinstance(v, (bool, np.bool_, int, np.integer)) else v) for k, v in r.items()}
            for r in rows]


def T_mean(T: np.ndarray, sel: np.ndarray) -> np.ndarray:
    return T[sel].mean(axis=0) if sel.any() else np.full(T.shape[1], np.nan)


##################################################################################
# Outputs

def output_dir(cfg: Dict) -> str:
    return (cfg['output'].get('dir') or '{tsz_root}/ksz_zeroing').format(tsz_root=cfg['output']['root'])


NOTE = ("kSZ ksz_uniformweight, the v2 filter (DSigma_lensing), production per-object files (read only); "
        "tsz_ksz_zeroing.py. Schemes: README.md. Errors: shared object bootstrap (group means fixed, as production), "
        "a difference's error from the bootstrap of the difference (same draws); shuffle_null_*: chi2 of the "
        "velocity-shuffle mean against zero with C_shuffle / n (Hartlap); shuffle_mean_outer6_pred: the exact "
        "expectation norm n vbar Tbar; shuffle_mean_vs_pred_chi2/pte: the measured shuffle mean against that "
        "expectation, every bin (C_shuffle / n, Hartlap). ratio_outer6_vs_*_err: the difference's bootstrap error over |reference sum|. "
        "A_vs_*: amplitude with the reference profile as template (inverse covariance of the reference, all bins). "
        "tau = T_kSZ / (r_V T_CMB v_los / c).")


def write_outputs(cfg: Dict, res: Dict, figures: bool = True, subdir: Optional[str] = None) -> List[str]:
    """Tables, npz, README and figures of one sample; with subdir (a preview with fewer resamples), only the
    tables and the npz, under {output.dir}/{subdir}/{sample}."""
    import tsz_stack
    from tsz_pilot_summary import write_table
    root = cfg['output']['root']
    out = output_dir(cfg)
    d = os.path.join(out, subdir, res['sample']) if subdir else os.path.join(out, res['sample'])
    written = []
    notes = {'summary': NOTE, 'profiles': NOTE,
             'group_means': 'Group means of each scheme (mean_vR over the reference rows; delta = mean - mu_cat, the '
                            'whole-catalogue mean); n_stacked and Tbar over the set\'s stacked objects.',
             'diagnostics': 'Per cap x slice (diagnostic_dz from z_lo): production velocities vR - mu_cat [km/s] averaged '
                            'over the stacked objects, the catalogue rows and the selection rows; mean filtered T [uK].',
             'leakage': 'p_k - p_catalogue = leak + norm (identity, checked): leak = norm_0 (1/c) sum_g delta_g N_g Tbar_g '
                        '(mean v x mean T summed over the scheme\'s groups), norm = the normalisation change.',
             'recompute': 'The bootstrap of one stacked_* scheme with its group means recomputed in each resample, '
                          'against the fixed-means bootstrap (same draws).'}
    for name, rows in res['tables'].items():
        if rows:
            write_table(exact_ints(rows), os.path.join(d, name), root, notes[name] + ' ' + ' '.join(CAVEATS))
            written += [os.path.join(d, name + ext) for ext in ('.csv', '.md')]
    sets, names = list(res['sets']), res['names']
    S, K, nv = len(sets), len(names), len(res['radii'])
    prof = np.full((S, K, nv), np.nan)
    err = np.full((S, K, nv), np.nan)
    app = np.zeros((S, K), bool)
    bs = np.full((S, K, res['n_boot'], nv), np.nan, np.float32) if cfg.get('save_samples', True) else None
    sh = np.full((S, K, res['n_shuffle'], nv), np.nan) if res['n_shuffle'] else None
    for i, s in enumerate(sets):
        for j, k in enumerate(names):
            if k in res['sets'][s]['profile']:
                app[i, j] = True
                prof[i, j] = res['sets'][s]['profile'][k]
                err[i, j] = np.std(res['boot'][s][k], axis=0, ddof=1)
                if bs is not None:
                    bs[i, j] = res['boot'][s][k]
                if sh is not None:
                    sh[i, j] = res['shuffle'][s][k]
    arrays = {'R0': res['radii'], 'outer6_bins': res['outer'], 'set_labels': np.array(sets),
              'scheme_labels': np.array(names), 'applicable': app, 'profile_uK': prof, 'err_boot_uK': err,
              'n_stacked': np.array([int(res['sets'][s]['mask'].sum()) for s in sets]),
              'tau_per_uK': np.array(res['tau_per_uK']), 'mu_cat_km_s': np.array(res['mu_cat'])}
    if bs is not None:
        arrays['boot_samples_uK'] = bs
    if sh is not None:
        arrays['shuffle_samples_uK'] = sh
    if res['rec_boot']:
        arrays['recompute_set_labels'] = np.array(list(res['rec_boot']))
        arrays['recompute_boot_samples_uK'] = np.stack(list(res['rec_boot'].values())).astype(np.float32)
    commit, dirty = H.git_state()
    meta = {'sample': res['sample'], 'spec': res['spec'], 'config': cfg, 'schemes': res['schemes'],
            'checks': res['checks'], 'inputs': res['inp_records'], 'n_boot': res['n_boot'], 'seed': cfg['seed'],
            'n_vshuffle': res['n_shuffle'], 'n_union': res['n_union'], 'mu_cat_km_s': res['mu_cat'],
            'git_commit': commit, 'git_dirty': dirty, 'timing_s': res['timing_s'],
            'script': {'path': os.path.abspath(__file__), 'sha256': H.sha256(os.path.abspath(__file__))},
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z', 'what': NOTE}
    p = os.path.join(d, 'ksz_zeroing.npz')
    tsz_stack.save_npz_atomic(p, root, meta=np.array(json.dumps(meta, default=str)), **arrays)
    written.append(p)
    if subdir:
        return written
    tsz_stack.save_text_atomic(os.path.join(out, 'README.md'), root, readme(cfg))
    written.append(os.path.join(out, 'README.md'))
    if figures:
        written += make_figures(cfg, res)
    return written


CAVEATS = [
    "The stacked_* schemes pass the shuffle-mean null by construction (the stacked objects' mean velocity is zero), "
    "so for them that null is not an independent test.",
    "A large significance of a difference between two schemes says that the choice of scheme matters, given a "
    "non-zero mean filtered temperature; it does not say which scheme is right.",
    "For LRG, cap_dz0.1's leakage and normalisation terms are comparable and of opposite sign, so 'the change is "
    "explained by the leakage' applies to BGS only.",
    "The rows left unmatched in the cross-check of the caps against the reference GC column (BGS 5, LRG_z1 3) still "
    "have a cap, from the field-NGC/field-SGC selections (Galactic latitude).",
]


def readme(cfg: Dict) -> str:
    lines = ["# kSZ velocity zeroing: the v2 filter (`DSigma_lensing`)", "",
             "Written by `desi/spec_Y3/tsz_ksz_zeroing.py` (branch `tsz`); config `configs/tsz/ksz_zeroing.yaml`. "
             "Inputs read only: the production per-object files of the v2 filter (`DSigma_lensing_filtmap.txt`, "
             "`_filtmask.txt`), the ThumbStack catalogues (vR column 15, RA, Dec, Z), the selection files "
             "(`field-NGC`/`field-SGC` for the caps, Galactic latitude b > 0 / b < 0; stellar-mass thirds "
             "`mstar-bin{k}of3`; six bins `mstar-pct*`).", "",
             "Estimator: T = std(v) sum v_i T_i / sum v_i^2, v_i = -(vR_i - mu_i)/c, over the stacked objects (point-source "
             "and outlier cuts, ThumbStack.catalogMask); the stacked objects do not depend on the scheme.", "",
             "## Schemes", "", "| scheme | groups | mean over | sets |", "|---|---|---|---|"]
    for s in cfg['schemes']:
        g = ('cap' if s.get('cap') else '') + (f" x dz {s['dz']:g} slices from z_lo" if s.get('dz') else '')
        lines.append(f"| {s['name']} | {g.strip(' x') or 'none (one mean)'} | {s['ref']} rows | {s.get('sets', 'all')} |")
    lines += ["", "`catalogue` is the production convention (the whole catalogue's mean; `catalogue_mean` for a "
              "selection); `subset_mean` is the production masscut convention (the selection's rows). `stacked*`: the "
              "means over the set's stacked objects only. Per-sample extra schemes (`cap_dz0.1_origin0` for BGS: slices "
              "0.0-0.1, ... as the 2026-11-20 scratch check) are listed in each sample's summary.", "",
              "## Statistics", "",
              "- `ksz_sum_outer6`: the sum over the six bins R0 >= 2.875'; tau = T_kSZ / (r_V T_CMB v_los / c) with the "
              "constants of `tsz_ksz_ratio.tau_per_uK` (r_V 0.64 BGS, 0.65 LRG; T_CMB 2.7255 K; v_los 300 km/s).",
              "- Bootstrap: 10,000 object resamples shared by every set and scheme (group means fixed, as production). "
              "`diff_outer6_vs_{ref}`: the scheme minus the reference, its error the bootstrap standard deviation of the "
              "difference (same draws), `_signif` their ratio. `ratio_outer6_vs_{ref}_err` = that error / |reference sum|.",
              "- `recompute`: one stacked_* scheme with its group means recomputed from each resample's objects.",
              "- Shuffles: 200 velocity permutations (ThumbStack's seeds 0..199), the same for every scheme of a set; "
              "`shuffle_null_chi2/pte`: the shuffle mean against zero with C_shuffle / n (Hartlap). "
              "`shuffle_mean_outer6_pred`: its exact expectation norm n vbar Tbar; `shuffle_mean_vs_pred_chi2/pte`: the "
              "measured shuffle mean against that expectation, every bin (the mechanism test of a non-null shuffle mean).",
              "- `leakage`: p_k - p_catalogue = leak + norm, leak = norm_0 (1/c) sum_g delta_g N_g Tbar_g (delta_g the group "
              "mean minus the catalogue mean, N_g and Tbar_g over the stacked objects of the group), an identity checked "
              "to 1e-10.", "- `diagnostics`: per cap x 0.1 slice, N stacked, mean vR - mu_cat over the stacked objects, "
              "the catalogue rows and the selection rows [km/s], mean filtered T per bin [uK].", "",
              "## Caveats", ""] + [f"- {c}" for c in CAVEATS] + ["",
              "## Files", "", "`{sample}/{summary,profiles,group_means,diagnostics,leakage,recompute}.{csv,md}`, "
              "`{sample}/ksz_zeroing.npz` (profiles (set, scheme, bin), bootstrap and shuffle samples, meta JSON), "
              "`figures/ksz_zeroing_{sample}_{profiles,sums,shuffle}.{png,pdf}`.", ""]
    return '\n'.join(lines)


def save_fig(fig, stem: str, root: str, copy_dir: Optional[str]) -> List[str]:
    import tsz_stack
    tsz_stack.check_inside(stem, root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    out = []
    for ext in ('png', 'pdf'):
        tmp = f"{stem}.tmp{os.getpid()}.{ext}"
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=130)
        os.replace(tmp, f"{stem}.{ext}")
        out.append(f"{stem}.{ext}")
        if copy_dir:
            os.makedirs(copy_dir, exist_ok=True)
            dst = os.path.join(copy_dir, os.path.basename(stem) + '.' + ext)
            shutil.copy2(f"{stem}.{ext}", dst)
            out.append(dst)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return out


SHOW = ['catalogue', 'cap', 'cap_dz0.1', 'cap_dz0.05', 'stacked_cap_dz0.1', 'subset_mean', 'subset_cap_dz0.1']


def make_figures(cfg: Dict, res: Dict) -> List[str]:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root, out = cfg['output']['root'], output_dir(cfg)
    copy = cfg['output'].get('figure_copy_dir')
    smp, sets, R, o6 = res['sample'], res['sets'], res['radii'], res['o6']
    stem = lambda what: os.path.join(out, 'figures', f"ksz_zeroing_{smp}_{what}")
    written = []
    # (1) profiles of the full sample and the thirds, ratio to the production convention
    show_sets = [s for s in [FULL, 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3'] if s in sets]
    fig, ax = plt.subplots(2, len(show_sets), figsize=(4.2 * len(show_sets), 6.4), sharex=True, squeeze=False,
                           gridspec_kw={'height_ratios': [2, 1]})
    for j, s in enumerate(show_sets):
        st = sets[s]
        ks = [k for k in SHOW + [n for n in res['names'] if n not in SHOW and n.endswith('origin0')]
              if k in st['profile']]
        pc = st['profile']['catalogue']
        for i, k in enumerate(ks):
            e = np.std(res['boot'][s][k], axis=0, ddof=1)
            x = R + 0.05 * (i - len(ks) / 2)
            ax[0, j].errorbar(x, st['profile'][k], e, fmt='o' if k == 'catalogue' else '.-', ms=3, capsize=2,
                              color='k' if k == 'catalogue' else f'C{i}', lw=0.8, label=k)
            if k != 'catalogue':
                ed = np.std(res['boot'][s][k] - res['boot'][s]['catalogue'], axis=0, ddof=1)
                ax[1, j].errorbar(x, st['profile'][k] / pc, ed / np.abs(pc), fmt='.-', ms=3, capsize=2,
                                  color=f'C{i}', lw=0.8)
        ax[0, j].axhline(0, color='0.6', lw=0.6)
        ax[1, j].axhline(1, color='0.6', lw=0.6)
        ax[0, j].axvspan(cfg.get('outer_r_min', 2.875) - 0.3, R.max() + 0.3, color='0.93', zorder=0)
        ax[0, j].set_title(f"{smp} {s} (N = {int(st['mask'].sum())})", fontsize=9)
        ax[1, j].set_xlabel(r'$R_0$ [arcmin]')
        ax[1, j].set_ylim(0.5, 1.5)
    ax[0, 0].set_ylabel(r'kSZ profile [$\mu$K] (bootstrap)')
    ax[1, 0].set_ylabel('ratio to catalogue\n(error of the difference)')
    ax[0, 0].legend(fontsize=7)
    if len(show_sets) > 1:
        ax[0, -1].legend(fontsize=6)                    # the selections' schemes too
    fig.suptitle(f"kSZ, the v2 filter (DSigma_lensing), {smp}: velocity zeroing schemes", fontsize=10)
    fig.tight_layout()
    written += save_fig(fig, stem('profiles'), root, copy)
    # (2) outer-six sums: ratio to the production convention per set and scheme
    sl = list(sets)
    fig, axx = plt.subplots(1, 1, figsize=(max(6, 1.0 * len(sl) + 2), 4))
    for i, k in enumerate([n for n in res['names'] if n != 'catalogue']):
        xs, ys, es = [], [], []
        for j, s in enumerate(sl):
            if k in sets[s]['profile']:
                r = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == k)
                xs.append(j + 0.06 * (i - len(res['names']) / 2))
                ys.append(r['ratio_outer6_vs_catalogue'])
                es.append(r['ratio_outer6_vs_catalogue_err'])
        axx.errorbar(xs, ys, es, fmt='o', ms=3, capsize=2, color=f'C{i % 10}', label=k)
    axx.axhline(1, color='k', lw=0.6)
    axx.set_xticks(range(len(sl)))
    axx.set_xticklabels(sl, rotation=30, fontsize=7)
    axx.set_ylabel("sum over R0 >= 2.875': scheme / catalogue")
    axx.set_title(f"{smp}: errors from the bootstrap of the difference", fontsize=9)
    axx.legend(fontsize=6, ncol=2)
    fig.tight_layout()
    written += save_fig(fig, stem('sums'), root, copy)
    # (3) shuffle mean (outer six) in units of the bootstrap error of the sum, measured and expected
    if res['n_shuffle']:
        fig, axx = plt.subplots(1, 1, figsize=(max(6, 1.0 * len(sl) + 2), 4))
        for i, k in enumerate(res['names']):
            for j, s in enumerate(sl):
                if k not in sets[s]['profile']:
                    continue
                r = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == k)
                e = r['ksz_sum_outer6_err_boot_uK']
                x = j + 0.06 * (i - len(res['names']) / 2)
                axx.errorbar(x, r['shuffle_mean_outer6_uK'] / e, r['shuffle_mean_outer6_err_uK'] / e, fmt='o', ms=3,
                             capsize=2, color=f'C{i % 10}', label=k if j == 0 else None)
                axx.plot(x, r['shuffle_mean_outer6_pred_uK'] / e, 'x', color=f'C{i % 10}', ms=5)
        axx.axhline(0, color='k', lw=0.6)
        axx.set_xticks(range(len(sl)))
        axx.set_xticklabels(sl, rotation=30, fontsize=7)
        axx.set_ylabel('shuffle mean (outer six) / bootstrap error')
        axx.set_title(f"{smp}: 200 velocity shuffles; x = expected n vbar Tbar", fontsize=9)
        axx.legend(fontsize=6, ncol=2)
        fig.tight_layout()
        written += save_fig(fig, stem('shuffle'), root, copy)
    return written


##################################################################################
# CLI

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--samples', nargs='+', default=None)
    ap.add_argument('--nproc', type=int, default=1)
    ap.add_argument('--n-boot', type=int, default=None, help='override n_boot (timing tests only)')
    ap.add_argument('--n-vshuffle', type=int, default=None, help='override n_vshuffle (timing tests only)')
    ap.add_argument('--no-write', action='store_true', help='compute and print only (timing)')
    ap.add_argument('--preview', action='store_true',
                    help='with --n-boot / --n-vshuffle: tables and npz only, under {output.dir}/preview/ (no figures)')
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    cfg['config_path'] = os.path.realpath(a.path2config)
    samples = a.samples or list(cfg['samples'])
    rc = 0
    for s in samples:
        if s not in cfg['samples']:
            raise SystemExit(f"unknown sample {s}; the config has {list(cfg['samples'])}")
    for s in samples:
        spec = cfg['samples'][s]
        try:
            inp = load_inputs(cfg, s, spec)
            res = analyse(cfg, s, spec, inp, int(a.n_boot or cfg.get('n_boot', 10000)),
                          int(cfg.get('n_vshuffle', 200) if a.n_vshuffle is None else a.n_vshuffle), a.nproc)
            del inp
            for r in res['tables']['summary']:
                if r['set'] in (FULL, 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3'):
                    print(f"[ksz-zeroing] {s} {r['set']:14s} {r['scheme']:20s} sum6 {r['ksz_sum_outer6_uK']:+.5f} "
                          f"+- {r['ksz_sum_outer6_err_boot_uK']:.5f}  ratio {r.get('ratio_outer6_vs_catalogue', 1.):.4f} "
                          f"diff/err {r.get('diff_outer6_vs_catalogue_signif', 0.):+.2f}  shuffle-null pte "
                          f"{r.get('shuffle_null_pte', np.nan):.3g}", flush=True)
            if not a.no_write:
                sub = f"preview/nboot{res['n_boot']}_nshuffle{res['n_shuffle']}" if a.preview else None
                w = write_outputs(cfg, res, subdir=sub)
                print(f"[ksz-zeroing] {s}: wrote {len(w)} files: {os.path.dirname(w[0])}", flush=True)
            print(f"[ksz-zeroing] {s}: timing {json.dumps({k: round(v, 1) for k, v in res['timing_s'].items()})}",
                  flush=True)
        except (RuntimeError, ValueError) as e:
            print(f"[ksz-zeroing] {s} FAILED: {e!r}", file=sys.stderr, flush=True)
            rc = 1
    return rc


if __name__ == '__main__':
    raise SystemExit(main())
