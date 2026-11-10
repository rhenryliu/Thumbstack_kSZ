"""
tsz_stack.py
Offline stacking of per-object tSZ filtering (component B of the tSZ pilot, NOTES/tsz/design.md).

Reads the per-object filtering `.npz` files written by make_tsz_stacks_yaml.py for several maps
filtered on the same catalogue (row aligned), and forms per map and aperture the uniform-weight
mean, with errors from a joint object bootstrap (the same resampled objects for every map, so the
covariance is the joint K x nRAp one) and, optionally, a delete-one jackknife over sky patches.
Then data minus random, and chi2 against zero with the Hartlap factor and S/N per bin and total.

Errors of data minus random. Two are written, labelled: the bootstrap (C_data + C_random, which
assumes independent catalogues) and the jackknife of the difference (leave-one-patch-out samples
of data minus random on the same k-means patches). The jackknife of the difference is the
reference for the null test: both catalogues sit on the same map, so they share its large-scale
noise (CMB, CIB, instrument noise), which the bootstrap sum treats as independent. Every stack
with a jackknife also stores err_ratio_jk_boot, the per-bin ratio of jackknife to bootstrap
errors (decision test T5).

Writes are refused outside output.root (tsz_maps.check_inside); every output path is checked
before anything is written.

Object selection reproduces ThumbStack.catalogMask (thumbstack.py:955-1015) for the pilot: overlap
flag all ones, point-source test abs(filtmask[:, -1]) < 1, no completeness weight, optional Mvir
and Z range cuts (read from the catalogue; ThumbStack's defaults keep everything), and the outlier
cut of thumbstack.py:986-1010 ('thumbstack') or none. With several maps the outlier cut is either
each map's own ('per_map') or the union of the rejected objects ('union').

Estimator. For map k with keep mask m_k over the objects, the profile is
mean_k = sum_j m_kj x_kj / sum_j m_kj. The bootstrap draws N_u objects with replacement from the
N_u objects kept by at least one map, and recomputes exactly this ratio with multiplicity counts
c_j: mean*_k = sum_j c_j m_kj x_kj / sum_j c_j m_kj. When all maps keep the same objects this is the
ordinary bootstrap of a mean; with 'per_map' masks it is the bootstrap of the statistic actually
reported, so profiles and covariance refer to the same samples.

Bootstrap algorithm (exact, not a block bootstrap): resample b uses its own generator
PCG64(SeedSequence(seed, spawn_key=(b,))), draws N_u indices uniformly with replacement and turns
them into counts with np.bincount; a batch of resamples (a fixed partition of 0..n_boot-1, so the
work done for each resample does not depend on nproc) is one matrix product counts (B, N_u) @
values (N_u, K nRAp). Workers are forked processes that share the value matrix copy-on-write.
Resampling pre-summed blocks is not equivalent (it is a block bootstrap) and is not offered.

Run from desi/spec_Y3/ in the rhliu_tSZ environment:
    python tsz_stack.py -p configs/tsz/stack_pilot_LRG_z1.yaml [--nproc P] [--dry-run]
The CLI sets OMP/MKL/OPENBLAS_NUM_THREADS=1 (unless already set) before importing numpy, so that
the forked workers do not oversubscribe the node.
"""
import os
import sys

if __name__ == '__main__':
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

import argparse
import datetime
import json
import multiprocessing as mp
import subprocess
import time
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import optimize, sparse, special, stats
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tsz_maps import check_inside  # noqa: E402

# Columns of the ThumbStack .txt catalogue (catalog.py, Catalog.loadCatalog)
CATALOGUE_COLUMNS = {'ra': 0, 'dec': 1, 'z': 2, 'mvir': 20}
OUTLIER_MODES = ('none', 'thumbstack')
MULTI_MAP_MODES = ('per_map', 'union')


##################################################################################
# Input

def load_filtering(path: str) -> Dict:
    """Load one per-object filtering file written by make_tsz_stacks_yaml.py.

    Args:
        path: Path of a ``{filterType}_filtering.npz``.

    Returns:
        Dict with ``filtmap`` (N, nRAp) float64, ``filtmask`` (N, nRAp), ``RApArcmin`` (nRAp,),
        ``RApEdgesArcmin`` (nRAp + 1,) or None, ``meta`` (dict, empty if absent) and ``N``.

    Raises:
        ValueError: If the shapes are inconsistent, or meta's n_obj differs from the row count.
    """
    with np.load(path, allow_pickle=False) as f:
        out = {'filtmap': np.asarray(f['filtmap'], dtype=np.float64),
               'filtmask': np.asarray(f['filtmask']),
               'RApArcmin': np.asarray(f['RApArcmin'], dtype=np.float64),
               'RApEdgesArcmin': np.asarray(f['RApEdgesArcmin'], dtype=np.float64)
               if 'RApEdgesArcmin' in f.files else None,
               'meta': json.loads(str(f['meta'])) if 'meta' in f.files else {}}
    n, nrap = out['filtmap'].shape
    if out['filtmask'].shape != (n, nrap) or out['RApArcmin'].shape != (nrap,):
        raise ValueError(f"[tsz_stack] inconsistent shapes in {path}")
    n_meta = out['meta'].get('n_obj')
    if n_meta is not None and int(n_meta) != n:
        raise ValueError(f"[tsz_stack] {n} rows in {path}, meta n_obj = {n_meta}")
    out['N'] = n
    return out


def load_maps(paths: Sequence[str], maps_cfg: Optional[Sequence[Dict]] = None,
              filterType: Optional[str] = None) -> Dict:
    """Load the filtering of K row-aligned maps on one catalogue.

    Every file's meta must carry map_unit and filterType (the unit of filtmap depends on both:
    map units for DSigma_lensing and DSigma, map units x sr for diskring).

    Args:
        paths: One ``.npz`` path per map, all on the same catalogue.
        maps_cfg: Optional config entry per map; its 'tag' and 'unit' must equal the file's
            meta map_tag and map_unit (the tag check is skipped if the meta has no map_tag).
        filterType: If given, every file's meta filterType must equal it.

    Returns:
        Dict with ``filtmap`` (K, N, nRAp), ``ps`` (K, N) the last-aperture filtmask,
        ``RApArcmin``, ``RApEdgesArcmin``, ``metas`` (list) and ``N``.

    Raises:
        ValueError: If the maps differ in N or in their radii, if a meta lacks map_unit or
            filterType, or if a tag, unit or filterType differs from the config.
    """
    filtmap, ps, metas = [], [], []
    ref = None
    for i, path in enumerate(paths):
        d = load_filtering(path)
        for mkey in ('map_unit', 'filterType'):
            if mkey not in d['meta']:
                raise ValueError(f"[tsz_stack] {path}: meta has no {mkey}; the unit of filtmap is undefined")
        if filterType is not None and d['meta']['filterType'] != filterType:
            raise ValueError(f"[tsz_stack] {path}: meta filterType = {d['meta']['filterType']!r}, "
                             f"config filterType = {filterType!r}")
        if maps_cfg is not None:
            for key, mkey in (('tag', 'map_tag'), ('unit', 'map_unit')):
                want, got = maps_cfg[i].get(key), d['meta'].get(mkey)
                if want is not None and got is not None and want != got:
                    raise ValueError(f"[tsz_stack] {path}: meta {mkey} = {got!r}, config {key} = {want!r}")
        if ref is None:
            ref = d
        elif d['N'] != ref['N']:
            raise ValueError(f"[tsz_stack] {path} has {d['N']} rows, {paths[0]} has {ref['N']}: "
                             "the maps are not row aligned")
        elif not np.array_equal(d['RApArcmin'], ref['RApArcmin']):
            raise ValueError(f"[tsz_stack] radii of {path} differ from those of {paths[0]}")
        filtmap.append(d['filtmap'])
        ps.append(np.asarray(d['filtmask'][:, -1], dtype=np.float64))
        metas.append(d['meta'])
    return {'filtmap': np.stack(filtmap), 'ps': np.stack(ps), 'RApArcmin': ref['RApArcmin'],
            'RApEdgesArcmin': ref['RApEdgesArcmin'], 'metas': metas, 'N': ref['N']}


def read_catalogue(path: str, columns: Optional[Dict[str, int]] = None) -> Dict[str, np.ndarray]:
    """Read RA, Dec, Z and Mvir from a ThumbStack ``.txt`` catalogue.

    Args:
        path: Catalogue path (whitespace-separated, one row per object, catalog.py's layout).
        columns: Column index per quantity; default CATALOGUE_COLUMNS.

    Returns:
        Dict of float64 arrays keyed 'ra', 'dec', 'z', 'mvir'.
    """
    import pandas as pd
    columns = dict(CATALOGUE_COLUMNS if columns is None else columns)
    names = list(columns)
    idx = [columns[k] for k in names]
    df = pd.read_csv(path, delim_whitespace=True, header=None, usecols=idx, dtype=np.float64,
                     engine='c')
    return {k: df[columns[k]].to_numpy() for k in names}


##################################################################################
# Selection

def outlier_nsigma(n_obj: int) -> float:
    """ThumbStack's outlier threshold in sigmas for a sample of n_obj objects.

    The cut where n_obj * erfc(n / sqrt 2) equals the two-sided 5 sigma PTE (thumbstack.py:986-1005).

    Args:
        n_obj: Number of objects before the cut.

    Returns:
        The threshold n in units of the per-aperture standard deviation.
    """
    f = lambda n: n_obj * special.erfc(n / np.sqrt(2.)) - special.erfc(5. / np.sqrt(2.))
    return optimize.brentq(f, 0., 1.e2)


def object_mask(filtmask_last: np.ndarray, filtmap: np.ndarray, outlier: str = 'thumbstack',
                overlap: Optional[np.ndarray] = None, mvir: Optional[np.ndarray] = None,
                mvir_range: Optional[Sequence[float]] = None, z: Optional[np.ndarray] = None,
                z_range: Optional[Sequence[float]] = None,
                extra: Optional[np.ndarray] = None) -> np.ndarray:
    """Objects kept by ThumbStack.catalogMask for one map (no wComp, extraSelection = 1).

    Args:
        filtmask_last: (N,) masked-pixel count in the largest aperture (filtmask[:, -1]).
        filtmap: (N, nRAp) per-object filter values.
        outlier: 'thumbstack' (the cut of thumbstack.py:986-1010) or 'none'.
        overlap: (N,) overlap flag; None means all ones, as in this fork (loadOverlapFlag).
        mvir, mvir_range: Mvir per object and [min, max]; the cut is skipped if either is None.
        z, z_range: Redshift per object and [min, max]; skipped if either is None.
        extra: (N,) further selection applied before the outlier cut (catalogMask's
            extraSelection).

    Returns:
        (N,) boolean keep mask.
    """
    if outlier not in OUTLIER_MODES:
        raise ValueError(f"[tsz_stack] outlier must be one of {OUTLIER_MODES}, not {outlier!r}")
    mask = np.ones(len(filtmask_last))
    if mvir is not None and mvir_range is not None:
        mask *= (mvir >= mvir_range[0]) * (mvir <= mvir_range[1])
    if z is not None and z_range is not None:
        mask *= (z >= z_range[0]) * (z <= z_range[1])
    if overlap is not None:
        mask *= overlap
    mask *= 1. * (np.abs(filtmask_last) < 1.)
    if extra is not None:
        mask *= extra
    if outlier == 'thumbstack':
        mask = mask.astype(bool)
        n_obj = np.sum(mask)
        if n_obj != 0:
            cut = outlier_nsigma(n_obj)
            sigmas = np.std(filtmap[mask, :], axis=0)
            mask *= np.prod(np.abs(filtmap) <= cut * sigmas[np.newaxis, :], axis=1).astype(bool)
    return mask.astype(bool)


def map_masks(ps: np.ndarray, filtmap: np.ndarray, outlier: str, multi_map: str = 'per_map',
              drop_nonfinite: bool = True, **cuts) -> np.ndarray:
    """Keep masks of K row-aligned maps.

    Args:
        ps: (K, N) last-aperture filtmask per map.
        filtmap: (K, N, nRAp) filter values.
        outlier: 'none' or 'thumbstack'.
        multi_map: 'per_map' (each map's own cut) or 'union' (an object rejected as an outlier in
            any map is dropped from every map; each map's sigma is computed on its own pre-cut
            sample, as in a single-map catalogMask call).
        drop_nonfinite: Drop rows with any non-finite filter value (as an extraSelection, before
            the outlier sigma). False keeps catalogMask's literal behaviour: a NaN row makes the
            'none' mean NaN, and the 'thumbstack' sigma NaN, which rejects every object.
        **cuts: overlap, mvir, mvir_range, z, z_range, passed to object_mask.

    Returns:
        (K, N) boolean masks.
    """
    if multi_map not in MULTI_MAP_MODES:
        raise ValueError(f"[tsz_stack] multi_map must be one of {MULTI_MAP_MODES}, not {multi_map!r}")
    extras = []
    for k in range(len(filtmap)):
        finite = np.isfinite(filtmap[k]).all(axis=1)
        if not finite.all():
            print(f"[tsz_stack] warning: map {k} has {np.sum(~finite)} rows with non-finite values: "
                  + ("dropped" if drop_nonfinite else "kept (the stack will be NaN or empty)"))
        extras.append(finite if drop_nonfinite else None)
    masks = np.stack([object_mask(ps[k], filtmap[k], outlier, extra=extras[k], **cuts)
                      for k in range(len(filtmap))])
    if outlier == 'thumbstack' and multi_map == 'union':
        base = np.stack([object_mask(ps[k], filtmap[k], 'none', extra=extras[k], **cuts)
                         for k in range(len(filtmap))])
        rejected = np.any(base & ~masks, axis=0)
        masks = base & ~rejected[np.newaxis, :]
    return masks


##################################################################################
# Mean, bootstrap, jackknife

def masked_values(filtmap: np.ndarray, masks: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Value and weight matrices over the objects kept by at least one map.

    Args:
        filtmap: (K, N, nRAp).
        masks: (K, N) boolean.

    Returns:
        X (N_u, K nRAp) with masked entries set to zero, W (N_u, K) 0/1 weights, and the indices
        (N_u,) of the kept objects in the catalogue.
    """
    K, N, nrap = filtmap.shape
    idx = np.flatnonzero(masks.any(axis=0))
    W = np.ascontiguousarray(masks[:, idx].T, dtype=np.float64)
    X = np.where(masks[:, idx, None], filtmap[:, idx, :], 0.)
    X = np.ascontiguousarray(X.transpose(1, 0, 2).reshape(len(idx), K * nrap))
    return X, W, idx


def ratio_means(num: np.ndarray, den: np.ndarray, nrap: int) -> np.ndarray:
    """Means from weighted sums: num (..., K nRAp) / den (..., K) -> (..., K, nRAp)."""
    shape = num.shape[:-1] + (den.shape[-1], nrap)
    with np.errstate(invalid='ignore', divide='ignore'):
        return num.reshape(shape) / den[..., None]


_SHARED = {}


def _boot_batch(task: Tuple[int, int]) -> Tuple[int, np.ndarray, np.ndarray]:
    """Weighted sums of resamples start..stop-1 (see the module docstring)."""
    start, stop = task
    X, W, seed = _SHARED['X'], _SHARED['W'], _SHARED['seed']
    n = X.shape[0]
    counts = np.empty((stop - start, n))
    for i, b in enumerate(range(start, stop)):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed, spawn_key=(b,))))
        counts[i] = np.bincount(rng.integers(0, n, size=n), minlength=n)
    return start, counts @ X, counts @ W


def bootstrap(X: np.ndarray, W: np.ndarray, n_boot: int, seed: int, nproc: int = 1,
              batch: int = 8) -> np.ndarray:
    """Joint object bootstrap of the masked means of K maps.

    Args:
        X: (N_u, K nRAp) masked values (masked_values).
        W: (N_u, K) 0/1 weights.
        n_boot: Number of resamples.
        seed: Base seed; resample b uses SeedSequence(seed, spawn_key=(b,)).
        nproc: Worker processes (forked); 1 runs in this process.
        batch: Resamples per matrix product. The partition depends only on n_boot and batch, so
            the result is identical for any nproc.

    Returns:
        (n_boot, K, nRAp) resampled means.
    """
    nrap = X.shape[1] // W.shape[1]
    tasks = [(s, min(s + batch, n_boot)) for s in range(0, n_boot, batch)]
    num = np.empty((n_boot, X.shape[1]))
    den = np.empty((n_boot, W.shape[1]))
    _SHARED.update(X=X, W=W, seed=int(seed))
    try:
        if nproc <= 1:
            results = map(_boot_batch, tasks)
            for start, s_num, s_den in results:
                num[start:start + len(s_num)], den[start:start + len(s_num)] = s_num, s_den
        else:
            with mp.get_context('fork').Pool(nproc) as pool:
                for start, s_num, s_den in pool.imap_unordered(_boot_batch, tasks):
                    num[start:start + len(s_num)], den[start:start + len(s_num)] = s_num, s_den
    finally:
        _SHARED.clear()
    return ratio_means(num, den, nrap)


def kmeans_patches(ra: np.ndarray, dec: np.ndarray, n_patch: int, seed: int = 0,
                   n_iter: int = 50, n_sample: int = 200000,
                   centres: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Sky patches by k-means on unit vectors (plain numpy, deterministic for a seed).

    Args:
        ra, dec: Positions [deg].
        n_patch: Number of patches.
        seed: Seed of the subsample and of the k-means++ initialisation.
        n_iter: Lloyd iterations on the subsample.
        n_sample: Size of the subsample the centres are fitted on.
        centres: (n_patch, 3) centres to assign to instead of fitting (e.g. the data's centres
            for the random positions, so both use the same patches).

    Returns:
        Labels (N,) in 0..n_patch-1 and the centres (n_patch, 3).
    """
    v = _unit_vectors(ra, dec)
    if centres is None:
        rng = np.random.default_rng(seed)
        sub = v[rng.choice(len(v), size=min(n_sample, len(v)), replace=False)]
        centres = np.empty((n_patch, 3))
        centres[0] = sub[rng.integers(len(sub))]
        d2 = np.sum((sub - centres[0])**2, axis=1)
        for i in range(1, n_patch):
            centres[i] = sub[rng.choice(len(sub), p=d2 / d2.sum())]
            d2 = np.minimum(d2, np.sum((sub - centres[i])**2, axis=1))
        for _ in range(n_iter):
            lab = _assign(sub, centres)
            for i in range(n_patch):
                sel = lab == i
                if np.any(sel):
                    c = sub[sel].sum(axis=0)
                    centres[i] = c / np.linalg.norm(c)
    return _assign(v, centres), centres


def healpix_patches(ra: np.ndarray, dec: np.ndarray, nside: int) -> np.ndarray:
    """Sky patches as HEALPix cells (needs healpy); labels are renumbered 0..P-1.

    Args:
        ra, dec: Positions [deg].
        nside: HEALPix nside of the cells.

    Returns:
        Labels (N,).
    """
    import healpy as hp
    pix = hp.ang2pix(nside, ra, dec, lonlat=True)
    return np.unique(pix, return_inverse=True)[1]


def _unit_vectors(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def _assign(v, centres, chunk=200000):
    lab = np.empty(len(v), dtype=np.int64)
    for s in range(0, len(v), chunk):
        lab[s:s + chunk] = np.argmax(v[s:s + chunk] @ centres.T, axis=1)
    return lab


def jackknife(X: np.ndarray, W: np.ndarray, labels: np.ndarray, n_patch: int) -> np.ndarray:
    """Delete-one jackknife over sky patches of the masked means.

    Args:
        X: (N_u, K nRAp) masked values.
        W: (N_u, K) weights.
        labels: (N_u,) patch of each object, in 0..n_patch-1.
        n_patch: Number of patches.

    Returns:
        (n_patch, K, nRAp) leave-one-patch-out means.
    """
    nrap = X.shape[1] // W.shape[1]
    onehot = sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))),
                               shape=(n_patch, len(labels)))
    s_num, s_den = onehot @ X, onehot @ W
    return ratio_means(X.sum(axis=0) - s_num, W.sum(axis=0) - s_den, nrap)


def jackknife_covariance(samples: np.ndarray) -> np.ndarray:
    """(n-1)/n sum (theta_i - mean)(theta_i - mean)^T of flattened jackknife samples."""
    s = samples.reshape(len(samples), -1)
    d = s - s.mean(axis=0)
    return (len(s) - 1.) / len(s) * d.T @ d


def sample_covariance(samples: np.ndarray) -> np.ndarray:
    """Unbiased (ddof = 1) covariance of flattened bootstrap samples."""
    return np.atleast_2d(np.cov(samples.reshape(len(samples), -1), rowvar=False))


##################################################################################
# Significance

def hartlap(n_samples: Optional[int], p: int) -> float:
    """Hartlap factor (n - p - 2) / (n - 1) for an inverse covariance; 1 if n_samples is None.

    Raises:
        ValueError: If n_samples <= p + 2.
    """
    if n_samples is None:
        return 1.
    if n_samples <= p + 2:
        raise ValueError(f"[tsz_stack] {n_samples} samples are too few for a {p}-dim inverse covariance")
    return (n_samples - p - 2.) / (n_samples - 1.)


def significance(d: np.ndarray, cov: np.ndarray, n_samples: Optional[int]) -> Dict:
    """chi2 against zero with the Hartlap factor, S/N per bin and total.

    Args:
        d: (p,) data vector.
        cov: (p, p) covariance.
        n_samples: Samples the covariance was estimated from (None: no Hartlap factor).

    Returns:
        Dict with chi2, dof, pte, snr_bin (d / sigma), snr_total = sqrt(chi2) and
        snr_excess = sqrt(max(chi2 - dof, 0)), and the Hartlap factor used.
    """
    d = np.asarray(d, dtype=np.float64).ravel()
    try:
        h = hartlap(n_samples, len(d))
    except ValueError as e:
        print(f"{e}: chi2 set to nan")
        h = np.nan
    chi2 = float(h * d @ np.linalg.solve(cov, d))
    return {'chi2': chi2, 'dof': len(d), 'pte': float(stats.chi2.sf(chi2, len(d))),
            'snr_bin': d / np.sqrt(np.diag(cov)), 'snr_total': float(np.sqrt(chi2)) if chi2 >= 0 else np.nan,
            'snr_excess': float(np.sqrt(max(chi2 - len(d), 0.))) if np.isfinite(chi2) else np.nan,
            'hartlap': h}


##################################################################################
# Config and paths

def _fmt(template: str, **kw) -> str:
    return os.path.expandvars(template).format(**kw)


def resolve(cfg: Dict) -> Dict:
    """Resolve every input and output path of a stack config (no file is read).

    Args:
        cfg: The parsed YAML (see configs/tsz/stack_pilot_LRG_z1.yaml).

    Returns:
        Dict with the tag lists and, per (cat_name, positions), the input paths per map and the
        catalogue path, plus the output paths per (cat_name, positions, outlier label) and per
        difference.
    """
    d, p = cfg['data'], cfg['paths']
    tags = [m['tag'] for m in cfg['maps']]
    common = dict(tsz_root=p['tsz_root'], filterType=d['filterType'], mask_tag=d['mask_tag'],
                  field=d['field'], filter_cut=d['filter_cut'], stack_tag=cfg['stack_tag'])
    out_dir = _fmt(p['output_dir'], **common)
    labels = outlier_labels(cfg)
    res = {'tags': tags, 'out_dir': out_dir, 'outlier_labels': labels, 'inputs': {},
           'catalogues': {}, 'outputs': {}, 'differences': {}}
    cat_templates = d.get('catalogue') or {}
    for cat_name in d['cat_names']:
        for pos in d['positions']:
            key = (cat_name, pos)
            res['inputs'][key] = [_fmt(p['filtering_template'], map_tag=t, positions=pos,
                                       cat_name=cat_name, **common) for t in tags]
            tmpl = cat_templates.get(pos)
            res['catalogues'][key] = None if tmpl is None else _fmt(tmpl, cat_name=cat_name,
                                                                    positions=pos, **common)
            for lab in labels:
                stem = os.path.join(out_dir, f"{cat_name}_{pos}_{lab}")
                res['outputs'][key + (lab,)] = {'npz': stem + '.npz',
                                                'csv': [f"{stem}_{t}.csv" for t in tags]}
        for pair in d.get('differences', []):
            for lab in labels:
                stem = os.path.join(out_dir, f"{cat_name}_{pair[0]}-minus-{pair[1]}_{lab}")
                res['differences'][(cat_name, pair[0], pair[1], lab)] = {
                    'npz': stem + '.npz', 'csv': [f"{stem}_{t}.csv" for t in tags]}
    return res


def outlier_labels(cfg: Dict) -> List[str]:
    """Output labels of the selection variants: 'none' and 'thumbstack-{multi_map}'."""
    sel = cfg.get('selection', {})
    labels = []
    for o in sel.get('outlier', ['none', 'thumbstack']):
        if o == 'none':
            labels.append('none')
        else:
            labels += [f"{o}-{mm}" for mm in sel.get('multi_map', ['per_map'])]
    return labels


def _parse_label(label: str) -> Tuple[str, str]:
    return ('none', 'per_map') if label == 'none' else tuple(label.split('-', 1))


##################################################################################
# Output

def output_root(cfg: Dict) -> str:
    """The directory every output must lie strictly inside (config key output.root).

    Raises:
        ValueError: If the key is missing.
    """
    root = (cfg.get('output') or {}).get('root')
    if not root:
        raise ValueError("[tsz_stack] the config needs output.root: writes are refused outside it")
    return os.path.expandvars(root)


def check_outputs(res: Dict, root: str) -> None:
    """Check every output path of resolve() against root before anything is written."""
    for out in list(res['outputs'].values()) + list(res['differences'].values()):
        for path in [out['npz']] + out['csv']:
            check_inside(path, root)


def save_npz_atomic(path: str, root: str, **arrays) -> None:
    """Write an .npz to a temporary file in the same directory, then os.replace it.

    Raises:
        ValueError: If path is not strictly inside root (nothing is written).
    """
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path[:-4] + f".tmp{os.getpid()}.npz"
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


def save_text_atomic(path: str, root: str, text: str) -> None:
    """Write a text file to a temporary path in the same directory, then os.replace it.

    Raises:
        ValueError: If path is not strictly inside root (nothing is written).
    """
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + f".tmp{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def profile_csv(radii: np.ndarray, mean: np.ndarray, err_boot: np.ndarray,
                err_jk: Optional[np.ndarray], snr: np.ndarray) -> str:
    """CSV text of one map's profile."""
    cols = ['RApArcmin', 'mean', 'err_boot'] + (['err_jk'] if err_jk is not None else []) + ['snr_boot']
    rows = [','.join(cols)]
    for i in range(len(radii)):
        vals = [radii[i], mean[i], err_boot[i]] + ([err_jk[i]] if err_jk is not None else []) + [snr[i]]
        rows.append(','.join(f"{v:.10e}" for v in vals))
    return '\n'.join(rows) + '\n'


def _git_commit() -> str:
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        return subprocess.check_output(['git', '-C', here, 'rev-parse', 'HEAD'],
                                       stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return 'unknown'


def _sig_arrays(profile, cov, n_samples, nrap, suffix):
    """Per-map significance arrays named {quantity}_{suffix}."""
    sig = []
    for k in range(len(profile)):
        sl = slice(k * nrap, (k + 1) * nrap)
        sig.append(significance(profile[k], cov[sl, sl], n_samples))
    out = {f"{q}_{suffix}": np.array([s[q] for s in sig])
           for q in ('chi2', 'pte', 'snr_bin', 'snr_total', 'snr_excess')}
    out[f"hartlap_{suffix}"] = sig[0]['hartlap']
    return out


def _error_arrays(profile, cov_b, cov_j, n_boot, n_patch, nrap):
    """Covariances, significances and the per-bin jackknife / bootstrap error ratio."""
    arr = {'profile': profile, 'cov_boot': cov_b}
    arr.update(_sig_arrays(profile, cov_b, n_boot, nrap, 'boot'))
    if cov_j is not None:
        arr['cov_jk'] = cov_j
        arr.update(_sig_arrays(profile, cov_j, n_patch, nrap, 'jk'))
        arr['err_ratio_jk_boot'] = np.sqrt(np.diag(cov_j) / np.diag(cov_b)).reshape(profile.shape)
    return arr


def _write_result(paths, arrays, radii, tags, meta, root):
    nrap = len(radii)
    for k, t in enumerate(tags):
        sl = slice(k * nrap, (k + 1) * nrap)
        err_b = np.sqrt(np.diag(arrays['cov_boot'])[sl])
        err_j = np.sqrt(np.diag(arrays['cov_jk'])[sl]) if 'cov_jk' in arrays else None
        save_text_atomic(paths['csv'][k], root, profile_csv(radii, arrays['profile'][k], err_b, err_j,
                                                            arrays['snr_bin_boot'][k]))
    save_npz_atomic(paths['npz'], root, meta=np.array(json.dumps(meta)), **arrays)


##################################################################################
# Driver

def run(cfg: Dict, nproc: Optional[int] = None, dry_run: bool = False) -> Dict:
    """Stack every (catalogue, positions, selection) of a config and write the outputs.

    Every output path is checked against output.root before anything is written. A positions
    entry whose inputs are missing is reported and skipped (with every difference that needs it);
    the others are still written, and the missing keys are returned in res['missing'].

    Args:
        cfg: Parsed stack config.
        nproc: Bootstrap workers; overrides errors.nproc.
        dry_run: Print every input and output path and return without reading anything.

    Returns:
        The resolved paths (resolve), plus 'missing': list of (cat_name, positions) skipped.
    """
    res = resolve(cfg)
    root = output_root(cfg)
    check_outputs(res, root)
    res['missing'] = []
    if dry_run:
        print(f"[tsz_stack] stack_tag {cfg['stack_tag']}, maps {res['tags']}, output root {root}")
        for key, paths in res['inputs'].items():
            print(f"[tsz_stack] inputs {key[0]} / {key[1]}:")
            for path in paths:
                print(f"    {path}{'' if os.path.exists(path) else '   (missing)'}")
            print(f"    catalogue: {res['catalogues'][key]}")
        for key, out in list(res['outputs'].items()) + list(res['differences'].items()):
            print(f"[tsz_stack] output {' / '.join(key)}:")
            for path in [out['npz']] + out['csv']:
                print(f"    {path}")
        return res

    d, sel, err = cfg['data'], cfg.get('selection', {}), cfg.get('errors', {})
    filterType = d['filterType']
    nproc = int(nproc if nproc is not None else err.get('nproc', 1))
    n_boot, seed, batch = int(err['n_boot']), int(err['seed']), int(err.get('boot_batch', 8))
    jk_cfg = err.get('jackknife') or {}
    do_jk = bool(jk_cfg.get('enabled', False))
    n_patch = int(jk_cfg.get('n_patch', 0)) if do_jk else None
    cat_cols = d.get('catalogue_columns', CATALOGUE_COLUMNS)
    drop_nonfinite = bool(sel.get('drop_nonfinite', True))
    tags, metas_maps = res['tags'], cfg['maps']
    commit = _git_commit()
    jk_samples, profiles, centres = {}, {}, {}
    radii = None

    for cat_name in d['cat_names']:
        for pos in d['positions']:
            key = (cat_name, pos)
            absent = [p for p in res['inputs'][key] if not os.path.exists(p)]
            if absent:
                print(f"[tsz_stack] error: {len(absent)} inputs missing for {cat_name}/{pos}, "
                      f"skipped (and its differences): {absent}")
                res['missing'].append(key)
                continue
            t0 = time.time()
            m = load_maps(res['inputs'][key], metas_maps, filterType)
            n_nonfinite = [int(np.sum(~np.isfinite(fm).all(axis=1))) for fm in m['filtmap']]
            radii, nrap = m['RApArcmin'], len(m['RApArcmin'])
            cat_path = res['catalogues'][key] or m['metas'][0].get('catalogue_file')
            cat = None
            if cat_path is not None and (do_jk or sel.get('mvir_range') is not None
                                         or sel.get('z_range') is not None):
                cat = read_catalogue(cat_path, cat_cols)
                if len(cat['ra']) != m['N']:
                    raise ValueError(f"[tsz_stack] {len(cat['ra'])} rows in {cat_path}, "
                                     f"{m['N']} in the filtering")
            if do_jk and cat is None:
                raise ValueError(f"[tsz_stack] the jackknife needs a catalogue for {key}")
            cuts = {}
            if cat is not None:
                cuts = dict(mvir=cat['mvir'] if 'mvir' in cat else None, mvir_range=sel.get('mvir_range'),
                            z=cat['z'] if 'z' in cat else None, z_range=sel.get('z_range'))
            print(f"[tsz_stack] {cat_name}/{pos}: N = {m['N']}, K = {len(tags)} maps, "
                  f"loaded in {time.time() - t0:.1f} s")
            for lab in res['outlier_labels']:
                outlier, multi = _parse_label(lab)
                masks = map_masks(m['ps'], m['filtmap'], outlier, multi,
                                  drop_nonfinite=drop_nonfinite, **cuts)
                X, W, idx = masked_values(m['filtmap'], masks)
                profile = ratio_means(X.sum(axis=0), W.sum(axis=0), nrap)
                t1 = time.time()
                boot = bootstrap(X, W, n_boot, seed, nproc=nproc, batch=batch)
                t_boot = time.time() - t1
                jk = None
                if do_jk:
                    ra, dec = cat['ra'][idx], cat['dec'][idx]
                    if jk_cfg.get('method', 'kmeans') == 'healpix':
                        if pos != d['positions'][0]:
                            raise ValueError("[tsz_stack] healpix patches cannot be matched across "
                                             "positions; use method kmeans")
                        lab_p = healpix_patches(ra, dec, int(jk_cfg['nside']))
                        n_patch = int(lab_p.max()) + 1
                    else:
                        ckey = (cat_name, lab)
                        lab_p, centres[ckey] = kmeans_patches(
                            ra, dec, n_patch, seed=int(jk_cfg.get('seed', 0)),
                            n_iter=int(jk_cfg.get('n_iter', 50)),
                            n_sample=int(jk_cfg.get('n_sample', 200000)),
                            centres=centres.get(ckey))
                    jk = jackknife(X, W, lab_p, n_patch)
                    jk_samples[key + (lab,)] = jk
                arrays = _error_arrays(profile, sample_covariance(boot),
                                       None if jk is None else jackknife_covariance(jk),
                                       n_boot, n_patch, nrap)
                arrays.update(counts=W.sum(axis=0), n_union=len(idx), RApArcmin=radii,
                              filterType=np.array(filterType), map_tags=np.array(tags),
                              map_units=np.array([x['map_unit'] for x in m['metas']]),
                              map_routes=np.array([mm.get('route', '') for mm in metas_maps]),
                              map_bands=np.array([mm.get('band', '') for mm in metas_maps]))
                if m['RApEdgesArcmin'] is not None:
                    arrays['RApEdgesArcmin'] = m['RApEdgesArcmin']
                if err.get('save_samples', True):
                    arrays['boot_samples'] = boot
                profiles[key + (lab,)] = (profile, boot)
                meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'positions': pos,
                        'filterType': filterType, 'map_units': [x['map_unit'] for x in m['metas']],
                        'outlier': outlier, 'multi_map': multi, 'n_boot': n_boot, 'seed': seed,
                        'boot_batch': batch, 'nproc': nproc, 'jackknife': jk_cfg if do_jk else None,
                        'n_patch': n_patch, 'inputs': res['inputs'][key], 'catalogue': cat_path,
                        'cuts_applied': {k: v is not None for k, v in cuts.items()},
                        'drop_nonfinite': drop_nonfinite, 'n_nonfinite_rows': n_nonfinite,
                        'maps': metas_maps, 'input_meta': m['metas'], 'git_commit': commit,
                        'timestamp': datetime.datetime.utcnow().isoformat() + 'Z',
                        'bootstrap_seconds': t_boot, 'config': cfg}
                _write_result(res['outputs'][key + (lab,)], arrays, radii, tags, meta, root)
                print(f"[tsz_stack] {cat_name}/{pos}/{lab}: counts {W.sum(axis=0).astype(int).tolist()}, "
                      f"bootstrap {n_boot} x {X.shape} in {t_boot:.1f} s with {nproc} processes; "
                      f"snr_total {np.round(arrays['snr_total_boot'], 2).tolist()}")

    for (cat_name, pa, pb, lab), out in res['differences'].items():
        if (cat_name, pa) in res['missing'] or (cat_name, pb) in res['missing']:
            print(f"[tsz_stack] {cat_name} {pa} - {pb} / {lab}: not written (inputs missing)")
            continue
        (prof_a, boot_a), (prof_b, boot_b) = profiles[(cat_name, pa, lab)], profiles[(cat_name, pb, lab)]
        nrap = prof_a.shape[1]
        diff = prof_a - prof_b
        # bootstrap: independent catalogues, the covariances add (ignores the shared map noise)
        cov_b = sample_covariance(boot_a) + sample_covariance(boot_b)
        cov_j = None
        if do_jk and (cat_name, pa, lab) in jk_samples and jk_cfg.get('method', 'kmeans') == 'kmeans':
            # same patches (the first positions' k-means centres) for both: difference of samples.
            # The reference error for the null: both catalogues share the map's large-scale noise.
            cov_j = jackknife_covariance(jk_samples[(cat_name, pa, lab)] - jk_samples[(cat_name, pb, lab)])
        arrays = _error_arrays(diff, cov_b, cov_j, n_boot, n_patch, nrap)
        arrays.update(RApArcmin=radii, map_tags=np.array(tags), filterType=np.array(filterType))
        meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'minuend': pa, 'subtrahend': pb,
                'selection': lab, 'filterType': filterType, 'n_boot': n_boot, 'n_patch': n_patch,
                'covariance': {'boot': 'C_data + C_random (assumes independent catalogues)',
                               'jk': 'jackknife of the difference on shared patches; the reference '
                                     'for the null (both catalogues share the map noise)'},
                'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        _write_result(out, arrays, radii, tags, meta, root)
        print(f"[tsz_stack] {cat_name} {pa} - {pb} / {lab}: chi2 boot {np.round(arrays['chi2_boot'], 2).tolist()}"
              + (f", jk {np.round(arrays['chi2_jk'], 2).tolist()}" if 'chi2_jk' in arrays else '')
              + f" for {nrap} dof")
    if res['missing']:
        print(f"[tsz_stack] error: inputs missing for {res['missing']}; those stacks and their "
              "differences were not written")
    return res


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--config', required=True, help='stack YAML (configs/tsz/stack_*.yaml)')
    parser.add_argument('--nproc', type=int, default=None, help='bootstrap worker processes')
    parser.add_argument('--dry-run', action='store_true', help='print input and output paths and exit')
    args = parser.parse_args(argv)
    with open(args.config) as f:
        cfg = yaml.safe_load(f)
    res = run(cfg, nproc=args.nproc, dry_run=args.dry_run)
    if res['missing'] and not args.dry_run:
        sys.exit(1)


if __name__ == '__main__':
    main()
