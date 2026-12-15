#!/usr/bin/env python
"""Clean-room reproduction of the headline tSZ and kSZ numbers of the central-hole v2 filter comparison.

Clean-room rule. This script recomputes a few headline numbers of `$TSZ/hole/compare/` (and one row of
`$TSZ/ymap_family/`) from the per-object filtering files, with code written from scratch. It imports only numpy,
scipy, pandas and standard-library modules (json, argparse, ...); it imports NO module of the repository (no `tsz_stack`,
`tsz_hole_compare`, `tsz_hole_ksz`, `thumbstack`, ...). What the pipeline computes was taken from documentation only:
the module docstrings of `desi/spec_Y3/tsz_stack.py` and `desi/spec_Y3/tsz_hole_ksz.py`, the YAML configs
`configs/tsz/stack_more_randoms_LRG_z1.yaml`, `configs/tsz/hole_stack_LRG_z1_1.96.yaml`, `configs/tsz/hole_ksz_LRG.yaml`,
`$TSZ/hole/compare/README.md`, `$TSZ/ymap_family/README.md`, `docs/tsz_hole_filter_results.md` (sections 2-4) and the
reading summary `ThumbStack_kSZ/docs/tsz_project_summary.md` (sections 2-4.7, 5.3). The catalogue column layout
(0 RA deg, 1 DEC deg, 2 Z, 15 vR km/s, > 0 away from us) is not in any docstring or doc: it comes from the inline
comments of `Catalog.writeCatalog` in `catalog.py` (catalogue I/O, not stacking or estimator code). A mismatch with the
pipeline is reported, never tuned away.

Inputs (per sample, e.g. DESIY3_LRG_z1; every file read is listed with realpath, size and mtime in run.json):
- tSZ per-object filtering, `$TSZ/spec_Y3_{filter}/{map}/kszmask/{data,random-s1,random-s2}/
  full_no_src_with_cluster_mask/{cat}/{filter}_filtering.npz`, filters `DSigma_lensing` (the v2 filter),
  `DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`; maps `nilc-fid`, `nilc-cib_b1.6_T24.0`.
- kSZ: the v2 filter from the production text files `ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing/
  full_no_src_with_cluster_mask_zeroV/{cat}/DSigma_lensing_filtmap.txt` / `_filtmask.txt` (read only), checked against
  `DSigma_lensing_ksz_uniformweight_measured.txt`; the hole filters from the hILC filtering
  `$TSZ/spec_Y3_{hole filter}/hilc-fullres-tt-17000/kszmask/data/.../{hole filter}_filtering.npz`.
- Positions: the data catalogue `desi/spec_Y3/LRG_catalogues_zeroV/{cat}/catalog_full_no_src_with_cluster_mask.txt`
  (columns 0, 1, 15) and the random catalogues `$TSZ/catalogues/random-s{1,2}/{cat}/catalog_full_...txt` (columns 0, 1).
- Pipeline values compared against: `$TSZ/hole/compare/{data_sums,retained_data,data_tau}.csv` and
  `$TSZ/ymap_family/ymap_family.csv`.

Choices made (the ambiguities, listed with their effect in ambiguities.csv):
- Objects: the point-source test abs(filtmask[:, -1]) < 1 of each file, rows with a non-finite value in a used bin
  dropped; no outlier cut for the tSZ (`outlier: [none]` in the stack configs). Random sets the same, with their own
  filtmask. The kSZ adds the outlier cut of the tsz_hole_ksz.py docstring: n_sigma from
  N erfc(n_sigma / sqrt 2) = erfc(5 / sqrt 2) over the objects passing the point-source test, an object kept if
  |T| <= n_sigma std(T) in every used bin (alternative |T - mean(T)|, run).
- tSZ estimator: uniform mean over the kept objects per bin; the random term is ONE pooled mean over the concatenation
  random-s1 + random-s2 (alternative: the plain average of the two set means, run); data minus random; summed over the
  bins with R0 >= 2.875' (six bins, valid for both holes).
- kSZ estimator: v = -(vR - mu) / 3e5 with mu the mean vR over ALL catalogue rows (alternative: over the stacked
  objects, run); profile = std(v) sum v T / sum v^2 over the stacked objects (std with ddof 0; ddof 1 run);
  tau = T_kSZ / (r_V T_CMB v_los / c), r_V = 0.65, T_CMB = 2.7255 K, v_los = 300 km/s, c = 299792.458 km/s.
- Errors: delete-one jackknife over my own k-means patches (100 patches on the unit vectors of the stacked data
  objects; scipy kmeans2 '++' on a 200,000-object subsample, seed 20261214; every data and random row assigned to the
  nearest centre); variance (n-1)/n sum, no Hartlap factor; ratios (fractions kept, map over map, keV) jackknifed
  on the same patches, so correlations are included, both linearised (delta method with the jackknife covariance of
  numerator and denominator: the pipeline's `fraction_err_joint` and the map-over-map error of ymap_family) and
  directly as ratios (the pipeline's `fraction_err_jk_direct`); each is compared with its pipeline counterpart. Nine more patchings (seeds 20261215-20261223,
  `--n-patchings 10`) are run alongside; the error rows give the min / mean / max of clean room / pipeline over all
  ten, the spread from the choice of patches. The verdict uses the primary patching. In the kSZ jackknife the
  stacked mask and mu are fixed, std(v) and the sums recomputed (as the docstring says).
- Diagnostic, not independent (`--pipeline-centres`): one more patching on the pipeline's own k-means centres
  (`$TSZ/hole/compare/joint_jk/{sample}.npz`, `centres`, unit vectors; every row assigned to the nearest centre). It
  tests whether my error arithmetic gives the pipeline's errors on the same patches; rows of kind `diagnostic`.
- keV: 510.99895 keV * sum(y) / sum(tau), fiducial map; the summary propagates the two errors as independent, and so
  does the comparison row here; the joint jackknife of the ratio (same patches for y and tau) is reported beside it.

Verdicts: a central value (and a `diagnostic` error on the pipeline's patches) agrees if |relative difference| <= 1e-4
(the CSV tables carry six significant digits); a jackknife error (or S/N) agrees if clean-room / pipeline is within
0.85-1.15 (independent patches); otherwise "differs". "not comparable" says why.

Recorded run (2026-12-14, login node, rhliu_tSZ environment, from the worktree root):
    python desi/spec_Y3/checks/tsz_headline_reproduction.py --samples LRG_z1 LRG_z3 --pipeline-centres
Output folder: /pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/reproduction/2026-12-14/
(reproduction.csv, reproduction.md, ambiguities.csv, cleanroom_profiles.csv, run.json). The script refuses to overwrite
any existing output file. The recorded run exited 0 after 308 s with a peak RSS of 1.16 GB. All 42 central values, 68
error and S/N rows and 46 diagnostic rows agree.

Limits of that result (from the code review of 2026-12-14; the code is as run):
- The error verdicts hold for the primary patching (ratios 0.87-1.15 there). Over the ten patchings the ratios span
  0.84-1.28, so some error rows would read "differs" with another seed: the errors agree to the scatter between
  patchings, about 10%, not better.
- Item 1 compares the tSZ object count with `n_stacked` of data_tau.csv, the kSZ table. The two are equal only because
  the kSZ outlier cut removed no object and the point-source flags are identical in the recorded run; the tSZ count
  has no pipeline counterpart of its own here.
- The outlier cut removed no object in either sample, so its threshold is not tested against the pipeline.
- The comparison with the production kSZ profile (max relative difference 3.1e-14 and 2.5e-14) is recorded in the
  counts of run.json, not as a verdict row.
- The keV rows are arithmetic on rows already compared; they add no independent evidence.
- Not covered: the per-object filtering itself (stamps and weights), the three-band routes, the simulations, LRG 2,
  LRG 4 and BGS.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.vq import kmeans2
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.special import erfc

TSZ = Path('/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI')
KSZ_ROOT = Path('/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI')
CAT_DATA = '/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3/LRG_catalogues_zeroV/{cat}/' \
           'catalog_full_no_src_with_cluster_mask.txt'
CAT_RAND = str(TSZ / 'catalogues' / '{pos}' / '{cat}' / 'catalog_full_no_src_with_cluster_mask.txt')
FILT = str(TSZ / 'spec_Y3_{filt}' / '{map}' / 'kszmask' / '{pos}' / 'full_no_src_with_cluster_mask' / '{cat}'
           / '{filt}_filtering.npz')
KSZ_PROD = str(KSZ_ROOT / 'spec_Y3_DSigma_lensing' / 'full_no_src_with_cluster_mask_zeroV' / '{cat}')
OUT_DEFAULT = TSZ / 'reproduction' / '2026-12-14'

V2 = 'DSigma_lensing'
PIPE_PATCHING = -1  # key of the diagnostic patching on the pipeline's own centres
FILTERS = [V2, 'DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59']
LABEL = {V2: 'v2', 'DSigma_lensing_hole1.96': 'hole1.96', 'DSigma_lensing_hole2.59': 'hole2.59'}
MAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0']
HILC = 'hilc-fullres-tt-17000'
RANDOMS = ['random-s1', 'random-s2']
R_MIN = 2.875
M_E_C2_KEV = 510.99895
T_CMB_UK = 2.7255e6
V_LOS = 300.0
C_KMS = 299792.458
R_V = 0.65
TAU_PER_UK = 1.0 / (R_V * T_CMB_UK * V_LOS / C_KMS)
REL_TOL_CENTRAL = 1e-4
ERR_BAND = (0.85, 1.15)


class InputLog:
    """Record of every file read: realpath, size, mtime and role."""

    def __init__(self) -> None:
        self.files: dict[str, dict] = {}

    def add(self, path: str | Path, role: str) -> str:
        """Register a file before reading it; fail if it does not exist."""
        p = os.path.realpath(path)
        st = os.stat(p)
        if p not in self.files:
            self.files[p] = {'path': p, 'size': st.st_size, 'mtime': st.st_mtime,
                             'mtime_iso': datetime.datetime.fromtimestamp(st.st_mtime).isoformat(), 'roles': []}
        if role not in self.files[p]['roles']:
            self.files[p]['roles'].append(role)
        return p


LOG = InputLog()


def read_columns(path: str, cols: list[int], role: str) -> np.ndarray:
    """Read whitespace-separated numeric columns of a text table.

    Args:
        path: The text file.
        cols: Zero-based column indices.
        role: Label for run.json.

    Returns:
        Array (n_rows, len(cols)) in the order of ``cols``.
    """
    LOG.add(path, role)
    df = pd.read_csv(path, sep=r'\s+', header=None, usecols=cols, comment='#', dtype=np.float64, engine='c')
    return df[cols].to_numpy()


def unit_vectors(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Unit vectors on the sphere from RA, Dec in degrees."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def fit_patch_centres(xyz: np.ndarray, n_patch: int, seed: int, n_sample: int) -> np.ndarray:
    """K-means centres of sky patches on a random subsample of unit vectors (scipy kmeans2, '++' start)."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(xyz), size=min(n_sample, len(xyz)), replace=False)
    centres, _ = kmeans2(xyz[idx], n_patch, iter=50, minit='++', seed=rng)
    return centres


def assign_patches(centres: np.ndarray, xyz: np.ndarray) -> np.ndarray:
    """Index of the nearest centre for every row."""
    _, lab = cKDTree(centres).query(xyz, k=1)
    return lab.astype(np.int64)


def patch_sums(values: np.ndarray, keep: np.ndarray, labels: np.ndarray, n_patch: int) -> tuple[np.ndarray, np.ndarray]:
    """Per-patch sums of each column over the kept rows, and per-patch counts."""
    lab = labels[keep]
    vals = values[keep]
    s = np.stack([np.bincount(lab, weights=vals[:, j], minlength=n_patch) for j in range(vals.shape[1])], axis=1)
    n = np.bincount(lab, minlength=n_patch).astype(np.float64)
    return s, n


def loo_mean(s: np.ndarray, n: np.ndarray, active: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Full mean and delete-one-patch means (over the active patches) from per-patch sums."""
    st, nt = s.sum(axis=0), n.sum()
    full = st / nt
    loo = (st[None, :] - s[active]) / (nt - n[active])[:, None]
    return full, loo


def jk_err(loo: np.ndarray) -> float:
    """Delete-one jackknife standard deviation: sqrt((n-1)/n sum (x_i - mean)^2), no Hartlap factor."""
    p = len(loo)
    return float(np.sqrt((p - 1) / p * np.sum((loo - loo.mean()) ** 2)))


class Stat:
    """A scalar with its delete-one jackknife samples (same patches for every Stat of a sample).

    A ratio of two Stats also carries ``err_lin``, the linearised (delta-method) error from the jackknife covariance
    of numerator and denominator; ``err`` is always the direct jackknife of the scalar itself.
    """

    def __init__(self, full: float, loo: np.ndarray, err_lin: float | None = None) -> None:
        self.full = float(full)
        self.loo = np.asarray(loo, dtype=np.float64)
        self._err_lin = err_lin

    @property
    def err(self) -> float:
        return jk_err(self.loo)

    @property
    def err_lin(self) -> float:
        return self.err if self._err_lin is None else self._err_lin

    def __truediv__(self, other: 'Stat') -> 'Stat':
        p = len(self.loo)
        da, db = self.loo - self.loo.mean(), other.loo - other.loo.mean()
        cab = (p - 1) / p * np.array([[da @ da, da @ db], [da @ db, db @ db]])
        r = self.full / other.full
        g = np.array([1 / other.full, -self.full / other.full ** 2])
        return Stat(r, self.loo / other.loo, float(np.sqrt(g @ cab @ g)))

    def __sub__(self, other: 'Stat') -> 'Stat':
        return Stat(self.full - other.full, self.loo - other.loo)

    def scale(self, a: float) -> 'Stat':
        return Stat(a * self.full, a * self.loo)


def load_filtering(path: str, cat_file: str, n_rows: int, role: str) -> dict:
    """Load one per-object filtering .npz and check it refers to the expected catalogue rows.

    Returns:
        dict with filtmap, ps_keep (point-source test), radii, valid (bins), meta.
    """
    LOG.add(path, role)
    with np.load(path, allow_pickle=False) as d:
        fm = np.array(d['filtmap'], dtype=np.float64)
        fk = np.array(d['filtmask'])
        radii = np.array(d['RApArcmin'])
        valid = np.array(d['valid_bins']) if 'valid_bins' in d.files else np.ones(len(radii), bool)
        meta = json.loads(str(d['meta']))
    if fm.shape[0] != n_rows or meta.get('n_obj') != n_rows:
        raise RuntimeError(f'{path}: {fm.shape[0]} rows (meta {meta.get("n_obj")}) against {n_rows} catalogue rows')
    if os.path.realpath(meta['catalogue_file']) != os.path.realpath(cat_file):
        raise RuntimeError(f'{path}: catalogue {meta["catalogue_file"]} is not {cat_file}')
    ps_keep = np.abs(fk[:, -1]) < 1
    return {'filtmap': fm, 'ps_keep': ps_keep, 'radii': radii, 'valid': valid, 'meta': meta}


def outlier_nsigma(n_obj: int) -> float:
    """n such that n_obj erfc(n / sqrt 2) = erfc(5 / sqrt 2)."""
    target = erfc(5 / np.sqrt(2))
    return brentq(lambda x: n_obj * erfc(x / np.sqrt(2)) - target, 0.1, 40.0)


def ksz_mask(t: np.ndarray, ps_keep: np.ndarray, cols: np.ndarray, centred: bool) -> tuple[np.ndarray, float]:
    """Point-source test then the n_sigma outlier cut over the used bins (|T| or |T - mean| <= n_sigma std)."""
    finite = np.all(np.isfinite(t[:, cols]), axis=1)
    sel = ps_keep & finite
    ns = outlier_nsigma(int(sel.sum()))
    x = t[sel][:, cols]
    sd = x.std(axis=0)
    dev = np.abs(x - x.mean(axis=0)) if centred else np.abs(x)
    ok = np.all(dev <= ns * sd, axis=1)
    keep = np.zeros(len(t), bool)
    keep[np.flatnonzero(sel)[ok]] = True
    return keep, ns


def ksz_profile_stats(t: np.ndarray, v: np.ndarray, keep: np.ndarray, labels: np.ndarray, n_patch: int,
                      active: np.ndarray, ddof: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Velocity-weighted kSZ profile std(v) sum v T / sum v^2 and its delete-one-patch samples.

    Args:
        t: Filtered temperatures (N, n_bins) in uK.
        v: Velocities (N,) as -(vR - mu) / 3e5.
        keep: Stacked objects.
        labels: Patch of every row.
        n_patch: Number of patches.
        active: Patches entering the jackknife.
        ddof: ddof of std(v).

    Returns:
        (full profile (n_bins,), delete-one profiles (n_active, n_bins)).
    """
    lab, vk, tk = labels[keep], v[keep], t[keep]
    svt = np.stack([np.bincount(lab, weights=vk * tk[:, j], minlength=n_patch) for j in range(t.shape[1])], axis=1)
    svv = np.bincount(lab, weights=vk * vk, minlength=n_patch)
    sv = np.bincount(lab, weights=vk, minlength=n_patch)
    nn = np.bincount(lab, minlength=n_patch).astype(np.float64)

    def prof(svt_, svv_, sv_, n_):
        var = (svv_ - sv_ ** 2 / n_) / (n_ - ddof)
        return np.sqrt(var)[..., None] * svt_ / svv_[..., None]

    full = prof(svt.sum(0), svv.sum(), sv.sum(), nn.sum())
    loo = prof(svt.sum(0)[None, :] - svt[active], svv.sum() - svv[active], sv.sum() - sv[active],
               nn.sum() - nn[active])
    return full, loo


def run_sample(sample: str, args: argparse.Namespace) -> tuple[dict, list[dict], list[dict]]:
    """Clean-room numbers for one sample.

    Returns:
        (results keyed by quantity name -> {patching: Stat}, profile rows, ambiguity rows)
    """
    cat = f'DESIY3_{sample}'
    t0 = time.time()
    cat_file = CAT_DATA.format(cat=cat)
    dcat = read_columns(cat_file, [0, 1, 15], f'{sample} data catalogue (RA, DEC, vR)')
    n_data = len(dcat)
    xyz_d = unit_vectors(dcat[:, 0], dcat[:, 1])
    rcat = {}
    for pos in RANDOMS:
        f = CAT_RAND.format(pos=pos, cat=cat)
        rcat[pos] = unit_vectors(*read_columns(f, [0, 1], f'{sample} {pos} catalogue (RA, DEC)').T)
        LOG.add(f + '.json', f'{sample} {pos} catalogue sidecar (not parsed)')
    print(f'[{sample}] catalogues read: data {n_data}, randoms {[len(rcat[p]) for p in RANDOMS]} '
          f'({time.time() - t0:.0f} s)', flush=True)

    # stacked objects of the v2 filter on the fiducial map: the patch fit set
    ref = load_filtering(FILT.format(filt=V2, map=MAPS[0], pos='data', cat=cat), cat_file, n_data,
                         f'{sample} tSZ filtering')
    radii = ref['radii']
    outer = radii >= R_MIN - 1e-9
    if outer.sum() != 6:
        raise RuntimeError(f'expected six bins R0 >= {R_MIN}, got {radii[outer]}')
    keep_ref = ref['ps_keep'] & np.all(np.isfinite(ref['filtmap']), axis=1)
    seeds = [args.seed + i for i in range(args.n_patchings)]
    labels: dict[int, dict[str, np.ndarray]] = {}
    active: dict[int, np.ndarray] = {}
    patchings = seeds + ([PIPE_PATCHING] if args.pipeline_centres else [])
    for sd in patchings:
        if sd == PIPE_PATCHING:  # diagnostic only: the pipeline's stored k-means centres (unit vectors)
            f = LOG.add(TSZ / 'hole' / 'compare' / 'joint_jk' / f'{sample}.npz',
                        'pipeline patch centres (diagnostic patching only)')
            with np.load(f, allow_pickle=False) as d:
                centres = np.array(d['centres'])
        else:
            centres = fit_patch_centres(xyz_d[keep_ref], args.n_patch, sd, args.kmeans_sample)
        labels[sd] = {'data': assign_patches(centres, xyz_d)}
        for pos in RANDOMS:
            labels[sd][pos] = assign_patches(centres, rcat[pos])
        nd = np.bincount(labels[sd]['data'][keep_ref], minlength=args.n_patch)
        active[sd] = np.flatnonzero(nd > 0)
        print(f'[{sample}] patching seed {sd}: {len(active[sd])} non-empty patches, data objects per patch '
              f'{nd[nd > 0].min()}-{nd.max()}', flush=True)
    del ref

    res: dict[str, dict[int, Stat]] = {}
    prof_rows: list[dict] = []
    amb: list[dict] = []
    counts: dict[str, int] = {}
    masks_data: dict[str, np.ndarray] = {}
    # --- tSZ: per-patch sums of every (filter, map, positions)
    sums: dict[tuple, dict[int, tuple[np.ndarray, np.ndarray]]] = {}
    for filt in FILTERS:
        for mp in MAPS:
            for pos in ['data'] + RANDOMS:
                fcat = cat_file if pos == 'data' else CAT_RAND.format(pos=pos, cat=cat)
                n_rows = n_data if pos == 'data' else len(rcat[pos])
                f = load_filtering(FILT.format(filt=filt, map=mp, pos=pos, cat=cat), fcat, n_rows,
                                   f'{sample} tSZ filtering')
                if not np.allclose(f['radii'], radii):
                    raise RuntimeError('aperture radii differ between files')
                if not np.all(f['valid'][outer]):
                    raise RuntimeError(f'{filt}: an outer bin is not valid')
                used = f['valid']
                finite = np.all(np.isfinite(f['filtmap'][:, used]), axis=1)
                keep = f['ps_keep'] & finite
                key = f'{filt}|{mp}|{pos}'
                counts[key] = int(keep.sum())
                counts[key + '|nonfinite_rows'] = int((~finite).sum())
                if pos == 'data':
                    masks_data[f'{filt}|{mp}'] = keep
                sums[(filt, mp, pos)] = {sd: patch_sums(f['filtmap'], keep, labels[sd][pos], args.n_patch)
                                         for sd in patchings}
                del f
            print(f'[{sample}] tSZ {filt} {mp} done ({time.time() - t0:.0f} s)', flush=True)

    # same objects in every filter and map
    m0 = masks_data[f'{V2}|{MAPS[0]}']
    same = all(np.array_equal(m0, m) for m in masks_data.values())
    counts['data_masks_identical_across_filters_maps'] = int(same)

    def tsz_sum(filt: str, mp: str, sd: int, randoms: list[str], pooled: bool = True) -> tuple[Stat, np.ndarray,
                                                                                               np.ndarray]:
        sdat, ndat = sums[(filt, mp, 'data')][sd]
        dfull, dloo = loo_mean(sdat, ndat, active[sd])
        if pooled:
            sr = sum(sums[(filt, mp, r)][sd][0] for r in randoms)
            nr = sum(sums[(filt, mp, r)][sd][1] for r in randoms)
            rfull, rloo = loo_mean(sr, nr, active[sd])
        else:
            parts = [loo_mean(*sums[(filt, mp, r)][sd], active[sd]) for r in randoms]
            rfull = np.mean([p[0] for p in parts], axis=0)
            rloo = np.mean([p[1] for p in parts], axis=0)
        diff_full, diff_loo = dfull - rfull, dloo - rloo
        return Stat(diff_full[outer].sum(), diff_loo[:, outer].sum(axis=1)), diff_full, diff_loo

    for sd in patchings:
        for filt in FILTERS:
            for mp in MAPS:
                st, dfull, dloo = tsz_sum(filt, mp, sd, RANDOMS)
                res.setdefault(f'y_sum|{LABEL[filt]}|{mp}', {})[sd] = st
                if sd == seeds[0]:
                    for i, r0 in enumerate(radii):
                        prof_rows.append({'sample': sample, 'quantity': 'y data-minus-random-s1+s2', 'filter': filt,
                                          'map': mp, 'R0_arcmin': r0, 'value': dfull[i],
                                          'err_jk': jk_err(dloo[:, i]), 'outer_bin': bool(outer[i])})
        for filt in FILTERS[1:]:
            for mp in MAPS:
                res.setdefault(f'fraction|{LABEL[filt]}|{mp}', {})[sd] = (res[f'y_sum|{LABEL[filt]}|{mp}'][sd]
                                                                          / res[f'y_sum|v2|{mp}'][sd])
        res.setdefault('cib_over_fid|v2|random-s1+s2', {})[sd] = res[f'y_sum|v2|{MAPS[1]}'][sd] / \
            res[f'y_sum|v2|{MAPS[0]}'][sd]
        s1 = {mp: tsz_sum(V2, mp, sd, ['random-s1'])[0] for mp in MAPS}
        res.setdefault('cib_over_fid|v2|random-s1', {})[sd] = s1[MAPS[1]] / s1[MAPS[0]]
        res.setdefault('y_sum|v2|nilc-fid|random-s1', {})[sd] = s1[MAPS[0]]

    # ambiguity: pooled union against the average of the two set means
    alt = tsz_sum(V2, MAPS[0], seeds[0], RANDOMS, pooled=False)[0]
    prim = res[f'y_sum|v2|{MAPS[0]}'][seeds[0]]
    amb.append({'sample': sample, 'ambiguity': 'random union: pooled mean (primary) vs average of the two set means',
                'quantity': 'y_sum v2 nilc-fid', 'primary': prim.full, 'alternative': alt.full,
                'rel_effect': alt.full / prim.full - 1, 'primary_err': prim.err, 'alternative_err': alt.err})
    del sums

    # --- kSZ / tau
    vr = dcat[:, 2]
    mu_cat = float(vr.mean())
    prod_dir = KSZ_PROD.format(cat=cat)
    tk: dict[str, np.ndarray] = {}
    psk: dict[str, np.ndarray] = {}
    cols: dict[str, np.ndarray] = {}
    fm = read_columns(f'{prod_dir}/DSigma_lensing_filtmap.txt', list(range(len(radii))),
                      f'{sample} kSZ production filtmap (v2 filter, hILC)')
    fk = read_columns(f'{prod_dir}/DSigma_lensing_filtmask.txt', list(range(len(radii))),
                      f'{sample} kSZ production filtmask (v2 filter, hILC)')
    if len(fm) != n_data:
        raise RuntimeError('production filtmap rows differ from the catalogue')
    tk[V2], psk[V2], cols[V2] = fm, np.abs(fk[:, -1]) < 1, np.arange(len(radii))
    del fk
    for filt in FILTERS[1:]:
        f = load_filtering(FILT.format(filt=filt, map=HILC, pos='data', cat=cat), cat_file, n_data,
                           f'{sample} kSZ hILC filtering (hole filter)')
        tk[filt], psk[filt], cols[filt] = f['filtmap'], f['ps_keep'], np.flatnonzero(f['valid'])
        del f
    counts['ksz_ps_flags_differ_rows_hole1.96_vs_v2'] = int((psk[FILTERS[1]] != psk[V2]).sum())
    counts['ksz_ps_flags_differ_rows_hole2.59_vs_v2'] = int((psk[FILTERS[2]] != psk[V2]).sum())
    counts['ksz_ps_flags_differ_rows_v2_hilc_vs_tsz_nilc-fid'] = int((psk[V2] != m0).sum())
    measured = read_columns(f'{prod_dir}/DSigma_lensing_ksz_uniformweight_measured.txt', [0, 1, 2],
                            f'{sample} kSZ production result')
    counts['mu_vR_catalogue_km_s'] = mu_cat
    for filt in FILTERS:
        keep, ns = ksz_mask(tk[filt], psk[filt], cols[filt], centred=False)
        keep_c, _ = ksz_mask(tk[filt], psk[filt], cols[filt], centred=True)
        n_ps = int((psk[filt] & np.all(np.isfinite(tk[filt][:, cols[filt]]), axis=1)).sum())
        counts[f'ksz|{filt}|n_stacked'] = int(keep.sum())
        counts[f'ksz|{filt}|n_outliers_removed'] = n_ps - int(keep.sum())
        counts[f'ksz|{filt}|n_outliers_removed_centred'] = n_ps - int(keep_c.sum())
        counts[f'ksz|{filt}|n_sigma'] = ns
        v = -(vr - mu_cat) / 3e5
        for sd in patchings:
            full, loo = ksz_profile_stats(tk[filt], v, keep, labels[sd]['data'], args.n_patch, active[sd])
            st = Stat(full[outer].sum() * TAU_PER_UK, loo[:, outer].sum(axis=1) * TAU_PER_UK)
            res.setdefault(f'tau_sum|{LABEL[filt]}', {})[sd] = st
            if sd == seeds[0]:
                for i, r0 in enumerate(radii):
                    if i in cols[filt]:
                        prof_rows.append({'sample': sample, 'quantity': 'kSZ T [uK]', 'filter': filt, 'map': HILC,
                                          'R0_arcmin': r0, 'value': full[i], 'err_jk': jk_err(loo[:, i]),
                                          'outer_bin': bool(outer[i])})
                if filt == V2:
                    rel = np.max(np.abs(full / measured[:, 1] - 1))
                    counts['ksz|v2|max_rel_diff_vs_production_measured'] = float(rel)
                    # ambiguities: mu over the stacked objects, std ddof 1, keep_c mask
                    mu_st = float(vr[keep].mean())
                    f2, _ = ksz_profile_stats(tk[filt], -(vr - mu_st) / 3e5, keep, labels[sd]['data'], args.n_patch,
                                              active[sd])
                    amb.append({'sample': sample, 'ambiguity': 'kSZ mean velocity: catalogue mean (primary, '
                                f'{mu_cat:.3e} km/s) vs stacked-object mean ({mu_st:.3e} km/s)',
                                'quantity': 'tau_sum v2', 'primary': st.full,
                                'alternative': f2[outer].sum() * TAU_PER_UK,
                                'rel_effect': f2[outer].sum() * TAU_PER_UK / st.full - 1})
                    f3, _ = ksz_profile_stats(tk[filt], v, keep, labels[sd]['data'], args.n_patch, active[sd], ddof=1)
                    amb.append({'sample': sample, 'ambiguity': 'kSZ std(v): ddof 0 (primary) vs ddof 1',
                                'quantity': 'tau_sum v2', 'primary': st.full,
                                'alternative': f3[outer].sum() * TAU_PER_UK,
                                'rel_effect': f3[outer].sum() / full[outer].sum() - 1})
                amb.append({'sample': sample, 'ambiguity': 'kSZ outlier cut: |T| <= n_sigma std (primary) vs '
                            '|T - mean| <= n_sigma std', 'quantity': f'objects removed, {filt}',
                            'primary': counts[f'ksz|{filt}|n_outliers_removed'],
                            'alternative': counts[f'ksz|{filt}|n_outliers_removed_centred'], 'rel_effect': np.nan})
        print(f'[{sample}] kSZ {filt} done ({time.time() - t0:.0f} s)', flush=True)
    counts['ksz_masks_identical_across_filters'] = int(
        all(np.array_equal(ksz_mask(tk[V2], psk[V2], cols[V2], False)[0], ksz_mask(tk[f], psk[f], cols[f], False)[0])
            for f in FILTERS[1:]))
    for sd in patchings:
        for filt in FILTERS[1:]:
            res.setdefault(f'tau_fraction|{LABEL[filt]}', {})[sd] = res[f'tau_sum|{LABEL[filt]}'][sd] / \
                res['tau_sum|v2'][sd]
        for lab in ['v2', 'hole1.96']:
            res.setdefault(f'keV_joint|{lab}', {})[sd] = (res[f'y_sum|{lab}|nilc-fid'][sd]
                                                         / res[f'tau_sum|{lab}'][sd]).scale(M_E_C2_KEV)
    res['_counts'] = counts
    res['_seeds'] = seeds
    res['_n_active'] = {sd: int(len(active[sd])) for sd in patchings}
    res['_pipeline_patching'] = bool(args.pipeline_centres)
    print(f'[{sample}] done ({time.time() - t0:.0f} s)', flush=True)
    return res, prof_rows, amb


class Pipeline:
    """Lookup of pipeline values in the comparison tables, with their source."""

    def __init__(self) -> None:
        self.tabs: dict[str, pd.DataFrame] = {}

    def table(self, path: Path) -> pd.DataFrame:
        p = str(path)
        if p not in self.tabs:
            LOG.add(p, 'pipeline table (compared against)')
            self.tabs[p] = pd.read_csv(p, comment='#', dtype=str, keep_default_na=False)
        return self.tabs[p]

    def get(self, path: Path, where: dict, col: str) -> tuple[float, str]:
        """One cell, as float, with 'file [row r: key=value,...] column'; the row index r counts data rows from 0."""
        t = self.table(path)
        m = np.ones(len(t), bool)
        for k, v in where.items():
            m &= (t[k] == v).to_numpy()
        idx = np.flatnonzero(m)
        if len(idx) != 1:
            raise RuntimeError(f'{path}: {len(idx)} rows match {where}')
        w = ','.join(f'{k}={v}' for k, v in where.items())
        return float(t.iloc[idx[0]][col]), f'{path.name} [row {idx[0]}: {w}] {col}'


def verdict(kind: str, pipe: float, clean: float) -> str:
    """agree / differs from the thresholds of the module docstring."""
    if not (np.isfinite(pipe) and np.isfinite(clean)):
        return 'not comparable'
    if kind in ('central', 'diagnostic'):
        return 'agree' if abs(clean / pipe - 1) <= REL_TOL_CENTRAL else 'differs'
    r = clean / pipe
    return 'agree' if ERR_BAND[0] <= r <= ERR_BAND[1] else 'differs'


def build_rows(sample: str, res: dict, pipe: Pipeline) -> list[dict]:
    """Comparison rows (pipeline against clean room) for one sample.

    The clean-room value of every row is from the primary patching (first seed); error and S/N rows also carry the
    minimum, mean and maximum of clean room / pipeline over all patchings.
    """
    rows: list[dict] = []
    seeds = res['_seeds']
    sd0 = seeds[0]
    ds, rd, dt = TSZ / 'hole/compare/data_sums.csv', TSZ / 'hole/compare/retained_data.csv', \
        TSZ / 'hole/compare/data_tau.csv'
    yf = TSZ / 'ymap_family/ymap_family.csv'

    def add(item: str, quantity: str, kind: str, pval: float, psrc: str, cval: float, note: str = '',
            alts: list[float] | None = None) -> None:
        diff = cval - pval
        rel = cval / pval - 1 if pval != 0 else np.nan
        r = np.array(alts) / pval if alts is not None and pval != 0 else np.array([np.nan])
        rows.append({'item': item, 'sample': sample, 'quantity': quantity, 'kind': kind, 'pipeline_value': pval,
                     'pipeline_source': psrc, 'cleanroom_value': cval, 'difference': diff,
                     'relative_difference': rel, 'cleanroom_over_pipeline': cval / pval if pval != 0 else np.nan,
                     'ratio_min_over_patchings': np.min(r), 'ratio_mean_over_patchings': np.mean(r),
                     'ratio_max_over_patchings': np.max(r), 'n_patchings': len(alts) if alts is not None else 0,
                     'verdict': verdict(kind, pval, cval), 'note': note})

    def err_rows(item: str, name: str, key: str, path: Path, where: dict, ecol: str, note: str,
                 scol: str | None = None, lin: bool = False, direct_col: str | None = None) -> None:
        attr = 'err_lin' if lin else 'err'
        what = 'linearised jackknife error' if lin else 'jackknife error'
        pe, esrc = pipe.get(path, where, ecol)
        add(item, f'{name} ({what})', 'error', pe, esrc, getattr(res[key][sd0], attr), note,
            [getattr(res[key][s], attr) for s in seeds])
        if res['_pipeline_patching']:
            dnote = 'diagnostic: my code on the centres stored in joint_jk/{sample}.npz, rows assigned to the ' \
                    'nearest centre; not independent'
            add(item, f'{name} ({what}, PIPELINE patch centres)', 'diagnostic', pe, esrc,
                getattr(res[key][PIPE_PATCHING], attr), dnote)
            if direct_col:
                pd_, dsrc = pipe.get(path, where, direct_col)
                add(item, f'{name} (direct jackknife of the ratio, PIPELINE patch centres)', 'diagnostic', pd_,
                    dsrc, res[key][PIPE_PATCHING].err, dnote)
        if direct_col:
            pd_, dsrc = pipe.get(path, where, direct_col)
            add(item, f'{name} (direct jackknife of the ratio)', 'error', pd_, dsrc, res[key][sd0].err, note,
                [res[key][s].err for s in seeds])
        if scol:
            ps, ssrc = pipe.get(path, where, scol)
            add(item, name + ' (S/N)', 'error', ps, ssrc, res[key][sd0].full / res[key][sd0].err, note,
                [res[key][s].full / res[key][s].err for s in seeds])

    def stat_rows(item: str, name: str, key: str, path: Path, where: dict, ccol: str, ecol: str,
                  scol: str | None = None, note: str = 'own k-means patches', lin: bool = False,
                  direct_col: str | None = None) -> None:
        pv, src = pipe.get(path, where, ccol)
        add(item, name, 'central', pv, src, res[key][sd0].full)
        err_rows(item, name, key, path, where, ecol, note, scol, lin, direct_col)

    c = res['_counts']
    pv, src = pipe.get(dt, {'sample': sample, 'selection': 'full', 'filter': V2, 'convention': 'catalogue_mean'},
                       'n_stacked')
    add('1', 'objects stacked at 1-6 arcmin (tSZ, v2 filter, nilc-fid)', 'central', pv, src,
        c[f'{V2}|nilc-fid|data'], 'same mask in every filter and map: '
        + ('yes' if c['data_masks_identical_across_filters_maps'] else 'NO'))
    add('1', 'objects stacked (kSZ, v2 filter, hILC, after the outlier cut)', 'central', pv, src,
        c[f'ksz|{V2}|n_stacked'], f'outliers removed: {c[f"ksz|{V2}|n_outliers_removed"]}')
    for filt in FILTERS:
        lab = LABEL[filt]
        for mp in MAPS:
            item = {'v2': '2', 'hole1.96': '3', 'hole2.59': '3'}[lab]
            stat_rows(item, f'sum y, {lab}, {mp}, data - random-s1+s2', f'y_sum|{lab}|{mp}', ds,
                      {'sample': sample, 'selection': 'full', 'filter': filt, 'route': f'y:{mp}'},
                      'sum_outer', 'err_jk', 'snr')
    for filt in FILTERS[1:]:
        lab = LABEL[filt]
        for mp in MAPS:
            stat_rows('4', f'fraction kept, {lab}, {mp}', f'fraction|{lab}|{mp}', rd,
                      {'sample': sample, 'selection': 'full', 'filter': filt, 'route': f'y:{mp}'},
                      'fraction', 'fraction_err_joint', note='own patches', lin=True,
                      direct_col='fraction_err_jk_direct')
    for rnd, note in [('random-s1+s2', 'both random sets (the task)'),
                      ('random-s1', 'random-s1 only: the row the summary quotes (1.075 +- 0.012)')]:
        key = f'cib_over_fid|v2|{rnd}'
        w = {'sample': sample, 'map': 'nilc-cib_b1.6_T24.0', 'random': rnd}
        pv, src = pipe.get(yf, w, 'over_fiducial')
        add('5', f'CIB-deprojected over fiducial y, v2 filter, data - {rnd}', 'central', pv, src, res[key][sd0].full,
            note)
        err_rows('5', f'CIB-deprojected over fiducial y, v2 filter, data - {rnd}', key, yf, w, 'over_fiducial_err',
                 'own patches; the source propagates through the joint covariance', lin=True)
    for filt in FILTERS:
        lab = LABEL[filt]
        stat_rows('6', f'sum tau, {lab} (hILC, catalogue_mean)', f'tau_sum|{lab}', dt,
                  {'sample': sample, 'selection': 'full', 'filter': filt, 'convention': 'catalogue_mean'},
                  'tau_sum_outer', 'err_jk', 'snr_jk')
    for filt in FILTERS[1:]:
        lab = LABEL[filt]
        stat_rows('6', f'fraction of tau kept, {lab}', f'tau_fraction|{lab}', rd,
                  {'sample': sample, 'selection': 'full', 'filter': filt, 'route': 'tau'},
                  'fraction', 'fraction_err_joint', note='own patches', lin=True,
                  direct_col='fraction_err_jk_direct')
    for filt in [V2, FILTERS[1]]:
        lab = LABEL[filt]
        wy = {'sample': sample, 'selection': 'full', 'filter': filt, 'route': 'y:nilc-fid'}
        wt = {'sample': sample, 'selection': 'full', 'filter': filt, 'convention': 'catalogue_mean'}
        y, ysrc = pipe.get(ds, wy, 'sum_outer')
        ey, _ = pipe.get(ds, wy, 'err_jk')
        t, tsrc = pipe.get(dt, wt, 'tau_sum_outer')
        et, _ = pipe.get(dt, wt, 'err_jk')
        pk = M_E_C2_KEV * y / t
        pke = pk * np.hypot(ey / y, et / t)

        def kev_err(s: int) -> float:
            cy, ct = res[f'y_sum|{lab}|nilc-fid'][s], res[f'tau_sum|{lab}'][s]
            return M_E_C2_KEV * cy.full / ct.full * np.hypot(cy.err / cy.full, ct.err / ct.full)

        ck = M_E_C2_KEV * res[f'y_sum|{lab}|nilc-fid'][sd0].full / res[f'tau_sum|{lab}'][sd0].full
        src = f'derived: 510.999 keV x {ysrc} / {tsrc} (as summary 4.7)'
        add('6', f'k_B T = m_e c^2 sum(y) / sum(tau), {lab}, nilc-fid', 'central', pk, src, ck)
        kj = res[f'keV_joint|{lab}'][sd0]
        add('6', f'k_B T, {lab} (error, y and tau independent)', 'error', pke,
            'derived from err_jk of the same two rows', kev_err(sd0),
            f'joint jackknife of the ratio on the same patches: {kj.err:.4f} keV', [kev_err(s) for s in seeds])
    return rows


def fmt(x: float) -> str:
    """Compact number format for the markdown table."""
    if isinstance(x, str):
        return x
    if x is None or not np.isfinite(x):
        return ''
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e5):
        return f'{x:.6g}'
    return f'{x:.6g}'


def write_new(path: Path, text: str) -> None:
    """Write a new file; refuse to overwrite."""
    with open(path, 'x') as fh:
        fh.write(text)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--samples', nargs='+', default=['LRG_z1'])
    ap.add_argument('--out-dir', type=Path, default=OUT_DEFAULT)
    ap.add_argument('--seed', type=int, default=20261214)
    ap.add_argument('--n-patch', type=int, default=100)
    ap.add_argument('--kmeans-sample', type=int, default=200000)
    ap.add_argument('--pipeline-centres', action='store_true',
                    help='also run a diagnostic patching on the k-means centres stored in '
                         '$TSZ/hole/compare/joint_jk/{sample}.npz (reported apart; not independent)')
    ap.add_argument('--n-patchings', type=int, default=10,
                    help='independent k-means patchings (seeds seed, seed+1, ...); the first is the primary')
    args = ap.parse_args()
    t_start = time.time()

    out = args.out_dir
    names = ['reproduction.csv', 'reproduction.md', 'ambiguities.csv', 'cleanroom_profiles.csv', 'run.json']
    existing = [n for n in names if (out / n).exists()]
    if existing:
        print(f'refusing to overwrite {existing} in {out}', file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)

    pipe = Pipeline()
    rows, profs, ambs, per_sample = [], [], [], {}
    for s in args.samples:
        res, pr, am = run_sample(s, args)
        rows += build_rows(s, res, pipe)
        profs += pr
        ambs += am
        per_sample[s] = {'counts': res['_counts'], 'seeds': res['_seeds'], 'n_active_patches': res['_n_active']}

    df = pd.DataFrame(rows)
    write_new(out / 'reproduction.csv', df.to_csv(index=False))
    write_new(out / 'ambiguities.csv', pd.DataFrame(ambs).to_csv(index=False))
    write_new(out / 'cleanroom_profiles.csv', pd.DataFrame(profs).to_csv(index=False))

    lines = ['# Clean-room reproduction of the tSZ/kSZ headline numbers (2026-12-14)', '',
             f'Written by `desi/spec_Y3/checks/tsz_headline_reproduction.py` (samples {", ".join(args.samples)}). '
             'Pipeline values from the source tables named per row; clean-room values from the per-object filtering '
             'with code written from scratch (see the script docstring for the clean-room rule and the choices).', '',
             f'Verdicts: central values agree if |relative difference| <= {REL_TOL_CENTRAL:g}; jackknife errors and '
             f'S/N agree if clean room / pipeline is within {ERR_BAND[0]}-{ERR_BAND[1]} (independent patches: own '
             f'k-means, primary seed {args.seed}; for errors and S/N the min / mean / max of clean / pipeline over '
             f'{args.n_patchings} patchings, seeds {args.seed}-{args.seed + args.n_patchings - 1}, is given).', '',
             '| item | sample | quantity | pipeline value | source | clean room | difference | rel. diff. | '
             'clean/pipeline | over patchings min / mean / max | verdict | note |', '|' + '---|' * 12]
    for r in rows:
        lines.append('| ' + ' | '.join([r['item'], r['sample'], r['quantity'], fmt(r['pipeline_value']),
                                         f'`{r["pipeline_source"]}`', fmt(r['cleanroom_value']),
                                         fmt(r['difference']), fmt(r['relative_difference']),
                                         fmt(r['cleanroom_over_pipeline']),
                                         '' if r['n_patchings'] == 0 else
                                         f"{r['ratio_min_over_patchings']:.3f} / {r['ratio_mean_over_patchings']:.3f}"
                                         f" / {r['ratio_max_over_patchings']:.3f}",
                                         r['verdict'], r['note']]) + ' |')
    lines += ['', '## Ambiguities run both ways', '', '| sample | ambiguity | quantity | primary | alternative | '
              'relative effect |', '|---|---|---|---|---|---|']
    for a in ambs:
        lines.append(f'| {a["sample"]} | {a["ambiguity"]} | {a["quantity"]} | {fmt(a["primary"])} | '
                     f'{fmt(a["alternative"])} | {fmt(a["rel_effect"])} |')
    lines += ['', '## Counts and checks', '']
    for s, d in per_sample.items():
        lines.append(f'- {s}: ' + '; '.join(f'{k} = {v}' for k, v in d['counts'].items()))
    write_new(out / 'reproduction.md', '\n'.join(lines) + '\n')

    try:
        here = Path(__file__).resolve().parent
        commit = subprocess.run(['git', '-C', str(here), 'rev-parse', 'HEAD'], capture_output=True,
                                text=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', str(here), 'status', '--porcelain', '--', str(Path(__file__).resolve())],
                               capture_output=True, text=True).stdout.strip()
    except OSError:
        commit, dirty = '', ''
    run = {'script': str(Path(__file__).resolve()), 'git_commit': commit, 'script_git_status': dirty or 'clean',
           'command': ' '.join([sys.executable] + sys.argv), 'date': datetime.datetime.now().isoformat(),
           'host': platform.node(), 'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
           'pandas': pd.__version__, 'args': {k: str(v) for k, v in vars(args).items()},
           'runtime_s': time.time() - t_start, 'per_sample': per_sample,
           'constants': {'r_V': R_V, 'T_CMB_uK': T_CMB_UK, 'v_los_km_s': V_LOS, 'c_km_s': C_KMS,
                         'tau_per_uK': TAU_PER_UK, 'm_e_c2_keV': M_E_C2_KEV, 'R_min_arcmin': R_MIN},
           'inputs': sorted(LOG.files.values(), key=lambda d: d['path'])}
    write_new(out / 'run.json', json.dumps(run, indent=1, default=float))
    for kind in ['central', 'error', 'diagnostic']:
        k = df[df.kind == kind]
        print(f'{kind}: {len(k)} rows, {int((k.verdict != "agree").sum())} not "agree"')
    print(f'wrote {out} ({time.time() - t_start:.0f} s)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
