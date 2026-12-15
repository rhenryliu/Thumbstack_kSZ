"""
tsz_hole_ksz.py
The kSZ stack (estimator ``ksz_uniformweight``) of the v2 filter (`DSigma_lensing`) and of the central-hole v2 filter
(`DSigma_lensing_hole`, hole radius at a lensing bin edge), offline from the per-object filtering ``.npz`` files that
make_tsz_stacks_yaml.py writes for the production kSZ map (hILC), so that the production driver and the production
kSZ folders are never touched (read only).

Inputs, per sample (catalogue) and filter name (config ``filters``, e.g. DSigma_lensing, DSigma_lensing_hole1.96,
DSigma_lensing_hole2.59), each from its source (config ``filter_sources``, default 'npz'). The full-run configs read
the v2 filter (`DSigma_lensing`) from the PRODUCTION kSZ ThumbStack text outputs (DSigma_lensing_filtmap.txt /
_filtmask.txt, read_ksz_products; read only; the driver writes no v2-filter .npz of the hILC map) and the hole
filters from the driver's .npz files; all are rows of the same catalogue, share one object bootstrap and the same
selections. The point-source flags of each filter are compared with the v2 filter's on every row: more than
``ps_flag_max_differing_rows`` (default 0) differing rows fail the run (the only all-rows check between the two
sources). A hole filter's .npz must carry the hole keys, and the radius in its name (``..._hole1.96``) must equal
r_hole_arcmin to 0.005'; its meta must name the sample's catalogue (file, size, mtime), the config's map_tag and
mask_tag (``allow_missing_catalogue_meta: true`` relaxes this for synthetic tests only). 'npz': ``filtering.template`` -> ``{filter}_filtering.npz`` with filtmap (N, nRAp), filtmask,
RApArcmin, meta, and for hole filters RApEdgesArcmin, valid_bins, r_hole_arcmin, hole_edge_index. The rows are the
catalogue rows (meta catalogue_file, size, mtime and n_obj are checked against the sample's catalogue). A file
without valid_bins (the v2 filter) has every bin valid and r_hole = 0.

Object selection, as the production code path (main checkout thumbstack.py, ThumbStack.catalogMask 973-1032, called
by computeStackedProfile 1240-1241): overlap flag (all ones: loadOverlapFlag 412-416 falls back to ones when the
filtering folder holds no overlap_flag.txt; the check mode refuses a production folder that has one), Mvir in
[0, inf] and Z in [0, 100] (the defaults; the full-sample guard below would fail if they removed objects), the
point-source test abs(filtmask[:, -1]) < 1 (last aperture), the selection as extraSelection, then the outlier cut
(n_sigma from n_obj erfc(n / sqrt 2) = erfc(5 / sqrt 2) over the selected objects, every aperture within n_sigma
of the selected set's std). Implemented by checks/tsz_ksz_joint_resampling.ksz_mask (imported). Each filter keeps
the objects of its own catalogMask, as production (``common_mask: true`` stacks, for every filter of a selection,
the objects kept by all filters instead; the guard below then uses the v2 filter's own mask). Hole filters: the
outlier cut uses the VALID bins only. Invalid bins carry zero weights (dsigma_lensing_hole.py), so their columns
must be all zero (then |0| <= n_sigma * 0 and catalogMask over every column keeps the same objects) or all NaN
(catalogMask would then reject every object); anything else is refused.

Estimator (thumbstack.py 1280, 1359-1365, with Catalog.rV = 1, catalog.py 9): v = -(vR - mu) / 3e5 over the
stacked objects, profile = std(v) sum v T / sum v^2, per VALID bin; invalid bins never appear in the outputs.
Mean-velocity conventions (decision S34, open; both carried, labelled): the full sample has the catalogue mean
removed (make_stacks_yaml.py 295-297, zeroV over the whole catalogue); every selection has both ``subset_mean``
(the selection's catalogue rows' mean, the production masscut convention) and ``catalogue_mean`` (the selection
driver's, make_ksz_selection_stacks.py). The stacked objects are the same for both.

Errors.
- Bootstrap over objects (``n_boot``, 10,000 as production), ONE set of resamples per sample shared by every filter,
  selection and convention: resample b draws N_u indices with replacement from the N_u objects stacked by any
  (filter, selection) (PCG64(SeedSequence(seed, spawn_key=(b,))): the same resamples whatever nproc and batching) and each
  stacked set is re-evaluated with the multiplicity counts on its own mask (as checks/tsz_ksz_joint_resampling.py
  and tsz_cluster_cut_ksz.py). The joint covariance across (selection, convention, bin) per filter and across
  (filter, bin) for the full sample follow. Production's bootstrap (thumbstack.py 1308-1326: np.random.seed(b),
  np.random.choice over one stacked set) differs only in that the number of objects of a set varies between
  resamples here; the check mode reproduces production's own samples and reports the error ratio.
- Delete-one jackknife over k-means sky patches (tsz_stack.kmeans_patches, fitted once per sample on the union of
  stacked objects, so the jackknife covariances are joint too), behind ``jackknife.enabled`` (default on, 100
  patches); a patch empty for a set is left out of that set's jackknife, as tsz_stack.py does. In the jackknife (and
  in the bootstrap) the mean velocity removed, the stacked mask (outlier cut) and the patches are fixed; std(v) and
  the sums are recomputed. The joint jackknife covariance of many sets (p = sets x bins) has rank <= n_patch - 1 and
  is not invertible with 100 patches; use it per set or for small blocks. Optional ``jackknife.centres_file`` (a
  template with {tsz_root} and {sample}) and ``centres_key`` (default 'centres'): the union objects are assigned to
  those (n_patch, 3) centres instead (e.g. the tSZ joint jackknife's, so that the tSZ and kSZ leave-one-out samples
  share patch ids); the outputs then carry jk_centres and meta jackknife_centres (file, key, sha256), and an existing
  ksz_hole.npz or joint_filters_full.npz of the sample is refused (FileExistsError, nothing written). Without the key
  nothing changes.
- Saved covariances are raw: bootstrap np.cov (ddof = 1), jackknife (n - 1) / n sum, shuffle np.cov (ddof = 1), no
  Hartlap factor. The summary's chi2_boot, chi2_jk, null_chi2 and chi2_vs_shuffle apply the Hartlap factor;
  frac_shuffles_ge does not (and 0 means < 1 / (n_vshuffle + 1)).
- Consistency check of every run: each set's profile from the weighted sums used by the bootstrap and jackknife
  (profiles_from_sums) must equal the direct estimator to 1e-10, or the run stops (catches a velocity-sign error).
- Velocity shuffles (``n_vshuffle``, 200): ThumbStack's vshuffle (thumbstack.py 1328-1338): after the mask, the
  stacked objects' velocities are permuted with np.random.seed(seed0 + i); np.random.permutation(n_obj), i = 0..n-1
  (seed0 = 0 reproduces ThumbStack's seeds). Reported: chi2 of the shuffle mean against zero with C_shuffle / n
  (Hartlap), its PTE and max |mean| / sigma_boot (compweight_nulls.py), and the data against the shuffle
  distribution (chi2 with C_shuffle, analytic PTE and the fraction of shuffles with a larger chi2).

Optical depth: tau = T_kSZ / (r_V T_CMB v_los / c), tsz_ksz_ratio.tau_per_uK with the config's constants.
tau_sum_valid (summed over a filter's valid bins) is NOT comparable between filters (different bins);
tau_sum_outer6 / ksz_sum_outer6 sum the six bins R0 >= ``outer_r_min`` (2.875', valid for both holes) and are
comparable; their errors come from the bootstrap covariance (and the jackknife's).

Guard of every run: the v2 filter (`DSigma_lensing`) must be among ``filters``; its full-sample profile, read from
its configured source (the production text files in the full-run configs, an .npz in --check smoke and the tests),
must reproduce the production DSigma_lensing_ksz_uniformweight_measured.txt to ``production.tol`` (1e-10 relative)
before anything else runs; non-zero exit otherwise. With the production text as source the guard checks this
script's reading and estimator, not the hILC filtering; the link between the two sources is the point-source flag
comparison above and --check smoke.

Check modes (non-zero exit on failure):
  --check production [--samples ...]: the pipeline on the PRODUCTION per-object text files of the v2 filter
      (read_ksz_products): the full-sample profile against production (1e-10); for each selection with a
      selection-driver run (check.selection_driver), catalogue_mean, the 200 shuffle samples and the first
      check.n_boot_thumbstack bootstrap samples (ThumbStack's own resampling, re-coded) against that run's files
      (1e-10, relative to the largest |value| per bin); subset_mean against the production masscut stack where it
      exists (check.subset_mean_driver); a small joint bootstrap (--check-n-boot) whose errors are compared with
      the production bootstrap errors (reported, not enforced). Default sample: the config's first.
  --check smoke --smoke-root PATH: the .npz files of a --limit N smoke run of the driver (under PATH, the driver's
      output root) against the first N rows of the production text files: filtmap to 1e-12 (max |diff| over max
      |production| per bin), identical point-source flags, filtmask to float32 rounding, radii, catalogue identity;
      for the hole files present: valid_bins against the edges and r_hole, invalid columns zero or NaN, the same
      point-source flags as the v2 filter; then the estimator runs on the smoke rows.

Outputs (``output.dir``, default {tsz_root}/hole/ksz): {sample}/{filter}/ksz_hole.npz (profiles in uK and tau, joint
covariances, bootstrap and jackknife and shuffle samples, counts, R0, valid_bins, r_hole_arcmin, constants, inputs,
config, git state), {sample}/{filter}/{profiles,summary}.{csv,md} (tsz_pilot_summary.write_table) and
{sample}/joint_filters_full.npz (the full sample across filters). Check modes write a JSON record under
{output.dir}/checks/ only.

    python desi/spec_Y3/tsz_hole_ksz.py -p desi/spec_Y3/configs/tsz/hole_ksz_LRG.yaml [--nproc P] [--samples ...]
    python desi/spec_Y3/tsz_hole_ksz.py -p ... --check production [--samples LRG_z1 LRG_z2 ...] [--check-n-boot 300]
    python desi/spec_Y3/tsz_hole_ksz.py -p ... --check smoke --smoke-root PATH [--samples LRG_z1]

The CAP family (config ``standard: diskring``; default ``DSigma_lensing``, everything above): the standard filter is
the CAP (`diskring`) and the other filters are central-hole CAPs (`diskring_hole<r_h>`, e.g. on the 5-15' grid of
configs/tsz/wide_hole_ksz_*.yaml). Every filter, the CAP included, comes from the driver's .npz files of one pass
over the stamps (make_tsz_stacks_yaml.py, filterType diskring_hole with alsoStandard): there is no production kSZ
stack at these apertures, so the production guard does not apply, and the config must say so with
``production_guard: false`` (refused otherwise, and refused with the v2 filter); 'production' sources and the check
modes are refused. Each file's meta must name its filter (filterType); a hole file must carry r_hole_arcmin and
hole_lensing_edge_index (no valid_bins: every bin is valid) with the name's radius to 0.005'. The point-source flags
of every filter must equal the CAP's on every row (in the pass they share the CAP's filtmask). ``outer_r_min`` /
``outer_n_bins`` then select the bins of the *_outer6 sums (all six for R = 5-15'). The outputs carry
hole_lensing_edge_index in addition. Without the key nothing changes.
"""

import os
import sys

# One BLAS thread per process (the work is spread over forked processes), set before numpy is first imported and
# never overriding a value already set; once numpy is loaded (e.g. imported from a test session) the environment is
# left untouched, as it would have no effect.
if 'numpy' not in sys.modules:
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

import argparse  # noqa: E402
import datetime  # noqa: E402
import glob  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import re  # noqa: E402
import time  # noqa: E402
from typing import Dict, List, Optional, Sequence, Tuple  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'checks'))

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import sparse, stats  # noqa: E402

import tsz_ksz_joint_resampling as J  # noqa: E402  (pure numpy/pandas; ksz_mask, ksz_estimator, readers)

STANDARD = 'DSigma_lensing'          # the v2 filter
CONVENTIONS = ('catalogue_mean', 'subset_mean')
FULL = 'full'
VALID_RTOL = 1e-9                    # as dsigma_lensing_hole._VALID_RTOL (not imported: another session edits it)
SMOKE_TOL = 1e-12
SUMS_TOL = 1e-10                     # sums route against the direct estimator (W1)
HOLE_NAME_TOL = 0.005                # radius in the filter name against r_hole_arcmin [arcmin]
HOLE_NAME = re.compile(r'^' + STANDARD + r'_hole([0-9]+(?:\.[0-9]+)?)$')
CAP = 'diskring'                     # the CAP: the standard filter of the CAP family (config standard)
CAP_HOLE_NAME = re.compile(r'^' + CAP + r'_hole([0-9]+(?:\.[0-9]+)?)$')   # the central-hole CAP
_SHARED: Dict = {}


##################################################################################
# Inputs

def standard_of(cfg: Dict) -> str:
    """The standard filter of the config: ``DSigma_lensing`` (the v2 filter, default) or ``diskring`` (the CAP).

    Raises:
        ValueError: If ``standard`` is neither; if it is the CAP and the config does not set ``production_guard:
            false`` (the production guard does not apply: there is no production kSZ stack at these apertures); if
            ``production_guard`` is set for the v2 filter (its guard always runs).
    """
    std = cfg.get('standard', STANDARD)
    if std not in (STANDARD, CAP):
        raise ValueError(f"standard must be {STANDARD} or {CAP}, got {std!r}")
    if std == CAP and cfg.get('production_guard', True) is not False:
        raise ValueError(f"standard {CAP}: the production guard does not apply (no production kSZ stack of the CAP "
                         "at these apertures); say so with production_guard: false")
    if std == STANDARD and 'production_guard' in cfg:
        raise ValueError(f"production_guard is for standard {CAP} only; the {STANDARD} guard always runs")
    return std


def load_filtering(path: str) -> Dict:
    """One per-object filtering ``.npz`` of make_tsz_stacks_yaml.py, with the hole keys when present.

    (tsz_stack.load_filtering and tsz_ksz_joint_resampling.read_tsz_filtering drop valid_bins, r_hole_arcmin and
    hole_edge_index, hence this reader.)

    Args:
        path: ``{filter}_filtering.npz``.

    Returns:
        Dict with filtmap (N, nRAp) float64, filtmask (N, nRAp) float64, radii (nRAp,), edges (nRAp + 1,) or None,
        valid (nRAp,) bool (all True when the file has no valid_bins), r_hole (0 when absent), hole_edge_index
        (None when absent), meta (dict, empty when absent) and path.

    Raises:
        ValueError: On inconsistent shapes.
    """
    with np.load(path, allow_pickle=False) as f:
        fm = np.asarray(f['filtmap'], dtype=np.float64)
        out = {'filtmap': fm, 'filtmask': np.asarray(f['filtmask'], dtype=np.float64),
               'radii': np.asarray(f['RApArcmin'], dtype=np.float64),
               'edges': np.asarray(f['RApEdgesArcmin'], dtype=np.float64) if 'RApEdgesArcmin' in f.files else None,
               'valid': np.asarray(f['valid_bins'], dtype=bool) if 'valid_bins' in f.files
               else np.ones(fm.shape[1], bool),
               'r_hole': float(f['r_hole_arcmin']) if 'r_hole_arcmin' in f.files else 0.,
               'hole_edge_index': int(f['hole_edge_index']) if 'hole_edge_index' in f.files else None,
               'meta': json.loads(str(f['meta'])) if 'meta' in f.files else {}, 'path': os.path.realpath(path),
               'hole_keys': all(k in f.files for k in ('RApEdgesArcmin', 'valid_bins', 'r_hole_arcmin',
                                                       'hole_edge_index')),
               'hole_lensing_edge_index': int(f['hole_lensing_edge_index']) if 'hole_lensing_edge_index' in f.files
               else None,
               'cap_hole_keys': all(k in f.files for k in ('r_hole_arcmin', 'hole_lensing_edge_index'))
               and not any(k in f.files for k in ('valid_bins', 'hole_edge_index'))}
    n, nrap = fm.shape
    if out['filtmask'].shape != (n, nrap) or out['radii'].shape != (nrap,) or out['valid'].shape != (nrap,):
        raise ValueError(f"inconsistent shapes in {path}")
    if out['meta'].get('n_obj') is not None and int(out['meta']['n_obj']) != n:
        raise ValueError(f"{path}: {n} rows, meta n_obj = {out['meta']['n_obj']}")
    return out


def check_bins(f: Dict, name: str) -> Dict:
    """Validate the valid bins of a filtering and the content of its invalid columns.

    The last aperture (the point-source test) must be valid; valid_bins must equal edges[:-1] >= r_hole (1 - 1e-9)
    when the edges are known; r_hole must equal edges[hole_edge_index] when both are given; the invalid columns of
    filtmap must be all zero or all NaN; the valid columns must be finite.

    Returns:
        A record: n_valid, invalid_fill ('none', 'zero' or 'nan').

    Raises:
        ValueError: On any violation.
    """
    valid = f['valid']
    if not valid[-1]:
        raise ValueError(f"{name}: the last aperture is not valid (the point-source test uses it)")
    if f['edges'] is not None and (f['r_hole'] > 0 or not np.all(valid)):
        exp = f['edges'][:-1] >= f['r_hole'] * (1 - VALID_RTOL)
        if not np.array_equal(exp, valid):
            raise ValueError(f"{name}: valid_bins {valid.tolist()} differ from edges >= r_hole {exp.tolist()}")
    if f['hole_edge_index'] is not None and f['edges'] is not None:
        if not np.isclose(f['edges'][f['hole_edge_index']], f['r_hole'], rtol=1e-9, atol=0):
            raise ValueError(f"{name}: r_hole {f['r_hole']} is not edges[{f['hole_edge_index']}]")
    fill = 'none'
    inv = f['filtmap'][:, ~valid]
    if inv.size:
        if np.all(inv == 0):
            fill = 'zero'
        elif np.all(np.isnan(inv)):
            fill = 'nan'
        else:
            raise ValueError(f"{name}: invalid columns are neither all zero nor all NaN")
    if not np.all(np.isfinite(f['filtmap'][:, valid])):
        raise ValueError(f"{name}: non-finite values in the valid columns (catalogMask would reject every object)")
    return {'n_valid': int(valid.sum()), 'invalid_fill': fill}


def check_catalogue(meta: Dict, catalogue: str, n_rows: int, what: str, require: bool = True) -> Dict:
    """Refuse a filtering whose meta was made on another catalogue file, a changed one, or other rows.

    Args:
        require: Refuse a meta without catalogue_file (False only for synthetic tests).
    """
    st = os.stat(catalogue)
    rec = {'catalogue': os.path.realpath(catalogue), 'size': int(st.st_size), 'mtime': float(st.st_mtime),
           'n_rows': int(n_rows)}
    bad = []
    if require and 'catalogue_file' not in meta:
        raise ValueError(f"{what}: the filtering meta has no catalogue_file")
    if 'catalogue_file' in meta:
        if os.path.realpath(meta['catalogue_file']) != rec['catalogue']:
            bad.append(f"catalogue file {meta['catalogue_file']}")
        if meta.get('catalogue_size') != st.st_size:
            bad.append('size')
        if meta.get('catalogue_mtime') is None or abs(float(meta['catalogue_mtime']) - st.st_mtime) > 1e-3:
            bad.append('mtime')
    if bad:
        raise ValueError(f"{what}: not made on {catalogue} as it is now ({', '.join(bad)})")
    return rec


def file_info(path: str) -> Dict:
    st = os.stat(path)
    return {'path': os.path.realpath(path), 'size': int(st.st_size), 'mtime': float(st.st_mtime)}


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def filtering_path(cfg: Dict, spec: Dict, filt: str, tsz_root: Optional[str] = None, limit: str = '') -> str:
    """The filtering .npz of one sample and filter name (config ``filtering``)."""
    fc = cfg['filtering']
    return fc['template'].format(tsz_root=tsz_root or cfg['output']['root'], filter=filt, map_tag=fc['map_tag'],
                                 mask_tag=fc['mask_tag'], positions=fc.get('positions', 'data'),
                                 field=fc.get('field', 'full'), filter_cut=fc.get('filter_cut', 'no_src_with_cluster_mask'),
                                 limit=limit, cat=spec['cat'])


def production_dir(cfg: Dict, spec: Dict) -> str:
    p = cfg['production']
    return p['template'].format(ksz_root=p['root'], sub=spec.get('sub', ''), cat=spec['cat'])


def production_filter(cfg: Dict, spec: Dict, limit: Optional[int] = None) -> Dict:
    """The production per-object text files of the v2 filter, in load_filtering's layout (every bin valid)."""
    kdir = production_dir(cfg, spec)
    if os.path.exists(os.path.join(kdir, 'overlap_flag.txt')):
        raise ValueError(f"{kdir} has an overlap_flag.txt: catalogMask's overlap cut is not reproduced here")
    fm, fk = J.read_ksz_products(kdir, limit=limit)
    radii = np.loadtxt(os.path.join(kdir, f'{STANDARD}_ksz_uniformweight_measured.txt'))[:, 0]
    return {'filtmap': fm, 'filtmask': fk, 'radii': radii, 'edges': None, 'valid': np.ones(fm.shape[1], bool),
            'r_hole': 0., 'hole_edge_index': None, 'meta': {}, 'path': os.path.realpath(kdir), 'hole_keys': False}


##################################################################################
# Estimator

def stacked_mask(f: Dict, extra: Optional[np.ndarray] = None) -> np.ndarray:
    """ThumbStack.catalogMask on the valid bins of a filtering (tsz_ksz_joint_resampling.ksz_mask)."""
    v = f['valid']
    return J.ksz_mask(f['filtmap'][:, v], f['filtmask'][:, v], extra=extra)


def conventions_for(sel: str) -> Tuple[str, ...]:
    """The full sample has the catalogue mean removed; a selection carries both conventions."""
    return ('catalogue_mean',) if sel == FULL else CONVENTIONS


def build_sets(filters: Dict[str, Dict], vR: np.ndarray, keeps: Dict[str, np.ndarray],
               common_mask: bool = False) -> Dict:
    """Stacked mask, mean vR removed and profile of every (filter, selection, convention).

    Args:
        filters: {filter name: load_filtering dict}.
        vR: (N,) catalogue velocities [km/s].
        keeps: {selection name: (N,) bool}; the full sample is added as FULL.
        common_mask: False (default): each filter keeps the objects of its own catalogMask, as production (the v2
            filter's full sample then equals the production stack). True: every filter of a selection stacks the
            objects kept by all filters (the intersection of their masks).

    Returns:
        {(filter, selection, convention): {'mask', 'mu', 'profile' (n_valid,), 'n_rows' (selected rows)}}.
    """
    mu_cat = float(np.mean(vR))
    sels = {FULL: None, **keeps}
    masks = {(fname, s): stacked_mask(f, keep) for fname, f in filters.items() for s, keep in sels.items()}
    if common_mask:
        for s in sels:
            m_all = np.logical_and.reduce([masks[(fname, s)] for fname in filters])
            for fname in filters:
                masks[(fname, s)] = m_all
    out = {}
    for fname, f in filters.items():
        T = f['filtmap'][:, f['valid']]
        for s, keep in sels.items():
            m = masks[(fname, s)]
            for c in conventions_for(s):
                mu = mu_cat if c == 'catalogue_mean' else float(np.mean(vR[keep]))
                out[(fname, s, c)] = {'mask': m, 'mu': mu, 'n_rows': int(len(vR) if keep is None else keep.sum()),
                                      'profile': J.ksz_estimator(T[m], -(vR[m] - mu) / J.C_THUMBSTACK)}
    return out


def block_values(T: np.ndarray, v0: np.ndarray, m: np.ndarray) -> np.ndarray:
    """Per-object columns [m, m v0, m v0^2, m T (nv), m v0 T (nv)] whose weighted sums give the estimator.

    Args:
        T: (n, nv) temperatures (valid bins). v0: (n,) velocities with the catalogue mean removed.
        m: (n,) bool stacked mask.
    """
    mf = m.astype(np.float64)
    mv = mf * v0
    return np.column_stack([mf, mv, mv * v0, T * mf[:, None], T * mv[:, None]])


def profiles_from_sums(S: np.ndarray, d: float) -> np.ndarray:
    """The estimator from weighted sums of block_values, for velocities v = v0 + d.

    Args:
        S: (..., 3 + 2 nv) sums sum_i c_i x_i of the block_values columns.
        d: Velocity shift (shift()): v = -(vR - mu) / c = v0 + d with d = (mu - mu_cat) / c.

    Returns:
        (..., nv) profiles sigma_c(v) sum c v T / sum c v^2.
    """
    nv = (S.shape[-1] - 3) // 2
    n, s1, s2 = S[..., 0], S[..., 1], S[..., 2]
    sT, svT = S[..., 3:3 + nv], S[..., 3 + nv:]
    s1d = s1 + d * n
    s2d = s2 + 2. * d * s1 + d * d * n
    sig = np.sqrt(np.maximum(s2d / n - (s1d / n) ** 2, 0.))
    return (sig / s2d)[..., None] * (svT + d * sT)


def shift(mu: float, mu_cat: float) -> float:
    """d in v = v0 + d, for v = -(vR - mu) / c and v0 = -(vR - mu_cat) / c."""
    return (mu - mu_cat) / J.C_THUMBSTACK


##################################################################################
# Joint resampling

def check_sums_route(sets: Dict, blocks: Dict, U: np.ndarray, vR: np.ndarray, mu_cat: float,
                     tol: float = SUMS_TOL) -> float:
    """Every set's profile from its block sums (the bootstrap and jackknife route) against the direct estimator.

    The block values hold v0 = -(vR - mu_cat) / c; the direct profiles (build_sets) use -(vR - mu) / c. A sign or
    shift error in v0 would leave the profiles and the guard unchanged but make every resample wrong; this check
    catches it.

    Returns:
        The largest relative difference.

    Raises:
        RuntimeError: If any difference exceeds tol (relative to the largest |profile| of the set).
    """
    worst = 0.
    for (fn, sel, c), s in sets.items():
        blk = blocks[sel]
        S = blk['V'][:, blk['cols'][fn]].sum(axis=0)
        p = profiles_from_sums(S, shift(s['mu'], mu_cat))
        dev = float(np.max(np.abs(p - s['profile'])) / np.max(np.abs(s['profile'])))
        worst = max(worst, dev)
        if not dev <= tol:
            raise RuntimeError(f"{fn} {sel} {c}: the sums route differs from the direct estimator by {dev:.3g} "
                               "(velocity sign or shift error)")
    return worst


def build_blocks(filters: Dict[str, Dict], sets: Dict, v0: np.ndarray, sels: Sequence[str]) -> Tuple[np.ndarray, Dict]:
    """The union of stacked objects and, per selection, its rows in the union and its value matrix.

    Returns:
        (union row indices into the catalogue (N_u,), {selection: {'rows': indices into the union or None for all,
        'V': (n_s, sum_f (3 + 2 nv_f)), 'cols': {filter: slice}}}).
    """
    fnames = list(filters)
    union = np.zeros(len(v0), bool)
    for k, s in sets.items():
        union |= s['mask']
    U = np.flatnonzero(union)
    blocks = {}
    for sel in sels:
        any_f = np.zeros(len(U), bool)
        for fn in fnames:
            any_f |= sets[(fn, sel, 'catalogue_mean')]['mask'][U]
        rows = np.flatnonzero(any_f)
        cat_rows = U[rows]
        cols, mats, c0 = {}, [], 0
        for fn in fnames:
            f = filters[fn]
            T = f['filtmap'][cat_rows][:, f['valid']]
            V = block_values(T, v0[cat_rows], sets[(fn, sel, 'catalogue_mean')]['mask'][cat_rows])
            cols[fn] = slice(c0, c0 + V.shape[1])
            c0 += V.shape[1]
            mats.append(V)
        blocks[sel] = {'rows': None if len(rows) == len(U) else rows, 'V': np.hstack(mats), 'cols': cols}
    return U, blocks


def _boot_task(task: Tuple[int, int]) -> Tuple[int, Dict[str, np.ndarray]]:
    start, stop = task
    sh = _SHARED
    n = sh['n']
    C = np.empty((stop - start, n))
    for j, b in enumerate(range(start, stop)):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(sh['seed'], spawn_key=(b,))))
        C[j] = np.bincount(rng.integers(0, n, size=n), minlength=n)
    out = {}
    for sel, blk in sh['blocks'].items():
        X = C if blk['rows'] is None else np.take(C, blk['rows'], axis=1)
        out[sel] = X @ blk['V']
    return start, out


def joint_bootstrap(n_union: int, blocks: Dict, n_boot: int, seed: int, nproc: int = 1,
                    batch: int = 8) -> Dict[str, np.ndarray]:
    """Weighted sums of every block over shared object resamples.

    Resample b draws n_union indices with replacement (PCG64(SeedSequence(seed, spawn_key=(b,)))) and every
    block's columns are summed with the multiplicity counts. A batch is a fixed partition of 0..n_boot-1, so the
    result does not depend on nproc (bit for bit) and depends on the batch size only through BLAS rounding.

    Returns:
        {selection: (n_boot, n_columns) sums}.
    """
    out = {sel: np.empty((n_boot, blk['V'].shape[1])) for sel, blk in blocks.items()}
    tasks = [(s, min(s + batch, n_boot)) for s in range(0, n_boot, batch)]
    _SHARED.update(n=int(n_union), seed=int(seed), blocks=blocks)
    try:
        if nproc <= 1:
            results = map(_boot_task, tasks)
            for start, r in results:
                for sel, x in r.items():
                    out[sel][start:start + len(x)] = x
        else:
            with mp.get_context('fork').Pool(nproc) as pool:
                for start, r in pool.imap_unordered(_boot_task, tasks):
                    for sel, x in r.items():
                        out[sel][start:start + len(x)] = x
    finally:
        _SHARED.clear()
    return out


def load_centres(cfg: Dict, sample: str, n_patch: int) -> Tuple[Optional[np.ndarray], Optional[Dict]]:
    """The jackknife patch centres given by the config (``jackknife.centres_file``), or (None, None) without the key.

    ``centres_file`` is a template with ``{tsz_root}`` (output.root) and ``{sample}``; ``centres_key`` (default
    'centres') names the (n_patch, 3) array of unit vectors in that .npz (e.g. the tSZ joint jackknife's
    $TSZ/hole/compare/joint_jk/{sample}.npz). The objects are then assigned to these centres (tsz_stack.kmeans_patches
    with centres=) instead of k-means being fitted, so that patch id i is the same sky patch as in that file.

    Returns:
        (centres, record): record holds the path (real), key, size, mtime and sha256 of the file and of the array.

    Raises:
        ValueError: If the array is not (n_patch, 3) of finite unit vectors.
    """
    jk_cfg = cfg.get('jackknife') or {}
    if not jk_cfg.get('centres_file'):
        return None, None
    path = jk_cfg['centres_file'].format(tsz_root=cfg['output']['root'], sample=sample)
    key = jk_cfg.get('centres_key', 'centres')
    with np.load(path, allow_pickle=False) as f:
        if key not in f.files:
            raise ValueError(f"{path}: no array {key!r} (keys {f.files})")
        c = np.asarray(f[key], dtype=np.float64)
    if c.shape != (n_patch, 3) or not np.all(np.isfinite(c)) or \
            not np.allclose(np.linalg.norm(c, axis=1), 1., rtol=0, atol=1e-9):
        raise ValueError(f"{path}[{key}]: shape {c.shape}, expected ({n_patch}, 3) finite unit vectors "
                         "(jackknife.n_patch must equal the number of given centres)")
    rec = dict(file_info(path), key=key, file_sha256=sha256(path),
               array_sha256=hashlib.sha256(np.ascontiguousarray(c).tobytes()).hexdigest())
    return c, rec


def jackknife_sums(blocks: Dict, labels: np.ndarray, n_patch: int) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Leave-one-patch-out sums of every block.

    Args:
        blocks: build_blocks' blocks. labels: (N_u,) patch of each union object. n_patch: number of patches.

    Returns:
        {selection: (loo sums (n_patch, n_columns), per-patch sums (n_patch, n_columns))}.
    """
    out = {}
    for sel, blk in blocks.items():
        lab = labels if blk['rows'] is None else labels[blk['rows']]
        onehot = sparse.csr_matrix((np.ones(len(lab)), (lab, np.arange(len(lab)))), shape=(n_patch, len(lab)))
        per = np.asarray(onehot @ blk['V'])
        out[sel] = (blk['V'].sum(axis=0)[None, :] - per, per)
    return out


##################################################################################
# Velocity shuffles

def thumbstack_permutation(n: int, i: int) -> np.ndarray:
    """ThumbStack's vshuffle permutation: np.random.seed(i); np.random.permutation(n) (thumbstack.py 1331-1336)."""
    return np.random.RandomState(i).permutation(n)


def vshuffle(T: np.ndarray, v0: np.ndarray, ds: Sequence[float], n_shuffle: int, seed0: int = 0,
             chunk: int = 10) -> np.ndarray:
    """Profiles with the velocities of the stacked objects permuted, as ThumbStack's vshuffle.

    Args:
        T: (n, nv) stacked objects' temperatures. v0: (n,) their velocities (catalogue mean removed).
        ds: Velocity shifts, one per convention (v = v0 + d).
        n_shuffle: Number of permutations; permutation i uses seed seed0 + i.
        chunk: Permutations per matrix product.

    Returns:
        (len(ds), n_shuffle, nv) profiles.
    """
    n = len(v0)
    sumT = T.sum(axis=0)
    out = np.empty((len(ds), n_shuffle, T.shape[1]))
    norms = []
    for d in ds:
        v = v0 + d
        norms.append((np.std(v), np.sum(v ** 2)))
    for s0 in range(0, n_shuffle, chunk):
        idx = range(s0, min(s0 + chunk, n_shuffle))
        P = np.stack([v0[thumbstack_permutation(n, seed0 + i)] for i in idx])
        A = P @ T
        for k, d in enumerate(ds):
            sig, s2 = norms[k]
            out[k, s0:s0 + len(idx)] = sig * (A + d * sumT[None, :]) / s2
    return out


def _shuffle_task(key):
    sh = _SHARED
    fn, sel = key
    m = sh['masks'][key]
    f = sh['filters'][fn]
    T = f['filtmap'][m][:, f['valid']]
    ds = [sh['ds'][(fn, sel, c)] for c in conventions_for(sel)]
    return key, vshuffle(T, sh['v0'][m], ds, sh['n_shuffle'], sh['seed0'])


def all_shuffles(filters: Dict, sets: Dict, v0: np.ndarray, mu_cat: float, n_shuffle: int, seed0: int = 0,
                 nproc: int = 1) -> Dict:
    """vshuffle for every (filter, selection, convention): {key: (n_shuffle, nv)}."""
    keys = sorted({(k[0], k[1]) for k in sets}, key=str)
    _SHARED.update(filters=filters, v0=v0, n_shuffle=int(n_shuffle), seed0=int(seed0),
                   masks={k: sets[(k[0], k[1], 'catalogue_mean')]['mask'] for k in keys},
                   ds={k: shift(s['mu'], mu_cat) for k, s in sets.items()})
    out = {}
    try:
        if nproc <= 1:
            res = map(_shuffle_task, keys)
            for key, r in res:
                for j, c in enumerate(conventions_for(key[1])):
                    out[(key[0], key[1], c)] = r[j]
        else:
            with mp.get_context('fork').Pool(min(nproc, len(keys))) as pool:
                for key, r in pool.imap_unordered(_shuffle_task, keys):
                    for j, c in enumerate(conventions_for(key[1])):
                        out[(key[0], key[1], c)] = r[j]
    finally:
        _SHARED.clear()
    return out


def shuffle_null(profile: np.ndarray, samples: np.ndarray, sigma_boot: np.ndarray) -> Dict:
    """Null statistics of the velocity shuffles (compweight_nulls.py's) and the data against them.

    Returns:
        null_chi2 / null_pte: the shuffle mean against zero with C_shuffle / n (Hartlap); null_max_mean_over_sigma:
        max |mean| / sigma_boot; chi2_vs_shuffle / pte_vs_shuffle: the data with C_shuffle (Hartlap);
        frac_shuffles_ge: the fraction of shuffles whose chi2 with C_shuffle (no Hartlap) is >= the data's; 0 means
        < 1 / (n + 1), not zero.
    """
    n, p = samples.shape
    mean = samples.mean(axis=0)
    C = np.cov(samples, rowvar=False).reshape(p, p)
    h = (n - p - 2.) / (n - 1.) if n > p + 2 else np.nan
    Ci = np.linalg.inv(C)
    null = float(h * mean @ Ci @ mean * n)
    data = float(h * profile @ Ci @ profile)
    per = np.einsum('ij,jk,ik->i', samples, Ci, samples)
    return {'null_chi2': null, 'null_pte': float(stats.chi2.sf(null, p)),
            'null_max_mean_over_sigma': float(np.max(np.abs(mean) / sigma_boot)),
            'chi2_vs_shuffle': data, 'pte_vs_shuffle': float(stats.chi2.sf(data, p)),
            'frac_shuffles_ge': float(np.mean(per >= profile @ Ci @ profile)), 'mean': mean, 'cov': C}


##################################################################################
# Run one sample

def jackknife_cov(samples: np.ndarray) -> np.ndarray:
    """(n-1)/n sum (theta_i - mean)(theta_i - mean)^T of flattened leave-one-out samples."""
    s = samples.reshape(len(samples), -1)
    d = s - s.mean(axis=0)
    return (len(s) - 1.) / len(s) * d.T @ d


def git_state() -> Tuple[Optional[str], Optional[bool]]:
    """(commit, dirty) of this worktree (tsz_selections.git_state, imported lazily)."""
    try:
        from tsz_selections import git_state as gs
        return gs()
    except Exception:
        return None, None


def load_inputs(cfg: Dict, spec: Dict, source: str = 'npz', tsz_root: Optional[str] = None,
                limit: Optional[int] = None) -> Tuple[Dict, Dict]:
    """The filtering of every filter name of a sample. Returns ({filter: dict}, {filter: record}).

    source 'production': the v2 filter's production text files only. source 'npz': each filter from its own
    source, config ``filter_sources`` ({filter name: 'production' | 'npz'}, default 'npz'); the full-run configs
    read the v2 filter (`DSigma_lensing`) from the production kSZ text files and the hole filters from the .npz
    files. All filters must have the catalogue's rows; the point-source flags of each filter are compared with the
    v2 filter's on every row, and more than ``ps_flag_max_differing_rows`` (default 0) differing rows raise.
    """
    std = standard_of(cfg)
    if std != STANDARD and source == 'production':
        raise ValueError(f"standard {std}: no production text files (source 'production' is for {STANDARD})")
    filters, recs = {}, {}
    n_cat = None
    if source == 'production':
        names = [STANDARD]
    else:
        names = list(cfg['filters'])
    srcs = cfg.get('filter_sources') or {}
    if std == CAP:   # the names first, before any file is read
        for name in names:
            if name != CAP and not CAP_HOLE_NAME.match(name):
                raise ValueError(f"{name}: not {CAP} nor {CAP}_hole<radius>")
    for name in names:
        src = 'production' if source == 'production' else srcs.get(name, 'npz')
        if src not in ('production', 'npz'):
            raise ValueError(f"{name}: unknown filter source {src!r}")
        if src == 'production':
            if name != STANDARD or std != STANDARD:
                raise ValueError(f"{name}: only {STANDARD} has production text files")
            f = production_filter(cfg, spec, limit=limit)
        else:
            lim = '' if limit is None else f'_limit{limit}'
            f = load_filtering(filtering_path(cfg, spec, name, tsz_root, lim))
            if f['meta'].get('limit') != limit:
                raise ValueError(f"{name}: {f['path']} has limit {f['meta'].get('limit')}, expected {limit}")
            lax = bool(cfg.get('allow_missing_catalogue_meta', False))
            for key in ('map_tag', 'mask_tag'):
                if key not in f['meta'] and not lax:
                    raise ValueError(f"{name}: {f['path']} meta has no {key}")
                if key in f['meta'] and f['meta'][key] != cfg['filtering'][key]:
                    raise ValueError(f"{name}: {f['path']} has {key} {f['meta'][key]}, not "
                                     f"{cfg['filtering'][key]}")
        if std == CAP:
            if f['meta'].get('filterType') != name:
                raise ValueError(f"{name}: {f['path']} meta filterType is {f['meta'].get('filterType')!r}")
            if name != CAP:
                mh = CAP_HOLE_NAME.match(name)
                if not mh:
                    raise ValueError(f"{name}: not {CAP} nor {CAP}_hole<radius>")
                if not f['cap_hole_keys']:
                    raise ValueError(f"{name}: {f['path']} lacks the central-hole CAP keys (r_hole_arcmin, "
                                     "hole_lensing_edge_index) or has the central-hole v2 filter's")
                if abs(float(mh.group(1)) - f['r_hole']) > HOLE_NAME_TOL:
                    raise ValueError(f"{name}: r_hole_arcmin {f['r_hole']:.6g} differs from the name's radius by more "
                                     f"than {HOLE_NAME_TOL}'")
                if not np.all(f['valid']) or not f['r_hole'] < float(np.min(f['radii'])):
                    raise ValueError(f"{name}: a central-hole CAP has every bin valid and r_hole < the smallest R")
                import tsz_stack
                edges, ie = tsz_stack.cap_hole_reference_edges(), f['hole_lensing_edge_index']
                if not (0 <= ie < len(edges) and np.isclose(edges[ie], f['r_hole'], rtol=1e-9, atol=0.)):
                    raise ValueError(f"{name}: r_hole_arcmin {f['r_hole']} is not lensing bin edge {ie} of "
                                     f"{np.round(edges, 6).tolist()}")
            elif f['hole_keys'] or f['cap_hole_keys']:
                raise ValueError(f"{name}: {f['path']} carries hole keys")
        elif name != STANDARD:
            mh = HOLE_NAME.match(name)
            if not mh:
                raise ValueError(f"{name}: not {STANDARD} nor {STANDARD}_hole<radius>")
            if not f['hole_keys']:
                raise ValueError(f"{name}: {f['path']} lacks the hole keys (RApEdgesArcmin, valid_bins, "
                                 "r_hole_arcmin, hole_edge_index)")
            if abs(float(mh.group(1)) - f['r_hole']) > HOLE_NAME_TOL:
                raise ValueError(f"{name}: r_hole_arcmin {f['r_hole']:.6g} differs from the name's radius by more "
                                 f"than {HOLE_NAME_TOL}'")
        rec = check_bins(f, name)
        rec.update(path=f['path'], source=src, r_hole_arcmin=f['r_hole'], valid_bins=f['valid'].tolist())
        if n_cat is None:
            n_cat = len(f['filtmap'])
        elif len(f['filtmap']) != n_cat:
            raise ValueError(f"{name}: {len(f['filtmap'])} rows, other filters {n_cat}")
        filters[name], recs[name] = f, rec
    if std in filters:
        ps0 = np.abs(filters[std]['filtmask'][:, -1]) < 1.
        for name, f in filters.items():
            d = int(np.sum((np.abs(f['filtmask'][:, -1]) < 1.) ^ ps0))
            recs[name]['ps_flag_rows_differing_from_standard'] = d
            if d > int(cfg.get('ps_flag_max_differing_rows', 0)):
                raise ValueError(f"{name}: point-source flags differ from {std}'s on {d} rows (allowed "
                                 f"{int(cfg.get('ps_flag_max_differing_rows', 0))}): the rows may not be aligned")
    return filters, recs


def run_sample(cfg: Dict, sample: str, spec: Dict, source: str = 'npz', n_boot: Optional[int] = None,
               nproc: int = 1, write: bool = True, tsz_root: Optional[str] = None, limit: Optional[int] = None,
               guard: bool = True) -> Dict:
    """Every filter, selection and convention of one sample (module docstring).

    Args:
        cfg: Config. sample: Sample name. spec: Its config entry (cat, sub, r_V, catalogue).
        source: 'npz' (the driver's filtering) or 'production' (the production text files of the v2 filter).
        n_boot: Overrides cfg n_boot. nproc: Processes. write: Write the outputs.
        tsz_root: Root of the filtering files (default output.root). limit: Read the first rows only (smoke).
        guard: Check the v2 filter's full-sample profile against production first (skipped with limit).

    Returns:
        A result dict (sets, bootstrap/jackknife/shuffle profiles, per-filter arrays, rows of the tables).
    """
    t0 = time.time()
    std = standard_of(cfg)
    n_boot = int(cfg.get('n_boot', 10000) if n_boot is None else n_boot)
    vR_all = J.read_velocities(spec['catalogue'])
    filters, recs = load_inputs(cfg, spec, source, tsz_root, limit)
    n_rows = len(next(iter(filters.values()))['filtmap'])
    if limit is None and n_rows != len(vR_all):
        raise ValueError(f"{sample}: {len(vR_all)} catalogue rows, {n_rows} per-object rows")
    if std not in filters:
        raise ValueError(f"{sample}: {std} must be among the filters (the guard and the row alignment need it)")
    lax = bool(cfg.get('allow_missing_catalogue_meta', False))
    for name, f in filters.items():
        if recs[name]['source'] == 'npz':
            recs[name]['catalogue'] = check_catalogue(f['meta'], spec['catalogue'], len(vR_all), f"{sample} {name}",
                                                      require=not lax)
    mu_cat = float(np.mean(vR_all))                  # zeroV over the whole catalogue, before any limit
    vR = vR_all[:n_rows]
    v0 = -(vR - mu_cat) / J.C_THUMBSTACK
    print(f"[hole-ksz] {sample}: {n_rows} rows; filters {list(filters)} "
          f"(valid bins {[r['n_valid'] for r in recs.values()]}); read in {time.time() - t0:.0f} s", flush=True)

    # selections
    keeps, sel_info = {}, {}
    if cfg.get('selections'):
        from tsz_selections import load_selection
        for sel in cfg['selections']:
            p = cfg['selection_template'].format(tsz_root=cfg['output']['root'], cat=spec['cat'], sel=sel)
            keep, meta, _ = load_selection(p, spec['catalogue'], n_obj=len(vR_all))
            keeps[sel] = np.asarray(keep, bool)[:n_rows]
            sel_info[sel] = {'path': os.path.realpath(p), 'n_keep': int(keep.sum()),
                             'definition': meta.get('definition')}
    sels = [FULL] + list(keeps)
    common = bool(cfg.get('common_mask', False))
    sets = build_sets(filters, vR, keeps, common_mask=common)

    # guard: the v2 filter's full sample, with its own catalogMask, reproduces production
    checks = {}
    if std != STANDARD:
        checks['production_guard'] = (f'not applicable: the standard filter {std} comes from the driver .npz '
                                      '(no production kSZ stack at these apertures; production_guard: false)')
        print(f"[hole-ksz] {sample}: production guard not applicable ({std} from the driver .npz)", flush=True)
    elif STANDARD in filters and guard and limit is None:
        prod = np.loadtxt(os.path.join(production_dir(cfg, spec), f'{STANDARD}_ksz_uniformweight_measured.txt'))
        f = filters[STANDARD]
        if not np.allclose(prod[:, 0], f['radii'], rtol=1e-12, atol=0):
            raise ValueError(f"{sample}: radii {f['radii']} differ from production {prod[:, 0]}")
        own = (sets[(STANDARD, FULL, 'catalogue_mean')]['profile'] if not common else
               build_sets({STANDARD: f}, vR, {})[(STANDARD, FULL, 'catalogue_mean')]['profile'])
        dev = float(np.max(np.abs(own / prod[:, 1] - 1.)))
        checks['production_full_max_rel'] = dev
        tol = float(cfg['production'].get('tol', 1e-10))
        print(f"[hole-ksz] {sample}: {STANDARD} full sample vs production max rel {dev:.3g} (tol {tol:g})", flush=True)
        if not dev <= tol:
            raise RuntimeError(f"{sample}: the {STANDARD} full-sample profile differs from production by {dev:.3g}")
    else:
        why = 'limit (smoke rows)' if limit is not None else 'guard=False'
        checks['production_guard'] = f'skipped: {why}'
        print(f"[hole-ksz] {sample}: the production guard is SKIPPED ({why})", flush=True)

    # bootstrap, shared by every set
    t1 = time.time()
    U, blocks = build_blocks(filters, sets, v0, sels)
    checks['sums_route_max_rel'] = check_sums_route(sets, blocks, U, vR, mu_cat)
    raw = joint_bootstrap(len(U), blocks, n_boot, int(cfg['seed']), nproc, int(cfg.get('boot_batch', 8)))
    t_boot = time.time() - t1
    print(f"[hole-ksz] {sample}: {n_boot} joint resamples over {len(U)} objects in {t_boot:.1f} s", flush=True)

    # jackknife
    jk_cfg = cfg.get('jackknife') or {}
    do_jk = bool(jk_cfg.get('enabled', True))
    jk_raw, n_patch, jk_centres, centres_rec = None, None, None, None
    if do_jk:
        import tsz_stack
        t2 = time.time()
        n_patch = int(jk_cfg.get('n_patch', 100))
        given, centres_rec = load_centres(cfg, sample, n_patch)
        cat = tsz_stack.read_catalogue(spec['catalogue'], {'ra': 0, 'dec': 1})
        ra, dec = cat['ra'][:n_rows][U], cat['dec'][:n_rows][U]
        if given is None:
            labels, jk_centres = tsz_stack.kmeans_patches(ra, dec, n_patch, seed=int(jk_cfg.get('seed', 1)),
                                                          n_iter=int(jk_cfg.get('n_iter', 50)),
                                                          n_sample=int(jk_cfg.get('n_sample', 200000)))
        else:   # assigned to the given centres (e.g. the tSZ joint jackknife's), not fitted
            labels, jk_centres = tsz_stack.kmeans_patches(ra, dec, n_patch, centres=given)
        jk_raw = jackknife_sums(blocks, labels, n_patch)
        print(f"[hole-ksz] {sample}: jackknife on {n_patch} patches "
              f"({'fitted' if given is None else 'given centres ' + centres_rec['path']}) in {time.time() - t2:.1f} s",
              flush=True)

    # shuffles
    t3 = time.time()
    n_sh = int(cfg.get('n_vshuffle', 200))
    shuf = all_shuffles(filters, sets, v0, mu_cat, n_sh, int(cfg.get('vshuffle_seed0', 0)), nproc) if n_sh else {}
    print(f"[hole-ksz] {sample}: {n_sh} velocity shuffles of {len(sets)} sets in {time.time() - t3:.1f} s", flush=True)

    # per set
    factor = tau_factor(cfg, spec)
    per = {}
    for key, s in sets.items():
        fn, sel, c = key
        blk = blocks[sel]
        d = shift(s['mu'], mu_cat)
        b = profiles_from_sums(raw[sel][:, blk['cols'][fn]], d)
        r = {'profile': s['profile'], 'boot': b, 'mu': s['mu'], 'n_stacked': int(s['mask'].sum()),
             'n_rows': s['n_rows']}
        if jk_raw is not None:
            loo, patch = jk_raw[sel]
            r['jk'] = profiles_from_sums(loo[:, blk['cols'][fn]], d)
            r['jk_ok'] = patch[:, blk['cols'][fn]][:, 0] > 0
        if shuf:
            r['shuffle'] = shuf[key]
        per[key] = r
    res = {'sample': sample, 'filters': filters, 'recs': recs, 'sets': sets, 'per': per, 'sels': sels,
           'sel_info': sel_info, 'n_boot': n_boot, 'n_patch': n_patch, 'n_shuffle': n_sh, 'n_union': len(U),
           'tau_per_uK': factor, 'checks': checks, 'mu_cat': mu_cat,
           'timing_s': {'total': time.time() - t0, 'bootstrap': t_boot}, 'jk_centres': jk_centres,
           'jk_centres_record': centres_rec,
           'overlap': {(fn, sel): (int(np.sum(sets[(fn, sel, 'catalogue_mean')]['mask']
                                              & ~sets[(std, sel, 'catalogue_mean')]['mask'])),
                                   int(np.sum(sets[(std, sel, 'catalogue_mean')]['mask']
                                              & ~sets[(fn, sel, 'catalogue_mean')]['mask'])))
                       for fn in filters for sel in sels}}
    res['arrays'], res['rows'], res['summary'] = assemble(cfg, res, spec)
    res['joint_filters'] = joint_filters(res)
    res['timing_s']['total'] = time.time() - t0
    if write:
        write_outputs(cfg, res, spec)
    return res


def tau_factor(cfg: Dict, spec: Dict) -> float:
    """tsz_ksz_ratio.tau_per_uK with the config's constants (imported lazily)."""
    from tsz_ksz_ratio import tau_per_uK
    c = cfg['conversion']
    return float(tau_per_uK(float(spec['r_V']), float(c['T_CMB_K']), float(c['v_los_km_s']), float(c['c_km_s'])))


def set_label(sel: str, conv: str) -> str:
    return f"{sel}|{conv}"


def _significance(d: np.ndarray, cov: np.ndarray, n: Optional[int]) -> Dict:
    import tsz_stack
    return tsz_stack.significance(d, cov, n)


def assemble(cfg: Dict, res: Dict, spec: Dict) -> Tuple[Dict, List[Dict], List[Dict]]:
    """Per-filter arrays (joint over that filter's sets) and the table rows."""
    arrays, rows, summary = {}, [], []
    factor = res['tau_per_uK']
    r_min = float(cfg.get('outer_r_min', 2.875))
    for fn, f in res['filters'].items():
        keys = [(fn, s, c) for s in res['sels'] for c in conventions_for(s)]
        valid = f['valid']
        R0 = f['radii'][valid]
        nv = len(R0)
        outer = R0 >= r_min - 1e-9
        n_out = cfg.get('outer_n_bins')
        if not np.all(valid[f['radii'] >= r_min - 1e-9]) or not outer.any() or \
                (n_out is not None and int(outer.sum()) != int(n_out)):
            raise ValueError(f"{fn}: the bins R0 >= {r_min}' are not {n_out or 'some'} bins valid for this filter")
        prof = np.stack([res['per'][k]['profile'] for k in keys])
        boot = np.stack([res['per'][k]['boot'] for k in keys], axis=1)          # (n_boot, n_sets, nv)
        cov_b = np.cov(boot.reshape(len(boot), -1), rowvar=False)
        err_b = np.sqrt(np.diag(cov_b)).reshape(len(keys), nv)
        a = {'R0': R0, 'outer6_bins': outer, 'RApArcmin_all': f['radii'], 'valid_bins': valid,
             'n_stacked_only_this_filter': np.array([res['overlap'][(fn, k[1])][0] for k in keys]),
             'n_stacked_only_standard': np.array([res['overlap'][(fn, k[1])][1] for k in keys]), 'r_hole_arcmin': np.array(f['r_hole']),
             'hole_edge_index': np.array(-1 if f['hole_edge_index'] is None else f['hole_edge_index']),
             'set_labels': np.array([set_label(k[1], k[2]) for k in keys]),
             'profile_uK': prof, 'profile_tau': prof * factor, 'tau_per_uK': np.array(factor),
             'err_boot_uK': err_b, 'err_boot_tau': err_b * factor, 'cov_boot_uK2': cov_b,
             'cov_boot_tau2': cov_b * factor ** 2,
             'n_stacked': np.array([res['per'][k]['n_stacked'] for k in keys]),
             'n_selected_rows': np.array([res['per'][k]['n_rows'] for k in keys]),
             'mean_vR_removed_km_s': np.array([res['per'][k]['mu'] for k in keys])}
        if f['edges'] is not None:
            a['RApEdgesArcmin'] = f['edges']
        if f.get('hole_lensing_edge_index') is not None:   # the central-hole CAP
            a['hole_lensing_edge_index'] = np.array(f['hole_lensing_edge_index'])
        if cfg.get('save_samples', True):
            a['boot_samples_uK'] = boot
        # the joint covariance per convention across (selection, bin): the full sample, then each selection
        for conv in CONVENTIONS:
            idx = [i for i, k in enumerate(keys) if k[1] == FULL or k[2] == conv]
            cols = np.concatenate([np.arange(i * nv, (i + 1) * nv) for i in idx])
            a[f'cov_boot_{conv}_uK2'] = cov_b[np.ix_(cols, cols)]
            a[f'set_labels_{conv}'] = a['set_labels'][idx]
        has_jk = 'jk' in res['per'][keys[0]]
        if has_jk:
            ok_any = np.zeros(res['n_patch'], bool)
            for k in keys:
                ok_any |= res['per'][k]['jk_ok']
            jks = np.stack([res['per'][k]['jk'] for k in keys], axis=1)[ok_any]
            cov_j = jackknife_cov(jks)
            a['cov_jk_uK2'] = cov_j
            a['jk_patches_used'] = ok_any
            if cfg.get('save_samples', True):
                a['jk_samples_uK'] = jks
            err_j = np.empty_like(err_b)
            n_used = []
            for i, k in enumerate(keys):
                ok = res['per'][k]['jk_ok']
                n_used.append(int(ok.sum()))
                err_j[i] = np.sqrt(np.diag(jackknife_cov(res['per'][k]['jk'][ok])))
            a['err_jk_uK'] = err_j
            a['n_jk_patches'] = np.array(n_used)
        if res['n_shuffle']:
            a['shuffle_samples_uK'] = np.stack([res['per'][k]['shuffle'] for k in keys])
        for i, k in enumerate(keys):
            r = res['per'][k]
            p = r['profile']
            cov_k = cov_b[i * nv:(i + 1) * nv, i * nv:(i + 1) * nv]
            sig = _significance(p, cov_k, res['n_boot'])
            ones, o6 = np.ones(nv), outer.astype(float)
            ov = res['overlap'][(fn, k[1])]
            row_s = {'sample': res['sample'], 'filter': fn, 'r_hole_arcmin': f['r_hole'], 'n_valid_bins': nv,
                     'selection': k[1], 'convention': k[2], 'n_selected_rows': r['n_rows'],
                     'n_stacked': r['n_stacked'], 'n_stacked_only_this_filter': ov[0],
                     'n_stacked_only_standard': ov[1], 'mean_vR_removed_km_s': r['mu'],
                     'ksz_sum_outer6_uK': float(o6 @ p), 'ksz_sum_outer6_err_boot_uK': float(np.sqrt(o6 @ cov_k @ o6)),
                     'tau_sum_outer6': float(o6 @ p * factor),
                     'tau_sum_outer6_err_boot': float(np.sqrt(o6 @ cov_k @ o6) * factor),
                     'tau_sum_valid_not_comparable': float(ones @ p * factor),
                     'tau_sum_valid_not_comparable_err_boot': float(np.sqrt(ones @ cov_k @ ones) * factor),
                     'chi2_boot': sig['chi2'], 'pte_boot': sig['pte'], 'snr_total_boot': sig['snr_total']}
            err_jk = None
            if has_jk:
                err_jk = a['err_jk_uK'][i]
                ok = r['jk_ok']
                cj = jackknife_cov(r['jk'][ok])
                sj = _significance(p, cj, int(ok.sum()))
                row_s.update(chi2_jk=sj['chi2'], pte_jk=sj['pte'], n_jk_patches=int(ok.sum()),
                             ksz_sum_outer6_err_jk_uK=float(np.sqrt(o6 @ cj @ o6)),
                             err_jk_over_boot_median=float(np.median(err_jk / err_b[i])),
                             err_jk_over_boot_min=float(np.min(err_jk / err_b[i])),
                             err_jk_over_boot_max=float(np.max(err_jk / err_b[i])))
            sh = None
            if res['n_shuffle']:
                sh = shuffle_null(p, r['shuffle'], err_b[i])
                row_s.update({k2: v for k2, v in sh.items() if k2 not in ('mean', 'cov')})
                row_s['n_shuffle'] = res['n_shuffle']
            summary.append(row_s)
            for j in range(nv):
                row = {'sample': res['sample'], 'filter': fn, 'selection': k[1], 'convention': k[2], 'R0': R0[j],
                       'profile_uK': p[j], 'err_boot_uK': err_b[i, j]}
                if err_jk is not None:
                    row['err_jk_uK'] = err_jk[j]
                row.update(tau=p[j] * factor, err_tau_boot=err_b[i, j] * factor, snr_boot=p[j] / err_b[i, j])
                if sh is not None:
                    row.update(shuffle_mean_uK=sh['mean'][j], shuffle_std_uK=float(np.sqrt(sh['cov'][j, j])))
                row['n_stacked'] = r['n_stacked']
                rows.append(row)
        arrays[fn] = a
    return arrays, rows, summary


def joint_filters(res: Dict) -> Dict:
    """The full sample across (filter, bin): profile, bootstrap (and jackknife) covariance, labels."""
    keys = [(fn, FULL, 'catalogue_mean') for fn in res['filters']]
    prof = np.concatenate([res['per'][k]['profile'] for k in keys])
    boot = np.concatenate([res['per'][k]['boot'] for k in keys], axis=1)
    labels = np.array([f"{k[0]}|{r:g}" for k in keys for r in res['filters'][k[0]]['radii'][res['filters'][k[0]]['valid']]])
    out = {'profile_uK': prof, 'cov_boot_uK2': np.cov(boot, rowvar=False), 'block_labels': labels,
           'filters': np.array(list(res['filters'])),
           'n_valid': np.array([int(res['filters'][fn]['valid'].sum()) for fn in res['filters']]),
           'tau_per_uK': np.array(res['tau_per_uK'])}
    if 'jk' in res['per'][keys[0]]:
        ok = np.zeros(res['n_patch'], bool)
        for k in keys:
            ok |= res['per'][k]['jk_ok']
        jk = np.concatenate([res['per'][k]['jk'] for k in keys], axis=1)[ok]
        out['cov_jk_uK2'] = jackknife_cov(jk)
    return out


def write_outputs(cfg: Dict, res: Dict, spec: Dict) -> None:
    """The per-filter .npz and tables and the joint-filter .npz of one sample (inside output.root)."""
    import tsz_stack
    from tsz_pilot_summary import write_table
    root = cfg['output']['root']
    out_dir = output_dir(cfg)
    commit, dirty = git_state()
    std = standard_of(cfg)
    meta = {'sample': res['sample'], 'spec': spec, 'config': cfg, 'inputs': res['recs'],
            'catalogue': file_info(spec['catalogue']), 'selections': res['sel_info'],
            'production_dir': production_dir(cfg, spec) if std == STANDARD else None, 'checks': res['checks'],
            'common_mask': bool(cfg.get('common_mask', False)), 'n_boot': res['n_boot'], 'seed': cfg['seed'], 'n_patch': res['n_patch'], 'n_vshuffle': res['n_shuffle'],
            'vshuffle_seed0': cfg.get('vshuffle_seed0', 0), 'n_union': res['n_union'],
            'mean_vR_catalogue_km_s': res['mu_cat'], 'constants': dict(cfg['conversion'], r_V=spec['r_V']),
            'tau_per_uK': res['tau_per_uK'], 'git_commit': commit, 'git_dirty': dirty,
            'script': {'path': os.path.abspath(__file__), 'sha256': sha256(os.path.abspath(__file__))},
            'timing_s': res['timing_s'], 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z',
            'what': WHAT}
    note_x = NOTE
    if std != STANDARD:   # the CAP family: its own standard and outer bins
        r_min = float(cfg.get('outer_r_min', 2.875))
        meta.update(standard=std, what=WHAT.replace(NOTE, '') + cap_note(r_min))
        note_x = cap_note(r_min)
    extra = {}
    if res.get('jk_centres_record') is not None:   # jackknife.centres_file: patches assigned to given centres
        # never overwrite (e.g. a rerun, or a copied config pointing at $TSZ/hole/ksz/): checked before any write
        for p in [os.path.join(out_dir, res['sample'], fn, 'ksz_hole.npz') for fn in res['arrays']] + \
                [os.path.join(out_dir, res['sample'], 'joint_filters_full.npz')]:
            if os.path.exists(p):
                raise FileExistsError(f"{p} exists: with jackknife.centres_file nothing is overwritten (choose a "
                                      "new output.dir)")
        meta['jackknife_centres'] = res['jk_centres_record']
        meta['what'] = CENTRES_NOTE + meta['what']
        note_x = CENTRES_NOTE + note_x
        extra['jk_centres'] = res['jk_centres']
    for fn, a in res['arrays'].items():
        d = os.path.join(out_dir, res['sample'], fn)
        tsz_stack.save_npz_atomic(os.path.join(d, 'ksz_hole.npz'), root,
                                  meta=np.array(json.dumps(dict(meta, filter=fn), default=str)), **a, **extra)
        note = (f"kSZ, ksz_uniformweight, {fn} (r_hole = {res['filters'][fn]['r_hole']:g}'), {res['sample']} "
                f"(tsz_hole_ksz.py, {datetime.date.today().isoformat()}): valid bins only; errors from {res['n_boot']} "
                f"joint bootstrap resamples (and a {res['n_patch']}-patch jackknife); {res['n_shuffle']} velocity shuffles "
                "(ThumbStack's vshuffle). Conventions (decision S34, open): catalogue_mean = the whole catalogue's mean "
                "vR removed; subset_mean = the selection's own. tau = T_kSZ / (r_V T_CMB v_los / c). " + note_x)
        write_table([r for r in res['rows'] if r['filter'] == fn], os.path.join(d, 'profiles'), root, note)
        write_table([r for r in res['summary'] if r['filter'] == fn], os.path.join(d, 'summary'), root, note)
    jf = res['joint_filters']
    tsz_stack.save_npz_atomic(os.path.join(out_dir, res['sample'], 'joint_filters_full.npz'), root,
                              meta=np.array(json.dumps(dict(meta, what='full sample across (filter, bin). ' + meta['what']),
                                                       default=str)),
                              **jf, **extra)
    print(f"[hole-ksz] {res['sample']}: wrote {os.path.join(out_dir, res['sample'])}", flush=True)


NOTE = ("Saved covariances are raw (bootstrap and shuffle np.cov ddof = 1, jackknife (n - 1) / n), no Hartlap "
        "factor; chi2_boot, chi2_jk, null_chi2 and chi2_vs_shuffle apply the Hartlap factor, frac_shuffles_ge does not "
        "(0 means < 1 / (n_vshuffle + 1)). tau_sum_valid_not_comparable sums a filter's own valid bins and is not "
        "comparable between filters; ksz_sum_outer6 / tau_sum_outer6 (R0 >= 2.875', six bins valid for every filter) "
        "are. n_stacked_only_this_filter / n_stacked_only_standard: objects in this filter's stacked mask and not in "
        "the v2 filter's, and the reverse, for the same selection.")
CENTRES_NOTE = ("Jackknife patches: the union objects ASSIGNED to the given centres of jackknife.centres_file (meta "
                "jackknife_centres, array jk_centres), not fitted by k-means. ")
WHAT = ("ksz_uniformweight on the valid bins; sets labelled selection|convention; covariances joint over (set, bin) "
        "in set_labels order. In the bootstrap and the jackknife the mean velocity removed, the stacked mask and the "
        "patches are fixed (std(v) and the sums are recomputed); the joint jackknife covariance across many sets has "
        "rank <= n_patch - 1 and is not invertible with 100 patches. " + NOTE)


def cap_note(r_min: float) -> str:
    """NOTE for the CAP family (config standard: diskring)."""
    return (NOTE.replace("(R0 >= 2.875', six bins valid for every filter)", f"(R0 >= {r_min:g}', every filter's bins)")
            .replace("the v2 filter's", "the CAP's (diskring)"))


def output_dir(cfg: Dict) -> str:
    return (cfg['output'].get('dir') or '{tsz_root}/hole/ksz').format(tsz_root=cfg['output']['root'])


##################################################################################
# Checks

def _rel_to_max(a: np.ndarray, ref: np.ndarray) -> float:
    """max |a - ref| / max |ref| per column, maximised over columns."""
    a, ref = np.atleast_2d(a), np.atleast_2d(ref)
    return float(np.max(np.max(np.abs(a - ref), axis=0) / np.max(np.abs(ref), axis=0)))


def thumbstack_bootstrap(T: np.ndarray, v: np.ndarray, iboot: Sequence[int]) -> np.ndarray:
    """ThumbStack's own bootstrap of one stacked set (thumbstack.py 1308-1321): np.random.seed(b);
    np.random.choice(n, n) over the stacked objects. For the checks only."""
    n = len(v)
    out = []
    for b in iboot:
        rs = np.random.RandomState(b)
        j = rs.choice(np.arange(n), size=n, replace=True)
        out.append(J.ksz_estimator(T[j], v[j]))
    return np.array(out)


def check_production(cfg: Dict, samples: Sequence[str], n_boot: int, nproc: int) -> Dict:
    """--check production (module docstring); returns the record, with 'failed' listing the failures."""
    if standard_of(cfg) != STANDARD:
        raise ValueError(f"--check production is for standard {STANDARD} only")
    tol = float(cfg['production'].get('tol', 1e-10))
    ck = cfg.get('check') or {}
    rec, failed = {}, []
    for sample in samples:
        spec = cfg['samples'][sample]
        try:
            res = run_sample(cfg, sample, spec, source='production', n_boot=n_boot, nproc=nproc, write=False,
                             guard=True)
        except (RuntimeError, ValueError) as e:      # one bad sample does not stop the others
            failed.append(f"{sample}: {e!r}")
            rec[sample] = {'error': repr(e)}
            continue
        r = {'production_full_max_rel': res['checks']['production_full_max_rel'],
             'sums_route_max_rel': res['checks']['sums_route_max_rel'], 'n_boot': n_boot,
             'timing_s': res['timing_s'], 'n_union': res['n_union']}
        kdir = production_dir(cfg, spec)
        cprod = np.loadtxt(os.path.join(kdir, f'cov_{STANDARD}_ksz_uniformweight_bootstrap.txt'))
        pf = res['per'][(STANDARD, FULL, 'catalogue_mean')]
        r['err_joint_boot_over_production'] = (np.std(pf['boot'], axis=0, ddof=1) / np.sqrt(np.diag(cprod))).tolist()
        if 'jk' in pf:
            r['err_jk_over_production_boot'] = (np.sqrt(np.diag(jackknife_cov(pf['jk'][pf['jk_ok']])))
                                                / np.sqrt(np.diag(cprod))).tolist()
        f = res['filters'][STANDARD]
        vR = J.read_velocities(spec['catalogue'])
        mu_cat = float(np.mean(vR))
        for sel in res['sels'][1:]:
            out = {}
            drv = ck.get('selection_driver')
            if drv:
                ddir = drv.format(ksz_root=cfg['production']['root'], sel=sel, sub=spec.get('sub', ''), cat=spec['cat'])
                mfile = os.path.join(ddir, f'{STANDARD}_ksz_uniformweight_measured.txt')
                if os.path.isfile(mfile):
                    s = res['per'][(STANDARD, sel, 'catalogue_mean')]
                    out['catalogue_mean_vs_driver'] = float(np.max(np.abs(s['profile'] / np.loadtxt(mfile)[:, 1] - 1)))
                    shf = os.path.join(ddir, f'{STANDARD}_ksz_uniformweight_vshuffle_samples.txt')
                    if os.path.isfile(shf) and 'shuffle' in s:
                        ref = np.loadtxt(shf)
                        nn = min(len(ref), len(s['shuffle']))
                        out['vshuffle_vs_driver'] = _rel_to_max(s['shuffle'][:nn], ref[:nn])
                        out['vshuffle_n_compared'] = nn
                    bsf = os.path.join(ddir, f'{STANDARD}_ksz_uniformweight_bootstrap_samples.txt')
                    nb = int(ck.get('n_boot_thumbstack', 5))
                    if os.path.isfile(bsf) and nb:
                        import pandas as pd
                        ref = pd.read_csv(bsf, sep=r'\s+', header=None, nrows=nb, engine='c').to_numpy(float)
                        m = res['sets'][(STANDARD, sel, 'catalogue_mean')]['mask']
                        tb = thumbstack_bootstrap(f['filtmap'][m], -(vR[m] - mu_cat) / J.C_THUMBSTACK, range(nb))
                        out['thumbstack_bootstrap_vs_driver'] = _rel_to_max(tb, ref)
                        out['thumbstack_bootstrap_n_compared'] = nb
                        cdrv = np.loadtxt(os.path.join(ddir, f'cov_{STANDARD}_ksz_uniformweight_bootstrap.txt'))
                        out['err_joint_boot_over_driver'] = (np.std(s['boot'], axis=0, ddof=1)
                                                             / np.sqrt(np.diag(cdrv))).tolist()
            sub_drv = ck.get('subset_mean_driver')
            names = ck.get('subset_mean_driver_names') or {}
            if sub_drv and sel in names:
                ddir = sub_drv.format(ksz_root=cfg['production']['root'], name=names[sel], sub=spec.get('sub', ''),
                                      cat=spec['cat'])
                mfile = os.path.join(ddir, f'{STANDARD}_ksz_uniformweight_measured.txt')
                if os.path.isfile(mfile):
                    s = res['per'][(STANDARD, sel, 'subset_mean')]
                    out['subset_mean_vs_masscut'] = float(np.max(np.abs(s['profile'] / np.loadtxt(mfile)[:, 1] - 1)))
            for k, v in out.items():
                if k.endswith(('_vs_driver', '_vs_masscut')) and not v <= tol:
                    failed.append(f"{sample} {sel} {k} {v:.3g}")
            r[sel] = out
        if not r['production_full_max_rel'] <= tol:
            failed.append(f"{sample} full {r['production_full_max_rel']:.3g}")
        print(f"[hole-ksz check] {sample}: {json.dumps(r, default=str)}", flush=True)
        rec[sample] = r
    rec['failed'] = failed
    return rec


def smoke_file(cfg: Dict, spec: Dict, filt: str, smoke_root: str) -> Optional[str]:
    """The _limitN filtering file of a smoke run, or None."""
    pat = filtering_path(cfg, spec, filt, smoke_root, '_limit*')
    found = sorted(glob.glob(pat))
    if len(found) > 1:
        raise ValueError(f"several smoke files match {pat}: {found}")
    return found[0] if found else None


def check_smoke(cfg: Dict, samples: Sequence[str], smoke_root: str, nproc: int) -> Dict:
    """--check smoke (module docstring); returns the record, with 'failed' listing the failures."""
    if standard_of(cfg) != STANDARD:
        raise ValueError(f"--check smoke is for standard {STANDARD} only")
    rec, failed = {}, []
    for sample in samples:
        spec = cfg['samples'][sample]
        r = {}
        p = smoke_file(cfg, spec, STANDARD, smoke_root)
        if p is None:
            failed.append(f"{sample}: no smoke file of {STANDARD} under {smoke_root}")
            rec[sample] = r
            continue
        f = load_filtering(p)
        n = len(f['filtmap'])
        lim = f['meta'].get('limit')
        if lim is not None and int(lim) != n:
            failed.append(f"{sample}: meta limit {lim}, {n} rows")
        prod = production_filter(cfg, spec, limit=n)
        st = os.stat(spec['catalogue'])
        r.update(file=p, n_rows=n, map_tag=f['meta'].get('map_tag'), map_path=f['meta'].get('map_path'))
        try:
            check_catalogue(f['meta'], spec['catalogue'], n, f"{sample} smoke")
            if 'catalogue_file' not in f['meta']:
                failed.append(f"{sample}: smoke file has no catalogue meta")
        except ValueError as e:
            failed.append(str(e))
        r['catalogue_size_now'] = int(st.st_size)
        r['filtmap_max_diff_over_max'] = _rel_to_max(f['filtmap'], prod['filtmap'])
        ps_n, ps_p = np.abs(f['filtmask'][:, -1]) < 1., np.abs(prod['filtmask'][:, -1]) < 1.
        r['ps_flag_rows_differing'] = int(np.sum(ps_n ^ ps_p))
        r['filtmask_max_abs_diff'] = float(np.max(np.abs(f['filtmask'] - prod['filtmask'])))
        r['filtmask_max_rel_float32'] = float(np.max(np.abs(f['filtmask'] - prod['filtmask'])
                                                     / np.maximum(np.abs(prod['filtmask']), 1e-30)))
        r['radii_equal'] = bool(np.allclose(f['radii'], prod['radii'], rtol=1e-12, atol=0))
        if not r['filtmap_max_diff_over_max'] <= SMOKE_TOL:
            failed.append(f"{sample}: filtmap differs by {r['filtmap_max_diff_over_max']:.3g} (tol {SMOKE_TOL:g})")
        if r['ps_flag_rows_differing']:
            failed.append(f"{sample}: point-source flags differ on {r['ps_flag_rows_differing']} rows")
        if not np.allclose(f['filtmask'], prod['filtmask'], rtol=2e-7, atol=1e-30):
            failed.append(f"{sample}: filtmask differs beyond float32 rounding")
        if not r['radii_equal']:
            failed.append(f"{sample}: radii {f['radii']} vs production {prod['radii']}")
        for name in cfg['filters']:
            if name == STANDARD:
                continue
            ph = smoke_file(cfg, spec, name, smoke_root)
            if ph is None:
                r[name] = 'missing'
                continue
            try:
                h = load_filtering(ph)
                hr = check_bins(h, name)
                if not h['hole_keys']:
                    raise ValueError(f"{name}: hole keys (RApEdgesArcmin, valid_bins, r_hole_arcmin, "
                                     "hole_edge_index) missing")
                if len(h['filtmap']) != n:
                    raise ValueError(f"{name}: {len(h['filtmap'])} rows, {STANDARD} {n}")
                d = int(np.sum((np.abs(h['filtmask'][:, -1]) < 1.) ^ ps_n))
                hr.update(r_hole=h['r_hole'], hole_edge_index=h['hole_edge_index'], valid_bins=h['valid'].tolist(),
                          ps_flag_rows_differing_from_standard=d)
                if d:
                    raise ValueError(f"{name}: point-source flags differ from {STANDARD} on {d} rows")
                if f['edges'] is not None and not np.allclose(h['edges'], f['edges'], rtol=1e-12, atol=0):
                    raise ValueError(f"{name}: edges differ from {STANDARD}'s")
                r[name] = hr
            except ValueError as e:
                failed.append(f"{sample}: {e}")
        # the estimator end to end on the smoke rows (no production guard: the outlier cut changes with N)
        try:
            cfg_s = dict(cfg, selections=[], filter_sources={}, n_vshuffle=min(int(cfg.get('n_vshuffle', 200)), 20),
                         jackknife=dict(cfg.get('jackknife') or {}, enabled=False))
            present = [nm for nm in cfg['filters'] if smoke_file(cfg, spec, nm, smoke_root)]
            cfg_s['filters'] = present
            res = run_sample(cfg_s, sample, spec, 'npz', n_boot=50, nproc=nproc, write=False, tsz_root=smoke_root,
                             limit=n, guard=False)
            prs = run_sample(dict(cfg_s, filters=[STANDARD]), sample, spec, 'production', n_boot=50, nproc=nproc,
                             write=False, limit=n, guard=False)
            a = res['per'][(STANDARD, FULL, 'catalogue_mean')]['profile']
            b = prs['per'][(STANDARD, FULL, 'catalogue_mean')]['profile']
            r['smoke_profile_vs_production_rows_max_rel'] = float(np.max(np.abs(a / b - 1)))
            r['smoke_profiles'] = {k[0]: v['profile'].tolist() for k, v in res['per'].items()}
            if not r['smoke_profile_vs_production_rows_max_rel'] <= 1e-10:
                failed.append(f"{sample}: smoke profile differs from the production rows' by "
                              f"{r['smoke_profile_vs_production_rows_max_rel']:.3g}")
        except Exception as e:      # recorded as a failure, not raised: the record is still written
            failed.append(f"{sample}: estimator on the smoke rows failed: {e!r}")
        print(f"[hole-ksz smoke] {sample}: {json.dumps(r, default=str)}", flush=True)
        rec[sample] = r
    rec['failed'] = failed
    return rec


def write_check(cfg: Dict, mode: str, rec: Dict) -> str:
    """The check record as JSON under {output.dir}/checks/."""
    import tsz_stack
    commit, dirty = git_state()
    script = os.path.abspath(__file__)
    rec = dict(rec, mode=mode, git_commit=commit, git_dirty=dirty, script={'path': script, 'sha256': sha256(script)},
               config=cfg, timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
    path = os.path.join(output_dir(cfg), 'checks', f"check_{mode}_{datetime.datetime.utcnow():%Y%m%dT%H%M%S}.json")
    tsz_stack.save_text_atomic(path, cfg['output']['root'], json.dumps(rec, indent=1, default=str))
    return path


##################################################################################
# CLI

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--samples', nargs='+', default=None)
    ap.add_argument('--nproc', type=int, default=1)
    ap.add_argument('--n-boot', type=int, default=None, help='override n_boot (tests, timing)')
    ap.add_argument('--check', choices=('production', 'smoke'), default=None)
    ap.add_argument('--smoke-root', default=None, help='output root of the smoke filtering run (--check smoke)')
    ap.add_argument('--check-n-boot', type=int, default=300, help='joint resamples in --check production')
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    cfg['config_path'] = os.path.realpath(a.path2config)
    samples = a.samples or (list(cfg['samples'])[:1] if a.check else list(cfg['samples']))
    for s in samples:
        if s not in cfg['samples']:
            raise SystemExit(f"unknown sample {s}; the config has {list(cfg['samples'])}")
    if a.check == 'production':
        rec = check_production(cfg, samples, a.check_n_boot, a.nproc)
    elif a.check == 'smoke':
        if not a.smoke_root:
            raise SystemExit('--check smoke needs --smoke-root')
        rec = check_smoke(cfg, samples, a.smoke_root, a.nproc)
    else:
        rc = 0
        for s in samples:
            try:
                run_sample(cfg, s, cfg['samples'][s], n_boot=a.n_boot, nproc=a.nproc)
            except (RuntimeError, ValueError) as e:    # one bad sample does not stop the others
                print(f"[hole-ksz] {s} FAILED: {e!r}", file=sys.stderr, flush=True)
                rc = 1
        return rc
    path = write_check(cfg, a.check, rec)
    if rec['failed']:
        print(f"[hole-ksz check] FAILED ({len(rec['failed'])}): " + '; '.join(rec['failed']), file=sys.stderr)
        print(f"[hole-ksz check] record: {path}")
        return 1
    print(f"[hole-ksz check] PASSED; record: {path}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
