"""
tsz_mock_reweight.py
Machinery for treating a simulated mock sample as a set of weights on the simulated galaxies of the hole-restack
per-galaxy files (SimulationStacker scripts/tsz/hole_restack.py --assemble), so that a parametrised weight can later be
fitted to the six-bin lensing v2.1 and its posterior propagated to y and tau under the v2 filter (`DSigma_lensing`) and
the central-hole v2 filter (`DSigma_lensing_hole`, holes at 1.96' and 2.59'). This module builds and validates only what
does not depend on the prior: the prior (the form of the freedom in the weights) is the user's decision and is not made
here; nothing here fits the real lensing to produce a result for y.

Pieces:

  load_pool           one per-galaxy file and its .json sidecar, checked against each other (N, filters, columns,
                      memberships, the NaN pattern inside the holes).
  bin rule            weighted_percentile_slices / weighted_percentile_groups: stellar-mass bins at weighted percentiles
                      of a mass proxy (rule in its docstring); for weights in {0, 1} where 0 means "not a member"
                      (the union path) it is hole_restack.group_positions exactly. A member given weight 0 is dropped
                      before the cut here, whereas group_positions cuts over all of a variant's members.
  ForwardModel        for one weight per galaxy (zero allowed): the weighted mean y and tau per filter and lensing bin,
                      their sums over R0 >= r_min, Delta Sigma per bin and its sum, the sum of weights, the effective
                      sample size (sum w)^2 / sum w^2, and statistics of the weighted sample (satellite fraction, number
                      density, mean log10 host M500c and the fractions above M500c thresholds), for the full sample and
                      the six stellar-mass bins. The sort order and the row matrix are built once; a call is one pass.
  LensingLikelihood   the lensing v2.1 data vector and its jackknife covariance from tsz_mass_differential_full's readers,
                      in three forms (sum6: per stellar-mass bin, the sum over the six outer bins; bins36: per stellar-
                      mass bin and outer bin; full6: the full sample's six outer bins), chi^2 with the Hartlap factor of
                      the vector's length, condition numbers, and the cond_max refusal of the neighbouring fits.
  FixtureFamily       A TEST FIXTURE, NOT A PROPOSED PRIOR: base membership x a piecewise-constant factor in bins of log10
                      host mass x a satellite/central factor (positive through exp), for closure tests only.

Modes (from the repository root, rhliu_tSZ):

    python desi/spec_Y3/tsz_mock_reweight.py -p desi/spec_Y3/configs/tsz/mock_reweight.yaml --check [--out-dir DIR]
    python desi/spec_Y3/tsz_mock_reweight.py -p desi/spec_Y3/configs/tsz/mock_reweight.yaml --diagnostic \
        [--target LRG_z1 --sim FLAMINGO_L1_m9_67 --sample LRG_z1] [--out-dir DIR] [--fig-dir DIR]

--check: (1) the forward model with each variant's own members, weights and proxy reproduces the hole-restack summary;
(2) stored lensing statistics of tsz_mass_differential_full (fits.csv, lensing_bins.csv) and of the density fits
(sidecar fit_record chi2_actual) recomputed from the data, the covariance and the forward model's Delta Sigma; (3)
closure and recovery with the fixture family. A pass/fail table (csv + md) in output.checks_dir. --diagnostic: coverage
and response tables for choosing a prior in output.diagnostic_dir, figures and summary.md in output.figure_dir. Every
writer refuses an existing file. Conventions: Delta Sigma comoving Msun/pc^2 on both sides (no conversion); host_m500c_msun
in Msun, host_fof / host_m200c / host_m500c in Msun/h; number densities in (h/Mpc)^3 comoving. Provisional.
"""
import argparse
import csv
import datetime
import json
import os
import subprocess
import sys
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import tsz_mass_differential_full as MDF  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402
import tsz_joint_io as tj  # noqa: E402
import tsz_stack as TS  # noqa: E402

DEFAULT_PERCENTILES = (0, 20, 40, 60, 80, 90, 100)
REQUIRED_COLUMNS = ('y', 'tau', 'ds', 'mstar', 'is_central', 'host_fof', 'host_m200c', 'host_m500c', 'host_m500c_msun',
                    'pos', 'R_arcmin', 'filters')
QUANTITY_SETS = ('y', 'tau', 'ds', 'sums', 'stats')
LENSING_FORMS = ('sum6', 'bins36', 'full6')
MSUN_PER_MSUNH = 'host_m500c_msun in Msun; host_fof, host_m200c, host_m500c in Msun/h'


##################################################################################
# Pool

@dataclass
class Variant:
    """One existing mock sample of a per-galaxy file: positions into the union in selection order, weights and the
    log10 mass proxy its stellar-mass bins are cut on, and its sidecar record."""
    name: str
    members: np.ndarray
    weights: np.ndarray
    proxy: np.ndarray
    meta: Dict


@dataclass
class Pool:
    """A per-galaxy file: the union of the variants' galaxies and their values (see load_pool)."""
    path: str
    meta: Dict
    n: int
    filters: List[str]
    R_arcmin: np.ndarray
    valid: np.ndarray            # (F, R) bins outside the hole
    rmask: np.ndarray            # (R,) bins summed (R0 >= r_min)
    r_min: float
    arrays: Dict[str, np.ndarray]
    variants: Dict[str, Variant]
    volume_mpch3: Optional[float]

    def __getitem__(self, key: str) -> np.ndarray:
        """A per-galaxy column of the union."""
        return self.arrays[key]


def valid_bins(filters: Sequence[Dict], n_radii: int) -> np.ndarray:
    """(F, R) bins valid for each filter: all for the v2 filter, index >= hole_edge_index for a central-hole v2 filter
    (hole_restack.valid_mask)."""
    out = np.ones((len(filters), n_radii), dtype=bool)
    for j, f in enumerate(filters):
        ih = f.get('hole_edge_index')
        if ih is not None:
            out[j] = np.arange(n_radii) >= int(ih)
    return out


def sidecar_path(path: str) -> str:
    """The .json sidecar of a per-galaxy .npz file."""
    return os.path.splitext(path)[0] + '.json'


def load_pool(path: str, filters: Sequence[Dict], r_min: float, check_nan: bool = True) -> Pool:
    """Read one per-galaxy file and its sidecar, checked against each other.

    Args:
        path: The per-galaxy file ``{target}/{sim}.npz``.
        filters: The configured filters ({name, hole_edge_index}); the file's must equal them, in order.
        r_min: Sums over the bins with R0 >= r_min - 1e-6 (arcmin; tsz_hole_compare.outer_bins; on the stored grid the
            same bins as the summary's R_arcmin >= r_min).
        check_nan: Check that y and tau are NaN inside each hole for every galaxy and finite elsewhere, and ds finite.

    Returns:
        Pool.

    Raises:
        FileNotFoundError: Without the file or its sidecar.
        ValueError: On any mismatch between the file, the sidecar and the configured filters (N, filters, a column
            missing or of the wrong shape, a variant's arrays absent or of the wrong length, members out of range or
            repeated, negative or non-finite weights, the NaN pattern, a summed bin inside a hole).
    """
    sc = sidecar_path(path)
    for p in (path, sc):
        if not os.path.isfile(p):
            raise FileNotFoundError(p)
    with open(sc) as f:
        meta = json.load(f)
    with np.load(path, allow_pickle=False) as d:
        files = set(d.files)
        absent = [k for k in REQUIRED_COLUMNS if k not in files]
        if absent:
            raise ValueError(f'{path}: columns {absent} missing')
        A = {k: d[k] for k in d.files}
    n = int(len(A['y']))
    for key in ('n', 'n_union'):
        if key in meta and int(meta[key]) != n:
            raise ValueError(f'{path}: {n} galaxies, the sidecar says {key} = {meta[key]}')
    if 'n' not in meta and 'n_union' not in meta:
        raise ValueError(f'{sc}: no n or n_union')
    fnames = [str(x) for x in A['filters']]
    if fnames != [f['name'] for f in filters]:
        raise ValueError(f'{path}: filters {fnames}, the config has {[f["name"] for f in filters]}')
    R = np.asarray(A['R_arcmin'], float)
    nf, nr = len(fnames), len(R)
    shapes = {'y': (n, nf, nr), 'tau': (n, nf, nr), 'ds': (n, nr), 'pos': (n, 3)}
    for k in ('mstar', 'is_central', 'host_fof', 'host_m200c', 'host_m500c', 'host_m500c_msun'):
        shapes[k] = (n,)
    for k, s in shapes.items():
        if A[k].shape != s:
            raise ValueError(f'{path}: {k} has shape {A[k].shape}, expected {s}')
    cols = meta.get('columns', {})
    for k in ('y, tau', 'ds', 'member__<v>'):
        if k not in cols:
            raise ValueError(f'{sc}: column description {k!r} missing')
    valid = valid_bins(filters, nr)
    rmask = R >= float(r_min) - 1e-6          # the outer-bin rule of tsz_hole_compare.outer_bins
    for j, f in enumerate(fnames):
        if np.any(rmask & ~valid[j]):
            raise ValueError(f'{f}: the summed bins (R0 >= {r_min}) include bins inside the hole')
    if 'r_hole_arcmin' in A:
        for j, f in enumerate(filters):
            if (f.get('hole_edge_index') is None) != (not np.isfinite(A['r_hole_arcmin'][j])):
                raise ValueError(f'{path}: r_hole_arcmin {A["r_hole_arcmin"]} does not match filter {f["name"]}')
    if check_nan:
        for q in ('y', 'tau'):
            for j in range(nf):
                v = A[q][:, j]
                if not np.all(np.isnan(v[:, ~valid[j]])) or not np.all(np.isfinite(v[:, valid[j]])):
                    raise ValueError(f'{path}: {q} of filter {fnames[j]}: NaN pattern differs from the hole '
                                     f'(NaN in bins {np.flatnonzero(~valid[j])} only)')
        if not np.all(np.isfinite(A['ds'])):
            raise ValueError(f'{path}: ds not finite')
    vrec = meta.get('variants', {})
    names = [str(x) for x in A.get('variants', [])]
    in_file = sorted(k[len('member__'):] for k in files if k.startswith('member__'))
    if names and sorted(names) != in_file:
        raise ValueError(f'{path}: variants array {names} != member__ arrays {in_file}')
    variants = {}
    for name in in_file:
        if name not in vrec:
            raise ValueError(f'{path}: member__{name} without a sidecar record')
        m, w, p = A.pop(f'member__{name}'), A.pop(f'weight__{name}', None), A.pop(f'proxy__{name}', None)
        if w is None or p is None:
            raise ValueError(f'{path}: {name}: weight__ or proxy__ missing')
        if not (len(m) == len(w) == len(p)):
            raise ValueError(f'{path}: {name}: members {len(m)}, weights {len(w)}, proxy {len(p)}')
        ns = vrec[name].get('n_stacked')
        if ns is not None and int(ns) != len(m):
            raise ValueError(f'{path}: {name}: {len(m)} members, the sidecar says n_stacked = {ns}')
        if len(m) and (m.min() < 0 or m.max() >= n):
            raise ValueError(f'{path}: {name}: members outside [0, {n})')
        if len(np.unique(m)) != len(m):
            raise ValueError(f'{path}: {name}: repeated members')
        if not np.all(np.isfinite(w)) or np.any(w < 0):
            raise ValueError(f'{path}: {name}: weights not finite or negative')
        variants[name] = Variant(name, np.asarray(m, np.int64), np.asarray(w, float), np.asarray(p, float), vrec[name])
    for name, r in vrec.items():
        if name not in variants and r.get('status') == 'ok' and int(r.get('n_stacked') or 0) > 0:
            raise ValueError(f'{path}: sidecar variant {name} (status ok, n_stacked {r.get("n_stacked")}) has no arrays')
    lb = meta.get('lbox_kpch')
    vol = (float(lb) / 1000.) ** 3 if lb else None
    return Pool(os.path.realpath(path), meta, n, fnames, R, valid, rmask, float(r_min), A, variants, vol)


def union_proxy(pool: Pool, kind: str = 'log10_mstar') -> np.ndarray:
    """The mass proxy of every union galaxy for the union path (config union_proxy). 'log10_mstar': log10 of the
    stellar mass (-inf where it is 0; those galaxies sort first)."""
    if kind != 'log10_mstar':
        raise ValueError(f'union_proxy {kind!r}: only log10_mstar is implemented')
    with np.errstate(divide='ignore'):
        return np.log10(np.asarray(pool['mstar'], float))


##################################################################################
# The bin rule

def check_percentiles(percentiles: Sequence[float]) -> List[float]:
    """The percentiles as floats; raises unless at least two, non-decreasing, within [0, 100]."""
    p = [float(x) for x in percentiles]
    if len(p) < 2 or any(b < a for a, b in zip(p[:-1], p[1:])) or p[0] < 0 or p[-1] > 100:
        raise ValueError(f'percentiles {percentiles}: need at least two, non-decreasing, within [0, 100]')
    return p


def percentile_boundaries(cum: np.ndarray, percentiles: Sequence[float]) -> np.ndarray:
    """The boundary index k(p) of each percentile (the rule of weighted_percentile_slices).

    Args:
        cum: (M,) cumulative weights B_1..B_M of the positive-weight galaxies in sorted order (B_0 = 0 implied).
        percentiles: Percentiles p in [0, 100].

    Returns:
        (len(percentiles),) integers in 0..M: the boundary with B_k nearest to t = p / 100.0 * B_M, ties to even k.
    """
    B = np.concatenate([[0.], np.asarray(cum, float)])
    M = len(B) - 1
    W = float(B[-1])
    out = np.empty(len(percentiles), dtype=np.int64)
    for j, p in enumerate(percentiles):
        t = float(p) / 100.0 * W                      # the expression order of hole_restack.group_positions
        kk = int(np.searchsorted(B, t, side='left'))  # B[kk - 1] < t <= B[kk]
        if kk <= 0:
            k = 0
        elif kk > M:
            k = M
        else:
            d_lo, d_hi = t - B[kk - 1], B[kk] - t
            if d_hi < d_lo:
                k = kk
            elif d_lo < d_hi:
                k = kk - 1
            else:
                k = kk if kk % 2 == 0 else kk - 1
        out[j] = k
    return out


def weighted_percentile_slices(w_sorted: np.ndarray, percentiles: Sequence[float]
                               ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Bins at weighted percentiles, as slices of an array already in ascending proxy order.

    The rule. The galaxies are in ascending order of the proxy (a stable sort of the order given: tied proxies keep
    that order). Galaxies of zero weight are not counted and belong to no bin (they may sit inside a slice, where they
    add nothing). Let B_0 = 0 < B_1 < ... < B_M = W be the cumulative weights at the M + 1 boundaries between
    consecutive positive-weight galaxies (B_k = the weight of the k lowest). For each percentile p, t = p / 100.0 * W in
    float64, and the cut is the boundary k(p) whose B_k is nearest to t; on an exact tie between two boundaries, the
    one with the even index. Bin j holds the positive-weight galaxies k(p_j) .. k(p_{j+1}) - 1 (0-based).

    For weights in {0, 1} where weight 0 means "not a member" (the union path): B_k = k, so k(p) = round(p / 100 N)
    with Python's round (half to even) applied to the same float, and bin j is order[a:b] of
    hole_restack.group_positions applied to the positive-weight galaxies, exactly (N their number; half-integer cuts
    such as 0.9 x 5 = 4.5 -> 4 and 0.5 x 3 = 1.5 -> 2 included). NOT the same when a variant's MEMBER carries weight 0:
    group_positions cuts over all of a variant's members, zero-weight ones included, while this rule drops them before
    cutting (proxy [1, 2, 3, 4], weights [1, 0, 1, 1], percentiles [0, 50, 100]: group_positions {0, 1}, {2, 3}; this
    rule {0, 2}, {3}). No stored variant has a zero weight, and check 1 compares n. A common rescaling of the weights leaves the bins
    unchanged (unlike rounding p W / 100 to an integer of weight units); a galaxy is never split between bins; the bins
    are piecewise constant in the weights (an edge moves by whole galaxies). Weights below the float64 resolution of the
    running sum count as zero.

    Args:
        w_sorted: (n,) non-negative weights in ascending proxy order.
        percentiles: Non-decreasing percentiles in [0, 100].

    Returns:
        (starts, stops, counts): slice bounds into the sorted arrays and the number of positive-weight galaxies of each
        of the len(percentiles) - 1 bins.
    """
    p = check_percentiles(percentiles)
    w = np.asarray(w_sorted, float)
    if not np.all(np.isfinite(w)) or np.any(w < 0):
        raise ValueError('weights must be finite and non-negative')
    pos = np.flatnonzero(w > 0)
    M, n = len(pos), len(w)
    ks = percentile_boundaries(np.cumsum(w[pos]), p)
    edge = np.append(pos, n)                           # slice start of the k-th positive galaxy (n past the last)
    return edge[ks[:-1]], edge[ks[1:]], np.diff(ks)


def stable_order(proxy: np.ndarray, tie_order: str = 'input', tie_seed: Optional[int] = None) -> np.ndarray:
    """Ascending order of the proxy. tie_order 'input': a stable sort (ties keep the order given; the summary's rule);
    'random': a stable sort of a seeded random permutation (ties in random order, reproducible from tie_seed)."""
    proxy = np.asarray(proxy, float)
    if tie_order == 'input':
        return np.argsort(proxy, kind='stable')
    if tie_order == 'random':
        perm = np.random.default_rng(tie_seed).permutation(len(proxy))
        return perm[np.argsort(proxy[perm], kind='stable')]
    raise ValueError(f'tie_order {tie_order!r}: input or random')


def weighted_percentile_groups(proxy: np.ndarray, w: np.ndarray, percentiles: Sequence[float],
                               tie_order: str = 'input', tie_seed: Optional[int] = None) -> List[np.ndarray]:
    """Positions (into proxy and w) of the positive-weight galaxies of each weighted-percentile bin
    (weighted_percentile_slices; with w in {0, 1} the bins of hole_restack.group_positions)."""
    order = stable_order(proxy, tie_order, tie_seed)
    ws = np.asarray(w, float)[order]
    starts, stops, _ = weighted_percentile_slices(ws, percentiles)
    return [order[a:b][ws[a:b] > 0] for a, b in zip(starts, stops)]


def group_names(percentiles: Sequence[float]) -> List[str]:
    """'full' and the summary's names of the percentile bins (pct{pa:g}-{pb:g})."""
    p = list(percentiles)
    return ['full'] + [f'pct{a:g}-{b:g}' for a, b in zip(p[:-1], p[1:])]


##################################################################################
# Forward model

def build_rows(pool: Pool, idx: np.ndarray, quantities: Sequence[str] = QUANTITY_SETS,
               thresholds_log10: Sequence[float] = (13.5, 14.0, 14.3), host_column: str = 'host_m500c_msun'
               ) -> Tuple[np.ndarray, List[Tuple[str, Tuple[int, ...], int]]]:
    """The per-galaxy rows a weighted mean is taken of, (n, K) float64, galaxies idx in that order.

    As hole_restack.summary_rows: the stored float32 values cast to float64; the sums over the bins R0 >= r_min are
    formed per galaxy (in float64) before averaging. Bins inside a hole are stored as 0 here and returned as NaN by
    ForwardModel. Quantity sets: 'y', 'tau' (F, R) per filter and bin, 'ds' (R,), 'sums' (y_sum (F,), tau_sum (F,),
    ds_sum), 'stats' (is_satellite, log10 of the host mass column (0 where it is <= 0), host_positive (host mass > 0),
    the indicator of host mass > 10^t for each threshold t, mstar_zero). No column holds NaN, so a zero weight never
    turns a mean into NaN.

    Returns:
        (A, layout): layout = [(key, shape, first column)].
    """
    idx = np.asarray(idx, np.int64)
    n = len(idx)
    bad = [q for q in quantities if q not in QUANTITY_SETS]
    if bad:
        raise ValueError(f'quantity sets {bad}: choose from {QUANTITY_SETS}')
    nf, nr = len(pool.filters), len(pool.R_arcmin)
    layout = []
    k = 0

    def add(key, shape):
        """Append a quantity of the given shape to the layout."""
        nonlocal k
        layout.append((key, shape, k))
        k += int(np.prod(shape)) if shape else 1
    for q in ('y', 'tau'):
        if q in quantities:
            add(q, (nf, nr))
    if 'ds' in quantities:
        add('ds', (nr,))
    if 'sums' in quantities:
        add('y_sum', (nf,))
        add('tau_sum', (nf,))
        add('ds_sum', ())
    if 'stats' in quantities:
        add('is_satellite', ())
        add('log10_host', ())
        add('host_positive', ())
        for t in thresholds_log10:
            add(f'host_gt_{t:g}', ())
        add('mstar_zero', ())
    A = np.empty((n, k))
    col = {key: (shape, c) for key, shape, c in layout}
    for q in ('y', 'tau'):
        if q in quantities or 'sums' in quantities:
            v = pool[q][idx].astype(np.float64)
            if 'sums' in quantities:
                s = np.stack([v[:, j][:, pool.rmask].sum(axis=1) for j in range(nf)], axis=1)
                A[:, col[f'{q}_sum'][1]:col[f'{q}_sum'][1] + nf] = s
            if q in quantities:
                v[:, ~pool.valid] = 0.
                A[:, col[q][1]:col[q][1] + nf * nr] = v.reshape(n, nf * nr)
            del v
    if 'ds' in quantities or 'sums' in quantities:
        ds = pool['ds'][idx].astype(np.float64)
        if 'ds' in quantities:
            A[:, col['ds'][1]:col['ds'][1] + nr] = ds
        if 'sums' in quantities:
            A[:, col['ds_sum'][1]] = ds[:, pool.rmask].sum(axis=1)
        del ds
    if 'stats' in quantities:
        A[:, col['is_satellite'][1]] = ~np.asarray(pool['is_central'][idx], bool)
        h = np.asarray(pool[host_column][idx], float)
        with np.errstate(divide='ignore', invalid='ignore'):
            A[:, col['log10_host'][1]] = np.where(h > 0, np.log10(np.where(h > 0, h, 1.)), 0.)
        A[:, col['host_positive'][1]] = h > 0
        for t in thresholds_log10:
            A[:, col[f'host_gt_{t:g}'][1]] = h > 10. ** t
        A[:, col['mstar_zero'][1]] = np.asarray(pool['mstar'][idx], float) <= 0
    return A, layout


class ForwardModel:
    """Weighted means over the full sample and the stellar-mass bins of a fixed set of galaxies, for any weights.

    The galaxies (idx, positions into the union) and their proxy are fixed at construction; the ascending proxy order
    (stable_order) and the row matrix (build_rows) are computed once, so a call costs one sort-free pass: the weights
    in sorted order, their cumulative sum, the bin rule (weighted_percentile_slices) and one matrix-vector product per
    group over contiguous slices. Two entry points: the members path (idx, proxy and weights of an existing variant,
    in its selection order: reproduces the summary) and the union path (idx = arange(N), a weight per union galaxy,
    proxy from union_proxy).

    Args:
        pool: Pool.
        idx: Positions into the union (default: all, in union order).
        proxy: Mass proxy aligned with idx (default: union_proxy(pool)[idx]).
        percentiles: The stellar-mass bins (weighted percentiles of the proxy).
        quantities: Quantity sets of build_rows.
        tie_order, tie_seed: Tied proxies (stable_order).
        thresholds_log10, host_column: The host-mass statistics (build_rows).
    """

    def __init__(self, pool: Pool, idx: Optional[np.ndarray] = None, proxy: Optional[np.ndarray] = None,
                 percentiles: Sequence[float] = DEFAULT_PERCENTILES, quantities: Sequence[str] = QUANTITY_SETS,
                 tie_order: str = 'input', tie_seed: Optional[int] = None,
                 thresholds_log10: Sequence[float] = (13.5, 14.0, 14.3), host_column: str = 'host_m500c_msun'):
        self.pool = pool
        self.idx = np.arange(pool.n, dtype=np.int64) if idx is None else np.asarray(idx, np.int64)
        proxy = union_proxy(pool)[self.idx] if proxy is None else np.asarray(proxy, float)
        if proxy.shape != self.idx.shape:
            raise ValueError(f'proxy {proxy.shape} not aligned with idx {self.idx.shape}')
        if np.any(np.isnan(proxy)):
            raise ValueError('proxy has NaN')
        self.percentiles = check_percentiles(percentiles)
        self.groups = group_names(percentiles)
        self.order = stable_order(proxy, tie_order, tie_seed)
        self.thresholds = [float(t) for t in thresholds_log10]
        self.host_column = host_column
        self.A, self.layout = build_rows(pool, self.idx[self.order], quantities, self.thresholds, host_column)

    def __call__(self, w: np.ndarray) -> Dict:
        """The weighted means for weights w aligned with idx (non-negative, finite; zero allowed).

        Returns:
            Dict with 'groups' (G names) and, per group, 'n' (positive weights), 'sum_weights', 'sum_w2', 'n_eff'
            ((sum w)^2 / sum w^2), the quantities of the row layout ('y', 'tau' (G, F, R) NaN inside the holes; 'ds'
            (G, R); 'y_sum', 'tau_sum' (G, F); 'ds_sum' (G,)), and with 'stats': 'satellite_fraction',
            'mean_log10_host' (over the galaxies with host mass > 0; 'host_positive_fraction' is the weighted fraction
            of those), 'frac_host_gt' (G, thresholds), 'mstar_zero_fraction', 'number_density' (sum of weights over
            the box volume, (h/Mpc)^3 comoving; None without lbox in the sidecar). number_density depends on the
            normalisation of the weights, which is arbitrary for the fixture family, for weighted variants and for the
            capped 600k subsamples (their members stand for n_select galaxies): do not use it as a constraint as is.
            NaN for a group without weight.
        """
        w = np.asarray(w, float)
        if w.shape != self.idx.shape:
            raise ValueError(f'weights {w.shape} not aligned with idx {self.idx.shape}')
        ws = w[self.order]
        starts, stops, counts = weighted_percentile_slices(ws, self.percentiles)
        G, K = len(self.groups), self.A.shape[1]
        S = np.full((G, K), np.nan)
        W, W2, n = np.zeros(G), np.zeros(G), np.zeros(G, dtype=np.int64)
        sl = [(0, len(ws))] + list(zip(starts, stops))
        for g, (a, b) in enumerate(sl):
            wg = ws[a:b]
            W[g], W2[g] = wg.sum(), (wg * wg).sum()
            n[g] = int(np.count_nonzero(wg)) if g == 0 else int(counts[g - 1])
            if W[g] > 0:
                S[g] = wg @ self.A[a:b]
        with np.errstate(invalid='ignore', divide='ignore'):
            mean = S / W[:, None]
            out = {'groups': list(self.groups), 'n': n, 'sum_weights': W, 'sum_w2': W2,
                   'n_eff': np.where(W2 > 0, W * W / np.where(W2 > 0, W2, 1.), np.nan)}
        out['slices'] = sl
        out['R_arcmin'] = self.pool.R_arcmin
        for key, shape, c in self.layout:
            width = int(np.prod(shape)) if shape else 1
            v = mean[:, c:c + width].reshape((G,) + tuple(shape))
            if key in ('y', 'tau'):
                v = v.copy()
                v[:, ~self.pool.valid] = np.nan
            out[key] = v
        if 'is_satellite' in out:
            out['satellite_fraction'] = out.pop('is_satellite')
            hp = out.pop('host_positive')
            with np.errstate(invalid='ignore', divide='ignore'):
                out['mean_log10_host'] = out.pop('log10_host') / hp
            out['host_positive_fraction'] = hp
            out['frac_host_gt'] = np.stack([out.pop(f'host_gt_{t:g}') for t in self.thresholds], axis=1)
            out['mstar_zero_fraction'] = out.pop('mstar_zero')
            out['host_column'] = self.host_column
            out['thresholds_log10'] = list(self.thresholds)
            out['number_density'] = None if self.pool.volume_mpch3 is None else W / self.pool.volume_mpch3
        return out


def variant_model(pool: Pool, name: str, **kw) -> Tuple[ForwardModel, np.ndarray]:
    """The members path of an existing variant: (ForwardModel on its members and proxy in selection order, weights)."""
    v = pool.variants[name]
    return ForwardModel(pool, idx=v.members, proxy=v.proxy, **kw), v.weights


def union_weights(pool: Pool, name: str) -> np.ndarray:
    """A variant's weights scattered onto the union (zero for galaxies it does not select)."""
    v = pool.variants[name]
    w = np.zeros(pool.n)
    w[v.members] = v.weights
    return w


##################################################################################
# Lensing

@dataclass
class LensingData:
    """A lensing v2.1 data vector and its raw jackknife covariance (no Hartlap), with what is needed to use it."""
    sample: str
    form: str
    x: np.ndarray
    C: np.ndarray
    n_jk: int
    hartlap: float
    cond: float
    refused: str
    labels: List[str]
    paths: List[str]
    R0: np.ndarray
    selections: List[str]
    full: float = np.nan
    full_err: float = np.nan
    note: str = ''
    checks: List[Dict] = field(default_factory=list)


def read_joint_cov(path: str) -> Tuple[np.ndarray, int, List[str]]:
    """The joint jackknife covariance of the six-bin tables (primary HDU, as tsz_mass_differential_full reads it), its
    JK_NFLD and the group labels of its BINS table (the order of the vector: group, then radial bin)."""
    from astropy.io import fits
    with fits.open(path) as h:
        joint = np.asarray(h[0].data, float)
        n_jk = int(h[0].header['JK_NFLD'])
        labels = [str(x).strip() for x in h['BINS'].data['label']] if 'BINS' in h else []
    return joint, n_jk, labels


def lensing_refusal(C: np.ndarray, n_jk: int, cond_max: float) -> Tuple[float, float, str]:
    """(Hartlap factor (n - p - 2) / (n - 1) of a p-vector (tsz_stack.hartlap), cond(C) (tsz_mass_differential_full.cond),
    refusal: '' or why no chi^2 is computed (Hartlap factor not positive, or cond(C) > cond_max as the neighbouring fits)."""
    refused = ''
    try:
        h = TS.hartlap(n_jk, len(C))
    except ValueError as e:
        h, refused = np.nan, f'refused: {e}'
    kc = MDF.cond(C)
    if not refused and not kc <= cond_max:
        refused = f'refused: cond(C_data) = {kc:.3g} > {cond_max:g}'
    return h, kc, refused


def load_lensing(mcfg: Dict, sample: str, form: str, cond_max: Optional[float] = None,
                 missing: Optional[List[str]] = None) -> LensingData:
    """The lensing v2.1 data of a sample in one of three forms, through tsz_mass_differential_full's readers.

    Forms: 'sum6' (per stellar-mass bin, the sum over the outer bins R0 >= r_min: the 'lensing' vector of
    lensing_vectors); 'bins36' (per stellar-mass bin and outer bin, stellar-mass-bin major: the joint jackknife
    covariance's outer rows); 'full6' (the full sample's outer bins, the parent table lensing.full; n_jk from the config
    as no JK_NFLD is in that table). The bins36 and full6 vectors are cross-checked against lensing_vectors (sums,
    covariance blocks, full sum and error, to 1e-12 relative). Hartlap factor (n - p - 2) / (n - 1) with p the vector's
    length (tsz_stack.hartlap); refused (no chi^2) when the Hartlap factor is not positive or cond(C) > cond_max.

    Raises:
        FileNotFoundError: Without the six-bin tables (or, for bins36, the joint covariance file).
        ValueError: On an unknown form or a failed cross-check.
    """
    if form not in LENSING_FORMS:
        raise ValueError(f'form {form!r}: choose from {LENSING_FORMS}')
    missing = [] if missing is None else missing
    checks: List[Dict] = []
    cond_max = float(mcfg['cond_max'] if cond_max is None else cond_max)
    lv = MDF.lensing_vectors(mcfg, sample, 'six', missing, checks)
    if 'lensing' not in lv:
        raise FileNotFoundError(f'{sample}: no six-bin lensing ({"; ".join(missing[-3:])})')
    L = lv['lensing']
    lc = mcfg['lensing']
    lcat = lc['lens_cat'][sample]
    sels = list(mcfg['binnings']['six']['selections'])
    Rg = np.asarray(lc['R_arcmin'], float)
    io = HC.outer_bins(Rg, mcfg['r_min'])
    paths = str(L['source']).split(';')
    note = L.get('note', '')
    full, full_err = float(L['full']), float(L['full_err'])

    def rel(a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))
    if form == 'sum6':
        x, C, n_jk = np.asarray(L['x'], float), np.asarray(L['C']['jk'], float), int(L['n']['jk'])
        labels, R0 = list(sels), Rg[io]
    elif form == 'bins36':
        if not L.get('cross_cov'):
            raise FileNotFoundError(f'{sample}: no joint covariance across the mass bins: bins36 not available')
        ver = next(v for v in MDF.lensing_versions(mcfg, 'six') if v['label'] == L['version'])
        tp = [MDF.fmt(mcfg, ver['path'], lcat=lcat, sel=sel, k=k, mlabel=sel.replace('mstar-bin', 'mbin'))
              for k, sel in enumerate(sels)]
        tabs = [MDF._read_lensing_table(p) for p in tp]
        jp = MDF.fmt(mcfg, lc['joint_cov']['six'], lcat=lcat)
        if not os.path.isfile(jp):
            raise FileNotFoundError(jp)
        joint, n_jk, blabels = read_joint_cov(jp)
        nb, K = len(Rg), len(sels)
        if joint.shape != (K * nb, K * nb):
            raise ValueError(f'{jp}: shape {joint.shape}, expected {(K * nb,) * 2}')
        if blabels and blabels != sels:
            raise ValueError(f'{jp}: BINS labels {blabels} != the selections {sels}')
        for k, t in enumerate(tabs):
            dev = rel(joint[k * nb:(k + 1) * nb, k * nb:(k + 1) * nb], t['cov'])
            if dev > 1e-8:
                raise ValueError(f'{jp}: block {k} differs from {t["path"]} cov ({dev:.2e})')
        ii = np.array([k * nb + r for k in range(K) for r in io])
        x = np.concatenate([t['ds'][io] for t in tabs])
        C = joint[np.ix_(ii, ii)]
        Asum = np.kron(np.eye(K), np.ones((1, len(io))))
        d1, d2 = rel(Asum @ x, L['x']), rel(Asum @ C @ Asum.T, L['C']['jk'])
        checks.append({'check': 'bins36 against lensing_vectors', 'value': max(d1, d2), 'tolerance': 1e-12,
                       'status': 'ok' if max(d1, d2) <= 1e-12 else 'FAIL', 'n_jk_file': n_jk, 'n_jk_vectors': L['n']['jk']})
        if max(d1, d2) > 1e-12 or n_jk != int(L['n']['jk']):
            raise ValueError(f'{sample}: bins36 sums or covariance differ from lensing_vectors ({d1:.2e}, {d2:.2e}; '
                             f'n_jk {n_jk} vs {L["n"]["jk"]})')
        labels = [f'{s}|{Rg[r]:g}' for s in sels for r in io]
        R0 = np.tile(Rg[io], K)
        paths = tp + [jp]
        note = f'joint jackknife covariance {os.path.basename(jp)}, outer rows'
    else:
        fp = MDF.fmt(mcfg, lc['full'], lcat=lcat)
        if not os.path.isfile(fp):
            raise FileNotFoundError(fp)
        tf = MDF._read_lensing_table(fp)
        x, C = np.asarray(tf['ds'], float)[io], np.asarray(tf['cov'], float)[np.ix_(io, io)]
        n_jk = int(tf['header'].get('JK_NFLD', lc.get('n_jk', 100)))
        d1 = abs(x.sum() - full) / abs(full)
        d2 = abs(np.sqrt(C.sum()) - full_err) / full_err
        checks.append({'check': 'full6 against lensing_vectors full', 'value': max(d1, d2), 'tolerance': 1e-12,
                       'status': 'ok' if max(d1, d2) <= 1e-12 else 'FAIL'})
        if max(d1, d2) > 1e-12:
            raise ValueError(f'{sample}: full6 differs from lensing_vectors full ({d1:.2e}, {d2:.2e})')
        labels, R0, paths = [f'full|{r:g}' for r in Rg[io]], Rg[io], [fp]
        note = ('the parent table; n_jk ' + ('from its JK_NFLD' if 'JK_NFLD' in tf['header'] else
                                             f'from the config lensing.n_jk ({n_jk}): the table has no JK_NFLD'))
    h, kc, refused = lensing_refusal(C, n_jk, cond_max)
    return LensingData(sample, form, x, C, n_jk, h, kc, refused, labels, paths, R0, sels, full, full_err, note,
                       checks)


class LensingLikelihood:
    """chi^2 of a model vector against a LensingData: r^T (C / h + C_extra)^-1 r, h the Hartlap factor.

    model_vector maps a ForwardModel output to the data's form (sum6: ds_sum of the six bins; bins36: ds of the six bins
    at the outer radii, stellar-mass-bin major; full6: the full sample's ds at the outer radii). The forward model's
    bins must be the data's (group names pct... paired with the data's mstar-pct... selections)."""

    def __init__(self, data: LensingData, r_min: float = 2.875):
        self.data = data
        self.x = np.asarray(data.x, float)
        self.refused = data.refused
        self.cov_h = data.C / data.hartlap if np.isfinite(data.hartlap) else None
        self.r_min = r_min

    def _need(self) -> None:
        """Raise if the data covariance was refused."""
        if self.refused:
            raise RuntimeError(f'{self.data.sample} {self.data.form}: {self.refused}')

    def model_vector(self, out: Dict) -> np.ndarray:
        """The forward-model output in the data's form; raises if the groups or the outer radii do not pair."""
        d = self.data
        R = self.pool_R(out)
        io = HC.outer_bins(R, self.r_min)
        K = 1 if d.form == 'full6' else len(d.selections)
        r_model = np.tile(R[io], K) if d.form == 'bins36' else R[io]
        if r_model.shape != np.shape(d.R0) or not np.allclose(r_model, d.R0, rtol=0, atol=1e-6):
            raise ValueError(f'model outer radii {r_model} != the data radii {d.R0} ({d.form})')
        if d.form == 'full6':
            return np.asarray(out['ds'][0], float)[io]
        sims = out['groups'][1:]
        if len(sims) != len(d.selections) or any(s != sel and f'mstar-{s}' != sel for s, sel in zip(sims, d.selections)):
            raise ValueError(f'forward-model groups {sims} do not pair with the data selections {d.selections}')
        if d.form == 'sum6':
            return np.asarray(out['ds_sum'][1:], float)
        return np.asarray(out['ds'][1:], float)[:, io].ravel()

    @staticmethod
    def pool_R(out: Dict) -> np.ndarray:
        """The radial bins (R0, arcmin) of a forward-model output."""
        return np.asarray(out['R_arcmin'], float)

    def chi2(self, model: np.ndarray, extra_cov: Optional[np.ndarray] = None) -> float:
        """chi^2 of a model vector (the data's form), with an optional extra covariance (e.g. alpha^2 C_sim)."""
        self._need()
        r = self.x - np.asarray(model, float)
        C = self.cov_h if extra_cov is None else self.cov_h + np.asarray(extra_cov, float)
        return float(r @ np.linalg.solve(C, r))


##################################################################################
# Fixture family (TEST FIXTURE: not a proposed prior)

class FixtureFamily:
    """TEST FIXTURE FOR CLOSURE TESTS ONLY. NOT A PROPOSED PRIOR AND NOT A MODEL OF THE MOCK SAMPLE.

    weight_i = base_i x exp(theta_host[b(i)]) x exp(theta_sat [i is a satellite]), b(i) the bin of log10 host mass
    (column host_column, edges host_edges_log10; galaxies with host mass <= 0 fall in the lowest bin). The factor of
    bin fixed_bin is 1 (the overall normalisation does not enter the weighted means, so one factor must be fixed) and
    the central factor is 1; the free parameters are the log factors of the other host bins and, with satellite True,
    the log of the satellite/central factor. Positive by construction.

    Args:
        pool: Pool.
        idx: Positions into the union of the galaxies the weights are for (those of the ForwardModel).
        base: Base weights aligned with idx.
        host_column: Host-mass column (host_m500c_msun in Msun; host_fof, host_m200c, host_m500c in Msun/h).
        host_edges_log10: Interior bin edges in log10 host mass.
        fixed_bin: The host bin whose factor is fixed to 1.
        satellite: Free satellite/central factor.
    """

    def __init__(self, pool: Pool, idx: np.ndarray, base: np.ndarray, host_column: str = 'host_m500c_msun',
                 host_edges_log10: Sequence[float] = (13.0, 13.5, 14.0), fixed_bin: int = 0, satellite: bool = True):
        self.idx = np.asarray(idx, np.int64)
        self.base = np.asarray(base, float)
        if self.base.shape != self.idx.shape:
            raise ValueError('base not aligned with idx')
        h = np.asarray(pool[host_column][self.idx], float)
        with np.errstate(divide='ignore'):
            lh = np.where(h > 0, np.log10(np.where(h > 0, h, 1.)), -np.inf)
        self.edges = [float(e) for e in host_edges_log10]
        self.cell = np.digitize(lh, self.edges)
        self.n_host = len(self.edges) + 1
        if not 0 <= fixed_bin < self.n_host:
            raise ValueError(f'fixed_bin {fixed_bin} outside 0..{self.n_host - 1}')
        self.fixed_bin = int(fixed_bin)
        self.free = [b for b in range(self.n_host) if b != self.fixed_bin]
        self.sat = ~np.asarray(pool['is_central'][self.idx], bool)
        self.satellite = bool(satellite)
        self.names = [f'ln_f_host{b}' for b in self.free] + (['ln_f_sat'] if self.satellite else [])
        self.host_column = host_column

    @property
    def n_params(self) -> int:
        """Number of free parameters."""
        return len(self.names)

    def bin_labels(self) -> List[str]:
        """Labels of the host-mass bins."""
        e = [-np.inf] + self.edges + [np.inf]
        return [f'[{a:g}, {b:g})' for a, b in zip(e[:-1], e[1:])]

    def weights(self, theta: np.ndarray) -> np.ndarray:
        th = np.asarray(theta, float)
        if th.shape != (self.n_params,):
            raise ValueError(f'theta {th.shape}, expected ({self.n_params},)')
        f = np.zeros(self.n_host)
        f[self.free] = th[:len(self.free)]
        lw = f[self.cell]
        if self.satellite:
            lw = lw + th[-1] * self.sat
        return self.base * np.exp(lw)


def prediction_vector(out: Dict, filters: Sequence[str]) -> Tuple[np.ndarray, List[str]]:
    """The predicted quantities of a closure test: y and tau sums of the full sample per filter, of the six bins with
    the v2 filter, the full sample's Delta Sigma sum, satellite fraction and host-mass fractions."""
    vals, labs = [], []
    iv2 = list(filters).index('v2')
    for q in ('y_sum', 'tau_sum'):
        for j, f in enumerate(filters):
            vals.append(out[q][0, j])
            labs.append(f'{q}|full|{f}')
        for g in range(1, len(out['groups'])):
            vals.append(out[q][g, iv2])
            labs.append(f'{q}|{out["groups"][g]}|v2')
    vals.append(out['ds_sum'][0])
    labs.append('ds_sum|full')
    if 'satellite_fraction' in out:
        vals.append(out['satellite_fraction'][0])
        labs.append('satellite_fraction|full')
        for t, v in zip(out['thresholds_log10'], out['frac_host_gt'][0]):
            vals.append(v)
            labs.append(f'frac_{out["host_column"]}_gt_{t:g}|full')
    return np.asarray(vals, float), labs


def fit_family(fm: ForwardModel, fam: FixtureFamily, lik: LensingLikelihood, theta0: np.ndarray, bound: float = 6.,
               diff_step: float = 0.01, max_nfev: int = 400) -> Dict:
    """chi^2 minimisation of the fixture family against a lensing likelihood (scipy least_squares, trf, bounded),
    linearised errors (J^T J)^-1 from the central-difference Jacobian of the whitened residuals at the minimum, and the
    predictions (prediction_vector) with their linearly propagated errors.

    Steps: scipy's diff_step is relative (h = diff_step x max(1, |theta|)); the post-fit Jacobian uses the same
    h_k = diff_step x max(1, |theta_k|). The objective is piecewise constant in theta (bin edges move by whole
    galaxies), so the minimiser can stop short of the exact minimum and the Jacobian carries edge noise.

    Flags (in 'flags', joined in 'flag'): 'degenerate' (cond(J^T J) > 1e12 or not finite: NO linearised errors, cov
    and errors NaN; a pseudo-inverse would make unconstrained directions look tight), 'error > bound' (a linearised
    error exceeds the box half-width: the error is not meaningful), 'at bound', 'NaN Jacobian' (a forward evaluation
    near the minimum gave NaN, e.g. an empty weighted bin: no linearised errors).

    Raises:
        ValueError: If the forward model gives a non-finite model vector during the minimisation (an empty weighted
            stellar-mass bin).
    """
    from scipy.optimize import least_squares
    lik._need()
    L = np.linalg.cholesky(lik.cov_h)

    def evaluate(th):
        """Forward model at theta."""
        return fm(fam.weights(th))

    def resid(th):
        """Whitened residuals model - data."""
        m = lik.model_vector(evaluate(th))
        if not np.all(np.isfinite(m)):
            raise ValueError(f'the forward model gave a non-finite lensing vector at theta = {np.round(th, 4).tolist()} '
                             '(a stellar-mass bin without weight?)')
        return np.linalg.solve(L, m - lik.x)
    t0 = time.time()
    res = least_squares(resid, np.asarray(theta0, float), bounds=(-bound, bound), diff_step=diff_step, method='trf',
                        xtol=1e-10, ftol=1e-12, gtol=1e-10, max_nfev=max_nfev)
    th = res.x
    p = len(th)
    out0 = evaluate(th)
    filters = fm.pool.filters
    P0, plabs = prediction_vector(out0, filters)
    J = np.zeros((len(lik.x), p))
    JP = np.zeros((len(P0), p))
    hstep = diff_step * np.maximum(1., np.abs(th))
    for k in range(p):
        e = np.zeros(p)
        e[k] = hstep[k]
        op, om = evaluate(th + e), evaluate(th - e)
        J[:, k] = np.linalg.solve(L, lik.model_vector(op) - lik.model_vector(om)) / (2 * hstep[k])
        JP[:, k] = (prediction_vector(op, filters)[0] - prediction_vector(om, filters)[0]) / (2 * hstep[k])
    flags = []
    nan = np.full((p, p), np.nan)
    if not np.all(np.isfinite(J)):
        flags.append('NaN Jacobian: a forward evaluation near the minimum gave NaN (empty weighted bin?); no '
                     'linearised errors')
        F, kF, cov = nan, np.inf, nan
    else:
        F = J.T @ J
        kF = MDF.cond(F)
        if not kF <= 1e12:
            flags.append(f'degenerate: cond(J^T J) = {kF:.3g} > 1e12; no linearised errors')
            cov = nan
        else:
            cov = np.linalg.inv(F)
    sig = np.sqrt(np.clip(np.diag(cov), 0., None)) if np.all(np.isfinite(cov)) else np.full(p, np.nan)
    with np.errstate(invalid='ignore'):
        sigP = np.sqrt(np.clip(np.einsum('ik,kl,il->i', JP, cov, JP), 0., None))
    wide = [fam.names[k] for k in range(p) if np.isfinite(sig[k]) and sig[k] > bound]
    if wide:
        flags.append(f'error > bound ({bound:g}): {wide}')
    at_bound = [fam.names[k] for k in range(p) if bound - abs(th[k]) < 1e-3]
    if at_bound:
        flags.append(f'at bound: {at_bound}')
    eig = np.linalg.eigvalsh(F) if np.all(np.isfinite(F)) else np.full(p, np.nan)
    return {'theta': th, 'theta_err': sig, 'cov': cov, 'chi2': float(2 * res.cost), 'nfev': int(res.nfev),
            'success': bool(res.success), 'status': int(res.status), 'message': str(res.message),
            'flags': flags, 'flag': '; '.join(flags), 'cond_fisher': kF, 'fisher_eigenvalues': eig,
            'error_wider_than_bound': wide, 'pred': P0, 'pred_err': sigP, 'pred_labels': plabs, 'out': out0,
            'model': lik.model_vector(out0), 'seconds': time.time() - t0, 'step': hstep}


##################################################################################
# Output helpers (every writer refuses an existing file)

def refuse_existing(path: str) -> None:
    """Raise FileExistsError if path exists."""
    if os.path.exists(path):
        raise FileExistsError(f'{path} exists: refusing to overwrite (choose another --out-dir)')


def write_text_new(path: str, text: str) -> None:
    """Write a NEW file (temporary file, then rename); refuse if the path exists."""
    refuse_existing(path)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f'{path}.tmp{os.getpid()}'
    refuse_existing(tmp)
    with open(tmp, 'x') as f:
        f.write(text)
    refuse_existing(path)
    os.rename(tmp, path)


def _fmt(v, prec: int) -> str:
    """A table cell: numbers to prec significant figures, None empty."""
    if v is None:
        return ''
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return f'{float(v):.{prec}g}'
    return str(v)


def write_table_new(rows: List[Dict], stem: str, header: Sequence[str], note: str = '') -> List[str]:
    """rows as stem.csv ('# ' header lines, then the table) and stem.md (the header as a list, the note, the table)."""
    keys = list(dict.fromkeys(k for r in rows for k in r)) or ['none']
    buf = [f'# {h}' for h in header] + ([f'# {note}'] if note else [])

    def field(s: str) -> str:
        """Quote a CSV field that holds a comma, a quote or a line break."""
        return f'"{s}"' if any(c in s for c in ',"\n') else s
    lines = [','.join(field(k) for k in keys)]
    lines += [','.join(field(_fmt(r.get(k), 12)) for k in keys) for r in rows]
    write_text_new(stem + '.csv', '\n'.join(buf + lines) + '\n')
    md = ['## Provenance', ''] + [f'- {h}' for h in header] + [''] + ([note, ''] if note else [])
    md += ['| ' + ' | '.join(keys) + ' |', '|' + '---|' * len(keys)]
    md += ['| ' + ' | '.join(_fmt(r.get(k), 6).replace('|', '/') for k in keys) + ' |' for r in rows]
    write_text_new(stem + '.md', '\n'.join(md) + '\n')
    return [stem + '.csv', stem + '.md']


def file_record(path: str) -> str:
    """'path (size, mtime)' of an input, or 'path (missing)'."""
    if not os.path.exists(path):
        return f'{path} (missing)'
    st = os.stat(path)
    return (f'{os.path.realpath(path)} ({st.st_size} bytes, mtime '
            f'{datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")})')


def git_state() -> str:
    """The worktree's HEAD and the git status of this file ('' if git fails)."""
    try:
        c = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=HERE, capture_output=True, text=True, timeout=20)
        s = subprocess.run(['git', 'status', '--porcelain', '--', os.path.basename(__file__)], cwd=HERE,
                           capture_output=True, text=True, timeout=20)
        return f'{c.stdout.strip()}' + (f' (this file: {s.stdout.strip()})' if s.stdout.strip() else '')
    except Exception:  # noqa: BLE001
        return ''


def provenance(cfg: Dict, inputs: Sequence[str], extra: Sequence[str] = ()) -> List[str]:
    """Header lines of an output table: code, config, time, extra lines, inputs with sizes and mtimes."""
    return ([f'code: {os.path.realpath(__file__)} (git {git_state()})', f'config: {cfg.get("_config_path", "")}',
             f'written: {datetime.datetime.now().isoformat(timespec="seconds")}'] + list(extra)
            + [f'input: {file_record(p)}' for p in inputs])


##################################################################################
# Config

def load_config(path: str) -> Dict:
    """This module's YAML config, with its real path in _config_path."""
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(path)
    return cfg


def fmtp(cfg: Dict, t: str, **kw) -> str:
    """A path template of the config with {tsz_root} and the keywords filled in."""
    return os.path.expandvars(str(t)).format(tsz_root=os.path.expandvars(cfg['paths']['tsz_root']), **kw)


def mdf_config(cfg: Dict) -> Dict:
    """The mass-differential config (lensing readers), pointed at this config's summary dir and checked against its
    r_min and percentiles."""
    p = cfg['mass_differential_config']
    m = MDF.load_config(p if os.path.isabs(p) else os.path.join(HERE, p))
    sdir = os.path.realpath(fmtp(cfg, cfg['paths']['summary_dir']))
    if sdir != HC.sim_summary_dir(m['_hc']):
        m['sim_summary_dir'] = sdir
    if not np.isclose(float(m['r_min']), float(cfg['r_min_arcmin'])):
        raise ValueError(f"r_min {cfg['r_min_arcmin']} != the mass-differential config's {m['r_min']}")
    sels = m['binnings']['six']['sim_groups']
    if sels != group_names(cfg['percentiles'])[1:]:
        raise ValueError(f"percentiles {cfg['percentiles']} do not give the six-bin groups {sels}")
    return m


def per_halo_path(cfg: Dict, target: str, sim: str) -> str:
    """The per-galaxy file of a (target, simulation)."""
    return fmtp(cfg, cfg['paths']['per_halo'], target=target, sim=sim)


def model_kw(cfg: Dict) -> Dict:
    """ForwardModel keywords from the config (percentiles, host-mass statistics)."""
    st = cfg.get('stats', {})
    return {'percentiles': cfg['percentiles'], 'thresholds_log10': st.get('thresholds_log10', (13.5, 14.0, 14.3)),
            'host_column': st.get('host_mass_column', 'host_m500c_msun')}


##################################################################################
# Check 1: reproduction of the summary

def scaled_diff(a: np.ndarray, b: np.ndarray, axis_scale: Optional[int] = None) -> Tuple[float, float, bool]:
    """(max |a - b| / scale, max plain relative |a - b| / |b|, NaN patterns agree). scale = max |b| along the last axis
    (the radial bins of a profile) when axis_scale is set, else |b|."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    same_nan = bool(np.array_equal(np.isnan(a), np.isnan(b)))
    ok = np.isfinite(a) & np.isfinite(b)
    if not ok.any():
        return 0., 0., same_nan
    import warnings
    with np.errstate(invalid='ignore', divide='ignore'), warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        if axis_scale is not None:
            sc = np.nanmax(np.abs(np.where(np.isfinite(b), b, np.nan)), axis=-1, keepdims=True)
            sc = np.broadcast_to(sc, b.shape)
        else:
            sc = np.abs(b)
        d = np.abs(a - b)
        sd = np.where(ok & (sc > 0), d / np.where(sc > 0, sc, 1.), np.where(ok & (d > 0), np.inf, 0.))
        pr = np.where(ok & (np.abs(b) > 0), d / np.where(np.abs(b) > 0, np.abs(b), 1.), 0.)
    return float(np.max(sd)), float(np.max(pr)), same_nan


SUMMARY_QUANTITIES = (('y', -1), ('tau', -1), ('ds', -1), ('y_sum', None), ('tau_sum', None), ('ds_sum', None))


def compare_with_summary(out: Dict, sim: Dict, i: int, iv: int, full_only: bool) -> Dict:
    """The forward-model output against the summary's [sim i, variant iv] point values for the groups of out."""
    gidx = [sim['groups'].index(g) for g in out['groups']]
    use = [0] if full_only else list(range(len(gidx)))
    res = {'max_scaled': 0., 'max_plain': 0., 'worst': '', 'nan_ok': True, 'n_ok': True, 'sw_ok': True, 'sw_dev': 0.}
    for q, ax in SUMMARY_QUANTITIES:
        a = np.asarray(out[q])[use]
        b = np.asarray(sim[q][i, iv])[[gidx[u] for u in use]]
        s, p, same = scaled_diff(a, b, ax)
        res['nan_ok'] &= same
        if s > res['max_scaled']:
            res['max_scaled'], res['worst'] = s, q
        res['max_plain'] = max(res['max_plain'], p)
    n_s = np.asarray(sim['n'][i, iv])[[gidx[u] for u in use]]
    res['n_ok'] = bool(np.array_equal(np.asarray(out['n'])[use], n_s))
    sw = np.asarray(sim['sum_weights'][i, iv])[[gidx[u] for u in use]]
    res['sw_dev'] = float(np.max(np.abs(np.asarray(out['sum_weights'])[use] - sw) / np.maximum(np.abs(sw), 1e-300)))
    res['sw_ok'] = res['sw_dev'] <= 1e-12
    if full_only:   # the summary's other groups must be empty
        rest = [k for k in range(len(sim['groups'])) if sim['groups'][k] != 'full']
        res['n_ok'] &= bool(np.all(np.asarray(sim['n'][i, iv])[rest] == 0))
    return res


##################################################################################
# Check 2: stored lensing statistics

def read_stored_csv(path: str) -> List[Dict[str, str]]:
    """Rows of a stored CSV table, '#' comment lines skipped."""
    with open(path) as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


def fnum(s) -> float:
    """A table cell as float (NaN if empty or not a number)."""
    try:
        return float(s)
    except (TypeError, ValueError):
        return np.nan


def stored_close(a: float, b: float, rtol: float) -> Tuple[float, bool]:
    """(relative difference of a from the stored b, whether within rtol); both NaN counts as agreement."""
    if not (np.isfinite(a) and np.isfinite(b)):
        return np.nan, bool(np.isnan(a) and np.isnan(b))
    d = abs(a - b) / max(abs(b), 1e-300)
    return d, d <= rtol or abs(a - b) <= rtol * 1e-3


##################################################################################
# Runs

def run_check(cfg: Dict, out_dir: str, targets: Optional[Sequence[str]] = None, sims: Optional[Sequence[str]] = None,
              closure: bool = True, log=print) -> List[str]:
    """Checks 1-3 (module docstring), the pass/fail table in out_dir (refuses existing files)."""
    t_start = time.time()
    for name in ('checks.csv', 'checks.md', 'closure.csv', 'closure.md', 'recovery.csv', 'recovery.md',
                 'lensing_forms.csv', 'lensing_forms.md'):
        refuse_existing(os.path.join(out_dir, name))
    mcfg = mdf_config(cfg)
    hc = mcfg['_hc']
    ck = cfg['check']
    rtol = float(ck['rtol'])
    frtol = float(ck['fits_rtol'])
    kw = model_kw(cfg)
    rows: List[Dict] = []
    inputs: List[str] = []
    missing: List[str] = []
    targets = list(targets or ck['targets'])
    gmax = float(mcfg['models'].get('gamma_max', 10.))
    cmax = float(cfg.get('lensing', {}).get('cond_max', mcfg['cond_max']))
    fits_rows = read_stored_csv(fmtp(cfg, ck['fits_csv']))
    bins_rows = read_stored_csv(fmtp(cfg, ck['lensing_bins_csv']))
    inputs += [fmtp(cfg, ck['fits_csv']), fmtp(cfg, ck['lensing_bins_csv'])]
    lens_cache: Dict[Tuple[str, str], LensingData] = {}
    form_rows: List[Dict] = []

    def lensing(sample, form):
        """load_lensing, cached, with a row of the lensing_forms table."""
        key = (sample, form)
        if key not in lens_cache:
            lens_cache[key] = load_lensing(mcfg, sample, form, cmax, missing)
            d = lens_cache[key]
            form_rows.append({'sample': sample, 'form': form, 'n': len(d.x), 'n_jk': d.n_jk, 'hartlap': d.hartlap,
                              'cond': d.cond, 'cond_max': cmax, 'refused': d.refused, 'note': d.note,
                              'paths': ';'.join(d.paths)})
            inputs.extend(d.paths)
        return lens_cache[key]
    for target in targets:
        sim = MDF.load_sims(mcfg, target, missing)
        if sim is None:
            rows.append({'check': '1 reproduction', 'target': target, 'status': 'SKIPPED', 'note': 'no summary'})
            continue
        inputs.append(sim['path'])
        samples = HC.target_samples(hc, target)
        fwd: Dict[Tuple[str, str], Dict] = {}
        for i, label in enumerate(sim['sims']):
            if sims and not any(label.startswith(s) for s in sims):
                continue
            path = per_halo_path(cfg, target, label)
            if not os.path.isfile(path):
                rows.append({'check': '1 reproduction', 'target': target, 'sim': label, 'status': 'SKIPPED',
                             'note': f'{path} missing'})
                continue
            t0 = time.time()
            pool = load_pool(path, cfg['filters'], cfg['r_min_arcmin'])
            inputs += [path, sidecar_path(path)]
            log(f'{target} {label}: pool of {pool.n} loaded in {time.time() - t0:.1f} s')
            worst = {'max_scaled': 0., 'max_plain': 0., 'n_var': 0}
            for name, v in pool.variants.items():
                if name not in sim['variants']:
                    rows.append({'check': '1 reproduction', 'target': target, 'sim': label, 'variant': name,
                                 'status': 'FAIL', 'note': 'variant absent from the summary'})
                    continue
                iv = sim['variants'].index(name)
                full_only = not v.meta.get('mass_bins_valid', True)
                if len(v.members) < 2:
                    continue
                fm = ForwardModel(pool, v.members, v.proxy, **kw)
                out = fm(v.weights)
                fwd[(label, name)] = {'ds_sum': out['ds_sum'].copy(), 'ds': out['ds'].copy(), 'n': out['n'].copy()}
                c = compare_with_summary(out, sim, i, iv, full_only)
                ok = c['max_scaled'] <= rtol and c['nan_ok'] and c['n_ok'] and c['sw_ok']
                rows.append({'check': '1 reproduction', 'target': target, 'sim': label, 'variant': name,
                             'item': 'full' if full_only else 'full + six bins', 'quantity': c['worst'],
                             'value': c['max_scaled'], 'reference': 0., 'tolerance': rtol,
                             'status': 'ok' if ok else 'FAIL',
                             'note': f"max plain relative {c['max_plain']:.3g}; n equal {c['n_ok']}; sum_weights dev "
                                     f"{c['sw_dev']:.2g}; NaN patterns equal {c['nan_ok']}"
                                     + ('; mass_bins_valid false: full sample only' if full_only else '')})
                worst['max_scaled'] = max(worst['max_scaled'], c['max_scaled'])
                worst['max_plain'] = max(worst['max_plain'], c['max_plain'])
                worst['n_var'] += 1
                del fm
            for name in sim['variants']:   # summary rows without a file variant must be empty
                if name not in pool.variants:
                    iv = sim['variants'].index(name)
                    empty = bool(np.all(np.asarray(sim['n'][i, iv]) == 0))
                    rows.append({'check': '1 reproduction', 'target': target, 'sim': label, 'variant': name,
                                 'item': 'absent from the file', 'value': int(np.max(sim['n'][i, iv])),
                                 'reference': 0, 'status': 'ok' if empty else 'FAIL',
                                 'note': 'summary n of a variant absent from the per-galaxy file'})
            rows.append({'check': '1 reproduction (max over variants)', 'target': target, 'sim': label,
                         'item': f"{worst['n_var']} variants", 'value': worst['max_scaled'], 'tolerance': rtol,
                         'status': 'ok' if worst['max_scaled'] <= rtol else 'FAIL',
                         'note': f"max plain relative {worst['max_plain']:.3g}"})
            # tie order: the same membership through the union path
            for name in ck.get('tie_variants', []):
                for s in samples:
                    vn = name if len(samples) == 1 else f'{name}_{s}'
                    if vn not in pool.variants:
                        continue
                    rows += tie_rows(cfg, pool, vn, target, label, lensing(s, 'sum6'), kw)
            # check 2b: the density fits' chi2_actual from the full sample's per-halo Delta Sigma
            for s in samples:
                try:
                    ld = lensing(s, 'full6')
                except (FileNotFoundError, ValueError) as e:
                    missing.append(f'{s} full6: {e}')
                    continue
                rows += chi2_actual_rows(pool, target, label, s, samples, ld, mcfg)
            del pool
        # check 2: fits.csv and lensing_bins.csv
        for s in samples:
            try:
                ld = lensing(s, 'sum6')
                ld36 = lensing(s, 'bins36')
            except (FileNotFoundError, ValueError) as e:
                rows.append({'check': '2 stored lensing fits', 'target': target, 'sample': s, 'status': 'SKIPPED',
                             'note': str(e)})
                continue
            rows += stored_fit_rows(sim, target, s, samples, fwd, ld, ld36, fits_rows, bins_rows, mcfg, gmax, cmax,
                                    frtol, ck)
        MDF._SIM_CACHE.pop(target, None)
        del sim
    # forms of every sample with lensing
    for s in ck.get('lensing_samples', []):
        for form in LENSING_FORMS:
            try:
                lensing(s, form)
            except (FileNotFoundError, ValueError) as e:
                form_rows.append({'sample': s, 'form': form, 'refused': f'not available: {e}'})
    written = []
    cl_rows, rec_rows = [], []
    if closure:
        cl_rows, rec_rows, crow = run_closure(cfg, mcfg, lensing, log)
        rows += crow
        inputs.append(per_halo_path(cfg, cfg['closure']['target'], cfg['closure']['sim']))
    n_fail = sum(r.get('status') == 'FAIL' for r in rows)
    hdr = provenance(cfg, list(dict.fromkeys(inputs)),
                     [f'tolerances: check 1 rtol {rtol:g} on max |a - b| / max |b| over the radial bins of each profile '
                      f'(|b| for sums); check 2 fits_rtol {frtol:g} relative (the stored tables hold 6 significant '
                      f'figures)', f'FAIL rows: {n_fail}; run time {time.time() - t_start:.0f} s',
                      f'missing: {"; ".join(sorted(set(missing))) or "none"}'])
    written += write_table_new(rows, os.path.join(out_dir, 'checks'), hdr,
                               'Pass/fail table of tsz_mock_reweight.py --check (status ok / FAIL / info / SKIPPED).')
    written += write_table_new(form_rows, os.path.join(out_dir, 'lensing_forms'), hdr,
                               'The lensing data vectors: length, jackknife fields, Hartlap factor, condition number.')
    if cl_rows:
        written += write_table_new(cl_rows, os.path.join(out_dir, 'closure'), hdr,
                                   'Check 3a: closure inside the fixture family (TEST FIXTURE, not a prior).')
    if rec_rows:
        written += write_table_new(rec_rows, os.path.join(out_dir, 'recovery'), hdr,
                                   'Check 3b: the fixture family fitted to existing variants (TEST FIXTURE, not a prior).')
    log(f'check: {len(rows)} rows, {n_fail} FAIL; wrote {written}')
    return written


def tie_rows(cfg: Dict, pool: Pool, name: str, target: str, label: str, ld: LensingData, kw: Dict) -> List[Dict]:
    """Information: a variant's membership through the union path (union order, union proxy) against its members path
    (selection order, its own proxy): how much the order of tied proxies moves the six bins."""
    fm, w = variant_model(pool, name, quantities=('sums',), **kw)
    a = fm(w)
    fu = ForwardModel(pool, quantities=('sums',), **kw, tie_order='input')
    b = fu(union_weights(pool, name))
    del fu
    err = np.sqrt(np.diag(ld.C))
    iv2 = pool.filters.index('v2')
    out = []
    for q, unit in (('ds_sum', err), ('y_sum', None), ('tau_sum', None)):
        va = a[q][1:] if q == 'ds_sum' else a[q][1:, iv2]
        vb = b[q][1:] if q == 'ds_sum' else b[q][1:, iv2]
        rel = np.abs(vb / va - 1.)
        note = f'six bins, v2 filter for y and tau; union/members - 1 per bin: {np.round(vb / va - 1., 5).tolist()}'
        if unit is not None:
            note += f'; |difference| / data lensing error per bin: {np.round(np.abs(vb - va) / unit, 3).tolist()}'
        same_proxy = np.array_equal(union_proxy(pool)[pool.variants[name].members], pool.variants[name].proxy)
        out.append({'check': '1 info: tie order (union path vs members path)', 'target': target, 'sim': label,
                    'variant': name, 'quantity': q, 'value': float(np.max(rel)), 'status': 'info',
                    'note': note + f'; proxy__ equals log10 mstar: {same_proxy}'})
    return out


def chi2_actual_rows(pool: Pool, target: str, label: str, sample: str, samples: Sequence[str], ld: LensingData,
                     mcfg: Dict) -> List[Dict]:
    """Check 2b: chi2_actual of the density fits (fit_sham_density_lensing.chi2_of_profile: C_data / Hartlap +
    np.cov(per-halo Delta Sigma) / N over R0 >= r_min) from the forward model's full-sample Delta Sigma, for the
    sample's uncapped, unweighted variants whose fit record has chi2_actual."""
    rows = []
    io = HC.outer_bins(pool.R_arcmin, mcfg['r_min'])
    lik = LensingLikelihood(ld, mcfg['r_min'])
    same_data, data_note = True, ''
    jp = MDF.fmt(mcfg, mcfg['lensing']['conversion_check']['json'], sample=sample, sim=label)
    if os.path.isfile(jp):          # the density fit's own record of its lensing table
        with open(jp) as f:
            esd = ((json.load(f).get('inputs_identity') or {}).get('esd') or {}).get('path')
        if esd and os.path.realpath(esd) != os.path.realpath(ld.paths[0]):
            other = MDF._read_lensing_table(esd) if os.path.isfile(esd) else None
            mine = MDF._read_lensing_table(ld.paths[0])
            same_data = other is not None and np.array_equal(other['ds'], mine['ds']) and \
                np.array_equal(other['cov'], mine['cov'])
            data_note = (f'the density fit read {esd} ({os.path.basename(jp)} inputs_identity), this module '
                         f'{ld.paths[0]}: ds and cov ' + ('identical; ' if same_data else 'differ: not comparable; '))
    for name, v in pool.variants.items():
        rec = v.meta
        fr = rec.get('fit_record') or {}
        if 'chi2_actual' not in fr or (len(samples) > 1 and rec.get('sample') != sample) or \
                (len(samples) == 1 and rec.get('sample') not in (None, sample)):
            continue
        base = {'check': '2b density-fit chi2_actual (full6)', 'target': target, 'sim': label, 'sample': sample,
                'variant': name, 'quantity': 'chi2_actual', 'reference': fr['chi2_actual']}
        if rec.get('capped') or rec.get('weighted') or len(v.members) != int(rec.get('n_select', len(v.members))):
            rows.append({**base, 'status': 'info', 'note': 'not comparable: capped random subsample or weighted '
                                                           f"(n_select {rec.get('n_select')}, n_stacked {len(v.members)})"})
            continue
        p = pool['ds'][v.members][:, io].astype(np.float64)
        m = p.mean(axis=0)
        Cs = np.atleast_2d(np.cov(p.T)) / len(p)
        c2 = lik.chi2(m, Cs)
        d, ok = stored_close(c2, float(fr['chi2_actual']), 1e-5)
        rows.append({**base, 'value': c2, 'tolerance': 1e-5,
                     'status': ('ok' if ok else 'FAIL') if same_data else 'info',
                     'note': data_note + f'relative difference {d:.3g}; data {os.path.basename(ld.paths[0])} (n_jk '
                                         f'{ld.n_jk}, Hartlap {ld.hartlap:.6g})'})
    return rows


def stored_fit_rows(sim: Dict, target: str, sample: str, samples: Sequence[str], fwd: Dict, ld: LensingData,
                    ld36: LensingData, fits_rows: List[Dict], bins_rows: List[Dict], mcfg: Dict, gmax: float,
                    cmax: float, rtol: float, ck: Dict) -> List[Dict]:
    """Check 2: the six-bin lensing rows of fits.csv (M0, M1 with the effective variance C_d / h + alpha^2 C_sim, C_sim
    from the summary's ds_sum_boot) and of lensing_bins.csv (per outer bin, from the bins36 vector), recomputed from the
    data vectors of load_lensing and the forward model's Delta Sigma; and this module's chi2 at the stored M0 alpha."""
    rows = []
    igs = MDF.sim_groups(sim, mcfg['binnings']['six']['sim_groups'])
    lik = LensingLikelihood(ld, mcfg['r_min'])
    io = HC.outer_bins(sim['R_arcmin'], mcfg['r_min'])
    bins_sims = ck.get('lensing_bins_sims', [])
    n_cmp = {'fits': 0, 'bins': 0}
    worst = {'fits': 0., 'bins': 0.}
    for r in fits_rows:
        if r['sample'] != sample or r['binning'] != 'six' or r['tracer'] != 'lensing':
            continue
        key = (r['sim'], r['sim_variant'])
        base = {'check': '2 fits.csv lensing (six bins)', 'target': target, 'sim': r['sim'], 'sample': sample,
                'variant': r['variant']}
        if key not in fwd:
            rows.append({**base, 'status': 'SKIPPED', 'note': 'no forward model for this (sim, variant)'})
            continue
        i, iv = sim['sims'].index(r['sim']), sim['variants'].index(r['sim_variant'])
        m = fwd[key]['ds_sum'][1:]
        C_m, _ = MDF.cov_from_samples(np.asarray(sim['ds_sum_boot'][i, iv][igs], float).T)
        Cd = ld.C / ld.hartlap
        f0 = MDF.lin_model(ld.x, m, Cd, C_m, 'M0', cmax)
        f1 = MDF.lin_model(ld.x, m, Cd, C_m, 'M1', cmax)
        a_st = fnum(r['jk_M0_alpha'])
        mine = lik.chi2(a_st * m, a_st ** 2 * C_m)
        pairs = [('jk_hartlap', ld.hartlap), ('jk_cond_data', ld.cond), ('jk_M0_alpha', f0['alpha']),
                 ('jk_M0_alpha_err', f0['alpha_err']), ('jk_M0_chi2', f0['chi2']), ('jk_M1_alpha', f1['alpha']),
                 ('jk_M1_chi2', f1['chi2']), ('jk_M1_c', f1['c'])]
        pairs += [(f'data_k{k}', ld.x[k]) for k in range(len(m))] + [(f'sim_k{k}', m[k]) for k in range(len(m))]
        devs = {}
        okall = True
        for col, val in pairs:
            d, ok = stored_close(float(val), fnum(r.get(col)), rtol)
            devs[col] = d
            okall &= ok
        d_mine, ok_mine = stored_close(mine, fnum(r['jk_M0_chi2']), max(rtol, 1e-4))
        wc = max((v for v in devs.values() if np.isfinite(v)), default=np.nan)
        worst['fits'] = max(worst['fits'], wc)
        n_cmp['fits'] += 1
        rows.append({**base, 'item': 'jk M0 and M1', 'quantity': 'jk_M0_alpha', 'value': f0['alpha'],
                     'reference': a_st, 'tolerance': rtol, 'status': 'ok' if okall and ok_mine else 'FAIL',
                     'note': f"M0 chi2 {f0['chi2']:.6g} (stored {r['jk_M0_chi2']}), M1 alpha {f1['alpha']:.6g} "
                             f"(stored {r['jk_M1_alpha']}), M1 chi2 {f1['chi2']:.6g} (stored {r['jk_M1_chi2']}); "
                             f"this module's chi2 at the stored M0 alpha {mine:.6g} (rel {d_mine:.2g}); max relative "
                             f"deviation over {len(pairs)} columns {wc:.3g}"})
    for r in bins_rows:
        if r['sample'] != sample or r['binning'] != 'six' or (bins_sims and not any(r['sim'].startswith(s)
                                                                                     for s in bins_sims)):
            continue
        key = (r['sim'], r['sim_variant'])
        if key not in fwd:
            continue
        i, iv = sim['sims'].index(r['sim']), sim['variants'].index(r['sim_variant'])
        R0 = fnum(r['R0'])
        rr = int(np.flatnonzero(np.isclose(sim['R_arcmin'], R0))[0])
        jr = int(np.flatnonzero(io == rr)[0])
        K = len(ld.selections)
        sel = np.arange(K) * len(io) + jr
        x, C = ld36.x[sel], ld36.C[np.ix_(sel, sel)]
        h = TS.hartlap(ld36.n_jk, K)
        m = fwd[key]['ds'][1:, rr]
        B = np.asarray(sim['ds_boot'][i, iv][igs][..., [rr]], float)
        C_m, _ = MDF.cov_from_samples(np.transpose(B, (1, 2, 0)).reshape(B.shape[1], -1))
        f0 = MDF.lin_model(x, m, C / h, C_m, 'M0', cmax)
        f1 = MDF.lin_model(x, m, C / h, C_m, 'M1', cmax)
        pairs = [('jk_hartlap', h), ('jk_M0_alpha', f0['alpha']), ('jk_M0_chi2', f0['chi2']),
                 ('jk_M1_alpha', f1['alpha']), ('jk_M1_chi2', f1['chi2'])]
        pairs += [(f'data_k{k}', x[k]) for k in range(K)] + [(f'sim_k{k}', m[k]) for k in range(K)]
        okall, wc = True, 0.
        for col, val in pairs:
            d, ok = stored_close(float(val), fnum(r.get(col)), rtol)
            okall &= ok
            wc = max(wc, d) if np.isfinite(d) else wc
        worst['bins'] = max(worst['bins'], wc)
        n_cmp['bins'] += 1
        rows.append({'check': '2 lensing_bins.csv (per outer bin)', 'target': target, 'sim': r['sim'],
                     'sample': sample, 'variant': r['variant'], 'item': f'R0 {R0:g}', 'quantity': 'jk_M0_alpha',
                     'value': f0['alpha'], 'reference': fnum(r['jk_M0_alpha']), 'tolerance': rtol,
                     'status': 'ok' if okall else 'FAIL',
                     'note': f"M0 chi2 {f0['chi2']:.6g} (stored {r['jk_M0_chi2']}); max relative deviation over "
                             f"{len(pairs)} columns {wc:.3g}"})
    rows.append({'check': '2 stored lensing (summary)', 'target': target, 'sample': sample, 'status': 'info',
                 'value': max(worst.values()), 'tolerance': rtol,
                 'note': f"{n_cmp['fits']} fits.csv rows (max deviation {worst['fits']:.3g}), {n_cmp['bins']} "
                         f"lensing_bins.csv rows (max deviation {worst['bins']:.3g})"})
    return rows


##################################################################################
# Check 3: closure and recovery

def base_selection(pool: Pool, base: str) -> Tuple[np.ndarray, np.ndarray]:
    """(idx, base weights) of a closure base: 'union' (every union galaxy, weight 1) or a variant's members (its
    weights)."""
    if base == 'union':
        return np.arange(pool.n, dtype=np.int64), np.ones(pool.n)
    v = pool.variants[base]
    return v.members, v.weights


def run_closure(cfg: Dict, mcfg: Dict, lensing, log=print) -> Tuple[List[Dict], List[Dict], List[Dict]]:
    """Check 3 (closure inside the fixture family; recovery of existing variants). Returns (closure rows, recovery rows,
    check rows)."""
    cc = cfg['closure']
    fx = cc['fixture']
    kw = model_kw(cfg)
    pool = load_pool(per_halo_path(cfg, cc['target'], cc['sim']), cfg['filters'], cfg['r_min_arcmin'])
    ld = lensing(cc['sample'], cc.get('form', 'sum6'))
    lik = LensingLikelihood(ld, mcfg['r_min'])
    quant = ('ds', 'sums', 'stats')
    proxy_all = union_proxy(pool, cfg.get('union_proxy', 'log10_mstar'))
    tie = dict(tie_order=cfg.get('tie_order', 'input'), tie_seed=cfg.get('tie_seed'))
    bound, step = float(cc['bound']), float(cc['diff_step'])
    crow, cl_rows, rec_rows = [], [], []
    # (a) closure
    idx, bw = base_selection(pool, cc['base'])
    t0 = time.time()
    fm = ForwardModel(pool, idx, proxy_all[idx], quantities=quant, **kw, **tie)
    log(f'closure: base {cc["base"]} ({len(idx)} galaxies) model built in {time.time() - t0:.1f} s')
    fam = FixtureFamily(pool, idx, bw, fx['host_column'], fx['host_edges_log10'], fx['fixed_bin'], fx['satellite'])
    truth = np.asarray(cc['truth'], float)
    t0 = time.time()
    out_t = fm(fam.weights(truth))
    t_call = time.time() - t0
    m_true = lik.model_vector(out_t)
    P_true, plabs = prediction_vector(out_t, pool.filters)
    rng = np.random.default_rng(int(cc['seed']))
    Lc = np.linalg.cholesky(ld.C)
    reals = [('noise-free', np.zeros(len(m_true)))]
    reals += [(f'noise {k}', Lc @ rng.standard_normal(len(m_true))) for k in range(int(cc['n_realisations']))]
    pulls_th, pulls_P, errs_P, th_hat, P_hat, flagsets = [], [], [], [], [], []
    for name, noise in reals:
        lik_k = LensingLikelihood(LensingData(**{**ld.__dict__, 'x': m_true + noise}), mcfg['r_min'])
        f = fit_family(fm, fam, lik_k, np.zeros(fam.n_params), bound, step)
        pth = (f['theta'] - truth) / f['theta_err']
        pP = (f['pred'] - P_true) / f['pred_err']
        if name == 'noise-free':
            nf = f
        else:
            pulls_th.append(pth)
            pulls_P.append(pP)
            errs_P.append(f['pred_err'])
            th_hat.append(f['theta'])
            P_hat.append(f['pred'])
            flagsets.append(f['flags'])
        cl_rows.append({'realisation': name, 'chi2': f['chi2'], 'nfev': f['nfev'], 'seconds': f['seconds'],
                        'flag': f['flag'], 'cond_fisher': f['cond_fisher'], 'lsq_status': f['status'],
                        'lsq_message': f['message'],
                        'fisher_eigenvalues': ' '.join(f'{x:.3g}' for x in f['fisher_eigenvalues']),
                        **{f'{n}': t for n, t in zip(fam.names, f['theta'])},
                        **{f'{n}_err': e for n, e in zip(fam.names, f['theta_err'])},
                        **{f'pull_{n}': p for n, p in zip(fam.names, pth)},
                        **{f'pull_{lab}': p for lab, p in zip(plabs, pP)}})
    pulls_th, pulls_P, errs_P = np.array(pulls_th), np.array(pulls_P), np.array(errs_P)
    th_hat, P_hat = np.array(th_hat), np.array(P_hat)
    n_r = len(pulls_th)

    def spread(v, true):
        """Mean, scatter and bias over the scatter of the mean of recovered values (NaN ignored)."""
        v = v[np.isfinite(v)]
        if len(v) < 2:
            return {'recovered_mean': np.nan, 'recovered_scatter': np.nan, 'bias_over_scatter_of_mean': np.nan}
        sd = float(np.std(v, ddof=1))
        return {'recovered_mean': float(np.mean(v)), 'recovered_scatter': sd,
                'bias_over_scatter_of_mean': float((np.mean(v) - true) / (sd / np.sqrt(len(v)))) if sd > 0 else np.nan}

    def pstats(x):
        """Mean, std and error of the mean of pulls over the realisations with linearised errors (NaN ignored)."""
        x = x[np.isfinite(x)]
        if len(x) < 2:
            return {'pull_mean': np.nan, 'pull_std': np.nan, 'pull_mean_err': np.nan, 'n_with_errors': len(x)}
        sd = float(np.std(x, ddof=1))
        return {'pull_mean': float(np.mean(x)), 'pull_std': sd, 'pull_mean_err': sd / np.sqrt(len(x)),
                'n_with_errors': len(x)}
    for j, n in enumerate(fam.names):
        cl_rows.append({'realisation': 'summary', 'quantity': n, 'truth': truth[j],
                        'noise_free_value': nf['theta'][j], 'noise_free_pull': (nf['theta'][j] - truth[j]) /
                        nf['theta_err'][j], 'median_err': float(np.nanmedian(
                            [r[f'{n}_err'] for r in cl_rows if str(r.get('realisation', '')).startswith('noise ')])),
                        'n_error_wider_than_bound': sum(any(n in x and x.startswith('error > bound') for x in fs)
                                                        for fs in flagsets),
                        **pstats(pulls_th[:, j]), 'n_realisations': n_r, **spread(th_hat[:, j], truth[j])})
    for j, lab in enumerate(plabs):
        cl_rows.append({'realisation': 'summary', 'quantity': lab, 'truth': P_true[j],
                        'noise_free_value': nf['pred'][j], 'noise_free_pull': (nf['pred'][j] - P_true[j]) /
                        nf['pred_err'][j], 'median_err': float(np.nanmedian(errs_P[:, j])),
                        'median_rel_err': float(np.nanmedian(errs_P[:, j]) / abs(P_true[j])) if P_true[j] else np.nan,
                        **pstats(pulls_P[:, j]), 'n_realisations': n_r, **spread(P_hat[:, j], P_true[j]),
                        'recovered_scatter_rel': float(np.std(P_hat[:, j], ddof=1) / abs(P_true[j])) if P_true[j]
                        else np.nan})
    with np.errstate(invalid='ignore', divide='ignore'):
        nf_pull = np.abs((nf['pred'] - P_true) / nf['pred_err'])
        max_nf = float(np.nanmax(nf_pull)) if np.any(np.isfinite(nf_pull)) else np.nan
        ps = [pstats(pulls_P[:, j]) for j in range(len(plabs))]
        pm = np.array([abs(x['pull_mean']) / x['pull_mean_err'] if x['pull_mean_err'] > 0 else np.nan for x in ps])
    base_cols = {'target': cc['target'], 'sim': cc['sim'], 'variant': cc['base']}
    crow.append({'check': '3a closure (noise-free)', **base_cols,
                 'quantity': 'max |pred - truth| / pred_err', 'value': max_nf, 'tolerance': cc['noise_free_tol'],
                 'status': 'ok' if max_nf <= float(cc['noise_free_tol']) else
                 ('FAIL' if np.isfinite(max_nf) else 'info'),
                 'note': f"chi2 {nf['chi2']:.3g}; theta {np.round(nf['theta'], 4).tolist()} vs truth {truth.tolist()}; "
                         f"flags: {nf['flag'] or 'none'}; one forward call on the {len(idx)}-galaxy base "
                         f"{t_call:.3f} s"})
    # (i) degeneracy: directions of theta the lensing does not fix (Fisher eigenvalues of the noise-free fit)
    ev = np.sort(nf['fisher_eigenvalues'])[::-1]
    n_wide = sum(any(x.startswith('error > bound') for x in fs) for fs in flagsets)
    n_deg = sum(any(x.startswith('degenerate') for x in fs) for fs in flagsets)
    crow.append({'check': '3a closure: degeneracy (information)', **base_cols,
                 'quantity': 'Fisher eigenvalues of the noise-free fit (whitened, per unit ln factor)',
                 'value': float(ev[-1]) if len(ev) else np.nan, 'status': 'info',
                 'note': f"eigenvalues {' '.join(f'{x:.3g}' for x in ev)}; sigma along each 1/sqrt "
                         f"{' '.join(f'{1 / np.sqrt(x):.3g}' if x > 0 else 'inf' for x in ev)}; noise-free linearised "
                         f"errors {np.round(nf['theta_err'], 3).tolist()} (bound {bound:g}); realisations with a "
                         f"linearised error wider than the bound {n_wide} of {n_r}, with no linearised errors "
                         f"(degenerate) {n_deg} of {n_r}. In these directions the minimiser stays near the start "
                         f"(theta = 0): the recovered means of the badly constrained parameters are pulled towards 0."})
    # (ii) the piecewise-constant objective stops the noise-free fit early
    crow.append({'check': '3a closure: early stop (information)', **base_cols,
                 'quantity': 'noise-free chi2 at the fit', 'value': nf['chi2'], 'status': 'info',
                 'note': f"exact chi2 at the truth is 0; the fit stopped at chi2 {nf['chi2']:.3g} with theta "
                         f"{np.round(nf['theta'], 4).tolist()} (truth {truth.tolist()}) after {nf['nfev']} evaluations, "
                         f"least_squares status {nf['status']} ({nf['message']}): the objective is piecewise constant "
                         f"in theta (bin edges move by whole galaxies), so finite-difference steps "
                         f"{np.round(nf['step'], 4).tolist()} see edge noise and the minimiser stops short"})
    sp = np.array([x['pull_std'] for x in ps])
    pth = [pstats(pulls_th[:, j]) for j in range(len(fam.names))]
    crow.append({'check': '3a closure (noise realisations)', **base_cols,
                 'quantity': 'max |mean pull| / its error over predictions',
                 'value': float(np.nanmax(pm)) if np.any(np.isfinite(pm)) else np.nan,
                 'tolerance': cc['pull_bias_tol'],
                 'status': 'ok' if np.nanmax(pm) <= float(cc['pull_bias_tol']) else 'FAIL',
                 'note': f'{n_r} realisations; pulls use the linearised errors, which are not meaningful in the '
                         f'degenerate directions (see the degeneracy row); pull std over predictions '
                         f'{np.nanmin(sp):.3g}-{np.nanmax(sp):.3g}; parameter pull means '
                         f"{[round(x['pull_mean'], 3) for x in pth]}, stds {[round(x['pull_std'], 3) for x in pth]} "
                         f'(Hartlap {ld.hartlap:.4g}: the fit uses C / h, the noise is drawn from C)'})
    del fm
    # (b) recovery of existing variants
    for tname in cc['recovery_targets']:
        tv = pool.variants[tname]
        ftm, tw = variant_model(pool, tname, quantities=quant, **kw)
        out_true = ftm(tw)
        del ftm
        P_tv, _ = prediction_vector(out_true, pool.filters)
        lik_t = LensingLikelihood(LensingData(**{**ld.__dict__, 'x': lik.model_vector(out_true)}), mcfg['r_min'])
        for base in cc['recovery_bases']:
            idx, bw = base_selection(pool, base)
            fm = ForwardModel(pool, idx, proxy_all[idx], quantities=quant, **kw, **tie)
            fam = FixtureFamily(pool, idx, bw, fx['host_column'], fx['host_edges_log10'], fx['fixed_bin'],
                                fx['satellite'])
            f = fit_family(fm, fam, lik_t, np.zeros(fam.n_params), bound, step)
            w_hat = fam.weights(f['theta'])
            inbase = np.isin(tv.members, idx)
            hf = np.asarray(pool['host_fof'], float)
            cap = tv.meta.get('halo_mass_upper')
            info = {'n_target': len(tv.members), 'frac_target_in_base': float(inbase.mean()),
                    'n_base': len(idx), 'target_capped': tv.meta.get('capped'),
                    'target_n_select': tv.meta.get('n_select'), 'target_max_host_fof': float(hf[tv.members].max()),
                    'base_frac_host_fof_gt_target_max': float(np.mean(hf[idx] > hf[tv.members].max())),
                    'fit_weighted_frac_host_fof_gt_target_max': float(
                        np.sum(w_hat * (hf[idx] > hf[tv.members].max())) / np.sum(w_hat)),
                    'target_min_log10_mstar': float(np.min(proxy_all[tv.members])),
                    'base_frac_below_target_min_mstar': float(np.mean(proxy_all[idx] < np.min(proxy_all[tv.members]))),
                    'target_satellite_fraction': float(out_true['satellite_fraction'][0]),
                    'fit_satellite_fraction': float(f['out']['satellite_fraction'][0]), 'halo_mass_upper': cap}
            rec_rows.append({'target_variant': tname, 'base': base, 'quantity': 'fit', 'chi2_lensing': f['chi2'],
                             'n_data': len(lik_t.x), 'flag': f['flag'], 'nfev': f['nfev'],
                             **{n: t for n, t in zip(fam.names, f['theta'])},
                             **{f'{n}_err': e for n, e in zip(fam.names, f['theta_err'])}, **info})
            for j, lab in enumerate(plabs):
                rec_rows.append({'target_variant': tname, 'base': base, 'quantity': lab, 'true': P_tv[j],
                                 'recovered': f['pred'][j], 'recovered_err': f['pred_err'][j],
                                 'ratio': f['pred'][j] / P_tv[j] if P_tv[j] else np.nan,
                                 'pull': (f['pred'][j] - P_tv[j]) / f['pred_err'][j] if f['pred_err'][j] > 0 else np.nan})
            iy = plabs.index('y_sum|full|v2')
            crow.append({'check': '3b recovery (information)', 'target': cc['target'], 'sim': cc['sim'],
                         'variant': tname, 'item': f'base {base}', 'quantity': 'y_sum|full|v2 recovered / true',
                         'value': f['pred'][iy] / P_tv[iy], 'status': 'info',
                         'note': f"lensing chi2 at the best fit {f['chi2']:.3g} ({len(lik_t.x)} points, noise-free "
                                 f"data); pull {(f['pred'][iy] - P_tv[iy]) / f['pred_err'][iy]:.3g}; flag "
                                 f"{f['flag'] or 'none'}; target members in base {info['frac_target_in_base']:.4f}"})
            log(f'recovery {tname} from {base}: chi2 {f["chi2"]:.3g}, y ratio {f["pred"][iy] / P_tv[iy]:.4f}')
            del fm
    return cl_rows, rec_rows, crow


##################################################################################
# Diagnostic

def log10_safe(x: np.ndarray) -> np.ndarray:
    """log10, -inf where x <= 0."""
    x = np.asarray(x, float)
    with np.errstate(divide='ignore'):
        return np.where(x > 0, np.log10(np.where(x > 0, x, 1.)), -np.inf)


def cell_labels(edges: Sequence[float]) -> List[str]:
    """Labels of the bins of interior edges (open-ended outer bins)."""
    e = [-np.inf] + list(edges) + [np.inf]
    return [f'[{a:g},{b:g})' for a, b in zip(e[:-1], e[1:])]


def data_y_errors(mcfg: Dict, sample: str, ymap: str, missing: List[str]) -> Optional[Dict]:
    """The data's v2-filter y error per stellar-mass bin (outer sums, jackknife) and of the full sample, from the six-bin
    joint stack (tsz_mass_differential_full.load_group, tsz_joint_io.outer_sums / full_stat)."""
    filt = next(f for f in mcfg['filters'] if f['sim'] == 'v2')
    g = MDF.load_group(mcfg, sample, filt, 'six', missing)
    if g is None:
        return None
    sels = list(mcfg['binnings']['six']['selections'])
    s = tj.outer_sums(g, mcfg['r_min'], sels, [ymap])
    f = tj.full_stat(g, [ymap], mcfg['r_min'])
    return {'err': s['err_jk'][:, 0], 'value': s['sums'][:, 0], 'full_err': float(np.sqrt(f.cov_jk()[0, 0])),
            'full': float(f.value[0]), 'path': g['path'], 'n_patch': s['n_patch']}


def run_diagnostic(cfg: Dict, out_dir: str, fig_dir: str, target: str, sim_label: str, sample: str,
                   log=print) -> List[str]:
    """Coverage and response tables (module docstring) in out_dir, figures and summary.md in fig_dir."""
    t_start = time.time()
    dc = cfg['diagnostic']
    pre = cfg['output'].get('figure_prefix', 'tsz_mock_reweight_')
    stem = f'{target}_{sim_label}'
    names = {k: os.path.join(out_dir, f'{k}_{stem}') for k in ('coverage', 'response', 'derivatives', 'fisher')}
    figs = {k: os.path.join(fig_dir, f'{pre}{k}_{stem}.png') for k in ('coverage', 'response', 'derivatives')}
    summ = os.path.join(fig_dir, f'{pre}summary_{stem}.md')
    for p in [v + e for v in names.values() for e in ('.csv', '.md')] + list(figs.values()) + [summ]:
        refuse_existing(p)
    mcfg = mdf_config(cfg)
    kw = model_kw(cfg)
    missing: List[str] = []
    path = per_halo_path(cfg, target, sim_label)
    pool = load_pool(path, cfg['filters'], cfg['r_min_arcmin'])
    he, me = list(dc['host_edges_log10']), list(dc['mstar_edges_log10'])
    hcol = dc.get('host_column', 'host_m500c_msun')
    lh = log10_safe(pool[hcol])
    lm = log10_safe(pool['mstar'])
    hb = np.digitize(lh, he)
    mb = np.where(np.isfinite(lm), np.digitize(lm, me) + 1, 0)      # 0: mstar = 0
    cs = np.where(np.asarray(pool['is_central'], bool), 0, 1)
    hl, ml = cell_labels(he), ['mstar=0'] + cell_labels(me)
    csl = ['central', 'satellite']
    vnames = list(pool.variants)
    # coverage
    nh, nm = len(hl), len(ml)
    cell3 = (hb * nm + mb) * 2 + cs
    cnt = np.bincount(cell3, minlength=nh * nm * 2)
    sel = {v: np.bincount(cell3[pool.variants[v].members], minlength=nh * nm * 2) for v in vnames}
    cov_rows = []
    for a in range(nh):
        for b in range(nm):
            for c in range(2):
                k = (a * nm + b) * 2 + c
                if cnt[k] == 0 and all(sel[v][k] == 0 for v in vnames):
                    continue
                cov_rows.append({f'log10_{hcol}': hl[a], 'log10_mstar': ml[b], 'type': csl[c], 'n_pool': int(cnt[k]),
                                 **{f'frac_{v}': (sel[v][k] / cnt[k]) if cnt[k] else np.nan for v in vnames}})
    # response: cells of host mass x central/satellite
    cell2 = hb * 2 + cs
    nc = nh * 2
    clab = [f'{hl[a]} {csl[c]}' for a in range(nh) for c in range(2)]
    A, layout = build_rows(pool, np.arange(pool.n), ('sums',), kw['thresholds_log10'], kw['host_column'])
    colo = {k: c for k, _, c in layout}
    fn = pool.filters
    qcols = [('ds_sum', colo['ds_sum'])] + [(f'y_sum_{f}', colo['y_sum'] + j) for j, f in enumerate(fn)] + \
        [(f'tau_sum_{f}', colo['tau_sum'] + j) for j, f in enumerate(fn)]
    npool = np.bincount(cell2, minlength=nc)
    resp_rows = []
    refs = [v for v in dc['reference_variants'] if v in pool.variants]
    share = {}
    for v in refs:
        w = union_weights(pool, v)
        share[v] = {}
        for q, c in qcols:
            tot = float(w @ A[:, c])
            share[v][q] = np.bincount(cell2, weights=w * A[:, c], minlength=nc) / tot
        share[v]['n'] = np.bincount(cell2, weights=w, minlength=nc) / w.sum()
    for k in range(nc):
        row = {'cell': clab[k], 'n_pool': int(npool[k])}
        for q, c in qcols:
            row[f'mean_{q}'] = float(np.bincount(cell2, weights=A[:, c], minlength=nc)[k] / npool[k]) if npool[k] \
                else np.nan
        for v in refs:
            row[f'{v}_frac_galaxies'] = share[v]['n'][k]
            for q, _ in qcols:
                row[f'{v}_share_{q}'] = share[v][q][k]
        resp_rows.append(row)
    del A
    # derivatives d mean / d ln w_cell on the members path of each reference variant
    ld = load_lensing(mcfg, sample, 'sum6', missing=missing)
    lerr = np.sqrt(np.diag(ld.C))
    ye = data_y_errors(mcfg, sample, dc.get('ymap', 'nilc-fid'), missing)
    eps = float(dc['epsilon'])
    der_rows, fis_rows = [], []
    D_store = {}
    iv2 = fn.index('v2')
    for v in refs:
        fm, w0 = variant_model(pool, v, quantities=('sums',), **kw)
        mcell = cell2[pool.variants[v].members]
        base = fm(w0)
        t0 = time.time()
        fm(w0)
        t_call = time.time() - t0
        G = len(group_names(cfg['percentiles']))
        Dds, Dy, Dt = np.zeros((G, nc)), np.zeros((G, len(fn), nc)), np.zeros((G, len(fn), nc))
        for k in range(nc):
            inc = mcell == k
            if not inc.any():
                continue
            op, om = fm(w0 * np.where(inc, np.exp(eps), 1.)), fm(w0 * np.where(inc, np.exp(-eps), 1.))
            Dds[:, k] = (op['ds_sum'] - om['ds_sum']) / (2 * eps)
            Dy[:, :, k] = (op['y_sum'] - om['y_sum']) / (2 * eps)
            Dt[:, :, k] = (op['tau_sum'] - om['tau_sum']) / (2 * eps)
        D_store[v] = (Dds, Dy, Dt)
        groups = base['groups']
        for k in range(nc):
            row = {'reference': v, 'cell': clab[k], 'n_in_reference': int(np.sum(mcell == k))}
            for g, gn in enumerate(groups):
                row[f'dds_{gn}'] = Dds[g, k]
                e = ld.full_err if g == 0 else lerr[g - 1]
                row[f'dds_{gn}_over_data_err'] = Dds[g, k] / e
                row[f'dy_v2_{gn}'] = Dy[g, iv2, k]
                if ye is not None:
                    row[f'dy_v2_{gn}_over_data_err'] = Dy[g, iv2, k] / (ye['full_err'] if g == 0 else ye['err'][g - 1])
            for j, f in enumerate(fn):
                if f != 'v2':
                    row[f'dy_{f}_full'] = Dy[0, j, k]
                row[f'dtau_{f}_full'] = Dt[0, j, k]
            der_rows.append(row)
        # Fisher matrix of the six-bin lensing in the cell log-weights, and the y response along its eigenvectors
        Ch = ld.C / ld.hartlap
        Dl = Dds[1:]
        F = Dl.T @ np.linalg.solve(Ch, Dl)
        lam, U = np.linalg.eigh(F)
        order = np.argsort(lam)[::-1]
        el = np.concatenate([[ld.full_err], lerr])
        null_check = '; '.join(f'{g}: {abs(Dds[k].sum()) / el[k]:.3g}' for k, g in enumerate(groups))
        for r, j in enumerate(order):
            u = U[:, j]
            top = np.argsort(np.abs(u))[::-1][:3]
            row = {'reference': v, 'eigen_rank': r, 'eigenvalue': lam[j],
                   'sigma_along': 1. / np.sqrt(lam[j]) if lam[j] > 1e-12 * max(lam.max(), 1e-300) else np.inf,
                   'dy_v2_full_per_unit': float(Dy[0, iv2] @ u), 'dtau_v2_full_per_unit': float(Dt[0, iv2] @ u),
                   'top_cells': '; '.join(f'{clab[c]} {u[c]:+.2f}' for c in top),
                   'uniform_direction_residual': null_check, 'forward_call_s': t_call}
            if ye is not None:
                row['dy_v2_full_per_unit_over_data_err'] = row['dy_v2_full_per_unit'] / ye['full_err']
            fis_rows.append(row)
        del fm
    inputs = [path, sidecar_path(path)] + ld.paths + ([ye['path']] if ye else [])
    hdr = provenance(cfg, inputs, [f'target {target}, simulation {sim_label}, data sample {sample}; host mass '
                                   f'{hcol} ({MSUN_PER_MSUNH}); missing: {"; ".join(sorted(set(missing))) or "none"}'])
    written = []
    written += write_table_new(cov_rows, names['coverage'], hdr,
                               f'Pool galaxies per cell of (log10 {hcol}, log10 M*, central/satellite), and the fraction '
                               'of each cell every existing variant selects (mstar=0: stellar mass 0).')
    written += write_table_new(resp_rows, names['response'], hdr,
                               'Per cell of (log10 host mass, central/satellite): pool count, the mean per-galaxy sums '
                               'over R0 >= r_min (Delta Sigma comoving Msun/pc^2, y, tau per filter), and each '
                               'reference variant\'s fraction of galaxies and share of the summed quantities.')
    written += write_table_new(der_rows, names['derivatives'], hdr,
                               f'd(sample mean)/d ln w_cell (central differences, eps {eps:g}, members path of each '
                               'reference variant; the stellar-mass bins re-cut at every evaluation), in physical units '
                               'and over the data error (lensing: raw jackknife error per bin, sum6; y: the v2-filter '
                               f'{dc.get("ymap", "nilc-fid")} jackknife error of the six-bin joint stack).' +
                               ('' if ye else ' The y data errors were not available.'))
    written += write_table_new(fis_rows, names['fisher'], hdr,
                               'Eigen-decomposition of the six-bin lensing Fisher matrix in the cell log-weights '
                               '(D^T (C/h)^-1 D, D = d ds_sum / d ln w_cell): eigenvalue, 1/sqrt, the full-sample y and '
                               'tau change per unit step along the eigenvector, its three largest cell loadings. '
                               'uniform_direction_residual: per group, |sum over cells of d ds_sum / d ln w_cell| over '
                               'the data lensing error; it must vanish (a common rescaling of the weights changes no '
                               'mean; tested exactly zero for the forward model itself), so it measures the noise of the '
                               'finite differences (whole galaxies crossing the bin edges).')
    written += diagnostic_figures(figs, pool, cnt, sel, hl, ml, nh, nm, refs, share, qcols, clab, D_store, ld, ye,
                                  fn, target, sim_label)
    lines = [f'# Mock-sample reweighting: diagnostic for choosing a prior ({target}, {sim_label})', '',
             f'Written by `{os.path.realpath(__file__)}` --diagnostic on {datetime.date.today().isoformat()}; config '
             f'`{cfg.get("_config_path", "")}`. Machinery only; no prior chosen and nothing fitted to the data. '
             'Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`, hole2 = '
             "1.96', hole3 = 2.59'); lensing v2.1 (six stellar-mass bins, sum over R0 >= 2.875').", '',
             '## Tables', ''] + [f'- `{p}`' for p in written if p.endswith('.csv')] + ['', '## Figures', ''] + \
            [f'- `{p}`' for p in written if p.endswith('.png')] + ['', '## What the tables show', '',
             f'- Coverage: {len(cov_rows)} non-empty cells of (log10 {hcol}, log10 M*, central/satellite) over '
             f'{pool.n} pool galaxies ({int(np.sum(~np.isfinite(lm)))} with M* = 0); for each of the {len(vnames)} '
             'variants, the fraction of each cell it selects. A cell with pool count 0 cannot be filled by any '
             'weighting of this pool.',
             '- Response: per cell of (log10 host mass, central/satellite), the mean per-galaxy Delta Sigma, y and tau '
             f'sums, and the shares of {", ".join(refs)}.',
             '- Derivatives: the change of the sample means per unit change of ln w in one cell, in units of the '
             'data errors where available' + ('' if ye else ' (y data errors not available)') + '.',
             '- Fisher: the directions in cell log-weight space that the six-bin lensing constrains (large eigenvalue) '
             'and those it does not (small or zero eigenvalue), with the y and tau change along each.', '',
             f'Run time {time.time() - t_start:.0f} s. Missing inputs: {"; ".join(sorted(set(missing))) or "none"}.']
    write_text_new(summ, '\n'.join(lines) + '\n')
    written.append(summ)
    log(f'diagnostic: wrote {written}')
    return written


def diagnostic_figures(figs, pool, cnt, sel, hl, ml, nh, nm, refs, share, qcols, clab, D_store, ld, ye, fn, target,
                       sim_label) -> List[str]:
    """The coverage, response and derivative figures of run_diagnostic (paths in figs)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = []
    os.makedirs(os.path.dirname(figs['coverage']), exist_ok=True)
    # coverage: pool counts and the lensfit-like reference's fraction
    ref = refs[0] if refs else None
    fig, axs = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    for c, cname in enumerate(('central', 'satellite')):
        grid = np.array([[cnt[(a * nm + b) * 2 + c] for b in range(nm)] for a in range(nh)], float)
        with np.errstate(divide='ignore'):
            im = axs[0, c].imshow(np.log10(np.where(grid > 0, grid, np.nan)), origin='lower', aspect='auto',
                                  cmap='viridis')
        fig.colorbar(im, ax=axs[0, c], label='log10 pool galaxies')
        axs[0, c].set_title(f'pool, {cname}s')
        if ref is not None:
            fr = np.array([[sel[ref][(a * nm + b) * 2 + c] / cnt[(a * nm + b) * 2 + c] if cnt[(a * nm + b) * 2 + c]
                            else np.nan for b in range(nm)] for a in range(nh)])
            im = axs[1, c].imshow(fr, origin='lower', aspect='auto', cmap='magma', vmin=0, vmax=1)
            fig.colorbar(im, ax=axs[1, c], label=f'fraction selected by {ref}')
            axs[1, c].set_title(f'{ref}, {cname}s')
        for ax in axs[:, c]:
            ax.set_xticks(range(nm))
            ax.set_xticklabels(ml, rotation=60, fontsize=7)
            ax.set_yticks(range(nh))
            ax.set_yticklabels(hl, fontsize=7)
            ax.set_xlabel('log10 M* [Msun]')
            ax.set_ylabel('log10 host M500c [Msun]')
    fig.suptitle(f'{target} {sim_label}: pool coverage')
    fig.savefig(figs['coverage'], dpi=120)
    plt.close(fig)
    out.append(figs['coverage'])
    # response shares
    show = [q for q, _ in qcols if q in ('ds_sum', 'y_sum_v2', 'tau_sum_v2')]
    fig, axs = plt.subplots(len(refs) or 1, 1, figsize=(12, 4 * max(len(refs), 1)), constrained_layout=True,
                            squeeze=False)
    xx = np.arange(len(clab))
    for r, v in enumerate(refs):
        ax = axs[r, 0]
        width = 0.8 / (len(show) + 1)
        ax.bar(xx - 0.4 + width / 2, share[v]['n'], width, label='galaxies')
        for j, q in enumerate(show):
            ax.bar(xx - 0.4 + width * (j + 1.5), share[v][q], width, label=q)
        ax.set_xticks(xx)
        ax.set_xticklabels(clab, rotation=60, fontsize=7)
        ax.set_ylabel('share of the total')
        ax.set_title(f'{v}: share per cell (sums over R0 >= 2.875 arcmin; v2 filter)')
        ax.legend(fontsize=8)
    fig.savefig(figs['response'], dpi=120)
    plt.close(fig)
    out.append(figs['response'])
    # derivatives in units of the data errors
    iv2 = list(fn).index('v2')
    fig, axs = plt.subplots(len(refs) or 1, 2, figsize=(14, 4.5 * max(len(refs), 1)), constrained_layout=True,
                            squeeze=False)
    gl = ['full'] + [s.replace('mstar-', '') for s in ld.selections]
    for r, v in enumerate(refs):
        Dds, Dy, _ = D_store[v]
        el = np.concatenate([[ld.full_err], np.sqrt(np.diag(ld.C))])
        M1 = Dds / el[:, None]
        for c, (M, lab) in enumerate(((M1, 'd ds_sum / d ln w_cell / data lensing error'),
                                      ((Dy[:, iv2] / np.concatenate([[ye['full_err']], ye['err']])[:, None]) if ye
                                       else Dy[:, iv2], 'd y_sum(v2) / d ln w_cell' +
                                       (' / data y error' if ye else ' (no data error)')))):
            vmax = np.nanmax(np.abs(M)) or 1.
            im = axs[r, c].imshow(M.T, aspect='auto', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
            fig.colorbar(im, ax=axs[r, c])
            axs[r, c].set_title(f'{v}: {lab}', fontsize=9)
            axs[r, c].set_yticks(range(len(clab)))
            axs[r, c].set_yticklabels(clab, fontsize=6)
            axs[r, c].set_xticks(range(len(gl)))
            axs[r, c].set_xticklabels(gl, rotation=45, fontsize=7)
    fig.savefig(figs['derivatives'], dpi=120)
    plt.close(fig)
    out.append(figs['derivatives'])
    return out


##################################################################################
# Main

def main(argv: Optional[List[str]] = None) -> None:
    """Command line: --check, --diagnostic or --time-forward (module docstring)."""
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2], formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument('-p', '--config', required=True)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='checks 1-3: pass/fail table in output.checks_dir')
    mode.add_argument('--diagnostic', action='store_true', help='coverage and response tables, figures')
    mode.add_argument('--time-forward', action='store_true', help='time one forward call on a full pool')
    ap.add_argument('--out-dir', help='override output.checks_dir / output.diagnostic_dir')
    ap.add_argument('--fig-dir', help='override output.figure_dir (diagnostic)')
    ap.add_argument('--targets', nargs='*', help='check: targets (default check.targets)')
    ap.add_argument('--sims', nargs='*', help='check: simulation name prefixes')
    ap.add_argument('--no-closure', action='store_true', help='check: skip check 3')
    ap.add_argument('--target', help='diagnostic / time-forward: target (default diagnostic.target)')
    ap.add_argument('--sim', help='diagnostic / time-forward: simulation (default diagnostic.sim)')
    ap.add_argument('--sample', help='diagnostic: data sample (default diagnostic.sample)')
    a = ap.parse_args(argv)
    cfg = load_config(a.config)

    def log(msg):
        """Timestamped progress line."""
        print(f'[tsz_mock_reweight {time.strftime("%H:%M:%S")}] {msg}', flush=True)
    if a.check:
        run_check(cfg, a.out_dir or fmtp(cfg, cfg['output']['checks_dir']), a.targets, a.sims, not a.no_closure, log)
    elif a.diagnostic:
        dc = cfg['diagnostic']
        run_diagnostic(cfg, a.out_dir or fmtp(cfg, cfg['output']['diagnostic_dir']),
                       a.fig_dir or fmtp(cfg, cfg['output']['figure_dir']), a.target or dc['target'],
                       a.sim or dc['sim'], a.sample or dc['sample'], log)
    else:
        dc = cfg['diagnostic']
        t0 = time.time()
        pool = load_pool(per_halo_path(cfg, a.target or dc['target'], a.sim or dc['sim']), cfg['filters'],
                         cfg['r_min_arcmin'])
        t1 = time.time()
        fm = ForwardModel(pool, **model_kw(cfg), tie_order=cfg.get('tie_order', 'input'), tie_seed=cfg.get('tie_seed'))
        t2 = time.time()
        w = union_weights(pool, dc['reference_variants'][0])
        times = []
        for _ in range(5):
            t = time.time()
            fm(w)
            times.append(time.time() - t)
        log(f'pool {pool.n} galaxies: load {t1 - t0:.1f} s, build (all quantities, K = {fm.A.shape[1]}) '
            f'{t2 - t1:.1f} s, forward call {np.round(times, 3).tolist()} s')


if __name__ == '__main__':
    main()
