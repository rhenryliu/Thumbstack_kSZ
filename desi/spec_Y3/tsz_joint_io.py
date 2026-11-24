"""
tsz_joint_io.py
Readers of the joint groups of the mass-differential and dust-split tests, for downstream scripts.

tSZ: the files {cat}_data-rc-{random}_joint-{group}_{label}.npz that tsz_stack.py writes for
``selection.joint_groups`` (module docstring of tsz_stack.py, "Joint groups"): S selections' random-corrected
profiles (S, K maps, n valid bins) with their joint jackknife (samples on shared k-means patches, patch ids and
centres) and bootstrap covariances, the common random term and the full sample.

kSZ: the ksz_hole.npz files of tsz_hole_ksz.py (one per sample and filter; every selection and mean-velocity
convention in one file, one shared bootstrap and one jackknife per sample), read in optical depth
(tau = T_kSZ * tau_per_uK).

Every quantity carries its leave-one-patch-out samples as a JKStat (value, samples, patch ids and a key naming
the patch definition), so ratios and differences between groups get their jackknife errors from aligned samples
when the patches are the same (same key: the tSZ files of one sample share the k-means centres across filters
when their stacked objects agree; the kSZ files of one sample and run share theirs), and are treated as
independent otherwise (the tSZ and kSZ patches are fitted on different objects), which the result states.

Conventions: covariances are raw (jackknife (P - 1) / P sum over the patches, bootstrap ddof = 1), without a
Hartlap factor; a joint jackknife covariance of more than P - 1 elements is singular (invert blocks or sums only).
The outer sums use the bins R0 >= r_min (default 2.875', six bins for the v2 filter and both central-hole v2
filters), selected from each file's own radii.

    import tsz_joint_io as tj
    g = tj.load_tsz_group(tj.tsz_group_path('configs/tsz/massdiff_stack_LRG_z1_v2.yaml', 'mstar_pct'))
    s = tj.outer_sums(g, maps=['nilc-fid'])           # sums (S, 1), errors, covariance of the S sums
    k = tj.load_ksz_group(path_of_ksz_hole_npz, g['selections'], 'subset_mean')
    r = tj.combine(s['stat'], tj.ksz_outer_sums(k)['stat'], 'ratio')   # y / tau per selection
"""
import hashlib
import json
import os
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Union

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

R_MIN_OUTER = 2.875     # arcmin: the six outer bins, valid for the v2 filter and both central-hole v2 filters
FULL_KSZ = 'full'       # the full sample's set name in ksz_hole.npz (catalogue_mean only)
CONVENTIONS = ('catalogue_mean', 'subset_mean')
_RTOL = 1e-10
EMPTY_ROW_RTOL = 1e-8   # a kSZ jackknife row within this of its set's profile is an empty patch of that set


def scaled_dev(a: np.ndarray, ref: np.ndarray) -> float:
    """max |a - ref| / sqrt(ref_ii ref_jj) over the entries of a covariance (y and micro-K entries alike)."""
    d = np.abs(np.diag(ref))
    sc = np.sqrt(np.outer(d, d))
    sc[sc == 0] = 1.
    return float(np.max(np.abs(np.asarray(a) - ref) / sc))


def jackknife_covariance(samples: np.ndarray) -> np.ndarray:
    """(P - 1) / P sum (theta_i - mean)(theta_i - mean)^T of flattened jackknife samples (tsz_stack's)."""
    s = np.asarray(samples, dtype=np.float64).reshape(len(samples), -1)
    d = s - s.mean(axis=0)
    return (len(s) - 1.) / len(s) * d.T @ d


@dataclass
class JKStat:
    """A vector with its leave-one-patch-out samples.

    Attributes:
        value: (m,) the statistic.
        samples: (P, m) its value with each patch left out, rows in patch_ids order.
        patch_ids: (P,) ids of the patches (of the patch definition patch_key).
        patch_key: Names the patch definition; equal keys mean the same patches (aligned on patch_ids).
        labels: m labels.
        cov_boot: (m, m) bootstrap covariance, if known.
    """
    value: np.ndarray
    samples: np.ndarray
    patch_ids: np.ndarray
    patch_key: str
    labels: List[str] = field(default_factory=list)
    cov_boot: Optional[np.ndarray] = None

    def cov_jk(self) -> np.ndarray:
        return jackknife_covariance(self.samples)

    def err_jk(self) -> np.ndarray:
        return np.sqrt(np.diag(self.cov_jk()))

    def err_boot(self) -> Optional[np.ndarray]:
        return None if self.cov_boot is None else np.sqrt(np.diag(self.cov_boot))

    def linear(self, M: np.ndarray, labels: Optional[Sequence[str]] = None) -> 'JKStat':
        """The statistic M x (a linear map applied to the value, the samples and the bootstrap covariance)."""
        M = np.atleast_2d(np.asarray(M, dtype=np.float64))
        return JKStat(M @ self.value, self.samples @ M.T, self.patch_ids, self.patch_key,
                      list(labels) if labels is not None else [f"lin{i}" for i in range(len(M))],
                      None if self.cov_boot is None else M @ self.cov_boot @ M.T)


##################################################################################
# tSZ joint groups (tsz_stack.py, selection.joint_groups)

def tsz_group_path(config: Union[str, Dict], group: str, cat_name: Optional[str] = None,
                   random: Optional[str] = None, label: str = 'none') -> str:
    """The joint-group file of a stack config (tsz_stack.resolve), e.g. configs/tsz/massdiff_stack_LRG_z1_v2.yaml.

    Args:
        config: Path of the stack YAML or the parsed config.
        group: Group name (selection.joint_groups).
        cat_name: Catalogue (default: the config's only one).
        random: Random positions of the data.differences pair (default: the only one with this group).
        label: Outlier label ('none').

    Raises:
        KeyError: If the config has no such group file (or more than one matches).
    """
    import tsz_stack
    import yaml
    if isinstance(config, str):
        with open(config) as f:
            config = yaml.safe_load(f)
    res = tsz_stack.resolve(config)
    keys = [k for k in res.get('joint_groups', {}) if k[3] == group and k[4] == label
            and (cat_name is None or k[0] == cat_name) and (random is None or k[2] == random)]
    if len(keys) != 1:
        raise KeyError(f"joint group {group!r} ({cat_name}, {random}, {label}): {len(keys)} files in the config "
                       f"({sorted(res.get('joint_groups', {}))})")
    return res['joint_groups'][keys[0]]['npz']


def _centres_key(centres: np.ndarray) -> str:
    return 'kmeans:' + hashlib.sha1(np.ascontiguousarray(centres, dtype=np.float64).tobytes()).hexdigest()[:16]


def load_tsz_group(path: str, check: bool = True) -> Dict:
    """Read a tSZ joint-group file.

    Args:
        path: ``{cat}_data-rc-{random}_joint-{group}_{label}.npz``.
        check: Verify shapes and that cov_jk is the jackknife covariance of jk_samples (every entry to 1e-10 of
            the square root of its two variances), and that profile = profile_data - random_profile exactly.

    Returns:
        Dict with the arrays of the file (profile (S, K, n), cov_jk, cov_boot, jk_samples (P, S, K, n),
        jk_patch_ids, jk_centres, random_*, full_*, counts, ...), plus selections and map_tags (lists), radii
        (RApArcmin), r_hole_arcmin (None for the v2 filter), meta (dict), path, patch_key and kind 'tsz'.

    Raises:
        ValueError: On an inconsistent file (check).
    """
    with np.load(path, allow_pickle=False) as f:
        g = {k: f[k] for k in f.files}
    g['meta'] = json.loads(str(g['meta']))
    g['selections'] = [str(s) for s in g['selections']]
    g['map_tags'] = [str(t) for t in g['map_tags']]
    g['radii'] = np.asarray(g['RApArcmin'], dtype=np.float64)
    g['r_hole_arcmin'] = float(g['r_hole_arcmin']) if 'r_hole_arcmin' in g else None
    g['filterType'] = str(g['filterType'])
    g['path'] = os.path.realpath(path)
    g['patch_key'] = _centres_key(g['jk_centres'])
    g['kind'] = 'tsz'
    if check:
        S, K, n = g['profile'].shape
        P = len(g['jk_patch_ids'])
        want = {'profile_data': (S, K, n), 'jk_samples': (P, S, K, n), 'cov_jk': (S * K * n,) * 2,
                'cov_boot': (S * K * n,) * 2, 'random_profile': (K, n), 'random_jk_samples': (P, K, n),
                'full_profile': (K, n), 'full_jk_samples': (P, K, n), 'full_cov_boot_cross': (S * K * n, K * n),
                'counts': (S, K)}
        bad = [k for k, sh in want.items() if g[k].shape != sh]
        if bad or len(g['selections']) != S or len(g['map_tags']) != K or len(g['radii']) != n:
            raise ValueError(f"{path}: inconsistent shapes ({bad})")
        if not np.array_equal(g['profile'], g['profile_data'] - g['random_profile'][None]):
            raise ValueError(f"{path}: profile is not profile_data - random_profile")
        C = jackknife_covariance(g['jk_samples'])
        if scaled_dev(C, g['cov_jk']) > _RTOL:
            raise ValueError(f"{path}: cov_jk is not the jackknife covariance of jk_samples")
    return g


def _index(names: Sequence[str], want: Optional[Sequence[str]], what: str) -> List[int]:
    if want is None:
        return list(range(len(names)))
    want = [want] if isinstance(want, str) else list(want)
    missing = [w for w in want if w not in names]
    if missing:
        raise KeyError(f"{what} {missing} not in {list(names)}")
    return [list(names).index(w) for w in want]


def _bins(radii: np.ndarray, bins=None, r_min: Optional[float] = None) -> List[int]:
    """Bin indices: all, a list of indices, a boolean mask, or the bins R0 >= r_min."""
    if r_min is not None:
        if bins is not None:
            raise ValueError("give bins or r_min, not both")
        out = np.flatnonzero(radii >= r_min - 1e-9)
        if not len(out):
            raise ValueError(f"no bin with R0 >= {r_min}")
        return out.tolist()
    if bins is None:
        return list(range(len(radii)))
    b = np.asarray(bins)
    return np.flatnonzero(b).tolist() if b.dtype == bool else b.astype(int).tolist()


def flat_index(shape: Sequence[int], sel_idx: Sequence[int], map_idx: Sequence[int], bin_idx: Sequence[int]) -> np.ndarray:
    """Indices into the flattened (S, K, n) vector, selection-major: (j K + k) n + i."""
    S, K, n = shape
    return np.array([(j * K + k) * n + i for j in sel_idx for k in map_idx for i in bin_idx], dtype=np.int64)


def block(g: Dict, selections=None, maps=None, bins=None, r_min: Optional[float] = None) -> Dict:
    """A sub-vector of a tSZ group and its covariance blocks.

    Args:
        g: load_tsz_group's dict.
        selections, maps: Names (default all), in the order wanted.
        bins: Bin indices or mask of the file's valid bins (default all); or r_min: the bins R0 >= r_min.

    Returns:
        {'x' (m,), 'cov_jk', 'cov_boot', 'stat' (JKStat), 'index' (into the flat vector), 'labels', 'shape'
        (S', K', n'), 'radii' of the bins}.
    """
    js = _index(g['selections'], selections, 'selections')
    ks = _index(g['map_tags'], maps, 'maps')
    bs = _bins(g['radii'], bins, r_min)
    idx = flat_index(g['profile'].shape, js, ks, bs)
    x = g['profile'].ravel()[idx]
    samples = g['jk_samples'].reshape(len(g['jk_samples']), -1)[:, idx]
    labels = [f"{g['selections'][j]}|{g['map_tags'][k]}|{g['radii'][i]:g}" for j in js for k in ks for i in bs]
    cb = g['cov_boot'][np.ix_(idx, idx)]
    st = JKStat(x, samples, g['jk_patch_ids'], g['patch_key'], labels, cb)
    return {'x': x, 'cov_jk': g['cov_jk'][np.ix_(idx, idx)], 'cov_boot': cb, 'stat': st, 'index': idx,
            'labels': labels, 'shape': (len(js), len(ks), len(bs)), 'radii': g['radii'][bs]}


def outer_sums(g: Dict, r_min: float = R_MIN_OUTER, selections=None, maps=None) -> Dict:
    """Sums of each (selection, map) profile over the bins R0 >= r_min, with errors and covariances.

    Returns:
        {'sums' (S', K'), 'err_jk', 'err_boot' (S', K'), 'cov_jk', 'cov_boot' over the flattened (S', K') vector
        (selection-major), 'cov_jk_by_map', 'cov_boot_by_map' (K', S', S'): the covariance of the S' sums per map,
        'stat' (JKStat of the flattened sums), 'selections', 'maps', 'radii' (the summed bins), 'n_patch'}.
    """
    b = block(g, selections, maps, r_min=r_min)
    S, K, n = b['shape']
    M = np.kron(np.eye(S * K), np.ones((1, n)))          # (S K, S K n): sums over the bins of each (selection, map)
    sels = [g['selections'][j] for j in _index(g['selections'], selections, 'selections')]
    mps = [g['map_tags'][k] for k in _index(g['map_tags'], maps, 'maps')]
    st = b['stat'].linear(M, [f"{s}|{m}" for s in sels for m in mps])
    cj, cb = st.cov_jk(), st.cov_boot
    by = lambda C: np.stack([C[np.ix_(np.arange(S) * K + k, np.arange(S) * K + k)] for k in range(K)])
    return {'sums': st.value.reshape(S, K), 'err_jk': np.sqrt(np.diag(cj)).reshape(S, K),
            'err_boot': np.sqrt(np.diag(cb)).reshape(S, K), 'cov_jk': cj, 'cov_boot': cb,
            'cov_jk_by_map': by(cj), 'cov_boot_by_map': by(cb), 'stat': st, 'selections': sels, 'maps': mps,
            'radii': b['radii'], 'n_patch': len(st.samples)}


def full_stat(g: Dict, maps=None, r_min: Optional[float] = None) -> JKStat:
    """The full sample's random-corrected profile (or its outer sum per map with r_min) as a JKStat on the group's
    patches (bootstrap covariance included)."""
    ks = _index(g['map_tags'], maps, 'maps')
    bs = _bins(g['radii'], None, r_min)
    K, n = g['full_profile'].shape
    idx = np.array([k * n + i for k in ks for i in bs])
    st = JKStat(g['full_profile'].ravel()[idx], g['full_jk_samples'].reshape(len(g['full_jk_samples']), -1)[:, idx],
                g['jk_patch_ids'], g['patch_key'], [f"all|{g['map_tags'][k]}|{g['radii'][i]:g}" for k in ks for i in bs],
                g['full_cov_boot'][np.ix_(idx, idx)])
    if r_min is None:
        return st
    return st.linear(np.kron(np.eye(len(ks)), np.ones((1, len(bs)))), [f"all|{g['map_tags'][k]}" for k in ks])


##################################################################################
# kSZ (tsz_hole_ksz.py ksz_hole.npz)

def ksz_set_label(sel: Optional[str], convention: str) -> str:
    """The set label of tsz_hole_ksz.py: 'full|catalogue_mean' for the full sample, else 'sel|convention'."""
    if sel is None or sel in (FULL_KSZ, 'all'):
        return f"{FULL_KSZ}|catalogue_mean"
    if convention not in CONVENTIONS:
        raise ValueError(f"convention must be one of {CONVENTIONS}, not {convention!r}")
    return f"{sel}|{convention}"


def load_ksz_group(path: str, selections: Sequence[Optional[str]], convention: str) -> Dict:
    """A group of kSZ sets of one ksz_hole.npz (one sample and filter), in optical depth.

    The jackknife rows of the file are the patches non-empty for ANY set of the file (jk_patches_used); a patch
    empty for a set leaves that set's row equal to its profile (to the 1e-10 of the sums route). The group keeps the
    patches non-empty for any of its sets (tsz_stack.py's rule), reconstructing each set's own non-empty patches
    from that equality (EMPTY_ROW_RTOL) and checking their number against the file's n_jk_patches.

    Args:
        path: ``{output.dir}/{sample}/{filter}/ksz_hole.npz``.
        selections: Selection names (None or 'all' or 'full' for the full sample, which has catalogue_mean only).
        convention: 'catalogue_mean' or 'subset_mean' (decision S34, open) for the selections.

    Returns:
        {'profile' (S, n) tau, 'cov_boot' (S n)^2 tau^2, 'jk_samples' (P, S, n) tau, 'cov_jk', 'jk_patch_ids',
        'radii', 'selections', 'set_labels', 'convention', 'tau_per_uK', 'filter', 'n_stacked', 'stat' (JKStat over
        the flattened (S, n)), 'patch_key', 'path', 'meta', 'kind' 'ksz'}.

    Raises:
        ValueError: If a set is missing, the rows do not match the patches, or a set's reconstructed non-empty
            patches disagree with the file's count.
    """
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files}
    meta = json.loads(str(a['meta']))
    labels = [str(s) for s in a['set_labels']]
    want = [ksz_set_label(s, convention) for s in selections]
    missing = [w for w in want if w not in labels]
    if missing:
        raise ValueError(f"{path}: sets {missing} not in {labels}")
    idx = [labels.index(w) for w in want]
    factor = float(a['tau_per_uK'])
    nv = a['profile_uK'].shape[1]
    used = np.asarray(a['jk_patches_used'], bool)
    rows = np.asarray(a['jk_samples_uK'])
    if len(rows) != int(used.sum()):
        raise ValueError(f"{path}: {len(rows)} jackknife rows, {int(used.sum())} patches used")
    ids_all = np.flatnonzero(used)
    ok = np.zeros((len(idx), len(rows)), bool)
    for j, i in enumerate(idx):
        # an empty patch's row is the profile from the sums route, equal to the direct profile to ~1e-10
        # (tsz_hole_ksz.check_sums_route); leaving out a non-empty patch moves it by ~1 / P
        scale = max(float(np.max(np.abs(a['profile_uK'][i]))), 1e-300)
        ok[j] = np.max(np.abs(rows[:, i, :] - a['profile_uK'][i][None, :]), axis=1) > EMPTY_ROW_RTOL * scale
        if int(ok[j].sum()) != int(a['n_jk_patches'][i]):
            raise ValueError(f"{path}: set {labels[i]}: {int(ok[j].sum())} rows differ from the profile, the file "
                             f"counts {int(a['n_jk_patches'][i])} non-empty patches")
    keep = ok.any(axis=0)
    samples = rows[keep][:, idx, :] * factor
    cols = np.concatenate([np.arange(i * nv, (i + 1) * nv) for i in idx])
    cov_b = a['cov_boot_uK2'][np.ix_(cols, cols)] * factor ** 2
    prof = a['profile_uK'][idx] * factor
    radii = np.asarray(a['R0'], dtype=np.float64)
    sel_names = [FULL_KSZ if (s is None or s in (FULL_KSZ, 'all')) else s for s in selections]
    key = ksz_patch_key(meta, used)
    st = JKStat(prof.ravel(), samples.reshape(len(samples), -1), ids_all[keep], key,
                [f"{s}|{r:g}" for s in sel_names for r in radii], cov_b)
    return {'profile': prof, 'cov_boot': cov_b, 'jk_samples': samples, 'cov_jk': st.cov_jk(),
            'jk_patch_ids': ids_all[keep], 'radii': radii, 'selections': sel_names, 'set_labels': want,
            'convention': convention, 'tau_per_uK': factor, 'filter': meta.get('filter'),
            'n_stacked': np.asarray(a['n_stacked'])[idx], 'stat': st, 'patch_key': key, 'path': os.path.realpath(path),
            'meta': meta, 'kind': 'ksz'}


def ksz_patch_key(meta: Dict, used: np.ndarray) -> str:
    """The patch definition of a tsz_hole_ksz.py run: its patches are fitted on the union of every filter's stacked
    objects of the sample, so the key holds the run's content: sample, catalogue (path, size, mtime), the filters
    run, n_union, the jackknife settings and a hash of jk_patches_used. Files of one run (its filters) share it;
    a run with other filters (another union, other patches) does not."""
    cat = meta.get('catalogue') or {}
    content = json.dumps({'sample': meta.get('sample'), 'catalogue': cat, 'filters': sorted(meta.get('inputs') or {}),
                          'n_union': meta.get('n_union'), 'n_patch': meta.get('n_patch'),
                          'jackknife': (meta.get('config') or {}).get('jackknife')}, sort_keys=True, default=str)
    h = hashlib.sha1(content.encode() + np.ascontiguousarray(used, dtype=bool).tobytes()).hexdigest()[:16]
    return f"ksz:{meta.get('sample')}:n_union={meta.get('n_union')}:{h}"


def ksz_outer_sums(k: Dict, r_min: float = R_MIN_OUTER) -> Dict:
    """tau summed over the bins R0 >= r_min per selection: {'sums' (S,), 'err_jk', 'err_boot', 'cov_jk', 'cov_boot'
    (S, S), 'stat', 'radii'}."""
    bs = _bins(k['radii'], None, r_min)
    S, n = k['profile'].shape
    M = np.zeros((S, S * n))
    for j in range(S):
        M[j, [j * n + i for i in bs]] = 1.
    st = k['stat'].linear(M, list(k['selections']))
    cj = st.cov_jk()
    return {'sums': st.value, 'err_jk': np.sqrt(np.diag(cj)), 'err_boot': np.sqrt(np.diag(st.cov_boot)),
            'cov_jk': cj, 'cov_boot': st.cov_boot, 'stat': st, 'radii': k['radii'][bs]}


##################################################################################
# Ratios and differences

def align(a: JKStat, b: JKStat) -> Optional[np.ndarray]:
    """The union of a's and b's patch ids if they share the patch definition (same key), else None."""
    if a.patch_key != b.patch_key:
        return None
    return np.union1d(a.patch_ids, b.patch_ids)


def _rows(st: JKStat, ids: np.ndarray) -> np.ndarray:
    """st's samples on the patch ids ids (a superset of st.patch_ids); a patch st does not list is empty for it, so
    its leave-one-out value is its full value (the tsz_stack convention)."""
    out = np.broadcast_to(st.value, (len(ids), len(st.value))).copy()
    pos = np.searchsorted(ids, st.patch_ids)
    if np.any(pos >= len(ids)) or not np.array_equal(ids[np.minimum(pos, len(ids) - 1)], st.patch_ids):
        raise ValueError("patch ids are not sorted or not present")
    out[pos] = st.samples
    return out


def combine(a: JKStat, b: JKStat, op: str = 'ratio') -> Dict:
    """a / b or a - b, element by element (b may have one element, broadcast), with jackknife errors.

    Same patch definition (a.patch_key == b.patch_key): the samples are put on the UNION of the patch ids, a patch
    missing from one input taking that input's full value (a patch it does not list is empty for it: leaving it out
    changes nothing), and the result's jackknife samples are formed directly (err_jk, cov_jk), next to the linear
    propagation (err_lin) with the joint jackknife covariance of (a, b) on those patches; the correlation between a
    and b (e.g. the common random term of two tSZ groups, the shared map noise) is then included. Different
    definitions, or fewer than 3 patches: a and b are treated as independent (err_lin from their own jackknife
    covariances; no samples), stated in 'joint' and 'note'.

    Returns:
        {'value', 'err_jk' (None if not joint), 'err_lin', 'cov_jk' (None if not joint), 'cov_lin', 'samples',
        'patch_ids', 'n_patch', 'joint' (bool), 'note'}.
    """
    if op not in ('ratio', 'difference'):
        raise ValueError(f"op must be 'ratio' or 'difference', not {op!r}")
    va, vb = np.asarray(a.value, float), np.asarray(b.value, float)
    if len(vb) not in (1, len(va)):
        raise ValueError(f"lengths {len(va)} and {len(vb)} do not match")
    bb = np.broadcast_to(vb, va.shape)
    f = (lambda x, y: x / y) if op == 'ratio' else (lambda x, y: x - y)
    value = f(va, bb)
    # Jacobians of f wrt a and b (element-wise)
    Ja = np.diag(1. / bb) if op == 'ratio' else np.eye(len(va))
    Jb_el = -va / bb ** 2 if op == 'ratio' else -np.ones(len(va))
    Jb = np.zeros((len(va), len(vb)))
    if len(vb) == 1:
        Jb[:, 0] = Jb_el
    else:
        Jb[np.arange(len(va)), np.arange(len(va))] = Jb_el
    J = np.hstack([Ja, Jb])
    ids = align(a, b)
    if ids is not None and len(ids) >= 3:
        sa, sb = _rows(a, ids), _rows(b, ids)
        samp = f(sa, np.broadcast_to(sb, sa.shape) if sb.shape[1] == 1 else sb)
        cj = jackknife_covariance(samp)
        cab = jackknife_covariance(np.concatenate([sa, sb], axis=1))
        cl = J @ cab @ J.T
        na, nb = len(np.setdiff1d(ids, a.patch_ids)), len(np.setdiff1d(ids, b.patch_ids))
        note = (f"joint jackknife on the union of the patches ({len(ids)})"
                + (f"; full values filled in for {na} patches of a and {nb} of b that they do not list"
                   if na or nb else ''))
        return {'value': value, 'err_jk': np.sqrt(np.diag(cj)), 'err_lin': np.sqrt(np.diag(cl)), 'cov_jk': cj,
                'cov_lin': cl, 'samples': samp, 'patch_ids': ids, 'n_patch': len(ids), 'joint': True, 'note': note}
    ca, cb = a.cov_jk(), b.cov_jk()
    cab = np.zeros((len(va) + len(vb),) * 2)
    cab[:len(va), :len(va)], cab[len(va):, len(va):] = ca, cb
    cl = J @ cab @ J.T
    why = (f"different patch definitions ({a.patch_key} / {b.patch_key})" if ids is None else
           f"the same patch definition but only {len(ids)} patches (fewer than 3)")
    return {'value': value, 'err_jk': None, 'err_lin': np.sqrt(np.diag(cl)), 'cov_jk': None, 'cov_lin': cl,
            'samples': None, 'patch_ids': None, 'n_patch': None, 'joint': False,
            'note': f"independent: {why}; a and b's own jackknife covariances added, their correlation ignored"}
