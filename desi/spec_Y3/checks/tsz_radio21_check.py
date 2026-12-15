"""The radio-clean restack at 1-6' with the 2.1' NVSS cut: does removing every object with an NVSS source within 2.1'
(the aperture of Moore et al. 2026, arXiv:2609.08939; 20-22% of our objects) change the tSZ signal, with the cut
applied to the data and to the random positions alike (decision U47 (3), docs/tsz_decisions.md)? Next to the existing
1' cut (radio-clean_nvss_r1.0) and the full sample, for the v2 filter (`DSigma_lensing`) and the central-hole v2
filters (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`), five samples, the two y maps and the three tapered
bands. Check kept as a record; login node.

Recorded run: 2026-12-14, login node, on the stacks of configs/tsz/radio21_stack_*.yaml written by
slurm/tsz_radio21_stack.sh (job 63199405, interactive QOS, one node, COMPLETED 0:0 in 33 min 47 s):
    python -u checks/tsz_radio21_check.py --fig-dir <main checkout>/desi/figures/2026-12/12-14
exit 0 in 23 s, 525 checks pass, 0 fail, 0 missing or skipped; log
/pscratch/sd/r/rhliu/logs/tsz_radio21_check_20261214-183228.log; tables in $TSZ/radio21/compare/.
A rehearsal on LRG 4 (three filters, the two y maps, 16 bootstraps) is under $TSZ/radio21_rehearsal/ (configs,
stacks, compare/), run 2026-12-14 on the login node.

Inputs (read only):
  - the stacks of configs/tsz/radio21_stack_{sample}_{flab}.yaml (tsz_stack.py), flab in v2, hole1.96, hole2.59.
    Two unions of the same random positions (random-s1 + random-s2):
      full randoms ('random-s1+s2', no radio selection there): each radio selection corrected by the full sample's
        random stack, read from the joint group 'radio' ({cat}_data-rc-random-s1+s2_joint-radio_none.npz, tsz_joint_io)
        with the full sample on common jackknife patches; clean - full = d_clean - d_all (the random term cancels);
      cut randoms ('random-s1+s2-cut', every radio selection at the random end too): the 'differences' files
        {cat}_data-minus-random-s1+s2-cut_{sel}_none.npz and, for clean - full, the double differences
        {cat}_data-minus-random-s1+s2-cut_{b}-minus-{a}_none.npz (jackknife from the four stacks' samples on shared
        patches); the random term r_b - r_a from the cut union's {cat}_random-s1+s2-cut_{b}-minus-{a}_none.npz;
  - the selection files (keep, sep_arcmin, meta) and the 1-6' v2-filter filtering of the fiducial y map at the data,
    random-s1 and random-s2 positions (the stack keep rule, tsz_stack.map_masks): counts, the fraction removed, the
    chance expectation in the selection meta, and the fraction of the 2.1'-matched objects whose nearest NVSS source
    lies inside the hole radius;
  - for the reproduction: the existing stacks $TSZ/stacks/more_randoms_{sample}_DSigma_lensing/ (v2 filter, nine maps)
    and $TSZ/stacks/hole_{sample}_DSigma_lensing_hole{1.96,2.59}/ (five maps), where radio-clean_nvss_r1.0 was stacked
    at the data and at both random sets (random-s1+s2 with the cut).

Conventions: sums over the bins R0 >= 2.875' (six for the three filters); errors from the jackknife on 100 k-means
patches (the patches of the existing stacks); differences between selections from joint jackknife samples (the joint
group for the full randoms, the double-difference files for the cut randoms); chi2 of a six-bin difference profile
with the Hartlap factor (n_patch - p - 2) / (n_patch - 1); significance = difference / its jackknife error.

Checks, printed as a pass/fail table first (exit status 1 on any FAIL; a missing input is reported, not a FAIL):
  (r) reproduction: the new stacks of the full sample and of radio-clean_nvss_r1.0 (data, random-s1+s2 of both unions,
      data minus random, the r1.0 double difference and the data's r1.0-minus-all) against the existing files of the
      same objects and randoms, map by map by tag: profiles to PROFILE_RTOL of the map's largest |value| (and whether
      bit-identical), counts exactly, cov_jk to COV_RTOL of the square root of its two variances when the jackknife
      patch count agrees, cov_boot likewise when n_boot agrees;
  (u) the two unions' full-sample random stacks are identical; the joint group's full sample equals the
      data-minus-random-s1+s2 file;
  (c) counts: each stack's counts on the fiducial y map equal the keep rule applied to the selection files (data,
      and the cut randoms = random-s1 then random-s2), for every filter; radio-clean_nvss_r2.1 + radio-matched_nvss_r2.1
      = the full sample per map (complement);
  (x) closure: (cut) clean - full = (full randoms) clean - full - (r_clean - r_all), summed, across three files.

    python checks/tsz_radio21_check.py [--samples ...] [--filters ...] [--replace]
        [--stack-config-template configs/tsz/radio21_stack_{sample}_{flab}.yaml] [--maps ...]
        [--out-dir DIR] [--fig-dir DIR] [--no-figures]
(from desi/spec_Y3/, rhliu_tSZ.) Outputs: tables in --out-dir ($TSZ/radio21/compare/; any folder under $TSZ), figures
and summary.md in --fig-dir (the main checkout's desi/figures/YYYY-MM/MM-DD/ or a folder under $TSZ; files prefixed
tsz_radio21_); folders elsewhere are refused. Existing outputs are refused unless --replace (this script's own
tables). About a minute, under 3 GB (the BGS random-s2 filtering is 8.9 M rows).
"""
import argparse
import datetime
import json
import os
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np  # noqa: E402
import yaml  # noqa: E402

SPEC = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, SPEC)
import tsz_stack as TS  # noqa: E402
import tsz_joint_io as tj  # noqa: E402

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
FIG_ROOT = '/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/desi/figures'
PREFIX = 'tsz_radio21_'
R_MIN = 2.875
LABEL = 'none'
GROUP = 'radio'
R10, R21, M21 = 'radio-clean_nvss_r1.0', 'radio-clean_nvss_r2.1', 'radio-matched_nvss_r2.1'
SEL_SHORT = {None: 'all', R10: 'clean1.0', R21: 'clean2.1', M21: 'matched2.1'}
RADIO = [R10, R21, M21]
FULL_RAND, CUT_RAND = 'random-s1+s2', 'random-s1+s2-cut'
TREATMENTS = {'full': FULL_RAND, 'cut': CUT_RAND}   # randoms of the full sample / under the same cut
# difference label: (reference selection a, selection b); profile = b - a
DIFFS = {'clean1.0-minus-all': (None, R10), 'clean2.1-minus-all': (None, R21), 'matched2.1-minus-all': (None, M21),
         'clean2.1-minus-clean1.0': (R10, R21)}
SAMPLES = {'LRG_z1': 'DESIY3_LRG_z1', 'LRG_z2': 'DESIY3_LRG_z2', 'LRG_z3': 'DESIY3_LRG_z3', 'LRG_z4': 'DESIY3_LRG_z4',
           'BGS': 'DESIY3_BGS'}
# filter label: (filterType, folder of the existing stacks under $TSZ/stacks with r1.0 at both ends)
FILTERS = {'v2': ('DSigma_lensing', 'more_randoms_{sample}_DSigma_lensing'),
           'hole1.96': ('DSigma_lensing_hole1.96', 'hole_{sample}_DSigma_lensing_hole1.96'),
           'hole2.59': ('DSigma_lensing_hole2.59', 'hole_{sample}_DSigma_lensing_hole2.59')}
MAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0', 'sf-actplanck-night-f090-srcfree-coadd-cb1.6-t8400-11400',
        'sf-actplanck-night-f150-srcfree-coadd-cb1.6-t8400-11400',
        'sf-actplanck-night-f220-srcfree-coadd-cb1.6-t8400-11400']
MAP_SHORT = {'nilc-fid': 'y fid', 'nilc-cib_b1.6_T24.0': 'y CIB-depr', MAPS[2]: 'f090', MAPS[3]: 'f150', MAPS[4]: 'f220'}
YMAPS = MAPS[:2]
FID = 'nilc-fid'
STACK_TEMPLATE = 'configs/tsz/radio21_stack_{sample}_{flab}.yaml'
FILTERING = '{tsz}/spec_Y3_DSigma_lensing/nilc-fid/kszmask/{pos}/full_no_src_with_cluster_mask/{cat}/DSigma_lensing_filtering.npz'
SELECTION = '{tsz}/selections/{pos}/full_no_src_with_cluster_mask/{cat}/{sel}.npz'
PROFILE_RTOL = 1e-12   # floating-point precision: the same objects summed in a possibly different row count
COV_RTOL = 1e-10
CLOSURE_RTOL = 1e-8


##################################################################################
# Pure functions (tested in tests/test_tsz_radio21.py)

def outer_bins(radii: np.ndarray, r_min: float = R_MIN) -> np.ndarray:
    """Indices of the bins with R0 >= r_min (tsz_hole_compare.outer_bins)."""
    return np.flatnonzero(np.asarray(radii, float) >= r_min - 1e-6)


def block_sum(profile: np.ndarray, cov: np.ndarray, k: int, bins: np.ndarray) -> Tuple[float, float]:
    """Sum of map k's profile over the given bins and its error from the flattened (K n) covariance.

    Args:
        profile: (K, n) profile.
        cov: (K n, K n) covariance, map-major (k n + i).
        k: Map index.
        bins: Bin indices.

    Returns:
        (sum, sqrt(1^T C_block 1)).
    """
    profile = np.asarray(profile, float)
    n = profile.shape[1]
    idx = k * n + np.asarray(bins, int)
    return float(profile[k, bins].sum()), float(np.sqrt(max(np.asarray(cov)[np.ix_(idx, idx)].sum(), 0.)))


def chi2_hartlap(d: np.ndarray, C: np.ndarray, n_patch: int) -> Dict:
    """chi2 of d against zero with the inverse of C times the Hartlap factor (n - p - 2) / (n - 1)."""
    from scipy import stats
    d = np.asarray(d, float)
    h = TS.hartlap(n_patch, len(d))
    chi2 = float(h * d @ np.linalg.solve(C, d))
    return {'chi2': chi2, 'dof': len(d), 'pte': float(stats.chi2.sf(chi2, len(d))), 'hartlap': h}


def profile_dev(a: np.ndarray, ref: np.ndarray) -> float:
    """max over maps of max_i |a_ki - ref_ki| / max_i |ref_ki| (each map in its own unit; 0 if both are zero)."""
    a, ref = np.atleast_2d(np.asarray(a, float)), np.atleast_2d(np.asarray(ref, float))
    if a.shape != ref.shape:
        raise ValueError(f"shapes {a.shape} and {ref.shape} differ")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(ref))):
        return float('inf') if not np.array_equal(np.isfinite(a), np.isfinite(ref)) else \
            profile_dev(np.where(np.isfinite(a), a, 0.), np.where(np.isfinite(ref), ref, 0.))
    scale = np.max(np.abs(ref), axis=1)
    scale[scale == 0] = 1.
    return float(np.max(np.max(np.abs(a - ref), axis=1) / scale))


def map_rows(tags: Sequence[str], ref_tags: Sequence[str]) -> List[int]:
    """Indices into ref_tags of each tag (every tag must be in ref_tags)."""
    ref_tags = [str(t) for t in ref_tags]
    missing = [t for t in tags if str(t) not in ref_tags]
    if missing:
        raise KeyError(f"maps {missing} not in the reference {ref_tags}")
    return [ref_tags.index(str(t)) for t in tags]


def flat_rows(ks: Sequence[int], n: int) -> np.ndarray:
    """Flat (k n + i) indices of maps ks (in that order), all n bins."""
    return np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks]) if len(ks) else np.zeros(0, int)


def compare_stack(new: Dict, ref: Dict) -> Dict:
    """Compare a new stack file with an existing one on the new file's maps (by tag).

    Args:
        new, ref: Dicts with 'profile' (K, n), 'map_tags', 'cov_jk' and 'cov_boot' (K n, K n) or None, 'counts' (K,)
            or None, 'n_boot', 'n_patch' (None if unknown). For a two-profile file (a double difference) also
            'profile_a', 'profile_b' (compared like the profile).

    Returns:
        {'profile_dev', 'bit_identical', 'counts_equal' (None if either lacks counts), 'cov_jk_dev' (None if the
        patch counts differ or a covariance is absent), 'cov_boot_dev' (None if n_boot differs or absent), 'ok'}.
    """
    ks = map_rows(new['map_tags'], ref['map_tags'])
    n = np.asarray(new['profile']).shape[1]
    if np.asarray(ref['profile']).shape[1] != n:
        raise ValueError(f"{n} bins in the new file, {np.asarray(ref['profile']).shape[1]} in the reference")
    idx = flat_rows(ks, n)
    keys = [k for k in ('profile', 'profile_a', 'profile_b') if new.get(k) is not None and ref.get(k) is not None]
    dev = max(profile_dev(new[k], np.asarray(ref[k])[ks]) for k in keys)
    bit = all(np.array_equal(np.asarray(new[k]), np.asarray(ref[k])[ks]) for k in keys)
    cnt = None
    if new.get('counts') is not None and ref.get('counts') is not None:
        cnt = bool(np.array_equal(np.asarray(new['counts']), np.asarray(ref['counts'])[ks]))
    dj = None
    if new.get('cov_jk') is not None and ref.get('cov_jk') is not None and new.get('n_patch') == ref.get('n_patch'):
        dj = tj.scaled_dev(new['cov_jk'], np.asarray(ref['cov_jk'])[np.ix_(idx, idx)])
    db = None
    if new.get('cov_boot') is not None and ref.get('cov_boot') is not None and new.get('n_boot') == ref.get('n_boot'):
        db = tj.scaled_dev(new['cov_boot'], np.asarray(ref['cov_boot'])[np.ix_(idx, idx)])
    ok = (dev <= PROFILE_RTOL and cnt is not False and (dj is None or dj <= COV_RTOL)
          and (db is None or db <= COV_RTOL))
    return {'profile_dev': dev, 'bit_identical': bit, 'counts_equal': cnt, 'cov_jk_dev': dj, 'cov_boot_dev': db,
            'ok': bool(ok)}


def stack_keep(filtmask_last: np.ndarray, filtmap: np.ndarray, drop_nonfinite: bool = True) -> np.ndarray:
    """The objects a 1-6' stack uses on one map (tsz_stack.map_masks: point-source test, finite rows, no outlier cut,
    no Mvir or z cut, as the configs' full ranges)."""
    return TS.map_masks(np.asarray(filtmask_last, float)[None], np.asarray(filtmap)[None], 'none', 'per_map',
                        drop_nonfinite=drop_nonfinite)[0]


def radio_fractions(base: np.ndarray, keeps: Dict[str, np.ndarray], sep: np.ndarray,
                    r_holes: Dict[str, float]) -> Dict:
    """Counts and fractions of the radio selections among the stacked objects.

    Args:
        base: (N,) objects the stack uses.
        keeps: {selection name: (N,) keep} with R10, R21 and M21.
        sep: (N,) separation to the nearest NVSS source [arcmin] (any selection file's sep_arcmin).
        r_holes: {label: hole radius [arcmin]}.

    Returns:
        Dict with n_rows, n_stacked, per clean selection the fraction removed (of the rows and of the stacked
        objects), n_stacked of each selection, whether matched2.1 is the exact complement of clean2.1 among the
        stacked objects, and per hole the fraction of the stacked matched2.1 objects whose nearest source has
        sep <= r_hole.
    """
    base = np.asarray(base, bool)
    n_b = int(base.sum())
    out = {'n_rows': int(len(base)), 'n_stacked': n_b}
    for s in (R10, R21):
        k = np.asarray(keeps[s], bool)
        out[f'removed_rows_{SEL_SHORT[s]}'] = float(1. - k.sum() / len(k))
        out[f'removed_stacked_{SEL_SHORT[s]}'] = float(1. - (k & base).sum() / max(n_b, 1))
    for s in RADIO:
        out[f'n_stacked_{SEL_SHORT[s]}'] = int((np.asarray(keeps[s], bool) & base).sum())
    m = np.asarray(keeps[M21], bool) & base
    out['matched2.1_is_complement'] = bool(np.array_equal(m, base & ~np.asarray(keeps[R21], bool)))
    for lab, r in r_holes.items():
        out[f'frac_matched2.1_sep_le_{lab}'] = float(np.sum(m & (np.asarray(sep) <= r)) / max(m.sum(), 1))
    return out


##################################################################################
# Small I/O helpers

def load_yaml(path: str) -> Dict:
    p = path if os.path.isabs(path) else os.path.join(SPEC, path)
    with open(p) as f:
        return yaml.safe_load(f)


def read_stack(path: str) -> Dict:
    """The arrays of a tsz_stack output this script compares (profile, profile_a/_b, counts, covariances, meta)."""
    with np.load(path, allow_pickle=False) as f:
        meta = json.loads(str(f['meta'])) if 'meta' in f.files else {}
        out = {'profile': np.asarray(f['profile'], float), 'map_tags': [str(t) for t in f['map_tags']],
               'radii': np.asarray(f['RApArcmin'], float),
               'cov_jk': np.asarray(f['cov_jk']) if 'cov_jk' in f.files else None,
               'cov_boot': np.asarray(f['cov_boot']) if 'cov_boot' in f.files else None,
               'cov_jk_joint': np.asarray(f['cov_jk_joint']) if 'cov_jk_joint' in f.files else None,
               'counts': np.asarray(f['counts']) if 'counts' in f.files else None,
               'profile_a': np.asarray(f['profile_a'], float) if 'profile_a' in f.files else None,
               'profile_b': np.asarray(f['profile_b'], float) if 'profile_b' in f.files else None,
               'r_hole_arcmin': float(f['r_hole_arcmin']) if 'r_hole_arcmin' in f.files else None,
               'meta': meta, 'path': path}
    out['n_boot'] = meta.get('n_boot')
    out['n_patch'] = meta.get('n_patch')
    return out


class Outputs:
    """Every file this run writes: refused if it exists, unless replace; each inside its root."""

    def __init__(self, out_dir: str, fig_dir: str, replace: bool):
        self.out_dir, self.fig_dir, self.replace = out_dir, fig_dir, replace
        # figures go under the main checkout's desi/figures (git-ignored), or under $TSZ for a rehearsal
        self.fig_root = FIG_ROOT if fig_dir.startswith(FIG_ROOT.rstrip(os.sep) + os.sep) else TSZ
        TS.check_inside(os.path.join(fig_dir, 'x'), self.fig_root)
        TS.check_inside(os.path.join(out_dir, 'x'), TSZ)
        self.written: List[str] = []

    def path(self, name: str, fig: bool = False) -> str:
        p = os.path.join(self.fig_dir if fig else self.out_dir, (PREFIX + name) if fig else name)
        TS.check_inside(p, self.fig_root if fig else TSZ)
        if os.path.exists(p) and not self.replace and p not in self.written:
            raise FileExistsError(f"{p} exists: rerun with --replace to regenerate this script's outputs")
        return p

    def text(self, name: str, text: str, fig: bool = False) -> str:
        p = self.path(name, fig)
        TS.save_text_atomic(p, self.fig_root if fig else TSZ, text)
        self.written.append(p)
        return p

    def table(self, name: str, rows: List[Dict], note: str) -> None:
        from tsz_pilot_summary import write_table
        for ext in ('.csv', '.md'):
            self.path(name + ext)
        if not rows:
            return
        exact = [{k: str(v) if isinstance(v, (int, np.integer)) and not isinstance(v, bool) else
                  (str(v) if isinstance(v, bool) else v) for k, v in r.items()} for r in rows]
        write_table(exact, os.path.join(self.out_dir, name), TSZ, note)
        self.written += [os.path.join(self.out_dir, name + ext) for ext in ('.csv', '.md')]

    def figure(self, fig, name: str) -> str:
        p = self.path(name, fig=True)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        tmp = p[:-4] + f'.tmp{os.getpid()}.png'
        fig.savefig(tmp, dpi=130, bbox_inches='tight')
        os.replace(tmp, p)
        self.written.append(p)
        return p


def check_row(name: str, item: str, value, reference, ok: Optional[bool], note: str = '') -> Dict:
    return {'check': name, 'item': item, 'value': value, 'reference': reference,
            'status': 'PASS' if ok is True else ('FAIL' if ok is False else note.split(':')[0] or 'SKIPPED'),
            'note': note}


##################################################################################
# Objects: counts and fractions from the selection files

def r_holes_for(sample: str) -> Dict[str, float]:
    """Hole radii [arcmin] of the central-hole v2 filters, from the existing hole stacks (their r_hole_arcmin)."""
    out = {}
    for flab in ('hole1.96', 'hole2.59'):
        p = f"{TSZ}/stacks/{FILTERS[flab][1].format(sample=sample)}/{SAMPLES[sample]}_data_none.npz"
        with np.load(p, allow_pickle=False) as f:
            out[flab] = float(f['r_hole_arcmin'])
    return out


def sample_stats(samples: Sequence[str], log=print) -> Tuple[List[Dict], Dict]:
    """Per sample and positions (data, random-s1, random-s2): the stacked objects (fiducial y map, v2-filter filtering),
    the radio selections among them, the selection meta's fractions and chance expectation. Also the expected stack
    counts per selection for check (c): data, and the cut randoms (random-s1 then random-s2)."""
    rows, counts = [], {}
    for s in samples:
        cat = SAMPLES[s]
        rh = r_holes_for(s)
        per_pos = {}
        for pos in ('data', 'random-s1', 'random-s2'):
            f = TS.load_filtering(FILTERING.format(tsz=TSZ, pos=pos, cat=cat))
            base = stack_keep(f['filtmask'][:, -1], f['filtmap'])
            keeps, metas = {}, {}
            for sel in RADIO:
                keeps[sel], metas[sel] = TS.load_selection(SELECTION.format(tsz=TSZ, pos=pos, cat=cat, sel=sel),
                                                           f['N'], f['meta'])
            with np.load(SELECTION.format(tsz=TSZ, pos=pos, cat=cat, sel=R21), allow_pickle=False) as g:
                sep = np.asarray(g['sep_arcmin'], float)
            fr = radio_fractions(base, keeps, sep, rh)
            row = {'sample': s, 'positions': pos, **fr}
            for sel in (R10, R21):
                row[f'meta_frac_source_within_R_{SEL_SHORT[sel]}'] = metas[sel].get('frac_with_source_within_R')
                row[f'meta_chance_expected_{SEL_SHORT[sel]}'] = metas[sel].get('chance_expected_frac')
                row[f'meta_n_outside_coverage_{SEL_SHORT[sel]}'] = metas[sel].get('n_outside_coverage')
            rows.append(row)
            per_pos[pos] = {None: int(base.sum()), **{sel: int((base & keeps[sel]).sum()) for sel in RADIO}}
            per_pos[pos]['rows'] = {None: f['N'], **{sel: int(keeps[sel].sum()) for sel in RADIO}}
            log(f"[objects] {s} {pos}: stacked {fr['n_stacked']} of {fr['n_rows']}; removed by the 1.0' / 2.1' cut "
                f"{fr['removed_stacked_clean1.0']:.4f} / {fr['removed_stacked_clean2.1']:.4f} of the stacked objects "
                f"(chance {row['meta_chance_expected_clean1.0']:.4f} / {row['meta_chance_expected_clean2.1']:.4f})")
        counts[s] = {'data': {k: v for k, v in per_pos['data'].items() if k != 'rows'},
                     CUT_RAND: {sel: per_pos['random-s1'][sel] + per_pos['random-s2'][sel] for sel in [None] + RADIO},
                     'rows': per_pos['data']['rows']}
    return rows, counts


##################################################################################
# Stacks

def stack_paths(cfg: Dict, cat: str) -> Dict:
    """The output paths of a radio21 config this script reads (tsz_stack.resolve)."""
    res = TS.resolve(cfg)
    o = lambda pos, sel: res['outputs'][(cat, pos, sel, LABEL)]['npz']
    d = lambda rnd, sel: res['differences'][(cat, 'data', rnd, sel, LABEL)]['npz']
    return {'joint': res['joint_groups'][(cat, 'data', FULL_RAND, GROUP, LABEL)]['npz'],
            'data': {sel: o('data', sel) for sel in [None] + RADIO},
            'random_full': o(FULL_RAND, None),
            'random_cut': {sel: o(CUT_RAND, sel) for sel in [None] + RADIO},
            'diff_full': d(FULL_RAND, None),
            'diff_cut': {sel: d(CUT_RAND, sel) for sel in [None] + RADIO},
            'dd_cut': {lab: res['dd_differences'][(cat, 'data', CUT_RAND, a, b, LABEL)]['npz']
                       for lab, (a, b) in DIFFS.items()},
            'rterm_cut': {lab: res['sel_differences'][(cat, CUT_RAND, a, b, LABEL)]['npz'] for lab, (a, b) in DIFFS.items()},
            'data_seldiff': {lab: res['sel_differences'][(cat, 'data', a, b, LABEL)]['npz'] for lab, (a, b) in DIFFS.items()}}


def reproduction_pairs(paths: Dict, ref_dir: str, cat: str) -> List[Tuple[str, str, str]]:
    """(item, new file, existing file) of the same objects and randoms (r1.0 at both ends in the existing stacks)."""
    r = lambda name: os.path.join(ref_dir, f"{cat}_{name}_{LABEL}.npz")
    return [('data all', paths['data'][None], r('data')),
            ('data clean1.0', paths['data'][R10], r(f'data_{R10}')),
            ('data clean1.0-minus-all', paths['data_seldiff']['clean1.0-minus-all'], r(f'data_{R10}-minus-all')),
            ('random-s1+s2 all', paths['random_full'], r('random-s1+s2')),
            ('random-s1+s2-cut all', paths['random_cut'][None], r('random-s1+s2')),
            ('random-s1+s2-cut clean1.0', paths['random_cut'][R10], r(f'random-s1+s2_{R10}')),
            ('data - random-s1+s2 all', paths['diff_full'], r('data-minus-random-s1+s2')),
            ('data - random-s1+s2-cut clean1.0', paths['diff_cut'][R10], r(f'data-minus-random-s1+s2_{R10}')),
            ('(data - random) clean1.0-minus-all, cut', paths['dd_cut']['clean1.0-minus-all'],
             r(f'data-minus-random-s1+s2_{R10}-minus-all'))]


def check_reproduction(s: str, flab: str, paths: Dict, log=print) -> List[Dict]:
    """(r): the new full-sample and r1.0 stacks against the existing ones (more_randoms_* / hole_*)."""
    cat = SAMPLES[s]
    ref_dir = f"{TSZ}/stacks/{FILTERS[flab][1].format(sample=s)}"
    out = []
    for item, new_p, ref_p in reproduction_pairs(paths, ref_dir, cat):
        name = f'{s} {flab} {item}'
        if not (os.path.isfile(new_p) and os.path.isfile(ref_p)):
            out.append(check_row('(r) reproduction', name, None, ref_p, None,
                                 f"MISSING: {new_p if not os.path.isfile(new_p) else ref_p}"))
            continue
        c = compare_stack(read_stack(new_p), read_stack(ref_p))
        fmt = lambda x: 'n/a' if x is None else f'{x:.1e}'
        out.append(check_row('(r) reproduction', name,
                             f"profile dev {c['profile_dev']:.1e} (bit-identical {c['bit_identical']}), counts "
                             f"{'n/a' if c['counts_equal'] is None else c['counts_equal']}, cov_jk dev {fmt(c['cov_jk_dev'])}, "
                             f"cov_boot dev {fmt(c['cov_boot_dev'])}",
                             f"{ref_p}; tol {PROFILE_RTOL:g} / {COV_RTOL:g}", c['ok']))
    return out


def data_tables(samples: Sequence[str], filters: Sequence[str], template: str, counts_sel: Dict,
                maps: Sequence[str], log=print) -> Dict:
    """Per sample, filter and map: the sums of every selection under both random treatments, the differences
    between selections with joint-jackknife errors, the random term, and the checks (r), (u), (c), (x)."""
    sums, diffs, profs, checks, missing = [], [], [], [], []
    for s in samples:
        cat = SAMPLES[s]
        for flab in filters:
            ftype = FILTERS[flab][0]
            cpath = template.format(sample=s, flab=flab)
            cpath = cpath if os.path.isabs(cpath) else os.path.join(SPEC, cpath)
            if not os.path.isfile(cpath):
                missing.append(f"{s}/{flab}: stack config {cpath} missing")
                continue
            paths = stack_paths(load_yaml(cpath), cat)
            checks += check_reproduction(s, flab, paths, log)
            need = ([paths['joint'], paths['random_full'], paths['diff_full']] + list(paths['data'].values())
                    + list(paths['random_cut'].values()) + list(paths['diff_cut'].values())
                    + list(paths['dd_cut'].values()) + list(paths['rterm_cut'].values()))
            absent = [p for p in need if not os.path.isfile(p)]
            if absent:
                missing.append(f"{s}/{flab}: {len(absent)} stack files missing, e.g. {absent[0]}")
                continue
            g = tj.load_tsz_group(paths['joint'])
            if g['selections'] != RADIO:
                raise ValueError(f"{paths['joint']}: selections {g['selections']}, expected {RADIO}")
            radii = g['radii']
            io = outer_bins(radii)
            n = len(radii)
            one = np.ones((1, len(io)))
            cut = {sel: read_stack(paths['diff_cut'][sel]) for sel in [None] + RADIO}
            dd = {lab: read_stack(p) for lab, p in paths['dd_cut'].items()}
            rt = {lab: read_stack(p) for lab, p in paths['rterm_cut'].items()}
            outs_d = {sel: read_stack(paths['data'][sel]) for sel in [None] + RADIO}
            outs_r = {sel: read_stack(paths['random_cut'][sel]) for sel in [None] + RADIO}
            rfull = read_stack(paths['random_full'])
            dfull = read_stack(paths['diff_full'])
            # (u) the two unions' full-sample random stacks are the same positions; the group's full = the file
            same = np.array_equal(rfull['profile'], outs_r[None]['profile']) and \
                np.array_equal(rfull['counts'], outs_r[None]['counts'])
            checks.append(check_row('(u) unions identical', f'{s} {flab} random all', f'identical {same}',
                                    paths['random_cut'][None], same))
            kk = map_rows(g['map_tags'], dfull['map_tags'])
            same_f = np.array_equal(g['full_profile'], dfull['profile'][kk])
            checks.append(check_row('(u) group full = differences file', f'{s} {flab}', f'identical {same_f}',
                                    paths['diff_full'], same_f))
            # (c) counts on the fiducial y map against the selection files; complement per map
            kf = g['map_tags'].index(FID)
            want = counts_sel.get(s)
            got_d = {sel: int(outs_d[sel]['counts'][kf]) for sel in [None] + RADIO}
            got_r = {sel: int(outs_r[sel]['counts'][kf]) for sel in [None] + RADIO}
            if want is not None:
                for what, got, ref in (('data', got_d, want['data']), (CUT_RAND, got_r, want[CUT_RAND])):
                    ok = all(got[k] == ref[k] for k in got)
                    checks.append(check_row('(c) stacked counts', f'{s} {flab} {what} {FID}',
                                            str({SEL_SHORT[k]: v for k, v in got.items()}),
                                            str({SEL_SHORT[k]: v for k, v in ref.items()}), ok))
            for what, o in (('data', outs_d), (CUT_RAND, outs_r)):
                comp = np.array_equal(o[R21]['counts'] + o[M21]['counts'], o[None]['counts'])
                checks.append(check_row('(c) clean2.1 + matched2.1 = all', f'{s} {flab} {what}', f'{comp}',
                                        'every map', comp))
            gmaps = [m for m in g['map_tags'] if m in maps]
            for m in gmaps:
                k = g['map_tags'].index(m)
                unit = 'y' if m.startswith('nilc') else 'uK'
                # full randoms: the joint group
                st_prof = {sel: tj.block(g, [sel], [m], r_min=R_MIN)['stat'] for sel in RADIO}
                st_prof[None] = tj.full_stat(g, maps=[m]).linear(np.eye(n)[io])
                st_sum = {sel: v.linear(one) for sel, v in st_prof.items()}
                for sel in [None] + RADIO:
                    n_rows = counts_sel.get(s, {}).get('rows', {}).get(sel)
                    n_st = int(outs_d[sel]['counts'][map_rows([m], outs_d[sel]['map_tags'])[0]])
                    base_row = {'sample': s, 'filter': ftype, 'map': m, 'unit': unit, 'selection': SEL_SHORT[sel],
                                'n_stacked': n_st, 'n_rows_selected': n_rows,
                                'kept_fraction': None if not n_rows else n_st / n_rows}
                    v, e = float(st_sum[sel].value[0]), float(st_sum[sel].err_jk()[0])
                    sums.append(dict(base_row, randoms='full', sum=v, err_jk=e, snr=v / e if e > 0 else None,
                                     n_patch=len(st_sum[sel].samples), source=os.path.basename(paths['joint'])))
                    c = cut[sel]
                    kc = map_rows([m], c['map_tags'])[0]
                    v2, e2 = block_sum(c['profile'], c['cov_jk'], kc, io)
                    sums.append(dict(base_row, randoms='cut', sum=v2, err_jk=e2, snr=v2 / e2 if e2 > 0 else None,
                                     n_patch=c['n_patch'], source=os.path.basename(c['path'])))
                    for j, i in enumerate(io):
                        profs.append({'sample': s, 'filter': ftype, 'map': m, 'selection': SEL_SHORT[sel],
                                      'R0_arcmin': float(radii[i]), 'full_randoms': float(st_prof[sel].value[j]),
                                      'full_randoms_err': float(st_prof[sel].err_jk()[j]),
                                      'cut_randoms': float(c['profile'][kc, i]),
                                      'cut_randoms_err': float(np.sqrt(c['cov_jk'][kc * n + i, kc * n + i]))})
                for lab, (a, b) in DIFFS.items():
                    # full randoms: b - a from the group's joint samples (the random term cancels)
                    cs = tj.combine(st_sum[b], st_sum[a], 'difference')
                    cp = tj.combine(st_prof[b], st_prof[a], 'difference')
                    c2 = chi2_hartlap(cp['value'], cp['cov_jk'], cp['n_patch'])
                    v, e = float(cs['value'][0]), float(cs['err_jk'][0])
                    diffs.append({'sample': s, 'filter': ftype, 'map': m, 'unit': unit, 'difference': lab,
                                  'randoms': 'full', 'diff': v, 'err_jk': e, 'snr': v / e if e > 0 else None,
                                  'chi2_6bins': c2['chi2'], 'dof': c2['dof'], 'pte_6bins': c2['pte'],
                                  'hartlap': c2['hartlap'], 'n_patch': cs['n_patch'],
                                  'source': os.path.basename(paths['joint'])})
                    # cut randoms: the double difference; the random term r_b - r_a of the cut union
                    f = dd[lab]
                    kd = map_rows([m], f['map_tags'])[0]
                    vd, ed = block_sum(f['profile'], f['cov_jk'], kd, io)
                    idx = kd * n + io
                    c2d = chi2_hartlap(f['profile'][kd, io], f['cov_jk'][np.ix_(idx, idx)], int(f['n_patch']))
                    r_ = rt[lab]
                    kr = map_rows([m], r_['map_tags'])[0]
                    vr, er = block_sum(r_['profile'], r_['cov_jk'], kr, io)
                    diffs.append({'sample': s, 'filter': ftype, 'map': m, 'unit': unit, 'difference': lab,
                                  'randoms': 'cut', 'diff': vd, 'err_jk': ed, 'snr': vd / ed if ed > 0 else None,
                                  'chi2_6bins': c2d['chi2'], 'dof': c2d['dof'], 'pte_6bins': c2d['pte'],
                                  'hartlap': c2d['hartlap'], 'n_patch': f['n_patch'],
                                  'random_term': vr, 'random_term_err': er, 'random_term_snr': vr / er if er > 0 else None,
                                  'random_term_n_patch': r_['n_patch'], 'source': os.path.basename(f['path'])})
                    # (x) closure: cut = full - random term (three files)
                    dev = abs(vd - (v - vr)) / max(abs(v), abs(vd), abs(vr), 1e-300)
                    checks.append(check_row('(x) closure', f'{s} {flab} {MAP_SHORT.get(m, m)} {lab}', f'{dev:.1e}',
                                            f'tol {CLOSURE_RTOL:g}', dev <= CLOSURE_RTOL))
            log(f"[stacks] {s} {ftype}: {paths['joint']}")
    return {'sums': sums, 'diffs': diffs, 'profiles': profs, 'checks': checks, 'missing': missing}


##################################################################################
# Figures

def make_figures(samples: Sequence[str], filters: Sequence[str], dt: Dict, outs: Outputs) -> List[str]:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = []
    series = [('clean1.0-minus-all', 'cut', "1.0' cut, cut randoms", '#2a78d6', 'o'),
              ('clean2.1-minus-all', 'cut', "2.1' cut, cut randoms", '#eb6834', 's'),
              ('clean2.1-minus-all', 'full', "2.1' cut, full-sample randoms", '#1baf7a', '^')]
    rows = dt['diffs']
    maps = [m for m in MAPS if any(r['map'] == m for r in rows)]
    if rows and maps:
        fig, axes = plt.subplots(len(filters), len(maps), figsize=(3.3 * len(maps), 2.7 * len(filters)),
                                 sharex=True, squeeze=False)
        for a_, flab in enumerate(filters):
            ftype = FILTERS[flab][0]
            for b_, m in enumerate(maps):
                ax = axes[a_, b_]
                for j, (lab, rnd, txt, col, mk) in enumerate(series):
                    pts = [(samples.index(r['sample']), r['diff'], r['err_jk']) for r in rows
                           if r['filter'] == ftype and r['map'] == m and r['difference'] == lab and r['randoms'] == rnd
                           and r['sample'] in samples]
                    if pts:
                        x, y, e = map(np.array, zip(*pts))
                        ax.errorbar(x + (j - 1) * 0.15, y, e, ls='none', marker=mk, color=col, ms=5, capsize=2,
                                    label=txt)
                ax.axhline(0., color='#52514e', lw=0.8)
                ax.set_xticks(range(len(samples)))
                ax.set_xticklabels(samples, fontsize=7)
                ax.set_title(f"{ftype}, {MAP_SHORT.get(m, m)}", fontsize=8)
                ax.grid(alpha=0.25)
                ax.tick_params(labelsize=7)
                if b_ == 0:
                    ax.set_ylabel("clean - full, sum $R_0 \\geq 2.875'$", fontsize=8)
        axes[0, 0].legend(fontsize=7, frameon=False)
        fig.suptitle("Radio-clean minus full sample (y maps in y, bands in $\\mu$K); joint-jackknife errors", fontsize=9)
        fig.tight_layout()
        out.append(outs.figure(fig, 'differences.png'))
        plt.close(fig)
    prof = [r for r in dt['profiles'] if r['map'] == FID]
    if prof:
        fig, axes = plt.subplots(len(filters), len(samples), figsize=(3.0 * len(samples), 2.6 * len(filters)),
                                 sharex=True, squeeze=False)
        curves = [('all', 'full_randoms', 'full sample', '#52514e', '^'),
                  ('clean1.0', 'cut_randoms', "1.0' cut, cut randoms", '#2a78d6', 'o'),
                  ('clean2.1', 'cut_randoms', "2.1' cut, cut randoms", '#eb6834', 's'),
                  ('clean2.1', 'full_randoms', "2.1' cut, full-sample randoms", '#1baf7a', 'D')]
        for a_, flab in enumerate(filters):
            ftype = FILTERS[flab][0]
            for b_, s in enumerate(samples):
                ax = axes[a_, b_]
                for j, (sel, key, txt, col, mk) in enumerate(curves):
                    rr = [r for r in prof if r['sample'] == s and r['filter'] == ftype and r['selection'] == sel]
                    if rr:
                        R = np.array([r['R0_arcmin'] for r in rr])
                        ax.errorbar(R + (j - 1.5) * 0.04, [r[key] for r in rr], [r[key + '_err'] for r in rr],
                                    color=col, marker=mk, ms=4, lw=1.2, capsize=2, label=txt)
                ax.axhline(0., color='#52514e', lw=0.6)
                ax.set_title(f"{s}, {ftype}", fontsize=8)
                ax.grid(alpha=0.25)
                ax.tick_params(labelsize=7)
                if a_ == len(filters) - 1:
                    ax.set_xlabel(r"$R_0$ [arcmin]", fontsize=8)
                if b_ == 0:
                    ax.set_ylabel(r"$\langle\Delta y\rangle$, fiducial y map", fontsize=8)
        axes[0, 0].legend(fontsize=6, frameon=False)
        fig.tight_layout()
        out.append(outs.figure(fig, 'profiles_fid.png'))
        plt.close(fig)
    return out


##################################################################################
# Summary

def md_table(rows: List[Dict], keys: Sequence[str]) -> str:
    f = lambda v: '' if v is None else (v if isinstance(v, str) else (str(v) if isinstance(v, (bool, int, np.integer))
                                                                       else f"{v:.4g}"))
    return ('| ' + ' | '.join(keys) + ' |\n|' + '---|' * len(keys) + '\n'
            + ''.join('| ' + ' | '.join(f(r.get(k)) for k in keys) + ' |\n' for r in rows))


def write_summary(outs: Outputs, checks: List[Dict], stats: List[Dict], dt: Dict, figs: List[str], args) -> str:
    now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')
    txt = [f"# The radio-clean restack with the 2.1' NVSS cut (tsz_radio21_check.py, {now})\n",
           "Objects with an NVSS source within 2.1' (the aperture of Moore et al. 2026, arXiv:2609.08939) removed, next "
           "to the 1' cut and the full sample. Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filters "
           "(`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`). Sums over R0 >= 2.875'; jackknife errors on 100 "
           "k-means patches. Two random treatments: `cut` = the random positions under the same cut (the reference, "
           "decision S21), `full` = the full sample's random stack (clean minus full is then data only). No "
           "interpretation here; provisional numbers.\n",
           f"Stack configs: `{args.stack_config_template}`. Tables: `{outs.out_dir}`.\n", "## Checks\n",
           md_table(checks, ['check', 'item', 'status', 'value', 'reference'])]
    if dt['missing']:
        txt += ["\n## Missing (reported, not fatal)\n", ''.join(f"- {m}\n" for m in dt['missing'])]
    txt += ["\n## Objects (fiducial y map's v2-filter keep rule)\n",
            md_table(stats, ['sample', 'positions', 'n_rows', 'n_stacked', 'removed_stacked_clean1.0',
                             'meta_chance_expected_clean1.0', 'removed_stacked_clean2.1', 'meta_chance_expected_clean2.1',
                             'frac_matched2.1_sep_le_hole1.96', 'frac_matched2.1_sep_le_hole2.59'])]
    ys = [r for r in dt['diffs'] if r['map'] in YMAPS]
    if ys:
        txt += ["\n## Clean minus full, y maps (sum over R0 >= 2.875'; all maps in `differences.csv`)\n",
                md_table(ys, ['sample', 'filter', 'map', 'difference', 'randoms', 'diff', 'err_jk', 'snr', 'chi2_6bins',
                              'pte_6bins', 'random_term', 'random_term_err'])]
    txt += ["\n## Files\n", ''.join(f"- `{p}`\n" for p in outs.written + figs)]
    return outs.text('summary.md', '\n'.join(txt), fig=True)


##################################################################################
# Run

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="The radio-clean restack with the 2.1' NVSS cut.")
    ap.add_argument('--samples', nargs='+', default=list(SAMPLES), choices=list(SAMPLES))
    ap.add_argument('--filters', nargs='+', default=list(FILTERS), choices=list(FILTERS))
    ap.add_argument('--maps', nargs='+', default=MAPS, help='maps of the tables (those present in the stacks)')
    ap.add_argument('--stack-config-template', default=STACK_TEMPLATE,
                    help='tsz_stack config per {sample} and {flab}; relative to desi/spec_Y3/ or absolute')
    ap.add_argument('--out-dir', default=f'{TSZ}/radio21/compare')
    ap.add_argument('--fig-dir', default=os.path.join(FIG_ROOT, datetime.date.today().strftime('%Y-%m/%m-%d')))
    ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--replace', action='store_true', help="replace this script's own existing outputs")
    args = ap.parse_args(argv)
    outs = Outputs(os.path.realpath(args.out_dir), os.path.realpath(args.fig_dir), args.replace)
    for nm in ('checks', 'sample_stats', 'sums', 'differences', 'profiles'):
        outs.path(nm + '.csv'), outs.path(nm + '.md')
    outs.path('run.json')
    outs.path('summary.md', fig=True)
    if not args.no_figures:
        outs.path('differences.png', fig=True), outs.path('profiles_fid.png', fig=True)
    t0 = time.time()
    stats, counts_sel = sample_stats(args.samples)
    dt = data_tables(args.samples, args.filters, args.stack_config_template, counts_sel, args.maps)
    checks = dt['checks']
    print("\n[checks] reproduction and consistency:")
    w = max([len(c['item']) for c in checks] + [4])
    for c in checks:
        print(f"  {c['status']:8s} {c['check']:34s} {c['item']:{w}s}  {c['value']}  [{c['reference']}]"
              + (f"  {c['note']}" if c['note'] and c['status'] != 'PASS' else ''))
    n_fail = sum(c['status'] == 'FAIL' for c in checks)
    print(f"[checks] {sum(c['status'] == 'PASS' for c in checks)} pass, {n_fail} fail, "
          f"{sum(c['status'] not in ('PASS', 'FAIL') for c in checks)} missing or skipped")
    for m in dt['missing']:
        print(f"[missing] {m}")
    outs.table('checks', checks, 'Reproduction and consistency checks (tsz_radio21_check.py).')
    outs.table('sample_stats', stats, "Objects per sample and positions: the stacked objects (v2-filter filtering of the "
                                      "fiducial y map, the stack keep rule), the fractions removed by the 1.0' and 2.1' "
                                      "NVSS cuts (of the rows and of the stacked objects), the selection meta's fraction "
                                      "and chance expectation (1 - exp(-n pi R^2)), and the fraction of the stacked "
                                      "2.1'-matched objects whose nearest NVSS source lies within each hole radius.")
    outs.table('sums', dt['sums'], "Sums over R0 >= 2.875' per selection (all, clean1.0, clean2.1, matched2.1) and "
                                   "random treatment (full: the full sample's random-s1+s2 stack, joint group 'radio'; "
                                   "cut: random-s1+s2 under the same selection, the differences files); jackknife errors; "
                                   "n_stacked: objects the filter's stack keeps on that map; kept_fraction: n_stacked over "
                                   "the catalogue rows in the selection. Unit: y, or micro-K for the bands.")
    outs.table('differences', dt['diffs'], "Differences between selections, summed over R0 >= 2.875', with joint-jackknife "
                                           "errors (full: the joint group's samples, the random term cancels; cut: the "
                                           "double-difference file). chi2 of the six-bin difference profile with the "
                                           "Hartlap factor. random_term: r_b - r_a of the cut randoms (cut - full = "
                                           "-random_term).")
    outs.table('profiles', dt['profiles'], "Profiles per bin (R0 >= 2.875') for each selection and random treatment, "
                                           "jackknife errors.")
    figs = [] if args.no_figures else make_figures(args.samples, args.filters, dt, outs)
    run = {'argv': sys.argv, 'samples': args.samples, 'filters': args.filters, 'maps': args.maps,
           'stack_config_template': args.stack_config_template, 'missing': dt['missing'], 'n_fail': n_fail,
           'n_checks': len(checks), 'elapsed_s': time.time() - t0,
           'timestamp': datetime.datetime.utcnow().isoformat() + 'Z', 'figures': figs}
    outs.text('run.json', json.dumps(run, indent=1))
    p = write_summary(outs, checks, stats, dt, figs, args)
    print(f"[done] {len(outs.written)} files; summary {p}; {time.time() - t0:.0f} s")
    # a missing input or a check that is neither PASS nor FAIL is not a pass (a wrong key resolves to a missing file)
    n_missing = sum(c['status'] not in ('PASS', 'FAIL') for c in checks) + len(dt['missing'])
    return 1 if (n_fail or n_missing or not checks) else 0


if __name__ == '__main__':
    raise SystemExit(main())
