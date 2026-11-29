"""The wide-aperture subset test at 1-6': do the objects kept by the 5-15' stacks ("wide-kept", 16.5% of LRG bin 1:
no masked pixel within 21.2') give the same 1-6' tSZ signal as the rest ("wide-dropped") and as the full sample, with
the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole1.96`)? It separates the object
selection from the aperture scale in docs/tsz_wide_hole_results.md section 7.4 (data over simulation about 0.4-0.6
at 1-6' and about 1 at 5-15' for LRG bin 1, on different objects). Check kept as a record; login node.

Recorded run: 2026-11-29, after the stacks of configs/tsz/widesel_stack_*.yaml (slurm/tsz_widesel_stack.sh, job
62221132): `python -u checks/tsz_wide_subset_check.py --fig-dir <main checkout>/desi/figures/2026-11/11-29`, login
node, 265 s, log /pscratch/sd/r/rhliu/logs/tsz_wide_subset_check_20261129-033214.log: 213 checks pass, 0 fail, 0
missing; tables in $TSZ/widesel/compare/. (A pre-stack run of the same day wrote the known answers (i)-(ii) only; its
outputs were moved to the scratch trash. A rehearsal on LRG 4, two y maps and 16 bootstraps, is under
$TSZ/widesel_rehearsal/.)

Inputs (read only):
  - the stacks of configs/tsz/widesel_stack_{sample}_{v2,hole1.96}.yaml (tsz_stack.py; selection files of
    make_tsz_wide_selections.py): random correction A = the joint group 'wide' (wide-kept and wide-dropped minus the
    full sample's random-s1+s2 stack, with the full sample, on common jackknife patches; read with tsz_joint_io);
    random correction B = data minus random-s1 with wide-kept at both ends (the 'differences' file, jackknife of the
    difference); B - A = r(all, random-s1+s2) - r(wide-kept, random-s1) = -profile_b of the file
    {cat}_random-s1-rc-random-s1+s2_wide-kept-minus-all_none.npz, error from the b block of its cov_jk_joint;
  - the selection files, the 1-6' v2-filter filtering of the fiducial y map (the stack keep rule, tsz_stack.map_masks),
    the catalogues (z) and the row-aligned LOGMSTAR of the stellar-mass selection files (mstar-bin0of3.npz, extra
    'logmstar'): counts, mean z and mean LOGMSTAR of the objects the 1-6' stack uses in each selection (the same
    objects for both filters: the central-hole v2 filter reuses the v2 filter's filtmask);
  - simulations (SimulationStacker outputs): the wide-mask members `member__widemask_{lensfit,centrals,cap2e14}` /
    `weight__...` of $TSZ/sims/wide_hole/widemask/{target}/{sim}.npz (positions into the union of the per-halo files),
    evaluated at 1-6' on $TSZ/sims/hole/per_halo/{target}/{sim}.npz (y (N, [v2, hole2, hole3], 9 bins)): the weighted
    mean of the per-halo sums over R0 >= 2.875', with the halo bootstrap of hole_restack.shared_bootstrap reproduced
    (1000 resamples, seed [20261207, crc32(target), crc32(sim), crc32(variant)], bincount of rng.integers(0, N, N) in
    order), so its draws are those of the 5-15' summary of the same variant. Targets: LRG_z1, LRG_z2, LRG_z34 (data
    LRG_z3 and LRG_z4, variants '<name>_LRG_z3' / '_LRG_z4'), BGS;
  - for comparison: the full-sample 1-6' ratios $TSZ/hole/compare/headline.csv (variants mask_*) and the 5-15'
    ratios $TSZ/wide_hole/compare_widemask/headline.csv (variants widemask_*; CAP for the v2 filter, the central-hole
    CAP `diskring_hole1.96` for the central-hole v2 filter, as in section 7.4).

Conventions: sums over the six bins R0 >= 2.875'; errors from the jackknife on 200 k-means patches (kept minus dropped
and kept over full from the JOINT jackknife samples of the group, directly and by linear propagation); the Hartlap
factor (n_patch - p - 2) / (n_patch - 1) wherever a covariance is inverted (the chi2 of the six-bin kept-minus-dropped
profile); scalar errors need none. Data over simulation: ratio of sums, error = data jackknife and simulation halo
bootstrap in quadrature (tsz_hole_compare.sum_ratio).

Known answers, printed as a pass/fail table before anything new (exit status non-zero on a FAIL):
  (i)   with this script's per-halo route, the existing full-sample 1-6' ratios of $TSZ/hole/compare/headline.csv for
        LRG 1, FLAMINGO L1_m9, mask_lensfit, the fiducial y map (`nilc-fid`): 0.405 +- 0.029 (v2 filter) and
        0.591 +- 0.048 (1.96' hole), to the csv's six digits; the simulated sums and their bootstrap against
        $TSZ/sims/hole/summary/summary_LRG_z1.npz;
  (ii)  the simulated wide-mask members' 5-15' means (and bootstrap) from $TSZ/sims/wide_hole/per_halo/ against
        $TSZ/sims/wide_hole/summary_widemask/ (membership, weights and draws);
  (iii) once the new stacks exist: their full-sample data, random-s1+s2 and data-minus-random profiles equal those of
        $TSZ/stacks/massdiff_{sample}_{filterType}/ exactly, and the jackknife (and, for the same number of resamples,
        the bootstrap) covariances to 1e-10 of the square root of their two variances; also B - A from the two routes
        and the stacked counts against the selection-file counts.

Known limit: the simulated wide mask models only the cluster holes (it drops 0-7% of the simulated galaxies), while
most of the data's loss comes from point-source, extended-source and other holes and the Galactic cut, so the
kept-against-dropped comparison in the data is the cleaner test; data over simulation for the wide-kept objects
compares them with a simulated sample that does not share most of their selection.

    python checks/tsz_wide_subset_check.py [--samples ...] [--sims L1_m9 ...] [--replace]
        [--stack-config-template configs/tsz/widesel_stack_{sample}_{flab}.yaml] [--out-dir DIR] [--fig-dir DIR]
(from desi/spec_Y3/, rhliu_tSZ.) Outputs: tables in --out-dir ($TSZ/widesel/compare/; any folder under $TSZ), figures
and summary.md in --fig-dir (the main checkout's desi/figures/YYYY-MM/MM-DD/ or a folder under $TSZ; files prefixed
tsz_wide_subset_); folders elsewhere are refused. Existing outputs are
refused unless --replace (they are this script's own tables, regenerated after the stacks). About 5-10 minutes, a few
GB (the halo bootstrap of 60 simulated samples).
"""
import argparse
import csv
import datetime
import glob
import json
import os
import sys
import time
import zlib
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
PREFIX = 'tsz_wide_subset_'
R_MIN = 2.875
KEPT, DROPPED = 'wide-kept', 'wide-dropped'
GROUP = 'wide'
LABEL = 'none'
YMAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0']
# sample: (catalogue, simulation target, variant suffix on the target)
SAMPLES = {'LRG_z1': ('DESIY3_LRG_z1', 'LRG_z1', ''), 'LRG_z2': ('DESIY3_LRG_z2', 'LRG_z2', ''),
           'LRG_z3': ('DESIY3_LRG_z3', 'LRG_z34', '_LRG_z3'), 'LRG_z4': ('DESIY3_LRG_z4', 'LRG_z34', '_LRG_z4'),
           'BGS': ('DESIY3_BGS', 'BGS', '')}
# filter label: (filterType, simulated filter index in the 1-6' per-halo files, 5-15' headline column)
FILTERS = {'v2': ('DSigma_lensing', 0, 'cap'), 'hole1.96': ('DSigma_lensing_hole1.96', 1, 'diskring_hole1.96')}
# data and simulated filters are paired by position below, so the entries must follow the simulations' filter order
SIM_IDX = [v[1] for v in FILTERS.values()]
assert SIM_IDX == list(range(len(FILTERS))), "FILTERS must be listed in the simulations' filter order"
VARIANTS = ('lensfit', 'centrals', 'cap2e14')
# the like-for-like variant of docs/tsz_wide_hole_results.md section 7.4 per sample (figure only)
FIG_VARIANT = {'LRG_z1': 'lensfit', 'LRG_z2': 'cap2e14', 'LRG_z3': 'lensfit', 'LRG_z4': 'lensfit', 'BGS': 'cap2e14'}
BOOT_SEED, N_BOOT, BOOT_CHUNK = 20261207, 1000, 100
STACK_TEMPLATE = 'configs/tsz/widesel_stack_{sample}_{flab}.yaml'
MASSDIFF_TEMPLATE = 'configs/tsz/massdiff_stack_{sample}_{flab}.yaml'
HOLE_COMPARE_CFG = 'configs/tsz/hole_compare.yaml'
KNOWN_I = {'v2': ('0.405', '0.029'), 'hole1.96': ('0.591', '0.048')}   # quoted by the orchestrator (headline.csv)
COV_RTOL = 1e-10


##################################################################################
# Pure functions (tested in tests/test_tsz_wide_selections.py)

def outer_bins(radii: np.ndarray, r_min: float = R_MIN) -> np.ndarray:
    """Indices of the bins with R0 >= r_min (tsz_hole_compare.outer_bins)."""
    return np.flatnonzero(np.asarray(radii, float) >= r_min - 1e-6)


def boot_seed(target: str, label: str, variant: str, seed: int = BOOT_SEED) -> List[int]:
    """SimulationStacker hole_restack.boot_seed: the seed of a (target, simulation, variant)."""
    return [int(seed), zlib.crc32(target.encode()), zlib.crc32(label.encode()), zlib.crc32(variant.encode())]


def halo_bootstrap(rows: np.ndarray, w: np.ndarray, n_boot: int, seed: Sequence[int],
                   chunk: int = BOOT_CHUNK) -> Tuple[np.ndarray, np.ndarray]:
    """Weighted means of per-halo rows and their halo bootstrap, the full group of hole_restack.shared_bootstrap.

    Resample b draws N haloes with replacement, counts c_b = bincount(rng.integers(0, N, N)) in order b = 0, 1, ...
    (the chunking does not change the draws); its mean is sum_i c_bi w_i x_i / sum_i c_bi w_i.

    Args:
        rows: (m, N) per-halo values.
        w: (N,) weights.
        n_boot: Resamples.
        seed: Seed of np.random.default_rng (boot_seed).
        chunk: Resamples per matrix product.

    Returns:
        (point (m,), boot (n_boot, m)).
    """
    rows = np.asarray(rows, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    m, n = rows.shape
    point = rows @ w / w.sum()
    boot = np.full((n_boot, m), np.nan)
    rng = np.random.default_rng(seed)
    for b0 in range(0, n_boot, chunk):
        nb = min(chunk, n_boot - b0)
        cw = np.empty((n, nb))
        for j in range(nb):
            cw[:, j] = np.bincount(rng.integers(0, n, n), minlength=n)
        cw *= w[:, None]
        with np.errstate(invalid='ignore', divide='ignore'):
            boot[b0:b0 + nb] = ((rows @ cw) / cw.sum(axis=0)).T
    return point, boot


def jk_diff_ratio(va: float, vb: float, sa: np.ndarray, sb: np.ndarray) -> Dict:
    """a - b and a / b of two scalars with their leave-one-patch-out samples on the SAME patches.

    Errors: the jackknife of the difference (ratio) samples, (P - 1) / P sum (theta_i - mean)^2, and for the ratio
    also the linear propagation with the joint jackknife covariance of (a, b).

    Args:
        va, vb: The two values.
        sa, sb: (P,) their samples, aligned on the patches.

    Returns:
        {'diff', 'diff_err', 'ratio', 'ratio_err', 'ratio_err_lin', 'n_patch'}.
    """
    sa, sb = np.asarray(sa, float), np.asarray(sb, float)
    if sa.shape != sb.shape or sa.ndim != 1:
        raise ValueError(f"samples must be aligned 1-d arrays, got {sa.shape} and {sb.shape}")
    P = len(sa)
    jvar = lambda s: (P - 1.) / P * float(np.sum((s - s.mean()) ** 2))
    C = tj.jackknife_covariance(np.stack([sa, sb], axis=1))
    g = np.array([1. / vb, -va / vb ** 2])
    return {'diff': va - vb, 'diff_err': np.sqrt(jvar(sa - sb)), 'ratio': va / vb, 'ratio_err': np.sqrt(jvar(sa / sb)),
            'ratio_err_lin': float(np.sqrt(max(g @ C @ g, 0.))), 'n_patch': P}


def chi2_hartlap(d: np.ndarray, C: np.ndarray, n_patch: int) -> Dict:
    """chi2 of d against zero with the inverse of C times the Hartlap factor (n - p - 2) / (n - 1)."""
    d = np.asarray(d, float)
    h = TS.hartlap(n_patch, len(d))
    from scipy import stats
    chi2 = float(h * d @ np.linalg.solve(C, d))
    return {'chi2': chi2, 'dof': len(d), 'pte': float(stats.chi2.sf(chi2, len(d))), 'hartlap': h}


def sum_ratio(D: float, varD: float, S: float, Sb: np.ndarray) -> Dict:
    """D / S with the data error sqrt(varD) / |S| and the simulation error std(D / S_b) (ddof 1, finite) in
    quadrature (tsz_hole_compare.sum_ratio)."""
    Sb = np.asarray(Sb, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        q = D / Sb
    q = q[np.isfinite(q)]
    e_d = float(np.sqrt(max(varD, 0.))) / abs(S)
    e_s = float(np.std(q, ddof=1)) if len(q) > 1 else np.nan
    return {'value': float(D / S), 'err_data': e_d, 'err_sim': e_s, 'err': float(np.hypot(e_d, e_s))}


def max_scaled_dev(a: np.ndarray, ref: np.ndarray) -> float:
    """max |a - ref| / sqrt(ref_ii ref_jj) over a covariance's entries (tsz_joint_io.scaled_dev)."""
    return tj.scaled_dev(a, ref)


##################################################################################
# Small I/O helpers

def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def load_yaml(path: str) -> Dict:
    p = path if os.path.isabs(path) else os.path.join(SPEC, path)
    with open(p) as f:
        return yaml.safe_load(f)


def fnum(x) -> Optional[float]:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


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
        exact = [{k: str(v) if isinstance(v, (int, np.integer)) and not isinstance(v, bool) else v for k, v in r.items()}
                 for r in rows]   # write_table prints numbers with 6 significant digits: counts as text, exact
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
# Simulations

def sim_labels(target: str) -> List[str]:
    return sorted(os.path.basename(p)[:-4] for p in glob.glob(f'{TSZ}/sims/wide_hole/widemask/{target}/*.npz'))


class SimFiles:
    """The per-halo arrays of one (target, simulation): 1-6' y sums over R0 >= 2.875' (v2, hole2), 5-15' y, the
    memberships of the hole run and of the wide mask (the same union, checked)."""

    def __init__(self, target: str, label: str):
        self.target, self.label = target, label
        hp = f'{TSZ}/sims/hole/per_halo/{target}/{label}.npz'
        wp = f'{TSZ}/sims/wide_hole/per_halo/{target}/{label}.npz'
        mp = f'{TSZ}/sims/wide_hole/widemask/{target}/{label}.npz'
        self.paths = {'hole_per_halo': hp, 'wide_per_halo': wp, 'widemask': mp}
        with np.load(hp, allow_pickle=False) as f:
            sub = f['subhalo']
            R = np.asarray(f['R_arcmin'], float)
            if [str(x) for x in f['filters']] != ['v2', 'hole2', 'hole3']:
                raise ValueError(f"{hp}: filters {f['filters']}")
            io = outer_bins(R)
            y = f['y']
            # per-halo sums over the outer bins, as hole_restack.summary_rows ('y_sum'): float32 -> float64, then sum
            self.y16_sum = np.stack([y[:, jf][:, io].astype(np.float64).sum(axis=1) for jf in SIM_IDX])   # (2, N)
            self.hole_members = {k[len('member__'):]: (f[k], f['weight__' + k[len('member__'):]])
                                 for k in f.files if k.startswith('member__')}
        with np.load(wp, allow_pickle=False) as f:
            if not np.array_equal(f['subhalo'], sub):
                raise ValueError(f"{wp}: its union differs from {hp}")
            nn, nf, nr = f['y'].shape
            self.y515 = f['y'].reshape(nn, nf * nr).T.astype(np.float64)   # (3 x 6, N), as wide_hole_restack
            self.y515_shape = (nf, nr)
        with np.load(mp, allow_pickle=False) as f:
            if not np.array_equal(f['subhalo'], sub):
                raise ValueError(f"{mp}: its union differs from {hp}")
            self.wide_members = {k[len('member__'):]: (f[k], f['weight__' + k[len('member__'):]])
                                 for k in f.files if k.startswith('member__')}


def sim_tables(samples: Sequence[str], sims_filter: Optional[Sequence[str]], log=print) -> Dict:
    """The simulated 1-6' sums of the wide-mask members (with bootstrap), check (ii), and the (i) simulated part."""
    hsum, wsum = {}, {}
    rows, checks, values = [], [], {}
    targets = sorted({SAMPLES[s][1] for s in samples})
    for target in targets:
        with np.load(f'{TSZ}/sims/hole/summary/summary_{target}.npz', allow_pickle=False) as f:
            hsum = {k: f[k] for k in ('y_sum', 'y_sum_boot', 'n', 'sims', 'variants', 'groups', 'filters',
                                      'sum_mask_R0_min')}
        with np.load(f'{TSZ}/sims/wide_hole/summary_widemask/summary_{target}.npz', allow_pickle=False) as f:
            wsum = {k: f[k] for k in ('y', 'y_boot', 'n', 'sims', 'variants', 'groups', 'filters', 'R_arcmin')}
        if not np.isclose(float(hsum['sum_mask_R0_min']), R_MIN):
            raise ValueError(f"hole summary {target}: sums start at {hsum['sum_mask_R0_min']}'")
        hs, hv = [str(x) for x in hsum['sims']], [str(x) for x in hsum['variants']]
        ws, wv = [str(x) for x in wsum['sims']], [str(x) for x in wsum['variants']]
        ig_h, ig_w = [str(x) for x in hsum['groups']].index('full'), [str(x) for x in wsum['groups']].index('full')
        for label in sim_labels(target):
            if sims_filter and not any(s in label for s in sims_filter):
                continue
            t0 = time.time()
            sf = SimFiles(target, label)
            for s in [x for x in samples if SAMPLES[x][1] == target]:
                sfx = SAMPLES[s][2]
                for v in VARIANTS:
                    wname, mname = f'widemask_{v}{sfx}', f'mask_{v}{sfx}'
                    if wname not in sf.wide_members:
                        continue
                    pos, w = sf.wide_members[wname]
                    allrows = np.concatenate([sf.y16_sum[:, pos], sf.y515[:, pos]])
                    pt, bt = halo_bootstrap(allrows, w, N_BOOT, boot_seed(target, label, wname))
                    S16, S16b = pt[:2], bt[:, :2]
                    # (ii) the 5-15' means and bootstrap against summary_widemask
                    i_s, i_v = ws.index(label), wv.index(wname)
                    nf, nr = sf.y515_shape
                    ref = wsum['y'][i_s, i_v, ig_w].reshape(-1)
                    refb = np.asarray(wsum['y_boot'][i_s, i_v, ig_w], float).reshape(N_BOOT, nf * nr)
                    dev = float(np.max(np.abs(pt[2:] - ref)) / np.max(np.abs(ref)))
                    devb = float(np.max(np.abs(bt[:, 2:] - refb)) / np.max(np.abs(refb)))
                    n_ok = int(wsum['n'][i_s, i_v, ig_w]) == len(pos)
                    ok = dev <= 1e-9 and devb <= 1e-6 and n_ok
                    checks.append(check_row('(ii) 5-15\' widemask means', f'{s} {label} {wname}',
                                            f"point {dev:.1e}, boot {devb:.1e}, n {len(pos)}",
                                            f"summary_widemask (n {int(wsum['n'][i_s, i_v, ig_w])}); tol 1e-9, 1e-6 "
                                            "(boot stored float32)", ok))
                    # the masked parent at 1-6' (point only) from the hole summary, for scale
                    Sm = None
                    if mname in hv and mname in sf.hole_members:
                        Sm = np.asarray(hsum['y_sum'][hs.index(label), hv.index(mname), ig_h, :2], float)
                        pm, wm = sf.hole_members[mname]
                        Sm_here = sf.y16_sum[:, pm] @ wm / wm.sum()
                        devm = float(np.max(np.abs(Sm_here - Sm) / np.abs(Sm)))
                        checks.append(check_row('(i\') 1-6\' masked-parent sums', f'{s} {label} {mname}', f"{devm:.1e}",
                                                'hole summary y_sum (v2, hole2); tol 1e-9', devm <= 1e-9))
                    values[(s, label, v)] = {'S': S16, 'Sb': S16b, 'S_mask': Sm, 'n': len(pos), 'n_mask':
                                             len(sf.hole_members[mname][0]) if mname in sf.hole_members else None}
                    for jf, flab in enumerate(FILTERS):
                        rows.append({'sample': s, 'sim': label, 'variant': f'widemask_{v}', 'filter': FILTERS[flab][0],
                                     'n_members': len(pos), 'y_sum_widemask': S16[jf],
                                     'y_sum_widemask_err': float(np.std(S16b[:, jf], ddof=1)),
                                     'y_sum_mask_parent': None if Sm is None else Sm[jf],
                                     'widemask_over_mask': None if Sm is None else S16[jf] / Sm[jf]})
            # (i) the simulated part: LRG 1, L1_m9, mask_lensfit with its own seed, against the hole summary
            if target == 'LRG_z1' and label.startswith('FLAMINGO_L1_m9'):
                pm, wm = sf.hole_members['mask_lensfit']
                pt, bt = halo_bootstrap(sf.y16_sum[:, pm], wm, N_BOOT, boot_seed(target, label, 'mask_lensfit'))
                i_s, i_v = hs.index(label), hv.index('mask_lensfit')
                ref, refb = hsum['y_sum'][i_s, i_v, ig_h, :2], hsum['y_sum_boot'][i_s, i_v, ig_h, :, :2]
                dev = float(np.max(np.abs(pt - ref) / np.abs(ref)))
                devb = float(np.max(np.abs(bt - refb)) / np.max(np.abs(refb)))
                checks.append(check_row('(i) simulated sums', f'LRG_z1 {label} mask_lensfit', f"point {dev:.1e}, boot "
                                        f"{devb:.1e}", 'hole summary y_sum, y_sum_boot; tol 1e-9', dev <= 1e-9 and
                                        devb <= 1e-9))
                values[('known_i', label)] = {'S': pt, 'Sb': bt}
            log(f"[sims] {target} {label}: {time.time() - t0:.0f} s")
            del sf
    return {'rows': rows, 'checks': checks, 'values': values}


##################################################################################
# Data

def known_answer_i(sims: Dict, log=print) -> List[Dict]:
    """(i): the existing full-sample 1-6' ratios through this script's route (tsz_hole_compare's data vectors)."""
    import tsz_hole_compare as HC
    out = []
    key = [k for k in sims['values'] if k[0] == 'known_i']
    if not key:
        return [check_row('(i) headline ratio', 'LRG_z1 L1_m9 mask_lensfit', None, None, None,
                          'SKIPPED: FLAMINGO_L1_m9 not among the simulations run')]
    label = key[0][1]
    S, Sb = sims['values'][key[0]]['S'], sims['values'][key[0]]['Sb']
    hcfg = HC.load_config(os.path.join(SPEC, HOLE_COMPARE_CFG))
    head = [r for r in read_csv(f'{TSZ}/hole/compare/headline.csv') if r['sample'] == 'LRG_z1' and r['selection'] ==
            'full' and r['route'] == 'y:nilc-fid' and r['sim'] == label and r['variant'] == 'mask_lensfit']
    for jf, (flab, (ftype, _, _)) in enumerate(FILTERS.items()):
        filt = [f for f in hcfg['filters'] if f['name'] == ftype][0]
        missing = []
        st = HC.load_stack(hcfg, 'LRG_z1', filt, None, missing, maps=['nilc-fid'])
        if st is None:
            out.append(check_row('(i) headline ratio', f'LRG_z1 {ftype}', None, None, None, f'MISSING: {missing}'))
            continue
        io = outer_bins(st['radii'])
        wv = np.zeros(st['n'])
        wv[io] = 1.
        D, varD = float(wv @ st['x']), float(wv @ st['C'] @ wv)
        r = sum_ratio(D, varD, float(S[jf]), Sb[:, jf])
        lab = filt['label']
        ref_v, ref_e = (fnum(head[0][f'ratio_{lab}']), fnum(head[0][f'err_{lab}'])) if head else (None, None)
        qv, qe = KNOWN_I[flab]
        ok_csv = ref_v is not None and abs(r['value'] - ref_v) <= 1e-5 * abs(ref_v) and abs(r['err'] - ref_e) <= \
            1e-5 * abs(ref_e)
        ok_q = abs(r['value'] - float(qv)) <= 0.5e-3 and abs(r['err'] - float(qe)) <= 0.5e-3
        out.append(check_row('(i) headline ratio', f'LRG_z1 {label} mask_lensfit nilc-fid {ftype}',
                             f"{r['value']:.6g} +- {r['err']:.6g} (data {r['err_data']:.4g}, sim {r['err_sim']:.4g})",
                             f"headline.csv {ref_v} +- {ref_e}; quoted {qv} +- {qe}", ok_csv and ok_q,
                             f"stack {st['path']}"))
        log(f"[known (i)] {ftype}: {r['value']:.6g} +- {r['err']:.6g} against {ref_v} +- {ref_e}")
    return out


def sample_stats(samples: Sequence[str], log=print) -> Tuple[List[Dict], Dict]:
    """Counts, mean z and mean LOGMSTAR of the objects the 1-6' stack uses in each selection (fiducial y map's v2-filter
    filtering; the same objects for both filters), and the per-sample counts for check (iii)."""
    rows, counts = [], {}
    for s in samples:
        cat = SAMPLES[s][0]
        cfg = load_yaml(STACK_TEMPLATE.format(sample=s, flab='v2'))
        res = TS.resolve(cfg)
        sel = cfg['selection']
        f = TS.load_filtering(res['inputs'][(cat, 'data')][0])
        cat_path = res['catalogues'][(cat, 'data')]
        catd = TS.read_catalogue(cat_path, {'z': 2, 'mvir': 20})
        if len(catd['z']) != f['N']:
            raise ValueError(f"{cat_path}: {len(catd['z'])} rows, the filtering {f['N']}")
        base = TS.map_masks(np.asarray(f['filtmask'][:, -1], float)[None], f['filtmap'][None], 'none', 'per_map',
                            drop_nonfinite=bool(sel.get('drop_nonfinite', True)), mvir=catd['mvir'],
                            mvir_range=sel['mvir_range'], z=catd['z'], z_range=sel['z_range'])[0]
        mpath = TS._fmt(cfg['paths']['selection_template'], tsz_root=cfg['paths']['tsz_root'], positions='data',
                        field=cfg['data']['field'], filter_cut=cfg['data']['filter_cut'], cat_name=cat,
                        sel_name='mstar-bin0of3')
        TS.load_selection(mpath, f['N'], f['meta'])
        with np.load(mpath, allow_pickle=False) as g:
            lm = np.asarray(g['logmstar'], float)
        keeps = {'all': base}
        for name in (KEPT, DROPPED):
            k, _ = TS.load_selection(res['selection_files'][(cat, 'data', name)], f['N'], f['meta'])
            keeps[name] = base & k
        counts[s] = {k: int(v.sum()) for k, v in keeps.items()}
        for name, k in keeps.items():
            valid = k & np.isfinite(lm) & (lm > 0)
            rows.append({'sample': s, 'selection': name, 'n_stacked_1-6': int(k.sum()),
                         'fraction_of_full': float(k.sum() / base.sum()), 'z_mean': float(np.mean(catd['z'][k])),
                         'z_median': float(np.median(catd['z'][k])),
                         'logmstar_mean_valid': float(np.mean(lm[valid])) if valid.any() else None,
                         'logmstar_median_valid': float(np.median(lm[valid])) if valid.any() else None,
                         'frac_no_mass': float(1. - valid.sum() / max(k.sum(), 1))})
        kk, dd = rows[-2], rows[-1]
        rows.append({'sample': s, 'selection': 'kept-minus-dropped', 'z_mean': kk['z_mean'] - dd['z_mean'],
                     'z_median': kk['z_median'] - dd['z_median'],
                     'logmstar_mean_valid': kk['logmstar_mean_valid'] - dd['logmstar_mean_valid'],
                     'logmstar_median_valid': kk['logmstar_median_valid'] - dd['logmstar_median_valid'],
                     'frac_no_mass': kk['frac_no_mass'] - dd['frac_no_mass']})
        log(f"[sample] {s}: stacked at 1-6' {counts[s]}; mean z kept / dropped {kk['z_mean']:.4f} / {dd['z_mean']:.4f}; "
            f"mean LOGMSTAR {kk['logmstar_mean_valid']:.4f} / {dd['logmstar_mean_valid']:.4f}")
    return rows, counts


def stack_paths(cfg: Dict, cat: str) -> Dict:
    res = TS.resolve(cfg)
    return {'joint': res.get('joint_groups', {}).get((cat, 'data', 'random-s1+s2', GROUP, LABEL), {}).get('npz'),
            'B': res['differences'].get((cat, 'data', 'random-s1', KEPT, LABEL), {}).get('npz'),
            'BA': res['rc_differences'].get((cat, 'random-s1', 'random-s1+s2', None, KEPT, LABEL), {}).get('npz'),
            'full_data': res['outputs'][(cat, 'data', None, LABEL)]['npz'],
            'full_random': res['outputs'][(cat, 'random-s1+s2', None, LABEL)]['npz'],
            'full_diff': res['differences'][(cat, 'data', 'random-s1+s2', None, LABEL)]['npz']}


def check_iii(s: str, flab: str, cfg: Dict, cat: str, log=print) -> List[Dict]:
    """(iii): the new full-sample stacks against the existing massdiff stacks (map by map, by tag)."""
    out = []
    new = stack_paths(cfg, cat)
    old = stack_paths(load_yaml(MASSDIFF_TEMPLATE.format(sample=s, flab=flab)), cat)
    for key in ('full_data', 'full_random', 'full_diff'):
        a_p, b_p = new[key], old[key]
        if not (os.path.isfile(a_p) and os.path.isfile(b_p)):
            out.append(check_row('(iii) full sample = massdiff', f'{s} {flab} {key}', None, b_p, None,
                                 f'MISSING: {a_p if not os.path.isfile(a_p) else b_p}'))
            continue
        with np.load(a_p, allow_pickle=False) as a, np.load(b_p, allow_pickle=False) as b:
            ta, tb = [str(t) for t in a['map_tags']], [str(t) for t in b['map_tags']]
            ks = [tb.index(t) for t in ta]
            n = a['profile'].shape[1]
            idx = np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks])
            prof = np.array_equal(a['profile'], b['profile'][ks])
            dj = max_scaled_dev(a['cov_jk'], b['cov_jk'][np.ix_(idx, idx)])
            ma, mb = json.loads(str(a['meta'])), json.loads(str(b['meta']))
            same_boot = ma.get('n_boot') == mb.get('n_boot') and ma.get('seed') == mb.get('seed')
            db = max_scaled_dev(a['cov_boot'], b['cov_boot'][np.ix_(idx, idx)]) if same_boot else None
            cnt = bool(np.array_equal(a['counts'], b['counts'][ks])) if 'counts' in a.files else True
        ok = prof and dj <= COV_RTOL and (db is None or db <= COV_RTOL) and cnt
        out.append(check_row('(iii) full sample = massdiff', f'{s} {flab} {key} ({len(ta)} maps)',
                             f"profile identical {prof}, cov_jk dev {dj:.1e}, cov_boot dev "
                             f"{'n/a (n_boot or seed differ)' if db is None else f'{db:.1e}'}, counts {cnt}",
                             f"{b_p}; tol {COV_RTOL:g}", ok))
    return out


def data_tables(samples: Sequence[str], template: str, counts_sel: Dict, log=print) -> Dict:
    """The data side per sample, filter and map: sums of A (joint group) and B, kept minus dropped, ratios, B - A."""
    sums, profs, checks, missing, groups = [], [], [], [], {}
    for s in samples:
        cat = SAMPLES[s][0]
        for flab, (ftype, _, _) in FILTERS.items():
            cpath = template.format(sample=s, flab=flab)
            cpath_abs = cpath if os.path.isabs(cpath) else os.path.join(SPEC, cpath)
            if not os.path.isfile(cpath_abs):
                missing.append(f"{s}/{flab}: stack config {cpath_abs} missing")
                continue
            cfg = load_yaml(cpath_abs)
            paths = stack_paths(cfg, cat)
            absent = [k for k in ('joint', 'B', 'BA') if not paths[k] or not os.path.isfile(paths[k])]
            checks += check_iii(s, flab, cfg, cat, log)
            if absent:
                missing.append(f"{s}/{flab}: stacks missing ({', '.join(f'{k}: {paths[k]}' for k in absent)})")
                continue
            g = tj.load_tsz_group(paths['joint'])
            groups[(s, flab)] = g
            if g['selections'] != [KEPT, DROPPED]:
                raise ValueError(f"{paths['joint']}: selections {g['selections']}")
            with np.load(paths['B'], allow_pickle=False) as f:
                B = {'profile': f['profile'], 'cov_jk': f['cov_jk'], 'tags': [str(t) for t in f['map_tags']],
                     'meta': json.loads(str(f['meta']))}
            with np.load(paths['BA'], allow_pickle=False) as f:
                BA = {'profile_b': f['profile_b'], 'cov_jk_joint': f['cov_jk_joint'],
                      'tags': [str(t) for t in f['map_tags']], 'meta': json.loads(str(f['meta']))}
            radii = g['radii']
            io = outer_bins(radii)
            n = len(radii)
            fid = g['map_tags'].index('nilc-fid')
            got = {KEPT: int(g['counts'][0, fid]), DROPPED: int(g['counts'][1, fid]), 'all': int(g['full_counts'][fid])}
            want = counts_sel.get(s)
            checks.append(check_row('(iii\') stacked counts', f'{s} {flab} nilc-fid', str(got), str(want),
                                    None if want is None else got == want))
            for m in g['map_tags']:
                k = g['map_tags'].index(m)
                one = np.ones((1, len(io)))
                st = {sel: tj.block(g, [sel], [m], r_min=R_MIN)['stat'] for sel in (KEPT, DROPPED)}
                st['all'] = tj.full_stat(g, maps=[m], r_min=None).linear(np.eye(n)[io])
                sm = {k_: v.linear(one) for k_, v in st.items()}
                kd = jk_diff_ratio(float(sm[KEPT].value[0]), float(sm[DROPPED].value[0]), sm[KEPT].samples[:, 0],
                                   sm[DROPPED].samples[:, 0])
                kf = jk_diff_ratio(float(sm[KEPT].value[0]), float(sm['all'].value[0]), sm[KEPT].samples[:, 0],
                                   sm['all'].samples[:, 0])
                df = jk_diff_ratio(float(sm[DROPPED].value[0]), float(sm['all'].value[0]), sm[DROPPED].samples[:, 0],
                                   sm['all'].samples[:, 0])
                dprof = tj.combine(st[KEPT], st[DROPPED], 'difference')
                c2 = chi2_hartlap(dprof['value'], dprof['cov_jk'], dprof['n_patch'])
                # B: data minus random-s1, both wide-kept
                kb = B['tags'].index(m)
                sl = np.arange(kb * n, (kb + 1) * n)[io]
                b_sum, b_err = float(B['profile'][kb][io].sum()), float(np.sqrt(B['cov_jk'][np.ix_(sl, sl)].sum()))
                # B - A = -(profile_b) of the random-s1 rc file; its b block of cov_jk_joint
                kba = BA['tags'].index(m)
                q = len(BA['tags']) * n
                slb = q + np.arange(kba * n, (kba + 1) * n)[io]
                ba_sum = -float(BA['profile_b'][kba][io].sum())
                ba_err = float(np.sqrt(BA['cov_jk_joint'][np.ix_(slb, slb)].sum()))
                a_sum = float(sm[KEPT].value[0])
                # scaled by the magnitude the rounding acts on (B - A, a difference of random stacks, can be ~0)
                dev = abs((b_sum - a_sum) - ba_sum) / max(abs(a_sum), abs(b_sum), 1e-300)
                checks.append(check_row('(iii\') B - A two routes', f'{s} {flab} {m}', f"{dev:.1e}", 'tol 1e-8',
                                        dev <= 1e-8))
                sums.append({'sample': s, 'filter': ftype, 'map': m, 'unit': 'y' if m.startswith('nilc') else 'uK',
                             'n_kept': got[KEPT] if m == 'nilc-fid' else int(g['counts'][0, k]),
                             'n_dropped': int(g['counts'][1, k]), 'n_full': int(g['full_counts'][k]),
                             'kept': a_sum, 'kept_err': float(sm[KEPT].err_jk()[0]),
                             'dropped': float(sm[DROPPED].value[0]), 'dropped_err': float(sm[DROPPED].err_jk()[0]),
                             'full': float(sm['all'].value[0]), 'full_err': float(sm['all'].err_jk()[0]),
                             'kept_minus_dropped': kd['diff'], 'kept_minus_dropped_err': kd['diff_err'],
                             'kept_minus_dropped_snr': kd['diff'] / kd['diff_err'],
                             'chi2_kd_6bins': c2['chi2'], 'dof': c2['dof'], 'pte_kd_6bins': c2['pte'],
                             'hartlap': c2['hartlap'], 'kept_over_full': kf['ratio'], 'kept_over_full_err': kf['ratio_err'],
                             'kept_over_full_err_lin': kf['ratio_err_lin'], 'dropped_over_full': df['ratio'],
                             'dropped_over_full_err': df['ratio_err'], 'kept_B': b_sum, 'kept_B_err': b_err,
                             'B_minus_A': ba_sum, 'B_minus_A_err': ba_err, 'n_patch': kd['n_patch'],
                             'n_patch_B': B['meta'].get('n_patch'), 'n_patch_BA': BA['meta'].get('n_patch')})
                for j, i in enumerate(io):
                    profs.append({'sample': s, 'filter': ftype, 'map': m, 'R0_arcmin': float(radii[i]),
                                  'kept': float(st[KEPT].value[j]), 'kept_err': float(st[KEPT].err_jk()[j]),
                                  'dropped': float(st[DROPPED].value[j]), 'dropped_err': float(st[DROPPED].err_jk()[j]),
                                  'full': float(st['all'].value[j]), 'full_err': float(st['all'].err_jk()[j]),
                                  'kept_minus_dropped': float(dprof['value'][j]),
                                  'kept_minus_dropped_err': float(dprof['err_jk'][j]),
                                  'kept_B': float(B['profile'][kb][i]),
                                  'kept_B_err': float(np.sqrt(B['cov_jk'][kb * n + i, kb * n + i]))})
            log(f"[data] {s} {ftype}: {paths['joint']}")
    return {'sums': sums, 'profiles': profs, 'checks': checks, 'missing': missing, 'groups': groups}


def ratio_table(samples: Sequence[str], dt: Dict, sims: Dict) -> List[Dict]:
    """Data over simulation at 1-6' for the wide-kept objects (A and B, against widemask_*), next to the existing
    full-sample 1-6' ratio (mask_*) and the 5-15' ratio (widemask_*)."""
    head16 = {(r['sample'], r['route'], r['sim'], r['variant']): r for r in read_csv(f'{TSZ}/hole/compare/headline.csv')
              if r['selection'] == 'full' and r['route'].startswith('y:')}
    head515 = {(r['sample'], r['route'], r['sim'], r['variant']): r
               for r in read_csv(f'{TSZ}/wide_hole/compare_widemask/headline.csv')
               if r['selection'] == 'full' and r['route'].startswith('y:')}
    data = {(r['sample'], r['filter'], r['map']): r for r in dt['sums']}
    rows = []
    for key, sv in sorted(sims['values'].items(), key=lambda kv: str(kv[0])):
        if key[0] == 'known_i':
            continue
        s, label, v = key
        for jf, (flab, (ftype, _, col515)) in enumerate(FILTERS.items()):
            for m in YMAPS:
                route = f'y:{m}'
                h16 = head16.get((s, route, label, f'mask_{v}'), {})
                h515 = head515.get((s, route, label, f'widemask_{v}'), {})
                d = data.get((s, ftype, m))
                row = {'sample': s, 'filter': ftype, 'map': m, 'sim': label, 'variant': f'widemask_{v}',
                       'parent': f'mask_{v}', 'calibrated': h16.get('calibrated', ''),
                       'lensing_consistent': h16.get('lensing_consistent', ''),
                       'sim_widemask_over_mask_1-6': None if sv['S_mask'] is None else sv['S'][jf] / sv['S_mask'][jf],
                       'full_1-6_over_mask': fnum(h16.get(f"ratio_{flab}")),
                       'full_1-6_over_mask_err': fnum(h16.get(f"err_{flab}"))}
                if d is not None:
                    ra = sum_ratio(d['kept'], d['kept_err'] ** 2, float(sv['S'][jf]), sv['Sb'][:, jf])
                    rb = sum_ratio(d['kept_B'], d['kept_B_err'] ** 2, float(sv['S'][jf]), sv['Sb'][:, jf])
                    row.update({'widekept_1-6_A_over_widemask': ra['value'], 'widekept_1-6_A_err': ra['err'],
                                'widekept_1-6_A_err_sim': ra['err_sim'], 'widekept_1-6_B_over_widemask': rb['value'],
                                'widekept_1-6_B_err': rb['err'], 'data_kept_over_full_1-6': d['kept_over_full'],
                                'data_kept_over_full_1-6_err': d['kept_over_full_err']})
                row.update({'wide_5-15_over_widemask': fnum(h515.get(f'ratio_{col515}')),
                            'wide_5-15_over_widemask_err': fnum(h515.get(f'err_{col515}')),
                            'wide_5-15_column': col515})
                rows.append(row)
    return rows


##################################################################################
# Figures

def make_figures(samples: Sequence[str], dt: Dict, ratios: List[Dict], outs: Outputs) -> List[str]:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colours = {KEPT: '#2a78d6', DROPPED: '#eb6834', 'all': '#1baf7a'}   # categorical slots 1-3, fixed order
    marks = {KEPT: 'o', DROPPED: 's', 'all': '^'}
    out = []
    prof = dt['profiles']
    for s in samples:
        rows = [r for r in prof if r['sample'] == s and r['map'] in YMAPS]
        if not rows:
            continue
        fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharex=True)
        for a_, (flab, (ftype, _, _)) in enumerate(FILTERS.items()):
            for b_, m in enumerate(YMAPS):
                ax = axes[a_, b_]
                rr = [r for r in rows if r['filter'] == ftype and r['map'] == m]
                if not rr:
                    ax.set_visible(False)
                    continue
                R = np.array([r['R0_arcmin'] for r in rr])
                for j, (sel, key, lab) in enumerate(((KEPT, 'kept', 'wide-kept'), (DROPPED, 'dropped', 'wide-dropped'),
                                                     ('all', 'full', 'full sample'))):
                    ax.errorbar(R + (j - 1) * 0.06, [r[key] for r in rr], [r[key + '_err'] for r in rr],
                                color=colours[sel], marker=marks[sel], ms=5, lw=1.5, capsize=2, label=lab)
                ax.axhline(0., color='#52514e', lw=0.8)
                ax.set_title(f"{ftype}, {m}", fontsize=9)
                ax.grid(alpha=0.25)
                if a_ == 1:
                    ax.set_xlabel(r"$R_0$ [arcmin]")
                if b_ == 0:
                    ax.set_ylabel(r"$\langle\Delta y\rangle$, data $-$ random-s1+s2")
        axes[0, 0].legend(fontsize=8, frameon=False)
        fig.suptitle(f"{s}: 1-6' profile of the objects kept and dropped by the 5-15' mask (random correction A)",
                     fontsize=10)
        out.append(outs.figure(fig, f'profiles_{s}.png'))
        plt.close(fig)
    sums = [r for r in dt['sums'] if r['map'] in YMAPS]
    if sums:
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
        for b_, m in enumerate(YMAPS):
            ax = axes[b_]
            for j, (flab, (ftype, _, _)) in enumerate(FILTERS.items()):
                rr = [r for r in sums if r['map'] == m and r['filter'] == ftype]
                x = np.array([list(SAMPLES).index(r['sample']) for r in rr]) + (j - 0.5) * 0.2
                ax.errorbar(x, [r['kept_over_full'] for r in rr], [r['kept_over_full_err'] for r in rr],
                            ls='none', marker='os'[j], color=['#2a78d6', '#eb6834'][j], ms=6, capsize=2, label=ftype)
            ax.axhline(1., color='#52514e', lw=0.8)
            ax.set_xticks(range(len(SAMPLES)))
            ax.set_xticklabels(list(SAMPLES))
            ax.set_title(m, fontsize=9)
            ax.grid(alpha=0.25)
        axes[0].set_ylabel(r"wide-kept / full, sum over $R_0 \geq 2.875'$")
        axes[0].legend(fontsize=8, frameon=False)
        out.append(outs.figure(fig, 'kept_over_full.png'))
        plt.close(fig)
    rr = [r for r in ratios if r['sim'].startswith('FLAMINGO_L1_m9') and r['variant'] == f"widemask_{FIG_VARIANT[r['sample']]}"
          and r.get('widekept_1-6_A_over_widemask') is not None]
    if rr:
        fig, axes = plt.subplots(len(FILTERS), len(YMAPS), figsize=(10, 6.5), sharey=True, sharex=True)
        cols = [('full_1-6_over_mask', "full sample, 1-6' (sim: mask_*)", '#1baf7a', '^'),
                ('widekept_1-6_A_over_widemask', "wide-kept, 1-6' (A; sim: widemask_*)", '#2a78d6', 'o'),
                ('widekept_1-6_B_over_widemask', "wide-kept, 1-6' (B; sim: widemask_*)", '#6250d6', 'D'),
                ('wide_5-15_over_widemask', "wide-kept, 5-15' (sim: widemask_*)", '#eb6834', 's')]
        for a_, (flab, (ftype, _, _)) in enumerate(FILTERS.items()):
            for b_, m in enumerate(YMAPS):
                ax = axes[a_, b_]
                sub = [r for r in rr if r['filter'] == ftype and r['map'] == m]
                for j, (key, lab, c, mk) in enumerate(cols):
                    ek = {'full_1-6_over_mask': 'full_1-6_over_mask_err', 'widekept_1-6_A_over_widemask':
                          'widekept_1-6_A_err', 'widekept_1-6_B_over_widemask': 'widekept_1-6_B_err',
                          'wide_5-15_over_widemask': 'wide_5-15_over_widemask_err'}[key]
                    pts = [(list(SAMPLES).index(r['sample']), r[key], r[ek]) for r in sub if r.get(key) is not None]
                    if pts:
                        x, y, e = map(np.array, zip(*pts))
                        ax.errorbar(x + (j - 1.5) * 0.15, y, e, ls='none', marker=mk, color=c, ms=5, capsize=2,
                                    label=lab)
                ax.axhline(1., color='#52514e', lw=0.8)
                ax.set_xticks(range(len(SAMPLES)))
                ax.set_xticklabels(list(SAMPLES))
                ax.set_title(f"{ftype}, {m}", fontsize=9)
                ax.grid(alpha=0.25)
        axes[0, 0].set_ylabel('data / FLAMINGO L1_m9')
        axes[1, 0].set_ylabel('data / FLAMINGO L1_m9')
        axes[0, 0].legend(fontsize=7, frameon=False)
        fig.suptitle("Data over simulation (variant per sample as docs/tsz_wide_hole_results.md 7.4: lensfit, LRG 2 and "
                     "BGS cap2e14)", fontsize=9)
        out.append(outs.figure(fig, 'data_over_sim.png'))
        plt.close(fig)
    return out


##################################################################################
# Summary

def md_table(rows: List[Dict], keys: Sequence[str]) -> str:
    f = lambda v: '' if v is None else (v if isinstance(v, str) else f"{v:.4g}")
    return ('| ' + ' | '.join(keys) + ' |\n|' + '---|' * len(keys) + '\n'
            + ''.join('| ' + ' | '.join(f(r.get(k)) for k in keys) + ' |\n' for r in rows))


LIMIT = ("The simulated wide mask (`widemask_*`) models only the cluster holes: it drops 0-7% of the simulated galaxies, "
         "while most of the data's loss at 5-15' (83% of the objects) comes from point-source, extended-source and other "
         "mask holes and the Galactic cut, which no simulated variant models. The kept-against-dropped comparison in the "
         "data is therefore the cleaner test; data over simulation for the wide-kept objects compares them with simulated "
         "samples that do not share most of their selection.")


def write_summary(outs: Outputs, checks: List[Dict], stats: List[Dict], dt: Dict, ratios: List[Dict], figs: List[str],
                  args) -> str:
    now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')
    txt = [f"# The wide-aperture subset test at 1-6' (tsz_wide_subset_check.py, {now})\n",
           "Do the objects kept by the 5-15' stacks (wide-kept) give the same 1-6' tSZ signal as the rest (wide-dropped) "
           "and as the full sample? Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter "
           "(`DSigma_lensing_hole1.96`); maps: the fiducial y map (`nilc-fid`) and the CIB-deprojected y map "
           "(`nilc-cib_b1.6_T24.0`) (the three bands in the tables). Sums over R0 >= 2.875'; jackknife errors on 200 "
           "k-means patches; kept-minus-dropped and kept-over-full from the joint jackknife of the group. No "
           "interpretation here; provisional numbers.\n",
           f"Stack configs: `{args.stack_config_template}`. Tables: `{outs.out_dir}`.\n",
           f"**Known limit.** {LIMIT}\n", "## Checks\n",
           md_table(checks, ['check', 'item', 'status', 'value', 'reference'])]
    if dt['missing']:
        txt += ["\n## Missing (reported, not fatal)\n", ''.join(f"- {m}\n" for m in dt['missing'])]
    txt += ["\n## Objects stacked at 1-6' (fiducial y map's v2-filter filtering; the same for both filters)\n",
            md_table(stats, ['sample', 'selection', 'n_stacked_1-6', 'fraction_of_full', 'z_mean', 'logmstar_mean_valid',
                             'frac_no_mass'])]
    ys = [r for r in dt['sums'] if r['map'] in YMAPS]
    if ys:
        txt += ["\n## Data: sums over R0 >= 2.875' (A: random-s1+s2 of the full sample; B: random-s1 restricted to "
                "wide-kept)\n",
                md_table(ys, ['sample', 'filter', 'map', 'kept', 'kept_err', 'dropped', 'dropped_err', 'full', 'full_err',
                              'kept_minus_dropped', 'kept_minus_dropped_err', 'chi2_kd_6bins', 'pte_kd_6bins',
                              'kept_over_full', 'kept_over_full_err', 'kept_B', 'kept_B_err', 'B_minus_A',
                              'B_minus_A_err'])]
    rr = [r for r in ratios if r['sim'].startswith('FLAMINGO_L1_m9') and r['map'] == 'nilc-fid']
    if rr:
        txt += ["\n## Data over FLAMINGO L1_m9, fiducial y map (all variants: `ratios.csv`)\n",
                md_table(rr, ['sample', 'filter', 'variant', 'lensing_consistent', 'full_1-6_over_mask',
                              'full_1-6_over_mask_err', 'widekept_1-6_A_over_widemask', 'widekept_1-6_A_err',
                              'widekept_1-6_B_over_widemask', 'widekept_1-6_B_err', 'wide_5-15_over_widemask',
                              'wide_5-15_over_widemask_err', 'sim_widemask_over_mask_1-6'])]
    txt += ["\n## Files\n", ''.join(f"- `{p}`\n" for p in outs.written + figs)]
    return outs.text('summary.md', '\n'.join(txt), fig=True)


##################################################################################
# Run

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description='The wide-aperture subset test at 1-6\'.')
    ap.add_argument('--samples', nargs='+', default=list(SAMPLES), choices=list(SAMPLES))
    ap.add_argument('--sims', nargs='+', default=None, help='substrings of simulation labels (default all)')
    ap.add_argument('--stack-config-template', default=STACK_TEMPLATE,
                    help='tsz_stack config per {sample} and {flab} (v2, hole1.96); relative to desi/spec_Y3/')
    ap.add_argument('--out-dir', default=f'{TSZ}/widesel/compare')
    ap.add_argument('--fig-dir', default=os.path.join(FIG_ROOT, datetime.date.today().strftime('%Y-%m/%m-%d')))
    ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--replace', action='store_true', help="replace this script's own existing outputs")
    args = ap.parse_args(argv)
    outs = Outputs(os.path.realpath(args.out_dir), os.path.realpath(args.fig_dir), args.replace)
    names = ['checks.csv', 'checks.md', 'sample_stats.csv', 'sample_stats.md', 'sims_1to6.csv', 'sims_1to6.md',
             'ratios.csv', 'ratios.md', 'data_sums.csv', 'data_sums.md', 'data_profiles.csv', 'data_profiles.md',
             'run.json']
    for n in names:
        outs.path(n)
    outs.path('summary.md', fig=True)
    t0 = time.time()
    sims = sim_tables(args.samples, args.sims)
    checks = known_answer_i(sims) + [c for c in sims['checks'] if c['check'].startswith(('(i)', "(i')"))]
    checks += [c for c in sims['checks'] if c['check'].startswith('(ii)')]
    stats, counts_sel = sample_stats(args.samples)
    dt = data_tables(args.samples, args.stack_config_template, counts_sel)
    checks += dt['checks']
    # the pass/fail table first
    print("\n[checks] known answers and consistency:")
    w = max(len(c['item']) for c in checks)
    for c in checks:
        print(f"  {c['status']:8s} {c['check']:32s} {c['item']:{w}s}  {c['value']}  [{c['reference']}]"
              + (f"  {c['note']}" if c['note'] and c['status'] != 'PASS' else ''))
    n_fail = sum(c['status'] == 'FAIL' for c in checks)
    print(f"[checks] {sum(c['status'] == 'PASS' for c in checks)} pass, {n_fail} fail, "
          f"{sum(c['status'] not in ('PASS', 'FAIL') for c in checks)} missing or skipped")
    for m in dt['missing']:
        print(f"[missing] {m}")
    ratios = ratio_table(args.samples, dt, sims)
    outs.table('checks', checks, 'Known answers and consistency checks (tsz_wide_subset_check.py).')
    outs.table('sample_stats', stats, "Objects the 1-6' stack uses per selection (v2-filter filtering of the fiducial y "
                                      "map, the stack keep rule; the central-hole v2 filter stacks the same objects): "
                                      "counts, redshift, LOGMSTAR (valid: > 0).")
    outs.table('sims_1to6', sims['rows'], "Simulated 1-6' y sums over R0 >= 2.875' of the wide-mask members (weighted "
                                          "mean; error: halo bootstrap, 1000 resamples), with the masked parent's.")
    outs.table('ratios', ratios, "Data over simulation, ratio of sums over R0 >= 2.875': the wide-kept objects at 1-6' "
                                 "(A and B) over widemask_*, next to the existing full-sample 1-6' ratio over mask_* "
                                 "($TSZ/hole/compare/headline.csv) and the 5-15' ratio over widemask_* "
                                 "($TSZ/wide_hole/compare_widemask/headline.csv; CAP for the v2 filter, the central-hole "
                                 "CAP for the central-hole v2 filter). Error: data jackknife and halo bootstrap in "
                                 "quadrature. " + LIMIT)
    if dt['sums']:
        outs.table('data_sums', dt['sums'], "Data, sums over R0 >= 2.875' (unit: y, or micro-K for the bands): A = "
                                            "joint group (random-s1+s2 of the full sample), B = data - random-s1 both "
                                            "wide-kept, B - A from the random-s1 rc file; joint-jackknife errors; chi2 "
                                            "of the six-bin kept-minus-dropped profile with the Hartlap factor.")
        outs.table('data_profiles', dt['profiles'], "Data per bin (R0 >= 2.875'), A and B, jackknife errors.")
    figs = [] if args.no_figures else make_figures(args.samples, dt, ratios, outs)
    run = {'argv': sys.argv, 'samples': args.samples, 'sims': args.sims, 'stack_config_template':
           args.stack_config_template, 'missing': dt['missing'], 'n_fail': n_fail, 'elapsed_s': time.time() - t0,
           'timestamp': datetime.datetime.utcnow().isoformat() + 'Z', 'figures': figs}
    outs.text('run.json', json.dumps(run, indent=1))
    p = write_summary(outs, checks, stats, dt, ratios, figs, args)
    print(f"[done] {len(outs.written)} files; summary {p}; {time.time() - t0:.0f} s")
    return 1 if n_fail else 0


if __name__ == '__main__':
    raise SystemExit(main())
