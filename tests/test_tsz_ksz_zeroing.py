"""Tests of the kSZ velocity-zeroing schemes (desi/spec_Y3/tsz_ksz_zeroing.py) on synthetic inputs: every scheme
against a hand-coded reference, a planted (cap-dependent mean velocity) x (mean temperature) leakage, the shared
bootstrap draws, the difference bootstrap, the recomputed-means bootstrap, the shuffles and the guards.
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_ksz_zeroing.py
"""
import copy
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import tsz_hole_ksz as H  # noqa: E402
import tsz_ksz_zeroing as Z  # noqa: E402

C = 3.e5
RADII = np.array([1.0, 1.625, 2.25, 2.875, 3.5, 4.125])
SCHEMES = [
    {'name': 'catalogue', 'cap': False, 'dz': None, 'ref': 'catalogue', 'sets': 'all'},
    {'name': 'cap', 'cap': True, 'dz': None, 'ref': 'catalogue', 'sets': 'all'},
    {'name': 'cap_dz0.1', 'cap': True, 'dz': 0.1, 'ref': 'catalogue', 'sets': 'all'},
    {'name': 'cap_dz0.05', 'cap': True, 'dz': 0.05, 'ref': 'catalogue', 'sets': 'all'},
    {'name': 'stacked', 'cap': False, 'dz': None, 'ref': 'stacked', 'sets': 'all'},
    {'name': 'stacked_cap', 'cap': True, 'dz': None, 'ref': 'stacked', 'sets': 'all'},
    {'name': 'stacked_cap_dz0.1', 'cap': True, 'dz': 0.1, 'ref': 'stacked', 'sets': 'all'},
    {'name': 'stacked_cap_dz0.05', 'cap': True, 'dz': 0.05, 'ref': 'stacked', 'sets': 'all'},
    {'name': 'subset_mean', 'cap': False, 'dz': None, 'ref': 'subset', 'sets': 'subsets'},
    {'name': 'subset_cap_dz0.1', 'cap': True, 'dz': 0.1, 'ref': 'subset', 'sets': 'subsets'},
    {'name': 'cap_dz0.1_origin0', 'cap': True, 'dz': 0.1, 'origin': 0.0, 'ref': 'catalogue', 'sets': 'all'},
]
CFG = {'schemes': SCHEMES, 'references': ['catalogue', 'subset_mean'],
       'recompute': {'scheme': 'stacked_cap_dz0.1', 'sets': ['full', 'A']},
       'boot_passes': [['full'], ['A', 'B']], 'diagnostic_dz': 0.1, 'outer_r_min': 2.875, 'outer_n_bins': 3,
       'seed': 7, 'boot_batch': 7, 'vshuffle_seed0': 0, 'production': {'tol': 1e-10},
       'conversion': {'T_CMB_K': 2.7255, 'v_los_km_s': 300.0, 'c_km_s': 299792.458}}
SPEC = {'z_lo': 0.11, 'z_hi': 0.43, 'r_V': 0.6}


##################################################################################
# Independent references (loops)

def ref_nsigma(n):
    target = math.erfc(5. / math.sqrt(2.))
    lo, hi = 0., 100.
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if n * math.erfc(mid / math.sqrt(2.)) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ref_mask(fm, fk, keep=None):
    n, nap = fm.shape
    m = [abs(fk[i][nap - 1]) < 1. and (keep is None or bool(keep[i])) for i in range(n)]
    idx = [i for i in range(n) if m[i]]
    ns = ref_nsigma(len(idx))
    out = list(m)
    for j in range(nap):
        mean = sum(fm[i][j] for i in idx) / len(idx)
        sd = math.sqrt(sum((fm[i][j] - mean) ** 2 for i in idx) / len(idx))
        for i in range(n):
            if out[i] and abs(fm[i][j]) > ns * sd:
                out[i] = False
    return np.array(out)


def ref_group(ngc_i, z_i, sch, z_lo, z_hi):
    cap = ('N' if ngc_i else 'S') if sch['cap'] else 'all'
    if sch['dz'] is None:
        return (cap, 0)
    o = z_lo if sch.get('origin') is None else sch['origin']
    n = int(math.ceil((z_hi - o) / sch['dz'] - 1e-9))
    k = int(math.floor((z_i - o) / sch['dz'] + 1e-9))
    return (cap, min(max(k, 0), n - 1))


def ref_profile(fm, vR, ngc, z, keep, mask, sch, z_lo, z_hi):
    """The scheme's profile by loops: group means over the reference rows, then the estimator."""
    n = len(vR)
    if sch['ref'] == 'catalogue':
        ref = [True] * n
    elif sch['ref'] == 'subset':
        ref = [bool(keep[i]) for i in range(n)]
    else:
        ref = [bool(mask[i]) for i in range(n)]
    sums, cnts = {}, {}
    for i in range(n):
        if ref[i]:
            g = ref_group(ngc[i], z[i], sch, z_lo, z_hi)
            sums[g] = sums.get(g, 0.) + vR[i]
            cnts[g] = cnts.get(g, 0) + 1
    idx = [i for i in range(n) if mask[i]]
    v = [-(vR[i] - sums[ref_group(ngc[i], z[i], sch, z_lo, z_hi)] / cnts[ref_group(ngc[i], z[i], sch, z_lo, z_hi)]) / C
         for i in idx]
    vm = sum(v) / len(v)
    sd = math.sqrt(sum((x - vm) ** 2 for x in v) / len(v))
    s2 = sum(x * x for x in v)
    return np.array([sd * sum(v[k] * fm[i][j] for k, i in enumerate(idx)) / s2 for j in range(fm.shape[1])])


##################################################################################
# Synthetic inputs

def synth(n=900, seed=0, prod=True):
    rng = np.random.default_rng(seed)
    ngc = rng.random(n) < 0.6
    z = rng.uniform(0.11, 0.43, n)
    z[:3] = [0.11, 0.21, 0.43]                                   # slice edges and the upper edge
    vR = rng.normal(0., 300., n) + np.where(ngc, 60., -90.) + 200. * (z - 0.25)
    T = rng.normal(0., 1., (n, len(RADII))) + np.where(ngc, 0.3, -0.1)[:, None] + 0.5 * (z - 0.25)[:, None]
    T[rng.choice(n, 3, replace=False), 2] += 30.                  # outliers
    fk = np.zeros((n, len(RADII)))
    fk[rng.choice(n, 15, replace=False), -1] = 1.                 # point sources
    keeps = {'A': rng.random(n) < 0.4, 'B': rng.random(n) < 0.5}
    inp = {'vR': vR, 'z': z, 'ngc': ngc, 'filtmap': T, 'filtmask': fk, 'radii': RADII, 'keeps': keeps,
           'production_radii': RADII, 'production_cov': None, 'drivers': {}}
    if prod:
        m = ref_mask(T, fk)
        inp['production_profile'] = ref_profile(T, vR, ngc, z, None, m, SCHEMES[0], SPEC['z_lo'], SPEC['z_hi'])
    return inp


def run(inp, cfg=CFG, spec=SPEC, n_boot=40, n_shuffle=12, nproc=1):
    return Z.analyse(copy.deepcopy(cfg), 'SYN', dict(spec), inp, n_boot, n_shuffle, nproc)


@pytest.fixture(scope='module')
def res_syn():
    inp = synth()
    return inp, run(inp)


##################################################################################
# Tests

def test_slices_and_groups():
    idx, n = Z.slice_index(np.array([0.01, 0.1099999, 0.11, 0.41, 0.5]), 0.1, 0.01, 0.5)
    assert n == 5 and idx.tolist() == [0, 0, 1, 4, 4]
    lab, desc = Z.group_labels(np.array([True, False]), np.array([0.2, 0.2]),
                               {'cap': True, 'dz': 0.1}, 0.01, 0.5)
    assert len(desc) == 10 and lab.tolist() == [1, 6] and desc[1][0] == 'NGC' and desc[6][0] == 'SGC'
    lab, desc = Z.group_labels(np.array([True, False]), np.array([0.2, 0.2]), {'cap': True, 'dz': None}, 0.01, 0.5)
    assert lab.tolist() == [0, 1] and [d[0] for d in desc] == ['NGC', 'SGC']


def test_every_scheme_against_reference(res_syn):
    inp, res = res_syn
    for s, st in res['sets'].items():
        keep = None if s == 'full' else inp['keeps'][s]
        m = ref_mask(inp['filtmap'], inp['filtmask'], keep)
        assert np.array_equal(m, st['mask'])
        for sch in SCHEMES:
            if sch['sets'] == 'subsets' and s == 'full':
                assert sch['name'] not in st['profile']
                continue
            ref = ref_profile(inp['filtmap'], inp['vR'], inp['ngc'], inp['z'], keep, m, sch, SPEC['z_lo'], SPEC['z_hi'])
            np.testing.assert_allclose(st['profile'][sch['name']], ref, rtol=1e-11, atol=0)


def test_planted_leakage_biases_catalogue_not_cap():
    """Cap-dependent mean velocity and mean temperature: biased under catalogue, exact under cap."""
    n_cap = {True: 1200, False: 600}
    rng = np.random.default_rng(3)
    ngc = np.concatenate([np.ones(n_cap[True], bool), np.zeros(n_cap[False], bool)])
    vt = np.concatenate([np.repeat(rng.uniform(50, 400, n_cap[c] // 2), 2) * np.tile([1., -1.], n_cap[c] // 2)
                         for c in (True, False)])               # zero mean in each cap, exactly
    vR = vt + np.where(ngc, 120., -150.)                         # the reconstruction's cap offsets
    signal = (-vt / C)[:, None] / 1e-3 * np.linspace(1., 0.5, len(RADII))[None, :]
    Tbar = np.where(ngc, 0.4, -0.2)[:, None]                     # cap-dependent mean filtered temperature
    T = 1e-3 * signal + Tbar
    z = rng.uniform(0.11, 0.43, len(vR))
    fk = np.zeros_like(T)
    inp = {'vR': vR, 'z': z, 'ngc': ngc, 'filtmap': T, 'filtmask': fk, 'radii': RADII, 'keeps': {},
           'production_radii': RADII, 'production_cov': None, 'drivers': {}}
    import tsz_ksz_joint_resampling as J
    inp['production_profile'] = J.ksz_estimator(T, -(vR - vR.mean()) / C)
    cfg = dict(CFG, recompute={}, boot_passes=[['full']])
    res = run(inp, cfg=cfg, n_boot=20, n_shuffle=0)
    st = res['sets']['full']
    assert st['mask'].all()
    truth = J.ksz_estimator(1e-3 * signal, -vt / C)              # the signal alone, true velocities
    np.testing.assert_allclose(st['profile']['cap'], truth, rtol=1e-12)
    np.testing.assert_allclose(st['profile']['stacked_cap'], truth, rtol=1e-12)
    bias = st['profile']['catalogue'] / truth - 1.
    assert np.all(np.abs(bias) > 0.1)
    # the leakage term (mean v x mean T, summed over the caps) accounts for the bias with the normalisation term
    lk = next(r for r in res['tables']['leakage'] if r['scheme'] == 'cap')
    assert lk['identity_max_rel'] < 1e-12
    np.testing.assert_allclose(lk['leak_outer6_pred_uK'] + lk['norm_outer6_uK'], lk['diff_outer6_measured_uK'],
                               rtol=1e-10)
    # hand calculation of the leak: norm_0 (1/c) sum_cap delta_cap N_cap Tbar_cap, outer three bins
    v0 = -(vR - vR.mean()) / C
    norm0 = np.std(v0) / np.sum(v0 ** 2)
    L = sum((vR[s].mean() - vR.mean()) * s.sum() * T[s].mean(axis=0) for s in (ngc, ~ngc)) / C
    np.testing.assert_allclose(lk['leak_outer6_pred_uK'], norm0 * L[3:].sum(), rtol=1e-10)


def test_shared_draws_and_passes(res_syn):
    inp, res = res_syn
    # a duplicate scheme has bootstrap samples identical to its twin: the difference has zero error
    cfg = copy.deepcopy(CFG)
    cfg['schemes'] = SCHEMES + [dict(SCHEMES[2], name='cap_dz0.1_copy')]
    cfg['boot_passes'] = [['full', 'A', 'B']]
    r2 = run(inp, cfg=cfg)
    for s in r2['sets']:
        np.testing.assert_allclose(r2['boot'][s]['cap_dz0.1_copy'], r2['boot'][s]['cap_dz0.1'], rtol=1e-12, atol=0)
        row = next(r for r in r2['tables']['summary'] if r['set'] == s and r['scheme'] == 'cap_dz0.1_copy')
        d = r2['boot'][s]['cap_dz0.1_copy'] - r2['boot'][s]['cap_dz0.1']
        assert np.max(np.abs(d)) < 1e-12 * row['ksz_sum_outer6_err_boot_uK']     # BLAS rounding only
        # passes do not change the draws (one pass here, two in res)
        for k in res['boot'][s]:
            np.testing.assert_allclose(r2['boot'][s][k], res['boot'][s][k], rtol=1e-10, atol=1e-14)
    # resample b by hand: tsz_hole_ksz's draws over the union, multiplicity-weighted estimator
    union = np.zeros(len(inp['vR']), bool)
    for st in res['sets'].values():
        union |= st['mask']
    U = np.flatnonzero(union)
    st = res['sets']['A']
    for b in (0, 5, 39):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(CFG['seed'], spawn_key=(b,))))
        cnt = np.bincount(rng.integers(0, len(U), size=len(U)), minlength=len(U))
        c = np.zeros(len(inp['vR']))
        c[U] = cnt
        for k in ('catalogue', 'cap_dz0.05', 'subset_mean', 'stacked_cap'):
            v = np.zeros(len(inp['vR']))
            v[st['mask']] = -(st['vel'][k]['vRz']) / C               # the stacked objects' velocities
            w = c * st['mask']
            n, s1, s2 = w.sum(), (w * v).sum(), (w * v * v).sum()
            p = np.sqrt(s2 / n - (s1 / n) ** 2) * ((w * v) @ inp['filtmap']) / s2
            np.testing.assert_allclose(res['boot']['A'][k][b], p, rtol=1e-10)


def test_difference_bootstrap(res_syn):
    inp, res = res_syn
    o6 = (RADII >= 2.875).astype(float)
    for s in res['sets']:
        for k in ('cap', 'stacked_cap_dz0.1'):
            row = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == k)
            d = (res['boot'][s][k] - res['boot'][s]['catalogue']) @ o6
            assert row['diff_outer6_vs_catalogue_err_boot_uK'] == pytest.approx(np.std(d, ddof=1), rel=1e-12)
            assert row['diff_outer6_vs_catalogue_signif'] == pytest.approx(
                o6 @ (res['sets'][s]['profile'][k] - res['sets'][s]['profile']['catalogue']) / np.std(d, ddof=1))
            # shared draws: the difference's error is below the quadrature sum of the two errors
            e1 = np.std(res['boot'][s][k] @ o6, ddof=1)
            e0 = np.std(res['boot'][s]['catalogue'] @ o6, ddof=1)
            assert np.std(d, ddof=1) < np.hypot(e1, e0)
        if s != 'full':
            row = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == 'catalogue')
            d = (res['boot'][s]['catalogue'] - res['boot'][s]['subset_mean']) @ o6
            assert row['diff_outer6_vs_subset_mean_err_boot_uK'] == pytest.approx(np.std(d, ddof=1), rel=1e-12)


def test_recomputed_means_bootstrap(res_syn):
    inp, res = res_syn
    union = np.zeros(len(inp['vR']), bool)
    for st in res['sets'].values():
        union |= st['mask']
    U = np.flatnonzero(union)
    mu = inp['vR'].mean()
    for s in ('full', 'A'):
        st = res['sets'][s]
        lab = np.full(len(inp['vR']), -1)
        lab[st['mask']] = st['vel']['stacked_cap_dz0.1']['labels']
        for b in (0, 17):
            rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(CFG['seed'], spawn_key=(b,))))
            cnt = np.bincount(rng.integers(0, len(U), size=len(U)), minlength=len(U))
            c = np.zeros(len(inp['vR']))
            c[U] = cnt
            w = c * st['mask']
            v0 = -(inp['vR'] - mu) / C
            v = v0.copy()
            for g in np.unique(lab[st['mask']]):
                s_g = (lab == g) & st['mask']
                if w[s_g].sum() > 0:
                    v[s_g] -= (w[s_g] * v0[s_g]).sum() / w[s_g].sum()
            n, s1, s2 = w.sum(), (w * v).sum(), (w * v * v).sum()
            assert abs(s1) < 1e-12 * np.sqrt(s2 * n)
            p = np.sqrt(s2 / n - (s1 / n) ** 2) * ((w * v) @ inp['filtmap']) / s2
            np.testing.assert_allclose(res['rec_boot'][s][b], p, rtol=1e-10)
    rows = res['tables']['recompute']
    assert {r['set'] for r in rows} == {'full', 'A'}


def test_shuffles_match_thumbstack_vshuffle(res_syn):
    inp, res = res_syn
    for s in ('full', 'B'):
        st = res['sets'][s]
        for k in ('catalogue', 'cap_dz0.1'):
            ref = H.vshuffle(st['T'], st['v'][k], [0.], 12, 0)[0]
            np.testing.assert_allclose(res['shuffle'][s][k], ref, rtol=1e-12)
        # a stacked_* scheme has zero mean velocity over the stacked objects: the expected shuffle mean is zero
        row = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == 'stacked')
        assert abs(row['shuffle_mean_outer6_pred_uK']) < 1e-12


def test_shuffle_expectation():
    """The expected shuffle mean norm n vbar Tbar against many permutations (catalogue scheme of a subset)."""
    inp = synth(n=500, seed=4)
    cfg = dict(CFG, recompute={}, boot_passes=[['full', 'A', 'B']])
    res = run(inp, cfg=cfg, n_boot=10, n_shuffle=400)
    for s in ('A', 'B'):
        row = next(r for r in res['tables']['summary'] if r['set'] == s and r['scheme'] == 'catalogue')
        assert abs(row['shuffle_mean_outer6_uK'] - row['shuffle_mean_outer6_pred_uK']) < \
            4 * row['shuffle_mean_outer6_err_uK']
        assert row['shuffle_mean_vs_pred_pte'] > 1e-3
        # by hand: the expectation norm n vbar Tbar, every bin
        st = res['sets'][s]
        v = st['v']['catalogue']
        pred = np.std(v) / np.sum(v ** 2) * len(v) * v.mean() * st['T'].mean(axis=0)
        assert row['shuffle_mean_outer6_pred_uK'] == pytest.approx(pred[3:].sum(), rel=1e-12)


def test_guards():
    inp = synth(n=400, seed=1)
    bad = dict(inp, production_profile=inp['production_profile'] * (1 + 1e-8))
    with pytest.raises(RuntimeError, match='production'):
        run(bad, n_boot=5, n_shuffle=0)
    with pytest.raises(RuntimeError, match='cap means'):
        run(inp, spec=dict(SPEC, expect_cap_zeroed=True), n_boot=5, n_shuffle=0)
    # a catalogue zeroed per cap passes the same check
    vR = inp['vR'].copy()
    for s in (inp['ngc'], ~inp['ngc']):
        vR[s] -= vR[s].mean()
    ok = synth(n=400, seed=1, prod=False)
    ok['vR'] = vR
    m = ref_mask(ok['filtmap'], ok['filtmask'])
    ok['production_profile'] = ref_profile(ok['filtmap'], vR, ok['ngc'], ok['z'], None, m, SCHEMES[0],
                                           SPEC['z_lo'], SPEC['z_hi'])
    r = run(ok, spec=dict(SPEC, expect_cap_zeroed=True), n_boot=5, n_shuffle=0)
    assert max(abs(x) for x in r['checks']['cap_means_catalogue_km_s'].values()) < 1e-9
    # a driver profile that disagrees stops the run
    drv = dict(inp, drivers={('A', 'subset_mean'): ('x', np.ones(len(RADII)))})
    with pytest.raises(RuntimeError, match='differs from x'):
        run(drv, n_boot=5, n_shuffle=0)
    with pytest.raises(ValueError, match='stacked'):
        run(inp, cfg=dict(CFG, recompute={'scheme': 'cap', 'sets': ['full']}), n_boot=5, n_shuffle=0)


def test_verify_caps(tmp_path):
    rng = np.random.default_rng(2)
    n = 50
    pos = {'ra': rng.uniform(0, 360, n), 'dec': rng.uniform(-10, 10, n), 'z': rng.uniform(0.1, 0.4, n)}
    ngc = rng.random(n) < 0.5
    import pandas as pd
    df = pd.DataFrame({'RA': pos['ra'], 'DEC': pos['dec'], 'Z': pos['z'],
                       'GC': np.where(ngc, "b'NGC'", "b'SGC'")}).sample(frac=1., random_state=1)
    p = str(tmp_path / 'ref.csv')
    df.to_csv(p, index=False, float_format='%.17g')
    rec = Z.verify_caps(ngc, pos, p)
    assert rec['n_matched'] == n and rec['n_disagree'] == 0
    with pytest.raises(ValueError):
        Z.verify_caps(~ngc, pos, p)


def test_outputs_written(tmp_path, res_syn):
    inp, res = res_syn
    cfg = dict(CFG, output={'root': str(tmp_path), 'dir': '{tsz_root}/kz', 'figure_copy_dir': str(tmp_path / 'copy')},
               seed=7)
    w = Z.write_outputs(cfg, res)
    assert os.path.isfile(tmp_path / 'kz' / 'SYN' / 'summary.csv')
    assert os.path.isfile(tmp_path / 'kz' / 'README.md')
    assert os.path.isfile(tmp_path / 'copy' / 'ksz_zeroing_SYN_profiles.png')
    with np.load(tmp_path / 'kz' / 'SYN' / 'ksz_zeroing.npz') as f:
        assert f['profile_uK'].shape == (3, len(SCHEMES), len(RADII))
        j = list(f['scheme_labels']).index('subset_mean')
        assert not f['applicable'][0, j] and f['applicable'][1, j]
    assert all(os.path.isfile(x) for x in w)


def test_exact_ints_and_z_range(tmp_path):
    rows = Z.exact_ints([{'n_ref_rows': 1081136, 'n': np.int64(2224546), 'x': 0.5, 'b': True, 's': 'a'}])
    assert rows[0]['n_ref_rows'] == '1081136' and rows[0]['n'] == '2224546' and rows[0]['x'] == 0.5
    from tsz_pilot_summary import write_table
    write_table(rows, str(tmp_path / 't'), str(tmp_path))
    assert '1081136' in open(tmp_path / 't.csv').read()
    inp = synth(n=300, seed=5)
    inp['z'][0] = 0.5                                             # outside z_hi = 0.43
    with pytest.raises(ValueError, match='outside'):
        run(inp, n_boot=5, n_shuffle=0)
