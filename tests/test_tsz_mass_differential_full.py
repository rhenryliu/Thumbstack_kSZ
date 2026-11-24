"""Tests of desi/spec_Y3/tsz_mass_differential_full.py (the full mode of the mass-differential test): the full-covariance
fits against brute-force references and against tsz_mass_differential.fit_mass_model, the effective variance, the
decomposition of the band offsets, the verdict functions, the ordering of the per-radius vectors, the lensing reader
(joint covariance, Hartlap), injection tests end to end on synthetic joint-group files and a synthetic simulation
summary (an injected offset, a multiplicative trend and a dust-like band offset recovered and told apart), missing
inputs reported, and the dispatch that leaves the quick mode alone.

Synthetic inputs only (pytest tmp_path); the passbands of the three-band fit are read from CFS as in
tsz_hole_compare. Run in rhliu_tSZ from the repository root:
    OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_tsz_mass_differential_full.py -q
"""
import copy
import csv
import json
import os
import sys

import numpy as np
import pytest
import yaml
from scipy import optimize

HERE = os.path.dirname(__file__)
SPEC = os.path.join(HERE, '..', 'desi', 'spec_Y3')
sys.path.insert(0, SPEC)
import tsz_mass_differential as Q  # noqa: E402
import tsz_mass_differential_full as F  # noqa: E402
import tsz_joint_io as tj  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402
import tsz_sed  # noqa: E402

CONFIG = os.path.join(SPEC, 'configs', 'tsz', 'mass_differential_full.yaml')
QUICK = os.path.join(SPEC, 'configs', 'tsz', 'mass_differential_quick.yaml')
R_GRID = np.array([1.0, 1.625, 2.25, 2.875, 3.5, 4.125, 4.75, 5.375, 6.0])
OUTER = np.flatnonzero(R_GRID >= 2.875 - 1e-9)


def _spd(rng, n, scale):
    A = rng.normal(size=(n, n))
    return (A @ A.T / n + np.eye(n)) * scale


##################################################################################
# Fit core

def _brute(d, P, m, X, Cd, Cm, x0):
    """Explicit chi2 with an explicit inverse, minimised by Nelder-Mead then BFGS from x0 (independent code)."""
    S = P @ Cm @ P.T

    def chi2(th):
        r = d - th[0] * (P @ m) + X @ th[1:]
        return float(r @ np.linalg.inv(Cd + th[0] ** 2 * S) @ r)
    r1 = optimize.minimize(chi2, x0, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14,
                                                                    'maxiter': 200000, 'maxfev': 400000})
    r2 = optimize.minimize(chi2, r1.x, method='BFGS', options={'gtol': 1e-12})
    return (r2.x, r2.fun) if r2.fun < r1.fun else (r1.x, r1.fun)


@pytest.mark.parametrize('kind', ['bands', 'radial'])
def test_fit_linear_effvar_against_brute_force(kind):
    rng = np.random.default_rng(3)
    K = 4
    m = np.array([1., 1.6, 2.5, 4.]) * 1e-7
    if kind == 'bands':
        a = np.array([-4.0e6, -2.6e6, 0.3e6])
        P = np.kron(a[:, None], np.eye(K))
        X = np.kron(np.eye(3), np.ones((K, 1)))
        Cd = _spd(rng, 3 * K, 0.04)
        truth = np.array([0.8, 0.2, -0.1, 0.5])
    else:
        P = np.kron(np.ones((3, 1)), np.eye(K)) / 3.
        X = np.kron(np.eye(3), np.ones((K, 1)))
        Cd = _spd(rng, 3 * K, 1e-17)
        truth = np.array([0.85, 1e-8, 0.8e-8, 0.5e-8])
    Cm = _spd(rng, K, 1e-17)
    d = truth[0] * (P @ m) - X @ truth[1:] + rng.multivariate_normal(np.zeros(3 * K), Cd)
    f = F.fit_linear_effvar(d, P, m, X, Cd, Cm)
    # brute force in rescaled units
    s = np.sqrt(np.mean(np.diag(Cd)))
    xb, c2b = _brute(d / s, P, m / s, X, Cd / s ** 2, Cm / s ** 2, f['theta'] * np.r_[1., np.ones(3) / s] * 1.05)
    assert f['chi2'] == pytest.approx(c2b, rel=1e-7, abs=1e-9)
    np.testing.assert_allclose(f['theta'], xb * np.r_[1., np.ones(3) * s], rtol=1e-5,
                               atol=1e-6 * np.max(np.abs(f['theta'])))
    # the chi2 is the effective-variance one, recomputed independently
    a_ = f['alpha']
    r = d - a_ * (P @ m) + X @ f['c']
    assert f['chi2'] == pytest.approx(float(r @ np.linalg.solve(Cd + a_ ** 2 * P @ Cm @ P.T, r)), rel=1e-9)
    assert f['dof'] == 3 * K - 4 and f['cond_data'] == pytest.approx(np.linalg.cond(Cd))
    assert f['method'] == 'effvar' and np.all(f['c_err'] > 0)


def test_lin_model_equals_fit_mass_model():
    """M0 and M1 through the profiled fit equal tsz_mass_differential.fit_mass_model (Nelder-Mead) with full
    covariances, errors included (both 2 H^-1)."""
    rng = np.random.default_rng(1)
    for K in (3, 6):
        m = np.linspace(1, 5, K) * 1e-7
        Cd, Cm = _spd(rng, K, 1e-16), _spd(rng, K, 1e-17)
        d = 0.8 * m - 1e-7 + rng.multivariate_normal(np.zeros(K), Cd)
        for M in ('M0', 'M1'):
            a, b = Q.fit_mass_model(d, m, Cd, M, sim_cov=Cm), F.lin_model(d, m, Cd, Cm, M, 1e5)
            for k in ('alpha', 'alpha_err', 'chi2') + (('c', 'c_err', 'corr') if M == 'M1' else ()):
                assert b[k] == pytest.approx(a[k], rel=1e-5, abs=1e-12), (K, M, k)


def test_effvar_reduces_to_linear_and_refuses_bad_cond():
    rng = np.random.default_rng(2)
    K = 5
    m = np.linspace(1, 3, K)
    Cd = _spd(rng, K, 0.01)
    d = 0.9 * m - 0.3 + rng.multivariate_normal(np.zeros(K), Cd)
    lin = Q.fit_linear(d, np.column_stack([m, -np.ones(K)]), Cd)
    f0 = F.fit_linear_effvar(d, np.eye(K), m, np.ones((K, 1)), Cd, np.zeros((K, K)))
    assert f0['method'] == 'linear'
    np.testing.assert_allclose(f0['theta'], lin['p'], rtol=1e-12)
    np.testing.assert_allclose(f0['cov'], lin['cov'], rtol=1e-10)
    # a tiny simulated covariance moves nothing
    f1 = F.fit_linear_effvar(d, np.eye(K), m, np.ones((K, 1)), Cd, 1e-12 * np.eye(K))
    np.testing.assert_allclose(f1['theta'], lin['p'], rtol=1e-6)
    # a large one inflates the errors as alpha^2 sigma_sim^2 in quadrature (one point per bin: exact for M0 at the
    # true alpha with noiseless data)
    dd = 0.9 * m
    s2 = 0.04
    f2 = F.lin_model(dd, m, 0.01 * np.eye(K), s2 * np.eye(K), 'M0', 1e5)
    assert f2['alpha'] == pytest.approx(0.9, rel=1e-8) and f2['chi2'] == pytest.approx(0., abs=1e-12)
    # ill-conditioned data covariance: refused
    bad = np.ones((K, K)) + 1e-9 * np.eye(K)
    fb = F.fit_sums(d, m, bad, None, 10., 1e5)
    assert np.isnan(fb['M1']['alpha']) and 'refused' in fb['M1']['flag'] and fb['cond_data'] > 1e5


def test_fit_sums_m2_against_brute_force():
    rng = np.random.default_rng(4)
    K = 6
    m = np.array([1., 1.4, 2., 2.8, 4., 6.])
    piv = np.exp(np.mean(np.log(m)))
    Cd, Cm = _spd(rng, K, 1e-3), _spd(rng, K, 1e-4)
    d = 0.8 * piv * (m / piv) ** 1.7 + rng.multivariate_normal(np.zeros(K), Cd)
    f = F.fit_sums(d, m, Cd, Cm, 10., 1e5)['M2']

    def chi2(th):
        pred = th[0] * piv * (m / piv) ** th[1]
        g = th[0] * th[1] * (m / piv) ** (th[1] - 1.)
        r = d - pred
        return float(r @ np.linalg.inv(Cd + g[:, None] * Cm * g[None, :]) @ r)
    best = min((optimize.minimize(chi2, x0, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14,
                                                                          'maxiter': 100000})
                for x0 in ([0.5, 1.], [1., 2.], [0.8, 1.5])), key=lambda r: r.fun)
    assert f['chi2'] == pytest.approx(best.fun, rel=1e-6, abs=1e-9)
    assert f['alpha'] == pytest.approx(best.x[0], rel=1e-4) and f['gamma'] == pytest.approx(best.x[1], rel=1e-4)


##################################################################################
# Decomposition and verdicts

def _ag():
    hc = HC.load_config(os.path.join(SPEC, 'configs', 'tsz', 'hole_compare.yaml'))
    ctx = HC.sed_context(hc)
    a = tsz_sed.band_coefficients(ctx['bands'], 1., 20., ctx['const'], ctx['conv'], ctx['nu_ref'])[0]
    g = tsz_sed.band_coefficients(ctx['bands'], 1.6, 20., ctx['const'], ctx['conv'], ctx['nu_ref'])[1]
    return a, g


def test_decompose_offsets_recovers_and_tells_apart():
    a, g = _ag()
    crit = yaml.safe_load(open(CONFIG))['verdicts']
    cov = np.diag([0.02, 0.02, 0.05]) ** 2
    # exact mixture: recovered, chi2 0
    c = a * 2e-8 - g * 0.3
    dec = F.decompose_offsets(c, cov, a, g)
    assert dec['c_y'] == pytest.approx(2e-8, rel=1e-8) and dec['D'] == pytest.approx(0.3, rel=1e-8)
    assert dec['chi2'] == pytest.approx(0., abs=1e-10) and dec['dof'] == 1
    # brute force: GLS by explicit normal equations
    A = np.column_stack([a, -g])
    W = np.linalg.inv(cov)
    p = np.linalg.solve(A.T @ W @ A, A.T @ W @ c)
    np.testing.assert_allclose([dec['c_y'], dec['D']], p, rtol=1e-10)
    np.testing.assert_allclose([dec['c_y_err'], dec['D_err']], np.sqrt(np.diag(np.linalg.inv(A.T @ W @ A))),
                               rtol=1e-8)
    # tSZ-like offsets
    t = F.decompose_offsets(a * 5e-8, cov, a, g)
    assert t['dchi2_tsz_only'] == pytest.approx(0., abs=1e-8) and t['dchi2_dust_only'] > 25
    assert F.spectrum_verdict(t, crit) == 'tSZ-like'
    # dust-like offsets (dust added to the data: c_b = -g_b D, D > 0)
    u = F.decompose_offsets(-g * 0.5, cov, a, g)
    assert u['dchi2_dust_only'] == pytest.approx(0., abs=1e-8) and u['dchi2_tsz_only'] > 25 and u['D'] > 0
    assert F.spectrum_verdict(u, crit) == 'dust-like'
    # no offset at all
    z = F.decompose_offsets(np.array([0.001, -0.002, 0.003]), cov, a, g)
    assert F.spectrum_verdict(z, crit) == 'none'


def test_verdict_functions():
    crit = yaml.safe_load(open(CONFIG))['verdicts']
    assert F.snr_verdict(3.1, 1., crit) == 'yes' and F.snr_verdict(-3.1, 1., crit) == 'negative'
    assert F.snr_verdict(1.9, 1., crit) == 'no' and F.snr_verdict(2.5, 1., crit) == 'marginal'
    assert F.snr_verdict(np.nan, 1., crit) == 'undetermined'
    assert F.trend_verdict(5., crit) == 'multiplicative' and F.trend_verdict(-5., crit) == 'offset'
    assert F.trend_verdict(1., crit) == 'no preference' and F.trend_verdict(np.nan, crit) == 'not computed'
    assert F.nsigma_verdict(2.5, 1., 2., 'yes', 'grows') == 'yes'
    assert F.nsigma_verdict(-2.5, 1., 2., 'yes', 'grows') == 'grows'
    rows = [{'variant': 'lensfit', 'y_fid_c_over_full': 1.0, 'y_fid_c_over_full_err': 0.1},
            {'variant': 'centrals', 'y_fid_c_over_full': 0.4, 'y_fid_c_over_full_err': 0.1}]
    F.centrals_verdicts(rows, crit)
    assert rows[1]['offset_shrinks_for_centrals'] == 'yes'
    assert rows[1]['centrals_dc_over_full'] == pytest.approx(-0.6)


##################################################################################
# Synthetic inputs

BANDS = ['sf-actplanck-night-f090-srcfree-coadd-cb1.6-t8400-11400',
         'sf-actplanck-night-f150-srcfree-coadd-cb1.6-t8400-11400',
         'sf-actplanck-night-f220-srcfree-coadd-cb1.6-t8400-11400']
MAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0'] + BANDS
THIRDS = ['mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3']
SIX = ['mstar-pct0-20', 'mstar-pct20-40', 'mstar-pct40-60', 'mstar-pct60-80', 'mstar-pct80-90', 'mstar-pct90-100']
SIM_GROUPS = ['full'] + THIRDS + ['pct0-20', 'pct20-40', 'pct40-60', 'pct60-80', 'pct80-90', 'pct90-100']


def sim_profile(K):
    """Simulated y per mass bin and radius (K, 9): increasing with mass, falling with radius."""
    amp = np.geomspace(1., 6., K) * 1e-8
    return amp[:, None] * (2. / R_GRID[None, :]) ** 1.5


def write_group(path, prof, sigma, P=200, seed=0, full=None, radii=R_GRID, filterType='DSigma_lensing', r_hole=None):
    """A joint-group file that load_tsz_group(check=True) accepts: profile = prof exactly, jackknife samples
    profile + delta / sqrt(P - 1) with delta ~ N(0, sigma^2) (so cov_jk ~ diag sigma^2), bootstrap = cov_jk."""
    rng = np.random.default_rng(seed)
    S, K, n = prof.shape
    delta = rng.normal(size=(P, S, K, n)) * sigma
    delta -= delta.mean(axis=0)
    jk = prof[None] + delta / np.sqrt(P - 1.)
    cj = tj.jackknife_covariance(jk)
    fullp = prof.mean(axis=0) if full is None else full
    fdelta = rng.normal(size=(P, K, n)) * sigma.mean(axis=0)
    fdelta -= fdelta.mean(axis=0)
    fjk = fullp[None] + fdelta / np.sqrt(P - 1.)
    meta = {'n_patch': P, 'n_boot': 1000, 'group': 'g'}
    np.savez(path, profile=prof, profile_data=prof.copy(), jk_samples=jk, cov_jk=cj, cov_boot=cj.copy(),
             jk_patch_ids=np.arange(P), jk_centres=rng.normal(size=(P, 3)), random_profile=np.zeros((K, n)),
             random_jk_samples=np.zeros((P, K, n)), random_cov_jk=np.zeros((K * n,) * 2),
             random_cov_boot=np.zeros((K * n,) * 2), full_profile=fullp, full_profile_data=fullp.copy(),
             full_jk_samples=fjk, full_cov_boot=tj.jackknife_covariance(fjk),
             full_cov_boot_cross=np.zeros((S * K * n, K * n)), counts=np.ones((S, K)), meta=json.dumps(meta),
             selections=np.array(SEL_OF[S]), map_tags=np.array(MAPS), RApArcmin=radii, filterType=filterType,
             **({} if r_hole is None else {'r_hole_arcmin': np.array(r_hole)}))
    return path


SEL_OF = {3: THIRDS, 6: SIX}


def write_sims(sdir, target='SYN', sims=('SIMA_1',), variants=('lensfit', 'centrals', 'hod_fit'), nb=400, seed=1):
    """A summary_<target>.npz with the keys tsz_hole_compare.load_sim_summary and the full mode read, and its sums
    csv; variant 'centrals' has 0.7 times the y of 'lensfit'."""
    rng = np.random.default_rng(seed)
    nS, nV, nG, nF = len(sims), len(variants), len(SIM_GROUPS), 1
    y = np.zeros((nS, nV, nG, nF, 9))
    for g, name in enumerate(SIM_GROUPS):
        K = 3 if name.startswith('mstar') else 6
        if name == 'full':
            y[:, :, g, 0] = sim_profile(6).mean(axis=0)
        elif name.startswith('mstar'):
            y[:, :, g, 0] = sim_profile(3)[int(name[9])]
        else:
            y[:, :, g, 0] = sim_profile(6)[SIM_GROUPS.index(name) - 4]
    for iv, v in enumerate(variants):
        y[:, iv] *= {'centrals': 0.7}.get(v, 1.)
    tau = y * 1e3
    ds = y[:, :, :, 0, :] * 1e8
    rel = 0.002
    yb = (y[:, :, :, None] * (1. + rel * rng.normal(size=(nS, nV, nG, nb, nF, 9)))).astype(np.float32)
    tb = (tau[:, :, :, None] * (1. + rel * rng.normal(size=(nS, nV, nG, nb, nF, 9)))).astype(np.float32)
    db = (ds[:, :, :, None] * (1. + rel * rng.normal(size=(nS, nV, nG, nb, 9)))).astype(np.float32)
    o = OUTER
    np.savez(os.path.join(sdir, f'summary_{target}.npz'), y=y, tau=tau, y_boot=yb, tau_boot=tb, ds=ds, ds_boot=db,
             y_sum=y[..., o].sum(-1), y_sum_boot=yb[..., o].astype(float).sum(-1), tau_sum=tau[..., o].sum(-1),
             tau_sum_boot=tb[..., o].astype(float).sum(-1), ds_sum=ds[..., o].sum(-1),
             ds_sum_boot=db[..., o].astype(float).sum(-1), n=np.full((nS, nV, nG), 1000),
             sims=np.array(sims), variants=np.array(variants), groups=np.array(SIM_GROUPS), filters=np.array(['v2']),
             R_arcmin=R_GRID, sum_mask_R0_min=np.array(2.875))
    with open(os.path.join(sdir, f'summary_{target}_sums.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, ['target', 'sim', 'variant', 'sample', 'calibrated', 'status'])
        w.writeheader()
        for s in sims:
            for v in variants:
                w.writerow({'target': target, 'sim': s, 'variant': v, 'sample': '', 'calibrated': 'True',
                            'status': 'ok'})


def make_cfg(tmp, groups, scenario_ksz=None):
    """The real config with the synthetic sample SYN: joint groups through a patched load_group, the synthetic
    simulation summary, no lensing, the kSZ files under tmp."""
    cfg = F.load_config(CONFIG)
    cfg = copy.deepcopy(cfg)
    cfg['samples'] = ['SYN']
    cfg['filters'] = [cfg['filters'][0]]
    cfg['output'].update(out_dir=str(tmp / 'out'), figure_copy_dir=None)
    cfg['_hc']['sims']['sample_target'] = {'SYN': 'SYN'}
    cfg['sim_summary_dir'] = str(tmp / 'sims')
    cfg['ksz']['file'] = str(tmp / 'ksz' / '{sample}' / '{filter}' / 'ksz_hole.npz')
    cfg['lensing']['lens_cat'] = {}
    cfg['quick_check']['quick_dir'] = str(tmp / 'noquick')
    cfg['lensing']['conversion_check']['samples'] = []
    cfg['_groups'] = groups
    return cfg


@pytest.fixture
def patched(monkeypatch):
    def load_group(cfg, sample, filt, binning, missing):
        p = cfg['_groups'].get(binning)
        if p is None:
            missing.append(f"{sample}/{filt['name']}/{binning}: tSZ joint group missing")
            return None
        return tj.load_tsz_group(p)
    monkeypatch.setattr(F, 'load_group', load_group)
    monkeypatch.setattr(HC, 'six_band_params', lambda cfg, s: (1.6, 20.))
    F._SIM_CACHE.clear()
    yield
    F._SIM_CACHE.clear()


def scenario_profiles(K, a, g, alpha=0.8, c_y=0., gamma=1., D=0., c_y_in_ymaps=True):
    """Data profiles (S=K, maps, 9) built from the simulated ones: y = alpha y_sim (or alpha piv (y_sim/piv)^gamma per
    bin) - c_y spread evenly over the six outer bins; bands = a_b y_true + g_b D spread over the outer bins (dust added)."""
    ys = sim_profile(K)
    if gamma != 1.:
        # per-bin power law about the geometric mean of each bin's simulated values
        piv = np.exp(np.mean(np.log(ys), axis=0))
        ytrue = alpha * piv * (ys / piv) ** gamma
    else:
        ytrue = alpha * ys
    off = np.zeros(9)
    off[OUTER] = 1. / len(OUTER)
    ydat = ytrue - c_y * off[None, :]
    prof = np.zeros((K, len(MAPS), 9))
    prof[:, 0] = ydat if c_y_in_ymaps else ytrue
    prof[:, 1] = prof[:, 0]
    for b in range(3):
        prof[:, 2 + b] = a[b] * ydat + g[b] * D * off[None, :]
    return prof


def sigma_for(prof, frac_y=2e-10, frac_t=0.002):
    s = np.zeros_like(prof)
    s[:, :2] = frac_y
    s[:, 2:] = frac_t
    return s


def run_unit(tmp, cfg, binnings=('thirds', 'six')):
    os.makedirs(tmp / 'sims', exist_ok=True)
    write_sims(str(tmp / 'sims'))
    return F.unit_run(cfg, 'SYN', cfg['filters'][0]['name'], list(binnings), None)


def _row(T, tracer, binning='six', variant='lensfit'):
    return next(r for r in T['fits'] if r['tracer'] == tracer and r['binning'] == binning and r['variant'] == variant)


def test_injected_offset_recovered(tmp_path, patched):
    a, g = _ag()
    gp = {b: write_group(str(tmp_path / f'{b}.npz'), p, sigma_for(p), seed=i)
          for i, (b, p) in enumerate((('thirds', scenario_profiles(3, a, g, c_y=4e-8)),
                                      ('six', scenario_profiles(6, a, g, c_y=4e-8))))}
    cfg = make_cfg(tmp_path, gp)
    res = run_unit(tmp_path, cfg)
    T = res['tables']
    for b in ('thirds', 'six'):
        r = _row(T, 'y:nilc-fid', b)
        assert r['jk_M1_alpha'] == pytest.approx(0.8, rel=1e-6)
        assert r['jk_M1_c'] == pytest.approx(4e-8, rel=1e-5)
        assert r['jk_dchi2_M0_M1'] > 25 and r['jk_M1_chi2'] == pytest.approx(0., abs=1e-6)
        assert r['boot_M1_c'] == pytest.approx(4e-8, rel=1e-5)
        # the three-band y with the true spectrum also recovers the offset
        l1 = _row(T, 'L1six', b)
        assert l1['jk_M1_c'] == pytest.approx(4e-8, rel=1e-4)
    s = next(r for r in T['summary'] if r['binning'] == 'six' and r['variant'] == 'lensfit')
    assert s['offset_in_y'] == 'yes' and s['offset_spectrum'] == 'tSZ-like'
    assert s['trend_y_fid'] in ('offset', 'no preference') and s['offset_differs_between_y_maps'] == 'no'
    br = next(r for r in T['bands'] if r['binning'] == 'six' and r['variant'] == 'lensfit')
    assert br['jk_dec_c_y'] == pytest.approx(4e-8, rel=1e-4) and abs(br['jk_dec_D']) < 1e-3
    assert br['jk_alpha'] == pytest.approx(0.8, rel=1e-5)
    # the centrals variant (0.7 x the simulated y) needs alpha / 0.7 and the same offset: offset unchanged
    sc = next(r for r in T['summary'] if r['binning'] == 'six' and r['variant'] == 'centrals')
    assert sc['y_fid_alpha'] == pytest.approx(0.8 / 0.7, rel=1e-5) and sc['offset_shrinks_for_centrals'] == 'no'
    # per radius: the offset spread evenly gives c(R) = c / 6 in every outer bin and a constant shape
    rr = [r for r in T['radial'] if r['binning'] == 'six' and r['variant'] == 'lensfit' and r['grouping'] == 'bins'
          and r['cov'] == 'jk' and r['map'] == 'nilc-fid']
    assert len(rr) == 6
    np.testing.assert_allclose([r['c'] for r in rr], 4e-8 / 6, rtol=1e-4)
    sh = next(r for r in T['radial_shape'] if r['binning'] == 'six' and r['variant'] == 'lensfit'
              and r['grouping'] == 'ranges' and r['cov'] == 'jk' and r['map'] == 'nilc-fid')
    assert sh['dchi2_const'] == pytest.approx(0., abs=1e-6) and sh['dchi2_invR2'] > 4


def test_injected_trend_recovered(tmp_path, patched):
    a, g = _ag()
    gp = {'six': write_group(str(tmp_path / 'six.npz'), p := scenario_profiles(6, a, g, gamma=1.6), sigma_for(p))}
    cfg = make_cfg(tmp_path, gp)
    T = run_unit(tmp_path, cfg, ['six'])['tables']
    r = _row(T, 'y:nilc-fid')
    assert r['jk_M2_gamma'] == pytest.approx(1.6, rel=2e-2)
    assert r['jk_dchi2_M1_M2'] > 4
    s = next(x for x in T['summary'] if x['variant'] == 'lensfit')
    assert s['trend_y_fid'] == 'multiplicative'


def test_injected_dust_band_offset_recovered(tmp_path, patched):
    a, g = _ag()
    # dust added to the bands only (the y maps are clean); the band offsets are then -g_b D
    gp = {'six': write_group(str(tmp_path / 'six.npz'), p := scenario_profiles(6, a, g, D=1.5, c_y_in_ymaps=False),
                             sigma_for(p))}
    cfg = make_cfg(tmp_path, gp)
    T = run_unit(tmp_path, cfg, ['six'])['tables']
    br = next(r for r in T['bands'] if r['variant'] == 'lensfit')
    assert br['jk_dec_D'] == pytest.approx(1.5, rel=1e-3) and abs(br['jk_dec_c_y']) < 3 * br['jk_dec_c_y_err']
    for b, gb in zip(tsz_sed.BANDS, g):
        assert br[f'jk_c_{b}'] == pytest.approx(-gb * 1.5, rel=1e-3)
    s = next(x for x in T['summary'] if x['variant'] == 'lensfit')
    assert s['offset_spectrum'] == 'dust-like' and s['offset_in_y'] == 'no'
    # each band alone: the 220 GHz band carries the largest (negative) offset; A_b / a_b = alpha where a_b is large
    r90 = _row(T, 'T:f090')
    assert r90['jk_M1_A_over_a'] == pytest.approx(0.8, rel=1e-3)


def test_radial_vector_ordering(tmp_path, patched):
    """The per-radius data vector is r-major (r K + k) with its covariance permuted to match (diagonal check)."""
    a, g = _ag()
    p = scenario_profiles(3, a, g, c_y=1e-8)
    sig = sigma_for(p) * (1. + np.arange(9))[None, None, :] * (1. + np.arange(3))[:, None, None]
    path = write_group(str(tmp_path / 'thirds.npz'), p, sig)
    cfg = make_cfg(tmp_path, {'thirds': path})
    gg = tj.load_tsz_group(path)
    v = F.tsz_vectors(cfg, gg, 'SYN', 'thirds', None, None, [], [], 'DSigma_lensing')
    rv = v['radial:nilc-fid']
    np.testing.assert_array_equal(rv['x'], p[:, 0, OUTER].T)
    var = np.diag(rv['C']['jk']).reshape(len(OUTER), 3)
    full_var = np.diag(gg['cov_jk']).reshape(3, len(MAPS), 9)[:, 0, OUTER].T
    np.testing.assert_allclose(var, full_var, rtol=1e-12)
    # sums: the covariance of the sums equals the summed block
    np.testing.assert_allclose(v['y:nilc-fid']['x'], p[:, 0, OUTER].sum(axis=1), rtol=1e-12)
    # bands: band-major
    np.testing.assert_allclose(v['bands']['x'], p[:, 2:, :][:, :, OUTER].sum(axis=2).T.ravel(), rtol=1e-12)


##################################################################################
# Lensing, missing inputs, dispatch

def _write_lensing(path, ds, cov, ds_jk=None):
    from astropy.table import Table
    t = Table({'rp': R_GRID, 'ds': ds, 'cov': cov})
    if ds_jk is not None:
        t['ds_jk'] = ds_jk
    os.makedirs(os.path.dirname(path), exist_ok=True)
    t.write(path, overwrite=True)


def test_lensing_reader_joint_cov_and_hartlap(tmp_path):
    from astropy.io import fits
    rng = np.random.default_rng(7)
    cfg = copy.deepcopy(F.load_config(CONFIG))
    K, n, Nf = 6, 9, 100
    base = np.geomspace(1., 5., K)[:, None] * (2. / R_GRID[None, :])
    jks = []
    for k in range(K):
        d = rng.normal(size=(n, Nf)) * 0.05
        d -= d.mean(axis=1, keepdims=True)
        jks.append(base[k][:, None] + d)
    smp = np.concatenate([j.T for j in jks], axis=1)
    joint = tj.jackknife_covariance(smp)
    tdir = tmp_path / 'lens'
    for k, sel in enumerate(SIX):
        _write_lensing(str(tdir / sel / 't.fits'), base[k], joint[k * n:(k + 1) * n, k * n:(k + 1) * n], jks[k])
    _write_lensing(str(tdir / 'full.fits'), base.mean(axis=0), joint[:n, :n])
    hdr = fits.Header()
    hdr['JK_NFLD'] = Nf
    fits.HDUList([fits.PrimaryHDU(joint, header=hdr)]).writeto(str(tdir / 'jk.fits'))
    cfg['lensing'].update(lens_cat={'SYN': 'X'}, tables={'six': str(tdir / '{sel}' / 't.fits')},
                          joint_cov={'six': str(tdir / 'jk.fits')}, full=str(tdir / 'full.fits'))
    checks, missing = [], []
    v = F.lensing_vectors(cfg, 'SYN', 'six', missing, checks)
    assert missing == []
    np.testing.assert_allclose(v['lensing']['x'], base[:, OUTER].sum(axis=1))
    A = np.zeros((K, K * n))
    for k in range(K):
        A[k, k * n + OUTER] = 1.
    h = (Nf - K - 2.) / (Nf - 1.)
    # raw covariance in the vector; the Hartlap factor of the K-vector is applied at the fit
    np.testing.assert_allclose(v['lensing']['C']['jk'], A @ joint @ A.T, rtol=1e-12)
    Cu, hh, why = F.hartlap_cov(v['lensing']['C']['jk'], v['lensing']['n']['jk'], K, 'jk')
    assert hh == pytest.approx(h) and why == ''
    np.testing.assert_allclose(Cu, A @ joint @ A.T / h, rtol=1e-12)
    assert v['lensing']['cross_cov'] is True
    assert v['lensing']['C']['boot'] is None
    c = next(c for c in checks if c['check'] == 'lensing joint covariance from ds_jk')
    assert c['status'] == 'ok'
    r = OUTER[0]
    np.testing.assert_allclose(v[f'lensing_bin{r}']['C']['jk'], joint[np.ix_(np.arange(K) * n + r,
                                                                         np.arange(K) * n + r)], rtol=1e-12)
    # a second version and the version without a joint covariance: block diagonal, no cross-cov
    cfg['lensing']['tables']['six'] = [{'label': 'a', 'path': str(tdir / '{sel}' / 't.fits'), 'population': 'pa'},
                                       {'label': 'b', 'path': str(tdir / '{sel}' / 't.fits'), 'population': 'pb'}]
    cfg['lensing']['joint_cov'] = {}
    checks = []
    v2 = F.lensing_vectors(cfg, 'SYN', 'six', [], checks)
    assert v2['lensing']['version'] == 'a' and v2['lensing[b]']['population'] == 'pb'
    assert v2['lensing']['cross_cov'] is False
    assert any(c['status'] == 'SKIPPED' and c['check'] == 'lensing joint covariance from ds_jk' for c in checks)
    # Hartlap refused when the patches do not exceed the vector length + 2
    assert F.hartlap_cov(np.eye(5), 6, 5, 'jk')[0] is None
    assert F.hartlap_cov(np.eye(5), None, 5, 'boot')[1] == 1.


def test_missing_inputs_reported(tmp_path, patched):
    cfg = make_cfg(tmp_path, {})
    cfg['lensing']['lens_cat'] = {'SYN': 'NOPE'}
    res = run_unit(tmp_path, cfg)
    miss = '\n'.join(res['missing'])
    assert 'thirds: tSZ joint group missing' in miss and 'six: tSZ joint group missing' in miss
    assert 'kSZ' in miss and 'ksz_hole.npz missing' in miss
    assert 'lensing' in miss and 'tables missing' in miss
    assert res['tables']['fits'] == []


def test_run_writes_outputs_and_readme(tmp_path, patched):
    a, g = _ag()
    gp = {'six': write_group(str(tmp_path / 'six.npz'), p := scenario_profiles(6, a, g, c_y=4e-8), sigma_for(p))}
    cfg = make_cfg(tmp_path, gp)
    cfg['figures']['sim_family'] = 'SIMA'
    os.makedirs(tmp_path / 'sims', exist_ok=True)
    write_sims(str(tmp_path / 'sims'))
    out = F.run(cfg, binnings=['six'], figures=True)
    root = tmp_path / 'out'
    for f in ('summary.csv', 'fits.csv', 'bands.csv', 'radial.csv', 'radial_shape.csv', 'sim_side.csv', 'checks.csv',
              'README.md', 'missing.md', 'run.json'):
        assert (root / f).is_file(), f
    readme = (root / 'README.md').read_text()
    assert 'offset_spectrum' in readme and "'tSZ-like' if dchi2(D = 0) <" in readme
    assert 'comoving Msun/pc^2' in readme
    assert any('SKIPPED' == c['status'] for c in out['checks'])
    assert any(str(x).endswith('.png') for x in out['written'])


def test_dispatch_leaves_quick_mode_alone(monkeypatch):
    called = {}
    monkeypatch.setattr(F, 'main', lambda argv=None: called.setdefault('full', argv))
    monkeypatch.setattr(Q, 'run', lambda cfg, **kw: called.setdefault('quick', cfg.get('mode', 'quick')))
    Q.main(['-p', CONFIG, '--check'])
    assert called == {'full': ['-p', CONFIG, '--check']}
    called.clear()
    Q.main(['-p', QUICK, '--check'])
    assert called == {'quick': 'quick'}


def test_hole_group_vectors(tmp_path, patched):
    """A central-hole v2 filter group (7 valid bins from 2.25'): the outer sums use the six bins R0 >= 2.875', the
    three-band routes run on the filter's own bins and on the outer six, and the per-radius vector has six bins."""
    a, g = _ag()
    p = scenario_profiles(3, a, g, c_y=1e-8)[:, :, 2:]
    path = write_group(str(tmp_path / 'hole.npz'), p, sigma_for(p), radii=R_GRID[2:],
                       filterType='DSigma_lensing_hole1.96', r_hole=1.956)
    cfg = make_cfg(tmp_path, {'thirds': path})
    gg = tj.load_tsz_group(path)
    assert gg['r_hole_arcmin'] == pytest.approx(1.956)
    ctx = HC.sed_context(cfg['_hc'])
    l1 = []
    v = F.tsz_vectors(cfg, gg, 'SYN', 'thirds', ctx, (1.6, 20.), [], l1, 'DSigma_lensing_hole1.96')
    np.testing.assert_allclose(v['y:nilc-fid']['x'], p[:, 0, 1:].sum(axis=1), rtol=1e-12)
    assert v['radial:nilc-fid']['x'].shape == (6, 3)
    np.testing.assert_allclose(v['radial:nilc-fid']['radii'], R_GRID[OUTER])
    # the three-band y with the true spectrum reproduces the y maps' sums (no dust in this scenario)
    np.testing.assert_allclose(v['L1six']['x'], v['y:nilc-fid']['x'], rtol=1e-6)
    np.testing.assert_allclose(v['L1free_outer6']['x'], v['y:nilc-fid']['x'], rtol=1e-4)
    assert {r['n_bins_fit'] for r in l1 if r['route'] == 'L1six'} == {7}
    assert {r['n_bins_fit'] for r in l1 if r['route'] == 'L1free_outer6'} == {6}


def test_map_verdicts_negative_and_flagged(tmp_path):
    assert F.combine_map_verdicts(['negative', 'negative']) == 'negative'
    assert F.combine_map_verdicts(['yes', 'negative']) == 'maps disagree'
    assert F.combine_map_verdicts(['negative', 'no']) == 'some maps'
    assert F.combine_map_verdicts(['yes', 'yes']) == 'yes'
    assert F.combine_map_verdicts(['no', 'marginal']) == 'marginal'
    assert F.combine_map_verdicts(['no', 'no']) == 'no'
    assert F.combine_map_verdicts([F.FLAGGED, 'yes']) == 'undetermined'
    assert F.fit_issues(('M1', {'flag': '', 'converged': True})) == ''
    assert 'not converged' in F.fit_issues(('M1', {'flag': '', 'converged': False}))
    # summary rows: a negative offset is 'negative'; a flagged fit gives no verdict and carries its flag
    cfg = F.load_config(CONFIG)
    crit = cfg['verdicts']
    rng = np.random.default_rng(5)
    K = 6
    m = np.linspace(1, 3, K) * 1e-7
    Cd, Cm = np.eye(K) * 1e-18, np.eye(K) * 1e-20
    d = 0.8 * m + 2e-8 + rng.multivariate_normal(np.zeros(K), Cd)
    fs = F.fit_sums(d, m, Cd, Cm, 10., 1e5)
    dv = {'full': 1e-7, 'samples': None, 'cross_cov': True}
    meta = {k: 'x' for k in ('sample', 'filter', 'binning', 'sim', 'sim_family', 'variant', 'sim_variant',
                             'calibrated', 'lensing_consistent', 'hod_calibrated')}
    res = {f'y:{mp}': ({}, {'jk': fs}, dv) for mp in F.ymaps(cfg)}
    row = F.summary_row(cfg, meta, res, None, crit)
    assert row['y_fid_offset'] == 'negative' and row['offset_in_y'] == 'negative'
    fl = copy.deepcopy(fs)
    fl['M1']['flag'] = 'Hessian not positive definite: Fisher errors'
    res2 = {f'y:{F.ymaps(cfg)[0]}': ({}, {'jk': fl}, dv), f'y:{F.ymaps(cfg)[1]}': ({}, {'jk': fs}, dv)}
    row2 = F.summary_row(cfg, meta, res2, None, crit)
    assert row2['y_fid_offset'] == F.FLAGGED and 'Hessian' in row2['y_fid_fit_flags']
    assert row2['y_fid_trend'] == F.FLAGGED and row2['offset_in_y'] == 'undetermined'
    assert row2['offset_differs_between_y_maps'] == F.FLAGGED
    # lensing without cross-bin covariance: no verdict
    res3 = {'lensing': ({}, {'jk': fs}, dict(dv, cross_cov=False))}
    assert F.summary_row(cfg, meta, res3, None, crit)['offset_in_lensing'] == 'undetermined (no cross-bin covariance)'
    # a flagged band fit: no spectrum verdict
    brow = {'jk_alpha': 1., 'jk_alpha_err': .1, 'jk_flag': 'alpha at the search bound: unconstrained',
            'jk_converged': 'True', **{f'jk_dec_{k}': 1. for k in ('c_y', 'c_y_err', 'D', 'D_err', 'chi2',
                                                                     'dchi2_tsz_only', 'dchi2_dust_only', 'pte_zero',
                                                                     'c_y_over_full_L1six', 'D_over_full_f220')}}
    r4 = F.summary_row(cfg, meta, {}, brow, crit)
    assert r4['offset_spectrum'] == F.FLAGGED and 'search bound' in r4['bands_fit_flags']
    # centrals without its reference variant
    rows = [{'variant': 'centrals', 'y_fid_c_over_full': 0.4, 'y_fid_c_over_full_err': 0.1}]
    F.centrals_verdicts(rows, crit)
    assert rows[0]['offset_shrinks_for_centrals'] == 'undetermined (reference variant absent)'


def test_alpha_at_search_bound_flagged(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(F.optimize, 'minimize_scalar',
                        lambda f, bounds, method, options: SimpleNamespace(x=bounds[0], success=True))
    K = 4
    m = np.linspace(1, 2, K)
    f = F.fit_linear_effvar(m * 0.9, np.eye(K), m, np.ones((K, 1)), 0.01 * np.eye(K), 0.01 * np.eye(K))
    assert 'alpha at the search bound: unconstrained' in f['flag']


def test_effvar_error_coverage_monte_carlo():
    """With the simulated values perturbed by their own covariance and the data by theirs, the effective-variance
    M1 errors cover: the pulls of alpha and c have mean ~0 and standard deviation ~1 (400 realisations)."""
    rng = np.random.default_rng(11)
    K = 6
    mt = np.linspace(1., 4., K)
    Cd, Cm = _spd(rng, K, 0.02), _spd(rng, K, 0.05)
    pa, pc = [], []
    for _ in range(400):
        mo = mt + rng.multivariate_normal(np.zeros(K), Cm)
        d = 0.8 * mt - 0.5 + rng.multivariate_normal(np.zeros(K), Cd)
        r = F.lin_model(d, mo, Cd, Cm, 'M1', 1e5)
        pa.append((r['alpha'] - 0.8) / r['alpha_err'])
        pc.append((r['c'] - 0.5) / r['c_err'])
    for p in (np.array(pa), np.array(pc)):
        assert abs(p.mean()) < 0.2 and 0.85 < p.std() < 1.15
    # without the simulation term the errors under-cover
    pa0 = []
    rng = np.random.default_rng(11)
    for _ in range(200):
        mo = mt + rng.multivariate_normal(np.zeros(K), Cm)
        d = 0.8 * mt - 0.5 + rng.multivariate_normal(np.zeros(K), Cd)
        r = F.lin_model(d, mo, Cd, None, 'M1', 1e5)
        pa0.append((r['alpha'] - 0.8) / r['alpha_err'])
    assert np.std(pa0) > 1.15
