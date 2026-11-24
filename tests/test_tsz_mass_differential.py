"""Tests of desi/spec_Y3/tsz_mass_differential.py: the fit functions on synthetic data (an injected offset recovered
and preferred over alpha alone, an injected multiplicative trend recovered by M2, zero-offset data giving c consistent
with zero with calibrated errors, the effective-variance fit reducing to the diagonal fit without simulation errors,
the c(R) shape test picking the injected shape), and, when the input tables exist, the reproduction of the quick fit.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest
import yaml

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3'))
import tsz_mass_differential as MD  # noqa: E402

CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'mass_differential_quick.yaml')
SIM = np.array([1.0, 2.0, 4.0]) * 1e-8      # simulated sums of three mass bins (y-like magnitudes)
ERR = np.array([0.03, 0.03, 0.04]) * 1e-8   # data errors


def test_offset_recovered_and_m1_beats_m0():
    alpha, c = 0.85, 0.6e-8
    rng = np.random.default_rng(1)
    d = alpha * SIM - c + ERR * rng.standard_normal(3)
    cm = MD.compare_models(d, SIM, ERR)
    f = cm['M1']
    assert abs(f['alpha'] - alpha) < 3 * f['alpha_err']
    assert abs(f['c'] - c) < 3 * f['c_err']
    assert f['dof'] == 1 and cm['M0']['dof'] == 2
    assert cm['dchi2_M0_M1'] > 25.


def test_noiseless_offset_exact():
    d = 0.9 * SIM - 0.3e-8
    f = MD.fit_mass_model(d, SIM, ERR, 'M1')
    assert f['alpha'] == pytest.approx(0.9, rel=1e-10)
    assert f['c'] == pytest.approx(0.3e-8, rel=1e-8)
    assert f['chi2'] == pytest.approx(0., abs=1e-15)


def test_multiplicative_trend_recovered_by_m2():
    alpha, gamma = 0.8, 1.4
    piv = np.exp(np.mean(np.log(SIM)))
    d = alpha * piv * (SIM / piv)**gamma
    cm = MD.compare_models(d, SIM, ERR)
    f = cm['M2']
    assert f['gamma'] == pytest.approx(gamma, abs=1e-5)
    assert f['alpha'] == pytest.approx(alpha, rel=1e-5)
    assert f['m_piv'] == pytest.approx(piv, rel=1e-12)
    assert f['chi2'] < 1e-8
    assert cm['dchi2_M0_M2'] > 25.
    # M1 cannot fit a curved trend exactly with three bins
    assert cm['dchi2_M1_M2'] > 0.


def test_m2_with_noise_and_negative_data():
    """M2 is fitted in linear space: data of either sign are allowed; non-positive simulated values are flagged."""
    d = np.array([-0.1, 1.5, 3.5]) * 1e-8
    f = MD.fit_mass_model(d, SIM, ERR, 'M2')
    assert np.isfinite(f['chi2']) and np.isfinite(f['gamma_err'])
    g = MD.fit_mass_model(d, np.array([-1., 2., 4.]) * 1e-8, ERR, 'M2')
    assert np.isnan(g['alpha']) and 'not fitted' in g['flag']


def test_zero_offset_pulls():
    alpha = 0.9
    rng = np.random.default_rng(7)
    pulls_c, pulls_a = [], []
    for _ in range(400):
        d = alpha * SIM + ERR * rng.standard_normal(3)
        f = MD.fit_mass_model(d, SIM, ERR, 'M1')
        pulls_c.append(f['c'] / f['c_err'])
        pulls_a.append((f['alpha'] - alpha) / f['alpha_err'])
    for p in (np.array(pulls_c), np.array(pulls_a)):
        assert abs(p.mean()) < 0.2
        assert 0.85 < p.std() < 1.15


def test_effvar_reduces_to_diag():
    d = 0.85 * SIM - 0.5e-8 + np.array([0.02, -0.01, 0.03]) * 1e-8
    for model in ('M0', 'M1', 'M2'):
        a = MD.fit_mass_model(d, SIM, ERR, model)
        b = MD.fit_mass_model(d, SIM, ERR, model, sim_cov=np.zeros(3))
        assert b['method'] != 'effvar'
        for k in ('alpha', 'alpha_err', 'chi2'):
            assert b[k] == pytest.approx(a[k], rel=1e-12, abs=1e-14)
    # tiny simulation errors: the nonlinear effective-variance path agrees with the closed-form fit
    for model in ('M0', 'M1'):
        a = MD.fit_mass_model(d, SIM, ERR, model)
        b = MD.fit_mass_model(d, SIM, ERR, model, sim_cov=SIM * 1e-9)
        assert b['method'] == 'effvar' and b['converged']
        assert b['alpha'] == pytest.approx(a['alpha'], rel=1e-6)
        assert b['alpha_err'] == pytest.approx(a['alpha_err'], rel=1e-4)
        assert b['chi2'] == pytest.approx(a['chi2'], rel=1e-5, abs=1e-8)
        if model == 'M1':
            assert b['c'] == pytest.approx(a['c'], rel=1e-5)
            assert b['c_err'] == pytest.approx(a['c_err'], rel=1e-4)
            assert b['corr'] == pytest.approx(a['corr'], abs=1e-4)


def test_effvar_widens_errors():
    d = 0.85 * SIM - 0.5e-8 + np.array([0.02, -0.01, 0.03]) * 1e-8
    a = MD.fit_mass_model(d, SIM, ERR, 'M1')
    b = MD.fit_mass_model(d, SIM, ERR, 'M1', sim_cov=0.05 * SIM)
    assert b['alpha_err'] > a['alpha_err'] and b['chi2'] < a['chi2']
    # the minimum is that of the effective-variance chi2
    s2 = ERR**2 + b['alpha']**2 * (0.05 * SIM)**2
    chi2 = np.sum((d - b['alpha'] * SIM + b['c'])**2 / s2)
    assert b['chi2'] == pytest.approx(chi2, rel=1e-8)
    for da in (-1e-3, 1e-3):
        s2 = ERR**2 + (b['alpha'] + da)**2 * (0.05 * SIM)**2
        res = d - (b['alpha'] + da) * SIM
        cbest = -np.sum(res / s2) / np.sum(1 / s2)
        assert np.sum((res + cbest)**2 / s2) >= b['chi2'] - 1e-10


def test_full_covariance_hook():
    """A diagonal covariance matrix gives the same fit as the errors; a correlated one is accepted."""
    d = 0.85 * SIM - 0.5e-8 + np.array([0.02, -0.01, 0.03]) * 1e-8
    a = MD.fit_mass_model(d, SIM, ERR, 'M1')
    b = MD.fit_mass_model(d, SIM, np.diag(ERR**2), 'M1')
    assert b['alpha'] == pytest.approx(a['alpha'], rel=1e-12)
    C = np.diag(ERR**2) + 0.5 * np.outer(ERR, ERR) - 0.5 * np.diag(ERR**2)
    c = MD.fit_mass_model(d, SIM, C, 'M1')
    assert np.isfinite(c['chi2']) and c['alpha_err'] > 0


def _radial(shape: str, seed: int = 3):
    R0 = np.array([2.875, 3.5, 4.125, 4.75, 5.375, 6.0])
    M = np.outer(1. / R0, SIM / SIM[0]) * 3e-8           # (nR, K)
    E = np.full_like(M, 0.05e-8)
    c = np.full(R0.size, 0.6e-8) if shape == 'const' else 5e-8 / R0**2
    D = 0.85 * M - c[:, None] + E * np.random.default_rng(seed).standard_normal(M.shape)
    return D, M, E, R0, c


@pytest.mark.parametrize('shape', ['const', 'invR2'])
def test_radial_shape_test_picks_injected(shape):
    D, M, E, R0, c = _radial(shape)
    t = MD.radial_shape_test(D, M, E, R0)
    assert t['free']['dof'] == D.size - 1 - R0.size
    assert t['preferred'] == shape
    other = 'invR2' if shape == 'const' else 'const'
    assert t[f'dchi2_{other}'] - t[f'dchi2_{shape}'] > 9.
    assert t[f'pte_{shape}'] > 0.01
    f = t['free']
    assert np.all(np.abs(f['p'][1:] - c) < 4 * np.sqrt(np.diag(f['cov'])[1:]))
    assert abs(f['p'][0] - 0.85) < 4 * np.sqrt(f['cov'][0, 0])


def test_joint_design_shapes():
    R0 = np.array([3., 4.])
    M = np.array([[1., 2., 3.], [4., 5., 6.]])
    X, names = MD.joint_design(M, R0, 'free')
    assert names == ['alpha', 'c_R0', 'c_R1']
    assert np.array_equal(X[:, 0], M.ravel())
    assert np.array_equal(X[:, 1], [-1, -1, -1, 0, 0, 0])
    X, _ = MD.joint_design(M, R0, 'invR2')
    assert np.allclose(X[:, 1], [-1 / 9.] * 3 + [-1 / 16.] * 3)


def test_sum_err_and_family():
    E = np.array([[3., 1.], [4., 1.]])
    assert np.allclose(MD.sum_err(E), [5., np.sqrt(2.)])
    assert np.allclose(MD.sum_err(E, 'linear'), [7., 2.])
    assert MD.sim_family('FLAMINGO_L1_m9_67') == 'FLAMINGO_L1_m9'
    assert MD.sim_family('TNG300-1_80') == 'TNG300-1'


def _cfg():
    with open(CONFIG) as f:
        return yaml.safe_load(f)


@pytest.mark.skipif(not all(os.path.exists(_cfg()['inputs'][k]) for k in ('data_profiles', 'sim_profiles')),
                    reason='input tables not available')
def test_reproduces_quick_fit():
    cfg = _cfg()
    cfg['tracers'] = {'y': ['y']}                     # the quick fit only: keeps the test short
    cfg['radial']['tracers'] = []
    for s in ('LRG_z1', 'LRG_z2', 'LRG_z3'):
        cfg['pairs'][s]['variants'] = {'lensfit': cfg['pairs'][s]['variants']['lensfit']}
    out = MD.run(cfg, samples=['LRG_z1', 'LRG_z2', 'LRG_z3'], check_only=True, figures=False)
    assert out['written'] == []
    assert len(out['check']) >= 30 and all(r['agrees'] == 'True' for r in out['check'])


def _sum_row(sample='LRG_z1', alpha=0.81, c_over_full=1.13, chi2=0.10):
    return {'tracer': 'y', 'sim_quantity': 'y', 'sample': sample, 'variant': 'lensfit', 'map': 'nilc-fid',
            'sim': 'FLAMINGO_L1_m9_67', 'diag_alpha': alpha, 'diag_alpha_err': 0.03, 'diag_c_over_full': c_over_full,
            'diag_c_over_full_err': 0.09, 'diag_chi2': chi2}


CHECK_CFG = {'check': {'tol': {'alpha': 0.01, 'c_over_full': 0.01, 'chi2': 0.02},
                       'targets': [{'sample': 'LRG_z1', 'variant': 'lensfit', 'map': 'nilc-fid',
                                    'sim': 'FLAMINGO_L1_m9_67', 'alpha': 0.81, 'c_over_full': 1.13, 'chi2': 0.10}]}}


def test_check_targets_pass_and_fail():
    rows, bad = MD.check_targets([_sum_row()], CHECK_CFG)
    assert len(rows) == 3 and not bad
    rows, bad = MD.check_targets([_sum_row(alpha=0.83)], CHECK_CFG)
    assert len(bad) == 1 and 'alpha' in bad[0]


def test_check_targets_empty_is_failure():
    """Targets configured but none evaluated (their samples not run): a failure, not a vacuous pass."""
    rows, bad = MD.check_targets([_sum_row(sample='BGS')], CHECK_CFG)
    assert rows == [] and any('no check target evaluated' in b for b in bad)
    # no targets configured: nothing to check, no failure
    assert MD.check_targets([_sum_row()], {}) == ([], [])


def test_main_refuses_samples_without_out_dir():
    with pytest.raises(SystemExit):
        MD.main(['-p', CONFIG, '--samples', 'LRG_z1'])


def test_cr_preferred_marks_both_rejected():
    assert MD.cr_preferred({'preferred': 'invR2', 'pte_const': 1e-5, 'pte_invR2': 1e-3}) == 'invR2 (both rejected)'
    assert MD.cr_preferred({'preferred': 'const', 'pte_const': 0.2, 'pte_invR2': 1e-3}) == 'const'


def test_c_over_full_guard():
    f = {'alpha': 1., 'alpha_err': 0.1, 'c': 1., 'c_err': 0.1, 'corr': 0., 'chi2': 0., 'dof': 1, 'pte': 1.,
         'method': 'linear', 'converged': True, 'flag': ''}
    cols = MD._fit_cols('diag', f, -2., 0.1)
    assert np.isnan(cols['diag_c_over_full']) and 'full-sample sum <= 0' in cols['diag_flag']
    assert MD._fit_cols('diag', f, 2., 0.1)['diag_c_over_full'] == 0.5


@pytest.mark.skipif(not all(os.path.exists(_cfg()['inputs'][k]) for k in ('data_profiles', 'sim_profiles')),
                    reason='input tables not available')
def test_run_check_failure_writes_nothing(tmp_path):
    cfg = _cfg()
    cfg['tracers'] = {'y': ['y']}
    cfg['radial']['tracers'] = []
    cfg['pairs']['LRG_z1']['variants'] = {'lensfit': 'lensfit'}
    cfg['check']['targets'][0]['alpha'] = 0.83          # wrong on purpose
    cfg['output'].update(out_dir=str(tmp_path / 'out'), figure_copy_dir=None)
    with pytest.raises(SystemExit, match='CHECK FAILED'):
        MD.run(cfg, samples=['LRG_z1'], figures=False)
    assert not (tmp_path / 'out').exists()
    cfg = _cfg()
    cfg['tracers'] = {'y': ['y']}
    cfg['radial']['tracers'] = []
    cfg['pairs']['LRG_z4']['variants'] = {'sham': 'sham'}
    cfg['output'].update(out_dir=str(tmp_path / 'out'), figure_copy_dir=None)
    with pytest.raises(SystemExit, match='no check target evaluated'):
        MD.run(cfg, samples=['LRG_z4'], check_only=True, figures=False)
