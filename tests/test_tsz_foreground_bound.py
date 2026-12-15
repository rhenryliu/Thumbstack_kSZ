"""Tests of desi/spec_Y3/tsz_foreground_bound.py on synthetic band data with known covariances.

Checked: the block fit recovers injected tSZ + dust (+ radio) amplitudes, on six-bin sums and per bin with bins
correlated with each other, with pulls and chi2 calibrated over many realisations; the sum route equals the textbook GLS
(and its chi2 times the Hartlap factor); three amplitudes on three bands are flagged as exact (dof 0, no chi2); four
amplitudes are not fitted and the null vector is reported (and is a null vector); identical columns are flagged
degenerate; an ill-conditioned covariance is refused, not regularised; the grouped residuals vanish on noise-free data
with a shared (point-source) amplitude; the scan summary marks dof-0 scans as prior-driven and finds the allowed sets
and the profile interval; the point-source template divides the tabulated response by R0^2; quoted tolerances; the run
refuses an existing output folder. Nominal delta bands (no passband files needed) except where stated.
"""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3'))

import tsz_foreground_bound as FB  # noqa: E402
import tsz_sed  # noqa: E402

STATS = {'cond_max': 1e3, 'fisher_cond_max': 1e6, 'perbin_residual_groups': [[0, 1, 2], [3, 4, 5]]}
N = 100


@pytest.fixture(scope='module')
def sp():
    const = tsz_sed.get_constants('codata')
    return FB.Spectra(tsz_sed.make_bands('nominal'), const)


def band_cov(scale=(0.1, 0.1, 0.13), rho=((1., .9, .6), (.9, 1., .65), (.6, .65, 1.))):
    s = np.asarray(scale)
    return np.asarray(rho) * np.outer(s, s)


def jk_samples(rng, mean, C, n=N):
    """Leave-one-out-like samples whose jackknife covariance estimates C: mean + L z / sqrt(n - 1)."""
    L = np.linalg.cholesky(C)
    z = rng.standard_normal((n, len(mean)))
    return mean + z @ L.T / np.sqrt(n - 1.)


def test_sum_route_recovers_tsz_and_dust(sp):
    rng = np.random.default_rng(1)
    C = band_cov()
    y, D = 1.0e-7, 0.8
    cols = sp.columns(['tsz', 'dust'], 1.8, 20.)
    truth = cols @ np.array([y, D])
    pulls, chis = [], []
    for _ in range(300):
        d = truth + np.linalg.cholesky(C) @ rng.standard_normal(3)
        S = jk_samples(rng, d, C)
        r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust'], [1.8], 20., None, STATS)
        assert r['status'] == 'ok' and r['dof'] == 1
        pulls.append((r['Y']['p'] - y) / r['Y_err']['p'])
        chis.append(r['chi2'])
    pulls = np.array(pulls)
    assert abs(pulls.mean()) < 0.2 and 0.85 < pulls.std() < 1.15
    assert 0.8 < np.mean(chis) < 1.25          # chi2 with 1 dof, Hartlap applied


def test_sum_route_equals_textbook_gls(sp):
    rng = np.random.default_rng(2)
    C = band_cov()
    cols = sp.columns(['tsz', 'dust'], 1.5, 24.)
    d = cols @ np.array([5e-8, 0.3]) + np.array([0.02, -0.03, 0.05])
    S = jk_samples(rng, d, C)
    Cj = FB.jk_cov(S)
    g = tsz_sed.gls(d, Cj, cols)
    r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust'], [1.5], 24., None, STATS)
    assert np.allclose(r['theta'], g['theta'], rtol=1e-10)
    assert np.isclose(r['chi2'], FB.hartlap(N, 3) * g['chi2'], rtol=1e-8)
    assert np.isclose(r['Yp']['p'], r['Y']['p'], rtol=1e-10)          # GLS: y and the residual are uncorrelated
    # errors: the jackknife of the refits equals the linear propagation O C O^T
    O = np.linalg.solve(cols.T @ np.linalg.inv(Cj) @ cols, cols.T @ np.linalg.inv(Cj))
    assert np.isclose(r['Y_err']['p'], np.sqrt((O @ Cj @ O.T)[0, 0]), rtol=1e-8)


def perbin_cov(rho_bins=0.6):
    """18 x 18: bands correlated within a bin, bins correlated with each other (exponential in bin distance)."""
    Cb = band_cov()
    R = rho_bins ** np.abs(np.subtract.outer(np.arange(6), np.arange(6)))
    return np.kron(R, Cb)


def test_perbin_recovers_sum_with_correlated_bins(sp):
    rng = np.random.default_rng(3)
    C = perbin_cov()
    L = np.linalg.cholesky(C)
    yi = np.linspace(3e-8, 1e-8, 6)
    Di = np.linspace(0.3, 0.1, 6)
    cols = sp.columns(['tsz', 'dust'], 2.0, 20.)
    truth = np.stack([cols @ np.array([yi[i], Di[i]]) for i in range(6)])     # (6, 3)
    pulls, chis = [], []
    for _ in range(200):
        d = truth + (L @ rng.standard_normal(18)).reshape(6, 3)
        S = jk_samples(rng, d.reshape(-1), C).reshape(N, 6, 3)
        r = FB.fit_one('perbin', [('p', d, S)], sp, ['tsz', 'dust'], [2.0], 20., None, STATS)
        assert r['status'] == 'ok' and r['dof'] == 2 and r['dof_allbins'] == 6
        pulls.append((r['Y']['p'] - yi.sum()) / r['Y_err']['p'])
        chis.append(r['chi2'])
    pulls = np.array(pulls)
    assert abs(pulls.mean()) < 0.2 and 0.85 < pulls.std() < 1.15
    assert 1.6 < np.mean(chis) < 2.5           # two grouped residuals


def test_wrong_spectrum_raises_chi2(sp):
    """Data made with beta = 0.5 and fitted at beta = 2.5 (large signal): the chi2 must be large; at 0.5 it is not."""
    rng = np.random.default_rng(4)
    C = band_cov(scale=(0.02, 0.02, 0.03))
    d = sp.columns(['tsz', 'dust'], 0.5, 20.) @ np.array([1e-7, 2.0])
    S = jk_samples(rng, d, C)
    bad = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust'], [2.5], 20., None, STATS)
    good = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust'], [0.5], 20., None, STATS)
    assert bad['chi2'] > 50 and good['chi2'] < 1e-10


def test_radio_injection_exact_solve(sp):
    """tSZ + dust + radio on three bands: exact, dof 0, chi2 not given; the injected amplitudes come back."""
    rng = np.random.default_rng(5)
    C = band_cov()
    th = np.array([8e-8, 0.5, 0.07])
    d = sp.columns(['tsz', 'dust', 'radio'], 1.8, 20., -0.7) @ th
    S = jk_samples(rng, d, C)
    r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust', 'radio'], [1.8], 20., -0.7, STATS)
    assert r['status'] == 'exact' and r['dof'] == 0 and np.isnan(r['chi2'])
    assert 'dof = 0' in r['message']
    assert np.allclose(r['theta'], th, rtol=1e-8)
    assert np.isclose(r['Y']['p:radio'], th[2])
    # radio and y trade off: strongly correlated
    assert r['corr']['p']['radio'] > 0.5


def test_radio_point_source_shared_amplitude(sp):
    """Per-bin tSZ + dust with ONE radio amplitude of fixed radial shape: recovered, dof = 2 grouped (5 all bins),
    and the grouped residuals vanish on noise-free data."""
    rng = np.random.default_rng(6)
    C = perbin_cov(0.3)
    t = 1. / np.linspace(2.875, 6., 6) ** 2
    t /= t.sum()
    yi, Di, R = np.linspace(3e-8, 1e-8, 6), np.linspace(0.3, 0.1, 6), 0.4
    cols = sp.columns(['tsz', 'dust'], 2.0, 20.)
    r_b = sp.radio(-0.7)
    d = np.stack([cols @ np.array([yi[i], Di[i]]) + R * t[i] * r_b for i in range(6)])
    S = jk_samples(rng, d.reshape(-1), C).reshape(N, 6, 3)
    res = FB.fit_one('perbin', [('p', d, S)], sp, ['tsz', 'dust'], [2.0], 20., -0.7, STATS, ps=[t])
    assert res['status'] == 'ok' and res['dof'] == 2 and res['dof_allbins'] == 5
    assert np.isclose(res['theta'][-1], R, rtol=1e-8)
    assert np.isclose(res['Y']['p'], yi.sum(), rtol=1e-8)
    assert res['chi2'] < 1e-12


def test_four_amplitudes_not_fitted_and_null_vector(sp):
    rng = np.random.default_rng(7)
    C = band_cov()
    d = np.array([-0.3, -0.1, 0.5])
    S = jk_samples(rng, d, C)
    comps = ['tsz', 'dust', 'radio', 'cmb']
    r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, comps, [1.8], 20., 0.0, STATS)
    assert r['status'] == 'underdetermined' and r['theta'] is None and not r['Y']
    assert r['dof'] == 0 and r['n_unconstrained'] == 1
    v = r['null'][0]
    assert len(v) == 4 and max(abs(x) for x in v.values()) == pytest.approx(1.)
    # it is a null vector of the column-normalised design
    A = sp.columns(comps, 1.8, 20., 0.0)
    An = A / np.linalg.norm(A, axis=0)
    vec = np.array([v[str(('p', c, 'sum'))] for c in comps])
    assert np.linalg.norm(An @ vec) < 1e-10


def test_degenerate_columns_flagged(sp):
    rng = np.random.default_rng(8)
    C = band_cov()
    d = np.array([0.1, 0.1, 0.1])
    S = jk_samples(rng, d, C)
    A = np.column_stack([sp.a, np.ones(3), np.ones(3)])
    r = FB.linear_fit(d, S, A, [np.arange(3)], [('p', 'tsz', 0), ('p', 'cmb', 0), ('p', 'cmb2', 0)],
                      {'p': np.array([1., 0, 0])}, 1e3, 1e6)
    assert r['status'] == 'degenerate' and r['theta'] is None
    v = r['null'][0]
    assert v[str(('p', 'cmb', 0))] == pytest.approx(-v[str(('p', 'cmb2', 0))], abs=1e-6)


def test_ill_conditioned_covariance_refused(sp):
    rng = np.random.default_rng(9)
    C = band_cov(rho=((1., .99999, .6), (.99999, 1., .6), (.6, .6, 1.)))
    d = np.array([0.1, 0.05, 0.3])
    S = jk_samples(rng, d, C)
    r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust'], [1.8], 20., None, STATS)
    assert r['status'] == 'refused_cov' and np.isnan(r['chi2']) and r['theta'] is None
    assert 'condition number' in r['message']


def test_two_part_joint_fit(sp):
    """Family b: two parts, each its own beta; y of each part and of their sum; dof = 1 + 1 on sums."""
    rng = np.random.default_rng(10)
    C6 = np.kron(np.array([[1., .5], [.5, 1.]]), band_cov())
    d1 = sp.columns(['tsz', 'dust'], 1.0, 20.) @ np.array([6e-8, 0.8])
    d2 = sp.columns(['tsz', 'dust'], 2.5, 20.) @ np.array([7e-8, 0.3])
    S = jk_samples(rng, np.concatenate([d1, d2]), C6)
    r = FB.fit_one('sum', [('in', d1[None], S[:, None, :3]), ('out', d2[None], S[:, None, 3:])], sp, ['tsz', 'dust'],
                   [1.0, 2.5], 20., None, STATS)
    assert r['status'] == 'ok' and r['dof'] == 2 and r['chi2'] < 1e-12
    assert np.isclose(r['Y']['in'], 6e-8) and np.isclose(r['Y']['out'], 7e-8) and np.isclose(r['Y']['in+out'], 1.3e-7)


def test_summarise_sets_and_prior_driven():
    betas = np.linspace(0, 3, 13)
    chi = (betas - 1.5) ** 2 * 4.         # dchi2 = 4 (beta - 1.5)^2: dchi2 <= 1 for |beta - 1.5| <= 0.5
    recs = [{'status': 'ok', 'dof': 1, 'chi2': c, 'Y': 10. - b, 'Y_err': 0.1, 'Yp': 10. - b, 'Yp_err': 0.1,
             'beta': b, 'T_d': 20., 'T_label': '20', 'alpha': np.nan, 'hartlap': 0.96, 'cond_blocks': 1.,
             'cond_z': 1., 'fisher_cond': 1.} for b, c in zip(betas, chi)]
    s = FB.summarise(recs, [1., 4.], (1.5, 20.))
    assert s['beta_lo_d1'] == pytest.approx(1.0) and s['beta_hi_d1'] == pytest.approx(2.0)
    assert s['beta_lo_d4'] == pytest.approx(0.5) and s['beta_hi_d4'] == pytest.approx(2.5)
    assert s['y_central_max_d1'] == pytest.approx(9.0)
    assert s['y_profile_hi_d1'] == pytest.approx(9.0 + 0.1 * np.sqrt(1. - 1.))       # at beta = 1.0 dchi2 = 1
    assert s['y_profile_hi_d4'] >= s['y_central_max_d4']
    assert not s['prior_driven'] and s['dchi2_beta0'] == pytest.approx(9.)
    assert s['grid_limited_d4'] == 'no' and s['grid_limited_d1'] == 'no'
    for r in recs:
        r.update(status='exact', dof=0, chi2=np.nan)
    s0 = FB.summarise(recs, [1., 4.], None)
    assert s0['prior_driven'] and s0['beta_lo_d4'] == 0. and s0['beta_hi_d4'] == 3.
    assert s0['beta_open_d4'] == 'lowhigh' and s0['y_central_max_d4'] == pytest.approx(10.)
    # dof 0: no profile interval, the grid maximum + 2 sigma instead
    assert np.isnan(s0['y_profile_hi_d4']) and np.isnan(s0['y_profile_lo_d1'])
    assert s0['y_gridmax_plus2sig_prior_driven'] == pytest.approx(10.2)
    assert 'physical' in s0['grid_limited_d4'] and 'not physical' in s0['grid_limited_d4']


def test_point_source_template_divides_by_R0_squared(tmp_path):
    R0 = np.array([2.875, 3.5, 4.125, 4.75, 5.375, 6.])
    p = tmp_path / 'ps.csv'
    lines = ['dec_deg,fwhm_arcmin,R0_arcmin,v2_stamp,hole1.96_stamp,hole2.59_stamp']
    for r in R0:
        lines.append(f'0,1.88,{r},1.0,0.1,0.01')
    p.write_text('\n'.join(lines) + '\n')
    cfg = {'point_source': {'csv': str(p), 'fwhm_arcmin': 1.88, 'dec_deg': 0,
                            'columns': {'A': 'v2_stamp', 'B': 'hole1.96_stamp'}},
           'parts': {'v2': {'A': 1}, 'inner': {'A': 1, 'B': -1}}}
    t = FB.point_source_templates(cfg, '', R0)
    w = 1. / R0 ** 2
    assert np.allclose(t['v2'], w / w.sum()) and np.allclose(t['inner'], w / w.sum())


def test_radio_response_normalised(sp):
    r = sp.radio(-0.7)
    const = sp.const
    nu = np.array([90e9, 150e9, 220e9])
    ref = (nu / 1e11) ** -0.7 / tsz_sed.dB_dT(nu, const['T_cmb'], const)
    assert r[0] == 1. and np.allclose(r, ref / ref[0])


def test_quoted_tol():
    assert FB.quoted_tol('0.655') == (0.655, pytest.approx(5e-4))
    assert FB.quoted_tol('6.9')[1] == pytest.approx(0.05)


def test_run_refuses_existing_output(tmp_path):
    cfg = {'hole_compare_config': 'configs/tsz/hole_compare.yaml', 'output': {'out_dir': str(tmp_path)}}
    if not os.path.isfile(FB.resolve(cfg['hole_compare_config'])):
        pytest.skip('hole_compare config not present')
    assert FB.run(cfg, __file__, out_dir=str(tmp_path), figures=False, log=lambda *a: None) == 2


def test_sum_route_profile_bound_coverage(sp):
    """Coverage of the sum route's profile interval of y with beta profiled over a grid (Delta chi2 <= 4): inject at
    beta = 1.5, scan, count how often the interval and its upper end cover the truth (Gaussian: 0.954 and 0.977)."""
    rng = np.random.default_rng(11)
    C = band_cov()
    L = np.linalg.cholesky(C)
    y, D, beta_true = 5e-8, 1.0, 1.5
    truth = sp.columns(['tsz', 'dust'], beta_true, 20.) @ np.array([y, D])
    betas = np.round(np.arange(0., 3.5001, 0.1), 10)
    n_real, cov2, covhi = 400, 0, 0
    for _ in range(n_real):
        d = truth + L @ rng.standard_normal(3)
        S = jk_samples(rng, d, C)
        recs = FB.scan_records('sum', 'p', {'d': d[None], 'S': S[:, None, :]}, sp, ['tsz', 'dust'], betas,
                               [('20', 20.)], [None], STATS)
        sm = FB.summarise(recs, [1., 4.], None)
        cov2 += sm['y_profile_lo_d4'] <= y <= sm['y_profile_hi_d4']
        covhi += y <= sm['y_profile_hi_d4']
    c2, ch = cov2 / n_real, covhi / n_real
    print(f"\n[coverage] sum route, beta profiled on [0, 3.5]: two-sided dchi2<=4 {c2:.3f} (Gaussian 0.954), "
          f"upper end {ch:.3f} (0.977), {n_real} realisations")
    assert 0.92 <= c2 <= 0.985 and ch >= 0.95


def test_radio_fixed_path_recovers_y(sp):
    """tSZ + dust + radio injected; the radio term subtracted at its true amplitude (the radio_fixed path, spread over
    the bins with a template summing to 1): the two-component fit recovers y exactly on both routes."""
    rng = np.random.default_rng(12)
    C = perbin_cov(0.3)
    t = 1. / np.linspace(2.875, 6., 6) ** 2
    t /= t.sum()
    yi, Di, R = np.linspace(3e-8, 1e-8, 6), np.linspace(0.3, 0.1, 6), 0.25
    cols = sp.columns(['tsz', 'dust'], 2.0, 20.)
    sub = np.outer(t, sp.radio(0.0)) * R
    d = np.stack([cols @ np.array([yi[i], Di[i]]) for i in range(6)]) + sub
    S = jk_samples(rng, d.reshape(-1), C).reshape(N, 6, 3)
    for route in ('sum', 'perbin'):
        r = FB.fit_one(route, [('p', d, S)], sp, ['tsz', 'dust'], [2.0], 20., None, STATS, None, [sub])
        assert r['status'] == 'ok' and np.isclose(r['Y']['p'], yi.sum(), rtol=1e-8) and r['chi2'] < 1e-12
        r0 = FB.fit_one(route, [('p', d, S)], sp, ['tsz', 'dust'], [2.0], 20., None, STATS)
        assert abs(r0['Y']['p'] / yi.sum() - 1.) > 0.05      # without the subtraction y is biased


def test_radio_limit_clamped_at_zero(sp):
    """A strongly negative fitted radio term gives a negative R + 2 sigma: clamped at 0 and recorded."""
    rng = np.random.default_rng(13)
    C = band_cov(scale=(0.01, 0.01, 0.013))
    d = sp.columns(['tsz', 'dust', 'radio'], 1.8, 20., -0.7) @ np.array([8e-8, 0.5, -0.5])
    S = jk_samples(rng, d, C)
    r = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust', 'radio'], [1.8], 20., -0.7, STATS)
    lim = FB.radio_limit(r, 'p:radio')
    assert lim['R_up_unclamped'] < 0 and lim['R_up'] == 0. and lim['clamped']
    r2 = FB.fit_one('sum', [('p', d[None], S[:, None, :])], sp, ['tsz', 'dust', 'radio'], [1.8], 20., 0.0, STATS)
    assert FB.radio_limit(r2, 'p:radio')['status'] == 'exact'
    bad = dict(r, status='refused_cov', message='test')
    lb = FB.radio_limit(bad, 'p:radio')
    assert np.isnan(lb['R_up']) and lb['status'] == 'refused_cov'


def test_grouped_residual_orientation_pinned(sp):
    """Each block's residual row takes +1 uK in the first band (f090) positively, whatever LAPACK's sign."""
    rng = np.random.default_rng(14)
    C = perbin_cov(0.5)
    d = rng.standard_normal(18) * 0.1
    S = jk_samples(rng, d, C)
    cols = sp.columns(['tsz', 'dust'], 2.0, 20.)
    A = np.kron(np.eye(6), cols)
    blocks = [np.arange(3 * i, 3 * i + 3) for i in range(6)]
    Wh = np.zeros((18, 18))
    for b in blocks:
        Wh[np.ix_(b, b)] = np.linalg.inv(np.linalg.cholesky(FB.jk_cov(S[:, b])))
    O = np.linalg.solve((Wh @ A).T @ (Wh @ A), (Wh @ A).T @ Wh)
    P = FB.grouped_residuals(A, Wh, O, blocks, np.eye(6))
    for i, b in enumerate(blocks):
        assert P[i, b[0]] > 0
        assert np.allclose(P[i, b] @ cols, 0., atol=1e-10 * np.abs(P[i, b]).max() * np.abs(cols).max())


def test_write_table_csv_carries_the_note(tmp_path):
    rows = [{'a': 1.0, 'b': 'x'}]
    paths = FB.write_table(rows, 'tab', str(tmp_path), 'Beam caveat: bands at 1.88 arcmin,\nsimulations at 1.6.')
    with open(paths[0]) as f:
        first, header = f.readline(), f.readline()
    assert first.startswith('# Beam caveat') and '\n' not in first[:-1] and header.strip() == 'a,b'
    assert FB.write_table([], 'empty', str(tmp_path), 'n') == []
    assert not os.path.exists(tmp_path / 'empty.csv')


def test_key_rows_usability_and_labels():
    """A best dust fit with a small PTE makes the bound 'NO'; the per-bin row is labelled a cross-check; dof-0
    columns say they are not bounds."""
    def row(route, chi2_min, tl='all'):
        return {'sample': 'S', 'route': route, 'part': 'inner', 'family': 'a_dust', 'variant': 'none', 'T_d': tl,
                'dof': 1 if route == 'sum' else 2, 'dof_after_beta': 0 if route == 'sum' else 1,
                'chi2_min': chi2_min, 'chi2_ref': chi2_min, 'beta_best_at_edge': False, 'grid_limited_d4': 'no',
                'ratio_ref': 0.3, 'ratio_central_max_d4': 0.5, 'ratio_profile_hi_d4': 0.55, 'beta_lo_d4': 1.,
                'beta_hi_d4': 2.}
    cmb = {'sample': 'S', 'route': 'sum', 'part': 'inner', 'family': 'c_cmb', 'variant': 'none', 'T_d': 'all',
           'ratio_max_any': 0.7, 'ratio_gridmax_plus2sig_prior_driven': 0.9}
    summ = [row('sum', 0.5), row('sum', 0.5, 'six'), row('perbin', 9.0), row('perbin', 9.0, 'six'), cmb]
    k = FB.key_rows(summ, 'S', 'sum', [], 'sum', 0.01)[0]
    assert k['role'] == 'bound' and k['dust: bound usable'] == 'NO'
    assert any('not a bound' in c for c in k)
    assert k['CMB term (dof 0, prior-driven, not a bound): grid max + 2 sigma'] == 0.9
    summ[2]['chi2_min'] = 0.5
    assert FB.key_rows(summ, 'S', 'sum', [], 'sum', 0.01)[0]['dust: bound usable'] == 'yes'
    assert FB.key_rows(summ, 'S', 'perbin', [], 'sum', 0.01)[0]['role'].startswith('cross-check')
