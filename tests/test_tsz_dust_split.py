"""Tests of the dust / star-formation split (desi/spec_Y3/tsz_dust_split.py): the leakage regression and its
delete-one jackknife error (planted slope recovered with correct coverage over many realisations; no leakage gives a
slope consistent with zero), the flag when the proxy does not separate T220, group order and proxy medians, the
residual-mass systematic, missing inputs reported rather than fatal, and the three-band routes.

Synthetic joint-group files only (pytest tmp_path), built as tsz_stack.py writes them: P i.i.d. per-patch
contributions m_p per (member, map, bin), the value their mean and the jackknife samples the delete-one means
(sum m - m_p) / (P - 1), with a component shared by every member (the common random term and map noise); they pass
tsz_joint_io.load_tsz_group(check=True).
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_dust_split.py
"""
import csv
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_dust_split as ds  # noqa: E402
import tsz_joint_io as tj  # noqa: E402

YMAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0']
BANDS = {'f090': 'band-f090', 'f150': 'band-f150', 'f220': 'band-f220'}
MAPS = YMAPS + [BANDS[b] for b in ('f090', 'f150', 'f220')]
RADII = np.array([1., 1.625, 2.25, 2.875, 3.5, 4.125, 4.75, 5.375, 6.])
OUTER = RADII >= 2.875
PASSBAND_DIR = '/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/passbands/processed'


##################################################################################
# synthetic inputs

def delete_one(m):
    """Value (mean over patches) and delete-one samples of per-patch contributions m (P, ...)."""
    P = len(m)
    tot = m.sum(axis=0)
    return tot / P, (tot[None] - m) / (P - 1)


def patch_contrib(rng, mu, P, sig_own, sig_shared):
    """(P, S, K, n) per-patch contributions with mean mu (S, K, n): own noise per member plus a shared term.
    Scaled by sqrt(P) so the mean over patches has noise sig / 1 (order of sig)."""
    S = mu.shape[0]
    shared = rng.normal(size=(P, 1) + mu.shape[1:]) * sig_shared
    own = rng.normal(size=(P,) + mu.shape) * sig_own
    return mu[None] + np.sqrt(P) * (own + shared)


def write_group(path, selections, mu, rng, P=80, sig_own=None, sig_shared=None, n_boot=100, radii=RADII,
                filter_type='DSigma_lensing', r_hole=None):
    """A joint-group file with members' mean profiles mu (S, K, n) [map order MAPS]."""
    S, K, n = mu.shape
    if sig_own is None:
        sig_own = np.ones((K, n)) * np.array([1e-8, 1e-8, 0.05, 0.05, 0.05])[:, None]
    if sig_shared is None:
        sig_shared = 0.5 * sig_own
    m = patch_contrib(rng, mu, P, sig_own, sig_shared)
    prof, samp = delete_one(m)
    full_m = m.mean(axis=1)                        # equal-size members: the full sample is their mean
    fprof, fsamp = delete_one(full_m)
    cj = tj.jackknife_covariance(samp)
    fcj = tj.jackknife_covariance(fsamp)
    both = np.concatenate([samp.reshape(P, -1), fsamp.reshape(P, -1)], axis=1)
    cross = tj.jackknife_covariance(both)[:S * K * n, S * K * n:]
    meta = {'n_patch': P, 'group': os.path.basename(path), 'selections': list(selections)}
    extra = {} if r_hole is None else {'r_hole_arcmin': r_hole}
    np.savez(path, **extra, meta=json.dumps(meta), profile=prof, profile_data=prof.copy(), jk_samples=samp, cov_jk=cj,
             cov_boot=cj.copy(), jk_patch_ids=np.arange(P), random_profile=np.zeros((K, n)),
             random_jk_samples=np.zeros((P, K, n)), random_cov_jk=np.zeros((K * n,) * 2),
             random_cov_boot=np.zeros((K * n,) * 2), full_profile=fprof, full_profile_data=fprof.copy(),
             full_jk_samples=fsamp, full_cov_boot=fcj, full_cov_boot_cross=cross,
             selections=np.array(selections), counts=np.full((S, K), 1000.), full_counts=np.full(K, 1000. * S),
             random_counts=np.full(K, 5000. * S), jk_centres=rng.normal(size=(P, 3)), n_patch=P, n_patch_fitted=P,
             n_boot=n_boot, RApArcmin=radii, filterType=filter_type, map_tags=np.array(MAPS))
    tj.load_tsz_group(path)                        # the reader's own consistency checks
    return path


def outer_profile(total, radii=RADII):
    """A profile whose sum over the outer bins is total (spread evenly), zero inside."""
    outer = radii >= 2.875
    p = np.zeros(len(radii))
    p[outer] = total / outer.sum()
    return p


def split_mu(T220, y, radii=RADII):
    """mu (G, K, n) with outer sums T220_g on f220, y_g on both y maps, smooth f090 / f150."""
    G = len(T220)
    mu = np.zeros((G, len(MAPS), len(radii)))
    for g in range(G):
        mu[g, 0] = outer_profile(y[g], radii)
        mu[g, 1] = outer_profile(y[g], radii)
        mu[g, 2] = outer_profile(-2.0, radii)
        mu[g, 3] = outer_profile(-1.0, radii)
        mu[g, 4] = outer_profile(T220[g], radii)
    return mu


SPLITS = [{'group': 'dust_dn4000_m40_q4', 'proxy': 'dn4000', 'cells_tag': 'm40', 'n_groups': 4},
          {'group': 'dust_w3w1_m40_q2', 'proxy': 'w3w1', 'cells_tag': 'm40', 'n_groups': 2}]
PROXY_MED = {('dn4000', 4): [1.39, 1.57, 1.71, 1.92], ('w3w1', 2): [-1.09, 1.83]}
LOGM = {('dn4000', 4): [11.273, 11.2788, 11.2805, 11.2816], ('w3w1', 2): [11.2794, 11.2776]}
MASS_BINS = ['mstar-pct0-20', 'mstar-pct20-40', 'mstar-pct40-60', 'mstar-pct60-80', 'mstar-pct80-90', 'mstar-pct90-100']
MASS_LOGM = [11.0, 11.18, 11.28, 11.38, 11.48, 11.65]


def members(split):
    return [f"dust-{split['proxy']}-m40-q{k}of{split['n_groups']}" for k in range(split['n_groups'])]


def make_cfg(tmp, sed=False):
    cfg = {
        'output': {'out_dir': str(tmp / 'out'), 'figure_copy_root': None, 'figure_prefix': 'dust_split_'},
        'paths': {'tsz_root': str(tmp)},
        'samples': ['LRG_z9'], 'cat_names': {'LRG_z9': 'CAT9'},
        'filters': [{'name': 'DSigma_lensing', 'label': 'v2', 'group_file': '{tsz_root}/g/{sample}_{group}.npz'}],
        'splits': SPLITS,
        'mass': {'group': 'mstar_pct', 'json': '{tsz_root}/mass_pct_{cat}.json'},
        'selections_summary': {'groups_csv': '{tsz_root}/groups.csv', 'matching_csv': '{tsz_root}/matching.csv',
                               'selection_file': '{tsz_root}/sel/{cat}/{sel}.npz'},
        'data': {'r_min': 2.875, 'inner_filters': ['DSigma_lensing'], 'ymaps': YMAPS, 'bands': BANDS},
        'sed': None,
        'ksz': {'file': '{tsz_root}/ksz/{sample}/{filter}/ksz_hole.npz', 'conventions': ['catalogue_mean'],
                'figure_convention': 'catalogue_mean'},
        'regression': {'separation_snr_min': 3.0, 'x': ['T:f220', 'D:L1six', 'D:L1free_outer6'],
                       'y': ['y:nilc-fid', 'y:nilc-cib_b1.6_T24.0', 'L1six', 'L1free_outer6', 'ydiff:fid-cib'],
                       'usable_snr_min': 5.0},
        'ratio': {'y': ['y:nilc-fid', 'L1six']},
        'retained': {'routes': ['y:nilc-fid', 'L1six', 'T:f220', 'D:L1six', 'tau']},
        'figures': {'tracers': ['y:nilc-fid', 'ydiff:fid-cib', 'L1six', 'T:f220', 'tau']},
    }
    if sed:
        cfg['sed'] = {'constants': 'codata', 'dust_convention': 'eq13', 'nu_ref_ghz': 220.0,
                      'passband_dir': PASSBAND_DIR, 'passband_arrays': {'f090': 'pa5', 'f150': 'pa5', 'f220': 'pa4'},
                      'passband_convention': 'rj', 'free_td': 20.0, 'beta_grid': {'start': 0.5, 'stop': 3.5, 'step': 0.01},
                      'fit_summary': '{tsz_root}/fit_summary.csv', 'six_variant': 'six'}
        with open(tmp / 'fit_summary.csv', 'w') as f:
            f.write('sample,variant,beta,T_d_obs\nLRG_z9,six,1.7,16.5\n')
    return cfg


def write_summaries(tmp):
    with open(tmp / 'groups.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['cells_tag', 'cat_name', 'proxy', 'n_groups', 'group', 'n', 'proxy_median', 'logmstar_mean',
                    'z_mean', 'sigma_w3_median', 'abs_b_median'])
        for (p, G), med in PROXY_MED.items():
            for k in range(G):
                w.writerow(['m40', 'CAT9', p, G, k, 1000, med[k], LOGM[(p, G)][k], 1.0, 35.0, 52.0])
    with open(tmp / 'matching.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['cat_name', 'proxy', 'cells_tag', 'n_groups', 'max_dmean_logmstar', 'max_dmean_z'])
        for (p, G) in PROXY_MED:
            w.writerow(['CAT9', p, 'm40', G, 0.0086, 0.0008])
    with open(tmp / 'mass_pct_CAT9.json', 'w') as f:
        json.dump({'bins': [{'sel_name': s, 'logmstar_mean': m} for s, m in zip(MASS_BINS, MASS_LOGM)]}, f)


def write_inputs(tmp, rng, T220_q4, y_q4, T220_q2, y_q2, mass_y=None, shuffle=False, P=80, y_sig=1e-8):
    sig = np.ones((len(MAPS), len(RADII))) * np.array([y_sig, y_sig, 0.05, 0.05, 0.05])[:, None]
    os.makedirs(tmp / 'g', exist_ok=True)
    for split, T, y in ((SPLITS[0], T220_q4, y_q4), (SPLITS[1], T220_q2, y_q2)):
        sels = members(split)
        mu = split_mu(T, y)
        if shuffle:
            perm = rng.permutation(len(sels))
            while np.all(perm == np.arange(len(sels))):
                perm = rng.permutation(len(sels))
            sels, mu = [sels[i] for i in perm], mu[perm]
        write_group(str(tmp / 'g' / f"LRG_z9_{split['group']}.npz"), sels, mu, rng, P=P, sig_own=sig)
    if mass_y is not None:
        write_group(str(tmp / 'g' / 'LRG_z9_mstar_pct.npz'), MASS_BINS, split_mu([0.5] * 6, mass_y), rng, P=P,
                    sig_own=sig)
    write_summaries(tmp)


def rows(res, table, **kw):
    return [r for r in res['tables'][table] if all(r.get(k) == v for k, v in kw.items())]


##################################################################################
# the leakage regression: calibration on synthetic delete-one samples

def simulate_split(rng, s_true, P=100, G=4, dT=(0., 1., 2., 3.), sig_T=0.3, sig_y=0.3, rho=0.5):
    """Per-patch contributions of (T_g, y_g) for G groups and the full sample, y = 1 + s T planted per group; the
    noise of T and y correlated (rho) and partly shared between groups. Returns delete-one stats."""
    T0 = np.asarray(dT[:G], float) + 5.
    y0 = 1. + s_true * T0
    shared = rng.normal(size=(P, 1, 2))
    own = rng.normal(size=(P, G, 2))
    L = np.linalg.cholesky(np.array([[1., rho], [rho, 1.]]))
    noise = (0.6 * shared + 0.8 * own) @ L.T
    mT = T0[None] + np.sqrt(P) * sig_T * noise[..., 0]
    my = y0[None] + np.sqrt(P) * sig_y * noise[..., 1]
    Tv, Ts = delete_one(mT)
    yv, ys = delete_one(my)
    Fv, Fs = delete_one(mT.mean(axis=1))
    Gv, Gs = delete_one(my.mean(axis=1))
    return Tv, Ts, yv, ys, Fv, Fs, Gv, Gs


@pytest.mark.parametrize('s_true,G', [(-0.2, 4), (0.0, 4), (-0.2, 2)])
def test_leakage_coverage(s_true, G):
    """Planted slope (and no leakage) recovered without bias; the delete-one jackknife error of s is calibrated:
    68% coverage within binomial errors and std(s_hat) / mean(err) within 15%."""
    rng = np.random.default_rng(12345 + G + int(10 * abs(s_true)))
    N = 400
    dT = (0., 1., 2., 3.) if G == 4 else (0., 3.)
    s_hat, err = np.empty(N), np.empty(N)
    for i in range(N):
        Tv, Ts, yv, ys, Fv, Fs, Gv, Gs = simulate_split(rng, s_true, G=G, dT=dT)
        r = ds.leakage_fit(Tv, Ts, yv, ys, Fv, Fs, Gv, Gs, 3.)
        s_hat[i], err[i] = r['s'], r['s_err']
        assert r['separated']
    pull = (s_hat - s_true) / err
    cover = np.mean(np.abs(pull) < 1.)
    tol = 3. * np.sqrt(0.6827 * 0.3173 / N)
    assert abs(cover - 0.6827) < tol, (cover, tol)
    assert abs(np.std(s_hat) / np.mean(err) - 1.) < 0.15, (np.std(s_hat), np.mean(err))
    assert abs(np.mean(s_hat) - s_true) < 4. * np.std(s_hat) / np.sqrt(N)


def test_leakage_bias_fraction():
    """bias = s x_full and bias_frac = s x_full / y_full with jackknife errors from the same patches."""
    rng = np.random.default_rng(7)
    Tv, Ts, yv, ys, Fv, Fs, Gv, Gs = simulate_split(rng, -0.1, sig_T=0.05, sig_y=0.05)
    r = ds.leakage_fit(Tv, Ts, yv, ys, Fv, Fs, Gv, Gs, 3.)
    assert r['bias'] == pytest.approx(r['s'] * Fv)
    assert r['bias_frac'] == pytest.approx(r['s'] * Fv / Gv)
    s_i = ds.ols_slope(Ts, ys)
    assert r['bias_frac_err'] == pytest.approx(np.sqrt(ds.jk_var(s_i * Fs / Gs)))
    assert abs(r['s'] + 0.1) < 4 * r['s_err']
    assert 0.9 < r['x_reliability'] <= 1.
    # halves: s is the ratio of differences exactly
    r2 = ds.leakage_fit(Tv[[0, 3]], Ts[:, [0, 3]], yv[[0, 3]], ys[:, [0, 3]], Fv, Fs, Gv, Gs, 3.)
    assert r2['s'] == pytest.approx((yv[3] - yv[0]) / (Tv[3] - Tv[0]))


def test_not_separated_flag():
    """A proxy that does not separate T220: separated False (its delete-one slopes are a ratio of noise)."""
    rng = np.random.default_rng(3)
    Tv, Ts, yv, ys, Fv, Fs, Gv, Gs = simulate_split(rng, -0.2, dT=(0., 0., 0., 0.))
    r = ds.leakage_fit(Tv, Ts, yv, ys, Fv, Fs, Gv, Gs, 3.)
    assert not r['separated'] and abs(r['dx_snr']) < 3.


def covers(r, s_true, level):
    lo, hi, kind = r[f'fieller{level}_lo'], r[f'fieller{level}_hi'], r[f'fieller{level}_kind']
    if kind == 'bounded':
        return lo <= s_true <= hi
    if kind == 'unbounded: all slopes':
        return True
    return s_true <= lo or s_true >= hi


def test_fieller_sets():
    """Fieller: with negligible noise in dx the 68% set is dy / dx +- err(dy) / dx; with dx consistent with zero the
    set is unbounded."""
    lo, hi, kind = ds.fieller(10., 5., 1e-12, 0.25, 0., 1.)
    assert kind == 'bounded' and lo == pytest.approx(0.45) and hi == pytest.approx(0.55)
    assert ds.fieller(0.5, 5., 1., 0.25, 0., 1.)[2].startswith('unbounded')
    assert ds.fieller(0.5, 0.1, 1., 1., 0., 1.)[2] == 'unbounded: all slopes'


def test_fieller_low_separation_calibration():
    """Halves at |dx|/err about 4: the Fieller 68% and 95% sets cover the planted slope at their nominal rates (the
    delete-one error over-covers there)."""
    rng = np.random.default_rng(2024)
    N, s_true = 600, -0.2
    R = [ds.leakage_fit(*simulate_split(rng, s_true, G=2, dT=(0., 1.4)), 3., 5., n_mc=0) for _ in range(N)]
    assert 3.5 < np.median([r['dx_snr'] for r in R]) < 5.
    for level, p in ((68, 0.6827), (95, 0.95)):
        c = np.mean([covers(r, s_true, level) for r in R])
        assert abs(c - p) < 3. * np.sqrt(p * (1 - p) / N), (level, c)
    assert not any(r['usable'] for r in R if abs(r['dx_snr']) < 5.)
    assert all(np.isnan(r['x_reliability']) for r in R if not r['separated'])


def test_negative_correlation_calibration():
    """Noise of x and y anticorrelated (-0.7, as the fitted y and D of a three-band fit), no leakage, |dx|/err about 4.4.
    Quartiles: s is pulled towards the negative noise slope, as null_expectation_mc predicts, and s_bc is unbiased.
    Halves: the second-order bias of the ratio has the opposite sign, again as null_expectation_mc predicts. Fieller
    68% coverage holds in both."""
    for G, dT, sign in ((4, (0., .5, 1., 1.5), -1.), (2, (0., 1.5), 1.)):
        rng = np.random.default_rng(77 + G)
        N = 400
        R = [ds.leakage_fit(*simulate_split(rng, 0., G=G, dT=dT, rho=-0.7), 3., 5., n_mc=2000, mc_seed=i)
             for i in range(N)]
        g = lambda k: np.array([r[k] for r in R], float)
        sh, null_mc, sbc = g('s'), g('null_expectation_mc'), g('s_bc')
        se = np.std(sh) / np.sqrt(N)
        assert np.all(g('noise_slope') < 0) and np.mean(g('corr_dx_dy')) < -0.5
        assert sign * np.mean(sh) > 3. * se, (G, np.mean(sh), se)                 # the pull, with its sign
        assert sign * np.mean(null_mc) > 0 and abs(np.mean(sh) - np.mean(null_mc)) < 4. * se + 0.4 * abs(np.mean(null_mc))
        if G == 4:
            assert abs(np.mean(sbc)) < 3.5 * np.std(sbc) / np.sqrt(N)
        c = np.mean([covers(r, 0., 68) for r in R])
        assert abs(c - 0.6827) < 3. * np.sqrt(0.6827 * 0.3173 / N), (G, c)


def test_ratio_stat_and_dropped_route(tmp_path):
    """y / tau per group: joint jackknife on shared patches, delta method otherwise; a route with non-finite weights
    in part of a region is dropped and reported."""
    rng = np.random.default_rng(9)
    P, G = 60, 2
    num_v, num_s = delete_one(4. + rng.normal(size=(P, G + 1)) * np.sqrt(P) * 0.1)
    den_v, den_s = delete_one(2. + rng.normal(size=(P, G + 1)) * np.sqrt(P) * 0.1)
    a = {'value': num_v, 'samples': num_s, 'patch_ids': np.arange(P), 'patch_key': 'A'}
    b = {'value': den_v, 'samples': den_s, 'patch_ids': np.arange(P), 'patch_key': 'B'}
    r = ds.ratio_stat(a, b, G)
    assert not r['joint'] and r['value'] == pytest.approx(num_v / den_v)
    want = np.sqrt(ds.jk_var(num_s[:, 0]) / den_v[0] ** 2 + num_v[0] ** 2 * ds.jk_var(den_s[:, 0]) / den_v[0] ** 4)
    assert r['err'][0] == pytest.approx(want, rel=1e-6)
    b['patch_key'] = 'A'
    rj = ds.ratio_stat(a, b, G)
    assert rj['joint'] and rj['hilo'] == pytest.approx(num_v[1] / den_v[1] - num_v[0] / den_v[0])
    assert rj['hilo_err'] == pytest.approx(np.sqrt(ds.jk_var(num_s[:, 1] / den_s[:, 1] - num_s[:, 0] / den_s[:, 0])))
    # a dropped route
    p = write_group(str(tmp_path / 'g.npz'), members(SPLITS[1]), split_mu([1., 2.], [1e-7, 1e-7]), rng)
    g = tj.load_tsz_group(p)
    ext = ds.ext_stat(g)
    A = np.zeros((len(RADII), len(ext.value)))
    B = A.copy()
    B[OUTER.nonzero()[0][0], 0] = np.nan
    missing = []
    q = ds.tsz_region_stats(g, ext, {'ok': [A, A, A], 'bad': [A, B, A], 'undefined': [A + np.nan] * 3}, 'outer',
                            2.875, missing, 'X')
    assert 'ok' in q and 'bad' not in q and 'undefined' not in q
    assert missing == ['X/outer: route bad dropped (non-finite weights)']


def test_group_order_rules():
    assert ds.group_order(['a-q2of4', 'a-q0of4', 'a-q3of4', 'a-q1of4'], 4) == [1, 3, 0, 2]
    with pytest.raises(ValueError):
        ds.group_order(['a-q0of4', 'a-q1of4', 'a-q1of4', 'a-q3of4'], 4)
    with pytest.raises(ValueError):
        ds.group_order(['a-q0of2', 'a-q1of2'], 4)
    with pytest.raises(ValueError):
        ds.group_order(['a-q0of2', 'b'], 2)


##################################################################################
# end to end on synthetic joint files

def test_end_to_end_planted(tmp_path):
    """Planted leakage recovered from the files; group order from the names (files written shuffled), proxy medians
    from the summary; the inner region exists for the v2 filter; the mass systematic; missing kSZ reported."""
    rng = np.random.default_rng(11)
    s = -2e-8                                       # y per uK
    T4 = np.array([1.0, 2.0, 3.0, 4.0])
    y4 = 1e-7 + s * (T4 - T4.mean())
    T2 = np.array([1.0, 4.0])
    y2 = 1e-7 + s * (T2 - T2.mean())
    mass_y = 1e-7 + 2e-7 * (np.array(MASS_LOGM) - 11.3)     # dy / dlogM* = 2e-7
    write_inputs(tmp_path, rng, T4, y4, T2, y2, mass_y=mass_y, shuffle=True, y_sig=2e-9)
    res = ds.run(make_cfg(tmp_path), figures=True, figure_copy=False, log=lambda *a: None)
    # groups in q order with increasing proxy medians
    gr = rows(res, 'groups', split='dust_dn4000_m40_q4', region='outer', tracer='T:f220')
    assert [r['group'] for r in gr] == [0, 1, 2, 3, 'full']
    assert [r['selection'] for r in gr[:4]] == members(SPLITS[0])
    assert [r['sel_proxy_median'] for r in gr[:4]] == PROXY_MED[('dn4000', 4)]
    for r, t in zip(gr[:4], T4):
        assert abs(r['value'] - t) < 4 * r['err_jk']
    # differences: hilo = q3 - q0
    d = rows(res, 'differences', split='dust_dn4000_m40_q4', region='outer', tracer='T:f220')[0]
    assert abs(d['hilo'] - 3.0) < 4 * d['hilo_err_jk'] and d['hilo_snr'] > 5
    assert d['match_max_dmean_logmstar'] == pytest.approx(0.0086)
    # the leakage slope
    for split in ('dust_dn4000_m40_q4', 'dust_w3w1_m40_q2'):
        lk = rows(res, 'leakage', split=split, region='outer', x='T:f220', y='y:nilc-fid')[0]
        assert lk['separated'] and lk['usable'] and lk['flag'] == ''
        assert abs(lk['s'] - s) < 4 * lk['s_err'], (lk['s'], lk['s_err'])
        assert lk['s_snr'] < -5, lk['s_snr']                # decisive: a sign flip fails here
        assert lk['fieller95_kind'] == 'bounded' and lk['fieller95_hi'] < 0 < lk['fieller95_hi'] - lk['fieller95_lo']
    # the map difference: the planted y is the same on both maps, so ydiff:fid-cib is flat
    dd = rows(res, 'differences', split='dust_dn4000_m40_q4', region='outer', tracer='ydiff:fid-cib')[0]
    assert abs(dd['hilo']) < 4 * dd['hilo_err_jk']
    pdiff = rows(res, 'profile_differences', split='dust_dn4000_m40_q4', tracer='y:nilc-fid')
    assert [r['R0_arcmin'] for r in pdiff] == list(RADII)
    assert sum(r['hilo'] for r in pdiff) == pytest.approx(
        rows(res, 'differences', split='dust_dn4000_m40_q4', region='outer', tracer='y:nilc-fid')[0]['hilo']
        + rows(res, 'differences', split='dust_dn4000_m40_q4', region='inner', tracer='y:nilc-fid')[0]['hilo'])
    run_json = json.loads((tmp_path / 'out' / 'run.json').read_text())
    assert 'dirty' in run_json and 'commit' in run_json
    pw = rows(res, 'proxy_works', split='dust_dn4000_m40_q4', region='outer', x='T:f220')[0]
    assert pw['separated']
    # no three-band routes without sed; the inner region exists (signal zero there)
    assert not rows(res, 'leakage', x='D:L1six')
    assert rows(res, 'groups', region='inner', tracer='y:nilc-fid')
    # the mass systematic: slope from the six bins, expected difference = slope x dlogM
    ms = rows(res, 'mass_slope', region='outer', tracer='y:nilc-fid')[0]
    assert abs(ms['slope'] - 2e-7) < 4 * ms['slope_err_jk']
    g3 = rows(res, 'groups', split='dust_dn4000_m40_q4', region='outer', tracer='y:nilc-fid', group=3)[0]
    dlm = LOGM[('dn4000', 4)][3] - LOGM[('dn4000', 4)][0]
    assert g3['dlogmstar_vs_lowest'] == pytest.approx(dlm)
    assert g3['mass_expected_diff_vs_lowest'] == pytest.approx(ms['slope'] * dlm)
    # missing kSZ is reported, not fatal; outputs written
    assert any('kSZ' in m and 'missing' in m for m in res['missing'])
    out = tmp_path / 'out'
    for f in ('groups.csv', 'differences.csv', 'leakage.csv', 'proxy_works.csv', 'mass_slope.csv', 'README.md',
              'missing.md', 'run.json', 'figures/dust_split_LRG_z9_groups.png', 'figures/dust_split_LRG_z9_y_vs_T220.png'):
        assert (out / f).exists(), f


def test_end_to_end_no_leakage_and_no_separation(tmp_path):
    """No leakage: s consistent with zero. A proxy that does not separate T220: flagged as unconstrained."""
    rng = np.random.default_rng(5)
    T4 = np.array([1.0, 2.0, 3.0, 4.0])
    y4 = np.full(4, 1e-7)
    T2 = np.array([2.0, 2.0])                       # the halves do not separate T220
    y2 = np.array([1e-7, 1.2e-7])
    write_inputs(tmp_path, rng, T4, y4, T2, y2)
    res = ds.run(make_cfg(tmp_path), figures=False, log=lambda *a: None)
    lk = rows(res, 'leakage', split='dust_dn4000_m40_q4', region='outer', x='T:f220', y='y:nilc-fid')[0]
    assert lk['separated'] and abs(lk['s']) < 4 * lk['s_err']
    lk2 = rows(res, 'leakage', split='dust_w3w1_m40_q2', region='outer', x='T:f220', y='y:nilc-fid')[0]
    assert not lk2['separated'] and 'does not separate' in lk2['flag']
    pw = rows(res, 'proxy_works', split='dust_w3w1_m40_q2', region='outer', x='T:f220')[0]
    assert not pw['separated']
    # the mass group is absent: reported, no mass columns
    assert any('mstar_pct' in m for m in res['missing'])
    assert 'mass_expected_hilo' not in rows(res, 'differences', split='dust_dn4000_m40_q4', tracer='y:nilc-fid')[0]


def test_missing_inputs_not_fatal(tmp_path, monkeypatch):
    """No group files, no summaries, no kSZ, a stack config without the group: listed, nothing raised."""
    cfg = make_cfg(tmp_path)
    cfg['samples'] = ['LRG_z9', 'BGS']
    cfg['cat_names']['BGS'] = 'DESIY3_BGS'
    # hermetic: a stack config exists for BGS only (in tmp_path), and its resolution says the dust groups are not in it
    (tmp_path / 'stack_BGS.yaml').write_text('{}\n')
    cfg['filters'] = [{'name': 'DSigma_lensing', 'label': 'v2', 'stack_config': '{tsz_root}/stack_{sample}.yaml'}]

    def fake_group_path(config, group, *a, **k):
        assert str(config).startswith(str(tmp_path))
        raise KeyError(f"joint group {group!r}: 0 files in the config")
    monkeypatch.setattr(ds.tj, 'tsz_group_path', fake_group_path)
    res = ds.run(cfg, figures=True, figure_copy=False, log=lambda *a: None)
    assert any('groups_csv' in m for m in res['missing'])
    assert any('LRG_z9' in m and 'stack config' in m for m in res['missing'])
    assert any(m.startswith('BGS/DSigma_lensing/dust_') for m in res['not_configured'])
    text = (tmp_path / 'out' / 'missing.md').read_text()
    assert 'Not configured' in text and 'LRG_z9' in text
    assert all(not v for v in res['tables'].values())
    assert any('BGS/DSigma_lensing/mstar_pct' in m for m in res['not_configured'])


@pytest.mark.skipif(not os.path.isdir(PASSBAND_DIR), reason='ACT passbands not available')
def test_three_band_routes(tmp_path):
    """With the three-band fits: L1six, D:L1six, L1free_outer6 (beta of the full sample for every group) present, the
    regression on D runs, and the y route equals the operator applied to the profile (checked inside the script)."""
    rng = np.random.default_rng(21)
    T4 = np.array([1.0, 2.0, 3.0, 4.0])
    write_inputs(tmp_path, rng, T4, np.full(4, 1e-7), np.array([1.0, 4.0]), np.full(2, 1e-7), P=80)
    res = ds.run(make_cfg(tmp_path, sed=True), figures=False, log=lambda *a: None)
    tr = {r['tracer'] for r in res['tables']['groups']}
    assert {'L1six', 'D:L1six', 'L1free_outer6', 'D:L1free_outer6'} <= tr
    assert not rows(res, 'groups', region='inner', tracer='L1free_outer6')      # undefined inside
    assert rows(res, 'groups', region='inner', tracer='L1six')
    assert rows(res, 'leakage', x='D:L1six', y='L1six', region='outer')
    diag = [r for r in res['tables']['fit_diagnostics'] if r['route'] == 'L1free_outer6' and r['split'] == 'dust_dn4000_m40_q4']
    assert len({r['beta'] for r in diag}) == 1 and len(diag) == 5               # one beta: the full sample's


@pytest.mark.parametrize('sed', [False, pytest.param(True, marks=pytest.mark.skipif(
    not os.path.isdir(PASSBAND_DIR), reason='ACT passbands not available'))])
def test_hole_filter_files(tmp_path, sed):
    """Central-hole v2 filter files (7 valid bins for the 1.96' hole, 6 for 2.59', r_hole_arcmin) next to the v2
    filter: outer sums over the same six bins, no inner region for the hole filters, planted slope recovered."""
    rng = np.random.default_rng(31)
    s = -2e-8
    T4 = np.array([1.0, 2.0, 3.0, 4.0])
    y4 = 1e-7 + s * (T4 - T4.mean())
    write_inputs(tmp_path, rng, T4, y4, np.array([1.0, 4.0]), np.array([1.03e-7, 0.97e-7]))
    cfg = make_cfg(tmp_path, sed=sed)
    for name, cut, rh in (('DSigma_lensing_hole1.96', 2, 1.96), ('DSigma_lensing_hole2.59', 3, 2.59)):
        d = tmp_path / name
        os.makedirs(d)
        radii = RADII[cut:]
        for split in SPLITS:
            T = T4 if split['n_groups'] == 4 else np.array([1.0, 4.0])
            y = y4 if split['n_groups'] == 4 else np.array([1.03e-7, 0.97e-7])
            write_group(str(d / f"LRG_z9_{split['group']}.npz"), members(split), split_mu(0.5 * T, 0.6 * y, radii), rng,
                        radii=radii, filter_type=name, r_hole=rh)
        cfg['filters'].append({'name': name, 'label': name[-8:], 'group_file': '{tsz_root}/' + name + '/{sample}_{group}.npz'})
    res = ds.run(cfg, figures=True, figure_copy=False, log=lambda *a: None)
    for name, cut in (('DSigma_lensing_hole1.96', 2), ('DSigma_lensing_hole2.59', 3)):
        assert not rows(res, 'groups', filter=name, region='inner')
        pr = rows(res, 'profiles', filter=name, split='dust_dn4000_m40_q4', tracer='T:f220', group=0)
        assert [r['R0_arcmin'] for r in pr] == list(RADII[cut:])
        lk = rows(res, 'leakage', filter=name, split='dust_dn4000_m40_q4', region='outer', x='T:f220', y='y:nilc-fid')[0]
        assert lk['separated'] and abs(lk['s'] - 0.6 / 0.5 * s) < 4 * lk['s_err']
        if sed:
            assert rows(res, 'groups', filter=name, region='outer', tracer='L1six')
            assert rows(res, 'profiles', filter=name, tracer='L1free_outer6', group='full')
    assert rows(res, 'groups', filter='DSigma_lensing', region='inner')
    # retained fraction per group: planted 0.5 on T220 (hole over v2), independent patches (different k-means centres)
    for name in ('DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59'):
        rt = rows(res, 'retained', filter=name, split='dust_dn4000_m40_q4', tracer='T:f220')
        assert [r['group'] for r in rt] == [0, 1, 2, 3, 'full'] and not rt[0]['joint']
        for r in rt:
            assert abs(r['fraction'] - 0.5) < 4 * r['err']


##################################################################################
# lensing in the same groups: halo-mass difference against leakage

LENS_P = 100
LENS_PROFILE = np.array([4.0, 2.6, 2.0, 1.6, 1.4, 1.25, 1.1, 1.0, 0.95])     # shape; scaled per group


def write_lensing(path, total_outer, rng, sig=0.01, jk_hash='abc123', with_jk=True, lm=0.1):
    """A DESIxHSC-Lensing-like product: nine rows whose outer six sum to total_outer (shape LENS_PROFILE), delete-one
    samples of P fields (ds_jk holds ds + ds_lm, as ds_nolm), the jackknife covariance."""
    from astropy.io import fits
    prof = LENS_PROFILE * total_outer / LENS_PROFILE[3:].sum()
    m = prof[None] + np.sqrt(LENS_P) * sig * rng.normal(size=(LENS_P, 9))
    v, s = delete_one(m)
    cov = tj.jackknife_covariance(s)
    cols = [fits.Column(name='rp', format='D', array=np.linspace(0.6, 3.4, 9)),
            fits.Column(name='ds', format='D', array=v), fits.Column(name='ds_lm', format='D', array=np.full(9, lm)),
            fits.Column(name='ds_err', format='D', array=np.sqrt(np.diag(cov))),
            fits.Column(name='cov', format='9D', array=cov)]
    if with_jk:
        cols.append(fits.Column(name='ds_jk', format=f'{LENS_P}D', array=(s + lm).T))
    h = fits.BinTableHDU.from_columns(cols)
    h.header['JK_HASH'] = jk_hash
    h.header['SM_NL'] = 1000
    h.header['SM_NLP'] = 90
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(), h]).writeto(path, overwrite=True)


def lensing_cfg(cfg, tmp):
    L = str(tmp / 'lens')
    cfg['lensing'] = {
        'product': L + '/dust-{proxy}-m40-of{n}/dust-{proxy}-m40-q{k}of{n}/ds_LRG_bin{bin}.fits',
        'stats': L + '/dust-{proxy}-m40-of{n}/dust-{proxy}-m40-q{k}of{n}/stats_LRG_bin{bin}.yaml',
        'joint_cov': L + '/dust-{proxy}-m40-of{n}/joint_cov/jkcov_LRG_bin{bin}.fits',
        'thirds': {'default': L + '/thirds/mbin{k}of3/ds_LRG_bin{bin}.fits'},
        'sample_bin': {'LRG_z9': 9}, 'outer_bins': [3, 4, 5, 6, 7, 8]}
    cfg['mass_vs_leakage'] = {'thirds_group': 'mstar_thirds', 'routes': ['y:nilc-fid', 'ydiff:fid-cib'],
                              'x': ['T:f220'], 'p_fixed': [2.0, 2.5], 'n_mc': 2000}
    return cfg


def write_mass_case(tmp, rng, p_true, leak_hi=0., L4=(10., 11., 12.5, 14.), L2=(10., 13.), hash_q2=('h', 'h')):
    """y_g = A L_g^p_true for the groups and the thirds (no leakage), minus leak_hi on the highest group's y (both
    maps: the map difference stays flat); T220 separated."""
    A = 1.5e-7 / 12. ** p_true
    L3 = np.array([8., 12., 18.])
    T4, T2 = np.array([2.0, 1.6, 1.2, 0.8]), np.array([1.9, 0.9])
    y4 = A * np.array(L4) ** p_true
    y2 = A * np.array(L2) ** p_true
    y4[-1] -= leak_hi
    y2[-1] -= leak_hi
    write_inputs(tmp, rng, T4, y4, T2, y2, y_sig=2e-9)
    write_group(str(tmp / 'g' / 'LRG_z9_mstar_thirds.npz'), [f"mstar-bin{k}of3" for k in range(3)],
                split_mu([1.0] * 3, A * L3 ** p_true), rng,
                sig_own=np.ones((len(MAPS), len(RADII))) * np.array([2e-9, 2e-9, .05, .05, .05])[:, None])
    for split, Ls, hs in ((SPLITS[0], L4, ('h',) * 4), (SPLITS[1], L2, hash_q2)):
        n, px = split['n_groups'], split['proxy']
        for k in range(n):
            d = tmp / 'lens' / f"dust-{px}-m40-of{n}" / f"dust-{px}-m40-q{k}of{n}"
            write_lensing(str(d / 'ds_LRG_bin9.fits'), Ls[k], rng, jk_hash=hs[k])
            (d / 'stats_LRG_bin9.yaml').write_text(
                "lens_selection:\n  group_lenses:\n    stacked: {n: 1000, logmstar_mean: 11.3, z_mean: 0.5}\n"
                "    stacked_with_pairs: {n: 90, logmstar_mean: 11.31, z_mean: 0.51}\n")
    for k in range(3):
        write_lensing(str(tmp / 'lens' / 'thirds' / f"mbin{k}of3" / 'ds_LRG_bin9.fits'), L3[k], rng, with_jk=False)


def test_lensing_reader_and_sums(tmp_path):
    """ds_jk holds ds + ds_lm: the samples are shifted back; group sums, differences and fractions; stats YAML."""
    rng = np.random.default_rng(41)
    cfg = lensing_cfg(make_cfg(tmp_path), tmp_path)
    write_mass_case(tmp_path, rng, 1.7)
    missing = []
    ls = ds.lensing_split(cfg, 'LRG_z9', SPLITS[1], missing)
    assert missing == [] and ls['jk_hash'] == 'h' and ls['P'] == LENS_P
    pr = ls['products'][0]
    assert np.allclose(pr['jk'].mean(axis=0), pr['ds'])
    s = ds.lensing_sums(ls, [3, 4, 5, 6, 7, 8])
    assert s['value'] == pytest.approx([10., 13.], abs=0.1)
    rows, prof = ds.lensing_rows({}, ls, [3, 4, 5, 6, 7, 8])
    assert rows[1]['diff_outer6'] == pytest.approx(s['value'][1] - s['value'][0])
    assert rows[1]['diff_outer6_err'] == pytest.approx(np.sqrt(ds.jk_var(s['samples'][:, 1] - s['samples'][:, 0])))
    assert rows[0]['n_with_pairs'] == 90 and rows[0]['logmstar_mean_with_pairs'] == pytest.approx(11.31)
    assert len(prof) == 18


def test_lensing_refuses_unshared_fields(tmp_path):
    rng = np.random.default_rng(42)
    cfg = lensing_cfg(make_cfg(tmp_path), tmp_path)
    write_mass_case(tmp_path, rng, 1.7, hash_q2=('h', 'other'))
    missing = []
    assert ds.lensing_split(cfg, 'LRG_z9', SPLITS[1], missing) is None
    assert any('refused' in m for m in missing)
    res = ds.run(cfg, figures=False, log=lambda *a: None)
    assert not rows(res, 'mass_vs_leakage', split='dust_w3w1_m40_q2')
    assert rows(res, 'mass_vs_leakage', split='dust_dn4000_m40_q4')


def test_fit_p():
    """p recovered from three exact points; NaN when a sum is not positive."""
    L = np.array([8., 12., 18.])
    y = 2. * L ** 1.8
    ys = y[None] * (1. + 0.001 * np.random.default_rng(1).normal(size=(50, 3)))
    r = ds.fit_p(y, ys, L, (0.01 * L) ** 2)
    assert r['p'] == pytest.approx(1.8) and r['p_err'] < 0.1
    assert np.isnan(ds.fit_p(np.array([-1., 1., 2.]), ys, L, L * 0.)['p'])


@pytest.mark.parametrize('leak', [0., 6e-8])
def test_mass_vs_leakage_end_to_end(tmp_path, leak):
    """A planted halo-mass difference with no leakage (y = A DeltaSigma^p in the groups and the thirds) gives a residual
    consistent with zero with the fitted p; a planted leakage (the highest-proxy group's y lowered on both maps) is
    recovered as the residual, and its leakage slope's 95% Fieller set covers the planted one; the map difference has
    no mass term and no residual."""
    rng = np.random.default_rng(43 if leak else 44)
    cfg = lensing_cfg(make_cfg(tmp_path), tmp_path)
    p_true = 1.7
    write_mass_case(tmp_path, rng, p_true, leak_hi=leak)
    res = ds.run(cfg, figures=True, figure_copy=False, log=lambda *a: None)
    pf = rows(res, 'p_fit', route='y:nilc-fid')[0]
    assert abs(pf['p'] - p_true) < 4 * pf['p_err']
    for split in ('dust_dn4000_m40_q4', 'dust_w3w1_m40_q2'):
        r = rows(res, 'mass_vs_leakage', split=split, route='y:nilc-fid', p_kind='fitted on the thirds')[0]
        assert r['p_tsz_same_patches'] is False or r['p_tsz_same_patches'] is True
        assert abs(r['dy_residual'] + leak) < 3.5 * r['dy_residual_err'], (split, r['dy_residual'], r['dy_residual_err'])
        if leak:
            assert r['dy_residual'] / r['dy_residual_err'] < -3        # decisive: the leakage is detected
            dx = r['T_f220_dx']
            s_true = -leak / dx
            lo, hi, kind = r['T_f220_s95_lo'], r['T_f220_s95_hi'], r['T_f220_s95_kind']
            assert kind == 'bounded' and lo <= s_true <= hi
        else:
            assert abs(r['dlny_residual']) < 3.5 * r['dlny_residual_err']
        md = rows(res, 'mass_vs_leakage', split=split, route='ydiff:fid-cib')[0]
        assert md['p'] == 0 and md['dy_expected'] == 0 and abs(md['dy_residual']) < 4 * md['dy_residual_err']
    assert rows(res, 'lensing_groups', split='dust_dn4000_m40_q4')
    assert (tmp_path / 'out' / 'figures' / 'dust_split_LRG_z9_mass_vs_leakage.png').exists()
