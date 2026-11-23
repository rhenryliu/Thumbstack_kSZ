"""Tests of the data side of the mass-tail test ("Unit N"): the far-from-clusters selections
(desi/spec_Y3/make_tsz_cluster_selections.py), the offline kSZ with both mean-velocity conventions and the joint
bootstrap (tsz_cluster_cut_ksz.py), and the kept/all ratio of the tSZ summary (tsz_cluster_cut_summary.py).
Synthetic inputs only. Run in rhliu_tSZ from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import make_tsz_cluster_selections as mcs  # noqa: E402
import tsz_cluster_cut_ksz as tck  # noqa: E402
import tsz_cluster_cut_summary as tcs  # noqa: E402
import tsz_ksz_joint_resampling as J  # noqa: E402


def haversine_arcmin(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = (np.radians(np.asarray(x, float)) for x in (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2)**2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2)**2
    return np.degrees(2 * np.arcsin(np.sqrt(h))) * 60.


##################################################################################
# Geometry

def test_nearest_separation_against_brute_force():
    rng = np.random.default_rng(1)
    cra, cdec = rng.uniform(0, 360, 50), np.degrees(np.arcsin(rng.uniform(-1, 1, 50)))
    ra, dec = rng.uniform(0, 360, 2000), np.degrees(np.arcsin(rng.uniform(-1, 1, 2000)))
    brute = haversine_arcmin(ra[:, None], dec[:, None], cra[None, :], cdec[None, :]).min(axis=1)
    np.testing.assert_allclose(mcs.nearest_separation(ra, dec, cra, cdec, chunk=333), brute, rtol=1e-9, atol=1e-9)


def test_ra_wrap_poles_and_strict_radius():
    # RA wrap: 0.02 deg apart in RA across 0, at dec 0 and dec 60
    s = mcs.nearest_separation(np.array([359.99, 359.99]), np.array([0., 60.]), np.array([0.01, 0.01]),
                               np.array([0., 60.]))
    np.testing.assert_allclose(s, [1.2, haversine_arcmin(359.99, 60., 0.01, 60.)], rtol=1e-6)
    # near the pole: RA opposite, dec -89.9 on both sides -> 0.2 deg = 12'
    s = mcs.nearest_separation(np.array([0.]), np.array([-89.9]), np.array([180.]), np.array([-89.9]))
    np.testing.assert_allclose(s, [12.], rtol=1e-6)
    # no clusters: everything kept
    assert np.all(np.isinf(mcs.nearest_separation(np.array([1.]), np.array([2.]), np.array([]), np.array([]))))
    # strict: kept only if the separation exceeds r_excl
    sep = np.array([4.999, 5.0, 5.001])
    assert list(sep > 5.) == [False, False, True]


def test_cluster_sets_and_names():
    cl = {'RADeg': np.zeros(5), 'fixed_SNR': np.array([4., 5., 5.1, 7., 3.]),
          'redshift': np.array([0.25, 0.35, 0.5, 0.71, 0.9])}
    assert list(mcs.cluster_set(cl, {'column': None})) == [True] * 5
    assert list(mcs.cluster_set(cl, {'column': 'fixed_SNR', 'min': 5.})) == [False, False, True, True, False]
    assert list(mcs.cluster_set(cl, {'column': None}, [0.4, 0.6], 0.1)) == [False, True, True, False, False]
    assert mcs.selection_name('all', 10.) == 'nocl-all-r10'
    assert mcs.selection_name('snr5', 5., 0.1) == 'nocl-snr5-dz0.1-r5'


def _write_catalogue(path, ra, dec, z):
    cat = np.zeros((len(ra), 24))
    cat[:, 0], cat[:, 1], cat[:, 2] = ra, dec, z
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savetxt(path, cat)


def test_run_writes_selections_that_tsz_stack_accepts(tmp_path):
    import pandas as pd
    import tsz_stack
    rng = np.random.default_rng(4)
    root = tmp_path / 'tsz'
    cl = pd.DataFrame({'row': np.arange(6), 'name': [f'C{i}' for i in range(6)],
                       'RADeg': [10., 10.5, 359.95, 200., 30., 31.], 'decDeg': [0., 0.2, -5., 60., -89.95, -40.],
                       'fixed_SNR': [4., 6., 7., 8., 6., 4.5], 'redshift': [0.5, 0.3, 0.55, 1.5, 0.45, 0.62],
                       'redshiftType': ['spec'] * 6, 'M500c': [2., 3., 4., 5., 6., 7.], 'M500cCal': [2.8, 4.2, 5.6, 7., 8.4, 9.9],
                       'M500cUncorr': [2.2, 3.3, 4.4, 5.5, 6.6, 7.7], 'SNR': [4., 6., 7., 8., 6., 4.5]})
    sidecar = tmp_path / 'clusters.csv'
    cl.to_csv(sidecar, index=False)
    cfg = {'output': {'root': str(root), 'summary_dir': str(root / 'mass_tail' / 'clusters')},
           'clusters': {'sidecar': str(sidecar)},
           'cluster_sets': {'all': {'column': None}, 'snr5': {'column': 'fixed_SNR', 'min': 5.}},
           'radii_arcmin': [5., 10.], 'dz': [0.1], 'data': {'field': 'full', 'filter_cut': 'cut'},
           'positions': ['data', 'random-s1'],
           'reference_filtering': '{tsz_root}/filt/{positions}/{cat_name}/f.npz',
           'samples': {'S1': {'cat': 'TOY', 'z_range': [0.4, 0.6]}}}
    truth = {}
    for pos in cfg['positions']:
        n = 400
        ra = np.concatenate([rng.uniform(9.5, 11, n // 2), rng.uniform(359.8, 360.2, n // 4) % 360,
                             rng.uniform(25, 35, n // 4)])
        dec = np.concatenate([rng.uniform(-0.5, 0.5, n // 2), rng.uniform(-5.2, -4.8, n // 4),
                              rng.uniform(-89.99, -89.9, n // 4)])
        cpath = str(tmp_path / 'cats' / pos / 'TOY' / 'catalog.txt')
        _write_catalogue(cpath, ra, dec, np.full(n, 0.5))
        st = os.stat(cpath)
        fpath = root / 'filt' / pos / 'TOY' / 'f.npz'
        fpath.parent.mkdir(parents=True)
        meta = {'catalogue_file': cpath, 'catalogue_size': st.st_size, 'catalogue_mtime': st.st_mtime}
        np.savez(fpath, filtmap=np.zeros((n, 9)), meta=np.array(json.dumps(meta)))
        truth[pos] = (ra, dec, cpath, meta)
    import yaml
    (tmp_path / 'cfg.yaml').write_text(yaml.safe_dump(cfg))
    rows = mcs.run(cfg, str(tmp_path / 'cfg.yaml'))
    assert len(rows) == 2 * 8
    for pos, (ra, dec, cpath, meta) in truth.items():
        d = haversine_arcmin(ra[:, None], dec[:, None], cl.RADeg.values[None, :], cl.decDeg.values[None, :])
        for sname, cmask in (('all', np.ones(6, bool)), ('snr5', cl.fixed_SNR.values > 5)):
            for dz, zmask in ((None, np.ones(6, bool)), (0.1, (cl.redshift >= 0.3) & (cl.redshift <= 0.7))):
                m = cmask & np.asarray(zmask)
                near = d[:, m].min(axis=1) if m.any() else np.full(len(ra), np.inf)
                for r in (5., 10.):
                    name = mcs.selection_name(sname, r, dz)
                    path = root / 'selections' / pos / 'full_cut' / 'TOY' / f'{name}.npz'
                    keep, smeta = tsz_stack.load_selection(str(path), len(ra), meta)
                    np.testing.assert_array_equal(keep, near > r)
                    assert smeta['n_clusters'] == int(m.sum())
    assert (root / 'mass_tail' / 'clusters' / 'selection_summary.csv').is_file()
    masses = pd.read_csv(root / 'mass_tail' / 'clusters' / 'cluster_mass_percentiles.csv')
    one = masses[(masses.cluster_set == 'snr5') & (masses['sample'] == 'all_z') & (masses['mass'] == 'M500cCal')]
    assert int(one.n.iloc[0]) == 4 and abs(one.min_Msun.iloc[0] - 4.2e14) < 1e6


##################################################################################
# kSZ

def _toy_ksz(n=3000, seed=2, tau=0.3):
    rng = np.random.default_rng(seed)
    vR = rng.normal(40., 300., n)
    v = -(vR - vR.mean()) / J.C_THUMBSTACK
    shape = np.linspace(1., 0.3, 9)
    fm = tau * v[:, None] * shape[None, :] * 1e3 + rng.normal(0, 0.5, (n, 9))
    fk = np.zeros((n, 9))
    fk[:5, -1] = 2.   # point-source flagged
    keep = rng.random(n) > 0.25
    return fm, fk, vR, keep


def test_kept_set_equals_a_direct_stack_of_the_subset():
    fm, fk, vR, keep = _toy_ksz()
    sets = tck.stacked_sets(fm, fk, vR, {'cut': keep})
    m = J.ksz_mask(fm, fk, extra=keep)
    for conv, mean in (('catalogue_mean', vR.mean()), ('subset_mean', vR[keep].mean())):
        v = -(vR - mean) / J.C_THUMBSTACK
        np.testing.assert_allclose(sets[('cut', conv)]['profile'], J.ksz_estimator(fm[m], v[m]), rtol=1e-13)
        np.testing.assert_array_equal(sets[('cut', conv)]['mask'], m)
    full = J.ksz_mask(fm, fk)
    np.testing.assert_allclose(sets['all']['profile'], J.ksz_estimator(fm[full], -(vR[full] - vR.mean()) / 3e5), rtol=1e-13)


def test_joint_bootstrap_is_reproducible_and_parallel_safe():
    fm, fk, vR, keep = _toy_ksz(n=800)
    sets = tck.stacked_sets(fm, fk, vR, {'cut': keep})
    a = tck.joint_bootstrap(fm, sets, 60, 9, nproc=1, batch=7)
    b = tck.joint_bootstrap(fm, sets, 60, 9, nproc=3, batch=7)
    for k in a:
        np.testing.assert_array_equal(a[k], b[k])
    # each resample's 'all' equals the estimator on the resampled objects (counts as repeats)
    union = np.zeros(len(fm), bool)
    for s in sets.values():
        union |= s['mask']
    idx = np.flatnonzero(union)
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(9, spawn_key=(3,))))
    c = np.bincount(rng.integers(0, len(idx), size=len(idx)), minlength=len(idx))
    rows = np.repeat(idx, c)
    rows = rows[sets['all']['mask'][rows]]
    np.testing.assert_allclose(a['all'][3], J.ksz_estimator(fm[rows], sets['all']['v'][rows]), rtol=1e-12)


def test_kept_over_all_error_accounts_for_shared_objects():
    """Over independent samples (new objects, velocities and noise: what a bootstrap over objects mimics), the spread
    of kept/all matches the joint-bootstrap error (to 30%), and is well below what independent errors of the two
    stacks would give."""
    rng = np.random.default_rng(11)
    n = 2000
    shape = np.linspace(1., 0.4, 9)
    outer = np.arange(9) >= 3
    ratios, errs, indep = [], [], []
    for it in range(40):
        vR = rng.normal(0., 300., n)
        v = -(vR - vR.mean()) / J.C_THUMBSTACK
        keep = rng.random(n) > 0.3
        fm = 0.3e3 * v[:, None] * shape[None, :] + rng.normal(0, 0.3, (n, 9))
        fk = np.zeros((n, 9))
        sets = tck.stacked_sets(fm, fk, vR, {'cut': keep})
        b = tck.joint_bootstrap(fm, sets, 200, it, nproc=1)
        r = tck.kept_over_all(sets[('cut', 'catalogue_mean')]['profile'], sets['all']['profile'],
                              b[('cut', 'catalogue_mean')], b['all'], outer)
        ratios.append(r['ratio_outer'])
        errs.append(r['ratio_outer_err'])
        ka, kb = b['all'][:, outer].sum(1), b[('cut', 'catalogue_mean')][:, outer].sum(1)
        rr = r['ratio_outer']
        indep.append(rr * np.hypot(np.std(ka) / ka.mean(), np.std(kb) / kb.mean()))
    spread = np.std(ratios, ddof=1)
    assert abs(np.mean(errs) / spread - 1) < 0.3
    assert np.mean(indep) > 1.5 * np.mean(errs)


##################################################################################
# tSZ kept/all

def test_tsz_ratio_error_from_the_joint_covariance():
    """Synthetic per-object y: the linear-propagation error of kept/all from the joint covariance of the two means
    matches the spread over realisations, and kept/all of a subset with the same mean signal is 1."""
    rng = np.random.default_rng(3)
    n, nrap = 5000, 9
    sig = np.linspace(1., 3., nrap) * 1e-8
    keep = rng.random(n) > 0.2
    outer = np.arange(nrap) >= 3
    a_s, b_s = [], []
    for it in range(300):
        y = sig[None, :] + rng.normal(0, 2e-7, (n, nrap))
        a_s.append(y.mean(0))
        b_s.append(y[keep].mean(0))
    a_s, b_s = np.array(a_s), np.array(b_s)
    cov = np.cov(np.concatenate([a_s, b_s], axis=1), rowvar=False)
    a, b = a_s.mean(0)[None, :], b_s.mean(0)[None, :]
    r = tcs.ratio_with_error(a, b, cov, 0, 1, outer)
    ratios = b_s[:, outer].sum(1) / a_s[:, outer].sum(1)
    assert abs(r['ratio'] - 1) < 0.01
    assert abs(r['ratio_err'] / np.std(ratios, ddof=1) - 1) < 0.15
    # two maps: map 1 reads its own blocks of the (a maps, b maps) layout
    a2, b2 = np.vstack([a, 2 * a]), np.vstack([b, 3 * b])
    cov2 = np.zeros((4 * nrap, 4 * nrap))
    r2 = tcs.ratio_with_error(a2, b2, cov2, 1, 2, outer)
    assert abs(r2['ratio'] - 1.5 * b[0][outer].sum() / a[0][outer].sum()) < 1e-12 and r2['ratio_err'] == 0.


def test_summary_end_to_end(tmp_path):
    """tsz_cluster_cut_summary.run on fabricated stack files of the tsz_stack layout, a selection summary and a
    kSZ table: the tables, the figure and its copy are written, and kept/all is read from profile_b / profile_a."""
    import datetime
    import pandas as pd
    root = tmp_path / 'tsz'
    tags = ['ymap', 'f090']
    radii = np.linspace(1., 6., 9)
    sdir = root / 'stacks' / 'S1'
    sdir.mkdir(parents=True)
    a = np.vstack([np.linspace(1, 3, 9), np.linspace(-1, -2, 9)])
    b = 0.8 * a
    cov = np.eye(4 * 9) * 1e-4
    np.savez(sdir / 'CAT_data-minus-random-s1+s2_nocl-all-r10-minus-all_none.npz', profile_a=a, profile_b=b,
             cov_jk_joint=cov, pte_jk=np.array([0.5, 0.4]), map_tags=np.array(tags), RApArcmin=radii)
    for f in ('CAT_random-s1+s2_none.npz', 'CAT_random-s1+s2_nocl-all-r10_none.npz'):
        np.savez(sdir / f, pte_jk=np.array([0.3, 0.2]), map_tags=np.array(tags))
    pd.DataFrame([{'sample': 'S1', 'positions': p, 'selection': 'nocl-all-r10', 'fraction_removed': 0.05}
                  for p in ('data', 'random-s1', 'random-s2')]).to_csv(tmp_path / 'sel.csv', index=False)
    pd.DataFrame([{'sample': 'S1', 'selection': 'nocl-all-r10', 'convention': c, 'tau_kept_over_all_outer': 0.9,
                   'err': 0.05} for c in ('catalogue_mean', 'subset_mean')]).to_csv(tmp_path / 'ksz.csv', index=False)
    cfg = {'output': {'root': str(root), 'dir': str(root / 'out'), 'figure_copy_dir': str(tmp_path / 'figs/{ym}/{md}')},
           'inputs': {'selection_summary': str(tmp_path / 'sel.csv'), 'ksz_table': str(tmp_path / 'ksz.csv')},
           'stack_dir': '{tsz_root}/stacks/{sample}', 'maps': ['ymap'], 'selections': ['nocl-all-r10'], 'r_min': 2.875,
           'samples': {'S1': {'cat': 'CAT'}}}
    res = tcs.run(cfg, today=datetime.date(2000, 1, 2))
    assert len(res['tsz']) == 1 and abs(res['tsz'][0]['kept_over_all_outer'] - 0.8) < 1e-12
    assert res['tsz'][0]['fraction_removed_data'] == 0.05 and res['side'][0]['tau_kept_over_all (subset_mean)'] == 0.9
    for f in ('tsz_noclusters.csv', 'tsz_noclusters.md', 'noclusters_summary.md', 'noclusters.png'):
        assert (root / 'out' / f).is_file()
    assert (tmp_path / 'figs' / '2000-01' / '01-02' / 'tsz_noclusters.png').is_file()
