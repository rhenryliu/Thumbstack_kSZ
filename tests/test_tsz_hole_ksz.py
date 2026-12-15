"""Tests of the offline kSZ stack of the v2 filter (`DSigma_lensing`) and the central-hole v2 filter
(`DSigma_lensing_hole`) from per-object filtering files (desi/spec_Y3/tsz_hole_ksz.py). Synthetic inputs only:
a ThumbStack-like text catalogue, per-object .npz files with valid_bins, row-aligned selection files.
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_hole_ksz.py
"""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import tsz_hole_ksz as H  # noqa: E402

C = 3.e5
EDGES = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5])
RADII = 0.5 * (EDGES[1:] + EDGES[:-1])


##################################################################################
# An independent reference (loops, no numpy reductions over objects)

def ref_nsigma(n):
    """n with n_obj erfc(n / sqrt 2) = erfc(5 / sqrt 2), by bisection."""
    target = math.erfc(5. / math.sqrt(2.))
    lo, hi = 0., 100.
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if n * math.erfc(mid / math.sqrt(2.)) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ref_mask(fm, fk, valid, keep=None):
    n_obj, n_ap = fm.shape
    cols = [j for j in range(n_ap) if valid[j]]
    m = [abs(fk[i][n_ap - 1]) < 1. and (keep is None or bool(keep[i])) for i in range(n_obj)]
    idx = [i for i in range(n_obj) if m[i]]
    ns = ref_nsigma(len(idx))
    out = list(m)
    for j in cols:
        mean = sum(fm[i][j] for i in idx) / len(idx)
        sd = math.sqrt(sum((fm[i][j] - mean) ** 2 for i in idx) / len(idx))
        for i in range(n_obj):
            if out[i] and abs(fm[i][j]) > ns * sd:
                out[i] = False
    return np.array(out)


def ref_profile(fm, valid, vR, mask, mu):
    idx = [i for i in range(len(vR)) if mask[i]]
    v = [-(vR[i] - mu) / C for i in idx]
    n = len(v)
    vm = sum(v) / n
    sd = math.sqrt(sum((x - vm) ** 2 for x in v) / n)
    s2 = sum(x * x for x in v)
    return np.array([sd * sum(v[k] * fm[i][j] for k, i in enumerate(idx)) / s2
                     for j in range(fm.shape[1]) if valid[j]])


##################################################################################
# Synthetic inputs

def synth(n=600, nap=6, seed=0, signal=0., hole_cols=0, fill='zero', common=None):
    """filtmap, filtmask, vR; optional injected kSZ signal; the first hole_cols columns invalid."""
    rng = np.random.default_rng(seed)
    vR = rng.normal(40., 300., n)                      # non-zero mean: the two conventions differ
    fm = rng.normal(0., 1., (n, nap)) + signal * (-(vR - vR.mean()) / C)[:, None] / 1e-3
    if common is not None:
        fm = fm + common[:, None]
    fm[rng.choice(n, 3, replace=False), -1] += 40.     # outliers
    fk = np.zeros((n, nap))
    fk[rng.choice(n, 20, replace=False), -1] = 1.      # point sources (last aperture)
    valid = np.ones(nap, bool)
    valid[:hole_cols] = False
    if hole_cols:
        fm[:, :hole_cols] = 0. if fill == 'zero' else np.nan
    return fm, fk, vR, valid


def filt_dict(fm, fk, valid, r_hole=0., edge=None):
    return {'filtmap': fm, 'filtmask': fk, 'radii': RADII[:fm.shape[1]], 'edges': EDGES[:fm.shape[1] + 1],
            'valid': valid, 'r_hole': r_hole, 'hole_edge_index': edge, 'meta': {}, 'path': 'synthetic',
            'hole_keys': edge is not None}


def write_inputs(tmp, n=800, nap=6, seed=0, common_scale=None, sels=None, signal=0.):
    """A catalogue, three filtering files (standard, holes at edges 2 and 3) and selection files; a config."""
    rng = np.random.default_rng(seed + 100)
    root = str(tmp)
    cat_dir = os.path.join(root, 'cat')
    os.makedirs(cat_dir)
    catalogue = os.path.join(cat_dir, 'catalog.txt')
    ra = rng.uniform(0., 60., n)
    dec = np.degrees(np.arcsin(rng.uniform(-0.5, 0.5, n)))
    vR = rng.normal(40., 300., n)
    cols = np.zeros((n, 16))
    cols[:, 0], cols[:, 1], cols[:, 2], cols[:, 15] = ra, dec, 0.5, vR
    np.savetxt(catalogue, cols, fmt='%.17g')
    st = os.stat(catalogue)
    meta = {'catalogue_file': catalogue, 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime),
            'n_obj': n, 'map_tag': 'maptag', 'mask_tag': 'kszmask'}
    common = None if common_scale is None else rng.normal(0., common_scale, n)
    v0 = -(vR - vR.mean()) / C
    filters = {}
    fk = np.zeros((n, nap))
    fk[rng.choice(n, 10, replace=False), -1] = 1.                # the same point sources for every filter
    for name, h in (('DSigma_lensing', None), ('DSigma_lensing_hole1.0', 1), ('DSigma_lensing_hole1.5', 2)):
        fm = rng.normal(0., 1., (n, nap)) + signal * v0[:, None] / 1e-3
        if common is not None:
            fm += common[:, None] * v0[:, None] / 1e-3
        arrays = dict(filtmap=fm, filtmask=fk.astype(np.float32), RApArcmin=RADII, filtarea=np.ones(nap),
                      meta=json.dumps(dict(meta, filterType=name)))
        if h is not None:
            valid = EDGES[:-1] >= EDGES[h] * (1 - 1e-9)
            fm[:, ~valid] = 0.
            arrays.update(RApEdgesArcmin=EDGES, valid_bins=valid, r_hole_arcmin=EDGES[h], hole_edge_index=h)
        d = os.path.join(root, f'spec_Y3_{name}', 'maptag', 'kszmask', 'data', 'full_cut', 'CAT')
        os.makedirs(d)
        np.savez(os.path.join(d, f'{name}_filtering.npz'), **arrays)
        filters[name] = fm
    sel_dir = os.path.join(root, 'selections', 'CAT')
    os.makedirs(sel_dir)
    sels = sels or {}
    for sname, keep in sels.items():
        np.savez(os.path.join(sel_dir, f'{sname}.npz'), keep=keep,
                 meta=json.dumps(dict(meta, sel_name=sname, definition='synthetic')))
    cfg = {'output': {'root': root, 'dir': '{tsz_root}/hole/ksz'},
           'filtering': {'template': '{tsz_root}/spec_Y3_{filter}/{map_tag}/{mask_tag}/{positions}/'
                                     '{field}_{filter_cut}{limit}/{cat}/{filter}_filtering.npz',
                         'map_tag': 'maptag', 'mask_tag': 'kszmask', 'positions': 'data', 'field': 'full',
                         'filter_cut': 'cut'},
           'filters': list(filters),
           'production': {'root': root, 'template': '{ksz_root}/none/{cat}/', 'tol': 1e-10},
           'selection_template': '{tsz_root}/selections/{cat}/{sel}.npz', 'selections': list(sels),
           'n_boot': 200, 'seed': 7, 'boot_batch': 16, 'n_vshuffle': 30, 'vshuffle_seed0': 0,
           'jackknife': {'enabled': True, 'n_patch': 8, 'seed': 1, 'n_iter': 10, 'n_sample': 10000},
           'save_samples': True, 'outer_r_min': 1.75, 'conversion': {'T_CMB_K': 2.7255, 'v_los_km_s': 300., 'c_km_s': 299792.458},
           'samples': {'S': {'cat': 'CAT', 'sub': '', 'r_V': 0.65, 'catalogue': catalogue}}}
    return cfg, vR, filters


##################################################################################
# Estimator

def test_estimator_against_loop_reference_both_conventions():
    fm, fk, vR, valid = synth(n=500, seed=1)
    keep = np.random.default_rng(2).random(500) < 0.4
    f = filt_dict(fm, fk, valid)
    sets = H.build_sets({'F': f}, vR, {'sel': keep})
    m_full = ref_mask(fm, fk, valid)
    np.testing.assert_array_equal(sets[('F', 'full', 'catalogue_mean')]['mask'], m_full)
    np.testing.assert_allclose(sets[('F', 'full', 'catalogue_mean')]['profile'],
                               ref_profile(fm, valid, vR, m_full, vR.mean()), rtol=1e-11, atol=0)
    m_sel = ref_mask(fm, fk, valid, keep)
    assert m_sel.sum() < keep.sum() <= 500
    for conv, mu in (('catalogue_mean', vR.mean()), ('subset_mean', vR[keep].mean())):
        s = sets[('F', 'sel', conv)]
        np.testing.assert_array_equal(s['mask'], m_sel)
        assert s['mu'] == pytest.approx(mu, rel=1e-14)
        np.testing.assert_allclose(s['profile'], ref_profile(fm, valid, vR, m_sel, mu), rtol=1e-11, atol=0)
    # the two conventions differ (non-zero mean velocity of the subset)
    assert not np.allclose(sets[('F', 'sel', 'catalogue_mean')]['profile'], sets[('F', 'sel', 'subset_mean')]['profile'])
    assert ('F', 'full', 'subset_mean') not in sets


def test_sums_route_equals_direct_estimator():
    fm, fk, vR, valid = synth(n=400, seed=3, signal=2.)
    f = filt_dict(fm, fk, valid)
    keep = np.arange(400) % 3 == 0
    sets = H.build_sets({'F': f}, vR, {'s': keep})
    mu_cat = vR.mean()
    v0 = -(vR - mu_cat) / C
    for (fn, sel, conv), s in sets.items():
        V = H.block_values(fm, v0, s['mask'])
        d = H.shift(s['mu'], mu_cat)
        np.testing.assert_allclose(H.profiles_from_sums(V.sum(axis=0), d), s['profile'], rtol=1e-11, atol=0)
        # random multiplicity counts against an explicit resample
        rng = np.random.default_rng(5)
        idx = rng.integers(0, 400, 400)
        c = np.bincount(idx, minlength=400).astype(float)
        m = s['mask'][idx]
        v = (-(vR - s['mu']) / C)[idx][m]
        direct = np.std(v) * np.sum(fm[idx][m] * v[:, None], axis=0) / np.sum(v ** 2)
        np.testing.assert_allclose(H.profiles_from_sums(c @ V, d), direct, rtol=1e-11, atol=0)


def test_jackknife_leave_one_out_equals_restack():
    fm, fk, vR, valid = synth(n=300, seed=4)
    f = filt_dict(fm, fk, valid)
    sets = H.build_sets({'F': f}, vR, {})
    v0 = -(vR - vR.mean()) / C
    U, blocks = H.build_blocks({'F': f}, sets, v0, ['full'])
    labels = np.arange(len(U)) % 5
    loo, per = H.jackknife_sums(blocks, labels, 5)['full']
    m = sets[('F', 'full', 'catalogue_mean')]['mask']
    for p in range(5):
        drop = np.zeros(300, bool)
        drop[U[labels == p]] = True
        mm = m & ~drop
        direct = np.std(v0[mm]) * np.sum(fm[mm] * v0[mm][:, None], axis=0) / np.sum(v0[mm] ** 2)
        np.testing.assert_allclose(H.profiles_from_sums(loo[p][blocks['full']['cols']['F']], 0.), direct,
                                   rtol=1e-11, atol=0)


##################################################################################
# Hole filters: valid bins

def test_invalid_bins_zero_or_nan_give_the_same_stack_and_catalogmask_on_zeros():
    fz, fk, vR, valid = synth(n=500, seed=6, hole_cols=2, fill='zero')
    fn = fz.copy()
    fn[:, :2] = np.nan
    a = H.build_sets({'F': filt_dict(fz, fk, valid, 1.5, 2)}, vR, {})
    b = H.build_sets({'F': filt_dict(fn, fk, valid, 1.5, 2)}, vR, {})
    np.testing.assert_array_equal(a[('F', 'full', 'catalogue_mean')]['mask'], b[('F', 'full', 'catalogue_mean')]['mask'])
    np.testing.assert_array_equal(a[('F', 'full', 'catalogue_mean')]['profile'],
                                  b[('F', 'full', 'catalogue_mean')]['profile'])
    assert a[('F', 'full', 'catalogue_mean')]['profile'].shape == (4,)
    # with zero-filled invalid columns, catalogMask over every column keeps the same objects
    import tsz_ksz_joint_resampling as J
    np.testing.assert_array_equal(J.ksz_mask(fz, fk), a[('F', 'full', 'catalogue_mean')]['mask'])
    assert H.check_bins(filt_dict(fz, fk, valid, 1.5, 2), 'F')['invalid_fill'] == 'zero'
    assert H.check_bins(filt_dict(fn, fk, valid, 1.5, 2), 'F')['invalid_fill'] == 'nan'


def test_check_bins_refusals():
    fm, fk, vR, valid = synth(n=100, seed=7, hole_cols=2)
    bad = fm.copy()
    bad[0, 0] = 1.
    assert H.check_bins(filt_dict(fm, fk, valid, 1.5, 2), 'F')['n_valid'] == 4
    with pytest.raises(ValueError, match='neither'):
        H.check_bins(filt_dict(bad, fk, valid, 1.5, 2), 'F')
    with pytest.raises(ValueError, match='valid_bins'):
        H.check_bins(filt_dict(fm, fk, valid, 2.0, 3), 'F')        # r_hole 2.0 makes three bins invalid
    with pytest.raises(ValueError, match='edges'):
        H.check_bins(filt_dict(fm, fk, valid, 1.5, 1), 'F')        # edges[1] = 1.0 is not r_hole
    v2 = valid.copy()
    v2[-1] = False
    with pytest.raises(ValueError, match='last aperture'):
        H.check_bins(filt_dict(fm, fk, v2, 1.5, 2), 'F')
    nonfinite = fm.copy()
    nonfinite[3, 4] = np.nan
    with pytest.raises(ValueError, match='non-finite'):
        H.check_bins(filt_dict(nonfinite, fk, valid, 1.5, 2), 'F')


def test_end_to_end_invalid_bins_never_in_outputs(tmp_path):
    n = 900
    keep = np.arange(n) % 2 == 0
    cfg, vR, _ = write_inputs(tmp_path, n=n, sels={'half': keep})
    res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=60, nproc=1, write=True, guard=False)
    for fn, nvalid in (('DSigma_lensing', 6), ('DSigma_lensing_hole1.0', 5), ('DSigma_lensing_hole1.5', 4)):
        a = res['arrays'][fn]
        valid = a['valid_bins']
        assert valid.sum() == nvalid
        np.testing.assert_array_equal(a['R0'], RADII[valid])
        n_sets = 3                                            # full, half|catalogue_mean, half|subset_mean
        assert a['profile_uK'].shape == (n_sets, nvalid)
        assert a['cov_boot_uK2'].shape == (n_sets * nvalid,) * 2
        assert a['cov_boot_catalogue_mean_uK2'].shape == (2 * nvalid,) * 2
        assert a['shuffle_samples_uK'].shape == (n_sets, 30, nvalid)
        for k in ('profile_uK', 'err_boot_uK', 'cov_boot_uK2', 'err_jk_uK', 'shuffle_samples_uK', 'boot_samples_uK'):
            assert np.all(np.isfinite(a[k])), k
        rows = [r for r in res['rows'] if r['filter'] == fn]
        assert sorted({r['R0'] for r in rows}) == sorted(RADII[valid].tolist())
        assert a['profile_tau'] == pytest.approx(a['profile_uK'] * a['tau_per_uK'])
        path = os.path.join(str(tmp_path), 'hole', 'ksz', 'S', fn)
        for name in ('ksz_hole.npz', 'profiles.csv', 'profiles.md', 'summary.csv', 'summary.md'):
            assert os.path.isfile(os.path.join(path, name)), name
        with np.load(os.path.join(path, 'ksz_hole.npz')) as f:
            meta = json.loads(str(f['meta']))
            assert 'git_commit' in meta and meta['filter'] == fn
    jf = res['joint_filters']
    assert jf['profile_uK'].shape == (15,) and jf['cov_boot_uK2'].shape == (15, 15)
    assert os.path.isfile(os.path.join(str(tmp_path), 'hole', 'ksz', 'S', 'joint_filters_full.npz'))
    # tau constant: tsz_ksz_ratio.tau_per_uK
    from tsz_ksz_ratio import tau_per_uK
    assert res['tau_per_uK'] == tau_per_uK(0.65, 2.7255, 300., 299792.458)


##################################################################################
# Shared resamples: joint covariance block structure

def _corr_block(cov, i, j, nv):
    e = np.sqrt(np.diag(cov))
    c = cov / np.outer(e, e)
    return c[i * nv:(i + 1) * nv, j * nv:(j + 1) * nv]


def test_joint_covariance_blocks_across_selections(tmp_path):
    n = 4000
    keep_a = np.arange(n) % 2 == 0
    cfg, vR, _ = write_inputs(tmp_path, n=n, sels={'A': keep_a, 'B': ~keep_a})
    cfg['jackknife']['enabled'] = False
    cfg['n_vshuffle'] = 0
    res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=1500, nproc=2, write=False, guard=False)
    a = res['arrays']['DSigma_lensing']
    nv = 6
    labels = list(a['set_labels_catalogue_mean'])
    assert labels == ['full|catalogue_mean', 'A|catalogue_mean', 'B|catalogue_mean']
    cov = a['cov_boot_catalogue_mean_uK2']
    # disjoint selections with independent noise: near-zero cross block
    assert np.max(np.abs(np.diag(_corr_block(cov, 1, 2, nv)))) < 0.12
    # nested (A inside full): positive cross block, ~ sqrt(1/2)
    assert np.all(np.diag(_corr_block(cov, 0, 1, nv)) > 0.5)


def test_joint_covariance_blocks_across_filters(tmp_path):
    n = 3000
    for common, check in ((None, lambda c: np.max(np.abs(c)) < 0.12), (1.5, lambda c: np.min(c) > 0.4)):
        d = tmp_path / ('common' if common else 'independent')
        d.mkdir()
        cfg, vR, _ = write_inputs(d, n=n, common_scale=common)
        cfg['jackknife']['enabled'] = False
        cfg['n_vshuffle'] = 0
        res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=1500, nproc=1, write=False, guard=False)
        jf = res['joint_filters']
        cov = jf['cov_boot_uK2']
        e = np.sqrt(np.diag(cov))
        corr = cov / np.outer(e, e)
        # standard (bins 0-5) against the hole at edge 1 (its bins 1-5): the same radius
        cross = np.array([corr[j, 6 + (j - 1)] for j in range(1, 6)])
        assert check(cross), (common, cross)


def test_bootstrap_independent_of_nproc_and_batch():
    fm, fk, vR, valid = synth(n=500, seed=8)
    f = filt_dict(fm, fk, valid)
    keep = np.arange(500) % 4 == 0
    sets = H.build_sets({'F': f}, vR, {'s': keep})
    v0 = -(vR - vR.mean()) / C
    U, blocks = H.build_blocks({'F': f}, sets, v0, ['full', 's'])
    a = H.joint_bootstrap(len(U), blocks, 37, seed=3, nproc=1, batch=4)
    b = H.joint_bootstrap(len(U), blocks, 37, seed=3, nproc=2, batch=4)
    c = H.joint_bootstrap(len(U), blocks, 37, seed=3, nproc=2, batch=10)
    for k in a:
        np.testing.assert_array_equal(a[k], b[k])                  # same batches: bit for bit
        np.testing.assert_allclose(a[k], c[k], rtol=1e-12, atol=1e-14)   # other batches: BLAS rounding only
    # resample b's counts are those of an explicit draw with SeedSequence(seed, spawn_key=(b,))
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(3, spawn_key=(5,))))
    cnt = np.bincount(rng.integers(0, len(U), size=len(U)), minlength=len(U)).astype(float)
    np.testing.assert_allclose(a['full'][5], cnt @ blocks['full']['V'], rtol=1e-12, atol=1e-14)
    assert blocks['s']['rows'] is not None and len(blocks['s']['rows']) < len(U)


##################################################################################
# Velocity shuffles

def test_vshuffle_is_thumbstacks():
    fm, fk, vR, valid = synth(n=300, seed=9, signal=1.)
    m = H.stacked_mask(filt_dict(fm, fk, valid))
    T = fm[m]
    mu_cat, mu_sub = vR.mean(), vR[m].mean()
    v0 = -(vR[m] - mu_cat) / C
    out = H.vshuffle(T, v0, [0., H.shift(mu_sub, mu_cat)], 12, seed0=0, chunk=5)
    for k, mu in enumerate((mu_cat, mu_sub)):
        v = -(vR[m] - mu) / C
        for i in range(12):
            np.random.seed(i)                           # thumbstack.py: np.random.seed(iVShuffle)
            J = np.random.permutation(np.arange(len(v)))
            vs = v[J]
            ref = np.std(vs) * np.sum(T * vs[:, None], axis=0) / np.sum(vs ** 2)
            np.testing.assert_allclose(out[k, i], ref, rtol=1e-11, atol=1e-15)


def test_shuffles_null_on_signal_free_data_and_detect_an_injected_signal():
    for signal, expect_detect in ((0., False), (0.5, True)):
        fm, fk, vR, valid = synth(n=3000, nap=4, seed=10, signal=signal)
        f = filt_dict(fm, fk, valid)
        sets = H.build_sets({'F': f}, vR, {})
        sh = H.all_shuffles({'F': f}, sets, -(vR - vR.mean()) / C, vR.mean(), 200, 0, nproc=1)
        s = sets[('F', 'full', 'catalogue_mean')]
        samples = sh[('F', 'full', 'catalogue_mean')]
        sigma = np.std(samples, axis=0)
        r = H.shuffle_null(s['profile'], samples, sigma)
        assert r['null_pte'] > 0.01 and r['null_max_mean_over_sigma'] < 0.3      # shuffles are null either way
        if expect_detect:
            assert r['pte_vs_shuffle'] < 1e-6 and r['frac_shuffles_ge'] == 0.
        else:
            assert r['pte_vs_shuffle'] > 0.01 and r['frac_shuffles_ge'] > 0.01


##################################################################################
# Inputs

def test_check_catalogue_refuses_another_file(tmp_path):
    p = tmp_path / 'a.txt'
    p.write_text('1\n')
    q = tmp_path / 'b.txt'
    q.write_text('1\n')
    st = os.stat(p)
    meta = {'catalogue_file': str(p), 'catalogue_size': st.st_size, 'catalogue_mtime': st.st_mtime}
    H.check_catalogue(meta, str(p), 1, 'x')
    with pytest.raises(ValueError, match='not made on'):
        H.check_catalogue(meta, str(q), 1, 'x')
    with pytest.raises(ValueError, match='size'):
        H.check_catalogue(dict(meta, catalogue_size=st.st_size + 1), str(p), 1, 'x')


##################################################################################
# The v2 filter from the production text files, the hole filters from .npz (the full-run configs)

def write_production_text(cfg, vR, fm, fk):
    """The v2 filter's per-object text files and its measured profile (the loop reference) in production layout."""
    d = cfg['production']['template'].format(ksz_root=cfg['production']['root'], sub='', cat='CAT')
    os.makedirs(d)
    np.savetxt(os.path.join(d, 'DSigma_lensing_filtmap.txt'), fm)
    np.savetxt(os.path.join(d, 'DSigma_lensing_filtmask.txt'), fk)
    valid = np.ones(fm.shape[1], bool)
    m = ref_mask(fm, fk, valid)
    prof = ref_profile(fm, valid, vR, m, vR.mean())
    np.savetxt(os.path.join(d, 'DSigma_lensing_ksz_uniformweight_measured.txt'),
               np.column_stack([RADII, prof, np.ones_like(prof)]))
    return d


def test_v2_filter_from_production_text_with_hole_npz(tmp_path):
    n = 700
    keep = np.arange(n) % 3 == 0
    cfg, vR, fms = write_inputs(tmp_path, n=n, sels={'third': keep})
    npz = H.filtering_path(cfg, cfg['samples']['S'], 'DSigma_lensing')
    with np.load(npz) as f:
        fm, fk = f['filtmap'].copy(), f['filtmask'].astype(float)
    write_production_text(cfg, vR, fm, fk)
    cfg['jackknife']['enabled'] = False
    a = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=80, write=False, guard=False)
    cfg_p = dict(cfg, filter_sources={'DSigma_lensing': 'production'})
    b = H.run_sample(cfg_p, 'S', cfg_p['samples']['S'], n_boot=80, write=False, guard=True)   # guard passes
    assert b['recs']['DSigma_lensing']['source'] == 'production'
    assert b['recs']['DSigma_lensing_hole1.0']['source'] == 'npz'
    assert b['checks']['production_full_max_rel'] < 1e-10
    for fn in cfg['filters']:
        assert 'ps_flag_rows_differing_from_standard' in b['recs'][fn]
        for k in ('profile_uK', 'cov_boot_uK2', 'shuffle_samples_uK'):
            np.testing.assert_allclose(b['arrays'][fn][k], a['arrays'][fn][k], rtol=1e-12, atol=1e-14)
    # one set of resamples across the three filters: the joint covariance exists and matches
    np.testing.assert_allclose(b['joint_filters']['cov_boot_uK2'], a['joint_filters']['cov_boot_uK2'],
                               rtol=1e-12, atol=1e-14)
    assert b['joint_filters']['cov_boot_uK2'].shape == (15, 15)
    with pytest.raises(ValueError, match='only DSigma_lensing'):
        H.load_inputs(dict(cfg, filter_sources={'DSigma_lensing_hole1.0': 'production'}), cfg['samples']['S'])


def test_common_mask_option():
    fm, fk, vR, valid = synth(n=500, seed=11)
    fm2 = fm.copy()
    fm2[[5, 6], 0] += 60.                            # outliers of the second filter only
    fs = {'A': filt_dict(fm, fk, valid), 'B': filt_dict(fm2, fk, valid)}
    keep = np.arange(500) % 2 == 0
    own = H.build_sets(fs, vR, {'s': keep})
    com = H.build_sets(fs, vR, {'s': keep}, common_mask=True)
    for sel in ('full', 's'):
        ma, mb = own[('A', sel, 'catalogue_mean')]['mask'], own[('B', sel, 'catalogue_mean')]['mask']
        assert not np.array_equal(ma, mb)
        for fn in 'AB':
            np.testing.assert_array_equal(com[(fn, sel, 'catalogue_mean')]['mask'], ma & mb)
    np.testing.assert_array_equal(own[('A', 'full', 'catalogue_mean')]['mask'], H.stacked_mask(fs['A']))


##################################################################################
# Review fixes

def test_sums_route_check_catches_a_velocity_sign_error(tmp_path, monkeypatch):
    fm, fk, vR, valid = synth(n=400, seed=12)
    f = filt_dict(fm, fk, valid)
    sets = H.build_sets({'F': f}, vR, {'s': np.arange(400) % 2 == 0})
    v0 = -(vR - vR.mean()) / C
    U, blocks = H.build_blocks({'F': f}, sets, v0, ['full', 's'])
    assert H.check_sums_route(sets, blocks, U, vR, vR.mean()) < 1e-12
    U, bad = H.build_blocks({'F': f}, sets, -v0, ['full', 's'])
    with pytest.raises(RuntimeError, match='velocity sign'):
        H.check_sums_route(sets, bad, U, vR, vR.mean())
    # and inside run_sample: a flipped v0 handed to build_blocks stops the run
    cfg, _, _ = write_inputs(tmp_path, n=500)
    orig = H.build_blocks
    monkeypatch.setattr(H, 'build_blocks', lambda fs, st, v, sl: orig(fs, st, -v, sl))
    with pytest.raises(RuntimeError, match='velocity sign'):
        H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=10, write=False, guard=False)


def test_selection_before_the_outlier_cut():
    rng = np.random.default_rng(13)
    n = 4000
    fm = rng.standard_t(3., (n, 4))                       # heavy-tailed noise
    fk = np.zeros((n, 4))
    vR = rng.normal(0., 300., n)
    keep = np.zeros(n, bool)
    keep[:200] = True
    fm[200:210] *= 0.
    fm[200:210, :] += 500.                               # extreme values outside the selection widen the full cut
    fm[0, :] = 0.
    fm[0, 1] = 1.05 * ref_nsigma(200) * np.std(fm[1:200, 1])   # beyond the selection's own threshold
    import tsz_ksz_joint_resampling as J
    sel_then_cut = J.ksz_mask(fm, fk, extra=keep)
    cut_then_sel = J.ksz_mask(fm, fk) & keep
    assert not np.array_equal(sel_then_cut, cut_then_sel)  # the order matters on these data
    sets = H.build_sets({'F': filt_dict(fm, fk, np.ones(4, bool))}, vR, {'k': keep})
    got = sets[('F', 'k', 'catalogue_mean')]['mask']
    np.testing.assert_array_equal(got, sel_then_cut)       # catalogMask: extraSelection, then the outlier cut
    np.testing.assert_array_equal(got, ref_mask(fm, fk, np.ones(4, bool), keep))


def test_jackknife_cov_prefactor():
    x = np.random.default_rng(14).normal(size=37)
    loo = (x.sum() - x) / (len(x) - 1)
    assert H.jackknife_cov(loo[:, None])[0, 0] == pytest.approx(np.var(x, ddof=1) / len(x), rel=1e-12)


def _rewrite(path, **changes):
    d = dict(np.load(path))
    drop = changes.pop('drop', ())
    for k in drop:
        d.pop(k)
    d.update(changes)
    np.savez(path, **d)


def test_hole_npz_refusals(tmp_path):
    cfg, _, _ = write_inputs(tmp_path, n=300)
    spec = cfg['samples']['S']
    p = H.filtering_path(cfg, spec, 'DSigma_lensing_hole1.0')
    _rewrite(p, r_hole_arcmin=np.array(1.006))              # 0.006' from the name's radius
    cfg_e = dict(cfg, filters=['DSigma_lensing', 'DSigma_lensing_hole1.0'])
    with pytest.raises(ValueError, match="name's radius"):
        H.load_inputs(cfg_e, spec)
    _rewrite(p, r_hole_arcmin=np.array(1.0), drop=('valid_bins',))
    with pytest.raises(ValueError, match='hole keys'):
        H.load_inputs(cfg_e, spec)


def test_point_source_flags_must_agree(tmp_path):
    cfg, _, _ = write_inputs(tmp_path, n=300)
    spec = cfg['samples']['S']
    p = H.filtering_path(cfg, spec, 'DSigma_lensing_hole1.5')
    fk = np.load(p)['filtmask'].copy()
    fk[[0, 1], -1] = 1. - fk[[0, 1], -1]
    _rewrite(p, filtmask=fk)
    with pytest.raises(ValueError, match='point-source flags differ'):
        H.load_inputs(cfg, spec)
    _, recs = H.load_inputs(dict(cfg, ps_flag_max_differing_rows=2), spec)
    assert recs['DSigma_lensing_hole1.5']['ps_flag_rows_differing_from_standard'] == 2


def test_meta_and_standard_required(tmp_path):
    cfg, _, _ = write_inputs(tmp_path, n=300)
    spec = cfg['samples']['S']
    with pytest.raises(ValueError, match='must be among the filters'):
        H.run_sample(dict(cfg, filters=['DSigma_lensing_hole1.0']), 'S', spec, n_boot=5, write=False, guard=False)
    p = H.filtering_path(cfg, spec, 'DSigma_lensing_hole1.0')
    meta = json.loads(str(np.load(p)['meta']))
    _rewrite(p, meta=json.dumps(dict(meta, mask_tag='othermask')))
    with pytest.raises(ValueError, match='mask_tag'):
        H.load_inputs(cfg, spec)
    _rewrite(p, meta=json.dumps({k: v for k, v in meta.items() if k != 'mask_tag'}))
    with pytest.raises(ValueError, match='no mask_tag'):
        H.load_inputs(cfg, spec)
    H.load_inputs(dict(cfg, allow_missing_catalogue_meta=True), spec)     # the test-only flag
    _rewrite(p, meta=json.dumps({k: v for k, v in meta.items() if k != 'catalogue_file'}))
    with pytest.raises(ValueError, match='no catalogue_file'):
        H.run_sample(cfg, 'S', spec, n_boot=5, write=False, guard=False)


def test_outer_sums_and_overlap(tmp_path):
    cfg, _, _ = write_inputs(tmp_path, n=600, sels={'half': np.arange(600) % 2 == 0})
    cfg['jackknife']['enabled'] = False
    res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=200, write=False, guard=False)
    for fn in cfg['filters']:
        a = res['arrays'][fn]
        nv = len(a['R0'])
        assert np.array_equal(a['R0'][a['outer6_bins']], RADII[RADII >= 1.75])
        for i, row in enumerate(r for r in res['summary'] if r['filter'] == fn):
            o = a['outer6_bins'].astype(float)
            C = a['cov_boot_uK2'][i * nv:(i + 1) * nv, i * nv:(i + 1) * nv]
            assert row['ksz_sum_outer6_uK'] == pytest.approx(o @ a['profile_uK'][i], rel=1e-12)
            assert row['ksz_sum_outer6_err_boot_uK'] == pytest.approx(np.sqrt(o @ C @ o), rel=1e-12)
            assert row['tau_sum_outer6'] == pytest.approx(row['ksz_sum_outer6_uK'] * a['tau_per_uK'], rel=1e-12)
            m = res['sets'][(fn, row['selection'], 'catalogue_mean')]['mask']
            m0 = res['sets'][('DSigma_lensing', row['selection'], 'catalogue_mean')]['mask']
            assert row['n_stacked_only_this_filter'] == int(np.sum(m & ~m0))
            assert row['n_stacked_only_standard'] == int(np.sum(m0 & ~m))
    with pytest.raises(ValueError, match='bins R0'):
        H.run_sample(dict(cfg, outer_r_min=1.25), 'S', cfg['samples']['S'], n_boot=5, write=False, guard=False)


##################################################################################
# jackknife.centres_file: patches assigned to given centres (e.g. the tSZ joint jackknife's)

def _outputs(root):
    """{relative path: (arrays dict without meta, meta dict)} of every .npz under root/hole/ksz."""
    out = {}
    base = os.path.join(root, 'hole', 'ksz')
    for dp, _, fns in os.walk(base):
        for fn in fns:
            if fn.endswith('.npz'):
                with np.load(os.path.join(dp, fn)) as f:
                    out[os.path.relpath(os.path.join(dp, fn), base)] = (
                        {k: f[k] for k in f.files if k != 'meta'}, json.loads(str(f['meta'])))
    return out


VOLATILE = ('timestamp', 'timing_s', 'git_commit', 'git_dirty', 'script')


def test_given_centres_reproduce_fitted_patches_and_absent_key_adds_nothing(tmp_path):
    n = 1200
    keep = np.arange(n) % 2 == 0
    cfg, _, _ = write_inputs(tmp_path, n=n, sels={'half': keep})
    cfg['n_vshuffle'] = 5
    spec = cfg['samples']['S']
    # A: no centres_file (the default path): fitted centres, nothing new in the outputs
    resA = H.run_sample(cfg, 'S', spec, n_boot=40, write=True, guard=False)
    outA = _outputs(str(tmp_path))
    assert resA['jk_centres'].shape == (8, 3) and resA['jk_centres_record'] is None
    for arrays, meta in outA.values():
        assert 'jk_centres' not in arrays and 'jackknife_centres' not in meta
        assert 'ASSIGNED to the given centres' not in meta['what']
    # B: the fitted centres given back through centres_file: bit-identical arrays, the centres recorded
    cfile = os.path.join(str(tmp_path), 'centres', 'S.npz')
    os.makedirs(os.path.dirname(cfile))
    np.savez(cfile, my_centres=resA['jk_centres'])
    cfgB = json.loads(json.dumps(cfg))
    cfgB['output']['dir'] = '{tsz_root}/hole/ksz_B'
    cfgB['jackknife'].update(centres_file='{tsz_root}/centres/{sample}.npz', centres_key='my_centres')
    resB = H.run_sample(cfgB, 'S', spec, n_boot=40, write=True, guard=False)
    os.rename(os.path.join(str(tmp_path), 'hole', 'ksz'), os.path.join(str(tmp_path), 'hole', 'ksz_A'))
    os.rename(os.path.join(str(tmp_path), 'hole', 'ksz_B'), os.path.join(str(tmp_path), 'hole', 'ksz'))
    outB = _outputs(str(tmp_path))
    assert sorted(outA) == sorted(outB)
    for rel, (arrA, metaA) in outA.items():
        arrB, metaB = outB[rel]
        assert set(arrB) == set(arrA) | {'jk_centres'}
        for k, v in arrA.items():
            np.testing.assert_array_equal(arrB[k], v, err_msg=f"{rel} {k}")
        np.testing.assert_array_equal(arrB['jk_centres'], resA['jk_centres'])
        rec = metaB['jackknife_centres']
        assert rec['path'] == os.path.realpath(cfile) and rec['key'] == 'my_centres'
        assert 'Jackknife patches: the union objects ASSIGNED' in metaB['what']
        for k in set(metaA) | set(metaB):
            if k not in VOLATILE + ('jackknife_centres', 'what', 'config'):
                assert metaA.get(k) == metaB.get(k), (rel, k)
    # C: other centres: the same profiles, other jackknife errors
    other = np.random.default_rng(3).normal(size=(8, 3))
    other /= np.linalg.norm(other, axis=1)[:, None]
    np.savez(cfile.replace('S.npz', 'S2.npz'), centres=other)
    cfgC = json.loads(json.dumps(cfg))
    cfgC['jackknife']['centres_file'] = '{tsz_root}/centres/{sample}2.npz'
    resC = H.run_sample(cfgC, 'S', spec, n_boot=40, write=False, guard=False)
    for fn in cfg['filters']:
        np.testing.assert_array_equal(resC['arrays'][fn]['profile_uK'], resA['arrays'][fn]['profile_uK'])
        assert not np.allclose(resC['arrays'][fn]['err_jk_uK'], resA['arrays'][fn]['err_jk_uK'])
    np.testing.assert_array_equal(resC['jk_centres'], other)
    # refusals: wrong number of centres, missing key, not unit vectors
    with pytest.raises(ValueError, match='expected'):
        H.run_sample(dict(cfgC, jackknife=dict(cfgC['jackknife'], n_patch=9)), 'S', spec, n_boot=5, write=False,
                     guard=False)
    with pytest.raises(ValueError, match='no array'):
        H.run_sample(dict(cfgC, jackknife=dict(cfgC['jackknife'], centres_key='nope')), 'S', spec, n_boot=5,
                     write=False, guard=False)
    np.savez(cfile.replace('S.npz', 'S3.npz'), centres=2 * other)
    with pytest.raises(ValueError, match='unit vectors'):
        H.run_sample(dict(cfgC, jackknife=dict(cfgC['jackknife'], centres_file='{tsz_root}/centres/{sample}3.npz')),
                     'S', spec, n_boot=5, write=False, guard=False)


def test_given_centres_never_overwrite_existing_outputs(tmp_path):
    cfg, _, _ = write_inputs(tmp_path, n=600)
    cfg['n_vshuffle'] = 0
    spec = cfg['samples']['S']
    res = H.run_sample(cfg, 'S', spec, n_boot=20, write=True, guard=False)        # no key: the production layout
    H.run_sample(cfg, 'S', spec, n_boot=20, write=True, guard=False)              # without the key: rewritten as before
    cfile = os.path.join(str(tmp_path), 'centres.npz')
    np.savez(cfile, centres=res['jk_centres'])
    base = os.path.join(str(tmp_path), 'hole', 'ksz', 'S')
    files = sorted(os.path.join(dp, f) for dp, _, fns in os.walk(base) for f in fns)
    before = {p: open(p, 'rb').read() for p in files}
    cfgK = json.loads(json.dumps(cfg))
    cfgK['jackknife']['centres_file'] = cfile                                    # a copied config, same output.dir
    with pytest.raises(FileExistsError, match='nothing is overwritten'):
        H.run_sample(cfgK, 'S', spec, n_boot=20, write=True, guard=False)
    after = sorted(os.path.join(dp, f) for dp, _, fns in os.walk(base) for f in fns)
    assert after == files and all(open(p, 'rb').read() == before[p] for p in files)
    # a new output.dir is written once, then refused
    cfgK['output']['dir'] = '{tsz_root}/hole/ksz_new'
    H.run_sample(cfgK, 'S', spec, n_boot=20, write=True, guard=False)
    with pytest.raises(FileExistsError):
        H.run_sample(cfgK, 'S', spec, n_boot=20, write=True, guard=False)
