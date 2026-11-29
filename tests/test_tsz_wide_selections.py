"""Tests of the wide-aperture selections (desi/spec_Y3/make_tsz_wide_selections.py) and of the pure functions of the
comparison (desi/spec_Y3/checks/tsz_wide_subset_check.py), on synthetic inputs in tmp_path only.

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/test_tsz_wide_selections.py
"""
import importlib.util
import json
import os
import sys
import zlib

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, ROOT)
sys.path.insert(0, SPEC)

import make_tsz_wide_selections as mw  # noqa: E402
import tsz_stack as TS  # noqa: E402

_spec = importlib.util.spec_from_file_location('tsz_wide_subset_check',
                                               os.path.join(SPEC, 'checks', 'tsz_wide_subset_check.py'))
wc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(wc)


##################################################################################
# The rule

def test_wide_keep_is_the_stack_rule():
    last = np.array([0., 0.5, 0.999, 1., 2., -0.5, -1., np.nan, np.inf, -np.inf], dtype=np.float32)
    keep = mw.wide_keep(last)
    np.testing.assert_array_equal(keep, [True, True, True, False, False, True, False, False, False, False])
    ref = TS.object_mask(last, np.zeros((len(last), 1)), outlier='none')
    np.testing.assert_array_equal(keep, ref)


def test_kept_and_dropped_are_complementary():
    last = np.random.default_rng(3).integers(0, 4, 1000).astype(np.float32)
    s = mw.wide_selections(last)
    assert set(s) == {mw.KEPT, mw.DROPPED}
    assert not np.any(s[mw.KEPT] & s[mw.DROPPED])
    assert np.all(s[mw.KEPT] | s[mw.DROPPED])
    assert s[mw.KEPT].sum() == np.sum(last == 0)


def test_stack_rule_keep_applies_cuts_and_nonfinite_rows():
    n = 8
    last = np.zeros(n)
    last[0] = 3.
    fm = np.ones((n, 3))
    fm[1, 2] = np.nan
    cat = {'mvir': np.ones(n), 'z': np.full(n, 0.5)}
    cat['mvir'][2] = -1.
    cat['z'][3] = 200.
    rule = {'mvir_range': [0., np.inf], 'z_range': [0., 100.], 'drop_nonfinite': True}
    np.testing.assert_array_equal(mw.stack_rule_keep(last, fm, cat, rule), [False] * 4 + [True] * 4)


##################################################################################
# A synthetic run

N = 60


def _catalogue(path, n=N, seed=0):
    rng = np.random.default_rng(seed)
    a = np.zeros((n, 21))
    a[:, 0], a[:, 1], a[:, 2], a[:, 20] = rng.uniform(0, 360, n), rng.uniform(-60, 60, n), rng.uniform(0.4, 0.6, n), 1e13
    np.savetxt(path, a, fmt='%.10g')
    return path


def _filtering(path, cat, last, nrap, n=None, extra_mask=None):
    n = len(last) if n is None else n
    fmask = np.zeros((n, nrap), dtype=np.float32)
    fmask[:, -1] = last[:n]
    if extra_mask is not None:
        fmask += extra_mask
    st = os.stat(cat)
    meta = {'catalogue_file': cat, 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime),
            'n_obj': n, 'filterType': 'diskring'}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, filtmap=np.ones((n, nrap)), filtmask=fmask, RApArcmin=np.arange(1., nrap + 1), meta=json.dumps(meta))


def _setup(tmp_path, narrow_rows=N, cib_differs=False, expected_shift=0):
    tr = str(tmp_path / 'in')
    rng = np.random.default_rng(1)
    wide_last = np.where(rng.uniform(size=N) < 0.3, 0., rng.integers(1, 5, N)).astype(np.float32)
    narrow_last = np.where(wide_last == 0, 0., np.where(rng.uniform(size=N) < 0.5, 0., 1.)).astype(np.float32)
    expected = {}
    for pos in ('data', 'random-s1'):
        cat = _catalogue(str(tmp_path / f'cat_{pos}.txt'))
        base = f'{tr}/{{d}}/{pos}/full_cut/CAT/{{f}}_filtering.npz'
        _filtering(base.format(d='w_fid', f='diskring'), cat, wide_last, 6)
        _filtering(base.format(d='w_cib', f='diskring'), cat, wide_last, 6,
                   extra_mask=(np.eye(N, 6, dtype=np.float32) if cib_differs else None))
        _filtering(base.format(d='w_h1', f='diskring_hole1.96'), cat, wide_last, 6)
        _filtering(base.format(d='w_h2', f='diskring_hole2.59'), cat, wide_last, 6)
        _filtering(base.format(d='n_fid', f='DSigma_lensing'), cat, narrow_last, 9, n=narrow_rows)
        expected[pos] = {'CAT': int(np.sum(wide_last == 0)) + expected_shift}
    t = '{tsz_root}/%s/{positions}/{field}_{filter_cut}/{cat_name}/%s_filtering.npz'
    cfg = {'output': {'root': str(tmp_path / 'out'), 'summary_dir': 'selections/summary/wide'},
           'paths': {'tsz_root': tr}, 'data': {'field': 'full', 'filter_cut': 'cut', 'cat_names': ['CAT']},
           'positions': {'data': [mw.KEPT, mw.DROPPED], 'random-s1': [mw.KEPT]},
           'filtering': {'wide': t % ('w_fid', 'diskring'),
                         'crosscheck': {'cap_cib': t % ('w_cib', 'diskring'), 'hole1.96': t % ('w_h1', 'diskring_hole1.96'),
                                        'hole2.59': t % ('w_h2', 'diskring_hole2.59')},
                         'narrow': t % ('n_fid', 'DSigma_lensing')},
           'stack_rule': {'mvir_range': [0., np.inf], 'z_range': [0., 100.],
                          'catalogue_columns': {'ra': 0, 'dec': 1, 'z': 2, 'mvir': 20}, 'drop_nonfinite': True},
           'expected_kept': expected}
    os.makedirs(cfg['output']['root'])
    cpath = str(tmp_path / 'wide.yaml')
    open(cpath, 'w').write('# synthetic\n')
    return cfg, cpath, wide_last


def _outputs(tmp_path):
    out = tmp_path / 'out'
    return sorted(str(p.relative_to(out)) for p in out.rglob('*') if p.is_file())


def test_run_writes_checked_selections_and_refuses_overwrite(tmp_path):
    cfg, cpath, wide_last = _setup(tmp_path)
    rows = mw.run(cfg, cpath, log=lambda *a: None)
    assert len(rows) == 3
    root = cfg['output']['root']
    kept_p = f'{root}/selections/data/full_cut/CAT/wide-kept.npz'
    drop_p = f'{root}/selections/data/full_cut/CAT/wide-dropped.npz'
    meta_f = TS.load_filtering(f"{cfg['paths']['tsz_root']}/n_fid/data/full_cut/CAT/DSigma_lensing_filtering.npz")['meta']
    k, m = TS.load_selection(kept_p, N, meta_f)       # tsz_stack's own reader accepts it
    d, _ = TS.load_selection(drop_p, N, meta_f)
    np.testing.assert_array_equal(k, wide_last == 0)
    np.testing.assert_array_equal(d, ~k)
    assert m['n_keep'] == int(k.sum()) and m['sel_name'] == mw.KEPT
    with np.load(kept_p) as f:
        np.testing.assert_array_equal(f['wide_flag'], wide_last)
    assert os.path.isfile(f'{root}/selections/random-s1/full_cut/CAT/wide-kept.npz')
    assert not os.path.exists(f'{root}/selections/random-s1/full_cut/CAT/wide-dropped.npz')
    assert os.path.isfile(f'{root}/selections/summary/wide/wide_selections.csv')
    before = {p: os.stat(os.path.join(root, p)).st_mtime_ns for p in _outputs(tmp_path)}
    with pytest.raises(FileExistsError):
        mw.run(cfg, cpath, log=lambda *a: None)
    assert {p: os.stat(os.path.join(root, p)).st_mtime_ns for p in _outputs(tmp_path)} == before
    mw.run(cfg, cpath, skip_existing=True, log=lambda *a: None)   # same keep: accepted, selections untouched
    assert os.stat(kept_p).st_mtime_ns == before[os.path.relpath(kept_p, root)]


def test_row_count_mismatch_raises_and_writes_nothing(tmp_path):
    cfg, cpath, _ = _setup(tmp_path, narrow_rows=N - 1)
    with pytest.raises(RuntimeError, match=r'\(i\) row counts'):
        mw.run(cfg, cpath, log=lambda *a: None)
    assert _outputs(tmp_path) == []


def test_crosscheck_mask_mismatch_raises(tmp_path):
    cfg, cpath, _ = _setup(tmp_path, cib_differs=True)
    with pytest.raises(RuntimeError, match=r'\(ii\) filtmask differs'):
        mw.run(cfg, cpath, log=lambda *a: None)
    assert _outputs(tmp_path) == []


def test_expected_count_mismatch_raises(tmp_path):
    cfg, cpath, _ = _setup(tmp_path, expected_shift=1)
    with pytest.raises(RuntimeError, match=r'\(iii\)'):
        mw.run(cfg, cpath, log=lambda *a: None)
    assert _outputs(tmp_path) == []


def test_kept_failing_narrow_rule_raises(tmp_path):
    cfg, cpath, wide_last = _setup(tmp_path)
    # mask one wide-kept object at 1-6': (iv) must fail
    p = f"{cfg['paths']['tsz_root']}/n_fid/data/full_cut/CAT/DSigma_lensing_filtering.npz"
    with np.load(p) as f:
        arr = {k: f[k] for k in f.files}
    arr['filtmask'][int(np.flatnonzero(wide_last == 0)[0]), -1] = 2.
    np.savez(p, **arr)
    with pytest.raises(RuntimeError, match=r'\(iv\)'):
        mw.run(cfg, cpath, log=lambda *a: None)


##################################################################################
# Pure functions of the comparison

def test_jk_diff_ratio_against_hand_computation():
    sa = np.array([2.0, 2.2, 1.9, 2.1])
    sb = np.array([1.0, 1.1, 0.9, 1.2])
    r = wc.jk_diff_ratio(2.05, 1.05, sa, sb)
    P = 4
    d = sa - sb                                   # 1.0, 1.1, 1.0, 0.9: mean 1.0
    assert r['diff'] == pytest.approx(1.0)
    assert r['diff_err'] == pytest.approx(np.sqrt((P - 1) / P * np.sum((d - 1.0) ** 2)))
    assert r['diff_err'] == pytest.approx(np.sqrt(0.75 * 0.02))
    q = sa / sb
    assert r['ratio'] == pytest.approx(2.05 / 1.05)
    assert r['ratio_err'] == pytest.approx(np.sqrt((P - 1) / P * np.sum((q - q.mean()) ** 2)))
    # linear propagation with the joint jackknife covariance
    C = (P - 1) / P * np.array([[np.sum((x - x.mean()) * (y - y.mean())) for y in (sa, sb)] for x in (sa, sb)])
    g = np.array([1 / 1.05, -2.05 / 1.05 ** 2])
    assert r['ratio_err_lin'] == pytest.approx(np.sqrt(g @ C @ g))
    assert r['n_patch'] == 4
    with pytest.raises(ValueError):
        wc.jk_diff_ratio(1., 1., sa, sb[:3])


def test_chi2_hartlap():
    d = np.array([1., 2.])
    C = np.diag([1., 4.])
    r = wc.chi2_hartlap(d, C, 200)
    assert r['hartlap'] == pytest.approx((200 - 2 - 2) / 199.)
    assert r['chi2'] == pytest.approx(2. * (196 / 199.))
    assert r['dof'] == 2


def test_halo_bootstrap_reproduces_the_draws_and_is_chunk_independent():
    rng = np.random.default_rng(7)
    rows = rng.normal(size=(3, 50))
    w = rng.uniform(0.5, 1.5, 50)
    seed = wc.boot_seed('LRG_z1', 'SIM_67', 'widemask_lensfit')
    assert seed == [20261207, zlib.crc32(b'LRG_z1'), zlib.crc32(b'SIM_67'), zlib.crc32(b'widemask_lensfit')]
    pt, bt = wc.halo_bootstrap(rows, w, 7, seed, chunk=3)
    pt2, bt2 = wc.halo_bootstrap(rows, w, 7, seed, chunk=100)
    np.testing.assert_allclose(bt, bt2, rtol=1e-13)
    np.testing.assert_allclose(pt, rows @ w / w.sum(), rtol=1e-13)
    g = np.random.default_rng(seed)
    for b in range(7):
        c = np.bincount(g.integers(0, 50, 50), minlength=50) * w
        np.testing.assert_allclose(bt[b], rows @ c / c.sum(), rtol=1e-12)


def test_sum_ratio_and_outer_bins():
    r = wc.sum_ratio(2., 0.04, 4., np.array([3.9, 4.0, 4.1]))
    assert r['value'] == 0.5 and r['err_data'] == pytest.approx(0.05)
    assert r['err_sim'] == pytest.approx(np.std(2. / np.array([3.9, 4.0, 4.1]), ddof=1))
    assert r['err'] == pytest.approx(np.hypot(0.05, r['err_sim']))
    np.testing.assert_array_equal(wc.outer_bins(np.linspace(1., 6., 9)), np.arange(3, 9))
