"""Tests of the readers of the joint groups (desi/spec_Y3/tsz_joint_io.py): the tSZ joint-group file written by
tsz_stack.py (block extraction by selection, map and bin; sums over R0 >= r_min with their errors and the covariance
of the S sums; the full sample), the kSZ sets of tsz_hole_ksz.py in tau (per-set empty patches), and ratios and
differences with jackknife errors (aligned patches, or independent).

Synthetic inputs only (pytest tmp_path), through the real writers (tsz_stack.run, tsz_hole_ksz.run_sample).
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_joint_io.py
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))
sys.path.insert(0, os.path.dirname(__file__))

import tsz_joint_io as tj  # noqa: E402
import tsz_stack as ts  # noqa: E402
from test_tsz_stack import MAPS, NRAP  # noqa: E402
from test_tsz_stack_joint import UNION, cov_close, joint_setup  # noqa: E402


def _jk_cov_loop(samples):
    """(P - 1) / P sum of outer products, by a loop (independent of tsz_stack / tsz_joint_io)."""
    x = samples.reshape(len(samples), -1)
    m = x.mean(axis=0)
    c = np.zeros((x.shape[1],) * 2)
    for row in x:
        c += np.outer(row - m, row - m)
    return c * (len(x) - 1.) / len(x)


@pytest.fixture(scope='module')
def group(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('joint')
    cfg, cats, arrs, lab = joint_setup(tmp)
    res = ts.run(cfg)
    assert res['missing'] == []
    return cfg, res


def test_load_and_block_extraction(group, tmp_path):
    cfg, res = group
    path = tj.tsz_group_path(cfg, 'bins')
    assert path == res['joint_groups'][('CAT', 'data', UNION, 'bins', 'none')]['npz']
    g = tj.load_tsz_group(path)
    assert g['selections'] == ['b0', 'b1', 'b2'] and g['map_tags'] == [m['tag'] for m in MAPS]
    assert g['r_hole_arcmin'] is None and g['kind'] == 'tsz' and g['profile'].shape == (3, len(MAPS), NRAP)
    # selections in another order, two maps, three bins: equal to explicit indexing of the arrays
    sels, maps, bins = ['b2', 'b0'], [MAPS[2]['tag'], MAPS[0]['tag']], [1, 4, 8]
    b = tj.block(g, sels, maps, bins)
    js, ks = [2, 0], [2, 0]
    want_x = np.array([g['profile'][j, k, i] for j in js for k in ks for i in bins])
    flat = [(j * len(MAPS) + k) * NRAP + i for j in js for k in ks for i in bins]
    assert np.array_equal(b['x'], want_x) and b['shape'] == (2, 2, 3)
    assert np.array_equal(b['cov_jk'], g['cov_jk'][np.ix_(flat, flat)])
    assert np.array_equal(b['cov_boot'], g['cov_boot'][np.ix_(flat, flat)])
    cov_close(b['stat'].cov_jk(), b['cov_jk'], 1e-12)
    assert b['labels'][0] == f"b2|{MAPS[2]['tag']}|{g['radii'][1]:g}"
    # a boolean mask and r_min select the same bins
    m = g['radii'] >= 2.875
    assert np.array_equal(tj.block(g, bins=m)['index'], tj.block(g, r_min=2.875)['index'])
    with pytest.raises(KeyError):
        tj.block(g, selections=['bx'])
    # an inconsistent file is refused
    with np.load(path) as f:
        a = {k: f[k] for k in f.files}
    k0 = [k for k, m in enumerate(MAPS) if m['unit'] == 'y'][0]
    a['cov_jk'] = a['cov_jk'].copy()
    a['cov_jk'][k0 * NRAP, k0 * NRAP] *= 1.01          # one y entry only: the scaled check sees it
    bad = str(tmp_path / 'bad.npz')
    np.savez(bad, **a)
    with pytest.raises(ValueError, match='not the jackknife covariance'):
        tj.load_tsz_group(bad)


def test_outer_sums_and_their_covariance(group):
    cfg, res = group
    g = tj.load_tsz_group(tj.tsz_group_path(cfg, 'bins'))
    s = tj.outer_sums(g)
    bins = [i for i, r in enumerate(g['radii']) if r >= 2.875 - 1e-9]
    assert len(bins) == 6 and np.allclose(s['radii'], g['radii'][bins])
    np.testing.assert_allclose(s['sums'], g['profile'][:, :, bins].sum(axis=-1), rtol=1e-13)
    # jackknife: the covariance of the summed samples (loop) and M C M^T of the file's covariance
    summed = g['jk_samples'][:, :, :, bins].sum(axis=-1)                     # (P, S, K)
    c_loop = _jk_cov_loop(summed)
    cov_close(s['cov_jk'], c_loop, 1e-12)
    S, K, n = g['profile'].shape
    M = np.zeros((S * K, S * K * n))
    for j in range(S):
        for k in range(K):
            M[j * K + k, [(j * K + k) * n + i for i in bins]] = 1.
    cov_close(s['cov_jk'], M @ g['cov_jk'] @ M.T, 1e-11)
    cov_close(s['cov_boot'], M @ g['cov_boot'] @ M.T, 1e-12)
    for k in range(K):
        cov_close(s['cov_jk_by_map'][k], c_loop[np.ix_(np.arange(S) * K + k, np.arange(S) * K + k)], 1e-12)
    assert np.allclose(s['err_jk'] ** 2, np.diag(c_loop).reshape(S, K))
    # one map, two selections
    s1 = tj.outer_sums(g, selections=['b1', 'b2'], maps=[MAPS[0]['tag']])
    assert s1['sums'].shape == (2, 1) and np.allclose(s1['sums'][:, 0], s['sums'][1:, 0])
    assert np.allclose(s1['cov_jk_by_map'][0], s['cov_jk_by_map'][0][1:, 1:])
    # the full sample on the same patches
    f = tj.full_stat(g, maps=[MAPS[0]['tag']], r_min=2.875)
    assert np.allclose(f.value, g['full_profile'][0, bins].sum())
    np.testing.assert_allclose(f.cov_jk(), _jk_cov_loop(g['full_jk_samples'][:, 0, bins].sum(axis=-1)[:, None]))
    assert np.array_equal(f.patch_ids, g['jk_patch_ids'])


##################################################################################
# kSZ

def ksz_file(tmp):
    import tsz_hole_ksz as H
    from test_tsz_hole_ksz import write_inputs
    n = 900
    rng = np.random.default_rng(5)
    sel_a = rng.random(n) < 0.5
    cfg, vR, _ = write_inputs(tmp, n=n, seed=3, sels={'sel-a': sel_a, 'sel-b': ~sel_a, 'sel-sky': np.zeros(n, bool)})
    # a selection confined to a corner of the sky: most patches are empty for it
    import tsz_stack as ts_
    cat = ts_.read_catalogue(cfg['samples']['S']['catalogue'], {'ra': 0, 'dec': 1})
    sky = cat['ra'] < 9.
    np.savez(os.path.join(str(tmp), 'selections', 'CAT', 'sel-sky.npz'), keep=sky,
             meta=np.load(os.path.join(str(tmp), 'selections', 'CAT', 'sel-a.npz'))['meta'])
    res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=80, nproc=1, write=True, guard=False)
    path = os.path.join(str(tmp), 'hole', 'ksz', 'S', 'DSigma_lensing', 'ksz_hole.npz')
    return path, res, cfg


def test_ksz_group_in_tau_with_empty_patches(tmp_path):
    path, res, cfg = ksz_file(tmp_path)
    fn = 'DSigma_lensing'
    for conv in ('subset_mean', 'catalogue_mean'):
        k = tj.load_ksz_group(path, [None, 'sel-a', 'sel-sky'], conv)
        keys = [(fn, 'full', 'catalogue_mean'), (fn, 'sel-a', conv), (fn, 'sel-sky', conv)]
        f = res['tau_per_uK']
        assert k['set_labels'] == ['full|catalogue_mean', f'sel-a|{conv}', f'sel-sky|{conv}']
        assert np.allclose(k['profile'], np.stack([res['per'][x]['profile'] for x in keys]) * f, rtol=1e-14)
        oks = [res['per'][x]['jk_ok'] for x in keys]
        assert oks[2].sum() < oks[1].sum()                                     # the corner selection has empty patches
        keep = np.logical_or.reduce(oks)
        assert np.array_equal(k['jk_patch_ids'], np.flatnonzero(keep))
        ref = np.stack([res['per'][x]['jk'] for x in keys], axis=1)[keep] * f   # (P, S, n)
        assert np.allclose(k['jk_samples'], ref, rtol=1e-14)
        cov_close(k['cov_jk'], _jk_cov_loop(ref), 1e-12)
        nv = k['profile'].shape[1]
        boot = np.stack([res['per'][x]['boot'] for x in keys], axis=1).reshape(80, -1) * f
        cov_close(k['cov_boot'], np.cov(boot, rowvar=False), 1e-12)
        o = tj.ksz_outer_sums(k, r_min=1.75)
        bins = np.flatnonzero(k['radii'] >= 1.75 - 1e-9)
        assert np.allclose(o['sums'], k['profile'][:, bins].sum(axis=1))
        cov_close(o['cov_jk'], _jk_cov_loop(ref[:, :, bins].sum(axis=-1)), 1e-12)
        assert o['cov_boot'].shape == (3, 3) and nv == len(k['radii'])
    # the two corner-free selections alone: patches empty for both would be dropped (none here)
    k2 = tj.load_ksz_group(path, ['sel-a', 'sel-b'], 'subset_mean')
    assert len(k2['jk_patch_ids']) == int((res['per'][(fn, 'sel-a', 'subset_mean')]['jk_ok']
                                           | res['per'][(fn, 'sel-b', 'subset_mean')]['jk_ok']).sum())
    with pytest.raises(ValueError, match='not in'):
        tj.load_ksz_group(path, ['sel-x'], 'subset_mean')
    with pytest.raises(ValueError, match='convention'):
        tj.load_ksz_group(path, ['sel-a'], 'mean')
    # a file whose counts disagree with the rows is refused
    with np.load(path) as f:
        a = {x: f[x] for x in f.files}
    a['n_jk_patches'] = a['n_jk_patches'] + 1
    bad = str(tmp_path / 'bad_ksz.npz')
    np.savez(bad, **a)
    with pytest.raises(ValueError, match='non-empty patches'):
        tj.load_ksz_group(bad, ['sel-a'], 'subset_mean')


##################################################################################
# Ratios and differences

def _stat(value, samples, ids, key):
    return tj.JKStat(np.asarray(value, float), np.asarray(samples, float), np.asarray(ids), key)


def test_combine_joint_and_independent():
    rng = np.random.default_rng(1)
    P = 40
    common = rng.normal(size=(P, 1))
    sa = 2. + 0.05 * (common + 0.3 * rng.normal(size=(P, 3)))
    sb = 1. + 0.05 * (common + 0.3 * rng.normal(size=(P, 3)))
    a, b = _stat(sa.mean(0), sa, np.arange(P), 'k'), _stat(sb.mean(0), sb, np.arange(P), 'k')
    r = tj.combine(a, b, 'ratio')
    assert r['joint'] and r['n_patch'] == P
    assert np.allclose(r['value'], a.value / b.value)
    assert np.allclose(r['err_jk'] ** 2, np.diag(_jk_cov_loop(sa / sb)))
    # delta method by hand with the joint covariance of (a, b)
    C = _jk_cov_loop(np.concatenate([sa, sb], axis=1))
    for i in range(3):
        g = np.zeros(6)
        g[i], g[3 + i] = 1. / b.value[i], -a.value[i] / b.value[i] ** 2
        assert np.isclose(r['err_lin'][i] ** 2, g @ C @ g)
    # the positive correlation lowers the ratio's error below the independent one
    ri = tj.combine(a, _stat(b.value, sb, np.arange(P), 'other'), 'ratio')
    assert not ri['joint'] and ri['err_jk'] is None and np.all(ri['err_lin'] > r['err_lin'])
    for i in range(3):
        va, vb = _jk_cov_loop(sa[:, i:i + 1])[0, 0], _jk_cov_loop(sb[:, i:i + 1])[0, 0]
        assert np.isclose(ri['err_lin'][i] ** 2, va / b.value[i] ** 2 + vb * a.value[i] ** 2 / b.value[i] ** 4)
    # difference, a scalar b broadcast, and patches put on the union of the ids: b does not list two patches (empty
    # for it), so its rows there are its full value; a lacks another one
    d = tj.combine(a, b, 'difference')
    assert np.allclose(d['err_jk'] ** 2, np.diag(_jk_cov_loop(sa - sb)))
    sc = _stat([sb[:, 0].mean()], sb[2:, :1], np.arange(2, P), 'k')
    a2 = _stat(a.value, np.delete(sa, 5, axis=0), np.delete(np.arange(P), 5), 'k')
    rs = tj.combine(a2, sc, 'ratio')
    assert rs['n_patch'] == P and np.array_equal(rs['patch_ids'], np.arange(P))
    sb_fill, sa_fill = sb[:, :1].copy(), sa.copy()
    sb_fill[:2] = sc.value[0]
    sa_fill[5] = a.value
    assert np.allclose(rs['samples'], sa_fill / sb_fill)
    assert np.allclose(rs['err_jk'] ** 2, np.diag(_jk_cov_loop(sa_fill / sb_fill)))
    assert 'full values filled in for 1 patches of a and 2 of b' in rs['note']
    assert np.allclose(rs['value'], a.value / sc.value[0])
    # the same key but fewer than 3 patches: independent, and the note says why
    few = tj.combine(_stat(a.value, sa[:2], [0, 1], 'k'), _stat(b.value, sb[:2], [0, 1], 'k'))
    assert not few['joint'] and 'fewer than 3' in few['note'] and 'different patch' not in few['note']
    with pytest.raises(ValueError, match='do not match'):
        tj.combine(a, _stat([1., 2.], sb[:, :2], np.arange(P), 'k'))
    with pytest.raises(ValueError, match="'ratio' or 'difference'"):
        tj.combine(a, b, 'sum')


def test_tsz_groups_share_patches_and_tsz_ksz_do_not(group, tmp_path):
    cfg, res = group
    g1 = tj.load_tsz_group(tj.tsz_group_path(cfg, 'bins'))
    g2 = tj.load_tsz_group(tj.tsz_group_path(cfg, 'outer'))
    assert g1['patch_key'] == g2['patch_key']
    s1 = tj.outer_sums(g1, selections=['b0'], maps=[MAPS[0]['tag']])['stat']
    s2 = tj.outer_sums(g2, selections=['b0'], maps=[MAPS[0]['tag']])['stat']
    r = tj.combine(s1, s2, 'difference')                  # the same selection in two groups: exactly zero
    assert r['joint'] and np.allclose(r['value'], 0.) and np.allclose(r['err_jk'], 0.)
    full = tj.full_stat(g1, maps=[MAPS[0]['tag']], r_min=2.875)
    rb = tj.combine(tj.outer_sums(g1, maps=[MAPS[0]['tag']])['stat'], full, 'ratio')
    assert rb['joint'] and rb['value'].shape == (3,)
    path, _, _ = ksz_file(tmp_path)
    k = tj.ksz_outer_sums(tj.load_ksz_group(path, ['sel-a', 'sel-b'], 'subset_mean'), r_min=1.75)
    assert not tj.combine(s1, k['stat'].linear([[1., 0.]]), 'ratio')['joint']


def test_ksz_patch_key_names_the_run(tmp_path):
    """The kSZ patches are fitted on the union of every filter's stacked objects: the filters of one run share the
    key; a run with other filters (another union, other patches and draws) has another key."""
    import json as _json
    import tsz_hole_ksz as H
    path, res, cfg = ksz_file(tmp_path)
    keys = {fn: tj.load_ksz_group(os.path.join(os.path.dirname(os.path.dirname(path)), fn, 'ksz_hole.npz'),
                                  ['sel-a'], 'subset_mean')['patch_key'] for fn in cfg['filters']}
    assert len(set(keys.values())) == 1
    cfg2 = _json.loads(_json.dumps(cfg))
    cfg2['filters'] = ['DSigma_lensing']
    cfg2['output']['dir'] = '{tsz_root}/hole/ksz_v2only'
    H.run_sample(cfg2, 'S', cfg2['samples']['S'], n_boot=20, nproc=1, write=True, guard=False)
    k2 = tj.load_ksz_group(os.path.join(str(tmp_path), 'hole', 'ksz_v2only', 'S', 'DSigma_lensing', 'ksz_hole.npz'),
                           ['sel-a'], 'subset_mean')
    assert k2['patch_key'] != keys['DSigma_lensing']
