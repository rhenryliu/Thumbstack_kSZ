"""Tests of tsz_ymap_family.py (the y deficit on every NILC y map): the sums over R0 >= 2.875' and their errors from
the covariance block (not quadrature), the ratio of two maps through their joint covariance, the reading of a fake
stack file, and the fit-name rule of the two-sample simulation target.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_ymap_family as Y  # noqa: E402

RADII = np.linspace(1., 6., 9)


def _fake(tmp_path, maps, prof, cov):
    p = tmp_path / 'stack.npz'
    np.savez(p, profile=prof, cov_jk=cov, RApArcmin=RADII, map_tags=np.array(maps),
             filterType=np.array('DSigma_lensing'), meta=np.array(json.dumps({'n_patch': 100})))
    return str(p)


def test_sums_and_ratio_errors_use_the_joint_covariance(tmp_path):
    rng = np.random.default_rng(1)
    maps = ['a', 'b', 'c']
    prof = rng.normal(1., 0.1, size=(3, 9))
    A = rng.normal(size=(27, 27))
    cov = 1e-3 * (A @ A.T / 27 + np.eye(27))
    st = Y.load_stack(_fake(tmp_path, maps, prof, cov), ['a', 'c'], 2.875)
    ib = np.flatnonzero(RADII >= 2.875 - 1e-6)
    assert len(ib) == 6 and np.allclose(st['radii'], RADII[ib])
    S, e = Y.map_sum(st, 'c')
    Cc = cov[np.ix_(18 + ib, 18 + ib)]
    assert np.isclose(S, prof[2, ib].sum()) and np.isclose(e, np.sqrt(Cc.sum()))
    assert not np.isclose(e, np.sqrt(np.trace(Cc)))           # not quadrature of the diagonal
    r, er = Y.sum_ratio_maps(st, 'c', 'a')
    Sa = prof[0, ib].sum()
    assert np.isclose(r, S / Sa)
    idx = np.concatenate([18 + ib, ib])
    g = np.concatenate([np.ones(6), -r * np.ones(6)]) / Sa
    assert np.isclose(er, np.sqrt(g @ cov[np.ix_(idx, idx)] @ g))
    # a Monte Carlo of the ratio agrees with the linear propagation at this S/N
    draws = rng.multivariate_normal(np.concatenate([prof[2, ib], prof[0, ib]]), cov[np.ix_(idx, idx)], size=20000)
    mc = draws[:, :6].sum(1) / draws[:, 6:].sum(1)
    assert abs(np.std(mc) / er - 1.) < 0.05
    assert Y.sum_ratio_maps(st, 'a', 'a') == (1., 0.)


def test_fit_name_of_a_two_sample_target():
    t = {'names': {'fits': ['paper', 'lensfit_LRG_z3', 'lensfit_LRG_z4']}}
    assert Y.fit_name(t, 'lensfit', 'LRG_z4') == 'lensfit_LRG_z4' and Y.fit_name(t, 'paper', 'LRG_z4') == 'paper'
    assert Y.fit_name({'names': {'fits': ['paper', 'lensfit']}}, 'lensfit', 'LRG_z1') == 'lensfit'
    assert Y.fit_name(t, 'lensfit_comoving', 'LRG_z3') is None


def _ref_csv(tmp_path, rows):
    p = tmp_path / 'rows.csv'
    with open(p, 'w') as f:
        f.write('sample,map,sim,variant,fit,y_ratio\n')
        for r in rows:
            f.write(','.join(str(x) for x in r) + '\n')
    return str(p)


def test_reproduce_fails_on_a_missing_or_perturbed_reference_row(tmp_path):
    sim_rows = [{'sample': 'LRG_z1', 'map': 'nilc-fid', 'random': 'random-s1+s2', 'sim': 'S1', 'fit': f,
                 'data_over_sim': v} for f, v in (('lensfit', 0.377357), ('paper', 0.205684))]
    ck = {'random': 'random-s1+s2', 'variant': 'base', 'rel_tol': 2e-5, 'published': []}
    good = [('LRG_z1', 'nilc-fid', 'S1', 'base', 'lensfit', 0.377357), ('LRG_z1', 'nilc-fid', 'S1', 'base', 'paper', 0.205684)]
    out = Y.reproduce(sim_rows, dict(ck, rows_csv=_ref_csv(tmp_path, good)), str(tmp_path), ['LRG_z1'])
    assert len(out) == 2 and all(r['ok'] for r in out)
    with pytest.raises(ValueError, match='missing'):
        Y.reproduce(sim_rows, dict(ck, rows_csv=_ref_csv(tmp_path, good[:1])), str(tmp_path), ['LRG_z1'])
    bad = [good[0], good[1][:5] + (0.2058 * 1.001,)]
    with pytest.raises(ValueError, match='failed'):
        Y.reproduce(sim_rows, dict(ck, rows_csv=_ref_csv(tmp_path, bad)), str(tmp_path), ['LRG_z1'])
    with pytest.raises(ValueError, match='published'):
        Y.reproduce(sim_rows, dict(ck, rows_csv=_ref_csv(tmp_path, good), published=[
            {'sample': 'LRG_z1', 'map': 'nilc-fid', 'sim': 'S1', 'fit': 'lensfit', 'value': 0.40, 'tol': 0.005,
             'source': 'x'}]), str(tmp_path), ['LRG_z1'])
