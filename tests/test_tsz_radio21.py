"""Tests of the radio-clean restack with the 2.1' NVSS cut: the pure functions of desi/spec_Y3/checks/tsz_radio21_check.py
on synthetic inputs, and the structure of the configs configs/tsz/radio21_stack_*.yaml (resolved paths only; no data
is read).

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/test_tsz_radio21.py
"""
import importlib.util
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, SPEC)

import tsz_stack as TS  # noqa: E402

_spec = importlib.util.spec_from_file_location('tsz_radio21_check', os.path.join(SPEC, 'checks', 'tsz_radio21_check.py'))
rc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rc)


##################################################################################
# Pure functions

def test_outer_bins_and_block_sum():
    radii = np.array([1.0, 1.6, 2.25, 2.875, 3.5, 4.1, 4.75, 5.35, 6.0])
    io = rc.outer_bins(radii)
    np.testing.assert_array_equal(io, [3, 4, 5, 6, 7, 8])
    K, n = 2, len(radii)
    rng = np.random.default_rng(1)
    prof = rng.normal(size=(K, n))
    A = rng.normal(size=(K * n, K * n))
    C = A @ A.T
    s, e = rc.block_sum(prof, C, 1, io)
    assert s == pytest.approx(prof[1, io].sum())
    idx = n + io
    one = np.ones(len(io))
    assert e == pytest.approx(np.sqrt(one @ C[np.ix_(idx, idx)] @ one))


def test_chi2_hartlap_against_hand_computation():
    d = np.array([1., 2., 0.5])
    C = np.diag([1., 4., 0.25])
    out = rc.chi2_hartlap(d, C, 100)
    h = (100 - 3 - 2) / (100 - 1)
    assert out['chi2'] == pytest.approx(h * 3.)
    assert out['dof'] == 3 and out['hartlap'] == pytest.approx(h)


def test_profile_dev_scales_per_map_and_handles_nonfinite():
    ref = np.array([[1e-8, 2e-8], [3., -4.]])
    a = ref.copy()
    assert rc.profile_dev(a, ref) == 0.
    a[0, 1] += 2e-20          # 1e-12 of the y map's largest |value|
    a[1, 0] += 4e-12          # 1e-12 of the band's
    assert rc.profile_dev(a, ref) == pytest.approx(1e-12, rel=1e-3)
    b = ref.copy()
    b[0, 0] = np.nan
    assert rc.profile_dev(b, ref) == float('inf')
    ref2 = ref.copy()
    ref2[0, 0] = np.nan
    assert rc.profile_dev(b, ref2) == 0.
    with pytest.raises(ValueError):
        rc.profile_dev(ref[:, :1], ref)


def test_map_rows_and_flat_rows():
    assert rc.map_rows(['b', 'a'], ['a', 'x', 'b']) == [2, 0]
    with pytest.raises(KeyError):
        rc.map_rows(['c'], ['a', 'b'])
    np.testing.assert_array_equal(rc.flat_rows([2, 0], 3), [6, 7, 8, 0, 1, 2])


def _stack(tags, prof, cov, counts=None, n_boot=10000, n_patch=100):
    return {'profile': prof, 'map_tags': tags, 'cov_jk': cov, 'cov_boot': cov, 'counts': counts,
            'n_boot': n_boot, 'n_patch': n_patch}


def test_compare_stack_on_a_subset_of_maps_in_another_order():
    rng = np.random.default_rng(2)
    n = 4
    ref_tags = ['m0', 'm1', 'm2']
    prof = rng.normal(size=(3, n))
    A = rng.normal(size=(3 * n, 3 * n))
    C = A @ A.T
    counts = np.array([10., 11., 12.])
    ref = _stack(ref_tags, prof, C, counts)
    ks = [2, 0]
    idx = rc.flat_rows(ks, n)
    new = _stack(['m2', 'm0'], prof[ks].copy(), C[np.ix_(idx, idx)].copy(), counts[ks].copy())
    out = rc.compare_stack(new, ref)
    assert out['ok'] and out['bit_identical'] and out['counts_equal']
    assert out['profile_dev'] == 0. and out['cov_jk_dev'] == 0. and out['cov_boot_dev'] == 0.
    # a profile off by more than the tolerance fails
    bad = dict(new, profile=new['profile'] * (1 + 1e-9))
    assert not rc.compare_stack(bad, ref)['ok']
    # counts that differ fail
    assert not rc.compare_stack(dict(new, counts=new['counts'] + 1), ref)['ok']
    # a different bootstrap (n_boot) is not compared; a different patch count is not compared
    o = rc.compare_stack(dict(new, n_boot=16, cov_boot=new['cov_boot'] * 2), ref)
    assert o['cov_boot_dev'] is None and o['ok']
    o = rc.compare_stack(dict(new, n_patch=99, cov_jk=new['cov_jk'] * 2), ref)
    assert o['cov_jk_dev'] is None and o['ok']
    # a covariance off at the same patch count fails
    assert not rc.compare_stack(dict(new, cov_jk=new['cov_jk'] * (1 + 1e-6)), ref)['ok']


def test_compare_stack_compares_both_profiles_of_a_double_difference():
    n = 3
    p = np.arange(6.).reshape(2, n) + 1
    C = np.eye(2 * n)
    ref = dict(_stack(['a', 'b'], p, C), profile_a=p * 2, profile_b=p * 3)
    new = dict(_stack(['a', 'b'], p.copy(), C.copy()), profile_a=p * 2, profile_b=p * 3 * (1 + 1e-9))
    assert not rc.compare_stack(new, ref)['ok']
    new['profile_b'] = p * 3
    assert rc.compare_stack(new, ref)['ok']


def test_stack_keep_is_the_stack_rule():
    last = np.array([0., 0.5, 1., -1., 2., 0.], dtype=np.float32)
    fm = np.zeros((6, 3))
    fm[5, 1] = np.nan
    keep = rc.stack_keep(last, fm)
    np.testing.assert_array_equal(keep, [True, True, False, False, False, False])
    ref = TS.map_masks(last.astype(float)[None], fm[None], 'none', 'per_map', drop_nonfinite=True)[0]
    np.testing.assert_array_equal(keep, ref)


def test_radio_fractions_counts_and_complement():
    n = 1000
    rng = np.random.default_rng(3)
    base = rng.random(n) < 0.7
    sep = rng.uniform(0., 10., n)
    keeps = {rc.R10: sep > 1.0, rc.R21: sep > 2.1, rc.M21: sep <= 2.1}
    out = rc.radio_fractions(base, keeps, sep, {'hole1.96': 1.96, 'hole2.59': 2.59})
    assert out['n_rows'] == n and out['n_stacked'] == base.sum()
    assert out['removed_rows_clean2.1'] == pytest.approx(np.mean(sep <= 2.1))
    assert out['removed_stacked_clean1.0'] == pytest.approx(np.sum(base & (sep <= 1.0)) / base.sum())
    assert out['n_stacked_clean2.1'] + out['n_stacked_matched2.1'] == out['n_stacked']
    assert out['matched2.1_is_complement']
    m = base & (sep <= 2.1)
    assert out['frac_matched2.1_sep_le_hole1.96'] == pytest.approx(np.sum(m & (sep <= 1.96)) / m.sum())
    assert out['frac_matched2.1_sep_le_hole2.59'] == 1.
    keeps[rc.M21] = sep <= 2.0
    assert not rc.radio_fractions(base, keeps, sep, {})['matched2.1_is_complement']


##################################################################################
# Configs (resolve only: no file is read)

CONFIGS = [(s, f) for s in rc.SAMPLES for f in rc.FILTERS]


@pytest.mark.parametrize('sample,flab', CONFIGS)
def test_config_structure_and_paths(sample, flab):
    path = os.path.join(SPEC, rc.STACK_TEMPLATE.format(sample=sample, flab=flab))
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cat = rc.SAMPLES[sample]
    assert cfg['data']['cat_names'] == [cat]
    assert cfg['data']['filterType'] == rc.FILTERS[flab][0]
    assert cfg['stack_tag'] == f"radio21_{sample}_{rc.FILTERS[flab][0]}"
    u = cfg['data']['unions']
    assert u[rc.FULL_RAND] == u[rc.CUT_RAND] == ['random-s1', 'random-s2']
    sel = cfg['selection']
    assert sel['extra'] == [None] + rc.RADIO
    assert all(sel['positions'][s] == ['data', rc.CUT_RAND] for s in rc.RADIO)
    assert sel['joint_groups'] == {rc.GROUP: rc.RADIO}
    assert sel['outlier'] == ['none'] and 'nulling' not in cfg
    # the settings of the existing stacks the check reproduces
    ref = 'stack_more_randoms_{s}.yaml' if flab == 'v2' else 'hole_stack_{s}_' + flab[4:] + '.yaml'
    with open(os.path.join(SPEC, 'configs', 'tsz', ref.format(s=sample))) as f:
        rcfg = yaml.safe_load(f)
    assert cfg['errors'] == rcfg['errors']
    assert cfg['errors']['jackknife']['n_patch'] == 100
    assert cfg['data']['catalogue'] == rcfg['data']['catalogue']
    assert cfg['data']['filterType'] == rcfg['data']['filterType']
    rtags = [m['tag'] for m in rcfg['maps']]
    assert [m['tag'] for m in cfg['maps']] == rc.MAPS and all(t in rtags for t in rc.MAPS)
    for k in ('mvir_range', 'z_range', 'multi_map', 'drop_nonfinite'):
        assert sel[k] == rcfg['selection'][k]
    # every output the check reads is resolved, inside the new stack folder
    paths = rc.stack_paths(cfg, cat)
    out_dir = f"{rc.TSZ}/stacks/radio21_{sample}_{rc.FILTERS[flab][0]}/"
    flat = [paths['joint'], paths['random_full'], paths['diff_full']]
    for key in ('data', 'random_cut', 'diff_cut', 'dd_cut', 'rterm_cut', 'data_seldiff'):
        flat += list(paths[key].values())
    assert all(p.startswith(out_dir) for p in flat)
    assert len(set(flat)) == len(flat)
    # the reference files are the existing stacks of the same objects
    pairs = rc.reproduction_pairs(paths, f"{rc.TSZ}/stacks/{rc.FILTERS[flab][1].format(sample=sample)}", cat)
    assert all(new.startswith(out_dir) and not ref.startswith(out_dir) for _, new, ref in pairs)
