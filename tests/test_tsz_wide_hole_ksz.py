"""Tests of the CAP family in the offline kSZ stack (desi/spec_Y3/tsz_hole_ksz.py, config standard: diskring): the CAP
(`diskring`) and the central-hole CAP (`diskring_hole*`) from the driver's .npz, the production guard explicitly not
applicable, the checks of the files, the estimator against the independent loop reference of
tests/test_tsz_hole_ksz.py, and the v2-filter family unchanged: run_sample on the synthetic v2-filter inputs of
tests/test_tsz_hole_ksz.py equals tsz_hole_ksz.py at PRE_UNIT_COMMIT bit for bit. The configs
configs/tsz/wide_hole_ksz_*.yaml. Synthetic inputs only.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import copy
import importlib.util
import json
import os
import subprocess
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, SPEC)
sys.path.insert(0, os.path.join(SPEC, 'checks'))
sys.path.insert(0, os.path.dirname(__file__))

import tsz_hole_ksz as H  # noqa: E402
from test_tsz_hole_ksz import C, ref_mask, ref_profile, write_inputs  # noqa: E402

PRE_UNIT_COMMIT = 'a28c917'   # tsz_hole_ksz.py before the CAP family (unchanged since; 06e64fb did not touch it)
RW = np.linspace(5., 15., 6)
sys.path.insert(0, ROOT)
from dsigma_lensing import bins_from_geomean_monotonic  # noqa: E402
EDGES = bins_from_geomean_monotonic(np.linspace(1., 6., 9), pick='geom')[0]   # edges 2 and 3: 1.9556', 2.5888'
CAPS = ('diskring', 'diskring_hole1.96', 'diskring_hole2.59')


def write_cap_inputs(tmp, n=700, seed=0, sels=None, signal=0.):
    """A catalogue, the three CAP-family filtering files of one pass (shared filtmask) and selection files; a config."""
    rng = np.random.default_rng(seed + 100)
    root = str(tmp)
    catalogue = os.path.join(root, 'cat', 'catalog.txt')
    os.makedirs(os.path.dirname(catalogue))
    ra = rng.uniform(0., 60., n)
    dec = np.degrees(np.arcsin(rng.uniform(-0.5, 0.5, n)))
    vR = rng.normal(40., 300., n)
    cols = np.zeros((n, 16))
    cols[:, 0], cols[:, 1], cols[:, 2], cols[:, 15] = ra, dec, 0.5, vR
    np.savetxt(catalogue, cols, fmt='%.17g')
    st = os.stat(catalogue)
    meta = {'catalogue_file': catalogue, 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime),
            'n_obj': n, 'map_tag': 'maptag', 'mask_tag': 'kszmask'}
    v0 = -(vR - vR.mean()) / C
    fk = np.zeros((n, 6))
    fk[rng.choice(n, 10, replace=False), :] = 2.            # the CAP's filtmask, shared by the pass
    fms = {}
    for name, i in zip(CAPS, (None, 2, 3)):
        fm = rng.normal(0., 1., (n, 6)) + signal * v0[:, None] / 1e-3
        m = dict(meta, filterType=name, filter_pass=list(CAPS))
        arrays = dict(filtmap=fm, filtmask=fk.astype(np.float32), RApArcmin=RW, filtarea=np.ones(6))
        if i is not None:
            m.update(r_hole_arcmin=EDGES[i], hole_lensing_edge_index=i)
            arrays.update(r_hole_arcmin=np.float64(EDGES[i]), hole_lensing_edge_index=np.int64(i))
        d = os.path.join(root, f'spec_Y3_{name}_r5-15-n6', 'maptag', 'kszmask', 'data', 'full_cut', 'CAT')
        os.makedirs(d)
        np.savez(os.path.join(d, f'{name}_filtering.npz'), meta=json.dumps(m), **arrays)
        fms[name] = fm
    sel_dir = os.path.join(root, 'selections', 'CAT')
    os.makedirs(sel_dir)
    for sname, keep in (sels or {}).items():
        np.savez(os.path.join(sel_dir, f'{sname}.npz'), keep=keep,
                 meta=json.dumps(dict(meta, sel_name=sname, definition='synthetic')))
    cfg = {'output': {'root': root, 'dir': '{tsz_root}/wide_hole/ksz'},
           'filtering': {'template': '{tsz_root}/spec_Y3_{filter}_r5-15-n6/{map_tag}/{mask_tag}/{positions}/'
                                     '{field}_{filter_cut}{limit}/{cat}/{filter}_filtering.npz',
                         'map_tag': 'maptag', 'mask_tag': 'kszmask', 'positions': 'data', 'field': 'full',
                         'filter_cut': 'cut'},
           'standard': 'diskring', 'production_guard': False, 'filters': list(CAPS),
           'selection_template': '{tsz_root}/selections/{cat}/{sel}.npz', 'selections': list(sels or {}),
           'n_boot': 100, 'seed': 7, 'boot_batch': 16, 'n_vshuffle': 20, 'vshuffle_seed0': 0,
           'jackknife': {'enabled': True, 'n_patch': 8, 'seed': 1, 'n_iter': 10, 'n_sample': 10000},
           'save_samples': True, 'outer_r_min': 5.0, 'outer_n_bins': 6,
           'conversion': {'T_CMB_K': 2.7255, 'v_los_km_s': 300., 'c_km_s': 299792.458},
           'samples': {'S': {'cat': 'CAT', 'sub': '', 'r_V': 0.65, 'catalogue': catalogue}}}
    return cfg, vR, fms, fk


def test_cap_family_end_to_end(tmp_path):
    n = 700
    keep = np.arange(n) % 3 != 0
    cfg, vR, fms, fk = write_cap_inputs(tmp_path, n=n, sels={'twothirds': keep}, signal=0.3)
    res = H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=60, nproc=1, write=True)
    assert res['checks']['production_guard'].startswith('not applicable')
    for name, i in zip(CAPS, (None, 2, 3)):
        a = res['arrays'][name]
        np.testing.assert_array_equal(a['R0'], RW)
        assert a['valid_bins'].all() and a['outer6_bins'].all()
        if i is None:
            assert 'hole_lensing_edge_index' not in a and float(a['r_hole_arcmin']) == 0.
        else:
            assert int(a['hole_lensing_edge_index']) == i and float(a['r_hole_arcmin']) == EDGES[i]
        for sel, kp in (('full', None), ('twothirds', keep)):
            m = ref_mask(fms[name], fk, np.ones(6, bool), kp)
            mu = vR.mean() if sel == 'full' else vR[kp].mean()
            for conv in H.conventions_for(sel):
                want = ref_profile(fms[name], np.ones(6, bool), vR, m, vR.mean() if conv == 'catalogue_mean' else mu)
                got = res['per'][(name, sel, conv)]['profile']
                np.testing.assert_allclose(got, want, rtol=1e-10)
        row = [r for r in res['summary'] if r['filter'] == name and r['selection'] == 'full'][0]
        assert row['ksz_sum_outer6_uK'] == pytest.approx(float(np.sum(a['profile_uK'][0])), rel=1e-12)
        path = os.path.join(str(tmp_path), 'wide_hole', 'ksz', 'S', name, 'ksz_hole.npz')
        with np.load(path) as f:
            meta = json.loads(str(f['meta']))
        assert meta['standard'] == 'diskring' and meta['production_dir'] is None
        assert "R0 >= 5'" in meta['what'] and "the CAP's (diskring)" in meta['what'] and '2.875' not in meta['what']
    assert res['joint_filters']['profile_uK'].shape == (18,)


@pytest.mark.parametrize('change, match', [
    ({'production_guard': None}, 'production_guard: false'),
    ({'production_guard': True}, 'production_guard: false'),
    ({'standard': 'DSigma'}, 'standard must be'),
    ({'filters': ['diskring', 'DSigma_lensing_hole1.96']}, 'not diskring nor'),
    ({'filters': ['diskring_hole1.96', 'diskring_hole2.59']}, 'must be among the filters'),
])
def test_cap_family_refusals(tmp_path, change, match):
    cfg, _, _, _ = write_cap_inputs(tmp_path, n=200)
    for k, v in change.items():
        if v is None:
            del cfg[k]
        else:
            cfg[k] = v
    with pytest.raises(ValueError, match=match):
        H.run_sample(cfg, 'S', cfg['samples']['S'], n_boot=5, write=False)


def test_cap_family_file_checks(tmp_path):
    cfg, _, _, fk = write_cap_inputs(tmp_path, n=200)
    spec = cfg['samples']['S']
    H.load_inputs(cfg, spec)
    with pytest.raises(ValueError, match="only DSigma_lensing has production"):
        H.load_inputs(dict(cfg, filter_sources={'diskring': 'production'}), spec)
    with pytest.raises(ValueError, match='no production text files'):
        H.load_inputs(cfg, spec, source='production')
    for mode in (H.check_production, H.check_smoke):
        with pytest.raises(ValueError, match='DSigma_lensing only'):
            mode(cfg, ['S'], 'x', 1) if mode is H.check_smoke else mode(cfg, ['S'], 5, 1)
    p = H.filtering_path(cfg, spec, 'diskring_hole1.96')
    with np.load(p) as f:
        good = {k: f[k] for k in f.files}

    def write(**change):
        arrays = dict(good)
        meta = json.loads(str(arrays['meta']))
        for k, v in change.items():
            if k.startswith('meta_'):
                meta[k[5:]] = v
            elif v is None:
                arrays.pop(k)
            else:
                arrays[k] = v
        arrays['meta'] = json.dumps(meta)
        np.savez(p, **arrays)

    for change, match in (({'hole_lensing_edge_index': None}, 'central-hole CAP keys'),
                          ({'valid_bins': np.ones(6, bool)}, 'central-hole CAP keys'),
                          ({'r_hole_arcmin': np.float64(2.5888)}, "name's radius"),
                          ({'meta_filterType': 'diskring_hole2.59'}, 'meta filterType'),
                          ({'RApArcmin': np.linspace(1., 6., 6)}, 'smallest R'),
                          ({'hole_lensing_edge_index': np.int64(3)}, 'is not lensing bin edge 3')):
        write(**change)
        with pytest.raises(ValueError, match=match):
            H.load_inputs(cfg, spec)
    write()
    fk2 = fk.copy()
    fk2[0, -1] = 5.
    q = H.filtering_path(cfg, spec, 'diskring_hole2.59')
    with np.load(q) as f:
        arrays = {k: f[k] for k in f.files}
    arrays['filtmask'] = fk2.astype(np.float32)
    np.savez(q, **arrays)
    with pytest.raises(ValueError, match="differ from diskring's"):
        H.load_inputs(cfg, spec)


def test_v2_family_configs_unchanged(tmp_path):
    """The repo's v2-filter kSZ configs keep the v2 filter as standard (their guard runs); the wide ones are the CAP's."""
    for name in ('hole_ksz_LRG', 'hole_ksz_BGS'):
        with open(os.path.join(SPEC, 'configs', 'tsz', f'{name}.yaml')) as f:
            assert H.standard_of(yaml.safe_load(f)) == 'DSigma_lensing'
    for name in ('wide_hole_ksz_LRG', 'wide_hole_ksz_BGS'):
        with open(os.path.join(SPEC, 'configs', 'tsz', f'{name}.yaml')) as f:
            cfg = yaml.safe_load(f)
        assert H.standard_of(cfg) == 'diskring' and cfg['filters'] == list(CAPS)
        assert 'production' not in cfg and cfg['outer_r_min'] == 5.0 and cfg['outer_n_bins'] == 6
        assert '_r5-15-n6/' in cfg['filtering']['template'] and cfg['filtering']['map_tag'] == 'hilc-fullres-tt-17000'
    cfg, _, _ = write_inputs(tmp_path, n=100)
    with pytest.raises(ValueError, match='production_guard is for standard diskring'):
        H.standard_of(dict(cfg, production_guard=False))


@pytest.fixture(scope='module')
def old_module(tmp_path_factory):
    try:
        src = subprocess.check_output(['git', '-C', ROOT, 'show', f'{PRE_UNIT_COMMIT}:desi/spec_Y3/tsz_hole_ksz.py'],
                                      stderr=subprocess.DEVNULL).decode()
    except Exception:   # noqa: BLE001
        pytest.skip('git history not available')
    path = tmp_path_factory.mktemp('old_code') / 'tsz_hole_ksz_pre_cap.py'
    path.write_text(src)
    spec = importlib.util.spec_from_file_location('tsz_hole_ksz_pre_cap', str(path))
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    assert not hasattr(old, 'standard_of')
    return old


def test_v2_family_bit_for_bit_against_pre_unit_commit(tmp_path, old_module):
    """run_sample on the synthetic v2-filter inputs (two hole filters, a selection, bootstrap, jackknife, shuffles):
    every array and table row equals tsz_hole_ksz.py at PRE_UNIT_COMMIT bit for bit."""
    n = 500
    cfg, _, _ = write_inputs(tmp_path, n=n, sels={'half': np.arange(n) % 2 == 0}, signal=0.2)
    new = H.run_sample(copy.deepcopy(cfg), 'S', cfg['samples']['S'], n_boot=40, write=False, guard=False)
    old = old_module.run_sample(copy.deepcopy(cfg), 'S', cfg['samples']['S'], n_boot=40, write=False, guard=False)
    assert new['arrays'].keys() == old['arrays'].keys()
    for fn in old['arrays']:
        assert new['arrays'][fn].keys() == old['arrays'][fn].keys()
        for k, v in old['arrays'][fn].items():
            w = new['arrays'][fn][k]
            assert np.asarray(w).dtype == np.asarray(v).dtype and np.asarray(w).tobytes() == np.asarray(v).tobytes(), (fn, k)
    for k in ('rows', 'summary'):
        assert json.dumps(new[k], default=str, sort_keys=True) == json.dumps(old[k], default=str, sort_keys=True)
    for k in old['joint_filters']:
        assert np.asarray(new['joint_filters'][k]).tobytes() == np.asarray(old['joint_filters'][k]).tobytes()
    assert new['checks'] == old['checks'] and new['overlap'] == old['overlap']
