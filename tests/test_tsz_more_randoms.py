"""Tests of the more-random-positions unit: the disjoint random draw (make_tsz_random_catalog.py,
positions.n_random_multiple and positions.exclude), the union of position sets in the offline stacking
(tsz_stack.py, data.unions), the random-set comparison of the Phase 1 summary (tsz_phase1_summary.py,
phase1.random_sets), and that existing configs give the same outputs as the code before this unit.

All inputs are synthetic (pytest tmp_path), except the config-level checks, which read the configs in
desi/spec_Y3/configs/tsz/ and the code at commit PRE_UNIT_COMMIT (git show, read only).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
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
CFG_DIR = os.path.join(SPEC, 'configs', 'tsz')
sys.path.insert(0, ROOT)
sys.path.insert(0, SPEC)
sys.path.insert(0, os.path.dirname(__file__))

import make_tsz_random_catalog as mrc  # noqa: E402
import tsz_compare  # noqa: E402
import tsz_stack as ts  # noqa: E402
from test_tsz_stack import MAPS, NRAP, RADII, make_config, true_profiles, write_selection  # noqa: E402

FT = 'DSigma_lensing'
PRE_UNIT_COMMIT = 'e5707a6'   # the tsz branch before this unit (unions, disjoint draws, random_sets)
UNION = 'random-s1+s2'


def _old_module(tmp_path, rel, name):
    """The file desi/spec_Y3/{rel} at PRE_UNIT_COMMIT, imported as module *name* (skip without git)."""
    try:
        src = subprocess.check_output(['git', '-C', ROOT, 'show', f'{PRE_UNIT_COMMIT}:desi/spec_Y3/{rel}'],
                                      stderr=subprocess.DEVNULL).decode()
    except Exception:
        pytest.skip('git history not available')
    path = tmp_path / 'old_code' / f'{name}.py'
    path.parent.mkdir(exist_ok=True)
    path.write_text(src)
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod   # forked bootstrap workers find _boot_batch by name
    spec.loader.exec_module(mod)
    return mod


##################################################################################
# The disjoint draw

def _random_cfg(tmp_path, seed, **pos):
    return {'output': {'root': str(tmp_path / 'out')},
            'data': {'field': 'full', 'filter_cut': 'x', 'cat_fn': 'cat.txt', 'cat_names': ['C'],
                     'cat_dir': str(tmp_path / 'data')},
            'positions': dict(type='random', seed=seed, source_cat_dir=str(tmp_path / 'src'), **pos)}


def _write_source(tmp_path, n_source=300, n_data=40):
    src = tmp_path / 'src' / 'C' / 'cat.txt'
    src.parent.mkdir(parents=True)
    lines = [f"{i} {i * 0.5:.3f} 0.4\n" for i in range(n_source)]
    src.write_text(''.join(lines))
    data = tmp_path / 'data' / 'C' / 'cat.txt'
    data.parent.mkdir(parents=True)
    data.write_text('1 2 3\n' * n_data)
    return lines


def test_draw_rows_excluding_reduces_to_draw_rows():
    for n_total, n, seed in ((50, 20, 3), (1000, 999, 0), (7, 1, 11)):
        np.testing.assert_array_equal(mrc.draw_rows_excluding(n_total, n, seed), mrc.draw_rows(n_total, n, seed))
        np.testing.assert_array_equal(mrc.draw_rows_excluding(n_total, n, seed, []), mrc.draw_rows(n_total, n, seed))
    ex = np.array([5, 3, 3, 99])
    rows = mrc.draw_rows_excluding(100, 97, 1, ex)                  # every row left (3 distinct excluded)
    np.testing.assert_array_equal(rows, np.setdiff1d(np.arange(100), ex))
    with pytest.raises(ValueError, match='cannot draw'):
        mrc.draw_rows_excluding(100, 98, 1, ex)
    with pytest.raises(ValueError, match='outside'):
        mrc.draw_rows_excluding(100, 5, 1, [100])
    with pytest.raises(ValueError, match='shares 1 rows'):
        mrc.check_disjoint(np.array([1, 2]), np.array([2, 7]), 'x')


def test_disjoint_draw_from_the_rows_left(tmp_path):
    """s1 (1 x N_data, the existing rule), then s2 (4 x N_data excluding s1): s2 is disjoint from s1,
    reproducible from its seed, verbatim source rows, and s1 is untouched and still matches its config."""
    lines = _write_source(tmp_path, n_source=300, n_data=40)
    root = str(tmp_path / 'out')
    cfg1 = _random_cfg(tmp_path, 1, n_random=None)
    (e1,) = mrc.random_plan(cfg1)
    assert 'exclude' not in e1 and 'n_random_multiple' not in e1           # the existing plan, unchanged
    m1 = mrc.make_random_catalogue(e1, root)
    rows1 = np.load(e1['target_file'] + '.rows.npy')
    np.testing.assert_array_equal(rows1, mrc.draw_rows(300, 40, 1))
    s1_bytes = {p: open(e1['target_file'] + p, 'rb').read() for p in ('', '.json', '.rows.npy')}
    assert 'exclude_tags' not in m1 and m1['n_random_rule'] == 'n_data'

    cfg2 = _random_cfg(tmp_path, 2, n_random_multiple=4, exclude=[{'seed': 1}])
    (e2,) = mrc.random_plan(cfg2)
    assert e2['target_file'] == os.path.join(root, 'catalogues', 'random-s2', 'C', 'cat.txt')
    assert e2['exclude'] == [{'tag': 'random-s1', 'target_file': e1['target_file']}]
    m2 = mrc.make_random_catalogue(e2, root)
    rows2 = np.load(e2['target_file'] + '.rows.npy')
    assert len(rows2) == m2['n_random'] == 160 and np.all(np.diff(rows2) > 0)
    assert np.intersect1d(rows1, rows2).size == 0                           # disjoint from s1
    np.testing.assert_array_equal(rows2, mrc.draw_rows_excluding(300, 160, 2, rows1))   # reproducible
    assert open(e2['target_file']).readlines() == [lines[i] for i in rows2]           # verbatim rows
    assert m2['n_random_rule'] == 'n_data_multiple' and m2['n_random_multiple'] == 4
    assert m2['exclude_tags'] == ['random-s1'] and m2['n_excluded_rows'] == 40 and m2['disjoint_checked']
    assert m2['exclude'][0]['n_rows'] == 40
    # s1 unchanged on disk, and both still match their configs (--if-needed keeps them)
    assert {p: open(e1['target_file'] + p, 'rb').read() for p in ('', '.json', '.rows.npy')} == s1_bytes
    assert mrc.sidecar_matches(e1) and mrc.sidecar_matches(e2)
    # a redraw gives the same rows (and the same file)
    before = open(e2['target_file'], 'rb').read()
    mrc.make_random_catalogue(e2, root)
    assert open(e2['target_file'], 'rb').read() == before
    # the sidecar tells the draws apart
    with pytest.raises(ValueError, match='drawn as'):
        mrc.sidecar_matches(dict(e2, n_random_multiple=3))
    with pytest.raises(ValueError, match='drawn as'):
        mrc.sidecar_matches(dict(e2, exclude=[]))
    # s1's rows changed so that they overlap s2: --if-needed refuses
    bad = np.sort(np.concatenate([rows1[:-1], rows2[:1]]))
    np.save(e1['target_file'] + '.rows.npy', bad)
    with pytest.raises(ValueError, match='shares 1 rows'):
        mrc.sidecar_matches(e2)
    np.save(e1['target_file'] + '.rows.npy', rows1)


def test_disjoint_draw_refusals(tmp_path):
    _write_source(tmp_path, n_source=100, n_data=40)
    root = str(tmp_path / 'out')
    (e1,) = mrc.random_plan(_random_cfg(tmp_path, 1, n_random=None))
    with pytest.raises(ValueError, match='cannot read'):                    # s1 not drawn yet
        mrc.make_random_catalogue(mrc.random_plan(_random_cfg(tmp_path, 2, n_random_multiple=1,
                                                              exclude=[{'seed': 1}]))[0], root)
    mrc.make_random_catalogue(e1, root)
    with pytest.raises(ValueError, match='cannot draw 80 rows from the 60'):  # 3 x N_data does not fit
        mrc.make_random_catalogue(mrc.random_plan(_random_cfg(tmp_path, 2, n_random_multiple=2,
                                                              exclude=[{'seed': 1}]))[0], root)
    with pytest.raises(ValueError, match='not both'):
        mrc.random_plan(_random_cfg(tmp_path, 2, n_random=10, n_random_multiple=2))
    with pytest.raises(ValueError, match='positive integer'):
        mrc.random_plan(_random_cfg(tmp_path, 2, n_random_multiple=1.5))
    with pytest.raises(ValueError, match='the set being drawn'):
        mrc.random_plan(_random_cfg(tmp_path, 2, exclude=[{'seed': 2}]))
    with pytest.raises(ValueError, match='seed, label'):
        mrc.random_plan(_random_cfg(tmp_path, 2, exclude=['random-s1']))
    # an excluded draw made from another source file is refused
    os.utime(e1['source_file'], (1.e9, 1.e9))
    with pytest.raises(ValueError, match='was made from'):
        mrc.make_random_catalogue(mrc.random_plan(_random_cfg(tmp_path, 2, n_random_multiple=1,
                                                              exclude=[{'seed': 1}]))[0], root)


def _edit_sidecar(path, **change):
    with open(path) as f:
        meta = json.load(f)
    for k, v in change.items():
        if v is None:
            meta.pop(k, None)
        else:
            meta[k] = v
    with open(path, 'w') as f:
        json.dump(meta, f)


def test_data_file_identity_and_multiple_in_sidecars(tmp_path):
    """New sidecars record the data file's size and mtime and are checked against it; sidecars
    without those keys (all drawn before) are accepted as before. With a multiple, n_random must be
    the multiple times n_data_rows, and the excluded draw's n_data_rows the data rows now."""
    _write_source(tmp_path, n_source=300, n_data=40)
    root = str(tmp_path / 'out')
    (e1,) = mrc.random_plan(_random_cfg(tmp_path, 1, n_random=None))
    m1 = mrc.make_random_catalogue(e1, root)
    (e2,) = mrc.random_plan(_random_cfg(tmp_path, 2, n_random_multiple=4, exclude=[{'seed': 1}]))
    m2 = mrc.make_random_catalogue(e2, root)
    data = e1['data_file']
    for m in (m1, m2):
        assert m['data_size'] == os.path.getsize(data) and m['data_mtime'] == os.path.getmtime(data)
    assert mrc.sidecar_matches(e1) and mrc.sidecar_matches(e2)
    # the data file rewritten (same rows): new sidecars refuse, sidecars without the keys do not
    os.utime(data, (1.e9, 1.e9))
    with pytest.raises(ValueError, match='drawn for the data file'):
        mrc.sidecar_matches(e1)
    with pytest.raises(ValueError, match='drawn for the data file'):
        mrc.sidecar_matches(e2)
    for e in (e1, e2):
        _edit_sidecar(e['target_file'] + '.json', data_size=None, data_mtime=None)
    assert mrc.sidecar_matches(e1) and mrc.sidecar_matches(e2)                 # as for the existing sidecars
    # n_random against the multiple and the recorded data rows
    _edit_sidecar(e2['target_file'] + '.json', n_random=159)
    with pytest.raises(ValueError, match='is not 4 x n_data_rows 40'):
        mrc.sidecar_matches(e2)
    _edit_sidecar(e2['target_file'] + '.json', n_random=164, n_data_rows=41)
    with pytest.raises(ValueError, match='drawn for 40 data rows'):           # s1 was drawn for 40 data rows
        mrc.sidecar_matches(e2)
    _edit_sidecar(e2['target_file'] + '.json', n_random=160, n_data_rows=40)
    assert mrc.sidecar_matches(e2)
    # an excluded draw made for another number of data rows is refused when drawing
    _edit_sidecar(e1['target_file'] + '.json', n_data_rows=39)
    with pytest.raises(ValueError, match='drawn for 39 data rows, the data catalogue has 40'):
        mrc.make_random_catalogue(mrc.random_plan(_random_cfg(tmp_path, 3, n_random_multiple=1,
                                                              exclude=[{'seed': 1}]))[0], root)
    with pytest.raises(ValueError, match='is not 4 x'):
        mrc.check_multiple({'n_random_multiple': 4, 'n_random': 100, 'n_data_rows': None}, 'x')
    with pytest.raises(ValueError, match='the data catalogue has 26'):
        mrc.check_multiple({'n_random_multiple': 4, 'n_random': 100, 'n_data_rows': 25}, 'x', n_data=26)
    mrc.check_multiple({'n_random': 7}, 'x')                                   # no multiple: nothing to check


def test_random_plan_of_existing_configs_unchanged(tmp_path):
    """Every existing filtering config with random positions plans the same draw as before this unit."""
    old = _old_module(tmp_path, 'make_tsz_random_catalog.py', 'mrc_pre_unit')
    n = 0
    for fn in sorted(os.listdir(CFG_DIR)):
        if not fn.endswith('.yaml') or fn.startswith('more_randoms_'):
            continue
        with open(os.path.join(CFG_DIR, fn)) as f:
            cfg = yaml.safe_load(f)
        pos = cfg.get('positions') if isinstance(cfg, dict) else None
        if not isinstance(pos, dict) or pos.get('type') != 'random' or 'data' not in cfg:   # filtering configs only
            continue
        assert mrc.random_plan(cfg) == old.random_plan(cfg), fn
        n += 1
    assert n >= 5


##################################################################################
# Union of position sets in the stacking

def write_positions(root, pos, n, seed, amp=0.):
    """Synthetic catalogue and filtering of MAPS at one positions set; returns (catalogue path, arrays)."""
    truth = true_profiles()
    rng = np.random.default_rng(seed)
    cat = np.zeros((n, 24))
    cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n), rng.uniform(-10, 10, n), 0.5, 2e13
    arrays = {}
    for k, m in enumerate(MAPS):
        scale = 1e-6 if m['unit'] == 'y' else 0.5
        fmap = amp * truth[k] + scale * rng.normal(size=(n, NRAP))
        fmask = np.zeros((n, NRAP), np.float32)
        fmask[rng.choice(n, 3, replace=False), -1] = 2.
        arrays[m['tag']] = (fmap, fmask)
    return write_filtering(root, pos, cat, arrays), cat, arrays


def write_filtering(root, pos, cat, arrays):
    cpath = os.path.join(root, 'cat', pos, 'catalog.txt')
    os.makedirs(os.path.dirname(cpath), exist_ok=True)
    np.savetxt(cpath, cat)
    for m in MAPS:
        fmap, fmask = arrays[m['tag']]
        path = os.path.join(root, 'spec_Y3_' + FT, m['tag'], 'kszmask', pos, 'full_cut', 'CAT', FT + '_filtering.npz')
        os.makedirs(os.path.dirname(path), exist_ok=True)
        meta = {'n_obj': len(fmap), 'catalogue_file': cpath, 'map_tag': m['tag'], 'map_unit': m['unit'],
                'filterType': FT}
        np.savez(path, filtmap=fmap, filtmask=fmask, RApArcmin=RADII,
                 RApEdgesArcmin=np.linspace(0.7, 6.3, NRAP + 1), meta=np.array(json.dumps(meta)))
    return cpath


def union_setup(tmp_path, n=(600, 500, 1400)):
    """data, random-s1, random-s2, and random-cat = random-s1 rows followed by random-s2 rows, written
    by hand (filtering, catalogue, selection); a config stacking data, the union and random-cat."""
    root = str(tmp_path)
    paths = {}
    paths['data'], _, _ = write_positions(root, 'data', n[0], 1, amp=1.)
    paths['random-s1'], c1, a1 = write_positions(root, 'random-s1', n[1], 2)
    paths['random-s2'], c2, a2 = write_positions(root, 'random-s2', n[2], 3)
    cat = np.concatenate([c1, c2])
    arrays = {t: (np.concatenate([a1[t][0], a2[t][0]]), np.concatenate([a1[t][1], a2[t][1]])) for t in a1}
    paths['random-cat'] = write_filtering(root, 'random-cat', cat, arrays)
    rng = np.random.default_rng(7)
    keeps = {p: rng.random(k) < 0.6 for p, k in zip(('data', 'random-s1', 'random-s2'), n)}
    keeps['random-cat'] = np.concatenate([keeps['random-s1'], keeps['random-s2']])
    for p, keep in keeps.items():
        write_selection(root, p, 'sel-a', keep, paths[p])
    write_selection(root, 'data', 'mass', rng.random(n[0]) < 0.4, paths['data'])
    cfg = make_config(tmp_path, paths, n_boot=40)
    cfg['data'].update(positions=['data', UNION, 'random-cat'], unions={UNION: ['random-s1', 'random-s2']},
                       differences=[['data', UNION], ['data', 'random-cat']], catalogue=dict(paths))
    cfg['selection'].update(outlier=['none', 'thumbstack'], multi_map=['per_map'], extra=[None, 'sel-a', 'mass'],
                            positions={'mass': ['data']}, differences=[[None, 'sel-a'], [None, 'mass']])
    cfg['errors']['jackknife'].update(n_patch=10)
    cfg['nulling'] = {'ref_bin': -1, 'weight_cov': 'jk', 'responses': {
        'by_route': {'N': {'source': 'gaussian', 'fwhm': 1.6, 'sampling': 'continuous'},
                     'S': {'source': 'gaussian', 'fwhm': 1.4, 'sampling': 'continuous'}}}}
    return cfg, n


def _csv_bytes(paths):
    return [open(p, 'rb').read() for p in paths]


def test_union_equals_a_concatenated_set(tmp_path):
    """Stacking the union random-s1 + random-s2 gives, array for array and bit for bit, the outputs of
    the same rows concatenated by hand into one positions set (profiles, bootstrap, jackknife on the
    data's centres, outlier cut, selections, data minus random, double and random-corrected
    differences, nulling)."""
    cfg, n = union_setup(tmp_path)
    res = ts.run(cfg)
    assert res['missing'] == []
    assert res['union_inputs'][('CAT', UNION)].keys() == {'random-s1', 'random-s2'}
    pairs = []
    for group in ('outputs', 'differences', 'sel_differences', 'dd_differences', 'rc_differences'):
        for key, out in res[group].items():
            if UNION in key:
                other = tuple('random-cat' if k == UNION else k for k in key)
                pairs.append((out, res[group][other]))
                nk = (group,) + key
                if nk in res['nulling']:
                    assert tsz_compare.identical(res['nulling'][nk], res['nulling'][(group,) + other]) == []
    assert len(pairs) == 2 * 2 + 2 * 2 + 1 * 2 + 1 * 2 + 1 * 2   # outputs, differences, sel, dd, rc (x 2 labels)
    for a, b in pairs:
        assert tsz_compare.identical(a['npz'], b['npz']) == [], a['npz']
        assert _csv_bytes(a['csv']) == _csv_bytes(b['csv'])
    with np.load(res['outputs'][('CAT', UNION, None, 'none')]['npz']) as f:
        meta = json.loads(str(f['meta']))
        assert np.all(f['counts'] == n[1] + n[2] - 6)     # three point-source rows per member
    assert meta['union']['members'] == ['random-s1', 'random-s2'] and meta['union']['member_rows'] == [n[1], n[2]]
    assert meta['selection_meta'] is None and meta['sel_name'] is None
    with np.load(res['outputs'][('CAT', UNION, 'sel-a', 'none')]['npz']) as f:
        assert set(json.loads(str(f['meta']))['selection_meta']) == {'random-s1', 'random-s2'}


def test_union_dry_run_missing_member_and_bad_configs(tmp_path, capsys):
    cfg, n = union_setup(tmp_path, n=(300, 200, 300))
    res = ts.run(cfg, dry_run=True)
    out = capsys.readouterr().out
    assert f'{UNION} (union of random-s1 + random-s2)' in out
    assert res['selection_files'][('CAT', UNION, 'sel-a')] == [
        os.path.join(str(tmp_path), 'selections', p, 'full_cut', 'CAT', 'sel-a.npz') for p in ('random-s1', 'random-s2')]
    # a missing member selection (moved aside): the union and its differences are skipped, the rest is written
    moved = res['selection_files'][('CAT', UNION, 'sel-a')][1]
    os.replace(moved, moved + '.aside')
    cfg['selection']['outlier'] = ['none']
    res = ts.run(cfg)
    assert res['missing'] == [('CAT', UNION)]
    assert not os.path.exists(res['differences'][('CAT', 'data', UNION, None, 'none')]['npz'])
    assert os.path.exists(res['differences'][('CAT', 'data', 'random-cat', None, 'none')]['npz'])
    for bad, match in (({'random-x': ['random-s1', 'random-s2']}, 'not in data.positions'),
                       ({UNION: ['random-s1']}, 'two or more'),
                       ({UNION: ['random-s1', 'random-s1']}, 'two or more'),
                       ({UNION: ['random-s1', UNION]}, 'cannot be a union')):
        c = json.loads(json.dumps(cfg))
        c['data']['unions'] = bad
        with pytest.raises(ValueError, match=match):
            ts.resolve(c)


def test_union_refuses_overlapping_members(tmp_path):
    src = '/x/src.txt'
    a = {'catalogue_file': '/x/a.txt', 'random': {'source_file': src, 'exclude_tags': [], 'n_random': 40, 'seed': 1}}
    b = {'catalogue_file': '/x/b.txt', 'random': {'source_file': src}}
    with pytest.raises(ValueError, match='neither excludes'):
        ts.check_union_disjoint({'random-s1': a, 'random-s3': b})
    rec = {'tag': 'random-s1', 'n_rows': 40, 'seed': 1}
    b2 = dict(b, random={'source_file': src, 'exclude_tags': ['random-s1'], 'exclude': [rec]})
    ts.check_union_disjoint({'random-s1': a, 'random-s2': b2})            # declared and recorded
    # the record does not describe the other member (another seed or size): refused
    for bad in ({'seed': 3}, {'n_rows': 41}):
        b3 = dict(b, random=dict(b2['random'], exclude=[dict(rec, **bad)]))
        with pytest.raises(ValueError, match='not the set it excluded'):
            ts.check_union_disjoint({'random-s1': a, 'random-s2': b3})
    # declared without its record and no row files: cannot be checked
    with pytest.raises(ValueError, match='cannot be checked'):
        ts.check_union_disjoint({'random-s1': a, 'random-s2': dict(b, random={'source_file': src,
                                                                               'exclude_tags': ['random-s1']})})
    ts.check_union_disjoint({'random-s1': a, 'random-x': dict(b, random={'source_file': '/x/other.txt'})})
    with pytest.raises(ValueError, match='same catalogue'):
        ts.check_union_disjoint({'random-s1': a, 'random-s2': dict(a, random={})})
    # with the row files on disk (sidecar rows_file, else next to the catalogue) the rows decide
    fa, fb = str(tmp_path / 'a.txt'), str(tmp_path / 'b.txt')
    np.save(fa + '.rows.npy', np.arange(0, 80, 2))                          # 40 rows
    np.save(fb + '.rows.npy', np.arange(1, 80, 2))
    ma = {'catalogue_file': fa, 'random': {'source_file': src, 'n_random': 40, 'seed': 1}}
    mb = {'catalogue_file': fb, 'random': {'source_file': src, 'n_random': 40, 'seed': 3}}
    ts.check_union_disjoint({'random-s1': ma, 'random-s3': mb})            # undeclared but disjoint rows
    np.save(fb + '.rows.npy', np.arange(0, 40))
    with pytest.raises(ValueError, match='share 20 source rows'):
        ts.check_union_disjoint({'random-s1': ma, 'random-s3': mb})
    mb['random']['exclude_tags'], mb['random']['exclude'] = ['random-s1'], [rec]
    with pytest.raises(ValueError, match='share 20 source rows'):           # a declaration does not override
        ts.check_union_disjoint({'random-s1': ma, 'random-s3': mb})
    np.save(fb + '.rows.npy', np.arange(41, 80))                            # 39 rows, n_random 40
    with pytest.raises(ValueError, match='row file has 39 rows'):
        ts.check_union_disjoint({'random-s1': ma, 'random-s3': mb})
    rows_file = str(tmp_path / 'elsewhere.rows.npy')                         # the sidecar's rows_file wins
    np.save(rows_file, np.arange(80, 120))
    mb['random']['rows_file'] = rows_file
    ts.check_union_disjoint({'random-s1': ma, 'random-s3': mb})


def test_union_requires_the_same_maps():
    base = [{'map_tag': 't0', 'map_path': '/m/0.fits', 'map_cfg': {'route': 'N'}},
            {'map_tag': 't1', 'map_path': '/m/1.fits'}]
    same = json.loads(json.dumps(base))
    ts.check_union_maps({'random-s1': base, 'random-s2': same})
    ts.check_union_maps({'random-s1': [{}, {}], 'random-s2': [{}, {}]})       # nothing recorded: nothing to compare
    for k, change, match in ((1, {'map_path': '/m/other.fits'}, 'map 1 of random-s2'),
                             (0, {'map_cfg': {'route': 'S'}}, 'map_cfg of random-s2'),
                             (0, {'map_size': 2}, None), (1, {'map_mtime': 5.}, None)):
        other = json.loads(json.dumps(base))
        other[k].update(change)
        if match is None:   # recorded on one side only: not compared; on both and different: refused
            ts.check_union_maps({'random-s1': base, 'random-s2': other})
            ref = json.loads(json.dumps(base))
            ref[k].update({key: v + 1 for key, v in change.items()})
            with pytest.raises(ValueError, match=list(change)[0]):
                ts.check_union_maps({'random-s1': ref, 'random-s2': other})
        else:
            with pytest.raises(ValueError, match=match):
                ts.check_union_maps({'random-s1': base, 'random-s2': other})
    other = json.loads(json.dumps(base))
    del other[0]['map_path']
    with pytest.raises(ValueError, match='map 0'):
        ts.check_union_maps({'random-s1': base, 'random-s2': other})


def test_union_member_catalogue_must_be_the_filtered_one(tmp_path):
    """The catalogue read for a union member must be its filtering's catalogue: same real path, and
    the same size and mtime where the filtering meta records them."""
    cfg, n = union_setup(tmp_path, n=(300, 200, 300))
    cfg['selection'].update(outlier=['none'], extra=[None], positions=None, differences=None)
    cfg['data'].update(positions=['data', UNION], differences=[['data', UNION]])
    path = cfg['data']['catalogue']['random-s2']
    copy = path + '.copy.txt'
    with open(path, 'rb') as f, open(copy, 'wb') as g:
        g.write(f.read())
    bad = json.loads(json.dumps(cfg))
    bad['data']['catalogue']['random-s2'] = copy
    with pytest.raises(ValueError, match='union member random-s2: catalogue .* but the filtering was made on'):
        ts.run(bad)
    meta = {'catalogue_file': path, 'catalogue_size': os.path.getsize(path), 'catalogue_mtime': os.path.getmtime(path)}
    ts.check_catalogue_identity(path, meta, 'x')
    with pytest.raises(ValueError, match='catalogue_size'):
        ts.check_catalogue_identity(path, dict(meta, catalogue_size=meta['catalogue_size'] + 1), 'x')
    with pytest.raises(ValueError, match='catalogue_mtime'):
        ts.check_catalogue_identity(path, dict(meta, catalogue_mtime=1.e9), 'x')
    res = ts.run(cfg)                                                          # the configured catalogues pass
    assert res['missing'] == []


##################################################################################
# Existing configs: the same outputs as before this unit

def test_existing_config_outputs_unchanged(tmp_path):
    """A Phase-1-like config without data.unions (selections, nested, double and random-corrected
    differences, both outlier labels, nulling) gives the outputs of the code at PRE_UNIT_COMMIT: every
    array bit for bit, every CSV byte for byte, and the same meta up to its time and commit stamps."""
    old = _old_module(tmp_path, 'tsz_stack.py', 'tsz_stack_pre_unit')
    cfg, n = union_setup(tmp_path, n=(500, 400, 300))
    cfg['data'].update(positions=['data', 'random-s1'], differences=[['data', 'random-s1']])
    del cfg['data']['unions']
    cfg['selection']['multi_map'] = ['per_map', 'union']
    cfg_old = json.loads(json.dumps(cfg))
    cfg_old['paths']['output_dir'] = '{tsz_root}/stacks_old/{stack_tag}'
    res_new, res_old = ts.run(cfg), old.run(cfg_old)
    files = sorted(os.listdir(res_new['out_dir']))
    assert files == sorted(os.listdir(res_old['out_dir'])) and len(files) > 60
    skip = {'timestamp', 'git_commit', 'bootstrap_seconds', 'config'}
    for f in files:
        a, b = os.path.join(res_new['out_dir'], f), os.path.join(res_old['out_dir'], f)
        if f.endswith('.csv'):
            assert open(a, 'rb').read() == open(b, 'rb').read(), f
            continue
        assert tsz_compare.identical(a, b) == [], f
        with np.load(a) as fa, np.load(b) as fb:
            ma, mb = json.loads(str(fa['meta'])), json.loads(str(fb['meta']))
        assert {k: v for k, v in ma.items() if k not in skip} == {k: v for k, v in mb.items() if k not in skip}, f


def test_resolve_of_existing_stack_configs_unchanged(tmp_path):
    """Every existing stack config resolves to the same inputs and outputs as before this unit."""
    old = _old_module(tmp_path, 'tsz_stack.py', 'tsz_stack_pre_unit_resolve')
    n = 0
    for fn in sorted(os.listdir(CFG_DIR)):
        if not (fn.startswith('stack_') and fn.endswith('.yaml')) or fn.startswith('stack_more_randoms'):
            continue
        with open(os.path.join(CFG_DIR, fn)) as f:
            cfg = yaml.safe_load(f)
        if 'data' not in cfg or 'positions' not in cfg['data']:
            continue                                   # summary configs
        new_res, old_res = ts.resolve(cfg), old.resolve(cfg)
        assert {k: new_res[k] for k in old_res} == old_res, fn
        assert set(new_res) - set(old_res) == {'unions', 'union_inputs', 'union_catalogues'}
        assert not new_res['unions'] and not new_res['union_inputs'] and not new_res['union_catalogues']
        n += 1
    assert n >= 20


##################################################################################
# The configs of this unit

def test_more_randoms_configs_consistent():
    """The stack configs name the maps of the filtering configs (tags from tsz_maps), stack the union
    second (the summary's measurement) and list every member's catalogue; the filtering configs draw
    random-s2 as 4 x N_data excluding random-s1."""
    import make_tsz_stacks_yaml as drv
    import tsz_maps
    tags = {}
    for st in ('LRG', 'BGS'):
        with open(os.path.join(CFG_DIR, f'more_randoms_{st}.yaml')) as f:
            fcfg = yaml.safe_load(f)
        assert tsz_maps.positions_tag(fcfg['positions']) == 'random-s2'
        assert fcfg['positions']['n_random_multiple'] == 4 and fcfg['positions']['exclude'] == [{'seed': 1}]
        tags[st] = [tsz_maps.resolve_map(m, check_exists=False)[2] for m in drv.map_configs(fcfg)]
        assert len(tags[st]) == 9
    names = [f for f in os.listdir(CFG_DIR) if f.startswith('stack_more_randoms_') and 'summary' not in f]
    assert len(names) == 10
    for fn in names:
        with open(os.path.join(CFG_DIR, fn)) as f:
            cfg = yaml.safe_load(f)
        st = 'BGS' if 'BGS' in fn else 'LRG'
        assert [m['tag'] for m in cfg['maps']] == tags[st], fn
        assert cfg['stack_tag'].startswith('more_randoms_')
        d = cfg['data']
        assert d['positions'] == ['data', UNION, 'random-s1', 'random-s2'] and d['unions'] == {UNION: ['random-s1', 'random-s2']}
        assert set(d['catalogue']) == {'data', 'random-s1', 'random-s2'}
        res = ts.resolve(cfg)
        assert res['unions'] == {UNION: ['random-s1', 'random-s2']} and len(res['differences']) >= 3
        assert set(cfg['nulling']['responses']['by_tag']) == set(tags[st])
        assert cfg['phase1']['random_sets'] == {'sets': [UNION, 'random-s1', 'random-s2'], 'reference': 'random-s1'}
        if '_lens_' in fn:
            assert cfg['selection']['extra'] == [cfg['phase1']['selection']]


##################################################################################
# The summary's random-set comparison

def test_summary_random_sets_table(tmp_path, capsys):
    import tsz_phase1_summary as p1
    cfg, n = union_setup(tmp_path, n=(800, 600, 1600))
    cfg['data'].update(positions=['data', UNION, 'random-s1', 'random-s2'],
                       differences=[['data', UNION], ['data', 'random-s1'], ['data', 'random-s2']])
    cfg['selection'].update(outlier=['none'], extra=None, positions=None, differences=None)
    cfg['errors']['n_boot'] = 400
    cfg['errors']['jackknife']['n_patch'] = 20
    cfg['phase1'] = {'measurement': 'difference', 'r_min_significance': 2.875,
                     'random_sets': {'sets': [UNION, 'random-s1', 'random-s2'], 'reference': 'random-s1'}}
    res = ts.run(cfg)
    assert res['missing'] == []
    path = str(tmp_path / 'stack.yaml')
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    s = p1.Sample('S', {'stack': path}, str(tmp_path))
    assert s.ok and s.rand_pos == UNION
    T = p1.tables_random_sets(s)
    rows = {(r['map'], r['positions']): r for r in T['random_sets']}
    assert len(rows) == len(MAPS) * 3 and len(T['random_sets_errors']) == len(MAPS) * 3 * NRAP
    outer = RADII >= 2.875
    for t in [m['tag'] for m in MAPS]:
        for rp in (UNION, 'random-s1', 'random-s2'):
            r = rows[(t, rp)]
            with np.load(res['outputs'][('CAT', rp, None, 'none')]['npz']) as f:
                k = list(f['map_tags']).index(t)
                assert r['null_chi2_jk'] == float(f['chi2_jk'][k]) and r['n_random'] == int(f['counts'][k])
            with np.load(res['differences'][('CAT', 'data', rp, None, 'none')]['npz']) as f, \
                    np.load(res['differences'][('CAT', 'data', 'random-s1', None, 'none')]['npz']) as g:
                sl = slice(k * NRAP, (k + 1) * NRAP)
                ratio = np.sqrt(np.diag(f['cov_boot'])[sl] / np.diag(g['cov_boot'])[sl])
                assert r['err_ratio_boot_outer_mean'] == pytest.approx(np.mean(ratio[outer]), rel=1e-12)
                sg = ts.significance(f['profile'][k][outer], f['cov_jk'][sl, sl][np.ix_(outer, outer)],
                                     json.loads(str(f['meta']))['n_patch'])
                assert r['dmr_chi2_jk'] == pytest.approx(sg['chi2'], rel=1e-12)
        assert rows[(t, 'random-s1')]['err_ratio_jk_outer_mean'] == pytest.approx(1.)
        # independent per-object noise here: the bootstrap ratio follows the counts
        r = rows[(t, UNION)]
        assert r['err_ratio_expected_independent'] < 1. and \
            r['err_ratio_boot_outer_mean'] == pytest.approx(r['err_ratio_expected_independent'], rel=0.15)
    # a reference that is not one of the sets: a warning and no error ratios
    s.p1['random_sets'] = dict(s.p1['random_sets'], reference='random-x')
    capsys.readouterr()
    T = p1.tables_random_sets(s)
    assert "reference 'random-x' is not in its sets" in capsys.readouterr().out
    assert T['random_sets_errors'] == [] and all('err_ratio_jk_outer_mean' not in r for r in T['random_sets'])
    # without phase1.random_sets: no table
    s.rsets = {}
    assert p1.tables_random_sets(s) == {'random_sets': [], 'random_sets_errors': []}
