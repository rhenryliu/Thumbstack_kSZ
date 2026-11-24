"""Tests of the central-hole CAP (`diskring_hole`) in the offline tSZ stack (desi/spec_Y3/tsz_stack.py): every bin of a
diskring_hole .npz is stacked and every output equals bit for bit that of the same values written as a plain filter,
plus r_hole_arcmin and hole_lensing_edge_index; the hole keys are checked against the meta and the name; point-source
nulling is refused. Synthetic inputs only.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import dsigma_lensing as dl  # noqa: E402

EDGES = dl.bins_from_geomean_monotonic(np.linspace(1.0, 6.0, 9), pick='geom')[0]
C196 = 'diskring_hole1.96'
RWIDE = np.linspace(5., 15., 6)


##################################################################################
# offline stack (tsz_stack.py)

def write_cap_hole_inputs(root, ft, n=(400, 300, 500), seed=3):
    """data, random-s1, random-s2 filterings of two maps: the hole name ft with its keys, and 'PLAIN6' with the same
    values as a plain filter. Returns the catalogue paths."""
    import json
    rng = np.random.default_rng(seed)
    i = 2
    maps = [{'tag': 'ya', 'route': 'N', 'unit': 'y'}, {'tag': 'fb', 'route': 'S', 'unit': 'uK', 'band': 'f150'}]
    cats = {}
    for pos, n_obj, amp in zip(('data', 'random-s1', 'random-s2'), n, (1., 0., 0.)):
        cat = np.zeros((n_obj, 24))
        cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n_obj), rng.uniform(-10, 10, n_obj), 0.5, 2e13
        cpath = os.path.join(root, 'cat', pos, 'catalog.txt')
        os.makedirs(os.path.dirname(cpath), exist_ok=True)
        np.savetxt(cpath, cat)
        cats[pos] = cpath
        keep = rng.random(n_obj) < 0.6
        path = os.path.join(root, 'selections', pos, 'full_cut', 'CAT', 'sel-a.npz')
        os.makedirs(os.path.dirname(path), exist_ok=True)
        np.savez(path, keep=keep, meta=np.array(json.dumps({'sel_name': 'sel-a', 'n_obj': n_obj,
                                                             'catalogue_file': cpath})))
        for m in maps:
            scale = 1e-6 if m['unit'] == 'y' else 0.5
            fmap = scale * (amp * np.linspace(2., 0.5, 6) + rng.normal(size=(n_obj, 6)))
            fmap[rng.integers(n_obj), -1] = 300. * scale
            fmask = np.zeros((n_obj, 6), np.float32)
            fmask[rng.choice(n_obj, 3, replace=False), :] = 2.
            for name in (ft, 'PLAIN6'):
                meta = {'n_obj': n_obj, 'catalogue_file': cpath, 'map_tag': m['tag'], 'map_unit': m['unit'],
                        'filterType': name}
                arrays = dict(filtmap=fmap, filtmask=fmask, RApArcmin=RWIDE)
                if name != 'PLAIN6':
                    meta.update(r_hole_arcmin=float(EDGES[i]), hole_lensing_edge_index=i)
                    arrays.update(r_hole_arcmin=np.float64(EDGES[i]), hole_lensing_edge_index=np.int64(i))
                path = os.path.join(root, f'spec_Y3_{name}', m['tag'], 'kszmask', pos, 'full_cut', 'CAT',
                                    f'{name}_filtering.npz')
                os.makedirs(os.path.dirname(path), exist_ok=True)
                np.savez(path, meta=np.array(json.dumps(meta)), **arrays)
    return cats, maps


def cap_stack_cfg(root, ft, cats, maps, tag):
    return {'stack_tag': tag, 'output': {'root': root},
            'paths': {'tsz_root': root,
                      'filtering_template': '{tsz_root}/spec_Y3_{filterType}/{map_tag}/{mask_tag}/{positions}/'
                                            '{field}_{filter_cut}/{cat_name}/{filterType}_filtering.npz',
                      'output_dir': '{tsz_root}/stacks/{stack_tag}',
                      'selection_template': '{tsz_root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/'
                                            '{sel_name}.npz'},
            'data': {'filterType': ft, 'mask_tag': 'kszmask', 'field': 'full', 'filter_cut': 'cut',
                     'cat_names': ['CAT'], 'positions': ['data', 'random-s1'], 'differences': [['data', 'random-s1']],
                     'catalogue': dict(cats)},
            'maps': maps,
            'selection': {'outlier': ['none'], 'multi_map': ['per_map'], 'extra': [None, 'sel-a'],
                          'positions': {'sel-a': ['data']}, 'differences': [[None, 'sel-a']]},
            'errors': {'n_boot': 50, 'seed': 5, 'nproc': 1,
                       'jackknife': {'enabled': True, 'method': 'kmeans', 'n_patch': 12, 'seed': 1, 'n_iter': 10,
                                     'n_sample': 1000}}}


def test_stack_keeps_every_bin_and_carries_the_hole(tmp_path):
    """A central-hole CAP .npz is stacked on all its bins: every output (profiles, bootstrap, jackknife, selections,
    data minus random, random-corrected selections) equals bit for bit that of the same values written as a plain
    filter, plus r_hole_arcmin and hole_lensing_edge_index."""
    import json
    import tsz_stack as ts
    root = str(tmp_path)
    cats, maps = write_cap_hole_inputs(root, C196)
    res_h = ts.run(cap_stack_cfg(root, C196, cats, maps, 'hole'))
    res_p = ts.run(cap_stack_cfg(root, 'PLAIN6', cats, maps, 'plain'))
    assert res_h['missing'] == [] and res_p['missing'] == []
    n_files = 0
    for group in ('outputs', 'differences', 'sel_differences', 'dd_differences', 'rc_differences'):
        for key, out in res_h[group].items():
            other = res_p[group][key]
            with np.load(out['npz']) as a, np.load(other['npz']) as b:
                assert set(a.files) == set(b.files) | {'r_hole_arcmin', 'hole_lensing_edge_index'}
                for k in b.files:
                    if k in ('meta', 'filterType'):
                        continue
                    np.testing.assert_array_equal(a[k], b[k], err_msg=f"{group} {key} {k}")
                np.testing.assert_array_equal(a['RApArcmin'], RWIDE)
                assert a['r_hole_arcmin'] == EDGES[2] and a['hole_lensing_edge_index'] == 2
                meta = json.loads(str(a['meta']))
                assert meta['r_hole_arcmin'] == EDGES[2] and meta['hole_lensing_edge_index'] == 2
            assert [open(p, 'rb').read() for p in out['csv']] == [open(p, 'rb').read() for p in other['csv']]
            n_files += 1
    assert n_files >= 6


def test_stack_cap_hole_checks_and_nulling_refused(tmp_path):
    import json
    import tsz_stack as ts
    root = str(tmp_path)
    cats, maps = write_cap_hole_inputs(root, C196, n=(200, 100, 150))
    path = os.path.join(root, f'spec_Y3_{C196}', 'ya', 'kszmask', 'data', 'full_cut', 'CAT', f'{C196}_filtering.npz')
    d = ts.load_filtering(path)
    assert d['filtmap'].shape == (200, 6) and d['r_hole_arcmin'] == EDGES[2] and d['hole_lensing_edge_index'] == 2
    assert d['valid_bins'] is None and d['hole_edge_index'] is None
    plain = ts.load_filtering(path.replace(C196, 'PLAIN6'))
    assert plain['r_hole_arcmin'] is None and plain['hole_lensing_edge_index'] is None
    cfg = cap_stack_cfg(root, C196, cats, maps, 'hole')
    cfg['nulling'] = {'ref_bin': 0, 'responses': {'by_route': {'N': {'source': 'gaussian', 'fwhm': 1.6,
                                                                       'sampling': 'continuous'}}}}
    with pytest.raises(ValueError, match='nulling is not available'):
        ts.run(cfg)
    with np.load(path) as f:
        good = {k: f[k] for k in f.files}

    def broken(**change):
        arrays = dict(good)
        meta = json.loads(str(arrays['meta']))
        for k, v in change.items():
            if k.startswith('meta_'):
                meta[k[5:]] = v
            elif v is None:
                arrays.pop(k)
            else:
                arrays[k] = v
        arrays['meta'] = np.array(json.dumps(meta))
        bad = os.path.join(root, 'bad.npz')
        np.savez(bad, **arrays)
        return bad

    for change in ({'r_hole_arcmin': None}, {'hole_lensing_edge_index': None}, {'meta_r_hole_arcmin': 1.96},
                   {'meta_hole_lensing_edge_index': 3}, {'meta_filterType': 'diskring_hole2.59'},
                   {'meta_filterType': 'diskring'}, {'valid_bins': np.ones(6, bool)},
                   {'RApArcmin': np.linspace(1., 6., 6)},
                   {'hole_lensing_edge_index': np.int64(3), 'meta_hole_lensing_edge_index': 3}):   # not edge 3
        with pytest.raises(ValueError):
            ts.load_filtering(broken(**change))
