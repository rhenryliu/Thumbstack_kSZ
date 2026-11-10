"""Tests of the Phase 1 summary (desi/spec_Y3/tsz_phase1_summary.py) on synthetic stacks.

Two samples with known answers go through the real tsz_stack.run (full-sample and selection
configs, data and random positions, nulling), then the summary:
  - a stellar-mass bin whose objects carry twice the signal: its amplitude relative to the full
    sample is 2 / <amp> over the full sample's objects;
  - an SGC half with an extra offset in the f220 map only: the NGC/SGC consistency fails there and
    passes elsewhere;
  - a route S trio built from the same y as the y map: the level 1 y has amplitude 1 relative to it;
  - sample B is sample A's signal x 1.5: its template amplitude in the redshift trend is 1.5.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import csv
import json
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.dirname(__file__))

import tsz_phase1_summary as p1  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_stack as ts  # noqa: E402
from test_tsz_stack import make_config, write_selection  # noqa: E402

FT = 'DSigma_lensing'
NRAP = 9
RADII = np.linspace(1., 6., NRAP)
MAPS = [{'tag': 'nilc-fid', 'route': 'N', 'unit': 'y'},
        {'tag': 'nilc-alt', 'route': 'N', 'unit': 'y'},
        {'tag': 'sf-a-f090', 'route': 'S', 'unit': 'uK', 'band': 'f090'},
        {'tag': 'sf-a-f150', 'route': 'S', 'unit': 'uK', 'band': 'f150'},
        {'tag': 'sf-a-f220', 'route': 'S', 'unit': 'uK', 'band': 'f220'}]
TRIO = {'f090': 'sf-a-f090', 'f150': 'sf-a-f150', 'f220': 'sf-a-f220'}
Y = 2e-7 * np.exp(-RADII / 2.)
DUST = 0.3 * np.exp(-RADII / 3.)


def write_sample(root, n, seed, scale):
    """Filtering for MAPS at data and random positions; returns catalogue paths and the expectation."""
    a, g = tsz_sed.band_coefficients(tsz_sed.make_bands('nominal'), 1.6, 20., tsz_sed.get_constants())
    rng = np.random.default_rng(seed)
    out = {'cat': {}}
    for pos in ('data', 'random-s1'):
        cat = np.zeros((n, 24))
        cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n), rng.uniform(-10, 10, n), 0.5, 2e13
        cpath = os.path.join(root, 'cat', pos, 'catalog.txt')
        os.makedirs(os.path.dirname(cpath))
        np.savetxt(cpath, cat)
        out['cat'][pos] = cpath
        mass = rng.random(n) < 0.3
        sgc = cat[:, 0] >= 20.
        data = pos == 'data'
        amp = scale * np.where(mass, 2., 1.) * data
        cmb = 0.3 * rng.normal(size=(n, NRAP))
        for m in MAPS:
            if m['unit'] == 'y':
                fmap = amp[:, None] * Y + 3e-7 * rng.normal(size=(n, NRAP))
            else:
                b = ['f090', 'f150', 'f220'].index(m['band'])
                fmap = amp[:, None] * (a[b] * Y + g[b] * DUST) + cmb + 0.1 * rng.normal(size=(n, NRAP))
                if m['band'] == 'f220' and data:
                    fmap[sgc] += 0.3 * np.exp(-RADII / 4.)          # an SGC-only systematic in f220
            path = os.path.join(root, 'spec_Y3_' + FT, m['tag'], 'kszmask', pos, 'full_cut', 'CAT', FT + '_filtering.npz')
            os.makedirs(os.path.dirname(path))
            meta = {'n_obj': n, 'catalogue_file': cpath, 'map_tag': m['tag'], 'map_unit': m['unit'], 'filterType': FT}
            np.savez(path, filtmap=fmap, filtmask=np.zeros((n, NRAP), np.float32), RApArcmin=RADII,
                     RApEdgesArcmin=np.linspace(0.7, 6.3, NRAP + 1), meta=np.array(json.dumps(meta)))
        write_selection(root, pos, 'radio-clean_x', rng.random(n) < 0.9)
        write_selection(root, pos, 'field-NGC', ~sgc)
        write_selection(root, pos, 'field-SGC', sgc)
        if data:
            write_selection(root, pos, 'mstar-bin0of3', mass)
            out['mass_expect'] = 2. / np.mean(np.where(mass, 2., 1.))
    return out


def build_sample(root, name, seed, scale=1., n=2500):
    os.makedirs(root)
    w = write_sample(root, n, seed, scale)
    cfg = make_config(root, w['cat'], n_boot=60)
    cfg['maps'] = MAPS
    cfg['stack_tag'] = f'p1_{name}'
    cfg['selection'].update(outlier=['none'])
    cfg['errors']['jackknife'].update(n_patch=50, n_sample=2000, n_iter=15)
    cfg['sed'].update(coefficient_sets=['nominal'], T_d_grid=[20.])
    cfg['sed']['level1']['beta_grid'] = {'start': 0.8, 'stop': 2.6, 'step': 0.1}
    cfg['sed']['level0']['beta_grid'] = {'start': 0.8, 'stop': 2.6, 'step': 0.1}
    cfg['nulling'] = {'ref_bin': 0, 'weight_cov': 'jk', 'responses': {'by_route': {
        'N': {'source': 'gaussian', 'fwhm': 1.6, 'sampling': 'continuous'},
        'S': {'source': 'gaussian', 'fwhm': 1.4, 'sampling': 'continuous'}}}}
    cfg['phase1'] = {'measurement': 'difference', 'r_min_significance': 2.875, 'y_references': ['nilc-fid'],
                     'route_n': ['nilc-fid', 'nilc-alt'], 'variants': {'default': TRIO, 'default-cb1.6': TRIO},
                     'common_beam_variants': ['default-cb1.6'],
                     'sed_reference': {'coefficients': 'nominal', 'T_d': 20.},
                     'level2': {'enabled': True, 'extended_fwhm_arcmin': 4.0}}
    sel = json.loads(json.dumps(cfg))
    sel['stack_tag'] = f'p1sel_{name}'
    sel.pop('phase1')
    sel['selection'].update(extra=[None, 'radio-clean_x', 'field-NGC', 'field-SGC', 'mstar-bin0of3'],
                            positions={'mstar-bin0of3': ['data']},
                            differences=[[None, 'radio-clean_x'], [None, 'mstar-bin0of3'], ['field-NGC', 'field-SGC']])
    paths = {}
    for kind, c in (('stack', cfg), ('sel', sel)):
        paths[kind] = os.path.join(root, f'{kind}.yaml')
        with open(paths[kind], 'w') as f:
            yaml.safe_dump(c, f)
        assert ts.run(c)['missing'] == []
    return paths, w


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def test_phase1_summary_known_answers(tmp_path):
    root = str(tmp_path)
    specs, info = {}, {}
    for name, seed, scale in (('A', 1, 1.), ('B', 2, 1.5)):
        specs[name], info[name] = build_sample(os.path.join(root, name), name, seed, scale)
    summ = {'output': {'root': root}, 'tsz_root': root, 'out_dir': '{tsz_root}/summary',
            'samples': specs, 'redshift_from_catalogue': True, 'template_sample': 'A'}
    out = p1.run(summ, base=root)
    files = set(os.listdir(out))
    for t in ('significance', 'nulls', 'route_n_spread', 'route_s', 'route_s_amplitude', 'route_s_commonbeam',
              'redshift_trend', 'sel_consistency'):
        assert f'{t}.csv' in files and f'{t}.md' in files, t
    for t in ('profiles', 'route_s_y', 'nulled', 'sel_radio', 'sel_mass'):
        assert os.path.exists(os.path.join(out, 'A', f'{t}.csv')), t
    for fig in ('profiles_routes', 'variants', 'selections'):
        assert f'{fig}.png' in files and f'{fig}.pdf' in files
    # significance of nilc-fid over R0 >= 2.875', recomputed from the stack file
    s = p1.Sample('A', specs['A'], root)
    k = s.diff['tags'].index('nilc-fid')
    sel = s.radii >= 2.875
    blk = slice(k * NRAP, (k + 1) * NRAP)
    sg = ts.significance(s.diff['profile'][k][sel], s.diff['cov_jk'][blk, blk][np.ix_(sel, sel)], s.diff['meta']['n_patch'])
    row = [r for r in read_csv(os.path.join(out, 'significance.csv'))
           if r['sample'] == 'A' and r['map'] == 'nilc-fid' and r['vector'] == 'difference'][0]
    assert float(row['chi2_jk']) == pytest.approx(sg['chi2'], rel=1e-5) and int(row['dof']) == 6
    # route S amplitude: the level 1 y of a trio built from the y map's y is 1 x the y map
    amps = read_csv(os.path.join(out, 'route_s_amplitude.csv'))
    assert amps
    for r in amps:
        assert abs(float(r['s']) - 1.) < 4 * float(r['s_err_stat_beta_fixed']), r
    # mass bin: twice the signal of the others; random-corrected and raw amplitudes 2 / <amp>
    for name in ('A', 'B'):
        rows = [r for r in read_csv(os.path.join(out, name, 'sel_mass.csv')) if float(r['R0']) == 1.]
        assert len(rows) == len(MAPS)
        for r in rows:
            if r['map'] == 'sf-a-f220':
                continue        # carries the SGC offset, which does not scale with the objects' signal
            for col, err in (('amplitude_vs_full_random_corrected', 'amplitude_rc_err'),
                             ('amplitude_vs_full_raw_data', 'amplitude_raw_err')):
                assert abs(float(r[col]) - info[name]['mass_expect']) < 4 * float(r[err]), (r['map'], col)
    # NGC / SGC: the f220 systematic fails, the other maps pass
    cons = read_csv(os.path.join(out, 'sel_consistency.csv'))
    assert {r['vector'] for r in cons} == {'data minus random'} and len(cons) == 2 * len(MAPS)
    for r in cons:
        if r['map'] == 'sf-a-f220':
            assert float(r['pte_jk']) < 1e-6, r
        else:
            assert float(r['pte_jk']) > 1e-4, r
    # redshift trend: template amplitude 1 for the template sample, 1.5 for B on the y map
    tr = {(r['sample'], r['quantity']): r for r in read_csv(os.path.join(out, 'redshift_trend.csv'))}
    assert float(tr[('A', 'nilc-fid')]['template_amplitude']) == pytest.approx(1., rel=1e-10)
    b = tr[('B', 'nilc-fid')]
    assert abs(float(b['template_amplitude']) - 1.5) < 4 * float(b['template_amplitude_err'])
    assert float(b['z_mean']) == pytest.approx(0.5)
    # level 2 ran and reports the A-B correlation
    l2 = [r for r in read_csv(os.path.join(out, 'route_s.csv')) if r['level'] == 'L2' and r['sample'] == 'A']
    assert l2 and np.isfinite(float(l2[0]['beta'])) and abs(float(l2[0]['corr_AB'])) <= 1.


def test_missing_sample_is_skipped(tmp_path):
    root = str(tmp_path)
    paths, _ = build_sample(os.path.join(root, 'A'), 'A', 3, n=800)
    with open(paths['stack']) as f:
        cfg2 = yaml.safe_load(f)
    cfg2['stack_tag'] = 'never_stacked'
    p2 = os.path.join(root, 'missing.yaml')
    with open(p2, 'w') as f:
        yaml.safe_dump(cfg2, f)
    summ = {'output': {'root': root}, 'tsz_root': root, 'out_dir': '{tsz_root}/summary',
            'samples': {'A': paths, 'M': {'stack': p2}}}
    out = p1.run(summ, base=root)
    assert 'M: stack outputs missing, skipped' in open(os.path.join(out, 'README.md')).read()
