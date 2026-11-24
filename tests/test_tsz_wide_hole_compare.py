"""Tests of desi/spec_Y3/tsz_wide_hole_compare.py on a synthetic world: per-object filtering of the CAP (`diskring`) and
the central-hole CAP (`diskring_hole1.96`, `diskring_hole2.59`) at R = 5-15' at the data and random-s1 positions,
stacked by tsz_stack.run itself, synthetic kSZ outputs, a synthetic 5' table and a synthetic simulation summary in the
proposed layout.

Checked: the config check; sums and per-aperture values from covariance blocks; the joint jackknife reproduces the stack
files (enforced inside tsz_hole_compare) and the retained fraction per aperture and its direct jackknife error against a
hand computation; 'cap' naming; the 5' comparison; data over simulation by hand; the beam flags; the point-source
response against the exact broadened Gaussian answer; missing simulations reported, not fatal.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import copy
import csv
import json
import os
import sys

import numpy as np
import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = os.path.join(HERE, '..', 'desi', 'spec_Y3')
sys.path.insert(0, SPEC)
sys.path.insert(1, os.path.join(HERE, '..'))

import tsz_wide_hole_compare as W  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402
import tsz_stack as TS  # noqa: E402
from dsigma_lensing import bins_from_geomean_monotonic  # noqa: E402

RW = np.linspace(5., 15., 6)
EDGES = bins_from_geomean_monotonic(np.linspace(1., 6., 9), pick='geom')[0]
MAPS = [('ya', 'y', None), ('yb', 'y', None), ('t90', 'uK', 'f090'), ('t150', 'uK', 'f150'), ('t220', 'uK', 'f220')]
FILTERS = [('diskring', None, 'cap', 'cap'), ('diskring_hole1.96', 2, 'hole1.96', 'hole2'),
           ('diskring_hole2.59', 3, 'hole2.59', 'hole3')]
NOBJ = {'data': 2400, 'random-s1': 1600}
CAT = 'CAT_S1'
LEAF = 'full_no_src_with_cluster_mask'
NP = 24          # jackknife patches: the three-band fit inverts 3 x 6 bins (Hartlap needs > 20)
SAMPLE = 'S1'


def write_npz(path, **a):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **a)


def stack_cfg(root, fname, label):
    return {
        'stack_tag': f'syn_{label}', 'output': {'root': root},
        'paths': {'tsz_root': root,
                  'filtering_template': '{tsz_root}/spec_Y3_{filterType}_r5-15-n6/{map_tag}/{mask_tag}/{positions}/'
                                        '{field}_{filter_cut}/{cat_name}/{filterType}_filtering.npz',
                  'output_dir': '{tsz_root}/stacks/{stack_tag}',
                  'selection_template': '{tsz_root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz'},
        'data': {'filterType': fname, 'mask_tag': 'kszmask', 'field': 'full', 'filter_cut': 'no_src_with_cluster_mask',
                 'cat_names': [CAT], 'positions': ['data', 'random-s1'], 'differences': [['data', 'random-s1']],
                 'catalogue': {p: root + '/cats/' + p + '/{cat_name}/catalog_{field}_{filter_cut}.txt'
                               for p in ('data', 'random-s1')}},
        'maps': [{'tag': t, 'unit': u, **({'band': b} if b else {})} for t, u, b in MAPS],
        'selection': {'mvir_range': [0., float('inf')], 'z_range': [0., 100.], 'outlier': ['none'],
                      'multi_map': ['per_map'], 'drop_nonfinite': True, 'extra': [None, 'mstar-bin0of3'],
                      'positions': {'mstar-bin0of3': ['data']}, 'differences': [[None, 'mstar-bin0of3']]},
        'errors': {'n_boot': 20, 'seed': 3, 'boot_batch': 4, 'nproc': 1, 'save_samples': False,
                   'jackknife': {'enabled': True, 'method': 'kmeans', 'n_patch': NP, 'seed': 1, 'n_iter': 10,
                                 'n_sample': 5000}},
    }


def build_world(root):
    rng = np.random.default_rng(1)
    cats = {}
    for pos, n in NOBJ.items():
        arr = np.zeros((n, 21))
        arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 20] = rng.uniform(0, 40, n), rng.uniform(-8, 8, n), \
            rng.uniform(0.4, 0.6, n), 1e13
        p = os.path.join(root, 'cats', pos, CAT, f'catalog_{LEAF}.txt')
        os.makedirs(os.path.dirname(p), exist_ok=True)
        np.savetxt(p, arr, fmt='%.8f')
        cats[pos] = {'path': p, 'z': arr[:, 2]}
    z = cats['data']['z']
    keep = z < np.quantile(z, 1 / 3)
    write_npz(os.path.join(root, 'selections', 'data', LEAF, CAT, 'mstar-bin0of3.npz'), keep=keep,
              meta=np.array(json.dumps({'n_keep': int(keep.sum()), 'catalogue_file': cats['data']['path']})))
    for pos, n in NOBJ.items():
        common = rng.normal(size=(len(MAPS), n, 6))
        flagged = rng.uniform(size=n) < 0.03
        fm = np.zeros((n, 6), np.float32)
        fm[flagged, :] = 1.                                  # the CAP's filtmask, shared by the pass
        for fname, edge, _, _ in FILTERS:
            shape = 1.0 if edge is None else 0.7
            for km, (tag, unit, band) in enumerate(MAPS):
                scale = 1e-7 if unit == 'y' else 1.0
                sig = (3.0 if pos == 'data' else 0.) * (1. + RW / 10.)
                x = scale * (shape * (common[km] + 0.3 * rng.normal(size=(n, 6))) + sig * shape)
                meta = {'map_unit': unit, 'filterType': fname, 'map_tag': tag, 'catalogue_file': cats[pos]['path'],
                        'n_obj': n, 'filter_pass': [f[0] for f in FILTERS]}
                arr = dict(filtmap=x, filtmask=fm, RApArcmin=RW)
                if edge is not None:
                    meta.update(r_hole_arcmin=float(EDGES[edge]), hole_lensing_edge_index=int(edge))
                    arr.update(r_hole_arcmin=np.float64(EDGES[edge]), hole_lensing_edge_index=np.int64(edge))
                write_npz(os.path.join(root, f'spec_Y3_{fname}_r5-15-n6', tag, 'kszmask', pos, LEAF, CAT,
                                       f'{fname}_filtering.npz'), meta=np.array(json.dumps(meta)), **arr)
    for fname, _, label, _ in FILTERS:
        c = stack_cfg(root, fname, label)
        p = os.path.join(root, 'configs', f'stack_{SAMPLE}_{label}.yaml')
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, 'w') as f:
            yaml.safe_dump(c, f)
        TS.run(c)


def build_ksz(root):
    rng = np.random.default_rng(7)
    sets = ['full|catalogue_mean', 'mstar-bin0of3|catalogue_mean', 'mstar-bin0of3|subset_mean']
    base = rng.normal(size=(NP, len(sets), 6))
    full = []
    for fname, edge, _, _ in FILTERS:
        samp = 0.01 * (base + 0.2 * rng.normal(size=(NP, len(sets), 6))) + (0.05 if edge is None else 0.03)
        C = TS.jackknife_covariance(samp)
        write_npz(os.path.join(root, 'ksz', SAMPLE, fname, 'ksz_hole.npz'), R0=RW, set_labels=np.array(sets),
                  profile_uK=samp.mean(axis=0), cov_jk_uK2=C, cov_boot_uK2=0.8 * C, tau_per_uK=np.float64(5.6e-4),
                  jk_samples_uK=samp, jk_patches_used=np.ones(NP, bool), n_stacked=np.full(len(sets), 1000),
                  valid_bins=np.ones(6, bool), outer6_bins=np.ones(6, bool),
                  n_stacked_only_this_filter=np.array([0, 0, 0]) if edge is None else np.array([3, 1, 1]),
                  n_stacked_only_standard=np.array([0, 0, 0]) if edge is None else np.array([2, 0, 1]),
                  meta=np.array(json.dumps({'common_mask': False})))
        full.append(samp[:, 0, :])
    write_npz(os.path.join(root, 'ksz', SAMPLE, 'joint_filters_full.npz'),
              cov_jk_uK2=TS.jackknife_covariance(np.concatenate(full, axis=1)))


def build_cap5(root):
    rng = np.random.default_rng(5)
    p = os.path.join(root, 'planck_dust', f'y_cap5_{SAMPLE}.csv')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    rows = []
    for R in RW:
        rows.append({'sample': SAMPLE, 'R_arcmin': f'{R:g}', 'y5_sr': repr(float(rng.uniform(1, 2) * 1e-7)),
                     'y5_err': repr(1e-8)})
    with open(p, 'w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return p, rows


def build_sims(root):
    """A summary in wide_hole_restack.py's layout (no sums: the reader forms them) and its bins csv (flags)."""
    rng = np.random.default_rng(11)
    sdir = os.path.join(root, 'sims_summary')
    os.makedirs(sdir, exist_ok=True)
    B, nv, ng, nf = 50, 1, 2, 3
    out = {}
    for q, sc in (('y', 3e-7), ('tau', 1e-4)):
        prof = sc * (1 + 0.1 * rng.normal(size=(1, nv, ng, nf, 6)))
        boot = prof[:, :, :, None] * (1 + 0.05 * rng.normal(size=(1, nv, ng, B, nf, 6)))
        out[q], out[f'{q}_boot'] = prof, boot.astype(np.float32)
    out.update(n=np.full((1, nv, ng), 500), sims=np.array(['SIMA_1']), variants=np.array(['lensfit']),
               groups=np.array(['full', 'mstar-bin0of3']), filters=np.array(['cap', 'hole2', 'hole3']),
               R_arcmin=RW, r_hole_arcmin=np.array([np.nan, EDGES[2], EDGES[3]]))
    np.savez(os.path.join(sdir, 'summary_T1.npz'), **out)
    with open(os.path.join(sdir, 'summary_T1_bins.csv'), 'w') as f:
        w = csv.writer(f)
        w.writerow(['target', 'sim', 'variant', 'sample', 'group', 'filter', 'R_arcmin', 'calibrated', 'status'])
        for g in ('full', 'mstar-bin0of3'):
            for fl in ('cap', 'hole2', 'hole3'):
                for R in RW:
                    w.writerow(['T1', 'SIMA_1', 'lensfit', SAMPLE, g, fl, R, 'True', 'ok'])
    out['y_sum'], out['y_sum_boot'] = out['y'].sum(-1), out['y_boot'].astype(float).sum(-1)
    return sdir, out


def make_cfg(root):
    return {
        'output': {'out_dir': os.path.join(root, 'compare')},
        'paths': {'tsz_root': root},
        'samples': [SAMPLE],
        'filters': [{'name': f, 'label': lab, 'sim': sim,
                     'stack_config': os.path.join(root, 'configs', 'stack_{sample}_' + lab + '.yaml')}
                    for f, _, lab, sim in FILTERS],
        'data': {'difference': ['data', 'random-s1'], 'outlier_label': 'none', 'selections': [None, 'mstar-bin0of3'],
                 'cov': 'cov_jk', 'r_min': 5.0, 'ymaps': ['ya', 'yb'],
                 'bands': {'f090': 't90', 'f150': 't150', 'f220': 't220'}},
        'sed': {'constants': 'codata', 'dust_convention': 'eq13', 'nu_ref_ghz': 220.0, 'passband_convention': 'rj',
                'free_td': 20.0, 'beta_grid': {'start': 0.5, 'stop': 3.5, 'step': 0.05},
                'fit_summary': os.path.join(root, 'fit_summary.csv'), 'six_variant': 'six'},
        'ksz': {'file': os.path.join(root, 'ksz', '{sample}', '{filter}', 'ksz_hole.npz'),
                'joint': os.path.join(root, 'ksz', '{sample}', 'joint_filters_full.npz'),
                'conventions': ['catalogue_mean', 'subset_mean']},
        'joint_jk': {'file': '{out_dir}/joint_jk/{sample}.npz', 'profile_rtol': 1e-10, 'err_rtol': 1e-6},
        'sims': {'summary_dir': os.path.join(root, 'sims_summary'), 'sample_target': {SAMPLE: 'T1'}},
        'headline': {'sims': ['SIMA'], 'variants': 'all', 'require_calibrated': False},
        'beam_caveat': 'BEAM',
        'planck_dust': {'y_cap5': os.path.join(root, 'planck_dust', 'y_cap5_{sample}.csv'),
                        'columns': {'y:ya': [['ya-cb5', 'y5_sr', 'y5_err']]}},
        'point_source': {'fwhm_arcmin': [3.0], 'map_res_arcmin': 0.5, 'n_sub': 2, 'decs_deg': [0.0], 'ra_deg': 10.0,
                         'sim_reference': {3.0: {'diskring_hole1.96': 0.5}}, 'agree_rtol': 0.03},
    }


@pytest.fixture(scope='module')
def world(tmp_path_factory):
    pytest.importorskip('thumbstack')
    root = str(tmp_path_factory.mktemp('wide_compare'))
    build_world(root)
    build_ksz(root)
    _, cap5 = build_cap5(root)
    sdir, sim = build_sims(root)
    cfg = make_cfg(root)
    W.run_joint(cfg, [SAMPLE])
    return {'root': root, 'cfg': cfg, 'sim': sim, 'cap5': cap5}


def test_config_check():
    cfg = {'filters': [{'name': 'DSigma_lensing'}, {'name': 'diskring_hole1.96'}]}
    with pytest.raises(ValueError, match='diskring then'):
        W.check_config(cfg)
    with pytest.raises(ValueError):
        W.check_config({'filters': [{'name': 'diskring'}, {'name': 'DSigma_lensing_hole1.96'}]})
    W.check_config({'filters': [{'name': 'diskring'}, {'name': 'diskring_hole2.59'}]})


def test_run_end_to_end(world):
    cfg = copy.deepcopy(world['cfg'])
    res = W.run(cfg, [SAMPLE], strict=True, point_source=False)
    sts = [HC.load_stack(cfg, SAMPLE, f, None, []) for f in cfg['filters']]
    n = 6
    # sums and per-aperture values from the blocks: y:ya of the CAP and of the 1.96' hole
    for f, st in zip(cfg['filters'], sts):
        r = next(x for x in res['data']['rows'] if x['filter'] == f['name'] and x['route'] == 'y:ya'
                 and x['selection'] == 'full')
        w = np.zeros(len(st['x']))
        w[:n] = 1.
        assert r['sum_outer'] == pytest.approx(float(w @ st['x']), rel=1e-12)
        assert r['err_jk'] == pytest.approx(float(np.sqrt(w @ st['C'] @ w)), rel=1e-12)
        prof = [x for x in res['data']['profiles'] if x['filter'] == f['name'] and x['route'] == 'y:ya'
                and x['selection'] == 'full']
        np.testing.assert_allclose([x['value'] for x in prof], st['x'][:n], rtol=1e-12)
        np.testing.assert_allclose([x['R0_arcmin'] for x in prof], RW)
    # the retained fraction per aperture and for the sum, joint jackknife; 'cap' naming
    J = HC.load_joint(cfg, SAMPLE, [])
    X, C = J['sels']['full']['X'], J['sels']['full']['C']
    off = np.concatenate([[0], np.cumsum([len(s['x']) for s in sts])])
    for i, h in ((1, 'diskring_hole1.96'), (2, 'diskring_hole2.59')):
        rr = next(x for x in res['retained']['rows'] if x['route'] == 'y:ya' and x['selection'] == 'full'
                  and x['filter'] == h)
        assert not any('v2' in k for k in rr) and 'sum_cap' in rr and 'inner_cap_minus_hole' in rr
        D0, Dh = sts[0]['x'][:n].sum(), sts[i]['x'][:n].sum()
        assert rr['fraction'] == pytest.approx(Dh / D0, rel=1e-12)
        assert rr['check_sum_joint_vs_stack'] <= 1e-10
        wa, wb = np.zeros(off[-1]), np.zeros(off[-1])
        wa[off[i]:off[i] + n] = 1.
        wb[off[0]:off[0] + n] = 1.
        Fi = (X @ wa) / (X @ wb)
        assert rr['fraction_err_jk_direct'] == pytest.approx(np.sqrt((len(Fi) - 1) / len(Fi) *
                                                                     np.sum((Fi - Fi.mean())**2)), rel=1e-10)
        g = (wa - (Dh / D0) * wb) / D0
        assert rr['fraction_err_joint'] == pytest.approx(np.sqrt(g @ C @ g), rel=1e-8)
        bins = [x for x in res['retained']['bins'] if x['route'] == 'y:ya' and x['selection'] == 'full'
                and x['filter'] == h]
        np.testing.assert_allclose([x['fraction'] for x in bins], sts[i]['x'][:n] / sts[0]['x'][:n], rtol=1e-12)
        b0 = bins[0]
        ga = np.zeros(off[-1])
        ga[off[i]] = 1.
        gb = np.zeros(off[-1])
        gb[off[0]] = 1.
        F0 = sts[i]['x'][0] / sts[0]['x'][0]
        gg = (ga - F0 * gb) / sts[0]['x'][0]
        assert b0['fraction_err_joint'] == pytest.approx(np.sqrt(gg @ C @ gg), rel=1e-8)
    assert any(x['route'] == 'tau' and np.isfinite(x['fraction_err_joint']) for x in res['retained']['rows'])
    tr = next(x for x in res['retained']['rows'] if x['route'] == 'tau' and x['selection'] == 'full'
              and x['filter'] == 'diskring_hole1.96')
    assert (tr['n_stacked_hole'], tr['n_stacked_cap'], tr['n_stacked_only_hole'], tr['n_stacked_only_cap'],
            tr['ksz_common_mask']) == (1000, 1000, 3, 2, False)
    assert tr['object_sets_note'].startswith('common_mask false')
    assert all('n_stacked_hole' not in x for x in res['retained']['rows'] if x['route'] != 'tau')
    # the beam flag: three-band rows of the holes only
    for x in res['data']['rows']:
        assert (x.get('beam_flag') == 'BEAM') == (x['route'].startswith('L1') and x['filter'] != 'diskring')
    # the 5' comparison
    c5 = [x for x in res['cap5'] if x['route_native'] == 'y:ya']
    assert len(c5) == 6
    for x, ref, v in zip(c5, world['cap5'], sts[0]['x'][:n]):
        assert x['native'] == pytest.approx(v, rel=1e-12)
        assert x['native_over_5arcmin'] == pytest.approx(v / float(ref['y5_sr']), rel=1e-12)
    # data over simulation by hand (proposed layout)
    sim = world['sim']
    r = next(x for x in res['ratios']['rows'] if x['filter'] == 'diskring_hole1.96' and x['route'] == 'y:ya'
             and x['selection'] == 'full')
    S = float(sim['y_sum'][0, 0, 0, 1])
    assert r['ratio'] == pytest.approx(sts[1]['x'][:n].sum() / S, rel=1e-12)
    assert r['err_sim'] == pytest.approx(np.std(sts[1]['x'][:n].sum() / sim['y_sum_boot'][0, 0, 0, :, 1], ddof=1),
                                         rel=1e-6)
    assert res['ratios']['headline'] and not any('v2' in k for h in res['ratios']['headline'] for k in h)
    srow = next(x for x in res['sims']['rows'] if x['filter'] == 'diskring_hole1.96' and x['group'] == 'full')
    assert srow['calibrated'] == 'True'
    assert srow['y_fraction'] == pytest.approx(S / float(sim['y_sum'][0, 0, 0, 0]), rel=1e-12)
    fb = sim['y_sum_boot'][0, 0, 0, :, 1] / sim['y_sum_boot'][0, 0, 0, :, 0]
    assert srow['y_fraction_err'] == pytest.approx(np.std(fb, ddof=1), rel=1e-10)
    # checks: the joint file and the kSZ joint jackknife pass
    for name in ('joint_file', 'ksz_joint'):
        s = [c['status'] for c in res['checks'] if c['check'] == name]
        assert s and all(x == 'pass' for x in s), (name, s)
    for f in ('data_sums.csv', 'retained_data_bins.md', 'cap5.csv', 'ratio_bins.csv', 'README.md', 'missing.md'):
        assert os.path.isfile(os.path.join(cfg['output']['out_dir'], f))


def test_missing_simulations_are_reported(world, tmp_path):
    cfg = copy.deepcopy(world['cfg'])
    cfg['output']['out_dir'] = str(tmp_path / 'out')
    cfg['joint_jk']['file'] = os.path.join(world['cfg']['output']['out_dir'], 'joint_jk', '{sample}.npz')
    res = W.run(cfg, [SAMPLE], sim_summary=str(tmp_path / 'nowhere'), strict=True, point_source=False, fits=False)
    assert res['ratios']['rows'] == [] and res['data']['rows']
    assert any('does not exist yet' in m for m in res['missing'])
    with open(os.path.join(cfg['output']['out_dir'], 'ratio_sums.csv')) as f:
        assert f.read().startswith('# empty in this run')


def test_point_source_against_exact(world):
    """The stamp-path response: the CAP near 1 at R >= 5' for a 3' beam, the hole's kept fraction near the exact
    broadened Gaussian answer, the same at every aperture; the REPORTED agreement row."""
    cfg = copy.deepcopy(world['cfg'])
    ps = W.point_source_table(cfg, log=lambda *a: None)
    assert len(ps) == 6
    for r in ps:
        assert abs(r['cap_stamp'] - r['cap_exact_broadened']) < 2e-3
        for tag in ('hole1.96', 'hole2.59'):
            assert r[f'{tag}_kept_stamp'] == pytest.approx(r[f'{tag}_kept_exact_broadened'], rel=0.05)
    k = [r['hole1.96_kept_stamp'] for r in ps if r['R_arcmin'] >= 9.]   # the beam's wings beyond 5' at a 3' beam
    assert np.ptp(k) < 1e-6 * max(k)
    ag = W.point_source_agreement(cfg, ps)
    assert len(ag) == 1 and ag[0]['status'] == 'REPORTED' and 'DISAGREE' in ag[0]['note']


def _bad_summary(world, tmp_path, **change):
    sdir = str(tmp_path / 'bad_summary')
    os.makedirs(sdir, exist_ok=True)
    with np.load(os.path.join(world['root'], 'sims_summary', 'summary_T1.npz')) as f:
        a = {k: f[k] for k in f.files}
    a.update(change)
    np.savez(os.path.join(sdir, 'summary_T1.npz'), **a)
    return sdir


@pytest.mark.parametrize('change, match', [
    ({'r_hole_arcmin': np.array([np.nan, 2.0, EDGES[3]])}, "has r_hole 2.0"),              # hole2 not 1.9556'
    ({'r_hole_arcmin': np.array([np.nan, EDGES[3], EDGES[2]])}, 'has r_hole'),              # hole2 / hole3 swapped
    ({'r_hole_arcmin': np.array([0.5, EDGES[2], EDGES[3]])}, 'the CAP has no hole'),        # a CAP with a hole
    ({'R_arcmin': np.linspace(5., 15., 6) + 0.5}, 'apertures'),                              # other apertures
])
def test_simulation_geometry_refused(world, tmp_path, change, match):
    """A simulated hole radius that is not the data's (within 0.005'), a CAP with a hole, or other apertures: refused
    in sim_tables itself."""
    cfg = copy.deepcopy(world['cfg'])
    dt = HC.data_tables(cfg, [SAMPLE], [], None)
    W.sim_tables(cfg, [SAMPLE], os.path.join(world['root'], 'sims_summary'), [], dt)      # the good one passes
    with pytest.raises(ValueError, match=match):
        W.sim_tables(cfg, [SAMPLE], _bad_summary(world, tmp_path, **change), [], dt)
