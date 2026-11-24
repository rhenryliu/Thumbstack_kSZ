"""Tests of desi/spec_Y3/tsz_hole_compare.py on a synthetic world: per-object filtering of the v2 filter
(`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`, holes at bin edges 2 and 3) at data and
two random position sets, stacked by tsz_stack.run itself, synthetic kSZ outputs and a synthetic simulation summary.

Checked: sums and errors from covariance blocks; the joint jackknife against a hand-coded leave-one-patch-out
reference and against the stack files (enforced, and failing on a planted mismatch); ratio errors; differences between
filters; missing inputs reported, not fatal; invalid bins never used; the enforced checks fail on planted mismatches.
"""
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

import tsz_hole_compare as H  # noqa: E402
import tsz_stack as TS  # noqa: E402
import tsz_planck_dust_sims as PD  # noqa: E402
from dsigma_lensing import bins_from_geomean_monotonic  # noqa: E402

R0 = np.linspace(1., 6., 9)
EDGES = bins_from_geomean_monotonic(R0, pick='geom')[0]
MAPS = [('ya', 'y', None), ('t90', 'uK', 'f090'), ('t150', 'uK', 'f150'), ('t220', 'uK', 'f220')]
FILTERS = [('DSigma_lensing', None, 'v2', 'v2'), ('DSigma_lensing_hole1.96', 2, 'hole1.96', 'hole2'),
           ('DSigma_lensing_hole2.59', 3, 'hole2.59', 'hole3')]
NOBJ = {'data': 2400, 'random-s1': 1600, 'random-s2': 3200}
CAT = 'CAT_S1'
LEAF = 'full_no_src_with_cluster_mask'
NP = 8          # jackknife patches
SAMPLE = 'S1'
OUTER = R0 >= 2.875 - 1e-6


def valid_of(edge):
    return np.ones(9, bool) if edge is None else EDGES[:-1] >= EDGES[edge] * (1 - 1e-9)


def write_npz(path, **a):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **a)


def build_world(root):
    """Catalogues, selections, per-object filtering, stack configs and the stacks (tsz_stack.run)."""
    rng = np.random.default_rng(1)
    cats = {}
    for pos, n in NOBJ.items():
        ra, dec = rng.uniform(0, 40, n), rng.uniform(-8, 8, n)
        z = rng.uniform(0.4, 0.6, n)
        arr = np.zeros((n, 21))
        arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 20] = ra, dec, z, 1e13
        p = os.path.join(root, 'cats', pos, CAT, f'catalog_{LEAF}.txt')
        os.makedirs(os.path.dirname(p), exist_ok=True)
        np.savetxt(p, arr, fmt='%.8f')
        cats[pos] = {'path': p, 'z': z}
    # selections: 'radio' at every positions set, 'mstar-bin0of3' at the data only
    for pos, n in NOBJ.items():
        keep = rng.uniform(size=n) > 0.1
        write_npz(os.path.join(root, 'selections', pos, LEAF, CAT, 'radio.npz'), keep=keep,
                  meta=np.array(json.dumps({'n_keep': int(keep.sum()), 'catalogue_file': cats[pos]['path']})))
    z = cats['data']['z']
    keep = z < np.quantile(z, 1 / 3)
    write_npz(os.path.join(root, 'selections', 'data', LEAF, CAT, 'mstar-bin0of3.npz'), keep=keep,
              meta=np.array(json.dumps({'n_keep': int(keep.sum()), 'catalogue_file': cats['data']['path']})))
    # per-object values: shared noise across filters (the same objects and map), a data signal
    for pos, n in NOBJ.items():
        common = rng.normal(size=(len(MAPS), n, 9))
        flagged = rng.uniform(size=n) < 0.03
        for fname, edge, _, _ in FILTERS:
            v = valid_of(edge)
            shape = np.where(v, 1.0 if edge is None else 0.6, 0.)
            for km, (tag, unit, band) in enumerate(MAPS):
                scale = 1e-7 if unit == 'y' else 1.0
                sig = (2.0 if pos == 'data' else 0.) * np.exp(-R0 / 4.)
                x = scale * (shape * (common[km] + 0.3 * rng.normal(size=(n, 9))) + sig * shape)
                x[:, ~v] = 0.
                fm = np.zeros((n, 9))
                fm[flagged, -1] = 1.
                if km == 1 and pos == 'data':
                    x[5, v] = np.nan        # a non-finite row (dropped by tsz_stack)
                meta = {'map_unit': unit, 'filterType': fname, 'map_tag': tag, 'catalogue_file': cats[pos]['path'],
                        'n_obj': n}
                arr = dict(filtmap=x, filtmask=fm, RApArcmin=R0, RApEdgesArcmin=EDGES)
                if edge is not None:
                    meta.update(valid_bins=[bool(b) for b in v], r_hole_arcmin=float(EDGES[edge]),
                                hole_edge_index=int(edge))
                    arr.update(valid_bins=v, r_hole_arcmin=np.float64(EDGES[edge]), hole_edge_index=np.int64(edge))
                write_npz(os.path.join(root, f'spec_Y3_{fname}', tag, 'kszmask', pos, LEAF, CAT,
                                       f'{fname}_filtering.npz'), meta=np.array(json.dumps(meta)), **arr)
    for fname, edge, label, _ in FILTERS:
        c = stack_cfg(root, fname, label)
        p = os.path.join(root, 'configs', f'stack_{SAMPLE}_{label}.yaml')
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, 'w') as f:
            yaml.safe_dump(c, f)
        TS.run(c)
    return cats


def stack_cfg(root, fname, label):
    return {
        'stack_tag': f'syn_{label}', 'output': {'root': root},
        'paths': {'tsz_root': root,
                  'filtering_template': '{tsz_root}/spec_Y3_{filterType}/{map_tag}/{mask_tag}/{positions}/{field}_'
                                        '{filter_cut}/{cat_name}/{filterType}_filtering.npz',
                  'output_dir': '{tsz_root}/stacks/{stack_tag}',
                  'selection_template': '{tsz_root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz'},
        'data': {'filterType': fname, 'mask_tag': 'kszmask', 'field': 'full', 'filter_cut': 'no_src_with_cluster_mask',
                 'cat_names': [CAT], 'positions': ['data', 'random-s1+s2'],
                 'unions': {'random-s1+s2': ['random-s1', 'random-s2']},
                 'differences': [['data', 'random-s1+s2']],
                 'catalogue': {p: root + '/cats/' + p + '/{cat_name}/catalog_{field}_{filter_cut}.txt'
                               for p in ('data', 'random-s1', 'random-s2')}},
        'maps': [{'tag': t, 'unit': u, **({'band': b} if b else {})} for t, u, b in MAPS],
        'selection': {'mvir_range': [0., float('inf')], 'z_range': [0., 100.], 'outlier': ['none'],
                      'multi_map': ['per_map'], 'drop_nonfinite': True, 'extra': [None, 'radio', 'mstar-bin0of3'],
                      'positions': {'mstar-bin0of3': ['data']},
                      'differences': [[None, 'radio'], [None, 'mstar-bin0of3']]},
        'errors': {'n_boot': 20, 'seed': 3, 'boot_batch': 4, 'nproc': 1, 'save_samples': False,
                   'jackknife': {'enabled': True, 'method': 'kmeans', 'n_patch': NP, 'seed': 1, 'n_iter': 10,
                                 'n_sample': 5000}},
    }


def build_ksz(root):
    """kSZ outputs per filter with jackknife samples on shared patches, and joint_filters_full.npz."""
    rng = np.random.default_rng(7)
    sets = ['full|catalogue_mean', 'mstar-bin0of3|catalogue_mean', 'mstar-bin0of3|subset_mean']
    base = rng.normal(size=(NP, len(sets), 9))
    full = []
    for fname, edge, _, _ in FILTERS:
        v = valid_of(edge)
        n = int(v.sum())
        samp = 0.01 * (base[:, :, v] + 0.2 * rng.normal(size=(NP, len(sets), n))) + 0.05
        prof = samp.mean(axis=0)
        C = TS.jackknife_covariance(samp)
        a = dict(R0=R0[v], set_labels=np.array(sets), profile_uK=prof, cov_jk_uK2=C, cov_boot_uK2=0.8 * C,
                 tau_per_uK=np.float64(5.6e-4), jk_samples_uK=samp, jk_patches_used=np.ones(NP, bool),
                 n_stacked=np.full(len(sets), 1000), valid_bins=v, outer6_bins=R0[v] >= 2.875)
        write_npz(os.path.join(root, 'ksz', SAMPLE, fname, 'ksz_hole.npz'), **a)
        full.append(samp[:, 0, :])
    X = np.concatenate(full, axis=1)
    write_npz(os.path.join(root, 'ksz', SAMPLE, 'joint_filters_full.npz'), cov_jk_uK2=TS.jackknife_covariance(X))


def build_sims(root, cfg, planted=1.0):
    """A synthetic simulation summary of target T1 (sim SIMA_1; variants paper, lensfit), its sums csv, index.json,
    the tail stacks behind it (equal sums unless planted != 1) and nothing else."""
    rng = np.random.default_rng(11)
    sdir = os.path.join(root, 'sims_summary')
    os.makedirs(sdir, exist_ok=True)
    B = 50
    nv, ng, nf = 2, 2, 3
    shp = (1, nv, ng, nf, 9)
    out = {}
    for q, sc in (('y', 3e-7), ('tau', 1e-4)):
        prof = sc * (1 + 0.1 * rng.normal(size=shp))
        boot = prof[:, :, :, None] * (1 + 0.05 * rng.normal(size=(1, nv, ng, B, nf, 9)))
        for jf, (_, edge, _, _) in enumerate(FILTERS):
            v = valid_of(edge)
            prof[..., jf, ~v] = np.nan                 # inside the hole: NaN, never used
            boot[..., jf, ~v] = np.nan
            prof[..., jf, v & ~OUTER] = 1e9            # valid but not summed: must not enter the sums
            boot[..., jf, v & ~OUTER] = 1e9
        out[q] = prof
        out[f'{q}_boot'] = boot.astype(np.float32)
        out[f'{q}_sum'] = prof[..., OUTER].sum(-1)
        out[f'{q}_sum_boot'] = boot[..., OUTER].sum(-1)
    out.update(n=np.full((1, nv, ng), 500), sims=np.array(['SIMA_1']), variants=np.array(['paper', 'lensfit']),
               groups=np.array(['full', 'mstar-bin0of3']), filters=np.array(['v2', 'hole2', 'hole3']), R_arcmin=R0,
               sum_mask_R0_min=np.float64(2.875))
    np.savez(os.path.join(sdir, 'summary_T1.npz'), **out)
    with open(os.path.join(sdir, 'summary_T1_sums.csv'), 'w') as f:
        w = csv.writer(f)
        w.writerow(['target', 'sim', 'variant', 'sample', 'calibrated', 'status'])
        w.writerow(['T1', 'SIMA_1', 'paper', '', '', 'ok'])
        w.writerow(['T1', 'SIMA_1', 'lensfit', SAMPLE, 'True', 'ok'])
    with open(os.path.join(sdir, 'index.json'), 'w') as f:
        json.dump({'targets': {'T1': ['summary_T1.npz']}}, f)
    tail = {'variants': np.array(['base']), 'fits': np.array(['paper', 'lensfit']),
            'selections': np.array(['full', 'mstar-bin0of3']), 'R_arcmin': R0}
    for q in ('y', 'tau'):
        t = np.zeros((1, 2, 2, 9))
        t[0][:, :, OUTER] = out[q][0, :, :, 0][:, :, OUTER] * planted
        tail[q] = t
    write_npz(os.path.join(root, 'tail', 'T1', 'SIMA_1.npz'), **tail)
    return sdir, out


def make_cfg(root):
    return {
        'output': {'out_dir': os.path.join(root, 'compare'), 'figure_copy_root': None, 'figure_prefix': 'hole_compare_'},
        'paths': {'tsz_root': root},
        'samples': [SAMPLE],
        'filters': [{'name': f, 'label': lab, 'sim': sim,
                     'stack_config': os.path.join(root, 'configs', 'stack_{sample}_' + lab + '.yaml')}
                    for f, _, lab, sim in FILTERS],
        'data': {'difference': ['data', 'random-s1+s2'], 'outlier_label': 'none',
                 'selections': [None, 'radio', 'mstar-bin0of3'], 'cov': 'cov_jk', 'r_min': 2.875, 'ymaps': ['ya'],
                 'bands': {'f090': 't90', 'f150': 't150', 'f220': 't220'}},
        'sed': {'constants': 'codata', 'dust_convention': 'eq13', 'nu_ref_ghz': 220.0, 'passband_convention': 'rj',
                'free_td': 20.0, 'beta_grid': {'start': 0.5, 'stop': 3.5, 'step': 0.05},
                'fit_summary': os.path.join(root, 'fit_summary.csv'), 'six_variant': 'six',
                'act_refit': os.path.join(root, 'act_refit_{sample}.csv')},
        'ksz': {'file': os.path.join(root, 'ksz', '{sample}', '{filter}', 'ksz_hole.npz'),
                'joint': os.path.join(root, 'ksz', '{sample}', 'joint_filters_full.npz'),
                'conventions': ['catalogue_mean', 'subset_mean']},
        'joint_jk': {'file': '{out_dir}/joint_jk/{sample}.npz', 'profile_rtol': 1e-10, 'err_rtol': 1e-6},
        'sims': {'summary_dir': os.path.join(root, 'sims_summary'), 'sample_target': {SAMPLE: 'T1'},
                 'tail_stacks': os.path.join(root, 'tail', '{target}', '{sim}.npz'),
                 'tail_pairs': {'paper': ['base', 'paper'], 'lensfit': ['base', 'lensfit']}, 'tail_rtol': 1e-5},
        'headline': {'sims': ['SIMA'], 'variants': ['lensfit'], 'require_calibrated': True,
                     'figure_variants': ['lensfit'], 'compact_routes': ['y:ya', 'tau'],
                     'compact_convention': 'catalogue_mean', 'compact_selection': 'full'},
        'beam_caveat': 'BEAM',
        'mass_tail': {'rows': os.path.join(root, 'rows.csv'), 'fit': 'lensfit', 'rtol': 1e-3},
        'checks': {'pilot': {}},
        'point_source': {'fwhm_arcmin': [3.0], 'map_res_arcmin': 0.5, 'n_sub': 2, 'decs_deg': [0.0], 'ra_deg': 10.0,
                         'sim_reference': {}, 'agree_rtol': 0.03},
    }


@pytest.fixture(scope='module')
def world(tmp_path_factory):
    root = str(tmp_path_factory.mktemp('hole_compare'))
    build_world(root)
    build_ksz(root)
    cfg = make_cfg(root)
    sdir, sim = build_sims(root, cfg)
    jj = H.joint_jackknife(cfg, SAMPLE, log=lambda *a: None)
    H.write_joint(cfg, SAMPLE, jj)
    return {'root': root, 'cfg': cfg, 'jj': jj, 'sim': sim, 'sdir': sdir}


def load_cat(root, pos):
    a = np.loadtxt(os.path.join(root, 'cats', pos, CAT, f'catalog_{LEAF}.txt'))
    return a[:, 0], a[:, 1]


def load_filt(root, fname, tag, pos):
    with np.load(os.path.join(root, f'spec_Y3_{fname}', tag, 'kszmask', pos, LEAF, CAT, f'{fname}_filtering.npz')) as f:
        return f['filtmap'], f['filtmask']


##################################################################################
# helpers

def test_quoted():
    assert H.quoted('1.04e-8') == pytest.approx((1.04e-8, 5e-11))
    assert H.quoted('0.134') == pytest.approx((0.134, 5e-4))
    assert H.quoted('1.248')[1] == pytest.approx(5e-4)


def test_sum_ratio_equals_planck_dust_sims():
    rng = np.random.default_rng(0)
    d = rng.normal(1, 0.1, 6)
    C = np.diag(rng.uniform(0.01, 0.02, 6)) + 0.001
    s = rng.normal(2, 0.1, 6)
    sb = s + 0.05 * rng.normal(size=(200, 6))
    ref = PD.sum_ratio(d, C, s, sb)
    mine = H.sum_ratio(float(d.sum()), float(C.sum()), float(s.sum()), sb.sum(1))
    for k in ('value', 'err_data', 'err_sim', 'err'):
        assert mine[k] == pytest.approx(ref[k], rel=1e-12)


def test_lin_ratio_delta_method():
    rng = np.random.default_rng(2)
    x = rng.normal(5, 1, 8)
    A = rng.normal(size=(8, 8))
    C = A @ A.T * 1e-3
    wa, wb = np.r_[np.ones(4), np.zeros(4)], np.r_[np.zeros(4), np.ones(4)]
    r = H.lin_ratio(wa, wb, x, C)
    F = x[:4].sum() / x[4:].sum()
    g = (wa - F * wb) / x[4:].sum()
    assert r['F'] == pytest.approx(F)
    assert r['F_err'] == pytest.approx(np.sqrt(g @ C @ g))
    assert r['diff_err'] == pytest.approx(np.sqrt((wa - wb) @ C @ (wa - wb)))


##################################################################################
# data: sums and errors from covariance blocks; invalid bins

def test_sums_and_errors_from_blocks(world):
    cfg = world['cfg']
    miss = []
    for f, edge, _, _ in FILTERS:
        filt = next(x for x in cfg['filters'] if x['name'] == f)
        st = H.load_stack(cfg, SAMPLE, filt, None, miss)
        assert st is not None and not miss
        nvalid = int(valid_of(edge).sum())
        assert st['n'] == nvalid and len(st['x']) == 4 * nvalid
        rt = H.routes(st, cfg, None, None, miss, 'x')
        r = rt['y:ya']
        io = np.flatnonzero(st['radii'] >= 2.875 - 1e-6)
        assert len(io) == 6
        w = r['M'].sum(0)
        # the y map is the first map: its outer bins, and the covariance block of those bins
        with np.load(st['path']) as a:
            prof, C = a['profile'], a['cov_jk']
        assert float(w @ st['x']) == pytest.approx(prof[0][io].sum(), rel=1e-14)
        blk = C[np.ix_(io, io)]
        assert float(np.sqrt(w @ st['C'] @ w)) == pytest.approx(np.sqrt(blk.sum()), rel=1e-12)
        assert np.sqrt(blk.sum()) != pytest.approx(np.sqrt(np.trace(blk)), rel=1e-3)   # not quadrature
        # the 220 GHz route uses the fourth map's block
        w2 = rt['T:f220']['M'].sum(0)
        n = st['n']
        assert np.all(w2[:3 * n] == 0) and np.all(w2[3 * n:][io] == 1)


def test_thirds_use_rc_profile_b_block(world):
    cfg = world['cfg']
    miss = []
    st = H.load_stack(cfg, SAMPLE, cfg['filters'][1], 'mstar-bin0of3', miss)
    assert st['kind'] == 'rc'
    with np.load(st['path']) as a:
        pb, Cj = a['profile_b'], a['cov_jk_joint']
    m = pb.size
    assert np.allclose(st['x'], pb.ravel())
    assert np.allclose(st['C'], Cj[m:, m:])


def test_missing_inputs_reported_not_fatal(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    cfg['output']['out_dir'] = str(tmp_path / 'out')
    cfg['samples'] = [SAMPLE, 'NOPE']
    cfg['sims']['sample_target']['NOPE'] = 'T9'
    res = H.run(cfg, [SAMPLE, 'NOPE'], figures=False, strict=False, point_source=False, fits=False)
    joined = '\n'.join(res['missing'])
    assert 'NOPE/DSigma_lensing/full: stack config' in joined
    assert 'simulations T9' in joined
    assert os.path.isfile(tmp_path / 'out' / 'missing.md')
    assert any(r['sample'] == SAMPLE for r in res['data']['rows'])


##################################################################################
# the joint jackknife

def hand_jackknife(root, cfg, fname, tag, sel_data=None):
    """Leave-one-patch-out data-minus-random means of one map, coded independently of tsz_hole_compare (plain numpy
    loops over patches; masks: point-source test, finite rows, selection), on tsz_stack's own k-means patches."""
    def keep_of(pos, sel):
        if sel is None:
            return None
        with np.load(os.path.join(root, 'selections', pos, LEAF, CAT, f'{sel}.npz')) as f:
            return f['keep']

    def mask_of(x, fm, keep):
        m = (np.abs(fm[:, -1]) < 1) & np.all(np.isfinite(x), axis=1)
        return m if keep is None else m & keep

    # centres: fitted on the data objects kept by any map and selection (as tsz_stack.run)
    ra, dec = load_cat(root, 'data')
    anyk = np.zeros(len(ra), bool)
    for t, _, _ in MAPS:
        x, fm = load_filt(root, fname, t, 'data')
        for s in (None, 'radio', 'mstar-bin0of3'):
            anyk |= mask_of(x, fm, keep_of('data', s))
    lab_d, cen = TS.kmeans_patches(ra[anyk], dec[anyk], NP, seed=1, n_iter=10, n_sample=5000)
    lab_d = TS.kmeans_patches(ra, dec, NP, centres=cen)[0]
    v = valid_of(dict((f, e) for f, e, _, _ in FILTERS)[fname])
    xd, fmd = load_filt(root, fname, tag, 'data')
    md = mask_of(xd, fmd, keep_of('data', sel_data))
    xr, mr, lr = [], [], []
    for pos in ('random-s1', 'random-s2'):
        x, fm = load_filt(root, fname, tag, pos)
        r_, d_ = load_cat(root, pos)
        xr.append(x)
        mr.append(mask_of(x, fm, keep_of(pos, None if sel_data == 'mstar-bin0of3' else sel_data)))
        lr.append(TS.kmeans_patches(r_, d_, NP, centres=cen)[0])
    xr, mr, lr = np.concatenate(xr), np.concatenate(mr), np.concatenate(lr)
    out = []
    for p in range(NP):
        a = xd[md & (lab_d != p)][:, v].mean(axis=0)
        b = xr[mr & (lr != p)][:, v].mean(axis=0)
        out.append(a - b)
    full = xd[md][:, v].mean(axis=0) - xr[mr][:, v].mean(axis=0)
    return np.array(out), full


@pytest.mark.parametrize('sel', [None, 'radio', 'mstar-bin0of3'])
def test_joint_jackknife_against_hand_reference(world, sel):
    root, cfg, jj = world['root'], world['cfg'], world['jj']
    samples = {}
    for fname, _, _, _ in FILTERS:
        ref, full = hand_jackknife(root, cfg, fname, 'ya', sel)
        mine = jj['filters'][fname]['sels'][H.sel_label(sel)]
        assert np.allclose(mine['profile'][0], full, rtol=1e-10, atol=0)
        assert np.allclose(mine['samples'][:, 0, :], ref, rtol=1e-10, atol=1e-22)
        samples[fname] = ref
    # the joint covariance of the three filters on the shared patches
    X = np.concatenate([samples[f] for f, _, _, _ in FILTERS], axis=1)
    Cref = (NP - 1) / NP * (X - X.mean(0)).T @ (X - X.mean(0))
    J = H.load_joint(cfg, SAMPLE, [])
    C = J['sels'][H.sel_label(sel)]['C']
    # extract the 'ya' rows of each filter's segment (map-major: map 0 first)
    idx, off = [], 0
    for f, edge, _, _ in FILTERS:
        n = int(valid_of(edge).sum())
        idx += list(range(off, off + n))
        off += 4 * n
    assert np.allclose(C[np.ix_(idx, idx)], Cref, rtol=1e-8, atol=1e-30)
    # the filters are correlated (shared noise): the cross block is not zero
    n0 = int(valid_of(None).sum())
    assert np.max(np.abs(Cref[:n0, n0:])) > 0.3 * np.sqrt(np.max(np.diag(Cref)) ** 2)


def test_joint_jackknife_reproduces_stack_files(world):
    rec = world['jj']['record']
    assert rec['checks'] and all(c['ok'] for c in rec['checks'])
    assert max(c['profile_max_rel'] for c in rec['checks']) < 1e-10
    assert max(c['err_max_rel'] for c in rec['checks']) < 1e-6


def test_joint_jackknife_fails_on_planted_mismatch(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    filt = cfg['filters'][1]
    sc = H.stack_config(cfg, filt, SAMPLE)
    path, _ = H.stack_file(cfg, sc, None)
    with np.load(path) as f:
        a = {k: f[k] for k in f.files}
    a['profile'] = a['profile'].copy()
    a['profile'][0, -1] *= 1.0001
    # a planted copy of the stack outputs under a new folder, the stack config pointed at it
    sc2 = H.copy.deepcopy(sc)
    sc2['paths']['output_dir'] = str(tmp_path / 'stacks')
    import shutil
    shutil.copytree(os.path.dirname(path), str(tmp_path / 'stacks'))
    np.savez(str(tmp_path / 'stacks' / os.path.basename(path)), **a)
    p2 = str(tmp_path / 'planted.yaml')
    sc2.pop('_path', None)
    sc2['output']['root'] = str(tmp_path)
    with open(p2, 'w') as f:
        yaml.safe_dump(sc2, f)
    cfg['filters'][1]['stack_config'] = p2
    with pytest.raises(ValueError, match='does not reproduce'):
        H.joint_jackknife(cfg, SAMPLE, log=lambda *a: None)


##################################################################################
# simulations, ratios, headline, checks

def test_run_ratios_headline_and_checks(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    root = world['root']
    cfg['output']['out_dir'] = str(world['cfg']['output']['out_dir'])
    # rows.csv of the existing comparison, made from the expected ratios
    miss = []
    st = H.load_stack(cfg, SAMPLE, cfg['filters'][0], None, miss)
    D = float(st['x'][:9][OUTER].sum())
    sim = world['sim']
    S = float(sim['y_sum'][0, 1, 0, 0])
    k = np.load(os.path.join(root, 'ksz', SAMPLE, 'DSigma_lensing', 'ksz_hole.npz'))
    Dt = float(5.6e-4 * k['profile_uK'][0][OUTER].sum())
    St = float(sim['tau_sum'][0, 1, 0, 0])
    with open(cfg['mass_tail']['rows'], 'w') as f:
        w = csv.writer(f)
        w.writerow(['sample', 'map', 'sim', 'variant', 'fit', 'y_ratio', 'tau_ratio'])
        w.writerow([SAMPLE, 'ya', 'SIMA_1', 'base', 'lensfit', repr(D / S), repr(Dt / St)])
    res = H.run(cfg, [SAMPLE], figures=True, strict=True, point_source=False, fits=False)
    assert res['production']
    for name in ('mass_tail', 'sim_vs_tail', 'ksz_joint', 'joint_file'):
        sts = [c['status'] for c in res['checks'] if c['check'] == name]
        assert sts and all(x == 'pass' for x in sts), (name, sts)
    cov = next(c for c in res['checks'] if c['check'] == 'mass_tail' and c['item'].startswith('coverage'))
    assert cov['value'] == cov['reference'] == 2      # y and tau of one rows.csv row
    # a data-over-simulation row by hand
    r = next(x for x in res['ratios']['rows'] if x['filter'] == 'DSigma_lensing' and x['route'] == 'y:ya'
             and x['variant'] == 'lensfit' and x['selection'] == 'full')
    w9 = np.zeros(len(st['x']))
    w9[:9][OUTER] = 1
    assert r['ratio'] == pytest.approx(D / S, rel=1e-12)
    assert r['err_data'] == pytest.approx(np.sqrt(w9 @ st['C'] @ w9) / S, rel=1e-10)
    Sb = sim['y_sum_boot'][0, 1, 0, :, 0]
    assert r['err_sim'] == pytest.approx(np.std(D / Sb, ddof=1), rel=1e-10)
    assert np.isfinite(r['err'])
    # invalid bins never used: the simulated profiles carry 1e9 in valid non-summed bins and NaN in the hole
    assert all(np.isfinite(x['ratio']) and abs(x['ratio']) < 1e3 for x in res['ratios']['rows'])
    assert all(np.isfinite(x['ratio']) for x in res['ratios']['bins'])
    # the headline: calibrated lensfit only, three filters, a difference with a data error from the joint jackknife
    hd = [h for h in res['ratios']['headline'] if h['route'] == 'y:ya' and h['selection'] == 'full']
    assert len(hd) == 1 and hd[0]['variant'] == 'lensfit'
    h = hd[0]
    J = H.load_joint(cfg, SAMPLE, [])
    C = J['sels']['full']['C']
    sts = [H.load_stack(cfg, SAMPLE, f, None, []) for f in cfg['filters']]
    n = [s_['n'] for s_ in sts]
    off = np.concatenate([[0], np.cumsum([4 * x for x in n])])
    w = np.zeros(off[-1])
    S1 = float(sim['y_sum'][0, 1, 0, 1])
    io1 = np.flatnonzero(sts[1]['radii'] >= 2.875 - 1e-6)
    w[off[1] + io1] = 1 / S1
    w[off[0]:off[0] + 9][OUTER] -= 1 / S
    D1 = float(sts[1]['x'][:n[1]][io1].sum())
    assert h['diff_hole1.96_minus_v2'] == pytest.approx(D1 / S1 - D / S, rel=1e-10)
    assert h['diff_hole1.96_err_data'] == pytest.approx(np.sqrt(w @ C @ w), rel=1e-6)
    Sb1 = sim['y_sum_boot'][0, 1, 0, :, 1]
    assert h['diff_hole1.96_err_sim'] == pytest.approx(np.std(D1 / Sb1 - D / Sb, ddof=1), rel=1e-8)
    # retained fractions: joint error smaller than if independent (positively correlated filters)
    rr = next(x for x in res['retained']['rows'] if x['route'] == 'y:ya' and x['selection'] == 'full'
              and x['filter'] == 'DSigma_lensing_hole1.96')
    assert rr['fraction'] == pytest.approx(D1 / D)
    assert rr['fraction_err_joint'] < rr['fraction_err_if_independent']
    assert rr['check_sum_joint_vs_stack'] <= 1e-10
    assert rr['inner_v2_minus_hole'] == pytest.approx(D - D1)
    assert np.isfinite(rr['inner_err_joint'])
    # the linearised fraction error against a direct jackknife of the ratio samples (strong signal: close), and the
    # direct one against a hand computation from the joint samples
    assert rr['fraction_err_jk_direct'] == pytest.approx(rr['fraction_err_joint'], rel=0.1)
    X = J['sels']['full']['X']
    a_, b_ = X @ w_hole_sum(sts, n, off, 1), X @ w_hole_sum(sts, n, off, 0)
    Fi = a_ / b_
    assert rr['fraction_err_jk_direct'] == pytest.approx(np.sqrt((len(Fi) - 1) / len(Fi) * np.sum((Fi - Fi.mean())**2)),
                                                         rel=1e-10)
    # headline: data over simulation of the inner part (v2 filter minus central-hole v2 filter)
    assert h['inner_hole1.96_ratio'] == pytest.approx((D - D1) / (S - S1), rel=1e-10)
    wi = np.zeros(off[-1])
    wi[off[0]:off[0] + 9][OUTER] += 1 / (S - S1)
    wi[off[1] + io1] -= 1 / (S - S1)
    assert h['inner_hole1.96_err_data'] == pytest.approx(np.sqrt(wi @ C @ wi), rel=1e-6)
    # tau retained fraction: from the kSZ files' joint jackknife
    rt = [x for x in res['retained']['rows'] if x['route'] == 'tau']
    assert rt and all(np.isfinite(x['fraction_err_joint']) for x in rt)
    for e in ('csv', 'md'):
        assert os.path.isfile(os.path.join(cfg['output']['out_dir'], f'headline.{e}'))
    assert os.path.isfile(os.path.join(cfg['output']['out_dir'], 'joint_cov.npz'))


def w_hole_sum(sts, n, off, i):
    """Joint-vector weights of the y-map ('ya', map 0) sum over the outer bins of filter i."""
    w = np.zeros(off[-1])
    io = np.flatnonzero(sts[i]['radii'] >= 2.875 - 1e-6)
    w[off[i] + io] = 1.
    return w


def test_checks_fail_on_planted_mismatch(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    cfg['output']['out_dir'] = str(tmp_path / 'out')
    # 1) the existing comparison: a planted 1% offset in rows.csv
    with open(cfg['mass_tail']['rows']) as f:
        rows = list(csv.reader(f))
    rows[1][5] = repr(float(rows[1][5]) * 1.01)
    p = str(tmp_path / 'rows.csv')
    with open(p, 'w') as f:
        csv.writer(f).writerows(rows)
    cfg['mass_tail']['rows'] = p
    with pytest.raises(SystemExit):
        H.run(cfg, [SAMPLE], figures=False, strict=True, point_source=False, fits=False)
    res = H.run(cfg, [SAMPLE], figures=False, strict=False, point_source=False, fits=False)
    assert any(c['check'] == 'mass_tail' and c['status'] == 'FAIL' for c in res['checks'])
    # 2) the tail stacks: planted
    root2 = str(tmp_path / 'w2')
    os.makedirs(root2)
    cfg2 = make_cfg(root2)
    cfg2['sims']['summary_dir'] = cfg['sims']['summary_dir']
    build_sims(root2, cfg2, planted=1.001)
    sims = {'T1': H.load_sim_summary(cfg2, 'T1', cfg['sims']['summary_dir'], [])}
    out = H.check_sim_vs_tail(cfg2, sims)
    assert out and out[0]['status'] == 'FAIL'
    # 3) the pilot numbers: a quoted value that the data do not have
    cfg3 = H.copy.deepcopy(world['cfg'])
    dt = H.data_tables(cfg3, [SAMPLE], [], None)
    v = next(r for r in dt['rows'] if r['filter'] == 'DSigma_lensing' and r['route'] == 'y:ya'
             and r['selection'] == 'full')
    good = f"{v['sum_outer']:.3e}"
    cfg3['checks']['pilot'] = {SAMPLE: {'DSigma_lensing': {'ya': [good, f"{v['err_jk']:.2e}"]}}}
    assert all(c['status'] == 'pass' for c in H.check_pilot(cfg3, dt))
    cfg3['checks']['pilot'] = {SAMPLE: {'DSigma_lensing': {'ya': [f"{1.01 * v['sum_outer']:.3e}", '1e-30']}}}
    assert all(c['status'] == 'FAIL' for c in H.check_pilot(cfg3, dt))
    # 4) the kSZ joint covariance: planted
    jp = os.path.join(world['root'], 'ksz', SAMPLE, 'joint_filters_full.npz')
    with np.load(jp) as f:
        C = f['cov_jk_uK2'] * 1.001
    cfg4 = H.copy.deepcopy(world['cfg'])
    cfg4['ksz']['joint'] = str(tmp_path / 'joint_{sample}.npz')
    np.savez(str(tmp_path / f'joint_{SAMPLE}.npz'), cov_jk_uK2=C)
    assert H.check_ksz_joint(cfg4, dt, [SAMPLE])[0]['status'] == 'FAIL'


def test_mass_tail_check_skipped_loudly_off_production(world, capsys):
    cfg = world['cfg']
    out = H.check_mass_tail(cfg, {'rows': []}, production=False)
    assert out[0]['status'] == 'SKIPPED'
    assert 'SKIPPED' in capsys.readouterr().out


def test_level1_route_is_linear_in_the_data():
    """The three-band route's matrix reproduces level1_fit's y (enforced inside level1_route) on synthetic data."""
    cfg = {'data': {'r_min': 2.875, 'ymaps': [], 'bands': {'f090': 'a', 'f150': 'b', 'f220': 'c'}},
           'sed': {'constants': 'codata', 'dust_convention': 'eq13', 'nu_ref_ghz': 220.0, 'passband_convention': 'rj',
                   'free_td': 20.0, 'beta_grid': {'start': 0.5, 'stop': 3.5, 'step': 0.05}}}
    try:
        ctx = H.sed_context(cfg)
    except OSError:
        pytest.skip('ACT passband files not readable')
    rng = np.random.default_rng(5)
    n = 7
    y = 1e-7 * np.exp(-R0[2:] / 3)
    a, g = H.tsz_sed.band_coefficients(ctx['bands'], 1.8, 20., ctx['const'])
    d = np.outer(a, y) + np.outer(g, 0.05 * np.exp(-R0[2:] / 2))
    A = rng.normal(size=(3 * n, 3 * n))
    C = 1e-4 * (A @ A.T / (3 * n) + np.eye(3 * n))
    x = d.ravel() + rng.multivariate_normal(np.zeros(3 * n), C)
    st = {'x': x, 'C': C, 'maps': ['a', 'b', 'c'], 'n': n, 'radii': R0[2:], 'n_patch': 100, 'path': 'synthetic'}
    for beta, T in ((None, 20.), (1.8, 20.)):
        r = H.level1_route(st, cfg, ctx, beta, T)
        assert r['M'].shape == (6, 3 * n)
        assert np.allclose(r['M'] @ x, r['y'][1:], rtol=1e-8, atol=1e-20)
        assert r['n_bins_fit'] == 7 and r['hartlap'] == pytest.approx((100 - 21 - 2) / 99)
    # the six outer bins only (L1free_outer6): its own Hartlap factor and dof, the same y as level1_fit with sel
    r6 = H.level1_route(st, cfg, ctx, None, 20., outer_only=True)
    assert r6['n_bins_fit'] == 6 and r6['dof'] == 5 and r6['hartlap'] == pytest.approx((100 - 18 - 2) / 99)
    sel = np.r_[False, np.ones(6, bool)]
    ref = H.tsz_sed.level1_fit(x.reshape(3, n), C, ctx['bands'], ctx['const'], 20., beta_grid=ctx['grid'], sel=sel,
                               hartlap=r6['hartlap'])
    assert np.allclose(r6['M'] @ x, ref['y'], rtol=1e-8, atol=1e-20)
    assert r6['beta'] == pytest.approx(ref['beta'])
    assert r6['beta_interval'] in ('two-sided', 'one-sided', 'none') and r6['free_at_grid_edge'] in (True, False)


def test_point_source_stamp_path_matches_broadened_formula(world):
    """A broad Gaussian through ThumbStack's stamp path agrees with the exact answer at the broadened width."""
    pytest.importorskip('pixell')
    rows, agree = H.point_source_table(world['cfg'], log=lambda *a: None)
    for r in rows:
        if r['R0_arcmin'] >= 2.875:
            assert r['v2_stamp'] == pytest.approx(r['v2_exact_broadened_square_pix'], rel=0.01)
            assert r['hole1.96_over_v2_stamp'] == pytest.approx(r['hole1.96_over_v2_exact_broadened_square_pix'],
                                                                rel=0.05)
    assert agree == []


##################################################################################
# review items (W1-W6)

def _ksz(ids_used, n_patch, rows, prof):
    used = np.zeros(n_patch, bool)
    used[ids_used] = True
    return {'jk_patches_used': used, 'jk_samples_uK': rows[:, None, :], 'profile_uK': prof[None, :],
            'set_labels': ['full|catalogue_mean'], 'path': 'synthetic'}


def test_ksz_joint_aligns_on_patch_id_with_an_empty_patch():
    rng = np.random.default_rng(3)
    n_patch = 10
    base = rng.normal(size=(n_patch, 4))
    a = base + 0.1 * rng.normal(size=(n_patch, 4))
    b = base[:, :3] + 0.1 * rng.normal(size=(n_patch, 3))
    keep_b = np.r_[0:3, 4:n_patch]                     # patch 3 is empty for the second filter
    ks = {'A': _ksz(np.arange(n_patch), n_patch, a, a.mean(0)),
          'B': _ksz(keep_b, n_patch, b[keep_b], b.mean(0))}   # its rows are the used patches only
    miss = []
    kj = H.ksz_joint(ks, ['A', 'B'], None, 'catalogue_mean', miss, 'synthetic')
    assert kj['n_patch'] == 9 and any('differ' in m for m in miss)
    X = np.concatenate([a[keep_b], b[keep_b]], axis=1)          # aligned by patch id by hand
    assert np.allclose(kj['C'], (8 / 9) * (X - X.mean(0)).T @ (X - X.mean(0)))
    # a full-length layout (one row per patch, the unused row present) gives the same
    ks['B'] = _ksz(keep_b, n_patch, b, b.mean(0))
    kj2 = H.ksz_joint(ks, ['A', 'B'], None, 'catalogue_mean', [], 'synthetic')
    assert np.allclose(kj2['C'], kj['C'])


def test_joint_file_reverified_when_read(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    st = H.load_stack(cfg, SAMPLE, cfg['filters'][2], None, [])
    p = st['path']
    st0 = os.stat(p)
    try:
        os.utime(p, ns=(st0.st_atime_ns, st0.st_mtime_ns + 10**9))    # the stack file "changed"
        miss, fails = [], []
        assert H.load_joint(cfg, SAMPLE, miss, fails) is None
        assert fails and 'changed' in fails[0]
        cfg['output']['out_dir'] = str(tmp_path / 'o')
        cfg['joint_jk']['file'] = world['cfg']['joint_jk']['file'].replace('{out_dir}', world['cfg']['output']['out_dir'])
        with pytest.raises(SystemExit):
            H.run(cfg, [SAMPLE], figures=False, strict=True, point_source=False, fits=False)
    finally:
        os.utime(p, ns=(st0.st_atime_ns, st0.st_mtime_ns))
    assert H.load_joint(world['cfg'], SAMPLE, [], []) is not None


def test_joint_sum_mismatch_is_a_failure(world):
    cfg = world['cfg']
    dt = H.data_tables(cfg, [SAMPLE], [], None)
    J = H.load_joint(cfg, SAMPLE, [], [])
    J = H.copy.deepcopy(J)
    J['sels']['full']['profiles'][1] = J['sels']['full']['profiles'][1] * 1.001
    ret = H.retained_tables(cfg, [SAMPLE], dt, {SAMPLE: J}, [])
    assert ret['failures']
    bad = [r for r in ret['rows'] if r['selection'] == 'full' and r['filter'] == 'DSigma_lensing_hole1.96'
           and r['route'] == 'y:ya'][0]
    assert np.isnan(bad['fraction_err_joint']) and bad['joint_source'].startswith('MISMATCH')


def test_mass_tail_zero_matches_on_production_is_a_fail(world):
    cfg = world['cfg']
    sims = {'T1': H.load_sim_summary(cfg, 'T1', world['sdir'], [])}
    out = H.check_mass_tail(cfg, {'rows': []}, True, sims, [SAMPLE])
    cov = out[0]
    assert cov['item'].startswith('coverage') and cov['status'] == 'FAIL' and cov['value'] == 0 and cov['reference'] >= 1


def test_low_snr_flag_on_retained_fractions():
    cfg = {'data': {'r_min': 2.875}, 'joint_jk': {'profile_rtol': 1e-10},
           'filters': [{'name': 'DSigma_lensing'}, {'name': 'DSigma_lensing_hole1.96'}]}
    radii = R0[3:]
    M = np.eye(6)
    st = {'radii': radii}
    C = np.eye(6) * 1.0
    dv = {'x': np.full(6, 0.1), 'C': C, 'M': M, 'st': st}          # v2 sum 0.6 +- 2.45: S/N 0.24
    dh = {'x': np.full(6, 0.05), 'C': C, 'M': M, 'st': st}
    row = H.retained_row(cfg, 'S', 'full', 'DSigma_lensing_hole1.96', 'T:f150', '', dv, dh, None, [], [])
    assert row['low_snr_flag'] and abs(row['snr_sum_v2']) < 3
    dv['x'] = np.full(6, 10.)
    row = H.retained_row(cfg, 'S', 'full', 'DSigma_lensing_hole1.96', 'T:f150', '', dv, dh, None, [], [])
    assert row['low_snr_flag'] == ''


def test_stack_map_order_differs_from_bands(world, tmp_path):
    """A stack file whose maps are stored in another order than data.bands: each route takes its own map's block."""
    cfg = H.copy.deepcopy(world['cfg'])
    root = str(tmp_path)
    order = [MAPS[3], MAPS[0], MAPS[2], MAPS[1]]          # t220, ya, t150, t90
    sc = stack_cfg(root, 'DSigma_lensing', 'v2')
    sc['maps'] = [{'tag': t, 'unit': u, **({'band': b} if b else {})} for t, u, b in order]
    p = os.path.join(root, 'stack.yaml')
    with open(p, 'w') as f:
        yaml.safe_dump(sc, f)
    cfg['filters'][0]['stack_config'] = p
    path, kind = H.stack_file(cfg, H.stack_config(cfg, cfg['filters'][0], SAMPLE), None)
    rng = np.random.default_rng(9)
    prof = rng.normal(size=(4, 9))
    A = rng.normal(size=(36, 36))
    write_npz(path, profile=prof, cov_jk=A @ A.T, map_tags=np.array([t for t, _, _ in order]), RApArcmin=R0,
              meta=np.array(json.dumps({'n_patch': 100})))
    st = H.load_stack(cfg, SAMPLE, cfg['filters'][0], None, [])
    assert st['maps'] == ['ya', 't90', 't150', 't220']
    rt = H.routes(st, cfg, None, None, [], 'x')
    assert float(rt['T:f220']['M'].sum(0) @ st['x']) == pytest.approx(prof[0][OUTER].sum())
    assert float(rt['T:f090']['M'].sum(0) @ st['x']) == pytest.approx(prof[3][OUTER].sum())
    assert float(rt['y:ya']['M'].sum(0) @ st['x']) == pytest.approx(prof[1][OUTER].sum())
    w = rt['T:f220']['M'].sum(0)
    i220 = np.arange(36).reshape(4, 9)[0][OUTER]
    assert float(w @ st['C'] @ w) == pytest.approx((A @ A.T)[np.ix_(i220, i220)].sum())


def test_planted_radius_misalignment_raises(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    root2 = str(tmp_path)
    cfg2 = make_cfg(root2)
    sdir, out = build_sims(root2, cfg2)
    with np.load(os.path.join(sdir, 'summary_T1.npz')) as f:
        a = {k: f[k] for k in f.files}
    a['R_arcmin'] = a['R_arcmin'] * 1.01
    np.savez(os.path.join(sdir, 'summary_T1.npz'), **a)
    dt = H.data_tables(cfg, [SAMPLE], [], None)
    sims = {'T1': H.load_sim_summary(cfg, 'T1', sdir, [])}
    with pytest.raises(ValueError, match='radii'):
        H.ratio_tables(cfg, [SAMPLE], dt, sims, {}, [])


def test_paired_bootstrap_matters_for_differences():
    """The simulation error of a difference of ratios: paired draws (the shared bootstrap) against unpaired ones."""
    rng = np.random.default_rng(4)
    common = rng.normal(size=1000)
    S2b = 1.0 + 0.05 * common + 0.005 * rng.normal(size=1000)
    Sfb = 0.6 + 0.03 * common + 0.003 * rng.normal(size=1000)
    d = {'M': np.ones((1, 1)), 'C': np.eye(1)}
    rv = (1.0, {'S': 1.0, 'Sb': S2b}, d)
    rh = (0.6, {'S': 0.6, 'Sb': Sfb}, d)
    paired = H.headline_terms('h', rv, rh, 'v2', 'h', None)
    rh_u = (0.6, {'S': 0.6, 'Sb': rng.permutation(Sfb)}, d)
    unpaired = H.headline_terms('h', rv, rh_u, 'v2', 'h', None)
    assert paired['diff_h_err_sim'] < 0.3 * unpaired['diff_h_err_sim']
    assert paired['diff_h_err_sim'] == pytest.approx(np.std(0.6 / Sfb - 1.0 / S2b, ddof=1))
    assert np.isnan(paired['diff_h_err_data'])


##################################################################################
# second review: MISSING versus FAIL, lensing flags, compact tables, beam flags

def test_mass_tail_missing_data_input_is_missing_not_fail(world):
    cfg = world['cfg']
    sims = {'T1': H.load_sim_summary(cfg, 'T1', world['sdir'], [])}
    dt = H.data_tables(cfg, [SAMPLE], [], None)
    rt = H.ratio_tables(cfg, [SAMPLE], dt, sims, {}, [])
    rt['rows'] = [r for r in rt['rows'] if r['route'] != 'tau']     # as if the kSZ outputs were absent ...
    dt2 = dict(dt, K={})                                            # ... and so the data input is missing
    miss = []
    out = H.check_mass_tail(cfg, rt, True, sims, [SAMPLE], dt2, miss)
    assert not [c for c in out if c['status'] == 'FAIL']
    cov = out[0]
    assert cov['status'] == 'pass' and cov['value'] == 1 and cov['reference'] == 2 and '1 MISSING' in cov['note']
    assert any('MISSING, not FAIL' in m and 'kSZ' in m for m in miss)
    # without a missing data input to explain it, the same gap is a FAIL
    out = H.check_mass_tail(cfg, rt, True, sims, [SAMPLE], dt, [])
    assert any(c['status'] == 'FAIL' for c in out)


def test_lensing_flags(world, tmp_path):
    cfg = H.copy.deepcopy(world['cfg'])
    p = str(tmp_path / 'rows.csv')
    with open(p, 'w') as f:
        w = csv.writer(f)
        w.writerow(['sample', 'map', 'sim', 'variant', 'fit', 'y_ratio', 'tau_ratio', 'consistent'])
        w.writerow([SAMPLE, 'nilc-fid', 'SIMA_1', 'base', 'lensfit', '0.4', '0.9', '1'])
        w.writerow([SAMPLE, 'nilc-fid', 'SIMA_1', 'base', 'paper', '0.2', '0.5', '0'])
    cfg['mass_tail']['rows'] = p
    hp = tmp_path / 'hod' / SAMPLE / 'SIMA_1.json'
    os.makedirs(hp.parent)
    with open(hp, 'w') as f:
        json.dump({'fits': {'hod_fit': {'delta_used': -0.39, 'pte': 0.45, 'calibrated': True}}}, f)
    cfg['lensing'] = {'rows_map': 'nilc-fid', 'hod_fit': str(tmp_path / 'hod' / '{sample}' / '{sim}.json')}
    fl = H.LensingFlags(cfg, world['sdir'])
    assert fl.get(SAMPLE, 'T1', 'SIMA_1', 'lensfit')['lensing_consistent'] is True
    assert fl.get(SAMPLE, 'T1', 'SIMA_1', 'paper')['lensing_consistent'] is False
    h = fl.get(SAMPLE, 'T1', 'SIMA_1', 'hod_fit')
    assert h['lensing_consistent'] == '' and h['hod_offset_dex'] == -0.39 and h['hod_lensing_pte'] == 0.45
    assert h['hod_calibrated'] is True


def test_headline_variants_vs_sims_and_beam_flags(world):
    cfg = H.copy.deepcopy(world['cfg'])
    cfg['headline']['variants'] = 'all'
    cfg['headline']['require_calibrated'] = False
    dt = H.data_tables(cfg, [SAMPLE], [], None)
    J = H.load_joint(cfg, SAMPLE, [], [])
    ret = H.retained_tables(cfg, [SAMPLE], dt, {SAMPLE: J}, [])
    st = H.sim_tables(cfg, [SAMPLE], world['sdir'], [])
    rt = H.ratio_tables(cfg, [SAMPLE], dt, st['sims'], {SAMPLE: J}, [], H.LensingFlags(cfg, world['sdir']))
    assert {h['variant'] for h in rt['headline']} == {'paper', 'lensfit'}       # all variants, with their flags
    comp = H.headline_variants_table(cfg, rt['headline'])
    assert len(comp) == 2 and all('y:ya hole1.96' in r and 'tau v2 err' in r for r in comp)
    h = next(x for x in rt['headline'] if x['variant'] == 'lensfit' and x['route'] == 'y:ya' and x['selection'] == 'full')
    r = next(x for x in comp if x['variant'] == 'lensfit')
    assert r['y:ya hole1.96'] == h['ratio_hole1.96']
    vs = H.retained_vs_sims_table(cfg, ret, st)
    d = next(x for x in ret['rows'] if x['route'] == 'y:ya' and x['selection'] == 'full'
             and x['filter'] == 'DSigma_lensing_hole1.96')
    v = next(x for x in vs if x['route'] == 'y:ya' and x['selection'] == 'full' and x['filter'] == d['filter']
             and x['variant'] == 'lensfit')
    s_ = next(x for x in st['rows'] if x['variant'] == 'lensfit' and x['group'] == 'full' and x['filter'] == d['filter'])
    assert v['diff_sigma'] == pytest.approx((d['fraction'] - s_['y_fraction'])
                                            / np.hypot(d['fraction_err_joint'], s_['y_fraction_err']))
    assert not any(x['route'].startswith('T:') for x in vs)
    # beam flags: hole-filter L1* rows only
    assert H.beam_flag(cfg, 'DSigma_lensing_hole1.96', 'L1six') == 'BEAM'
    assert H.beam_flag(cfg, 'DSigma_lensing', 'L1six') == ''
    assert H.beam_flag(cfg, 'DSigma_lensing_hole1.96', 'y:ya') == ''
