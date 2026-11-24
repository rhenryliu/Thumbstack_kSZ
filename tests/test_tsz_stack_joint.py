"""Tests of the joint groups of random-corrected selections in the offline tSZ stacking (tsz_stack.py,
selection.joint_groups): the default outputs unchanged against the code at PRE_JOINT_COMMIT (every array bit for
bit, every CSV byte for byte, the meta up to its time and commit stamps), the joint file against the per-selection
files of the same run, the joint jackknife and bootstrap against a hand-coded reference on synthetic data with a
planted common term (a large-scale sky field shared by data and random positions, and the shared random stack),
the refusals, and the mass-differential configs (configs/tsz/massdiff_*.yaml).

All stacking inputs are synthetic (pytest tmp_path); the config checks read desi/spec_Y3/configs/tsz/ and the code
at PRE_JOINT_COMMIT (git show, read only).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/test_tsz_stack_joint.py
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

import tsz_compare  # noqa: E402
import tsz_stack as ts  # noqa: E402
from test_tsz_more_randoms import UNION, union_setup, write_filtering  # noqa: E402
from test_tsz_stack import MAPS, NRAP, make_config, true_profiles, write_selection  # noqa: E402

PRE_JOINT_COMMIT = '64db62a'   # the tsz branch before selection.joint_groups
VOLATILE = {'timestamp', 'git_commit', 'bootstrap_seconds', 'config'}


def _old_module(tmp_path, name):
    """desi/spec_Y3/tsz_stack.py at PRE_JOINT_COMMIT, imported as module *name* (skip without git)."""
    try:
        src = subprocess.check_output(['git', '-C', ROOT, 'show', f'{PRE_JOINT_COMMIT}:desi/spec_Y3/tsz_stack.py'],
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


def _same_outputs(dir_new, dir_old, files):
    for f in files:
        a, b = os.path.join(dir_new, f), os.path.join(dir_old, f)
        if f.endswith('.csv'):
            assert open(a, 'rb').read() == open(b, 'rb').read(), f
            continue
        assert tsz_compare.identical(a, b) == [], f
        with np.load(a) as fa, np.load(b) as fb:
            ma, mb = json.loads(str(fa['meta'])), json.loads(str(fb['meta']))
        assert {k: v for k, v in ma.items() if k not in VOLATILE} == {k: v for k, v in mb.items() if k not in VOLATILE}, f


def _add_data_only(cfg, root, names, n_data, seed=11):
    """Disjoint data-only selections (a 'mass' split) written next to the data catalogue; listed in the config."""
    rng = np.random.default_rng(seed)
    lab = rng.integers(0, len(names), n_data)
    for i, s in enumerate(names):
        write_selection(root, 'data', s, lab == i, cfg['data']['catalogue']['data'])
    sel = cfg['selection']
    sel['extra'] = list(sel['extra']) + list(names)
    sel['positions'] = dict(sel.get('positions') or {}, **{s: ['data'] for s in names})
    sel['differences'] = list(sel['differences']) + [[None, s] for s in names]
    return lab


##################################################################################
# Default outputs unchanged; joint groups additive

def test_default_outputs_unchanged_against_the_previous_code(tmp_path):
    """A config without selection.joint_groups (union, selections in both and data-only, nested, double and
    random-corrected differences, both outlier labels, nulling) gives the outputs of PRE_JOINT_COMMIT's code."""
    old = _old_module(tmp_path, 'tsz_stack_pre_joint')
    cfg, n = union_setup(tmp_path, n=(500, 400, 300))
    cfg['selection']['multi_map'] = ['per_map', 'union']
    cfg_old = json.loads(json.dumps(cfg))
    cfg_old['paths']['output_dir'] = '{tsz_root}/stacks_old/{stack_tag}'
    res_new, res_old = ts.run(cfg), old.run(cfg_old)
    assert 'joint_groups' not in res_new
    files = sorted(os.listdir(res_new['out_dir']))
    assert files == sorted(os.listdir(res_old['out_dir'])) and len(files) > 100
    _same_outputs(res_new['out_dir'], res_old['out_dir'], files)


def test_joint_groups_are_additive(tmp_path):
    """With selection.joint_groups every other output equals the previous code's (which ignores the key) bit for
    bit; only the joint files are added."""
    old = _old_module(tmp_path, 'tsz_stack_pre_joint_add')
    cfg, n = union_setup(tmp_path, n=(500, 400, 300))
    _add_data_only(cfg, str(tmp_path), ['m0', 'm1', 'm2'], n[0])
    cfg['selection']['joint_groups'] = {'mass3': ['m0', 'm1', 'm2'], 'pair': ['mass', 'm2']}
    cfg_old = json.loads(json.dumps(cfg))
    cfg_old['paths']['output_dir'] = '{tsz_root}/stacks_old/{stack_tag}'
    res_new, res_old = ts.run(cfg), old.run(cfg_old)
    new, prev = set(os.listdir(res_new['out_dir'])), set(os.listdir(res_old['out_dir']))
    added = sorted(new - prev)
    # two groups x two data.differences pairs (union, random-cat) x two outlier labels
    assert prev <= new and len(added) == 8 and all('_joint-' in f for f in added)
    assert sorted(os.path.basename(v['npz']) for v in res_new['joint_groups'].values()) == added
    assert 'DESIY3' not in added[0] and f"CAT_data-rc-{UNION}_joint-mass3_none.npz" in added
    _same_outputs(res_new['out_dir'], res_old['out_dir'], sorted(prev))


##################################################################################
# The joint file against the per-selection files and a hand-coded reference

N_DATA, N_R1, N_R2 = 900, 700, 1100
N_PATCH, N_BOOT = 10, 50
FIELD_Y, FIELD_UK = 1e-5, 5.   # amplitude of the large-scale sky field (shared map noise), y and uK maps


def _field(ra, dec):
    return np.sin(2. * np.pi * ra / 40.) * np.cos(2. * np.pi * dec / 20.) + 0.5 * np.sin(2. * np.pi * ra / 13.)


def _positions(root, pos, n, seed, amp):
    """Catalogue and filtering of MAPS with the shared sky field at the positions, per-object noise and a few
    point-source rows."""
    truth = true_profiles()
    rng = np.random.default_rng(seed)
    cat = np.zeros((n, 24))
    cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n), rng.uniform(-10, 10, n), 0.5, 2e13
    f = _field(cat[:, 0], cat[:, 1])
    arrays = {}
    for k, m in enumerate(MAPS):
        y = m['unit'] == 'y'
        fmap = amp * truth[k] + (FIELD_Y if y else FIELD_UK) * (1. + 0.1 * k) * f[:, None] * np.linspace(1., .5, NRAP) \
            + (1e-6 if y else 0.5) * rng.normal(size=(n, NRAP))
        fmask = np.zeros((n, NRAP), np.float32)
        fmask[rng.choice(n, 4, replace=False), -1] = 2.
        arrays[m['tag']] = (fmap, fmask)
    return write_filtering(root, pos, cat, arrays), cat, arrays


def joint_setup(tmp_path):
    root = str(tmp_path)
    paths, cats, arrs = {}, {}, {}
    for pos, n, seed, amp in (('data', N_DATA, 1, 1.), ('random-s1', N_R1, 2, 0.), ('random-s2', N_R2, 3, 0.)):
        paths[pos], _, arrs[pos] = _positions(root, pos, n, seed, amp)
        c = ts.read_catalogue(paths[pos])          # positions as the run reads them (text round trip)
        cats[pos] = np.column_stack([c['ra'], c['dec']])
    cfg = make_config(tmp_path, paths, n_boot=N_BOOT)
    cfg['data'].update(positions=['data', UNION], unions={UNION: ['random-s1', 'random-s2']},
                       differences=[['data', UNION]], catalogue=dict(paths))
    cfg['selection'].update(outlier=['none'], multi_map=['per_map'], extra=[None], positions={}, differences=[])
    cfg['errors']['jackknife'].update(n_patch=N_PATCH)
    cfg['errors']['nproc'] = 1
    lab = _add_data_only(cfg, root, ['b0', 'b1', 'b2'], N_DATA)
    cfg['selection']['joint_groups'] = {'bins': ['b0', 'b1', 'b2'], 'outer': ['b2', 'b0']}
    return cfg, cats, arrs, lab


def _reference(cfg, cats, arrs, keeps, members):
    """Hand-coded leave-one-patch-out and bootstrap means (loops over patches and resamples)."""
    jk = cfg['errors']['jackknife']
    K = len(MAPS)
    ok_d = np.stack([np.abs(arrs['data'][m['tag']][1][:, -1]) < 1. for m in MAPS])      # (K, N)
    cat_r = np.concatenate([cats['random-s1'], cats['random-s2']])
    x_r = {m['tag']: np.concatenate([arrs['random-s1'][m['tag']][0], arrs['random-s2'][m['tag']][0]]) for m in MAPS}
    ok_r = np.stack([np.abs(np.concatenate([arrs['random-s1'][m['tag']][1][:, -1],
                                            arrs['random-s2'][m['tag']][1][:, -1]])) < 1. for m in MAPS])
    sets = {s: ok_d & keeps[s][None, :] for s in [None] + list(members)}
    idx = np.flatnonzero(np.any(np.stack(list(sets.values())), axis=(0, 1)))
    _, centres = ts.kmeans_patches(cats['data'][idx, 0], cats['data'][idx, 1], N_PATCH, seed=int(jk['seed']),
                                   n_iter=int(jk['n_iter']), n_sample=int(jk['n_sample']))
    lab_d = ts.kmeans_patches(cats['data'][:, 0], cats['data'][:, 1], N_PATCH, centres=centres)[0]
    lab_r = ts.kmeans_patches(cat_r[:, 0], cat_r[:, 1], N_PATCH, centres=centres)[0]

    def loo(x_by_map, masks, labels):
        out, nonempty = np.zeros((N_PATCH, K, NRAP)), np.zeros(N_PATCH, bool)
        for p in range(N_PATCH):
            for k, m in enumerate(MAPS):
                keep = masks[k] & (labels != p)
                out[p, k] = x_by_map[m['tag']][keep].sum(axis=0) / keep.sum()
                nonempty[p] |= np.any(masks[k] & (labels == p))
        return out, nonempty

    xd = {m['tag']: arrs['data'][m['tag']][0] for m in MAPS}
    loo_d = {s: loo(xd, sets[s], lab_d) for s in sets}
    loo_r = loo(x_r, ok_r, lab_r)
    ne = loo_r[1] | loo_d[None][1]
    for s in members:
        ne |= loo_d[s][1]
    samples = np.stack([loo_d[s][0][ne] - loo_r[0][ne] for s in members], axis=1)        # (P, S, K, n)
    flat = samples.reshape(len(samples), -1)
    mean = flat.mean(axis=0)
    cov = np.zeros((flat.shape[1],) * 2)
    for row in flat:
        cov += np.outer(row - mean, row - mean)
    cov *= (len(flat) - 1.) / len(flat)

    def boot(x_by_map, masks, u):
        """Means of each set (masks (J, K, N)) over resamples of the union u (sorted rows), tsz_stack's seeds."""
        out = np.zeros((N_BOOT, masks.shape[0], K, NRAP))
        seed = int(cfg['errors']['seed'])
        for b in range(N_BOOT):
            rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed, spawn_key=(b,))))
            c = np.bincount(rng.integers(0, len(u), size=len(u)), minlength=len(u))
            for j in range(masks.shape[0]):
                for k, m in enumerate(MAPS):
                    w = c * masks[j, k, u]
                    out[b, j, k] = (w[:, None] * x_by_map[m['tag']][u]).sum(axis=0) / w.sum()
        return out

    bd = boot(xd, np.stack([sets[s] for s in members]), idx)       # the run's data union: the full sample's
    br = boot(x_r, ok_r[None], np.flatnonzero(ok_r.any(axis=0)))[:, 0]
    Cr = np.cov(br.reshape(N_BOOT, -1), rowvar=False)
    cov_b = np.cov(bd.reshape(N_BOOT, -1), rowvar=False) + np.kron(np.ones((len(members),) * 2), Cr)
    return {'samples': samples, 'cov': cov, 'ids': np.flatnonzero(ne), 'centres': centres, 'cov_boot': cov_b,
            'random': loo_r[0][ne], 'full': loo_d[None][0][ne] - loo_r[0][ne]}


Y_MAPS = [k for k, m in enumerate(MAPS) if m['unit'] == 'y']


def cov_close(a, ref, tol, var_rows=None, var_cols=None):
    """Every entry of a within tol of ref, scaled by the square root of its own two variances (the diagonal of
    ref, or the diagonals of the two blocks a cross block couples): y entries (~1e-13) and micro-K ones (~1e-2)
    alike."""
    vr = np.abs(np.diag(ref)) if var_rows is None else np.abs(var_rows)
    vc = vr if var_cols is None else np.abs(var_cols)
    dev = np.abs(a - ref) / np.sqrt(np.outer(vr, vc))
    assert a.shape == ref.shape and np.max(dev) <= tol, np.max(dev)


def _mutate_yy_cross(cov, random_cov, S):
    """cov with the random term removed from the y-y sub-blocks of every cross-selection block."""
    q = len(MAPS) * NRAP
    out = cov.copy()
    for j in range(S):
        for l in range(S):
            if j == l:
                continue
            for k in Y_MAPS:
                for k2 in Y_MAPS:
                    r, c = j * q + k * NRAP, l * q + k2 * NRAP
                    out[r:r + NRAP, c:c + NRAP] -= random_cov[k * NRAP:(k + 1) * NRAP, k2 * NRAP:(k2 + 1) * NRAP]
    return out


def _close_per_map(a, ref, tol=1e-12):
    """Equal to tol of each map's largest |value| (the (..., K, n) arrays mix y and uK units; random-corrected
    values near zero carry the rounding of their terms)."""
    assert a.shape == ref.shape
    for k in range(ref.shape[-2]):
        scale = np.max(np.abs(ref[..., k, :]))
        assert np.max(np.abs(a[..., k, :] - ref[..., k, :])) <= tol * scale, k


def test_joint_group_against_per_selection_files_and_a_hand_coded_reference(tmp_path):
    cfg, cats, arrs, lab = joint_setup(tmp_path)
    res = ts.run(cfg)
    assert res['missing'] == []
    keeps = {None: np.ones(N_DATA, bool), **{f'b{i}': lab == i for i in range(3)}}
    for g, members in cfg['selection']['joint_groups'].items():
        out = res['joint_groups'][('CAT', 'data', UNION, g, 'none')]
        with np.load(out['npz']) as f:
            a = {k: f[k] for k in f.files}
        meta = json.loads(str(a['meta']))
        S, K = len(members), len(MAPS)
        assert a['profile'].shape == (S, K, NRAP) and list(a['selections']) == members
        assert a['jk_samples'].shape == (len(a['jk_patch_ids']), S, K, NRAP) and a['cov_jk'].shape == (S * K * NRAP,) * 2
        assert meta['check']['max_dev'] <= ts.JOINT_RTOL and meta['group'] == g and meta['n_patch'] == N_PATCH
        # per-selection files of the same run: profiles exact, diagonal blocks to rounding
        q = K * NRAP
        for j, s in enumerate(members):
            with np.load(res['rc_differences'][('CAT', 'data', UNION, None, s, 'none')]['npz']) as f:
                assert np.array_equal(f['profile_b'], a['profile'][j])
                assert np.array_equal(f['profile_a'], a['full_profile'])
                cov_close(a['cov_jk'][j * q:(j + 1) * q, j * q:(j + 1) * q], f['cov_jk_joint'][q:, q:], 1e-12)
                cov_close(a['cov_boot'][j * q:(j + 1) * q, j * q:(j + 1) * q], f['cov_boot_joint'][q:, q:], 1e-12)
                cb = f['cov_boot_joint']   # the members' cross block with the full sample
                cov_close(a['full_cov_boot_cross'][j * q:(j + 1) * q], cb[q:, :q], 1e-12, np.diag(cb)[q:], np.diag(cb)[:q])
            with np.load(res['outputs'][('CAT', 'data', s, 'none')]['npz']) as f:
                assert np.array_equal(f['counts'], a['counts'][j])
        with np.load(res['differences'][('CAT', 'data', UNION, None, 'none')]['npz']) as f:
            assert np.array_equal(f['profile'], a['full_profile'])
        # the hand-coded reference
        ref = _reference(cfg, cats, arrs, keeps, members)
        assert np.array_equal(ref['ids'], a['jk_patch_ids']) and np.allclose(ref['centres'], a['jk_centres'], rtol=0, atol=0)
        _close_per_map(a['jk_samples'], ref['samples'])
        cov_close(a['cov_jk'], ref['cov'], 1e-10)
        cov_close(a['cov_boot'], ref['cov_boot'], 1e-9)
        # the mutation of the review: the random term removed from the y-y sub-blocks of the cross-selection blocks
        # fails, for the bootstrap and the jackknife (a tolerance on the largest diagonal would let it through)
        for key, rkey, rcov in (('cov_boot', 'random_cov_boot', ref['cov_boot']), ('cov_jk', 'random_cov_jk', ref['cov'])):
            mut = _mutate_yy_cross(a[key], a[rkey], S)
            assert np.max(np.abs(mut - rcov)) < 1e-9 * np.max(np.diag(rcov))
            with pytest.raises(AssertionError):
                cov_close(mut, rcov, 1e-9)
        # the planted common terms: positive cross-covariance between selections, the shared field dominating
        d = np.sqrt(np.diag(a['cov_jk']))
        corr = a['cov_jk'] / np.outer(d, d)
        cross = [corr[i * q + e, j * q + e] for i in range(S) for j in range(S) if i < j for e in range(q)]
        assert np.median(cross) > 0.5 and np.mean(np.array(cross) > 0) > 0.9
        # the common random term, saved apart: its samples make the members' data-only samples
        _close_per_map(a['random_jk_samples'], ref['random'])
        _close_per_map(a['full_jk_samples'], ref['full'])
        assert np.array_equal(a['profile'], a['profile_data'] - a['random_profile'][None])
        assert np.all(np.diag(a['random_cov_boot']) > 0) and np.all(np.diag(a['random_cov_jk']) > 0)


def test_joint_group_refusals(tmp_path, capsys):
    cfg, cats, arrs, lab = joint_setup(tmp_path)
    res = ts.run(cfg, dry_run=True)
    assert 'joint_groups CAT / data / random-s1+s2 / bins / none (b0, b1, b2)' in capsys.readouterr().out
    assert len(res['joint_groups']) == 2

    def bad(change, match, where='resolve'):
        c = json.loads(json.dumps(cfg))
        change(c)
        with pytest.raises(ValueError, match=match):
            ts.resolve(c) if where == 'resolve' else ts.run(c)

    bad(lambda c: c['selection'].update(joint_groups={'a/b': ['b0', 'b1']}), 'not file-name safe')
    bad(lambda c: c['selection'].update(joint_groups={'g': ['b0']}), 'two or more distinct')
    bad(lambda c: c['selection'].update(joint_groups={'g': ['b0', 'b0']}), 'two or more distinct')
    bad(lambda c: c['selection'].update(joint_groups={'g': ['b0', 'bx']}), "'bx' is not a selection")
    bad(lambda c: c['selection'].update(joint_groups={'g': ['b0', None]}), 'None is not a selection')
    bad(lambda c: c['selection'].update(differences=[[None, 'b0'], [None, 'b2']]), r'\[null, b1\] is not in')
    # a member at both ends (not random-corrected): no pair qualifies
    bad(lambda c: c['selection']['positions'].pop('b1'), 'no data.differences pair')
    bad(lambda c: c['errors']['jackknife'].update(enabled=False), 'needs errors.jackknife', where='run')
    bad(lambda c: c['errors']['jackknife'].update(method='healpix', nside=2), 'k-means', where='run')


def test_joint_group_arrays_and_check_refuse_mismatches(tmp_path):
    rng = np.random.default_rng(0)
    K, n, B, P = 2, 3, 30, 6

    def tup(ne=None):
        return (rng.normal(size=(K, n)), rng.normal(size=(B, K, n)), rng.normal(size=(P, K, n)),
                np.ones(P, bool) if ne is None else ne)

    data = {'a': tup(), 'b': tup()}
    arr = ts.joint_group_arrays(['a', 'b'], data, tup(), tup())
    assert arr['jk_samples'].shape == (P, 2, K, n) and arr['cov_boot'].shape == (2 * K * n,) * 2
    np.testing.assert_array_equal(arr['profile'][1], data['b'][0] - arr['random_profile'])
    # a patch non-empty in a member only (empty in the full sample and the randoms): refused
    ne = np.ones(P, bool)
    ne[2] = False
    with pytest.raises(ValueError, match='non-empty jackknife patches of a differ'):
        ts.joint_group_arrays(['a', 'b'], {'a': tup(ne), 'b': tup()}, tup(ne), tup(ne))
    # the check against per-selection files: a changed profile or covariance is refused
    cfg, cats, arrs, lab = joint_setup(tmp_path)
    res = ts.run(cfg)
    members = cfg['selection']['joint_groups']['bins']
    with np.load(res['joint_groups'][('CAT', 'data', UNION, 'bins', 'none')]['npz']) as f:
        a = {k: f[k] for k in f.files if k != 'meta'}
    rc = {s: res['rc_differences'][('CAT', 'data', UNION, None, s, 'none')]['npz'] for s in members}
    diff = res['differences'][('CAT', 'data', UNION, None, 'none')]['npz']
    boot = {'members': {s: res['outputs'][('CAT', 'data', s, 'none')]['npz'] for s in members},
            'random': res['outputs'][('CAT', UNION, None, 'none')]['npz']}
    chk = ts.check_joint_group(a, members, rc, diff, boot_files=boot)
    assert chk['max_dev'] <= ts.JOINT_RTOL and 'cov_boot_from_samples' in chk['group']
    # the mutation of the review (random term removed from the y-y sub-blocks of the cross-selection blocks)
    for key, rkey in (('cov_boot', 'random_cov_boot'), ('cov_jk', 'random_cov_jk')):
        b = dict(a)
        b[key] = _mutate_yy_cross(a[key], a[rkey], len(members))
        with pytest.raises(ValueError, match='does not reproduce'):
            ts.check_joint_group(b, members, rc, diff, boot_files=boot)
    for key, change in (('profile', lambda x: x + 1e-20), ('cov_jk', lambda x: x * (1 + 1e-6)),
                        ('cov_boot', lambda x: x * (1 + 1e-6)), ('full_profile', lambda x: x * (1 + 1e-15)),
                        ('full_cov_boot_cross', lambda x: x * (1 + 1e-6)), ('full_cov_boot', lambda x: x * (1 + 1e-6)),
                        ('jk_samples', lambda x: x * (1 + 1e-6)), ('full_jk_samples', lambda x: x * (1 + 1e-6))):
        b = dict(a)
        b[key] = change(a[key].copy())
        with pytest.raises(ValueError, match='does not reproduce'):
            ts.check_joint_group(b, members, rc, diff, boot_files=boot)
    # a y-only change of the member-full cross block (scaled per entry, so not hidden by the micro-K entries)
    b = dict(a)
    b['full_cov_boot_cross'] = a['full_cov_boot_cross'].copy()
    for k in Y_MAPS:
        b['full_cov_boot_cross'][k * NRAP:(k + 1) * NRAP, k * NRAP:(k + 1) * NRAP] *= 1.001
    with pytest.raises(ValueError, match='does not reproduce'):
        ts.check_joint_group(b, members, rc, diff)


def test_member_with_empty_patches(tmp_path):
    """A sky-confined member: the group's patches (non-empty in the full sample) include patches where it has no
    object; its samples there carry its full data value, the meta lists it, the run's check against its
    random-corrected file passes, and its own-patch jackknife (data-positions output) uses fewer patches."""
    cfg, cats, arrs, lab = joint_setup(tmp_path)
    corner = cats['data'][:, 0] < 8.
    write_selection(str(tmp_path), 'data', 'corner', corner, cfg['data']['catalogue']['data'])
    sel = cfg['selection']
    sel['extra'].append('corner')
    sel['positions']['corner'] = ['data']
    sel['differences'].append([None, 'corner'])
    sel['joint_groups'] = {'cg': ['b0', 'corner']}
    res = ts.run(cfg)
    with np.load(res['joint_groups'][('CAT', 'data', UNION, 'cg', 'none')]['npz']) as f:
        a = {k: f[k] for k in f.files}
    meta = json.loads(str(a['meta']))
    n_empty = meta['members_empty_patches']
    assert n_empty['b0'] == 0 and 0 < n_empty['corner'] < N_PATCH and len(a['jk_patch_ids']) == N_PATCH
    with np.load(res['outputs'][('CAT', 'data', 'corner', 'none')]['npz']) as f:
        assert json.loads(str(f['meta']))['n_patch'] == N_PATCH - n_empty['corner']
    data_rows = a['jk_samples'][:, 1] + a['random_jk_samples']           # the member's data leave-one-out values
    at_full = [p for p in range(N_PATCH) if np.allclose(data_rows[p], a['profile_data'][1], rtol=1e-12, atol=0)]
    assert len(at_full) == n_empty['corner']
    assert meta['check']['per_selection']['corner']['profiles_identical']


##################################################################################
# Existing and new configs

def test_resolve_of_existing_configs_unchanged(tmp_path):
    """Every existing stack config (stack_*, hole_stack_*) resolves exactly as with PRE_JOINT_COMMIT's code."""
    old = _old_module(tmp_path, 'tsz_stack_pre_joint_resolve')
    n = 0
    for fn in sorted(os.listdir(CFG_DIR)):
        if not ((fn.startswith('stack_') or fn.startswith('hole_stack_')) and fn.endswith('.yaml')):
            continue
        with open(os.path.join(CFG_DIR, fn)) as f:
            cfg = yaml.safe_load(f)
        if 'data' not in cfg or 'positions' not in cfg['data']:
            continue
        assert ts.resolve(cfg) == old.resolve(cfg), fn
        n += 1
    assert n >= 40


SAMPLES = ['LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS']
FILTER_SOURCES = {'v2': 'stack_more_randoms_{s}.yaml', 'hole1.96': 'hole_stack_{s}_1.96.yaml',
                  'hole2.59': 'hole_stack_{s}_2.59.yaml'}
MAPS5 = ['nilc-fid', 'nilc-cib_b1.6_T24.0', 'sf-actplanck-night-f090-srcfree-coadd-cb1.6-t8400-11400',
         'sf-actplanck-night-f150-srcfree-coadd-cb1.6-t8400-11400', 'sf-actplanck-night-f220-srcfree-coadd-cb1.6-t8400-11400']
PCT = ['mstar-pct0-20', 'mstar-pct20-40', 'mstar-pct40-60', 'mstar-pct60-80', 'mstar-pct80-90', 'mstar-pct90-100']


def _load(fn):
    with open(os.path.join(CFG_DIR, fn)) as f:
        return yaml.safe_load(f)


def test_massdiff_stack_configs():
    """The 15 mass-differential configs keep their source config's catalogues, unions, maps (the five), outlier and
    SED keys, stack every group member at the data end only with [null, member], use 200 patches and a new stack
    tag, and resolve to one joint file per group."""
    existing_tags = {_load(fn).get('stack_tag') for fn in os.listdir(CFG_DIR)
                     if fn.endswith('.yaml') and not fn.startswith('massdiff_')}
    tags = set()
    for s in SAMPLES:
        for ftag, src in FILTER_SOURCES.items():
            c, ref = _load(f'massdiff_stack_{s}_{ftag}.yaml'), _load(src.format(s=s))
            assert c['stack_tag'] not in existing_tags and c['stack_tag'] not in tags
            tags.add(c['stack_tag'])
            assert c['stack_tag'] == f"massdiff_{s}_{ref['data']['filterType']}"
            assert c['paths']['summary_dir'] == '{tsz_root}/massdiff/tsz/{stack_tag}'
            for k in ('filterType', 'mask_tag', 'field', 'filter_cut', 'cat_names', 'catalogue', 'catalogue_columns'):
                assert c['data'][k] == ref['data'][k], (s, ftag, k)
            assert c['data']['positions'] == ['data', 'random-s1+s2'] and c['data']['differences'] == [['data', 'random-s1+s2']]
            assert c['data']['unions'] == ref['data']['unions'] and c['sed'] == ref['sed']
            assert [m['tag'] for m in c['maps']] == MAPS5 and all(m in ref['maps'] for m in c['maps'])
            for k in ('mvir_range', 'z_range', 'outlier', 'multi_map', 'drop_nonfinite'):
                assert c['selection'][k] == ref['selection'][k]
            assert c['errors']['jackknife']['n_patch'] == 200 and c['errors']['n_boot'] == 10000
            assert {k: v for k, v in c['errors'].items() if k != 'jackknife'} == \
                {k: v for k, v in ref['errors'].items() if k != 'jackknife'}
            groups = c['selection']['joint_groups']
            assert groups['mstar_pct'] == PCT and groups['mstar_thirds'] == [f'mstar-bin{i}of3' for i in range(3)]
            lrg = s.startswith('LRG')
            assert len(groups) == (7 if lrg else 2)
            assert not any('w3w1' in x and 'of4' in x for g in groups.values() for x in g)   # no W3/W1 quartiles
            assert all('-m40-' in x for g in groups.values() for x in g if x.startswith('dust'))
            members = [x for g in groups.values() for x in g]
            assert c['selection']['extra'] == [None] + members
            assert ('nulling' in c) == (ftag == 'v2')
            res = ts.resolve(c)
            assert len(res['joint_groups']) == len(groups)
            assert all(os.path.basename(v['npz']).startswith(f"DESIY3_{s}_data-rc-random-s1+s2_joint-")
                       for v in res['joint_groups'].values())


def test_massdiff_ksz_configs():
    for kind in ('LRG', 'BGS'):
        c, ref = _load(f'massdiff_ksz_{kind}.yaml'), _load(f'hole_ksz_{kind}.yaml')
        tsz = _load(f"massdiff_stack_{'LRG_z1' if kind == 'LRG' else 'BGS'}_v2.yaml")
        assert c['selections'] == tsz['selection']['extra'][1:]
        assert c['output']['dir'] == '{tsz_root}/massdiff/ksz' and c['jackknife']['n_patch'] == 200
        for k in ('filtering', 'filter_sources', 'production', 'samples', 'seed', 'n_boot', 'n_vshuffle', 'conversion',
                  'selection_template', 'common_mask', 'outer_r_min', 'outer_n_bins'):
            assert c[k] == ref[k], (kind, k)
        assert c['filters'] == (ref['filters'] if kind == 'LRG' else ['DSigma_lensing'])
