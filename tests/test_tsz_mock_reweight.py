"""Tests of desi/spec_Y3/tsz_mock_reweight.py (the mock-sample reweighting machinery): the weighted-percentile bin rule
against a direct transcription of SimulationStacker hole_restack.group_positions for 0/1 weights (random sizes, ties,
repeated proxies, half-integer cuts) and against an independent brute-force version for general weights, the forward
model's weighted means against brute force and against a transcription of the summary's arithmetic, the NaN handling
inside the holes, the chi^2 and Hartlap factor against a hand-computed case, the fixture family's closure on a tiny
synthetic pool, the refusal to overwrite, and the loader's mismatch errors.

Synthetic pools in pytest tmp_path only (no scratch access). Run in rhliu_tSZ from the repository root:
    OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_tsz_mock_reweight.py -q
"""
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(__file__)
SPEC = os.path.join(HERE, '..', 'desi', 'spec_Y3')
sys.path.insert(0, SPEC)
import tsz_mock_reweight as MR  # noqa: E402

FILTERS = [{'name': 'v2', 'filter_type': 'DSigma_lensing'},
           {'name': 'hole2', 'filter_type': 'DSigma_lensing_hole', 'hole_edge_index': 2},
           {'name': 'hole3', 'filter_type': 'DSigma_lensing_hole', 'hole_edge_index': 3}]
R_GRID = np.array([1.0, 1.625, 2.25, 2.875, 3.5, 4.125, 4.75, 5.375, 6.0])
PCT = [0, 20, 40, 60, 80, 90, 100]


##################################################################################
# References

def group_positions_ref(proxy, percentiles):
    """The percentile bins of hole_restack.group_positions, transcribed (stable ascending order cut at
    round(p / 100 N))."""
    n = len(proxy)
    order = np.argsort(proxy, kind='stable')
    cuts = [int(round(p / 100.0 * n)) for p in percentiles]
    return [order[a:b] for a, b in zip(cuts[:-1], cuts[1:])]


def brute_groups(proxy, w, percentiles):
    """The documented rule written out with Python loops: boundaries B_k over the positive-weight galaxies in stable
    order, the nearest B_k to p W / 100, ties to the even k."""
    order = sorted(range(len(proxy)), key=lambda i: proxy[i])    # Python's sort is stable
    posg = [i for i in order if w[i] > 0]
    B = [0.]
    for i in posg:
        B.append(B[-1] + float(w[i]))
    W = B[-1]
    ks = []
    for p in percentiles:
        t = float(p) / 100.0 * W
        best = None
        for k, b in enumerate(B):
            d = abs(b - t)
            if best is None or d < best[0] or (d == best[0] and k % 2 == 0 and best[1] % 2 == 1):
                best = (d, k)
        ks.append(best[1])
    return [np.array(posg[a:b], dtype=np.int64) for a, b in zip(ks[:-1], ks[1:])]


##################################################################################
# Synthetic pool

def make_pool_files(tmp_path, n=600, seed=0, mutate=None, meta_mutate=None):
    """A per-galaxy file and sidecar in the layout of hole_restack.py --assemble: y, tau NaN inside each hole."""
    rng = np.random.default_rng(seed)
    nr = len(R_GRID)
    host = 10 ** rng.uniform(12., 14.8, n)
    is_c = rng.random(n) < 0.7
    mstar = 10 ** np.round(rng.uniform(10.5, 11.8, n), 1)        # quantised: many ties
    mstar[:3] = 0.
    shape = R_GRID ** -1.
    y = (host[:, None, None] / 1e14) * shape[None, None, :] * rng.uniform(0.5, 1.5, (n, 3, nr)) * 1e-7
    tau = (host[:, None, None] / 1e14) ** 0.6 * shape[None, None, :] * rng.uniform(0.5, 1.5, (n, 3, nr)) * 1e-4
    valid = MR.valid_bins(FILTERS, nr)
    for j in range(3):
        y[:, j, ~valid[j]] = np.nan
        tau[:, j, ~valid[j]] = np.nan
    ds = (host[:, None] / 1e13) ** 0.7 * R_GRID[None] ** -0.8 * rng.uniform(0.7, 1.3, (n, nr)) * 3.
    with np.errstate(divide='ignore'):
        lm = np.log10(mstar)
    arrays = {'subhalo': np.arange(n), 'pos': rng.uniform(0, 1e5, (n, 3)), 'mstar': mstar, 'is_central': is_c,
              'host_row': np.arange(n), 'host_fof': host * 1.3 * 0.68, 'host_m200c': host * 0.68,
              'host_m500c': host * 0.68 * 0.7, 'host_m500c_msun': host, 'y': y.astype(np.float32),
              'tau': tau.astype(np.float32), 'ds': ds.astype(np.float32), 'R_arcmin': R_GRID,
              'filters': np.array([f['name'] for f in FILTERS]),
              'r_hole_arcmin': np.array([np.nan, 1.95556683, 2.58876348])}
    variants = {}
    ma = rng.choice(n, 300, replace=False)
    mb = rng.choice(n, 250, replace=False)
    mc = rng.choice(n, 100, replace=False)
    for name, m, w, valid_bins in (('a', ma, np.ones(300), True), ('b', mb, rng.uniform(0.2, 3., 250), True),
                                   ('c', mc, np.ones(100), False)):
        arrays[f'member__{name}'] = m
        arrays[f'weight__{name}'] = w
        arrays[f'proxy__{name}'] = lm[m]
        variants[name] = {'mass_bins_valid': valid_bins, 'n_select': len(m), 'n_stacked': len(m), 'capped': False,
                          'weighted': name == 'b', 'status': 'ok', 'sample': 'LRG_z1'}
    arrays['variants'] = np.array(list(variants))
    meta = {'target': 'LRG_z1', 'sim_label': 'SIM', 'n_union': n, 'n': n, 'variants': variants,
            'lbox_kpch': 100000.0,
            'columns': {'y, tau': '(N, filter, R)', 'ds': '(N, R)', 'member__<v>': 'positions into the union'}}
    if mutate:
        mutate(arrays)
    if meta_mutate:
        meta_mutate(meta)
    d = tmp_path / 'LRG_z1'
    d.mkdir(parents=True, exist_ok=True)
    p = d / 'SIM.npz'
    np.savez(p, **arrays)
    with open(d / 'SIM.json', 'w') as f:
        json.dump(meta, f)
    return str(p)


@pytest.fixture
def pool(tmp_path):
    return MR.load_pool(make_pool_files(tmp_path), FILTERS, 2.875)


##################################################################################
# The bin rule

@pytest.mark.parametrize('seed', range(40))
def test_bin_rule_equals_group_positions_for_unit_weights(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(1, 400))
    kind = seed % 4
    if kind == 0:
        proxy = rng.normal(size=n)
    elif kind == 1:
        proxy = rng.integers(0, 5, n).astype(float)             # heavy ties
    elif kind == 2:
        proxy = np.full(n, 11.2)                                 # all tied
    else:
        proxy = np.round(rng.uniform(10, 12, n), 1)
        proxy[: max(1, n // 10)] = -np.inf                       # M* = 0
    pcts = PCT if seed % 2 == 0 else [0, 10, 25, 50, 75, 90, 100]
    got = MR.weighted_percentile_groups(proxy, np.ones(n), pcts)
    ref = group_positions_ref(proxy, pcts)
    assert len(got) == len(ref)
    for g, r in zip(got, ref):
        np.testing.assert_array_equal(g, r)


@pytest.mark.parametrize('n,pcts,cuts', [
    (5, [0, 90, 100], [0, 4, 5]),          # 4.5 -> 4 (half to even)
    (15, [0, 90, 100], [0, 14, 15]),       # 13.5 -> 14
    (25, [0, 90, 100], [0, 22, 25]),       # 22.5 -> 22
    (2, [0, 25, 50, 75, 100], [0, 0, 1, 2, 2]),   # 0.5 -> 0, 1.5 -> 2
    (6, [0, 25, 50, 75, 100], [0, 2, 3, 4, 6]),   # 1.5 -> 2, 4.5 -> 4
])
def test_half_integer_cuts(n, pcts, cuts):
    assert [int(round(p / 100.0 * n)) for p in pcts] == cuts          # the summary's own arithmetic
    ks = MR.percentile_boundaries(np.arange(1, n + 1, dtype=float), pcts)
    assert ks.tolist() == cuts
    got = MR.weighted_percentile_groups(np.zeros(n), np.ones(n), pcts)  # all tied: input order
    assert [len(g) for g in got] == list(np.diff(cuts))


@pytest.mark.parametrize('seed', range(20))
def test_bin_rule_with_zero_weights_is_the_rule_on_the_members(seed):
    rng = np.random.default_rng(100 + seed)
    n = int(rng.integers(5, 300))
    proxy = rng.integers(0, 8, n).astype(float)
    w = (rng.random(n) < 0.5).astype(float)
    if w.sum() == 0:
        w[0] = 1.
    pos = np.flatnonzero(w > 0)
    got = MR.weighted_percentile_groups(proxy, w, PCT)
    ref = [pos[g] for g in group_positions_ref(proxy[pos], PCT)]
    for g, r in zip(got, ref):
        np.testing.assert_array_equal(g, r)


@pytest.mark.parametrize('seed', range(20))
def test_bin_rule_general_weights_against_brute_force(seed):
    rng = np.random.default_rng(200 + seed)
    n = int(rng.integers(1, 120))
    proxy = rng.integers(0, 10, n).astype(float)
    w = rng.uniform(0., 3., n) * (rng.random(n) < 0.8)
    if w.sum() == 0:
        w[0] = 1.
    got = MR.weighted_percentile_groups(proxy, w, PCT)
    ref = brute_groups(proxy, w, PCT)
    for g, r in zip(got, ref):
        np.testing.assert_array_equal(g, r)
    # a common rescaling by a power of two leaves the bins unchanged (exact)
    for g, r in zip(MR.weighted_percentile_groups(proxy, 4. * w, PCT), got):
        np.testing.assert_array_equal(g, r)


def test_bin_rule_heavy_galaxy_tie_to_even():
    # B = 0, 1, 11, 12; the median t = 6 is 5 from B_1 and from B_2: the even index (2) wins
    got = MR.weighted_percentile_groups(np.array([1., 2., 3.]), np.array([1., 10., 1.]), [0, 50, 100])
    assert [g.tolist() for g in got] == [[0, 1], [2]]


def test_zero_weight_member_differs_from_group_positions():
    """Documented difference: group_positions cuts over ALL members of a variant, zero-weight ones included; this rule
    drops zero-weight galaxies before cutting (weight 0 means 'not a member', the union path). No stored variant has
    a zero weight (check 1 compares n)."""
    proxy, w = np.array([1., 2., 3., 4.]), np.array([1., 0., 1., 1.])
    assert [g.tolist() for g in MR.weighted_percentile_groups(proxy, w, [0, 50, 100])] == [[0, 2], [3]]
    assert [g.tolist() for g in group_positions_ref(proxy, [0, 50, 100])] == [[0, 1], [2, 3]]


def test_bin_rule_rejects_bad_input():
    with pytest.raises(ValueError):
        MR.weighted_percentile_slices(np.array([1., -1.]), PCT)
    with pytest.raises(ValueError):
        MR.weighted_percentile_slices(np.array([1., np.nan]), PCT)
    with pytest.raises(ValueError):
        MR.check_percentiles([0, 50, 40, 100])


def test_random_tie_order_is_reproducible_and_breaks_ties():
    proxy = np.repeat([1., 2.], 50)
    o1 = MR.stable_order(proxy, 'random', 7)
    o2 = MR.stable_order(proxy, 'random', 7)
    np.testing.assert_array_equal(o1, o2)
    assert np.all(np.diff(proxy[o1]) >= 0)
    assert not np.array_equal(o1, MR.stable_order(proxy, 'input'))


##################################################################################
# Forward model

def brute_forward(pool, idx, proxy, w, pcts, thresholds=(13.5, 14.0, 14.3)):
    """Weighted means written out per group with explicit loops over the groups (brute_groups for membership)."""
    groups = [np.arange(len(idx))[w > 0]] + brute_groups(proxy, w, pcts)
    y = pool['y'][idx].astype(float)
    tau = pool['tau'][idx].astype(float)
    ds = pool['ds'][idx].astype(float)
    host = pool['host_m500c_msun'][idx]
    out = {k: [] for k in ('y', 'tau', 'ds', 'y_sum', 'tau_sum', 'ds_sum', 'n', 'sw', 'neff', 'sat', 'gt', 'mlh')}
    for g in groups:
        wg = w[g]
        W = wg.sum()
        out['n'].append(len(g))
        out['sw'].append(W)
        out['neff'].append(W ** 2 / (wg ** 2).sum())
        out['y'].append(np.einsum('i,ijk->jk', wg, y[g]) / W)
        out['tau'].append(np.einsum('i,ijk->jk', wg, tau[g]) / W)
        out['ds'].append(wg @ ds[g] / W)
        out['y_sum'].append(np.einsum('i,ij->j', wg, y[g][:, :, pool.rmask].sum(axis=2)) / W)
        out['tau_sum'].append(np.einsum('i,ij->j', wg, tau[g][:, :, pool.rmask].sum(axis=2)) / W)
        out['ds_sum'].append(wg @ ds[g][:, pool.rmask].sum(axis=1) / W)
        out['sat'].append(wg @ (~pool['is_central'][idx][g]) / W)
        out['gt'].append([wg @ (host[g] > 10 ** t) / W for t in thresholds])
        hp = host[g] > 0
        out['mlh'].append((wg * hp) @ np.log10(np.where(hp, host[g], 1.)) / (wg @ hp))
    return {k: np.array(v) for k, v in out.items()}


@pytest.mark.parametrize('weights', ['unit', 'general'])
def test_forward_model_against_brute_force(pool, weights):
    rng = np.random.default_rng(3)
    proxy = MR.union_proxy(pool)
    w = np.ones(pool.n) if weights == 'unit' else rng.uniform(0., 2., pool.n) * (rng.random(pool.n) < 0.7)
    out = MR.ForwardModel(pool, percentiles=PCT)(w)
    ref = brute_forward(pool, np.arange(pool.n), proxy, w, PCT)
    for q in ('y', 'tau', 'ds', 'y_sum', 'tau_sum', 'ds_sum'):
        np.testing.assert_allclose(out[q], ref[q], rtol=1e-12, atol=0)      # NaN positions must agree too
    np.testing.assert_array_equal(out['n'], ref['n'])
    np.testing.assert_allclose(out['sum_weights'], ref['sw'], rtol=1e-13)
    np.testing.assert_allclose(out['n_eff'], ref['neff'], rtol=1e-12)
    np.testing.assert_allclose(out['satellite_fraction'], ref['sat'], rtol=1e-12)
    np.testing.assert_allclose(out['frac_host_gt'], ref['gt'], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(out['mean_log10_host'], ref['mlh'], rtol=1e-12)
    np.testing.assert_allclose(out['number_density'], ref['sw'] / 100. ** 3, rtol=1e-13)
    assert out['groups'] == ['full', 'pct0-20', 'pct20-40', 'pct40-60', 'pct60-80', 'pct80-90', 'pct90-100']


def test_members_path_reproduces_summary_arithmetic(pool):
    """The summary: rows (float32 -> float64, sums per galaxy) of the variant's members, groups from group_positions
    of its proxy in selection order, point = rows[:, g] @ w[g] / w[g].sum()."""
    v = pool.variants['a']
    out = MR.ForwardModel(pool, v.members, v.proxy, percentiles=PCT)(v.weights)
    groups = [np.arange(len(v.members))] + group_positions_ref(v.proxy, PCT)
    ds = pool['ds'][v.members].astype(np.float64)
    ysum = pool['y'][v.members][:, 1][:, pool.rmask].astype(np.float64).sum(axis=1)
    for ig, g in enumerate(groups):
        np.testing.assert_allclose(out['ds'][ig], ds[g].T @ v.weights[g] / v.weights[g].sum(), rtol=1e-13)
        np.testing.assert_allclose(out['y_sum'][ig, 1], ysum[g] @ v.weights[g] / v.weights[g].sum(), rtol=1e-13)
        assert out['n'][ig] == len(g)


def test_union_path_equals_members_path_without_ties(pool):
    """With distinct proxies the union path (union order) and the members path give the same bins."""
    v = pool.variants['b']
    proxy = np.arange(pool.n, dtype=float)[::-1].copy()
    a = MR.ForwardModel(pool, v.members, proxy[v.members], percentiles=PCT)(v.weights)
    w = MR.union_weights(pool, 'b')
    b = MR.ForwardModel(pool, proxy=proxy, percentiles=PCT)(w)
    for q in ('y_sum', 'tau_sum', 'ds_sum', 'sum_weights', 'n'):
        np.testing.assert_allclose(a[q], b[q], rtol=1e-12)


def test_scale_invariance_of_the_forward_model(pool):
    w = MR.union_weights(pool, 'b')
    fm = MR.ForwardModel(pool, percentiles=PCT, quantities=('sums',))
    a, b = fm(w), fm(8. * w)
    for q in ('y_sum', 'tau_sum', 'ds_sum'):
        np.testing.assert_allclose(a[q], b[q], rtol=1e-13)


def test_hole_nan_handling(pool, tmp_path):
    out = MR.ForwardModel(pool, percentiles=PCT)(np.ones(pool.n))
    valid = MR.valid_bins(FILTERS, len(R_GRID))
    for q in ('y', 'tau'):
        assert np.all(np.isnan(out[q][:, ~valid]))
        assert np.all(np.isfinite(out[q][:, valid]))
        # the sums over R0 >= r_min are finite and equal the sum of the per-bin means
        np.testing.assert_allclose(out[f'{q}_sum'], out[q][:, :, pool.rmask].sum(axis=2), rtol=1e-12)
    assert np.all(np.isfinite(out['ds_sum']))
    # a zero weight on a galaxy must not let anything leak (bins inside the hole are stored as 0 in the rows)
    w = np.ones(pool.n)
    w[:10] = 0.
    assert np.all(np.isfinite(MR.ForwardModel(pool, percentiles=PCT)(w)['y_sum']))
    # summed bins inside a hole: refused (r_min 2.25 takes bin 2, inside the 2.59' hole)
    with pytest.raises(ValueError, match='inside the hole'):
        MR.load_pool(pool.path, FILTERS, 2.25)


def test_zero_weight_nonpositive_host_does_not_poison_means(tmp_path):
    def zero_host(a):
        a['host_m500c_msun'][7] = 0.
    p = MR.load_pool(make_pool_files(tmp_path, mutate=zero_host), FILTERS, 2.875)
    w = np.ones(p.n)
    w[7] = 0.
    out = MR.ForwardModel(p, percentiles=PCT)(w)
    assert np.all(np.isfinite(out['mean_log10_host'])) and np.all(out['host_positive_fraction'] == 1.)
    w[7] = 1.
    out = MR.ForwardModel(p, percentiles=PCT)(w)            # a member with host mass 0: excluded from the mean
    assert np.isfinite(out['mean_log10_host'][0]) and out['host_positive_fraction'][0] < 1.


def test_empty_group_is_nan(pool):
    w = np.zeros(pool.n)
    w[5] = 1.
    out = MR.ForwardModel(pool, percentiles=PCT)(w)
    assert out['n'][0] == 1 and np.isfinite(out['ds_sum'][0])
    assert np.sum(out['n'][1:]) == 1
    assert np.sum(np.isnan(out['ds_sum'][1:])) == 5


##################################################################################
# Lensing

def test_chi2_and_hartlap_hand_computed():
    C = np.array([[4., 1., 0.], [1., 9., 2.], [0., 2., 16.]])
    x = np.array([1., 2., 3.])
    h, kc, ref = MR.lensing_refusal(C, 20, 1e5)
    assert h == pytest.approx(15. / 19., rel=1e-15) and ref == ''
    assert kc == pytest.approx(np.linalg.cond(C))
    d = MR.LensingData('S', 'sum6', x, C, 20, h, kc, ref, ['a', 'b', 'c'], [], R_GRID[3:6], ['a', 'b', 'c'])
    lik = MR.LensingLikelihood(d)
    m = np.array([0.5, 2.5, 2.])
    r = x - m
    hand = (15. / 19.) * float(r @ np.linalg.inv(C) @ r)
    assert lik.chi2(m) == pytest.approx(hand, rel=1e-13)
    E = np.diag([1., 0.5, 2.])
    assert lik.chi2(m, E) == pytest.approx(float(r @ np.linalg.inv(C * 19. / 15. + E) @ r), rel=1e-13)
    # the lensing forms' Hartlap factors with 100 fields
    assert MR.lensing_refusal(np.eye(6), 100, 1e5)[0] == pytest.approx(92. / 99.)
    assert MR.lensing_refusal(np.eye(36), 100, 1e5)[0] == pytest.approx(62. / 99.)


def test_lensing_refusals():
    h, kc, ref = MR.lensing_refusal(np.diag([1., 1e-7]), 100, 1e5)
    assert ref.startswith('refused: cond')
    d = MR.LensingData('S', 'sum6', np.zeros(2), np.diag([1., 1e-7]), 100, h, kc, ref, [], [], R_GRID[:2], [])
    with pytest.raises(RuntimeError, match='refused'):
        MR.LensingLikelihood(d).chi2(np.zeros(2))
    assert MR.lensing_refusal(np.eye(6), 8, 1e5)[2].startswith('refused')     # 8 fields for a 6-vector


def test_model_vector_forms(pool):
    """The model vector of each form against a data vector built from the same output with distinct numbers: chi2 is
    0 only for the right (mass bin, radius) ordering; mismatched radii raise."""
    out = MR.ForwardModel(pool, percentiles=PCT)(np.ones(pool.n))
    sels = [f'mstar-{g}' for g in out['groups'][1:]]
    io = np.flatnonzero(R_GRID >= 2.875 - 1e-6)
    ds = out['ds']
    cases = {'sum6': (out['ds_sum'][1:], R_GRID[io]), 'bins36': (ds[1:][:, io].ravel(), np.tile(R_GRID[io], 6)),
             'full6': (ds[0, io], R_GRID[io])}
    for form, (x, r0) in cases.items():
        C = np.diag((0.05 * np.abs(x)) ** 2)
        d = MR.LensingData('S', form, x, C, 1000, 1., 1., '', [], [], r0, sels)
        lik = MR.LensingLikelihood(d)
        assert lik.chi2(lik.model_vector(out)) == pytest.approx(0., abs=1e-20)
    # the radius-major arrangement of the 36 numbers is not the data's
    xr = ds[1:][:, io].T.ravel()
    d = MR.LensingData('S', 'bins36', xr, np.diag((0.05 * xr) ** 2), 1000, 1., 1., '', [], [],
                       np.tile(R_GRID[io], 6), sels)
    assert MR.LensingLikelihood(d).chi2(MR.LensingLikelihood(d).model_vector(out)) > 1.
    bad = MR.LensingData('S', 'sum6', np.zeros(6), np.eye(6), 1000, 1., 1., '', [], [], R_GRID[io], ['x'] * 6)
    with pytest.raises(ValueError, match='do not pair'):
        MR.LensingLikelihood(bad).model_vector(out)
    shifted = MR.LensingData('S', 'full6', np.zeros(6), np.eye(6), 1000, 1., 1., '', [], [], R_GRID[io] * 1.01, sels)
    with pytest.raises(ValueError, match='outer radii'):
        MR.LensingLikelihood(shifted).model_vector(out)


SELS6 = ['mstar-pct0-20', 'mstar-pct20-40', 'mstar-pct40-60', 'mstar-pct60-80', 'mstar-pct80-90', 'mstar-pct90-100']


def make_lensing_files(tmp_path, full_jk_nfld=None, seed=1):
    """Six mass-bin tables, the joint jackknife covariance (primary HDU with JK_NFLD, BINS table with the labels: the
    layout of spec_Y3_v2.1_masspct_rows/joint_cov) and a full-sample table, with distinct numbers per (mass bin,
    radius): ds[k, r] = 10 (k + 1) + r. Returns (mass-differential-like config, ds (6, 9), joint (54, 54), full ds,
    full cov)."""
    from astropy.io import fits
    import tsz_joint_io as tj
    rng = np.random.default_rng(seed)
    nr, K, njk = len(R_GRID), 6, 100
    ds = 10. * (np.arange(K)[:, None] + 1) + np.arange(nr)[None, :]
    jk = ds[:, :, None] + rng.normal(0., 0.05, (K, nr, njk)) * (1. + np.arange(nr))[None, :, None]
    joint = tj.jackknife_covariance(np.concatenate([jk[k].T for k in range(K)], axis=1))
    root = tmp_path / 'lens'
    for k, sel in enumerate(SELS6):
        d = root / 'mass_bins' / sel
        d.mkdir(parents=True)
        cols = [fits.Column(name='rp', format='D', array=np.linspace(0.5, 3.5, nr)),
                fits.Column(name='ds', format='D', array=ds[k]),
                fits.Column(name='cov', format=f'{nr}D', array=joint[k * nr:(k + 1) * nr, k * nr:(k + 1) * nr]),
                fits.Column(name='ds_jk', format=f'{njk}D', array=jk[k])]
        h = fits.BinTableHDU.from_columns(cols)
        h.header['JK_NFLD'] = njk
        fits.HDUList([fits.PrimaryHDU(), h]).writeto(d / 'ds_TEST.fits')
    (root / 'joint_cov').mkdir()
    ph = fits.PrimaryHDU(joint)
    ph.header['JK_NFLD'] = njk
    bins = fits.BinTableHDU.from_columns([fits.Column(name='label', format='15A', array=np.array(SELS6))],
                                         name='BINS')
    fits.HDUList([ph, bins]).writeto(root / 'joint_cov' / 'jkcov_TEST.fits')
    full = 100. + np.arange(nr)
    A = rng.normal(size=(nr, nr))
    fcov = A @ A.T / nr * 0.01 + np.eye(nr) * 0.02
    h = fits.BinTableHDU.from_columns([fits.Column(name='rp', format='D', array=np.linspace(0.5, 3.5, nr)),
                                       fits.Column(name='ds', format='D', array=full),
                                       fits.Column(name='cov', format=f'{nr}D', array=fcov)])
    if full_jk_nfld is not None:
        h.header['JK_NFLD'] = full_jk_nfld
    fits.HDUList([fits.PrimaryHDU(), h]).writeto(root / 'full_TEST.fits')
    mcfg = {'paths': {'tsz_root': str(tmp_path)}, 'r_min': 2.875, 'cond_max': 1e5,
            'binnings': {'six': {'selections': SELS6, 'sim_groups': [s[len('mstar-'):] for s in SELS6]}},
            'lensing': {'lens_cat': {'S': 'TEST'},
                        'tables': {'six': [{'label': 'rows', 'population': 'test',
                                            'path': str(root / 'mass_bins' / '{sel}' / 'ds_{lcat}.fits')}]},
                        'joint_cov': {'six': str(root / 'joint_cov' / 'jkcov_{lcat}.fits')},
                        'full': str(root / 'full_{lcat}.fits'), 'n_jk': 100, 'R_arcmin': R_GRID.tolist()}}
    return mcfg, ds, joint, full, fcov


def fake_output(ds, full):
    """A forward-model output holding the same numbers as the synthetic lensing tables."""
    io = np.flatnonzero(R_GRID >= 2.875 - 1e-6)
    d = np.vstack([full[None], ds])
    return {'groups': ['full'] + [s[len('mstar-'):] for s in SELS6], 'R_arcmin': R_GRID, 'ds': d,
            'ds_sum': d[:, io].sum(axis=1)}


def test_load_lensing_forms_line_up(tmp_path):
    mcfg, ds, joint, full, fcov = make_lensing_files(tmp_path)
    io = np.flatnonzero(R_GRID >= 2.875 - 1e-6)
    out = fake_output(ds, full)
    # sum6
    d = MR.load_lensing(mcfg, 'S', 'sum6')
    A = np.kron(np.eye(6), np.zeros((1, 9)))
    for k in range(6):
        A[k, k * 9 + io] = 1.
    np.testing.assert_allclose(d.x, ds[:, io].sum(axis=1), rtol=1e-14)
    np.testing.assert_allclose(d.C, A @ joint @ A.T, rtol=1e-12)
    assert d.n_jk == 100 and d.hartlap == pytest.approx(92. / 99.) and d.refused == ''
    # bins36: mass-bin major, then the outer radial bins
    d36 = MR.load_lensing(mcfg, 'S', 'bins36')
    ii = np.array([k * 9 + r for k in range(6) for r in io])
    np.testing.assert_array_equal(d36.x, ds[:, io].ravel())
    np.testing.assert_allclose(d36.C, joint[np.ix_(ii, ii)], rtol=1e-14)
    assert d36.labels[:2] == [f'{SELS6[0]}|2.875', f'{SELS6[0]}|3.5'] and d36.labels[6] == f'{SELS6[1]}|2.875'
    assert d36.hartlap == pytest.approx(62. / 99.)
    # full6, n_jk from the config (the table has no JK_NFLD)
    df = MR.load_lensing(mcfg, 'S', 'full6')
    np.testing.assert_array_equal(df.x, full[io])
    np.testing.assert_allclose(df.C, fcov[np.ix_(io, io)], rtol=1e-14)
    assert df.n_jk == 100 and df.hartlap == pytest.approx(92. / 99.) and 'no JK_NFLD' in df.note
    # model vectors line up with the data vectors: chi2 exactly 0
    for dd in (d, d36, df):
        lik = MR.LensingLikelihood(dd)
        np.testing.assert_allclose(lik.model_vector(out), dd.x, rtol=1e-14)
        assert lik.chi2(lik.model_vector(out)) == pytest.approx(0., abs=1e-18)
    # a permutation of the radial bins within each mass bin is seen by bins36
    perm = dict(out, ds=out['ds'].copy())
    perm['ds'][1:, io] = perm['ds'][1:, io[::-1]]
    assert MR.LensingLikelihood(d36).chi2(MR.LensingLikelihood(d36).model_vector(perm)) > 10.


def test_load_lensing_full_table_jk_nfld(tmp_path):
    mcfg = make_lensing_files(tmp_path, full_jk_nfld=50)[0]
    df = MR.load_lensing(mcfg, 'S', 'full6')
    assert df.n_jk == 50 and df.hartlap == pytest.approx((50. - 6. - 2.) / 49.)


def test_load_lensing_refuses_bad_joint_labels(tmp_path):
    from astropy.io import fits
    mcfg = make_lensing_files(tmp_path)[0]
    p = str(tmp_path / 'lens' / 'joint_cov' / 'jkcov_TEST.fits')
    with fits.open(p) as h:
        joint, hdr = h[0].data.copy(), h[0].header.copy()
    os.rename(p, str(tmp_path / 'old_joint.fits'))
    bins = fits.BinTableHDU.from_columns([fits.Column(name='label', format='15A', array=np.array(SELS6[::-1]))],
                                         name='BINS')
    fits.HDUList([fits.PrimaryHDU(joint, header=hdr), bins]).writeto(p)
    with pytest.raises(ValueError, match='BINS labels'):
        MR.load_lensing(mcfg, 'S', 'bins36')


##################################################################################
# Fixture family (test fixture, not a prior)

def test_fixture_family_weights(pool):
    fam = MR.FixtureFamily(pool, np.arange(pool.n), np.ones(pool.n), 'host_m500c_msun', [13.0, 14.0], 1, True)
    assert fam.names == ['ln_f_host0', 'ln_f_host2', 'ln_f_sat']
    th = np.array([0.3, -0.2, 0.5])
    w = fam.weights(th)
    lh = np.log10(pool['host_m500c_msun'])
    b = np.digitize(lh, [13.0, 14.0])
    expect = np.exp(np.where(b == 0, 0.3, np.where(b == 2, -0.2, 0.)) + 0.5 * (~pool['is_central']))
    np.testing.assert_allclose(w, expect, rtol=1e-14)
    assert np.all(w > 0)


def test_fixture_closure_tiny_pool(pool):
    """Full-sample lensing (smooth in the weights): the known factors are recovered and chi2 ~ 0."""
    fam = MR.FixtureFamily(pool, np.arange(pool.n), np.ones(pool.n), 'host_m500c_msun', [13.5], 0, True)
    fm = MR.ForwardModel(pool, percentiles=PCT, quantities=('ds', 'sums', 'stats'))
    truth = np.array([0.4, -0.5])
    io = np.flatnonzero(R_GRID >= 2.875)
    m_true = fm(fam.weights(truth))['ds'][0, io]
    C = np.diag((0.01 * m_true) ** 2)
    d = MR.LensingData('S', 'full6', m_true, C, 10000, MR.lensing_refusal(C, 10000, 1e12)[0], 1., '', [], [],
                       R_GRID[io], [])
    f = MR.fit_family(fm, fam, MR.LensingLikelihood(d), np.zeros(2), bound=5., diff_step=0.01)
    np.testing.assert_allclose(f['theta'], truth, atol=1e-4)
    assert f['chi2'] < 1e-6
    assert np.all(np.abs((f['theta'] - truth) / f['theta_err']) < 0.05)
    # the predictions at the fit equal those at the truth
    P_true, _ = MR.prediction_vector(fm(fam.weights(truth)), pool.filters)
    np.testing.assert_allclose(f['pred'], P_true, rtol=1e-3)


def test_fit_family_degenerate_gives_no_linearised_errors(pool):
    """A satellite factor with no satellite in the base: the Fisher matrix is singular, so no linearised errors (NaN,
    flagged) instead of a pseudo-inverse."""
    base = np.asarray(pool['is_central'], float)
    fam = MR.FixtureFamily(pool, np.arange(pool.n), base, 'host_m500c_msun', [13.5], 0, True)
    fm = MR.ForwardModel(pool, percentiles=PCT, quantities=('ds', 'sums', 'stats'))
    io = np.flatnonzero(R_GRID >= 2.875 - 1e-6)
    m = fm(fam.weights(np.array([0.3, 0.]))) ['ds'][0, io]
    C = np.diag((0.01 * m) ** 2)
    d = MR.LensingData('S', 'full6', m, C, 10000, MR.lensing_refusal(C, 10000, 1e12)[0], 1., '', [], [], R_GRID[io], [])
    f = MR.fit_family(fm, fam, MR.LensingLikelihood(d), np.zeros(2), bound=5., diff_step=0.01)
    assert any(x.startswith('degenerate') for x in f['flags'])
    assert np.all(np.isnan(f['theta_err'])) and np.all(np.isnan(f['cov']))


##################################################################################
# Writers and loader

def test_refuse_overwrite(tmp_path):
    p = str(tmp_path / 'x' / 'a.txt')
    MR.write_text_new(p, 'one\n')
    with pytest.raises(FileExistsError):
        MR.write_text_new(p, 'two\n')
    assert open(p).read() == 'one\n'
    stem = str(tmp_path / 't')
    MR.write_table_new([{'a': 1, 'b': 0.5}], stem, ['header line'])
    assert open(stem + '.csv').read().startswith('# header line\n')
    with pytest.raises(FileExistsError):
        MR.write_table_new([{'a': 2}], stem, ['header line'])


def _set(key, value):
    def f(d):
        d[key] = value
    return f


@pytest.mark.parametrize('mutate,meta_mutate,err,match', [
    (None, _set('n', 599), ValueError, 'sidecar says n'),
    (lambda a: a.pop('ds'), None, ValueError, 'columns'),
    (_set('filters', np.array(['v2', 'hole3', 'hole2'])), None, ValueError, 'filters'),
    (lambda a: a.__setitem__('member__a', a['member__a'][:-1]), None, ValueError, 'members'),
    (lambda a: a.__setitem__('member__a', np.r_[a['member__a'][:-1], 600]), None, ValueError, 'outside'),
    (lambda a: a.__setitem__('member__a', np.r_[a['member__a'][:-1], a['member__a'][0]]), None, ValueError,
     'repeated'),
    (lambda a: a['y'].__setitem__((0, 1, 0), 1.), None, ValueError, 'NaN pattern'),
    (lambda a: a['tau'].__setitem__((5, 2, 4), np.nan), None, ValueError, 'NaN pattern'),
    (lambda a: a.__setitem__('weight__b', -a['weight__b']), None, ValueError, 'weights'),
    (None, lambda m: m['variants']['a'].__setitem__('n_stacked', 7), ValueError, 'n_stacked'),
    (None, lambda m: m['variants'].pop('c'), ValueError, 'sidecar record'),
    (None, lambda m: m['variants'].__setitem__('d', {'status': 'ok', 'n_stacked': 5}), ValueError, 'no arrays'),
    (lambda a: a.__setitem__('y', a['y'][:, :, :8]), None, ValueError, 'shape'),
])
def test_loader_mismatch_errors(tmp_path, mutate, meta_mutate, err, match):
    p = make_pool_files(tmp_path, mutate=mutate, meta_mutate=meta_mutate)
    with pytest.raises(err, match=match):
        MR.load_pool(p, FILTERS, 2.875)


def test_loader_missing_sidecar(tmp_path):
    p = make_pool_files(tmp_path)
    os.rename(p.replace('.npz', '.json'), str(tmp_path / 'elsewhere.json'))
    with pytest.raises(FileNotFoundError):
        MR.load_pool(p, FILTERS, 2.875)


def test_loader_reads_variants(pool):
    assert set(pool.variants) == {'a', 'b', 'c'}
    assert pool.variants['c'].meta['mass_bins_valid'] is False
    assert pool.volume_mpch3 == pytest.approx(100. ** 3)
    assert pool.rmask.tolist() == [False] * 3 + [True] * 6
