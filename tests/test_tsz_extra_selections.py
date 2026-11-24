"""Tests of the percentile stellar-mass bins and the matched dust-proxy splits
(desi/spec_Y3/make_tsz_extra_selections.py), on synthetic inputs only.

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/test_tsz_extra_selections.py
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import make_tsz_extra_selections as mx  # noqa: E402
import tsz_selections as ts  # noqa: E402
from mass_filter_utils import compute_mass_mask  # noqa: E402

PCTS = [0, 20, 40, 60, 80, 90, 100]
BIG = np.int64(2 ** 60)                      # TARGETIDs are ~4e16 > 2**53


def synthetic_mass(n=5003, seed=1, n_zero=37):
    rng = np.random.default_rng(seed)
    lm = rng.normal(11.2, 0.3, n)
    lm[rng.choice(n, n_zero, replace=False)] = 0.
    lm[3] = np.nan
    return lm


##################################################################################
# Percentile bins

def test_percentile_bins_disjoint_union_counts_edges():
    lm = synthetic_mass()
    keeps, edges = mx.percentile_keeps(lm, PCTS)
    stack = np.stack(keeps)
    valid = np.isfinite(lm) & (lm > 0)
    assert np.all(stack.sum(axis=0) <= 1)                        # disjoint
    assert np.array_equal(stack.any(axis=0), valid)              # union = valid rows
    n_valid = valid.sum()
    for i, k in enumerate(keeps):
        target = (PCTS[i + 1] - PCTS[i]) / 100. * n_valid
        # continuous values: within 1 at each edge, so the bin count within 2 (the thirds of the data differ by 1.67)
        assert abs(k.sum() - target) < 2.
        assert np.all(lm[k] >= edges[i])
        assert np.all(lm[k] < edges[i + 1]) or i == len(keeps) - 1
    assert len(edges) == len(PCTS)
    assert edges[0] == np.min(lm[valid]) and edges[-1] == np.max(lm[valid])
    np.testing.assert_allclose(edges, np.nanpercentile(np.where(lm > 0, lm, np.nan), PCTS))


def test_percentile_bins_counts_within_one_without_interpolation():
    # n_valid - 1 divisible by 10: every edge falls on a sorted value, so counts are within 1 of target
    lm = np.random.default_rng(5).normal(11, 0.3, 1001)
    keeps, _ = mx.percentile_keeps(lm, PCTS)
    for i, k in enumerate(keeps):
        assert abs(k.sum() - (PCTS[i + 1] - PCTS[i]) / 100. * lm.size) <= 1.


@pytest.mark.parametrize('n_bins', [3, 6])
def test_percentile_bins_reproduce_compute_mass_mask(n_bins):
    lm = synthetic_mass(seed=2)
    keeps, _ = mx.percentile_keeps(lm, np.linspace(0, 100, n_bins + 1))
    for i in range(n_bins):
        ref = compute_mass_mask(lm, {'strategy': 'percentile_bins', 'n_bins': n_bins, 'bin_idx': i,
                                     'drop_zero_mass': True})
        assert np.array_equal(keeps[i], ref)
        ref2, _ = ts.mass_keep(lm, n_bins, i, True)
        assert np.array_equal(keeps[i], ref2)


def test_percentile_bins_ties_deterministic():
    # heavy ties (values rounded to 0.1 dex): tied values share a bin, and the result does not depend on order
    rng = np.random.default_rng(3)
    lm = np.round(rng.normal(11.2, 0.3, 4000), 1)
    keeps, edges = mx.percentile_keeps(lm, PCTS)
    perm = rng.permutation(lm.size)
    keeps_p, edges_p = mx.percentile_keeps(lm[perm], PCTS)
    np.testing.assert_array_equal(edges, edges_p)
    for k, kp in zip(keeps, keeps_p):
        assert np.array_equal(k[perm], kp)
    for v in np.unique(lm):
        bins = {i for i, k in enumerate(keeps) if np.any(k & (lm == v))}
        assert len(bins) == 1
    assert np.array_equal(np.stack(keeps).any(axis=0), np.ones(lm.size, bool))


def test_percentiles_must_span_0_100():
    with pytest.raises(ValueError):
        mx.percentile_keeps(np.ones(10), [10, 50, 100])
    with pytest.raises(ValueError):
        mx.percentile_keeps(np.ones(10), [0, 50, 50, 100])
    assert mx.pct_sel_name(80, 90) == 'mstar-pct80-90'
    assert mx.pct_sel_name(0, 20) == 'mstar-pct0-20'


##################################################################################
# Matched proxy split

def synthetic_galaxies(n=20000, seed=4):
    rng = np.random.default_rng(seed)
    lm = rng.normal(11.2, 0.25, n)
    z = 0.4 + 0.2 * rng.random(n) + 0.05 * (lm - 11.2)        # z correlated with mass
    proxy = 0.5 * (lm - 11.2) + 2. * (z - 0.5) + rng.normal(0, 0.2, n)   # proxy correlated with both
    return lm, z, proxy


@pytest.mark.parametrize('n_groups', [2, 4])
def test_matched_groups_balanced_in_every_cell(n_groups):
    lm, z, proxy = synthetic_galaxies()
    valid = np.ones(lm.size, bool)
    valid[::17] = False
    group, cell = mx.matched_groups(proxy, lm, z, valid, 10, 5, n_groups)
    assert np.all(group[~valid] == -1) and np.all(cell[~valid] == -1)
    assert set(np.unique(cell[valid])) == set(range(50))
    for c in range(50):
        in_c = cell == c
        cnt = np.bincount(group[in_c], minlength=n_groups)
        assert cnt.max() - cnt.min() <= 1
        # inside a cell the proxy groups are ordered (q0 lowest)
        for k in range(n_groups - 1):
            assert proxy[in_c & (group == k)].max() <= proxy[in_c & (group == k + 1)].min()
    # cells: 10 equal-count mass slices, 5 equal-count z slices in each
    n_slice = np.bincount(cell[valid] // 5)
    assert n_slice.max() - n_slice.min() <= 1


def test_matched_groups_match_mass_and_redshift_to_noise():
    """A proxy that depends on mass and z only between cells: the groups agree in mean LOGMSTAR and z to
    sampling noise, although a straight split on the proxy separates them strongly."""
    n = 40000
    lm, z, _ = synthetic_galaxies(n=n)
    valid = np.ones(n, bool)
    _, cell = mx.matched_groups(np.zeros(n), lm, z, valid, 10, 5, 2)
    cell_lm = np.bincount(cell, lm) / np.bincount(cell)
    cell_z = np.bincount(cell, z) / np.bincount(cell)
    rng = np.random.default_rng(11)
    proxy = 5. * (cell_lm[cell] - 11.2) + 20. * (cell_z[cell] - 0.5) + rng.normal(0, 0.5, n)
    naive = proxy > np.median(proxy)
    assert abs(lm[naive].mean() - lm[~naive].mean()) > 0.1
    group, _ = mx.matched_groups(proxy, lm, z, valid, 10, 5, 2)
    for x in (lm, z):
        d = x[group == 1].mean() - x[group == 0].mean()
        # sampling sigma of the difference, from the within-cell scatter
        resid = x - (np.bincount(cell, x) / np.bincount(cell))[cell]
        sigma = resid.std() * np.sqrt(4. / n)
        assert abs(d) < 4. * sigma
    assert proxy[group == 1].mean() - proxy[group == 0].mean() > 0.5


def test_matched_groups_remove_most_of_a_within_cell_correlation():
    """A proxy correlated with mass and z inside the cells too: the residual difference is the within-cell
    regression only, an order of magnitude below the straight split."""
    lm, z, proxy = synthetic_galaxies(n=40000)
    group, _ = mx.matched_groups(proxy, lm, z, np.ones(lm.size, bool), 10, 5, 2)
    naive = proxy > np.median(proxy)
    for x in (lm, z):
        d_naive = abs(x[naive].mean() - x[~naive].mean())
        d = abs(x[group == 0].mean() - x[group == 1].mean())
        assert d < 0.1 * d_naive


def test_halves_are_unions_of_quartiles():
    lm, z, proxy = synthetic_galaxies(n=9999)
    valid = np.ones(lm.size, bool)
    g2, _ = mx.matched_groups(proxy, lm, z, valid, 10, 5, 2)
    g4, _ = mx.matched_groups(proxy, lm, z, valid, 10, 5, 4)
    assert np.array_equal(g2, g4 // 2)


def test_matched_groups_ties_deterministic():
    rng = np.random.default_rng(8)
    n = 3000
    lm = np.round(rng.normal(11.2, 0.25, n), 1)
    z = np.round(0.4 + 0.2 * rng.random(n), 2)
    proxy = np.round(rng.normal(0, 1, n), 0)                   # many ties
    valid = np.ones(n, bool)
    g1, c1 = mx.matched_groups(proxy, lm, z, valid, 10, 5, 4)
    g2, c2 = mx.matched_groups(proxy, lm, z, valid, 10, 5, 4)
    assert np.array_equal(g1, g2) and np.array_equal(c1, c2)
    for c in np.unique(c1):
        cnt = np.bincount(g1[c1 == c], minlength=4)
        assert cnt.max() - cnt.min() <= 1


def test_invalid_proxies_excluded():
    n = 200
    t = {'FLUX_W1': np.full(n, 10., np.float32), 'FLUX_W3': np.full(n, 5., np.float32),
         'FLUX_IVAR_W1': np.ones(n, np.float32), 'FLUX_IVAR_W3': np.ones(n, np.float32),
         'DN4000': np.full(n, 1.5, np.float32), 'DN4000_IVAR': np.ones(n, np.float32),
         'DN4000_MODEL': np.full(n, 1.5, np.float32), 'DN4000_MODEL_IVAR': np.ones(n, np.float32)}
    t['FLUX_W1'][0] = 0.
    t['FLUX_W1'][1] = -1.
    t['FLUX_W1'][2] = np.nan
    t['FLUX_IVAR_W3'][3] = 0.
    t['FLUX_W3'][4] = -3.                                      # negative W3 is a valid (noisy) measurement
    t['DN4000'][5] = 0.
    t['DN4000_IVAR'][6] = 0.
    t['DN4000_MODEL_IVAR'][7] = 0.
    v, e, ok = mx.proxy_w3w1(t)
    assert list(np.flatnonzero(~ok)) == [0, 1, 2, 3]
    assert v[4] == pytest.approx(-0.3) and np.all(np.isnan(v[~ok]))
    assert e[10] == pytest.approx(np.sqrt(1. + 0.25) / 10.)
    _, _, ok = mx.proxy_dn4000(t)
    assert list(np.flatnonzero(~ok)) == [5, 6]
    _, _, ok = mx.proxy_dn4000model(t)
    assert list(np.flatnonzero(~ok)) == [7]
    lm, z = np.linspace(10.5, 12, n), np.linspace(0.4, 0.6, n)
    v, _, ok = mx.proxy_w3w1(t)
    group, _ = mx.matched_groups(v, lm, z, ok, 2, 2, 2)
    assert np.all(group[:4] == -1) and np.all(group[4:] >= 0)
    with pytest.raises(ValueError):
        mx.matched_groups(v, lm, z, np.ones(n, bool), 2, 2, 2)


##################################################################################
# TARGETID matching and duplicates

def test_unmatched_targetids_excluded():
    vac = np.array([10, 20, 30, 40], dtype=np.int64)
    cat = np.array([30, 5, 40, 41, 10, 99], dtype=np.int64)
    matched, j = mx.match_targetids(cat, vac)
    assert list(matched) == [True, False, True, False, True, False]
    assert list(vac[j[matched]]) == [30, 40, 10]
    with pytest.raises(ValueError):
        mx.match_targetids(cat, np.array([10, 10, 20]))
    m0, _ = mx.match_targetids(cat, np.array([], dtype=np.int64))
    assert not m0.any()


def test_duplicates_resolved_deterministically():
    tid = np.array([7, 3, 7, 7, 3, 9], dtype=np.int64)
    survey = np.array(['sv3', 'main', 'main', 'main', 'main', 'main'])
    program = np.array(['dark', 'dark', 'bright', 'dark', 'dark', 'dark'])
    file_index = np.array([0, 2, 0, 5, 1, 4])
    row = np.array([1, 10, 2, 0, 50, 3])
    keep = mx.resolve_duplicates(tid, survey, program, file_index, row)
    assert list(tid[keep]) == [3, 7, 9]
    # 3: both main/dark, lowest file index (1); 7: the only main/dark entry (file 5)
    assert list(keep) == [4, 3, 5]
    perm = np.array([5, 3, 0, 4, 1, 2])
    keep_p = mx.resolve_duplicates(tid[perm], survey[perm], program[perm], file_index[perm], row[perm])
    assert list(perm[keep_p]) == list(keep)


##################################################################################
# Files: written in the tsz_selections format and read by the existing readers

def test_selection_file_loads_through_load_selection(tmp_path):
    root = str(tmp_path)
    cat = tmp_path / 'catalog.txt'
    np.savetxt(cat, np.zeros((50, 3)))
    cstat = ts.catalogue_stat(str(cat))
    lm = synthetic_mass(n=50, n_zero=3)
    keeps, edges = mx.percentile_keeps(lm, PCTS)
    path = ts.selection_path(root, 'data', 'full', 'cut', 'CAT', mx.pct_sel_name(80, 90))
    meta = dict(cstat, sel_name='mstar-pct80-90', definition='test', kind='mass-pct',
                parameters={'edges': [float(e) for e in edges]})
    mx.write_or_check(path, root, keeps[4], meta, None, False, logmstar=lm.astype(np.float32),
                      cell=np.zeros(50, np.int16))
    keep, m, extras = ts.load_selection(path, catalogue_file=str(cat), n_obj=50)
    assert np.array_equal(keep, keeps[4]) and m['n_keep'] == int(keeps[4].sum())
    assert set(extras) == {'logmstar', 'cell'}
    try:
        import tsz_stack
    except Exception as exc:   # tsz_stack.py may be mid-edit by another session
        pytest.skip(f"tsz_stack not importable: {exc}")
    keep2, m2 = tsz_stack.load_selection(path, 50, {'catalogue_file': str(cat), **cstat})
    assert np.array_equal(keep2, keeps[4]) and m2['sel_name'] == 'mstar-pct80-90'
    # never overwritten; --skip-existing accepts only the same keep
    with pytest.raises(FileExistsError):
        mx.write_or_check(path, root, keeps[4], meta, None, False)
    mx.write_or_check(path, root, keeps[4], meta, None, True)
    with pytest.raises(ValueError):
        mx.write_or_check(path, root, keeps[3], meta, None, True)


def test_read_vac_file_and_extract_table(tmp_path):
    """A synthetic FastSpecFit file: matched rows, HDU consistency, column subset."""
    fitsio = pytest.importorskip('fitsio')
    n = 30
    tid = BIG + np.arange(n, dtype=np.int64)   # above 2**53: neighbours collide as float64
    meta = np.zeros(n, dtype=[('TARGETID', 'i8'), ('SURVEY', 'U4'), ('PROGRAM', 'U4')]
                    + [(c, 'f8' if c in ('Z', 'DELTACHI2') else ('i8' if c == 'ZWARN' else 'f4'))
                       for c in mx.VAC_COLUMNS['METADATA'] if c not in mx.STRING_COLUMNS])
    meta['TARGETID'], meta['SURVEY'], meta['PROGRAM'] = tid, 'main', 'dark'
    meta['FLUX_W1'] = np.arange(n)
    sp = np.zeros(n, dtype=[('TARGETID', 'i8')] + [(c, 'f4') for c in mx.VAC_COLUMNS['SPECPHOT']])
    sp['TARGETID'] = tid
    sp['DN4000'] = 1. + 0.01 * np.arange(n)
    fs = np.zeros(n, dtype=[('TARGETID', 'i8')] + [(c, 'f4') for c in mx.VAC_COLUMNS['FASTSPEC']])
    fs['TARGETID'] = tid
    path = str(tmp_path / 'vac.fits')
    with fitsio.FITS(path, 'rw', clobber=True) as f:
        f.write(meta, extname='METADATA')
        f.write(sp, extname='SPECPHOT')
        f.write(fs, extname='FASTSPEC')
    want = BIG + np.array([5, 17, 999], dtype=np.int64)
    out = mx.read_vac_file((3, path, want))
    assert list(out['TARGETID']) == [BIG + 5, BIG + 17]
    assert out['TARGETID'].dtype.kind == 'i'
    assert list(out['_row']) == [5, 17] and list(out['_file_index']) == [3, 3]
    np.testing.assert_allclose(out['FLUX_W1'], [5., 17.])
    np.testing.assert_allclose(out['DN4000'], [1.05, 1.17], rtol=1e-6)
    assert list(out['SURVEY']) == ['main', 'main']
    # a file whose HDUs disagree is refused
    fs['TARGETID'][5] = 1
    bad = str(tmp_path / 'bad.fits')
    with fitsio.FITS(bad, 'rw', clobber=True) as f:
        f.write(meta, extname='METADATA')
        f.write(sp, extname='SPECPHOT')
        f.write(fs, extname='FASTSPEC')
    with pytest.raises(ValueError):
        mx.read_vac_file((0, bad, want))


##################################################################################
# Cell sets and the regression table

def test_cell_sets_and_names():
    sets = mx.cell_sets({'cells': {'n_mass': 10, 'n_z': 5}})
    assert sets == [{'n_mass': 10, 'n_z': 5, 'tag': ''}]
    sets = mx.cell_sets({'cells': [{'n_mass': 10, 'n_z': 5, 'tag': ''}, {'n_mass': 40, 'n_z': 5, 'tag': 'm40'}]})
    assert [s['tag'] for s in sets] == ['', 'm40']
    assert mx.dust_sel_name('dust-', 'w3w1', '', 0, 2) == 'dust-w3w1-q0of2'
    assert mx.dust_sel_name('dust-', 'w3w1', 'm40', 3, 4) == 'dust-w3w1-m40-q3of4'
    with pytest.raises(ValueError):
        mx.cell_sets({'cells': [{'n_mass': 10, 'n_z': 5}, {'n_mass': 40, 'n_z': 5}]})


def test_finer_mass_cells_reduce_the_residual():
    lm, z, proxy = synthetic_galaxies(n=40000)
    valid = np.ones(lm.size, bool)
    d = {}
    for nm in (10, 40):
        g, _ = mx.matched_groups(proxy, lm, z, valid, nm, 5, 2)
        d[nm] = abs(lm[g == 1].mean() - lm[g == 0].mean())
    assert d[40] < 0.5 * d[10]


def test_regression_table_nan_outside_base():
    n = 6
    t = {'FLUX_W3': np.arange(n, dtype=np.float32), 'SFR': np.ones(n, np.float32), 'SFR_IVAR': np.ones(n, np.float32),
         'OII_3726_FLUX': np.ones(n, np.float32), 'OII_3729_FLUX': np.full(n, 2., np.float32),
         'OII_3726_FLUX_IVAR': np.full(n, 4., np.float32), 'OII_3729_FLUX_IVAR': np.zeros(n, np.float32)}
    base = np.array([True, True, False, True, False, True])
    lm = np.array([11., 11.2, 0., 11.4, 11., 11.5])
    sky = {'gal_b': np.linspace(-60, 60, n), 'ecl_lat': np.linspace(-30, 30, n)}
    reg = mx.regression_table(t, lm, np.linspace(0.4, 0.6, n), base, np.ones(n), np.full(n, 30.), sky)
    for k in ('flux_w3', 'sfr', 'oii_flux', 'logmstar', 'flux_w3_snr'):
        assert np.all(np.isnan(reg[k][~base])) and np.all(np.isfinite(reg[k][base]))
    for k in ('z', 'gal_b', 'ecl_lat'):
        assert np.all(np.isfinite(reg[k]))
    assert np.all(np.isnan(reg['sigma_w3'][~base]))
    np.testing.assert_allclose(reg['oii_flux'][base], 3.)
    assert np.all(np.isnan(reg['oii_flux_err']))          # zero ivar on 3729: no uncertainty
    assert set(reg) <= set(mx.REGRESSION_COLUMNS)


##################################################################################
# TARGETIDs above 2**53, inputs and the end-to-end dust stage

def test_match_targetids_above_2_53():
    vac = BIG + np.arange(0, 20, dtype=np.int64)
    cat = BIG + np.array([3, 4, 25], dtype=np.int64)
    assert np.float64(cat[0]) == np.float64(cat[1])          # what a float round trip would do
    matched, j = mx.match_targetids(cat, vac)
    assert list(matched) == [True, True, False]
    assert list(vac[j[:2]]) == list(cat[:2])
    with pytest.raises(ValueError):
        mx.match_targetids(cat.astype(np.float64), vac)
    with pytest.raises(ValueError):
        mx.match_targetids(cat, vac.astype(np.float64))


def make_sample(tmp_path, n=600, seed=0, tid_text=None, csv_dz=0.):
    """A synthetic catalogue (.txt) and its row-aligned intermediate CSV; returns the config."""
    rng = np.random.default_rng(seed)
    ra, dec = rng.uniform(0, 360, n), rng.uniform(-10, 30, n)
    z, lm = rng.uniform(0.4, 0.6, n), rng.normal(11.2, 0.25, n)
    lm[0] = 0.                                               # no mass
    cat_dir = tmp_path / 'cats'
    (cat_dir / 'DESIY3_LRG_z1').mkdir(parents=True, exist_ok=True)
    np.savetxt(cat_dir / 'DESIY3_LRG_z1' / 'catalog_full_cut.txt', np.column_stack([ra, dec, z, np.zeros(n)]))
    tid = [str(BIG + 7 * i) for i in range(n)] if tid_text is None else tid_text
    with open(cat_dir / 'full_zbin1_cut.csv', 'w') as f:
        f.write('TARGETID,Z,RA,DEC,LOGMSTAR\n')
        for i in range(n):
            f.write(f"{tid[i]},{z[i] + (csv_dz if i == 5 else 0.)!r},{ra[i]!r},{dec[i]!r},{lm[i]!r}\n")
    root = tmp_path / 'root'
    root.mkdir(exist_ok=True)
    return {'data': {'cat_type': 'LRG', 'field': 'full', 'filter_cut': 'cut', 'cat_dir': str(cat_dir) + '/',
                     'cat_fn': 'catalog_{field}_{filter_cut}.txt', 'cat_names': ['DESIY3_LRG_z1']},
            'mass_pct': {'col': 'LOGMSTAR'}, '_mass_cfg': {}, 'output': {'root': str(root)},
            'dust': {'slim_dir': 'slim', 'z_check_tol': 1.e-3, 'proxies': ['w3w1', 'dn4000', 'dn4000model'],
                     'cells': [{'n_mass': 4, 'n_z': 2, 'tag': ''}, {'n_mass': 8, 'n_z': 2, 'tag': 'm8'}],
                     'n_groups': [2, 4], 'prefix': 'dust-'}}


def test_sample_inputs_reads_exact_targetids(tmp_path):
    cfg = make_sample(tmp_path)
    s = mx.sample_inputs(cfg, 'DESIY3_LRG_z1')
    assert s['targetid'].dtype == np.int64 and s['targetid'][3] == BIG + 21
    assert s['ra'].size == 600 and s['logmstar'][0] == 0.


@pytest.mark.parametrize('kind', ['z', 'duplicate', 'float', 'exponent'])
def test_sample_inputs_failure_modes(tmp_path, kind):
    n = 50
    tid = [str(BIG + 7 * i) for i in range(n)]
    if kind == 'duplicate':
        tid[9] = tid[8]
    if kind == 'float':
        tid[4] = tid[4] + '.0'
    if kind == 'exponent':
        tid[4] = '3.9628099867902286e+16'
    cfg = make_sample(tmp_path, n=n, tid_text=tid, csv_dz=1.e-5 if kind == 'z' else 0.)
    with pytest.raises(ValueError):
        mx.sample_inputs(cfg, 'DESIY3_LRG_z1')


def write_synthetic_slim(cfg, s, root, seed=1, other_catalogue=False, n_rows=None):
    """A slim table for the synthetic sample: row 1 unmatched, row 2 with |dz| > tol, row 3 with FLUX_W1 = 0."""
    rng = np.random.default_rng(seed)
    n = s['ra'].size if n_rows is None else n_rows
    t = {'TARGETID': s['targetid'][:n].copy(), 'matched': np.ones(n, bool), 'dz': np.zeros(n)}
    t['matched'][1] = False
    t['dz'][1] = np.nan
    t['dz'][2] = 0.01
    t['z_ok'] = t['matched'] & (np.abs(np.nan_to_num(t['dz'], nan=1.)) <= 1.e-3)
    for c in ('FLUX_W1', 'FLUX_W3', 'FLUX_W4'):
        t[c] = rng.normal(50., 20., n).astype(np.float32)
    t['FLUX_W1'] = np.abs(t['FLUX_W1']) + 1.
    t['FLUX_W1'][3] = 0.
    for c in ('FLUX_IVAR_W1', 'FLUX_IVAR_W3', 'FLUX_IVAR_W4', 'DN4000_IVAR', 'DN4000_MODEL_IVAR', 'SFR_IVAR',
              'OII_3726_FLUX_IVAR', 'OII_3729_FLUX_IVAR'):
        t[c] = np.full(n, 0.01, np.float32)
    for c in ('DN4000', 'DN4000_MODEL'):
        t[c] = rng.uniform(1.2, 2.0, n).astype(np.float32)
    for c in ('SFR', 'OII_3726_FLUX', 'OII_3729_FLUX'):
        t[c] = rng.uniform(0., 5., n).astype(np.float32)
    cstat = dict(s['cstat'])
    if other_catalogue:
        cstat['catalogue_file'] = '/elsewhere/catalog.txt'
    meta = dict(cstat, match={'z_check_tol': 1.e-3}, vac_files=[])
    path = mx.slim_path(cfg, 'DESIY3_LRG_z1', root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, meta=json.dumps(meta), **t)
    return path


def test_load_slim_rejects_other_catalogue_or_length(tmp_path):
    cfg = make_sample(tmp_path)
    s = mx.sample_inputs(cfg, 'DESIY3_LRG_z1')
    root = cfg['output']['root']
    path = write_synthetic_slim(cfg, s, root, other_catalogue=True)
    with pytest.raises(ValueError):
        mx.load_slim(path, s['catalogue_file'], s['ra'].size)
    path = write_synthetic_slim(cfg, s, root, n_rows=s['ra'].size - 1)
    with pytest.raises(ValueError):
        mx.load_slim(path, s['catalogue_file'], s['ra'].size)


def test_dust_selections_end_to_end(tmp_path):
    cfg = make_sample(tmp_path)
    s = mx.sample_inputs(cfg, 'DESIY3_LRG_z1')
    root = cfg['output']['root']
    write_synthetic_slim(cfg, s, root)
    prov = {'git_commit': None, 'git_dirty': None}
    rows, checks, reg = mx.dust_selections(cfg, s, 'DESIY3_LRG_z1', root, root, prov, False)
    assert len(checks) == 3 * 2 * 2 and len(rows) == 3 * 2 * (2 + 4)
    sel_dir = ts.selection_dir(root, 'data', 'full', 'cut', 'DESIY3_LRG_z1')
    for p in ('w3w1', 'dn4000', 'dn4000model'):
        for tag in ('', '-m8'):
            keeps = [ts.load_selection(os.path.join(sel_dir, f"dust-{p}{tag}-q{k}of4.npz"),
                                       catalogue_file=s['catalogue_file'])[0] for k in range(4)]
            union = np.any(keeps, axis=0)
            assert not union[0] and not union[1] and not union[2]   # no mass, unmatched, |dz| > tol
            assert union[3] == (p != 'w3w1')                          # FLUX_W1 = 0: invalid W3/W1 only
            halves = [ts.load_selection(os.path.join(sel_dir, f"dust-{p}{tag}-q{k}of2.npz"))[0] for k in range(2)]
            assert np.array_equal(halves[0], keeps[0] | keeps[1])
            _, meta, ex = ts.load_selection(os.path.join(sel_dir, f"dust-{p}{tag}-q0of4.npz"))
            assert np.all(np.isnan(ex['proxy'][~union])) and np.all(np.isfinite(ex['proxy'][union]))
            assert np.array_equal(ex['cell'] >= 0, union)
            assert meta['parameters']['z_check_tol'] == 1.e-3
        assert np.isnan(reg[p][2]) and np.isfinite(reg['z'][2])
    for c in checks:
        assert c['n_max'] - c['n_min'] <= c['n_cells']
        for k in ('max_dmean_logmstar', 'max_dmedian_logmstar', 'max_dmean_z'):
            assert c[k] is not None
    assert {'sigma_w3_median', 'abs_b_median', 'frac_abs_b_lt30', 'abs_ecl_lat_median', 'frac_ngc_b_gt0'} <= set(rows[0])
    # a slim table of other objects (TARGETID) is refused
    with np.load(mx.slim_path(cfg, 'DESIY3_LRG_z1', root)) as f:
        d = {k: f[k] for k in f.files}
    d['TARGETID'] = d['TARGETID'] + 1
    np.savez(mx.slim_path(cfg, 'DESIY3_LRG_z1', root), **d)
    with pytest.raises(ValueError):
        mx.dust_selections(cfg, s, 'DESIY3_LRG_z1', root, root, prov, True)


def test_dust_selections_tolerance_from_config(tmp_path):
    cfg = make_sample(tmp_path)
    cfg['dust']['z_check_tol'] = 0.1                          # row 2 (|dz| = 0.01) is now accepted
    cfg['dust']['cells'] = [{'n_mass': 4, 'n_z': 2, 'tag': ''}]
    cfg['dust']['n_groups'] = [2]
    s = mx.sample_inputs(cfg, 'DESIY3_LRG_z1')
    root = cfg['output']['root']
    write_synthetic_slim(cfg, s, root)
    _, checks, reg = mx.dust_selections(cfg, s, 'DESIY3_LRG_z1', root, root, {'git_commit': None, 'git_dirty': None},
                                        False)
    assert np.isfinite(reg['dn4000'][2]) and checks[0]['n_z_mismatch_with_mass'] == 0


def test_regression_table_skip_existing(tmp_path):
    cfg = make_sample(tmp_path)
    s = mx.sample_inputs(cfg, 'DESIY3_LRG_z1')
    root = cfg['output']['root']
    reg = {'z': np.array([0.5, 0.6]), 'flux_w3': np.array([1., np.nan]), 'used_base': np.array([True, False])}
    prov = {'git_commit': None, 'git_dirty': None}
    path = mx.write_regression_table(cfg, s, 'DESIY3_LRG_z1', root, reg, prov, False)
    with pytest.raises(FileExistsError):
        mx.write_regression_table(cfg, s, 'DESIY3_LRG_z1', root, reg, prov, False)
    assert mx.write_regression_table(cfg, s, 'DESIY3_LRG_z1', root, reg, prov, True) == path   # NaN == NaN
    changed = dict(reg, flux_w3=np.array([2., np.nan]))
    with pytest.raises(ValueError):
        mx.write_regression_table(cfg, s, 'DESIY3_LRG_z1', root, changed, prov, True)
    with pytest.raises(ValueError):
        mx.write_regression_table(cfg, s, 'DESIY3_LRG_z1', root, dict(reg, extra=np.zeros(2)), prov, True)
