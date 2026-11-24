"""The profiles figure of tsz_ksz_ratio.py draws theta * tau only for a usable fit (theta > 0, closed interval), and
the figures-only mode redraws the figures from the tables without overwriting anything.
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_ksz_ratio_fitguard.py
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import tsz_ksz_ratio as R  # noqa: E402

RADII = [1.0, 2.875, 3.5, 4.125]


def fit(theta, status, lo=None, hi=None):
    return {'theta': theta, 'status_1': status, 'lo_1': theta * 0.8 if lo is None else lo,
            'hi_1': theta * 1.2 if hi is None else hi}


def setup(tmp_path):
    cfg = {'output': {'out_dir': str(tmp_path), 'tag': 't', 'figure_copy_dir': None}, 'figures': {'range': 'outer6'},
           'conversion': {'m_e_c2_keV': 510.99895}, 'ksz': {'zero_v': ['subset_mean', 'catalogue_mean']},
           'tsz': {'maps': ['m1', 'm2']}, 'samples': {'S': {}, 'Q': {}}, 'selections': [None, 'b0'],
           'ranges': [{'name': 'outer6', 'r_min': 2.875, 'r_max': 6.0}]}
    fits = {('S', 'full', R.FULL_ZV, 'm1', 'outer6'): fit(1e-3, 'closed'),
            ('S', 'full', R.FULL_ZV, 'm2', 'outer6'): fit(-0.011, 'open_lower+disjoint', -np.inf, -0.003),
            ('S', 'b0', 'subset_mean', 'm1', 'outer6'): fit(-0.0016, 'closed', -0.0029, -0.0011),
            ('S', 'b0', 'subset_mean', 'm2', 'outer6'): fit(0.0056, 'open_upper+disjoint', 0.002, np.inf),
            ('S', 'b0', 'catalogue_mean', 'm1', 'outer6'): fit(1e-3, 'closed'),
            ('S', 'b0', 'catalogue_mean', 'm2', 'outer6'): fit(1e-3, 'closed'),
            ('Q', 'full', R.FULL_ZV, 'm1', 'outer6'): fit(9e-4, 'closed'),
            ('Q', 'full', R.FULL_ZV, 'm2', 'outer6'): fit(9e-4, 'closed'),
            ('Q', 'b0', 'subset_mean', 'm1', 'outer6'): fit(5e-4, 'closed'),
            ('Q', 'b0', 'subset_mean', 'm2', 'outer6'): fit(5e-4, 'closed'),
            ('Q', 'b0', 'catalogue_mean', 'm1', 'outer6'): fit(5e-4, 'closed'),
            ('Q', 'b0', 'catalogue_mean', 'm2', 'outer6'): fit(5e-4, 'closed')}
    prof = []
    for (s, sl, zv, m, _), r in fits.items():
        for R0 in RADII:
            prof.append({'sample': s, 'selection': sl, 'zero_v': zv, 'map': m, 'R0': R0, 'y': 1e-8, 'y_err': 2e-9,
                         'ksz_uK': 0.05, 'ksz_err_uK': 0.01, 'tau': 1e-5, 'tau_err': 2e-6,
                         'theta_fig_range': r['theta'], 'theta_tau': r['theta'] * 1e-5,
                         'theta_tau_err': abs(r['theta']) * 2e-6})
    return cfg, fits, prof


EXPECTED = {('S', 'full', 'm2'), ('S', 'b0', 'm1'), ('S', 'b0', 'm2')}


def test_fit_usable_rule():
    assert R.fit_usable(fit(1e-3, 'closed')) == (True, '')
    assert not R.fit_usable(fit(-1e-3, 'closed'))[0]                       # closed but negative
    assert not R.fit_usable(fit(5e-3, 'open_upper+disjoint', 1e-3, np.inf))[0]   # positive but open
    assert not R.fit_usable(fit(-0.011, 'open_lower+disjoint', -np.inf, -0.003))[0]
    assert not R.fit_usable(fit(np.inf, 'open_upper', 1e-3, np.inf))[0]
    assert not R.fit_usable(None)[0]


def test_profiles_figure_skips_failed_fits(tmp_path, monkeypatch):
    cfg, fits, prof = setup(tmp_path)
    seen = {}

    def fake_save(fig, stem, root, copy_dir):
        seen[os.path.basename(stem)] = [(ax.get_title(), len(ax.containers), [t.get_text() for t in ax.texts])
                                        for ax in fig.axes]
        return [stem]
    monkeypatch.setattr(R, 'save_figure', fake_save)
    marked = []
    R.figures(cfg, fits, prof, suffix='_x', marked=marked)
    assert {(s, sl, m) for s, sl, m, _ in marked} == EXPECTED
    for m in ('m1', 'm2'):
        panels = seen[f'ksz_ratio_t_profiles_{m}_x']
        for title, n_cont, texts in panels:
            s, sl = title.split(':')[0].split()
            failed = (s, sl, m) in EXPECTED
            assert n_cont == (1 if failed else 2)                           # y only, or y and theta tau
            assert any('temperature fit failed' in t for t in texts) == failed
            assert ('no usable kT' in title) == failed
    assert 'ksz_ratio_t_teff_x' in seen


def test_read_table_round_trip(tmp_path):
    rows = [{'a': 'x', 'theta': -0.011, 'lo': -np.inf, 'hi': np.inf, 's': 'open_lower+disjoint', 'b': True},
            {'a': 'y,z', 'theta': 1.5e-3, 'lo': 1e-3, 'hi': 2e-3, 's': 'closed', 'b': False}]
    p = str(tmp_path / 't.csv')
    with open(p, 'w') as f:
        f.write(R.csv_text(rows, 'note line one\nnote, two'))
    back = R.read_table(p)
    assert back[0]['theta'] == pytest.approx(-0.011) and back[0]['lo'] == -np.inf and back[0]['hi'] == np.inf
    assert back[1]['a'] == 'y,z' and back[0]['s'] == 'open_lower+disjoint'


def test_figures_only_mode(tmp_path):
    cfg, fits, prof = setup(tmp_path)
    fit_rows = [{'sample': k[0], 'selection': k[1], 'zero_v': k[2], 'map': k[3], 'range': k[4], 'theta': r['theta'],
                 'theta_lo_d1': r['lo_1'], 'theta_hi_d1': r['hi_1'], 'interval_d1': r['status_1']}
                for k, r in fits.items()]
    R.write_text(os.path.join(str(tmp_path), 'ksz_ratio_t.csv'), str(tmp_path), R.csv_text(fit_rows, 'n'))
    R.write_text(os.path.join(str(tmp_path), 'ksz_ratio_t_profiles.csv'), str(tmp_path), R.csv_text(prof, 'n'))
    before = {f: os.stat(os.path.join(tmp_path, f)).st_mtime_ns for f in os.listdir(tmp_path) if f.endswith('.csv')}
    copy = str(tmp_path / 'copy')
    marked = []
    w = R.figures_from_tables(cfg, '_fitguard', copy, marked)
    assert {(s, sl, m) for s, sl, m, _ in marked} == EXPECTED
    assert os.path.isfile(tmp_path / 'figures' / 'ksz_ratio_t_profiles_m1_fitguard.png')
    assert os.path.isfile(os.path.join(copy, 'ksz_ratio_t_profiles_m2_fitguard.pdf'))
    assert len(w) == 3 * 2 * 2
    assert before == {f: os.stat(os.path.join(tmp_path, f)).st_mtime_ns for f in before}
    with pytest.raises(FileExistsError):
        R.figures_from_tables(cfg, '_fitguard', copy)
    with pytest.raises(ValueError):
        R.figures_from_tables(cfg, '', copy)


def test_teff_guard(tmp_path, monkeypatch):
    """guard_teff lists every unusable fit as failed; without it the earlier behaviour (only open intervals)."""
    cfg, fits, prof = setup(tmp_path)
    seen = {}

    def fake_save(fig, stem, root, copy_dir):
        seen[os.path.basename(stem)] = [[t.get_text() for t in ax.texts] for ax in fig.axes]
        return [stem]
    monkeypatch.setattr(R, 'save_figure', fake_save)
    R.figures(cfg, fits, prof, suffix='_g', guard_teff=True)
    m1, m2 = seen['ksz_ratio_t_teff_g'][:2]
    assert [t for t in m1 if 'temperature fit failed' in t] == ['S subset_mean: temperature fit failed']
    assert len([t for t in m2 if 'temperature fit failed' in t]) == 2
    R.figures(cfg, fits, prof, suffix='_d')
    m1, m2 = seen['ksz_ratio_t_teff_d'][:2]
    assert m1 == [] and len(m2) == 2 and all('interval not closed' in t for t in m2)
    assert not R.fit_usable({'theta': 1e-3})[0]          # no Delta chi2 = 1 interval in the config
