"""Tests of the pure helpers of desi/spec_Y3/tsz_paper_outline_figures.py (the tSZ paper-outline figures).

Synthetic inputs only: no table is read and thumbstack is not imported. Covered: the tolerance helper, the one tau
rule, the NaN-safe flag, the temperature and ratio helpers, the sims.csv variant names, the record name, the
fractional change of F8, the continuous weights of the v2 filter (`DSigma_lensing`) against the central-hole v2 filter
(`DSigma_lensing_hole`) at r_h = 0 and their compensation, the continuum CAP (`diskring`) and central-hole CAP
(`diskring_hole`) weights, the CAP pixel weights, the row selection helpers and the sample labels.

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/test_tsz_paper_outline_figures.py
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)

import dsigma_lensing_hole as dlh  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    'tsz_paper_outline_figures', os.path.join(ROOT, 'desi', 'spec_Y3', 'tsz_paper_outline_figures.py'))
pof = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pof)


def test_within_absolute_and_relative():
    assert pof.within(0.6693, 0.669, 6e-4)
    assert not pof.within(0.6700, 0.669, 6e-4)
    assert pof.within(1.4471e-7, 1.447e-7, 1e-3, relative=True)
    assert not pof.within(1.450e-7, 1.447e-7, 1e-3, relative=True)
    assert not pof.within(np.nan, 0.0, 1.0)


def test_tau_style_one_rule():
    # denominator: not drawn below 1.5 sigma, open 1.5-3, filled from 3
    assert pof.tau_style(1.11, denominator=True) is None
    assert pof.tau_style(-0.12, denominator=True) is None
    assert pof.tau_style(1.5, denominator=True) == 'open'
    assert pof.tau_style(2.91, denominator=True) == 'open'
    assert pof.tau_style(3.0, denominator=True) == 'filled'
    assert pof.tau_style(-5.1, denominator=True) == 'filled'
    # numerator: always drawn
    assert pof.tau_style(1.11, denominator=False) == 'open'
    assert pof.tau_style(4.4, denominator=False) == 'filled'
    assert pof.tau_style(np.nan, denominator=False) is None
    snr_v2 = {'LRG_z1': 2.91, 'LRG_z2': 1.11, 'LRG_z3': 2.62, 'LRG_z4': 1.36, 'BGS': 3.88}
    assert tuple(s for s in pof.SAMPLES if pof.tau_style(snr_v2[s], True) is None) == \
        pof.TAU_FRACTION_NOT_DRAWN_EXPECTED


def test_is_true_guards_nan():
    assert pof.is_true(True) and pof.is_true('True') and pof.is_true(' true ') and pof.is_true(1.0)
    assert not pof.is_true(np.nan) and not pof.is_true(False) and not pof.is_true('False')
    assert not pof.is_true('') and not pof.is_true(0.0) and not pof.is_true(None)


def test_teff_and_ratio_with_error():
    assert pof.teff_kev(1.0e-7, 510.99895e-7) == pytest.approx(1.0)
    q, e = pof.ratio_with_error(2.0, 0.2, 4.0, 0.4)
    assert q == 0.5 and e == pytest.approx(np.hypot(0.05, 0.05))
    q, e = pof.ratio_with_error(2.0, 0.2, 4.0, 0.0)
    assert e == pytest.approx(0.05)


def test_sims_variant_suffix():
    names = ['lensfit_LRG_z3', 'lensfit_LRG_z4', 'paper', 'cap2e14_LRG_z3']
    assert pof.sims_variant('lensfit', 'LRG_z3', names) == 'lensfit_LRG_z3'
    assert pof.sims_variant('paper', 'LRG_z3', names) == 'paper'
    assert pof.sims_variant('lensfit', 'LRG_z1', ['lensfit', 'paper']) == 'lensfit'


def test_record_name():
    assert pof.record_name(None) == pof.RECORD_NAME
    assert pof.record_name(['F5', 'F3']) == 'paper_outline_figures_only_F3_F5.txt'


def test_fractional_change():
    f, e = pof.fractional_change(-1.84671e-08, 6.13791e-09, 1.44711e-07)
    assert f == pytest.approx(-0.12761, abs=1e-5)
    assert e == pytest.approx(0.042415, abs=1e-5)
    f, e = pof.fractional_change(1.0, 0.5, -2.0)
    assert f == -0.5 and e == 0.25


@pytest.mark.parametrize('a, b', [(2.5888, 3.1929), (5.6789, 6.3392), (0.74, 1.35)])
def test_v2_weight_matches_hole_weight_at_zero_hole_and_is_compensated(a, b):
    r = np.linspace(1e-3, 7.0, 3001)
    np.testing.assert_allclose(pof.v2_radial_weight(r, a, b), dlh.hole_radial_weight(r, a, b, 0.0), rtol=1e-12)
    num = quad(lambda x: pof.v2_radial_weight(x, a, b) * 2 * np.pi * x, 0, b, points=[a])[0]
    den = quad(lambda x: abs(pof.v2_radial_weight(x, a, b)) * 2 * np.pi * x, 0, b, points=[a])[0]
    assert abs(num) / den < 1e-10
    # the inner plateau is 2 ln(b/a) / (pi (b^2 - a^2)); nothing beyond b
    assert pof.v2_radial_weight(np.array([0.0]), a, b)[0] == pytest.approx(2 * np.log(b / a) / (np.pi * (b**2 - a**2)))
    assert pof.v2_radial_weight(np.array([b, b + 1]), a, b).tolist() == [0.0, 0.0]


@pytest.mark.parametrize('r_hole', [0.0, 1.9556, 2.5888])
def test_cap_continuum_weight(r_hole):
    R = 5.0
    r = np.linspace(0, 8, 80001)
    w = pof.cap_radial_weight(r, R, r_hole)
    r_out = np.sqrt(2 * R**2 - r_hole**2)
    # compensated: annulus area equals ring area
    num = quad(lambda x: pof.cap_radial_weight(np.array([x]), R, r_hole)[0] * 2 * np.pi * x, 0, 8,
               points=[v for v in (r_hole, R, r_out) if v > 0], limit=200)[0]
    assert abs(num) < 1e-8
    assert np.all(w[r > r_out] == 0)
    if r_hole > 0:
        assert np.all(w[r <= r_hole] == 0)
    else:
        assert w[0] == 1.0
    assert set(np.unique(w)) <= {-1.0, 0.0, 1.0}


def test_cap_pixel_weights_sum_to_zero():
    c = np.arange(-200, 201) * 0.05
    rad = np.hypot(*np.meshgrid(c, c, indexing='ij'))
    w = pof.cap_pixel_weights(rad, 5.0, 5.0 * np.sqrt(2))
    assert abs(w.sum()) < 1e-9 * np.abs(w).sum()
    assert np.all(w[rad <= 5.0] == 1.0)
    ring = w[(rad > 5.0) & (rad <= 5.0 * np.sqrt(2))]
    assert np.allclose(ring, ring[0]) and ring[0] == pytest.approx(-1.0, abs=5e-3)


def test_value_range_and_row_helpers():
    assert pof.value_range([1.0, np.nan, -2.0, 3.0]) == (-2.0, 3.0)
    assert all(np.isnan(pof.value_range([np.nan])))
    df = pd.DataFrame({'sample': ['LRG_z1', 'LRG_z1', 'BGS'], 'filter': ['a', 'b', 'a'], 'x': [1, 2, 3]})
    assert pof.one(df, sample='BGS', filter='a').x == 3
    assert len(pof.rows(df, 2, sample='LRG_z1')) == 2
    with pytest.raises(SystemExit):
        pof.one(df, sample='LRG_z1')
    with pytest.raises(SystemExit):
        pof.rows(df, 1, sample='LRG_z2')


def test_check_stops_on_failure(capsys):
    pof.check('passes', 0.377357, 0.377, pof.TOL_3DP)
    with pytest.raises(SystemExit):
        pof.check('fails', 0.39, 0.377, pof.TOL_3DP)
    out = capsys.readouterr().out
    assert '[PASS] passes' in out and '[FAIL] fails' in out


def test_samples_labels_and_colours():
    assert pof.SAMPLES == ('LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS')
    assert [pof.LABEL[s] for s in pof.SAMPLES] == ['LRG 1', 'LRG 2', 'LRG 3', 'LRG 4', 'BGS']
    assert len({pof.COLOUR[s] for s in pof.SAMPLES}) == 5
    assert pof.TARGET['LRG_z3'] == pof.TARGET['LRG_z4'] == 'LRG_z34'
    # no bare 'v2' in any filter label
    assert all('v2 filter' in lab or 'CAP' in lab for lab in pof.FILT_LABEL.values())


def test_module_does_not_import_thumbstack_at_top_level():
    assert not {'thumbstack', 'ts', 'dsigma_lensing', 'dl'} & set(vars(pof))
