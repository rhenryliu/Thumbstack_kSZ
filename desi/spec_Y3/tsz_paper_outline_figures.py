"""tsz_paper_outline_figures.py
=============================
Figures F1-F9 of the tSZ paper outline (``docs/tsz_paper_outline.md`` in the main checkout of ThumbStack_kSZ).

Plotting only: every number is read from tables already on disk under ``--tsz-root``
(``/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI``, "$TSZ" below), or, for F1, computed from
the filter-weight code of this repository; nothing is restacked and nothing needs a compute node. Every number is
provisional. Filters: the v2 filter (``DSigma_lensing``), the central-hole v2 filter (``DSigma_lensing_hole1.96``;
hole radius 1.96', the lensing bin edge 1.9556'; F2 also shows the 2.59' hole, ``DSigma_lensing_hole2.59``) at 1-6',
and the CAP (``diskring``) and central-hole CAP (``diskring_hole1.96``) at 5-15'. All sums are over the six bins
R0 >= 2.875'.

Mock-sample bands (F4, F6): over the lensing-consistent mock samples (``lensing_consistent == 1`` in
``headline_variants.csv``) of the three FLAMINGO runs where any exists; otherwise over the calibrated samples
(``calibrated == True``, HOD fits included), drawn hatched; otherwise no band.

tau rule (one rule, every figure): a quantity with tau in the DENOMINATOR (F3 tau fraction kept; F6 temperatures) is
drawn only if that tau has |S/N| >= 1.5 (TAU_DENOM_MIN_SNR), filled if |S/N| >= 3 and open below; otherwise a short
"tau < 1.5 sigma" note stands in its place. A quantity with tau in the NUMERATOR (F4 data over simulation in tau) is
drawn for every sample with its error, open if the data tau is below 3 sigma.

- F1 ``fig1_filters.png``: radial weight profiles of the v2 filter and the central-hole v2 filter for the bins
  R0 = 2.875' and 6.0', and of the CAP and the central-hole CAP at R = 5', with the hole radius and a 1.6'-FWHM
  Gaussian beam. Lines: the continuous weights of ``dsigma_lensing.py`` (docstring form) and
  ``dsigma_lensing_hole.hole_radial_weight``, and the continuum limit of the ``diskring`` / ``diskring_hole`` branches
  of ``thumbstack.py``. Checks on the pixel weights the pipeline uses (``delta_sigma_lensing_weights``,
  ``delta_sigma_lensing_hole_weights``, ``thumbstack.diskringHoleFilterW``), including their agreement with the drawn
  curves on the plateaus, and on the continuous forms; checks that hold by construction are marked so.
- F2 ``fig2_profiles.png``: y profiles against R0, one panel per sample, the v2 filter and the central-hole v2 filters
  (1.96' and 2.59'), fiducial y map (top) and CIB-deprojected y map (bottom), jackknife errors; from
  ``$TSZ/hole/compare/data_profiles.csv`` (the six summed bins) and ``data_sums.csv``; the bins inside 2.875' from the
  stack tables that hole_compare read (``$TSZ/stacks/{more_randoms,hole}_*/..._data-minus-random-s1+s2_none_{map}.csv``),
  checked against data_profiles.csv on the six common bins.
- F3 ``fig3_fraction_kept.png``: fraction kept by the 1.96' hole, data (y on both maps, tau) against the range over
  all simulated sample variants of each simulation; from ``$TSZ/hole/compare/retained_data.csv``,
  ``retained_data_vs_sims.csv`` and ``sims.csv``.
- F4 ``fig4_data_over_sim.png``: data over simulation (FLAMINGO L1_m9, standard lensing-calibrated sample ``lensfit``)
  for the v2 filter, outside the 1.96' hole and the inner part, in y (both maps) and tau (all five samples), with the
  mock-sample band (fiducial map) outside the hole; from ``$TSZ/hole/compare/headline.csv``, ``headline_variants.csv``,
  ``ratio_sums.csv``; the inner-part tau also recomputed from ``$TSZ/hole/teff_joint/teff_sums_r2.csv`` and
  ``$TSZ/hole/compare/sims.csv`` and checked against headline.csv.
- F5 ``fig5_scale.png``: data over simulation in y (fiducial map) against radius: 1-6' bins (v2 filter, 1.96' hole;
  ``$TSZ/hole/compare/ratio_bins.csv``) and 5-15' apertures (CAP, central-hole CAP;
  ``$TSZ/wide_hole/compare_widemask/ratio_bins.csv``), each against the like-for-like mock sample. Ported from
  ``scratch/tsz_summary_figs/fig21_scale_LRG1_BGS.py`` of the main checkout.
- F6 ``fig6_temperature.png``: k_B T_eff = m_e c^2 sum(y) / sum(tau) for the v2 filter, outside the 1.96' hole and
  the inner part, fiducial map, joint-jackknife errors (``err_b``), from ``$TSZ/hole/teff_joint/teff_sums_r2.csv``;
  against the same ratio of sums in the simulations from ``$TSZ/hole/compare/sims.csv`` (FLAMINGO L1_m9 ``lensfit`` as
  a line, the mock-sample band as in F4).
- F7 ``fig7_foreground_bound.png``: inner-part and outside-the-hole y over the simulation under each foreground model
  (sum route); from ``$TSZ/foreground_bound_r2/key_table.csv``.
- F8 ``fig8_radio_clean.png``: fractional change of y, radio-clean minus full sample, divided by the full-sample sum
  (the denominator's error is not propagated), fiducial map, v2 filter and 1.96' hole; from
  ``$TSZ/radio21/compare/differences.csv`` and ``sums.csv``.
- F9 ``fig9_validation.png``: each validation check as a factor on data over simulation against the factor that would
  close the v2-filter gap. Ported from ``scratch/tsz_summary_figs/fig25_checks.py`` (which reads no table: its numbers
  are quoted from ``docs/tsz_project_summary.md``); here the cluster row is read from
  ``$TSZ/cluster_check/cluster_check_summary.csv`` and the two hole rows from ``headline.csv`` /
  ``headline_variants.csv``; the other rows and the gap band stay quoted constants, each with its summary section.

Each figure has a known-answer check against a number quoted in the outline, the summary or the review. The checks,
the source files (size, mtime) and the values behind the main markers are printed and written to ``--record-dir``
(``paper_outline_figures.txt`` for a full run, ``paper_outline_figures_only_<F..>.txt`` for ``--only``). The script
stops at the first failed check, with a non-zero exit, and still writes the record, headed FAILED with the reason. It
writes only its own ``fig*.png`` files in ``--out-dir`` and the one record file.

Usage (rhliu_tSZ environment, from the repository root or anywhere)::

    python desi/spec_Y3/tsz_paper_outline_figures.py
    python desi/spec_Y3/tsz_paper_outline_figures.py --only F3 F5
"""

import argparse
import hashlib
import io
import subprocess
import sys
from contextlib import redirect_stdout
from datetime import datetime
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

#: the worktree root (dsigma_lensing.py, dsigma_lensing_hole.py, thumbstack.py); imported lazily in F1 / F2 only
REPO = Path(__file__).resolve().parents[2]
MAIN = Path('/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ')

TSZ_ROOT = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
OUT_DIR = str(MAIN / 'docs' / 'tsz_paper_outline_figs')
RECORD_DIR = str(MAIN / 'desi' / 'figures' / '2026-12' / '12-15' / 'tsz_paper_outline')
RECORD_NAME = 'paper_outline_figures.txt'

matplotlib.rcParams.update({
    'font.family': 'serif', 'font.serif': ['DejaVu Serif'],
    'mathtext.fontset': 'cm', 'text.usetex': False,
    'font.size': 11, 'axes.titlesize': 11, 'axes.labelsize': 11,
    'legend.fontsize': 8,
})

#: the five samples, in the fixed order of every figure
SAMPLES = ('LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS')
LABEL = {'LRG_z1': 'LRG 1', 'LRG_z2': 'LRG 2', 'LRG_z3': 'LRG 3', 'LRG_z4': 'LRG 4', 'BGS': 'BGS'}
#: one fixed colour per sample, as the sibling paper outline (SimulationStacker plot_paper_outline.py)
COLOUR = {'LRG_z1': 'C0', 'LRG_z2': 'C1', 'LRG_z3': 'C3', 'LRG_z4': 'C4', 'BGS': 'C2'}
#: simulated target and FLAMINGO snapshot of each sample (the snapshots of headline.csv)
TARGET = {'LRG_z1': 'LRG_z1', 'LRG_z2': 'LRG_z2', 'LRG_z3': 'LRG_z34', 'LRG_z4': 'LRG_z34', 'BGS': 'BGS'}
SNAP = {'LRG_z1': '67', 'LRG_z2': '62', 'LRG_z3': '57', 'LRG_z4': '57', 'BGS': '71'}
FLAMINGO_RUNS = ('FLAMINGO_L1_m9', 'FLAMINGO_fgas-8sigma', 'FLAMINGO_Jet_fgas-4sigma')
SIM_RUNS = FLAMINGO_RUNS + ('TNG300-1',)
RUN_LABEL = {'FLAMINGO_L1_m9': 'FLAMINGO L1_m9', 'FLAMINGO_fgas-8sigma': 'FLAMINGO fgas−8σ',
             'FLAMINGO_Jet_fgas-4sigma': 'FLAMINGO Jet fgas−4σ', 'TNG300-1': 'TNG300-1'}

V2, H196 = 'DSigma_lensing', 'DSigma_lensing_hole1.96'
H259 = 'DSigma_lensing_hole2.59'
INNER = 'inner_DSigma_lensing-minus-DSigma_lensing_hole1.96'   # teff_sums_r2.csv part name of the inner part
CAP, CAPH = 'diskring', 'diskring_hole1.96'
FILT_LABEL = {V2: 'v2 filter', H196: 'central-hole v2 filter (1.96′)', H259: 'central-hole v2 filter (2.59′)',
              CAP: 'CAP', CAPH: 'central-hole CAP (1.96′)'}
YFID, YCIB = 'y:nilc-fid', 'y:nilc-cib_b1.6_T24.0'
MAP_LABEL = {'nilc-fid': 'fiducial y map', 'nilc-cib_b1.6_T24.0': 'CIB-deprojected y map'}
#: filter colours inside a per-sample panel (fig21's Okabe-Ito choice)
FILT_COLOUR = {V2: '#000000', H196: '#D55E00', H259: '#0072B2', CAP: '#000000', CAPH: '#D55E00'}
FILT_MARKER = {V2: 'o', H196: 's', H259: '^', CAP: 'o', CAPH: 's'}
#: the three parts of F4 and F6: key, teff_sums_r2 part, title
PARTS = (('v2', V2, 'v2 filter'), ('hole', H196, 'outside the 1.96′ hole'),
         ('inner', INNER, 'inner part (v2 filter − hole)'))

R_MIN_SUM = 2.875                 # arcmin: every sum is over the six bins R0 >= this
R0_GRID = (1.0, 6.0, 9)           # the v2 filter's aperture radii (np.linspace)
BEAM_FWHM = 1.6                   # arcmin, the y maps' and the simulations' beam
ME_C2_KEV = 510.99895             # m_e c^2 [keV], as tsz_hole_teff_joint.py (run_r2.json)
#: the tau rule (module docstring): tau in a denominator is drawn only at |S/N| >= TAU_DENOM_MIN_SNR; any tau-based
#: point is filled at |S/N| >= TAU_SNR_FILLED and open below
TAU_DENOM_MIN_SNR = 1.5
TAU_SNR_FILLED = 3.0
#: the samples whose v2-filter tau the summary calls "not quotable" (LRG 2) or "not meaningful" (LRG 4); F3 checks that
#: the rule leaves out exactly these fractions kept
TAU_FRACTION_NOT_DRAWN_EXPECTED = ('LRG_z2', 'LRG_z4')

TOL_3DP = 6e-4                    # a value quoted to three decimals, with its rounding
TOL_2DP = 6e-3                    # two decimals
TOL_1DP = 6e-2                    # one decimal


##################################################################################
# Pure helpers (tested in tests/test_tsz_paper_outline_figures.py)

def within(found: float, expected: float, tol: float, relative: bool = False) -> bool:
    """True if ``found`` equals ``expected`` to ``tol`` (absolute, or relative to ``|expected|``).

    Args:
        found: The value read or computed.
        expected: The quoted value.
        tol: The tolerance.
        relative: Compare ``|found - expected| / |expected|`` with ``tol`` instead of ``|found - expected|``.

    Returns:
        Whether the check passes; False for a non-finite ``found``.
    """
    if not np.isfinite(found):
        return False
    diff = abs(found - expected)
    return bool(diff <= tol * abs(expected)) if relative else bool(diff <= tol)


def tau_style(snr: float, denominator: bool) -> Optional[str]:
    """How a tau-based point is drawn under the one tau rule.

    Args:
        snr: S/N of the tau that enters the quantity (for a denominator, that tau; for a numerator, the data tau).
        denominator: Whether tau is in the denominator (fraction kept, temperature).

    Returns:
        None (not drawn: tau in the denominator below TAU_DENOM_MIN_SNR, or a non-finite S/N), 'open'
        (|S/N| < TAU_SNR_FILLED) or 'filled'.
    """
    if not np.isfinite(snr):
        return None
    if denominator and abs(snr) < TAU_DENOM_MIN_SNR:
        return None
    return 'filled' if abs(snr) >= TAU_SNR_FILLED else 'open'


def is_true(value) -> bool:
    """A table flag as a bool: True only for True / 'True' / 'true' / 1; NaN and empty are False (not bool(NaN))."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return bool(np.isfinite(value) and value == 1)
    return str(value).strip().lower() == 'true'


def teff_kev(y: float, tau: float) -> float:
    """k_B T_eff = m_e c^2 y / tau [keV] (the ratio of sums)."""
    return ME_C2_KEV * y / tau


def ratio_with_error(data: float, data_err: float, sim: float, sim_err: float) -> Tuple[float, float]:
    """Data over simulation with the data and simulation errors in quadrature (as hole_compare's headline).

    Returns:
        (data / sim, sqrt((data_err / sim)^2 + (data sim_err / sim^2)^2)).
    """
    return data / sim, float(np.hypot(data_err / sim, data * sim_err / sim**2))


def sims_variant(variant: str, sample: str, names: Iterable[str]) -> str:
    """The sims.csv variant name of a headline variant: sims.csv appends the data sample for the LRG_z34 target
    ('lensfit_LRG_z3'), except for 'paper'; other targets use the plain name."""
    names = set(names)
    return f'{variant}_{sample}' if f'{variant}_{sample}' in names else variant


def fractional_change(diff: float, err: float, full_sum: float) -> Tuple[float, float]:
    """A difference and its error divided by the full-sample sum (no error propagated from the denominator).

    Args:
        diff: Selection minus full sample, summed over the six bins.
        err: Its joint-jackknife error.
        full_sum: The full-sample sum over the same bins, filter and map.

    Returns:
        (diff / full_sum, err / |full_sum|).
    """
    return diff / full_sum, err / abs(full_sum)


def v2_radial_weight(r: np.ndarray, a: float, b: float) -> np.ndarray:
    """Continuous weight per unit area of the v2 filter (``DSigma_lensing``) for the lensing bin [a, b].

    The form of the ``dsigma_lensing.py`` docstring,
    ``w(r) = [2 ln(b/a) (r < a); 2 ln(b/r) - 1 (a <= r < b); 0 (r >= b)] / (pi (b^2 - a^2))``.

    Args:
        r: Radii, in the units of a and b.
        a: Inner bin edge, > 0.
        b: Outer bin edge, > a.

    Returns:
        w(r), same shape as r, per unit area of the units of r.
    """
    r = np.asarray(r, dtype=float)
    w = np.where(r < a, 2.0 * np.log(b / a), np.where(r < b, 2.0 * np.log(b / np.maximum(r, a)) - 1.0, 0.0))
    return w / (np.pi * (b**2 - a**2))


def cap_radial_weight(r: np.ndarray, radius: float, r_hole: float = 0.0) -> np.ndarray:
    """Continuum limit of the CAP (``diskring``) or central-hole CAP (``diskring_hole``) weight.

    ``thumbstack.py`` gives weight 1 on r_h < r <= R (r <= R for the CAP) and minus the ratio of pixel counts on the
    ring R < r <= sqrt(2 R^2 - r_h^2); in the continuum the ring has the area of the annulus, so the ring weight is -1.

    Args:
        r: Radii, in the units of radius.
        radius: The aperture radius R.
        r_hole: The hole radius r_h (0 for the CAP).

    Returns:
        The dimensionless weight, same shape as r.
    """
    r = np.asarray(r, dtype=float)
    r_out = np.sqrt(2.0 * radius**2 - r_hole**2)
    inner = (r <= radius) & ((r > r_hole) if r_hole > 0 else True)
    ring = (r > radius) & (r <= r_out)
    return inner.astype(float) - ring.astype(float)


def cap_pixel_weights(radius_map: np.ndarray, r0: float, r1: float) -> np.ndarray:
    """Pixel weights of the CAP (``diskring``) as ``ThumbStack.aperturePhotometryFilter`` builds them.

    Disk ``radius <= r0`` with weight 1, ring ``r0 < radius <= r1`` with weight -(disk pixels)/(ring pixels), so the
    weights sum to zero exactly (the ``filterType == 'diskring'`` branch of thumbstack.py).

    Args:
        radius_map: Distance of each pixel from the centre.
        r0: Disk radius, in the units of radius_map.
        r1: Outer radius of the ring.

    Returns:
        The dimensionless weights, shape of radius_map.
    """
    in_disk = 1.0 * (radius_map <= r0)
    in_ring = 1.0 * (radius_map > r0) * (radius_map <= r1)
    in_ring *= np.sum(in_disk) / np.sum(in_ring)
    return in_disk - in_ring


def value_range(values: Iterable[float]) -> Tuple[float, float]:
    """(min, max) of the finite values; NaN, NaN if there are none."""
    v = np.asarray(list(values), dtype=float)
    v = v[np.isfinite(v)]
    return (float(v.min()), float(v.max())) if v.size else (np.nan, np.nan)


def record_name(only: Optional[Sequence[str]]) -> str:
    """The record file name: the full-run name, or one naming the figures of a partial (--only) run."""
    return RECORD_NAME if not only else RECORD_NAME.replace('.txt', f'_only_{"_".join(sorted(only))}.txt')


##################################################################################
# Record, checks and tables

class Context:
    """Run state: the tables root, output folders, the sources each figure read."""

    def __init__(self, tsz_root: str, out_dir: Path):
        self.root = Path(tsz_root)
        self.out_dir = out_dir
        self.sources: List[Path] = []

    def path(self, rel: str) -> Path:
        """Absolute path of a table under the tables root."""
        return self.root / rel

    def table(self, rel: str) -> pd.DataFrame:
        """Read (cached) a CSV under the tables root, comment lines skipped, and record it as a source."""
        p = self.path(rel)
        if p not in self.sources:
            self.sources.append(p)
        return _read_csv(str(p))

    def start(self, tag: str, title: str):
        """Begin a figure: reset its source list and print its heading."""
        self.sources = []
        print(f'\n{"=" * 100}\n{tag}: {title}')

    def finish(self, fig, name: str, extra_sources: Sequence[Path] = ()):
        """Save the figure, close it, and print its sources with size and mtime."""
        out = self.out_dir / name
        fig.savefig(out, dpi=150)
        plt.close(fig)
        print('  sources:')
        for p in list(self.sources) + list(extra_sources):
            print(f'    {file_info(p)}')
        print(f'  wrote {out}')


@lru_cache(maxsize=None)
def _read_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path, comment='#', low_memory=False)


def file_info(path: Path) -> str:
    """'path (size bytes, mtime)' of a file, or 'path (MISSING)'."""
    p = Path(path)
    if not p.exists():
        return f'{p} (MISSING)'
    st = p.stat()
    return f'{p} ({st.st_size} bytes, mtime {datetime.fromtimestamp(st.st_mtime):%Y-%m-%d %H:%M:%S})'


def check(name: str, found: float, expected: float, tol: float, relative: bool = False, note: str = ''):
    """Print a known-answer check line and stop the run if it fails.

    Args:
        name: What is checked.
        found: The value from the tables.
        expected: The quoted value.
        tol: Tolerance (absolute unless ``relative``).
        relative: Relative tolerance.
        note: Where the quoted value comes from.
    """
    ok = within(found, expected, tol, relative)
    kind = 'rel' if relative else 'abs'
    print(f'  CHECK [{"PASS" if ok else "FAIL"}] {name}: expected {expected:.6g}, found {found:.6g} '
          f'(tol {tol:g} {kind}){"; " + note if note else ""}')
    if not ok:
        raise SystemExit(f'known-answer check failed: {name}')


def check_true(name: str, ok: bool, detail: str):
    """Print a pass/fail check that is not a number against a quoted value; stop if it fails."""
    print(f'  CHECK [{"PASS" if ok else "FAIL"}] {name}: {detail}')
    if not ok:
        raise SystemExit(f'known-answer check failed: {name}')


def check_all(name: str, failures: List[str], n: int, detail: str):
    """A check accumulated over ``n`` comparisons: passes when ``failures`` is empty; else lists them and stops."""
    check_true(name, not failures, f'{n - len(failures)} of {n} agree; {detail}'
               + (f'; failures: {"; ".join(failures[:5])}' if failures else ''))


def rows(df: pd.DataFrame, n: Optional[int] = None, **eq) -> pd.DataFrame:
    """Rows of ``df`` whose columns equal the given values; stop unless exactly ``n`` (if given) match."""
    m = np.ones(len(df), dtype=bool)
    for col, val in eq.items():
        m &= (df[col] == val).values
    out = df[m]
    if n is not None and len(out) != n:
        raise SystemExit(f'expected {n} rows for {eq}, found {len(out)}')
    return out


def one(df: pd.DataFrame, **eq) -> pd.Series:
    """The single row of ``df`` matching ``eq``."""
    return rows(df, 1, **eq).iloc[0]


def sample_axis(ax, ylabel: str, xlabels: Optional[Dict[str, str]] = None):
    """Samples on the x axis in the fixed order, tick labels in each sample's colour."""
    ax.set_xticks(range(len(SAMPLES)))
    ax.set_xticklabels([(xlabels or {}).get(s, LABEL[s]) for s in SAMPLES])
    for t, s in zip(ax.get_xticklabels(), SAMPLES):
        t.set_color(COLOUR[s])
    ax.set_xlim(-0.6, len(SAMPLES) - 0.4)
    ax.set_ylabel(ylabel)


def ratio_line(ax, value: float = 1.0):
    """The thin reference line at ratio = 1 (or at ``value``)."""
    ax.axhline(value, color='0.5', lw=0.8, zorder=0)


def not_calibrated_labels(flags: Dict[str, bool]) -> Dict[str, str]:
    """Tick labels marking the samples whose reference mock sample is not calibrated (from the tables)."""
    return {s: f'{LABEL[s]}\n(not calibrated)' for s, ok in flags.items() if not ok}


def mock_band(hv: pd.DataFrame, sample: str) -> Tuple[str, pd.DataFrame]:
    """The mock samples of a band (F4, F6): lensing-consistent ones of the three FLAMINGO runs, else calibrated ones.

    Args:
        hv: headline_variants.csv.
        sample: The data sample.

    Returns:
        (kind, rows): kind 'lensing-consistent', 'calibrated' or 'none'; rows of hv (sim, variant, flags, ratios).
    """
    sims = [f'{run}_{SNAP[sample]}' for run in FLAMINGO_RUNS]
    v = hv[(hv['sample'] == sample) & hv.sim.isin(sims)]
    lc = v[[is_true(x) for x in v.lensing_consistent]]
    if len(lc):
        return 'lensing-consistent', lc
    cal = v[[is_true(x) for x in v.calibrated]]
    if len(cal):
        return 'calibrated', cal
    return 'none', v.iloc[:0]


def variant_list(df: pd.DataFrame, sample: str) -> str:
    """'run/variant' names of the rows of a band, for the record."""
    return ', '.join(sorted(f'{sim.replace("FLAMINGO_", "").rsplit("_", 1)[0]}/{var}'
                            for sim, var in zip(df.sim, df.variant)))


def draw_band(ax, x: float, kind: str, lo: float, hi: float, half: float = 0.36):
    """A mock-sample band at x: solid grey for lensing-consistent samples, hatched for calibrated ones."""
    if kind == 'lensing-consistent':
        ax.add_patch(plt.Rectangle((x - half, lo), 2 * half, hi - lo, color='0.82', lw=0, zorder=0))
    elif kind == 'calibrated':
        ax.add_patch(plt.Rectangle((x - half, lo), 2 * half, hi - lo, facecolor='none', edgecolor='0.6',
                                   hatch='////', lw=0.0, zorder=0))


def band_legend_handles(what: str) -> List[Patch]:
    """Legend entries of the two band kinds."""
    return [Patch(color='0.82', label=f'lensing-consistent mock samples, 3 FLAMINGO runs{what}'),
            Patch(facecolor='none', edgecolor='0.6', hatch='////',
                  label=f'no lensing-consistent sample: calibrated samples{what}')]


def report_outside(ax, label: str, x: float, value: float, err: float):
    """Print a point whose central value or error bar leaves the axis limits."""
    lo, hi = ax.get_ylim()
    if value < lo or value > hi:
        print(f'  OUTSIDE the axis ({lo:.2f}, {hi:.2f}): {label} central value {value:+.3f}')
    elif value - err < lo or value + err > hi:
        print(f'  error bar clipped by the axis ({lo:.2f}, {hi:.2f}): {label} {value:+.3f} ± {err:.3f}')


##################################################################################
# F1: the filters

def fig1_filters(ctx: Context):
    """F1: radial weights of the v2 filter, the central-hole v2 filter, the CAP and the central-hole CAP."""
    ctx.start('F1', 'filter weights: v2 filter, central-hole v2 filter (1.96′), CAP and central-hole CAP at R = 5′')
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    from scipy.integrate import quad
    import dsigma_lensing as dl
    import dsigma_lensing_hole as dlh
    import thumbstack as ts   # for diskringHoleFilterW and diskringHoleReferenceEdges (the pipeline's own code)

    r0s = np.linspace(*R0_GRID)
    edges = dl.bins_from_geomean_monotonic(r0s, pick='geom')[0]
    check_true('lensing edges = the central-hole CAP reference edges (thumbstack.diskringHoleReferenceEdges)',
               np.array_equal(edges, ts.diskringHoleReferenceEdges()), np.array2string(edges, precision=4))
    h = float(edges[2])
    check('hole radius = lensing edge 2 (arcmin)', h, 1.96, 0.005, note='HOLE_EDGE_TOL of thumbstack.py')
    bins = {2.875: 3, 6.0: 8}

    # Continuous weights: the v2 filter (dsigma_lensing docstring form) and the central-hole v2 filter
    # (dsigma_lensing_hole.hole_radial_weight); at r_h = 0 the latter must be the former.
    r = np.linspace(0.0, 7.6, 7601)
    w_cont = {}
    for r0, i in bins.items():
        a, b = edges[i], edges[i + 1]
        w_v2 = v2_radial_weight(r, a, b)
        pos = r > 0   # hole_radial_weight counts r = r_h = 0 as inside the hole (a single point)
        check_true(f'v2 weight = hole_radial_weight at r_h = 0 (R0 = {r0}′), r > 0',
                   np.allclose(w_v2[pos], dlh.hole_radial_weight(r[pos], a, b, 0.0), rtol=1e-12, atol=0),
                   'rtol 1e-12')
        w_h = dlh.hole_radial_weight(r, a, b, h)
        w_cont[r0] = (a, b, w_v2, w_h)
        for lab, fn in (('v2 filter', lambda x: v2_radial_weight(x, a, b)),
                        ('central-hole v2 filter', lambda x: dlh.hole_radial_weight(x, a, b, h))):
            pts = sorted({h, a, b} if 'hole' in lab else {a, b})
            num = quad(lambda x: fn(x) * 2 * np.pi * x, 0.0, b, points=pts, limit=200)[0]
            den = quad(lambda x: abs(fn(x)) * 2 * np.pi * x, 0.0, b, points=pts, limit=200)[0]
            check_true(f'continuous {lab}, R0 = {r0}′: compensated, |∫w d²r| / ∫|w| d²r < 1e-9',
                       abs(num) / den < 1e-9, f'{abs(num) / den:.1e}')
        check_true(f'(by construction) continuous central-hole v2 filter, R0 = {r0}′: w = 0 exactly for r <= r_h',
                   np.all(w_h[r <= h] == 0.0), f'{np.sum(r <= h)} radii')

    # Pixel weights the pipeline uses, on a 0.25' grid (ThumbStack's stamps): compensated to rounding, exactly zero for
    # pixels wholly inside the hole (both by construction), and equal to the drawn curves on their plateaus.
    pix, half = 0.25, 27
    W = dl.delta_sigma_lensing_weights(half, pix, edges)
    Wh, valid = dlh.delta_sigma_lensing_hole_weights(half, pix, edges, h)
    c = np.arange(-half, half + 1) * pix
    xx, yy = np.meshgrid(c, c, indexing='ij')
    r_far = np.hypot(np.abs(xx) + pix / 2, np.abs(yy) + pix / 2)
    r_near = np.hypot(np.maximum(np.abs(xx) - pix / 2, 0), np.maximum(np.abs(yy) - pix / 2, 0))
    for r0, i in bins.items():
        a, b = edges[i], edges[i + 1]
        for lab, w in (('v2 filter', W[i]), ('central-hole v2 filter', Wh[i])):
            rel = abs(w.sum()) / np.abs(w).sum()
            check_true(f'(by construction) pixel weights, {lab}, R0 = {r0}′: sum / sum|w| < 1e-10', rel < 1e-10,
                       f'{rel:.1e}')
        inside = r_far <= h
        check_true(f'(by construction) pixel weights, central-hole v2 filter, R0 = {r0}′: exactly zero inside the hole',
                   bool(valid[i]) and np.all(Wh[i][inside] == 0.0), f'{inside.sum()} pixels with r_far <= r_h')
        # plateaus: pixels wholly inside r < a (v2 filter) and wholly inside r_h < r < a (hole filter)
        plat_v2 = r_far <= a
        plat_h = (r_near >= h) & (r_far <= a)
        exp_v2 = float(v2_radial_weight(np.array([0.5 * a]), a, b)[0])
        exp_h = float(dlh.hole_radial_weight(np.array([0.5 * (h + a)]), a, b, h)[0])
        dev_v2 = np.max(np.abs(W[i][plat_v2] / exp_v2 - 1))
        dev_h = np.max(np.abs(Wh[i][plat_h] / exp_h - 1)) if plat_h.any() else np.nan
        check_true(f'pixel weights = drawn curve on the inner plateau, v2 filter, R0 = {r0}′ (rel < 1e-3)',
                   dev_v2 < 1e-3, f'{plat_v2.sum()} pixels, max relative difference {dev_v2:.1e}')
        if plat_h.any():
            check_true(f'pixel weights = drawn curve on the plateau r_h < r < a, central-hole v2 filter, R0 = {r0}′ '
                       f'(rel < 1e-3)', dev_h < 1e-3, f'{plat_h.sum()} pixels, max relative difference {dev_h:.1e}')
        else:
            print(f'  reported: central-hole v2 filter, R0 = {r0}′: no pixel lies wholly in r_h < r < a on the 0.25′ grid')
        # the slope inside the bin: pixel ring means against the continuous curve (pixel smoothing, reported)
        rc = np.hypot(xx, yy)
        p_mid = 0.5 * (a + b)
        got = [W[i][np.abs(rc - p_mid) < pix].mean(), Wh[i][np.abs(rc - p_mid) < pix].mean()]
        cont = [v2_radial_weight(np.array([p_mid]), a, b)[0], dlh.hole_radial_weight(np.array([p_mid]), a, b, h)[0]]
        print(f'  reported: R0 = {r0}′, pixel ring means at r = {p_mid:.3f}′ (inside the bin, smoothed by the 0.25′ '
              f'pixels): v2 filter {got[0]:.5f} vs {cont[0]:.5f}, central-hole {got[1]:.5f} vs {cont[1]:.5f} arcmin^-2')

    # CAP and central-hole CAP at R = 5' on a fine grid (0.02'), thumbstack's arithmetic.
    R = 5.0
    pix_c, half_c = 0.02, 380
    cc = np.arange(-half_c, half_c + 1) * pix_c
    rad = np.hypot(*np.meshgrid(cc, cc, indexing='ij'))
    w_cap = cap_pixel_weights(rad, R, R * np.sqrt(2.0))
    w_caph, n_ann = ts.diskringHoleFilterW(rad, h, R, np.sqrt(2.0 * R**2 - h**2))
    for lab, w in (('CAP', w_cap), ('central-hole CAP', w_caph)):
        rel = abs(w.sum()) / np.abs(w).sum()
        check_true(f'(by construction) pixel weights, {lab}, R = 5′: sum / sum|w| < 1e-12', rel < 1e-12, f'{rel:.1e}')
    check_true('(by construction) pixel weights, central-hole CAP: exactly zero for r <= r_h',
               np.all(w_caph[rad <= h] == 0.0), f'{np.sum(rad <= h)} pixels')
    ring_cap = w_cap[(rad > R) & (rad <= R * np.sqrt(2))][0]
    ring_caph = w_caph[(rad > R) & (rad <= np.sqrt(2 * R**2 - h**2))][0]
    for lab, v in (('CAP', ring_cap), ('central-hole CAP', ring_caph)):
        check_true(f'pixel ring weight = drawn continuum value -1, {lab}, 0.02′ grid (rel < 1e-3)',
                   abs(v + 1) < 1e-3, f'{v:.5f}')
    print(f'  reported: outer radii of the rings {R * np.sqrt(2):.3f}′ (CAP) and {np.sqrt(2 * R**2 - h**2):.3f}′ '
          f'(central-hole CAP)')
    for lab, rh in (('CAP', 0.0), ('central-hole CAP', h)):
        r_out = np.sqrt(2 * R**2 - rh**2)
        num = np.pi * (R**2 - rh**2) - np.pi * (r_out**2 - R**2)
        check_true(f'(by construction) continuum {lab}: annulus area = ring area', abs(num) < 1e-12,
                   f'{num:.1e} arcmin^2')

    sigma = BEAM_FWHM / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    beam = np.exp(-0.5 * r**2 / sigma**2)

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    ax = axes[0]
    peak = 0.0
    for r0, ls in ((2.875, '-'), (6.0, '--')):
        a, b, w_v2, w_h = w_cont[r0]
        ax.plot(r, w_v2, ls, color=FILT_COLOUR[V2], lw=2.6, label=f'v2 filter, $R_0$ = {r0:g}′')
        ax.plot(r, w_h, ls, color=FILT_COLOUR[H196], lw=1.3, label=f'central-hole v2 filter, $R_0$ = {r0:g}′')
        peak = max(peak, np.max(np.abs(w_v2)), np.max(np.abs(w_h)))
        print(f'  plotted: R0 = {r0}′, bin [{a:.4f}, {b:.4f}]′: v2 filter w(0) = {w_v2[0]:.5f}, '
              f'central-hole v2 filter w(r_h < r < a) = {dlh.hole_radial_weight(np.array([0.5 * (h + a)]), a, b, h)[0]:.5f}, '
              f'min w (v2, hole) = {w_v2.min():.5f}, {w_h.min():.5f} arcmin^-2')
        ax.axvspan(a, b, color='0.92', lw=0, zorder=0)
    ax.plot(r, beam * peak, ':', color='0.45', lw=1.2, label='beam, 1.6′ FWHM (scaled)')
    axes[1].plot(r, beam, ':', color='0.45', lw=1.2, label='beam, 1.6′ FWHM (scaled)')
    ax.set_ylabel(r'$w(r)$ [arcmin$^{-2}$]')
    ax.set_title('lensing bins (grey) at $R_0$ = 2.875′ and 6′', fontsize=10)
    ax = axes[1]
    ax.plot(r, cap_radial_weight(r, R), '-', color=FILT_COLOUR[CAP], lw=2.6, label='CAP, $R$ = 5′')
    ax.plot(r, cap_radial_weight(r, R, h), '-', color=FILT_COLOUR[CAPH], lw=1.3, label='central-hole CAP, $R$ = 5′')
    ax.set_ylabel(r'$w(r)$ (dimensionless)')
    ax.set_ylim(-1.35, 1.35)
    ax.set_title('CAP: disk minus equal-area ring', fontsize=10)
    for ax in axes:
        ax.axvline(h, color='0.3', lw=0.9, ls='-.')
        ax.axhline(0.0, color='0.5', lw=0.8, zorder=0)
        ax.set_xlim(0, 7.6)
        ax.set_xlabel(r'$r$ [arcmin]')
    axes[0].text(h, axes[0].get_ylim()[1] * 0.95, ' hole radius 1.96′', fontsize=8, va='top', color='0.3')
    axes[1].text(h, 1.28, ' hole radius 1.96′', fontsize=8, va='top', color='0.3')
    axes[0].legend(loc='lower right', frameon=False, fontsize=7.5)
    axes[1].legend(loc='lower left', frameon=False)
    fig.tight_layout()
    ctx.finish(fig, 'fig1_filters.png',
               [REPO / 'dsigma_lensing.py', REPO / 'dsigma_lensing_hole.py', REPO / 'thumbstack.py'])


##################################################################################
# F2: profiles

def stack_profile_path(ctx: Context, sample: str, filt: str, ymap: str) -> Path:
    """The stack table hole_compare read for a sample, filter and y map (full sample, data minus random-s1+s2)."""
    folder = f'more_randoms_{sample}_{filt}' if filt == V2 else f'hole_{sample}_{filt}'
    return ctx.path(f'stacks/{folder}/DESIY3_{sample}_data-minus-random-s1+s2_none_{ymap}.csv')


def fig2_profiles(ctx: Context):
    """F2: y profiles of the five samples with the three filters, on the two y maps."""
    ctx.start('F2', 'y profiles, v2 filter and central-hole v2 filters (1.96′, 2.59′), fiducial and CIB-deprojected')
    prof = ctx.table('hole/compare/data_profiles.csv')
    sums = ctx.table('hole/compare/data_sums.csv')
    r0s = np.linspace(*R0_GRID)
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    import dsigma_lensing as dl
    edges = dl.bins_from_geomean_monotonic(r0s, pick='geom')[0]
    lo_edge = edges[np.searchsorted(r0s, R_MIN_SUM)]
    s = one(sums, sample='LRG_z1', selection='full', filter=V2, route=YFID)
    check('LRG 1 v2-filter sum, fiducial map, R0 >= 2.875′', float(s.sum_outer), 1.447e-7, 1e-3, relative=True,
          note='data_sums.csv; outline table 1.45e-7')
    maps = ('nilc-fid', 'nilc-cib_b1.6_T24.0')
    filts = (V2, H196, H259)
    fig, axes = plt.subplots(2, 5, figsize=(15, 6.4), sharex=True, sharey=True)
    extra, fails, n = [], [], 0
    max_dev = 0.0
    for row, ymap in enumerate(maps):
        route = f'y:{ymap}'
        for col, sample in enumerate(SAMPLES):
            ax = axes[row, col]
            ax.axvspan(lo_edge, edges[-1], color='0.93', lw=0, zorder=0)
            for k, filt in enumerate(filts):
                p = rows(prof, 6, sample=sample, selection='full', filter=filt, route=route).sort_values('R0_arcmin')
                st_path = stack_profile_path(ctx, sample, filt, ymap)
                extra.append(st_path)
                st = pd.read_csv(st_path)
                common = st[st.RApArcmin >= R_MIN_SUM - 1e-9].sort_values('RApArcmin')
                n += 1
                if not np.allclose(common.RApArcmin.values, p.R0_arcmin.values):
                    fails.append(f'{sample} {filt} {ymap}: radii differ')
                    continue
                dev = np.max(np.abs(common['mean'].values / p['value'].values - 1))
                deve = np.max(np.abs(common['err_jk'].values / p['err_jk'].values - 1))
                max_dev = max(max_dev, dev, deve)
                ssum = one(sums, sample=sample, selection='full', filter=filt, route=route)
                if dev > 1e-5 or deve > 1e-5:
                    fails.append(f'{sample} {filt} {ymap}: stack vs data_profiles {max(dev, deve):.1e}')
                if not within(p['value'].sum(), float(ssum.sum_outer), 1e-4, relative=True):
                    fails.append(f'{sample} {filt} {ymap}: six-bin sum {p["value"].sum():.6g} vs {ssum.sum_outer:.6g}')
                dx = (k - 1) * 0.07
                ax.errorbar(st.RApArcmin + dx, st['mean'] / 1e-8, st['err_jk'] / 1e-8, fmt=FILT_MARKER[filt],
                            ms=3.5, lw=1.0, capsize=0, color=FILT_COLOUR[filt],
                            label=FILT_LABEL[filt] if (row, col) == (0, 0) else None)
                print(f'  plotted: {LABEL[sample]:6s} {MAP_LABEL[ymap]:22s} {FILT_LABEL[filt]:32s} '
                      f'R0 = {np.round(st.RApArcmin.values, 3).tolist()}′; y/1e-8 = '
                      f'{np.round(st["mean"].values / 1e-8, 3).tolist()}; sum(R0>=2.875′) = {ssum.sum_outer:.4g} '
                      f'± {ssum.err_jk:.2g} (S/N {ssum.snr:.1f})')
            ax.axhline(0.0, color='0.5', lw=0.8, zorder=0)
            if row == 0:
                ax.set_title(LABEL[sample], color=COLOUR[sample])
            if row == 1:
                ax.set_xlabel(r'$R_0$ [arcmin]')
        axes[row, 0].set_ylabel(f'{MAP_LABEL[ymap]}\n' + r'filtered $y$ [$10^{-8}$]')
    check_all('stack tables reproduce data_profiles.csv on the six common bins (values and errors, rel 1e-5) and '
              'the six-bin sums equal data_sums sum_outer (rel 1e-4)', fails, n,
              f'max relative difference {max_dev:.1e} over 5 samples x 3 filters x 2 maps')
    axes[0, 0].legend(loc='lower right', frameon=False, fontsize=7.5)
    axes[0, 0].set_xlim(0.6, 6.4)
    fig.text(0.995, 0.005, 'shaded: the six bins summed (R0 ≥ 2.875′)', ha='right', va='bottom', fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    ctx.finish(fig, 'fig2_profiles.png', sorted(set(extra)))


##################################################################################
# F3: fraction kept

def tau_snr(ctx: Context) -> Dict[Tuple[str, str], float]:
    """S/N of each sample's tau sum per part (v2, hole, inner), from teff_sums_r2.csv (fiducial-map rows)."""
    t = ctx.table('hole/teff_joint/teff_sums_r2.csv')
    return {(s, key): float(one(t, sample=s, ymap='nilc-fid', part=part).tau_snr_joint)
            for s in SAMPLES for key, part, _ in PARTS}


def print_tau_rule(snr: Dict[Tuple[str, str], float]):
    """Print the tau rule and every sample's tau S/N per part."""
    print(f'  tau rule: tau in a denominator drawn only at |S/N| >= {TAU_DENOM_MIN_SNR} (else "τ < 1.5σ" note); '
          f'filled at |S/N| >= {TAU_SNR_FILLED}, open below; tau in a numerator always drawn, open below '
          f'{TAU_SNR_FILLED}. tau S/N (v2 filter / outside the 1.96′ hole / inner part): '
          + '; '.join(f'{LABEL[s]} {snr[(s, "v2")]:.2f} / {snr[(s, "hole")]:.2f} / {snr[(s, "inner")]:.2f}'
                      for s in SAMPLES))


def fig3_fraction_kept(ctx: Context):
    """F3: fraction kept by the 1.96' hole, data against the simulated ranges per simulation."""
    ctx.start('F3', 'fraction kept by the 1.96′ hole (central-hole v2 filter sum / v2 filter sum)')
    ret = ctx.table('hole/compare/retained_data.csv')
    vs = ctx.table('hole/compare/retained_data_vs_sims.csv')
    sims = ctx.table('hole/compare/sims.csv')
    snr = tau_snr(ctx)
    print_tau_rule(snr)
    snr_v2 = {}
    data = {}
    for s in SAMPLES:
        for route, conv in ((YFID, None), (YCIB, None), ('tau', 'catalogue_mean')):
            kw = dict(sample=s, selection='full', filter=H196, route=route)
            r = one(ret, **kw) if conv is None else one(ret, convention=conv, **kw)
            data[(s, route)] = (float(r.fraction), float(r.fraction_err_joint))
            if route == 'tau':
                snr_v2[s] = float(r.snr_sum_v2)
    mism = [f'{s}: {snr_v2[s]:.3f} vs {snr[(s, "v2")]:.3f}' for s in SAMPLES
            if not within(snr_v2[s], snr[(s, 'v2')], 1e-3, relative=True)]
    check_all('v2-filter tau S/N: retained_data.csv snr_sum_v2 = teff_sums_r2.csv tau_snr_joint', mism, len(SAMPLES),
              'rel 1e-3')
    not_drawn = tuple(s for s in SAMPLES if tau_style(snr_v2[s], denominator=True) is None)
    check_true(f'tau fraction not drawn (denominator: v2-filter tau |S/N| < {TAU_DENOM_MIN_SNR}) = the summary\'s list',
               not_drawn == TAU_FRACTION_NOT_DRAWN_EXPECTED, f'{[LABEL[s] for s in not_drawn]}')
    check('LRG 1 fraction kept, y fiducial', data[('LRG_z1', YFID)][0], 0.669, TOL_3DP, note='outline table')
    check('LRG 1 fraction kept error, y fiducial', data[('LRG_z1', YFID)][1], 0.019, TOL_3DP, note='outline table')
    check('LRG 1 fraction kept, tau', data[('LRG_z1', 'tau')][0], 0.50, TOL_2DP, note='summary section 4.5')
    check('LRG 1 fraction kept error, tau', data[('LRG_z1', 'tau')][1], 0.10, TOL_2DP, note='summary section 4.5')

    # simulated fractions: every variant of every simulation at the sample's snapshot
    sim_rng, fails, n = {}, [], 0
    for s in SAMPLES:
        for q, route in (('y', YFID), ('tau', 'tau')):
            kw = dict(sample=s, selection='full', filter=H196, route=route)
            v = rows(vs, None, **kw)
            if q == 'tau':
                v = v[v.convention == 'catalogue_mean']
            for run in SIM_RUNS:
                vv = v[v.sim.str.rsplit('_', n=1).str[0] == run]
                if len(vv) == 0:
                    raise SystemExit(f'no simulated fractions for {s} {run} {route}')
                sim_rng[(s, q, run)] = value_range(vv.sim_fraction)
            # retained_data_vs_sims against sims.csv (the simulation summary's own fractions)
            col = 'y_fraction' if q == 'y' else 'tau_fraction'
            m = sims[(sims.target == TARGET[s]) & (sims.group == 'full') & (sims['filter'] == H196)]
            vk = v.assign(variant_key=[sims_variant(x, s, m.variant) for x in v.variant])
            mg = vk.merge(m[['sim', 'variant', col]].rename(columns={'variant': 'variant_key'}),
                          on=['sim', 'variant_key'], how='left')
            n += 1
            if not mg[col].notna().all():
                fails.append(f'{s} {q}: {int(mg[col].isna().sum())} variants missing from sims.csv')
            else:
                dev = np.max(np.abs(mg.sim_fraction.values / mg[col].values - 1))
                if not dev < 1e-5:
                    fails.append(f'{s} {q}: max relative difference {dev:.1e}')
    check_all('retained_data_vs_sims simulated fractions = sims.csv y_fraction / tau_fraction (rel 1e-5)', fails, n,
              'per sample and quantity, all simulations and variants')
    lo = min(sim_rng[('LRG_z1', 'y', run)][0] for run in SIM_RUNS)
    hi = max(sim_rng[('LRG_z1', 'y', run)][1] for run in SIM_RUNS)
    check('LRG 1 simulated y fraction, minimum over simulations and variants', lo, 0.28, TOL_2DP, note='outline 5.2')
    check('LRG 1 simulated y fraction, maximum over simulations and variants', hi, 0.52, TOL_2DP, note='outline 5.2')

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9), sharey=True)
    run_style = {run: (g, dx) for run, g, dx in zip(SIM_RUNS, ('0.1', '0.35', '0.6', '0.8'),
                                                       (-0.33, -0.25, -0.17, -0.09))}
    for ax, q in zip(axes, ('y', 'tau')):
        for i, s in enumerate(SAMPLES):
            for run in SIM_RUNS:
                g, dx = run_style[run]
                a, b = sim_rng[(s, q, run)]
                ax.plot([i + dx, i + dx], [a, b], '-', color=g, lw=4, solid_capstyle='butt')
            if q == 'y':
                for route, mfc, dx in ((YFID, COLOUR[s], 0.08), (YCIB, 'white', 0.22)):
                    f, e = data[(s, route)]
                    ax.errorbar(i + dx, f, e, fmt='o', ms=5, mfc=mfc, mec=COLOUR[s], color=COLOUR[s], lw=1.2,
                                capsize=0)
            else:
                style = tau_style(snr_v2[s], denominator=True)
                if style is None:
                    ax.text(i + 0.15, 0.62, 'τ < 1.5σ', ha='center', va='bottom', fontsize=8, color=COLOUR[s])
                else:
                    f, e = data[(s, 'tau')]
                    ax.errorbar(i + 0.15, f, e, fmt='D', ms=5, mfc=COLOUR[s] if style == 'filled' else 'white',
                                mec=COLOUR[s], color=COLOUR[s], lw=1.2, capsize=0)
            line = f'  plotted: {LABEL[s]:6s} {q:3s}: '
            if q == 'y':
                line += (f'data fiducial {data[(s, YFID)][0]:.3f} ± {data[(s, YFID)][1]:.3f}, CIB-deprojected '
                         f'{data[(s, YCIB)][0]:.3f} ± {data[(s, YCIB)][1]:.3f}')
            else:
                style = tau_style(snr_v2[s], denominator=True)
                line += (f'not drawn ("τ < 1.5σ"), value {data[(s, "tau")][0]:.3f} ± {data[(s, "tau")][1]:.3f}'
                         if style is None else
                         f'data {data[(s, "tau")][0]:.3f} ± {data[(s, "tau")][1]:.3f} ({style})') + \
                    f' (v2-filter τ S/N {snr_v2[s]:.2f})'
            line += '; simulated ' + ', '.join(f'{RUN_LABEL[run]} {sim_rng[(s, q, run)][0]:.3f}-'
                                               f'{sim_rng[(s, q, run)][1]:.3f}' for run in SIM_RUNS)
            print(line)
        ratio_line(ax)
        sample_axis(ax, 'fraction kept by the 1.96′ hole' if q == 'y' else '')
    axes[0].set_title('Compton-$y$', fontsize=10)
    axes[1].set_title(r'optical depth $\tau$', fontsize=10)
    axes[0].set_ylim(0.0, 1.45)
    handles = [Line2D([], [], color='0.3', marker='o', ls='none', ms=5, label='data, fiducial y map'),
               Line2D([], [], color='0.3', marker='o', mfc='white', ls='none', ms=5,
                      label='data, CIB-deprojected y map')]
    axes[0].legend(handles=handles, loc='upper left', frameon=False)
    leg1 = axes[1].legend(handles=[Line2D([], [], color='0.3', marker='D', ls='none', ms=5,
                                          label='data, v2-filter τ sum ≥ 3σ'),
                                   Line2D([], [], color='0.3', marker='D', mfc='white', ls='none', ms=5,
                                          label='data, v2-filter τ sum 1.5–3σ')], loc='lower left', frameon=False)
    axes[1].add_artist(leg1)
    axes[1].legend(handles=[Line2D([], [], color=run_style[run][0], lw=4, label=RUN_LABEL[run]) for run in SIM_RUNS],
                   loc='upper right', frameon=False, ncol=2, fontsize=7.5,
                   title='simulations: range over all sample variants', title_fontsize=8)
    for i, s in enumerate(SAMPLES):
        for route in (YFID, YCIB):
            f, e = data[(s, route)]
            report_outside(axes[0], f'{LABEL[s]} y {route}', i, f, e)
        if tau_style(snr_v2[s], denominator=True) is not None:
            report_outside(axes[1], f'{LABEL[s]} tau', i, *data[(s, 'tau')])
    fig.tight_layout()
    ctx.finish(fig, 'fig3_fraction_kept.png')


##################################################################################
# F4: data over simulation

def fig4_data_over_sim(ctx: Context):
    """F4: data over FLAMINGO L1_m9 (standard lensing-calibrated sample) for the three parts, y and tau."""
    ctx.start('F4', 'data over simulation, FLAMINGO L1_m9 standard lensing-calibrated sample (lensfit)')
    head = ctx.table('hole/compare/headline.csv')
    hv = ctx.table('hole/compare/headline_variants.csv')
    rs = ctx.table('hole/compare/ratio_sums.csv')
    teff = ctx.table('hole/teff_joint/teff_sums_r2.csv')
    sims = ctx.table('hole/compare/sims.csv')
    snr = tau_snr(ctx)
    print_tau_rule(snr)
    cols = {'v2': ('ratio_v2', 'err_v2'), 'hole': ('ratio_hole1.96', 'err_hole1.96'),
            'inner': ('inner_hole1.96_ratio', 'inner_hole1.96_err')}
    vals, calibrated, fails, n = {}, {}, [], 0
    for s in SAMPLES:
        sim = f'FLAMINGO_L1_m9_{SNAP[s]}'
        for route in (YFID, YCIB, 'tau'):
            kw = dict(sample=s, selection='full', route=route, sim=sim, variant='lensfit')
            r = one(head, **kw) if route != 'tau' else one(head, convention='catalogue_mean', **kw)
            calibrated[s] = is_true(r.calibrated)
            for g, (col, ecol) in cols.items():
                vals[(s, route, g)] = (float(r[col]), float(r[ecol]))
            # headline.csv against ratio_sums.csv for the two filters
            for filt, col in ((V2, 'ratio_v2'), (H196, 'ratio_hole1.96')):
                kw2 = dict(kw, filter=filt)
                rr = one(rs, **kw2) if route != 'tau' else one(rs, convention='catalogue_mean', **kw2)
                n += 1
                if not within(float(rr.ratio), float(r[col]), 1e-5, relative=True):
                    fails.append(f'{s} {route} {filt}: {rr.ratio} vs {r[col]}')
    check_all('headline.csv ratios = ratio_sums.csv (v2 filter, 1.96′ hole; 5 samples, 3 routes; rel 1e-5)', fails, n,
              '')
    # inner-part tau recomputed: data from teff_sums_r2.csv (Tau, sTau_joint), simulation from sims.csv
    # (tau_inner_v2_minus_hole, tau_inner_err of the L1_m9 lensfit hole1.96 row), errors in quadrature
    fails, inner_tau = [], {}
    for s in SAMPLES:
        d = one(teff, sample=s, ymap='nilc-fid', part=INNER)
        m = sims[(sims.target == TARGET[s]) & (sims.group == 'full')]
        sr = one(m, sim=f'FLAMINGO_L1_m9_{SNAP[s]}', variant=sims_variant('lensfit', s, m.variant), filter=H196)
        q, e = ratio_with_error(float(d.Tau), float(d.sTau_joint), float(sr.tau_inner_v2_minus_hole),
                                float(sr.tau_inner_err))
        inner_tau[s] = (q, e)
        hq, he = vals[(s, 'tau', 'inner')]
        if not (within(q, hq, 1e-4, relative=True) and within(e, he, 1e-3, relative=True)):
            fails.append(f'{s}: {q:.4f} ± {e:.4f} vs headline {hq:.4f} ± {he:.4f}')
        print(f'  inner-part τ, recomputed: {LABEL[s]:6s} data {d.Tau:.4e} ± {d.sTau_joint:.2e} (S/N '
              f'{d.tau_snr_joint:.2f}) / simulation {sr.tau_inner_v2_minus_hole:.4e} ± {sr.tau_inner_err:.2e} '
              f'({sr.sim}/{sr.variant}) = {q:.4f} ± {e:.4f}; headline {hq:.4f} ± {he:.4f}')
    check_all('inner-part tau data/sim recomputed from teff_sums_r2 + sims.csv = headline.csv (rel 1e-4, err 1e-3)',
              fails, len(SAMPLES), '')
    for g, exp, ee in (('v2', 0.377, 0.027), ('hole', 0.541, 0.044), ('inner', 0.234, 0.020)):
        check(f'LRG 1 {g}, y fiducial', vals[('LRG_z1', YFID, g)][0], exp, TOL_3DP, note='summary section 5.2')
        check(f'LRG 1 {g} error, y fiducial', vals[('LRG_z1', YFID, g)][1], ee, TOL_3DP, note='summary section 5.2')
    for s, exp, ee in (('LRG_z1', 0.87, 0.14), ('LRG_z2', 0.43, 0.10), ('LRG_z3', 0.45, 0.10), ('LRG_z4', 0.41, 0.15),
                       ('BGS', 0.74, 0.15)):
        check(f'{LABEL[s]} inner part, tau data/sim', inner_tau[s][0], exp, TOL_2DP, note='review W1 / outline table')
        check(f'{LABEL[s]} inner part, tau data/sim error', inner_tau[s][1], ee, TOL_2DP, note='review W1')

    bands = {}
    for s in SAMPLES:
        kind, used = mock_band(hv, s)
        rng = value_range(used['y:nilc-fid hole1.96']) if len(used) else (np.nan, np.nan)
        bands[s] = (kind, rng)
        cib = value_range(used['y:nilc-cib_b1.6_T24.0 hole1.96']) if len(used) else (np.nan, np.nan)
        l1 = used[used.sim == f'FLAMINGO_L1_m9_{SNAP[s]}']
        l1r = value_range(l1['y:nilc-fid hole1.96']) if len(l1) else (np.nan, np.nan)
        print(f'  plotted band, outside the hole, {LABEL[s]}: {kind} samples (column "y:nilc-fid hole1.96" of '
              f'headline_variants.csv), fiducial {rng[0]:.3f}-{rng[1]:.3f} (n = {len(used)}; L1_m9 only '
              f'{l1r[0]:.3f}-{l1r[1]:.3f}); CIB-deprojected {cib[0]:.3f}-{cib[1]:.3f} (record only); variants: '
              + variant_list(used, s))
    lo, hi = bands['LRG_z1'][1]
    check('LRG 1 lensing-consistent range outside the hole, minimum', lo, 0.54, TOL_2DP, note='outline 5.3')
    check('LRG 1 lensing-consistent range outside the hole, maximum', hi, 0.95, TOL_2DP, note='outline 5.3')

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.1), sharey=True)
    ylim = (-0.45, 1.75)
    axes[0].set_ylim(*ylim)
    for ax, (g, _, title) in zip(axes, PARTS):
        for i, s in enumerate(SAMPLES):
            if g == 'hole':
                kind, (a, b) = bands[s]
                draw_band(ax, i, kind, a, b)
                if kind == 'none':
                    ax.text(i, 0.03, 'no calibrated\nmock sample', ha='center', va='bottom', fontsize=7.5,
                            color='0.35')
            for route, mk, dx in ((YFID, 'o', -0.15), (YCIB, 'o', 0.0), ('tau', 'D', 0.15)):
                v, e = vals[(s, route, g)]
                if route == 'tau':
                    style = tau_style(snr[(s, g)], denominator=False)
                    mfc = COLOUR[s] if style == 'filled' else 'white'
                else:
                    mfc = COLOUR[s] if route == YFID else 'white'
                ax.errorbar(i + dx, v, e, fmt=mk, ms=5, mfc=mfc, mec=COLOUR[s], color=COLOUR[s], lw=1.2, capsize=0)
                report_outside(ax, f'{LABEL[s]} {title} {route}', i + dx, v, e)
            print(f'  plotted: {LABEL[s]:6s} {title:30s} y fiducial {vals[(s, YFID, g)][0]:.3f} ± '
                  f'{vals[(s, YFID, g)][1]:.3f}, y CIB-deprojected {vals[(s, YCIB, g)][0]:.3f} ± '
                  f'{vals[(s, YCIB, g)][1]:.3f}, τ {vals[(s, "tau", g)][0]:.3f} ± {vals[(s, "tau", g)][1]:.3f} '
                  f'(data τ S/N {snr[(s, g)]:.2f}, {tau_style(snr[(s, g)], denominator=False)}); reference sample '
                  f'calibrated: {calibrated[s]}')
        ratio_line(ax)
        ax.axhline(0.0, color='0.75', lw=0.6, zorder=0)
        ax.set_title(title, fontsize=10)
        sample_axis(ax, 'data / simulation' if g == 'v2' else '', not_calibrated_labels(calibrated))
    handles = [Line2D([], [], color='0.3', marker='o', ls='none', ms=5, label='y, fiducial map'),
               Line2D([], [], color='0.3', marker='o', mfc='white', ls='none', ms=5, label='y, CIB-deprojected map'),
               Line2D([], [], color='0.3', marker='D', ls='none', ms=5, label=r'$\tau$, data $\tau$ ≥ 3σ'),
               Line2D([], [], color='0.3', marker='D', mfc='white', ls='none', ms=5,
                      label=r'$\tau$, data $\tau$ below 3σ')]
    axes[0].legend(handles=handles, loc='upper left', frameon=False)
    axes[1].legend(handles=band_legend_handles(''), loc='upper left', frameon=False, title='bands: y, fiducial map',
                   title_fontsize=8)
    fig.tight_layout()
    ctx.finish(fig, 'fig4_data_over_sim.png')


##################################################################################
# F5: scale dependence

#: like-for-like mock sample per sample: (1-6', with the cluster mask; 5-15', with the wide mask)
F5_REF = {'LRG_z1': ('mask_lensfit', 'widemask_lensfit'), 'LRG_z2': ('mask_cap2e14', 'widemask_cap2e14'),
          'LRG_z3': ('mask_lensfit', 'widemask_lensfit'), 'LRG_z4': ('mask_lensfit', 'widemask_lensfit'),
          'BGS': ('mask_cap2e14', 'widemask_cap2e14')}
F5_REF_SHORT = {'mask_lensfit': 'standard sample', 'mask_cap2e14': r'host cap $2\times10^{14}$'}
#: what the reference samples are (docs/tsz_project_summary.md section 3.8)
F5_REF_MEANING = (
    "mask_lensfit / widemask_lensfit: the standard sample (abundance matching at the density that fits lensing v2.1, "
    "'lensfit') with the data's cluster mask: galaxies within 12.3' of the ACT-masked clusters (the reach of the 1-6' "
    "filters) dropped and the density refitted to the lensing (mask_*), and for the 5-15' apertures every further "
    "galaxy within 27.2' of the same clusters dropped (the data's rule at 5-15'), without a second refit (widemask_*).",
    "mask_cap2e14 / widemask_cap2e14: the same with the host (friends-of-friends) mass capped at 2e14 Msun/h "
    "(cap2e14), refitted to the lensing.")


def fig5_scale(ctx: Context):
    """F5: data over simulation in y against radius, 1-6' filters and 5-15' apertures, fiducial map."""
    ctx.start('F5', 'data over simulation in y against radius, fiducial map, like-for-like mock samples')
    for line in F5_REF_MEANING:
        print(f'  reference samples: {line}')
    rbn = ctx.table('hole/compare/ratio_bins.csv')
    rbw = ctx.table('wide_hole/compare_widemask/ratio_bins.csv')
    fig, axes = plt.subplots(1, 5, figsize=(15, 3.9), sharey=True)
    out = {}
    for ax, s in zip(axes, SAMPLES):
        sim = f'FLAMINGO_L1_m9_{SNAP[s]}'
        vn, vw = F5_REF[s]
        for df, filt, var, open_, ls, nexp in ((rbn, V2, vn, False, '-', 6), (rbn, H196, vn, False, '-', 6),
                                               (rbw, CAP, vw, True, '--', 6), (rbw, CAPH, vw, True, '--', 6)):
            p = rows(df, nexp, sample=s, selection='full', route=YFID, sim=sim, variant=var,
                     filter=filt).sort_values('R0_arcmin')
            dx = 0.06 if filt in (H196, CAPH) else -0.06
            if open_:
                dx *= 2
            col = FILT_COLOUR[filt]
            ax.errorbar(p.R0_arcmin + dx, p.ratio, p.err, fmt=FILT_MARKER[filt], ls=ls, ms=4.5, lw=1.1, capsize=0,
                        color=col, mfc='white' if open_ else col, mec=col)
            out[(s, filt)] = p
            cal = [is_true(x) for x in p.calibrated]
            print(f'  plotted: {LABEL[s]:6s} {FILT_LABEL[filt]:30s} vs {sim}/{var} (calibrated {sorted(set(cal))}): '
                  f'R = {p.R0_arcmin.round(3).tolist()}′; ratio = {p.ratio.round(3).tolist()}; err = '
                  f'{p.err.round(3).tolist()}')
        ratio_line(ax)
        ax.axhline(0.0, color='0.75', lw=0.6, zorder=0)
        cal = all(is_true(x) for x in out[(s, V2)].calibrated)
        ax.set_title(f'{LABEL[s]}\n{F5_REF_SHORT[vn]}{"" if cal else " (not calibrated)"}', fontsize=9.5,
                     color=COLOUR[s])
        ax.set_xlabel(r'$R_0$ (1–6′) or $R$ (5–15′) [arcmin]', fontsize=9.5)
        ax.set_xlim(1.8, 16)
    p = out[('LRG_z1', CAP)].set_index('R0_arcmin')
    check('LRG 1 CAP ratio at R = 5′', float(p.loc[5, 'ratio']), 0.50, TOL_2DP, note='summary section 5.6')
    check('LRG 1 CAP ratio error at R = 5′', float(p.loc[5, 'err']), 0.13, TOL_2DP, note='summary section 5.6')
    check('LRG 1 CAP ratio at R = 15′', float(p.loc[15, 'ratio']), 1.14, TOL_2DP, note='summary section 5.6')
    check('LRG 1 CAP ratio error at R = 15′', float(p.loc[15, 'err']), 0.30, TOL_2DP, note='summary section 5.6')
    ymin = min(float((d.ratio - d.err).min()) for d in out.values())
    ymax = max(float((d.ratio + d.err).max()) for d in out.values())
    print(f'  plotted range of ratio ± err over all panels: {ymin:.2f} to {ymax:.2f}')
    axes[0].set_ylim(min(-0.3, ymin - 0.05), max(2.0, ymax + 0.05))
    axes[0].set_ylabel('y, data / simulation')
    handles = [Line2D([], [], color=FILT_COLOUR[V2], marker='o', ms=4.5, label='1–6′: v2 filter'),
               Line2D([], [], color=FILT_COLOUR[H196], marker='s', ms=4.5, label='1–6′: central-hole v2 filter (1.96′)'),
               Line2D([], [], color=FILT_COLOUR[CAP], marker='o', ms=4.5, mfc='white', ls='--', label='5–15′: CAP'),
               Line2D([], [], color=FILT_COLOUR[CAPH], marker='s', ms=4.5, mfc='white', ls='--',
                      label='5–15′: central-hole CAP (1.96′)')]
    fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    ctx.finish(fig, 'fig5_scale.png')


##################################################################################
# F6: temperature

def sim_teff(row_v2: pd.Series, row_h: pd.Series, part: str) -> float:
    """Simulated k_B T_eff [keV], ratio of sums, from the sims.csv rows of the v2 filter and the 1.96' hole.

    v2: y_sum / tau_sum of the DSigma_lensing row; hole: the same of the DSigma_lensing_hole1.96 row; inner:
    y_inner_v2_minus_hole / tau_inner_v2_minus_hole of the hole1.96 row.
    """
    if part == 'v2':
        return teff_kev(float(row_v2.y_sum), float(row_v2.tau_sum))
    if part == 'hole':
        return teff_kev(float(row_h.y_sum), float(row_h.tau_sum))
    return teff_kev(float(row_h.y_inner_v2_minus_hole), float(row_h.tau_inner_v2_minus_hole))


SIM_TEFF_COLUMNS = {'v2': 'sims.csv DSigma_lensing row: 510.99895 keV * y_sum / tau_sum',
                    'hole': 'sims.csv DSigma_lensing_hole1.96 row: 510.99895 keV * y_sum / tau_sum',
                    'inner': 'sims.csv DSigma_lensing_hole1.96 row: 510.99895 keV * y_inner_v2_minus_hole / '
                             'tau_inner_v2_minus_hole'}


def fig6_temperature(ctx: Context):
    """F6: k_B T_eff from the ratio of sums, v2 filter, outside the 1.96' hole, inner part; data against simulations."""
    ctx.start('F6', 'k_B T_eff = m_e c^2 sum(y) / sum(tau), fiducial map, joint-jackknife errors (err_b); '
                    'simulations: the same ratio of sums')
    t = ctx.table('hole/teff_joint/teff_sums_r2.csv')
    sims = ctx.table('hole/compare/sims.csv')
    hv = ctx.table('hole/compare/headline_variants.csv')
    snr = tau_snr(ctx)
    print_tau_rule(snr)
    for g, txt in SIM_TEFF_COLUMNS.items():
        print(f'  simulated T, {g}: {txt}')
    data, fails = {}, []
    for s in SAMPLES:
        for g, part, _ in PARTS:
            r = one(t, sample=s, ymap='nilc-fid', part=part)
            data[(s, g)] = r
            if not within(teff_kev(float(r.Y), float(r.Tau)), float(r.T_keV), 1e-4, relative=True):
                fails.append(f'{s} {part}: {r.T_keV}')
    check_all('T_keV = m_e c^2 Y / Tau for every plotted row (rel 1e-4)', fails, len(data), '')
    check('LRG 1 T_eff, v2 filter (keV)', float(data[('LRG_z1', 'v2')].T_keV), 0.459, TOL_3DP,
          note='outline table (0.46 ± 0.16)')
    check('LRG 1 T_eff error err_b, v2 filter (keV)', float(data[('LRG_z1', 'v2')].err_b), 0.157, TOL_3DP)
    check('LRG 1 T_eff, 1.96′ hole (keV)', float(data[('LRG_z1', 'hole')].T_keV), 0.612, TOL_3DP,
          note='outline table (0.61 ± 0.33)')
    check('LRG 1 T_eff error err_b, 1.96′ hole (keV)', float(data[('LRG_z1', 'hole')].err_b), 0.326, TOL_3DP)
    for s, exp, ee in (('LRG_z1', 0.305, 0.053), ('LRG_z2', 0.474, 0.111), ('LRG_z3', 0.362, 0.080),
                       ('LRG_z4', 0.504, 0.192), ('BGS', -0.170, 0.039)):
        check(f'{LABEL[s]} T_eff, inner part (keV)', float(data[(s, 'inner')].T_keV), exp, TOL_3DP, note='review C1')
        check(f'{LABEL[s]} T_eff error err_b, inner part (keV)', float(data[(s, 'inner')].err_b), ee, TOL_3DP,
              note='review C1')

    # simulations: L1_m9 lensfit and the mock-sample band
    ref, bands, calibrated = {}, {}, {}
    for s in SAMPLES:
        m = sims[(sims.target == TARGET[s]) & (sims.group == 'full')]
        key = sims_variant('lensfit', s, m.variant)
        sim = f'FLAMINGO_L1_m9_{SNAP[s]}'
        rv, rh = one(m, sim=sim, variant=key, filter=V2), one(m, sim=sim, variant=key, filter=H196)
        calibrated[s] = is_true(rv.calibrated)
        kind, used = mock_band(hv, s)
        for g, _, _ in PARTS:
            ref[(s, g)] = sim_teff(rv, rh, g)
            vals = []
            for sim_b, var in zip(used.sim, used.variant):
                k = sims_variant(var, s, m.variant)
                vals.append(sim_teff(one(m, sim=sim_b, variant=k, filter=V2), one(m, sim=sim_b, variant=k, filter=H196),
                                     g))
            bands[(s, g)] = (kind, value_range(vals), len(vals), variant_list(used, s))
    for g, exp in (('v2', (1.02, 0.85, 0.76, 0.71, 1.20)), ('hole', (0.92, 0.70, 0.58, 0.56, 1.17)),
                   ('inner', (1.13, 0.98, 0.89, 0.84, 1.25))):
        for s, e in zip(SAMPLES, exp):
            check(f'{LABEL[s]} simulated T_eff, L1_m9 lensfit, {g} (keV)', ref[(s, g)], e, TOL_2DP, note='review C1')
    kind, (lo, hi), nb, _ = bands[('LRG_z1', 'inner')]
    check_true('LRG 1 inner band: lensing-consistent, 15 samples', kind == 'lensing-consistent' and nb == 15,
               f'{kind}, {nb}')
    check('LRG 1 inner band minimum (keV)', lo, 0.88, TOL_2DP, note='review C1')
    check('LRG 1 inner band maximum (keV)', hi, 1.33, TOL_2DP, note='review C1')
    kind, (lo, hi), nb, _ = bands[('LRG_z3', 'inner')]
    check_true('LRG 3 inner band: calibrated, 19 samples', kind == 'calibrated' and nb == 19, f'{kind}, {nb}')
    check('LRG 3 inner band minimum (keV)', lo, 0.78, TOL_2DP, note='review C1')
    check('LRG 3 inner band maximum (keV)', hi, 0.99, TOL_2DP, note='review C1')

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), sharey=True)
    ylim = (-0.3, 1.75)
    axes[0].set_ylim(*ylim)
    for ax, (g, part, title) in zip(axes, PARTS):
        for i, s in enumerate(SAMPLES):
            kind, (a, b), nb, names = bands[(s, g)]
            draw_band(ax, i, kind, a, b, half=0.3)
            if kind == 'none':
                ax.text(i, ref[(s, g)] + 0.1, 'no calibrated\nmock sample', ha='center', va='bottom', fontsize=7,
                        color='0.35')
            ax.plot([i - 0.3, i + 0.3], [ref[(s, g)]] * 2, '-', color='0.15', lw=1.8, zorder=1)
            r = data[(s, g)]
            style = tau_style(float(r.tau_snr_joint), denominator=True)
            if style is None:
                ax.text(i, 0.05, 'τ < 1.5σ', ha='center', va='bottom', fontsize=8, color=COLOUR[s])
            else:
                ax.errorbar(i, r.T_keV, r.err_b, fmt='o', ms=5.5, lw=1.2, capsize=0, color=COLOUR[s], mec=COLOUR[s],
                            mfc=COLOUR[s] if style == 'filled' else 'white', zorder=3)
                report_outside(ax, f'{LABEL[s]} {title}', i, float(r.T_keV), float(r.err_b))
                if r.T_keV < 0:
                    ax.text(i - 0.1, float(r.T_keV), 'inner y < 0', ha='right', va='center', fontsize=7,
                            color=COLOUR[s])
            print(f'  plotted: {LABEL[s]:6s} {title:30s} data T = {r.T_keV:.3f} ± {r.err_b:.3f} keV (τ S/N '
                  f'{r.tau_snr_joint:.2f}: {style or "not drawn, τ < 1.5σ"}; ρ(y, τ) {r.rho_Y_Tau:+.2f}); simulated '
                  f'L1_m9 lensfit {ref[(s, g)]:.3f} keV (calibrated {calibrated[s]}); band {kind} {a:.3f}-{b:.3f} keV '
                  f'(n = {nb})' + (f': {names}' if g == 'v2' else ''))
        ax.axhline(0.0, color='0.75', lw=0.6, zorder=0)
        ax.set_title(title, fontsize=10)
        sample_axis(ax, r'$k_{\rm B}T_{\rm eff}$ [keV]' if g == 'v2' else '', not_calibrated_labels(calibrated))
    handles = [Line2D([], [], color='0.3', marker='o', ls='none', ms=5.5, label=r'data, $\tau$ ≥ 3σ'),
               Line2D([], [], color='0.3', marker='o', mfc='white', ls='none', ms=5.5, label=r'data, $\tau$ 1.5–3σ'),
               Line2D([], [], color='0.15', lw=1.8, label='FLAMINGO L1_m9, standard sample')]
    axes[0].legend(handles=handles, loc='upper left', frameon=False)
    axes[1].legend(handles=band_legend_handles(''), loc='upper left', frameon=False)
    fig.tight_layout()
    ctx.finish(fig, 'fig6_temperature.png')


##################################################################################
# F7: foreground bound

F7_COLS = (  # column, legend label, marker, dof-0
    ('six_band: ratio', 'six-band dust spectrum (±1σ)', 'o', False),
    ('dust: largest central, dchi2<=4', 'dust: largest central, Δχ² ≤ 4', 's', False),
    ('dust: profile upper, dchi2<=4', 'dust: profile upper, Δχ² ≤ 4', 'v', False),
    ('dust: largest at any beta', 'dust: largest at any β', '^', False),
    ('radio fixed at 2sig@six-band a=-0.7: largest central, dchi2<=4', 'dust + radio at 2σ, α = −0.7', 'P', False),
    ('radio fixed at 2sig@six-band a=0: largest central, dchi2<=4', 'dust + radio at 2σ, α = 0', 'X', False),
    ('radio free (dof 0, prior-driven, not a bound): grid max over beta, alpha',
     'radio free, grid maximum: no degrees of freedom, not a bound', '*', True),
)


def fig7_foreground_bound(ctx: Context):
    """F7: inner-part and outside-the-hole y over the simulation under each foreground model (sum route)."""
    ctx.start('F7', 'foreground bound: y over the standard simulated sample, sum route, inner part and 1.96′ hole')
    kt = ctx.table('foreground_bound_r2/key_table.csv')
    r = one(kt, sample='LRG_z1', route='sum', part='inner')
    check('LRG 1 inner, dust largest central', float(r['dust: largest central, dchi2<=4']), 0.485, TOL_3DP,
          note='foreground_bound_r2 README')
    check('LRG 1 inner, dust at any beta', float(r['dust: largest at any beta']), 0.711, TOL_3DP,
          note='foreground_bound_r2 README')
    check('LRG 1 inner, radio fixed at 2 sigma, alpha 0',
          float(r['radio fixed at 2sig@six-band a=0: largest central, dchi2<=4']), 0.808, TOL_3DP,
          note='foreground_bound_r2 README')
    calibrated = {s: is_true(one(kt, sample=s, route='sum', part='inner').sim_calibrated) for s in SAMPLES}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    offs = np.linspace(-0.33, 0.33, len(F7_COLS))
    for ax, part, title in zip(axes, ('inner', 'hole1.96'), ('inner part (v2 filter − hole)', 'outside the 1.96′ hole')):
        for i, s in enumerate(SAMPLES):
            row = one(kt, sample=s, route='sum', part=part)
            usable = str(row['dust: bound usable']).strip().lower() == 'yes'
            for (col, _, mk, dof0), dx in zip(F7_COLS, offs):
                v = float(row[col])
                if dof0:
                    ax.plot(i + dx, v, mk, ms=8, mfc='white', mec='0.45', ls='none')
                elif col == 'six_band: ratio':
                    ax.errorbar(i + dx, v, float(row['six_band: err']), fmt=mk, ms=5, lw=1.1, capsize=0,
                                color=COLOUR[s], mfc=COLOUR[s] if usable else 'white', mec=COLOUR[s])
                else:
                    ax.plot(i + dx, v, mk, ms=6, ls='none', color=COLOUR[s],
                            mfc=COLOUR[s] if usable else 'white', mec=COLOUR[s])
            if not usable:
                top = max(float(row[col]) for col, _, _, _ in F7_COLS)
                ax.text(i, top + 0.12, 'dust fit\nnot usable', ha='center', va='bottom', fontsize=7.5,
                        color=COLOUR[s])
            print(f'  plotted: {LABEL[s]:6s} {part:8s} (vs {row.sim}, calibrated {is_true(row.sim_calibrated)}; dust '
                  f'bound usable {row["dust: bound usable"]}): six-band {row["six_band: ratio"]:.3f} ± '
                  f'{row["six_band: err"]:.3f}; largest central {row["dust: largest central, dchi2<=4"]:.3f} '
                  f'(± {row["dust: largest central err"]:.3f}, not drawn); profile upper '
                  f'{row["dust: profile upper, dchi2<=4"]:.3f}; any β {row["dust: largest at any beta"]:.3f}; radio 2σ '
                  f'α=−0.7 {row[F7_COLS[4][0]]:.3f}, α=0 {row[F7_COLS[5][0]]:.3f}; radio free grid max '
                  f'{row[F7_COLS[6][0]]:.3f}')
        ratio_line(ax)
        ax.axhline(0.0, color='0.75', lw=0.6, zorder=0)
        ax.set_title(title, fontsize=10)
        sample_axis(ax, 'y, data / simulation' if part == 'inner' else '', not_calibrated_labels(calibrated))
    axes[0].set_ylim(-0.3, 2.25)
    handles = []
    for col, lab, mk, dof0 in F7_COLS:
        handles.append(Line2D([], [], marker=mk, ls='none', ms=8 if dof0 else 6, color='0.45' if dof0 else '0.2',
                              mfc='white' if dof0 else '0.2', label=lab))
    handles.append(Line2D([], [], marker='s', ls='none', ms=6, color='0.2', mfc='white',
                          label='open: dust fit not usable (PTE ≤ 0.01)'))
    fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    ctx.finish(fig, 'fig7_foreground_bound.png')


##################################################################################
# F8: radio-clean

F8_SERIES = (  # difference, randoms, label, marker, filled
    ('clean1.0-minus-all', 'cut', '1.0′ cut, randoms under the same cut', 'o', True),
    ('clean2.1-minus-all', 'cut', '2.1′ cut, randoms under the same cut', 's', True),
    ('clean2.1-minus-all', 'full', '2.1′ cut, full-sample randoms', '^', False),
)


def fig8_radio_clean(ctx: Context):
    """F8: fractional change of y, radio-clean minus full sample, fiducial map (denominator error not propagated)."""
    ctx.start('F8', 'radio-clean minus full sample over the full-sample sum, fiducial y map; error = err_jk of the '
                    'difference over the full-sample sum (the denominator\'s error is not propagated)')
    d = ctx.table('radio21/compare/differences.csv')
    su = ctx.table('radio21/compare/sums.csv')
    res, fails = {}, []
    for s in SAMPLES:
        for filt in (V2, H196):
            alls = rows(su, 2, sample=s, filter=filt, map='nilc-fid', selection='all')
            if alls['sum'].nunique() != 1:
                fails.append(f'{s} {filt}: {alls["sum"].tolist()}')
            full = float(alls['sum'].iloc[0])
            for diff, rnd, _, _, _ in F8_SERIES:
                r = one(d, sample=s, filter=filt, map='nilc-fid', difference=diff, randoms=rnd)
                f, e = fractional_change(float(r['diff']), float(r.err_jk), full)
                res[(s, filt, diff, rnd)] = (f, e, float(r.snr), full)
    check_all('full-sample sums identical for the two random treatments (selection all)', fails, 2 * len(SAMPLES), '')
    f, e, snr, _ = res[('LRG_z1', V2, 'clean2.1-minus-all', 'cut')]
    check('LRG 1, 2.1′ cut, cut randoms, v2 filter: fractional change', f, -0.128, TOL_3DP, note='outline 6.3')
    check('LRG 1, 2.1′ cut, cut randoms, v2 filter: S/N', snr, -3.0, TOL_1DP, note='outline 6.3')
    f, e, snr, _ = res[('LRG_z1', H196, 'clean2.1-minus-all', 'cut')]
    check('LRG 1, 2.1′ cut, cut randoms, 1.96′ hole: fractional change', f, -0.221, TOL_3DP, note='outline 6.3')
    check('LRG 1, 2.1′ cut, cut randoms, 1.96′ hole: S/N', snr, -4.5, TOL_1DP, note='outline 6.3')

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9), sharey=True)
    offs = (-0.2, 0.0, 0.2)
    ylim = (-0.35, 0.62)
    axes[0].set_ylim(*ylim)
    for ax, filt in zip(axes, (V2, H196)):
        for i, s in enumerate(SAMPLES):
            for (diff, rnd, lab, mk, filled), dx in zip(F8_SERIES, offs):
                f, e, snr, full = res[(s, filt, diff, rnd)]
                if f > ylim[1] or f < ylim[0]:   # central value off scale: an arrow at the edge with the value
                    top = f > ylim[1]
                    edge = ylim[1] if top else ylim[0]
                    ax.annotate(f'{f:+.2f}\n± {e:.2f}', xy=(i + dx, edge - 0.01 if top else edge + 0.01),
                                xytext=(i + dx, edge - 0.2 if top else edge + 0.2), ha='center',
                                va='bottom' if top else 'top', fontsize=7.5, color=COLOUR[s],
                                arrowprops=dict(arrowstyle='->', color=COLOUR[s], lw=1.0))
                    print(f'  OUTSIDE the axis {ylim}, drawn as an arrow: {LABEL[s]} {FILT_LABEL[filt]} {lab}: '
                          f'{f:+.3f} ± {e:.3f}')
                    continue
                ax.errorbar(i + dx, f, e, fmt=mk, ms=5.5, lw=1.2, capsize=0, color=COLOUR[s], mec=COLOUR[s],
                            mfc=COLOUR[s] if filled else 'white')
                report_outside(ax, f'{LABEL[s]} {FILT_LABEL[filt]} {lab}', i + dx, f, e)
            print(f'  plotted: {LABEL[s]:6s} {FILT_LABEL[filt]:30s} full-sample sum {full:.4g}; ' + '; '.join(
                f'{lab}: {res[(s, filt, diff, rnd)][0]:+.3f} ± {res[(s, filt, diff, rnd)][1]:.3f} '
                f'(S/N {res[(s, filt, diff, rnd)][2]:+.1f})' for diff, rnd, lab, _, _ in F8_SERIES))
        ax.axhline(0.0, color='0.5', lw=0.8, zorder=0)
        ax.set_title(FILT_LABEL[filt], fontsize=10)
        sample_axis(ax, '(radio-clean − full) / full, y' if filt == V2 else '')
    axes[0].set_ylim(*ylim)
    handles = [Line2D([], [], marker=mk, ls='none', ms=5.5, color='0.3', mfc='0.3' if filled else 'white', label=lab)
               for _, _, lab, mk, filled in F8_SERIES]
    axes[0].legend(handles=handles, loc='upper left', frameon=False)
    fig.tight_layout()
    ctx.finish(fig, 'fig8_radio_clean.png')


##################################################################################
# F9: validation checks as factors

#: rows of fig25_checks.py kept as quoted constants (it reads no table): label, lo, hi, kind, source in
#: docs/tsz_project_summary.md of the main checkout
F9_QUOTED = (
    ('simulated y maps against their haloes', 0.96, 1.06, 'chain',
     'summary section 5.2 (simulated y maps against their halo catalogue, M500c >= 1e14 Msun)'),
    ('kSZ estimator on the simulations (τ, not y)', 1.02, 1.13, 'chain',
     'summary section 5.2 (recovered / direct τ) and appendix D'),
    ('Planck-anchored dust spectrum, 2.9–6′ (LRG 1–4)', 0.95, 1.03, 'dust',
     'summary section 5.5 (three-band y / fiducial y with the Planck-anchored spectrum, LRG 1-4: 0.96, 1.03, 1.00, '
     '0.95)'),
    ('dust spectrum from dust-dominated bands (LRG 1–4)', 0.940, 1.169, 'dust',
     'summary section 5.5 (table "A dust spectrum from the dust-dominated bands only", LRG 1-4, all columns)'),
    ('moment-deprojected maps, β ≥ 1.6 (LRG 1–4)', 0.958, 1.156, 'dust',
     'summary section 4.3 (each y map over the fiducial y, CIB + first moment at beta 1.6 and 1.8, LRG 1-4)'),
    ('moment-deprojected map, β = 1.2, lowers y (LRG 1–4)', 0.639, 0.816, 'dust',
     'summary section 4.3 (CIB + first moment, beta 1.2, 10.7 K, LRG 1-4)'),
    ('cluster mask in the simulations', 1 / 0.97, 1 / 0.88, 'sample',
     'summary section 5.4 (the cut lowers the simulated y by 3-12%; factor 1/0.97-1/0.88 derived)'),
)
F9_GAP = (1 / 0.45, 1 / 0.30)     # quoted: data / sim in y with the v2 filter, 0.30-0.45
F9_GAP_SOURCE = ('summary abstract and section 5 summary (a factor 2.2-3.3 = 1/0.45-1/0.30; data over simulation '
                 'in y with the v2 filter, 0.30-0.45 for the standard sample, LRG 1-3)')
F9_COL = {'chain': '#0072B2', 'dust': '#E69F00', 'sample': '#009E73', 'hole': '#D55E00'}
F9_MK = {'chain': 'o', 'dust': 's', 'sample': '^', 'hole': 'D'}


def fig9_validation(ctx: Context):
    """F9: each validation check as a factor on data over simulation, against the gap factor (port of fig25)."""
    ctx.start('F9', 'validation checks as factors on data / simulation (port of fig25_checks.py)')
    cl = ctx.table('cluster_check/cluster_check_summary.csv')
    head = ctx.table('hole/compare/headline.csv')
    hv = ctx.table('hole/compare/headline_variants.csv')
    c = one(cl, map_tag='nilc-fid', mask_tag='widemask', selection='snr-gt7', primary=True)
    print(f'  cluster row: {c.variant}, {c.n_selected} clusters; A (R0 >= 2.875′) {c.A_outer:.4f} ± {c.A_err_outer:.4f};'
          f' A (nine bins) {c.A_all:.4f} ± {c.A_err_all:.4f}')
    check('cluster check, data / pressure model, bins R0 >= 2.875′', float(c.A_outer), 0.994, TOL_3DP,
          note='outline 6.1')
    check('cluster check error', float(c.A_err_outer), 0.006, TOL_3DP, note='outline 6.1')
    hole = []
    for s in ('LRG_z1', 'LRG_z2', 'LRG_z3'):
        r = one(head, sample=s, selection='full', route=YFID, sim=f'FLAMINGO_L1_m9_{SNAP[s]}', variant='lensfit')
        hole.append(float(r['ratio_hole1.96']) / float(r['ratio_v2']))
        print(f'  hole row: {LABEL[s]} (data/sim outside the 1.96′ hole) / (v2 filter) = {r["ratio_hole1.96"]:.4f} / '
              f'{r["ratio_v2"]:.4f} = {hole[-1]:.4f}')
    check('central-hole row, minimum (LRG 1: 0.541/0.377)', min(hole), 1.435, 0.01,
          note='fig25.log, a ratio of rounded quoted values')
    check('central-hole row, maximum (LRG 3: 0.539/0.298)', max(hole), 1.809, 0.01,
          note='fig25.log, a ratio of rounded quoted values')
    l1 = one(head, sample='LRG_z1', selection='full', route=YFID, sim='FLAMINGO_L1_m9_67', variant='lensfit')
    kind, used = mock_band(hv, 'LRG_z1')
    lcv = used['y:nilc-fid hole1.96']
    lc = (lcv.min() / float(l1['ratio_hole1.96']), lcv.max() / float(l1['ratio_hole1.96']))
    print(f'  lensing-consistent row: LRG 1 {kind}, {lcv.min():.4f}-{lcv.max():.4f} over {len(lcv)} samples, / '
          f'standard {l1["ratio_hole1.96"]:.4f} = {lc[0]:.4f}-{lc[1]:.4f}')
    check('lensing-consistent row, minimum', lc[0], 0.998, 0.01,
          note='fig25.log (0.54/0.541; the rounding of 0.54 alone is ±0.0092 here)')
    check('lensing-consistent row, maximum', lc[1], 1.756, 0.01, note='fig25.log (0.95/0.541)')

    rows_ = [('clusters through the pipeline (data / pressure model)', None, None, 'chain', 'table')]
    rows_ += [(lab, lo, hi, kind_, src) for lab, lo, hi, kind_, src in F9_QUOTED]
    rows_ += [('central 1.96′ hole (LRG 1–3)', min(hole), max(hole), 'hole', 'table'),
              ('lensing-consistent samples under the hole (LRG 1)', lc[0], lc[1], 'sample', 'table')]
    fig, ax = plt.subplots(figsize=(9.5, 5.0))
    ax.axvspan(*F9_GAP, color='0.87', lw=0)
    ax.text(np.sqrt(F9_GAP[0] * F9_GAP[1]), len(rows_) + 0.2, 'factor that would\nclose the v2-filter gap',
            ha='center', va='top', fontsize=9)
    ax.axvline(1, color='0.3', lw=0.8)
    for i, (lab, lo, hi, kind_, src) in enumerate(rows_):
        y = len(rows_) - 1 - i
        if lo is None:
            ax.plot([c.A_all, c.A_outer], [y, y], color=F9_COL[kind_], lw=6, solid_capstyle='butt', alpha=0.85)
            ax.errorbar(c.A_outer, y, xerr=c.A_err_outer, fmt=F9_MK[kind_], ms=6, color=F9_COL[kind_], capsize=2)
            ax.plot(c.A_all, y, F9_MK[kind_], ms=6, mfc='white', mec=F9_COL[kind_])
            print(f'  plotted: {lab:55s} {c.A_all:.3f} (nine bins, open) - {c.A_outer:.3f} ± {c.A_err_outer:.3f} '
                  f'(R0 >= 2.875′, filled) [table: cluster_check_summary.csv]')
            continue
        ax.plot([lo, hi], [y, y], color=F9_COL[kind_], lw=6, solid_capstyle='butt', alpha=0.85)
        ax.plot([lo, hi], [y, y], ls='none', marker=F9_MK[kind_], color=F9_COL[kind_], ms=6)
        print(f'  plotted: {lab:55s} {lo:.3f} - {hi:.3f} [{"table" if src == "table" else "quoted: " + src}]')
    print(f'  plotted gap band {F9_GAP[0]:.2f}-{F9_GAP[1]:.2f} [quoted: {F9_GAP_SOURCE}; for comparison, headline.csv '
          f'LRG 1-3 v2 filter, standard sample: fiducial '
          + ', '.join(f'{float(one(head, sample=s, selection="full", route=YFID, sim=f"FLAMINGO_L1_m9_{SNAP[s]}", variant="lensfit").ratio_v2):.3f}'
                      for s in ('LRG_z1', 'LRG_z2', 'LRG_z3'))
          + '; CIB-deprojected '
          + ', '.join(f'{float(one(head, sample=s, selection="full", route=YCIB, sim=f"FLAMINGO_L1_m9_{SNAP[s]}", variant="lensfit").ratio_v2):.3f}'
                      for s in ('LRG_z1', 'LRG_z2', 'LRG_z3')) + ']')
    ax.set_yticks(range(len(rows_)))
    ax.set_yticklabels([r[0] for r in rows_][::-1], fontsize=9.5)
    ax.set_xscale('log')
    ax.set_xlim(0.55, 4.0)
    ax.set_xticks([0.6, 0.8, 1, 1.5, 2, 3, 4])
    ax.set_xticklabels(['0.6', '0.8', '1', '1.5', '2', '3', '4'])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r'factor on data / simulation in $y$ (on $\tau$ for the kSZ row)')
    handles = [Line2D([], [], color=F9_COL[k], marker=F9_MK[k], lw=4) for k in F9_COL]
    ax.legend(handles, ['measurement chain', 'dust tests', 'mock sample', 'central hole'], loc='lower left',
              frameon=False, fontsize=9)
    ax.set_ylim(-0.6, len(rows_) + 0.3)
    fig.tight_layout()
    ctx.finish(fig, 'fig9_validation.png', [MAIN / 'scratch' / 'tsz_summary_figs' / 'fig25_checks.py',
                                            MAIN / 'docs' / 'tsz_project_summary.md'])


##################################################################################

FIGURES = {
    'F1': fig1_filters, 'F2': fig2_profiles, 'F3': fig3_fraction_kept, 'F4': fig4_data_over_sim,
    'F5': fig5_scale, 'F6': fig6_temperature, 'F7': fig7_foreground_bound, 'F8': fig8_radio_clean,
    'F9': fig9_validation,
}


def git_head(path: Path) -> str:
    """Short commit and dirty state of the repository at ``path`` (for the record)."""
    try:
        head = subprocess.check_output(['git', '-C', str(path), 'rev-parse', '--short', 'HEAD'],
                                       stderr=subprocess.DEVNULL).decode().strip()
        dirty = subprocess.check_output(['git', '-C', str(path), 'status', '--porcelain', '--untracked-files=no'],
                                        stderr=subprocess.DEVNULL).decode().strip()
        return f'{head}{" (tracked files modified)" if dirty else ""}'
    except Exception:  # noqa: BLE001
        return 'unknown'


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Make the requested figures and write the record; return 0 (a failed check exits non-zero)."""
    parser = argparse.ArgumentParser(description='Figures F1-F9 of the tSZ paper outline (plotting only).')
    parser.add_argument('--tsz-root', default=TSZ_ROOT, help='root of the tSZ tables ($TSZ)')
    parser.add_argument('--out-dir', default=OUT_DIR, help='where the fig*.png files go')
    parser.add_argument('--record-dir', default=RECORD_DIR, help=f'where {RECORD_NAME} (or the --only record) goes')
    parser.add_argument('--only', nargs='+', choices=sorted(FIGURES), help='make only these figures, e.g. F3 F5')
    args = parser.parse_args(argv)
    out_dir, rec_dir = Path(args.out_dir), Path(args.record_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rec_dir.mkdir(parents=True, exist_ok=True)
    which = sorted(args.only) if args.only else sorted(FIGURES)
    rec_path = rec_dir / record_name(args.only)
    ctx = Context(args.tsz_root, out_dir)
    buf = io.StringIO()
    reason = None
    now = datetime.now()
    script = Path(__file__).resolve()
    try:
        with redirect_stdout(buf):
            print(f'tsz_paper_outline_figures.py, {now:%Y-%m-%d %H:%M}; worktree {REPO} at {git_head(REPO)}; '
                  f'command: {" ".join([script.name] + list(argv if argv is not None else sys.argv[1:]))}')
            print(f'script {script} sha256 {hashlib.sha256(script.read_bytes()).hexdigest()}')
            print(f'tables: {args.tsz_root}; figures: {out_dir}; figures made: {" ".join(which)}. Provisional.')
            for tag in which:
                FIGURES[tag](ctx)
    except BaseException as exc:   # noqa: BLE001 (recorded, then re-raised)
        reason = f'{type(exc).__name__}: {exc}'
        raise
    finally:
        text = buf.getvalue()
        if reason is not None:
            text = (f'FAILED: {reason}\nThe run stopped before the end; the figures in the output folder may be a mix '
                    'of this run and an earlier one.\n' + text)
        print(text)
        rec_path.write_text(text)
        print(f'record written to {rec_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
