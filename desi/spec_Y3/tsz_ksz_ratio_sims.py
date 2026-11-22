"""
tsz_ksz_ratio_sims.py
The tSZ/kSZ ratio theta = <Delta y>/<Delta tau> = k_B T_eff/(m_e c^2) of the data (tsz_ksz_ratio.py) against the
same ratio in simulations, like for like: the same haloes (the simulation's SHAM of each data sample), the same filter
(the v2 filter, `DSigma_lensing`, nine bins), the same 1.6' beam and the same estimator with the data's weights.

Data side (read only, through tsz_ksz_ratio.py's loaders and fit_ratio; nothing re-implemented): the data config
(`data.config`, e.g. configs/tsz/ksz_ratio_more_randoms.yaml) gives the tSZ and kSZ inputs, the kSZ -> tau conversion,
the covariances, the Hartlap handling, the y maps, the stellar-mass thirds, the radial ranges and the constants. One
mean-velocity convention for the thirds, `data.zero_v` (the primary, subset_mean: the third's own mean vR removed; its
profile needs the per-object kSZ filtering, about a minute for the five samples). Every data fit is recomputed and
compared with the data script's CSV as written (the same '.6g' strings): theta, the Delta chi2 intervals and their
status, chi2_min, pte, n_y, n_tau. A difference stops the run (the message says whether the input files still match the
records of the data JSON).

Simulation side, one file per target and simulation, `{sims_root}/{target}/{sim_label}.npz` (the labels per target
come from the config). LRG bins 3 and 4 share the target LRG_z34: their stellar-mass thirds are different cuts compared
with one simulation third, and both full samples are compared with the same haloes (column sim_target_shared_by).
Arrays: R_arcmin (9,); string arrays variants, beams,
selections; y and tau [variant, beam, sel, R]; y_boot and tau_boot [variant, beam, sel, boot, R] (the same halo
resamples for y and tau); n_halo, mean_log10_mstar, mean_log10_mparent, log10_mean_mparent [variant, sel]; a .json
sidecar with the settings. Everything is indexed by name, never by position; R_arcmin must equal the data radii
(allclose) or the run stops. A missing file is skipped with a note.

Simulation theta: for each data sample, selection, y map, simulation, variant, beam and radial range,
    theta_sim = argmin_theta (y_s - theta tau_s)^T (C_y/h_y + theta^2 C_tau/h_tau)^-1 (y_s - theta tau_s),
with C_y, C_tau the DATA covariances (and Hartlap factors) of the matching sample, selection and y map: the
simulation is weighted across bins as the data are (with noise-free profiles a weighted ratio). No tSZ-kSZ
cross-covariance enters (the data config's cross_cov is used for the data fit only). Evaluated in the whitened basis
P = U^T L^-1 (C_y/h_y = L L^T, L^-1 (C_tau/h_tau) L^-T = U diag(lam) U^T):
    chi2(theta) = sum_k (a_k - theta b_k)^2 / (1 + theta^2 lam_k),   a = P y_s, b = P tau_s,
on a grid theta = s tan(phi) (s = |a| / |b|), refined by bisection of d chi2/d theta. The best fit is theta = +-inf
by fit_ratio's rules on fit_ratio's own grid whatever grid brackets the minimum (chi2(+-inf) below the finite minimum,
or the argmin of fit_ratio's 4001-point grid within N_EDGE steps of phi = +-pi/2), so the coarser grid of the
resamples (sims.boot_n_phi) changes nothing but the cost; the sign at exactly tau_s = 0 is arbitrary, as in fit_ratio.
Its error: the same estimator on every bootstrap resample of the simulation's haloes. p16 and p84 over ALL resamples
(numpy's linear interpolation, a resample at +-inf ordered beyond every finite value on its side, so a percentile can
be infinite: an open interval, flagged); the standard deviation (ddof = 1) over the finite resamples only, in its own
column (theta_sim_std_finite); the number and fraction of non-finite resamples, flagged above sims.max_nonfinite_frac
(2%). Also the plain per-bin ratio y_s/tau_s and the ratio of sums sum(y_s)/sum(tau_s) over the range, to show how
much the weighting matters.

Normalisation of tau: the data tau is T_kSZ / (r_V T_CMB v_los / c) with v_los = 300 km/s and r_V = 0.65 (LRG) or
0.64 (BGS) (the data config), while the simulations give the true tau. data/simulation, A_tau and A_y/A_tau are
therefore like for like only up to the factor r_V v_los against the true velocity normalisation of each sample
(theta_data scales as r_V v_los); nsigma_from_1 assumes that factor is 1.

Comparison (beam `sims.data_beam`, 1.6'), per data sample x selection x y map x simulation x variant x range:
- the data theta with its Delta chi2 = 1 interval (status as in the data CSV), the simulation theta with its
  bootstrap interval, data/simulation r = theta_d/theta_s and its error in two pieces, each exact: the data piece
  maps the data interval [lo, hi] to [lo/theta_s, hi/theta_s], the simulation piece maps the bootstrap interval
  [p16, p84] to theta_d/[p84, p16]; on each side the combined error is the quadrature sum of the two pieces
  (independent errors, first order). Combined only when the data interval is 'closed' and the simulation interval is
  finite, contains theta_s and excludes zero; otherwise flagged (ratio_flag) and left empty. nsigma_from_1 = (r - 1)
  over the combined error on the side facing 1;
- the profiles' goodness of fit, without the ratio: amplitudes A_y (y_d = A_y y_s) and A_tau (tau_d = A_tau tau_s),
  generalised least squares with the data covariance (Hartlap); their errors in two pieces, the data's
  ((s^T C^-1 s)^-1/2) and the simulation's (the standard deviation of the same fit on each simulation resample, the
  data weights unchanged), and their quadrature sum (likewise for A_y/A_tau, the simulation piece from the
  per-resample ratio); chi2_min (dof = n_bins - 1) and PTE, and chi2 and PTE of the simulation as it is (A = 1,
  dof = n_bins), both with the data covariance only. A simulation can match theta while missing both
  profiles; A_y/A_tau is close to data/simulation when the profiles are proportional.
- k_B T_eff = theta m_e c^2 (the data config's m_e_c2_keV) in keV.

Beam table: theta(beam)/theta(nobeam) and the y and tau amplitudes beam/nobeam (weighted, with the data's C_y or
C_tau: A = m^T W d / m^T W m with m the nobeam profile; and as ratios of sums), with two errors of the theta factor:
from the per-resample factor (valid only if resample k is the same haloes in both beams, which the schema does not
promise) and from the two bootstrap standard deviations in quadrature (valid if the beams' resamples are independent).
The spread of the theta beam factor across simulations per sample, map, selection, variant and range (mean, standard
deviation with ddof = 1, min, max, (max - min)/mean, and the standard deviation over the median per-simulation
bootstrap error): whether the beam factor of the ratio is simulation-independent.

Mass table: n_halo, mean log10 M*, mean log10 M_parent and log10 mean M_parent per simulation, variant and selection,
next to theta_sim (beam `sims.data_beam`, the figure range, each map's weights) and the ratio of sums, so the
M^(5/3)-against-M weighting can be read off.

Outputs under output.out_dir (temp then replace, inside it only): ksz_ratio_sims_{tag}_{comparison, sim_theta, beam,
beam_spread, mass, sim_profiles, data_check}.csv, ksz_ratio_sims_{tag}.json (config, every input with size and mtime,
the simulations' sidecars, notes), figures (PNG + PDF) in figures/ and copied to output.figure_copy_dir ('auto': the
run date's {figure_copy_root}/YYYY-MM/MM-DD): (i) k_B T_eff per sample against selection, data for both y maps,
simulations one colour each, variant by marker and line style, one legend outside the axes (in the spare panel);
(ii) y(R) and theta tau(R), data and simulations, full samples. Data intervals that are not plain 'closed' are flagged
and not drawn to scale.

Optional, all off in configs/tsz/ksz_ratio_sims.yaml, on in configs/tsz/ksz_ratio_sims_lensfit.yaml. With the old
config the CSVs are byte-identical to those of the code before these options (tested, and on the real files); the
T_eff figure is restyled (one legend outside the axes, variants by marker) and the JSON gains optional_arrays per
simulation. In every config a variant and selection the file names but leaves empty (n_halo not > 0 or a central y or
tau not finite, as the stacker writes a skipped lensing fit) gives no rows in any table (noted).
- sims.sample_variants: the variants compared with each data sample (else sims.variants for all). lensfit.variants
  gives each sample's calibrated variants, each tied to one fit of its lensing-fit record (e.g. lensfit / primary,
  lensfit_comoving / comoving_matched). Per calibrated variant: a sample may list its own only (LRG bins 3 and 4
  share the target LRG_z34 but have their own fits: lensfit_LRG_z3, lensfit_comoving_LRG_z3, ...), two samples of
  one target may not share a calibrated name (also checked with sims.variants), and one with no row at all stops the
  run unless every file of its target marks it empty or ITS fit says 'not calibrated' (then a NOTE). A variant
  absent from a file is skipped with a note. In the figures the variants of a sample are told apart by position
  (filled circle, open diamond, half-filled square, open triangle; solid, dashed, dotted, dash-dotted).
- sims.tau_sources (with 'tau' first): the simulation tau entering theta_sim, A_tau and every table, per source, in a
  tau_source column (and tau_source_scale): 'tau' the direct stack; 'tau_ksz' the simulated kSZ estimator (optional
  arrays tau_ksz [variant, beam, sel, R] and tau_ksz_boot [variant, beam, sel, boot, R], the velocity-weighted stack
  converted to an optical depth with the sample's own true rms velocity, the same resamples as tau_boot);
  'tau_ksz_v{v_los}' (v_los of the data config, tau_ksz_v300) = tau_ksz sigma_v_los / v_los, what the data pipeline
  would report for that simulation if r_V were right; on resamples each resample's tau_ksz times the CENTRAL
  sigma_v_los (the schema has none per resample). The data covariances stay the weights, so theta scales exactly as
  v_los / sigma_v_los only for proportional profiles; A_tau and ratio_of_sums scale exactly. A file without tau_ksz
  gives only 'tau' (noted); tau_ksz without tau_ksz_boot is refused. Extra outputs: _velocity.csv (mean_v_los,
  sigma_v_los, sigma_v_axes [variant, sel, 3], sigma_v_los / v_los), _tau_ksz_over_tau.csv (per bin and the ratio of
  sums over each range, with the bootstrap summary of the same ratio on each resample; weight-free), one T_eff figure
  per figures.teff_tau_sources (_teff_{source}) and the figure _tau_ksz_over_tau (per sample, against R).
- Generic tau sources (configs/tsz/ksz_ratio_sims_vel.yaml): a sims.tau_sources entry {name, array, scale, sigma,
  velocity, description} takes tau from the file's array (e.g. tau_ksz_own) and its resamples array + '_boot', as
  stored (scale none) or times sigma / v_los_data (scale sigma_over_vlos, the CENTRAL sigma on resamples, as
  tau_ksz_v300). Only the arrays the configured sources need are read (load_sim's want); the file's tau_names is
  recorded in the JSON. A file without a source's arrays skips it (noted); a generic source in none of the files
  stops the run (the three fixed names keep their skip-only rule). Every table and estimator works per source as
  above. Extra outputs (only with generic sources): _tau_source_over_tau.csv (each source over the direct tau, per
  bin and range, with bootstrap intervals), _velocity_sources.csv (vel_sigma_{x}, vel_r_own_{x}, vel_r_host_{x}
  per source), _source_summary.csv (per sample, simulation and variant: theta_sim, data/simulation and A_tau of
  every source side by side), _velocity.csv also, and the figure _tau_source_over_tau (one panel per sample, the
  simulations of figures.tau_ratio_sims, the variant figures.tau_ratio_variant).
- lensfit: the lensing-fit record of each data sample and simulation (lensfit.file, e.g.
  {tsz_root}/sims/lensfit/{sample}/{sim_label}.json); per fit, lensfit.fits.{fit}.fields (each with a `calibrated`
  verdict), and record-level lensfit.fields, read as candidate key paths per column, the first present wins; a field
  found in none of the records read stops the run (per fit); the whole record is copied into the JSON.
  _lensfit.csv: one row per sample, simulation, tau source and calibrated variant (column `fit`): that fit's fields
  (fit_*), the record-level ones (lensfit_*), and theta_sim, kT, data/simulation and the masses of the reference
  (sham) next to the calibrated variant (full selection, the figure range and weight map, the data beam). A missing
  record leaves those columns empty (noted). A fit with calibrated = false flags the rows of ITS calibrated variant
  (calibration_flag, with calibration_fit, in the comparison and lensfit tables) and keeps them out of the T_eff
  figures. --dry-run lists the records and the calibrated variant names missing from existing files (it reads their
  'variants' arrays only).
--out-dir writes elsewhere (no figure copies), e.g. for a regression run.

Run from desi/spec_Y3/ in rhliu_tSZ (login node):
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml --dry-run      # what it would read
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml --data-check   # data fits against the CSV only
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml                # everything
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims_lensfit.yaml        # calibrated variants, kSZ tau
--samples and --selections ('full', 'mstar-bin0of3', ...) restrict the data side (the full samples need no
per-object reads). Measured on 2026-11-20 with one thread (the BLAS thread variables default to 1 below): the data
check of all 120 fits 56 s and 1.1 GB; a full run on 20 synthetic simulation files of the schema with 1000 resamples
each 4 min 12 s, 1.1 GB.
"""
import argparse
import copy
import csv
import datetime
import glob
import itertools
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

# the fits use 2x2 to 9x9 matrices: threaded BLAS only adds overhead (and login-node load); an explicit setting wins
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402

SIM_STRINGS = ('variants', 'beams', 'selections')
SIM_PROFILES = ('y', 'tau')
SIM_BOOTS = ('y_boot', 'tau_boot')
SIM_MASSES = ('n_halo', 'mean_log10_mstar', 'mean_log10_mparent', 'log10_mean_mparent')
SIM_KSZ = ('tau_ksz', 'tau_ksz_boot')                         # optional: the simulated kSZ estimator (both or neither)
SIM_VEL = ('sigma_v_los', 'mean_v_los', 'sigma_v_axes')       # optional: [variant, sel] (sigma_v_axes [..., 3]), km/s
SIM_PER_SEL = SIM_MASSES + SIM_VEL
N_BISECT = 200   # bisection steps of d chi2 / d theta (stops early at machine precision)


##################################################################################
# Simulation files

def _strings(a: np.ndarray, name: str, path: str) -> List[str]:
    """A 1-d string array (unicode or bytes) as a list of str; refuses object arrays."""
    if a.ndim != 1:
        raise ValueError(f"{path}: {name} must be 1-d, got shape {a.shape}")
    if a.dtype.kind == 'U':
        out = [str(x) for x in a.tolist()]
    elif a.dtype.kind == 'S':
        out = [x.decode() for x in a.tolist()]
    else:
        raise ValueError(f"{path}: {name} must be a string array, got dtype {a.dtype}")
    if len(set(out)) != len(out):
        raise ValueError(f"{path}: {name} has repeated names {out}")
    return out


def array_role(name: str) -> str:
    """The shape role of an extra array requested from a simulation file: 'boot' ([variant, beam, sel, boot, R],
    a name ending in _boot), 'profile' ([variant, beam, sel, R], a name starting with tau_) or 'per_sel'
    ([variant, sel], e.g. vel_sigma_{name}, vel_r_own_{name})."""
    if name.endswith('_boot'):
        return 'boot'
    return 'profile' if name.startswith('tau_') else 'per_sel'


def load_sim(path: str, radii: np.ndarray, want: Sequence[str] = ()) -> Dict:
    """Read and validate one simulation file of the fixed schema.

    Args:
        path: The .npz file.
        radii: The data radii [arcmin]; R_arcmin must equal them (np.allclose, rtol 1e-6).
        want: Extra arrays to read when present (the generic tau sources' tau_{name}, tau_{name}_boot, their sigma
            and the vel_* arrays), validated by array_role; a profile without its _boot (or the reverse) is refused
            when both were requested. Only these are read, to keep the memory of the large resample arrays down.

    The optional arrays of the simulated kSZ estimator, tau_ksz [variant, beam, sel, R] and tau_ksz_boot
    [variant, beam, sel, boot, R] (the same halo resamples as y_boot and tau_boot), come both or neither; the optional
    velocities sigma_v_los, mean_v_los [variant, sel] and sigma_v_axes [variant, sel, 3] are validated when present.

    Returns:
        Dict with the name -> index maps ('variants', 'beams', 'selections'), the arrays, n_boot, the file record,
        the JSON sidecar (None if absent), has_ksz (tau_ksz and tau_ksz_boot present) and the optional arrays present.

    Raises:
        ValueError: On a missing array, a wrong shape or dtype, radii that differ from the data's, or tau_ksz without
            tau_ksz_boot (or the reverse).
    """
    need = ('R_arcmin',) + SIM_STRINGS + SIM_PROFILES + SIM_BOOTS + SIM_MASSES
    with np.load(path, allow_pickle=False) as f:
        miss = [k for k in need if k not in f.files]
        if miss:
            raise ValueError(f"{path}: missing arrays {miss}")
        arr = {k: f[k].copy() for k in need}
        optional = [k for k in SIM_KSZ + SIM_VEL if k in f.files]
        arr.update({k: f[k].copy() for k in optional})
        extra = [k for k in dict.fromkeys(want) if k in f.files and k not in arr]
        arr.update({k: f[k].copy() for k in extra})
        tau_names = _strings(f['tau_names'], 'tau_names', path) if 'tau_names' in f.files else None
    names = {k: _strings(arr[k], k, path) for k in SIM_STRINGS}
    nv, nb, ns = (len(names[k]) for k in SIM_STRINGS)
    rad = np.asarray(arr['R_arcmin'], float)
    if rad.ndim != 1:
        raise ValueError(f"{path}: R_arcmin must be 1-d")
    nR = len(rad)
    if nR != len(radii) or not np.allclose(rad, radii, rtol=1e-6, atol=0):
        raise ValueError(f"{path}: R_arcmin {rad} differs from the data radii {np.asarray(radii)}")
    for k in SIM_PROFILES:
        if arr[k].shape != (nv, nb, ns, nR):
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, nb, ns, nR)}")
    nboot = arr['y_boot'].shape[3] if arr['y_boot'].ndim == 5 else -1
    for k in SIM_BOOTS:
        if arr[k].shape != (nv, nb, ns, nboot, nR) or nboot < 2:
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, nb, ns, 'n_boot >= 2', nR)}")
    for k in SIM_MASSES:
        if arr[k].shape != (nv, ns):
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, ns)}")
    if len([k for k in SIM_KSZ if k in arr]) == 1:
        raise ValueError(f"{path}: {' and '.join(SIM_KSZ)} come together, found only {[k for k in SIM_KSZ if k in arr]}")
    expect = {'tau_ksz': (nv, nb, ns, nR), 'tau_ksz_boot': (nv, nb, ns, nboot, nR), 'sigma_v_los': (nv, ns),
              'mean_v_los': (nv, ns), 'sigma_v_axes': (nv, ns, 3)}
    for k in optional:
        if arr[k].shape != expect[k]:
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {expect[k]}")
    by_role = {'boot': (nv, nb, ns, nboot, nR), 'profile': (nv, nb, ns, nR), 'per_sel': (nv, ns)}
    for k in extra:
        if arr[k].shape != by_role[array_role(k)]:
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {by_role[array_role(k)]}")
    wanted = set(want)
    for k in extra:
        pair = k[:-len('_boot')] if array_role(k) == 'boot' else k + '_boot'
        if array_role(k) != 'per_sel' and pair in wanted and pair not in arr:
            raise ValueError(f"{path}: {k} and {pair} come together, found only {k}")
    side_path = os.path.splitext(path)[0] + '.json'
    side = None
    if os.path.exists(side_path):
        with open(side_path) as fh:
            side = json.load(fh)
    idx = {k: {n: i for i, n in enumerate(names[k])} for k in SIM_STRINGS}
    return {'path': os.path.realpath(path), 'record': R.file_record(path), 'names': names, 'idx': idx,
            'arrays': arr, 'n_boot': int(nboot), 'radii': rad, 'sidecar': side,
            'sidecar_record': R.file_record(side_path) if side is not None else None,
            'has_ksz': all(k in arr for k in SIM_KSZ), 'optional': optional, 'extra': extra,
            'tau_names': tau_names,
            'per_sel': set(SIM_PER_SEL) | {k for k in extra if array_role(k) == 'per_sel'}}


def sim_get(sim: Dict, key: str, variant: str, beam: Optional[str] = None,
            sel: Optional[str] = None) -> np.ndarray:
    """Array *key* of a simulation at the named variant (and beam and selection), indexed by name.

    Raises:
        KeyError: If a name is not in the file's string arrays.
    """
    ix = sim['idx']
    iv = ix['variants'][variant]
    if key in sim.get('per_sel', SIM_PER_SEL):
        return sim['arrays'][key][iv, ix['selections'][sel]]
    return sim['arrays'][key][iv, ix['beams'][beam], ix['selections'][sel]]


def has_names(sim: Dict, variant: str, beam: str, sel: str) -> bool:
    """Whether the simulation file has this variant, beam and selection."""
    ix = sim['idx']
    return variant in ix['variants'] and beam in ix['beams'] and sel in ix['selections']


EMPTY_NOTE = 'empty: n_halo 0 or NaN profiles, e.g. a skipped lensing fit'


def is_empty(sim: Dict, variant: str, sel: str) -> bool:
    """Whether a variant and selection the file names is empty: n_halo not > 0, or a central y or tau profile (any
    beam) not finite. The stacker keeps the name of a skipped variant (a lensing fit that is not calibrated) or an
    empty selection with n_halo 0 and NaN arrays. False if the file lacks the name (handled by the callers)."""
    ix = sim['idx']
    if variant not in ix['variants'] or sel not in ix['selections']:
        return False
    iv, js = ix['variants'][variant], ix['selections'][sel]
    a = sim['arrays']
    return not (a['n_halo'][iv, js] > 0 and np.all(np.isfinite(a['y'][iv, :, js]))
                and np.all(np.isfinite(a['tau'][iv, :, js])))


##################################################################################
# Tau sources, variants per sample, lensing-fit records

GENERIC_SCALES = ('none', 'sigma_over_vlos')


def tau_source_specs(entries: Sequence, v_los_data: float) -> Dict[str, Dict]:
    """The configured tau sources, name -> spec, in order.

    An entry is one of the three fixed names, with their earlier behaviour: 'tau' (kind 'direct', the direct stack),
    'tau_ksz' (kind 'ksz': tau_ksz, the simulated kSZ estimator with the sample's true velocity normalisation),
    f'tau_ksz_v{v_los_data:g}' (e.g. tau_ksz_v300; kind 'ksz_vdata': tau_ksz sigma_v_los / v_los_data). Or a generic
    dict (kind 'generic'): {name: <label>, array: tau_<x>, scale: none | sigma_over_vlos, sigma: <per-selection
    array, needed for sigma_over_vlos>, velocity: <x> (optional; the vel_sigma_<x>, vel_r_own_<x>, vel_r_host_<x>
    of the velocity table, default the array name without 'tau_'), description: <text for the CSV headers>
    (optional)}; its resamples are array + '_boot', and sigma_over_vlos multiplies both by the CENTRAL sigma of the
    variant and selection over v_los_data, as tau_ksz_v300 does.

    Raises:
        ValueError: On an unknown or repeated name, a malformed generic entry, or a list not starting with 'tau'.
    """
    known = {'tau': 'direct', 'tau_ksz': 'ksz', f"tau_ksz_v{v_los_data:g}": 'ksz_vdata'}
    out: Dict[str, Dict] = {}
    names = []
    for e in entries:
        if isinstance(e, str):
            if e not in known:
                raise ValueError(f"unknown tau sources {[e]}: known {list(known)} (v_los of the data config "
                                 f"{v_los_data:g}) or a generic {{name, array, scale, sigma}} entry")
            spec = {'kind': known[e]}
            if known[e] != 'direct':
                spec.update(array='tau_ksz', boot='tau_ksz_boot',
                            scale='sigma_over_vlos' if known[e] == 'ksz_vdata' else 'none',
                            sigma='sigma_v_los' if known[e] == 'ksz_vdata' else None, velocity=None)
            name = e
        elif isinstance(e, dict):
            bad = sorted(set(e) - {'name', 'array', 'scale', 'sigma', 'velocity', 'description'})
            name, arr, scale = e.get('name'), e.get('array'), e.get('scale', 'none')
            if bad or not name or not arr or scale not in GENERIC_SCALES:
                raise ValueError(f"tau source {e!r}: needs name and array, scale one of {GENERIC_SCALES}"
                                 + (f", unknown keys {bad}" if bad else ''))
            if name in known:
                raise ValueError(f"tau source {name!r}: the names {list(known)} are the fixed sources")
            if (scale == 'sigma_over_vlos') != bool(e.get('sigma')):
                raise ValueError(f"tau source {name!r}: sigma is given exactly when scale is sigma_over_vlos")
            vel = e.get('velocity') or (arr[len('tau_'):] if str(arr).startswith('tau_') else arr)
            spec = {'kind': 'generic', 'array': str(arr), 'boot': f"{arr}_boot", 'scale': scale,
                    'sigma': e.get('sigma'), 'velocity': str(vel), 'description': e.get('description')}
            name = str(name)
        else:
            raise ValueError(f"tau source {e!r}: a name or a {{name, array, scale, sigma}} entry")
        names.append(name)
        out[name] = spec
    if len(set(names)) != len(names) or not names or names[0] != 'tau':
        raise ValueError(f"tau_sources {names}: no repeats, and 'tau' (the direct stack) first")
    return out


def tau_source_kinds(names: Sequence, v_los_data: float) -> Dict[str, str]:
    """The kind of each configured tau source (tau_source_specs): 'direct', 'ksz', 'ksz_vdata' or 'generic'.

    Raises:
        ValueError: As tau_source_specs.
    """
    return {n: s['kind'] for n, s in tau_source_specs(names, v_los_data).items()}


def tau_source_arrays(spec: Dict) -> List[str]:
    """The optional arrays a generic tau source reads from a simulation file (its profile, resamples, sigma and the
    velocity-table arrays); none for the fixed sources (load_sim always reads theirs)."""
    if spec['kind'] != 'generic':
        return []
    v = spec['velocity']
    return [spec['array'], spec['boot']] + ([spec['sigma']] if spec['sigma'] else []) + \
        [f"vel_sigma_{v}", f"vel_r_own_{v}", f"vel_r_host_{v}"]


def tau_source_missing(sim: Dict, spec) -> str:
    """Why a simulation file cannot give this tau source ('' if it can); spec is a tau_source_specs entry (or, for
    the fixed sources, its kind)."""
    kind = spec if isinstance(spec, str) else spec['kind']
    if kind == 'direct':
        return ''
    if kind == 'generic':
        miss = [k for k in (spec['array'], spec['boot'], spec['sigma']) if k and k not in sim['arrays']]
        return f"no {' and '.join(miss)} in the file" if miss else ''
    if not sim['has_ksz']:
        return f"no {' and '.join(SIM_KSZ)} in the file"
    if kind == 'ksz_vdata' and 'sigma_v_los' not in sim['arrays']:
        return 'no sigma_v_los in the file'
    return ''


def tau_source_profiles(sim: Dict, spec: Dict, variant: str, beam: str, sel: str,
                        v_los_data: float) -> Tuple[np.ndarray, np.ndarray, float]:
    """The simulation tau of one source (a tau_source_specs entry): (profile (R,), resamples (boot, R), scale).

    'direct': tau, tau_boot; 'ksz': tau_ksz, tau_ksz_boot; 'ksz_vdata': both times scale = sigma_v_los / v_los_data,
    the CENTRAL sigma_v_los of the variant and selection also for every resample (the schema has no per-resample
    sigma); 'generic': its array and resamples, times sigma / v_los_data (central sigma) for scale sigma_over_vlos.
    The scale is 1 otherwise.
    """
    if spec['kind'] == 'direct':
        return sim_get(sim, 'tau', variant, beam, sel), sim_get(sim, 'tau_boot', variant, beam, sel), 1.
    t, tb = sim_get(sim, spec['array'], variant, beam, sel), sim_get(sim, spec['boot'], variant, beam, sel)
    if spec['scale'] == 'none':
        return t, tb, 1.
    scale = float(sim_get(sim, spec['sigma'], variant, sel=sel)) / v_los_data
    return t * scale, tb * scale, scale


def check_generic_sources(specs: Dict[str, Dict], sims: Dict, notes: List[str]) -> None:
    """Note, per file, each generic tau source it cannot give (tau_source_missing); stop if a generic source is in
    none of the loaded files (a wrong array name must not silently give no rows). The fixed sources keep their
    earlier rule (skipped with a note, never an error).

    Raises:
        ValueError: If simulation files were loaded and a generic source is in none of them.
    """
    for name, spec in specs.items():
        if spec['kind'] != 'generic':
            continue
        have = []
        for (t, lab), sim in sims.items():
            why = tau_source_missing(sim, spec)
            if why:
                notes.append(f"simulation {t}/{lab}: {why}: tau source {name} skipped for this file")
            else:
                have.append(lab)
        if sims and not have:
            raise ValueError(f"tau source {name} ({spec['array']}, {spec['boot']}"
                             + (f", {spec['sigma']}" if spec['sigma'] else '') + f") is in none of the "
                             f"{len(sims)} simulation files loaded: a wrong array name?")


def calibrated_variants(cfg: Dict) -> Dict[str, List[Tuple[str, str]]]:
    """lensfit.variants: per data sample, its calibrated variants and the fit of the lensing-fit record each is tied
    to, as [(variant, fit), ...] (e.g. LRG_z1: lensfit / primary, lensfit_comoving / comoving_matched).

    Raises:
        ValueError: On an entry that is not {variant, fit}, a fit missing from lensfit.fits or without a
            'calibrated' field, or a variant listed twice for one sample.
    """
    lf = cfg.get('lensfit') or {}
    fits = lf.get('fits') or {}
    for f, spec in fits.items():
        if 'calibrated' not in ((spec or {}).get('fields') or {}):
            raise ValueError(f"lensfit.fits.{f}.fields needs a 'calibrated' field (the verdict that flags rows)")
    out = {}
    for s, lst in (lf.get('variants') or {}).items():
        pairs = []
        for e in lst or []:
            if not isinstance(e, dict) or set(e) != {'variant', 'fit'}:
                raise ValueError(f"lensfit.variants[{s}]: each entry is {{variant: ..., fit: ...}}, got {e!r}")
            if e['fit'] not in fits:
                raise ValueError(f"lensfit.variants[{s}]: fit {e['fit']!r} is not in lensfit.fits {list(fits)}")
            pairs.append((str(e['variant']), str(e['fit'])))
        names = [v for v, _ in pairs]
        if len(set(names)) != len(names):
            raise ValueError(f"lensfit.variants[{s}] repeats a variant: {names}")
        out[s] = pairs
    return out


def sample_variant_map(cfg: Dict, samples: Sequence[str]) -> Dict[str, List[str]]:
    """The simulation variants compared with each data sample: sims.sample_variants[sample] if the config has that
    map, else sims.variants for every sample. With lensfit.variants (each sample's calibrated variants), whichever of
    the two gives the lists, per calibrated variant: a sample's list must hold its own calibrated variants and none of
    another sample's (a data sample is never compared with a selection calibrated on another sample's lensing), and
    two samples that share a simulation target (sims.sample_target) must not share a calibrated variant name (each
    has its own fits; samples on different targets may, the name then meaning different files).

    Raises:
        ValueError: If a sample has no entry, or the lists break the rules above.
    """
    sc = cfg['sims']
    sv = sc.get('sample_variants')
    if sv:
        miss = [s for s in samples if s not in sv]
        if miss:
            raise ValueError(f"sims.sample_variants has no entry for {miss}")
        out = {s: list(sv[s]) for s in samples}
    else:
        out = {s: list(sc['variants']) for s in samples}
    cal = calibrated_variants(cfg)
    names = {s: {v for v, _ in p} for s, p in cal.items()}
    tgt = sc.get('sample_target') or {}
    for s, o in itertools.combinations(sorted(cal), 2):
        common = sorted(names[s] & names[o])
        if common and tgt.get(s) is not None and tgt.get(s) == tgt.get(o):
            raise ValueError(f"lensfit.variants: {s} and {o} share the simulation target {tgt[s]} and the calibrated "
                             f"variant names {common}: each needs its own (e.g. lensfit_{s}, lensfit_{o})")
    for s in samples:
        if len(set(out[s])) != len(out[s]):
            raise ValueError(f"sims.sample_variants[{s}] repeats a variant: {out[s]}")
        miss = [v for v, _ in cal.get(s, []) if v not in out[s]]
        if miss:
            raise ValueError(f"lensfit.variants[{s}]: {miss} is not among the variants compared with it {out[s]}")
        others = set().union(*[names[o] for o in cal if o != s]) - names.get(s, set())
        foreign = sorted(others & set(out[s]))
        if foreign:
            raise ValueError(f"the variants of {s} list {foreign}, calibrated on another sample's lensing")
    return out


def lookup(rec, path: str):
    """The value at a dotted key path of a JSON record (integers index lists); KeyError if absent."""
    v = rec
    for part in path.split('.'):
        if isinstance(v, dict) and part in v:
            v = v[part]
        elif isinstance(v, list) and part.lstrip('-').isdigit() and -len(v) <= int(part) < len(v):
            v = v[int(part)]
        else:
            raise KeyError(path)
    return v


def lensfit_cell(v):
    """A lensing-fit value for a CSV cell: numbers and strings as they are, lists and dicts as compact JSON."""
    if isinstance(v, (dict, list)):
        return json.dumps(v, sort_keys=True, separators=(',', ':'))
    return v


def lensfit_fields(rec: Dict, fields: Dict[str, Sequence[str]]) -> Tuple[Dict, Dict[str, str], List[str]]:
    """The configured fields of a lensing-fit record: for each output name the first of its candidate key paths
    present. Returns (values, the key path used per field, the fields not found)."""
    vals, used, miss = {}, {}, []
    for name, paths in fields.items():
        for p in ([paths] if isinstance(paths, str) else list(paths)):
            try:
                vals[name], used[name] = lensfit_cell(lookup(rec, p)), p
                break
            except KeyError:
                continue
        else:
            miss.append(name)
    return vals, used, miss


def lensfit_path(cfg: Dict, root: str, sample: str, label: str) -> str:
    """lensfit.file for a data sample and simulation label."""
    return R.fmt(cfg['lensfit']['file'], tsz_root=root, sample=sample, sim_label=label)


def read_lensfit(cfg: Dict, root: str, samples: Sequence[str], notes: List[str]) -> Dict[Tuple[str, str], Dict]:
    """The lensing-fit record of each data sample and simulation of its target: the record-level lensfit.fields
    (vals, used) and, for each fit the samples' calibrated variants use, lensfit.fits.{fit}.fields (fit_vals[fit],
    fit_used[fit]).

    Returns:
        {(sample, sim_label): {'path', 'record' (size, mtime), 'content' (the whole JSON), 'vals', 'used',
        'fit_vals', 'fit_used'}} or {'path', 'missing': True, ...} (empty dicts) for a record that is absent (noted).

    Raises:
        ValueError: If a configured field, record-level or of one fit, is found in none of the records read (a
            wrong key must not give an empty column silently).
    """
    lf = cfg['lensfit']
    cal = calibrated_variants(cfg)
    rec_fields = lf.get('fields') or {}
    fits = sorted({f for s in samples for _, f in cal.get(s, [])})
    fit_fields = {f: lf['fits'][f]['fields'] for f in fits}
    out, found = {}, set()
    for sample in samples:
        for lab in cfg['sims']['labels'].get(cfg['sims']['sample_target'][sample]) or []:
            path = lensfit_path(cfg, root, sample, lab)
            if not os.path.exists(path):
                notes.append(f"lensing fit {sample}/{lab}: {path} missing: its summary columns left empty")
                out[(sample, lab)] = {'path': path, 'missing': True, 'vals': {}, 'used': {},
                                      'fit_vals': {f: {} for f in fits}, 'fit_used': {f: {} for f in fits}}
                continue
            with open(path) as fh:
                rec = json.load(fh)
            vals, used, miss = lensfit_fields(rec, rec_fields)
            found |= {('', k) for k in used}
            ent = {'path': path, 'record': R.file_record(path), 'content': rec, 'vals': vals, 'used': used,
                   'fit_vals': {}, 'fit_used': {}}
            for f in fits:
                fv, fu, fm = lensfit_fields(rec, fit_fields[f])
                ent['fit_vals'][f], ent['fit_used'][f] = fv, fu
                found |= {(f, k) for k in fu}
                miss += [f"{f}.{k}" for k in fm]
            if miss:
                notes.append(f"lensing fit {path}: no key for {miss}: those columns empty")
            out[(sample, lab)] = ent
    n_read = sum('content' in r for r in out.values())
    never = [f"fields.{k} {rec_fields[k]}" for k in rec_fields if ('', k) not in found]
    never += [f"fits.{f}.fields.{k} {fit_fields[f][k]}" for f in fits for k in fit_fields[f] if (f, k) not in found]
    if n_read and never:
        raise ValueError(f"lensfit {never} are in none of the {n_read} lensing-fit records read: a wrong key name?")
    return out


def not_calibrated(cal: Dict[str, List[Tuple[str, str]]], lf_recs: Dict[Tuple[str, str], Dict]) -> Dict:
    """{(sample, sim_label, variant): flags} for each calibrated variant whose own fit says calibrated = false."""
    out = {}
    for (s, lab), r in lf_recs.items():
        for v, f in cal.get(s, []):
            fv = r['fit_vals'].get(f, {})
            if fv.get('calibrated') is False:
                out[(s, lab, v)] = fv.get('flags')
    return out


def calibration_flag(sample: str, label: str, variant: str, not_cal: Dict[Tuple[str, str, str], object]) -> str:
    """'' or why a row of a calibrated variant is not calibrated (the verdict of its own fit in the record)."""
    if (sample, label, variant) not in not_cal:
        return ''
    flags = not_cal[(sample, label, variant)]
    if isinstance(flags, str) and flags.startswith('['):   # a list, as lensfit_cell writes it
        flags = '; '.join(str(x) for x in json.loads(flags))
    return f"lensing fit not calibrated ({flags if flags not in (None, '') else 'no flags given'})"


def check_calibrated_rows(cfg: Dict, samples: Sequence[str], svar: Dict[str, List[str]], sims: Dict,
                          theta_res: Dict, not_cal: Dict, notes: List[str]) -> None:
    """Every calibrated variant of a sample (lensfit.variants, compared per svar) must have simulation rows from some
    file of its target, unless every loaded file of the target marks that variant empty in all selections
    (is_empty) or that variant's own fit in the sample's record for the file says it is not calibrated: then a
    prominent note.

    Raises:
        ValueError: If a calibrated variant gave no row and some file holds neither excuse.
    """
    cal = calibrated_variants(cfg)
    have = {(k[0], k[5]) for k in theta_res}
    for s in samples:
        for v, fit in cal.get(s, []):
            if v not in svar[s] or (s, v) in have:
                continue
            tgt = cfg['sims']['sample_target'][s]
            unexcused = []
            for (t, lab), sim in sims.items():
                if t != tgt:
                    continue
                empty = v in sim['idx']['variants'] and \
                    all(is_empty(sim, v, sel) for sel in sim['names']['selections'])
                if not (empty or (s, lab, v) in not_cal):
                    unexcused.append(lab)
            if unexcused:
                raise ValueError(f"{s}: its calibrated variant {v!r} (fit {fit}) gave no simulation row, and the "
                                 f"files of {tgt} for {unexcused} neither mark it empty nor have a {fit} fit that "
                                 "says 'not calibrated'")
            notes.insert(0, f"NOTE: {s} has NO row for its calibrated variant {v!r} (fit {fit}: every file of {tgt} "
                            "marks it empty or that fit is not calibrated)")


##################################################################################
# The simulation's theta: fit_ratio's chi2 with the data's covariances, vectorised over resamples

def whitening(Cy_h: np.ndarray, Ct_h: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """P and lam with P (C_y + theta^2 C_tau) P^T = diag(1 + theta^2 lam) (covariances already Hartlap-scaled)."""
    L = np.linalg.cholesky(Cy_h)
    Li = np.linalg.inv(L)
    M = Li @ Ct_h @ Li.T
    lam, U = np.linalg.eigh(0.5 * (M + M.T))
    return U.T @ Li, lam


def _chi2(theta: np.ndarray, a: np.ndarray, b: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """chi2 at theta (..., m) for whitened a, b (..., p) broadcast to (..., m)."""
    th = theta[..., None]
    return np.sum((a[..., None, :] - th * b[..., None, :]) ** 2 / (1. + th ** 2 * lam), axis=-1)


def _dchi2(theta: np.ndarray, a: np.ndarray, b: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """d chi2 / d theta at theta (n,) for a, b (n, p)."""
    th = theta[:, None]
    r, q = a - th * b, 1. + th ** 2 * lam
    return np.sum((-2. * b * r * q - 2. * th * lam * r ** 2) / q ** 2, axis=-1)


def theta_estimator(y: np.ndarray, tau: np.ndarray, Cy_h: np.ndarray, Ct_h: np.ndarray, n_phi: int = R.N_PHI,
                    chunk: int = 64) -> Dict[str, np.ndarray]:
    """theta = argmin (y - theta tau)^T (C_y + theta^2 C_tau)^-1 (y - theta tau) for one or many profile pairs.

    The estimator of tsz_ksz_ratio.fit_ratio without a cross-covariance: theta = s tan(phi) on a phi grid
    (s = sqrt(y^T C_y^-1 y / tau^T C_y^-1 tau), 1 if undefined), the grid minimum refined by bisection of
    d chi2 / d theta between its grid neighbours. The best fit is at +-inf by fit_ratio's rules, applied on fit_ratio's
    own grid (R.N_PHI points) whatever n_phi is: chi2(+-inf) = tau^T C_tau^-1 tau below the finite minimum, or the
    argmin of fit_ratio's grid within R.N_EDGE steps of either end, that argmin being the lower of the two points of
    fit_ratio's grid that bracket the refined minimum (exact where chi2 is unimodal between them); the sign is that
    of the half of the grid, so at exactly tau = 0 (s = 1, chi2 flat at large |theta|) it is arbitrary, as in
    fit_ratio. So n_phi only sets how finely the minimum is bracketed, not where infinity starts.

    Args:
        y, tau: (..., p) profiles (the leading axes, e.g. bootstrap resamples, are fitted independently).
        Cy_h, Ct_h: (p, p) covariances, already divided by their Hartlap factors.
        n_phi: Points of the phi grid that brackets the minimum (its ends are fit_ratio's).
        chunk: Profiles per grid evaluation (memory: chunk x n_phi x p doubles).

    Returns:
        Dict with theta, chi2_min and at_infinity, each of shape y.shape[:-1].
    """
    y, tau = np.broadcast_arrays(np.asarray(y, float), np.asarray(tau, float))
    shape, p = y.shape[:-1], y.shape[-1]
    P, lam = whitening(np.asarray(Cy_h, float), np.asarray(Ct_h, float))
    a, b = y.reshape(-1, p) @ P.T, tau.reshape(-1, p) @ P.T
    n = len(a)
    snr_y2, ty = np.sum(a ** 2, -1), np.sum(b ** 2, -1)
    chi2_inf = np.sum(b ** 2 / lam, -1)
    with np.errstate(divide='ignore', invalid='ignore'):
        s = np.where((ty > 0) & (snr_y2 > 0), np.sqrt(snr_y2 / ty), 1.)
    s = np.where(np.isfinite(s) & (s > 0), s, 1.)
    eps = 1e-9
    phi = np.linspace(-np.pi / 2 + eps, np.pi / 2 - eps, n_phi)
    tphi = np.tan(phi)
    i0 = np.empty(n, int)
    c0 = np.empty(n)
    for j in range(0, n, chunk):
        sl = slice(j, j + chunk)
        c = _chi2(s[sl, None] * tphi[None, :], a[sl], b[sl], lam)
        i0[sl] = np.argmin(c, axis=1)
        c0[sl] = c[np.arange(len(c)), i0[sl]]
    # bisection of d chi2 / d theta on [theta(i0 - 1), theta(i0 + 1)] (theta increases with phi)
    lo = s * tphi[np.maximum(i0 - 1, 0)]
    hi = s * tphi[np.minimum(i0 + 1, n_phi - 1)]
    glo, ghi = _dchi2(lo, a, b, lam), _dchi2(hi, a, b, lam)
    ok = (glo < 0) & (ghi > 0)
    for _ in range(N_BISECT):
        mid = 0.5 * (lo + hi)
        gm = _dchi2(mid, a, b, lam)
        lo, hi = np.where(ok & (gm < 0), mid, lo), np.where(ok & (gm >= 0), mid, hi)
        if np.all(~ok | (hi - lo <= 2. * np.finfo(float).eps * np.abs(mid))):
            break
    th_ref = 0.5 * (lo + hi)
    c_ref = _chi2(th_ref[:, None], a, b, lam)[:, 0]
    th_grid = s * tphi[i0]
    use_ref = ok & (c_ref <= c0)
    theta = np.where(use_ref, th_ref, th_grid)
    chi2_min = np.where(use_ref, c_ref, c0)
    # the argmin of fit_ratio's grid (R.N_PHI points, the same ends): the lower of its two points around the minimum
    step = (np.pi - 2. * eps) / (R.N_PHI - 1)
    phi_hat = np.clip(np.arctan(theta / s), -np.pi / 2 + eps, np.pi / 2 - eps)
    jf = np.clip(np.floor((phi_hat + np.pi / 2 - eps) / step).astype(int), 0, R.N_PHI - 2)
    pf = -np.pi / 2 + eps + step * np.stack([jf, jf + 1], axis=1)
    pf[:, 1] = np.where(jf + 1 == R.N_PHI - 1, np.pi / 2 - eps, pf[:, 1])
    cf = _chi2(s[:, None] * np.tan(pf), a, b, lam)
    i_fine = np.where(cf[:, 1] < cf[:, 0], jf + 1, jf)
    at_inf = (chi2_inf < chi2_min) | (i_fine < R.N_EDGE) | (i_fine >= R.N_PHI - R.N_EDGE)
    theta = np.where(at_inf, np.where(i_fine >= R.N_PHI // 2, np.inf, -np.inf), theta)
    chi2_min = np.where(at_inf, np.minimum(chi2_inf, chi2_min), chi2_min)
    return {'theta': theta.reshape(shape), 'chi2_min': chi2_min.reshape(shape), 'at_infinity': at_inf.reshape(shape),
            'i_fine': i_fine.reshape(shape)}


MAX_NONFINITE_FRAC = 0.02   # default of sims.max_nonfinite_frac: more non-finite resamples than this flags the row


def percentile_with_inf(values: np.ndarray, q: float) -> float:
    """numpy's linear percentile over values that may hold +-inf, ordered beyond every finite value on their side.

    Equal to np.percentile(values, q) when all values are finite. Between a finite neighbour and an infinite one the
    interpolation gives the infinite one (an open interval), unless it falls exactly on the finite point.
    """
    x = np.sort(np.asarray(values, float).ravel())
    if len(x) == 0:
        return np.nan
    h = (len(x) - 1) * q / 100.
    k = int(np.floor(h))
    f = h - k
    if k >= len(x) - 1 or f == 0.:
        return float(x[min(k, len(x) - 1)])
    lo, hi = x[k], x[k + 1]
    if np.isfinite(lo) and np.isfinite(hi):
        return float(lo + f * (hi - lo))
    if lo == hi:                # both +inf or both -inf
        return float(lo)
    if np.isinf(lo) and np.isinf(hi):   # between -inf and +inf: undefined
        return np.nan
    return float(lo if np.isinf(lo) else hi)


def boot_summary(values: np.ndarray, max_nonfinite_frac: float = MAX_NONFINITE_FRAC) -> Dict:
    """Bootstrap summary: p16 and p84 over ALL resamples (+-inf beyond every finite value: a percentile can be
    infinite, an open interval), the standard deviation (ddof = 1) over the finite ones only, the counts of +-inf and
    NaN resamples (NaN, e.g. inf / inf in a ratio, are left out of the percentiles) and a flag.

    Returns:
        Dict with n_boot, n_nonfinite (inf and NaN), frac_nonfinite, p16, p84, std_finite and boot_flag ('' or
        why: an infinite percentile, a non-finite fraction above max_nonfinite_frac).
    """
    v = np.asarray(values, float).ravel()
    nan = np.isnan(v)
    fin = v[np.isfinite(v)]
    n_nf = int(len(v) - len(fin))
    out = {'n_boot': int(len(v)), 'n_nonfinite': n_nf, 'frac_nonfinite': n_nf / len(v) if len(v) else np.nan}
    vv = v[~nan]
    out['p16'] = percentile_with_inf(vv, 16.) if len(vv) >= 2 else np.nan
    out['p84'] = percentile_with_inf(vv, 84.) if len(vv) >= 2 else np.nan
    out['std_finite'] = float(np.std(fin, ddof=1)) if len(fin) >= 2 else np.nan
    flags = []
    if np.isinf(out['p16']) or np.isinf(out['p84']):
        flags.append('bootstrap interval open (infinite percentile)')
    if len(v) and out['frac_nonfinite'] > max_nonfinite_frac:
        flags.append(f"non-finite resamples {out['frac_nonfinite']:.3g} > {max_nonfinite_frac:g}")
    if nan.any():
        flags.append(f"{int(nan.sum())} NaN resamples left out of the percentiles")
    out['boot_flag'] = '; '.join(flags)
    return out


##################################################################################
# Comparison statistics

def amplitude_fit(d: np.ndarray, m: np.ndarray, C: np.ndarray) -> Dict:
    """Generalised least squares of d = A m with covariance C (already Hartlap-scaled).

    Returns:
        Dict with A, A_err, chi2_min, dof (n - 1), pte, chi2_A1 (chi2 of d - m), pte_A1 (dof n).
    """
    d, m = np.asarray(d, float), np.asarray(m, float)
    W = np.linalg.inv(C)
    mm = float(m @ W @ m)
    if not mm > 0:
        return {'A': np.nan, 'A_err': np.nan, 'chi2_min': np.nan, 'dof': len(d) - 1, 'pte': np.nan,
                'chi2_A1': np.nan, 'pte_A1': np.nan}
    A = float(m @ W @ d) / mm
    r, r1 = d - A * m, d - m
    c, c1 = float(r @ W @ r), float(r1 @ W @ r1)
    n = len(d)
    return {'A': A, 'A_err': 1. / np.sqrt(mm), 'chi2_min': c, 'dof': n - 1,
            'pte': float(stats.chi2.sf(c, n - 1)) if n > 1 else np.nan, 'chi2_A1': c1,
            'pte_A1': float(stats.chi2.sf(c1, n))}


def amplitude_boot(d: np.ndarray, M: np.ndarray, C: np.ndarray) -> np.ndarray:
    """The amplitude of amplitude_fit for each simulation resample: A_k = m_k^T W d / m_k^T W m_k (W = C^-1, the
    data weights); NaN where m_k^T W m_k <= 0."""
    W = np.linalg.inv(np.asarray(C, float))
    M = np.asarray(M, float)
    num, den = M @ W @ np.asarray(d, float), np.einsum('ki,ij,kj->k', M, W, M)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(den > 0, num / den, np.nan)


def std_finite(x: np.ndarray) -> float:
    """Standard deviation (ddof = 1) over the finite values; NaN with fewer than two."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) >= 2 else np.nan


def ratio_errors(theta_d: float, lo_d: float, hi_d: float, status_d: str, theta_s: float, p16_s: float,
                 p84_s: float) -> Dict:
    """data/simulation r = theta_d / theta_s and its error pieces.

    Data piece: the data interval [lo_d, hi_d] divided by theta_s (exact). Simulation piece: theta_d divided by the
    bootstrap interval [p16_s, p84_s] (exact, valid when it is finite, contains theta_s and excludes zero). Combined,
    per side, in quadrature (the two errors independent, first order); only for a 'closed' data interval and a valid
    simulation interval, else ratio_flag says why and the combined error is NaN (a negative half-width never enters).
    nsigma_from_1 takes r at face value: it assumes the data's tau normalisation (r_V v_los) equals the simulations'
    true one.
    """
    out = {'data_over_sim': np.nan, 'err_data_lo': np.nan, 'err_data_hi': np.nan, 'err_sim_lo': np.nan,
           'err_sim_hi': np.nan, 'err_lo': np.nan, 'err_hi': np.nan, 'nsigma_from_1': np.nan, 'ratio_flag': ''}
    flags = []
    if not (np.isfinite(theta_d) and np.isfinite(theta_s)) or theta_s == 0:
        out['ratio_flag'] = 'theta not finite or zero'
        return out
    r = theta_d / theta_s
    out['data_over_sim'] = r
    with np.errstate(divide='ignore', invalid='ignore'):
        dl, dh = sorted((lo_d / theta_s, hi_d / theta_s))
    out['err_data_lo'], out['err_data_hi'] = r - dl, dh - r
    if status_d != 'closed':
        flags.append(f'data interval {status_d}')
    if not (np.isfinite(p16_s) and np.isfinite(p84_s)):
        flags.append('simulation bootstrap interval open or undefined')
    elif not p16_s <= theta_s <= p84_s:
        flags.append('simulation theta outside its bootstrap interval')
    elif not p16_s * p84_s > 0:
        flags.append('simulation bootstrap interval includes zero')
    else:
        sl, sh = sorted((theta_d / p84_s, theta_d / p16_s))
        out['err_sim_lo'], out['err_sim_hi'] = r - sl, sh - r
    pieces = [out[k] for k in ('err_data_lo', 'err_data_hi', 'err_sim_lo', 'err_sim_hi')]
    if not flags and not all(np.isfinite(x) and x >= 0 for x in pieces):
        flags.append('negative or non-finite error piece')
    if not flags:
        out['err_lo'] = float(np.hypot(out['err_data_lo'], out['err_sim_lo']))
        out['err_hi'] = float(np.hypot(out['err_data_hi'], out['err_sim_hi']))
        e = out['err_lo'] if r >= 1 else out['err_hi']
        out['nsigma_from_1'] = (r - 1.) / e if e > 0 else np.nan
    out['ratio_flag'] = '; '.join(flags)
    return out


def range_bins(radii: np.ndarray, rg: Dict) -> np.ndarray:
    """Indices of the bins in a radial range (the rule of tsz_ksz_ratio.run)."""
    return np.where((radii >= rg['r_min'] - 1e-6) & (radii <= rg['r_max'] + 1e-6))[0]


##################################################################################
# Data side

def data_config(cfg: Dict) -> Tuple[Dict, str]:
    """The data config (a deep copy, ksz.zero_v restricted to the primary) and the primary convention.

    Raises:
        ValueError: If data.zero_v is not one of the data config's conventions.
    """
    path = cfg['data']['config']
    if not os.path.isabs(path):
        path = os.path.join(HERE, path)
    with open(path) as f:
        dcfg = yaml.safe_load(f)
    dcfg = copy.deepcopy(dcfg)
    dcfg['_config_path'] = os.path.realpath(path)
    zv = cfg['data']['zero_v']
    listed = dcfg['ksz'].get('zero_v', ['catalogue_mean'])
    if zv not in listed:
        raise ValueError(f"data.zero_v {zv!r} is not among the data config's conventions {listed}")
    dcfg['ksz']['zero_v'] = [zv]
    return dcfg, zv


def data_outputs(dcfg: Dict) -> Tuple[str, str]:
    """The data script's CSV and JSON of this data config."""
    o = dcfg['output']
    return (os.path.join(o['out_dir'], f"ksz_ratio_{o['tag']}.csv"),
            os.path.join(o['out_dir'], f"ksz_ratio_{o['tag']}.json"))


def selected_ranges(cfg: Dict, dcfg: Dict) -> List[Dict]:
    """The data config's ranges named in cfg['ranges'], in that order."""
    by = {g['name']: g for g in dcfg['ranges']}
    miss = [n for n in cfg['ranges'] if n not in by]
    if miss:
        raise ValueError(f"ranges {miss} are not in the data config ({list(by)})")
    return [by[n] for n in cfg['ranges']]


def load_data(dcfg: Dict, samples: Sequence[str], selections: Sequence[Optional[str]],
              notes: List[str], csv_rows: Sequence[Dict[str, str]] = ()) -> Tuple[Dict, Dict]:
    """The data vectors and covariances per (sample, selection label, map), through tsz_ksz_ratio's loaders.

    An input that is missing is skipped with a note, unless the data CSV has rows for it (sample, selection, zero_v,
    map): then the data script did fit it and the run stops.

    Returns:
        (data, subset_mean_checks): data[(sample, sel, map)] holds y, Cy, n_y, tau, Ct, n_tau, radii, the zero_v
        label of the data CSV, the cross-covariance (or None) and the input records.

    Raises:
        ValueError: If an input is missing for which the data CSV has rows.
    """
    in_csv = {(r['sample'], r['selection'], r['zero_v'], r['map']) for r in csv_rows}

    def missing(what: str, sample: str, sel: Optional[str], zlab: str, maps: Sequence[str]) -> None:
        had = [m for m in maps if (sample, R.sel_label(sel), zlab, m) in in_csv]
        if had:
            raise ValueError(f"data {sample}/{R.sel_label(sel)}/{zlab}: {what} input missing, but the data CSV has "
                             f"rows for it (maps {had}): the inputs have changed since the data script ran")
        notes.append(f"data {sample}/{R.sel_label(sel)}/{zlab}/{' '.join(maps)}: {what} input missing, skipped")

    conv = dcfg['conversion']
    out, cache, checks = {}, {}, {}
    for sample in samples:
        spec = dcfg['samples'][sample]
        factor = R.tau_per_uK(spec['r_V'], conv['T_CMB_K'], conv['v_los_km_s'], conv['c_km_s'])
        for sel in selections:
            pairs = R.ksz_inputs(dcfg, sample, spec, sel, cache, checks)
            if len(pairs) != 1:
                raise RuntimeError(f"{sample}/{R.sel_label(sel)}: expected one kSZ convention, got {len(pairs)}")
            zlab, ksz = pairs[0]
            if ksz is None:
                missing('kSZ', sample, sel, zlab, dcfg['tsz']['maps'])
                continue
            tau, Ct = R.ksz_to_tau(ksz['profile'], ksz['cov'], factor)
            for m in dcfg['tsz']['maps']:
                tsz = R.load_tsz(dcfg, sample, spec, sel, m)
                if tsz is None:
                    missing('tSZ', sample, sel, zlab, [m])
                    continue
                if not np.allclose(tsz['radii'], ksz['radii'], rtol=1e-6, atol=0):
                    raise ValueError(f"{sample}/{R.sel_label(sel)}: tSZ radii {tsz['radii']} != kSZ {ksz['radii']}")
                cross, cpath = R.load_cross(dcfg, sample, sel, m, factor)
                out[(sample, R.sel_label(sel), m)] = {
                    'cat': spec['cat'], 'zero_v': zlab, 'y': tsz['profile'], 'Cy': tsz['cov'], 'n_y': tsz['n'],
                    'tau': tau, 'Ct': Ct, 'n_tau': ksz['n'], 'radii': tsz['radii'], 'cross': cross,
                    'records': {'tsz': tsz['file'], 'tsz_cov': tsz['kind'], 'tsz_selection_check': tsz['selection_check'],
                                'ksz': ksz['file'], 'ksz_cov': ksz['cov_file'], 'ksz_cov_source': ksz['cov_source'],
                                'ksz_n_boot': ksz['n'], 'tau_per_uK': factor, 'cross_cov': cpath or None}}
    return out, checks


def read_csv_rows(path: str) -> List[Dict[str, str]]:
    """Rows of a CSV written by tsz_ksz_ratio.csv_text ('# ' comment lines on top)."""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith('#')]
    return list(csv.DictReader(lines))


def csv_string(v) -> str:
    """A value formatted exactly as tsz_ksz_ratio.csv_text writes it (unquoted)."""
    s = R.csv_text([{'v': v}], '').splitlines()[1]
    return s[1:-1] if s.startswith('"') and s.endswith('"') else s


def record_mismatches(rec: Dict, ref: Optional[Dict]) -> List[str]:
    """Differences between this run's input records and the data JSON's for one key (files with a size only)."""
    if ref is None:
        return ['no record in the data JSON']
    out = []
    for k in ('tsz', 'ksz', 'ksz_cov'):
        a, b = rec.get(k) or {}, ref.get(k) or {}
        if 'size' not in a:
            continue
        if a.get('path') != b.get('path') or a.get('size') != b.get('size') or \
                abs(float(a.get('mtime', 0)) - float(b.get('mtime', -1))) > 1e-3:
            out.append(f"{k}: now {a.get('path')} ({a.get('size')} B, mtime {a.get('mtime')}), data JSON "
                       f"{b.get('path')} ({b.get('size')} B, mtime {b.get('mtime')})")
    return out


def fit_data(data: Dict, ranges: List[Dict], deltas: Sequence[float], csv_rows: List[Dict[str, str]],
             data_json: Dict) -> Tuple[Dict, List[Dict]]:
    """Fit every data key and range with tsz_ksz_ratio.fit_ratio and check it against the data CSV.

    The recomputed values, formatted as the CSV writes them ('.6g'), must equal the CSV's strings for theta, the
    Delta chi2 intervals and their status, chi2_min, pte, n_y, n_tau and n_bins.

    Raises:
        ValueError: On a missing CSV row or any difference (the message lists whether the inputs still match the data
            JSON's records).
    """
    by = {(r['sample'], r['selection'], r['zero_v'], r['map'], r['range']): r for r in csv_rows}
    fits, rows = {}, []
    for (sample, sel, m), d in data.items():
        for rg in ranges:
            ib = range_bins(d['radii'], rg)
            c = None if d['cross'] is None else d['cross'][np.ix_(ib, ib)]
            r = R.fit_ratio(d['y'][ib], d['Cy'][np.ix_(ib, ib)], d['tau'][ib], d['Ct'][np.ix_(ib, ib)],
                            n_y=d['n_y'], n_tau=d['n_tau'], cov_yt=c, deltas=deltas)
            r['n_bins'] = len(ib)
            fits[(sample, sel, m, rg['name'])] = r
            key = (sample, sel, d['zero_v'], m, rg['name'])
            jkey = '/'.join(key[:4])
            mism = record_mismatches(d['records'], data_json.get('inputs', {}).get(jkey))
            row = by.get(key)
            if row is None:
                raise ValueError(f"data CSV has no row {key}; inputs vs data JSON: {mism or 'match'}")
            ours = {'theta': r['theta'], 'chi2_min': r['chi2_min'], 'pte': r['pte'], 'n_y': d['n_y'],
                    'n_tau': d['n_tau'], 'n_bins': len(ib)}
            for dl in deltas:
                k = f"{dl:g}"
                ours.update({f'theta_lo_d{k}': r[f'lo_{k}'], f'theta_hi_d{k}': r[f'hi_{k}'],
                             f'interval_d{k}': r[f'status_{k}']})
            diff = {f: (csv_string(v), row.get(f)) for f, v in ours.items() if csv_string(v) != row.get(f)}
            if diff:
                raise ValueError(f"data fit {key} differs from the data CSV: {diff}; inputs vs data JSON: "
                                 f"{mism or 'match (same files, sizes and mtimes)'}")
            rows.append({'sample': sample, 'selection': sel, 'zero_v': d['zero_v'], 'map': m, 'range': rg['name'],
                         'n_bins': len(ib), 'theta_recomputed': r['theta'], 'theta_csv': row['theta'],
                         'theta_lo_d1': r['lo_1'], 'theta_hi_d1': r['hi_1'], 'interval_d1': r['status_1'],
                         'fields_compared': ' '.join(ours), 'agree': True,
                         'inputs_match_data_json': not mism, 'input_mismatches': '; '.join(mism)})
    return fits, rows


##################################################################################
# Plan (dry run) and inputs

def sim_paths(cfg: Dict, root: str, target: str, label: str) -> str:
    s = cfg['sims']
    return R.fmt(s['file'], sims_root=R.fmt(s['root'], tsz_root=root), target=target, sim_label=label)


def plan(cfg: Dict, dcfg: Dict, samples: Sequence[str], selections: Sequence[Optional[str]]) -> Dict:
    """What a run would read, from the config templates alone (no per-object reads, nothing opened)."""
    root = dcfg['tsz']['root']
    k = dcfg['ksz']
    dcsv, djson = data_outputs(dcfg)
    p = {'data_config': dcfg['_config_path'], 'data_csv': dcsv, 'data_json': djson, 'data': [], 'sims': [],
         'unlisted_sims': []}
    for sample in samples:
        spec = dcfg['samples'][sample]
        for sel in selections:
            kw = dict(ksz_root=k['root'], sample=sample, cat=spec['cat'], sub=spec.get('sub', ''), sel=sel)
            ent = {'sample': sample, 'selection': R.sel_label(sel),
                   'tsz': R.fmt(dcfg['tsz']['full'] if sel is None else dcfg['tsz']['selection'], tsz_root=root,
                                sample=sample, cat=spec['cat'], sel=sel),
                   'ksz': R.fmt(k['full'], **dict(kw, sel=None)) if sel is None else None}
            if sel is not None:
                ent['ksz_masscut'] = R.fmt(k['masscut'], **kw, mbin=sel.replace('mstar-bin', 'mbin'))
                ent['ksz_selection_run'] = R.fmt(k['selection'], **kw)
                ent['selection_file'] = R.fmt(k['selection_file'], tsz_root=root, cat=spec['cat'], sel=sel)
                ent['per_object'] = R.fmt(k['full'], **dict(kw, sel=None)) + ' (DSigma_lensing_filt{map,mask}.txt) + ' \
                    + spec['catalogue']
            p['data'].append(ent)
    targets = []
    for sample in samples:
        t = cfg['sims']['sample_target'][sample]
        if t not in targets:
            targets.append(t)
    for t in targets:
        labels = cfg['sims']['labels'].get(t) or []
        for lab in labels:
            path = sim_paths(cfg, root, t, lab)
            p['sims'].append({'target': t, 'sim': lab, 'path': path, 'exists': os.path.exists(path)})
        d = os.path.dirname(sim_paths(cfg, root, t, 'X'))
        listed = {os.path.realpath(sim_paths(cfg, root, t, lab)) for lab in labels}
        for f in sorted(glob.glob(os.path.join(d, '*.npz'))):
            if os.path.realpath(f) not in listed:
                p['unlisted_sims'].append({'target': t, 'path': f})
    if cfg.get('lensfit'):
        # the calibrated variant names each existing file lacks (only its 'variants' array is read)
        cal = calibrated_variants(cfg)
        p['missing_calibrated'] = []
        for e in p['sims']:
            if not e['exists']:
                continue
            with np.load(e['path'], allow_pickle=False) as f:
                names = set(_strings(f['variants'], 'variants', e['path'])) if 'variants' in f.files else set()
            for sample in samples:
                if cfg['sims']['sample_target'][sample] != e['target']:
                    continue
                for v, fit in cal.get(sample, []):
                    if v not in names:
                        p['missing_calibrated'].append({'sample': sample, 'sim': e['sim'], 'variant': v,
                                                        'fit': fit, 'path': e['path']})
        p['lensfit'] = []
        for sample in samples:
            for lab in cfg['sims']['labels'].get(cfg['sims']['sample_target'][sample]) or []:
                path = lensfit_path(cfg, root, sample, lab)
                p['lensfit'].append({'sample': sample, 'sim': lab, 'path': path, 'exists': os.path.exists(path)})
    return p


def print_plan(p: Dict, outputs: Dict) -> None:
    print(f"[ksz_ratio_sims] dry run; data config {p['data_config']}")
    for k in ('data_csv', 'data_json'):
        print(f"  {k}: {p[k]} [{'exists' if os.path.exists(p[k]) else 'MISSING'}]")
    for e in p['data']:
        print(f"  data {e['sample']}/{e['selection']}:")
        for k in ('tsz', 'ksz', 'ksz_masscut', 'ksz_selection_run', 'selection_file'):
            if e.get(k):
                print(f"    {k}: {e[k]} [{'exists' if os.path.exists(e[k]) else 'missing'}]")
        if e.get('per_object'):
            print(f"    per-object kSZ reads (subset_mean): {e['per_object']}")
    for e in p['sims']:
        print(f"  sim {e['target']}/{e['sim']}: {e['path']} [{'exists' if e['exists'] else 'missing: would be skipped'}]")
    for e in p['unlisted_sims']:
        print(f"  NOTE: {e['path']} is present for target {e['target']} but not listed in the config")
    for e in p.get('missing_calibrated', []):
        print(f"  NOTE: {e['path']} has no variant {e['variant']!r} (the calibrated variant of {e['sample']})")
    for e in p.get('lensfit', []):
        print(f"  lensing fit {e['sample']}/{e['sim']}: {e['path']} "
              f"[{'exists' if e['exists'] else 'missing: summary columns would be left empty'}]")
    print(f"  would write under {outputs['out_dir']} (tag {outputs['tag']}); figure copies to {outputs['copy_dir']}")


def figure_copy_dir(out: Dict, when: Optional[datetime.date] = None) -> Optional[str]:
    """output.figure_copy_dir; 'auto' gives {figure_copy_root}/YYYY-MM/MM-DD of the run date."""
    d = out.get('figure_copy_dir')
    if d != 'auto':
        return d
    when = when or datetime.date.today()
    return os.path.join(out['figure_copy_root'], when.strftime('%Y-%m'), when.strftime('%m-%d'))


##################################################################################
# Run

def run(cfg: Dict, dry_run: bool = False, data_check: bool = False, samples: Optional[Sequence[str]] = None,
        selections: Optional[Sequence[str]] = None) -> Dict:
    """Data fits and their check, simulation thetas, comparison, beam and mass tables, outputs and figures.

    Args:
        cfg: The sims config (with '_config_path').
        dry_run: Only list what would be read and written.
        data_check: Only recompute the data fits and check them against the data CSV (nothing written).
        samples, selections: Restrict the data side (selection labels: 'full', 'mstar-bin0of3', ...).

    Returns:
        Dict of the table rows, notes and written files (the plan for a dry run).
    """
    dcfg, zv = data_config(cfg)
    out = cfg['output']
    root_out = out['out_dir']
    copy_dir = figure_copy_dir(out)
    samples = list(samples) if samples else list(dcfg['samples'])
    sel_all = [R.sel_label(s) for s in dcfg['selections']]
    sels_lbl = list(selections) if selections else sel_all
    bad = [s for s in sels_lbl if s not in sel_all] + [s for s in samples if s not in dcfg['samples']]
    if bad:
        raise ValueError(f"unknown samples or selections {bad}")
    selections_d = [None if s == 'full' else s for s in sels_lbl]
    ranges = selected_ranges(cfg, dcfg)
    deltas = [float(d) for d in dcfg.get('deltas', [1., 4.])]
    maps = list(dcfg['tsz']['maps'])
    me = dcfg['conversion']['m_e_c2_keV']
    sc = cfg['sims']
    v_los_data = float(dcfg['conversion']['v_los_km_s'])
    ts_col = sc.get('tau_sources') is not None   # tau_source columns only when the config lists tau sources
    specs = tau_source_specs(list(sc['tau_sources']) if ts_col else ['tau'], v_los_data)
    tau_sources = list(specs)   # the names
    kinds = {n: s['kind'] for n, s in specs.items()}
    use_ksz = any(k in ('ksz', 'ksz_vdata') for k in kinds.values())   # the fixed kSZ sources and their tables
    use_gen = any(k == 'generic' for k in kinds.values())               # generic sources and their tables
    want = list(dict.fromkeys(a for s in specs.values() for a in tau_source_arrays(s)))
    svar = sample_variant_map(cfg, samples)
    per_sample = bool(sc.get('sample_variants'))
    variants = list(dict.fromkeys(list(sc.get('variants') or []) + [v for s in samples for v in svar[s]]))
    bad = [t for t in (cfg['figures'].get('teff_tau_sources') or []) if t not in tau_sources]
    if bad:
        raise ValueError(f"figures.teff_tau_sources {bad} are not among sims.tau_sources {tau_sources}")
    p = plan(cfg, dcfg, samples, selections_d)
    if dry_run:
        print_plan(p, {'out_dir': root_out, 'tag': out['tag'], 'copy_dir': copy_dir})
        return {'plan': p}
    notes: List[str] = []
    dcsv, djson = data_outputs(dcfg)
    with open(djson) as fh:
        data_json = json.load(fh)
    csv_rows = read_csv_rows(dcsv)
    data, sm_checks = load_data(dcfg, samples, selections_d, notes, csv_rows)
    dfits, check_rows = fit_data(data, ranges, deltas, csv_rows, data_json)
    n_mism = sum(not r['inputs_match_data_json'] for r in check_rows)
    print(f"[ksz_ratio_sims] data check: {len(check_rows)} fits equal the data CSV ({dcsv}); "
          f"{n_mism} with inputs that differ from the data JSON records")
    if data_check:
        for r in check_rows:
            print(f"  {r['sample']}/{r['selection']}/{r['map']}/{r['range']}: theta {r['theta_recomputed']:.6g} "
                  f"(CSV {r['theta_csv']}) [{r['theta_lo_d1']:.6g}, {r['theta_hi_d1']:.6g}] {r['interval_d1']}")
        for line in notes:
            print(f"[ksz_ratio_sims] {line}")
        return {'data_check': check_rows, 'notes': notes}
    if dcfg.get('cross_cov'):
        notes.append('the data config lists cross-covariances: used for the data fits, not for the simulation '
                     'weights (the formula of the simulation theta has none)')
    data_beam, (beam_a, beam_b) = sc['data_beam'], sc['beam_pair']
    beams = list(dict.fromkeys([data_beam, beam_a, beam_b]))
    boot_n_phi = int(sc.get('boot_n_phi', R.N_PHI))
    max_nf = float(sc.get('max_nonfinite_frac', MAX_NONFINITE_FRAC))
    shared = {t: [x for x in dcfg['samples'] if sc['sample_target'].get(x) == t]
              for t in set(sc['sample_target'].values())}
    # simulations, per target
    sims: Dict[Tuple[str, str], Dict] = {}
    for e in p['sims']:
        if not e['exists']:
            notes.append(f"simulation {e['target']}/{e['sim']}: {e['path']} missing, skipped")
            continue
        radii = next((d['radii'] for (s, _, _), d in data.items() if sc['sample_target'][s] == e['target']), None)
        if radii is None:
            notes.append(f"simulation {e['target']}/{e['sim']}: no data sample loaded for this target, skipped")
            continue
        sims[(e['target'], e['sim'])] = load_sim(e['path'], radii, want)
    for e in p['unlisted_sims']:
        notes.append(f"{e['path']} is present for target {e['target']} but not listed in the config: not used")
    for (t, lab), sim in sims.items():
        for k in sorted({kd for kd in kinds.values() if kd not in ('direct', 'generic')}):   # generic: below
            why = tau_source_missing(sim, k)
            if why:
                notes.append(f"simulation {t}/{lab}: {why}: tau sources "
                             f"{', '.join(n for n, kd in kinds.items() if kd == k)} skipped for this file")
    if use_gen:
        check_generic_sources(specs, sims, notes)
    # lensing-fit records (before the fits: their verdicts flag rows)
    cal = calibrated_variants(cfg)
    cal_fit = {(s, v): f for s, pairs in cal.items() for v, f in pairs}
    lf_recs: Dict[Tuple[str, str], Dict] = {}
    if cfg.get('lensfit'):
        lf_recs = read_lensfit(cfg, dcfg['tsz']['root'], samples, notes)
    not_cal = not_calibrated(cal, lf_recs)
    # simulation thetas
    sim_rows, theta_res = [], {}
    for (sample, sel, m), d in data.items():
        tgt = sc['sample_target'][sample]
        for (t, lab), sim in sims.items():
            if t != tgt:
                continue
            if not np.allclose(sim['radii'], d['radii'], rtol=1e-6, atol=0):
                raise ValueError(f"{sim['path']}: R_arcmin {sim['radii']} differs from {sample}'s radii {d['radii']}")
            for v in svar[sample]:
                if per_sample and v not in sim['idx']['variants']:
                    notes.append(f"simulation {t}/{lab}: variant {v} absent from the file (e.g. its lensing fit "
                                 f"failed): its rows for {sample} skipped")
                    continue
                if is_empty(sim, v, sel):
                    notes.append(f"simulation {t}/{lab}: {v}/{sel} {EMPTY_NOTE}: its rows for {sample} skipped")
                    continue
                for bm in beams:
                    if not has_names(sim, v, bm, sel):
                        notes.append(f"simulation {t}/{lab}: no {v}/{bm}/{sel}, skipped")
                        continue
                    ys, yb = sim_get(sim, 'y', v, bm, sel), sim_get(sim, 'y_boot', v, bm, sel)
                    srcs = []
                    for tsrc in tau_sources:
                        if tau_source_missing(sim, specs[tsrc]):
                            continue   # noted once per file above
                        src = (tsrc,) + tau_source_profiles(sim, specs[tsrc], v, bm, sel, v_los_data)
                        if not (np.isfinite(src[3]) and src[3] > 0):
                            notes.append(f"simulation {t}/{lab}: {specs[tsrc]['sigma']} of {v}/{sel} is "
                                         f"{src[3] * v_los_data:g} km/s: tau source {tsrc} skipped there")
                            continue
                        if not np.all(np.isfinite(src[1])):
                            notes.append(f"simulation {t}/{lab}: {v}/{bm}/{sel} has a non-finite central "
                                         f"{tsrc}: that tau source skipped there")
                            continue
                        srcs.append(src)
                    for (tsrc, ts, tb, scale), rg in itertools.product(srcs, ranges):
                        ib = range_bins(d['radii'], rg)
                        hy, ht = R.hartlap(d['n_y'], len(ib)), R.hartlap(d['n_tau'], len(ib))
                        Cy_h, Ct_h = d['Cy'][np.ix_(ib, ib)] / hy, d['Ct'][np.ix_(ib, ib)] / ht
                        c = theta_estimator(ys[ib], ts[ib], Cy_h, Ct_h)
                        cb = theta_estimator(yb[:, ib], tb[:, ib], Cy_h, Ct_h, n_phi=boot_n_phi)
                        bs = boot_summary(cb['theta'], max_nf)
                        th = float(c['theta'])
                        with np.errstate(divide='ignore', invalid='ignore'):
                            pb = ys[ib] / ts[ib]
                            ros = float(np.sum(ys[ib]) / np.sum(ts[ib]))
                        key = (sample, sel, m, t, lab, v, bm, tsrc, rg['name'])
                        theta_res[key] = {'theta': th, 'boot': cb['theta'], 'summary': bs, 'ratio_of_sums': ros,
                                          'y': ys[ib], 'tau': ts[ib], 'Cy_h': Cy_h, 'Ct_h': Ct_h, 'scale': scale}
                        if bm == data_beam:   # the amplitudes of the data on each simulation resample
                            theta_res[key]['A_y_boot'] = amplitude_boot(d['y'][ib], yb[:, ib], Cy_h)
                            theta_res[key]['A_tau_boot'] = amplitude_boot(d['tau'][ib], tb[:, ib], Ct_h)
                        sim_rows.append(with_source({
                            'sample': sample, 'selection': sel, 'map': m, 'range': rg['name'], 'n_bins': len(ib),
                            'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'theta_sim': th,
                            'theta_sim_p16': bs['p16'], 'theta_sim_p84': bs['p84'],
                            'theta_sim_std_finite': bs['std_finite'], 'n_boot': bs['n_boot'],
                            'n_boot_nonfinite': bs['n_nonfinite'], 'frac_boot_nonfinite': bs['frac_nonfinite'],
                            'boot_flag': bs['boot_flag'],
                            'kT_sim_keV': th * me, 'kT_sim_p16_keV': bs['p16'] * me, 'kT_sim_p84_keV': bs['p84'] * me,
                            'best_fit_at_infinity': bool(c['at_infinity']),
                            'chi2_min_datacov': float(c['chi2_min']), 'ratio_of_sums': ros,
                            'theta_over_ratio_of_sums': th / ros if ros else np.nan,
                            'ratio_per_bin': ' '.join(f"{x:.6g}" for x in pb),
                            'ratio_per_bin_min': float(np.min(pb)), 'ratio_per_bin_max': float(np.max(pb)),
                            'hartlap_y': hy, 'hartlap_tau': ht, 'sim_file': sim['path']}, tsrc, scale, ts_col))
    check_calibrated_rows(cfg, samples, svar, sims, theta_res, not_cal, notes)
    # comparison at the data beam
    cmp_rows, cmp_by = [], {}
    for (sample, sel, m, t, lab, v, bm, tsrc, rgn), res in theta_res.items():
        if bm != data_beam:
            continue
        d, f = data[(sample, sel, m)], dfits[(sample, sel, m, rgn)]
        sim = sims[(t, lab)]
        ib = range_bins(d['radii'], next(g for g in ranges if g['name'] == rgn))
        bs = res['summary']
        re = ratio_errors(f['theta'], f['lo_1'], f['hi_1'], f['status_1'], res['theta'], bs['p16'], bs['p84'])
        ay = amplitude_fit(d['y'][ib], res['y'], res['Cy_h'])
        at = amplitude_fit(d['tau'][ib], res['tau'], res['Ct_h'])
        q = ay['A'] / at['A'] if at['A'] else np.nan
        row = {'sample': sample, 'cat': d['cat'], 'selection': sel, 'zero_v': d['zero_v'], 'map': m, 'range': rgn,
               'R0_bins': ' '.join(f"{x:g}" for x in d['radii'][ib]), 'n_bins': len(ib), 'target': t, 'sim': lab,
               'variant': v, 'beam': bm, 'sim_target_shared_by': ' '.join(shared[t]) if len(shared[t]) > 1 else '',
               'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel)),
               'theta_data': f['theta'], 'theta_data_lo_d1': f['lo_1'], 'theta_data_hi_d1': f['hi_1'],
               'interval_d1': f['status_1'], 'data_interval_flag': '' if f['status_1'] == 'closed' else
               f"not closed ({f['status_1']}): not drawn to scale",
               'data_pte': f['pte'], 'kT_data_keV': f['theta'] * me, 'kT_data_lo_d1_keV': f['lo_1'] * me,
               'kT_data_hi_d1_keV': f['hi_1'] * me, 'theta_sim': res['theta'], 'theta_sim_p16': bs['p16'],
               'theta_sim_p84': bs['p84'], 'theta_sim_std_finite': bs['std_finite'], 'n_boot': bs['n_boot'],
               'n_boot_nonfinite': bs['n_nonfinite'], 'frac_boot_nonfinite': bs['frac_nonfinite'],
               'boot_flag': bs['boot_flag'], 'kT_sim_keV': res['theta'] * me,
               'kT_sim_p16_keV': bs['p16'] * me, 'kT_sim_p84_keV': bs['p84'] * me,
               'ratio_of_sums_sim': res['ratio_of_sums']}
        row.update(re)
        for nm, a in (('y', ay), ('tau', at)):
            e_sim = std_finite(res[f'A_{nm}_boot'])
            row.update({f'A_{nm}': a['A'], f'A_{nm}_err_data': a['A_err'], f'A_{nm}_err_sim': e_sim,
                        f'A_{nm}_err': float(np.hypot(a['A_err'], e_sim)), f'chi2_{nm}': a['chi2_min'],
                        f'dof_{nm}': a['dof'], f'pte_{nm}': a['pte'], f'chi2_{nm}_A1': a['chi2_A1'],
                        f'pte_{nm}_A1': a['pte_A1']})
        with np.errstate(divide='ignore', invalid='ignore'):
            q_data = abs(q) * np.hypot(ay['A_err'] / ay['A'], at['A_err'] / at['A']) if ay['A'] and at['A'] \
                else np.nan
            q_sim = std_finite(res['A_y_boot'] / res['A_tau_boot'])
        row.update({'A_y_over_A_tau': q, 'A_y_over_A_tau_err_data': q_data, 'A_y_over_A_tau_err_sim': q_sim,
                    'A_y_over_A_tau_err': float(np.hypot(q_data, q_sim)), 'sim_file': sim['path']})
        row = with_source(row, tsrc, res['scale'], ts_col)
        if cfg.get('lensfit'):
            row['calibration_fit'] = cal_fit.get((sample, v), '')
            row['calibration_flag'] = calibration_flag(sample, lab, v, not_cal)
        cmp_rows.append(row)
        cmp_by[(sample, sel, m, t, lab, v, bm, tsrc, rgn)] = row
    beam_rows, spread_rows = beam_tables(theta_res, data, ranges, beam_a, beam_b, sims, ts_col)
    mass_rows = mass_table(theta_res, sims, data, cfg, me, data_beam, maps, variants, ts_col)
    prof_rows = sim_profile_rows(sims, variants, beams, use_ksz, notes)
    # velocities, tau_ksz / tau and the lensing-fit summary (only with kSZ tau sources or a lensfit section)
    tgt_vars = {t: [v for v in variants if any(v in svar[s] for s in samples if sc['sample_target'][s] == t)]
                for t in set(sc['sample_target'][s] for s in samples)}
    vel_rows = velocity_table(sims, tgt_vars, v_los_data, notes) if (use_ksz or use_gen) else []
    kt_rows = ksz_tau_table(sims, tgt_vars, beams, ranges, notes) if use_ksz else []
    src_rows, vsrc_rows, sum_rows = [], [], []
    if use_gen:   # every source against the direct tau, the velocities per source, the summary across sources
        src_rows = source_tau_table(sims, tgt_vars, beams, ranges, specs, v_los_data, notes)
        vsrc_rows = velocity_source_table(sims, tgt_vars, specs, v_los_data, notes)
        sum_rows = source_summary(cfg, samples, sims, svar, tau_sources, cmp_by, dfits, data_beam, maps, me,
                                  cal_fit, not_cal)
    lf_rows, lf_records = [], {}
    if cfg.get('lensfit'):
        lf_rows = lensfit_table(cfg, lf_recs, samples, sims, theta_res, cmp_by, dfits, svar, tau_sources,
                                data_beam, maps, me, notes, ts_col, not_cal)
        lf_records = {f"{s}/{lab}": {k: r[k] for k in ('path', 'record', 'content', 'missing') if k in r}
                      for (s, lab), r in lf_recs.items()}
    # outputs
    notes[:] = list(dict.fromkeys(notes))   # one line per distinct note
    tag = out['tag']
    stem = os.path.join(root_out, f"ksz_ratio_sims_{tag}")
    head = header(cfg, dcfg, zv, data_beam, boot_n_phi, max_nf, shared)
    if ts_col or cfg.get('lensfit'):
        head += header_extra(cfg, tau_sources, kinds, v_los_data, svar, specs)
    extra = []
    if use_ksz or use_gen:
        extra.append(('velocity', vel_rows, head + VELOCITY_NOTE.format(v=v_los_data)))
    if use_ksz:
        extra.append(('tau_ksz_over_tau', kt_rows, head + KSZ_TAU_NOTE))
    if use_gen:
        extra += [('tau_source_over_tau', src_rows, head + SOURCE_TAU_NOTE),
                  ('velocity_sources', vsrc_rows, head + VELOCITY_SOURCES_NOTE.format(v=v_los_data)),
                  ('source_summary', sum_rows, head + SOURCE_SUMMARY_NOTE.format(
                      beam=data_beam, rng=cfg['figures']['range'],
                      wmap=cfg['figures'].get('sim_weight_map') or maps[0]))]
    if cfg.get('lensfit'):
        extra.append(('lensfit', lf_rows, head + LENSFIT_NOTE.format(
            beam=data_beam, rng=cfg['figures']['range'], wmap=cfg['figures'].get('sim_weight_map') or maps[0])))
    written = []
    for name, rows, note in extra + [
            ('comparison', cmp_rows, head + COMPARISON_NOTE),
            ('sim_theta', sim_rows, head + SIM_THETA_NOTE),
            ('beam', beam_rows, head + BEAM_NOTE.format(a=beam_a, b=beam_b)),
            ('beam_spread', spread_rows, head + SPREAD_NOTE.format(a=beam_a, b=beam_b)),
            ('mass', mass_rows, head + MASS_NOTE.format(beam=data_beam, rng=cfg['figures']['range'])),
            ('sim_profiles', prof_rows, head + 'Simulation profiles as read (bin averages), their bootstrap standard '
                                                'deviations (ddof = 1) and y/tau per bin.'),
            ('data_check', check_rows, head + 'Every data fit recomputed with tsz_ksz_ratio.fit_ratio equals the data '
                                              'CSV as written (.6g strings) in fields_compared; inputs_match_data_json:'
                                              ' the same files, sizes and mtimes as the data JSON records.')]:
        path = f"{stem}_{name}.csv"
        R.write_text(path, root_out, R.csv_text(rows, note + ('\nSkipped: ' + '; '.join(notes) if notes else '')))
        written.append(path)
    side = {'config_path': cfg['_config_path'], 'config': {k: v for k, v in cfg.items() if k != '_config_path'},
            'data_config_path': dcfg['_config_path'], 'zero_v': zv,
            'data_csv': R.file_record(dcsv), 'data_json': R.file_record(djson),
            'data_inputs': {'/'.join(k): v['records'] for k, v in data.items()}, 'subset_mean_checks': sm_checks,
            'sims': {f"{t}/{lab}": {'record': s['record'], 'sidecar_record': s['sidecar_record'],
                                    'sidecar': s['sidecar'], 'names': s['names'], 'n_boot': s['n_boot'],
                                    'resample_keys_in_sidecar': resample_keys(s['sidecar']),
                                    'optional_arrays': s['optional'], 'extra_arrays': s['extra'],
                                    'tau_names': s['tau_names']}
                     for (t, lab), s in sims.items()},
            'conventions': head, 'notes': notes, 'git_commit': R._git_commit(),
            'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    if ts_col or cfg.get('lensfit'):
        side.update({'tau_sources': kinds, 'v_los_data_km_s': v_los_data, 'sample_variants': svar})
        if use_gen:
            side['tau_source_specs'] = specs
    if cfg.get('lensfit'):
        side['lensfit_records'] = lf_records
    R.write_text(f"{stem}.json", root_out, json.dumps(side, indent=1, default=str))
    written.append(f"{stem}.json")
    teff_src = list(cfg['figures'].get('teff_tau_sources') or tau_sources) if ts_col else ['tau']
    not_drawn = set(not_cal)   # (sample, sim, variant): calibrated variants whose own fit says not calibrated
    written += figures(cfg, dcfg, dfits, data, theta_res, sims, ranges, maps, svar, data_beam, me, copy_dir,
                       teff_src, ts_col, not_drawn)
    if src_rows:
        written += source_tau_figure(cfg, data, src_rows, svar, tau_sources, data_beam, cal, copy_dir)
    if kt_rows:
        written += ksz_tau_figure(cfg, data, sims, kt_rows, svar, data_beam, copy_dir)
    for line in notes:
        print(f"[ksz_ratio_sims] {line}")
    print(f"[ksz_ratio_sims] {len(cmp_rows)} comparison rows; wrote {len(written)} files under {root_out}"
          + (f" (figure copies in {copy_dir})" if copy_dir else ''))
    return {'comparison': cmp_rows, 'sim_theta': sim_rows, 'beam': beam_rows, 'beam_spread': spread_rows,
            'mass': mass_rows, 'sim_profiles': prof_rows, 'data_check': check_rows, 'velocity': vel_rows,
            'tau_ksz_over_tau': kt_rows, 'lensfit': lf_rows, 'tau_source_over_tau': src_rows,
            'velocity_sources': vsrc_rows, 'source_summary': sum_rows, 'notes': notes, 'written': written}


def resample_keys(side: Optional[Dict]) -> Dict:
    """Sidecar entries whose key mentions a seed, resample or bootstrap (whether resamples are shared across beams)."""
    out = {}

    def walk(d, pre=''):
        if isinstance(d, dict):
            for k, v in d.items():
                if any(w in str(k).lower() for w in ('seed', 'resampl', 'boot')):
                    out[pre + str(k)] = v
                walk(v, pre + str(k) + '.')
    walk(side or {})
    return out


def with_source(row: Dict, tau_source: str, scale: float, on: bool, after: str = 'beam') -> Dict:
    """The row with tau_source and tau_source_scale inserted after column *after* (unchanged if not *on*)."""
    if not on:
        return row
    out = {}
    for k, v in row.items():
        out[k] = v
        if k == after:
            out['tau_source'], out['tau_source_scale'] = tau_source, scale
    return out


def beam_tables(theta_res: Dict, data: Dict, ranges: List[Dict], beam_a: str, beam_b: str,
                sims: Dict, ts_col: bool = False) -> Tuple[List[Dict], List[Dict]]:
    """Per simulation: theta(beam_a)/theta(beam_b) and the y and tau amplitudes; the spread across simulations.
    Per tau source (a tau_source column after 'variant' when ts_col)."""
    rows, groups = [], {}
    for (sample, sel, m, t, lab, v, bm, tsrc, rgn), ra in theta_res.items():
        if bm != beam_a:
            continue
        rb = theta_res.get((sample, sel, m, t, lab, v, beam_b, tsrc, rgn))
        if rb is None:
            continue
        with np.errstate(divide='ignore', invalid='ignore'):
            F = ra['theta'] / rb['theta']
            Fk = ra['boot'] / rb['boot']
        fs = boot_summary(Fk)
        sa, sb = ra['summary'], rb['summary']
        F_quad = abs(F) * np.hypot(sa['std_finite'] / ra['theta'], sb['std_finite'] / rb['theta']) \
            if ra['theta'] and rb['theta'] else np.nan
        ay = amplitude_fit(ra['y'], rb['y'], ra['Cy_h'])
        at = amplitude_fit(ra['tau'], rb['tau'], ra['Ct_h'])
        row = {'sample': sample, 'selection': sel, 'map': m, 'range': rgn, 'target': t, 'sim': lab, 'variant': v,
               f'theta_{beam_a}': ra['theta'], f'theta_{beam_b}': rb['theta'], 'theta_beam_factor': F,
               'theta_beam_factor_std_finite_shared_resamples': fs['std_finite'],
               'theta_beam_factor_p16_shared_resamples': fs['p16'],
               'theta_beam_factor_p84_shared_resamples': fs['p84'],
               'theta_beam_factor_boot_flag_shared_resamples': fs['boot_flag'],
               'theta_beam_factor_std_independent': F_quad,
               'y_amp_beam_over_nobeam': ay['A'], 'y_sum_beam_over_nobeam': float(np.sum(ra['y']) / np.sum(rb['y'])),
               'tau_amp_beam_over_nobeam': at['A'],
               'tau_sum_beam_over_nobeam': float(np.sum(ra['tau']) / np.sum(rb['tau'])),
               'y_amp_over_tau_amp': ay['A'] / at['A'] if at['A'] else np.nan, 'sim_file': sims[(t, lab)]['path']}
        row = with_source(row, tsrc, ra['scale'], ts_col, after='variant')
        rows.append(row)
        groups.setdefault((sample, sel, m, rgn, v, tsrc), []).append(row)
    spread = []
    for (sample, sel, m, rgn, v, tsrc), rs in groups.items():
        F = np.array([r['theta_beam_factor'] for r in rs], float)
        e = np.array([r['theta_beam_factor_std_independent'] for r in rs], float)
        fin = F[np.isfinite(F)]
        mean = float(np.mean(fin)) if len(fin) else np.nan
        sd = float(np.std(fin, ddof=1)) if len(fin) > 1 else np.nan
        med_e = float(np.nanmedian(e)) if np.any(np.isfinite(e)) else np.nan
        spread.append({'sample': sample, 'selection': sel, 'map': m, 'range': rgn, 'variant': v,
                       **({'tau_source': tsrc} if ts_col else {}), 'n_sims': len(rs), 'sims': ' '.join(r['sim'] for r in rs), 'theta_beam_factor_mean': mean,
                       'theta_beam_factor_std_across_sims': sd,
                       'theta_beam_factor_min': float(np.min(fin)) if len(fin) else np.nan,
                       'theta_beam_factor_max': float(np.max(fin)) if len(fin) else np.nan,
                       'max_minus_min_over_mean': float((np.max(fin) - np.min(fin)) / mean) if len(fin) and mean
                       else np.nan,
                       'median_per_sim_std_independent': med_e,
                       'std_across_sims_over_median_per_sim_std': sd / med_e if med_e else np.nan})
    return rows, spread


def mass_table(theta_res: Dict, sims: Dict, data: Dict, cfg: Dict, me: float, beam: str, maps: List[str],
               variants: List[str], ts_col: bool = False) -> List[Dict]:
    """n_halo and the mean masses per data sample, simulation, variant and selection, next to theta_sim (per tau
    source: a tau_source column after 'variant' when ts_col)."""
    rng = cfg['figures']['range']
    rows = []
    seen = set()
    for (sample, sel, m, t, lab, v, bm, tsrc, rgn) in theta_res:
        k = (sample, sel, t, lab, v, tsrc)
        if bm != beam or rgn != rng or k in seen:
            continue
        seen.add(k)
        sim = sims[(t, lab)]
        g = {x: float(sim_get(sim, x, v, sel=sel)) for x in SIM_MASSES}
        row = {'sample': sample, 'selection': sel, 'target': t, 'sim': lab, 'variant': v,
               **({'tau_source': tsrc} if ts_col else {}), 'n_halo': int(g['n_halo']), 'mean_log10_mstar': g['mean_log10_mstar'],
               'mean_log10_mparent': g['mean_log10_mparent'], 'log10_mean_mparent': g['log10_mean_mparent'],
               'log10_mean_minus_mean_log10_mparent': g['log10_mean_mparent'] - g['mean_log10_mparent'],
               'range': rng, 'beam': beam}
        for mm in maps:
            r = theta_res.get((sample, sel, mm, t, lab, v, bm, tsrc, rgn))
            row[f'theta_sim_{mm}'] = r['theta'] if r else np.nan
            row[f'kT_sim_{mm}_keV'] = r['theta'] * me if r else np.nan
        r0 = theta_res.get((sample, sel, maps[0], t, lab, v, bm, tsrc, rgn))
        row['ratio_of_sums_sim'] = r0['ratio_of_sums'] if r0 else np.nan
        rows.append(row)
    return rows


def sim_profile_rows(sims: Dict, variants: List[str], beams: List[str], ksz: bool = False,
                     notes: Optional[List[str]] = None) -> List[Dict]:
    """The simulations' profiles per target, simulation, variant, beam, selection and radius (with ksz, also tau_ksz
    of the files that have it); empty variants and selections (is_empty) left out with a note."""
    rows = []
    for (t, lab), sim in sims.items():
        for v in variants:
            for bm in beams:
                for sel in sim['names']['selections']:
                    if not has_names(sim, v, bm, sel):
                        continue
                    if is_empty(sim, v, sel):
                        if notes is not None:
                            notes.append(f"simulation {t}/{lab}: {v}/{sel} {EMPTY_NOTE}: not in the profile table")
                        continue
                    y, tau = sim_get(sim, 'y', v, bm, sel), sim_get(sim, 'tau', v, bm, sel)
                    ey = np.std(sim_get(sim, 'y_boot', v, bm, sel), axis=0, ddof=1)
                    et = np.std(sim_get(sim, 'tau_boot', v, bm, sel), axis=0, ddof=1)
                    kz = ksz and sim['has_ksz']
                    if kz:
                        tk = sim_get(sim, 'tau_ksz', v, bm, sel)
                        ek = np.std(sim_get(sim, 'tau_ksz_boot', v, bm, sel), axis=0, ddof=1)
                    for i, Rr in enumerate(sim['radii']):
                        row = {'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'selection': sel, 'R0': Rr,
                               'y': y[i], 'y_boot_std': ey[i], 'tau': tau[i], 'tau_boot_std': et[i],
                               'y_over_tau': y[i] / tau[i] if tau[i] else np.nan}
                        if kz:
                            row.update({'tau_ksz': tk[i], 'tau_ksz_boot_std': ek[i],
                                        'tau_ksz_over_tau': tk[i] / tau[i] if tau[i] else np.nan})
                        rows.append(row)
    return rows


def velocity_table(sims: Dict, tgt_vars: Dict[str, List[str]], v_los_data: float, notes: List[str]) -> List[Dict]:
    """The velocities of each simulation, variant and selection (km/s): mean_v_los, sigma_v_los, the three axes and
    sigma_v_los / v_los_data (the factor by which the data convention misstates the velocity normalisation)."""
    rows = []
    for (t, lab), sim in sims.items():
        miss = [k for k in ('mean_v_los', 'sigma_v_los') if k not in sim['arrays']]
        if miss:
            notes.append(f"simulation {t}/{lab}: no {' and '.join(miss)}: not in the velocity table")
            continue
        for v in tgt_vars.get(t, []):
            if v not in sim['idx']['variants']:
                continue
            for sel in sim['names']['selections']:
                if is_empty(sim, v, sel):
                    notes.append(f"simulation {t}/{lab}: {v}/{sel} {EMPTY_NOTE}: not in the velocity table")
                    continue
                sv = float(sim_get(sim, 'sigma_v_los', v, sel=sel))
                row = {'target': t, 'sim': lab, 'variant': v, 'selection': sel,
                       'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel)),
                       'mean_v_los_km_s': float(sim_get(sim, 'mean_v_los', v, sel=sel)), 'sigma_v_los_km_s': sv}
                ax = sim_get(sim, 'sigma_v_axes', v, sel=sel) if 'sigma_v_axes' in sim['arrays'] else [np.nan] * 3
                row.update({f'sigma_v_axis{i}_km_s': float(ax[i]) for i in range(3)})
                row.update({'v_los_data_km_s': v_los_data, 'sigma_v_los_over_v_los_data': sv / v_los_data,
                            'sim_file': sim['path']})
                rows.append(row)
    return rows


def ksz_tau_table(sims: Dict, tgt_vars: Dict[str, List[str]], beams: List[str], ranges: List[Dict],
                  notes: Optional[List[str]] = None) -> List[Dict]:
    """tau_ksz / tau per bin (scope 'bin') and as the ratio of sums over each range (scope 'range'), per simulation,
    variant, beam and selection, with the bootstrap summary of the same ratio on each halo resample (tau_ksz_boot and
    tau_boot are the same resamples). Weight-free: no data covariance enters. Empty variants and selections
    (is_empty) or a non-finite central tau_ksz are left out with a note."""
    notes = notes if notes is not None else []
    rows = []
    for (t, lab), sim in sims.items():
        if not sim['has_ksz']:
            continue
        radii = sim['radii']
        for v in tgt_vars.get(t, []):
            for bm in beams:
                for sel in sim['names']['selections']:
                    if not has_names(sim, v, bm, sel):
                        continue
                    tt, tk = sim_get(sim, 'tau', v, bm, sel), sim_get(sim, 'tau_ksz', v, bm, sel)
                    if is_empty(sim, v, sel) or not np.all(np.isfinite(tk)):
                        notes.append(f"simulation {t}/{lab}: {v}/{sel} {EMPTY_NOTE} (or a non-finite tau_ksz): "
                                     "not in the tau_ksz/tau table")
                        continue
                    ttb, tkb = sim_get(sim, 'tau_boot', v, bm, sel), sim_get(sim, 'tau_ksz_boot', v, bm, sel)
                    base = {'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'selection': sel,
                            'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel))}
                    scopes = [('bin', '', np.array([i])) for i in range(len(radii))] + \
                        [('range', rg['name'], range_bins(radii, rg)) for rg in ranges]
                    for scope, rgn, ib in scopes:
                        with np.errstate(divide='ignore', invalid='ignore'):
                            r = float(np.sum(tk[ib]) / np.sum(tt[ib]))
                            rb = np.sum(tkb[:, ib], axis=1) / np.sum(ttb[:, ib], axis=1)
                        bs = boot_summary(rb)
                        rows.append(dict(base, scope=scope, range=rgn, R0=' '.join(f"{x:g}" for x in radii[ib]),
                                         n_bins=len(ib), tau=float(np.sum(tt[ib])), tau_ksz=float(np.sum(tk[ib])),
                                         tau_ksz_over_tau=r, p16=bs['p16'], p84=bs['p84'],
                                         std_finite=bs['std_finite'], n_boot=bs['n_boot'],
                                         n_boot_nonfinite=bs['n_nonfinite'], boot_flag=bs['boot_flag'],
                                         sim_file=sim['path']))
    return rows


def source_tau_table(sims: Dict, tgt_vars: Dict[str, List[str]], beams: List[str], ranges: List[Dict],
                     specs: Dict[str, Dict], v_los_data: float, notes: List[str]) -> List[Dict]:
    """tau_source / tau (the direct stack) for every non-direct tau source, per simulation, variant, beam and
    selection: per bin (scope 'bin') and as the ratio of sums over each range (scope 'range'), with the bootstrap
    summary of the same ratio on each halo resample (a source's resamples and tau_boot are the same resamples; a
    scaled source uses its central sigma on every resample). Weight-free. The ksz_tau_table generalised; empty
    variants and selections (is_empty) and non-finite central profiles are left out with a note."""
    rows = []
    for (t, lab), sim in sims.items():
        radii = sim['radii']
        scopes = [('bin', '', np.array([i])) for i in range(len(radii))] + \
            [('range', rg['name'], range_bins(radii, rg)) for rg in ranges]
        for name, spec in specs.items():
            if spec['kind'] == 'direct' or tau_source_missing(sim, spec):
                continue   # a missing source is noted once per file
            for v in tgt_vars.get(t, []):
                for bm in beams:
                    for sel in sim['names']['selections']:
                        if not has_names(sim, v, bm, sel) or is_empty(sim, v, sel):
                            continue   # empty: noted with the fits
                        ts, tsb, scale = tau_source_profiles(sim, spec, v, bm, sel, v_los_data)
                        if not (np.isfinite(scale) and scale > 0 and np.all(np.isfinite(ts))):
                            notes.append(f"simulation {t}/{lab}: {name} of {v}/{bm}/{sel} not finite (or its scale "
                                         f"{scale:g}): not in the tau_source/tau table")
                            continue
                        tt, ttb = sim_get(sim, 'tau', v, bm, sel), sim_get(sim, 'tau_boot', v, bm, sel)
                        base = {'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'selection': sel,
                                'tau_source': name, 'tau_source_scale': scale,
                                'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel))}
                        for scope, rgn, ib in scopes:
                            with np.errstate(divide='ignore', invalid='ignore'):
                                r = float(np.sum(ts[ib]) / np.sum(tt[ib]))
                                rb = np.sum(tsb[:, ib], axis=1) / np.sum(ttb[:, ib], axis=1)
                            bs = boot_summary(rb)
                            rows.append(dict(base, scope=scope, range=rgn, R0=' '.join(f"{x:g}" for x in radii[ib]),
                                             n_bins=len(ib), tau=float(np.sum(tt[ib])),
                                             tau_source_value=float(np.sum(ts[ib])), tau_source_over_tau=r,
                                             p16=bs['p16'], p84=bs['p84'], std_finite=bs['std_finite'],
                                             n_boot=bs['n_boot'], n_boot_nonfinite=bs['n_nonfinite'],
                                             boot_flag=bs['boot_flag'], sim_file=sim['path']))
    return rows


def velocity_source_table(sims: Dict, tgt_vars: Dict[str, List[str]], specs: Dict[str, Dict], v_los_data: float,
                          notes: List[str]) -> List[Dict]:
    """The velocity behind each generic tau source, per simulation, variant and selection: vel_sigma_{x} (km/s),
    vel_r_own_{x} and vel_r_host_{x} (its correlation with the subhalo's own and its host's velocity) and
    sigma / v_los_data, with x the source's velocity name. Sources without any of these arrays (e.g. data-like ones)
    are not in it; a source with only some leaves the others empty."""
    rows = []
    for (t, lab), sim in sims.items():
        for name, spec in specs.items():
            if spec['kind'] != 'generic':
                continue
            x = spec['velocity']
            keys = {'sigma': f"vel_sigma_{x}", 'r_own': f"vel_r_own_{x}", 'r_host': f"vel_r_host_{x}"}
            have = {k: a for k, a in keys.items() if a in sim['arrays']}
            if not have:
                continue
            if len(have) < len(keys):
                notes.append(f"simulation {t}/{lab}: {name}: no {sorted(set(keys.values()) - set(have.values()))}: "
                             "those velocity columns empty")
            for v in tgt_vars.get(t, []):
                if v not in sim['idx']['variants']:
                    continue
                for sel in sim['names']['selections']:
                    if is_empty(sim, v, sel):
                        continue   # empty: noted with the fits
                    g = {k: float(sim_get(sim, a, v, sel=sel)) for k, a in have.items()}
                    sig = g.get('sigma')
                    rows.append({'target': t, 'sim': lab, 'variant': v, 'selection': sel, 'tau_source': name,
                                 'velocity': x, 'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel)),
                                 'sigma_km_s': sig, 'r_own': g.get('r_own'), 'r_host': g.get('r_host'),
                                 'v_los_data_km_s': v_los_data,
                                 'sigma_over_v_los_data': sig / v_los_data if sig is not None else None,
                                 'sim_file': sim['path']})
    return rows


def source_summary(cfg: Dict, samples: Sequence[str], sims: Dict, svar: Dict[str, List[str]],
                   tau_sources: List[str], cmp_by: Dict, dfits: Dict, beam: str, maps: List[str], me: float,
                   cal_fit: Dict[Tuple[str, str], str], not_cal: Dict) -> List[Dict]:
    """The tau sources side by side: one row per data sample, simulation and compared variant (selection full, the
    figure range and weight map, the data beam) with, for each source, theta_sim, kT, theta over the direct
    source's, data/simulation with its combined error and flag, and A_tau; A_y once (it does not depend on the tau
    source). A variant with no comparison row (absent or empty) has no summary row."""
    rng = cfg['figures']['range']
    wmap = cfg['figures'].get('sim_weight_map') or maps[0]
    rows = []
    for sample in samples:
        tgt = cfg['sims']['sample_target'][sample]
        f = dfits.get((sample, 'full', wmap, rng))
        for lab in cfg['sims']['labels'].get(tgt) or []:
            sim = sims.get((tgt, lab))
            if sim is None:
                continue
            for v in svar[sample]:
                cs = {ts: cmp_by.get((sample, 'full', wmap, tgt, lab, v, beam, ts, rng)) for ts in tau_sources}
                if not any(cs.values()):
                    continue
                c0 = cs.get('tau') or {}
                row = {'sample': sample, 'target': tgt, 'sim': lab, 'variant': v,
                       'calibration_fit': cal_fit.get((sample, v), ''),
                       'calibration_flag': calibration_flag(sample, lab, v, not_cal), 'selection': 'full',
                       'map': wmap, 'range': rng, 'beam': beam,
                       'n_halo': next(c['n_halo'] for c in cs.values() if c),
                       'theta_data': f['theta'] if f else None, 'kT_data_keV': f['theta'] * me if f else None,
                       'interval_d1': f['status_1'] if f else '',
                       'A_y': next(c['A_y'] for c in cs.values() if c)}
                th0 = c0.get('theta_sim')
                for ts, c in cs.items():
                    c = c or {}
                    th = c.get('theta_sim')
                    with np.errstate(divide='ignore', invalid='ignore'):
                        rel = th / th0 if th is not None and th0 not in (None, 0) else None
                    row.update({f'theta_sim_{ts}': th, f'kT_sim_{ts}_keV': th * me if th is not None else None,
                                f'theta_{ts}_over_tau': rel, f'tau_source_scale_{ts}': c.get('tau_source_scale'),
                                f'data_over_sim_{ts}': c.get('data_over_sim'),
                                f'data_over_sim_err_lo_{ts}': c.get('err_lo'),
                                f'data_over_sim_err_hi_{ts}': c.get('err_hi'),
                                f'ratio_flag_{ts}': c.get('ratio_flag', 'no row for this source'),
                                f'A_tau_{ts}': c.get('A_tau')})
                row['sim_file'] = sim['path']
                rows.append(row)
    return rows


def lensfit_table(cfg: Dict, lf_recs: Dict[Tuple[str, str], Dict], samples: Sequence[str], sims: Dict,
                  theta_res: Dict, cmp_by: Dict, dfits: Dict, svar: Dict[str, List[str]], tau_sources: List[str],
                  beam: str, maps: List[str], me: float, notes: List[str], ts_col: bool,
                  not_cal: Dict[Tuple[str, str, str], object]) -> List[Dict]:
    """The lensing-fit summary: one row per data sample, simulation, tau source and calibrated variant (full
    selection, the figure range, the figure weight map, the data beam), with a `fit` column naming the fit of the
    record that variant is tied to. Each row holds the record-level fields (lensfit_*), that fit's fields (fit_*)
    and theta_sim of the reference variant (sham, the paper's density) next to that of the calibrated variant.

    The halo counts are named for what they are: fit_n_haloes_selected / _stacked from the record (the selection at
    n_best, and the haloes the fit stacked under its cap), n_halo_stacked_{role} from the stacks file. A calibrated
    variant that is empty (is_empty) or absent gets no theta (empty cells, ratio_flag_calibrated says why); one whose
    own fit says it is not calibrated is flagged in calibration_flag.
    """
    lf = cfg['lensfit']
    ref = lf.get('reference_variant', 'sham')
    cal_all = calibrated_variants(cfg)
    fields = lf.get('fields') or {}
    fit_cols = list(dict.fromkeys(k for s in samples for _, ft in cal_all.get(s, [])
                                  for k in lf['fits'][ft]['fields']))
    rng = cfg['figures']['range']
    wmap = cfg['figures'].get('sim_weight_map') or maps[0]
    rows = []
    for sample in samples:
        tgt = cfg['sims']['sample_target'][sample]
        if not cal_all.get(sample):
            notes.append(f"lensfit.variants has no calibrated variant for {sample}: no lensing-fit rows for it")
            continue
        for lab in cfg['sims']['labels'].get(tgt) or []:
            sim = sims.get((tgt, lab))
            rec = lf_recs.get((sample, lab), {'vals': {}, 'used': {}, 'fit_vals': {}, 'fit_used': {},
                                              'missing': True, 'path': ''})
            if sim is None:
                continue   # the simulation file itself is missing (noted)
            f = dfits.get((sample, 'full', wmap, rng))
            for tsrc, (cal, fit) in itertools.product(tau_sources, cal_all[sample]):
                fv, fu = rec['fit_vals'].get(fit, {}), rec['fit_used'].get(fit, {})
                row = {'sample': sample, 'target': tgt, 'sim': lab, **({'tau_source': tsrc} if ts_col else {}),
                       'selection': 'full', 'map': wmap, 'range': rng, 'beam': beam, 'reference_variant': ref,
                       'calibrated_variant': cal, 'fit': fit,
                       'lensfit_file': '' if rec.get('missing') else rec['path'],
                       'lensfit_status': 'missing' if rec.get('missing') else 'read'}
                row.update({f'fit_{k}': fv.get(k) for k in fit_cols})
                row.update({f'lensfit_{k}': rec['vals'].get(k) for k in fields})
                row['lensfit_keys_used'] = ' '.join([f"fit_{k}={p}" for k, p in fu.items()]
                                                    + [f"{k}={p}" for k, p in rec['used'].items()])
                row.update({'theta_data': f['theta'] if f else np.nan,
                            'kT_data_keV': f['theta'] * me if f else np.nan,
                            'interval_d1': f['status_1'] if f else ''})
                th = {}
                for role, v in (('reference', ref), ('calibrated', cal)):
                    named = v in svar[sample] and v in sim['idx']['variants'] and has_names(sim, v, beam, 'full')
                    empty = named and is_empty(sim, v, 'full')
                    key = (sample, 'full', wmap, tgt, lab, v, beam, tsrc, rng)
                    res, c = theta_res.get(key), cmp_by.get(key, {})
                    if empty or not named:
                        res, c = None, {}
                    th[role] = res['theta'] if res else None
                    g = {x: float(sim_get(sim, x, v, sel='full')) if named and not empty else None
                         for x in ('n_halo', 'mean_log10_mparent', 'log10_mean_mparent')}
                    why = EMPTY_NOTE if empty else ('variant not in the file' if not named else
                                                    ('' if res else 'no simulation theta'))
                    row.update({f'n_halo_stacked_{role}': int(g['n_halo']) if g['n_halo'] is not None else None,
                                f'mean_log10_mparent_{role}': g['mean_log10_mparent'],
                                f'log10_mean_mparent_{role}': g['log10_mean_mparent'],
                                f'theta_sim_{role}': th[role],
                                f'theta_sim_p16_{role}': res['summary']['p16'] if res else None,
                                f'theta_sim_p84_{role}': res['summary']['p84'] if res else None,
                                f'kT_sim_{role}_keV': th[role] * me if res else None,
                                f'data_over_sim_{role}': c.get('data_over_sim'),
                                f'data_over_sim_err_lo_{role}': c.get('err_lo'),
                                f'data_over_sim_err_hi_{role}': c.get('err_hi'),
                                f'ratio_flag_{role}': c.get('ratio_flag', why),
                                f'A_y_{role}': c.get('A_y'), f'A_tau_{role}': c.get('A_tau')})
                row['calibration_flag'] = calibration_flag(sample, lab, cal, not_cal)
                ok = th['calibrated'] is not None and th['reference'] is not None
                with np.errstate(divide='ignore', invalid='ignore'):
                    row['theta_calibrated_over_reference'] = th['calibrated'] / th['reference'] if ok else None
                row['sim_file'] = sim['path']
                rows.append(row)
    return rows


def shared_lines(cfg: Dict, shared: Dict[str, List[str]]) -> str:
    """Header lines for the simulation targets that several data samples share (with sims.shared_target_notes)."""
    notes = cfg['sims'].get('shared_target_notes') or {}
    return ''.join(f"Shared simulation target {t} ({', '.join(xs)}): their stellar-mass thirds are different cuts "
                   "compared with one simulation third, and the full samples are each compared with the same haloes"
                   + (f" ({notes[t]})" if notes.get(t) else '') + ".\n"
                   for t, xs in sorted(shared.items()) if len(xs) > 1)


def header(cfg: Dict, dcfg: Dict, zv: str, beam: str, boot_n_phi: int, max_nf: float,
           shared: Dict[str, List[str]]) -> str:
    c = dcfg['conversion']
    return (f"tSZ/kSZ ratio, data against simulations, the v2 filter (DSigma_lensing); tsz_ksz_ratio_sims.py, config "
            f"{cfg['_config_path']}; data config {dcfg['_config_path']} (data zero_v for the thirds: {zv}).\n"
            "theta_sim = argmin (y_s - theta tau_s)^T (C_y/h_y + theta^2 C_tau/h_tau)^-1 (y_s - theta tau_s) with the "
            "DATA covariances and Hartlap factors of the same sample, selection and y map (no cross-covariance); "
            f"bootstrap: the same estimator on each simulation resample (bracketing grid of {boot_n_phi} points, "
            "refined; theta = +-inf decided on fit_ratio's own grid, so independent of that number); p16/p84 = numpy "
            "linear percentiles over ALL resamples with +-inf ordered beyond the finite values (an infinite percentile "
            "is an open interval, boot_flag); theta_sim_std_finite = std (ddof = 1) over the finite resamples only; "
            f"frac_boot_nonfinite above {max_nf:g} is flagged.\n"
            "tau normalisation: the data tau = T_kSZ / (r_V T_CMB v_los / c) (v_los below; r_V "
            + ', '.join(f"{k} {v['r_V']}" for k, v in dcfg['samples'].items())
            + "), the simulations' tau is the true one: data/simulation, A_tau and A_y/A_tau are like for like only "
            "up to r_V v_los against the true velocity normalisation; nsigma_from_1 assumes that factor is 1.\n"
            + shared_lines(cfg, shared)
            + f"kT = theta m_e c^2, m_e c^2 = {c['m_e_c2_keV']} keV; tau = T_kSZ / (r_V T_CMB v_los / c) with "
            f"v_los = {c['v_los_km_s']} km/s for the data (the simulations give tau directly). Comparison at the "
            f"simulation beam {beam}. PROVISIONAL.\n")


COMPARISON_NOTE = (
    "theta_data, theta_data_lo/hi_d1, interval_d1: the data fit (tsz_ksz_ratio.fit_ratio, Delta chi2 = 1), equal to "
    "the data CSV (see _data_check.csv). data_interval_flag: intervals that are not plain 'closed' are not drawn to "
    "scale.\n"
    "data_over_sim = theta_data / theta_sim. err_data_lo/hi: the data interval divided by theta_sim (exact); "
    "err_sim_lo/hi: theta_data divided by the simulation's [p16, p84] (exact); err_lo/hi: the two in quadrature per "
    "side (independent, first order), only when the data interval is closed and the simulation interval is finite, "
    "contains theta_sim and excludes zero (else ratio_flag). nsigma_from_1 = (r - 1) / err on the side facing 1, "
    "assuming the data's tau normalisation equals the simulations' (see above).\n"
    "A_y, A_tau: d = A s fitted with the data covariance (Hartlap) over the range; A_*_err_data = (s^T C^-1 s)^-1/2, "
    "A_*_err_sim = std (ddof = 1, finite) of the same fit on each simulation resample, A_*_err = the two in quadrature "
    "(A_y_over_A_tau likewise, its simulation piece from the per-resample ratio); chi2 and pte with dof = n_bins - 1 "
    "and chi2_*_A1, pte_*_A1 (the simulation as it is, dof = n_bins) with the data covariance only.\n"
    "sim_target_shared_by: the data samples compared with the same simulation target (see above).")
SIM_THETA_NOTE = (
    "One row per data sample (its weights) x y map x selection x range x simulation x variant x beam. ratio_per_bin: "
    "y_s / tau_s per bin; ratio_of_sums = sum y_s / sum tau_s over the range; theta_over_ratio_of_sums shows the effect "
    "of the weighting. chi2_min_datacov: the simulation's own shape mismatch in the data's metric. "
    "best_fit_at_infinity: theta = +-inf by fit_ratio's rules.")
BEAM_NOTE = (
    "theta_beam_factor = theta({a}) / theta({b}) with the data weights. theta_beam_factor_*_shared_resamples: from the "
    "per-resample factor, valid only if resample k is the same haloes in both beams (the schema promises this for y "
    "and tau, not across beams: see resample_keys_in_sidecar in the JSON; p16/p84 over all resamples as theta_sim's, "
    "NaN factors (inf / inf) left out and flagged); theta_beam_factor_std_independent: the two finite-only bootstrap "
    "standard deviations in quadrature (independent resamples). y_amp / tau_amp: the {a} profile fitted as "
    "A times the {b} profile with the data covariance; *_sum: ratios of sums over the range.")
SPREAD_NOTE = (
    "Spread of theta({a}) / theta({b}) across the simulations of a target, per data sample (weights), y map, "
    "selection, variant and range: mean, std (ddof = 1), min, max, (max - min) / mean, and std over the median "
    "per-simulation error (independent-resample error).")
MASS_NOTE = (
    "n_halo and the mean masses of each simulation's selection, next to theta_sim at {beam} over {rng} with each y "
    "map's data weights and the weight-free ratio of sums. log10_mean_minus_mean_log10_mparent = log10<M> - <log10 M>, "
    "a measure of the mass spread behind the M^(5/3) (tSZ) against M (kSZ) weighting.")


def generic_description(spec: Dict, v_los_data: float) -> str:
    """The header text of a generic tau source: its description (config) and where its numbers come from."""
    how = f"{spec['array']} (resamples {spec['boot']})"
    if spec['scale'] == 'sigma_over_vlos':
        how += (f" times {spec['sigma']} / v_los_data, v_los_data = {v_los_data:g} km/s, the CENTRAL "
                f"{spec['sigma']} of the variant and selection also on the resamples")
    else:
        how += ' as stored'
    return (f"{spec['description']}: " if spec.get('description') else '') + how


def header_extra(cfg: Dict, tau_sources: List[str], kinds: Dict[str, str], v_los_data: float,
                 svar: Dict[str, List[str]], specs: Optional[Dict[str, Dict]] = None) -> str:
    """Header lines of the tau sources and the variants per sample (only for configs that set them)."""
    specs = specs or {}
    desc = {'direct': 'the direct tau stack (the true optical depth)',
            'ksz': 'tau_ksz, the simulated kSZ estimator (velocity-weighted stack) converted to an optical depth with '
                   "the sample's own true rms velocity",
            'ksz_vdata': f"tau_ksz sigma_v_los / v_los_data with v_los_data = {v_los_data:g} km/s (the data config): "
                         "what the data pipeline would report for that simulation if r_V were right; on the "
                         "resamples each resample's own tau_ksz times the CENTRAL sigma_v_los of the variant and "
                         "selection (the files hold no per-resample sigma), an approximation that leaves out the "
                         "resample scatter of sigma_v_los"}
    lines = ("Tau sources (column tau_source; tau_source_scale = sigma_v_los / v_los_data for the last kind, else 1): "
             + '; '.join(f"{n} = {desc[kinds[n]] if kinds[n] in desc else generic_description(specs[n], v_los_data)}"
                         for n in tau_sources) + ". Every simulation theta, bootstrap "
             "interval, data/simulation ratio and amplitude (A_tau against that source) is per tau source, with the "
             "DATA covariances unchanged as weights: theta scales exactly as 1 / scale only for profiles with "
             "y_s proportional to tau_s (otherwise the bin weighting shifts slightly); A_tau, ratio_of_sums and "
             "ratio_per_bin scale exactly. For tau sources other than tau, data/simulation compares the data's "
             "r_V-normalised tau with the simulation's kSZ tau (tau_ksz: the true velocity normalisation, so both r_V "
             f"and v_los = {v_los_data:g} km/s stand between the two).\n")
    gen = [n for n in tau_sources if kinds[n] == 'generic']
    if gen:
        lines += (f"Generic tau sources ({', '.join(gen)}): tau_source_scale = sigma / v_los_data for scale "
                  "sigma_over_vlos, else 1. A file without a source's arrays skips that source (noted); a source in "
                  "none of the files stops the run. Each is compared with the data's r_V-normalised tau as it is: "
                  "a source in the data's own convention (already divided by r_V x v_los, e.g. a data-like "
                  "reconstruction) is like for like, a source normalised with its own velocity leaves r_V and "
                  "v_los between the two.\n")
    vd = [n for n in tau_sources if kinds[n] == 'ksz_vdata']
    if vd:
        lines += (f"Rows with tau_source {vd[0]}: the simulation's tau as the data pipeline would report it, with the "
                  f"data's own v_los = {v_los_data:g} km/s, so data/simulation, A_tau and nsigma_from_1 are like "
                  "for like except for r_V alone (the reconstruction's velocity correlation, 0.64-0.65 in the data "
                  "config), the only factor this comparison does not verify.\n")
    if cfg['sims'].get('sample_variants'):
        lines += ("Simulation variants per data sample (a sample is never compared with a selection calibrated on "
                  "another sample's lensing): " + '; '.join(f"{s} {', '.join(v)}" for s, v in svar.items()) + ".\n")
    if cfg.get('lensfit'):
        lines += ("Calibrated variants and their fits (lensfit.variants): "
                  + '; '.join(f"{s} " + ', '.join(f"{v} ({f})" for v, f in pairs)
                              for s, pairs in calibrated_variants(cfg).items() if s in svar)
                  + ". calibration_fit (comparison table): the fit a calibrated variant's row is tied to; "
                  "calibration_flag (comparison and lensfit tables): non-empty on rows of a calibrated variant whose "
                  "OWN fit says calibrated = false; such rows are not drawn in the T_eff figures. Variants or "
                  f"selections that are {EMPTY_NOTE} give no rows (noted).\n")
    return lines


VELOCITY_NOTE = (
    "Velocities of each simulation's selection (km/s) as stored in the file: mean_v_los, sigma_v_los (the rms used to "
    "normalise tau_ksz), sigma_v_axis0-2 (the three axes in the file's order), sigma_v_los_over_v_los_data = "
    "sigma_v_los / {v:g} km/s, the factor between tau_ksz and the tau the data convention would report.")
KSZ_TAU_NOTE = (
    "tau_ksz / tau: scope 'bin' per bin (R0), scope 'range' the ratio of sums over the range's bins (weight-free: no "
    "data covariance); p16/p84/std_finite/boot_flag: the same ratio on each halo resample (tau_ksz_boot and tau_boot "
    "are the same resamples), summarised as theta_sim's. Whether a velocity-weighted stack measures the same optical "
    "depth as a direct one: neighbouring haloes' gas enters a direct stack in full but a velocity-weighted one only "
    "through its velocity correlation with the central halo, so the two need not agree, least of all at large R.")
SOURCE_TAU_NOTE = (
    "tau_source / tau (the direct stack) for every tau source but tau: scope 'bin' per bin (R0), scope 'range' the "
    "ratio of sums over the range's bins (weight-free: no data covariance); tau_source_value = the source's profile "
    "(summed over the scope) times tau_source_scale; p16/p84/std_finite/boot_flag: the same ratio on each halo "
    "resample (the same resamples for every source; a scaled source with its central sigma), summarised as "
    "theta_sim's. Neighbouring haloes' gas enters the direct stack in full but a velocity-weighted one only through "
    "its velocity correlation with the central halo, so the two need not agree, least of all at large R.")
VELOCITY_SOURCES_NOTE = (
    "The velocity behind each generic tau source as stored in the file: sigma_km_s = vel_sigma_{{x}} (km/s), r_own "
    "= vel_r_own_{{x}} and r_host = vel_r_host_{{x}} (its correlation with the subhalo's own and with its host's "
    "velocity), sigma_over_v_los_data = sigma / {v:g} km/s; x is the source's velocity name. Sources without these "
    "arrays (e.g. data-like ones) are not listed.")
SOURCE_SUMMARY_NOTE = (
    "The tau sources side by side: one row per data sample, simulation and compared variant (selection full, range "
    "{rng}, the {wmap} data weights, beam {beam}), from the comparison table: for each source theta_sim_*, kT, "
    "theta_*_over_tau (over the direct source's theta), data/simulation with its combined error and ratio flag, and "
    "A_tau_* (the data tau fitted as A times that source's tau); A_y once (it does not depend on the tau source). "
    "Reading across a row gives the effect of the velocity choice on the simulated temperature and on A_tau.")
LENSFIT_NOTE = (
    "Lensing-calibrated selections: one row per data sample, simulation, tau source and calibrated variant (selection "
    "full, range {rng}, the {wmap} data weights, beam {beam}); fit: the fit of the lensing-fit record that variant is "
    "tied to (lensfit.variants). fit_*: that fit's fields (lensfit.fits.{{fit}}.fields), lensfit_*: the record-level "
    "fields (lensfit.fields); the key path used is in lensfit_keys_used; lists and dicts as JSON; empty if the record "
    "or the key is missing; the whole record is copied into the JSON. fit_calibrated: that fit's verdict; "
    "fit_n_haloes_selected and fit_n_haloes_stacked: the haloes the fit selected at n_best and those it stacked "
    "(under its cap). *_reference: the paper-density selection (reference_variant), *_calibrated: the calibrated "
    "variant of the row; n_halo_stacked_* and the parent masses: the haloes of each as stacked in the simulation "
    "file. theta_sim and its bootstrap interval, kT, data/simulation with its combined error and flag, and A_y, A_tau "
    "from the comparison table (empty for a variant that is empty or absent: ratio_flag_* says which); "
    "theta_calibrated_over_reference = the effect of that calibration on the simulated temperature; "
    "calibration_flag: the row's own fit says it is not calibrated.")


##################################################################################
# Figures

VARIANT_STYLE = ['-', '--', ':', '-.']
VARIANT_MARKER = [('o', 'full'), ('D', 'none'), ('s', 'left'), ('^', 'none')]   # by position in a sample's list


def vmark(vi: int) -> Dict:
    """Marker and fill style of the variant at position vi of a sample's list (filled, open, half-filled, ...)."""
    m, fs = VARIANT_MARKER[vi % len(VARIANT_MARKER)]
    return {'marker': m, 'fillstyle': fs}


def legend_outside(fig, axes, handles: List, n_used: int) -> None:
    """One legend for the figure, in the first empty panel if the grid has one, else to the right of the axes (the
    figures are saved with bbox_inches='tight', so it is kept), so that it never covers points."""
    free = list(axes.ravel()[n_used:])
    if free:
        free[0].legend(handles=handles, loc='center', fontsize=7, frameon=False)
    else:
        fig.legend(handles=handles, loc='center left', bbox_to_anchor=(1.0, 0.5), fontsize=7, frameon=False)


def figures(cfg: Dict, dcfg: Dict, dfits: Dict, data: Dict, theta_res: Dict, sims: Dict, ranges: List[Dict],
            maps: List[str], svar: Dict[str, List[str]], beam: str, me: float, copy_dir: Optional[str],
            teff_sources: Sequence[str] = ('tau',), ts_col: bool = False,
            not_drawn: Optional[set] = None) -> List[str]:
    """(i) k_B T_eff against selection per sample, one figure per tau source in teff_sources (file suffix _{source}
    when the config lists tau sources); (ii) y and theta tau profiles of the full samples (the direct tau).

    In (i) each sample's variants (svar[sample]) are told apart by position in its list: the first filled circles and
    solid lines, the second open diamonds and dashed lines, and so on; one legend outside the axes. (sample, sim,
    variant) in not_drawn (a calibrated variant whose lensing fit says it is not calibrated) is left out.
    """
    not_drawn = not_drawn or set()
    from matplotlib.lines import Line2D
    out, fc = cfg['output'], cfg['figures']
    root, tag = out['out_dir'], out['tag']
    rng = fc['range']
    wmap = fc.get('sim_weight_map') or maps[0]
    samples = list(dict.fromkeys(s for (s, _, _) in data))
    sels = [R.sel_label(s) for s in dcfg['selections']]
    sim_labels = list(dict.fromkeys(lab for (_, lab) in sims))
    written = []
    if not samples:
        return written
    # (i) T_eff against selection
    for tsrc in teff_sources:
        ncol = min(3, len(samples))
        nrow = int(np.ceil(len(samples) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 4.2 * nrow), squeeze=False)
        for ax in axes.ravel()[len(samples):]:
            ax.set_axis_off()
        used_maps, used_sims, pos_names = [], [], {}
        for ax, s in zip(axes.ravel(), samples):
            vals, notes = [], []
            for mi, m in enumerate(maps):
                for i, sl in enumerate(sels):
                    f = dfits.get((s, sl, m, rng))
                    if f is None:
                        continue
                    x = i - 0.22 + 0.08 * mi
                    if not np.isfinite(f['theta']) or f['status_1'] != 'closed':
                        notes.append((x, f"{m}: {f['theta'] * me:.2g} keV, {f['status_1']}"))
                        continue
                    ax.errorbar([x], [f['theta'] * me],
                                yerr=[[(f['theta'] - f['lo_1']) * me], [(f['hi_1'] - f['theta']) * me]],
                                fmt='o' if mi == 0 else 's', color='k', mfc='k' if mi == 0 else 'none', capsize=3,
                                zorder=5)
                    if m not in used_maps:
                        used_maps.append(m)
                    vals += [f['lo_1'] * me, f['hi_1'] * me]
            tgt = cfg['sims']['sample_target'][s]
            for j, lab in enumerate(sim_labels):
                if (tgt, lab) not in sims:
                    continue
                for vi, v in enumerate(svar[s]):
                    if (s, lab, v) in not_drawn:
                        continue
                    xs, ys, lo, hi, is_third = [], [], [], [], []
                    for i, sl in enumerate(sels):
                        r = theta_res.get((s, sl, wmap, tgt, lab, v, beam, tsrc, rng))
                        if r is None or not np.isfinite(r['theta']):
                            continue
                        is_third.append(sl != 'full')
                        xs.append(i + 0.02 + 0.05 * j + 0.015 * vi)
                        ys.append(r['theta'] * me)
                        lo.append(r['summary']['p16'] * me)
                        hi.append(r['summary']['p84'] * me)
                    if not xs:
                        continue
                    if lab not in used_sims:
                        used_sims.append(lab)
                    pos_names.setdefault(vi, [])
                    if v not in pos_names[vi]:
                        pos_names[vi].append(v)
                    xs, ys, lo, hi, third = map(np.array, (xs, ys, lo, hi, is_third))
                    with np.errstate(invalid='ignore'):
                        el, eh = ys - lo, hi - ys
                    op_lo, op_hi = ~np.isfinite(el), ~np.isfinite(eh)   # open bootstrap intervals: an arrow, no bar
                    ax.errorbar(xs, ys, yerr=[np.where(op_lo, 0., np.clip(el, 0, None)),
                                              np.where(op_hi, 0., np.clip(eh, 0, None))], fmt='none',
                                ecolor=f"C{j}", elinewidth=0.8, capsize=0)
                    ax.plot(xs[op_hi], ys[op_hi], marker='^', ms=6, color=f"C{j}", ls='none')
                    ax.plot(xs[op_lo], ys[op_lo], marker='v', ms=6, color=f"C{j}", ls='none')
                    ax.plot(xs, ys, ms=4, color=f"C{j}", ls='none', **vmark(vi))
                    # the thirds (by selection name) joined by a line; the full sample alone
                    ax.plot(xs[third], ys[third], color=f"C{j}", ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)], lw=1.2)
                    vals += list(ys)
            fin = [x for x in vals if np.isfinite(x)]
            if fin:
                pad = 0.1 * (max(fin) - min(fin) + 1e-3)
                ax.set_ylim(min(min(fin), 0.) - pad, max(fin) + pad)
            for x, txt in notes:
                ax.annotate(f"data {txt} (not to scale)", (x, ax.get_ylim()[0]), textcoords='offset points',
                            xytext=(2, 6), fontsize=6, rotation=90)
            ax.axhline(0, color='k', lw=0.5)
            ax.set_xticks(range(len(sels)))
            ax.set_xticklabels(sels, rotation=20, fontsize=8)
            ax.set_title(f"{s} (simulations: {tgt})", fontsize=9)
            ax.set_ylabel(r'$k_B T_{\rm eff}$ [keV]')
        handles = [Line2D([], [], marker='o' if mi == 0 else 's', color='k', mfc='k' if mi == 0 else 'none',
                          ls='none', label=f"data, {m}") for mi, m in enumerate(maps) if m in used_maps]
        handles += [Line2D([], [], marker='o', color=f"C{j}", ls='-', label=lab)
                    for j, lab in enumerate(sim_labels) if lab in used_sims]
        handles += [Line2D([], [], color='0.4', ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)], **vmark(vi),
                           label=f"variant {' / '.join(names)}") for vi, names in sorted(pos_names.items())]
        legend_outside(fig, axes, handles, len(samples))
        src_txt = f"; simulation tau: {tsrc}" if ts_col else ''
        fig.suptitle(f"tSZ/kSZ, the v2 filter (DSigma_lensing), {rng}; data Delta chi2 = 1; simulations at {beam} "
                     f"with the {wmap} data weights, bootstrap p16-p84{src_txt}; provisional", fontsize=9)
        fig.tight_layout()
        stem = f"ksz_ratio_sims_{tag}_teff" + (f"_{tsrc}" if ts_col else '')
        written += R.save_figure(fig, os.path.join(root, 'figures', stem), root, copy_dir)
    # (ii) profiles of the full samples (the direct tau)
    variants = list(dict.fromkeys(v for s in samples for v in svar[s]))
    pvars = list(fc.get('profile_variants') or variants[:1])
    rr = next(g for g in ranges if g['name'] == rng)
    for m in maps:
        fs = [s for s in samples if (s, 'full', m) in data]
        if not fs:
            continue
        fig, axes = plt.subplots(2, len(fs), figsize=(3.4 * len(fs), 5.2), squeeze=False, sharex=True)
        for j, s in enumerate(fs):
            d, f = data[(s, 'full', m)], dfits.get((s, 'full', m, rng))
            ey, et = np.sqrt(np.diag(d['Cy'])), np.sqrt(np.diag(d['Ct']))
            th = f['theta'] if f is not None else np.nan
            if f is None:
                f = {'status_1': 'missing'}
            axes[0][j].errorbar(d['radii'], d['y'] * 1e8, yerr=ey * 1e8, fmt='o', color='k', ms=3, capsize=2,
                                label='data')
            if np.isfinite(th) and f['status_1'] == 'closed':
                axes[1][j].errorbar(d['radii'], th * d['tau'] * 1e8, yerr=abs(th) * et * 1e8, fmt='o', color='k',
                                    ms=3, capsize=2, label='data')
            else:   # a data interval that is not plain closed: not drawn to scale
                axes[1][j].text(0.03, 0.95, f"data theta*tau not drawn: interval {f['status_1']}",
                                transform=axes[1][j].transAxes,
                                fontsize=6, va='top')
            tgt = cfg['sims']['sample_target'][s]
            for k, lab in enumerate(sim_labels):
                sim = sims.get((tgt, lab))
                if sim is None:
                    continue
                for vi, v in enumerate(pvars):
                    if not has_names(sim, v, beam, 'full'):
                        continue
                    r = theta_res.get((s, 'full', m, tgt, lab, v, beam, 'tau', rng))
                    ls = VARIANT_STYLE[svar[s].index(v) % len(VARIANT_STYLE)] if v in svar[s] else '-'
                    axes[0][j].plot(sim['radii'], sim_get(sim, 'y', v, beam, 'full') * 1e8, color=f"C{k}", ls=ls,
                                    label=lab if vi == 0 else None)
                    if r is not None and np.isfinite(r['theta']):
                        axes[1][j].plot(sim['radii'], r['theta'] * sim_get(sim, 'tau', v, beam, 'full') * 1e8,
                                        color=f"C{k}", ls=ls)
            for i in range(2):
                axes[i][j].axhline(0, color='k', lw=0.5)
                axes[i][j].axvspan(rr['r_min'] - 0.3, rr['r_max'] + 0.3, color='0.92', zorder=0)
            axes[0][j].set_title(f"{s}: data kT = {th * me:.2f} keV ({f['status_1']})", fontsize=8)
            axes[1][j].set_xlabel(r'$R_0$ [arcmin]')
        axes[0][0].set_ylabel(r'$10^8\,y$')
        axes[1][0].set_ylabel(r'$10^8\,\hat\theta\,\tau$')
        axes[0][0].legend(fontsize=6)
        fig.suptitle(f"y and theta*tau, full samples, {m} (data and its weights); theta of each from {rng} (shaded); "
                     f"simulations at {beam}, variants {', '.join(pvars)}; provisional", fontsize=9)
        fig.tight_layout()
        written += R.save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_sims_{tag}_profiles_{m}"), root,
                                 copy_dir)
    return written


def ksz_tau_figure(cfg: Dict, data: Dict, sims: Dict, kt_rows: List[Dict], svar: Dict[str, List[str]], beam: str,
                   copy_dir: Optional[str]) -> List[str]:
    """tau_ksz / tau against R per data sample (full selection, the data beam), each simulation a colour, each of the
    sample's variants a line style (the first solid), bootstrap p16-p84 as error bars; one legend outside the axes."""
    from matplotlib.lines import Line2D
    out = cfg['output']
    root, tag = out['out_dir'], out['tag']
    samples = list(dict.fromkeys(s for (s, _, _) in data))
    sim_labels = list(dict.fromkeys(lab for (_, lab) in sims))
    by = {(r['target'], r['sim'], r['variant'], r['beam'], r['selection']): [] for r in kt_rows}
    for r in kt_rows:
        if r['scope'] == 'bin':
            by[(r['target'], r['sim'], r['variant'], r['beam'], r['selection'])].append(r)
    ncol = min(3, len(samples))
    nrow = int(np.ceil(len(samples) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 3.6 * nrow), squeeze=False)
    for ax in axes.ravel()[len(samples):]:
        ax.set_axis_off()
    used_sims, pos_names = [], {}
    for ax, s in zip(axes.ravel(), samples):
        tgt = cfg['sims']['sample_target'][s]
        for j, lab in enumerate(sim_labels):
            for vi, v in enumerate(svar[s]):
                rs = by.get((tgt, lab, v, beam, 'full'))
                if not rs:
                    continue
                if lab not in used_sims:
                    used_sims.append(lab)
                pos_names.setdefault(vi, [])
                if v not in pos_names[vi]:
                    pos_names[vi].append(v)
                x = np.array([float(r['R0']) for r in rs]) + 0.04 * j + 0.02 * vi
                y = np.array([r['tau_ksz_over_tau'] for r in rs], float)
                lo, hi = np.array([r['p16'] for r in rs], float), np.array([r['p84'] for r in rs], float)
                with np.errstate(invalid='ignore'):
                    el = np.where(np.isfinite(y - lo), np.clip(y - lo, 0, None), 0.)
                    eh = np.where(np.isfinite(hi - y), np.clip(hi - y, 0, None), 0.)
                ax.errorbar(x, y, yerr=[el, eh], color=f"C{j}", ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)],
                            ms=3, lw=1, elinewidth=0.7, capsize=0, **vmark(vi))
        ax.axhline(1, color='k', lw=0.5)
        ax.set_title(f"{s} (simulations: {tgt}), full", fontsize=9)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.set_ylabel(r'$\tau_{\rm kSZ} / \tau$')
    handles = [Line2D([], [], marker='o', color=f"C{j}", ls='-', label=lab)
               for j, lab in enumerate(sim_labels) if lab in used_sims]
    handles += [Line2D([], [], color='0.4', ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)], **vmark(vi),
                       label=f"variant {' / '.join(names)}")
                for vi, names in sorted(pos_names.items())]
    legend_outside(fig, axes, handles, len(samples))
    fig.suptitle(f"tau_ksz / tau per bin (the simulated kSZ estimator over the direct stack), {beam}, bootstrap "
                 "p16-p84; provisional", fontsize=9)
    fig.tight_layout()
    return R.save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_sims_{tag}_tau_ksz_over_tau"), root,
                         copy_dir)


def source_tau_figure(cfg: Dict, data: Dict, src_rows: List[Dict], svar: Dict[str, List[str]],
                      tau_sources: List[str], beam: str, cal: Dict[str, List[Tuple[str, str]]],
                      copy_dir: Optional[str]) -> List[str]:
    """tau_source / tau against R for every non-direct source, one panel per data sample (full selection, the data
    beam): figures.tau_ratio_sims (simulation-name prefixes, e.g. FLAMINGO_L1_m9, a label matching prefix + '_'),
    one line style each; figures.tau_ratio_variant: a variant name, or 'calibrated' for each sample's first
    calibrated variant (lensfit.variants; sham if it has none). Sources by colour, p16-p84 as error bars; one legend
    outside the axes."""
    from matplotlib.lines import Line2D
    out, fc = cfg['output'], cfg['figures']
    root, tag = out['out_dir'], out['tag']
    prefixes = list(fc.get('tau_ratio_sims') or [])
    vchoice = fc.get('tau_ratio_variant', 'calibrated')
    samples = list(dict.fromkeys(s for (s, _, _) in data))
    srcs = [ts for ts in tau_sources if any(r['tau_source'] == ts for r in src_rows)]
    by: Dict[Tuple, List[Dict]] = {}
    for r in src_rows:
        if r['scope'] == 'bin' and r['beam'] == beam and r['selection'] == 'full':
            by.setdefault((r['target'], r['sim'], r['variant'], r['tau_source']), []).append(r)
    ncol = min(3, len(samples))
    nrow = int(np.ceil(len(samples) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.8 * ncol, 3.8 * nrow), squeeze=False)
    for ax in axes.ravel()[len(samples):]:
        ax.set_axis_off()
    used = set()
    for ax, s in zip(axes.ravel(), samples):
        tgt = cfg['sims']['sample_target'][s]
        v = (cal.get(s) or [('sham', '')])[0][0] if vchoice == 'calibrated' else vchoice
        labs = sorted({k[1] for k in by if k[0] == tgt})
        for pi, pre in enumerate(prefixes):
            lab = next((x for x in labs if x.startswith(pre + '_')), None)
            if lab is None:
                continue
            for ci, ts in enumerate(srcs):
                rs = by.get((tgt, lab, v, ts))
                if not rs:
                    continue
                used.add((pi, pre))
                x = np.array([float(r['R0']) for r in rs]) + 0.03 * pi
                y = np.array([r['tau_source_over_tau'] for r in rs], float)
                lo, hi = np.array([r['p16'] for r in rs], float), np.array([r['p84'] for r in rs], float)
                with np.errstate(invalid='ignore'):
                    el = np.where(np.isfinite(y - lo), np.clip(y - lo, 0, None), 0.)
                    eh = np.where(np.isfinite(hi - y), np.clip(hi - y, 0, None), 0.)
                ax.errorbar(x, y, yerr=[el, eh], color=f"C{ci % 10}", ls=VARIANT_STYLE[pi % len(VARIANT_STYLE)],
                            marker='o', ms=2.5, lw=1, elinewidth=0.6, capsize=0)
        ax.axhline(1, color='k', lw=0.5)
        ax.set_title(f"{s} (simulations: {tgt}), full, {v}", fontsize=9)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.set_ylabel(r'$\tau_{\rm source} / \tau$')
    handles = [Line2D([], [], color=f"C{ci % 10}", marker='o', ms=3, ls='-', label=ts) for ci, ts in enumerate(srcs)]
    handles += [Line2D([], [], color='0.4', ls=VARIANT_STYLE[pi % len(VARIANT_STYLE)], label=pre)
                for pi, pre in sorted(used)]
    legend_outside(fig, axes, handles, len(samples))
    fig.suptitle(f"tau of each source over the direct tau, per bin, {beam}, bootstrap p16-p84; provisional",
                 fontsize=9)
    fig.tight_layout()
    return R.save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_sims_{tag}_tau_source_over_tau"), root,
                         copy_dir)


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    p.add_argument('-p', '--config', required=True, help='configs/tsz/ksz_ratio_sims.yaml')
    p.add_argument('--dry-run', action='store_true', help='list what would be read and written, read nothing')
    p.add_argument('--data-check', action='store_true',
                   help='only recompute the data fits and check them against the data CSV (writes nothing)')
    p.add_argument('--samples', nargs='+', default=None, help='data samples (default: all of the data config)')
    p.add_argument('--selections', nargs='+', default=None, help="'full', 'mstar-bin0of3', ... (default: all)")
    p.add_argument('--out-dir', default=None,
                   help='write under this folder instead of output.out_dir, with no figure copies (test runs)')
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    if a.out_dir:
        cfg['output'].update(out_dir=os.path.realpath(a.out_dir), figure_copy_dir=None)
    run(cfg, dry_run=a.dry_run, data_check=a.data_check, samples=a.samples, selections=a.selections)


if __name__ == '__main__':
    main()
