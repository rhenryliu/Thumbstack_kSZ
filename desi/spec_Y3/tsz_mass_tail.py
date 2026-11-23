"""
tsz_mass_tail.py
Step A of the mass-tail test: the data's y and tau in stellar-mass thirds against the simulations', third by third. If
the y deficit (data over simulation 0.26-0.45 for LRG bins 1-3, docs/tsz_sims_calibrated_results.md) is the same factor
in every third, a high-mass tail inside the sample is not its cause; if it sits in the top third, it is.

    python tsz_mass_tail.py -p configs/tsz/mass_tail_thirds.yaml [--dry-run] [--samples LRG_z1 ...] [--no-figures]
    (from desi/spec_Y3/, rhliu_tSZ; a login node is enough: about the time of tsz_ksz_ratio_sims.py)

Per data sample x selection (full and the three thirds) x y map x simulation set x simulation x variant x simulation
tau source, over the bins of ``data.range`` (outer6: R0 >= 2.875'), the v2 filter (DSigma_lensing):

1. data over simulation of y and of tau: the plain sum ratio sum(d) / sum(s) with the data error by linear
   propagation of the data covariance (tSZ: jackknife; kSZ: bootstrap) and the simulation error the std of the ratio
   over the halo bootstrap, kept separate and in quadrature (tsz_planck_dust_sims.sum_ratio); the covariance-weighted
   amplitude alongside (tsz_planck_dust_sims.gls_amplitude: C / Hartlap, as tsz_ksz_ratio_sims), and a flag where the
   two disagree (by more than flag.n_sigma combined errors or flag.rel of the sum ratio; disagreement_flag);
2. the temperature T = y / tau on both sides, two ways: the profile-likelihood theta of tsz_ksz_ratio.fit_ratio (data,
   recomputed and checked against the data CSV by tsz_ksz_ratio_sims.fit_data) and tsz_ksz_ratio_sims.theta_estimator
   (simulation, the data covariances as weights) with its bootstrap interval and their ratio (ratio_errors); and the
   plain sum ratio sum(y) / sum(tau) (data error: y and tau independent, no cross-covariance; simulation error: the
   per-resample value, y and tau sharing their resamples within a selection). k_B T = theta m_e c^2;
3. the ratio of ratios top third / bottom third, Q = (D_top / D_bot) / (S_top / S_bot), for y, tau and the sum
   temperature, by double_ratio: first order in the relative errors with what the two thirds share. Data y: every
   third subtracts the same random stack (profile_b = d_third - r_full), so Cov(D_top, D_bot) = 1^T C_r 1 with C_r
   the random stack's jackknife covariance (data.random_stack). Under a jackknife on one footprint the full shared
   term is Cov(d_top, d_bot) - Cov(d_top, r) - Cov(r, d_bot) + Var(r); only +Var(r) is kept (it tightens Q). The
   -Cov(d_k, r) terms (positive covariances on one footprint, which would widen Q's error) and the map-noise
   Cov(d_top, d_bot) are not available (no per-patch jackknife values of pairs are stored), so the reported data error
   of Q_y can be SMALLER than the true one; the kept term changes it by 1-2% (median 1.5%; Q_y_err_data_without_shared).
   Data tau: independent (disjoint objects, each third's own mean velocity, separate bootstraps). Simulation:
   independent (the stacker seeds each selection's resamples apart: SimulationStacker stack_sz_sims.py, seed
   [bootstrap_seed, variant, selection]). Any input of a fraction with |x| / sigma < LOW_SNR (3) is flagged
   (low_snr_flag, Q_*_flag) and its n-sigma column left empty: a ratio of a value near zero is not Gaussian;
4. the thirds' definitions on both sides (thirds table): data, from the selection files the stacks used (column,
   percentile bins, edges, objects kept and dropped as zero mass, mean log M* of each third) and the lensing
   mass_stats where they exist; simulations, n_halo and the mean log M*, mean log M_parent and log mean M_parent of
   each variant and third, and what each variant's thirds are (sims.variant_definitions);
5. the full-sample GLS amplitudes A_y, A_tau checked against the committed comparison (reproduce.comparison_csv,
   .6g strings) for the tau sources that table has (reproduce table); with reproduce.comparison_csv set, a missing
   file, no row compared or any difference stops the run.

Simulation file sets (``sims.sets``): each a root and the variants per data sample (never another sample's calibrated
variant); an optional companion (stacks_vel) supplies extra tau arrays when its y, tau, n_halo, R_arcmin and names
equal the set's. Missing sets, files, variants, empty variants or selections (n_halo 0, NaN profiles: e.g. an
uncalibrated lensing fit) and missing data inputs are skipped and listed in missing.md, so further sets (the thirds
calibrated on the lensing mass bins, $TSZ/sims/tail/) are a config entry when they exist.

Outputs under output.out_dir ($TSZ/mass_tail/thirds/): rows, ratio_of_ratios, thirds, reproduce (csv + md via
tsz_pilot_summary.write_table), missing.md, README.md, run.json (config, inputs with size and mtime), figures/
mass_tail_thirds_{sample}.png (+ pdf), copied to {figure_copy_root}/YYYY-MM/MM-DD/ of the run date. Provisional.
"""
import argparse
import datetime
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402
import tsz_ksz_ratio_sims as RS  # noqa: E402
import tsz_planck_dust_sims as PD  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402

THIRDS = ('mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3')
SELS = ('full',) + THIRDS
TOP, BOTTOM = 'mstar-bin2of3', 'mstar-bin0of3'
LOW_SNR = 3.   # an input of a fraction with |x| / sigma below this is flagged


def low_snr(inputs: Dict[str, Tuple[float, float]], thr: float = LOW_SNR) -> str:
    """'' or the inputs (name -> (value, sigma)) with |value| / sigma < thr (or a non-finite value or sigma)."""
    bad = []
    for name, (x, e) in inputs.items():
        if not (np.isfinite(x) and np.isfinite(e)) or (e > 0 and abs(x) / e < thr) or (e <= 0 and x == 0):
            bad.append(f"{name} = {x:.3g} +- {e:.2g}")
    return ('low S/N (|x|/sigma < %g): ' % thr + '; '.join(bad)) if bad else ''


##################################################################################
# estimators

def double_ratio(a: float, b: float, Cab: np.ndarray, c: float, d: float, Ccd: np.ndarray) -> Dict:
    """Q = (a / b) / (c / d) with first-order errors.

    Args:
        a, b: The data values (e.g. the top and the bottom third's sums).
        Cab: 2x2 covariance of (a, b), its off-diagonal the shared part.
        c, d: The simulation values.
        Ccd: 2x2 covariance of (c, d) (diagonal for independent resamples).

    Returns:
        Dict with Q, err_data, err_sim, err (quadrature; the data and the simulation independent), the relative
        variance of each side and the shared (covariance) terms' contribution to it.
    """
    Cab, Ccd = np.asarray(Cab, float), np.asarray(Ccd, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        Q = (a / b) / (c / d)
        sh_d = -2. * Cab[0, 1] / (a * b)
        sh_s = -2. * Ccd[0, 1] / (c * d)
        rv_d = Cab[0, 0] / a**2 + Cab[1, 1] / b**2 + sh_d
        rv_s = Ccd[0, 0] / c**2 + Ccd[1, 1] / d**2 + sh_s
    e_d = abs(Q) * np.sqrt(rv_d) if rv_d >= 0 else np.nan
    e_s = abs(Q) * np.sqrt(rv_s) if rv_s >= 0 else np.nan
    flag = low_snr({'data numerator': (a, np.sqrt(max(Cab[0, 0], 0.))),
                    'data denominator': (b, np.sqrt(max(Cab[1, 1], 0.))),
                    'simulation numerator': (c, np.sqrt(max(Ccd[0, 0], 0.))),
                    'simulation denominator': (d, np.sqrt(max(Ccd[1, 1], 0.)))})
    return {'Q': float(Q), 'err_data': float(e_d), 'err_sim': float(e_s), 'err': float(np.hypot(e_d, e_s)),
            'relvar_data': float(rv_d), 'relvar_sim': float(rv_s), 'relvar_shared_data': float(sh_d),
            'relvar_shared_sim': float(sh_s), 'flag': flag}


def sum_temperature(yd: np.ndarray, Cy: np.ndarray, td: np.ndarray, Ct: np.ndarray, ys: np.ndarray, yb: np.ndarray,
                    ts: np.ndarray, tb: np.ndarray) -> Dict:
    """theta = sum(y) / sum(tau) on both sides: the data error by linear propagation with y and tau independent, the
    simulation error the std over the resamples (y and tau share them within a selection); and data over simulation
    with the two errors in quadrature."""
    Yd, Td = float(np.sum(yd)), float(np.sum(td))
    Vy, Vt = float(np.sum(Cy)), float(np.sum(Ct))
    with np.errstate(divide='ignore', invalid='ignore'):
        th_d = Yd / Td
        e_d = abs(th_d) * np.sqrt(Vy / Yd**2 + Vt / Td**2)
        th_s = float(np.sum(ys) / np.sum(ts))
        thb = yb.sum(axis=1) / tb.sum(axis=1)
    e_s = RS.std_finite(thb)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = th_d / th_s
    flag = low_snr({'data sum y': (Yd, np.sqrt(max(Vy, 0.))), 'data sum tau': (Td, np.sqrt(max(Vt, 0.))),
                    'simulation sum y': (float(np.sum(ys)), RS.std_finite(yb.sum(axis=1))),
                    'simulation sum tau': (float(np.sum(ts)), RS.std_finite(tb.sum(axis=1)))})
    fin = thb[np.isfinite(thb)]
    sign_change = len(fin) > 1 and (np.any(fin > 0) and np.any(fin < 0))
    if sign_change:
        flag = '; '.join(x for x in (flag, 'simulation resamples of sum(y)/sum(tau) change sign') if x)
    return {'flag': flag, 'theta_data': th_d, 'theta_data_err': float(e_d), 'theta_sim': th_s, 'theta_sim_err': e_s,
            'ratio': float(r), 'ratio_err_data': float(abs(r) * e_d / abs(th_d)) if th_d else np.nan,
            'ratio_err_sim': float(abs(r) * e_s / abs(th_s)) if th_s else np.nan,
            'relvar_y_data': Vy / Yd**2 if Yd else np.nan, 'relvar_tau_data': Vt / Td**2 if Td else np.nan,
            'relvar_sim': float(np.var(np.log(np.abs(fin)), ddof=1)) if len(fin) > 1 and not sign_change
            else np.nan}


##################################################################################
# inputs

def shared_random_var(path: str, map_tag: str, ib: np.ndarray, radii: np.ndarray) -> Tuple[float, Dict]:
    """1^T C_r 1 over the range bins of the random stack's jackknife covariance for one map (the stack every third's
    y subtracts), with the file record.

    Raises:
        ValueError: If the map or the radii differ from the data's.
    """
    with np.load(path, allow_pickle=False) as f:
        tags = [str(x) for x in f['map_tags']]
        if map_tag not in tags:
            raise ValueError(f"{path} has no map {map_tag!r}")
        rr = f['RApArcmin'].copy()
        if not np.allclose(rr, radii, rtol=1e-6, atol=0):
            raise ValueError(f"{path}: radii {rr} differ from the data's {radii}")
        n, k = len(rr), tags.index(map_tag)
        idx = k * n + ib
        C = f['cov_jk'][np.ix_(idx, idx)]
    return float(np.sum(C)), R.file_record(path)


def data_thirds(dcfg: Dict, cfg: Dict, sample: str, notes: List[str]) -> List[Dict]:
    """The data thirds' definition from the selection files the stacks used, and the lensing mass_stats if any."""
    spec = dcfg['samples'][sample]
    rows = []
    ms = (cfg['data'].get('mass_stats') or {}).get(sample)
    kind = 'BGS' if sample.startswith('BGS') else 'LRG'
    for b, sel in enumerate(THIRDS):
        path = R.fmt(dcfg['ksz']['selection_file'], tsz_root=dcfg['tsz']['root'], cat=spec['cat'], sel=sel)
        if not os.path.exists(path):
            notes.append(f"data {sample}/{sel}: selection file {path} missing")
            continue
        with np.load(path, allow_pickle=False) as f:
            keep = f['keep'].astype(bool)
            lm = f['logmstar'].astype(float) if 'logmstar' in f.files else None
            meta = json.loads(str(f['meta']))
        if lm is None:
            notes.append(f"data {sample}/{sel}: {path} has no logmstar: mean log M* not computed")
            lm = np.full(len(keep), np.nan)
        par = meta.get('parameters', {})
        row = {'side': 'data', 'sample': sample, 'selection': sel, 'definition': meta.get('definition'),
               'mstar_source': (cfg['data'].get('mstar_source') or {}).get(kind),
               'col': par.get('col'), 'strategy': par.get('strategy'), 'drop_zero_mass': par.get('drop_zero_mass'),
               'edges': ' '.join(f"{e:.6g}" for e in par.get('edges', [])),
               'n_catalogue': int(meta.get('n_obj', len(keep))), 'n_zero_mass': meta.get('n_zero_mass'),
               'n_with_mass': int(np.sum(lm > 0)), 'n_third': int(keep.sum()),
               'mean_log10_mstar': float(np.mean(lm[keep])) if keep.any() else None,
               'log10_mean_mstar': float(np.log10(np.mean(10**lm[keep]))) if keep.any() else None,
               'median_log10_mstar': float(np.median(lm[keep])) if keep.any() else None,
               'mean_log10_mstar_all_with_mass': float(np.mean(lm[lm > 0])) if np.any(lm > 0) else None,
               'selection_file': path}
        if ms:
            mp = ms.format(b=b)
            if os.path.exists(mp):
                with open(mp) as fh:
                    st = yaml.safe_load(fh)
                row.update({'lensing_mass_stats': mp, 'lensing_n_total': st.get('n_total'),
                            'lensing_n_selected': st.get('n_selected'), 'lensing_logm_mean': st.get('logm_mean'),
                            'lensing_logm_median': st.get('logm_median'),
                            'lensing_logm_edges': f"{st.get('logm_lo_edge')} {st.get('logm_hi_edge')}",
                            'lensing_z_mean': st.get('z_mean'),
                            # mass_stats' logm_mean is log10 of the mean linear mass (reproduced to 1e-5 on LRG_z1)
                            'lensing_logm_mean_minus_log10_mean_mstar': (st.get('logm_mean') - row['log10_mean_mstar'])
                            if st.get('logm_mean') is not None and row['log10_mean_mstar'] is not None else None})
            else:
                notes.append(f"lensing mass_stats {mp} missing")
        rows.append(row)
    return rows


def check_set_variants(sset: Dict, sample_target: Dict[str, str]) -> None:
    """A sample never reads another sample's calibrated variant: a variant whose name ends in another sample's name
    (lensfit_LRG_z4 for LRG_z3) is refused, and two samples on one simulation target may not share a calibrated
    (lensfit*) name, whose fit would be one sample's.

    Raises:
        ValueError: On either.
    """
    vmap = sset.get('variants') or {}
    for s, vs in vmap.items():
        bad = [v for v in vs for o in vmap if o != s and v.endswith('_' + o)]
        if bad:
            raise ValueError(f"set {sset['name']}: {s} lists another sample's calibrated variants {bad}")
    for s, o in [(s, o) for s in vmap for o in vmap if s < o]:
        if sample_target.get(s) is not None and sample_target.get(s) == sample_target.get(o):
            common = sorted({v for v in vmap[s] if v.startswith('lensfit')} & set(vmap[o]))
            if common:
                raise ValueError(f"set {sset['name']}: {s} and {o} share the target {sample_target[s]} and the "
                                 f"calibrated variants {common}: another sample's calibrated variant")


def load_set_sims(cfg: Dict, dcfg: Dict, sset: Dict, samples: Sequence[str], data: Dict, specs: Dict,
                  missing: List[str]) -> Dict[Tuple[str, str], Dict]:
    """The simulation files of one set (and its companion's extra tau arrays), keyed (target, label)."""
    root = R.fmt(sset['root'], tsz_root=dcfg['tsz']['root'])
    out = {}
    if not os.path.isdir(root):
        missing.append(f"set {sset['name']}: {root} does not exist (skipped)")
        return out
    if not sset.get('variants'):
        missing.append(f"set {sset['name']}: no variants configured (skipped)")
        return out
    want = list(dict.fromkeys(a for s in specs.values() for a in RS.tau_source_arrays(s)))
    targets = list(dict.fromkeys(cfg['sims']['sample_target'][s] for s in samples))
    for t in targets:
        radii = next((d['radii'] for (s, _, _), d in data.items() if cfg['sims']['sample_target'][s] == t), None)
        if radii is None:
            continue
        for lab in cfg['sims']['labels'].get(t) or []:
            path = R.fmt(sset['file'], root=root, target=t, sim_label=lab)
            if not os.path.exists(path):
                missing.append(f"set {sset['name']}: {path} missing")
                continue
            sim = RS.load_sim(path, radii)
            sim['companion'] = None
            if sset.get('companion') and want:
                cp = R.fmt(sset['companion'], tsz_root=dcfg['tsz']['root'], target=t, sim_label=lab)
                if not os.path.exists(cp):
                    missing.append(f"set {sset['name']}: companion {cp} missing: its tau sources skipped there")
                else:
                    comp = RS.load_sim(cp, radii, want)
                    same = (comp['names'] == sim['names'] and all(
                        np.array_equal(comp['arrays'][k], sim['arrays'][k], equal_nan=True)
                        for k in ('y', 'tau', 'n_halo', 'R_arcmin', 'y_boot', 'tau_boot')))
                    if not same:
                        missing.append(f"set {sset['name']}: companion {cp} differs from {path} in y, tau, n_halo, "
                                       "radii or names: its tau sources skipped there")
                    else:
                        for k in comp['extra']:
                            sim['arrays'][k] = comp['arrays'][k]
                        sim['extra'] = list(comp['extra'])
                        sim['per_sel'] = sim['per_sel'] | comp['per_sel']
                        sim['companion'] = comp['record']
            out[(t, lab)] = sim
    return out


##################################################################################
# run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, dry_run: bool = False, figures: bool = True) -> Dict:
    """Every table of the module docstring; returns the rows (or the plan for a dry run)."""
    dcfg, zv = RS.data_config(cfg)
    samples = list(samples) if samples else list(dcfg['samples'])
    bad = [s for s in samples if s not in dcfg['samples']]
    if bad:
        raise ValueError(f"unknown samples {bad}")
    rg = next(g for g in dcfg['ranges'] if g['name'] == cfg['data']['range'])
    maps = list(dcfg['tsz']['maps'])
    me = dcfg['conversion']['m_e_c2_keV']
    v_los = float(dcfg['conversion']['v_los_km_s'])
    specs = RS.tau_source_specs(cfg['sims']['tau_sources'], v_los)
    sets = list(cfg['sims']['sets'])
    for st in sets:
        check_set_variants(st, cfg['sims']['sample_target'])
    out = cfg['output']
    root = out['out_dir']
    if dry_run:
        print(f"[mass_tail] dry run: data config {dcfg['_config_path']}, range {rg['name']}, maps {maps}")
        for st in sets:
            r0 = R.fmt(st['root'], tsz_root=dcfg['tsz']['root'])
            for s in samples:
                t = cfg['sims']['sample_target'][s]
                for lab in cfg['sims']['labels'].get(t) or []:
                    p = R.fmt(st['file'], root=r0, target=t, sim_label=lab)
                    print(f"  set {st['name']} {s}: {p} [{'exists' if os.path.exists(p) else 'missing'}]")
        print(f"  would write under {root}")
        return {'plan': True}
    notes: List[str] = []
    missing: List[str] = []
    dcsv, djson = RS.data_outputs(dcfg)
    with open(djson) as fh:
        data_json = json.load(fh)
    csv_rows = RS.read_csv_rows(dcsv)
    sels_d = [None if s == 'full' else s for s in SELS]
    data, _ = RS.load_data(dcfg, samples, sels_d, notes, csv_rows)
    dfits, check_rows = RS.fit_data(data, [rg], [float(x) for x in dcfg.get('deltas', [1., 4.])], csv_rows,
                                    data_json)
    print(f"[mass_tail] data check: {len(check_rows)} fits equal the data CSV ({dcsv})")
    missing += [f"data: {n}" for n in notes]
    fl = cfg.get('flag') or {}
    n_sigma, rel = float(fl.get('n_sigma', 2.)), float(fl.get('rel', 0.2))
    beam = cfg['sims']['beam']
    n_phi = int(cfg['sims'].get('boot_n_phi', 801))
    # the shared random term of the data thirds, per sample and map
    shared, inputs = {}, {}
    for s in samples:
        spec = dcfg['samples'][s]
        p = R.fmt(cfg['data']['random_stack'], tsz_root=dcfg['tsz']['root'], sample=s, cat=spec['cat'])
        radii = next((d['radii'] for (x, _, _), d in data.items() if x == s), None)
        if radii is None:
            continue
        ib = RS.range_bins(radii, rg)
        for m in maps:
            if not os.path.exists(p):
                missing.append(f"data {s}: random stack {p} missing: the shared term of the top/bottom y ratio left out")
                break
            shared[(s, m)], inputs[f"random_stack/{s}"] = shared_random_var(p, m, ib, radii)
    rows, sims_used = [], {}
    for st in sets:
        sims = load_set_sims(cfg, dcfg, st, samples, data, specs, missing)
        for (t, lab), sim in sims.items():
            sims_used[f"{st['name']}/{t}/{lab}"] = {'record': sim['record'], 'companion': sim['companion'],
                                                   'sidecar': sim['sidecar'], 'names': sim['names']}
            for name, sp in specs.items():
                why = RS.tau_source_missing(sim, sp)
                if why:
                    missing.append(f"set {st['name']} {t}/{lab}: {why}: tau source {name} skipped")
        for (s, sel, m), d in data.items():
            t = cfg['sims']['sample_target'][s]
            ib = RS.range_bins(d['radii'], rg)
            hy, ht = R.hartlap(d['n_y'], len(ib)), R.hartlap(d['n_tau'], len(ib))
            yd, Cy = d['y'][ib], d['Cy'][np.ix_(ib, ib)]
            td, Ct = d['tau'][ib], d['Ct'][np.ix_(ib, ib)]
            f = dfits.get((s, sel, m, rg['name']))
            for (tt, lab), sim in sims.items():
                if tt != t:
                    continue
                for v in (st.get('variants') or {}).get(s, []):
                    if not RS.has_names(sim, v, beam, sel):
                        missing.append(f"set {st['name']} {t}/{lab}: no {v}/{beam}/{sel}")
                        continue
                    if RS.is_empty(sim, v, sel):
                        missing.append(f"set {st['name']} {t}/{lab}: {v}/{sel} {RS.EMPTY_NOTE}")
                        continue
                    ys, yb = RS.sim_get(sim, 'y', v, beam, sel)[ib], RS.sim_get(sim, 'y_boot', v, beam, sel)[:, ib]
                    Ay = PD.gls_amplitude(yd, Cy, ys, yb, hy)
                    Sy = PD.sum_ratio(yd, Cy, ys, yb)
                    for tsrc, sp in specs.items():
                        if RS.tau_source_missing(sim, sp):
                            continue
                        ts, tb, scale = RS.tau_source_profiles(sim, sp, v, beam, sel, v_los)
                        ts, tb = ts[ib], tb[:, ib]
                        if not (np.isfinite(scale) and scale > 0 and np.all(np.isfinite(ts))):
                            missing.append(f"set {st['name']} {t}/{lab}: {tsrc} of {v}/{sel} not finite")
                            continue
                        At = PD.gls_amplitude(td, Ct, ts, tb, ht)
                        St = PD.sum_ratio(td, Ct, ts, tb)
                        T = sum_temperature(yd, Cy, td, Ct, ys, yb, ts, tb)
                        c = RS.theta_estimator(ys, ts, Cy / hy, Ct / ht)
                        cb = RS.theta_estimator(yb, tb, Cy / hy, Ct / ht, n_phi=n_phi)
                        bs = RS.boot_summary(cb['theta'])
                        th_s = float(c['theta'])
                        re = RS.ratio_errors(f['theta'], f['lo_1'], f['hi_1'], f['status_1'], th_s, bs['p16'],
                                             bs['p84']) if f else {}
                        rows.append({
                            'sample': s, 'selection': sel, 'map': m, 'set': st['name'], 'target': t, 'sim': lab,
                            'variant': v, 'tau_source': tsrc, 'tau_source_scale': scale,
                            'n_halo': int(RS.sim_get(sim, 'n_halo', v, sel=sel)),
                            'mean_log10_mstar_sim': float(RS.sim_get(sim, 'mean_log10_mstar', v, sel=sel)),
                            'log10_mean_mparent_sim': float(RS.sim_get(sim, 'log10_mean_mparent', v, sel=sel)),
                            'y_sum_ratio': Sy['value'], 'y_sum_err_data': Sy['err_data'],
                            'y_sum_err_sim': Sy['err_sim'], 'y_sum_err': Sy['err'],
                            'A_y': Ay['A'], 'A_y_err': Ay['err'], 'A_y_chi2': Ay['chi2'], 'A_y_dof': Ay['dof'],
                            'flag_y_gls_vs_sum': PD.disagreement_flag(Ay, Sy, n_sigma, rel),
                            'tau_sum_ratio': St['value'], 'tau_sum_err_data': St['err_data'],
                            'tau_sum_err_sim': St['err_sim'], 'tau_sum_err': St['err'],
                            'A_tau': At['A'], 'A_tau_err': At['err'], 'A_tau_chi2': At['chi2'],
                            'flag_tau_gls_vs_sum': PD.disagreement_flag(At, St, n_sigma, rel),
                            'kT_data_sum_keV': T['theta_data'] * me, 'kT_data_sum_err_keV': T['theta_data_err'] * me,
                            'kT_sim_sum_keV': T['theta_sim'] * me, 'kT_sim_sum_err_keV': T['theta_sim_err'] * me,
                            'T_sum_ratio': T['ratio'], 'T_sum_err_data': T['ratio_err_data'],
                            'T_sum_err_sim': T['ratio_err_sim'],
                            'low_snr_flag': T['flag'],
                            'kT_data_fit_keV': f['theta'] * me if f else None,
                            'kT_data_fit_lo_keV': f['lo_1'] * me if f else None,
                            'kT_data_fit_hi_keV': f['hi_1'] * me if f else None,
                            'data_fit_interval': f['status_1'] if f else '',
                            'kT_sim_fit_keV': th_s * me, 'kT_sim_fit_p16_keV': bs['p16'] * me,
                            'kT_sim_fit_p84_keV': bs['p84'] * me,
                            'T_fit_ratio': re.get('data_over_sim'), 'T_fit_err_lo': re.get('err_lo'),
                            'T_fit_err_hi': re.get('err_hi'), 'T_fit_flag': re.get('ratio_flag', 'no data fit'),
                            # kept for the ratio of ratios (not written)
                            '_sums': {'yd': yd.sum(), 'Vyd': float(np.sum(Cy)), 'td': td.sum(),
                                      'Vtd': float(np.sum(Ct)), 'ys': ys.sum(), 'Vys': RS.std_finite(yb.sum(1))**2,
                                      'ts': ts.sum(), 'Vts': RS.std_finite(tb.sum(1))**2,
                                      'lnT_boot_var': T['relvar_sim'], 'T_flag': T['flag']},
                            'sim_file': sim['path']})
    rr = ratio_of_ratios(rows, shared)
    thirds = []
    for s in samples:
        thirds += data_thirds(dcfg, cfg, s, missing)
    thirds += sim_thirds(rows, cfg)
    repro = reproduce(rows, cfg, missing)
    missing[:] = list(dict.fromkeys(missing))
    written = write_outputs(cfg, dcfg, rows, rr, thirds, repro, missing, inputs, sims_used, check_rows, rg)
    if figures:
        written += make_figures(cfg, rows, samples)
    print(f"[mass_tail] {len(rows)} rows, {len(rr)} ratio-of-ratio rows; {len(missing)} skipped inputs listed; "
          f"wrote {len(written)} files under {root}")
    return {'rows': rows, 'ratio_of_ratios': rr, 'thirds': thirds, 'reproduce': repro, 'missing': missing,
            'written': written, 'data_check': check_rows}


def ratio_of_ratios(rows: List[Dict], shared: Dict[Tuple[str, str], float]) -> List[Dict]:
    """Top third over bottom third of the data over simulation, for y, tau and the sum temperature (module docstring:
    the data y share the random stack; everything else independent)."""
    by = {(r['sample'], r['selection'], r['map'], r['set'], r['sim'], r['variant'], r['tau_source']): r
          for r in rows}
    out = []
    for (s, sel, m, st, lab, v, ts), top in by.items():
        if sel != TOP:
            continue
        bot = by.get((s, BOTTOM, m, st, lab, v, ts))
        if bot is None:
            continue
        a, b = top['_sums'], bot['_sums']
        cov_r = shared.get((s, m), 0.)
        Qy = double_ratio(a['yd'], b['yd'], [[a['Vyd'], cov_r], [cov_r, b['Vyd']]], a['ys'], b['ys'],
                          [[a['Vys'], 0.], [0., b['Vys']]])
        Qt = double_ratio(a['td'], b['td'], [[a['Vtd'], 0.], [0., b['Vtd']]], a['ts'], b['ts'],
                          [[a['Vts'], 0.], [0., b['Vts']]])
        # the sum temperature: Q_T = Q_y / Q_tau; data y and tau independent, the shared random term in y only;
        # simulation from each third's per-resample ln T (y and tau share resamples within a third)
        QT = Qy['Q'] / Qt['Q']
        rv_d = Qy['relvar_data'] + Qt['relvar_data']
        rv_s = a['lnT_boot_var'] + b['lnT_boot_var']
        e_d = abs(QT) * np.sqrt(rv_d) if rv_d >= 0 else np.nan
        e_s = abs(QT) * np.sqrt(rv_s) if rv_s >= 0 else np.nan
        row = {'sample': s, 'map': m, 'set': st, 'sim': lab, 'variant': v, 'tau_source': ts,
               'shared_random_var_y': cov_r}
        for q, D in (('y', Qy), ('tau', Qt)):
            row.update({f'Q_{q}': D['Q'], f'Q_{q}_err_data': D['err_data'], f'Q_{q}_err_sim': D['err_sim'],
                        f'Q_{q}_err': D['err'], f'Q_{q}_flag': D['flag'],
                        f'Q_{q}_nsigma_from_1': (D['Q'] - 1.) / D['err'] if D['err'] and not D['flag'] else None})
        e = float(np.hypot(e_d, e_s))
        fT = '; '.join(x for x in (Qy['flag'], Qt['flag'], a['T_flag'] and f"top: {a['T_flag']}",
                                   b['T_flag'] and f"bottom: {b['T_flag']}") if x)
        row.update({'Q_T': QT, 'Q_T_err_data': e_d, 'Q_T_err_sim': e_s, 'Q_T_err': e, 'Q_T_flag': fT,
                    'Q_T_nsigma_from_1': (QT - 1.) / e if e and not fT else None,
                    'Q_y_err_data_without_shared': abs(Qy['Q']) * np.sqrt(Qy['relvar_data'] - Qy['relvar_shared_data'])
                    if Qy['relvar_data'] - Qy['relvar_shared_data'] >= 0 else None})
        out.append(row)
    return out


def sim_thirds(rows: List[Dict], cfg: Dict) -> List[Dict]:
    """The simulated thirds per set, simulation and variant: n_halo and the mean masses (from the comparison rows)."""
    seen, out = set(), []
    defs = cfg['sims'].get('variant_definitions') or {}
    for r in rows:
        k = (r['set'], r['target'], r['sim'], r['variant'], r['selection'])
        if k in seen or r['selection'] == 'full':
            continue
        seen.add(k)
        out.append({'side': 'simulation', 'sample': r['target'], 'selection': r['selection'], 'set': r['set'],
                    'sim': r['sim'], 'variant': r['variant'], 'definition': defs.get(r['variant'], ''),
                    'n_third': r['n_halo'], 'mean_log10_mstar': r['mean_log10_mstar_sim'],
                    'log10_mean_mparent': r['log10_mean_mparent_sim'], 'selection_file': r['sim_file']})
    return out


def reproduce(rows: List[Dict], cfg: Dict, missing: List[str]) -> List[Dict]:
    """Full-sample A_y, A_tau against the committed comparison CSV, as .6g strings."""
    path = (cfg.get('reproduce') or {}).get('comparison_csv')
    if not path:
        missing.append('reproduce: no comparison_csv configured: not checked')
        return []
    if not os.path.exists(path):
        raise ValueError(f"reproduce: {path} missing")
    ref = {}
    for r in RS.read_csv_rows(path):
        if r['range'] == cfg['data']['range'] and r['beam'] == cfg['sims']['beam']:
            ref[(r['sample'], r['selection'], r['map'], r['sim'], r['variant'], r['tau_source'])] = r
    out = []
    for r in rows:
        k = (r['sample'], r['selection'], r['map'], r['sim'], r['variant'], r['tau_source'])
        if r['selection'] != 'full' or k not in ref:
            continue
        c = ref[k]
        ours = {'A_y': RS.csv_string(r['A_y']), 'A_tau': RS.csv_string(r['A_tau'])}
        out.append({'sample': k[0], 'map': k[2], 'sim': k[3], 'variant': k[4], 'tau_source': k[5], 'set': r['set'],
                    'A_y': ours['A_y'], 'A_y_ref': c['A_y'], 'A_tau': ours['A_tau'], 'A_tau_ref': c['A_tau'],
                    'equal': ours['A_y'] == c['A_y'] and ours['A_tau'] == c['A_tau']})
    bad = [r for r in out if not r['equal']]
    if not out or bad:
        raise ValueError(f"reproduce: {len(out)} full-sample rows compared with {path}, {len(bad)} differ"
                         + (f", e.g. {bad[0]}" if bad else ': none matched (wrong range, beam or names?)'))
    return out


##################################################################################
# outputs

def write_outputs(cfg: Dict, dcfg: Dict, rows: List[Dict], rr: List[Dict], thirds: List[Dict], repro: List[Dict],
                  missing: List[str], inputs: Dict, sims_used: Dict, check_rows: List[Dict], rg: Dict) -> List[str]:
    root = cfg['output']['out_dir']
    os.makedirs(root, exist_ok=True)
    pub = [{k: v for k, v in r.items() if not k.startswith('_')} for r in rows]
    written = []
    for name, rws, note in (
            ('rows', pub, ROWS_NOTE.format(rng=rg['name'], r_min=rg['r_min'])),
            ('ratio_of_ratios', rr, RR_NOTE), ('thirds', thirds, THIRDS_NOTE), ('reproduce', repro, REPRO_NOTE)):
        if rws:
            write_table(rws, os.path.join(root, name), root, note=note)
            written += [os.path.join(root, f"{name}.{e}") for e in ('csv', 'md')]
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Skipped or missing inputs\n\n' + ''.join(f"- {m}\n" for m in missing) if missing else
                 '# Skipped or missing inputs\n\nNone.\n')
    n_eq = sum(r['equal'] for r in repro)
    R.write_text(os.path.join(root, 'README.md'), root, README.format(
        n_rows=len(rows), n_rr=len(rr), n_rep=len(repro), n_eq=n_eq, n_check=len(check_rows),
        date=datetime.date.today().isoformat()))
    side = {'config': {k: v for k, v in cfg.items() if k != '_config_path'}, 'config_path': cfg.get('_config_path'),
            'data_config': dcfg['_config_path'], 'random_stacks': inputs, 'sims': sims_used,
            'data_check_rows': len(check_rows), 'git_commit': R._git_commit(),
            'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return written + [os.path.join(root, x) for x in ('missing.md', 'README.md', 'run.json')]


def make_figures(cfg: Dict, rows: List[Dict], samples: Sequence[str]) -> List[str]:
    """Per sample: data over simulation of y and of tau (sum ratios) against third, the full sample on the right."""
    from matplotlib.lines import Line2D
    fc = cfg['figures']
    root = cfg['output']['out_dir']
    copy_dir = RS.figure_copy_dir(cfg['output'])
    pre, vlist = list(fc.get('sims') or []), list(fc.get('variants') or ['sham'])
    written = []
    for s in samples:
        rs = [r for r in rows if r['sample'] == s and r['map'] == fc['map'] and r['tau_source'] == fc['tau_source']
              and r['set'] == 'lensfit']
        if not rs:
            continue
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={'width_ratios': [1, 1, 0.55]})
        handles = []
        for j, p in enumerate(pre):
            for vi, vv in enumerate(vlist):
                pts = [r for r in rs if r['sim'].startswith(p + '_') and
                       (r['variant'] == vv or (vv == 'lensfit' and r['variant'].startswith('lensfit')
                                               and 'comoving' not in r['variant']))]
                if not pts:
                    continue
                for ax, q in zip(axes[:2], ('y', 'tau')):
                    x = np.array([SELS.index(r['selection']) for r in pts], float)
                    x = np.where(x == 0, 3.3, x - 1) + 0.06 * j + 0.025 * vi
                    yv = np.array([r[f'{q}_sum_ratio'] for r in pts])
                    ev = np.array([r[f'{q}_sum_err'] for r in pts])
                    o = np.argsort(x)
                    th = x[o] < 3   # the thirds joined by a line, the full sample alone
                    for msk, ls in ((th, '-' if vi == 0 else '--'), (~th, 'none')):
                        ax.errorbar(x[o][msk], yv[o][msk], yerr=ev[o][msk], color=f"C{j}",
                                    marker='o' if vi == 0 else 'D', mfc=f"C{j}" if vi == 0 else 'none', ls=ls, ms=4,
                                    capsize=2, lw=1)
                handles.append(Line2D([], [], color=f"C{j}", marker='o' if vi == 0 else 'D',
                                      mfc=f"C{j}" if vi == 0 else 'none', ls='-' if vi == 0 else '--',
                                      label=f"{pts[0]['sim']}, {pts[0]['variant']}"))
        for ax, q in zip(axes[:2], ('y', r'\tau')):
            ax.axhline(1, color='k', lw=0.5)
            ax.set_xticks([0, 1, 2, 3.3])
            ax.set_xticklabels(['lowest third', 'middle', 'highest third', 'full'], fontsize=8)
            ax.set_ylabel(rf'data / simulation, $\sum {q}$')
        axes[2].set_axis_off()
        axes[2].legend(handles=handles, loc='center', fontsize=7, frameon=False)
        fig.suptitle(f"{s}: data over simulation by stellar-mass third, sums over R0 >= 2.875', v2 filter "
                     f"(DSigma_lensing), {fc['map']}, simulation tau: {fc['tau_source']}; provisional", fontsize=9)
        fig.tight_layout()
        written += R.save_figure(fig, os.path.join(root, 'figures', f"mass_tail_thirds_{s}"), root, copy_dir)
    return written


ROWS_NOTE = (
    "Data over simulation per sample, selection (full, mstar-bin0of3 = lowest third, ..., mstar-bin2of3 = highest), "
    "y map, simulation set, simulation, variant and simulation tau source, over {rng} (R0 >= {r_min}'), the v2 filter "
    "(DSigma_lensing), simulation beam 1.6'. *_sum_ratio = sum(data) / sum(simulation), err_data from the data "
    "covariance (tSZ jackknife, kSZ bootstrap), err_sim from the halo bootstrap, err the two in quadrature. A_* = the "
    "covariance-weighted amplitude (C / Hartlap), flag_*_gls_vs_sum where it disagrees with the sum ratio. kT_*_sum = "
    "m_e c^2 sum(y) / sum(tau); kT_*_fit = the profile-likelihood theta (data: tsz_ksz_ratio.fit_ratio, Delta chi2 = 1; "
    "simulation: the data covariances as weights, bootstrap p16-p84), T_fit_ratio its data over simulation. The data "
    "tau = T_kSZ / (r_V T_CMB 300 km/s / c); the simulation tau per tau_source. low_snr_flag: an input of these "
    "fractions (the data or simulated sum of y or tau) with |x|/sigma < 3, or simulated resamples of sum(y)/sum(tau) "
    "changing sign: the ratio is then not Gaussian. Provisional.")
RR_NOTE = (
    "Top third over bottom third: Q = (D_top / D_bot) / (S_top / S_bot) of the sums, for y, tau and the sum temperature "
    "(Q_T = Q_y / Q_tau). First-order errors: data y with the shared random stack's jackknife variance +Var(r) "
    "(shared_random_var_y; Q_y_err_data_without_shared shows the error without it, 1-2% larger); data tau and the "
    "simulation thirds independent (separate bootstraps). Not included: the -Cov(d_k, r) terms and the map-noise "
    "Cov(d_top, d_bot) (positive on one footprint; no per-patch values stored), so the data error of Q_y may be "
    "UNDERESTIMATED. Q_*_flag: an input with |x|/sigma < 3 (then Q_*_nsigma_from_1 is left empty). Q = 1: the deficit "
    "is the same in the two thirds.")
THIRDS_NOTE = (
    "What a third is on each side. Data: the selection file the stacks used (column, percentile bins, edges, objects "
    "kept; zero masses dropped), mean log10 M* of the third (also log10 of the mean M*, the lensing mass_stats' "
    "logm_mean, and the median), the lensing mass_stats of the same third where they exist. "
    "Simulation: n_halo and mean log10 M* (true stellar mass), log10 of the mean parent mass, per set, simulation, "
    "variant and third; the variant's definition.")
REPRO_NOTE = (
    "Full samples: A_y, A_tau (covariance-weighted amplitudes) against the committed comparison CSV "
    "(reproduce.comparison_csv), as its .6g strings; for the tau sources that table has (tau, tau_ksz_v300).")
README = """# Mass-tail test, step A: data against simulations in stellar-mass thirds

Written by tsz_mass_tail.py on {date}. Provisional. The v2 filter (DSigma_lensing), R0 >= 2.875'.

- rows.csv/.md: {n_rows} rows of data over simulation (y, tau, temperature) per sample, third, map, simulation,
  variant and simulation tau source.
- ratio_of_ratios.csv/.md: {n_rr} rows of the top/bottom ratio of the data-over-simulation ratios.
- thirds.csv/.md: what a third is on each side.
- reproduce.csv/.md: {n_eq} of {n_rep} full-sample amplitudes equal the committed comparison.
- missing.md: inputs skipped (missing files, empty variants, absent tau arrays).
- run.json: config, inputs with size and mtime, git commit.
- Data fits recomputed and equal to the data CSV: {n_check}.

Caveats: the LRG bin 2 temperature depends on the estimator (docs/tsz_amplitude_checks.md, section 4) and is not to be
quoted; BGS has no data temperature on the fiducial y map. The simulation tau is carried in several forms and none
is chosen here. The data thirds are of the objects with a stellar mass (photometric); the simulated thirds of the
selected subhaloes by true stellar mass (see thirds.md).
"""


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description='Step A of the mass-tail test: data against simulations in thirds')
    p.add_argument('-p', '--config', required=True, help='configs/tsz/mass_tail_thirds.yaml')
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--no-figures', action='store_true')
    p.add_argument('--out-dir', default=None, help='write here instead of output.out_dir, no figure copies')
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    if a.out_dir:
        cfg['output'].update(out_dir=os.path.realpath(a.out_dir), figure_copy_dir=None)
    run(cfg, samples=a.samples, dry_run=a.dry_run, figures=not a.no_figures)


if __name__ == '__main__':
    main()
