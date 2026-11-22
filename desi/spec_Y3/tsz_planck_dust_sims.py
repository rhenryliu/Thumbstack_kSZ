"""
tsz_planck_dust_sims.py
The data's 5' CAP y profiles (tsz_planck_dust.py's cap5_data_{sample}.npz) against the simulated ones (SimulationStacker
``stack_sz_sims.py --cap5``: $TSZ/sims/stacks_cap5/{target}/{sim}.npz).

    python tsz_planck_dust_sims.py -p configs/tsz/planck_dust_sims.yaml [--samples LRG_z1 ...] [--no-figures] [--dry-run]

For every data sample x data y source x simulation x variant (the full selection) and aperture range:

1. per aperture: data y, simulated y, their ratio, with the data error (jackknife; sqrt of the covariance diagonal over
   the simulated y) and the simulation error (std of the ratio over the simulation's halo bootstrap) kept separate;
2. the plain sum ratio sum(data) / sum(sim) over the apertures and the single R = 15' ratio (closest to a total Y), the
   data error by linear propagation of the data covariance, the simulation error the std of the ratio over the
   simulation bootstrap, and their quadrature sum;
3. the covariance-weighted amplitude data = A x sim (tsz_ksz_ratio_sims.amplitude_fit: the data covariance divided by
   the Hartlap factor h(n_patch, n_bins)); its data error from the fit, its simulation error the std of the amplitude
   over the simulation resamples (tsz_ksz_ratio_sims.amplitude_boot), added in quadrature, as tsz_ksz_ratio_sims does;
   chi2/dof and PTE of the shape with the data covariance alone, and also with the simulation bootstrap covariance
   added (C_data / h + A^2 C_sim). A row is flagged where the amplitude and the sum ratio differ by more than
   ``flag.n_sigma`` times their errors in quadrature or by more than ``flag.rel`` of the sum ratio: GLS amplitudes
   over strongly correlated bins can fall far from every per-bin ratio (0.03 against a sum ratio of 0.98 on the
   clusters, docs/tsz_amplitude_checks.md);
4. the filter records must agree (raises otherwise): filterType 'diskring' on both sides, the radii, the 5' Gaussian
   beam (parsed from both records' beam text and the simulation's beam name), units Compton-y x sr, the 0.25' stamp.

Data y sources (``data_sources``): the six-band y with its covariance at fixed (beta, T_d) (``six``) and with the
Fisher-marginal one (``six_marg``), the two y maps at the same beam and apertures; ``key``-named optional sources (e.g.
a future 7-15' six-band export) are used when the file has them. Aperture ranges (``ranges``): all six and 7-15'
(the Planck beam and pixel-window uncertainty sits at R = 5', tsz_planck_dust.beam_effects).

Simulation files missing, a variant or selection absent or empty (n_halo 0: e.g. an uncalibrated lensing fit), and data
files missing are skipped and listed (missing.md), so the comparison can run on whatever exists. The sample <-> target
and sample <-> variant maps, the loaders and the amplitude fits are those of tsz_ksz_ratio_sims (imported, unchanged).

Outputs in ``output.out_dir`` ($TSZ/planck_dust/sims/): per_aperture, summary (csv + md), missing.md, README.md,
figures/planck_dust_sims_{sample}.png (+ pdf), copied to ``figure_copy_root/YYYY-MM/MM-DD/`` of the run date.
"""
import argparse
import datetime
import json
import os
import re
import shutil
import sys
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio_sims as RS  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_pilot_summary import save_figure, write_table  # noqa: E402

ARCMIN2_PER_SR = (180. * 60. / np.pi)**2
BEAM_RE = re.compile(r"(\d+(?:\.\d+)?)'\s*FWHM")


##################################################################################
# inputs and checks

def load_data(path: str) -> Dict:
    """One cap5_data_{sample}.npz as a dict (strings as str, 0-d arrays as scalars)."""
    with np.load(path, allow_pickle=False) as f:
        out = {k: f[k] for k in f.files}
    for k, v in list(out.items()):
        if isinstance(v, np.ndarray) and v.ndim == 0:
            out[k] = v.item()
    out['path'] = os.path.realpath(path)
    return out


def n_patch_of(data: Dict, fallback: Optional[int] = None) -> int:
    """The number of jackknife patches behind the data covariance, parsed from its 'covariance' record
    ("cov_jk over N patches ..."); the config value must agree when both exist.

    Raises:
        ValueError: If neither gives it, or they disagree.
    """
    m = re.search(r"over (\d+) patches", str(data.get('covariance', '')))
    got = int(m.group(1)) if m else None
    if got is None and fallback is None:
        raise ValueError(f"{data['path']}: no number of jackknife patches in its 'covariance' record; set data.n_patch")
    if got is not None and fallback is not None and int(fallback) != got:
        raise ValueError(f"{data['path']}: {got} jackknife patches in the file, data.n_patch says {fallback}")
    return int(got if got is not None else fallback)


def beam_fwhm(text: str) -> Optional[float]:
    """The FWHM [arcmin] in a beam record ("... a 5.0' FWHM Gaussian ...")."""
    m = BEAM_RE.search(str(text))
    return float(m.group(1)) if m else None


def check_records(data: Dict, sim: Dict, cfg: Dict) -> None:
    """Data and simulation must describe the same filter: diskring, the radii, the beam, the units, the stamp.

    Raises:
        ValueError: On any mismatch (the message lists all of them).
    """
    chk = cfg['checks']
    a = sim['arrays_rec']
    bad = []
    if str(data.get('filter_type')) != chk['filter_type']:
        bad.append(f"data filter_type {data.get('filter_type')!r} != {chk['filter_type']!r}")
    if str(a.get('filter_type')) != chk['filter_type']:
        bad.append(f"simulation filter_type {a.get('filter_type')!r} != {chk['filter_type']!r}")
    rd, rs = np.asarray(data['radii_arcmin'], float), np.asarray(sim['radii'], float)
    if rd.shape != rs.shape or not np.allclose(rd, rs, rtol=1e-6, atol=0):
        bad.append(f"radii: data {rd}, simulation {rs}")
    fd, fs = beam_fwhm(data.get('beam', '')), beam_fwhm(a.get('beam', ''))
    want = float(chk['beam_fwhm_arcmin'])
    if fd is None or abs(fd - want) > 1e-6:
        bad.append(f"data beam FWHM {fd} (from {str(data.get('beam'))[:60]!r}...) != {want}")
    if fs is None or abs(fs - want) > 1e-6:
        bad.append(f"simulation beam FWHM {fs} (from {str(a.get('beam'))[:60]!r}...) != {want}")
    if cfg['sims']['beam'] not in sim['names']['beams']:
        bad.append(f"simulation beams {sim['names']['beams']} lack {cfg['sims']['beam']!r}")
    for who, u in (('data', data.get('units', '')), ('simulation', a.get('units', ''))):
        if chk['units'] not in str(u):
            bad.append(f"{who} units {str(u)[:60]!r}... do not say {chk['units']!r}")
    for who, txt in (('data', data.get('filter_definition', '')), ('simulation', a.get('filter_definition', ''))):
        if chk['stamp'] not in str(txt):
            bad.append(f"{who} filter definition does not name the {chk['stamp']} stamp")
    if bad:
        raise ValueError(f"filter records of {data['path']} and {sim['path']} disagree: " + '; '.join(bad))


def load_sim_file(path: str, radii: np.ndarray) -> Dict:
    """tsz_ksz_ratio_sims.load_sim plus the cap5 record arrays (filter_type, beam, units, filter_definition, z_used,
    stamp_n_disk, stamp_n_ring)."""
    sim = RS.load_sim(path, radii)
    rec = {}
    with np.load(path, allow_pickle=False) as f:
        for k in ('filter_type', 'beam', 'units', 'filter_definition', 'z_used', 'stamp_n_disk', 'stamp_n_ring'):
            if k in f.files:
                v = f[k]
                rec[k] = v.item() if v.ndim == 0 else v.copy()
    sim['arrays_rec'] = rec
    return sim


def data_source(data: Dict, spec: Dict) -> Optional[Dict]:
    """(radii, y, covariance without the Hartlap factor) of one data source, None if the file lacks an optional one.

    Kinds: 'sixband' (y_sixband with cov_y_sixband_fixed_beta_Td or cov_y_sixband_marginal_fisher), 'ymap' (a y map
    and its block of cov_joint, whose order joint_order must be ['y_sixband'] + ymap_tags), 'key' (any profile key,
    its cov_key and radii_key, e.g. the explicit-CMB variant's y_sixband_cmb; without radii_key the file's radii).

    Raises:
        ValueError: If the lengths of the profile, its covariance and its radii disagree, or joint_order is not the
            expected one.
        KeyError: If a non-optional source is absent.
    """
    kind = spec.get('kind')
    radii = np.asarray(data['radii_arcmin'], float)
    n = len(radii)
    if kind == 'sixband':
        y = np.asarray(data['y_sixband'], float)
        cov = spec.get('cov', 'fixed')
        if cov not in ('fixed', 'marginal'):
            raise ValueError(f"data source {spec}: cov 'fixed' or 'marginal'")
        C = np.asarray(data['cov_y_sixband_fixed_beta_Td' if cov == 'fixed' else 'cov_y_sixband_marginal_fisher'], float)
        out = {'radii': radii, 'y': y, 'C': C}
    elif kind == 'ymap':
        tags = [str(t) for t in np.atleast_1d(data['ymap_tags'])]
        order = [str(t) for t in np.atleast_1d(data['joint_order'])]
        if order != ['y_sixband'] + tags:
            raise ValueError(f"{data['path']}: joint_order {order}, expected {['y_sixband'] + tags}")
        if spec['tag'] not in tags:
            raise KeyError(f"{data['path']}: y map {spec['tag']} not in {tags}")
        k = tags.index(spec['tag'])
        sl = slice((k + 1) * n, (k + 2) * n)
        out = {'radii': radii, 'y': np.asarray(data['y_maps'][k], float),
               'C': np.asarray(data['cov_joint'], float)[sl, sl]}
    elif kind == 'key':
        keys = [spec['key'], spec['cov_key']] + ([spec['radii_key']] if spec.get('radii_key') else [])
        if any(k not in data for k in keys):
            if spec.get('optional'):
                return None
            raise KeyError(f"{data['path']}: no {[k for k in keys if k not in data]}")
        r = np.asarray(data[spec['radii_key']], float) if spec.get('radii_key') else radii
        out = {'radii': r, 'y': np.asarray(data[spec['key']], float), 'C': np.asarray(data[spec['cov_key']], float)}
    else:
        raise ValueError(f"data source {spec}: kind 'sixband', 'ymap' or 'key'")
    m = len(out['radii'])
    if out['y'].shape != (m,) or out['C'].shape != (m, m):
        raise ValueError(f"{data['path']}: data source {spec} has y {out['y'].shape} and covariance {out['C'].shape} "
                         f"for {m} radii")
    return out


def source_positions(src_radii: np.ndarray, radii: np.ndarray) -> np.ndarray:
    """Index of each source radius in the simulation's radii (equal to the data file's).

    Raises:
        ValueError: If a source radius is not among them.
    """
    pos = []
    for r in src_radii:
        hit = np.flatnonzero(np.isclose(radii, r, rtol=1e-6, atol=0))
        if len(hit) != 1:
            raise ValueError(f"source radius {r} not among the radii {radii}")
        pos.append(int(hit[0]))
    return np.array(pos)


##################################################################################
# estimators

def per_aperture(d: np.ndarray, Cd: np.ndarray, s: np.ndarray, sb: np.ndarray) -> Dict[str, np.ndarray]:
    """Ratio d / s per aperture; data error sqrt(C_ii) / s; simulation error the std of d / s_k over resamples."""
    with np.errstate(divide='ignore', invalid='ignore'):
        r = d / s
        e_d = np.sqrt(np.diag(Cd)) / np.abs(s)
        rb = d[None, :] / sb
    e_s = np.array([RS.std_finite(rb[:, i]) for i in range(len(d))])
    return {'ratio': r, 'err_data': e_d, 'err_sim': e_s, 'sim_err': np.array([RS.std_finite(sb[:, i])
                                                                               for i in range(len(d))])}


def sum_ratio(d: np.ndarray, Cd: np.ndarray, s: np.ndarray, sb: np.ndarray, w: Optional[np.ndarray] = None) -> Dict:
    """sum(w d) / sum(w s) (w = 1 by default; a one-hot w is a single aperture), with the data error by linear
    propagation of C_d and the simulation error the std of the ratio over the resamples."""
    w = np.ones(len(d)) if w is None else np.asarray(w, float)
    S = float(w @ s)
    r = float(w @ d) / S
    e_d = float(np.sqrt(w @ Cd @ w)) / abs(S)
    with np.errstate(divide='ignore', invalid='ignore'):
        e_s = RS.std_finite(float(w @ d) / (sb @ w))
    return {'value': r, 'err_data': e_d, 'err_sim': e_s, 'err': float(np.hypot(e_d, e_s))}


def gls_amplitude(d: np.ndarray, Cd: np.ndarray, s: np.ndarray, sb: np.ndarray, hartlap: float) -> Dict:
    """data = A x sim with C_d / h (tsz_ksz_ratio_sims.amplitude_fit), the simulation error from the resamples
    (amplitude_boot), and the shape chi2 with the data covariance alone and with the simulation covariance added."""
    Ch = Cd / hartlap
    a = RS.amplitude_fit(d, s, Ch)
    ab = RS.amplitude_boot(d, sb, Ch)
    e_s = RS.std_finite(ab)
    Cs = np.cov(sb, rowvar=False, ddof=1) if sb.shape[0] > 1 else np.zeros_like(Cd)
    out = {'A': a['A'], 'err_data': a['A_err'], 'err_sim': e_s, 'err': float(np.hypot(a['A_err'], e_s)),
           'chi2': a['chi2_min'], 'dof': a['dof'], 'pte': a['pte']}
    if np.isfinite(a['A']):
        r = d - a['A'] * s
        C2 = Ch + a['A']**2 * Cs
        c2 = float(r @ np.linalg.solve(C2, r))
        out.update(chi2_with_sim=c2, pte_with_sim=float(stats.chi2.sf(c2, a['dof'])) if a['dof'] > 0 else np.nan)
    else:
        out.update(chi2_with_sim=np.nan, pte_with_sim=np.nan)
    return out


def disagreement_flag(A: Dict, S: Dict, n_sigma: float, rel: float) -> str:
    """'' or the reason why the GLS amplitude and the sum ratio disagree (module docstring)."""
    if not (np.isfinite(A['A']) and np.isfinite(S['value'])):
        return 'non-finite'
    diff = A['A'] - S['value']
    sig = float(np.hypot(A['err'], S['err']))
    why = []
    if np.isfinite(sig) and sig > 0 and abs(diff) > n_sigma * sig:
        why.append(f"GLS - sum = {diff:+.3g} ({abs(diff) / sig:.1f} sigma)")
    if abs(diff) > rel * abs(S['value']):
        why.append(f"GLS / sum = {A['A'] / S['value']:.3g}")
    return '; '.join(why)


##################################################################################
# run

def fmt(template: str, **kw) -> str:
    return os.path.expandvars(template).format(**kw)


def sim_path(cfg: Dict, target: str, label: str) -> str:
    s = cfg['sims']
    return fmt(s['file'], sims_root=fmt(s['root'], tsz_root=cfg['paths']['tsz_root']), target=target, sim_label=label)


def data_path(cfg: Dict, sample: str) -> str:
    return fmt(cfg['data']['file'], tsz_root=cfg['paths']['tsz_root'], sample=sample)


def variant_calibrated(sim: Dict, variant: str) -> str:
    """The sidecar's lensing-fit verdict of a variant: 'True'/'False', '' for the paper density or no record."""
    side = sim.get('sidecar') or {}
    for v in (side.get('settings') or {}).get('variants') or []:
        if v.get('name') == variant and isinstance(v.get('lensfit'), dict):
            return str(bool(v['lensfit'].get('calibrated')))
    return ''


def plan(cfg: Dict, samples: Sequence[str]) -> Dict:
    """Paths of every data file and simulation file the run would read, with their existence."""
    svar = RS.sample_variant_map(cfg, samples)
    tgt = cfg['sims']['sample_target']
    out = {'data': {}, 'sims': {}, 'variants': svar}
    for s in samples:
        out['data'][s] = data_path(cfg, s)
        for lab in cfg['sims']['labels'][tgt[s]]:
            out['sims'][(tgt[s], lab)] = sim_path(cfg, tgt[s], lab)
    return out


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, figures: bool = True, dry_run: bool = False) -> Dict:
    """Every comparison of the config (module docstring); returns the rows and the missing list."""
    root = cfg['output']['root']
    out_dir = fmt(cfg['output']['out_dir'], tsz_root=cfg['paths']['tsz_root'])
    check_inside(os.path.join(out_dir, 'x'), root)
    samples = list(samples) if samples else list(cfg['samples'])
    p = plan(cfg, samples)
    missing = []
    for s, path in p['data'].items():
        print(f"[{'EXISTS' if os.path.isfile(path) else 'MISSING'}] data {s}: {path}")
    for (t, lab), path in p['sims'].items():
        print(f"[{'EXISTS' if os.path.isfile(path) else 'MISSING'}] sim {t}/{lab}: {path}")
    if dry_run:
        return {'plan': p}
    sel, beam = cfg['sims']['selection'], cfg['sims']['beam']
    fl = cfg.get('flag') or {}
    n_sigma, rel = float(fl.get('n_sigma', 2.)), float(fl.get('rel', 0.2))
    ap_rows, sum_rows, per_sample = [], [], {}
    sims_cache = {}
    for s in samples:
        if not os.path.isfile(p['data'][s]):
            missing.append(f"data {s}: {p['data'][s]}")
            continue
        data = load_data(p['data'][s])
        radii = np.asarray(data['radii_arcmin'], float)
        npatch = n_patch_of(data, (cfg.get('data') or {}).get('n_patch'))
        sources = {}
        for name, spec in cfg['data_sources'].items():
            src = data_source(data, spec)
            if src is None:
                missing.append(f"data source {name} of {s}: not in {data['path']} (optional)")
                continue
            sources[name] = src
        t = cfg['sims']['sample_target'][s]
        per_sample[s] = {'radii': radii, 'sources': sources, 'sims': {}}
        for lab in cfg['sims']['labels'][t]:
            path = p['sims'][(t, lab)]
            if not os.path.isfile(path):
                missing.append(f"simulation {t}/{lab} (for {s}): {path}")
                continue
            key = (t, lab)
            if key not in sims_cache:
                sims_cache[key] = load_sim_file(path, radii)
            sim = sims_cache[key]
            check_records(data, sim, cfg)
            for v in p['variants'][s]:
                if not RS.has_names(sim, v, beam, sel):
                    missing.append(f"variant {v} / {beam} / {sel} not in {path} (for {s})")
                    continue
                if RS.is_empty(sim, v, sel):
                    missing.append(f"variant {v} of {path} for {s}: {RS.EMPTY_NOTE}")
                    continue
                ys = RS.sim_get(sim, 'y', v, beam, sel)
                yb = RS.sim_get(sim, 'y_boot', v, beam, sel)
                per_sample[s]['sims'][(lab, v)] = (ys, yb)
                common = {'sample': s, 'target': t, 'sim': lab, 'variant': v,
                          'calibrated': variant_calibrated(sim, v),
                          'n_halo': int(RS.sim_get(sim, 'n_halo', v, sel=sel)),
                          'z_used': sim['arrays_rec'].get('z_used'), 'n_boot': sim['n_boot']}
                for sname, src in sources.items():
                    pos = source_positions(src['radii'], radii)
                    for rname, (lo, hi) in cfg['ranges'].items():
                        jb = np.flatnonzero((src['radii'] >= lo - 1e-9) & (src['radii'] <= hi + 1e-9))
                        if len(jb) < 2:
                            continue
                        ib = pos[jb]
                        d, Cd = src['y'][jb], src['C'][np.ix_(jb, jb)]
                        sb, ss = yb[:, ib], ys[ib]
                        pa = per_aperture(d, Cd, ss, sb)
                        if rname == cfg.get('per_aperture_range', 'all'):
                            for j, i in enumerate(ib):
                                ap_rows.append({**common, 'data_source': sname, 'R_arcmin': radii[i],
                                                'y_data_sr': d[j], 'y_data_err_jk': float(np.sqrt(Cd[j, j])),
                                                'y_sim_sr': ss[j], 'y_sim_err_boot': pa['sim_err'][j],
                                                'ratio': pa['ratio'][j], 'ratio_err_data': pa['err_data'][j],
                                                'ratio_err_sim': pa['err_sim'][j]})
                        h = tsz_stack.hartlap(npatch, len(ib))
                        S = sum_ratio(d, Cd, ss, sb)
                        last = np.zeros(len(ib))
                        last[-1] = 1.
                        R15 = sum_ratio(d, Cd, ss, sb, last)
                        A = gls_amplitude(d, Cd, ss, sb, h)
                        sum_rows.append({**common, 'data_source': sname, 'range': rname,
                                         'R_arcmin': ' '.join(f"{x:g}" for x in radii[ib]), 'n_bins': len(ib),
                                         'sum_ratio': S['value'], 'sum_ratio_err_data': S['err_data'],
                                         'sum_ratio_err_sim': S['err_sim'], 'sum_ratio_err': S['err'],
                                         'Rmax_arcmin': float(radii[ib][-1]), 'ratio_Rmax': R15['value'],
                                         'ratio_Rmax_err_data': R15['err_data'], 'ratio_Rmax_err_sim': R15['err_sim'],
                                         'ratio_Rmax_err': R15['err'],
                                         'A_gls': A['A'], 'A_err_data': A['err_data'], 'A_err_sim': A['err_sim'],
                                         'A_err': A['err'], 'chi2_datacov': A['chi2'], 'dof': A['dof'],
                                         'pte_datacov': A['pte'], 'chi2_with_simcov': A['chi2_with_sim'],
                                         'pte_with_simcov': A['pte_with_sim'], 'hartlap': h, 'n_patch': npatch,
                                         'flag_gls_vs_sum': disagreement_flag(A, S, n_sigma, rel),
                                         'data_file': data['path'], 'sim_file': sim['path']})
    os.makedirs(out_dir, exist_ok=True)
    write_table(ap_rows, os.path.join(out_dir, 'per_aperture'), root, note=NOTE_AP)
    write_table(sum_rows, os.path.join(out_dir, 'summary'), root, note=NOTE_SUM.format(n_sigma=n_sigma, rel=rel))
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'missing.md'), root,
                               "# Skipped inputs\n\n" + ('\n'.join(f"- {m}" for m in missing) or 'none') + '\n')
    when = datetime.date.today()
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'README.md'), root,
                               README.format(config=cfg.get('_path'), date=when.isoformat(), samples=', '.join(samples),
                                             n_missing=len(missing)))
    if figures:
        copy_dir = None
        if cfg['output'].get('figure_copy_root'):
            copy_dir = os.path.join(cfg['output']['figure_copy_root'], when.strftime('%Y-%m'), when.strftime('%m-%d'))
        for s, ps in per_sample.items():
            if not ps['sims']:
                continue
            stem = os.path.join(out_dir, 'figures', f"planck_dust_sims_{s}")
            figure_sample(s, ps, cfg, stem, root)
            if copy_dir:
                os.makedirs(copy_dir, exist_ok=True)
                for ext in ('png', 'pdf'):
                    dst = os.path.join(copy_dir, os.path.basename(stem) + '.' + ext)
                    shutil.copyfile(f"{stem}.{ext}", dst + '.tmp')
                    os.replace(dst + '.tmp', dst)
    print(f"[planck_dust_sims] {len(sum_rows)} summary rows, {len(missing)} skipped inputs; outputs in {out_dir}")
    for m in missing:
        print(f"  skipped: {m}")
    return {'per_aperture': ap_rows, 'summary': sum_rows, 'missing': missing, 'out_dir': out_dir}


def figure_sample(s: str, ps: Dict, cfg: Dict, stem: str, root: str) -> None:
    """The data sources and the simulations' bootstrap bands against R, and data / sim of the reference source."""
    radii, k = ps['radii'], ARCMIN2_PER_SR
    fig, ax = plt.subplots(2, 1, figsize=(8, 9), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
    for j, (name, src) in enumerate(ps['sources'].items()):
        ax[0].errorbar(src['radii'] + 0.08 * j, src['y'] * k, yerr=np.sqrt(np.diag(src['C'])) * k, fmt='o', ms=4,
                       label=f"data: {name}", zorder=5)
    labs = sorted({lab for lab, _ in ps['sims']})
    colors = {lab: f"C{(i + 4) % 10}" for i, lab in enumerate(labs)}   # data sources use C0-C3
    styles = ['-', '--', ':', '-.']
    vars_ = sorted({v for _, v in ps['sims']})
    ref = cfg.get('figure_reference_source', 'six')
    for (lab, v), (ys, yb) in ps['sims'].items():
        ls = styles[vars_.index(v) % len(styles)]
        e = np.array([RS.std_finite(yb[:, i]) for i in range(len(radii))])
        ax[0].plot(radii, ys * k, ls, color=colors[lab], label=f"{lab} {v}")
        ax[0].fill_between(radii, (ys - e) * k, (ys + e) * k, color=colors[lab], alpha=0.12)
        if ref in ps['sources']:
            src = ps['sources'][ref]
            pos = source_positions(src['radii'], radii)
            pa = per_aperture(src['y'], src['C'], ys[pos], yb[:, pos])
            ax[1].errorbar(src['radii'] + 0.05 * labs.index(lab), pa['ratio'], yerr=np.hypot(pa['err_data'], pa['err_sim']),
                           fmt=ls, color=colors[lab], marker='o', ms=3, lw=0.8)
    ax[0].axhline(0, color='k', lw=0.5)
    ax[0].set(ylabel="CAP y [arcmin^2]", title=f"{s}: 5' beam, CAP R = {radii[0]:g}-{radii[-1]:g}'")
    ax[0].legend(fontsize=6, ncol=2)
    ax[1].axhline(1, color='k', lw=0.5)
    ax[1].set(xlabel="R [arcmin]", ylabel=f"data ({ref}) / sim")
    save_figure(fig, stem, root)


NOTE_AP = ("Per aperture (R = 5-15', 5' beam, CAP 'diskring', Compton-y x sr): data y (jackknife error), simulated y "
           "(halo-bootstrap error), ratio with its data error sqrt(C_ii) / y_sim and its simulation error (std of the "
           "ratio over the simulation resamples), kept separate.")
NOTE_SUM = ("Per data source x simulation x variant x aperture range: sum ratio sum(data) / sum(sim); the ratio at the "
            "largest aperture of the range (ratio_Rmax; 15' for both ranges, closest to a total Y); the GLS amplitude "
            "data = A x sim with the data covariance / Hartlap h(n_patch, n_bins). Errors: _err_data from the data "
            "covariance, _err_sim from the simulation bootstrap, _err in quadrature. chi2_datacov: shape with the data "
            "covariance (dof n_bins - 1); chi2_with_simcov: C_data / h + A^2 C_sim. flag_gls_vs_sum: the amplitude and "
            "the sum ratio differ by more than {n_sigma:g} sigma (errors in quadrature) or by more than {rel:.0%} of the "
            "sum ratio. calibrated: the lensing-fit verdict in the simulation sidecar ('' for the paper density). "
            "six: six-band y, covariance at fixed (beta, T_d); six_marg: the same y, Fisher-marginal covariance.")
README = """# The data's 5' CAP y against the simulations

Written by tsz_planck_dust_sims.py ({config}) on {date}; samples {samples}; {n_missing} skipped inputs (missing.md).

- per_aperture: data and simulated y per aperture with the ratio and its data and simulation errors.
- summary: sum ratio, ratio at 15', GLS amplitude (with chi2/dof, PTE and a flag where it and the sum ratio disagree).
- figures/: per sample, the data sources and the simulations' bootstrap bands against R, and data / sim.
Conventions: data errors from the jackknife covariance of the 5' CAP stack (no Hartlap factor in the sum and per-bin
errors, the factor h(n_patch, n_bins) in the GLS); simulation errors from its halo bootstrap; the two in quadrature.
The data's six-band y is the fit's 'six' variant (apertures 5-15'); its 7-15' range here reuses that fit, it is not the
separate 'six_r7' fit (not exported to cap5_data_*.npz). 'six_cmb' / 'six_cmb_marg' are the fit with an explicit CMB
term (a free blackbody amplitude per aperture), exported as y_sixband_cmb; which of six and six_cmb to quote is open.
Hartlap: the GLS applies h(n_patch = 200, n_bins) to every data covariance, including the Fisher-marginal one of
six_marg / six_cmb_marg; for that one it is a convention (the stored covariance carries no Hartlap factor and is not a
jackknife covariance itself, only built from one).
The GLS-vs-sum flag fires on most rows (314 of 448 at rel 0.2 in the first run): the data and simulated profiles differ
in shape (the shape chi2 is large), so the covariance-weighted amplitude leans on the inner apertures. The flag is
kept; the sum ratio and the R = 15' ratio are the numbers to quote.
"""


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--path2config', required=True)
    parser.add_argument('--samples', nargs='+', default=None)
    parser.add_argument('--no-figures', action='store_true')
    parser.add_argument('--dry-run', action='store_true', help='list the inputs and whether they exist')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_path'] = path
    run(cfg, args.samples, figures=not args.no_figures, dry_run=args.dry_run)


if __name__ == '__main__':
    main()
