"""
tsz_mass_tail_summary.py
The final comparison of the mass-tail test: can a simulated sample that still fits the lensing (and the data's tau)
have a y as low as the data's? The data's y and tau sums over R0 >= 2.875' against the sample variants of
SimulationStacker-tsz scripts/tsz/tail_test.py (read only: $TSZ/sims/tail/stacks/{target}/{sim}.npz and
$TSZ/sims/tail/summary/{tail_fits,tail_cluster_cut,tail_shares}.csv), each recalibrated on the lensing v2.1.

    python tsz_mass_tail_summary.py -p configs/tsz/mass_tail_summary.yaml [--samples ...] [--no-figures] [--dry-run]
    (from desi/spec_Y3/, rhliu_tSZ; login node)

Tables (csv + md via tsz_pilot_summary.write_table) in output.out_dir ($TSZ/mass_tail/summary/):

1. rows: per data sample x y map x simulation x variant x fit convention ('paper' density, 'lensfit' = the angular
   calibration, tail_fits 'primary'; 'lensfit_comoving' = 'comoving_matched'), the full sample: data over simulation of
   sum y and of sum tau (direct tau) with the data error (tSZ jackknife, kSZ bootstrap) and the simulation error (the
   tail stacks' halo bootstrap) separate and in quadrature (tsz_planck_dust_sims.sum_ratio), a low-S/N flag
   (tsz_mass_tail.low_snr), the simulated sums relative to 'base' at the same fit, and from tail_fits.csv the fitted
   density, chi2/dof, PTE, the verdict, the family flags (within_dchi2_1), the satellite fraction and the host-mass
   statistics. The fit names map as tail_test.fit_axis builds them: 'lensfit{sfx}' -> 'primary',
   'lensfit_comoving{sfx}' -> 'comoving_matched', 'lensfit_third{k}{sfx}' -> 'mstar-bin{k}of3', sfx = '_{sample}' on a
   target with two data samples (LRG_z34); a data sample reads only its own fits.
2. headline and headline_range: per sample and simulation (headline.sims) on headline.map at headline.fit, the
   listed variants, and the range of data/simulation y over every variant that passes three criteria (config):
   calibrated; within_dchi2_1 true in every family that lists it; |sum tau_data - sum tau_sim| <= the data's error on
   sum tau (tau_within: data; 'combined' adds the simulation error in quadrature).
3. thirds: for the samples with stellar-mass-bin lensing (thirds_samples), data third k over the simulated third k
   of the full sample calibrated on the full lensing ('lensfit', selection mstar-bin{k}of3) and over the simulated
   third k of the sample calibrated on third k's lensing ('lensfit_third{k}': the tail stacks keep that third in
   selection slot 0, 'full'; tail_test: "for third k the full-sample density n is swept and the profile of third k at
   each n is fitted to the data's third k"; the simulated thirds are thirds of the whole capped selection in the
   variant's mass proxy at one snapshot).
4. cluster_cut: the data's kept/all of y and tau (mass_tail/clusters/noclusters_summary.csv; both mean-velocity
   conventions) beside the simulations' (tail_cluster_cut.csv: 5' and 10', three M500c thresholds), with the
   fractions removed. The data stacks were already masked at ACT clusters (6' holes, and ThumbStack's drop of objects
   with masked pixels inside the outer aperture): the data's kept/all is the effect of a further cut.
5. shares: the half-signal host masses of y, tau and Delta Sigma (tail_shares.csv), unmasked and masked selections.

Missing inputs (simulation files, variants absent or empty, e.g. the mask variants before their job finishes, tail
fits without a row) are skipped and listed in missing.md. Figures: figures/mass_tail_summary_{sample}.png (+ pdf),
data/simulation of y and tau against variant, the consistent ones filled; copied to figure_copy_root/YYYY-MM/MM-DD/.
Provisional.
"""
import argparse
import copy
import csv
import datetime
import json
import os
import re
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
import tsz_mass_tail as M  # noqa: E402
import tsz_planck_dust_sims as PD  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402

THIRDS = M.THIRDS


##################################################################################
# inputs

def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


def target_samples(cfg: Dict, target: str) -> List[str]:
    return [s for s, t in cfg['sims']['sample_target'].items() if t == target]


def fit_key(stack_fit: str, sample: str, samples_of_target: Sequence[str]) -> Optional[str]:
    """The tail_fits 'fit' of a tail-stack fit for a data sample ('' for 'paper'; None if it is another sample's)."""
    sfx = '' if len(samples_of_target) == 1 else f'_{sample}'
    if stack_fit == 'paper':
        return ''
    if stack_fit == f'lensfit{sfx}':
        return 'primary'
    if stack_fit == f'lensfit_comoving{sfx}':
        return 'comoving_matched'
    m = re.fullmatch(rf'lensfit_third(\d){re.escape(sfx)}', stack_fit)
    return f'mstar-bin{m.group(1)}of3' if m else None


def short_fit(stack_fit: str, sample: str, samples_of_target: Sequence[str]) -> str:
    """'lensfit_LRG_z3' -> 'lensfit' for LRG_z3 (the name of the fit without the sample suffix)."""
    sfx = '' if len(samples_of_target) == 1 else f'_{sample}'
    return stack_fit[:-len(sfx)] if sfx and stack_fit.endswith(sfx) else stack_fit


def load_tail(path: str, radii: np.ndarray, ib: np.ndarray, r_min: float, notes: List[str]) -> Dict:
    """A tail stack: names, the arrays y, y_boot, tau, tau_boot, n_halo, density; radii checked against the data's;
    the stored sums (y_sum, tau_sum) checked against our own over the range bins (recorded).

    Raises:
        ValueError: If the radii differ.
    """
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k].copy() for k in ('R_arcmin', 'variants', 'fits', 'selections', 'y', 'y_boot', 'tau', 'tau_boot',
                                      'n_halo', 'density', 'y_sum', 'tau_sum', 'sum_mask_R0_min')}
    if not np.allclose(a['R_arcmin'], radii, rtol=1e-6, atol=0):
        raise ValueError(f"{path}: radii {a['R_arcmin']} differ from the data's {radii}")
    if not np.isclose(float(a['sum_mask_R0_min']), r_min):
        notes.append(f"{path}: its sums start at {float(a['sum_mask_R0_min'])}', the range at {r_min}': ours used")
    with np.errstate(invalid='ignore'):
        mine = a['y'][..., ib].sum(-1)
        ok = np.isfinite(mine) & np.isfinite(a['y_sum'])
        dev = float(np.max(np.abs(mine[ok] / a['y_sum'][ok] - 1))) if ok.any() else np.nan
    names = {k: [str(x) for x in a[k]] for k in ('variants', 'fits', 'selections')}
    return {'path': os.path.realpath(path), 'record': R.file_record(path), 'a': a, 'names': names,
            'sum_check_max_rel': dev}


def fit_rows(path: str) -> Dict[Tuple[str, str, str, str], Dict]:
    """tail_fits.csv keyed (sample, sim, variant, fit) with the family flags parsed."""
    out = {}
    for r in read_csv(path):
        fam = json.loads(r['within_dchi2_1']) if r.get('within_dchi2_1') else {}
        r = dict(r)
        r['_families'] = fam
        r['lens_flag_all'] = bool(fam) and all(v is True for v in fam.values())
        r['lens_flag_any'] = any(v is True for v in fam.values())
        out[(r['sample'], r['sim'], r['variant'], r['fit'])] = r
    return out


def fnum(x) -> Optional[float]:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def tau_within(Td: float, eTd: float, Ts: float, eTs: float, mode: str) -> bool:
    """|sum tau_data - sum tau_sim| within the data's error ('data') or the two in quadrature ('combined')."""
    e = eTd if mode == 'data' else float(np.hypot(eTd, eTs))
    return bool(np.isfinite(Ts) and abs(Td - Ts) <= e)


##################################################################################
# comparisons

def compare(yd, Cy, td, Ct, ys, yb, ts, tb) -> Dict:
    """Sum ratios of y and tau, the sums themselves and a low-S/N flag."""
    Sy, St = PD.sum_ratio(yd, Cy, ys, yb), PD.sum_ratio(td, Ct, ts, tb)
    Yd, Td = float(yd.sum()), float(td.sum())
    eYd, eTd = float(np.sqrt(max(np.sum(Cy), 0))), float(np.sqrt(max(np.sum(Ct), 0)))
    Ys, Ts = float(ys.sum()), float(ts.sum())
    eYs, eTs = RS.std_finite(yb.sum(1)), RS.std_finite(tb.sum(1))
    flag = M.low_snr({'data sum y': (Yd, eYd), 'data sum tau': (Td, eTd), 'simulation sum y': (Ys, eYs),
                      'simulation sum tau': (Ts, eTs)})
    return {'Sy': Sy, 'St': St, 'Yd': Yd, 'eYd': eYd, 'Td': Td, 'eTd': eTd, 'Ys': Ys, 'eYs': eYs, 'Ts': Ts,
            'eTs': eTs, 'flag': flag}


def sim_slice(t: Dict, v: str, fit: str, sel: str, ib: np.ndarray) -> Optional[Tuple]:
    """(y, y_boot, tau, tau_boot, n_halo, density) over the range bins, or None if absent or empty."""
    n = t['names']
    if v not in n['variants'] or fit not in n['fits'] or sel not in n['selections']:
        return None
    iv, jf, ks = n['variants'].index(v), n['fits'].index(fit), n['selections'].index(sel)
    a = t['a']
    nh = int(a['n_halo'][iv, jf, ks])
    ys, ts = a['y'][iv, jf, ks, ib], a['tau'][iv, jf, ks, ib]
    if nh <= 0 or not (np.all(np.isfinite(ys)) and np.all(np.isfinite(ts))):
        return None
    return (ys, a['y_boot'][iv, jf, ks][:, ib], ts, a['tau_boot'][iv, jf, ks][:, ib], nh,
            float(a['density'][iv, jf]))


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, dry_run: bool = False, figures: bool = True) -> Dict:
    """Every table of the module docstring."""
    dcfg, zv = RS.data_config(cfg)
    dcfg = copy.deepcopy(dcfg)
    dcfg['tsz']['maps'] = list(cfg['data']['maps'])
    samples = list(samples) if samples else list(dcfg['samples'])
    root_t = dcfg['tsz']['root']
    sc = cfg['sims']
    paths = {k: R.fmt(sc[k], tsz_root=root_t) for k in ('fits_csv', 'cluster_cut_csv', 'shares_csv')}
    if dry_run:
        for s in samples:
            t = sc['sample_target'][s]
            for lab in sc['labels'].get(t) or []:
                p = R.fmt(sc['stacks'], tsz_root=root_t, target=t, sim_label=lab)
                print(f"  {s} {lab}: {p} [{'exists' if os.path.exists(p) else 'missing'}]")
        for k, p in paths.items():
            print(f"  {k}: {p} [{'exists' if os.path.exists(p) else 'missing'}]")
        print(f"  would write under {cfg['output']['out_dir']}")
        return {'plan': True}
    missing: List[str] = []
    rg = next(g for g in dcfg['ranges'] if g['name'] == cfg['data']['range'])
    data, _ = RS.load_data(dcfg, samples, [None] + list(THIRDS), missing, ())
    fits = fit_rows(paths['fits_csv']) if os.path.exists(paths['fits_csv']) else {}
    if not fits:
        missing.append(f"tail fits {paths['fits_csv']} missing: no lensing columns or criteria")
    hc = cfg['headline']
    mode = hc.get('tau_within', 'data')
    rows, thirds, tails, inputs = [], [], {}, {}
    for s in samples:
        t = sc['sample_target'][s]
        sot = target_samples(cfg, t)
        for lab in sc['labels'].get(t) or []:
            p = R.fmt(sc['stacks'], tsz_root=root_t, target=t, sim_label=lab)
            if not os.path.exists(p):
                missing.append(f"{s}: {p} missing")
                continue
            radii = next((d['radii'] for (x, _, _), d in data.items() if x == s), None)
            if radii is None:
                missing.append(f"{s}: no data loaded")
                continue
            ib = RS.range_bins(radii, rg)
            if (t, lab) not in tails:
                tails[(t, lab)] = load_tail(p, radii, ib, rg['r_min'], missing)
                inputs[f"{t}/{lab}"] = {'record': tails[(t, lab)]['record'],
                                        'sum_check_max_rel': tails[(t, lab)]['sum_check_max_rel']}
            tl = tails[(t, lab)]
            own_fits = [f for f in tl['names']['fits'] if fit_key(f, s, sot) is not None]
            for m in cfg['data']['maps']:
                d = data.get((s, 'full', m))
                if d is None:
                    missing.append(f"{s}/full/{m}: data missing")
                    continue
                yd, Cy = d['y'][ib], d['Cy'][np.ix_(ib, ib)]
                td, Ct = d['tau'][ib], d['Ct'][np.ix_(ib, ib)]
                for fit in own_fits:
                    fk = fit_key(fit, s, sot)
                    if fk.startswith('mstar'):
                        continue
                    base = sim_slice(tl, 'base', fit, 'full', ib)
                    for v in tl['names']['variants']:
                        sl = sim_slice(tl, v, fit, 'full', ib)
                        if sl is None:
                            missing.append(f"{s} {lab}: {v}/{fit} absent or empty")
                            continue
                        ys, yb, ts, tb, nh, dens = sl
                        c = compare(yd, Cy, td, Ct, ys, yb, ts, tb)
                        fr = fits.get((s, lab, v, fk), {}) if fk else {}
                        if fk and not fr:
                            missing.append(f"{s} {lab}: no tail_fits row for {v}/{fk}")
                        tok = tau_within(c['Td'], c['eTd'], c['Ts'], c['eTs'], mode)
                        cal = fr.get('calibrated') == 'True'
                        row = {'sample': s, 'map': m, 'sim': lab, 'variant': v,
                               'fit': short_fit(fit, s, sot), 'n_halo': nh, 'density': dens,
                               'y_ratio': c['Sy']['value'], 'y_err_data': c['Sy']['err_data'],
                               'y_err_sim': c['Sy']['err_sim'], 'y_err': c['Sy']['err'],
                               'tau_ratio': c['St']['value'], 'tau_err_data': c['St']['err_data'],
                               'tau_err_sim': c['St']['err_sim'], 'tau_err': c['St']['err'],
                               'low_snr_flag': c['flag'],
                               'sim_y_over_base': c['Ys'] / float(base[0].sum()) if base else None,
                               'sim_tau_over_base': c['Ts'] / float(base[2].sum()) if base else None,
                               'tau_within': tok, 'calibrated': cal if fk else None,
                               'lens_flag_all': fr.get('lens_flag_all') if fr else None,
                               'lens_flag_any': fr.get('lens_flag_any') if fr else None,
                               'consistent': bool(cal and fr.get('lens_flag_all') and tok) if fk else False,
                               'within_dchi2_1': fr.get('within_dchi2_1', ''),
                               **{k: fnum(fr.get(k)) for k in ('n_best', 'n_lo', 'n_hi', 'chi2', 'dof', 'pte',
                                                               'sat_frac', 'fof_mean_log10', 'fof_log10_mean',
                                                               'fof_p90_log10', 'fof_p99_log10', 'm500c_mean_log10',
                                                               'm500c_log10_mean', 'm500c_p90_log10',
                                                               'm500c_p99_log10')},
                               'sim_file': tl['path']}
                        rows.append(row)
                # thirds: full-sample calibration against the third's own
                if s in cfg.get('thirds_samples', []):
                    thirds += third_rows(s, sot, m, lab, tl, data, ib, fits, missing)
    head, rng_rows = headline(rows, cfg)
    missing += [f"{h['sample']} {h['sim']}: headline variant {h['variant']} (fit {h['fit']}) absent from the tail stacks"
                for h in head if h['status'] == 'missing']
    cut = cluster_rows(cfg, paths['cluster_cut_csv'], missing, samples)
    shares = share_rows(paths['shares_csv'], missing)
    missing[:] = list(dict.fromkeys(missing))
    written = write_outputs(cfg, rows, head, rng_rows, thirds, cut, shares, missing, inputs, rg, paths)
    if figures:
        written += make_figures(cfg, rows, samples)
    print(f"[mass_tail_summary] {len(rows)} rows, {len(head)} headline rows, {len(thirds)} thirds rows; "
          f"{len(missing)} skipped inputs; wrote {len(written)} files under {cfg['output']['out_dir']}")
    return {'rows': rows, 'headline': head, 'headline_range': rng_rows, 'thirds': thirds, 'cluster_cut': cut,
            'shares': shares, 'missing': missing, 'written': written}


def third_rows(s, sot, m, lab, tl, data, ib, fits, missing) -> List[Dict]:
    out = []
    sfx = '' if len(sot) == 1 else f'_{s}'
    for k, sel in enumerate(THIRDS):
        d = data.get((s, sel, m))
        if d is None:
            missing.append(f"{s}/{sel}/{m}: data missing")
            continue
        yd, Cy = d['y'][ib], d['Cy'][np.ix_(ib, ib)]
        td, Ct = d['tau'][ib], d['Ct'][np.ix_(ib, ib)]
        for v in tl['names']['variants']:
            A = sim_slice(tl, v, f'lensfit{sfx}', sel, ib)                  # third k at the full-sample calibration
            B = sim_slice(tl, v, f'lensfit_third{k}{sfx}', 'full', ib)      # slot 0: third k, calibrated on it
            if A is None and B is None:
                continue
            row = {'sample': s, 'map': m, 'sim': lab, 'variant': v, 'third': sel}
            for tag, sl in (('fullcal', A), ('thirdcal', B)):
                if sl is None:
                    missing.append(f"{s} {lab}: {v} {tag} third {k} absent or empty")
                    continue
                ys, yb, ts, tb, nh, dens = sl
                c = compare(yd, Cy, td, Ct, ys, yb, ts, tb)
                row.update({f'y_ratio_{tag}': c['Sy']['value'], f'y_err_{tag}': c['Sy']['err'],
                            f'tau_ratio_{tag}': c['St']['value'], f'tau_err_{tag}': c['St']['err'],
                            f'n_halo_{tag}': nh, f'density_{tag}': dens, f'low_snr_{tag}': c['flag']})
            fr = fits.get((s, lab, v, sel), {})
            row.update({'n_best_third': fnum(fr.get('n_best')), 'chi2_third': fnum(fr.get('chi2')),
                        'dof_third': fnum(fr.get('dof')), 'calibrated_third': fr.get('calibrated')})
            out.append(row)
    return out


def headline(rows: List[Dict], cfg: Dict) -> Tuple[List[Dict], List[Dict]]:
    """The listed variants per sample and simulation on headline.map and headline.fit, and the range of data/simulation
    y over the consistent variants (all variants, not only the listed ones)."""
    hc = cfg['headline']
    by = {(r['sample'], r['map'], r['sim'], r['variant'], r['fit']): r for r in rows}
    sims = sorted({(r['sample'], r['sim']) for r in rows
                   if any(r['sim'].startswith(p + '_') for p in hc['sims'])},
                  key=lambda x: (x[0], [i for i, p in enumerate(hc['sims']) if x[1].startswith(p + '_')][0]))
    head, rng = [], []
    for s, lab in sims:
        for v in hc['variants']:
            r = by.get((s, hc['map'], lab, v, hc['fit']))
            r2 = by.get((s, hc.get('also_map'), lab, v, hc['fit'])) if hc.get('also_map') else None
            head.append({'sample': s, 'sim': lab, 'variant': v, 'fit': hc['fit'], 'map': hc['map'],
                         'y_ratio': r['y_ratio'] if r else None, 'y_err': r['y_err'] if r else None,
                         'tau_ratio': r['tau_ratio'] if r else None, 'tau_err': r['tau_err'] if r else None,
                         f"y_ratio {hc.get('also_map')}": r2['y_ratio'] if r2 else None,
                         'calibrated': r['calibrated'] if r else None, 'lens_flag_all': r['lens_flag_all'] if r else None,
                         'tau_within': r['tau_within'] if r else None, 'consistent': r['consistent'] if r else None,
                         'n_best': r['n_best'] if r else None, 'sat_frac': r['sat_frac'] if r else None,
                         'status': '' if r else 'missing'})
        ok = [r for (x, m, l2, v, f), r in by.items() if x == s and m == hc['map'] and l2 == lab and f == hc['fit']
              and r['consistent']]
        ys = [r['y_ratio'] for r in ok]
        # the lensing criteria alone (calibrated and the family flag), without the tau criterion
        okl = [r for (x, m, l2, v, f), r in by.items() if x == s and m == hc['map'] and l2 == lab and f == hc['fit']
               and r['calibrated'] and r['lens_flag_all']]
        yl = [r['y_ratio'] for r in okl]
        rng.append({'sample': s, 'sim': lab, 'map': hc['map'], 'fit': hc['fit'], 'n_consistent': len(ok),
                    'y_ratio_min': min(ys) if ys else None, 'y_ratio_max': max(ys) if ys else None,
                    'consistent_variants': ' '.join(r['variant'] for r in ok),
                    'n_lensing_only': len(okl), 'y_ratio_min_lensing_only': min(yl) if yl else None,
                    'y_ratio_max_lensing_only': max(yl) if yl else None,
                    'tau_ratio_range_lensing_only': (f"{min(r['tau_ratio'] for r in okl):.3g}-"
                                                     f"{max(r['tau_ratio'] for r in okl):.3g}") if okl else '',
                    'lensing_only_variants': ' '.join(r['variant'] for r in okl),
                    'variants_compared': ' '.join(sorted(v for (x, m, l2, v, f) in by if x == s and m == hc['map']
                                                         and l2 == lab and f == hc['fit']))})
    return head, rng


def cluster_rows(cfg: Dict, sim_path: str, missing: List[str], samples: Sequence[str]) -> List[Dict]:
    out = []
    dp = cfg['data'].get('clusters_summary')
    if dp and os.path.exists(dp):
        for r in read_csv(dp):
            if r['sample'] not in samples:
                continue
            yk = next((k for k in r if k.startswith('y_kept_over_all')), None)
            mr = re.search(r'-r(\d+(?:\.\d+)?)', r['selection'])
            out.append({'side': 'data (already masked at ACT clusters)', 'sample': r['sample'],
                        'selection': r['selection'], 'radius_arcmin': float(mr.group(1)) if mr else None,
                        'm500c_min_msun': 'the DR5 catalogue' + (' within dz 0.1' if 'dz' in r['selection'] else ''),
                        'fraction_removed': fnum(r['fraction_removed_data']),
                        'y_kept_over_all': fnum(r[yk]) if yk else None, 'y_err': fnum(r.get('y_err')),
                        'y_map': yk[len('y_kept_over_all'):].strip(' ()') if yk else '',
                        'tau_kept_over_all_catalogue_mean': fnum(r.get('tau_kept_over_all (catalogue_mean)')),
                        'tau_err_catalogue_mean': fnum(r.get('tau_err (catalogue_mean)')),
                        'tau_kept_over_all_subset_mean': fnum(r.get('tau_kept_over_all (subset_mean)')),
                        'tau_err_subset_mean': fnum(r.get('tau_err (subset_mean)'))})
    else:
        missing.append(f"data cluster summary {dp} missing")
    if os.path.exists(sim_path):
        tg = {t: [s for s, x in cfg['sims']['sample_target'].items() if x == t and s in samples]
              for t in set(cfg['sims']['sample_target'].values())}
        for r in read_csv(sim_path):
            if not tg.get(r['target']):
                continue
            out.append({'side': 'simulation (one box depth)', 'sample': ' '.join(tg[r['target']]), 'sim': r['sim'],
                        'selection': r['selection'], 'radius_arcmin': fnum(r['radius_arcmin']),
                        'm500c_min_msun': fnum(r['m500c_min_msun']),
                        'fraction_removed': 1 - fnum(r['kept_fraction']) if fnum(r['kept_fraction']) is not None
                        else None,
                        'y_kept_over_all': fnum(r['y_ratio']), 'y_err': fnum(r['y_ratio_boot_std']),
                        'tau_kept_over_all': fnum(r['tau_ratio']), 'tau_err': fnum(r['tau_ratio_boot_std'])})
    else:
        missing.append(f"simulated cluster cut {sim_path} missing")
    return out


def share_rows(path: str, missing: List[str]) -> List[Dict]:
    if not os.path.exists(path):
        missing.append(f"shares {path} missing")
        return []
    piv: Dict[Tuple, Dict] = {}
    for r in read_csv(path):
        k = (r['target'], r['sim'], r['selection'], r['mass'])
        piv.setdefault(k, {'target': k[0], 'sim': k[1], 'selection': k[2], 'mass': k[3]})[
            f"log10_m_half_{r['signal']}"] = fnum(r['log10_m_half'])
    return list(piv.values())


##################################################################################
# outputs

def write_outputs(cfg, rows, head, rng_rows, thirds, cut, shares, missing, inputs, rg, paths) -> List[str]:
    root = cfg['output']['out_dir']
    os.makedirs(root, exist_ok=True)
    hc = cfg['headline']
    crit = (f"consistent = calibrated (tail_fits, fit {hc['fit']}) and within_dchi2_1 true in every family that lists "
            f"the variant and |sum tau_data - sum tau_sim| <= the {'data' if hc.get('tau_within', 'data') == 'data' else 'combined'} "
            "error on sum tau.")
    written = []
    for name, rws, note in (
            ('rows', rows, ROWS_NOTE.format(r_min=rg['r_min']) + ' ' + crit),
            ('headline', head, f"Headline: {hc['map']} (beside it {hc.get('also_map')}), fit {hc['fit']}. " + crit),
            ('headline_range', rng_rows, 'Range of data/simulation y over the consistent variants; *_lensing_only: over the variants passing the two lensing criteria without the tau one (for LRG bin 2 the tau sum is unreliable: its kSZ profile falls to zero beyond about 4 arcmin, docs/tsz_amplitude_checks.md section 4). ' + crit),
            ('thirds', thirds, THIRDS_NOTE), ('cluster_cut', cut, CUT_NOTE), ('shares', shares, SHARES_NOTE)):
        if rws:
            write_table(rws, os.path.join(root, name), root, note=note)
            written += [os.path.join(root, f'{name}.{e}') for e in ('csv', 'md')]
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Skipped or missing inputs\n\n' + (''.join(f'- {m}\n' for m in missing) or 'None.\n'))
    R.write_text(os.path.join(root, 'README.md'), root, README.format(date=datetime.date.today().isoformat(),
                                                                     crit=crit, n=len(rows)))
    side = {'config': {k: v for k, v in cfg.items() if k != '_config_path'}, 'tail_stacks': inputs,
            'tables': {k: R.file_record(p) for k, p in paths.items() if os.path.exists(p)},
            'git_commit': R._git_commit(), 'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return written + [os.path.join(root, x) for x in ('missing.md', 'README.md', 'run.json')]


def make_figures(cfg: Dict, rows: List[Dict], samples: Sequence[str]) -> List[str]:
    from matplotlib.lines import Line2D
    hc = cfg['headline']
    root = cfg['output']['out_dir']
    copy_dir = RS.figure_copy_dir(cfg['output'])
    written = []
    for s in samples:
        rs = [r for r in rows if r['sample'] == s and r['map'] == hc['map'] and r['fit'] == hc['fit']]
        if not rs:
            continue
        vs = [v for v in hc['variants'] if any(r['variant'] == v for r in rs)]
        vs += sorted({r['variant'] for r in rs} - set(vs))
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={'width_ratios': [1, 1, 0.35]})
        handles = []
        for j, p in enumerate(hc['sims']):
            pts = [r for r in rs if r['sim'].startswith(p + '_')]
            if not pts:
                continue
            for ax, q in zip(axes[:2], ('y', 'tau')):
                for r in pts:
                    x = vs.index(r['variant']) + 0.12 * (j - 1)
                    ax.errorbar([x], [r[f'{q}_ratio']], yerr=[r[f'{q}_err']], color=f'C{j}', marker='o', ms=5,
                                mfc=f'C{j}' if r['consistent'] else 'none', capsize=2, lw=1)
            handles.append(Line2D([], [], color=f'C{j}', marker='o', ls='none', label=pts[0]['sim']))
        handles += [Line2D([], [], color='0.4', marker='o', ls='none', label='consistent (filled)'),
                    Line2D([], [], color='0.4', marker='o', mfc='none', ls='none', label='not consistent')]
        for ax, q in zip(axes[:2], ('y', r'\tau')):
            ax.axhline(1, color='k', lw=0.5)
            ax.set_xticks(range(len(vs)))
            ax.set_xticklabels(vs, rotation=60, fontsize=7, ha='right')
            ax.set_ylabel(rf'data / simulation, $\sum {q}$')
        axes[2].set_axis_off()
        axes[2].legend(handles=handles, loc='center', fontsize=7, frameon=False)
        fig.suptitle(f"{s}: data over simulation by sample variant, fit {hc['fit']}, {hc['map']}, R0 >= 2.875', v2 "
                     "filter (DSigma_lensing), direct tau; consistent = lensing fit and tau within 1 sigma; provisional",
                     fontsize=9)
        fig.tight_layout()
        written += R.save_figure(fig, os.path.join(root, 'figures', f'mass_tail_summary_{s}'), root, copy_dir)
    return written


ROWS_NOTE = (
    "Full samples, R0 >= {r_min}': data over simulation of sum y and sum tau (direct tau), the data error (tSZ "
    "jackknife, kSZ bootstrap) and the simulation error (halo bootstrap of the tail stacks) separate and in quadrature; "
    "low_snr_flag: an input with |x|/sigma < 3. sim_*_over_base: the simulated sums over the 'base' variant's at the "
    "same fit. From tail_fits.csv: n_best (h^3 cMpc^-3), chi2/dof, PTE, calibrated, within_dchi2_1 per family "
    "(lens_flag_all: true in every family listing the variant), the satellite fraction and host-mass statistics. "
    "fit: paper (no calibration), lensfit (angular, 'primary'), lensfit_comoving ('comoving_matched').")
THIRDS_NOTE = (
    "Data third k over the simulated third k: *_fullcal = of the sample calibrated on the full lensing ('lensfit', "
    "selection mstar-bin{k}of3), *_thirdcal = of the sample calibrated on third k's lensing ('lensfit_third{k}', the "
    "tail stacks' slot 0). The simulated thirds are thirds of the whole capped selection in the variant's mass proxy "
    "at one snapshot; the data thirds are thirds of the objects with a stellar mass at their own redshifts.")
CUT_NOTE = (
    "Kept over all after removing galaxies near clusters. Data (mass_tail/clusters/noclusters_summary.csv): the stacks "
    "were ALREADY masked at ACT clusters (6' holes, ThumbStack's drop of objects with masked pixels in the outer "
    "aperture), so this is a further cut; both mean-velocity conventions of tau, neither preferred. Simulation "
    "(tail_cluster_cut.csv): galaxies within R of a host with M500c above the threshold (physical Msun), within one box "
    "depth along the line of sight, applied to an unmasked sample.")
SHARES_NOTE = (
    "Half-signal host mass: log10 of the host mass (fof: FoF GroupMass, m500c) below which half of the stacked y, tau or "
    "Delta Sigma (ds) comes (tail_shares.csv); selection paper/lensfit unmasked, mask_* masked.")
README = """# Mass-tail test: final comparison

Written by tsz_mass_tail_summary.py on {date}. Provisional. The v2 filter (DSigma_lensing), R0 >= 2.875', direct tau.

Tables: rows ({n} rows), headline, headline_range, thirds, cluster_cut, shares (csv + md); missing.md; run.json.

Conventions (stated, not settled): {crit} The headline uses the fiducial y map at the 1.6' beam (the simulations'
beam); the tapered maps (cb1.6-t8400-11400, effective FWHM 1.88') are in every table and beside the headline. The
'lensfit' fit is the angular calibration; 'lensfit_comoving' and 'paper' are in rows. The simulation tau is the direct
stack (the tail stacks carry no data-like tau; docs/tsz_ksz_velocity_results.md found data-like/direct 1.02-1.13).

Caveats: the data stacks were already masked at ACT clusters; the simulated 'mask*' variants model that mask before
the lensing calibration, with holes only at clusters in the sample's redshift range. TNG300-1 gets 0-4 masked
clusters: its mask variants are not informative. The cluster cut in the simulations reaches one box depth. Missing
inputs (e.g. the BGS mask variants before their job finishes) are listed in missing.md.
"""


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description='The final comparison of the mass-tail test')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--no-figures', action='store_true')
    p.add_argument('--out-dir', default=None)
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    if a.out_dir:
        cfg['output'].update(out_dir=os.path.realpath(a.out_dir), figure_copy_dir=None)
    run(cfg, samples=a.samples, dry_run=a.dry_run, figures=not a.no_figures)


if __name__ == '__main__':
    main()
