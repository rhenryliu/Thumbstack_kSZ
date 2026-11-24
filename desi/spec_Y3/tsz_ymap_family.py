"""
tsz_ymap_family.py
The y deficit on every NILC y map of Phase 1, the moment-deprojected ones included: the stacked y of the v2 filter
(DSigma_lensing) summed over R0 >= 2.875', each map against the fiducial and the CIB-deprojected (beta 1.6, 24 K) map,
and data over simulation for the lensing-calibrated simulated samples (FLAMINGO L1_m9, fgas-8sigma, Jet fgas-4sigma, and
TNG300-1: four simulations).

    python tsz_ymap_family.py -p configs/tsz/ymap_family.yaml [--samples LRG_z1 ...] [--no-figures]
    (from desi/spec_Y3/, rhliu_tSZ; login node, seconds)

Data (read only): the Phase 1 stacks, data minus random-s1 (stacks/phase1_{sample}_DSigma_lensing/), nine NILC y maps at
their native 1.6' Gaussian beam; for the two maps that also have the larger random set (nilc-fid and nilc-cib_b1.6_T24.0)
also data minus random-s1+s2 (stacks/more_randoms_{sample}_DSigma_lensing/, the native maps, not the tapered copies).
Sums are plain sums over the bins R0 >= r_min; the error of a sum is sqrt(1^T C 1) with C the jackknife covariance block
of the bins (cov_jk, 100 patches; no Hartlap factor, as the mass-tail tables), and the error of a ratio of two maps'
sums is propagated linearly through their joint covariance block (cross-covariance included, not quadrature).

Simulations (read only): the tail stacks of SimulationStacker-tsz scripts/tsz/tail_test.py ($TSZ/sims/tail/stacks/
{target}/{sim}.npz, the y maps of the simulations at a 1.6' Gaussian beam), variant 'base', selection 'full', the
lensing-calibrated density ('lensfit', the fit named lensfit_{sample} on a two-sample target) and the paper density
('paper'); the calibration flag from tail_fits.csv (fit 'primary'). data over simulation = sum(data) / sum(sim) with the
data error (covariance) and the simulation error (std over the simulation's halo bootstrap) separate and in quadrature
(tsz_planck_dust_sims.sum_ratio, as tsz_mass_tail_summary.py).

Reproduction check (enforced; the run stops on a mismatch or on a row missing from the reference): for every sample,
simulation and fit, the ratios of the two maps with the larger random set reproduce $TSZ/mass_tail/summary/rows.csv
(variant base) to rel_tol, and the published
LRG bin 1 number on the fiducial map against L1_m9 (headline: 0.38) is reproduced to its quoted precision.

Stellar-mass thirds: only when the Phase 1 selection stacks hold the thirds for all nine maps (config thirds.stack);
they hold three NILC maps, so the thirds are skipped and the README says so.

Outputs in output.out_dir ($TSZ/ymap_family/): ymap_family (one row per sample, map and random set: sum, ratios to the
fiducial and the CIB-deprojected maps, data over simulation for each simulation at the calibrated density), sims (long:
every simulation and fit), headline (data over L1_m9 per map and sample), reproduce, README.md; figures/
ymap_family_{sample}.png (+ pdf), copied to figure_copy_root/YYYY-MM/MM-DD/. Provisional.
"""
import argparse
import csv
import datetime
import json
import os
import shutil
import sys
from typing import Dict, List, Optional, Sequence

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_planck_dust_sims as PD  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_pilot_summary import save_figure, write_table  # noqa: E402


def fmt(template: str, **kw) -> str:
    return template.format(**kw)


def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


##################################################################################
# data

def load_stack(path: str, maps: Sequence[str], r_min: float, cov_key: str = 'cov_jk') -> Dict:
    """Profiles of the listed maps over the bins R0 >= r_min and their joint covariance block (map-major).

    Raises:
        FileNotFoundError, ValueError: A missing file, a missing map, or no patch count in the metadata.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    with np.load(path, allow_pickle=False) as f:
        tags = [str(t) for t in f['map_tags']]
        radii = f['RApArcmin'].astype(float)
        meta = json.loads(str(f['meta']))
        miss = [m for m in maps if m not in tags]
        if miss:
            raise ValueError(f"{path}: maps {miss} missing")
        if 'filterType' in f.files and str(f['filterType']) != 'DSigma_lensing':
            raise ValueError(f"{path}: filterType {f['filterType']}, DSigma_lensing expected")
        n = len(radii)
        ib = np.flatnonzero(radii >= r_min - 1e-6)
        idx = np.concatenate([tags.index(m) * n + ib for m in maps])
        prof = np.stack([f['profile'][tags.index(m)][ib] for m in maps])
        cov = f[cov_key][np.ix_(idx, idx)].copy()
    n_patch = meta.get('n_patch')
    if n_patch is None:
        raise ValueError(f"{path}: no n_patch in the metadata")
    st = os.stat(path)
    return {'maps': list(maps), 'radii': radii[ib], 'ib': ib, 'profile': prof, 'cov': cov, 'n_patch': int(n_patch),
            'path': os.path.realpath(path), 'size': st.st_size, 'mtime': st.st_mtime}


def map_sum(st: Dict, m: str):
    """Plain sum of a map's profile over the bins, its error sqrt(1^T C 1) from the covariance block."""
    k, nb = st['maps'].index(m), len(st['radii'])
    C = st['cov'][k * nb:(k + 1) * nb, k * nb:(k + 1) * nb]
    return float(st['profile'][k].sum()), float(np.sqrt(np.ones(nb) @ C @ np.ones(nb)))


def sum_ratio_maps(st: Dict, m: str, ref: str):
    """sum(m) / sum(ref) with its error through the joint covariance of the two maps (linear propagation)."""
    nb = len(st['radii'])
    km, kr = st['maps'].index(m), st['maps'].index(ref)
    Sm, Sr = float(st['profile'][km].sum()), float(st['profile'][kr].sum())
    r = Sm / Sr
    if m == ref:
        return 1., 0.
    idx = np.concatenate([np.arange(km * nb, (km + 1) * nb), np.arange(kr * nb, (kr + 1) * nb)])
    C = st['cov'][np.ix_(idx, idx)]
    g = np.concatenate([np.ones(nb), -r * np.ones(nb)]) / Sr
    return r, float(np.sqrt(max(g @ C @ g, 0.)))


##################################################################################
# simulations

def load_tail(path: str, radii_ib: np.ndarray, ib: np.ndarray, r_min: float) -> Dict:
    """A tail stack (variants x fits x selections x bins): y and its bootstrap over the bins ib; the radii and the
    stored sums' range are checked.

    Raises:
        ValueError: If the radii or the sums' range differ from the data's.
    """
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k].copy() for k in ('R_arcmin', 'variants', 'fits', 'selections', 'y', 'y_boot', 'n_halo',
                                      'density', 'y_sum', 'sum_mask_R0_min', 'beam')}
    if not np.allclose(a['R_arcmin'][ib], radii_ib, rtol=1e-6, atol=0):
        raise ValueError(f"{path}: radii {a['R_arcmin'][ib]} differ from the data's {radii_ib}")
    if not np.isclose(float(a['sum_mask_R0_min']), r_min):
        raise ValueError(f"{path}: its sums start at {float(a['sum_mask_R0_min'])}', ours at {r_min}'")
    names = {k: [str(x) for x in a[k]] for k in ('variants', 'fits', 'selections')}
    st = os.stat(path)
    return {'a': a, 'names': names, 'beam': str(a['beam']), 'path': os.path.realpath(path), 'size': st.st_size,
            'mtime': st.st_mtime}


def sim_slice(t: Dict, variant: str, fit: str, sel: str, ib: np.ndarray):
    """(y, y_boot, n_halo, density) of one variant / fit / selection over the bins ib, or None if absent or empty."""
    n = t['names']
    if variant not in n['variants'] or fit not in n['fits'] or sel not in n['selections']:
        return None
    iv, jf, ks = n['variants'].index(variant), n['fits'].index(fit), n['selections'].index(sel)
    a = t['a']
    nh = int(a['n_halo'][iv, jf, ks])
    ys = a['y'][iv, jf, ks, ib]
    if nh <= 0 or not np.all(np.isfinite(ys)):
        return None
    return ys, a['y_boot'][iv, jf, ks][:, ib], nh, float(a['density'][iv, jf])


def fit_name(t: Dict, fit: str, sample: str) -> Optional[str]:
    """The stack's name of a fit for a sample: '{fit}_{sample}' on a two-sample target, else fit; None if absent."""
    for f in (f"{fit}_{sample}", fit):
        if f in t['names']['fits']:
            return f
    return None


def sim_ratio(st: Dict, m: str, t: Dict, fit: str, cfg_s: Dict, sample: str) -> Optional[Dict]:
    """data over simulation of the sum of map m (tsz_planck_dust_sims.sum_ratio), or None if the slice is absent."""
    fn = fit_name(t, fit, sample)
    if fn is None:
        return None
    sl = sim_slice(t, cfg_s.get('variant', 'base'), fn, cfg_s.get('selection', 'full'), st['ib'])
    if sl is None:
        return None
    ys, yb, nh, dens = sl
    k, nb = st['maps'].index(m), len(st['radii'])
    C = st['cov'][k * nb:(k + 1) * nb, k * nb:(k + 1) * nb]
    r = PD.sum_ratio(st['profile'][k], C, ys, yb)
    return {'fit_name': fn, 'n_halo': nh, 'density': dens, 'sim_sum': float(ys.sum()), 'value': r['value'],
            'err_data': r['err_data'], 'err_sim': r['err_sim'], 'err': r['err']}


##################################################################################
# run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, figures: bool = True) -> Dict:
    root = cfg['output']['root']
    tsz_root = cfg['paths']['tsz_root']
    out_dir = fmt(cfg['output']['out_dir'], tsz_root=tsz_root)
    check_inside(os.path.join(out_dir, 'x'), root)
    dc, sc, ck = cfg['data'], cfg['sims'], cfg['check']
    r_min = float(dc['r_min'])
    fid, cib = dc['fiducial'], dc['cib_reference']
    names = list(samples) if samples else list(cfg['samples'])
    fits_csv = fmt(sc['fits_csv'], tsz_root=tsz_root)
    calib = {(r['sample'], r['sim'], r['variant'], r['fit']): r.get('calibrated') == 'True' for r in read_csv(fits_csv)}
    rows, sim_rows, inputs = [], [], {}
    sets = {}
    for s in names:
        spec = cfg['samples'][s]
        sets[s] = {'random-s1': load_stack(fmt(dc['phase1'], tsz_root=tsz_root, sample=s, cat=spec['cat']),
                                           dc['maps'], r_min, dc.get('cov', 'cov_jk')),
                   'random-s1+s2': load_stack(fmt(dc['more_randoms'], tsz_root=tsz_root, sample=s, cat=spec['cat']),
                                              dc['more_randoms_maps'], r_min, dc.get('cov', 'cov_jk'))}
        for k, st in sets[s].items():
            inputs[f"{s}/{k}"] = {'path': st['path'], 'size': st['size'], 'mtime': st['mtime'], 'n_patch': st['n_patch']}
        tails = {}
        for lab in sc['labels'][spec['target']]:
            p = fmt(sc['stacks'], tsz_root=tsz_root, target=spec['target'], sim_label=lab)
            st0 = sets[s]['random-s1']
            tails[lab] = load_tail(p, st0['radii'], st0['ib'], r_min)
            inputs[f"{spec['target']}/{lab}"] = {'path': tails[lab]['path'], 'size': tails[lab]['size'],
                                                 'mtime': tails[lab]['mtime'], 'beam': tails[lab]['beam']}
        for rs, st in sets[s].items():
            for m in st['maps']:
                S, eS = map_sum(st, m)
                rf, erf = sum_ratio_maps(st, m, fid)
                rc, erc = sum_ratio_maps(st, m, cib)
                row = {'sample': s, 'map': m, 'random': rs, 'beam_arcmin': dc['beam_arcmin'], 'sum_y': S,
                       'sum_y_err': eS, 'snr': S / eS, 'over_fiducial': rf, 'over_fiducial_err': erf,
                       'over_cib24': rc, 'over_cib24_err': erc}
                for lab, t in tails.items():
                    for fit in sc['fits']:
                        r = sim_ratio(st, m, t, fit, sc, s)
                        cal = calib.get((s, lab, sc.get('variant', 'base'), 'primary')) if fit == 'lensfit' else None
                        sim_rows.append({'sample': s, 'map': m, 'random': rs, 'sim': lab, 'fit': fit,
                                         'fit_name': r['fit_name'] if r else None, 'calibrated': cal,
                                         'n_halo': r['n_halo'] if r else None, 'density': r['density'] if r else None,
                                         'sum_y_data': S, 'sum_y_sim': r['sim_sum'] if r else None,
                                         'data_over_sim': r['value'] if r else None,
                                         'err_data': r['err_data'] if r else None, 'err_sim': r['err_sim'] if r else None,
                                         'err': r['err'] if r else None, 'sim_beam': t['beam'],
                                         'status': '' if r else 'absent or empty'})
                        if fit == sc['primary_fit'] and r:
                            short = lab.rsplit('_', 1)[0]
                            row[f'{short}'] = r['value']
                            row[f'{short}_err'] = r['err']
                            row[f'{short}_err_data'] = r['err_data']
                            if cal is not None:
                                row[f'{short}_calibrated'] = cal
                rows.append(row)
    rep = reproduce(sim_rows, ck, tsz_root, names)
    head = headline(rows, cfg, names)
    write_outputs(cfg, out_dir, root, rows, sim_rows, head, rep, inputs, names)
    if figures:
        make_figures(cfg, out_dir, root, sim_rows, names)
    return {'rows': rows, 'sims': sim_rows, 'headline': head, 'reproduce': rep}


def reproduce(sim_rows: List[Dict], ck: Dict, tsz_root: str, names: Sequence[str]) -> List[Dict]:
    """The enforced reproduction of the mass-tail tables (module docstring).

    Raises:
        ValueError: On any mismatch, on a published value not reproduced, or if nothing could be compared.
    """
    ref = {}
    for r in read_csv(fmt(ck['rows_csv'], tsz_root=tsz_root)):
        if r['variant'] == ck.get('variant', 'base'):
            ref[(r['sample'], r['map'], r['sim'], r['fit'])] = float(r['y_ratio'])
    out, bad, missing = [], [], []
    for r in sim_rows:
        if r['random'] != ck['random'] or r['data_over_sim'] is None:
            continue
        key = (r['sample'], r['map'], r['sim'], r['fit'])
        if key not in ref:
            missing.append(key)
            continue
        dev = abs(r['data_over_sim'] / ref[key] - 1.)
        ok = dev <= float(ck['rel_tol'])
        out.append({'sample': r['sample'], 'map': r['map'], 'sim': r['sim'], 'fit': r['fit'],
                    'this_run': r['data_over_sim'], 'mass_tail_rows_csv': ref[key], 'rel_dev': dev, 'ok': ok})
        if not ok:
            bad.append(key)
    if missing:
        raise ValueError(f"reproduction check: {len(missing)} expected rows missing from the reference: {missing}")
    if not out:
        raise ValueError("reproduction check: no row could be compared with the mass-tail table")
    if bad:
        raise ValueError(f"reproduction check failed for {bad}")
    for p in ck.get('published', []):
        if p['sample'] not in names:
            continue
        hit = [r for r in out if (r['sample'], r['map'], r['sim'], r['fit']) == (p['sample'], p['map'], p['sim'], p['fit'])]
        if not hit or abs(hit[0]['this_run'] - float(p['value'])) > float(p['tol']):
            raise ValueError(f"published value {p} not reproduced: {hit}")
        out.append({'sample': p['sample'], 'map': p['map'], 'sim': p['sim'], 'fit': p['fit'],
                    'this_run': hit[0]['this_run'], 'published': float(p['value']), 'published_in': p['source'],
                    'rel_dev': abs(hit[0]['this_run'] / float(p['value']) - 1.), 'ok': True})
    print(f"[ymap_family] reproduction: {len(out)} comparisons, all within tolerance")
    return out


def headline(rows: List[Dict], cfg: Dict, names: Sequence[str]) -> List[Dict]:
    """Per map and random set: data over the headline simulation and the ratio to the fiducial map, per sample."""
    sim = cfg['sims']['headline']
    out = []
    keys = list(dict.fromkeys((r['map'], r['random']) for r in rows))
    for m, rs in keys:
        row = {'map': m, 'random': rs}
        for s in names:
            r = next((x for x in rows if (x['sample'], x['map'], x['random']) == (s, m, rs)), None)
            if r is None:
                continue
            v, e = r.get(sim), r.get(f'{sim}_err')
            row[f'{s} data/{sim}'] = f"{v:.3f} ± {e:.3f}" if v is not None else ''
            row[f'{s} over fiducial'] = f"{r['over_fiducial']:.3f} ± {r['over_fiducial_err']:.3f}"
        out.append(row)
    return out


def write_outputs(cfg, out_dir, root, rows, sim_rows, head, rep, inputs, names) -> None:
    dc, sc = cfg['data'], cfg['sims']
    write_table(rows, os.path.join(out_dir, 'ymap_family'), root, note=(
        f"The v2 filter (DSigma_lensing), the stacked y summed over R0 >= {dc['r_min']}' (plain sum; error sqrt(1^T C 1) "
        "from the jackknife covariance block, 100 patches, no Hartlap); over_fiducial / over_cib24: the ratio to the sum "
        f"of {dc['fiducial']} / {dc['cib_reference']} on the same random set, error through the two maps' joint "
        "covariance; per simulation (columns named by the simulation, at the lensing-calibrated density "
        f"'{sc['primary_fit']}'): data over simulation of the sums, error with the data and the simulation bootstrap in "
        "quadrature (_err_data: data alone), _calibrated: the lensing fit is calibrated (tail_fits.csv). All nine y maps "
        "at the native 1.6' Gaussian beam; the simulations at 1.6'. random: the random set subtracted."))
    write_table(sim_rows, os.path.join(out_dir, 'sims'), root, note=(
        "Every map, random set, simulation and fit (lensfit: the lensing-calibrated density; paper: the paper density): "
        "data over simulation of the sums over R0 >= r_min (tsz_planck_dust_sims.sum_ratio), the sums themselves, the "
        "number of haloes and density of the simulated sample, the calibration flag of the lensing fit."))
    write_table(head, os.path.join(out_dir, 'headline'), root, note=(
        f"Data over {sc['headline']} (lensing-calibrated; total error) and the ratio to {dc['fiducial']}, sum over R0 >= "
        f"{dc['r_min']}', per y map and random set. LRG_z4: the lensing fit is not calibrated (tail_fits.csv; see the "
        "_calibrated columns of ymap_family)."))
    write_table(rep, os.path.join(out_dir, 'reproduce'), root, note=(
        "Reproduction check (enforced): this run against $TSZ/mass_tail/summary/rows.csv (variant base) for the maps "
        "with the larger random set, and the published value(s)."))
    run_date = datetime.date.today()
    readme = README.format(date=run_date.isoformat(), config=cfg['_path'], samples=', '.join(names),
                           maps=', '.join(dc['maps']), mr=', '.join(dc['more_randoms_maps']),
                           n_rep=len(rep), thirds=cfg['thirds']['note'].strip(),
                           uncal='; '.join(sorted({f"{r['sample']} against {r['sim']}" for r in sim_rows
                                                   if r['fit'] == sc['primary_fit'] and r['calibrated'] is False}))
                           or 'none')
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'README.md'), root, readme)
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'inputs.json'), root, json.dumps(inputs, indent=1))
    print(f"[ymap_family] tables in {out_dir}")


def make_figures(cfg: Dict, out_dir: str, root: str, sim_rows: List[Dict], names: Sequence[str]) -> None:
    """Per sample: data over simulation per y map (calibrated density), the four simulations side by side."""
    sc = cfg['sims']
    run_date = datetime.date.today()
    copy_dir = None
    if cfg['output'].get('figure_copy_root'):
        copy_dir = os.path.join(cfg['output']['figure_copy_root'], run_date.strftime('%Y-%m'), run_date.strftime('%m-%d'))
    for s in names:
        rs = [r for r in sim_rows if r['sample'] == s and r['fit'] == sc['primary_fit'] and r['data_over_sim'] is not None]
        keys = list(dict.fromkeys((r['map'], r['random']) for r in rs))
        sims = list(dict.fromkeys(r['sim'] for r in rs))
        fig, ax = plt.subplots(figsize=(1.0 * len(keys) + 3, 4.8))
        for j, lab in enumerate(sims):
            xs, v, e = [], [], []
            for i, k in enumerate(keys):
                r = next((x for x in rs if (x['map'], x['random']) == k and x['sim'] == lab), None)
                if r:
                    xs.append(i + 0.12 * (j - 1.5))
                    v.append(r['data_over_sim'])
                    e.append(r['err'])
            cal = next((r['calibrated'] for r in rs if r['sim'] == lab), None)
            ax.errorbar(xs, v, yerr=e, fmt='os^D'[j % 4], ms=4, capsize=2,
                        label=lab + ('' if cal in (None, True) else ' (lensing fit not calibrated)'))
        ax.axhline(1, color='k', lw=0.5)
        ax.set_xticks(range(len(keys)))
        ax.set_xticklabels([f"{m}\n({rr})" for m, rr in keys], rotation=60, ha='right', fontsize=7)
        ax.set(ylabel="data / simulation, sum over R0 >= 2.875'",
               title=f"{s}: the v2 filter (DSigma_lensing), NILC y maps at 1.6', simulations at 1.6'")
        ax.legend(fontsize=7)
        stem = os.path.join(out_dir, 'figures', f"ymap_family_{s}")
        save_figure(fig, stem, root)
        if copy_dir:
            os.makedirs(copy_dir, exist_ok=True)
            for ext in ('png', 'pdf'):
                dst = os.path.join(copy_dir, f"ymap_family_{s}.{ext}")
                tmp = f"{dst}.tmp{os.getpid()}"
                shutil.copyfile(f"{stem}.{ext}", tmp)
                os.replace(tmp, dst)


README = """# The y deficit on every NILC y map (the v2 filter, DSigma_lensing)

Written by tsz_ymap_family.py ({config}) on {date}; samples {samples}. Provisional.

- Maps: the nine NILC y maps of Phase 1 ({maps}), data minus random-s1 (Phase 1 stacks); {mr} also data minus
  random-s1+s2 (the stacks with five times the random positions). The `cib-dbeta` maps deproject the CIB and its first
  moment in beta (at the stated beta and T).
- Beams: every one of these y maps is the published DR6.02 NILC map at its native 1.6' Gaussian beam (no
  reconvolution; the tapered `-cb1.6-t8400-11400` copies, effective FWHM 1.88', are NOT used here). The simulations
  (tail stacks, $TSZ/sims/tail/stacks/) are smoothed with a 1.6' Gaussian.
- Sums over R0 >= 2.875' (the six outer bins); the error of a sum is sqrt(1^T C 1) from the jackknife covariance block
  (100 patches, no Hartlap); ratios of two maps through their joint covariance (not quadrature).
- Simulations: FLAMINGO L1_m9, fgas-8sigma, Jet fgas-4sigma and TNG300-1 (four), variant base, the lensing-calibrated
  density (lensfit) and the paper density (paper). LRG_z3 and LRG_z4 share the z34 snapshots. Lensing fits NOT
  calibrated (tail_fits.csv, fit primary; the calibrated / _calibrated columns): {uncal}.
- Reproduction check (reproduce.csv, enforced, {n_rep} comparisons): the two maps with the larger random set against
  $TSZ/mass_tail/summary/rows.csv, and LRG bin 1 on the fiducial map against L1_m9 = 0.38 (docs/tsz_mass_tail_results.md).
- Stellar-mass thirds: {thirds}
- Tables: ymap_family, sims, headline, reproduce (csv + md); inputs.json (input files, sizes, mtimes);
  figures/ymap_family_{{sample}}.png (+ pdf).
"""


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--path2config', required=True)
    parser.add_argument('--samples', nargs='+', default=None)
    parser.add_argument('--no-figures', action='store_true')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_path'] = path
    run(cfg, args.samples, figures=not args.no_figures)


if __name__ == '__main__':
    main()
