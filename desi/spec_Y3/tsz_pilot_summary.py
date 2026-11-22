"""
tsz_pilot_summary.py
Tables and figures of the tSZ pilot (component B, NOTES/tsz/design.md) from the outputs of
tsz_stack.py, with the level 0 and level 1 SED fits of tsz_sed.py on the route-S maps.

Writes under paths.summary_dir (default $TSZ/pilot/{stack_tag}/), refusing anything outside
output.root (tsz_maps.check_inside):
  - snr_{cat_name}.{csv,md}: per positions (data, randoms, data minus random), selection and map,
    chi2 against zero, PTE and S/N with the bootstrap (_boot) and the jackknife (_jk) covariance,
    S/N per bin (bootstrap) and the per-bin ratio of jackknife to bootstrap errors (decision test
    T5). For data minus random the bootstrap error is C_data + C_random (independent catalogues)
    and the jackknife is that of the difference; the jackknife is the reference for the null,
    because both catalogues share the map's large-scale noise;
  - sed_{cat_name}.{csv,md}: level 0 and level 1 results (beta, interval, chi2, dof, y S/N) for
    every coefficient set, T_d and covariance mode; sed_{cat_name}_{positions}_{selection}.npz
    holds the profiles and covariances. Only for DSigma_lensing and DSigma stacks, whose filtmap
    is in map units; diskring stacks (map units x sr) are skipped with a note;
  - figures (PNG + PDF): profiles per map (data, random, difference), outlier cut on/off, the
    three bands in uK and as raw y, level 0/1 y profiles and chi2(beta), route N against route S,
    S/N per bin, and the optional CAP comparison against a published profile. diskring profiles
    are shown x (180 60 / pi)^2, in y arcmin^2 or uK arcmin^2.

Run from desi/spec_Y3/ in rhliu_tSZ (after tsz_stack.py on the same config):
    python tsz_pilot_summary.py -p configs/tsz/stack_pilot_LRG_z1.yaml
"""
import argparse
import json
import os
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

import tsz_sed  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

SED_FILTERS = ('DSigma_lensing', 'DSigma')   # filtmap in map units
SR_TO_ARCMIN2 = (180. * 60. / np.pi)**2
SNR_NOTE = ("_boot: bootstrap covariance; for data minus random it is C_data + C_random, which "
            "assumes independent catalogues. _jk: delete-one jackknife over sky patches; for data "
            "minus random it is the jackknife of the difference on shared patches, the reference "
            "for the null (both catalogues share the map's large-scale noise). snr_R*: bootstrap "
            "S/N per bin. errratio_R*: jackknife / bootstrap error per bin (decision test T5).")


##################################################################################
# Helpers

def load_stack(path: str) -> Optional[Dict]:
    """Load a tsz_stack output .npz as a dict (None, with a message, if it is missing)."""
    if not os.path.exists(path):
        print(f"[summary] missing {path}: skipped")
        return None
    with np.load(path, allow_pickle=False) as f:
        out = {k: f[k] for k in f.files}
    out['meta'] = json.loads(str(out['meta']))
    out['filterType'] = str(out['filterType']) if 'filterType' in out else out['meta'].get('filterType')
    return out


def save_figure(fig, stem: str, root: str) -> None:
    """Save a figure as PNG and PDF, each through a temporary file and os.replace.

    Raises:
        ValueError: If stem is not strictly inside root (nothing is written).
    """
    check_inside(stem, root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    for ext in ('png', 'pdf'):
        tmp = f"{stem}.tmp{os.getpid()}.{ext}"
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=120)
        os.replace(tmp, f"{stem}.{ext}")
    plt.close(fig)


def csv_field(s: str) -> str:
    """A CSV field: as it is, unless it holds a comma, a double quote or a line break; then in double quotes with
    every double quote doubled (RFC 4180, what csv.reader expects). Fields without those characters are unchanged, so
    tables without them are written byte for byte as before."""
    if any(c in s for c in (',', '"', '\n', '\r')):
        return '"' + s.replace('"', '""') + '"'
    return s


def write_table(rows: List[Dict], stem: str, root: str, note: Optional[str] = None) -> None:
    """Write rows (dicts; missing keys left empty) as CSV and as markdown, the note above the latter. CSV fields with a
    comma, a double quote or a line break are quoted (csv_field); the markdown is unchanged."""
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    fmt = lambda v: v if isinstance(v, str) else ('' if v is None else f"{v:.6g}")
    csv = ','.join(csv_field(k) for k in keys) + '\n' + ''.join(
        ','.join(csv_field(fmt(r.get(k))) for k in keys) + '\n' for r in rows)
    md = ((note + '\n\n' if note else '') + '| ' + ' | '.join(keys) + ' |\n|' + '---|' * len(keys) + '\n'
          + ''.join('| ' + ' | '.join(fmt(r.get(k)) for k in keys) + ' |\n' for r in rows))
    tsz_stack.save_text_atomic(stem + '.csv', root, csv)
    tsz_stack.save_text_atomic(stem + '.md', root, md)


def _err(stack: Dict, k: int, key: str = 'cov_boot') -> np.ndarray:
    n = stack['profile'].shape[1]
    return np.sqrt(np.diag(stack[key])[k * n:(k + 1) * n])


def display_unit(unit: str, filterType: Optional[str]) -> Tuple[float, str, str]:
    """Display scale, axis label and table unit of a stack's profiles.

    DSigma_lensing and DSigma give map units; diskring gives map units x sr, shown in arcmin^2.
    """
    base = r'$\langle\Delta y\rangle$' if unit == 'y' else r'$\Delta T$'
    if filterType in SED_FILTERS or filterType is None:
        return 1., base + ('' if unit == 'y' else r' [$\mu$K]'), unit
    return (SR_TO_ARCMIN2, base + (r' [arcmin$^2$]' if unit == 'y' else r' [$\mu$K arcmin$^2$]'),
            f"{unit} sr")


def _grid(spec: Dict) -> np.ndarray:
    return np.arange(spec['start'], spec['stop'] + 0.5 * spec['step'], spec['step'])


##################################################################################
# SED fits on one stack

def route_s(stack: Dict, maps_cfg: List[Dict], cov_key: str):
    """Band profiles (3, n) and their joint covariance (3 n, 3 n), bands f090/f150/f220."""
    bands = {m.get('band'): k for k, m in enumerate(maps_cfg) if m.get('route') == 'S' and m.get('band')}
    if not all(b in bands for b in tsz_sed.BANDS):
        return None, None
    n = stack['profile'].shape[1]
    ks = [bands[b] for b in tsz_sed.BANDS]
    idx = np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks])
    return stack['profile'][ks], stack[cov_key][np.ix_(idx, idx)]


def sed_fits(stack: Dict, cfg: Dict) -> Dict:
    """Level 0 and level 1 fits for every coefficient set and T_d on one stack.

    Returns:
        Dict keyed (level, coefficient set, T_d, covariance mode) of tsz_sed results; empty for a
        filter whose output is not in map units (diskring), with a printed note.
    """
    if stack.get('filterType') not in SED_FILTERS:
        print(f"[summary] SED fit skipped for filterType {stack.get('filterType')!r}: its stacks are "
              "in map units x sr, not map units")
        return {}
    sed = cfg['sed']
    cov_key = 'cov_jk' if sed.get('covariance', 'boot') == 'jk' else 'cov_boot'
    if cov_key not in stack:
        return {}
    d, C = route_s(stack, cfg['maps'], cov_key)
    if d is None:
        return {}
    n_samples = (stack['meta'].get('n_patch') if cov_key == 'cov_jk' else stack['meta'].get('n_boot'))
    radii = stack['RApArcmin']
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    l0, l1 = sed.get('level0', {}), sed.get('level1', {})
    out = {}
    for cset in sed.get('coefficient_sets', ['nominal']):
        bands = tsz_sed.make_bands(cset, sed)
        for T_d in sed.get('T_d_grid', [10.7]):
            sel0 = radii >= l0.get('r_min', 3.)
            for mode in l0.get('covariance', ['joint']):
                h = tsz_stack.hartlap(n_samples, int(sel0.sum())) if sed.get('hartlap', True) else 1.
                out[('L0', cset, T_d, mode)] = tsz_sed.level0_fit(
                    d, C, radii, bands, const, T_d=T_d, r_min=l0.get('r_min', 3.), covariance=mode,
                    beta_grid=_grid(l0['beta_grid']) if 'beta_grid' in l0 else None,
                    dust_convention=conv, nu_ref=nu_ref, hartlap=h)
            sel1 = radii >= l1.get('r_min', 0.)
            h = tsz_stack.hartlap(n_samples, 3 * int(sel1.sum())) if sed.get('hartlap', True) else 1.
            out[('L1', cset, T_d, 'joint')] = tsz_sed.level1_fit(
                d, C, bands, const, T_d, beta_grid=_grid(l1['beta_grid']) if 'beta_grid' in l1 else None,
                sel=sel1, dust_convention=conv, nu_ref=nu_ref, hartlap=h)
    return out


def _y_snr(y, cov):
    return float(np.sqrt(max(y @ np.linalg.solve(cov, y), 0.)))


def sed_rows(fits: Dict, pos: str, lab: str) -> List[Dict]:
    rows = []
    for (level, cset, T_d, mode), r in fits.items():
        ys = [r['y']] if level == 'L1' else [r['y'][0], r['y'][1]]
        covs = [r['cov_y']] if level == 'L1' else [r['cov_y'][:len(r['y'][0]), :len(r['y'][0])],
                                                      r['cov_y'][len(r['y'][0]):, len(r['y'][0]):]]
        rows.append({'positions': pos, 'selection': lab, 'level': level, 'coefficients': cset,
                     'T_d': T_d, 'covariance': mode, 'beta': r['beta'], 'beta_lo': r['beta_lo'],
                     'beta_hi': r['beta_hi'], 'chi2': r['chi2'], 'dof': r['dof'],
                     'pte': float(stats.chi2.sf(r['chi2'], r['dof'])) if r['dof'] > 0 else None,
                     'y_snr': _y_snr(ys[0], covs[0]),
                     'y_snr_f150': _y_snr(ys[1], covs[1]) if level == 'L0' else None,
                     'a_f090': r['a'][0], 'a_f150': r['a'][1], 'a_f220': r['a'][2],
                     'g_f090': r['g'][0], 'g_f150': r['g'][1], 'g_f220': r['g'][2]})
    return rows


def save_sed_npz(fits: Dict, path: str, root: str) -> None:
    arrays = {}
    for (level, cset, T_d, mode), r in fits.items():
        stem = f"{level}_{cset}_T{T_d}_{mode}"
        for k in ('y', 'cov_y', 'a', 'g', 'chi2_curve', 'beta_grid'):
            if r.get(k) is not None:
                arrays[f"{stem}_{k}"] = np.asarray(r[k])
        arrays[f"{stem}_beta"] = np.array(r['beta'])
        if level == 'L1':
            arrays[f"{stem}_D"], arrays[f"{stem}_cov_D"] = r['D'], r['cov_D']
            arrays[f"{stem}_sel"] = r['sel']
    tsz_stack.save_npz_atomic(path, root, **arrays)


def snr_rows(st: Dict, cfg: Dict, name: str, lab: str) -> List[Dict]:
    """Rows of the S/N table for one stack (bootstrap and jackknife, labelled)."""
    rows = []
    unit_of = {str(t): str(u) for t, u in zip(st.get('map_tags', []), st.get('map_units', []))}
    for k, m in enumerate(cfg['maps']):
        _, _, unit = display_unit(unit_of.get(m['tag'], m.get('unit', '')), st.get('filterType'))
        row = {'positions': name, 'selection': lab, 'map': m['tag'], 'filterType': st.get('filterType'),
               'unit': unit, 'count': float(st['counts'][k]) if 'counts' in st else None,
               'dof': len(st['RApArcmin'])}
        for sfx in ('boot', 'jk'):
            for q in ('chi2', 'pte', 'snr_total', 'snr_excess'):
                key = f"{q}_{sfx}"
                row[key] = float(st[key][k]) if key in st else None
        row.update({f"snr_R{r:.2f}": float(v) for r, v in zip(st['RApArcmin'], st['snr_bin_boot'][k])})
        if 'err_ratio_jk_boot' in st:
            row.update({f"errratio_R{r:.2f}": float(v)
                        for r, v in zip(st['RApArcmin'], st['err_ratio_jk_boot'][k])})
        rows.append(row)
    return rows


##################################################################################
# Figures

def fig_profiles(stacks: Dict, cfg: Dict, cat: str, lab: str, stem: str, root: str) -> None:
    maps = cfg['maps']
    ncol = min(4, len(maps))
    nrow = int(np.ceil(len(maps) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.2 * nrow), squeeze=False)
    for k, m in enumerate(maps):
        ax = axes.flat[k]
        label = ''
        for name, st in stacks.items():
            if st is None:
                continue
            scale, label, _ = display_unit(m.get('unit', ''), st.get('filterType'))
            r = st['RApArcmin'] * (1 + 0.02 * list(stacks).index(name))
            ax.errorbar(r, scale * st['profile'][k], scale * _err(st, k), fmt='o-', ms=3, label=name)
        ax.axhline(0, c='k', lw=0.5)
        ax.set_title(m['tag'], fontsize=8)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.set_ylabel(label)
    for ax in list(axes.flat)[len(maps):]:
        ax.axis('off')
    axes.flat[0].legend(fontsize=7)
    fig.suptitle(f"{cat}, {lab}")
    save_figure(fig, stem, root)


def fig_bands(stack: Dict, cfg: Dict, cat: str, lab: str, stem: str, root: str) -> None:
    d, C = route_s(stack, cfg['maps'], 'cov_boot')
    if d is None:
        return
    sed = cfg['sed']
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    a, _ = tsz_sed.band_coefficients(tsz_sed.make_bands(cfg['summary'].get('raw_y_coefficients', 'nominal'), sed),
                                     1., 10.7, const)
    scale, label_uk, _ = display_unit('uK', stack.get('filterType'))
    _, label_y, _ = display_unit('y', stack.get('filterType'))
    n, r = d.shape[1], stack['RApArcmin']
    err = np.sqrt(np.diag(C)).reshape(3, n)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
    for b, band in enumerate(tsz_sed.BANDS):
        axes[0].errorbar(r, scale * d[b], scale * err[b], fmt='o-', ms=3, label=band)
        axes[1].errorbar(r, scale * d[b] / a[b], scale * err[b] / abs(a[b]), fmt='o-', ms=3,
                         label=f"{band} (a = {a[b]:.3g} uK/y)")
    axes[0].set_ylabel(label_uk)
    axes[1].set_ylabel(r'raw ' + label_y + r' $= \Delta T / a_b$')
    for ax in axes:
        ax.axhline(0, c='k', lw=0.5)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.legend(fontsize=7)
    fig.suptitle(f"{cat}, {lab}: route S bands")
    save_figure(fig, stem, root)


def fig_sed(fits: Dict, stack: Dict, cat: str, lab: str, stem: str, root: str) -> None:
    if not fits:
        return
    r = stack['RApArcmin']
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
    for (level, cset, T_d, mode), f in fits.items():
        if level == 'L0' and mode == 'joint':
            n = len(r)
            axes[0].errorbar(r, f['y'][0], np.sqrt(np.diag(f['cov_y'])[:n]), fmt='o-', ms=2,
                             label=f"f090 {cset} T={T_d}")
            axes[0].plot(r, f['y'][1], '--', label=f"f150 {cset} T={T_d}")
            axes[2].plot(f['beta_grid'], f['chi2_curve'], label=f"L0 {cset} T={T_d}")
        if level == 'L1':
            sel = f['sel']
            axes[1].errorbar(r[sel], f['y'], np.sqrt(np.diag(f['cov_y'])), fmt='o-', ms=2,
                             label=f"{cset} T={T_d} beta={f['beta']:.2f}")
            axes[2].plot(f['beta_grid'], f['chi2_curve'], ':', label=f"L1 {cset} T={T_d}")
    axes[0].set_title('level 0 (joint covariance)')
    axes[1].set_title('level 1')
    axes[2].set_xlabel(r'$\beta$')
    axes[2].set_ylabel(r'$\chi^2$')
    axes[2].set_yscale('log')
    for ax in axes[:2]:
        ax.axhline(0, c='k', lw=0.5)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.set_ylabel(r'$\langle\Delta y\rangle$')
    for ax in axes:
        ax.legend(fontsize=5)
    fig.suptitle(f"{cat}, {lab}: SED fits")
    save_figure(fig, stem, root)


def fig_routes(fits: Dict, stack: Dict, cfg: Dict, cat: str, lab: str, stem: str, root: str) -> None:
    r = stack['RApArcmin']
    fig, ax = plt.subplots(figsize=(6, 4))
    for k, m in enumerate(cfg['maps']):
        if m.get('route') == 'N':
            ax.errorbar(r, stack['profile'][k], _err(stack, k), fmt='o-', ms=3, label=m['tag'])
    for (level, cset, T_d, mode), f in fits.items():
        if level == 'L1' and cset == cfg['sed'].get('coefficient_sets', ['nominal'])[0]:
            ax.errorbar(r[f['sel']] * 1.02, f['y'], np.sqrt(np.diag(f['cov_y'])), fmt='s--', ms=3,
                        label=f"route S L1 {cset} T={T_d}")
    ax.axhline(0, c='k', lw=0.5)
    ax.set_xlabel(r'$R_0$ [arcmin]')
    ax.set_ylabel(r'$\langle\Delta y\rangle$')
    ax.legend(fontsize=6)
    ax.set_title(f"{cat}, {lab}: route N vs route S")
    save_figure(fig, stem, root)


def fig_snr(stack: Dict, cfg: Dict, cat: str, lab: str, stem: str, root: str) -> None:
    r = stack['RApArcmin']
    fig, ax = plt.subplots(figsize=(6, 4))
    for k, m in enumerate(cfg['maps']):
        ax.plot(r, stack['snr_bin_boot'][k], 'o-', ms=3,
                label=f"{m['tag']} (total {stack['snr_total_boot'][k]:.1f})")
    ax.axhline(0, c='k', lw=0.5)
    ax.set_xlabel(r'$R_0$ [arcmin]')
    ax.set_ylabel('S/N per bin (bootstrap)')
    ax.legend(fontsize=6)
    ax.set_title(f"{cat}, {lab}")
    save_figure(fig, stem, root)


def cap_comparison(cfg: Dict, out_dir: str, root: str) -> Optional[str]:
    """Optional: one diskring stack against a published CAP profile (summary.cap_comparison)."""
    cc = cfg.get('summary', {}).get('cap_comparison')
    if not cc or not cc.get('reference_csv'):
        print("[summary] no cap_comparison in the config: skipped")
        return None
    import pandas as pd
    path = tsz_stack._fmt(cc['stack_npz'], tsz_root=cfg['paths']['tsz_root'])
    st = load_stack(path)
    if st is None or not os.path.exists(cc['reference_csv']):
        print(f"[summary] cap_comparison inputs missing ({path}, {cc['reference_csv']}): skipped")
        return None
    k = list(st['map_tags']).index(cc['map_tag'])
    ref = pd.read_csv(cc['reference_csv'])
    cols = cc.get('columns', {'radius': 'RApArcmin', 'value': 'value', 'error': 'error'})
    s = float(cc.get('scale', 1.))
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(st['RApArcmin'], s * st['profile'][k], s * _err(st, k), fmt='o-',
                label=f"this work: {cc['map_tag']} ({st.get('filterType')}) x {s:g}")
    ax.errorbar(ref[cols['radius']], ref[cols['value']],
                ref[cols['error']] if cols.get('error') in ref else None, fmt='s--', label='reference')
    ax.set_xlabel(r'$R$ [arcmin]')
    ax.legend(fontsize=7)
    stem = os.path.join(out_dir, 'cap_comparison')
    save_figure(fig, stem, root)
    return stem


##################################################################################
# Driver

def run(cfg: Dict) -> str:
    """Make every table and figure of a pilot config.

    Returns:
        The summary directory.

    Raises:
        ValueError: If the summary directory is not strictly inside output.root (checked before
            anything is written).
    """
    res = tsz_stack.resolve(cfg)
    root = tsz_stack.output_root(cfg)
    out_dir = tsz_stack._fmt(cfg['paths'].get('summary_dir', '{tsz_root}/pilot/{stack_tag}'),
                             tsz_root=cfg['paths']['tsz_root'], stack_tag=cfg['stack_tag'])
    check_inside(out_dir, root)
    summ = cfg.get('summary', {})
    positions = summ.get('positions', cfg['data']['positions'])
    for cat in cfg['data']['cat_names']:
        rows_snr, rows_sed = [], []
        for lab in res['outlier_labels']:
            stacks = {pos: load_stack(res['outputs'][(cat, pos, None, lab)]['npz']) for pos in positions}
            for (c, pa, pb, sn, l), out in res['differences'].items():
                if c == cat and l == lab and sn is None:
                    stacks[f"{pa}-minus-{pb}"] = load_stack(out['npz'])
            for name, st in stacks.items():
                if st is None:
                    continue
                rows_snr += snr_rows(st, cfg, name, lab)
                tag = f"{cat}_{name}_{lab}"
                fits = sed_fits(st, cfg)
                if fits:
                    rows_sed += sed_rows(fits, name, lab)
                    save_sed_npz(fits, os.path.join(out_dir, f"sed_{tag}.npz"), root)
                    fig_sed(fits, st, cat, f"{name}, {lab}", os.path.join(out_dir, f"sed_{tag}"), root)
                    fig_routes(fits, st, cfg, cat, f"{name}, {lab}", os.path.join(out_dir, f"routes_{tag}"), root)
                fig_bands(st, cfg, cat, f"{name}, {lab}", os.path.join(out_dir, f"bands_{tag}"), root)
                fig_snr(st, cfg, cat, f"{name}, {lab}", os.path.join(out_dir, f"snr_{tag}"), root)
            fig_profiles(stacks, cfg, cat, lab, os.path.join(out_dir, f"profiles_{cat}_{lab}"), root)
        for pos in positions:
            by_sel = {lab: load_stack(res['outputs'][(cat, pos, None, lab)]['npz']) for lab in res['outlier_labels']}
            fig_profiles(by_sel, cfg, cat, f"{pos}: outlier cut on/off",
                         os.path.join(out_dir, f"outlier_{cat}_{pos}"), root)
        write_table(rows_snr, os.path.join(out_dir, f"snr_{cat}"), root, note=SNR_NOTE)
        write_table(rows_sed, os.path.join(out_dir, f"sed_{cat}"), root)
    cap_comparison(cfg, out_dir, root)
    print(f"[summary] wrote {out_dir}")
    return out_dir


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description='Tables and figures of the tSZ pilot')
    parser.add_argument('-p', '--config', required=True, help='stack YAML (configs/tsz/stack_*.yaml)')
    args = parser.parse_args(argv)
    with open(args.config) as f:
        run(yaml.safe_load(f))


if __name__ == '__main__':
    main()
