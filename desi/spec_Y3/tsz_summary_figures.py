"""
tsz_summary_figures.py
Four overview figures of the tSZ project for the project summary, read from tables that already exist (read only;
no number is computed here that the tables do not hold, except the ratios and sums named below):

A. tsz_overview_a_data_over_sim: data / simulation of sum y and sum tau over R0 >= r0_min, five samples, three
   FLAMINGO runs, four simulated samples (mass_tail/summary/headline.csv).
B. tsz_overview_b_temperature: k_B T = m_e c^2 y / tau [keV], data (two y maps, likelihood estimate with its
   Delta chi2 = 1 interval, plain sum Sum y / Sum tau as a tick) against the lensing-calibrated simulations
   (ksz_ratio_more_randoms{,_profiles}.csv, sims_lensfit/ksz_ratio_sims_lensfit_sim_theta.csv).
C. tsz_overview_c_validation_chain: the factor by which each check could change the data / simulation y ratio
   (cluster_check_summary, ycheck_map_catalogue, sims_vel tau_source_over_tau, planck_dust amplitude_cap5,
   sims/tail tail_stacks, mass_tail headline / headline_range / rows).
D. tsz_overview_d_scale: data / simulation of y against angular scale: the v2 filter per radial bin
   (ksz_ratio_more_randoms_profiles.csv over sims_lensfit sim_profiles.csv) and the 5' compensated apertures
   (planck_dust/sims/per_aperture.csv).

    python tsz_summary_figures.py -p configs/tsz/summary_figures.yaml
    (from desi/spec_Y3/, rhliu_tSZ; login node, a few seconds)

Derived here (and said so in summary_figures_sources.md): m_e c^2 = kT_eff_keV / theta of the data table; the data's
plain-sum temperature m_e c^2 Sum y / Sum tau over the six outer bins of the profiles table; per-bin ratios data y /
simulated y; the factors of figure C (ratios of table entries). Every figure is marked provisional. Writes PNG (dpi
from the config) and PDF to output.out_dir, copies them and summary_figures_sources.md to output.figure_copy_dir, and
prints the table rows each figure plots.
"""
import argparse
import os
import re
import shutil
import sys
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402  (check_inside, write_text)

SAMPLE_LABEL = {'LRG_z1': 'LRG 1', 'LRG_z2': 'LRG 2', 'LRG_z3': 'LRG 3', 'LRG_z4': 'LRG 4', 'BGS': 'BGS'}
SIM_LABEL = {'FLAMINGO_L1_m9': 'FLAMINGO L1_m9', 'FLAMINGO_fgas-8sigma': r'FLAMINGO fgas$-8\sigma$',
             'FLAMINGO_Jet_fgas-4sigma': r'FLAMINGO Jet fgas$-4\sigma$', 'TNG300-1': 'TNG300-1',
             'Illustris-1': 'Illustris-1'}
SIM_COLOUR = {'FLAMINGO_L1_m9': 'C0', 'FLAMINGO_fgas-8sigma': 'C1', 'FLAMINGO_Jet_fgas-4sigma': 'C2',
              'TNG300-1': 'C3', 'Illustris-1': 'C4'}
MAP_LABEL = {'nilc-fid': 'fiducial y map (nilc-fid)', 'nilc-cib_b1.6_T24.0': 'CIB-deprojected y map (nilc-cib_b1.6_T24.0)'}
FILTER = 'v2 filter (DSigma_lensing)'
PROVISIONAL = 'provisional'


##################################################################################
# helpers

def read(cfg: Dict, key: str) -> Tuple[pd.DataFrame, str]:
    """A table of cfg['tables'] (relative to tsz_root), its '#' comment lines skipped; returns (frame, path)."""
    path = os.path.join(cfg['tsz_root'], cfg['tables'][key])
    return pd.read_csv(path, comment='#'), path


def sim_family(sim: str) -> str:
    """The simulation without its snapshot suffix ('FLAMINGO_L1_m9_67' -> 'FLAMINGO_L1_m9')."""
    return re.sub(r'_\d+$', '', sim)


def show(title: str, df: pd.DataFrame, cols: Sequence[str]) -> str:
    """Print the plotted rows compactly and return the same text (for the sources file)."""
    txt = df[list(cols)].to_string(index=False, float_format=lambda v: f'{v:.4g}')
    print(f'\n--- {title} ({len(df)} rows)\n{txt}')
    return txt


def mark_provisional(fig) -> None:
    fig.text(0.995, 0.005, PROVISIONAL, ha='right', va='bottom', fontsize=7, color='0.45', style='italic')


def save_figure(fig, stem: str, root: str, copy_dir: Optional[str], dpi: int) -> List[str]:
    """PNG (at dpi) + PDF inside root (temporary file, then os.replace), copied to copy_dir if given."""
    R.check_inside(stem, root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    written = []
    for ext in ('png', 'pdf'):
        tmp = f'{stem}.tmp{os.getpid()}.{ext}'
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=dpi)
        os.replace(tmp, f'{stem}.{ext}')
        written.append(f'{stem}.{ext}')
        if copy_dir:
            os.makedirs(copy_dir, exist_ok=True)
            dst = os.path.join(copy_dir, os.path.basename(stem) + '.' + ext)
            shutil.copy2(f'{stem}.{ext}', dst)
            written.append(dst)
    plt.close(fig)
    return written


def snap_sim(df: pd.DataFrame, family: str) -> pd.Series:
    """Rows whose simulation is `family` at any snapshot."""
    return df['sim'].map(sim_family) == family


def expect_n(df: pd.DataFrame, what: str, n: int = 1) -> pd.DataFrame:
    """df unchanged if it has exactly n rows.

    Raises:
        ValueError: If the selection is empty or has another number of rows.
    """
    if len(df) != n:
        raise ValueError(f'{what}: expected {n} row(s), got {len(df)}')
    return df


def one(df: pd.DataFrame, what: str) -> pd.Series:
    """The single row of df (ValueError if it has zero or several)."""
    return expect_n(df, what, 1).iloc[0]


##################################################################################
# A: data / simulation of y and tau

def figure_a(cfg: Dict) -> Tuple[plt.Figure, Dict]:
    """Data / simulation of sum y and sum tau per sample, FLAMINGO run and simulated sample (headline.csv)."""
    h, path = read(cfg, 'headline')
    variants = cfg['fig_a']['variants']
    samples = cfg['samples']
    fams = list(cfg['fig_a']['sims'])
    base = h[(h['fit'] == 'lensfit') & (h['map'] == 'nilc-fid')]
    sel = pd.concat([one(base[(base['sample'] == s) & snap_sim(base, f) & (base['variant'] == v)],
                         f'A: headline {s} {f} {v}').to_frame().T
                     for s in samples for f in fams for v in variants])
    sel['filled'] = (sel['calibrated'].astype(int) == 1) & (sel['consistent'].astype(int) == 1)
    uncal = [s for s in samples if (sel.loc[sel['sample'] == s, 'calibrated'].astype(int) == 0).all()]
    markers = dict(zip(variants, ['o', 's', '^', 'D']))
    vlabel = {'base': 'standard lensing-calibrated (base)', 'mask': "with the data's cluster mask (mask)",
              'mask_centrals': 'mask + centrals only (mask_centrals)', 'mask_cap2e14': 'mask + host cap 2e14 (mask_cap2e14)'}
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6))
    for ax, q, qlab in zip(axes, ('y', 'tau'), (r'$\sum y$', r'$\sum \tau$ (direct $\tau$)')):
        for _, r in sel.iterrows():
            j, k = fams.index(sim_family(r['sim'])), variants.index(r['variant'])
            x = samples.index(r['sample']) + 0.24 * (j - 1) + 0.05 * (k - 1.5)
            c = SIM_COLOUR[sim_family(r['sim'])]
            ax.errorbar([x], [r[f'{q}_ratio']], yerr=[r[f'{q}_err']], color=c, marker=markers[r['variant']], ms=4.5,
                        mfc=c if r['filled'] else 'white', mew=1, capsize=1.5, lw=0.8, ls='none')
        ax.axhline(1, color='k', lw=0.7)
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels([SAMPLE_LABEL[s] for s in samples])
        ax.set_xlim(-0.6, len(samples) - 0.4)
        ax.set_ylabel(f'data / simulation, {qlab}')
        ax.set_title(f"{qlab} over R0 $\\geq$ {cfg['r0_min']}'", fontsize=10)
    axes[0].set_ylim(0, 1.15)
    i2 = samples.index('LRG_z2')
    axes[1].axvspan(i2 - 0.45, i2 + 0.45, facecolor='none', edgecolor='0.6', hatch='///', lw=0, zorder=0)
    ytop = max(1.8, float((sel['tau_ratio'] + sel['tau_err']).max()) + 0.1)
    axes[1].text(i2, ytop * 0.97, 'kSZ sum\nunreliable', ha='center', va='top', fontsize=7.5, color='0.25',
                 bbox=dict(fc='white', ec='none', alpha=0.9, pad=1))
    axes[1].set_ylim(0, ytop)
    handles = [Line2D([], [], color=SIM_COLOUR[f], marker='o', ls='none', label=SIM_LABEL[f]) for f in fams]
    handles += [Line2D([], [], color='0.3', marker=markers[v], ls='none', mfc='0.3', label=vlabel[v]) for v in variants]
    handles += [Line2D([], [], color='0.3', marker='o', ls='none', mfc='0.3', label='filled: calibrated and consistent'),
                Line2D([], [], color='0.3', marker='o', ls='none', mfc='white',
                       label='open: not calibrated, or not lensing- and τ-consistent')]
    fig.legend(handles=handles, loc='lower center', ncol=3, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, -0.17))
    nocal = (f"; {', '.join(SAMPLE_LABEL[s] for s in uncal)}: no lensing-calibrated sample (open markers)"
             if uncal else '')
    fig.suptitle(f"Data / simulation, {FILTER}, {MAP_LABEL['nilc-fid']}, lensing-calibrated FLAMINGO samples "
                 f"(fit lensfit), 1.6' beam{nocal}", fontsize=10)
    fig.tight_layout()
    mark_provisional(fig)
    sel = sel.sort_values(['sample', 'sim', 'variant'])
    txt = show('A: headline.csv', sel, ['sample', 'sim', 'variant', 'y_ratio', 'y_err', 'tau_ratio', 'tau_err',
                                        'calibrated', 'consistent'])
    src = {'files': [path],
           'selection': (f"fit == lensfit, map == nilc-fid, sim starts with FLAMINGO_, variant in {variants}, "
                         f"sample in {samples}; columns y_ratio, y_err, tau_ratio, tau_err; filled marker iff "
                         "calibrated == 1 and consistent == 1 (exactly one row required per sample x simulation x "
                         f"variant). Samples with calibrated == 0 in every plotted row: {uncal}. LRG 2 tau hatched "
                         "(docs/tsz_amplitude_checks.md, section 4)."),
           'rows': txt}
    return fig, src


##################################################################################
# B: temperature

def figure_b(cfg: Dict) -> Tuple[plt.Figure, Dict]:
    """k_B T [keV] per sample: data (two maps, likelihood + plain-sum tick) against the calibrated simulations."""
    d, pdat = read(cfg, 'data_ratio')
    prof, pprof = read(cfg, 'data_profiles')
    st, psim = read(cfg, 'sim_theta')
    samples, maps, r0 = cfg['samples'], cfg['maps'], cfg['r0_min']
    dsub = d[(d['selection'] == 'full') & (d['range'] == 'outer6')]
    dsel = pd.concat([one(dsub[(dsub['sample'] == s) & (dsub['map'] == m)], f'B: data {s} {m}').to_frame().T
                      for s in samples for m in maps])
    for c in ('theta', 'kT_eff_keV', 'kT_lo_d1_keV', 'kT_hi_d1_keV', 'pte'):
        dsel[c] = dsel[c].astype(float)
    # m_e c^2 from the table itself (kT_eff = theta m_e c^2, header of the CSV)
    mec2 = dsel['kT_eff_keV'] / dsel['theta']
    if not np.allclose(mec2, mec2.iloc[0], rtol=1e-4):
        raise ValueError(f'kT_eff_keV / theta is not one constant: {mec2.values}')
    mec2 = float(np.median(mec2))
    # plain sum: m_e c^2 Sum y / Sum tau over the bins R0 >= r0 of the profiles behind the same rows
    psel = prof[(prof['selection'] == 'full') & (prof['R0'] >= r0 - 1e-9) & prof['sample'].isin(samples)
                & prof['map'].isin(maps)]
    sums = psel.groupby(['sample', 'map']).agg(sum_y=('y', 'sum'), sum_tau=('tau', 'sum'), n_prof_bins=('R0', 'size'))
    sums['kT_plain_keV'] = mec2 * sums['sum_y'] / sums['sum_tau']
    dsel = dsel.merge(sums.reset_index(), on=['sample', 'map'], how='left')
    if (dsel['n_prof_bins'] != 6).any():
        raise ValueError('the plain sum needs the six outer bins of every row')
    dsel['is_T'] = (dsel['interval_d1'] == 'closed') & (dsel['theta'] > 0)
    # simulations: the calibrated variant, direct tau, simulated beam, likelihood with the fiducial map's data covariance
    lv = cfg['lensfit_variant']
    s_ok = st['selection'].eq('full') & st['range'].eq('outer6') & st['beam'].eq('beam1.6') & st['tau_source'].eq('tau') \
        & st['map'].eq('nilc-fid')
    srows = []
    for s in samples:
        v = lv.get(s)
        sub = st[s_ok & (st['sample'] == s) & (st['variant'] == (v if v else 'sham'))].copy()
        if sub.empty or sub['sim'].duplicated().any():
            raise ValueError(f'B: simulations of {s}: {len(sub)} rows, duplicated sims {sub["sim"].duplicated().sum()}')
        sub['calibrated_sample'] = bool(v)
        srows.append(sub)
    ssel = pd.concat(srows)
    # how much the simulated temperature depends on whose data covariance weights the likelihood (fid vs CIB map)
    alt = st[st['selection'].eq('full') & st['range'].eq('outer6') & st['beam'].eq('beam1.6') & st['tau_source'].eq('tau')
             & st['map'].eq(maps[1])][['sample', 'sim', 'variant', 'kT_sim_keV']]
    jm = ssel.merge(alt, on=['sample', 'sim', 'variant'], suffixes=('', '_alt'), validate='one_to_one')
    expect_n(jm, 'B: simulated rows on the second map', len(ssel))
    map_dep = float(np.max(np.abs(jm['kT_sim_keV_alt'] / jm['kT_sim_keV'] - 1)))
    not_t = dsel.loc[~dsel['is_T'], ['sample', 'map', 'theta', 'interval_d1']] if 'is_T' in dsel else None
    ssel['kT_plain_keV'] = mec2 * ssel['ratio_of_sums']
    fams = [f for f in SIM_COLOUR if f in set(ssel['sim'].map(sim_family))]

    fig, ax = plt.subplots(figsize=(11, 5.0))
    dstyle = {maps[0]: dict(color='k', marker='o'), maps[1]: dict(color='0.5', marker='o')}
    for i, s in enumerate(samples):
        for m, dx in zip(maps, (-0.34, -0.22)):
            r = dsel[(dsel['sample'] == s) & (dsel['map'] == m)]
            if r.empty:
                continue
            r = r.iloc[0]
            if r['is_T']:
                ax.errorbar([i + dx], [r['kT_eff_keV']], yerr=[[r['kT_eff_keV'] - r['kT_lo_d1_keV']],
                                                               [r['kT_hi_d1_keV'] - r['kT_eff_keV']]],
                            ms=5.5, capsize=0, lw=1, ls='none', **dstyle[m])
            else:
                ax.text(i + dx, 0.36, f"{'fiducial' if m == maps[0] else 'CIB'} map:\nno temperature\n(theta < 0,\n"
                        f"{r['interval_d1']});\ntick: plain sum only", ha='center', va='bottom', fontsize=6, color=dstyle[m]['color'])
            if r['kT_plain_keV'] > 0:
                ax.plot([i + dx], [r['kT_plain_keV']], marker='_', ms=10, mew=1.6, ls='none',
                        color=dstyle[m]['color'])
        sub = ssel[ssel['sample'] == s]
        for _, r in sub.iterrows():
            f = sim_family(r['sim'])
            x = i - 0.06 + 0.075 * fams.index(f)
            c = SIM_COLOUR[f]
            ax.errorbar([x], [r['kT_sim_keV']], yerr=[[r['kT_sim_keV'] - r['kT_sim_p16_keV']],
                                                      [r['kT_sim_p84_keV'] - r['kT_sim_keV']]],
                        color=c, marker='s', ms=5, mfc=c if r['calibrated_sample'] else 'white', capsize=0, lw=0.8,
                        ls='none')
            ax.plot([x], [r['kT_plain_keV']], marker='_', ms=9, mew=1.4, ls='none', color=c)
    i2 = samples.index('LRG_z2')
    ax.axvspan(i2 - 0.45, i2 + 0.45, facecolor='none', edgecolor='0.65', hatch='///', lw=0, zorder=0)
    ax.text(i2, 1.72, 'estimator dependent:\nnot to be quoted', ha='center', va='top', fontsize=7.5, color='0.2',
            bbox=dict(fc='white', ec='none', alpha=0.9, pad=1))
    if not ssel[~ssel['calibrated_sample']].empty:
        i4 = samples.index(ssel.loc[~ssel['calibrated_sample'], 'sample'].iloc[0])
        ax.text(i4 + 0.1, 0.03, 'simulations at the\npaper density (open):\nno calibrated sample', ha='center',
                va='bottom', fontsize=6.5, color='0.3')
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels([SAMPLE_LABEL[s] for s in samples])
    ax.set_xlim(-0.55, len(samples) - 0.45)
    ax.set_ylim(0, 1.75)
    ax.set_ylabel(r'$k_B T = m_e c^2\, y/\tau$  [keV]')
    handles = [Line2D([], [], ls='none', label=f'data, {MAP_LABEL[m]}', **dstyle[m]) for m in maps]
    handles += [Line2D([], [], color=SIM_COLOUR[f], marker='s', ls='none', label=SIM_LABEL[f]) for f in fams]
    handles += [Line2D([], [], color='0.3', marker='o', ls='none',
                       label=r'marker: likelihood estimate (data: $\Delta\chi^2=1$; sims: bootstrap 16-84%)'),
                Line2D([], [], color='0.3', marker='_', ms=10, mew=1.6, ls='none',
                       label=r'horizontal tick: plain sum $\sum y / \sum \tau$ (no error)')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7.5, frameon=False)
    ax.set_title(f"Temperature of the stack, R0 $\\geq$ {r0}' (six outer bins), {FILTER}, full samples; simulations: "
                 "lensing-calibrated, direct τ, 1.6' beam", fontsize=9.5)
    fig.tight_layout()
    mark_provisional(fig)
    t1 = show('B: data, ksz_ratio_more_randoms.csv (+ plain sum from the profiles)', dsel,
              ['sample', 'map', 'theta', 'kT_eff_keV', 'kT_lo_d1_keV', 'kT_hi_d1_keV', 'interval_d1', 'pte',
               'kT_plain_keV'])
    t2 = show('B: simulations, ksz_ratio_sims_lensfit_sim_theta.csv', ssel,
              ['sample', 'sim', 'variant', 'kT_sim_keV', 'kT_sim_p16_keV', 'kT_sim_p84_keV', 'ratio_of_sums',
               'kT_plain_keV'])
    src = {'files': [pdat, pprof, psim],
           'selection': (
               f"Data: {os.path.basename(pdat)}, selection == full, range == outer6 (R0 = 2.875-6'), map in {maps}; "
               "the likelihood estimate kT_eff_keV (theta from the profile chi2 over the true tau, docs/"
               "tsz_ratio_results.md section 3) with kT_lo_d1_keV / kT_hi_d1_keV (Delta chi2 = 1); a row is plotted "
               "only if interval_d1 == closed and theta > 0 (not plotted: "
               + '; '.join(f"{r['sample']} {r['map']}: theta {r['theta']:.3g}, {r['interval_d1']}" for _, r in not_t.iterrows())
               + "; their plain-sum tick is drawn and labelled). Plain-sum tick DERIVED here: m_e c^2 x Sum y / Sum tau "
               f"over the six rows R0 >= {r0} of {os.path.basename(pprof)} (selection full, same map), with m_e c^2 = "
               f"kT_eff_keV / theta of the data table = {mec2:.5f} keV. "
               f"Simulations: {os.path.basename(psim)}, selection == full, range == outer6, beam == beam1.6, "
               "tau_source == tau (direct), map == nilc-fid (the likelihood uses the data covariance of that map; "
               f"the {maps[1]} rows differ by at most {100 * map_dep:.2f}%), variant "
               + ', '.join(f"{k}: {v}" for k, v in lv.items())
               + "; kT_sim_keV with kT_sim_p16_keV / kT_sim_p84_keV; plain-sum tick = m_e c^2 x ratio_of_sums (direct "
               "tau). Samples without a calibrated variant (simulations = the paper-density 'sham' rows, open squares): "
               f"{[s for s in samples if not lv.get(s)]}. The table gives the simulated temperature directly (nothing "
               "derived from data / simulation ratios)."),
           'rows': t1 + '\n\n' + t2}
    return fig, src


##################################################################################
# C: validation chain

SMARK = {'LRG_z1': 'o', 'LRG_z2': 's', 'LRG_z3': '^', 'LRG_z34': '^', 'LRG_z4': 'D', 'BGS': 'v'}


def pt(x: float, marker: str, filled: bool = True, colour: str = '0.15', ms: float = 4.5, dy: float = 0.) -> Dict:
    """One tick of figure C: value, marker shape, fill, colour and a vertical offset from the row's tick line."""
    return dict(x=float(x), marker=marker, filled=filled, colour=colour, ms=ms, dy=dy)


def figure_c(cfg: Dict) -> Tuple[plt.Figure, Dict]:
    """Per check, the factor by which it could change the data / simulation y ratio (log axis)."""
    c = cfg['fig_c']
    ref = cfg['reference_sim']
    lo, hi = c['xlim']
    files, notes, texts = [], [], []
    rows: List[Dict] = []   # label, pts (ticks), bar (values spanned by the bar), colour; or subs (thin sub-bars)

    # 1. pipeline amplitude on ACT DR5 clusters: 1 / amplitude (data over the Arnaud model)
    cc, p = read(cfg, 'cluster_check')
    files.append(p)
    r = one(cc[(cc['map_tag'] == 'nilc-fid') & (cc['mask_tag'] == 'widemask') & (cc['selection'] == 'snr-gt7')
               & (cc['primary'].astype(str) == 'True')], 'C1: cluster_check primary S/N > 7')
    v1 = [1 / r['A_all'], 1 / r['A_outer']]
    rows.append(dict(label="1. Data pipeline on ACT DR5 clusters\n(1 / amplitude, data over Arnaud model)",
                     pts=[pt(x, '|', ms=9) for x in v1], bar=v1, colour='C0',
                     tags=[(1 / r['A_outer'], "R0 ≥ 2.875'"), (1 / r['A_all'], 'nine bins')]))
    notes.append(f"1. {os.path.basename(p)}: map_tag nilc-fid, mask_tag widemask, selection snr-gt7, primary True "
                 f"(variant {r['variant']}, {int(r['n_clusters'])} clusters): 1/A_all = 1/{r['A_all']:.4f}, "
                 f"1/A_outer = 1/{r['A_outer']:.4f} (GLS amplitudes; a pipeline amplitude A < 1 would mean the data y "
                 "reads low by A, so data / simulation would rise by 1/A).")
    texts.append(show('C1: cluster_check_summary.csv', cc.loc[[r.name]],
                      ['map_tag', 'selection', 'variant', 'n_clusters', 'A_all', 'A_err_all', 'A_outer', 'A_err_outer']))

    # 2. simulated y maps against the halo catalogue: map / catalogue sum ratio at M500c >= 1e14
    yc, p = read(cfg, 'ycheck')
    files.append(p)
    ys = yc[yc['log10_m500_lo'] >= 14.0 - 1e-9].copy()
    if ys.empty or ys.duplicated(['sim', 'z', 'isolation_mode', 'log10_m500_lo']).any():
        raise ValueError(f'C2: ycheck selection has {len(ys)} rows or duplicates')
    imark = {'projected': 'o', 'los_window10': 'D'}
    rows.append(dict(label="2. Simulated y map vs halo catalogue\n(map / catalogue Y, M500c ≥ 1e14)",
                     pts=[pt(x, imark[m], False) for x, m in zip(ys['r5_bgsub_sumratio'], ys['isolation_mode'])],
                     bar=list(ys['r5_bgsub_sumratio']), colour='C1'))
    few = ys[ys['n_used'] < 10]
    notes.append(f"2. {os.path.basename(p)}: rows log10_m500_lo >= 14 ({len(ys)} rows: "
                 f"{', '.join(sorted(set(ys['sim'] + ' z=' + ys['z'].astype(str))))}), both isolation modes, column "
                 "r5_bgsub_sumratio (cylinder Y(5 R500c) on the map over the catalogue's, background-subtracted), "
                 "plotted as is: a map reading high by r would make the true simulated y lower and data / simulation "
                 f"higher by r. Range {ys['r5_bgsub_sumratio'].min():.3f}-{ys['r5_bgsub_sumratio'].max():.3f}. Rows with "
                 f"n_used < 10 (included): {len(few)}"
                 + (' (' + '; '.join(f"{a} z={b} {m} {l}-{h}: n_used {n}" for a, b, m, l, h, n in
                                     few[['sim', 'z', 'isolation_mode', 'log10_m500_lo', 'log10_m500_hi', 'n_used']]
                                     .itertuples(index=False)) + ')' if len(few) else '') + '.')
    texts.append(show('C2: ycheck_map_catalogue.csv (log10_m500_lo >= 14)', ys,
                      ['sim', 'z', 'isolation_mode', 'log10_m500_lo', 'log10_m500_hi', 'n_used', 'r5_bgsub_sumratio']))

    # 3. kSZ estimator: data-like tau / direct tau (moves tau; effect on the temperature ratio)
    ts, p = read(cfg, 'tau_source')
    files.append(p)
    tsb = ts[snap_sim(ts, ref) & (ts['scope'] == 'range') & (ts['range'] == 'outer6') & (ts['beam'] == 'beam1.6')
             & (ts['selection'] == 'full')]
    r3 = []
    for t in dict.fromkeys(cfg['target'].values()):
        cal = 'lensfit_LRG_z3' if t == 'LRG_z34' else 'lensfit'
        for var, src_, kind in (('sham', 'datalike_recon_paper', 'paper density'),
                                (cal, 'datalike_recon_cal', 'calibrated')):
            q = one(tsb[(tsb['target'] == t) & (tsb['variant'] == var) & (tsb['tau_source'] == src_)],
                    f'C3: {t} {var} {src_}')
            r3.append(dict(target=t, sim=q['sim'], variant=var, tau_source=src_, kind=kind,
                           tau_source_over_tau=q['tau_source_over_tau'], p16=q['p16'], p84=q['p84']))
    r3 = pd.DataFrame(r3)
    rows.append(dict(label="3. kSZ estimator: data-like τ / direct τ\n(moves τ, not y: effect on the T ratio)",
                     pts=[pt(x, SMARK[t], k == 'calibrated') for x, t, k in
                          zip(r3['tau_source_over_tau'], r3['target'], r3['kind'])],
                     bar=list(r3['tau_source_over_tau']), colour='C2'))
    notes.append(f"3. {os.path.basename(p)}: sim {ref}_*, scope range, range outer6, beam beam1.6, selection full, column "
                 "tau_source_over_tau; open markers: variant sham with tau_source datalike_recon_paper (paper-density "
                 "selection and tracers); filled: the calibrated variant (lensfit; lensfit_LRG_z3 for target LRG_z34) "
                 "with datalike_recon_cal. LRG_z34 serves LRG 3 and LRG 4. A data-like simulated tau higher by r lowers "
                 "the simulated temperature by r, so data / simulation of T rises by r; y is not changed.")
    texts.append(show('C3: ksz_ratio_sims_vel_tau_source_over_tau.csv', r3,
                      ['target', 'sim', 'variant', 'tau_source', 'tau_source_over_tau', 'p16', 'p84']))

    # 4a. dust at the headline scale: single-frequency y with the Planck-anchored spectrum / y map, v2 filter
    ar, p = read(cfg, 'dust_act_refit')
    files.append(p)
    a_samples = list(c['dust_act_samples'])
    a_light = list(c['dust_act_light_samples'])
    refmaps = sorted(set(ar['reference_map']), key=lambda m: (not m.startswith('nilc-fid'), m))
    r4a = []
    for s in a_samples + a_light:
        for m in refmaps:
            for case in (c['dust_act_case'], c['dust_act_compare_case']):
                q = one(ar[(ar['sample'] == s) & (ar['reference_map'] == m) & (ar['case'] == case)],
                        f'C4a: {s} {m} {case}')
                r4a.append(dict(sample=s, reference_map=m, case=case, sum_ratio=q['sum_ratio'],
                                sum_ratio_err=q['sum_ratio_err'], chi2=q['chi2_level1'], dof=q['dof_level1'],
                                bins=q['bins']))
    r4a = pd.DataFrame(r4a)
    main4 = r4a[(r4a['case'] == c['dust_act_case']) & r4a['sample'].isin(a_samples)]
    pts4 = []
    for _, q in r4a.iterrows():
        fid = q['reference_map'].startswith('nilc-fid')
        if q['case'] != c['dust_act_case']:
            pts4.append(pt(q['sum_ratio'], '|', colour='0.35', ms=7, dy=-0.25))
        elif q['sample'] in a_light:
            pts4.append(pt(q['sum_ratio'], SMARK[q['sample']], fid, colour='0.6'))
        else:
            pts4.append(pt(q['sum_ratio'], SMARK[q['sample']], fid))
    light_note = '; '.join(
        f"{SAMPLE_LABEL[s]} grey: fit chi2/dof {r4a.loc[(r4a['sample'] == s) & (r4a['case'] == c['dust_act_case']), 'chi2'].iloc[0]:.0f}"
        f"/{int(r4a.loc[(r4a['sample'] == s) & (r4a['case'] == c['dust_act_case']), 'dof'].iloc[0])}"
        for s in a_light)
    rows.append(dict(label="4a. Dust at the headline scale (v2 filter, 2.9-6')\n"
                           "single-frequency y (Planck-anchored dust) / y map",
                     pts=pts4, bar=list(main4['sum_ratio']), colour='C3',
                     note=f"LRG 1-4 in the bar; {light_note}; | on the bar: β free at T_d = 20 K"))
    notes.append(f"4a. {os.path.basename(p)}: case '{c['dust_act_case']}' (filled: fiducial reference map "
                 f"{refmaps[0]}; open: {refmaps[1]}), column sum_ratio (bins {main4['bins'].iloc[0]}), samples "
                 f"{a_samples} in the bar; {a_light} in grey outside the bar ({light_note}); case "
                 f"'{c['dust_act_compare_case']}' as small grey | ticks for comparison. Plotted as the ratio itself: "
                 "single-frequency y / y map > 1 would mean the y maps read low because of dust, and data / simulation "
                 "would rise by that factor.")
    texts.append(show('C4a: act_refit_amplitude.csv', r4a,
                      ['sample', 'reference_map', 'case', 'sum_ratio', 'sum_ratio_err', 'chi2', 'dof']))

    # 4b. dust at 5-15': six-band y / y map, 5' beam CAP, per fit x reference map
    da, p = read(cfg, 'dust_amplitude')
    files.append(p)
    fits = list(c['dust_cap_fits'])
    dmaps = sorted(set(da['reference_map']), key=lambda m: (not m.startswith('nilc-fid'), m))
    fcol = dict(zip(fits, ('C3', 'C9')))
    subs, r4b = [], []
    for f in fits:
        for m in dmaps:
            q = da[da['sample'].isin(c['tail_samples']) & (da['fit'] == f) & (da['reference_map'] == m)]
            expect_n(q, f'C4b: {f} {m}', len(c['tail_samples']))
            if q['sample'].duplicated().any():
                raise ValueError(f'C4b: duplicated samples for {f} {m}')
            fid = m.startswith('nilc-fid')
            subs.append(dict(label=f"{f}, {'fiducial' if fid else 'CIB-depr.'}", colour=fcol[f], filled=fid,
                             pts=[pt(x, SMARK[s], fid, colour=fcol[f]) for x, s in zip(q['sum_ratio'], q['sample'])],
                             bar=list(q['sum_ratio'])))
            r4b.append(q[['sample', 'reference_map', 'fit', 'sum_ratio', 'sum_ratio_err_fixed_beta_Td']])
    r4b = pd.concat(r4b)
    rows.append(dict(label="4b. Dust at 5-15' (5' beam apertures;\nnot the headline scale): six-band y / y map",
                     subs=subs, colour='C3'))
    notes.append(f"4b. {os.path.basename(p)}: sample in {c['tail_samples']}, fit in {fits} (colour), reference map "
                 f"{dmaps} (filled: fiducial; open: CIB-deprojected), column sum_ratio (apertures 5-15'); one thin bar "
                 "per fit x map. Plotted as is (a true y higher by s raises data / simulation by s). This is the "
                 "5' CAP comparison, not the R0 >= 2.875' v2-filter scale of the headline (row 4a).")
    texts.append(show('C4b: amplitude_cap5.csv', r4b, ['sample', 'reference_map', 'fit', 'sum_ratio',
                                                       'sum_ratio_err_fixed_beta_Td']))

    # 5. the data's cluster mask in the simulations: 1 / (y with the mask / y without)
    tsk, p = read(cfg, 'tail_stacks')
    files.append(p)
    r5 = []
    for s in c['tail_samples']:
        t = cfg['target'][s]
        fitn = 'lensfit_LRG_z3' if t == 'LRG_z34' else 'lensfit'
        q = tsk[(tsk['target'] == t) & snap_sim(tsk, ref) & (tsk['fit'] == fitn) & (tsk['selection'] == 'full')
                & (tsk['quantity'] == 'y_sum')]
        b = one(q[q['variant'] == 'base'], f'C5: {s} base')
        for v in c['mask_variants']:
            m = one(q[q['variant'] == v], f'C5: {s} {v}')
            r5.append(dict(sample=s, target=t, sim=m['sim'], fit=fitn, variant=v, y_sum_variant=m['value'],
                           y_sum_base=b['value'], factor=b['value'] / m['value']))
    r5 = pd.DataFrame(r5)
    rows.append(dict(label="5. The data's cluster mask, in the simulations\n(1 / (y with mask / y without), 3 densities)",
                     pts=[pt(x, SMARK[s], False) for x, s in zip(r5['factor'], r5['sample'])],
                     bar=list(r5['factor']), colour='C4'))
    notes.append(f"5. {os.path.basename(p)}: sim {ref}_*, target LRG_z1 / LRG_z2 / LRG_z34 (for LRG_z3), fit lensfit "
                 "(lensfit_LRG_z3 for LRG_z34), selection full, quantity y_sum; factor = value(base) / value(variant) "
                 f"for variant in {c['mask_variants']}.")
    texts.append(show('C5: tail_stacks.csv (y_sum)', r5,
                      ['sample', 'sim', 'fit', 'variant', 'y_sum_variant', 'y_sum_base', 'factor']))

    # 6. the mock sample's host-mass tail: y_ratio(variant) / y_ratio(base), mask variants excluded (row 5)
    hr, p1 = read(cfg, 'headline_range')
    mr, p2 = read(cfg, 'mass_tail_rows')
    files += [p1, p2]
    ext = list(c['tail_extreme_variants'])
    crit = {}
    r6, r6x, nobase = [], [], []
    for s in c['tail_samples']:
        hrow = one(hr[(hr['sample'] == s) & snap_sim(hr, ref) & (hr['map'] == 'nilc-fid') & (hr['fit'] == 'lensfit')],
                   f'C6: headline_range {s}')
        col = 'consistent_variants' if s in c['tail_consistent_samples'] else 'lensing_only_variants'
        crit[s] = col
        listed = str(hrow[col]).split()
        if 'base' not in listed:
            nobase.append(s)
        q = mr[(mr['sample'] == s) & (mr['sim'] == hrow['sim']) & (mr['map'] == 'nilc-fid') & (mr['fit'] == 'lensfit')]
        yb = one(q[q['variant'] == 'base'], f'C6: rows.csv {s} base')['y_ratio']
        for v in listed:
            if v in ext or v.startswith('mask'):
                continue
            m = one(q[q['variant'] == v], f'C6: rows.csv {s} {v}')
            r6.append(dict(sample=s, sim=m['sim'], criterion=col, variant=v, y_ratio=m['y_ratio'], y_ratio_base=yb,
                           factor=m['y_ratio'] / yb))
        for v in ext:
            m = one(q[q['variant'] == v], f'C6: rows.csv {s} {v}')
            r6x.append(dict(sample=s, sim=m['sim'], variant=v, in_criterion=v in listed, y_ratio=m['y_ratio'],
                            y_ratio_base=yb, factor=m['y_ratio'] / yb))
    r6, r6x = pd.DataFrame(r6), pd.DataFrame(r6x)
    lab_crit = '; '.join(
        f"{', '.join(SAMPLE_LABEL[s] for s in c['tail_samples'] if crit[s] == k)}: "
        f"{'lensing- and τ-consistent' if k == 'consistent_variants' else 'lensing criteria only'}"
        for k in dict.fromkeys(crit.values()))
    rows.append(dict(label=f"6. Host-mass tail of the mock sample\n(y_base / y_variant; no mask variants)\n{lab_crit}",
                     pts=[pt(x, SMARK[s], False) for x, s in zip(r6['factor'], r6['sample'])],
                     bar=list(r6['factor']), colour='C5',
                     note=(f"{', '.join(SAMPLE_LABEL[s] for s in nobase)}: base not in its own list" if nobase else '')))
    rows.append(dict(label="6'. Extremes: " + ', '.join(ext) + "\n(filled: passes the sample's criterion)",
                     pts=[pt(x, SMARK[s], bool(i), colour='0.45') for x, s, i in
                          zip(r6x['factor'], r6x['sample'], r6x['in_criterion'])],
                     bar=list(r6x['factor']), colour='C5', light=True))
    notes.append(f"6. {os.path.basename(p1)} (sim {ref}_*, map nilc-fid, fit lensfit): the variant names of column "
                 + '; '.join(f"{s}: {crit[s]}" for s in c['tail_samples'])
                 + f"; their y_ratio (data / simulation) from {os.path.basename(p2)} (same sim, map, fit); factor = "
                 "y_ratio(variant) / y_ratio(base) = y_sim(base) / y_sim(variant). Variants whose name starts with "
                 "'mask' are left out (the mask is row 5; the mask combinations repeat their unmasked variants plus "
                 f"the mask). The extreme variants {ext} (centrals only and the two 1e14 host caps, FoF and M500c) are "
                 "shown apart in a lighter row 6', filled where they pass the sample's criterion. Samples whose own "
                 f"'base' is not in their list: {nobase} (no tick at 1 for them). FLAMINGO L1_m9 only; the other two "
                 "runs are in headline_range.csv.")
    texts.append(show('C6: rows.csv, listed variants (mask variants and extremes left out)', r6,
                      ['sample', 'sim', 'criterion', 'variant', 'y_ratio', 'y_ratio_base', 'factor']))
    texts.append(show("C6': rows.csv, extreme variants", r6x,
                      ['sample', 'sim', 'variant', 'in_criterion', 'y_ratio', 'y_ratio_base', 'factor']))

    # gap band from headline.csv: base y_ratio of the gap samples, the FLAMINGO runs, lensfit, nilc-fid
    h, ph = read(cfg, 'headline')
    files.append(ph)
    hg = pd.concat([one(h[(h['sample'] == s) & snap_sim(h, f) & (h['variant'] == 'base') & (h['fit'] == 'lensfit')
                          & (h['map'] == 'nilc-fid')], f'C gap: {s} {f}').to_frame().T
                    for s in c['gap_samples'] for f in cfg['fig_a']['sims']])
    y_lo, y_hi = float(hg['y_ratio'].min()), float(hg['y_ratio'].max())
    g_lo, g_hi = 1 / y_hi, 1 / y_lo
    notes.append(f"Gap band: {os.path.basename(ph)}, variant base, fit lensfit, map nilc-fid, samples "
                 f"{c['gap_samples']}, sims {cfg['fig_a']['sims']}: y_ratio {y_lo:.4f}-{y_hi:.4f}, so the factor "
                 f"needed is {g_lo:.3f}-{g_hi:.3f}.")
    texts.append(show('C gap band: headline.csv base', hg, ['sample', 'sim', 'variant', 'y_ratio']))

    n = len(rows)
    fig, ax = plt.subplots(figsize=(11.5, 8.6))
    ax.axvspan(g_lo, g_hi, color='0.86', zorder=0)
    ax.text(np.sqrt(g_lo * g_hi), n - 0.3,
            f"factor needed to close the y gap\n(base data / simulation y\n= {y_lo:.2f}-{y_hi:.2f}, LRG 1-3: "
            f"{g_lo:.1f}-{g_hi:.1f})", ha='center', va='center', fontsize=7, color='0.2')
    ax.axvline(1, color='k', lw=0.8)

    def draw_pts(pts: List[Dict], y0: float) -> None:
        for q in pts:
            x = q['x']
            y = y0 + q['dy']
            xc = min(max(x, lo * 1.01), hi * 0.99)
            if q['marker'] == '|':
                ax.plot([xc], [y], marker='|', ms=q['ms'], mew=1, color=q['colour'], ls='none')
            else:
                ax.plot([xc], [y], marker=q['marker'], ms=q['ms'], mew=0.9, color=q['colour'], ls='none',
                        mfc=q['colour'] if q['filled'] else 'white')
            if x < lo or x > hi:
                ax.annotate(f'{x:.2f}', xy=(xc, y), xytext=(xc * (1.13 if x < lo else 0.87), y),
                            fontsize=6, va='center', ha='left' if x < lo else 'right',
                            arrowprops=dict(arrowstyle='->', lw=0.6, color='0.3'))

    def draw_bar(vals: Sequence[float], y: float, h: float, colour: str, alpha: float, hatch=None) -> None:
        v = np.asarray(vals, dtype=float)
        a, b = max(v.min(), lo), min(v.max(), hi)
        ax.barh(y, b - a if b > a else 0.004 * a, left=a, height=h, color=colour if hatch is None else 'none',
                alpha=alpha, lw=0.8 if hatch else 0, edgecolor=colour, hatch=hatch)

    for k, row in enumerate(rows):
        y = n - 1 - k
        if 'subs' in row:
            ns = len(row['subs'])
            for j, sb in enumerate(row['subs']):
                yy = y + 0.33 - j * (0.66 / (ns - 1))
                draw_bar(sb['bar'], yy, 0.13, sb['colour'], 0.45 if sb['filled'] else 0.9,
                         hatch=None if sb['filled'] else '////')
                draw_pts(sb['pts'], yy)
                b = np.asarray(sb['bar'], dtype=float)
                ax.text(hi * 0.985, yy, f"{sb['label']}: {b.min():.2f}-{b.max():.2f}", fontsize=6.3, ha='right',
                        va='center', color='0.15')
            continue
        draw_bar(row['bar'], y, 0.34, row['colour'], 0.35 if row.get('light') else 0.7)
        draw_pts(row['pts'], y + 0.25)
        for j, (x, tag) in enumerate(sorted(row.get('tags', []))):
            ax.text(x, y + 0.36, tag, fontsize=6, ha='right' if j == 0 else 'left', va='bottom', color='0.2')
        b = np.asarray(row['bar'], dtype=float)
        ax.text(hi * 0.985, y, f'{b.min():.2f}-{b.max():.2f}', fontsize=7, ha='right', va='center', color='0.2')
        if row.get('note'):
            ax.text(lo * 1.02, y - 0.3, row['note'], fontsize=6, ha='left', va='center', color='0.3')
    ax.set_xscale('log')
    ax.set_xlim(lo, hi)
    ticks = [t for t in (0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5, 2, 2.5, 3, 3.5) if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f'{t:g}' for t in ticks])
    ax.minorticks_off()
    ax.set_yticks(range(n))
    ax.set_yticklabels([row['label'] for row in reversed(rows)], fontsize=7.3)
    ax.set_ylim(-0.6, n - 0.05)
    ax.set_xlabel('factor by which the effect could change data / simulation of y (row 3: of the temperature)')
    handles = [Line2D([], [], color='0.15', marker=SMARK[k], ls='none', mfc='white', ms=4.5, label=SAMPLE_LABEL[k])
               for k in ('LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS')]
    handles[2].set_label('LRG 3 (row 3: LRG 3-4)')
    handles += [Line2D([], [], color='0.15', marker='o', ls='none', mfc='0.15', ms=4.5,
                       label='filled: row 3 calibrated sample; rows 4a, 4b fiducial map; row 6\' passes'),
                Line2D([], [], color='0.15', marker='o', ls='none', mfc='white', ms=4.5,
                       label='open: row 3 paper density; rows 4a, 4b CIB-deprojected map'),
                Line2D([], [], color='C3', lw=4, alpha=0.6, label='row 4b: six (red), six_cmb (cyan)'),
                Line2D([], [], color='0.15', marker='o', ls='none', mfc='white', ms=4.5,
                       label='row 2: strict isolation; diamond: within ±10 R500c'),
                Line2D([], [], color='0.15', marker='|', ms=8, ls='none', label='row 1: nine bins / outer six')]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.07), fontsize=6.8, frameon=False, ncol=3,
              title='ticks: per-sample / per-case values; bar: their range', title_fontsize=6.8)
    ax.set_title(f"Validation chain: how far each check could move data / simulation (y over R0 ≥ {cfg['r0_min']}', "
                 f"{FILTER}; rows 3, 5, 6: FLAMINGO L1_m9)", fontsize=9.5)
    fig.tight_layout()
    mark_provisional(fig)
    src = {'files': files, 'selection': '\n'.join(f'- {x}' for x in notes), 'rows': '\n\n'.join(texts)}
    return fig, src


##################################################################################
# D: scale dependence

def figure_d(cfg: Dict) -> Tuple[plt.Figure, Dict]:
    """Data / simulation of y per radial bin (v2 filter) and per 5' compensated aperture (Planck-anchored dust)."""
    dp, pdp = read(cfg, 'data_profiles')
    sp, psp = read(cfg, 'sim_profiles')
    pa, ppa = read(cfg, 'dust_per_aperture')
    ref, samples, maps, r0 = cfg['reference_sim'], cfg['fig_d']['samples'], cfg['maps'], cfg['r0_min']
    lv = cfg['lensfit_variant']
    left = []
    for s in samples:
        sim = sp[(sp['target'] == cfg['target'][s]) & snap_sim(sp, ref) & (sp['variant'] == lv[s])
                 & (sp['beam'] == 'beam1.6') & (sp['selection'] == 'full')][['sim', 'R0', 'y']]
        for m in maps:
            dat = dp[(dp['sample'] == s) & (dp['selection'] == 'full') & (dp['map'] == m)][['R0', 'y', 'y_err']]
            j = dat.merge(sim, on='R0', suffixes=('_data', '_sim'), validate='one_to_one')
            if len(j) != 9:
                raise ValueError(f'D: {s} {m}: {len(j)} matched bins, expected 9')
            j.insert(0, 'sample', s)
            j.insert(1, 'map', m)
            j['ratio'] = j['y_data'] / j['y_sim']
            j['ratio_err_data'] = j['y_err'] / j['y_sim']
            left.append(j)
    left = pd.concat(left)
    if left['sim'].map(sim_family).ne(ref).any() or left.groupby(['sample', 'map'])['sim'].nunique().ne(1).any():
        raise ValueError('D: the simulated profiles do not come from one simulation per sample')
    # the outer sums must reproduce headline.csv's base y_ratio (same data, same calibrated simulated stack)
    h, ph = read(cfg, 'headline')
    sums_check = []
    for s in samples:
        g = left[(left['sample'] == s) & (left['map'] == 'nilc-fid') & (left['R0'] >= r0 - 1e-9)]
        expect_n(g, f'D: {s} outer bins', 6)
        mine = g['y_data'].sum() / g['y_sim'].sum()
        hb = one(h[(h['sample'] == s) & (h['sim'] == g['sim'].iloc[0]) & (h['variant'] == 'base')
                   & (h['fit'] == 'lensfit') & (h['map'] == 'nilc-fid')], f'D: headline {s} base')
        if not np.isclose(mine, hb['y_ratio'], rtol=1e-4):
            raise AssertionError(f'D: {s} sum ratio {mine:.6f} != headline.csv base y_ratio {hb["y_ratio"]:.6f}')
        sums_check.append(f"{s} {mine:.6f} vs {hb['y_ratio']:.6f}")
    right = pa[pa['sample'].isin(samples) & snap_sim(pa, ref)
               & (pa['variant'] == pa['sample'].map(lv.get)) & pa['data_source'].isin(cfg['fig_d']['sources'])]
    for s in samples:
        for src_ in cfg['fig_d']['sources']:
            g = right[(right['sample'] == s) & (right['data_source'] == src_)]
            if g.empty or g['R_arcmin'].duplicated().any():
                raise ValueError(f'D: per_aperture {s} {src_}: {len(g)} rows or duplicated apertures')
    ls = {'six': '-', 'six_cmb': '--', 'nilc-fid': ':', 'nilc-cib_b1.6_T24.0': '-.'}
    slab = {'six': 'six-band (Planck-anchored), six', 'six_cmb': 'six-band + CMB term, six_cmb',
            'nilc-fid': 'fiducial y map, nilc-fid', 'nilc-cib_b1.6_T24.0': 'CIB-deprojected, nilc-cib_b1.6_T24.0'}
    scol = dict(zip(samples, ('C0', 'C1', 'C2')))
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(12.5, 5.0), sharey=True, gridspec_kw={'width_ratios': [1, 1.15]})
    axl.axvspan(0.7, r0 - 0.3125, color='0.88', zorder=0)
    axl.text(0.75, 1.72, f"R0 < {r0}': outside the sums;\ninner bins dust-dominated", fontsize=7, va='top', color='0.25')
    for (s, m), g in left.groupby(['sample', 'map'], sort=False):
        dx = (samples.index(s) - 1) * 0.04 + (0.015 if m != maps[0] else 0)
        axl.errorbar(g['R0'] + dx, g['ratio'], yerr=g['ratio_err_data'], color=scol[s], ls=ls[m], marker='o', ms=3,
                     lw=1, capsize=1.5)
    for (s, src_), g in right.groupby(['sample', 'data_source'], sort=False):
        g = g.sort_values('R_arcmin')
        dx = (samples.index(s) - 1) * 0.12 + (cfg['fig_d']['sources'].index(src_) - 1.5) * 0.06
        axr.errorbar(g['R_arcmin'] + dx, g['ratio'], yerr=g['ratio_err_data'], color=scol[s], ls=ls[src_], marker='o',
                     ms=3, lw=1, capsize=1.5)
    for ax in (axl, axr):
        ax.axhline(1, color='k', lw=0.7)
        ax.axhline(0, color='0.6', lw=0.5)
    axl.set_xlim(0.7, 6.3)
    axl.set_ylim(-0.8, 1.8)
    axr.set_xlim(4.3, 15.7)
    axl.set_xlabel("R0 [arcmin]")
    axr.set_xlabel("R [arcmin]")
    axl.set_ylabel('data / simulation of y')
    axl.set_title(f"{FILTER}, per radial bin, 1.6' beam\nover lensing-calibrated FLAMINGO L1_m9", fontsize=9)
    axr.set_title("compensated aperture (CAP), 5' beam, R = 5-15'\nover lensing-calibrated FLAMINGO L1_m9", fontsize=9)
    hs = [Line2D([], [], color=scol[s], lw=2, label=SAMPLE_LABEL[s]) for s in samples]
    hl = [Line2D([], [], color='0.3', ls=ls[m], label=MAP_LABEL[m]) for m in maps]
    hr = [Line2D([], [], color='0.3', ls=ls[k], label=slab[k]) for k in cfg['fig_d']['sources']]
    axl.legend(handles=hs + hl, fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.13), frameon=False, ncol=2)
    axr.legend(handles=hs + hr, fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.13), frameon=False, ncol=2)
    fig.text(0.5, -0.07, "The two panels use different filters and beams (left: the v2 filter (DSigma_lensing) at the "
             "1.6' beam; right: compensated apertures at a common 5' beam) and are not one continuous profile. "
             "Error bars: data only.", ha='center', va='top', fontsize=8, wrap=True)
    fig.suptitle('Data / simulation of y against angular scale', fontsize=10)
    fig.tight_layout()
    mark_provisional(fig)
    t1 = show('D left: data profiles / simulated profiles', left,
              ['sample', 'map', 'R0', 'y_data', 'y_err', 'sim', 'y_sim', 'ratio', 'ratio_err_data'])
    t2 = show('D right: per_aperture.csv', right.sort_values(['sample', 'data_source', 'R_arcmin']),
              ['sample', 'sim', 'variant', 'data_source', 'R_arcmin', 'ratio', 'ratio_err_data'])
    src = {'files': [pdp, psp, ppa],
           'selection': (
               f"Left (DERIVED per-bin ratio): data y from {os.path.basename(pdp)} (selection full, map in {maps}, "
               f"nine R0 bins, error y_err = diagonal of the jackknife covariance) over the simulated y of "
               f"{os.path.basename(psp)} (target LRG_z1 / LRG_z2 / LRG_z34, sim {ref}_*, variant lensfit "
               "(lensfit_LRG_z3 for LRG_z3), beam beam1.6, selection full); ratio_err_data = y_err / y_sim (data "
               f"only). Asserted at run time: the sums over R0 >= {r0} (nilc-fid) reproduce {os.path.basename(ph)} "
               f"base y_ratio to 1e-4 ({'; '.join(sums_check)}). Right: "
               f"{os.path.basename(ppa)}, sample in {samples}, sim {ref}_*, variant lensfit (lensfit_LRG_z3 for "
               f"LRG_z3), data_source in {cfg['fig_d']['sources']}; columns R_arcmin, ratio, ratio_err_data."),
           'rows': t1 + '\n\n' + t2}
    src['files'].append(ph)
    return fig, src


##################################################################################
# Run

STEMS = {'a': 'tsz_overview_a_data_over_sim', 'b': 'tsz_overview_b_temperature',
         'c': 'tsz_overview_c_validation_chain', 'd': 'tsz_overview_d_scale'}
FUNCS = {'a': figure_a, 'b': figure_b, 'c': figure_c, 'd': figure_d}


def sources_md(srcs: Dict[str, Dict], cfg: Dict) -> str:
    """The sources file: per figure, the files, the row selections and the rows plotted."""
    out = ['# Sources of the tSZ overview figures', '',
           f"Written by desi/spec_Y3/tsz_summary_figures.py (config {cfg['_config_path']}, commit {R._git_commit()}). "
           "Provisional. Every plotted number is read from the tables below at run time; DERIVED marks a ratio or sum "
           "formed here from table entries.", '']
    for k, s in srcs.items():
        out += [f'## {STEMS[k]}', '', 'Files:', ''] + [f'- `{p}`' for p in s['files']] + ['', 'Selection:', '',
                                                                                           s['selection'], '',
                                                                                           'Rows plotted:', '', '```',
                                                                                           s['rows'], '```', '']
    return '\n'.join(out)


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description='Overview figures of the tSZ project from existing tables')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--figures', nargs='+', default=list(STEMS), choices=list(STEMS))
    p.add_argument('--no-copy', action='store_true', help='do not copy to output.figure_copy_dir')
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    out = cfg['output']
    root = out['out_dir']
    copy_dir = None if a.no_copy else out.get('figure_copy_dir')
    written, srcs = [], {}
    for k in a.figures:
        fig, srcs[k] = FUNCS[k](cfg)
        written += save_figure(fig, os.path.join(root, STEMS[k]), root, copy_dir, int(out.get('dpi', 200)))
    # a partial run writes its own sources file and leaves the full one alone
    tag = '' if sorted(a.figures) == sorted(STEMS) else '_' + ''.join(sorted(set(a.figures)))
    md = os.path.join(root, f'summary_figures_sources{tag}.md')
    R.write_text(md, root, sources_md(srcs, cfg))
    written.append(md)
    if copy_dir:
        shutil.copy2(md, os.path.join(copy_dir, os.path.basename(md)))
        written.append(os.path.join(copy_dir, os.path.basename(md)))
    print('\nwritten:\n' + '\n'.join(written))


if __name__ == '__main__':
    main()
