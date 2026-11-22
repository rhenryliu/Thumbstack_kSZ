"""
tsz_cluster_check.py
Known-answer test of the tSZ amplitude on ACT DR5 clusters ("Unit I"): the stacked v2-filter
(`DSigma_lensing`) profile measured at the clusters (make_tsz_stacks_yaml.py on the catalogue of
make_tsz_cluster_catalog.py) against the mean of the per-cluster Arnaud et al. (2010) predictions
over the same clusters (tsz_cluster_model.py).

    python -u tsz_cluster_check.py -p configs/tsz/cluster_check_act_dr5.yaml [--nproc P]

For every run (map and mask), selection and model variant:

- the clusters kept are those of tsz_stack.object_mask with ``outlier: 'none'`` (ThumbStack's
  point-source test on the largest aperture, ``abs(filtmask[:, -1]) < 1``; the outlier cut would
  remove the brightest clusters, whose y spans a factor of about 50) that are in the selection,
  have finite filter values and a finite model;
- data and model means over those clusters, and a joint bootstrap over clusters
  (tsz_stack.bootstrap: the same resampled clusters for data and model);
- the amplitude A = data / model by generalised least squares, first with the bootstrap covariance
  C_d of the data mean, then with C_r, the bootstrap covariance of d - A0 m (A0 the first pass),
  which keeps the cluster-to-cluster spread that the model follows out of the error. A's error is
  the standard deviation of the per-resample GLS amplitudes (the formal GLS error is also written);
  chi2 = h (d - A m)^T C_r^-1 (d - A m) with the Hartlap factor h, nbin - 1 degrees of freedom, and
  its PTE (the test of the shape). Over all nine bins and over R0 >= ``fit_ranges`` (2.875').
  Runs with fewer than ``min_clusters`` clusters report the count only.

Also written: the catalogue-level check of the model (its central y, times f_rel, against
``fixed_y_c`` x 1e-4 for clusters with theta500 within ``yc_check.theta500_range`` of the 2.4'
reference filter scale of Hilton et al. 2021, where the filter-mismatch function Q is about 1),
and, from ``centre_flags``, the number of selected clusters with a flagged pixel at the centre
(e.g. the DR6.02 NILC ``ilc_subtracted_mask``), which also define extra selections ``{sel}_no{flag}``.

Outputs in ``output.dir``: ``cluster_check_summary.csv`` (one line per run, selection and variant),
``cluster_check.md`` (tables and what the test can and cannot show), ``cluster_check_profiles.npz``
(means, covariances, and the per-cluster data and model of the primary variant),
``cluster_check.png`` / ``.pdf``, copied to ``output.figure_copy_dir`` (formatted with the run
date).
"""

import argparse
import datetime
import json
import os
import shutil
import sys
from typing import Dict, List, Optional, Sequence, Tuple

if __name__ == '__main__':
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

CAVEATS = """\
What this test can and cannot show:

- It tests the amplitude chain of the tSZ pipeline (map units, the 1.6' beam, the v2 filter
  `DSigma_lensing`, the driver and the stacking) on objects whose y is about a thousand times that
  of a DESI galaxy and is known independently. A factor of 3 (the data/simulation deficit of the
  galaxy stacks) would be unmistakable here; agreement at the 10-20% level is the expectation.
- It is not independent of ACT: the clusters were found, and their masses estimated, from ACT data
  (DR5, 98 and 150 GHz, a multi-frequency matched filter), here measured on different maps (the
  DR6.02 NILC y maps) through a different pipeline.
- The masses come from the SZ signal itself through the Arnaud et al. (2010) scaling relation
  (Hilton et al. 2021, eq. 5). M500cUncorr is the mass that relation assigns to the measured
  signal, before the mass-function (Eddington) correction, so the catalogue's own model
  (`hilton_eq5`) should reproduce the signal at the 2.4' filter scale by construction, apart from
  noise and the intrinsic scatter; the full A10 profile (`upp`) differs from it by a mass-dependent
  factor (the table "upp over hilton_eq5" below).
- Selection (Eddington) bias, by variant. For the primary mass, M500cUncorr, the mass is inferred
  from the same noise-boosted DR5 signal that put the cluster above the S/N cut, so the boost largely
  cancels in data / model, to the extent that the DR5 noise and the DR6.02 NILC noise at the cluster
  are correlated (shared ACT data); it does not cancel where they are independent. For M500c (the
  mass-function corrected mass) the boost does not cancel: S/N-selected clusters are measured above
  the signal of their corrected masses, most at low S/N.
- The relativistic factor f_rel is the cluster finder's single-frequency value (nemo's calcFRel at
  148 GHz); for the multi-frequency NILC y map it is only approximately right (about 1-2%).
- The pixel window: whether the NILC pixel values carry the 0.5' pixel window is not known (about
  1-2% on A), bracketed by the `interp` and `pixwin_interp` variants (ThumbStack's bilinear
  interpolation onto the stamp is in both and is certain).
- Not modelled: miscentring of the SZ position; the scatter of real profiles about the universal
  profile (cool cores, mergers); the narrowing in RA of the CAR pixel away from the equator (by
  cos(dec); the model assumes square 0.5' pixels: through the real driver, a 2' Gaussian at dec
  -50 deg comes out 2.7% above the `interp` model in the 1' bin, 0.2% at 2.875' and under 0.05%
  beyond, against 0.1% at the equator, tests/test_tsz_cluster_check.py; so well under 1% on A over
  R0 >= 2.875' and up to about 1% over nine bins); the individual sub-pixel position of each cluster (only the
  mean is modelled); and point sources subtracted from the NILC inputs near cluster centres
  (``centre_flags``).
"""


##################################################################################
# Statistics

def gls_amplitude(d: np.ndarray, m: np.ndarray, cov: np.ndarray, h: float = 1.) -> Tuple[float, float]:
    """A = m^T C^-1 d / m^T C^-1 m and its formal error 1 / sqrt(h m^T C^-1 m)."""
    ci_m = np.linalg.solve(cov, m)
    den = float(m @ ci_m)
    return float(d @ ci_m) / den, float(1. / np.sqrt(h * den))


def fit_amplitude(d_boot: np.ndarray, m_boot: np.ndarray, d: np.ndarray, m: np.ndarray,
                  bins: np.ndarray) -> Dict:
    """Two-pass GLS amplitude with bootstrap covariances (module docstring).

    Args:
        d_boot, m_boot: (n_boot, nbin) resampled data and model means (the same resamples).
        d, m: (nbin,) data and model means.
        bins: Boolean or index array of the bins fitted.

    Returns:
        Dict with A, A_err (bootstrap), A_err_formal, chi2, dof, pte, hartlap, n_bins, A0 (first
        pass), the plain ratio R = sum(d) / sum(m) over the bins with its bootstrap error R_err,
        and the per-bin ratio d / m with its bootstrap error.

    Raises:
        ValueError: If a bootstrap covariance is singular, not positive definite or
            ill-conditioned (tsz_stack.covariance_ok).
    """
    d_b, m_b, dd, mm = d_boot[:, bins], m_boot[:, bins], d[bins], m[bins]
    p = dd.size
    n_boot = len(d_b)
    h = tsz_stack.hartlap(n_boot, p)
    cov_d = tsz_stack.sample_covariance(d_b)
    for name, cov in (('data', cov_d),):
        ok, why = tsz_stack.covariance_ok(cov)
        if not ok:
            raise ValueError(f"[tsz_cluster_check] the bootstrap covariance of the {name} mean {why}")
    a0, _ = gls_amplitude(dd, mm, cov_d, h)
    cov_r = tsz_stack.sample_covariance(d_b - a0 * m_b)
    ok, why = tsz_stack.covariance_ok(cov_r)
    if not ok:
        raise ValueError(f"[tsz_cluster_check] the bootstrap covariance of data - A0 model {why}")
    a, a_err_formal = gls_amplitude(dd, mm, cov_r, h)
    ci = np.linalg.inv(cov_r)
    a_b = np.einsum('bi,ij,bj->b', m_b, ci, d_b) / np.einsum('bi,ij,bj->b', m_b, ci, m_b)
    r = dd - a * mm
    chi2 = float(h * r @ ci @ r)
    dof = p - 1
    ratio_b = d_b / m_b
    plain_b = d_b.sum(axis=1) / m_b.sum(axis=1)
    return {'A': a, 'A_err': float(np.std(a_b, ddof=1)), 'A_err_formal': a_err_formal, 'A0': a0,
            'R': float(dd.sum() / mm.sum()), 'R_err': float(np.std(plain_b, ddof=1)),
            'chi2': chi2, 'dof': dof, 'pte': float(stats.chi2.sf(chi2, dof)), 'hartlap': h, 'n_bins': p,
            'ratio': dd / mm, 'ratio_err': np.std(ratio_b, axis=0, ddof=1)}


def stack_with_model(data: np.ndarray, model: np.ndarray, n_boot: int, seed: int, nproc: int = 1) -> Dict:
    """Means of data and model over the same clusters and their joint bootstrap.

    Args:
        data, model: (n, nbin) per-cluster values.
        n_boot, seed, nproc: tsz_stack.bootstrap.

    Returns:
        Dict with d, m (nbin,), d_boot, m_boot (n_boot, nbin) and cov_d (nbin, nbin).
    """
    n, nbin = data.shape
    X = np.concatenate([data, model], axis=1)
    W = np.ones((n, 2))
    boot = tsz_stack.bootstrap(X, W, n_boot, seed, nproc=nproc)    # (n_boot, 2, nbin)
    return {'d': data.mean(axis=0), 'm': model.mean(axis=0), 'd_boot': boot[:, 0], 'm_boot': boot[:, 1],
            'cov_d': tsz_stack.sample_covariance(boot[:, 0])}


##################################################################################
# Inputs

def _fmt(template: str, **kw) -> str:
    return template.format(**kw)


def centre_values(path: str, ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    """Pixel values of a CAR map at the nearest pixel to each position (memory-mapped, scaled by
    BSCALE/BZERO; NaN off the map: in RA too, unless the map spans the full 360 deg, where RA wraps).
    Only the pixels read are loaded."""
    from astropy.io import fits
    out = np.full(len(ra), np.nan)
    with fits.open(path, memmap=True, do_not_scale_image_data=True) as f:
        h, d = f[0].header, f[0].data
        if d.ndim == 3:
            d = d[0]
        bz, bs = h.get('BZERO', 0.), h.get('BSCALE', 1.)
        ny, nx = d.shape
        x = (h['CRPIX1'] - 1) + (((np.asarray(ra) - h['CRVAL1'] + 180.) % 360.) - 180.) / h['CDELT1']
        y = (h['CRPIX2'] - 1) + (np.asarray(dec) - h['CRVAL2']) / h['CDELT2']
        ix, iy = np.round(x).astype(int), np.round(y).astype(int)
        if abs(abs(nx * h['CDELT1']) - 360.) < 1e-6 * 360.:
            ix = ix % nx   # a full-sky map: RA wraps
        for i in range(len(ra)):
            if 0 <= iy[i] < ny and 0 <= ix[i] < nx:
                out[i] = float(d[iy[i], ix[i]]) * bs + bz
    return out


def chance_rate(path: str, footprint: str, n: int = 20000, seed: int = 1, threshold: float = 0.,
                footprint_min: float = 0.99) -> Tuple[float, int]:
    """Fraction of random pixels inside a footprint (value >= footprint_min) where a flag map exceeds
    threshold: the chance rate of a centre flag. Both maps share the CAR pixelisation (checked)."""
    from astropy.io import fits
    rng = np.random.default_rng(seed)
    with fits.open(path, memmap=True, do_not_scale_image_data=True) as f, \
            fits.open(footprint, memmap=True, do_not_scale_image_data=True) as g:
        d, hd = f[0].data, f[0].header
        fp, hf = g[0].data, g[0].header
        if d.shape != fp.shape or any(hd[k] != hf[k] for k in ('CDELT1', 'CDELT2', 'CRPIX1', 'CRPIX2')):
            raise ValueError(f"{path} and {footprint} have different pixelisations")
        bz, bs = hd.get('BZERO', 0.), hd.get('BSCALE', 1.)
        fbz, fbs = hf.get('BZERO', 0.), hf.get('BSCALE', 1.)
        ny, nx = d.shape
        hit = inside = 0
        for _ in range(n):
            y, x = rng.integers(0, ny), rng.integers(0, nx)
            if float(fp[y, x]) * fbs + fbz < footprint_min:
                continue
            inside += 1
            hit += float(d[y, x]) * bs + bz > threshold
    return (hit / inside if inside else np.nan), inside


def check_model_provenance(model: Dict, mmeta: Dict, sidecar: str, clusters: Dict) -> None:
    """The model must have been built on this sidecar (same real path) with the same cluster names in
    the same order, and have one row per catalogue row.

    Raises:
        ValueError: Otherwise.
    """
    n_rows = len(clusters['row'])
    if model['profiles'].shape[-2] != n_rows:
        raise ValueError(f"model has {model['profiles'].shape[-2]} rows, the catalogue {n_rows}")
    if os.path.realpath(str(mmeta.get('sidecar', ''))) != os.path.realpath(sidecar):
        raise ValueError(f"the model was built on {mmeta.get('sidecar')}, not {sidecar}")
    names = np.asarray(model.get('names', []), dtype=str)
    if names.shape != (n_rows,) or not np.array_equal(names, np.asarray(clusters['name'], dtype=str)):
        raise ValueError("the model's cluster names differ from the sidecar's (or are in another order)")


def model_index(model_meta: Dict, variant: Dict) -> Tuple[int, int, int, int]:
    """Indices (mass, amplitude, truncation, window) of a variant in the model arrays."""
    ax = model_meta['axes']
    return (ax['masses'].index(variant['mass']), ax['amplitudes'].index(variant['amplitude']),
            [float(t) for t in ax['truncations']].index(float(variant['truncation'])),
            ax['windows'].index(variant['window']))


def variant_label(v: Dict) -> str:
    return f"{v['mass']}_{v['amplitude']}_t{float(v['truncation']):g}_{v['window']}" + ('_frel' if v['f_rel'] else '')


##################################################################################
# Run

def run(cfg: dict, nproc: int = 1, today: Optional[datetime.date] = None) -> Dict:
    """The comparison of one config (module docstring); returns the summary rows."""
    from make_tsz_cluster_catalog import read_sidecar
    root = cfg['output']['root']
    out_dir = cfg['output']['dir']
    check_inside(os.path.join(out_dir, 'x'), root)
    inp = cfg['inputs']
    clusters = read_sidecar(inp['sidecar'])
    n_rows = len(clusters['row'])
    with np.load(inp['model'], allow_pickle=False) as f:
        model = {k: f[k] for k in f.files}
    mmeta = json.loads(str(model['meta']))
    check_model_provenance(model, mmeta, inp['sidecar'], clusters)
    R0 = model['R0']
    primary = dict(cfg['primary'])
    variants = [primary] + [dict(primary, **v) for v in cfg.get('variants', [])]
    labels = [variant_label(v) for v in variants]
    err = cfg['errors']
    fit_ranges = {k: R0 >= float(v) - 1e-9 for k, v in cfg['fit_ranges'].items()}

    # selections, plus the centre-flag variants
    sels = {}
    for s in cfg['selections']:
        keep, smeta = tsz_stack.load_selection(_fmt(inp['selection_template'], sel=s, tsz_root=root), n_rows)
        sels[s] = keep
    flags, chance = {}, {}
    for name, spec in (cfg.get('centre_flags') or {}).items():
        v = centre_values(spec['path'], clusters['RADeg'], clusters['decDeg'])
        flags[name] = np.isfinite(v) & (v > float(spec.get('threshold', 0.)))
        if spec.get('chance'):
            ch = spec['chance']
            chance[name] = chance_rate(spec['path'], ch['footprint'], int(ch.get('n', 20000)), int(ch.get('seed', 1)),
                                       float(spec.get('threshold', 0.)))
        for s in spec.get('selections', []):
            sels[f"{s}_no{name}"] = sels[s] & ~flags[name]

    rows, profiles = [], {}
    count_lines = []
    for run_cfg in cfg['runs']:
        tag = f"{run_cfg['map_tag']}/{run_cfg['mask_tag']}"
        path = _fmt(inp['filtering_template'], tsz_root=root, **run_cfg)
        fl = tsz_stack.load_filtering(path)
        if fl['N'] != n_rows or not np.allclose(fl['RApArcmin'], R0, rtol=0., atol=1e-12):
            raise ValueError(f"{path}: {fl['N']} rows / radii {fl['RApArcmin']} do not match the model")
        if fl['RApEdgesArcmin'] is None or not np.allclose(fl['RApEdgesArcmin'], model['edges'], rtol=0., atol=1e-9):
            raise ValueError(f"{path}: bin edges {fl['RApEdgesArcmin']} differ from the model's {model['edges']}")
        if os.path.realpath(fl['meta'].get('catalogue_file', '')) != os.path.realpath(inp['catalogue']):
            raise ValueError(f"{path} was made on {fl['meta'].get('catalogue_file')}, not {inp['catalogue']}")
        for s in cfg['selections']:   # the selection files belong to the filtered catalogue (path, size, mtime)
            tsz_stack.load_selection(_fmt(inp['selection_template'], sel=s, tsz_root=root), n_rows, fl['meta'])
        filt = fl['filtmap']
        # a row of exact zeros is an object ThumbStack did not filter (overlap flag 0; this fork sets the flag to 1
        # for all, so none is expected): never a measurement
        unfiltered = np.all(filt == 0., axis=1) & np.all(fl['filtmask'] == 0., axis=1)
        base = (tsz_stack.object_mask(fl['filtmask'][:, -1], filt, outlier='none') & np.all(np.isfinite(filt), axis=1)
                & ~unfiltered)
        if unfiltered.any():
            print(f"[check] {tag}: {int(unfiltered.sum())} rows not filtered (all zeros), left out")
        count_lines.append((tag, int(base.sum()), {s: int((base & k).sum()) for s, k in sels.items()},
                            {s: int(k.sum()) for s, k in sels.items()}))
        for s, ksel in sels.items():
            for iv, (v, lab) in enumerate(zip(variants, labels)):
                im, ia, it, iw = model_index(mmeta, v)
                mod = model['profiles'][im, ia, it, iw]
                if v['f_rel']:
                    mod = mod * model['f_rel'][im][:, None]
                keep = base & ksel & np.all(np.isfinite(mod), axis=1)
                n = int(keep.sum())
                row = {'map_tag': run_cfg['map_tag'], 'mask_tag': run_cfg['mask_tag'], 'selection': s,
                       'variant': lab, 'primary': iv == 0, 'n_clusters': n, 'n_selected': int(ksel.sum())}
                if n < int(cfg.get('min_clusters', 30)):
                    rows.append(row)
                    continue
                st = stack_with_model(filt[keep], mod[keep], int(err['n_boot']), int(err['seed']), nproc)
                for rname, bins in fit_ranges.items():
                    fit = fit_amplitude(st['d_boot'], st['m_boot'], st['d'], st['m'], bins)
                    for k in ('A', 'A_err', 'A_err_formal', 'R', 'R_err', 'chi2', 'dof', 'pte'):
                        row[f"{k}_{rname}"] = fit[k]
                rows.append(row)
                if iv == 0:
                    key = f"{run_cfg['map_tag']}|{run_cfg['mask_tag']}|{s}"
                    profiles[key] = dict(d=st['d'], m=st['m'], cov_d=st['cov_d'],
                                         d_err=np.sqrt(np.diag(st['cov_d'])), rows=np.flatnonzero(keep),
                                         data=filt[keep], model=mod[keep],
                                         ratio_err=np.std(st['d_boot'] / st['m_boot'], axis=0, ddof=1))
                    for vv, ll in zip(variants[1:], labels[1:]):
                        jm, ja, jt, jw = model_index(mmeta, vv)
                        mv = model['profiles'][jm, ja, jt, jw]
                        if vv['f_rel']:
                            mv = mv * model['f_rel'][jm][:, None]
                        profiles[key][f"m_{ll}"] = mv[keep].mean(axis=0)
                print(f"[check] {tag} {s} {lab}: n = {n}"
                      + ''.join(f", A_{r} = {row[f'A_{r}']:.3f} +- {row[f'A_err_{r}']:.3f} (chi2 {row[f'chi2_{r}']:.1f}"
                                f"/{row[f'dof_{r}']}, PTE {row[f'pte_{r}']:.3f})" for r in fit_ranges))

    yc = yc_check(clusters, model, mmeta, cfg.get('yc_check', {}))
    yc += amplitude_ratio_table(clusters, model, mmeta, cfg.get('amplitude_ratio_bins', [1., 2., 4., 8., 20.]))
    flag_counts = {name: {s: int((sels[s] & f).sum()) for s in cfg['selections']} for name, f in flags.items()}
    write_outputs(cfg, rows, profiles, count_lines, yc, flag_counts, R0, variants, labels, today=today, chance=chance)
    return {'rows': rows, 'profiles': profiles, 'yc': yc, 'flag_counts': flag_counts}


def amplitude_ratio_table(clusters: Dict, model: Dict, mmeta: Dict, edges: Sequence[float]) -> List[Dict]:
    """Median central y of 'upp' over 'hilton_eq5' (first truncation of each) per mass bin [1e14 Msun], for each
    mass column: how far the A10 profile is from the catalogue's own y0-M relation."""
    ax = mmeta['axes']
    if not {'upp', 'hilton_eq5'} <= set(ax['amplitudes']):
        return []
    iu, ie = ax['amplitudes'].index('upp'), ax['amplitudes'].index('hilton_eq5')
    out = []
    for im, mcol in enumerate(ax['masses']):
        m = np.asarray(clusters[mcol], dtype=np.float64)
        r = model['y0'][im, iu, 0] / model['y0'][im, ie, 0]
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (m >= lo) & (m < hi) & np.isfinite(r)
            out.append({'table': 'upp_over_eq5', 'mass': mcol, 'bin': f"[{lo:g}, {hi:g})", 'n': int(sel.sum()),
                        'truncation_upp': float(ax['truncations'][0]), 'truncation_eq5': float(ax['truncations'][0]),
                        'median_ratio': float(np.median(r[sel])) if sel.any() else np.nan})
    return out


def yc_check(clusters: Dict, model: Dict, mmeta: Dict, spec: Dict) -> List[Dict]:
    """Median of fixed_y_c x 1e-4 over the model's central y (times f_rel) for the clusters whose
    theta500 (from that mass) is within spec['theta500_range'] [arcmin] and SNR > spec['snr_min']."""
    lo, hi = spec.get('theta500_range', [2.2, 2.6])
    snr_min = float(spec.get('snr_min', 0.))
    ax = mmeta['axes']
    out = []
    yobs = np.asarray(clusters['fixed_y_c'], dtype=np.float64) * 1.e-4
    for im, mcol in enumerate(ax['masses']):
        th = model['theta500_arcmin'][im]
        sel = (th >= lo) & (th <= hi) & (np.asarray(clusters['SNR']) > snr_min) & np.isfinite(th)
        for ia, amp in enumerate(ax['amplitudes']):
            for it, tr in enumerate(ax['truncations']):
                y0 = model['y0'][im, ia, it]
                for frel in (False, True):
                    pred = y0 * (model['f_rel'][im] if frel else 1.)
                    r = yobs[sel] / pred[sel]
                    out.append({'mass': mcol, 'amplitude': amp, 'truncation': tr, 'f_rel': frel,
                                'n': int(sel.sum()), 'median_ratio': float(np.median(r)) if sel.any() else np.nan,
                                'p16': float(np.percentile(r, 16)) if sel.any() else np.nan,
                                'p84': float(np.percentile(r, 84)) if sel.any() else np.nan})
    return out


##################################################################################
# Outputs

def _atomic_text(path: str, root: str, text: str) -> None:
    check_inside(path, root)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def write_outputs(cfg, rows, profiles, count_lines, yc, flag_counts, R0, variants, labels, today=None,
                  chance=None) -> None:
    import pandas as pd
    root, out_dir = cfg['output']['root'], cfg['output']['dir']
    os.makedirs(out_dir, exist_ok=True)
    df = pd.DataFrame(rows)
    _atomic_text(os.path.join(out_dir, 'cluster_check_summary.csv'), root, df.to_csv(index=False))
    arrays = {}
    for key, p in profiles.items():
        safe = key.replace('|', '__').replace('/', '_')
        for k, v in p.items():
            arrays[f"{safe}__{k}"] = np.asarray(v)
    meta = {'config': cfg, 'variants': labels, 'R0': R0.tolist(), 'keys': list(profiles),
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    path = os.path.join(out_dir, 'cluster_check_profiles.npz')
    check_inside(path, root)
    tmp = f"{path}.tmp-{os.getpid()}.npz"
    np.savez(tmp, R0=R0, meta=np.array(json.dumps(meta, default=str)), **arrays)
    os.replace(tmp, path)

    L = ["# Cluster known-answer test of the tSZ amplitude (ACT DR5 clusters, v2 filter `DSigma_lensing`)", "",
         f"*Written by tsz_cluster_check.py on {(today or datetime.date.today()).isoformat()}; config "
         f"`{cfg.get('_config_path', '')}`. A = data / model (GLS, bootstrap over clusters).*", "",
         f"Primary model: `{labels[0]}` (mass column, amplitude, truncation [R500], window, f_rel).", "",
         "## Clusters kept", "",
         "Kept: through the point-source test on the largest aperture (abs(filtmask[:, -1]) < 1) with finite "
         "filter values; 'k of n' is kept of selected.", ""]
    if count_lines:
        sel_names = list(count_lines[0][2])
        L += ["| map / mask | all catalogue rows kept | " + " | ".join(sel_names) + " |",
              "|---|---|" + "---|" * len(sel_names)]
    for tag, nall, kept, nsel in count_lines:
        L.append(f"| {tag} | {nall} | " + " | ".join(f"{kept[s]} of {nsel[s]}" for s in kept) + " |")
    if flag_counts:
        L += ["", "Selected clusters with a flagged pixel at the centre (`centre_flags`): "
              + "; ".join(f"{name}: " + ", ".join(f"{s} {n}" for s, n in fc.items()) for name, fc in flag_counts.items())]
        for name, (rate, n_in) in (chance or {}).items():
            L.append(f"Chance rate of `{name}`: {rate:.4f} of {n_in} random footprint pixels (expected count = rate x N).")
    fr = list(cfg['fit_ranges'])
    L += ["", "## Amplitudes", "",
          "A: GLS amplitude; sum ratio: sum(data) / sum(model) over the same bins, bootstrap error.", "",
          "| map / mask | selection | variant | N | "
          + " | ".join(f"A ({r}) | sum ratio ({r}) | chi2/dof, PTE ({r})" for r in fr) + " |",
          "|---|---|---|---|" + "---|---|---|" * len(fr)]
    for r in rows:
        if 'A_' + fr[0] not in r:
            L.append(f"| {r['map_tag']} / {r['mask_tag']} | {r['selection']} | {r['variant']} | {r['n_clusters']} |"
                     + " too few |" * (3 * len(fr)))
            continue
        L.append(f"| {r['map_tag']} / {r['mask_tag']} | {r['selection']} | {r['variant']} | {r['n_clusters']} | "
                 + " | ".join(f"{r[f'A_{k}']:.3f} ± {r[f'A_err_{k}']:.3f} | {r[f'R_{k}']:.3f} ± {r[f'R_err_{k}']:.3f} | "
                              f"{r[f'chi2_{k}']:.1f}/{r[f'dof_{k}']}, "
                              f"{r[f'pte_{k}']:.3g}" for k in fr) + " |")
    L += ["", "## Profiles (primary variant), y", "",
          "| key | " + " | ".join(f"{x:g}'" for x in R0) + " |", "|---|" + "---|" * len(R0)]
    for key, p in profiles.items():
        L.append(f"| {key} data | " + " | ".join(f"{x:.3e}" for x in p['d']) + " |")
        L.append(f"| {key} error | " + " | ".join(f"{x:.2e}" for x in p['d_err']) + " |")
        L.append(f"| {key} model | " + " | ".join(f"{x:.3e}" for x in p['m']) + " |")
        L.append(f"| {key} data/model | " + " | ".join(f"{a / b:.3f}" for a, b in zip(p['d'], p['m'])) + " |")
    L += ["", "## Catalogue-level check of the model", "",
          "Median and 16-84% range of fixed_y_c x 1e-4 over the model's central y, for clusters whose theta500 is "
          f"within {cfg.get('yc_check', {}).get('theta500_range', [2.2, 2.6])}' of the 2.4' reference scale (Q about 1):", "",
          "| mass | amplitude | truncation | f_rel | N | median | 16% | 84% |", "|---|---|---|---|---|---|---|---|"]
    for y in [y for y in yc if y.get('table') is None]:
        L.append(f"| {y['mass']} | {y['amplitude']} | {y['truncation']:g} | {y['f_rel']} | {y['n']} | "
                 f"{y['median_ratio']:.3f} | {y['p16']:.3f} | {y['p84']:.3f} |")
    L += ["", "## upp over hilton_eq5", "",
          "Median central y of the A10 profile (`upp`) over the catalogue's own relation (`hilton_eq5`, H21 eq. 5), "
          "per mass bin [1e14 Msun], both with the pressure sphere truncated at "
          + (f"{[y for y in yc if y.get('table') == 'upp_over_eq5'][0]['truncation_upp']:g} R500 (the model's first "
             "truncation; the central y changes by about 1e-4 between 5 and 100 R500):"
             if any(y.get('table') == 'upp_over_eq5' for y in yc) else "the model's first truncation:"), "", "| mass | bin | N | median |", "|---|---|---|---|"]
    for y in [y for y in yc if y.get('table') == 'upp_over_eq5']:
        L.append(f"| {y['mass']} | {y['bin']} | {y['n']} | {y['median_ratio']:.3f} |")
    L += ["", "## Caveats", "", CAVEATS]
    _atomic_text(os.path.join(out_dir, 'cluster_check.md'), root, "\n".join(L) + "\n")
    make_figure(cfg, profiles, R0, labels, today=today)


def make_figure(cfg, profiles, R0, labels, today=None) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root, out_dir = cfg['output']['root'], cfg['output']['dir']
    keys = [k for k in profiles if k.split('|')[2] in cfg.get('figure_selections', [cfg['selections'][0]])]
    if not keys:
        return
    fig, axes = plt.subplots(2, len(keys), figsize=(4.2 * len(keys), 6.5), sharex=True, squeeze=False,
                             gridspec_kw={'height_ratios': [2, 1]})
    for j, key in enumerate(keys):
        p = profiles[key]
        ax, axr = axes[0, j], axes[1, j]
        ax.errorbar(R0, p['d'], p['d_err'], fmt='o', color='k', label=f"data (N = {len(p['rows'])})")
        ax.plot(R0, p['m'], '-', color='C0', label=labels[0])
        for i, ll in enumerate(labels[1:]):
            ax.plot(R0, p[f"m_{ll}"], '--', color=f"C{i + 1}", lw=1, label=ll)
        ax.axhline(0, color='0.6', lw=0.5)
        ax.set_title(key.replace('|', ' / '), fontsize=9)
        ax.set_ylabel(r'$\langle \Delta y \rangle$ (v2 filter)')
        axr.errorbar(R0, p['d'] / p['m'], p['ratio_err'], fmt='o', color='k')
        axr.axhline(1, color='C0')
        axr.set_ylabel('data / model')
        axr.set_xlabel(r'$R_0$ [arcmin]')
        if j == 0:
            ax.legend(fontsize=6)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        path = os.path.join(out_dir, f'cluster_check.{ext}')
        check_inside(path, root)
        fig.savefig(path, dpi=130)
    plt.close(fig)
    today = today or datetime.date.today()
    copy_dir = cfg['output'].get('figure_copy_dir')
    if copy_dir:
        copy_dir = copy_dir.format(ym=today.strftime('%Y-%m'), md=today.strftime('%m-%d'))
        os.makedirs(copy_dir, exist_ok=True)
        for ext in ('png', 'pdf'):
            shutil.copy2(os.path.join(out_dir, f'cluster_check.{ext}'), os.path.join(copy_dir, f'tsz_cluster_check.{ext}'))
        shutil.copy2(os.path.join(out_dir, 'cluster_check.md'), os.path.join(copy_dir, 'tsz_cluster_check.md'))


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--nproc', type=int, default=1)
    args = ap.parse_args(argv)
    with open(args.path2config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.abspath(args.path2config)
    run(cfg, nproc=args.nproc)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
