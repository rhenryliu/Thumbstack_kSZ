"""Point-source response of the v2 filter (option C, DSigma_lensing) per band, nighttime against
daytime ACT DR6.02 beams (one-off check for decision test T6 / approximation A1, 2026-11-09; recorded
runs: login node, rhliu_tSZ, OMP_NUM_THREADS=1, about 30 s each, output in
tsz_measurements/ACTxDESI/pilot/beams/tsz_beam_day_night{,_nopixwin}.{npz,md,png,pdf}).

For a beam transform B_ell (ACT convention 2 pi B_0 = Omega_B, no pixel window) the unit-flux
point-source profile is the Hankel transform b(r) = (1/2 pi) int ell dell (B_ell / B_0) J0(ell r)
[sr^-1, shown per arcmin^2], optionally times the isotropised 0.5' CAR pixel window. The filter's
response in bin i is p_i = sum_p b_p A_p W_p with the weights of
dsigma_lensing.delta_sigma_lensing_weights on ThumbStack's 0.25' stamp (half-width 34 pixels, as
ThumbStack.cutoutGeometry for rApMax = 6'), and, as a gridding cross-check, the radial integral
int 2 pi r w_i(r) b(r) dr of the analytic weights. p_i is in arcmin^-2 per unit flux (flux in map
units x arcmin^2); pi R0^2 p_i -> 2 R0^2 ln(b/a) / (b^2 - a^2) for a point source.
The chain is validated first on Gaussians against dsigma_lensing.gaussian_lensing_bin_profile.

NOT modelled: ThumbStack's interpolation of the 0.5' map onto the 0.25' stamp (the stamp is
sampled from the exact profile here), the declination dependence of the CAR pixel, and beam
chromaticity (the jitter_cmb beams are CMB colour-corrected, not tSZ or dust).

Beams beyond each file's ell_max are extended with a Gaussian fitted to ln B over the last 20 % of
the file (TAIL_FRAC), up to ELL_EXT; the convergence check compares ELL_EXT with 0.7 ELL_EXT and
with no extension.

Daytime files (daytime_beams/beam_full_{array}_{freq}_day{deep,wide}_beam.txt) hold 6 columns
(the README lists 5): ell, the day beam (with the low-ell map-making transfer function and the
gain, not normalised), its "unreliable" error, the night beam from the same fit (same kind),
its error, and an undocumented sixth column, 1 at ell = 0, close to the official night beam / B_0.
Three day beams are built (assumptions in ASSUMPTIONS, printed in the .md header). Two are
rescaled to the official night beam over NORM_ELL (where the maps are calibrated to Planck),
assuming day and night share the absolute calibration there so that only the shape differs:
  'ratio' (default): B_night_official(ell) x R(ell) / <R>_NORM_ELL with R = col2 / col4, the
      day/night ratio of the same fit (which cancels the shared transfer function); R / <R> = 1
      below NORM_ELL[0] and held at its mean over the last 200 multipoles beyond the file;
  'direct': col2 / <col2>_NORM_ELL x <B_night / B_0>_NORM_ELL, keeping the day file's own low-ell
      transfer function;
and the third is not rescaled:
  'raw': col2 as it is (the file's absolute response, transfer function and gains included, which
      the README says "can be used directly"), extended beyond the file's ell_max by the Gaussian
      tail; nothing is changed at low ell.

Usage: python checks/tsz_beam_day_night.py [--no-pixwin] [--out DIR]   (from desi/spec_Y3, login node)
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.special import j0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..'))   # repository root (dsigma_lensing)
sys.path.insert(0, os.path.join(HERE, '..'))               # desi/spec_Y3 (tsz_maps, tsz_stack)
from dsigma_lensing import bins_from_geomean_monotonic, delta_sigma_lensing_weights, gaussian_lensing_bin_profile  # noqa: E402

BEAMS = '/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/beams/'
ROOT = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
OUT = ROOT + '/pilot/beams'
ARRAYS = ['pa5_f090', 'pa6_f090', 'pa4_f150', 'pa5_f150', 'pa6_f150', 'pa4_f220']
DEFAULT = {'f090': 'pa5_f090', 'f150': 'pa5_f150', 'f220': 'pa4_f220'}   # the coadds' beams
REGIONS = ('daydeep', 'daywide')
R0 = np.linspace(1., 6., 9)
EDGES = bins_from_geomean_monotonic(R0, pick='geom')[0]
STAMP_HALF, STAMP_PIX = 34, 0.25          # ThumbStack's DSigma_lensing stamp for rApMax = 6'
PIX_MAP = 0.5                             # CAR map pixel [arcmin]
ELL_EXT = 100000
TAIL_FRAC = 0.2
NORM_ELL = (1000, 2000)
ELL_REPORT = (3000, 6000, 10000, 15000)
R_GRID = np.arange(0., 7.0 + 1e-9, 0.0025)   # arcmin; W vanishes beyond ~6.5'
ARCMIN = np.pi / 180. / 60.
GAUSS_FWHM = (1.6, 2.07, 1.42, 1.01)
CRITERION = 0.05
VARIANTS = ('ratio', 'direct', 'raw')
ASSUMPTIONS = """Assumptions, in plain words:
- 'ratio' and 'direct' (rescaled): the day and night maps share the same absolute calibration at
  ell 1000-2000 (both are calibrated to Planck there), so only the beam SHAPE differs; both day
  beams are rescaled to the night beam over ell 1000-2000. In 'ratio' the day/night ratio of the
  same fit (column 2 / column 4) is forced to 1 below ell 1000 (the transfer-function range);
  'direct' keeps column 2's own low-ell transfer function.
- 'raw': column 2 of the file as it is, i.e. the file's absolute response with its transfer
  function and gains ("can be used directly", README), extended beyond the file's ell_max by a
  Gaussian tail; no rescaling to the night beam.
- The 0.5' pixel window is applied to day and night beams alike, on the assumption that neither
  file includes it; the _nopixwin run brackets this.
- LAMBDA's map notes state that the daynight frequency coadds are convolved to the NIGHT beams
  (PA5 at f090/f150, PA4 at f220). If the coadd used each input's own beam, the night beam is the
  right one, and these day/night ratios are an upper bound on the error of approximation A1,
  not its expected size.
"""


##################################################################################
# Beams

def read_night(arr):
    """Official nighttime coadd beam: ell, B_ell, error modes (n_ell, n_modes), header line."""
    path = BEAMS + f'main_beams/nominal/coadd_{arr}_night_beam_tform_jitter_cmb.txt'
    d = np.loadtxt(path)
    with open(path) as f:
        head = f.readline().strip()
    return d[:, 0], d[:, 1], d[:, 2:], head


def read_day_file(path):
    """A daytime beam file: its columns (n_ell, n_col) and its '#' header lines (None, None if absent)."""
    if not os.path.exists(path):
        return None, None
    with open(path) as f:
        head = [ln.strip() for ln in f if ln.startswith('#')]
    return np.loadtxt(path, ndmin=2), head


def read_day(arr, region):
    """Daytime beam file of an array and region (see read_day_file)."""
    return read_day_file(BEAMS + f'daytime_beams/beam_full_{arr}_{region}_beam.txt')


def extend(ell, b, ell_ext=ELL_EXT, tail_frac=TAIL_FRAC):
    """B on 0..ell_ext: the file up to its ell_max, then a Gaussian fitted to ln B over the tail."""
    out = np.zeros(ell_ext + 1)
    lmax = int(ell[-1])
    out[:lmax + 1] = np.interp(np.arange(lmax + 1), ell, b)
    if ell_ext > lmax:
        sel = (ell >= (1 - tail_frac) * lmax) & (b > 0)
        slope, icpt = np.polyfit(ell[sel]**2, np.log(b[sel]), 1)
        l = np.arange(lmax + 1, ell_ext + 1)
        out[lmax + 1:] = np.exp(icpt + slope * l**2) * b[sel][-1] / np.exp(icpt + slope * ell[sel][-1]**2)
    return out


def pixel_window(ell_ext=ELL_EXT, pix_arcmin=PIX_MAP, n_phi=64):
    """Azimuthal average of the square-pixel window sinc(lx d/2) sinc(ly d/2)."""
    ell = np.arange(ell_ext + 1)
    phi = (np.arange(n_phi) + 0.5) * (np.pi / 2) / n_phi
    d = pix_arcmin * ARCMIN
    pw = np.zeros(ell_ext + 1)
    for p in phi:
        pw += np.sinc(ell * np.cos(p) * d / (2 * np.pi)) * np.sinc(ell * np.sin(p) * d / (2 * np.pi))
    return pw / n_phi


##################################################################################
# Profiles and responses

def hankel(bl, r_arcmin=R_GRID, chunk=4000):
    """Unit-flux profile [arcmin^-2] from normalised beams bl (n_beam, n_ell), ell = 0..n_ell-1."""
    bl = np.atleast_2d(bl)
    ell = np.arange(bl.shape[1], dtype=float)
    r = r_arcmin * ARCMIN
    out = np.zeros((bl.shape[0], len(r)))
    for s in range(0, len(ell), chunk):
        l = ell[s:s + chunk]
        w = l.copy()
        if s == 0:
            w[0] = 0.
        out += (bl[:, s:s + chunk] * w) @ j0(np.outer(l, r))
    # trapezoid in ell (unit steps): the end point carries half weight
    out -= 0.5 * (bl[:, -1:] * ell[-1]) * j0(ell[-1] * r)[None, :]
    return out / (2 * np.pi) * ARCMIN**2


_W = None


def stamp_weights():
    """(W (nbin, n, n) [arcmin^-2], pixel-centre radii (n, n) [arcmin])."""
    global _W
    if _W is None:
        W = delta_sigma_lensing_weights(STAMP_HALF, STAMP_PIX, EDGES)
        x = (np.arange(2 * STAMP_HALF + 1) - STAMP_HALF) * STAMP_PIX
        rr = np.hypot(*np.meshgrid(x, x, indexing='ij'))
        if np.any(np.abs(W[:, rr > R_GRID[-1]]) > 0):
            raise ValueError("stamp weights extend beyond the radial grid")
        _W = (W, rr)
    return _W


def response_grid(prof):
    """p_i = sum_p b_p A_p W_p on the 0.25' stamp; prof (n_beam, len(R_GRID))."""
    W, rr = stamp_weights()
    out = []
    for b in np.atleast_2d(prof):
        bp = np.interp(rr, R_GRID, b, right=0.)
        out.append(np.tensordot(W, bp, axes=([1, 2], [0, 1])) * STAMP_PIX**2)
    return np.array(out)


def w_radial(r):
    """Analytic weights w_i(r) [arcmin^-2], shape (nbin, len(r))."""
    a, b = EDGES[:-1, None], EDGES[1:, None]
    r = np.asarray(r)[None, :]
    w = np.where(r < a, 2 * np.log(b / a), np.where(r < b, 2 * np.log(b / np.maximum(r, 1e-300)) - 1, 0.))
    return w / (np.pi * (b**2 - a**2))


def response_radial(prof, n_seg=4001):
    """p_i = int 2 pi r w_i(r) b(r) dr, on [0, a] and [a, b] separately (w jumps at a), with b
    interpolated linearly from R_GRID and the trapezoid rule on n_seg points per segment."""
    prof = np.atleast_2d(prof)
    out = np.zeros((len(prof), len(R0)))
    for i, (a, b) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        norm = np.pi * (b**2 - a**2)
        for lo, hi, w in ((0., a, lambda r: 2 * np.log(b / a) + 0 * r), (a, b, lambda r: 2 * np.log(b / r) - 1)):
            r = np.linspace(lo, hi, n_seg)
            wr = 2 * np.pi * r * w(r) / norm
            out[:, i] += [np.trapz(wr * np.interp(r, R_GRID, bb), r) for bb in prof]
    return out


def gaussian_exact(fwhm):
    """Exact p_i of a unit-flux Gaussian of this FWHM [arcmin]."""
    s = fwhm / np.sqrt(8 * np.log(2))
    return gaussian_lensing_bin_profile(EDGES, R0, s) / (np.pi * R0**2)


def gaussian_bl(fwhm, ell_ext=ELL_EXT):
    s = fwhm / np.sqrt(8 * np.log(2)) * ARCMIN
    ell = np.arange(ell_ext + 1)
    return np.exp(-0.5 * ell**2 * s**2)


def sampled(s):
    """Stamp sum of the analytic unit-flux Gaussian of width s sampled at the pixel centres."""
    W, rr = stamp_weights()
    g = np.exp(-rr**2 / (2 * s**2)) / (2 * np.pi * s**2)
    return np.tensordot(W, g, axes=([1, 2], [0, 1])) * STAMP_PIX**2


def validate(ell_ext=ELL_EXT):
    """Gaussian known answers of the Hankel + response chain (no pixel window)."""
    rows = {}
    profs = hankel(np.stack([gaussian_bl(f, ell_ext) for f in GAUSS_FWHM]))
    for fwhm, prof in zip(GAUSS_FWHM, profs):
        prof = prof[None, :]
        s = fwhm / np.sqrt(8 * np.log(2))
        exact_prof = np.exp(-R_GRID**2 / (2 * s**2)) / (2 * np.pi * s**2)
        ex = gaussian_exact(fwhm)
        rows[fwhm] = dict(profile_max_abs_err_rel_peak=float(np.max(np.abs(prof[0] - exact_prof)) / exact_prof[0]),
                          radial_max_rel=float(np.max(np.abs(response_radial(prof)[0] / ex - 1))),
                          grid_max_rel=float(np.max(np.abs(response_grid(prof)[0] / ex - 1))),
                          grid_max_rel_outer=float(np.max(np.abs(response_grid(prof)[0] / ex - 1)[R0 >= 3.])),
                          grid_vs_sampled_max_rel=float(np.max(np.abs(response_grid(prof)[0] / sampled(s) - 1))),
                          p_exact=ex)
    return rows


##################################################################################
# Day beams

def day_beams(ell_n, b_night, day):
    """Day beams on 0..ELL_EXT in three variants (see the module docstring).

    Returns:
        Dict 'ratio', 'direct' (both rescaled to the night beam / B_0 over NORM_ELL) and 'raw'
        (column 2 as it is, extended beyond the file by the Gaussian tail), and the rescaled
        day/night ratio R / <R> (forced to 1 below NORM_ELL[0]).
    """
    l_day = day[:, 0]
    bn = extend(ell_n, b_night / b_night[0])
    lo, hi = NORM_ELL
    sel = (l_day >= lo) & (l_day <= hi)
    R = day[:, 1] / day[:, 3]
    Rn = R / np.mean(R[sel])
    ratio_full = np.ones(ELL_EXT + 1)
    lmax = int(l_day[-1])
    ratio_full[:lmax + 1] = np.interp(np.arange(lmax + 1), l_day, Rn)
    ratio_full[:lo] = 1.
    ratio_full[lmax + 1:] = np.mean(Rn[-200:])
    b_ratio = bn * ratio_full
    bn_sel = np.interp(l_day[sel], np.arange(ELL_EXT + 1), bn)
    c2 = day[:, 1] / np.mean(day[sel, 1]) * np.mean(bn_sel)
    b_direct = extend(l_day, c2)
    b_raw = extend(l_day, day[:, 1])
    return {'ratio': b_ratio, 'direct': b_direct, 'raw': b_raw}, ratio_full


##################################################################################
# Main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--no-pixwin', action='store_true', help='leave out the 0.5 arcmin CAR pixel window')
    ap.add_argument('--out', default=OUT)
    args = ap.parse_args(argv)
    pixwin = not args.no_pixwin
    pw = pixel_window() if pixwin else np.ones(ELL_EXT + 1)

    print(f"== Validation on Gaussians (no pixel window, ell_ext = {ELL_EXT}, radial step {R_GRID[1]:.4f}')")
    val = validate()
    for fwhm, v in val.items():
        print(f"  FWHM {fwhm:.2f}': profile max err / peak {v['profile_max_abs_err_rel_peak']:.1e}, "
              f"radial p_i {v['radial_max_rel']:.1e}, stamp sum vs same sum of the analytic Gaussian "
              f"{v['grid_vs_sampled_max_rel']:.1e}, stamp sum vs continuous exact {v['grid_max_rel']:.1e} "
              f"(R0 >= 3': {v['grid_max_rel_outer']:.1e})")

    res = {'R0': R0, 'edges': EDGES, 'pixwin': pixwin}
    night, heads, modes = {}, {}, {}
    for arr in ARRAYS:
        ell, b, m, head = read_night(arr)
        night[arr] = (ell, b)
        heads[arr] = head
        modes[arr] = m
    # every beam on 0..ELL_EXT (normalised to unit flux), one Hankel transform for all
    beams, keys = [], []

    def add(key, bl):
        full = np.zeros(ELL_EXT + 1)
        full[:len(bl)] = bl
        beams.append(full * pw)
        keys.append(key)

    omega, fwhm_eq = {}, {}
    for arr in ARRAYS:
        ell, b = night[arr]
        omega[arr] = 2 * np.pi * b[0]
        fwhm_eq[arr] = np.sqrt(8 * np.log(2) * omega[arr] / (2 * np.pi)) / ARCMIN
        add(('night', arr), extend(ell, b / b[0]))
        add(('ext07', arr), extend(ell, b / b[0], int(0.7 * ELL_EXT)))
        add(('cut', arr), np.interp(np.arange(int(ell[-1]) + 1), ell, b / b[0]))
        mm = modes[arr]
        for k in range(mm.shape[1]):   # B + dB_k, renormalised by its own B_0
            add(('mode', arr, k), extend(ell, (b + mm[:, k]) / (b[0] + mm[0, k])))
    for f in GAUSS_FWHM:
        add(('gauss', f), gaussian_bl(f))
    day_meta = []
    for arr in ARRAYS:
        ell, b = night[arr]
        for reg in REGIONS:
            d, head = read_day(arr, reg)
            if d is None:
                continue
            dbs, _ = day_beams(ell, b, d)
            for var in VARIANTS:
                add(('day_' + var, arr, reg), dbs[var])
            day_meta.append((arr, reg, d, head))
    print(f"Hankel transform of {len(beams)} beams ...")
    profs = hankel(np.array(beams))
    p_all = dict(zip(keys, response_grid(profs)))
    p_rad = dict(zip(keys, response_radial(profs)))

    p_night = {a: p_all[('night', a)] for a in ARRAYS}
    conv = {a: dict(ext07=float(np.max(np.abs(p_all[('ext07', a)] / p_night[a] - 1))),
                    cut=float(np.max(np.abs(p_all[('cut', a)] / p_night[a] - 1))),
                    grid_vs_radial=float(np.max(np.abs(p_night[a] / p_rad[('night', a)] - 1))))
            for a in ARRAYS}
    sig_modes = {a: np.sqrt(np.sum([(p_all[('mode', a, k)] - p_night[a])**2
                                    for k in range(modes[a].shape[1])], axis=0)) for a in ARRAYS}
    p_gauss = {f: p_all[('gauss', f)] for f in GAUSS_FWHM}
    res.update({f'p_night_{a}': p_night[a] for a in ARRAYS})
    res.update({f'sigma_modes_{a}': sig_modes[a] for a in ARRAYS})
    res.update({f'p_gauss_{f}': p_gauss[f] for f in GAUSS_FWHM})
    res['r_grid'] = R_GRID
    res.update({f'profile_night_{a}': profs[keys.index(('night', a))] for a in ARRAYS})

    day_rows, day_info = [], {}
    for arr, reg, d, head in day_meta:
        ell, b = night[arr]
        pv = {var: p_all[('day_' + var, arr, reg)] for var in VARIANTS}
        bn = extend(ell, b / b[0])
        b_ratio = beams[keys.index(('day_ratio', arr, reg))] / pw
        bl_ratio = {L: (float(b_ratio[L] / bn[L]) if L <= d[-1, 0] else np.nan) for L in ELL_REPORT}
        raw = d[:, 1] / d[:, 3]
        day_info[(arr, reg)] = dict(header=head, ncols=d.shape[1], ell_max=int(d[-1, 0]),
                                    raw_ratio_ell1000=float(raw[1000]),
                                    col6_over_official={L: float(d[L, 5] / np.interp(L, ell, b / b[0]))
                                                        for L in (3000, 6000, 10000) if L <= d[-1, 0]})
        for var in VARIANTS:
            res[f'p_day_{var}_{arr}_{reg}'] = pv[var]
        day_rows.append((arr, reg, {var: pv[var] / p_night[arr] for var in VARIANTS}, bl_ratio))

    # ---------------------------------------------------------------- report
    lines = []
    P = lines.append
    P(f"# v2-filter point-source response, night vs day ACT DR6.02 beams\n")
    P(f"pixel window (0.5' CAR, isotropised): {pixwin}; stamp 0.25' (half-width {STAMP_HALF}); "
      f"ell_ext {ELL_EXT} with Gaussian tails; ThumbStack's map-to-stamp interpolation NOT modelled.\n")
    P(ASSUMPTIONS)
    P("## Validation (Gaussian beams, no pixel window): max relative error of p_i\n")
    P("| FWHM ['] | profile err / peak | radial vs exact | stamp vs sampled Gaussian | stamp vs exact (all / R0>=3') |\n|---|---|---|---|---|")
    for f, v in val.items():
        P(f"| {f:.2f} | {v['profile_max_abs_err_rel_peak']:.1e} | {v['radial_max_rel']:.1e} | "
          f"{v['grid_vs_sampled_max_rel']:.1e} | {v['grid_max_rel']:.1e} / {v['grid_max_rel_outer']:.1e} |")
    P("\nThe stamp sum samples the profile at 0.25' pixel centres, as ThumbStack samples the map; its "
      "difference from the continuous answer is that sampling, not an error of the chain.")
    P("\n## Night beams: solid angle, equivalent Gaussian FWHM, convergence (max |rel. change| of p_i: ell_ext -> 0.7 ell_ext; Gaussian tail -> none; stamp sum vs radial integral, the latter being the 0.25' sampling)\n")
    P("| array | header | Omega [nsr] | FWHM_eq ['] | 0.7 ell_ext | no tail | grid vs radial |\n|---|---|---|---|---|---|---|")
    for a in ARRAYS:
        P(f"| {a} | {heads[a][2:]} | {omega[a] * 1e9:.2f} | {fwhm_eq[a]:.3f} | {conv[a]['ext07']:.1e} | "
          f"{conv[a]['cut']:.1e} | {conv[a]['grid_vs_radial']:.1e} |")
    hdr = '| | ' + ' | '.join(f"{r:.3g}'" for r in R0) + ' |\n|---|' + '---|' * len(R0)
    P("\n## p_i [arcmin^-2 per unit flux] (night, the coadds' arrays; Gaussians with the same pixel-window choice); last row: pi R0^2 p_i of a point source\n")
    P(hdr)
    for band, a in DEFAULT.items():
        P(f"| {band} {a} | " + ' | '.join(f"{v:.4g}" for v in p_night[a]) + ' |')
        P(f"| 1 sigma modes / p | " + ' | '.join(f"{v:.2%}" for v in sig_modes[a] / p_night[a]) + ' |')
    for f in GAUSS_FWHM:
        P(f"| Gaussian {f}' | " + ' | '.join(f"{v:.4g}" for v in p_gauss[f]) + ' |')
    P(f"| point source pi R0^2 p | " + ' | '.join(f"{v:.4f}" for v in 2 * R0**2 * np.log(EDGES[1:] / EDGES[:-1]) / (EDGES[1:]**2 - EDGES[:-1]**2)) + ' |')
    P("\n## Other arrays of the same band, p_i / p_i(default array)\n")
    P(hdr)
    for a in ARRAYS:
        band = a.split('_')[1]
        if a != DEFAULT[band]:
            P(f"| {a} / {DEFAULT[band]} | " + ' | '.join(f"{v:.4f}" for v in p_night[a] / p_night[DEFAULT[band]]) + ' |')
    P("\n## Day / night: p_i ratio, the three day-beam variants\n")
    P(hdr)
    for arr, reg, rv, _ in day_rows:
        for var in VARIANTS:
            P(f"| {arr} {reg} {var} | " + ' | '.join(f"{v:.4f}" for v in rv[var]) + ' |')
    P("\n## Day / night B_ell ('ratio' beam, normalised over ell " + f"{NORM_ELL}" + "), the raw col2/col4 at ell = 1000, and the undocumented col6 / official night\n")
    P("| file | " + ' | '.join(f"ell {L}" for L in ELL_REPORT) + " | raw col2/col4 @1000 | col6/official @3000, 6000, 10000 | header |\n|---|" + '---|' * (len(ELL_REPORT) + 3))
    for arr, reg, _, blr in day_rows:
        inf = day_info[(arr, reg)]
        P(f"| {arr} {reg} | " + ' | '.join('n/a' if np.isnan(blr[L]) else f"{blr[L]:.4f}" for L in ELL_REPORT)
          + f" | {inf['raw_ratio_ell1000']:.4f} | " + ', '.join(f"{v:.4f}" for v in inf['col6_over_official'].values())
          + f" | {inf['header'][0][2:]} |")
    # criterion
    outer, inner = R0 >= 3., R0 < 3.
    mx = lambda r, m: float(np.max(np.abs(r[m] - 1)))
    flag = lambda v: f"{v:.2%}{' *' if v > CRITERION else ''}"
    P(f"\n## Criterion, day / night: max |p_day / p_night - 1| for R0 >= 3' (beta fit range) and for the inner bins; * marks > {CRITERION:.0%}\n")
    P("| file | " + ' | '.join(f"{v} R0>=3' | {v} inner" for v in VARIANTS) + ' |\n|---|' + '---|' * (2 * len(VARIANTS)))
    verdict = []
    for arr, reg, rv, _ in day_rows:
        P(f"| {arr} {reg} | " + ' | '.join(f"{flag(mx(rv[v], outer))} | {flag(mx(rv[v], inner))}" for v in VARIANTS) + ' |')
        for v in VARIANTS:
            verdict.append((f"{arr} {reg} day/night ({v})", mx(rv[v], outer), mx(rv[v], inner)))
    P("")
    overall = []
    for v in VARIANTS:
        o = [(mx(rv[v], outer), f"{a} {r}") for a, r, rv, _ in day_rows]
        i = [(mx(rv[v], inner), f"{a} {r}") for a, r, rv, _ in day_rows]
        no, ni = sum(x > CRITERION for x, _ in o), sum(x > CRITERION for x, _ in i)
        line = (f"VERDICT {v}: R0 >= 3' {'FAILS' if no else 'passes'} ({no}/{len(o)} files > {CRITERION:.0%}, "
                f"max {max(o)[0]:.2%} in {max(o)[1]}); inner bins {'FAIL' if ni else 'pass'} "
                f"({ni}/{len(i)} files, max {max(i)[0]:.2%} in {max(i)[1]})")
        P(f"- {line}")
        overall.append(line)
    P(f"\n## Criterion, other comparisons\n")
    P("| comparison | max outer | > 5% outer | max inner | > 5% inner |\n|---|---|---|---|---|")
    comps = [(f"{a} / {DEFAULT[a.split('_')[1]]}", p_night[a] / p_night[DEFAULT[a.split('_')[1]]])
              for a in ARRAYS if a != DEFAULT[a.split('_')[1]]]
    comps += [(f"{a} 1 sigma modes", 1 + sig_modes[a] / p_night[a]) for a in DEFAULT.values()]
    for name, r in comps:
        mo, mi = float(np.max(np.abs(r[outer] - 1))), float(np.max(np.abs(r[inner] - 1)))
        P(f"| {name} | {mo:.2%} | {'YES' if mo > CRITERION else 'no'} | {mi:.2%} | {'YES' if mi > CRITERION else 'no'} |")
        verdict.append((name, mo, mi))
    text = '\n'.join(lines) + '\n'
    print(text)
    for line in overall:
        print(line)

    # ---------------------------------------------------------------- write
    import tsz_stack
    res['criterion'] = np.array(json.dumps([dict(comparison=n, max_outer=o, max_inner=i) for n, o, i in verdict]))
    res['day_info'] = np.array(json.dumps({f"{a}_{r}": v for (a, r), v in day_info.items()}))
    res['validation'] = np.array(json.dumps({str(f): {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                                      for k, v in d.items()} for f, d in val.items()}))
    stem = os.path.join(args.out, 'tsz_beam_day_night' + ('' if pixwin else '_nopixwin'))
    tsz_stack.save_npz_atomic(stem + '.npz', ROOT, **res)
    tsz_stack.save_text_atomic(stem + '.md', ROOT, text)
    make_figure(stem, p_night, p_gauss, day_rows)
    print(f"wrote {stem}.npz/.md/.png/.pdf")


def make_figure(stem, p_night, p_gauss, day_rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from tsz_maps import check_inside
    check_inside(stem, ROOT)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for band, a in DEFAULT.items():
        axes[0].plot(R0, np.pi * R0**2 * p_night[a], 'o-', label=f"{band} night ({a})")
    for f, p in p_gauss.items():
        axes[0].plot(R0, np.pi * R0**2 * p, ':', label=f"Gaussian {f}'")
    axes[0].set_ylabel(r'$\pi R_0^2\,p_i$ (unit flux)')
    for arr, reg, rv, _ in day_rows:
        line, = axes[1].plot(R0, rv['ratio'], 'o-', ms=3, label=f"{arr} {reg} (ratio; raw dashed)")
        axes[1].plot(R0, rv['raw'], '--', c=line.get_color(), lw=0.8)
    axes[1].axhspan(0.95, 1.05, color='0.9')
    axes[1].axvline(3., c='k', lw=0.5)
    axes[1].set_ylabel(r'$p_i$(day) / $p_i$(night)')
    for ax in axes:
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.legend(fontsize=6)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    for ext in ('png', 'pdf'):
        tmp = f"{stem}.tmp{os.getpid()}.{ext}"
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=120)
        os.replace(tmp, f"{stem}.{ext}")
    plt.close(fig)


if __name__ == '__main__':
    main()
