"""
tsz_planck.py
Planck PR3 HFI bands for the tSZ + dust fits: unit conversions, bandpass integrals, colour corrections.

Every number below is taken from a source quoted next to it, and tests/test_tsz_planck_dust.py checks the
bandpass integrals against the printed values.

Maps. The PR3 full-mission frequency maps (``HFI_SkyMap_{353,545,857}_2048_R3.01_full.fits``; HEALPix
nside 2048, NESTED, Galactic, header COORDSYS = 'GALACTIC') are in K_CMB at 353 GHz (header TUNIT1 =
'Kcmb') and in MJy/sr at 545 and 857 GHz (TUNIT1 = 'MJy/sr'), the latter "for a constant nu I_nu energy
distribution" (the IRAS convention; Planck Legacy Archive wiki, "Frequency maps", General description).
Their zero levels include a CIB monopole (0.13, 0.35, 0.64 MJy/sr, Planck 2018 III Table 12) and a
zodiacal monopole (PLA wiki "Frequency maps", Caveats, Monopoles): a compensated aperture filter (the
CAP ``diskring``, whose ring is scaled to integrate to zero) does not see a monopole.

Unit conversion of 545 and 857 GHz to K_CMB: divide by UC_IRAS_MJY_PER_KCMB, the band-average 'avg' rows
of "Table 1: MJy/sr/KCMB and ySZ/KCMB unit conversion coefficients" of the PLA wiki page "UC CC Tables"
(from Planck 2013 results IX, arXiv:1303.5070, whose Table 6 prints the same rows rounded: 287.450 +-
0.009, 58.04 +- 0.03, 2.27 +- 0.03). Planck 2018 III (arXiv:1807.06207) Table 3 gives 287.5 at 353 GHz,
the same coefficient rounded.

Band response. Planck 2013 IX section 3.2 (equations 32, 33): the transmission tau(nu) of the RIMO
multiplies the specific intensity (no nu^2 factor), and

    UC_IRAS [MJy/sr per K_CMB] = 1e20 int tau dB/dT dnu / int tau (nu_c / nu) dnu ,
    UC_SZ   [y per K_CMB]      = int tau dB/dT dnu / int tau dB/dT T_CMB f(x) dnu ,

so a map calibrated in K_CMB (353 GHz, on the CMB dipole) responds to a signal with CMB-unit spectrum
S(nu) as <S>_w with w = tau dB/dT (tsz_sed.band_average, convention 'intensity'). A 545 or 857 GHz map
in MJy/sr divided by the published UC_IRAS responds as (UC_IRAS,RIMO / UC_IRAS,published) <S>_w, with
UC_IRAS,RIMO the integral above on the bandpass used here: ``planck_band`` stores that ratio as
``scale``. The colour correction of a spectrum I_nu (equation 34 and Table 6):

    CC = I(nu_c) int tau (nu_c / nu) dnu / int tau I_nu dnu ,

so that an IRAS-convention map reads I(nu_c) / CC.

Bandpasses. The PR3 HFI RIMO (HFI_RIMO_R3.00) is not on CFS (searched: /global/cfs/cdirs/cmb/data/
planck2013, planck2015, planck2018, planck2020). The HFI RIMO in the NPIPE auxiliary folder,
RIMO_PATH, has the frequency-averaged bandpasses BANDPASS_F353/F545/F857 (header IMO-ID 'IMO_3_1',
created January 2012). Against the published band-average values (tests): UC_IRAS 353 +0.065% (T_CMB =
2.7255 K; -0.014% with 2.725 K), 545 +0.09%, 857 -1.1% (the published error is 1.2%); UC_SZ within
0.2% at all three; the alpha = 4 colour correction within 0.01% at 353, 0.11% at 545, and -1.05% at 857.
So these bandpasses are not exactly the ones behind the 2013 tables at 857 GHz: the dust response at 857
GHz is uncertain at the 1% level (a systematic variant in tsz_planck_dust.py scales it).

Calibration of 545 and 857 GHz (Planck 2018 III Table 12, LaTeX source of arXiv:1807.06207): "Dipole absolute
calibration accuracy [%]" ~1 at 545 GHz (note d1: "The 545-GHz channel retains the 2015 planet calibration, and the
accuracy is calculated a posteriori on the Solar dipole") and "Planet submm intercalibration accuracy [%]" ~3 at 857 GHz
(note d2: "The 857 GHz channel retains the 2015 planet calibration, and the accuracy is calculated a posteriori using
the planet model and the 545-GHz data"). The subsection "Simulations of dipole calibration accuracy" gives the planet-model absolute calibration uncertainty as "estimated
conservatively at 5 %", with "an a posteriori CMB calibration of the planet model within 1 %". The fit carries 1% and 3%
as variants scaling the 545 and 857 GHz responses together (planck_dust_fit.yaml, six_cal_plus / six_cal_minus).
"""
import os
from typing import Callable, Dict, Optional, Tuple

import numpy as np
from scipy import constants as sc

import tsz_sed

PLANCK_FREQS = ('f353', 'f545', 'f857')
NU_C_HZ = {'f353': 353.e9, 'f545': 545.e9, 'f857': 857.e9}
PR3_DIR = '/global/cfs/cdirs/cmb/data/planck2018/pr3/frequencymaps'
PR3_FILE = 'HFI_SkyMap_{f}_2048_R3.01_full.fits'
RIMO_PATH = '/global/cfs/cdirs/cmb/data/planck2020/npipe/aux/RIMO_HFI_npipe5v16.fits'

# map unit (header TUNIT1) per band
MAP_UNIT = {'f353': 'Kcmb', 'f545': 'MJy/sr', 'f857': 'MJy/sr'}

# PLA wiki "UC CC Tables", Table 1 "MJy/sr/KCMB and ySZ/KCMB unit conversion coefficients", rows
# 353-avg, 545-avg, 857-avg (Planck 2013 IX); Planck 2013 IX Table 6 prints 287.450 +- 0.009,
# 58.04 +- 0.03, 2.27 +- 0.03 [MJy/sr per K_CMB]
UC_IRAS_MJY_PER_KCMB = {'f353': 287.4517, 'f545': 58.0356, 'f857': 2.2681}
UC_IRAS_ERR = {'f353': 0.0085, 'f545': 0.0278, 'f857': 0.0270}
UC_IRAS_SOURCE = ("PLA wiki 'UC CC Tables' Table 1, rows 353-avg, 545-avg, 857-avg (Planck 2013 IX, "
                  "arXiv:1303.5070, Table 6: 287.450, 58.04, 2.27)")
# Planck 2013 IX Table 6, column "UC SZ [K_CMB^-1]" (y_SZ per K_CMB), avg rows
UC_SZ_Y_PER_KCMB = {'f353': 0.161098, 'f545': 0.06918, 'f857': 0.0380}
# Planck 2013 IX Table 6, column "CC dust" (an alpha = 4 power law, I_nu ~ nu^4), avg rows
CC_ALPHA4 = {'f353': 0.85769, 'f545': 0.85444, 'f857': 0.9276}
# Planck 2013 IX Table 5, flux density to brightness temperature [K_RJ per MJy/sr]
KRJ_PER_MJY = {'f353': 0.00026120163, 'f545': 0.00010958025, 'f857': 0.000044316316}


def map_to_uK_factor(freq: str) -> float:
    """Factor turning the PR3 map of a band into micro-K_CMB: 1e6 at 353 GHz (K_CMB), and
    1e6 / UC_IRAS at 545 and 857 GHz (MJy/sr, IRAS convention)."""
    if freq not in PLANCK_FREQS:
        raise ValueError(f"unknown Planck band {freq!r}")
    return 1.e6 if MAP_UNIT[freq] == 'Kcmb' else 1.e6 / UC_IRAS_MJY_PER_KCMB[freq]


def read_bandpass(freq: str, path: str = RIMO_PATH) -> Tuple[np.ndarray, np.ndarray]:
    """Frequency-averaged HFI bandpass ``BANDPASS_F{353,545,857}`` of a RIMO file.

    Returns:
        nu [Hz] (from the WAVENUMBER column in cm^-1, nu = 100 c k) and the TRANSMISSION, for nu > 0.
        The FLAG column is not applied: the integrals change by under 1e-6 with it (checked on the
        NPIPE-folder RIMO).
    """
    from astropy.io import fits
    if freq not in PLANCK_FREQS:
        raise ValueError(f"unknown Planck band {freq!r}")
    with fits.open(path) as h:
        d = h[f'BANDPASS_F{freq[1:]}'].data
        nu = np.asarray(d['WAVENUMBER'], dtype=np.float64) * sc.c * 100.
        tau = np.asarray(d['TRANSMISSION'], dtype=np.float64)
    keep = nu > 0
    return nu[keep], tau[keep]


def uc_iras(nu: np.ndarray, tau: np.ndarray, nu_c: float, const: Dict[str, float]) -> float:
    """MJy/sr (IRAS convention) per K_CMB of a bandpass (Planck 2013 IX, equation 32)."""
    return float(1.e20 * np.trapz(tau * tsz_sed.dB_dT(nu, const['T_cmb'], const), nu)
                 / np.trapz(tau * nu_c / nu, nu))


def uc_sz(nu: np.ndarray, tau: np.ndarray, const: Dict[str, float]) -> float:
    """y_SZ per K_CMB of a bandpass (Planck 2013 IX, equation 33; non-relativistic tSZ)."""
    w = tau * tsz_sed.dB_dT(nu, const['T_cmb'], const)
    return float(np.trapz(w, nu) / np.trapz(w * const['T_cmb'] * tsz_sed.f_tsz(nu, const), nu))


def colour_correction(nu: np.ndarray, tau: np.ndarray, nu_c: float, intensity: Callable[[np.ndarray], np.ndarray]
                      ) -> float:
    """CC = I(nu_c) int tau nu_c / nu dnu / int tau I dnu (Planck 2013 IX section 3.2): an IRAS-convention
    map of a source of spectrum I reads I(nu_c) / CC."""
    return float(intensity(np.array(nu_c)) * np.trapz(tau * nu_c / nu, nu) / np.trapz(tau * intensity(nu), nu))


def planck_band(freq: str, const: Dict[str, float], path: str = RIMO_PATH) -> Dict:
    """Band description for tsz_sed.band_average plus the calibration ``scale`` (module docstring).

    Returns:
        {'nu', 'tau', 'convention': 'intensity', 'scale', 'uc_iras_rimo', 'uc_iras_published', 'freq'}:
        the response of the micro-K_CMB map (map_to_uK_factor) to a CMB-unit spectrum S is
        scale x tsz_sed.band_average(S, band) (band_response).
    """
    nu, tau = read_bandpass(freq, path)
    rimo = uc_iras(nu, tau, NU_C_HZ[freq], const)
    scale = 1. if MAP_UNIT[freq] == 'Kcmb' else rimo / UC_IRAS_MJY_PER_KCMB[freq]
    return {'nu': nu, 'tau': tau, 'convention': 'intensity', 'scale': float(scale), 'uc_iras_rimo': rimo,
            'uc_iras_published': UC_IRAS_MJY_PER_KCMB[freq], 'freq': freq, 'rimo': path}


def band_response(sed_cmb: Callable[[np.ndarray], np.ndarray], band: Dict, const: Dict[str, float]) -> float:
    """Response of a map to a signal of CMB-unit spectrum ``sed_cmb``: tsz_sed.band_average times the
    band's ``scale`` (1 for an ACT band or a delta function)."""
    return float(band.get('scale', 1.)) * tsz_sed.band_average(sed_cmb, band, const)


def coefficients(bands: Dict[str, Dict], order, beta: float, T_d: float, const: Dict[str, float],
                 dust_convention: str = 'eq13', nu_ref: float = 220.e9,
                 dust_scale: Optional[Dict[str, float]] = None,
                 response_scale: Optional[Dict[str, float]] = None) -> Tuple[np.ndarray, np.ndarray]:
    """tSZ and dust coefficients of any set of bands (ACT passbands and Planck bands alike).

    Args:
        bands: band name -> band description (tsz_sed.make_bands entries, planck_band entries).
        order: Band order of the returned arrays.
        beta, T_d: Modified blackbody (observer-frame temperature [K]).
        const: tsz_sed.get_constants output.
        dust_convention, nu_ref: As tsz_sed.band_coefficients (g = 1 for a delta band at nu_ref).
        dust_scale: Optional band -> factor on g (a systematic variant, e.g. the 857 GHz bandpass).
        response_scale: Optional band -> factor on both a and g (a calibration variant: the map's whole response).

    Returns:
        a [uK_CMB per unit y] and g [uK_CMB per unit D], each (len(order),).
    """
    norm = float(tsz_sed.dust_sed_cmb(np.array(nu_ref), beta, T_d, const, dust_convention))
    a = np.array([const['T_cmb'] * 1.e6 * band_response(lambda nu: tsz_sed.f_tsz(nu, const), bands[b], const)
                  for b in order])
    g = np.array([band_response(lambda nu: tsz_sed.dust_sed_cmb(nu, beta, T_d, const, dust_convention),
                                bands[b], const) / norm for b in order])
    if dust_scale:
        g = g * np.array([float(dust_scale.get(b, 1.)) for b in order])
    if response_scale:
        r = np.array([float(response_scale.get(b, 1.)) for b in order])
        a, g = a * r, g * r
    return a, g


def published_checks(const: Dict[str, float], path: str = RIMO_PATH) -> list:
    """Bandpass integrals against the printed Planck 2013 IX values (rows for the report and tests)."""
    rows = []
    for f in PLANCK_FREQS:
        nu, tau = read_bandpass(f, path)
        nuc = NU_C_HZ[f]
        got = {'UC_IRAS': uc_iras(nu, tau, nuc, const), 'UC_SZ': uc_sz(nu, tau, const),
               'CC_alpha4': colour_correction(nu, tau, nuc, lambda x: x**4)}
        want = {'UC_IRAS': UC_IRAS_MJY_PER_KCMB[f], 'UC_SZ': UC_SZ_Y_PER_KCMB[f], 'CC_alpha4': CC_ALPHA4[f]}
        for k in got:
            rows.append({'band': f, 'quantity': k, 'rimo': got[k], 'published': want[k],
                         'ratio': got[k] / want[k]})
    return rows


def main() -> None:
    const = tsz_sed.get_constants('codata')
    print(f"RIMO {RIMO_PATH}; T_CMB {const['T_cmb']} K")
    for r in published_checks(const):
        print(f"{r['band']} {r['quantity']:9s} RIMO {r['rimo']:.6g} published {r['published']:.6g} "
              f"ratio {r['ratio']:.5f}")


if __name__ == '__main__':
    main()
