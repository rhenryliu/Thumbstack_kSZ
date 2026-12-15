"""
tsz_foreground_bound.py
A bound on the foreground inside the central hole: for stated families of foreground spectra, how high can the y of the
inner part be (the v2-filter sum minus the 1.96'-hole sum over the same six bins: the part of the outer-bin signal that
comes from inside the hole), and how far does the y outside the hole move, per sample, against the simulations.

Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`, holes 1.96' and 2.59').
Parts: v2, hole1.96, hole2.59, inner (config `parts`). Every sum is over the six bins R0 >= 2.875'.

    python tsz_foreground_bound.py -p configs/tsz/foreground_bound.yaml [--samples LRG_z1 ...] [--out-dir DIR]
        [--no-figures] [--figure-dir DIR]   (from desi/spec_Y3/, rhliu_tSZ; login node, about a minute per sample)

DATA. The joint jackknife of the three filters ($TSZ/hole/compare/joint_jk/{sample}.npz, read and re-verified with
tsz_hole_compare.load_joint: 100 patches, leave-one-out samples of every filter, map and bin): the three tapered bands
f090/f150/f220 (effective 1.88' beam, uK_CMB) on the six bins R0 >= r_min of each filter, combined into parts.

MODEL. Per band b, d_b = a_b y + g_b(beta, T_d) D [+ r_b(alpha) R] [+ c]: a_b the band-averaged tSZ response, g_b one
modified blackbody (eq13, observer-frame T_d, D = uK at a 220 GHz delta band), r_b a power law in flux S_nu ~ nu^alpha
converted to CMB temperature and band-averaged with the passband weights (R = uK in the f090 band; as Estimate 2), c a
term flat in CMB temperature (response 1 in every band). tsz_sed.band_coefficients gives a and g.

ROUTES. Decision S78: the band covariance of six bins (18 x 18) has a correlation-matrix condition number of 1e5-3e6,
that of nine bins (27 x 27) about 2e7; the reviewed fits never invert either.
  sum     one 3 x 3 block on the six-bin band sums (generalised least squares). THE ROUTE OF EVERY QUOTED BOUND
          (config bound_route): the 3 x 3 covariance does not depend on beta, so Delta chi2 over beta is a likelihood
          ratio and the profile interval of y is a proper one (coverage tested).
  perbin  one 3 x 3 band block per radial bin; the amplitudes free in every bin with a common spectrum; y summed over
          the bins. Weights: the inverse of each bin's 3 x 3 jackknife block (block-diagonal weighted least squares; the
          Hartlap factor cancels in weights). A CROSS-CHECK only: its chi2 is a quadratic form of a grouped residual
          statistic that itself changes with beta, so its Delta chi2 over beta is not a likelihood ratio (Wilks does not
          apply). Its chi2 at one fixed spectrum is a valid goodness of fit.
For each fit (fixed nonlinear parameters) the estimate theta = O d is a fixed linear map; every leave-one-out sample is
refitted with the same O (the weights held at the full-sample covariance), and errors are the jackknife covariance of the
refits. Goodness of fit: residual projections s, linear in d, zero mean under the model and independent of theta. On
the sum route s = Q_perp^T W^(1/2) d (the GLS residual). On the per-bin route, each bin's residual projection (onto
the complement of its own whitened columns, after removing any shared amplitude; sign pinned so that +1 uK in f090
enters positively) summed over the groups of bins stats.perbin_residual_groups (two radial halves; the per-bin dof is
this grouped dof): with all six bins the residual covariance is ill-conditioned (correlation condition number
1.5e3-1e5; the inner part's residuals correlate at 0.8-0.99 across bins), so the all-bins chi2 (chi2_allbins, 6 x 6) is
computed only where its condition number passes. The statistic z = (Y, s), Y the summed y of interest; its jackknife
covariance C_z (dimension <= 5) is the matrix inverted for chi2, with the Hartlap factor (n - p - 2)/(n - 1) for
p = max(dim z, 3), and its correlation-matrix condition number checked against stats.cond_max (refused above: flagged,
never regularised). So the reviewed fits invert only 3 x 3 weight blocks, these residual blocks (<= 5 x 5) and, where it
passes, the 6 x 6 of chi2_allbins. (The reproduction of the documented L1six route inverts its 27 x 27, 21 x 21 and
18 x 18 band covariances, as that route does; their condition numbers are reported.) chi2 = h s^T C_ss^-1 s, dof =
dim s; the profile chi2 of Y is chi2 + (Y0 - Y')^2 / var', Y' and var' the conditional mean and variance of Y given s
(Y' = Y exactly on the sum route). With p = m (three amplitudes, three bands) the fit is exact: dof = 0, no goodness of
fit, said so in every row; with p > m it is not fitted (dof reported as 0) and the unconstrained combination (null
vector of the column-normalised design) is reported; a diagonal-normalised Fisher matrix with condition number above
stats.fisher_cond_max is flagged 'degenerate' with its weakest direction.

FAMILIES (config `families`): a_dust (beta x T_d), b_two_beta (beta inside x beta outside, inner and 1.96'-hole parts
fitted jointly; its 2-D-level columns describe the joint (beta_in, beta_out) region, not a bound on y), c_cmb, d_radio
(amplitude free per bin), d_radio_ps (one amplitude with the radial response of a central point source at 1.88',
per-bin route only; refused for the inner part, whose six bins carry one number), d_radio_fixed (radio fixed at its
2-sigma upper limit, subtracted, then a_dust: the limit is R + 2 sigma (profile, Hartlap), clamped at >= 0, of the
three-component exact solve of the six-bin band sums at the SIX-BAND SPECTRUM, held fixed over the beta scan: the
Estimate 6 recipe, not a worst case profiled over beta; spread over the bins with the point-source template on the
per-bin route; point_source.csv's responses are tabulated times pi R0^2), e_radio_cmb (four amplitudes: not fitted,
degeneracy reported), e_radio_fixed_cmb. For each: y, its error, chi2, dof; for scanned parameters the chi2 curve, the
sets with Delta chi2 <= 1 and <= 4, the largest and smallest central y inside them (the exploratory scripts' quantity)
and the profile-likelihood interval of y (Delta chi2 of the profile <= 1 / 4: the statistical error included). Over a
family with dof = 0 every grid point is allowed: no profile interval is given (NaN), and the grid maximum and the grid
maximum + 2 sigma are reported as prior-driven ranges, not bounds. A bound is flagged grid-limited when the allowed beta
set reaches a grid edge (beta = 0 is a physical edge, beta = 3.5 is not) and not usable when the best dust fit's PTE
(dof after beta) is below stats.pte_min.

SIMULATIONS. $TSZ/hole/compare/sims.csv (bootstrap errors): y_sum per filter and y_inner_v2_minus_hole (row of the
1.96' hole); the standard lensing-calibrated sample (FLAMINGO L1_m9, `lensfit`; '_<sample>' on shared targets) and the
lensing-consistent samples of headline_variants.csv (flag lensing_consistent; only LRG 1 and BGS have any). Ratio errors:
data jackknife and simulation bootstrap in quadrature.

BEAM (stated in every table, no correction): bands at 1.88', y maps and simulations at 1.6'; a central point source
leaks 0.095 of its response past the 1.96' hole at 1.88' against 0.040 at 1.6'. The beam table reports which y-map
stacks at the bands' beam exist (the v2 filter only).

ENFORCED CHECKS (checks.csv; a FAIL makes the exit non-zero): the joint band sums against data_sums.csv; the documented
three-band route `L1six` (tsz_hole_compare.level1_route) against data_sums.csv, retained_data.csv and headline.csv, with
the condition number of the band covariance it inverts reported; the simulated inner sums of sims.csv against
headline.csv; the exploratory key numbers of Estimates 2 and 6 (config `reproduction`) recomputed with their own routes;
the point-source leak against point_source.csv. Outputs (a new folder; an existing one is refused): csv + md tables,
scans.npz, run.json, README.md, figures (copied to output.figure_dir with output.figure_prefix). Provisional.
"""
import argparse
import datetime
import json
import os
import shutil
import sys
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_sed  # noqa: E402

BEAM_LEAK = {1.6: 0.040, 1.88: 0.095}     # replaced from config beam.point_leak (checked against point_source.csv)


def beam_note(leak: Optional[Dict] = None) -> str:
    """The beam caveat, with the point-source leaks that the run checks against point_source.csv."""
    lk = {float(k): float(v) for k, v in (leak or BEAM_LEAK).items()}
    return ("Beam caveat (no correction applied): the three bands are tapered to an effective 1.88' beam, the y maps and "
            f"the simulations are at 1.6'; a central point source leaks {lk[1.88]:.3f} of its response past the 1.96' "
            f"hole at 1.88' against {lk[1.6]:.3f} at 1.6' (R0 = 2.875', checked against point_source.csv), so every "
            "band-against-simulation number under the hole and for the inner part carries a beam mismatch.")


TERMS = ("Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`, holes 1.96' "
         "and 2.59'). inner = v2-filter sum minus 1.96'-hole sum over the six bins R0 >= 2.875'. Provisional.")
COMPONENTS = ('tsz', 'dust', 'radio', 'cmb')


##################################################################################
# small helpers

def fmt(template: str, **kw) -> str:
    """Environment variables expanded, then str.format."""
    return os.path.expandvars(str(template)).format(**kw)


def resolve(path: str) -> str:
    """A config path: absolute as given, else relative to this script's folder."""
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(HERE, path))


def jk_cov(S: np.ndarray) -> np.ndarray:
    """(n-1)/n sum (s_i - mean)(s_i - mean)^T of jackknife samples (n, m)."""
    S = np.asarray(S, float).reshape(len(S), -1)
    d = S - S.mean(axis=0)
    return (len(S) - 1.) / len(S) * d.T @ d


def hartlap(n: int, p: int) -> float:
    """(n - p - 2) / (n - 1).

    Raises:
        ValueError: If n <= p + 2.
    """
    if n <= p + 2:
        raise ValueError(f"{n} jackknife samples are too few for a {p}-dimensional inverse")
    return (n - p - 2.) / (n - 1.)


def corr_cond(C: np.ndarray) -> float:
    """Condition number of the correlation matrix of C (inf if not positive definite or not finite)."""
    C = np.atleast_2d(np.asarray(C, float))
    if C.size == 0:
        return 1.
    d = np.sqrt(np.diag(C))
    if not np.all(np.isfinite(C)) or np.any(d <= 0):
        return np.inf
    w = np.linalg.eigvalsh(C / np.outer(d, d))
    return float(w[-1] / w[0]) if w[0] > 0 else np.inf


def quoted_tol(s: str) -> Tuple[float, float]:
    """A quoted number and half a unit of its last digit ('0.655' -> (0.655, 5e-4))."""
    s = str(s).strip()
    mant = s.lower().split('e')[0]
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    ex = int(s.lower().split('e')[1]) if 'e' in s.lower() else 0
    return float(s), 0.5 * 10.0 ** (ex - dec) + 1e-12


def file_record(path: str) -> Dict:
    """realpath, size and mtime of an input (provenance in run.json)."""
    st = os.stat(path)
    return {'path': os.path.realpath(path), 'size': int(st.st_size), 'mtime': float(st.st_mtime)}


def sha256(path: str) -> str:
    """SHA-256 of a file (code provenance in run.json)."""
    import hashlib
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def figure_targets(cfg: Dict) -> List[str]:
    """The figure files copied to output.figure_dir (checked before anything is computed or written)."""
    return [os.path.join(cfg['output']['figure_dir'], f"{cfg['output']['figure_prefix']}{n}.{e}")
            for n in ('beta_scan', 'ladder') for e in ('png', 'pdf')]


def git_state() -> Dict:
    """Commit and dirty state of this worktree (None if git fails)."""
    import subprocess
    try:
        c = subprocess.run(['git', '-C', HERE, 'rev-parse', 'HEAD'], capture_output=True, text=True, check=True)
        s = subprocess.run(['git', '-C', HERE, 'status', '--porcelain'], capture_output=True, text=True, check=True)
        return {'commit': c.stdout.strip(), 'dirty': s.stdout.strip() != '',
                'dirty_files': [ln for ln in s.stdout.splitlines()]}
    except (OSError, subprocess.CalledProcessError):
        return {'commit': None, 'dirty': None}


def grid(spec: Dict) -> np.ndarray:
    """start..stop (inclusive) in steps of step, rounded to 1e-10."""
    return np.round(np.arange(spec['start'], spec['stop'] + 0.5 * spec['step'], spec['step']), 10)


##################################################################################
# spectra

def radio_response(bands: Dict[str, Dict], const: Dict[str, float], alpha: float) -> np.ndarray:
    """Band responses (f090, f150, f220) of S_nu ~ nu^alpha in CMB temperature, band-averaged with the passband weights
    (tsz_sed.band_average), normalised to f090 = 1 (Estimate 2's radio_resp)."""
    sed = lambda nu: (np.asarray(nu, float) / 1e11) ** alpha / tsz_sed.dB_dT(nu, const['T_cmb'], const)
    r = np.array([tsz_sed.band_average(sed, bands[b], const) for b in tsz_sed.BANDS])
    return r / r[0]


class Spectra:
    """Band columns of the components, cached: tsz (uK per y), dust (per uK at 220 GHz), radio (f090 = 1), cmb (1)."""

    def __init__(self, bands: Dict[str, Dict], const: Dict[str, float], conv: str = 'eq13', nu_ref: float = 220e9):
        self.bands, self.const, self.conv, self.nu_ref = bands, const, conv, nu_ref
        self._g, self._r = {}, {}
        self.a = tsz_sed.band_coefficients(bands, 1., 20., const, conv, nu_ref)[0]

    def dust(self, beta: float, T_d: float) -> np.ndarray:
        k = (round(float(beta), 10), round(float(T_d), 10))
        if k not in self._g:
            self._g[k] = tsz_sed.band_coefficients(self.bands, beta, T_d, self.const, self.conv, self.nu_ref)[1]
        return self._g[k]

    def radio(self, alpha: float) -> np.ndarray:
        k = round(float(alpha), 10)
        if k not in self._r:
            self._r[k] = radio_response(self.bands, self.const, alpha)
        return self._r[k]

    def columns(self, comps: Sequence[str], beta: float, T_d: float, alpha: Optional[float] = None) -> np.ndarray:
        """(3, k) design columns of the components, in the order given."""
        out = []
        for c in comps:
            if c == 'tsz':
                out.append(self.a)
            elif c == 'dust':
                out.append(self.dust(beta, T_d))
            elif c == 'radio':
                out.append(self.radio(alpha))
            elif c == 'cmb':
                out.append(np.ones(3))
            else:
                raise ValueError(f"unknown component {c!r}")
        return np.column_stack(out)


##################################################################################
# the linear fit

def linear_fit(d: np.ndarray, S: np.ndarray, A: np.ndarray, blocks: Sequence[np.ndarray], labels: Sequence[Tuple],
               interests: Dict[str, np.ndarray], cond_max: float, fisher_cond_max: float,
               groups: Optional[Dict[str, np.ndarray]] = None, res_groups: Optional[np.ndarray] = None) -> Dict:
    """Block-weighted least squares d = A theta with jackknife errors and a residual chi2 (module docstring, ROUTES).

    Args:
        d: (m,) data.
        S: (n, m) leave-one-out samples of d.
        A: (m, p) design.
        blocks: index arrays partitioning range(m); the weight is the inverse of each block's jackknife covariance.
        labels: (p,) parameter labels (tuples), for the null vectors.
        interests: name -> (p,) vector c; Y = c . theta (e.g. the summed y).
        cond_max: largest accepted correlation-matrix condition number of any covariance inverted.
        fisher_cond_max: largest accepted condition number of the diagonal-normalised Fisher matrix.
        groups: name -> (p,) vector; the jackknife correlation of each interest with each group sum is reported.
        res_groups: None (the chi2 uses all m - p residual projections) or (n_groups, n_blocks) a matrix summing the
            per-block residual projections (grouped_residuals) before the chi2; the all-projections chi2 is then
            reported as chi2_allbins (NaN when its covariance is above cond_max).

    Returns:
        dict with status ('ok', 'exact' (dof 0), 'underdetermined', 'degenerate', 'refused_cov'), message, theta,
        theta_err, Y / Y_err (jackknife) / Yp / Yp_err (profile centre and width, Hartlap included) per interest, chi2,
        dof, hartlap, cond_blocks (max), cond_z, fisher_cond, corr (interest -> group -> value), null (list of
        {label: component} for the unconstrained or weakest directions).
    """
    d = np.asarray(d, float)
    S = np.asarray(S, float)
    A = np.asarray(A, float)
    m, p = A.shape
    n = len(S)
    out = {'status': 'ok', 'message': '', 'm': m, 'p': p, 'dof': m - p, 'chi2': np.nan, 'hartlap': np.nan,
           'chi2_allbins': np.nan, 'cond_allbins': np.nan, 'dof_allbins': m - p,
           'cond_blocks': np.nan, 'cond_z': np.nan, 'fisher_cond': np.nan, 'null': [], 'Y': {}, 'Y_err': {},
           'Yp': {}, 'Yp_err': {}, 'corr': {}, 'theta': None, 'theta_err': None}

    def null_dirs(V: np.ndarray) -> List[Dict]:
        """Directions in column-normalised units (each amplitude per unit norm of its band response, so y, D, R and c
        are comparable), largest component 1."""
        res = []
        for v in np.atleast_2d(V):
            v = v / v[np.argmax(np.abs(v))]
            res.append({str(labels[j]): float(v[j]) for j in range(p) if abs(v[j]) > 1e-3})
        return res

    cn = np.linalg.norm(A, axis=0)
    if p > m:
        _, _, Vt = np.linalg.svd(A / cn, full_matrices=True)
        out.update(status='underdetermined', dof=0, dof_allbins=0, n_unconstrained=p - m, null=null_dirs(Vt[m:]),
                   message=f"{p} amplitudes and {m} data: not fitted; the null vectors are unconstrained")
        return out
    Wh = np.zeros((m, m))
    cb = []
    for b in blocks:
        Cb = jk_cov(S[:, b])
        c = corr_cond(Cb)
        cb.append(c)
        if not c <= cond_max:
            out.update(status='refused_cov', cond_blocks=float(max(cb)),
                       message=f"a {len(b)} x {len(b)} block has correlation condition number {c:.3g} > {cond_max:g}")
            return out
        Wh[np.ix_(b, b)] = np.linalg.inv(np.linalg.cholesky(Cb))
    out['cond_blocks'] = float(max(cb))
    At = Wh @ A
    F = At.T @ At
    dg = np.sqrt(np.diag(F))
    if np.any(dg <= 0):
        out.update(status='degenerate', message='a parameter has no response')
        return out
    w, V = np.linalg.eigh(F / np.outer(dg, dg))
    fc = float(w[-1] / w[0]) if w[0] > 0 else np.inf
    out['fisher_cond'] = fc
    if not fc <= fisher_cond_max:
        out.update(status='degenerate', null=null_dirs(V[:, :1].T),
                   message=f"Fisher condition number {fc:.3g} > {fisher_cond_max:g}: not fitted")
        return out
    O = np.linalg.solve(F, At.T @ Wh)                       # (p, m)
    theta = O @ d
    TS = S @ O.T
    Ct = jk_cov(TS)
    out['theta'], out['theta_err'] = theta, np.sqrt(np.diag(Ct))
    U = np.linalg.svd(At, full_matrices=True)[0]
    P_all = U[:, p:].T @ Wh                                 # (m - p, m): all residual projections
    if res_groups is None:
        P = P_all
    else:
        P = grouped_residuals(A, Wh, O, blocks, np.asarray(res_groups, float))
    s, Ss = P @ d, S @ P.T
    dof = min(P.shape[0], m - p)
    out['dof'] = dof
    # the all-bins residual chi2 (reported; refused when its covariance is ill-conditioned)
    out['dof_allbins'] = m - p
    if res_groups is not None and m - p > 0:
        Sa, sa = S @ P_all.T, P_all @ d
        Ca = jk_cov(Sa)
        out['cond_allbins'] = corr_cond(Ca)
        if out['cond_allbins'] <= cond_max:
            out['chi2_allbins'] = float(hartlap(n, max(Ca.shape[0], 3)) * sa @ np.linalg.solve(Ca, sa))
    groups = groups or {}
    for i_int, (name, c) in enumerate(interests.items()):
        first = i_int == 0
        c = np.asarray(c, float)
        Y, YS = float(c @ theta), TS @ c
        Z = np.column_stack([YS, Ss])
        Cz = jk_cov(Z)
        cz = corr_cond(Cz)
        h = hartlap(n, max(Cz.shape[0], max(len(b) for b in blocks)))
        if first:
            out['cond_z'], out['hartlap'] = cz, h
        if not cz <= cond_max:
            msg = (f"the covariance of ({name}, residuals) ({Cz.shape[0]} x {Cz.shape[0]}) has correlation condition "
                   f"number {cz:.3g} > {cond_max:g}")
            if first:
                out.update(status='refused_cov', message=msg)
                return out
            out['message'] = (out['message'] + '; ' if out['message'] else '') + msg + ' (that interest not reported)'
            continue
        if dof > 0:
            Css = Cz[1:, 1:]
            k = np.linalg.solve(Css, Cz[1:, 0])
            if first:
                out['chi2'] = float(h * s @ np.linalg.solve(Css, s))
            Yp, varp = Y - float(k @ s), (Cz[0, 0] - float(k @ Cz[1:, 0])) / h
        else:
            Yp, varp = Y, Cz[0, 0] / h
        out['Y'][name], out['Y_err'][name] = Y, float(np.sqrt(Cz[0, 0]))
        out['Yp'][name], out['Yp_err'][name] = Yp, float(np.sqrt(max(varp, 0.)))
        out['corr'][name] = {}
        for gname, gv in groups.items():
            G = TS @ np.asarray(gv, float)
            sd = np.std(G) * np.std(YS)
            out['corr'][name][gname] = float(np.mean((G - G.mean()) * (YS - YS.mean())) / sd) if sd > 0 else np.nan
    if dof == 0:
        out.update(status='exact', message='as many amplitudes as data: exact solve, no goodness of fit (dof = 0)' +
                   ('; ' + out['message'] if out['message'] else ''))
    return out


def grouped_residuals(A: np.ndarray, Wh: np.ndarray, O: np.ndarray, blocks: Sequence[np.ndarray],
                      M: np.ndarray) -> np.ndarray:
    """Per-block residual projections of a fit, summed in groups of blocks: (n_groups r, m) operator on d.

    A column is local if it touches one block only, global otherwise (e.g. one point-source amplitude shared by the
    bins). For block b, Q_b spans the complement of its whitened local columns (r = 3 - k_local dimensions) and
    u_b = Q_b^T Wh_b (d_b - A_b,global theta_global): linear in d, zero mean under the model, whatever the fit's weights.
    The sign of each Q_b column is pinned (the row's coefficient on the block's first band is positive).
    s = M u. Its chi2 with its own jackknife covariance has dof = rank (min(n_groups r, m - p)).

    Raises:
        ValueError: If the blocks do not have the same number of residual dimensions.
    """
    m, p = A.shape
    touch = np.array([[np.any(A[b, j] != 0) for b in blocks] for j in range(p)])   # (p, n_blocks)
    glob = np.flatnonzero(touch.sum(axis=1) > 1)
    rows, r0 = [], None
    for ib, b in enumerate(blocks):
        loc = [j for j in range(p) if touch[j, ib] and j not in glob]
        Whb = Wh[np.ix_(b, b)]
        Q = np.linalg.svd(Whb @ A[np.ix_(b, loc)], full_matrices=True)[0][:, len(loc):] if loc else np.eye(len(b))
        # pin the orientation (an SVD's sign is arbitrary): +1 uK in the first band (f090) enters each row positively
        # (the next band if that coefficient vanishes), so the sums over the bins of a group do not depend on LAPACK
        for j in range(Q.shape[1]):
            row = Q[:, j] @ Whb
            k = int(np.flatnonzero(np.abs(row) > 1e-12 * np.max(np.abs(row)))[0])
            if row[k] < 0:
                Q[:, j] = -Q[:, j]
        r = Q.shape[1]
        if r0 is None:
            r0 = r
        elif r != r0:
            raise ValueError('blocks with different numbers of residual dimensions cannot be grouped')
        R = np.zeros((r, m))
        R[:, b] = Q.T @ Whb
        if len(glob):
            R -= Q.T @ Whb @ A[np.ix_(b, glob)] @ O[glob]
        rows.append(R)
    if not r0:
        return np.zeros((0, m))
    U = np.stack(rows)                                       # (n_blocks, r, m)
    return np.einsum('gb,brm->grm', M, U).reshape(-1, m)


##################################################################################
# problems: routes x parts -> (d, S, A, blocks, labels)

def build_problem(route: str, parts: Sequence[Tuple[str, np.ndarray, np.ndarray]], cols: Sequence[np.ndarray],
                  ps_cols: Optional[Sequence[Optional[np.ndarray]]] = None, comps: Sequence[str] = ()) -> Dict:
    """The stacked data, samples, design, blocks and labels of one fit.

    Args:
        route: 'perbin' (one block of three bands per part and bin, amplitudes per bin) or 'sum' (one block per part on
            the six-bin band sums).
        parts: (name, d (nb, 3), S (n, nb, 3)) per part.
        cols: (3, k) design columns per part (the per-bin components, in the order of comps).
        ps_cols: per part, None or (nb, 3) the band response of ONE extra amplitude shared by the bins (the point-source
            radio: r_b times the part's radial template); perbin only.
        comps: the component names of cols' columns.
    """
    ds, Ss, rows_A, blocks, labels = [], [], [], [], []
    m = 0
    for ip, (pname, dp, Sp) in enumerate(parts):
        dp, Sp = np.asarray(dp, float), np.asarray(Sp, float)
        if route == 'sum':
            dp, Sp = dp.sum(axis=0, keepdims=True), Sp.sum(axis=1, keepdims=True)
        elif route != 'perbin':
            raise ValueError(f"unknown route {route!r}")
        nb = dp.shape[0]
        ds.append(dp.reshape(-1))
        Ss.append(Sp.reshape(len(Sp), -1))
        for i in range(nb):
            blocks.append(np.arange(m + 3 * i, m + 3 * i + 3))
        m += 3 * nb
    A_cols = []
    off = 0
    for ip, (pname, dp, Sp) in enumerate(parts):
        nb = 1 if route == 'sum' else np.asarray(dp).shape[0]
        k = cols[ip].shape[1]
        for i in range(nb):
            for j in range(k):
                col = np.zeros(m)
                col[off + 3 * i: off + 3 * i + 3] = cols[ip][:, j]
                A_cols.append(col)
                labels.append((pname, comps[j], i if route == 'perbin' else 'sum'))
        if ps_cols is not None and ps_cols[ip] is not None:
            if route != 'perbin':
                raise ValueError('a point-source amplitude needs the per-bin route')
            col = np.zeros(m)
            col[off: off + 3 * nb] = np.asarray(ps_cols[ip], float).reshape(-1)
            A_cols.append(col)
            labels.append((pname, 'radio', 'ps'))
        off += 3 * nb
    return {'d': np.concatenate(ds), 'S': np.concatenate(Ss, axis=1), 'A': np.column_stack(A_cols),
            'blocks': blocks, 'labels': labels}


def selector(labels: Sequence[Tuple], part: Optional[Sequence[str]] = None, comp: str = 'tsz') -> np.ndarray:
    """(p,) vector summing the parameters of a component (over bins, over the given parts)."""
    return np.array([1. if (l[1] == comp and (part is None or l[0] in part)) else 0. for l in labels])


##################################################################################
# inputs

def load_hole_compare(cfg: Dict):
    """tsz_hole_compare imported lazily (it pulls in the stacking code) and its config."""
    import tsz_hole_compare as HC
    return HC, HC.load_config(resolve(cfg['hole_compare_config']))


def load_sample(cfg: Dict, HC, hcfg: Dict, sample: str, missing: List[str], failures: List[str]) -> Optional[Dict]:
    """Band and y-map profiles of every part on the six bins R0 >= r_min, with leave-one-out samples, from the joint
    jackknife. Bands and maps are found by tag (hole_compare config), not by position."""
    J = HC.load_joint(hcfg, sample, missing, failures)
    if J is None:
        return None
    sel = cfg.get('selection', 'full')
    jj = J['sels'][sel]
    X, sizes = jj['X'], jj['sizes']
    off = np.concatenate([[0], np.cumsum(sizes)])
    K = len(J['maps'])
    band_idx = [J['maps'].index(hcfg['data']['bands'][b]) for b in tsz_sed.BANDS]
    ymap_idx = {t: J['maps'].index(t) for t in hcfg['data']['ymaps']}
    r_min = float(hcfg['data']['r_min'])
    seg, R0 = {}, None
    for i, f in enumerate(J['filters']):
        nb = sizes[i] // K
        radii = np.asarray(J['radii'][i], float)
        io = HC.outer_bins(radii, r_min)
        if R0 is None:
            R0 = radii[io]
        if len(io) != 6 or not np.allclose(radii[io], R0):
            raise ValueError(f"{sample}/{f}: outer bins {radii[io]} differ from {R0}")
        prof = jj['profiles'][i].reshape(K, nb)
        samp = X[:, off[i]:off[i + 1]].reshape(len(X), K, nb)
        seg[f] = {'bands': prof[band_idx][:, io].T, 'bands_S': samp[:, band_idx][:, :, io].transpose(0, 2, 1),
                  'ymaps': {t: prof[k, io] for t, k in ymap_idx.items()},
                  'ymaps_S': {t: samp[:, k, io] for t, k in ymap_idx.items()}}
    parts = {}
    for pname, comb in cfg['parts'].items():
        d = sum(float(w) * seg[f]['bands'] for f, w in comb.items())
        S = sum(float(w) * seg[f]['bands_S'] for f, w in comb.items())
        ym = {t: sum(float(w) * seg[f]['ymaps'][t] for f, w in comb.items()) for t in ymap_idx}
        ymS = {t: sum(float(w) * seg[f]['ymaps_S'][t] for f, w in comb.items()) for t in ymap_idx}
        parts[pname] = {'d': d, 'S': S, 'ymaps': ym, 'ymaps_S': ymS, 'comb': comb}
    return {'J': J, 'parts': parts, 'R0': R0, 'n_patch': len(X), 'seg': seg, 'path': J['path']}


def read_csv_rows(path: str) -> List[Dict[str, str]]:
    """Rows of a csv whose comment lines start with '#'."""
    import csv
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


def point_source_templates(cfg: Dict, tsz_root: str, R0: np.ndarray) -> Dict[str, np.ndarray]:
    """Per part, the six-bin response to a central point source at the bands' beam (point_source.csv, stamp path),
    normalised to sum 1: one amplitude then equals the six-bin sum of that part. point_source.csv tabulates the
    response times pi R0^2 (tsz_hole_compare.point_source_table), so the profile response is the column over R0^2."""
    ps = cfg['point_source']
    rows = read_csv_rows(fmt(ps['csv'], tsz_root=tsz_root))
    sel = [r for r in rows if abs(float(r['fwhm_arcmin']) - float(ps['fwhm_arcmin'])) < 1e-6 and
           abs(float(r['dec_deg']) - float(ps['dec_deg'])) < 1e-6]
    resp = {}
    for f, col in ps['columns'].items():
        v = []
        for r0 in R0:
            rr = [r for r in sel if abs(float(r['R0_arcmin']) - r0) < 1e-3]
            if len(rr) != 1:
                raise ValueError(f"point_source.csv: no single row at R0 = {r0}")
            v.append(float(rr[0][col]) / r0 ** 2)
        resp[f] = np.array(v)
    out = {}
    for pname, comb in cfg['parts'].items():
        t = sum(float(w) * resp[f] for f, w in comb.items())
        out[pname] = t / t.sum()
    return out


def sim_targets(cfg: Dict, hcfg: Dict, tsz_root: str, sample: str) -> Dict:
    """Simulated six-bin y per part: the standard sample and the lensing-consistent ones, with bootstrap errors.

    Raises:
        ValueError: If more than one simulation label matches sims.standard_sim on the sample's target.
    """
    sc = cfg['sims']
    rows = read_csv_rows(fmt(sc['sims_csv'], tsz_root=tsz_root))
    target = hcfg['sims']['sample_target'][sample]
    shared = sum(1 for t in hcfg['sims']['sample_target'].values() if t == target) > 1
    filt = {f['name']: f for f in hcfg['filters']}
    v2, h1 = hcfg['filters'][0]['name'], 'DSigma_lensing_hole1.96'

    def vname(short: str) -> str:
        return f"{short}_{sample}" if shared else short

    def get(sim: str, short: str) -> Optional[Dict]:
        rr = [r for r in rows if r['target'] == target and r['sim'] == sim and r['variant'] == vname(short) and
              r['group'] == sc['group']]
        by = {r['filter']: r for r in rr}
        if v2 not in by or h1 not in by:
            return None
        out = {'sim': sim, 'variant': vname(short), 'calibrated': by[v2]['calibrated'], 'parts': {}}
        for pname, comb in cfg['parts'].items():
            if comb == {v2: 1, h1: -1}:
                out['parts'][pname] = (float(by[h1]['y_inner_v2_minus_hole']), float(by[h1]['y_inner_err']))
            elif len(comb) == 1 and list(comb.values())[0] == 1 and list(comb)[0] in by:
                r = by[list(comb)[0]]
                out['parts'][pname] = (float(r['y_sum']), float(r['y_sum_err']))
        return out

    sims = sorted({r['sim'] for r in rows if r['target'] == target and r['sim'].startswith(sc['standard_sim'])})
    if len(sims) > 1:
        raise ValueError(f"{sample}: more than one simulation label starts with {sc['standard_sim']!r}: {sims}")
    std = get(sims[0], sc['standard_variant']) if sims else None
    cons = []
    for r in read_csv_rows(fmt(sc['headline_variants_csv'], tsz_root=tsz_root)):
        if r['sample'] == sample and r['lensing_consistent'] == '1':
            g = get(r['sim'], r['variant'])
            if g is not None:
                cons.append(g)
    return {'standard': std, 'consistent': cons, 'target': target}


def ratio(Y: float, Ye: float, s: Tuple[float, float]) -> Dict:
    """Y / y_sim with the data error and the simulation bootstrap error in quadrature."""
    ys, es = s
    r = Y / ys
    ed, esim = abs(Ye / ys), abs(r * es / ys)
    return {'value': r, 'err_data': ed, 'err_sim': esim, 'err': float(np.hypot(ed, esim))}


def radio_limit(res: Dict, key: str) -> Dict:
    """The radio 2-sigma upper limit of a fit: R + 2 sigma of the profile (Hartlap included), clamped at >= 0 (a
    negative limit would mean subtracting an absorbing term); est2-style R + 2 sigma_jackknife beside it. NaN with the
    fit's status when the fit was not usable."""
    if res['status'] not in ('ok', 'exact') or key not in res['Yp']:
        return {'R': np.nan, 'R_err_jk': np.nan, 'R_err_profile': np.nan, 'R_up_unclamped': np.nan, 'R_up': np.nan,
                'R_up_est2': np.nan, 'clamped': False, 'status': res['status'], 'message': res['message']}
    up = res['Yp'][key] + 2. * res['Yp_err'][key]
    return {'R': res['Y'][key], 'R_err_jk': res['Y_err'][key], 'R_err_profile': res['Yp_err'][key],
            'R_up_unclamped': up, 'R_up': max(up, 0.), 'R_up_est2': res['Y'][key] + 2. * res['Y_err'][key],
            'clamped': bool(up < 0), 'status': res['status'], 'message': res['message']}


##################################################################################
# scans

def fit_one(route: str, part_data: Sequence[Tuple[str, np.ndarray, np.ndarray]], sp: Spectra, comps: Sequence[str],
            betas: Sequence[float], T_d: float, alpha: Optional[float], stats: Dict,
            ps: Optional[Sequence[Optional[np.ndarray]]] = None, sub: Optional[Sequence[np.ndarray]] = None) -> Dict:
    """One fit: per part its own beta (betas), the shared T_d and alpha; ps: per part an optional point-source radio
    template (nb,) with radio as the shared amplitude; sub: per part an optional (nb, 3) term subtracted from the data
    (a fixed radio contribution)."""
    pdata = []
    for ip, (nm, d, S) in enumerate(part_data):
        if sub is not None and sub[ip] is not None:
            d, S = d - sub[ip], S - sub[ip][None]
        pdata.append((nm, d, S))
    cols = [sp.columns(comps, betas[ip], T_d, alpha) for ip in range(len(pdata))]
    ps_cols = None
    if ps is not None:
        ps_cols = [None if t is None else np.outer(t, sp.radio(alpha)) for t in ps]
    pr = build_problem(route, pdata, cols, ps_cols, comps)
    names = [nm for nm, _, _ in pdata]
    interests = {nm: selector(pr['labels'], [nm]) for nm in names}
    if len(names) > 1:
        interests['+'.join(names)] = selector(pr['labels'], names)
    if 'radio' in comps or ps is not None:
        for nm in names:
            interests[f'{nm}:radio'] = selector(pr['labels'], [nm], 'radio')
    groups = {c: selector(pr['labels'], None, c) for c in ('dust', 'radio', 'cmb') if c in comps or
              (c == 'radio' and ps is not None)}
    M = None
    if route == 'perbin' and stats.get('perbin_residual_groups'):
        gl = stats['perbin_residual_groups']
        nb = [np.asarray(dp).shape[0] for _, dp, _ in pdata]
        M = np.zeros((len(gl) * len(nb), sum(nb)))
        for ip in range(len(nb)):
            for ig, g in enumerate(gl):
                M[ip * len(gl) + ig, [sum(nb[:ip]) + i for i in g]] = 1.
    return linear_fit(pr['d'], pr['S'], pr['A'], pr['blocks'], pr['labels'], interests, stats['cond_max'],
                      stats['fisher_cond_max'], groups, M)


def scan_records(route: str, pname: str, data: Dict, sp: Spectra, comps: Sequence[str], betas: np.ndarray,
                 Ts: Sequence[Tuple[str, float]], alphas: Sequence[Optional[float]], stats: Dict,
                 ps_t: Optional[np.ndarray] = None, sub_fn=None) -> List[Dict]:
    """A one-part scan over beta x T_d x alpha: one record per grid point."""
    recs = []
    d, S = data['d'], data['S']
    for tl, T in Ts:
        for al in alphas:
            sub = None if sub_fn is None else [sub_fn(al)]
            for b in betas:
                r = fit_one(route, [(pname, d, S)], sp, comps, [float(b)], T, al, stats,
                            None if ps_t is None else [ps_t], sub)
                rec = {'T_label': tl, 'T_d': T, 'alpha': np.nan if al is None else al, 'beta': float(b),
                       'status': r['status'], 'chi2': r['chi2'], 'dof': r['dof'], 'hartlap': r['hartlap'],
                       'cond_blocks': r['cond_blocks'], 'cond_z': r['cond_z'], 'fisher_cond': r['fisher_cond'],
                       'chi2_allbins': r['chi2_allbins'], 'dof_allbins': r['dof_allbins'],
                       'cond_allbins': r['cond_allbins'], 'Y': r['Y'].get(pname, np.nan), 'Y_err': r['Y_err'].get(pname, np.nan),
                       'Yp': r['Yp'].get(pname, np.nan), 'Yp_err': r['Yp_err'].get(pname, np.nan),
                       'message': r['message'], 'null': r['null']}
                for g, v in r['corr'].get(pname, {}).items():
                    rec[f'corr_y_{g}'] = v
                recs.append(rec)
    return recs


def summarise(recs: List[Dict], levels: Sequence[float], ref: Optional[Tuple[float, float]] = None) -> Dict:
    """Allowed sets, central extremes and the profile interval of Y over the records of one scan (one T_d or several,
    one alpha or several). dof = 0 scans: every point allowed (prior_driven); no profile interval (NaN): the grid
    maximum + 2 sigma is reported instead (y_gridmax_plus2sig_prior_driven), a prior-driven range, not a bound.
    grid_limited_{level}: which grid edges the allowed beta set reaches (beta = 0 is physical, the top of the grid
    is not)."""
    ok = [r for r in recs if r['status'] in ('ok', 'exact')]
    out = {'n_grid': len(recs), 'n_fitted': len(ok), 'statuses': ','.join(sorted({r['status'] for r in recs}))}
    if not ok:
        return out
    dof = ok[0]['dof']
    chi = np.array([0. if r['dof'] == 0 else r['chi2'] for r in ok])
    Y = np.array([r['Y'] for r in ok])
    Ye = np.array([r['Y_err'] for r in ok])
    Yp = np.array([r['Yp'] for r in ok])
    Ype = np.array([r['Yp_err'] for r in ok])
    beta = np.array([r['beta'] for r in ok])
    G = float(np.min(chi))
    ib = int(np.argmin(chi))
    out.update(dof=dof, dof_after_beta=max(dof - 1, 0) if len(np.unique(beta)) > 1 else dof,
               chi2_min=G if dof > 0 else np.nan, beta_best=float(beta[ib]) if dof > 0 else np.nan,
               T_best=ok[ib]['T_label'] if dof > 0 else '', alpha_best=ok[ib]['alpha'] if dof > 0 else np.nan,
               prior_driven=bool(dof == 0), y_max_any=float(Y.max()), y_min_any=float(Y.min()),
               beta_at_y_max_any=float(beta[int(np.argmax(Y))]), T_at_y_max_any=ok[int(np.argmax(Y))]['T_label'],
               alpha_at_y_max_any=ok[int(np.argmax(Y))]['alpha'])
    out['beta_best_at_edge'] = bool(dof > 0 and (beta[ib] <= beta.min() + 1e-9 or beta[ib] >= beta.max() - 1e-9))
    b0 = [i for i, r in enumerate(ok) if abs(r['beta']) < 1e-9]
    if b0 and dof > 0:
        out['dchi2_beta0'] = float(min(chi[i] for i in b0) - G)
    bvals = np.unique(beta)
    for lev in levels:
        m = chi - G <= lev + 1e-12
        tag = f"d{lev:g}"
        allowed = np.unique(beta[m])
        out[f'beta_lo_{tag}'] = float(allowed.min())
        out[f'beta_hi_{tag}'] = float(allowed.max())
        out[f'beta_open_{tag}'] = ('low' if allowed.min() <= bvals.min() + 1e-9 else '') + \
            ('high' if allowed.max() >= bvals.max() - 1e-9 else '')
        edges = []
        if 'low' in out[f'beta_open_{tag}']:
            edges.append(f'beta={bvals.min():g} (physical edge)' if bvals.min() <= 1e-9 else
                         f'beta={bvals.min():g} (grid edge, not physical)')
        if 'high' in out[f'beta_open_{tag}']:
            edges.append(f'beta={bvals.max():g} (grid edge, not physical)')
        out[f'grid_limited_{tag}'] = ' and '.join(edges) if edges else 'no'
        out[f'beta_contiguous_{tag}'] = bool(len(allowed) == int(np.sum((bvals >= allowed.min() - 1e-9) &
                                                                        (bvals <= allowed.max() + 1e-9))))
        i_hi, i_lo = np.flatnonzero(m)[np.argmax(Y[m])], np.flatnonzero(m)[np.argmin(Y[m])]
        out[f'y_central_max_{tag}'], out[f'y_central_max_err_{tag}'] = float(Y[i_hi]), float(Ye[i_hi])
        out[f'beta_at_central_max_{tag}'], out[f'T_at_central_max_{tag}'] = float(beta[i_hi]), ok[i_hi]['T_label']
        out[f'alpha_at_central_max_{tag}'] = ok[i_hi]['alpha']
        out[f'y_central_min_{tag}'], out[f'y_central_min_err_{tag}'] = float(Y[i_lo]), float(Ye[i_lo])
        out[f'beta_at_central_min_{tag}'] = float(beta[i_lo])
        if dof > 0:
            rad = np.sqrt(np.clip(lev - (chi - G), 0., None)) * Ype
            out[f'y_profile_hi_{tag}'] = float(np.max((Yp + rad)[m]))
            out[f'y_profile_lo_{tag}'] = float(np.min((Yp - rad)[m]))
        else:
            out[f'y_profile_hi_{tag}'] = out[f'y_profile_lo_{tag}'] = np.nan
    if dof == 0:
        out['y_gridmax_plus2sig_prior_driven'] = float(np.max(Y + 2. * Ype))
    if ref is not None:
        rr = [r for r in ok if abs(r['beta'] - ref[0]) < 1e-9 and abs(r['T_d'] - ref[1]) < 1e-9]
        if rr:
            out['y_ref'], out['y_ref_err'] = rr[0]['Y'], rr[0]['Y_err']
            out['chi2_ref'] = rr[0]['chi2'] if dof > 0 else np.nan
            out['dchi2_ref'] = rr[0]['chi2'] - G if dof > 0 else np.nan
            for k, v in rr[0].items():
                if k.startswith('corr_y_'):
                    out[f'{k}_ref'] = v
    out['cond_blocks_max'] = float(np.max([r['cond_blocks'] for r in ok]))
    out['cond_z_max'] = float(np.nanmax([r['cond_z'] for r in ok]))
    out['fisher_cond_max'] = float(np.nanmax([r['fisher_cond'] for r in ok]))
    out['hartlap'] = float(ok[0]['hartlap'])
    return out


##################################################################################
# reproduction of the documented and exploratory numbers

def check_row(rows: List[Dict], sample: str, item: str, value, ref, tol: float, note: str = '') -> bool:
    ok = bool(np.isfinite(value) and abs(float(value) - float(ref)) <= tol)
    rows.append({'sample': sample, 'item': item, 'value': float(value), 'reference': float(ref), 'tol': tol,
                 'status': 'PASS' if ok else 'FAIL', 'note': note})
    return ok


def legacy_weights(HC, hcfg: Dict, ctx: Dict, J: Dict, sts: Dict, beta: float, T_d: float) -> Tuple[Dict, Dict]:
    """The documented L1six-type route at (beta, T_d) (tsz_hole_compare.level1_route: per-bin GLS with the full band
    covariance of each filter's own valid bins) as weights on the joint vector, per filter; and its chi2 / dof."""
    sel = J['sels']['full']
    off = np.concatenate([[0], np.cumsum(sel['sizes'])])
    names = J['filters']
    W, fit = {}, {}
    for f, st in sts.items():
        r = HC.level1_route(st, hcfg, ctx, beta, T_d)
        e = HC.embed(r['M'], st['maps'], st['n'], J['maps'])
        i = names.index(f)
        w = np.zeros(off[-1])
        w[off[i]:off[i + 1]] = e.sum(axis=0)
        W[f] = w
        fit[f] = (r['chi2'], r['dof'])
    return W, fit


def reproduce(cfg: Dict, HC, hcfg: Dict, sample: str, inp: Dict, sp: Spectra, sims: Dict, tsz_root: str,
              checks: List[Dict], cond_rows: List[Dict], compare_rows: List[Dict], log=print) -> None:
    """Enforced checks against the documented tables and the exploratory key numbers (module docstring)."""
    ctx = HC.sed_context(hcfg)
    rc = cfg['reproduction']
    sums = read_csv_rows(fmt(rc['data_sums_csv'], tsz_root=tsz_root))
    ret = read_csv_rows(fmt(rc['retained_csv'], tsz_root=tsz_root))
    head = read_csv_rows(fmt(cfg['sims']['headline_csv'], tsz_root=tsz_root))
    J = inp['J']
    filts = {f['name']: f for f in hcfg['filters']}
    labs = {f['name']: f['label'] for f in hcfg['filters']}
    # 1. joint band sums against data_sums.csv
    for f in J['filters']:
        for ib, b in enumerate(tsz_sed.BANDS):
            r = [x for x in sums if x['sample'] == sample and x['selection'] == 'full' and x['label'] == labs[f] and
                 x['route'] == f'T:{b}']
            v = float(inp['seg'][f]['bands'][:, ib].sum())
            e = float(np.sqrt(jk_cov(inp['seg'][f]['bands_S'][:, :, ib].sum(axis=1))[0, 0]))
            ref, refe = float(r[0]['sum_outer']), float(r[0]['err_jk'])
            check_row(checks, sample, f'{labs[f]} T:{b} six-bin sum', v, ref, 1e-5 * abs(ref) + 1e-12, 'data_sums.csv')
            check_row(checks, sample, f'{labs[f]} T:{b} jackknife error', e, refe, 1e-3 * refe, 'data_sums.csv')
    # 2. the documented L1six route, and the condition number of what it inverts
    beta6, T6 = HC.six_band_params(hcfg, sample)
    missing = []
    sts = {f: HC.load_stack(hcfg, sample, filts[f], None, missing) for f in J['filters']}
    bmaps = [hcfg['data']['bands'][b] for b in tsz_sed.BANDS]
    for f, st in sts.items():
        n = st['n']
        bidx = np.concatenate([np.arange(st['maps'].index(t) * n, (st['maps'].index(t) + 1) * n) for t in bmaps])
        c = corr_cond(st['C'][np.ix_(bidx, bidx)])
        cond_rows.append({'sample': sample, 'what': f"L1six (documented): band covariance of {labs[f]}, all {n} valid bins",
                          'dim': 3 * n, 'cond_corr': c, 'hartlap': hartlap(st['n_patch'], 3 * n),
                          'over_threshold': bool(c > cfg['stats']['cond_max']),
                          'note': 'inverted by the documented route; NOT used by the reviewed routes'})
    W6, fit6 = legacy_weights(HC, hcfg, ctx, J, sts, beta6, T6)
    x = np.concatenate(J['sels']['full']['profiles'])
    X = J['sels']['full']['X']
    for f in J['filters']:
        r = [q for q in sums if q['sample'] == sample and q['selection'] == 'full' and q['label'] == labs[f] and
             q['route'] == 'L1six']
        ref = float(r[0]['sum_outer'])
        check_row(checks, sample, f'L1six {labs[f]} y', float(W6[f] @ x), ref, 1e-5 * abs(ref), 'data_sums.csv')
    v2, h1 = J['filters'][0], 'DSigma_lensing_hole1.96'
    win = W6[v2] - W6[h1]
    rr = [q for q in ret if q['sample'] == sample and q['selection'] == 'full' and q['filter'] == h1 and
          q['route'] == 'L1six'][0]
    yin = float(win @ x)
    check_row(checks, sample, 'L1six inner y', yin, float(rr['inner_v2_minus_hole']), 1e-4 * abs(yin) + 1e-13,
              'retained_data.csv')
    check_row(checks, sample, 'L1six inner y error (joint jackknife)', float(np.sqrt(jk_cov(X @ win)[0, 0])),
              float(rr['inner_err_joint']), 1e-3 * float(rr['inner_err_joint']), 'retained_data.csv')
    hrows = [q for q in head if q['sample'] == sample and q['selection'] == 'full' and q['route'] == 'L1six' and
             q['sim'].startswith(cfg['sims']['standard_sim'])]
    std = sims['standard']
    hs = [q for q in hrows if q['variant'] == cfg['sims']['standard_variant']] if std is not None else []
    if not hs:
        checks.append({'sample': sample, 'item': 'simulation checks (sims.csv against headline.csv)', 'value': np.nan,
                       'reference': np.nan, 'tol': np.nan, 'status': 'FAIL',
                       'note': 'no standard simulated sample in sims.csv' if std is None else
                       'no L1six headline row of the standard sample'})
    if hs:
        check_row(checks, sample, 'headline inner_hole1.96_data = L1six inner', float(hs[0]['inner_hole1.96_data']),
                  yin, 1e-4 * abs(yin), 'headline.csv')
        check_row(checks, sample, 'sims.csv inner sum = headline inner_hole1.96_sim', std['parts']['inner'][0],
                  float(hs[0]['inner_hole1.96_sim']), 1e-5 * abs(std['parts']['inner'][0]), 'headline.csv')
        check_row(checks, sample, 'sims.csv hole1.96 sum = L1six hole / ratio_hole1.96', std['parts']['hole1.96'][0],
                  float(W6[h1] @ x) / float(hs[0]['ratio_hole1.96']), 2e-5 * std['parts']['hole1.96'][0],
                  'headline.csv (the ratio is quoted to 6 digits)')
    # 3. the exploratory routes of Estimates 6 and 2 on their own grid, for the comparison (and the checks where
    #    reference numbers are configured)
    eg = grid(rc['est6_grid'])
    tgt = rc.get('est6', {}).get(sample, {})
    Wsum = {}
    pdat = {p: inp['parts'][p] for p in ('inner', 'hole1.96', 'v2')}
    h3 = hartlap(inp['n_patch'], 3)

    def sum_gls(p: str, beta: float, T: float, radio=None) -> Tuple[float, float]:
        d = pdat[p]['d'].sum(axis=0)
        Ds = pdat[p]['S'].sum(axis=1)
        C = jk_cov(Ds)
        if radio is not None:
            d = d - radio
        A = np.column_stack([sp.a, sp.dust(beta, T)])
        Ci = h3 * np.linalg.inv(C)
        Wg = np.linalg.solve(A.T @ Ci @ A, A.T @ Ci)
        t = Wg @ d
        res = d - A @ t
        return float(t[0]), float(res @ Ci @ res)

    def est2_R_up(beta: float, T: float, alpha: float) -> float:
        d = pdat['inner']['d'].sum(axis=0)
        Ds = pdat['inner']['S'].sum(axis=1)
        A = np.column_stack([sp.a, sp.dust(beta, T), sp.radio(alpha)])
        th, ths = np.linalg.solve(A, d), np.linalg.solve(A, Ds.T).T
        return float(th[2] + 2 * np.sqrt(jk_cov(ths[:, 2:3])[0, 0]))

    Rup = {a: est2_R_up(beta6, T6, a) for a in (-0.7, 0.0)}
    est2_ref = rc.get('est2', {}).get(sample, {})
    if 'inner_R_upper_2sig_am0.7' in est2_ref:
        v, tol = quoted_tol(est2_ref['inner_R_upper_2sig_am0.7'])
        check_row(checks, sample, 'Estimate 2: inner radio 2-sigma limit, alpha -0.7, six-band [uK f090]', Rup[-0.7], v,
                  tol, 'est2_table.csv R3_upper_2sig (exact 3 x 3 solve on sums, jackknife without Hartlap)')
    ys = std['parts'] if std is not None else None
    for tl, T in [('six', T6), ('20', 20.), ('24', 24.)]:
        yl, chi, ysum, yr = [], [], [], {a: ([], []) for a in Rup}
        for b in eg:
            W, _ = legacy_weights(HC, hcfg, ctx, J, {v2: sts[v2], h1: sts[h1]}, float(b), T)
            yl.append(float((W[v2] - W[h1]) @ x))
            ty, c2 = sum_gls('inner', float(b), T)
            ysum.append(ty)
            chi.append(c2)
            for a in Rup:
                q = sum_gls('inner', float(b), T, radio=Rup[a] * sp.radio(a))
                yr[a][0].append(q[0])
                yr[a][1].append(q[1])
        yl, chi, ysum = np.array(yl), np.array(chi), np.array(ysum)
        okm = chi <= chi.min() + 4.
        row = {'sample': sample, 'T_label': tl, 'T_d': T, 'route': 'L1six-type (legacy, est6)',
               'inner_y_beta0': yl[0], 'inner_y_sumlevel_beta0': ysum[0],
               'sumlevel_dchi2_beta0': float(chi[0] - chi.min()), 'sumlevel_chi2_min': float(chi.min()),
               'inner_y_max_sumlevel_dchi2_4': float(yl[okm].max()),
               'beta_at_max': float(eg[okm][np.argmax(yl[okm])])}
        for a in Rup:
            c = np.array(yr[a][1])
            m4 = c <= c.min() + 4.
            row[f'inner_y_radio2sig_a{a:g}_max_dchi2_4'] = float(np.array(yr[a][0])[m4].max())
            row[f'R_up_a{a:g}_uK'] = Rup[a]
        if ys is not None:
            s_in = ys['inner'][0]
            row.update({'y_sim_inner': s_in, 'ratio_beta0': yl[0] / s_in, 'ratio_sumlevel_beta0': ysum[0] / s_in,
                        'ratio_max_dchi2_4': row['inner_y_max_sumlevel_dchi2_4'] / s_in})
            for a in Rup:
                row[f'ratio_radio2sig_a{a:g}_max_dchi2_4'] = row[f'inner_y_radio2sig_a{a:g}_max_dchi2_4'] / s_in
            key = tl
            if 'inner_ratio_beta0' in tgt and key in tgt['inner_ratio_beta0']:
                v, tol = quoted_tol(tgt['inner_ratio_beta0'][key])
                check_row(checks, sample, f'Estimate 6: inner/sim at beta = 0, T_d {tl}', row['ratio_beta0'], v, tol,
                          'est6_key.csv inner_ratio_at_beta0 (L1six-type route, lensfit)')
            if 'inner_ratio_max_allowed_dchi2_4' in tgt and key in tgt['inner_ratio_max_allowed_dchi2_4']:
                v, tol = quoted_tol(tgt['inner_ratio_max_allowed_dchi2_4'][key])
                check_row(checks, sample, f'Estimate 6: inner/sim largest within sum-level dchi2 <= 4, T_d {tl}',
                          row['ratio_max_dchi2_4'], v, tol, 'est6_key.csv inner_ratio_max_allowed_dchi2_4')
            if tl == 'six' and 'inner_dchi2_beta0_six' in tgt:
                v, tol = quoted_tol(tgt['inner_dchi2_beta0_six'])
                check_row(checks, sample, 'Estimate 6: sum-level dchi2 of beta = 0, inner, six-band T_d',
                          row['sumlevel_dchi2_beta0'], v, tol, 'est6_key.csv inner_chi2_at_beta0_minus_min')
            if tl == 'six' and 'inner_radio2sig_max_allowed' in tgt:
                for a, sref in tgt['inner_radio2sig_max_allowed'].items():
                    v, tol = quoted_tol(sref)
                    check_row(checks, sample, f'Estimate 6: inner/sim, radio at 2 sigma alpha {a}, largest within '
                              'dchi2 <= 4, six-band T_d', row[f'ratio_radio2sig_a{float(a):g}_max_dchi2_4'], v, tol,
                              'est6_key.csv inner_radio2sig_a*_ratio_max_allowed_dchi2_4')
        compare_rows.append(row)
    log(f"[foreground_bound] {sample}: reproduction done "
        f"({sum(1 for c in checks if c['sample'] == sample and c['status'] == 'FAIL')} FAIL)")


##################################################################################
# beam

def beam_table(cfg: Dict, tsz_root: str, samples: Sequence[str], checks: List[Dict]) -> List[Dict]:
    """The point-source leak (checked against point_source.csv) and which y-map stacks at the bands' beam exist."""
    bc = cfg['beam']
    rows = []
    ps = read_csv_rows(fmt(cfg['point_source']['csv'], tsz_root=tsz_root))
    for fw, ref in bc['point_leak'].items():
        r = [q for q in ps if abs(float(q['fwhm_arcmin']) - float(fw)) < 1e-6 and float(q['dec_deg']) == 0 and
             abs(float(q['R0_arcmin']) - 2.875) < 1e-3][0]
        v, tol = quoted_tol(f"{ref:.3f}")
        check_row(checks, 'all', f"point-source leak past the 1.96' hole at {fw}' (R0 2.875', dec 0)",
                  float(r['hole1.96_over_v2_stamp']), v, tol, 'point_source.csv')
        rows.append({'sample': 'all', 'item': f"leak past the 1.96' hole, beam {fw}'",
                     'value': float(r['hole1.96_over_v2_stamp']), 'note': 'point_source.csv, stamp path'})
    suf = bc['band_beam_suffix']
    for s in samples:
        p = fmt(bc['ymaps_cb_stack'], tsz_root=tsz_root, sample=s)
        if os.path.isfile(p):
            with np.load(p, allow_pickle=False) as f:
                tags = [str(t) for t in f['map_tags']]
                prof, C, R0 = f['profile'], f['cov_jk'], np.asarray(f['RApArcmin'], float)
            nb = prof.shape[1]
            io = np.flatnonzero(R0 >= 2.875 - 1e-6)
            for t in bc['native_tags']:
                tb = t + suf
                if t in tags and tb in tags:
                    wa, wb = np.zeros(prof.size), np.zeros(prof.size)
                    wa[tags.index(tb) * nb + io] = 1.
                    wb[tags.index(t) * nb + io] = 1.
                    x = prof.ravel()
                    A, B = wa @ x, wb @ x
                    F = A / B
                    g = (wa - F * wb) / B
                    rows.append({'sample': s, 'item': f"v2 filter: y map {t} at the bands' beam / at 1.6', six-bin sums",
                                 'value': float(F), 'err': float(np.sqrt(g @ C @ g)),
                                 'note': f'{p} (data minus random-s1; joint jackknife across maps)'})
        else:
            rows.append({'sample': s, 'item': "v2 filter: y maps at the bands' beam", 'value': np.nan,
                         'note': f'missing: {p}'})
        for hp in bc['hole_stacks']:
            q = fmt(hp, tsz_root=tsz_root, sample=s)
            have = []
            if os.path.isfile(q):
                with np.load(q, allow_pickle=False) as f:
                    have = [str(t) for t in f['map_tags'] if str(t).startswith('nilc') and str(t).endswith(suf)]
            rows.append({'sample': s, 'item': f"central-hole v2 filter stack {os.path.basename(os.path.dirname(q))}: "
                         "y maps at the bands' beam", 'value': float(len(have)),
                         'note': ('present: ' + ' '.join(have)) if have else 'none (not stacked; no new stacks launched)'})
    return rows


##################################################################################
# driver

def T_list(cfg: Dict, T6: float) -> List[Tuple[str, float]]:
    """(label, T_d) of the dust temperatures scanned ('six' = the sample's six-band value, observer frame)."""
    out = []
    for t in cfg['grids']['T_d']:
        out.append(('six', T6) if t == 'six' else (f"{float(t):g}", float(t)))
    return out


def analyse_sample(cfg: Dict, HC, hcfg: Dict, sample: str, inp: Dict, sims: Dict, sp: Spectra, tsz_root: str,
                   log=print) -> Dict:
    """Every family, route and part for one sample: summary rows, grid records (npz), per-bin values, degeneracies."""
    stats = cfg['stats']
    levels = stats['dchi2_levels']
    beta6, T6 = HC.six_band_params(hcfg, sample)
    Ts = T_list(cfg, T6)
    betas = np.unique(np.append(grid(cfg['grids']['beta']), beta6))    # the six-band beta added to the grid
    alphas = [float(a) for a in cfg['grids']['alpha']]
    akey = [float(a) for a in cfg['grids']['alpha_key']]
    pst = point_source_templates(cfg, tsz_root, inp['R0'])
    fams = cfg['families']
    routes = cfg['routes']
    summ, grids_out, perbin, degen, pairs = [], {}, [], [], []
    std = sims['standard']

    def add_ratios(row: Dict, pname: str) -> None:
        if std is None or pname not in std['parts']:
            row['sim_flag'] = 'no standard simulated sample'
            return
        s = std['parts'][pname]
        row['sim'] = f"{std['sim']}/{std['variant']}"
        row['sim_calibrated'] = std['calibrated']
        row['y_sim'], row['y_sim_err'] = s
        row['sim_frac_err'] = abs(s[1] / s[0])     # not included in the profile / any-beta / grid-max ratio columns
        with_err = [('y_ref', 'y_ref_err')]
        for k in list(row):
            if k.startswith(('y_central_max_d', 'y_central_min_d')):
                with_err.append((k, k.replace('y_central_max_', 'y_central_max_err_')
                                 .replace('y_central_min_', 'y_central_min_err_')))
        for k, ek in with_err:
            if k in row and np.isfinite(row[k]):
                rt = ratio(row[k], row.get(ek, 0.), s)
                row['ratio_' + k[2:]] = rt['value']
                row['ratio_' + k[2:] + '_err'] = rt['err']
                row['ratio_' + k[2:] + '_err_sim'] = rt['err_sim']
        for k in list(row):
            if k.startswith(('y_profile_', 'y_max_any', 'y_min_any', 'y_gridmax')):
                row['ratio_' + k[2:]] = row[k] / s[0]
        cons = [c for c in sims['consistent'] if pname in c['parts']]
        if cons:
            for k in ('y_central_max_d4', 'y_profile_hi_d4', 'y_max_any', 'y_ref'):
                if k in row:
                    r = [row[k] / c['parts'][pname][0] for c in cons]
                    row[f'ratio_{k[2:]}_consistent_min'], row[f'ratio_{k[2:]}_consistent_max'] = min(r), max(r)
            row['n_consistent'] = len(cons)
        else:
            row['n_consistent'] = 0

    def base(route, pname, fam, variant, tl) -> Dict:
        return {'sample': sample, 'route': route, 'part': pname, 'family': fam, 'variant': variant, 'T_d': tl,
                'beta_six': beta6, 'T_six': T6}

    # The radio 2-sigma upper limit, one per part and alpha, at the SIX-BAND SPECTRUM (held fixed over the beta scan:
    # the Estimate 6 recipe, not a worst case profiled over beta): the three-component exact solve of the six-bin band
    # sums (Estimate 2's), as a profile-likelihood limit (R + 2 sigma with the Hartlap factor), clamped at >= 0. It is
    # spread over the bins as a central point source (point-source template, sums to 1) for BOTH routes, so the six-bin
    # total subtracted is the same. The per-bin point-source fit's own result is recorded beside it (not used).
    R_up, R_up_ps, limit_failures = {}, {}, []
    for pname, pdat in inp['parts'].items():
        for a in alphas:
            k = f'{pname}:radio'
            r = fit_one('sum', [(pname, pdat['d'], pdat['S'])], sp, ['tsz', 'dust', 'radio'], [beta6], T6, a, stats)
            R_up[(pname, a)] = radio_limit(r, k)
            if not np.isfinite(R_up[(pname, a)]['R_up']):
                limit_failures.append(f"{sample}/{pname}/alpha={a:g}: radio limit not available ({r['status']}: "
                                      f"{r['message']})")
            if 'perbin' in routes:
                r = fit_one('perbin', [(pname, pdat['d'], pdat['S'])], sp, ['tsz', 'dust'], [beta6], T6, a, stats,
                            ps=[pst[pname]])
                R_up_ps[(pname, a)] = {'R': r['Y'].get(k, np.nan), 'R_err_jk': r['Y_err'].get(k, np.nan),
                                       'R_profile': r['Yp'].get(k, np.nan), 'R_err_profile': r['Yp_err'].get(k, np.nan),
                                       'status': r['status'], 'message': r['message']}

    def radio_sub(route: str, pname: str):
        def f(al):
            return np.outer(pst[pname], sp.radio(al)) * R_up[(pname, al)]['R_up']
        return f

    for route in routes:
        for pname, pdat in inp['parts'].items():
            for fam, fc in fams.items():
                if fam == 'b_two_beta' or route not in fc.get('routes', routes):
                    continue
                comps = list(fc['components'])
                ps_t = None
                if fc.get('radio_shape') == 'point_source':
                    comps = [c for c in comps if c != 'radio']
                    ps_t = pst[pname]
                als = [None]
                if 'radio' in fc['components'] and not fc.get('radio_fixed'):
                    als = alphas
                if fc.get('radio_fixed'):
                    als = [a for a in akey if np.isfinite(R_up[(pname, a)]['R_up'])]   # failures: limit_failures
                    if not als:
                        continue
                sub_fn = radio_sub(route, pname) if fc.get('radio_fixed') else None
                recs = scan_records(route, pname, pdat, sp, comps, betas, Ts, als, stats, ps_t, sub_fn)
                key = f"{sample}|{route}|{pname}|{fam}"
                grids_out[key] = recs
                # summaries: per alpha (or none) x (each T_d, all T_d)
                for al in als:
                    ra = [r for r in recs if (al is None or abs(r['alpha'] - al) < 1e-9)]
                    variant = 'none' if al is None else f"alpha={al:g}"
                    if fc.get('radio_fixed'):
                        q = R_up[(pname, al)]
                        variant += (f" R_up={q['R_up']:.4g}uK at the six-band spectrum, fixed over beta (sums: "
                                    f"R={q['R']:.4g}+-{q['R_err_profile']:.3g}{'; clamped at 0' if q['clamped'] else ''})")
                    for tl, T in Ts + [('all', None)]:
                        rt = ra if T is None else [r for r in ra if r['T_label'] == tl]
                        row = base(route, pname, fam, variant, tl)
                        row.update(summarise(rt, levels, (beta6, T6)))
                        add_ratios(row, pname)
                        nl = [r for r in rt if r['status'] in ('underdetermined', 'degenerate')]
                        if nl:
                            row['null_vector'] = json.dumps(nl[0]['null'][:1])
                            row['message'] = nl[0]['message']
                        summ.append(row)
                if len(als) > 1:
                    for tl, T in Ts + [('all', None)]:
                        rt = recs if T is None else [r for r in recs if r['T_label'] == tl]
                        row = base(route, pname, fam, 'alpha scanned', tl)
                        row.update(summarise(rt, levels, None))
                        add_ratios(row, pname)
                        summ.append(row)
                # degeneracies at the six-band spectrum
                for al in als:
                    r0 = fit_one(route, [(pname, pdat['d'], pdat['S'])], sp, comps, [beta6], T6, al, stats,
                                 None if ps_t is None else [ps_t], None if sub_fn is None else [sub_fn(al)])
                    dg = {'sample': sample, 'route': route, 'part': pname, 'family': fam,
                          'variant': 'none' if al is None else f"alpha={al:g}", 'beta': beta6, 'T_d': T6,
                          'status': r0['status'], 'dof': r0['dof'], 'chi2': r0['chi2'], 'fisher_cond': r0['fisher_cond'],
                          'cond_blocks': r0['cond_blocks'], 'cond_z': r0['cond_z'],
                          'y': r0['Y'].get(pname, np.nan), 'y_err': r0['Y_err'].get(pname, np.nan),
                          'message': r0['message']}
                    for g, v in r0['corr'].get(pname, {}).items():
                        dg[f'corr_y_{g}'] = v
                    if r0['null']:
                        dg['null_vector'] = json.dumps(r0['null'][:1])
                    degen.append(dg)
                # per-bin values at the six-band spectrum (one block per bin, the same fit as the perbin route)
                if route == 'perbin' and ps_t is None:
                    for al in als:
                        r0 = fit_one('perbin', [(pname, pdat['d'], pdat['S'])], sp, comps, [beta6], T6, al, stats,
                                     None, None if sub_fn is None else [sub_fn(al)])
                        if r0['theta'] is None:
                            continue
                        k = len(comps)
                        for i in range(6):
                            rb = fit_one('sum', [(pname, pdat['d'][i:i + 1], pdat['S'][:, i:i + 1])], sp, comps,
                                         [beta6], T6, al, stats, None,
                                         None if sub_fn is None else [sub_fn(al)[i:i + 1]])
                            pbr = {'sample': sample, 'part': pname, 'family': fam,
                                   'variant': 'none' if al is None else f"alpha={al:g}", 'R0_arcmin': float(inp['R0'][i]),
                                   'beta': beta6, 'T_d': T6, 'y': float(r0['theta'][i * k]),
                                   'y_err': float(r0['theta_err'][i * k]), 'status': rb['status'],
                                   'chi2_bin': rb['chi2'], 'dof_bin': rb['dof'],
                                   'y_map_fid': float(pdat['ymaps']['nilc-fid'][i]),
                                   'y_map_fid_err': float(np.sqrt(jk_cov(pdat['ymaps_S']['nilc-fid'][:, i:i + 1])[0, 0]))}
                            for j, c in enumerate(comps[1:], 1):
                                pbr[f'{c}'] = float(r0['theta'][i * k + j])
                                pbr[f'{c}_err'] = float(r0['theta_err'][i * k + j])
                            perbin.append(pbr)
        # family b: inner and 1.96' hole jointly, beta inside x beta outside
        fc = fams.get('b_two_beta')
        if fc is not None:
            pin, pout = fc['parts']
            b2 = grid(cfg['grids']['beta_2d'])
            for tl, T in Ts:
                recs = []
                for bi in b2:
                    for bo in b2:
                        r = fit_one(route, [(pin, inp['parts'][pin]['d'], inp['parts'][pin]['S']),
                                            (pout, inp['parts'][pout]['d'], inp['parts'][pout]['S'])], sp,
                                    fc['components'], [float(bi), float(bo)], T, None, stats)
                        rec = {'T_label': tl, 'T_d': T, 'beta_in': float(bi), 'beta_out': float(bo),
                               'status': r['status'], 'chi2': r['chi2'], 'dof': r['dof'], 'hartlap': r['hartlap'],
                               'cond_blocks': r['cond_blocks'], 'cond_z': r['cond_z'], 'fisher_cond': r['fisher_cond']}
                        for nm in (pin, pout, f'{pin}+{pout}'):
                            for q in ('Y', 'Y_err', 'Yp', 'Yp_err'):
                                rec[f'{q}:{nm}'] = r[q].get(nm, np.nan)
                        recs.append(rec)
                grids_out[f"{sample}|{route}|{pin}+{pout}|b_two_beta|{tl}"] = recs
                ok = [r for r in recs if r['status'] == 'ok']
                if not ok:
                    continue
                chi = np.array([r['chi2'] for r in ok])
                G = chi.min()
                diag = [r for r in ok if abs(r['beta_in'] - r['beta_out']) < 1e-9]
                Gd = min(r['chi2'] for r in diag)
                ib = ok[int(np.argmin(chi))]
                for nm, label in ((pin, pin), (pout, pout), (f'{pin}+{pout}', 'v2 (inner + hole1.96)')):
                    row = base(route, label, 'b_two_beta', 'beta_in x beta_out', tl)
                    row.update(dof=ok[0]['dof'], chi2_min=G, beta_in_best=ib['beta_in'], beta_out_best=ib['beta_out'],
                               chi2_min_one_beta=Gd, dchi2_one_beta_minus_two=float(Gd - G),
                               cond_z_max=float(np.max([r['cond_z'] for r in ok])), hartlap=ok[0]['hartlap'])
                    Y = np.array([r[f'Y:{nm}'] for r in ok])
                    Ye = np.array([r[f'Y_err:{nm}'] for r in ok])
                    Yp = np.array([r[f'Yp:{nm}'] for r in ok])
                    Ype = np.array([r[f'Yp_err:{nm}'] for r in ok])
                    row['y_max_any'] = float(Y.max())
                    region2d = {}
                    for lev in list(levels) + list(stats['dchi2_levels_2d']):
                        m = chi - G <= lev + 1e-12
                        is2d = lev in stats['dchi2_levels_2d']
                        tag = f"2Dregion_d{lev:g}" if is2d else f"d{lev:g}"
                        j = np.flatnonzero(m)[np.argmax(Y[m])]
                        bi_ok = np.array([r['beta_in'] for r in ok])[m]
                        bo_ok = np.array([r['beta_out'] for r in ok])[m]
                        row[f'beta_in_range_{tag}'] = f"{bi_ok.min():.2f}-{bi_ok.max():.2f}"
                        row[f'beta_out_range_{tag}'] = f"{bo_ok.min():.2f}-{bo_ok.max():.2f}"
                        if is2d:
                            # the joint 68/95% region of (beta_in, beta_out): it describes the betas, not a bound on y
                            region2d[f'y_central_max_in_{tag}_not_a_y_bound'] = float(Y[j])
                            continue
                        row[f'y_central_max_{tag}'], row[f'y_central_max_err_{tag}'] = float(Y[j]), float(Ye[j])
                        row[f'beta_in_at_max_{tag}'], row[f'beta_out_at_max_{tag}'] = ok[j]['beta_in'], ok[j]['beta_out']
                        rad = np.sqrt(np.clip(lev - (chi - G), 0., None)) * Ype
                        row[f'y_profile_hi_{tag}'] = float(np.max((Yp + rad)[m]))
                        row[f'y_profile_lo_{tag}'] = float(np.min((Yp - rad)[m]))
                    simname = pin if nm == pin else (pout if nm == pout else 'v2')
                    add_ratios(row, simname)
                    for k2, v2 in region2d.items():
                        row[k2] = v2
                        if 'y_sim' in row:
                            row['ratio' + k2[1:]] = v2 / row['y_sim']
                    summ.append(row)
        log(f"[foreground_bound] {sample}/{route}: done")
    # model pairs: family best fits with dof > 0 on the same route and part, |dchi2| < 1 -> indistinguishable
    for route in routes:
        for pname in inp['parts']:
            cand = [r for r in summ if r['route'] == route and r['part'] == pname and r['T_d'] != 'all' and
                    r.get('dof', 0) and r['dof'] > 0 and np.isfinite(r.get('chi2_min', np.nan)) and
                    r['variant'] != 'alpha scanned' and r['family'] != 'b_two_beta']
            for i in range(len(cand)):
                for j in range(i + 1, len(cand)):
                    a, b = cand[i], cand[j]
                    if a['dof'] != b['dof']:
                        continue
                    dc = abs(a['chi2_min'] - b['chi2_min'])
                    pairs.append({'sample': sample, 'route': route, 'part': pname,
                                  'model_a': f"{a['family']} {a['variant']} T_d {a['T_d']} beta {a['beta_best']:g}",
                                  'model_b': f"{b['family']} {b['variant']} T_d {b['T_d']} beta {b['beta_best']:g}",
                                  'chi2_a': a['chi2_min'], 'chi2_b': b['chi2_min'], 'dof': a['dof'], 'abs_dchi2': dc,
                                  'indistinguishable': bool(dc < 1.),
                                  'ratio_ref_a': a.get('ratio_ref', np.nan), 'ratio_ref_b': b.get('ratio_ref', np.nan)})
    return {'summary': summ, 'grids': grids_out, 'perbin': perbin, 'degen': degen, 'pairs': pairs, 'R_up': R_up,
            'limit_failures': limit_failures,
            'R_up_ps': R_up_ps,
            'beta6': beta6, 'T6': T6}


def key_rows(summ: List[Dict], sample: str, route: str, akey: Sequence[float], bound_route: str = 'sum',
             pte_min: float = 0.01) -> List[Dict]:
    """The condensed table per sample and part: y over the standard simulation.

    Rows of bound_route are the quoted bounds; the other route's rows are a cross-check (its Delta chi2 over beta is
    not a likelihood ratio). 'bound usable' requires every available goodness of fit of the best dust fit to have
    PTE > pte_min: the per-bin route's (dof after beta) and, on the sum route, its own when the best beta is at a grid
    edge (then beta used no degree of freedom; otherwise the sum route has none left). 'grid-limited' says which grid
    edge the allowed beta set reaches. dof-0 columns are prior-driven ranges over the beta grid, not bounds."""
    out = []
    from scipy.stats import chi2 as chi2_dist

    def pte(c, dof) -> float:
        return float(chi2_dist.sf(c, dof)) if (np.isfinite(c) and dof) else np.nan

    def find(part, fam, variant_prefix, tl='all', rt=None) -> Optional[Dict]:
        r = [x for x in summ if x['sample'] == sample and x['route'] == (rt or route) and x['part'] == part and
             x['family'] == fam and str(x['variant']).startswith(variant_prefix) and x['T_d'] == tl]
        return r[0] if r else None

    D0 = 'dof 0, prior-driven, not a bound'
    for part in ('inner', 'hole1.96', 'hole2.59', 'v2'):
        a6 = find(part, 'a_dust', 'none', 'six')
        aall = find(part, 'a_dust', 'none', 'all')
        if a6 is None or aall is None:
            continue
        # usability of the dust bound
        tests = []
        pb = find(part, 'a_dust', 'none', 'all', 'perbin')
        if pb is not None and pb.get('dof_after_beta'):
            tests.append(('per-bin best, dof after beta', pte(pb.get('chi2_min', np.nan), pb['dof_after_beta'])))
        if aall.get('dof_after_beta'):
            tests.append((f'{route} best, dof after beta', pte(aall.get('chi2_min', np.nan), aall['dof_after_beta'])))
        elif aall.get('beta_best_at_edge'):
            tests.append((f'{route} best at a grid edge, dof {aall.get("dof")}',
                          pte(aall.get('chi2_min', np.nan), aall.get('dof', 0))))
        usable = all(np.isfinite(v) and v > pte_min for _, v in tests) if tests else False
        row = {'sample': sample, 'route': route,
               'role': 'bound' if route == bound_route else 'cross-check (per-bin dchi2 over beta not a likelihood ratio)',
               'part': part, 'sim': a6.get('sim', ''), 'sim_calibrated': a6.get('sim_calibrated', ''),
               'sim_frac_err': a6.get('sim_frac_err', np.nan),
               'six_band: ratio': a6.get('ratio_ref', np.nan), 'six_band: err': a6.get('ratio_ref_err', np.nan),
               'six_band: chi2/dof': f"{a6.get('chi2_ref', np.nan):.2f}/{a6.get('dof', '')}",
               'six_band: PTE': pte(a6.get('chi2_ref', np.nan), a6.get('dof', 0)),
               'dust: best chi2/dof (all T_d)': f"{aall.get('chi2_min', np.nan):.2f}/{aall.get('dof', '')}",
               'dust: dchi2(beta=0)': aall.get('dchi2_beta0', np.nan),
               'dust: beta set dchi2<=4': f"{aall.get('beta_lo_d4', np.nan):.2f}-{aall.get('beta_hi_d4', np.nan):.2f}",
               'dust: bound usable': 'yes' if usable else 'NO',
               'dust: usability test (PTE)': '; '.join(f"{n}: {v:.3g}" for n, v in tests) or 'none available',
               'dust: bound grid-limited': aall.get('grid_limited_d4', ''),
               'dust: largest central, dchi2<=4': aall.get('ratio_central_max_d4', np.nan),
               'dust: largest central err': aall.get('ratio_central_max_d4_err', np.nan),
               'dust: profile upper, dchi2<=4': aall.get('ratio_profile_hi_d4', np.nan),
               'dust: largest at any beta': aall.get('ratio_max_any', np.nan),
               'dust: smallest at any beta': aall.get('ratio_min_any', np.nan)}
        for a in akey:
            rf = find(part, 'd_radio_fixed', f"alpha={a:g}", 'all')
            lab = f'radio fixed at 2sig@six-band a={a:g}'
            if rf is not None:
                row[f'{lab}: largest central, dchi2<=4'] = rf.get('ratio_central_max_d4', np.nan)
                row[f'{lab}: profile upper, dchi2<=4'] = rf.get('ratio_profile_hi_d4', np.nan)
                row[f'{lab}: chi2_min/dof'] = f"{rf.get('chi2_min', np.nan):.2f}/{rf.get('dof', '')}"
                row[f'{lab}: PTE (dof - 1)'] = pte(rf.get('chi2_min', np.nan), rf.get('dof_after_beta', 0))
            else:
                row[f'{lab}: largest central, dchi2<=4'] = 'radio limit not available (see checks.csv)'
        rc = find(part, 'c_cmb', 'none', 'all')
        if rc is not None:
            row[f'CMB term ({D0}): grid max'] = rc.get('ratio_max_any', np.nan)
            row[f'CMB term ({D0}): grid max + 2 sigma'] = rc.get('ratio_gridmax_plus2sig_prior_driven', np.nan)
        for a in akey:
            re_ = find(part, 'e_radio_fixed_cmb', f"alpha={a:g}", 'all')
            if re_ is not None:
                row[f'radio 2sig@six-band a={a:g} + CMB ({D0}): grid max'] = re_.get('ratio_max_any', np.nan)
        rfree = find(part, 'd_radio', 'alpha scanned', 'all')
        if rfree is not None:
            row[f'radio free ({D0}): grid max over beta, alpha'] = rfree.get('ratio_max_any', np.nan)
            row[f'radio free ({D0}): grid max + 2 sigma'] = rfree.get('ratio_gridmax_plus2sig_prior_driven', np.nan)
        rps = find(part, 'd_radio_ps', 'alpha scanned', 'all', 'perbin')
        if rps is not None:
            if rps.get('n_fitted', 0):
                row['point-source radio (per-bin, cross-check): largest central dchi2<=4'] = \
                    rps.get('ratio_central_max_d4', np.nan)
                row['point-source radio (per-bin): chi2_min/dof'] = f"{rps.get('chi2_min', np.nan):.2f}/{rps.get('dof', '')}"
            else:
                row['point-source radio (per-bin, cross-check): largest central dchi2<=4'] = \
                    f"not fitted: {rps.get('statuses', '')} (the part's bins carry one number; see README)"
        if aall.get('n_consistent') and 'ratio_central_max_d4_consistent_min' in aall:
            row['dust largest central dchi2<=4, lensing-consistent range'] = \
                f"{aall['ratio_central_max_d4_consistent_min']:.3f}-{aall['ratio_central_max_d4_consistent_max']:.3f}"
            row['dust profile upper dchi2<=4, lensing-consistent range'] = \
                f"{aall['ratio_profile_hi_d4_consistent_min']:.3f}-{aall['ratio_profile_hi_d4_consistent_max']:.3f}"
            row['six-band, lensing-consistent range'] = \
                f"{aall.get('ratio_ref_consistent_min', np.nan):.3f}-{aall.get('ratio_ref_consistent_max', np.nan):.3f}"
        out.append(row)
    return out


def decomposition_rows(results: Dict, compare: List[Dict], cfg: Dict) -> List[Dict]:
    """From the exploratory number to the reviewed one, one change at a time (inner part, a_dust, per T_d): (1) the
    legacy L1six-type y with the sum-level chi2 on the 0.25 grid (Estimate 6); (2) the same chi2 and grid, the y of the
    reviewed sum route; (3) the sum route on the fine grid; (4) the per-bin route (its y and its grouped chi2) on the
    fine grid."""
    eg = grid(cfg['reproduction']['est6_grid'])
    out = []
    for s, res in results.items():
        std = res['sims']['standard']
        if std is None:
            continue
        ys = std['parts']['inner'][0]
        for c in [c for c in compare if c['sample'] == s]:
            tl = c['T_label']
            row = {'sample': s, 'T_d': tl, '1 legacy y, sum chi2, grid 0.25: beta=0': c.get('ratio_beta0'),
                   '1: largest central dchi2<=4': c.get('ratio_max_dchi2_4'),
                   '1: dchi2(beta=0)': c['sumlevel_dchi2_beta0']}
            for route, lab in (('sum', '2/3 sum route'), ('perbin', '4 per-bin route')):
                recs = [r for r in res['grids'].get(f"{s}|{route}|inner|a_dust", []) if r['T_label'] == tl and
                        r['status'] in ('ok', 'exact')]
                if not recs:
                    continue
                for gname, gsel in (('grid 0.25', lambda b: np.any(np.abs(eg - b) < 1e-9)), ('fine grid', lambda b: True)):
                    if route == 'perbin' and gname == 'grid 0.25':
                        continue
                    rr = [r for r in recs if gsel(r['beta'])]
                    chi = np.array([r['chi2'] for r in rr])
                    Y = np.array([r['Y'] for r in rr])
                    m = chi <= chi.min() + 4.
                    b0 = [r for r in rr if abs(r['beta']) < 1e-9]
                    row[f'{lab}, {gname}: beta=0'] = b0[0]['Y'] / ys if b0 else np.nan
                    row[f'{lab}, {gname}: largest central dchi2<=4'] = float(Y[m].max() / ys)
                    row[f'{lab}, {gname}: dchi2(beta=0)'] = float(b0[0]['chi2'] - chi.min()) if b0 else np.nan
                    row[f'{lab}, {gname}: dof'] = rr[0]['dof']
            out.append(row)
    return out


##################################################################################
# figures

COLOURS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']


def figure_beta(res: Dict, sample: str, route: str, ax_y, ax_c) -> None:
    """Inner y over the standard simulation against beta, per T_d (route), and the chi2 curve (separate axes)."""
    key = f"{sample}|{route}|inner|a_dust"
    recs = res['grids'][key]
    std = res['sims']['standard']
    s = std['parts']['inner'][0] if std else np.nan
    for k, (tl, _) in enumerate(res['Ts']):
        rr = [r for r in recs if r['T_label'] == tl]
        b = np.array([r['beta'] for r in rr])
        y = np.array([r['Y'] for r in rr]) / s
        e = np.array([r['Y_err'] for r in rr]) / s
        chi = np.array([r['chi2'] for r in rr])
        lab = f"T_d = {res['T6']:.1f} K (six-band)" if tl == 'six' else f"T_d = {tl} K"
        ax_y.plot(b, y, color=COLOURS[k], lw=2, label=lab)
        if tl == 'six':
            ax_y.fill_between(b, y - e, y + e, color=COLOURS[k], alpha=0.15, lw=0)
        ax_c.plot(b, chi - np.nanmin(chi), color=COLOURS[k], lw=2, label=lab)
    for lev in (1, 4):
        ax_c.axhline(lev, color='#52514e', lw=0.8, ls=':')
    ax_y.axhline(1, color='#52514e', lw=0.8)
    ax_y.set_ylabel('inner y / y_sim (lensfit)')
    ax_c.set_ylabel(r'$\Delta\chi^2$ (dust index)')
    ax_c.set_xlabel(r'dust index $\beta$')
    ax_c.set_ylim(0, 25)
    ax_y.set_title(f"{sample}, {route} route" + ('' if route == 'sum' else
                   ' (cross-check: dchi2 over beta not a likelihood ratio)'), fontsize=9)


def make_figures(cfg: Dict, results: Dict, out_root: str, log=print) -> List[str]:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    figdir = cfg['output']['figure_dir']
    pre = cfg['output']['figure_prefix']
    written = []
    samples = [s for s in cfg['output']['figure_samples'] if s in results]

    def save(fig, name):
        for ext in ('png', 'pdf'):
            dst = os.path.join(figdir, f"{pre}{name}.{ext}")
            if os.path.exists(dst):
                raise FileExistsError(f"refusing to overwrite {dst}")
        os.makedirs(os.path.join(out_root, 'figures'), exist_ok=True)
        for ext in ('png', 'pdf'):
            p = os.path.join(out_root, 'figures', f"{pre}{name}.{ext}")
            fig.savefig(p, format=ext, bbox_inches='tight', dpi=130)
            os.makedirs(figdir, exist_ok=True)
            shutil.copy2(p, os.path.join(figdir, f"{pre}{name}.{ext}"))
            written.extend([p, os.path.join(figdir, f"{pre}{name}.{ext}")])
        plt.close(fig)

    if samples:
        fig, axs = plt.subplots(2, len(samples) * 2,
                                figsize=(5.2 * len(samples) * 2, 7), sharex=True,
                                gridspec_kw={'height_ratios': [2, 1]})
        axs = np.atleast_2d(axs)
        for j, s in enumerate(samples):
            for k, route in enumerate(('perbin', 'sum')):
                col = 2 * j + k
                figure_beta(results[s], s, route, axs[0, col], axs[1, col])
        axs[0, 0].legend(fontsize=8, frameon=False)
        fig.suptitle("Inner part (inside the 1.96' hole): three-band y with tSZ + one modified blackbody against beta. "
                     "Bands 1.88', simulation 1.6' (beam caveat, no correction)", fontsize=9)
        save(fig, 'beta_scan')
    # the ladder
    rungs = [('six-band spectrum', lambda r: r.get('six_band: ratio')),
             ('dust, largest central (dchi2<=4)', lambda r: r.get('dust: largest central, dchi2<=4')),
             ('dust, profile upper (dchi2<=4)', lambda r: r.get('dust: profile upper, dchi2<=4')),
             ('dust, any beta', lambda r: r.get('dust: largest at any beta')),
             ('+ radio fixed at 2 sigma (six-band spectrum, alpha 0)',
              lambda r: r.get('radio fixed at 2sig@six-band a=0: largest central, dchi2<=4')),
             ('+ radio free: grid max (dof 0, not a bound)',
              lambda r: r.get('radio free (dof 0, prior-driven, not a bound): grid max over beta, alpha')),
             ('+ CMB term: grid max (dof 0, not a bound)',
              lambda r: r.get('CMB term (dof 0, prior-driven, not a bound): grid max')),
             ('+ radio 2 sigma (alpha 0) + CMB: grid max (dof 0, not a bound)',
              lambda r: r.get('radio 2sig@six-band a=0 + CMB (dof 0, prior-driven, not a bound): grid max'))]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=False)
    allkeys = [k for s in results for k in results[s]['key'] if k['route'] == cfg['bound_route']]
    smp = list(results)
    for ia, part in enumerate(('inner', 'hole1.96')):
        ax = axs[ia]
        for k, (lab, fn) in enumerate(rungs):
            xs, ys, xo, yo = [], [], [], []
            for i, s in enumerate(smp):
                r = [q for q in allkeys if q['sample'] == s and q['part'] == part]
                v = fn(r[0]) if r else None
                if isinstance(v, (int, float, np.floating)) and np.isfinite(v):
                    bad = 1 <= k <= 3 and r[0].get('dust: bound usable') != 'yes'
                    (xo if bad else xs).append(i + (k - len(rungs) / 2) * 0.08)
                    (yo if bad else ys).append(v)
            ax.plot(xs, ys, ls='none', marker='osD^v<>p'[k], ms=7, color=COLOURS[k], label=lab,
                    mec='#fcfcfb', mew=1)
            if xo:   # a dust bound whose best fit fails the goodness-of-fit test: open marker
                ax.plot(xo, yo, ls='none', marker='osD^v<>p'[k], ms=7, mfc='none', mec=COLOURS[k], mew=1.5)
        ax.axhline(1, color='#52514e', lw=0.8)
        ax.set_xticks(range(len(smp)))
        ax.set_xticklabels(smp)
        ax.set_ylabel('y / y_sim (FLAMINGO L1_m9, lensfit)')
        ax.set_title(f"{'inner part' if part == 'inner' else 'outside the 1.96-arcmin hole'} "
                     f"({cfg['bound_route']} route)", fontsize=10)
    axs[1].legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(1.01, 1))
    fig.suptitle("Worst-case ladder (the v2 filter and the central-hole v2 filter, three bands at 1.88'; simulations at "
                 "1.6': beam caveat, no correction). LRG 4: lensfit not calibrated; BGS: standard sample excluded by "
                 "the lensing. Open markers: dust bound not usable (best fit PTE < pte_min)", fontsize=8)
    save(fig, 'ladder')
    log(f"[foreground_bound] figures: {len(written)} files")
    return written


##################################################################################
# outputs

def write_table(rows: List[Dict], stem: str, root: str, note: str) -> List[str]:
    """csv + md through tsz_pilot_summary.write_table (inside root), the note also as a '#' comment line at the top of
    the csv (so the beam caveat travels with it); returns the paths written ([] when there are no rows)."""
    from tsz_pilot_summary import write_table as wt
    from tsz_stack import save_text_atomic
    if not rows:
        return []
    wt(rows, os.path.join(root, stem), root, note=note)
    p = os.path.join(root, stem + '.csv')
    with open(p) as f:
        body = f.read()
    save_text_atomic(p, root, '# ' + ' '.join(note.split()) + '\n' + body)
    return [p, os.path.join(root, stem + '.md')]


def readme(cfg: Dict, results: Dict, checks: List[Dict], cond_rows: List[Dict], compare: List[Dict], beam: List[Dict],
           files: List[str], run: Dict) -> str:
    """The run summary: routes, the key table of the bound route, the exploratory routes, conditioning, beam, limits."""
    nfail = sum(1 for c in checks if c['status'] == 'FAIL')
    br = cfg['bound_route']
    D0 = 'dof 0, prior-driven, not a bound'

    def f3(v) -> str:
        return f"{v:.3f}" if isinstance(v, (int, float, np.floating)) and np.isfinite(v) else str(v)

    L = ['# Foreground bound inside the central hole (tsz_foreground_bound.py)', '',
         TERMS, '', beam_note(cfg['beam']['point_leak']), '',
         f"Run {run['timestamp']}, git {run['git']['commit']} (dirty: {run['git']['dirty']}), config "
         f"{run['config_path']}. Samples: {', '.join(results)}. Checks: {len(checks)} rows, {nfail} FAIL.", '',
         '## Routes and statistics', '',
         f'- **Every quoted bound uses the {br} route**: one 3 x 3 block on the six-bin band sums (generalised least '
         'squares). Its covariance does not depend on beta, so Delta chi2 over beta is a likelihood ratio and the '
         'profile interval of y is a proper one; its coverage is tested on injected data '
         '(tests/test_tsz_foreground_bound.py).',
         '- The perbin route (one 3 x 3 block per radial bin, amplitudes free per bin, y summed) is a cross-check only. '
         'Its chi2 is a quadratic form of residuals grouped in two radial halves '
         f"({cfg['stats'].get('perbin_residual_groups')}; the per-bin dof is this grouped dof), and that grouped "
         'statistic changes with beta, so its Delta chi2 over beta is not a likelihood ratio. Its chi2 at one fixed '
         'spectrum is a valid goodness of fit and is used in the usability test.',
         '- Covariances inverted by the reviewed fits: the 3 x 3 weight blocks, the residual blocks (at most 5 x 5) '
         f"and, where its condition number passes {cfg['stats']['cond_max']:g}, the 6 x 6 of chi2_allbins. Each "
         'correlation condition number is checked; above the threshold the fit is refused, never regularised. The '
         'reproduction of the documented L1six route inverts its 27 x 27, 21 x 21 and 18 x 18 band covariances, as '
         'that route does (condition numbers below).',
         '- Errors: jackknife of the refits with fixed weights; Hartlap factor of max(dim z, 3) on every chi2 inverse. '
         'Ratios to the simulation: data jackknife and simulation bootstrap in quadrature for the six-band and '
         '"largest central" columns; the profile, any-beta and grid-max ratio columns do NOT carry the simulation '
         'bootstrap error (sim_frac_err, 0.7-2.6% in these samples).',
         '- "largest central": the largest fitted y among grid points with Delta chi2 <= 4 (the exploratory '
         'quantity). "profile upper": the upper end of the profile-likelihood interval of y (Delta chi2 <= 4), '
         'statistical error included.',
         f"- **Usable**: every available goodness of fit of the best dust fit has PTE > {cfg['stats']['pte_min']:g} "
         '(the per-bin chi2 with dof after beta; on the sum route its own chi2 only when the best beta sits at a grid '
         'edge, since otherwise it has no dof left). **Grid-limited**: the allowed beta set reaches a grid edge; '
         'beta = 0 is a physical edge (a modified blackbody with beta < 0 is not considered), beta = 3.5 is not '
         '(the bound could move if the grid were extended).',
         f'- dof = 0 families (CMB term, free radio, radio + CMB): no goodness of fit and every beta on the grid is '
         f'allowed, so their "grid max" and "grid max + 2 sigma" are ranges set by the grid [0, 3.5] ({D0}). No '
         'profile interval is given for them.',
         '- Radio "fixed at 2 sigma": R + 2 sigma (profile, Hartlap) of the exact three-component solve of the six-bin '
         'sums at the SIX-BAND SPECTRUM, clamped at >= 0, then held fixed over the beta scan (the Estimate 6 recipe): '
         'it is not a worst case profiled over beta and radio together. On the per-bin route it is spread over the '
         'bins as a central point source.',
         '- The per-bin point-source radio fit (d_radio_ps) is refused for the inner part in every sample: the inner '
         "part's six bins carry one number (residuals correlate 0.8-0.99 across bins), so one point-source amplitude "
         'is degenerate with the per-bin amplitudes up to noise (residual covariance above the condition threshold).',
         '- Family b (beta inside and outside the hole): its 2-D-level columns (2Dregion) describe the joint '
         '(beta_in, beta_out) region, not a bound on y. Each part uses its own block weights; the chi2 uses the '
         'joint residual covariance.', '',
         f'## Key table ({br} route; y over the standard simulation, FLAMINGO L1_m9 lensfit)', '']
    for s, res in results.items():
        for r in res['key']:
            if r['route'] != br or r['part'] not in ('inner', 'hole1.96'):
                continue
            L.append(f"- {s} {r['part']}: six-band {f3(r['six_band: ratio'])} +- {f3(r['six_band: err'])} "
                     f"(chi2/dof {r['six_band: chi2/dof']}); dust: bound usable {r['dust: bound usable']} "
                     f"({r['dust: usability test (PTE)']}), grid-limited {r['dust: bound grid-limited']}, "
                     f"dchi2(beta=0) {f3(r['dust: dchi2(beta=0)'])}, beta set {r['dust: beta set dchi2<=4']}; "
                     f"largest central {f3(r['dust: largest central, dchi2<=4'])}, profile upper "
                     f"{f3(r['dust: profile upper, dchi2<=4'])}, any beta {f3(r['dust: largest at any beta'])}; "
                     f"radio fixed at 2 sigma at the six-band spectrum (alpha -0.7 / 0) "
                     f"{f3(r.get('radio fixed at 2sig@six-band a=-0.7: largest central, dchi2<=4', np.nan))} / "
                     f"{f3(r.get('radio fixed at 2sig@six-band a=0: largest central, dchi2<=4', np.nan))}; "
                     f"{D0}: CMB term grid max {f3(r.get(f'CMB term ({D0}): grid max', np.nan))}, radio free grid max "
                     f"{f3(r.get(f'radio free ({D0}): grid max over beta, alpha', np.nan))}, radio 2 sigma (alpha 0) + "
                     f"CMB grid max {f3(r.get(f'radio 2sig@six-band a=0 + CMB ({D0}): grid max', np.nan))}. "
                     f"Simulation calibrated: {r['sim_calibrated']}.")
    lf = [x for res in results.values() for x in res.get('limit_failures', [])]
    L += ['', '## Radio limits not available', ''] + ([f'- {x}' for x in lf] or ['- none'])
    L += ['', '## Exploratory routes recomputed (Estimates 2 and 6)', '',
          '| sample | T_d | legacy inner/sim beta=0 | sum-level inner/sim beta=0 | legacy largest (sum-level dchi2<=4) | '
          'sum-level dchi2(beta=0) |', '|---|---|---|---|---|---|']
    for r in compare:
        L.append(f"| {r['sample']} | {r['T_label']} | {f3(r.get('ratio_beta0', np.nan))} | "
                 f"{f3(r.get('ratio_sumlevel_beta0', np.nan))} | {f3(r.get('ratio_max_dchi2_4', np.nan))} | "
                 f"{r['sumlevel_dchi2_beta0']:.2f} |")
    L += ['', '## Conditioning of the documented route (reproduced only; not used for the bounds)', '']
    for c in cond_rows:
        L.append(f"- {c['sample']}: {c['what']}: dim {c['dim']}, correlation condition number {c['cond_corr']:.3g}"
                 f"{' (above the threshold)' if c['over_threshold'] else ''}")
    L += ['', '## Beam', '']
    for b in beam:
        L.append(f"- {b['sample']}: {b['item']}: {b['value']:.4g}" + (f" +- {b['err']:.3g}" if 'err' in b else '') +
                 f" ({b['note']})")
    L += ['', '## What this cannot do', '',
          '- Bound a spectrum outside the families scanned (two dust components, a beta that changes inside a part, '
          'a radio spectrum that is not a power law), or emission as extended as the halo (clustered CIB from '
          'satellites and neighbours): the hole removes only what is confined inside it.',
          '- With three bands, any third amplitude leaves no degree of freedom on a part: those families are reported '
          'as prior-driven ranges, not bounds; four amplitudes are not fitted.',
          '- The beam mismatch (1.88\' bands against 1.6\' simulations) is not corrected.', '',
          '## Files', ''] + [f"- {os.path.basename(f)}" for f in files]
    return '\n'.join(L) + '\n'


def npz_arrays(results: Dict) -> Dict[str, np.ndarray]:
    """Scan grids as arrays: per key, the numeric columns of its records."""
    arrays = {}
    for s, res in results.items():
        for key, recs in res['grids'].items():
            cols = [k for k in recs[0] if not k.startswith('_') and k not in ('null', 'message', 'status', 'T_label')]
            base = key.replace('|', '__')
            for c in cols:
                arrays[f"{base}__{c}"] = np.array([np.nan if r.get(c) is None else r.get(c) for r in recs], float)
            arrays[f"{base}__T_label"] = np.array([r['T_label'] for r in recs])
            arrays[f"{base}__status"] = np.array([r['status'] for r in recs])
    return arrays


def run(cfg: Dict, cfg_path: str, samples: Optional[Sequence[str]] = None, out_dir: Optional[str] = None,
        figures: bool = True, log=print) -> int:
    """The whole analysis; returns the exit code (non-zero on any FAIL or failure)."""
    HC, hcfg = load_hole_compare(cfg)
    tsz_root = HC.tsz_root(hcfg)
    root = out_dir or fmt(cfg['output']['out_dir'], tsz_root=tsz_root)
    if os.path.exists(root):
        log(f"[foreground_bound] refusing to overwrite: {root} exists")
        return 2
    if figures:
        clash = [p for p in figure_targets(cfg) if os.path.exists(p)]
        if clash:
            log(f"[foreground_bound] refusing to overwrite figures: {clash}")
            return 2
    samples = list(samples or cfg['samples'])
    ctx = HC.sed_context(hcfg)
    sp = Spectra(ctx['bands'], ctx['const'], ctx['conv'], ctx['nu_ref'])
    checks, cond_rows, compare, missing, failures = [], [], [], [], []
    results = {}
    inputs = [file_record(cfg_path), file_record(hcfg['_config_path'])]
    for k in ('sims_csv', 'headline_csv', 'headline_variants_csv'):
        inputs.append(file_record(fmt(cfg['sims'][k], tsz_root=tsz_root)))
    for k in ('data_sums_csv', 'retained_csv'):
        inputs.append(file_record(fmt(cfg['reproduction'][k], tsz_root=tsz_root)))
    inputs.append(file_record(fmt(cfg['point_source']['csv'], tsz_root=tsz_root)))
    inputs.append(file_record(fmt(hcfg['sed']['fit_summary'], tsz_root=tsz_root)))
    for b in tsz_sed.BANDS:
        inputs.append(file_record(os.path.join(hcfg['sed']['passband_dir'],
                                               f"passband_dr6_{hcfg['sed']['passband_arrays'][b]}_{b}.dat")))
    for s in samples:
        inp = load_sample(cfg, HC, hcfg, s, missing, failures)
        if inp is None:
            log(f"[foreground_bound] {s}: no joint jackknife: {missing[-1:]}")
            continue
        inputs.append(file_record(inp['path']))
        sims = sim_targets(cfg, hcfg, tsz_root, s)
        reproduce(cfg, HC, hcfg, s, inp, sp, sims, tsz_root, checks, cond_rows, compare, log)
        res = analyse_sample(cfg, HC, hcfg, s, inp, sims, sp, tsz_root, log)
        res['sims'] = sims
        res['Ts'] = T_list(cfg, res['T6'])
        res['key'] = [r for route in cfg['routes'] for r in
                      key_rows(res['summary'], s, route, [float(a) for a in cfg['grids']['alpha_key']],
                               cfg['bound_route'], float(cfg['stats']['pte_min']))]
        for msg in res['limit_failures']:
            checks.append({'sample': s, 'item': 'radio 2-sigma limit available', 'value': np.nan, 'reference': np.nan,
                           'tol': np.nan, 'status': 'FAIL', 'note': msg})
        results[s] = res
    beam = beam_table(cfg, tsz_root, list(results), checks)
    os.makedirs(root, exist_ok=False)
    note = f"{TERMS} {beam_note(cfg['beam']['point_leak'])}"
    files = []
    allsum = [r for s in results for r in results[s]['summary']]
    files += write_table(checks, 'checks', root, 'Enforced checks. ' + note)
    files += write_table([r for s in results for r in results[s]['key']], 'key_table', root,
                         f"Key table: y over the standard simulated sample (FLAMINGO L1_m9 lensfit). Rows with role "
                         f"'bound' ({cfg['bound_route']} route) are the quoted bounds; per-bin rows are a cross-check. "
                         'Errors of the six-band and largest-central ratios include the sims.csv bootstrap error; the '
                         'profile, any-beta and grid-max ratios do not (sim_frac_err). "dof 0" columns are prior-driven '
                         'ranges over the beta grid, not bounds. Usable: best dust fit PTE > stats.pte_min. '
                         'Grid-limited: the allowed beta set reaches a grid edge (beta=0 physical, beta=3.5 not). '
                         + note)
    files += write_table(allsum, 'bounds', root,
                         'Per sample, route, part, family, variant and T_d: chi2 and dof (per-bin route: the dof of '
                         'the residuals grouped in two radial halves; the all-bins chi2 is in scans.npz, chi2_allbins, '
                         'where its covariance passes cond_max; dof_after_beta = dof - 1 when beta is scanned), '
                         'beta sets (dchi2 <= 1, 4), '
                         'central y extremes in the set, the profile-likelihood interval of y (NaN for dof-0 families: '
                         'y_gridmax_plus2sig_prior_driven instead), ratios to the standard and the lensing-consistent '
                         'simulated samples (profile, any-beta and grid-max ratios without the simulation error, '
                         'sim_frac_err). Family b: 2Dregion columns describe the joint beta region, not a bound on y. '
                         'The per-bin route\'s dchi2 over beta is not a likelihood ratio (cross-check only). ' + note)
    files += write_table([r for s in results for r in results[s]['perbin']], 'perbin_values', root,
                         'Per radial bin at the six-band spectrum (perbin route): y, the foreground amplitudes, the bin\'s '
                         'own chi2 (3 x 3 block, Hartlap 3) and the fiducial y map for comparison. ' + note)
    files += write_table([r for s in results for r in results[s]['degen']], 'degeneracies', root,
                         'At the six-band spectrum: status, Fisher condition number, jackknife correlation of y with '
                         'each foreground amplitude, null vector of unfitted families. ' + note)
    files += write_table([r for s in results for r in results[s]['pairs']], 'model_pairs', root,
                         'Pairs of best-fitting models with the same dof on the same data: |dchi2| < 1 means the bands '
                         'cannot tell them apart. dof-0 families fit exactly and are not listed (they cannot be told '
                         'apart from any model). ' + note)
    files += write_table(cond_rows, 'conditioning_documented_route', root,
                         'Condition numbers of the band covariances the documented L1six route inverts. ' + note)
    files += write_table(compare, 'exploratory_recomputed', root,
                         'The routes of Estimates 2 and 6 recomputed on their grid (0-3.5 step 0.25): legacy L1six-type '
                         'y, sum-level two-component y, sum-level chi2 with Hartlap 0.96, radio at the Estimate 2 limit. '
                         + note)
    files += write_table(decomposition_rows(results, compare, cfg), 'exploratory_to_reviewed', root,
                         'Inner part over the standard simulation, from the exploratory number to the reviewed one, one '
                         'change at a time: 1 = Estimate 6 (legacy L1six-type y, sum-level chi2, beta grid 0.25); 2 = the '
                         'reviewed sum route on the same grid; 3 = the sum route on the fine grid; 4 = the per-bin route '
                         '(its own grouped chi2). ' + note)
    files += write_table(beam, 'beam', root, beam_note(cfg['beam']['point_leak']))
    from tsz_stack import save_npz_atomic
    save_npz_atomic(os.path.join(root, 'scans.npz'), root, **npz_arrays(results))
    files.append(os.path.join(root, 'scans.npz'))
    if figures and results:
        files += make_figures(cfg, results, root, log)
    runrec = {'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'git': git_state(),
              'config_path': os.path.realpath(cfg_path), 'config': cfg, 'hole_compare_config': hcfg.get('_config_path'),
              'inputs': inputs, 'missing': missing, 'failures': failures, 'samples': list(results),
              'n_checks': len(checks), 'n_fail': sum(1 for c in checks if c['status'] == 'FAIL'),
              'code_sha256': {os.path.basename(p): sha256(p) for p in
                              (os.path.abspath(__file__), tsz_sed.__file__, HC.__file__)},
              'limit_failures': [x for r in results.values() for x in r['limit_failures']],
              'radio_upper_limits_sums': {s: {f"{k[0]}|{k[1]:g}": v for k, v in results[s]['R_up'].items()}
                                          for s in results},
              'radio_point_source_perbin_fits': {s: {f"{k[0]}|{k[1]:g}": v for k, v in results[s]['R_up_ps'].items()}
                                                 for s in results}}
    with open(os.path.join(root, 'run.json'), 'w') as f:
        json.dump(runrec, f, indent=1, default=str)
    files.append(os.path.join(root, 'run.json'))
    with open(os.path.join(root, 'README.md'), 'w') as f:
        f.write(readme(cfg, results, checks, cond_rows, compare, beam, files, runrec))
    nfail = runrec['n_fail']
    log(f"[foreground_bound] wrote {root}; checks {len(checks)}, FAIL {nfail}; failures {failures}")
    return 1 if (nfail or failures or len(results) < len(samples)) else 0


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-p', '--config', required=True)
    ap.add_argument('--samples', nargs='+')
    ap.add_argument('--out-dir')
    ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--figure-dir', help='override output.figure_dir (e.g. for a trial run)')
    a = ap.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    if a.figure_dir:
        cfg['output']['figure_dir'] = a.figure_dir
    sys.exit(run(cfg, a.config, a.samples, a.out_dir, not a.no_figures))


if __name__ == '__main__':
    main()
