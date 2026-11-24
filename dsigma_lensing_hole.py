"""Weights of the 'DSigma_lensing_hole' aperture filter: the v2 filter with a central hole.

The v2 filter (`DSigma_lensing`, dsigma_lensing.py) is the lensing-bin average of
DeltaSigma(R) = mean Sigma(<R) - Sigma(R). The central-hole v2 filter (`DSigma_lensing_hole`)
replaces the mean inside R by the mean over the annulus r_h < r < R, so that nothing inside the
hole radius r_h contributes:

    DS_h(R) = [M(<R) - M(<r_h)] / (pi (R^2 - r_h^2)) - Sigma(R),       R > r_h,

averaged over each lensing bin [a, b] with a >= r_h, with the area weight 2 pi R dR. As a filter on
Sigma, <DS_h>_[a,b] = int d^2r Sigma(r) w_h(r), with

    w_h(r) = [ln((b^2 - r_h^2) / (max(r, a)^2 - r_h^2)) 1(r_h < r < b) - 1(a <= r < b)]
             / (pi (b^2 - a^2)).

It is compensated at every R (a uniform sheet gives DS_h = 0), has zero weight inside r_h, and
reduces to the v2 filter (`DSigma_lensing`) at r_h = 0. It is the analogue, for the v2 filter, of
the 'ringring2' variant of the disk-ring (CAP) filter, which replaces the inner disk by a ring.

It is a separate filter, not a linear combination of the bins of the v2 filter
(`DSigma_lensing`). On DeltaSigma it reads
<DS_h>_[a,b] = int d^2r DeltaSigma(r) Q(r), with

    Q(r) = [1(a <= r < b) - (r_h^2 / r^2) ln((b^2 - r_h^2) / (max(r, a)^2 - r_h^2)) 1(r_h < r < b)]
           / (pi (b^2 - a^2)),

which is not piecewise constant on the lensing bins, so the lensing measurement to compare with is
the same Q applied to the lensing DeltaSigma profile (hole_lensing_kernel), not the published bins.

The hole removes the emission of a source at the centre (a point source convolved with the beam,
up to the beam's tail beyond r_h), but not extended emission: anything with support at r > r_h,
such as the gas profile itself or a correlated two-halo term, still enters through w_h.

The pixel weights reuse pixel_disk_overlap from dsigma_lensing.py (imported, not copied).
"""
from typing import Tuple

import numpy as np
from scipy.special import exp1

from dsigma_lensing import pixel_disk_overlap

_VALID_RTOL = 1e-9   # a bin is valid when its inner edge a >= r_hole (1 - _VALID_RTOL)


def _ein(z):
    """Ein(z) = E1(z) + ln z + gamma = int_0^z (1 - e^-t) / t dt, for z >= 0 (Ein(0) = 0)."""
    z = np.asarray(z, dtype=float)
    series = z - z**2 / 4 + z**3 / 18 - z**4 / 96          # Ein(z) for small z
    zz = np.maximum(z, 1e-300)
    return np.where(z < 1e-3, series, exp1(zz) + np.log(zz) + np.euler_gamma)


def _check_bin(a, b, r_hole):
    """Validate one bin against the hole radius; return (a_eff, b, r_hole) as floats."""
    a, b, r_hole = float(a), float(b), float(r_hole)
    if r_hole < 0:
        raise ValueError(f'r_hole must be >= 0, got {r_hole}')
    if not b > a:
        raise ValueError(f'need b > a, got a={a}, b={b}')
    if a < r_hole * (1 - _VALID_RTOL):
        raise ValueError(f'inner edge a={a} is inside the hole r_hole={r_hole}')
    return max(a, r_hole), b, r_hole


def hole_radial_weight(r: np.ndarray, a: float, b: float, r_hole: float) -> np.ndarray:
    """Continuous radial weight w_h(r) of the central-hole v2 filter (`DSigma_lensing_hole`).

    <DS_h>_[a,b] = int_0^inf w_h(r) Sigma(r) 2 pi r dr, with

        w_h(r) = [ln((b^2 - r_h^2) / (max(r, a)^2 - r_h^2)) 1(r_h < r < b) - 1(a <= r < b)]
                 / (pi (b^2 - a^2)).

    For a == r_h the weight has an integrable logarithmic singularity at r = r_h.

    Args:
        r: Radii (any shape), in the units of a and b.
        a: Inner bin edge, >= r_hole.
        b: Outer bin edge, > a.
        r_hole: Hole radius, >= 0.

    Returns:
        w_h(r) per unit area, same shape as r.

    Raises:
        ValueError: If r_hole < 0, b <= a or a < r_hole.
    """
    a, b, h = _check_bin(a, b, r_hole)
    shape = np.shape(r)
    r = np.asarray(r, dtype=float).ravel()
    w = np.zeros_like(r)
    m = (r > h) & (r < b)
    rm = np.maximum(r[m], a)
    w[m] = np.log((b - h) * (b + h) / ((rm - h) * (rm + h)))
    w -= ((r >= a) & (r < b) & (r > h)).astype(float)       # 0 at r = a = r_h too
    return (w / (np.pi * (b**2 - a**2))).reshape(shape)


def hole_lensing_kernel(r: np.ndarray, a: float, b: float, r_hole: float) -> np.ndarray:
    """Kernel Q(r) on DeltaSigma of the central-hole v2 filter (`DSigma_lensing_hole`).

    For the compensated filter U = w_h on Sigma, Q(r) = (2 / r^2) int_0^r U(r') r' dr' - U(r)
    gives int U Sigma d^2r = int Q DeltaSigma d^2r. In closed form,

        Q(r) = [1(a <= r < b)
                - (r_h^2 / r^2) ln((b^2 - r_h^2) / (max(r, a)^2 - r_h^2)) 1(r_h < r < b)]
               / (pi (b^2 - a^2)),

    zero for r < r_h and r >= b, and the lensing-bin indicator of the v2 filter (`DSigma_lensing`)
    at r_h = 0.

    Args:
        r: Radii (any shape), in the units of a and b.
        a: Inner bin edge, >= r_hole.
        b: Outer bin edge, > a.
        r_hole: Hole radius, >= 0.

    Returns:
        Q(r) per unit area, same shape as r.

    Raises:
        ValueError: If r_hole < 0, b <= a or a < r_hole.
    """
    a, b, h = _check_bin(a, b, r_hole)
    shape = np.shape(r)
    r = np.asarray(r, dtype=float).ravel()
    q = ((r >= a) & (r < b) & (r > h)).astype(float)        # 0 at r = a = r_h too
    if h > 0:
        m = (r > h) & (r < b)
        rm = np.maximum(r[m], a)
        q[m] -= (h / r[m])**2 * np.log((b - h) * (b + h) / ((rm - h) * (rm + h)))
    return (q / (np.pi * (b**2 - a**2))).reshape(shape)


def delta_sigma_lensing_hole_weights(half: int, pixel_size: float, edges: np.ndarray,
                                     r_hole: float, offset: Tuple[float, float] = (0.0, 0.0),
                                     n_quad: int = 256) -> Tuple[np.ndarray, np.ndarray]:
    """Per-pixel weights of the central-hole v2 filter (`DSigma_lensing_hole`).

    For a bin [a, b] with a >= r_h, with M(<R) the projected mass (or flux) within R,

        <DS_h>_[a,b] = [int_a^b 2 R (M(<R) - M(<r_h)) / (R^2 - r_h^2) dR - (M(<b) - M(<a))]
                       / (pi (b^2 - a^2)).

    Treating the content of each pixel as uniform over the pixel, M(<R) = sum_p m_p f_p(R), with
    f_p(R) the exact fraction of pixel p inside radius R (pixel_disk_overlap), so
    <DS_h> = sum_p m_p W_p with

        W_p = [int_a^b 2 R (f_p(R) - f_p(r_h)) / (R^2 - r_h^2) dR - f_p(b) + f_p(a)]
              / (pi (b^2 - a^2)).

    The R integral uses Gauss-Legendre quadrature, whose nodes never touch a (the integrand is
    finite as R -> r_h when a == r_h). Since sum_p f_p(R) x (pixel area) = pi R^2 exactly once the
    cutout contains the disk of radius b, the weights cancel a uniform sheet to rounding error
    for any number of nodes. Pixels wholly inside the hole get exactly zero weight; pixels
    straddling r_h count by their part outside it. At r_h = 0 these are the weights of the v2
    filter (`DSigma_lensing`, delta_sigma_lensing_weights), with the same arithmetic.

    Args:
        half: Cutout half-width in pixels; the cutout is (2*half+1, 2*half+1), centred on its
            central pixel.
        pixel_size: Pixel size, in the units of ``edges``.
        edges: Bin edges, shape (N+1,), positive and strictly increasing.
        r_hole: Hole radius, in the units of ``edges``; 0 <= r_hole < edges[-1].
        offset: (row, column) position of the centre relative to the centre of the central
            pixel, in the units of ``edges``.
        n_quad: Gauss-Legendre nodes per bin.

    Returns:
        (W, valid): W of shape (N, 2*half+1, 2*half+1), per unit area of ``edges``, applied as
        the weights of delta_sigma_lensing_weights; valid, boolean of shape (N,), True where the
        bin's inner edge is >= r_hole (to a relative tolerance of 1e-9). Bins that are not valid
        have all-zero weights.

    Raises:
        ValueError: If the edges are not positive and increasing, if r_hole < 0 or
            r_hole >= edges[-1], or if the disk of radius ``edges[-1]`` around the centre is
            not inside the cutout.
    """
    edges = np.asarray(edges, dtype=float)
    if edges[0] <= 0 or np.any(np.diff(edges) <= 0):
        raise ValueError(f'edges must be positive and strictly increasing, got {edges}')
    h = float(r_hole)
    if h < 0 or h >= edges[-1]:
        raise ValueError(f'r_hole must satisfy 0 <= r_hole < edges[-1] = {edges[-1]:.4g}, got {h}')
    off = np.asarray(offset, dtype=float)
    reach = (half + 0.5) * pixel_size - np.max(np.abs(off))
    if reach < edges[-1]:
        raise ValueError(f'cutout reaches {reach:.4g} from the centre, inside the outer bin edge '
                         f'{edges[-1]:.4g}; enlarge the cutout')

    n = 2 * half + 1
    centres = np.arange(-half, half + 1) * pixel_size
    # Pixel rectangles relative to the centre, flattened row-major (as delta_sigma_lensing_weights).
    x0 = np.repeat(centres - 0.5 * pixel_size - off[0], n)
    y0 = np.tile(centres - 0.5 * pixel_size - off[1], n)
    x1, y1 = x0 + pixel_size, y0 + pixel_size
    nearest = lambda lo, hi: np.where((lo <= 0) & (hi >= 0), 0.0, np.minimum(np.abs(lo), np.abs(hi)))
    r_near = np.hypot(nearest(x0, x1), nearest(y0, y1))
    r_far = np.hypot(np.maximum(np.abs(x0), np.abs(x1)), np.maximum(np.abs(y0), np.abs(y1)))
    area = pixel_size**2

    # f_p(r_h), shared by all bins: 1 wholly inside the hole, 0 wholly outside, exact otherwise.
    frac_h = np.zeros(n * n)
    if h > 0:
        frac_h[r_far <= h] = 1.0
        s = np.nonzero((r_near < h) & (r_far > h))[0]
        frac_h[s] = pixel_disk_overlap(x0[s], x1[s], y0[s], y1[s], h) / area
    outside_hole = r_far > h                                 # pixels wholly inside get W = 0

    valid = edges[:-1] >= h * (1 - _VALID_RTOL)
    nodes, node_weights = np.polynomial.legendre.leggauss(n_quad)
    W = np.zeros((len(edges) - 1, n * n))
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        if not valid[i]:
            continue
        a = max(a, h)                                        # a within 1e-9 below r_h: clip
        R = 0.5 * (b - a) * nodes + 0.5 * (b + a)
        # quadrature weights of int 2 R (.) / (R^2 - r_h^2) dR; at r_h = 0 exactly those of the
        # v2 filter (`DSigma_lensing`)
        if h == 0:
            wq = 0.5 * (b - a) * node_weights * 2.0 / R
        else:
            wq = 0.5 * (b - a) * node_weights * 2.0 * R / ((R - h) * (R + h))
        inside = (r_far <= a) & outside_hole                 # f_p = 1 on [a, b]
        W[i, inside] = wq.sum() * (1.0 - frac_h[inside])     # (int (1 - f_h) ...) - 1 + 1
        p = np.nonzero((r_near < b) & (r_far > a))[0]        # f_p changes somewhere on [a, b]
        if p.size:
            frac = lambda r: pixel_disk_overlap(x0[p], x1[p], y0[p], y1[p], r) / area
            W[i, p] = wq @ (frac(R[:, None]) - frac_h[p]) - frac(b) + frac(a)
        W[i] /= np.pi * (b**2 - a**2)
    return W.reshape(len(edges) - 1, n, n), valid


def gaussian_lensing_hole_bin_profile(edges: np.ndarray, r_centres: np.ndarray, sigma: float,
                                      r_hole: float) -> np.ndarray:
    """pi R0^2 <DS_h>_[a,b] for a unit-flux circular Gaussian of width sigma (exact).

    The central-hole v2 filter (`DSigma_lensing_hole`) on a Gaussian: with x = R^2 / (2 sigma^2),
    u = x - x_h and Ein(z) = E1(z) + ln z + gamma,

        <DS_h>_[a,b] = {exp(-x_h) [Ein(u_b) - Ein(u_a)] + exp(-x_b) - exp(-x_a)} / (pi (b^2 - a^2)),

    which at r_hole = 0 is gaussian_lensing_bin_profile / (pi R0^2) of the v2 filter
    (`DSigma_lensing`). Same convention as gaussian_lensing_bin_profile (multiplied by pi R0^2).

    Args:
        edges (np.ndarray): Bin edges, shape (N+1,), same units as sigma.
        r_centres (np.ndarray): Aperture radii R0, shape (N,).
        sigma (float): Gaussian width.
        r_hole (float): Hole radius, >= 0.

    Returns:
        np.ndarray: Shape (N,); NaN for bins whose inner edge is inside the hole (a < r_hole).

    Raises:
        ValueError: If r_hole < 0.
    """
    edges = np.asarray(edges, dtype=float)
    if r_hole < 0:
        raise ValueError(f'r_hole must be >= 0, got {r_hole}')
    a, b = edges[:-1], edges[1:]
    valid = a >= r_hole * (1 - _VALID_RTOL)
    x = lambda r: r**2 / (2.0 * sigma**2)
    xh = x(r_hole)
    ua = np.maximum(x(a) - xh, 0.0)                          # u_a = 0 when a == r_hole
    ub = x(b) - xh
    val = np.exp(-xh) * (_ein(ub) - _ein(ua)) + np.exp(-x(b)) - np.exp(-x(a))
    out = np.asarray(r_centres, dtype=float)**2 * val / (b**2 - a**2)
    return np.where(valid, out, np.nan)
