"""LiFT survey support and the BGS_BRIGHT-20.2 velocity comparison (read-only).

Liam's galaxies_BGS_BRIGHT-20.2.npz gives lift_support, the fraction of each galaxy's CIC stencil inside the LiFT
survey support (< 1 at survey edges and holes, where the LiFT velocity rests on less nearby data). For the full-sky
stacks of configs/velocity_dr2/BGS_BRIGHT-20.2_*_dsigma_lensing_*.yaml this recomputes ThumbStack's ksz_uniformweight
estimator on the control's per-object filtering (PS mask and 5-sigma-PTE outlier rejection as catalogMask; r_V = 1),
(a) on all objects, which must reproduce the saved profiles, and (b) on the objects with lift_support == 1 only (the
same objects for every velocity set). ThumbStack removes the mean velocity of the whole catalogue before masking
(make_stacks_yaml.py zeroV) and does not re-centre after it; (b) removes the mean over the lift_support == 1 catalogue
objects, as a restack of that sub-catalogue would, but keeps (a)'s outlier threshold. Prints the simple template ratio
sum(x o) / sum(o o) of v_recsym and v_lift_R5 to production_vR for (a) and (b), for both zeroing schemes.

Recorded run: 2026-11-23, on the stacks of interactive jobs 61889819 and 61892289 (output in
desi/figures/2026-11/11-23/bgs202_lift_support.txt): all saved full-sky profiles reproduced; 3.6-6.4% of the kept objects
dropped; LiFT/production changes by 2-6% in bins 2, 3 and 0 (zero_cap bin 0: 0.849 -> 0.901); bin 1 swings (its
production profile is near zero, so this ratio is ill-conditioned there).

Usage: python bgs202_lift_support.py   (login node, cosmodesi environment)
"""
import numpy as np
import pandas as pd
from scipy import optimize, special

CAT = ('/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3/BGS_catalogues_zeroV_vel_dr2/BGS_BRIGHT-20.2/'
       '{scheme}/{vel}/full_zbin{b}_no_src_with_cluster_mask.csv')
OUT = ('/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing_vel_dr2/BGS_BRIGHT-20.2/'
       '{scheme}/{vel}/full_no_src_with_cluster_mask_zeroV/DESIY3_BGS_z{b}/')
NPZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/velocity_recon/ksz_bgs_dr2_20261119/desi/galaxies_BGS_BRIGHT-20.2.npz'
VELS = ['production_vR', 'v_recsym', 'v_lift_R5']
NAME = {1: 'bin 1 (0.1-0.2)', 2: 'bin 2 (0.2-0.3)', 3: 'bin 3 (0.3-0.4)', 4: 'bin 0 (0.1-0.4)'}

g = np.load(NPZ)
support = pd.Series(g['lift_support'], index=pd.MultiIndex.from_arrays([g['ra'], g['dec'], g['z']]))


def stack(vel: np.ndarray, t: np.ndarray, sel: np.ndarray, vmean: float) -> np.ndarray:
    """ThumbStack's ksz_uniformweight profile (r_V = 1) of the selected objects, vmean removed (no re-centring)."""
    v = -(vel[sel] - vmean) / 3e5
    return np.std(v) * (v @ t[sel]) / (v @ v)


for b in [1, 2, 3, 4]:
    d = OUT.format(scheme='zero_prod', vel='production_vR', b=b)
    t = np.loadtxt(d + 'DSigma_lensing_filtmap.txt')
    mask = np.abs(np.loadtxt(d + 'DSigma_lensing_filtmask.txt')[:, -1]) < 1.
    n = mask.sum()
    cut = optimize.brentq(lambda x: n * special.erfc(x / np.sqrt(2.)) - special.erfc(5. / np.sqrt(2.)), 0., 1.e2)
    mask &= np.all(np.abs(t) <= cut * np.std(t[mask], axis=0)[None, :], axis=1)
    keys = pd.read_csv(CAT.format(scheme='zero_prod', vel='production_vR', b=b), usecols=['RA', 'DEC', 'Z'],
                       float_precision='round_trip')
    full = support.reindex(pd.MultiIndex.from_arrays([keys['RA'].values, keys['DEC'].values, keys['Z'].values])).values
    assert np.isfinite(full).all() and len(full) == len(t)
    inside = mask & (full == 1.)
    print(f"\n{NAME[b]}: {len(t)} objects, {mask.sum()} kept by the PS mask and outlier rejection, {inside.sum()} of them "
          f"with lift_support == 1 ({1 - inside.sum() / mask.sum():.1%} dropped)")
    for scheme in ['zero_prod', 'zero_cap']:
        prof = {}
        for v in VELS:
            vel = pd.read_csv(CAT.format(scheme=scheme, vel=v, b=b), usecols=['VEL_LOS_RENORM'],
                              float_precision='round_trip')['VEL_LOS_RENORM'].values
            pa, pb = stack(vel, t, mask, vel.mean()), stack(vel, t, inside, vel[full == 1.].mean())
            saved = np.loadtxt(OUT.format(scheme=scheme, vel=v, b=b) + 'DSigma_lensing_ksz_uniformweight_measured.txt')[:, 1]
            rel = np.max(np.abs(pa - saved)) / np.max(np.abs(saved)) # scaled: profiles can cross zero
            assert rel < 1e-10, f"{scheme} {v} {NAME[b]}: recomputed profile differs from the saved one by {rel:.1e}"
            prof[v] = pa, pb
        o = prof['production_vR']
        ratios = '; '.join(f"{v}/production_vR {(prof[v][0] @ o[0]) / (o[0] @ o[0]):.3f} -> "
                           f"{(prof[v][1] @ o[1]) / (o[1] @ o[1]):.3f}" for v in VELS[1:])
        lift = prof['v_lift_R5']
        print(f"  {scheme} (all -> lift_support == 1; saved profiles reproduced): {ratios}; "
              f"LiFT itself {(lift[1] @ lift[0]) / (lift[0] @ lift[0]):.3f}")
