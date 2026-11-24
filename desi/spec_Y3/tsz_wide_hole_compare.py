"""
tsz_wide_hole_compare.py
Wide apertures at ACT resolution with a central hole: the CAP (`diskring`: disk r <= R minus the ring R < r <= sqrt(2) R)
and the central-hole CAP (`diskring_hole`: annulus r_h < r <= R minus the ring R < r <= sqrt(2 R^2 - r_h^2) of the same
area; holes at the lensing bin edges 2 = 1.96' and 3 = 2.59' of the v2 filter's grid), R = 5, 7, ..., 15', on the
native-resolution maps (the two NILC y maps at 1.6', the night tapered trio at an effective 1.88'), the hILC map for the
kSZ. Data tables now; data against simulations once the simulation side exists. Provisional.

    python tsz_wide_hole_compare.py -p configs/tsz/wide_hole_compare.yaml --joint-jk [--samples LRG_z1]   (heavy: a job)
    python tsz_wide_hole_compare.py -p configs/tsz/wide_hole_compare.yaml [--samples ...] [--sim-summary DIR]
    (from desi/spec_Y3/, rhliu_tSZ)

The machinery is tsz_hole_compare.py's (imported, read only), driven by this module's config with the CAP as the
standard filter (the first of ``filters``); see that module's docstring for the definitions. Here:

DATA (tsz_stack.py outputs of configs/tsz/stack_wide_hole_{sample}_{filter}.yaml; data minus random-s1, 200 jackknife
patches; full sample and the stellar-mass thirds, the thirds as data third minus the full sample's random stack): per
sample, selection, filter and route the value per aperture and the sum over the six apertures, with jackknife errors.
Routes: 'y:<map>' (the two y maps), 'T:f090/f150/f220' (the bands, uK sr), the three-band y fit per aperture
'L1free' (beta free at T_d = 20 K) and 'L1six' ((beta, T_d) fixed to the sample's Planck-anchored six-band best fit of
$TSZ/planck_dust/fit_summary.csv); 'L1free_outer6' equals 'L1free' here (every aperture is in the sums). tau per aperture
(kSZ, tsz_hole_ksz.py with standard: diskring, configs/tsz/wide_hole_ksz_*.yaml) with jackknife and bootstrap errors.
Units: map unit x sr (y sr, uK sr), as ThumbStack's 'diskring'.

RETAINED FRACTION: the central-hole CAP's value over the CAP's, per aperture and for the sum, per route, with the JOINT
jackknife covariance across the three filters (--joint-jk writes it from the per-object filtering with tsz_stack's own
selection, checked against the stack files, enforced; the kSZ from the kSZ files' samples aligned on patch id): delta
method and a direct jackknife of the ratio; the inner part (the CAP minus the central-hole CAP: what lies inside r_h,
and the outer-ring difference). Column names say 'cap' where tsz_hole_compare.py says 'v2'.

5-ARCMIN COMPARISON (cap5 table): the CAP's y per aperture at native resolution against the existing Planck-anchored
analysis at a 5' common beam ($TSZ/planck_dust/y_cap5_{sample}.csv: the same CAP, apertures, objects, mask and randoms;
a DIFFERENT beam): the y maps against the same y maps smoothed to 5', and the native three-band y with the six-band
spectrum against the six-band y (with and without the CMB term). The ratio's error 'err_if_independent' treats the two
measurements as independent, which they are not (the same objects on the same sky): an overestimate. The CAP's response
to a profile depends on the beam: the two do not measure the same quantity unless the profile is much wider than both
beams at the aperture.

POINT SOURCE (point_source table): the CAP's and the central-hole CAP's response to a unit-flux Gaussian (FWHM 1.6, 1.88,
2.07') through ThumbStack's own stamp path (analyzeObject's diskring-family pass: extractStamp's bilinear interpolation
of a 0.5' CAR map to the 0.25' CEA stamp), averaged over n_sub x n_sub sub-pixel source positions, and the fraction the
hole keeps, against the exact Gaussian answer exp(-h) (1 - exp(h - a))^2 / (1 - exp(-a))^2 (h = r_h^2 / 2 s^2,
a = R^2 / 2 s^2) at the beam width and at the width broadened by a tent of variance pix^2 / 6 per axis.

SIMULATIONS (read only, when they exist): SimulationStacker-tsz scripts/tsz/wide_hole_restack.py (its OUTPUT LAYOUT
block), $TSZ/sims/wide_hole/summary/summary_{target}.npz: y, tau (sim, variant, group, filter, R) weighted means in map
unit x sr at a 1.6' beam, y_boot, tau_boot (..., B = 1000 halo-bootstrap draws, filter, R), n, sims, variants, groups
('full', 'mstar-bin{k}of3', ...), filters ('cap', 'hole2', 'hole3'), R_arcmin (5-15'); the per-(sim, variant) flags
(sample, calibrated, status) from summary_{target}_bins.csv. Read by load_sim_summary (the one function to adapt if the
layout changes), which forms the sums over the apertures R >= data.r_min (every aperture) and their bootstrap. Targets
LRG_z1, LRG_z2, LRG_z34 (LRG bins 3 and 4 as '<variant>_<sample>' variants) and BGS. Data over simulation per aperture
and for the sums, per filter and route (y maps, the three-band y with a beam flag, tau), with tsz_hole_compare.py's
ratio_tables (sum_ratio, per_aperture); the headline with the differences between filters from the joint jackknife;
the simulated fraction kept by the hole and the inner part from the shared bootstrap (sim_tables). Absent: noted in
missing.md, data tables only.

Outputs (output.out_dir): data_sums, data_profiles, data_fits, data_tau, retained_data, retained_data_bins, cap5,
point_source, sims, sims_bins, ratio_sums, ratio_bins, headline, checks (csv + md), joint_cov.npz, README.md,
missing.md, run.json. Missing inputs are reported in missing.md, never fatal; failed enforced checks make the exit code
non-zero after the tables are written.
"""
import argparse
import datetime
import json
import os
import re
import sys
import time
import types
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(1, REPO)
import tsz_hole_compare as HC  # noqa: E402
import tsz_stack as TS  # noqa: E402
import tsz_ksz_ratio as R  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

FULL = HC.FULL
CAP = 'diskring'
_V2_KEY = re.compile(r'(?<![A-Za-z0-9])v2(?![A-Za-z0-9])')


##################################################################################
# helpers

def check_config(cfg: Dict) -> Dict:
    """The first filter must be the CAP (`diskring`) and the others central-hole CAPs (`diskring_hole*`).

    Raises:
        ValueError: Otherwise.
    """
    names = HC.filter_names(cfg)
    if not names or names[0] != CAP or not all(TS.is_cap_hole_filter(n) for n in names[1:]):
        raise ValueError(f"filters must be {CAP} then diskring_hole* names, got {names}")
    return cfg


def to_cap(rows: List[Dict]) -> List[Dict]:
    """tsz_hole_compare.py's rows with the standard filter called 'cap' instead of 'v2' (keys and flag texts)."""
    out = []
    for r in rows:
        o = {}
        for k, v in r.items():
            if isinstance(v, str):
                v = v.replace('v2-filter', 'CAP')
            o[_V2_KEY.sub('cap', k)] = v
        out.append(o)
    return out


def flag_beam(cfg: Dict, rows: List[Dict]) -> List[Dict]:
    """The beam caveat on the three-band (L1*) rows of a central-hole CAP (or of a row holding every filter)."""
    cav = str(cfg.get('beam_caveat', '')).strip()
    for r in rows:
        f = r.get('filter')
        if str(r.get('route', '')).startswith('L1') and (f is None or TS.is_cap_hole_filter(f)):
            r['beam_flag'] = cav
    return rows


def tau_object_sets(cfg: Dict, dt: Dict, rows: List[Dict]) -> None:
    """On the tau retained-fraction rows (in place): the stacked object counts of the hole and of the CAP and the
    objects stacked by one and not the other (tsz_hole_ksz.py's n_stacked_only_this_filter / n_stacked_only_standard),
    and the kSZ run's common_mask. With common_mask false the point-source flags are the CAP's for every filter but
    each filter applies its own outlier cut, so the object sets of the fraction's numerator and denominator can
    differ by these counts."""
    cache = {}
    for r in rows:
        if r.get('route') != 'tau':
            continue
        out = {'n_stacked_hole': None, 'n_stacked_cap': None, 'n_stacked_only_hole': None, 'n_stacked_only_cap': None,
               'ksz_common_mask': None}
        k = dt['K'].get((r['sample'], r['filter']))
        kc = dt['K'].get((r['sample'], CAP))
        if k is not None:
            if k['path'] not in cache:
                with np.load(k['path'], allow_pickle=False) as f:
                    cache[k['path']] = {x: f[x] for x in ('n_stacked', 'n_stacked_only_this_filter',
                                                          'n_stacked_only_standard', 'meta') if x in f.files}
            a = cache[k['path']]
            i = HC.ksz_set(k, HC.sel_key(r['selection']), r['convention'])
            if i is not None:
                out['n_stacked_hole'] = int(a['n_stacked'][i]) if 'n_stacked' in a else None
                if 'n_stacked_only_this_filter' in a:
                    out['n_stacked_only_hole'] = int(a['n_stacked_only_this_filter'][i])
                    out['n_stacked_only_cap'] = int(a['n_stacked_only_standard'][i])
            if 'meta' in a:
                out['ksz_common_mask'] = json.loads(str(a['meta'])).get('common_mask')
        if kc is not None:
            i = HC.ksz_set(kc, HC.sel_key(r['selection']), r['convention'])
            if i is not None:
                out['n_stacked_cap'] = int(kc['n_stacked'][i])
        out['object_sets_note'] = ('common_mask false: the same point-source flags, each filter its own outlier cut; '
                                   'the stacked objects differ by n_stacked_only_*' if out['ksz_common_mask'] is not True
                                   else 'common_mask true: the same objects')
        r.update(out)


##################################################################################
# the 5' comparison

def cap5_table(cfg: Dict, samples: Sequence[str], dt: Dict, missing: List[str]) -> List[Dict]:
    """The CAP's native-resolution y per aperture (full sample) against the 5' common-beam numbers (module docstring)."""
    pc = cfg.get('planck_dust') or {}
    rows = []
    for s in samples:
        p = HC.fmt(pc.get('y_cap5', ''), tsz_root=HC.tsz_root(cfg), sample=s)
        d = dt['D'].get((s, FULL, CAP))
        if not p or not os.path.isfile(p):
            missing.append(f"{s}: 5' comparison file {p} missing")
            continue
        if d is None:
            missing.append(f"{s}: no native CAP stack: no 5' comparison")
            continue
        ref = HC.read_csv(p)
        R5 = np.array([float(r['R_arcmin']) for r in ref])
        radii = d['st']['radii'][HC.outer_bins(d['st']['radii'], cfg['data']['r_min'])]
        if len(R5) != len(radii) or not np.allclose(R5, radii, rtol=1e-9):
            missing.append(f"{s}: 5' apertures {R5.tolist()} differ from the native {radii.tolist()}")
            continue
        for route, cols in (pc.get('columns') or {}).items():
            r = d['routes'].get(route)
            if r is None:
                missing.append(f"{s}: route {route} absent at native resolution: no 5' comparison for it")
                continue
            val = r['M'] @ d['st']['x']
            err = np.sqrt(np.diag(r['M'] @ d['st']['C'] @ r['M'].T))
            for what, vcol, ecol in cols:
                if vcol not in ref[0] or ecol not in ref[0]:
                    missing.append(f"{s}: column {vcol} or {ecol} not in {p}")
                    continue
                v5 = np.array([float(x[vcol]) for x in ref])
                e5 = np.array([float(x[ecol]) for x in ref])
                for b, R0 in enumerate(radii):
                    with np.errstate(divide='ignore', invalid='ignore'):
                        q = val[b] / v5[b]
                        eq = abs(q) * np.hypot(err[b] / val[b], e5[b] / v5[b])
                    rows.append({'sample': s, 'selection': FULL, 'filter': CAP, 'route_native': route,
                                 'quantity_5arcmin': what, 'R_arcmin': R0, 'native': val[b], 'native_err_jk': err[b],
                                 'beam_5arcmin': v5[b], 'beam_5arcmin_err': e5[b], 'native_over_5arcmin': q,
                                 'err_if_independent': eq,
                                 'note': 'different beams (native 1.6/1.88 arcmin against 5 arcmin); errors treated '
                                         'as independent (they are correlated: same objects and sky)',
                                 'file_5arcmin': os.path.realpath(p)})
    return rows


##################################################################################
# the point source

def point_source_table(cfg: Dict, log=print) -> List[Dict]:
    """Response of the CAP and the central-hole CAPs to a central unit-flux Gaussian through analyzeObject's stamp path,
    and the fraction kept by the hole, with the exact Gaussian answers (module docstring, POINT SOURCE)."""
    import io
    from contextlib import redirect_stdout
    import thumbstack as THS
    from pixell import enmap, utils as putils
    pc = cfg['point_source']
    names = HC.filter_names(cfg)
    ts = THS.ThumbStack.__new__(THS.ThumbStack)
    ts.resCutoutArcmin, ts.projCutout, ts.cmbHit = 0.25, 'cea', None
    ts.filterTypes = np.array(names)
    grid = cfg.get('grid') or {'rApMinArcmin': 5., 'rApMaxArcmin': 15., 'nRAp': 6}
    with redirect_stdout(io.StringIO()):
        THS.ThumbStack.loadAPRadii(ts, ts.filterTypes, **grid)
        ts.loadDiskringHoleWeights()
    R0 = np.asarray(ts.RApArcmin, float)
    res = float(pc['map_res_arcmin'])
    ns = int(pc['n_sub'])
    off = (np.arange(ns) + 0.5) / ns - 0.5
    rows = []
    for dec0 in pc['decs_deg']:
        ra0 = float(pc['ra_deg'])
        half = 0.6
        cd = np.cos(np.radians(dec0))
        shape, wcs = enmap.geometry(np.array([[dec0 - half, ra0 - half / cd], [dec0 + half, ra0 + half / cd]])
                                    * putils.degree, res=res * putils.arcmin, proj='car')
        base = enmap.zeros(shape, wcs)
        dec_c, ra_c = base.pix2sky([shape[0] // 2, shape[1] // 2])
        ts.cmbMask = enmap.ones(shape, wcs)
        ts.overlapFlag = np.ones(1)
        for fwhm in pc['fwhm_arcmin']:
            sig = fwhm / np.sqrt(8 * np.log(2))
            resp = {f: [] for f in names}
            t0 = time.time()
            for u in off:
                for v in off:
                    dec_s, ra_s = dec_c + u * res * putils.arcmin, ra_c + v * res * putils.arcmin
                    r = base.modrmap(ref=[dec_s, ra_s]) / putils.arcmin
                    ts.cmbMap = enmap.enmap(np.exp(-0.5 * (r / sig)**2) / (2 * np.pi * sig**2), wcs)   # 1/arcmin^2
                    ts.Catalog = types.SimpleNamespace(RA=np.array([np.degrees(ra_s)]),
                                                       DEC=np.array([np.degrees(dec_s)]), Z=np.array([0.5]))
                    with redirect_stdout(io.StringIO()):
                        fm = THS.ThumbStack.analyzeObject(ts, 0)[0]
                    for f in names:
                        resp[f].append(fm[f] / putils.arcmin**2)        # fraction of the unit flux
            log(f"[wide_hole_compare] point source dec {dec0:g}, FWHM {fwhm:g}': {ns * ns} positions in "
                f"{time.time() - t0:.1f} s")
            A = {f: np.array(resp[f]) for f in names}
            sig_b = np.sqrt(sig**2 + res**2 / 6.)

            def cap_exact(sg):
                return (1. - np.exp(-0.5 * R0**2 / sg**2))**2

            def hole_exact(sg, rh):
                h, a = 0.5 * rh**2 / sg**2, 0.5 * R0**2 / sg**2
                return np.exp(-h) * (1. - np.exp(h - a))**2
            for b in range(len(R0)):
                row = {'dec_deg': dec0, 'fwhm_arcmin': fwhm, 'R_arcmin': R0[b], 'cap_stamp': A[CAP][:, b].mean(),
                       'cap_exact_beam': cap_exact(sig)[b], 'cap_exact_broadened': cap_exact(sig_b)[b]}
                for f in names[1:]:
                    rh = ts.DiskringHoleRadius[f]
                    tag = f.replace('diskring_', '')
                    with np.errstate(invalid='ignore', divide='ignore'):
                        rat = A[f][:, b] / A[CAP][:, b]
                    row[f'{tag}_stamp'] = A[f][:, b].mean()
                    row[f'{tag}_kept_stamp'] = A[f][:, b].mean() / A[CAP][:, b].mean()
                    # the spread over the deterministic grid of sub-pixel source positions (how much the kept
                    # fraction depends on where the source sits in its pixel), not a statistical error
                    row[f'{tag}_kept_stamp_position_spread'] = (np.nanstd(rat, ddof=1) if np.isfinite(rat).sum() > 1
                                                                else np.nan)
                    row[f'{tag}_kept_exact_beam'] = hole_exact(sig, rh)[b] / cap_exact(sig)[b]
                    row[f'{tag}_kept_exact_broadened'] = hole_exact(sig_b, rh)[b] / cap_exact(sig_b)[b]
                rows.append(row)
    return rows


def point_source_agreement(cfg: Dict, ps: List[Dict]) -> List[Dict]:
    """REPORTED checks: the fraction kept by each hole on this side's stamp path (first dec) against the simulation
    side's reported 'sampled' map numbers (config point_source.sim_reference {fwhm: {filter: fraction}})."""
    pc = cfg['point_source']
    ref = pc.get('sim_reference') or {}
    out = []
    for fwhm, per in ref.items():
        for f, theirs in per.items():
            tag = f.replace('diskring_', '')
            r = [x for x in ps if x['dec_deg'] == pc['decs_deg'][0] and np.isclose(x['fwhm_arcmin'], float(fwhm))]
            if not r:
                continue
            mine = float(np.mean([x[f'{tag}_kept_stamp'] for x in r]))
            dev = mine / float(theirs) - 1.
            ok = abs(dev) <= float(pc.get('agree_rtol', 0.03))
            out.append(HC.check_row('point_source', '', f"{f} FWHM {fwhm}", mine, float(theirs),
                                    float(pc.get('agree_rtol', 0.03)), None,
                                    f"reported, not enforced: {'agree' if ok else 'DISAGREE'} (rel. diff {dev:+.4f}); "
                                    "mean over the apertures", status='REPORTED'))
    return out


##################################################################################
# simulations: the one place that reads the simulation side

SIM_KEYS = ('y', 'tau', 'y_boot', 'tau_boot', 'n', 'sims', 'variants', 'groups', 'filters', 'R_arcmin', 'r_hole_arcmin')
SIM_HOLE_TOL = 0.005   # [arcmin]: a simulated hole radius against the data's


def load_sim_summary(cfg: Dict, target: str, sdir: str, missing: List[str]) -> Optional[Dict]:
    """A target's summary (wide_hole_restack.py --summary) as tsz_hole_compare.load_sim_summary's dict: the arrays,
    y_sum / tau_sum (S, V, G, F) and y_sum_boot / tau_sum_boot (S, V, G, B, F) summed over the apertures
    R >= data.r_min, sum_mask_R0_min, flags {(sim, variant): {calibrated, status, sample}} from the bins csv, path.
    None (noted) if the file is absent or lacks a key. The one function to adapt if the simulation layout changes."""
    p = os.path.join(sdir, f'summary_{target}.npz')
    if not os.path.isfile(p):
        missing.append(f"simulations {target}: {p} missing")
        return None
    with np.load(p, allow_pickle=False) as f:
        absent = [k for k in SIM_KEYS if k not in f.files]
        if absent:
            missing.append(f"simulations {target}: {p} lacks {absent}: not used")
            return None
        a = {k: f[k] for k in SIM_KEYS}
    for k in ('sims', 'variants', 'groups', 'filters'):
        a[k] = [str(x) for x in a[k]]
    r_min = float(cfg['data']['r_min'])
    io = HC.outer_bins(a['R_arcmin'], r_min)
    for q in ('y', 'tau'):
        a[f'{q}_sum'] = np.asarray(a[q], float)[..., io].sum(-1)
        a[f'{q}_sum_boot'] = np.asarray(a[f'{q}_boot'], float)[..., io].sum(-1)
    a['sum_mask_R0_min'] = np.float64(r_min)
    flags = {}
    c = os.path.join(sdir, f'summary_{target}_bins.csv')
    if os.path.isfile(c):
        for r in HC.read_csv(c):
            if r.get('target') == target:
                flags.setdefault((r['sim'], r['variant']), {'calibrated': r.get('calibrated', ''),
                                                            'status': r.get('status', ''), 'sample': r.get('sample', '')})
        a['flags_file'] = os.path.realpath(c)
    else:
        missing.append(f"simulations {target}: no {c}: calibrated flags and variant samples unknown")
    a['flags'] = flags
    a['path'] = os.path.realpath(p)
    return a


def check_sim_geometry(cfg: Dict, target: str, sim: Dict, jf: Dict[str, int], dt: Optional[Dict],
                       samples: Sequence[str], missing: List[str]) -> None:
    """Refuse a simulation summary whose filters or apertures are not the data's: for every matched filter the
    simulated r_hole_arcmin must be NaN for the CAP (and the data's 0: no hole) and, for a central-hole CAP, within
    SIM_HOLE_TOL of the data stack's recorded r_hole (else of the radius in the filter's name); the simulated apertures
    R >= data.r_min must equal the data stacks' (to 1e-6 relative).

    Raises:
        ValueError: On any mismatch.
    """
    rh = np.asarray(sim['r_hole_arcmin'], float)
    sts = [d['st'] for (s, _, _), d in (dt or {}).get('D', {}).items()
           if s in samples and cfg['sims']['sample_target'].get(s) == target]
    for f in cfg['filters']:
        if f['name'] not in jf:
            continue
        r_sim = rh[jf[f['name']]]
        r_dat = [st['r_hole'] for (s, _, fn), d in (dt or {}).get('D', {}).items() for st in [d['st']]
                 if fn == f['name'] and s in samples and cfg['sims']['sample_target'].get(s) == target]
        if f['name'] == CAP:
            if np.isfinite(r_sim) or any(r != 0. for r in r_dat):
                raise ValueError(f"simulations {target}: filter {f['sim']} has r_hole {r_sim} (data {r_dat[:1]}): the "
                                 f"CAP has no hole on either side")
            continue
        ref = r_dat if r_dat else [float(f['name'][len('diskring_hole'):])]
        if not r_dat:
            missing.append(f"simulations {target}: no data stack of {f['name']}: its simulated r_hole is checked "
                           "against the name's radius")
        if not (np.isfinite(r_sim) and all(abs(r_sim - r) <= SIM_HOLE_TOL for r in ref)):
            raise ValueError(f"simulations {target}: filter {f['sim']} has r_hole {r_sim}', the data's {f['name']} "
                             f"{ref[0]}' (tolerance {SIM_HOLE_TOL}')")
    r_min = cfg['data']['r_min']
    rs = np.asarray(sim['R_arcmin'], float)[HC.outer_bins(sim['R_arcmin'], r_min)]
    for st in sts:
        rd = st['radii'][HC.outer_bins(st['radii'], r_min)]
        if len(rd) != len(rs) or not np.allclose(rd, rs, rtol=1e-6, atol=0.):
            raise ValueError(f"simulations {target}: apertures {rs.tolist()} differ from the data's {rd.tolist()} "
                             f"({st['path']})")


def sim_tables(cfg: Dict, samples: Sequence[str], sdir: str, missing: List[str], dt: Optional[Dict] = None) -> Dict:
    """Per target, sim, variant, group and filter the simulated y and tau sums (bootstrap errors) and, for the holes,
    the fraction kept (hole over CAP) and the inner part (CAP minus hole) from the shared bootstrap, sums and per
    aperture (tsz_hole_compare.sim_tables on this layout), after check_sim_geometry (refuses mismatched hole radii or
    apertures)."""
    r_min = cfg['data']['r_min']
    sims, rows, bins = {}, [], []
    for s in samples:
        if s not in cfg['sims']['sample_target']:
            missing.append(f"{s}: no sims.sample_target entry: no simulation comparison")
    targets = sorted({cfg['sims']['sample_target'][s] for s in samples if s in cfg['sims']['sample_target']})
    fl = cfg['filters']
    for t in targets:
        sim = load_sim_summary(cfg, t, sdir, missing)
        if sim is None:
            continue
        sims[t] = sim
        jf = {f['name']: sim['filters'].index(f['sim']) for f in fl if f['sim'] in sim['filters']}
        if len(jf) != len(fl):
            missing.append(f"simulations {t}: filters {[f['sim'] for f in fl]} not all in {sim['filters']}")
        check_sim_geometry(cfg, t, sim, jf, dt, samples, missing)
        jc = jf.get(CAP)
        io = HC.outer_bins(sim['R_arcmin'], r_min)
        for i, lab in enumerate(sim['sims']):
            for iv, v in enumerate(sim['variants']):
                cal = HC.calibrated_flag(sim, lab, v)
                for ig, g in enumerate(sim['groups']):
                    if int(sim['n'][i, iv, ig]) < 2:
                        continue
                    for f in fl:
                        if f['name'] not in jf:
                            continue
                        j = jf[f['name']]
                        row = {'target': t, 'sim': lab, 'variant': v, 'group': g, 'filter': f['name'],
                               'calibrated': cal, 'n': int(sim['n'][i, iv, ig])}
                        for q in ('y', 'tau'):
                            S, Sb = float(sim[f'{q}_sum'][i, iv, ig, j]), sim[f'{q}_sum_boot'][i, iv, ig, :, j]
                            row[f'{q}_sum'], row[f'{q}_sum_err'] = S, HC.std_finite(Sb)
                            if jc is not None and j != jc:
                                S2, S2b = float(sim[f'{q}_sum'][i, iv, ig, jc]), sim[f'{q}_sum_boot'][i, iv, ig, :, jc]
                                with np.errstate(divide='ignore', invalid='ignore'):
                                    row[f'{q}_fraction'] = S / S2
                                    row[f'{q}_fraction_err'] = HC.std_finite(Sb / S2b)
                                    row[f'{q}_snr_sum_cap'] = S2 / HC.std_finite(S2b)
                                row[f'{q}_inner_cap_minus_hole'] = S2 - S
                                row[f'{q}_inner_err'] = HC.std_finite(S2b - Sb)
                        rows.append(row)
                        if jc is None or j == jc:
                            continue
                        for q in ('y', 'tau'):
                            p = np.asarray(sim[q][i, iv, ig, j, io], float)
                            p2 = np.asarray(sim[q][i, iv, ig, jc, io], float)
                            pb = np.asarray(sim[f'{q}_boot'][i, iv, ig, :, j][:, io], float)
                            p2b = np.asarray(sim[f'{q}_boot'][i, iv, ig, :, jc][:, io], float)
                            with np.errstate(divide='ignore', invalid='ignore'):
                                fr, fb = p / p2, pb / p2b
                            for b, R0 in enumerate(sim['R_arcmin'][io]):
                                bins.append({'target': t, 'sim': lab, 'variant': v, 'group': g, 'filter': f['name'],
                                             'quantity': q, 'R_arcmin': R0, 'fraction': fr[b],
                                             'fraction_err': HC.std_finite(fb[:, b]),
                                             'inner_cap_minus_hole': p2[b] - p[b],
                                             'inner_err': HC.std_finite(p2b[:, b] - pb[:, b]), 'calibrated': cal})
    return {'sims': sims, 'rows': rows, 'bins': bins}


def simulation_tables(cfg: Dict, samples: Sequence[str], dt: Dict, joints: Dict, sdir: str,
                      missing: List[str]) -> Tuple[Dict, Dict]:
    """The simulated sums and the data over simulation (module docstring, SIMULATIONS): ({'sims', 'rows', 'bins'},
    {'rows', 'bins', 'headline'}), empty with a note in missing when sdir does not exist. Filter names: config
    filters[].sim; groups: the data's selection labels; reading: load_sim_summary."""
    if not os.path.isdir(sdir):
        missing.append(f"simulations: {sdir} does not exist yet (the simulation side of this comparison): data tables "
                       "only; layout in the module docstring")
        return {'sims': {}, 'rows': [], 'bins': []}, {'rows': [], 'bins': [], 'headline': []}
    st = sim_tables(cfg, samples, sdir, missing, dt)
    rt = HC.ratio_tables(cfg, samples, dt, st['sims'], joints, missing, None)
    rt['rows'], rt['bins'] = flag_beam(cfg, to_cap(rt['rows'])), to_cap(rt['bins'])
    rt['headline'] = flag_beam(cfg, to_cap(rt['headline']))
    return st, rt


##################################################################################
# run

README = """# Wide apertures at ACT resolution with a central hole: data tables{sims_part}

*tsz_wide_hole_compare.py, {date}; config {config}. Provisional.*

The CAP (`diskring`) and the central-hole CAP (`diskring_hole1.96`, `diskring_hole2.59`: the annulus r_h < r <= R minus
the ring R < r <= sqrt(2 R^2 - r_h^2) of the same area) at R = 5, 7, ..., 15' on the native-resolution maps {maps}; data
minus random-s1, jackknife errors (200 patches). Units: map unit x sr. In one filtering pass every filter keeps the
same objects (the CAP's point-source mask, within sqrt(2) R).

- data_sums / data_profiles: per sample, selection, filter and route, the sum over the six apertures and the value per
  aperture. L1free: three-band y, beta free at T_d = {free_td:g} K; L1six: the sample's Planck-anchored six-band
  spectrum. The tapered trio has an effective 1.88' beam, the y maps 1.6'.
- data_tau: tau per filter and selection (kSZ, hILC map), sums over the six apertures; per aperture in data_profiles.
- retained_data / retained_data_bins: the fraction kept by the hole (central-hole CAP over CAP) per route, sum and per
  aperture, with joint-jackknife errors across the filters (fraction_err_joint, fraction_err_jk_direct); the error that
  ignores the correlation (fraction_err_if_independent) for reference.
- cap5: the CAP at native resolution against the same CAP at the 5' common beam ($TSZ/planck_dust/y_cap5_*.csv).
  DIFFERENT BEAMS; errors treated as independent (an overestimate).
- point_source: what a central point source leaves in each aperture, per hole and beam (ThumbStack's stamp path).
- sims, ratio_*, headline: data against simulations ({sims}).

Inputs: stacks {stacks}; kSZ {ksz}; joint jackknife {joint}. {n_missing} missing or skipped inputs: missing.md.
"""


def write_outputs(cfg, dt, ret, st, rt, cap5, ps, checks, missing, inputs, sdir) -> List[str]:
    root = HC.out_dir(cfg)
    os.makedirs(root, exist_ok=True)
    w = []
    tabs = (('data_sums', dt['rows'], 'Data sums over the six apertures R = 5-15 arcmin per route; err_jk from the '
                                      'jackknife block. L1*: three-band fits, y conditional on beta; err_fisher = err_jk '
                                      '/ sqrt(hartlap). beam_flag: three-band maps at 1.88 arcmin.'),
            ('data_profiles', dt['profiles'], 'Per-aperture values of every route (and tau|convention), jackknife errors.'),
            ('data_fits', dt['fits'], 'Three-band fits: beta free at 20 K (L1free; L1free_outer6 identical here) and the '
                                      'six-band spectrum (L1six).'),
            ('data_tau', dt['tau'], 'tau summed over the six apertures, jackknife and bootstrap errors.'),
            ('retained_data', ret['rows'], 'Fraction kept by the hole: the central-hole CAP (diskring_hole) sum over '
                                           'the CAP (diskring) sum, joint-jackknife errors (delta method and direct); '
                                           'inner_cap_minus_hole: the CAP minus the central-hole CAP. tau rows: '
                                           'n_stacked_* and object_sets_note (with the kSZ common_mask false each '
                                           'filter keeps its own outlier cut, so the object sets differ slightly).'),
            ('retained_data_bins', ret['bins'], 'Per aperture: the fraction kept by the hole and the inner part, joint '
                                                'jackknife errors; low_snr_flag where the CAP bin has |S/N| < 3.'),
            ('cap5', cap5, "The CAP at native resolution against the same CAP at a 5 arcmin common beam (Planck-anchored "
                           "dust analysis): DIFFERENT BEAMS; err_if_independent overestimates the error."),
            ('point_source', ps, 'Central point source (unit flux, Gaussian beam): response of each filter as a fraction '
                                 'of the flux through ThumbStack\'s stamp path, the fraction kept by each hole (mean '
                                 'over a deterministic n_sub x n_sub grid of sub-pixel source positions; '
                                 '*_position_spread: the std over those positions, not a statistical error), and the '
                                 'exact Gaussian answers at the beam width and broadened by the bilinear interpolation.'),
            ('sims', st['rows'], 'Simulated sums (bootstrap errors), the fraction kept by the hole and the inner part.'),
            ('sims_bins', st['bins'], 'Simulated per aperture: the fraction kept by the hole and the inner part.'),
            ('ratio_sums', rt['rows'], 'Data over simulation, sums over the six apertures.'),
            ('ratio_bins', rt['bins'], 'Data over simulation per aperture.'),
            ('headline', rt['headline'], 'Data over simulation for the CAP and the central-hole CAPs side by side; '
                                         'diff_*: the difference of the ratios (hole minus CAP), joint-jackknife data '
                                         'errors and paired-bootstrap simulation errors.'),
            ('checks', checks, 'Checks: pass / FAIL are enforced, SKIPPED: input absent, REPORTED: shown, not '
                               'enforced.'))
    stamp = datetime.datetime.now(datetime.timezone.utc).isoformat()
    for name, rows, note in tabs:
        if rows:
            write_table(rows, os.path.join(root, name), root, note=note)
        else:
            R.write_text(os.path.join(root, f'{name}.csv'), root, f'# empty in this run ({stamp}): see missing.md\n')
            R.write_text(os.path.join(root, f'{name}.md'), root, f'Empty in this run ({stamp}): see missing.md.\n')
        w += [os.path.join(root, f'{name}.{e}') for e in ('csv', 'md')]
    covs = {k.replace('|', '__'): v for k, v in ret['covs'].items()} or {'empty_in_this_run': np.zeros(0)}
    TS.save_npz_atomic(os.path.join(root, 'joint_cov.npz'), root, keys=np.array(list(ret['covs'])), **covs)
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Missing or skipped inputs\n\n' + (''.join(f'- {m}\n' for m in missing) or 'None.\n'))
    R.write_text(os.path.join(root, 'README.md'), root, README.format(
        sims_part='' if st['sims'] else ' (simulations not yet available)', date=datetime.date.today().isoformat(),
        config=cfg.get('_config_path'), maps=HC.analysis_maps(cfg), free_td=float(cfg['sed']['free_td']),
        sims=sdir if st['sims'] else f'none yet: expected under {sdir}', stacks='; '.join(inputs['stacks']) or 'none',
        ksz='; '.join(inputs['ksz']) or 'none', joint='; '.join(inputs['joint']) or 'none', n_missing=len(missing)))
    side = {'config': {k: v for k, v in cfg.items() if not k.startswith('_')}, 'inputs': inputs, 'sim_summary_dir': sdir,
            'git_commit': R._git_commit(), 'timestamp': stamp}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return w + [os.path.join(root, x) for x in ('joint_cov.npz', 'missing.md', 'README.md', 'run.json')]


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, sim_summary: Optional[str] = None, strict: bool = True,
        point_source: bool = True, fits: bool = True) -> Dict:
    """Every table of the module docstring; returns them with the checks and 'failed'. With strict, raises
    SystemExit(1) after writing if an enforced check failed."""
    check_config(cfg)
    samples = list(samples or cfg['samples'])
    missing: List[str] = []
    ctx = HC.sed_context(cfg) if fits else None
    dt = HC.data_tables(cfg, samples, missing, ctx)
    flag_beam(cfg, dt['rows'])
    joints, jfail, checks = {}, [], []
    for s in samples:
        if any(k[0] == s for k in dt['D']):
            nf = len(jfail)
            J = HC.load_joint(cfg, s, missing, jfail)
            if J is not None:
                joints[s] = J
                checks.append(HC.check_row('joint_file', s, 'stack files and profiles re-verified', J['path'], '',
                                           cfg['joint_jk']['profile_rtol'], True))
            for m in jfail[nf:]:
                checks.append(HC.check_row('joint_file', s, 'joint jackknife file', None, '', None, False, m))
    ret = HC.retained_tables(cfg, samples, dt, joints, missing)
    for m in ret['failures']:
        checks.append(HC.check_row('joint_sums', m.split('/')[0], 'joint sums against the stack files', None, '',
                                   cfg['joint_jk']['profile_rtol'], False, m))
        missing.append(m)
    ret['rows'], ret['bins'] = flag_beam(cfg, to_cap(ret['rows'])), to_cap(ret['bins'])
    tau_object_sets(cfg, dt, ret['rows'])
    sdir = HC.sim_summary_dir(cfg, sim_summary)
    st, rt = simulation_tables(cfg, samples, dt, joints, sdir, missing)
    checks += HC.check_ksz_joint(cfg, dt, samples)
    cap5 = cap5_table(cfg, samples, dt, missing)
    ps = point_source_table(cfg) if point_source else []
    checks += point_source_agreement(cfg, ps)
    missing[:] = list(dict.fromkeys(missing))
    inputs = {'stacks': sorted({d['st']['path'] for d in dt['D'].values()}),
              'ksz': sorted({k['path'] for k in dt['K'].values()}),
              'joint': sorted(J['path'] for J in joints.values()),
              'sims': {t: s['path'] for t, s in st['sims'].items()}}
    written = write_outputs(cfg, dt, ret, st, rt, cap5, ps, checks, missing, inputs, sdir)
    failed = [c for c in checks if c['status'] == 'FAIL']
    print(f"[wide_hole_compare] {len(dt['rows'])} data rows, {len(ret['rows'])} retained, {len(cap5)} cap5, "
          f"{len(st['rows'])} simulation rows, {len(rt['rows'])} ratios; checks: "
          f"{sum(c['status'] == 'pass' for c in checks)} pass, {len(failed)} FAIL, "
          f"{sum(c['status'] == 'SKIPPED' for c in checks)} skipped; {len(missing)} missing; "
          f"{len(written)} files under {HC.out_dir(cfg)}")
    for c in failed:
        print(f"[wide_hole_compare] FAIL {c['check']} {c['sample']} {c['item']}: {c['note']}")
    out = {'data': dt, 'retained': ret, 'sims': st, 'ratios': rt, 'cap5': cap5, 'point_source': ps, 'checks': checks,
           'failed': failed, 'missing': missing, 'written': written}
    if failed and strict:
        raise SystemExit(1)
    return out


def run_joint(cfg: Dict, samples: Sequence[str], maps: Optional[Sequence[str]] = None) -> List[str]:
    """--joint-jk: the joint jackknife of each sample (tsz_hole_compare.joint_jackknife), written only if every
    reproduction check passes."""
    check_config(cfg)
    written = []
    for s in samples:
        t0 = time.time()
        jj = HC.joint_jackknife(cfg, s, maps)
        p = HC.write_joint(cfg, s, jj)
        print(f"[wide_hole_compare] {s}: joint jackknife written to {p} in {time.time() - t0:.0f} s")
        written.append(p)
    return written


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description='Wide apertures at ACT resolution with a central hole')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--joint-jk', action='store_true', help='compute and write the joint jackknife (heavy), then stop')
    p.add_argument('--maps', nargs='+', default=None, help='with --joint-jk: the analysis maps (default all five)')
    p.add_argument('--sim-summary', default=None, help='simulation summary folder (default: the config\'s)')
    p.add_argument('--out-dir', default=None, help='output folder; also moves the joint file to OUT_DIR/joint_jk/')
    p.add_argument('--no-strict', action='store_true', help='exit 0 even if a check fails')
    p.add_argument('--no-point-source', action='store_true')
    a = p.parse_args(argv)
    cfg = HC.load_config(a.config)
    if a.out_dir:
        cfg['output']['out_dir'] = os.path.realpath(a.out_dir)
        cfg['joint_jk']['file'] = '{out_dir}/joint_jk/{sample}.npz'
    check_inside(os.path.join(HC.out_dir(cfg), 'x'), HC.out_dir(cfg))
    samples = a.samples or cfg['samples']
    if a.joint_jk:
        run_joint(cfg, samples, a.maps)
        return
    run(cfg, samples, a.sim_summary, strict=not a.no_strict, point_source=not a.no_point_source)


if __name__ == '__main__':
    main()
