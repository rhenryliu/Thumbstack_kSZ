"""
tsz_stack.py
Offline stacking of per-object tSZ filtering (component B of the tSZ pilot, NOTES/tsz/design.md).

Reads the per-object filtering `.npz` files written by make_tsz_stacks_yaml.py for several maps
filtered on the same catalogue (row aligned), and forms per map and aperture the uniform-weight
mean, with errors from a joint object bootstrap (the same resampled objects for every map, so the
covariance is the joint K x nRAp one) and, optionally, a delete-one jackknife over sky patches.
Then data minus random, and chi2 against zero with the Hartlap factor and S/N per bin and total.

Errors of data minus random. Two are written, labelled: the bootstrap (C_data + C_random, which
assumes independent catalogues) and the jackknife of the difference (leave-one-patch-out samples
of data minus random on the same k-means patches). The jackknife of the difference is the
reference for the null test: both catalogues sit on the same map, so they share its large-scale
noise (CMB, CIB, instrument noise), which the bootstrap sum treats as independent. Every stack
with a jackknife also stores err_ratio_jk_boot, the per-bin ratio of jackknife to bootstrap
errors (decision test T5).

Selections (Phase 1, NOTES/tsz/design_phase1.md): selection.extra lists selection names (null
for the full sample); each is a row-aligned boolean file under paths.selection_template, applied as
catalogMask's extraSelection (before the outlier logic) and written with its own outputs
({cat}_{positions}_{sel}_{label}.npz; the full sample keeps the names of runs without the key).
All selections are stacked jointly: one bootstrap and one jackknife over the objects kept by any
selection (the parent sample when null is listed), the ratio estimator per selection and map, so
selection.differences ([reference, selection] pairs, e.g. [null, radio-clean_nvss_r2.1]) get the
covariance of nested samples from the joint resampling, not C1 + C2. Without selection.extra the
code path, the arrays and the file names are those of the pilot (tested bit for bit against
commit 960ef3d).

Unions of position sets (key data.unions, {name: [member, ...]}): a positions entry named in
data.unions is the concatenation of its members' filterings (member order, rows of each member in
its own order), catalogues and selection files, stacked as one catalogue: one mean, one bootstrap
over the union's objects, one jackknife on the data's patch centres, and differences with it like
any other positions entry (e.g. random-s1 + random-s2, data.differences [data, random-s1+s2]). The
members need not be stacked on their own. Members drawn from the same source file must be disjoint
by construction (the later draw's sidecar lists the earlier one in exclude_tags,
make_tsz_random_catalog.py), or the union is refused. Without the key nothing changes.

Point-source nulling (key nulling): for each map with a response p_i (nulling.responses, from the
beam check's .npz or a Gaussian beam), x_i - (p_i / p_k) x_k for i != k (reference bin
nulling.ref_bin), and the GLS-marginalised point-source amplitude; linear operations on the stack
vector, written to *_psnull.npz next to each stack and difference.

The central-hole v2 filter (data.filterType 'DSigma_lensing_hole{r_h}', e.g. 'DSigma_lensing_hole1.96';
make_tsz_stacks_yaml.py): its bins whose inner edge is inside the hole are undefined, so load_filtering
checks the file's hole keys against its meta and keeps only the valid bins (a tail of the grid, which
holds the last aperture, the point-source test's). Every profile, covariance, table and difference is
then over the valid bins only (RApArcmin their radii, RApEdgesArcmin their edges), and the outputs carry
r_hole_arcmin, hole_edge_index and valid_bins (of the full grid). Point-source nulling is refused for
these filters: the responses here are the v2 filter's (`DSigma_lensing`), and the hole leaves only the
beam's tail beyond r_h, so the nulled combination would divide by a response near zero.

The central-hole CAP (data.filterType 'diskring_hole{r_h}', e.g. 'diskring_hole1.96'; make_tsz_stacks_yaml.py): every
bin is valid (the hole is inside the smallest aperture), so nothing is restricted; load_filtering checks the file's
r_hole_arcmin and hole_lensing_edge_index against its meta and its name, and every output carries the two. Point-source
nulling is refused for these filters as well (the configured responses would be the CAP's).

Joint groups (key selection.joint_groups, {group: [selection, ...]}; absent by default, and without it
nothing changes): for every data.differences pair (data, random) where each member of a group exists at
the data end only (a random-corrected selection, rc_differences), one file
{cat}_{data}-rc-{random}_joint-{group}_{label}.npz holds the S members' random-corrected profiles
(S, K, n) and their JOINT covariances over (selection, map, bin): the delete-one-patch jackknife (and its
samples with the patch ids and the k-means centres) and the bootstrap (data bootstrap across the
selections, which share the resamples, plus the random covariance in every block); the common random term
(the full sample's random stack, subtracted from every member) with its own jackknife samples and
covariances; the full sample's random-corrected profile with its samples and its bootstrap cross-covariance
with the members; counts, radii, maps, filter and hole keys. Flat index of the joint vector:
(j K + k) n + i (selection j, map k, bin i). Every member needs [null, member] in selection.differences:
the run checks (and stops otherwise) that each member's profile and the full sample's equal those of the
per-selection files written earlier in the same run exactly, and that the covariance blocks (the members' with
the full sample and, from the per-selection bootstrap samples, the cross-selection ones) equal theirs to
JOINT_RTOL, every entry scaled by the square root of its own two variances (a sub-block of a larger matrix
product may differ from the stand-alone product in the last bits). The jackknife uses the patches non-empty in
the full sample, any member or the randoms; a member empty on some of them (e.g. a sky-confined selection)
carries its full value there, so its block differs from a jackknife over its own non-empty patches (the
per-selection output at the data positions) and equals that of its random-corrected file; the meta lists
such members. The jackknife needs k-means patches; the joint vector is longer
than the number of patches for most groups, so its jackknife covariance has rank <= n_patch - 1 and no
significance is computed on it (use blocks or sums, tsz_joint_io.py).

Writes are refused outside output.root (tsz_maps.check_inside); every output path is checked
before anything is written.

Object selection reproduces ThumbStack.catalogMask (thumbstack.py:955-1015) for the pilot: overlap
flag all ones, point-source test abs(filtmask[:, -1]) < 1, no completeness weight, optional Mvir
and Z range cuts (read from the catalogue; ThumbStack's defaults keep everything), and the outlier
cut of thumbstack.py:986-1010 ('thumbstack') or none. With several maps the outlier cut is either
each map's own ('per_map') or the union of the rejected objects ('union').

Estimator. For map k with keep mask m_k over the objects, the profile is
mean_k = sum_j m_kj x_kj / sum_j m_kj. The bootstrap draws N_u objects with replacement from the
N_u objects kept by at least one map, and recomputes exactly this ratio with multiplicity counts
c_j: mean*_k = sum_j c_j m_kj x_kj / sum_j c_j m_kj. When all maps keep the same objects this is the
ordinary bootstrap of a mean; with 'per_map' masks it is the bootstrap of the statistic actually
reported, so profiles and covariance refer to the same samples.

Bootstrap algorithm (exact, not a block bootstrap): resample b uses its own generator
PCG64(SeedSequence(seed, spawn_key=(b,))), draws N_u indices uniformly with replacement and turns
them into counts with np.bincount; a batch of resamples (a fixed partition of 0..n_boot-1, so the
work done for each resample does not depend on nproc) is one matrix product counts (B, N_u) @
values (N_u, K nRAp). Workers are forked processes that share the value matrix copy-on-write.
Resampling pre-summed blocks is not equivalent (it is a block bootstrap) and is not offered.

Run from desi/spec_Y3/ in the rhliu_tSZ environment:
    python tsz_stack.py -p configs/tsz/stack_pilot_LRG_z1.yaml [--nproc P] [--dry-run]
The CLI sets OMP/MKL/OPENBLAS_NUM_THREADS=1 (unless already set) before importing numpy, so that
the forked workers do not oversubscribe the node.
"""
import os
import sys

if __name__ == '__main__':
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

import argparse
import datetime
import json
import multiprocessing as mp
import re
import subprocess
import time
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import optimize, sparse, special, stats
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tsz_maps import check_inside  # noqa: E402

# Columns of the ThumbStack .txt catalogue (catalog.py, Catalog.loadCatalog)
CATALOGUE_COLUMNS = {'ra': 0, 'dec': 1, 'z': 2, 'mvir': 20}
OUTLIER_MODES = ('none', 'thumbstack')
MULTI_MAP_MODES = ('per_map', 'union')


##################################################################################
# Input

def load_filtering(path: str) -> Dict:
    """Load one per-object filtering file written by make_tsz_stacks_yaml.py.

    Args:
        path: Path of a ``{filterType}_filtering.npz``.

    Returns:
        Dict with ``filtmap`` (N, nRAp) float64, ``filtmask`` (N, nRAp), ``RApArcmin`` (nRAp,),
        ``RApEdgesArcmin`` (nRAp + 1,) or None, ``meta`` (dict, empty if absent) and ``N``. For the
        central-hole v2 filter (``DSigma_lensing_hole*``) the arrays are those of the valid bins only
        (restrict_hole_bins), with ``r_hole_arcmin``, ``hole_edge_index`` and ``valid_bins`` (the
        full grid's); these three are None for any other filter. For the central-hole CAP
        (``diskring_hole*``, check_cap_hole) every bin is kept, with ``r_hole_arcmin`` and
        ``hole_lensing_edge_index`` (None for any other filter).

    Raises:
        ValueError: If the shapes are inconsistent, or meta's n_obj differs from the row count, or
            the hole keys are inconsistent (restrict_hole_bins).
    """
    with np.load(path, allow_pickle=False) as f:
        out = {'filtmap': np.asarray(f['filtmap'], dtype=np.float64),
               'filtmask': np.asarray(f['filtmask']),
               'RApArcmin': np.asarray(f['RApArcmin'], dtype=np.float64),
               'RApEdgesArcmin': np.asarray(f['RApEdgesArcmin'], dtype=np.float64)
               if 'RApEdgesArcmin' in f.files else None,
               'meta': json.loads(str(f['meta'])) if 'meta' in f.files else {}}
        hole = {k: np.asarray(f[k]) for k in HOLE_KEYS if k in f.files}
        cap_hole = {k: np.asarray(f[k]) for k in CAP_HOLE_KEYS if k in f.files}
    n, nrap = out['filtmap'].shape
    if out['filtmask'].shape != (n, nrap) or out['RApArcmin'].shape != (nrap,):
        raise ValueError(f"[tsz_stack] inconsistent shapes in {path}")
    n_meta = out['meta'].get('n_obj')
    if n_meta is not None and int(n_meta) != n:
        raise ValueError(f"[tsz_stack] {n} rows in {path}, meta n_obj = {n_meta}")
    out['N'] = n
    out.update({k: None for k in ALL_HOLE_KEYS})
    if 'hole_lensing_edge_index' in cap_hole or is_cap_hole_filter(out['meta'].get('filterType', '')):
        check_cap_hole(out, cap_hole, hole, path)
    elif hole or str(out['meta'].get('filterType', '')).startswith(HOLE_PREFIX):
        restrict_hole_bins(out, hole, path)
    return out


HOLE_PREFIX = 'DSigma_lensing_hole'
HOLE_KEYS = ('valid_bins', 'r_hole_arcmin', 'hole_edge_index')
_HOLE_RTOL = 1e-9   # dsigma_lensing_hole: a bin is valid when its inner edge a >= r_hole (1 - 1e-9)


def is_hole_filter(filterType) -> bool:
    """True for the central-hole v2 filter (``DSigma_lensing_hole*``)."""
    return str(filterType).startswith(HOLE_PREFIX)


CAP_HOLE_PREFIX = 'diskring_hole'
CAP_HOLE_KEYS = ('r_hole_arcmin', 'hole_lensing_edge_index')
ALL_HOLE_KEYS = HOLE_KEYS + ('hole_lensing_edge_index',)
_CAP_HOLE_NAME_TOL = 0.005   # [arcmin], thumbstack.HOLE_EDGE_TOL: the name's radius against the file's


def is_cap_hole_filter(filterType) -> bool:
    """True for the central-hole CAP (``diskring_hole*``)."""
    return str(filterType).startswith(CAP_HOLE_PREFIX)


def cap_hole_reference_edges() -> np.ndarray:
    """The lensing bin edges [arcmin] of the v2 filter's 1-6' grid with 9 radii, the allowed hole radii of the
    central-hole CAP (thumbstack.diskringHoleReferenceEdges, recomputed from dsigma_lensing without importing
    thumbstack)."""
    repo = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
    if repo not in sys.path:
        sys.path.append(repo)
    from dsigma_lensing import bins_from_geomean_monotonic
    return bins_from_geomean_monotonic(np.linspace(1., 6., 9), pick='geom')[0]


def check_cap_hole(d: Dict, cap_hole: Dict, hole: Dict, path: str) -> None:
    """Check the hole keys of a central-hole CAP (``diskring_hole*``) file and set them in *d*, in place.

    Every bin is kept. The file must have ``r_hole_arcmin`` and ``hole_lensing_edge_index`` and none of the
    central-hole v2 filter's other keys; its meta must record a diskring_hole filterType whose radius is the file's
    within 0.005', the same two values, a hole smaller than the smallest aperture radius, and a radius equal to the
    lensing bin edge of its hole_lensing_edge_index (cap_hole_reference_edges, rtol 1e-9).

    Raises:
        ValueError: On a missing key or any inconsistency above.
    """
    meta = d['meta']
    name = str(meta.get('filterType', ''))
    if not is_cap_hole_filter(name) or set(cap_hole) != set(CAP_HOLE_KEYS) or set(hole) - {'r_hole_arcmin'}:
        raise ValueError(f"[tsz_stack] {path}: a central-hole CAP file needs a diskring_hole* filterType and exactly "
                         f"the hole keys {CAP_HOLE_KEYS}")
    r_hole, i_edge = float(cap_hole['r_hole_arcmin']), int(cap_hole['hole_lensing_edge_index'])
    if meta.get('r_hole_arcmin') != r_hole or meta.get('hole_lensing_edge_index') != i_edge:
        raise ValueError(f"[tsz_stack] {path}: the hole keys differ from the meta's")
    try:
        r_name = float(name[len(CAP_HOLE_PREFIX):])
    except ValueError:
        raise ValueError(f"[tsz_stack] {path}: no hole radius in the filter name {name!r}")
    if not abs(r_name - r_hole) <= _CAP_HOLE_NAME_TOL + 1e-12 or not 0. < r_hole < float(np.min(d['RApArcmin'])):
        raise ValueError(f"[tsz_stack] {path}: hole radius {r_hole} does not match {name!r} or is not inside the "
                         f"smallest aperture {np.min(d['RApArcmin'])}")
    edges = cap_hole_reference_edges()
    if not (0 <= i_edge < len(edges) and np.isclose(edges[i_edge], r_hole, rtol=1e-9, atol=0.)):
        raise ValueError(f"[tsz_stack] {path}: hole radius {r_hole} is not lensing bin edge {i_edge} of "
                         f"{np.round(edges, 6).tolist()}")
    d.update(r_hole_arcmin=r_hole, hole_lensing_edge_index=i_edge)


def restrict_hole_bins(d: Dict, hole: Dict, path: str) -> None:
    """Keep only the valid bins of a central-hole v2 filter (``DSigma_lensing_hole*``) file, in place.

    Checks that the file has ``valid_bins``, ``r_hole_arcmin``, ``hole_edge_index`` and
    ``RApEdgesArcmin``, that its meta records the same values and a hole filterType, that the hole
    radius is the bin edge of that index, that the valid bins are those whose inner edge is not
    inside the hole (a tail of the grid, so the last aperture is kept), and that every value in the
    other bins is exactly 0. Then filtmap, filtmask and RApArcmin keep the valid bins, and
    RApEdgesArcmin their edges.

    Raises:
        ValueError: On a missing key or any inconsistency above.
    """
    meta = d['meta']
    if not is_hole_filter(meta.get('filterType', '')) or set(hole) != set(HOLE_KEYS) or d['RApEdgesArcmin'] is None:
        raise ValueError(f"[tsz_stack] {path}: a central-hole v2 filter file needs a DSigma_lensing_hole* "
                         f"filterType, {HOLE_KEYS} and RApEdgesArcmin")
    valid = np.asarray(hole['valid_bins'], dtype=bool)
    r_hole, i_edge = float(hole['r_hole_arcmin']), int(hole['hole_edge_index'])
    edges = d['RApEdgesArcmin']
    nrap = len(d['RApArcmin'])
    if (meta.get('valid_bins') != [bool(v) for v in valid] or meta.get('r_hole_arcmin') != r_hole
            or meta.get('hole_edge_index') != i_edge):
        raise ValueError(f"[tsz_stack] {path}: the hole keys differ from the meta's")
    if valid.shape != (nrap,) or not 0 <= i_edge < nrap or edges[i_edge] != r_hole:
        raise ValueError(f"[tsz_stack] {path}: hole radius {r_hole} is not bin edge {i_edge} of {edges.tolist()}")
    if not np.array_equal(valid, edges[:-1] >= r_hole * (1 - _HOLE_RTOL)) or not valid[-1] or \
            not np.all(valid[np.argmax(valid):]):
        raise ValueError(f"[tsz_stack] {path}: valid_bins {valid.tolist()} are not the bins outside the hole")
    if np.any(d['filtmap'][:, ~valid] != 0.):
        raise ValueError(f"[tsz_stack] {path}: non-zero values in the bins inside the hole")
    i0 = int(np.argmax(valid))
    d.update(filtmap=np.ascontiguousarray(d['filtmap'][:, valid]), filtmask=d['filtmask'][:, valid],
             RApArcmin=d['RApArcmin'][valid], RApEdgesArcmin=edges[i0:], valid_bins=valid,
             r_hole_arcmin=r_hole, hole_edge_index=i_edge)


def load_maps(paths: Sequence[str], maps_cfg: Optional[Sequence[Dict]] = None,
              filterType: Optional[str] = None) -> Dict:
    """Load the filtering of K row-aligned maps on one catalogue.

    Every file's meta must carry map_unit and filterType (the unit of filtmap depends on both:
    map units for DSigma_lensing and DSigma, map units x sr for diskring).

    Args:
        paths: One ``.npz`` path per map, all on the same catalogue.
        maps_cfg: Optional config entry per map; its 'tag' and 'unit' must equal the file's
            meta map_tag and map_unit (the tag check is skipped if the meta has no map_tag).
        filterType: If given, every file's meta filterType must equal it.

    Returns:
        Dict with ``filtmap`` (K, N, nRAp), ``ps`` (K, N) the last-aperture filtmask,
        ``RApArcmin``, ``RApEdgesArcmin``, ``metas`` (list) and ``N``.

    Raises:
        ValueError: If the maps differ in N or in their radii, if a meta lacks map_unit or
            filterType, or if a tag, unit or filterType differs from the config.
    """
    filtmap, ps, metas = [], [], []
    ref = None
    for i, path in enumerate(paths):
        d = load_filtering(path)
        for mkey in ('map_unit', 'filterType'):
            if mkey not in d['meta']:
                raise ValueError(f"[tsz_stack] {path}: meta has no {mkey}; the unit of filtmap is undefined")
        if filterType is not None and d['meta']['filterType'] != filterType:
            raise ValueError(f"[tsz_stack] {path}: meta filterType = {d['meta']['filterType']!r}, "
                             f"config filterType = {filterType!r}")
        if maps_cfg is not None:
            for key, mkey in (('tag', 'map_tag'), ('unit', 'map_unit')):
                want, got = maps_cfg[i].get(key), d['meta'].get(mkey)
                if want is not None and got is not None and want != got:
                    raise ValueError(f"[tsz_stack] {path}: meta {mkey} = {got!r}, config {key} = {want!r}")
        if ref is None:
            ref = d
        elif d['N'] != ref['N']:
            raise ValueError(f"[tsz_stack] {path} has {d['N']} rows, {paths[0]} has {ref['N']}: "
                             "the maps are not row aligned")
        elif not np.array_equal(d['RApArcmin'], ref['RApArcmin']):
            raise ValueError(f"[tsz_stack] radii of {path} differ from those of {paths[0]}")
        elif d['r_hole_arcmin'] != ref['r_hole_arcmin'] or d['hole_edge_index'] != ref['hole_edge_index'] \
                or d['hole_lensing_edge_index'] != ref['hole_lensing_edge_index']:
            raise ValueError(f"[tsz_stack] hole radius of {path} differs from that of {paths[0]}")
        filtmap.append(d['filtmap'])
        ps.append(np.asarray(d['filtmask'][:, -1], dtype=np.float64))
        metas.append(d['meta'])
    out = {'filtmap': np.stack(filtmap), 'ps': np.stack(ps), 'RApArcmin': ref['RApArcmin'],
           'RApEdgesArcmin': ref['RApEdgesArcmin'], 'metas': metas, 'N': ref['N']}
    out.update({k: ref[k] for k in ALL_HOLE_KEYS})
    return out


def load_union(paths_by_member: Dict[str, Sequence[str]], maps_cfg: Optional[Sequence[Dict]] = None,
               filterType: Optional[str] = None) -> Dict:
    """Load the filtering of K maps for every member of a union of position sets, concatenated.

    Each member is read with load_maps (the same checks); the members are concatenated along the
    objects in the order given.

    Args:
        paths_by_member: {member positions: one ``.npz`` path per map}, in union order.
        maps_cfg, filterType: As load_maps.

    Returns:
        load_maps's dict over the concatenated objects (``metas``: the first member's), plus
        ``members`` (names), ``member_n`` (rows per member) and ``member_metas`` ({member: metas}).

    Raises:
        ValueError: If the members differ in radii or in a map (check_union_maps), share a catalogue
            file, or overlap (check_union_disjoint).
    """
    parts = {mb: load_maps(paths, maps_cfg, filterType) for mb, paths in paths_by_member.items()}
    members = list(parts)
    first = parts[members[0]]
    for mb in members[1:]:
        pm = parts[mb]
        if not np.array_equal(pm['RApArcmin'], first['RApArcmin']) or \
                (pm['RApEdgesArcmin'] is None) != (first['RApEdgesArcmin'] is None) or \
                (pm['RApEdgesArcmin'] is not None and not np.array_equal(pm['RApEdgesArcmin'], first['RApEdgesArcmin'])):
            raise ValueError(f"[tsz_stack] union: radii of {mb} differ from those of {members[0]}")
        if pm['r_hole_arcmin'] != first['r_hole_arcmin'] or pm['hole_edge_index'] != first['hole_edge_index'] \
                or pm['hole_lensing_edge_index'] != first['hole_lensing_edge_index']:
            raise ValueError(f"[tsz_stack] union: hole radius of {mb} differs from that of {members[0]}")
    check_union_maps({mb: parts[mb]['metas'] for mb in members})
    check_union_disjoint({mb: parts[mb]['metas'][0] for mb in members})
    out = {'filtmap': np.concatenate([parts[mb]['filtmap'] for mb in members], axis=1),
           'ps': np.concatenate([parts[mb]['ps'] for mb in members], axis=1),
           'RApArcmin': first['RApArcmin'], 'RApEdgesArcmin': first['RApEdgesArcmin'],
           'metas': first['metas'], 'N': int(sum(parts[mb]['N'] for mb in members)), 'members': members,
           'member_n': [int(parts[mb]['N']) for mb in members],
           'member_metas': {mb: parts[mb]['metas'] for mb in members}}
    out.update({k: first[k] for k in ALL_HOLE_KEYS})
    return out


def check_catalogue_identity(path: str, filtering_meta: Dict, what: str) -> None:
    """The catalogue read for a positions set must be the one its filtering was made on: the same
    real path as the filtering meta's ``catalogue_file``, and the same ``catalogue_size`` and
    ``catalogue_mtime`` where the meta records them (as load_selection checks a selection).

    Raises:
        ValueError: On a different path, size or modification time.
    """
    fcat = filtering_meta.get('catalogue_file')
    if fcat and os.path.realpath(fcat) != os.path.realpath(path):
        raise ValueError(f"[tsz_stack] {what}: catalogue {path}, but the filtering was made on {fcat}")
    st = os.stat(path)
    for key, now in (('catalogue_size', float(st.st_size)), ('catalogue_mtime', float(st.st_mtime))):
        if filtering_meta.get(key) is not None and float(filtering_meta[key]) != now:
            raise ValueError(f"[tsz_stack] {what}: {key} of {path} is {now}, the filtering recorded "
                             f"{filtering_meta[key]}")


UNION_MAP_KEYS = ('map_cfg', 'map_size', 'map_mtime')


def check_union_maps(metas_by_member: Dict[str, Sequence[Dict]]) -> None:
    """Every member of a union must be filtered on the same maps: per map, the same ``map_path`` in
    the filtering meta (absent in all, or equal), and the same ``map_cfg``, ``map_size`` and
    ``map_mtime`` where both metas record them.

    Args:
        metas_by_member: {member positions: the filtering metas of its K maps, in config order}.

    Raises:
        ValueError: On a differing map path or recorded map key.
    """
    members = list(metas_by_member)
    ref = metas_by_member[members[0]]
    for mb in members[1:]:
        for k, (ma, mm) in enumerate(zip(ref, metas_by_member[mb])):
            if ma.get('map_path') != mm.get('map_path'):
                raise ValueError(f"[tsz_stack] union: map {k} of {mb} is {mm.get('map_path')}, of {members[0]} "
                                 f"{ma.get('map_path')}")
            for key in UNION_MAP_KEYS:
                if key in ma and key in mm and ma[key] != mm[key]:
                    raise ValueError(f"[tsz_stack] union: map {k} ({ma.get('map_tag')}): {key} of {mb} differs from "
                                     f"that of {members[0]}")


def _rows_file(meta: Dict) -> Optional[str]:
    """The ``.rows.npy`` of a random draw: its sidecar's rows_file, else next to its catalogue."""
    rnd = meta.get('random') or {}
    for path in (rnd.get('rows_file'), meta['catalogue_file'] + '.rows.npy' if meta.get('catalogue_file') else None):
        if path and os.path.isfile(path):
            return path
    return None


def check_union_disjoint(metas: Dict[str, Dict]) -> None:
    """Refuse a union whose members overlap: two members on the same catalogue file, or two random
    draws from the same source file (the filtering meta's ``random``, the draw's sidecar,
    make_tsz_random_catalog.py) whose disjointness cannot be shown.

    For two draws from one source file: where one lists the other in its ``exclude_tags``, its
    ``exclude`` record of that set (``n_rows``, ``seed``) must equal the other's ``n_random`` and
    ``seed``; and where both row files are on disk (the sidecar's ``rows_file``, else
    ``{catalogue}.rows.npy``), their row indices must not intersect, which settles it whatever
    the declarations. Without the row files, the declaration and its record are required. Members
    without a ``random`` record (e.g. data positions, synthetic inputs) are checked on the
    catalogue file only.

    Args:
        metas: {member positions: the meta of one of its filtering files}.

    Raises:
        ValueError: On a shared catalogue file, a record that does not match the other draw, shared
            row indices, or an overlap that is neither excluded nor checkable.
    """
    names = list(metas)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ca, cb = metas[a].get('catalogue_file'), metas[b].get('catalogue_file')
            if ca and cb and os.path.realpath(ca) == os.path.realpath(cb):
                raise ValueError(f"[tsz_stack] union: {a} and {b} are the same catalogue {ca}")
            ra, rb = metas[a].get('random') or {}, metas[b].get('random') or {}
            if not (ra.get('source_file') and ra.get('source_file') == rb.get('source_file')):
                continue
            declared = recorded = False
            for later, earlier, r_later, r_earlier in ((b, a, rb, ra), (a, b, ra, rb)):
                if earlier not in (r_later.get('exclude_tags') or []):
                    continue
                declared = True
                recs = [e for e in (r_later.get('exclude') or []) if e.get('tag') == earlier]
                if recs:
                    want = {'n_rows': r_earlier.get('n_random'), 'seed': r_earlier.get('seed')}
                    got = {k: recs[0].get(k) for k in want}
                    if got != want:
                        raise ValueError(f"[tsz_stack] union: {later} excluded {earlier} as {got}, but {earlier} is "
                                         f"{want}: not the set it excluded")
                    recorded = True
            fa, fb = _rows_file(metas[a]), _rows_file(metas[b])
            if fa and fb:
                rows_a, rows_b = np.load(fa), np.load(fb)
                for name, rows, rnd in ((a, rows_a, ra), (b, rows_b, rb)):
                    if rnd.get('n_random') is not None and len(rows) != int(rnd['n_random']):
                        raise ValueError(f"[tsz_stack] union: {name}'s row file has {len(rows)} rows, its draw "
                                         f"n_random = {rnd['n_random']}")
                common = np.intersect1d(rows_a, rows_b)
                if common.size:
                    raise ValueError(f"[tsz_stack] union: {a} and {b} share {common.size} source rows ({fa}, {fb})")
                continue
            if not declared:
                raise ValueError(f"[tsz_stack] union: {a} and {b} were drawn from the same source file "
                                 f"{ra['source_file']} and neither excludes the other's rows")
            if not recorded:
                raise ValueError(f"[tsz_stack] union: {a} and {b} declare an exclusion without its record and their "
                                 "row files are not on disk: disjointness cannot be checked")


def read_catalogue(path: str, columns: Optional[Dict[str, int]] = None) -> Dict[str, np.ndarray]:
    """Read RA, Dec, Z and Mvir from a ThumbStack ``.txt`` catalogue.

    Args:
        path: Catalogue path (whitespace-separated, one row per object, catalog.py's layout).
        columns: Column index per quantity; default CATALOGUE_COLUMNS.

    Returns:
        Dict of float64 arrays keyed 'ra', 'dec', 'z', 'mvir'.
    """
    import pandas as pd
    columns = dict(CATALOGUE_COLUMNS if columns is None else columns)
    names = list(columns)
    idx = [columns[k] for k in names]
    df = pd.read_csv(path, delim_whitespace=True, header=None, usecols=idx, dtype=np.float64,
                     engine='c')
    return {k: df[columns[k]].to_numpy() for k in names}


##################################################################################
# Selection

def outlier_nsigma(n_obj: int) -> float:
    """ThumbStack's outlier threshold in sigmas for a sample of n_obj objects.

    The cut where n_obj * erfc(n / sqrt 2) equals the two-sided 5 sigma PTE (thumbstack.py:986-1005).

    Args:
        n_obj: Number of objects before the cut.

    Returns:
        The threshold n in units of the per-aperture standard deviation.
    """
    f = lambda n: n_obj * special.erfc(n / np.sqrt(2.)) - special.erfc(5. / np.sqrt(2.))
    return optimize.brentq(f, 0., 1.e2)


def object_mask(filtmask_last: np.ndarray, filtmap: np.ndarray, outlier: str = 'thumbstack',
                overlap: Optional[np.ndarray] = None, mvir: Optional[np.ndarray] = None,
                mvir_range: Optional[Sequence[float]] = None, z: Optional[np.ndarray] = None,
                z_range: Optional[Sequence[float]] = None,
                extra: Optional[np.ndarray] = None) -> np.ndarray:
    """Objects kept by ThumbStack.catalogMask for one map (no wComp, extraSelection = 1).

    Args:
        filtmask_last: (N,) masked-pixel count in the largest aperture (filtmask[:, -1]).
        filtmap: (N, nRAp) per-object filter values.
        outlier: 'thumbstack' (the cut of thumbstack.py:986-1010) or 'none'.
        overlap: (N,) overlap flag; None means all ones, as in this fork (loadOverlapFlag).
        mvir, mvir_range: Mvir per object and [min, max]; the cut is skipped if either is None.
        z, z_range: Redshift per object and [min, max]; skipped if either is None.
        extra: (N,) further selection applied before the outlier cut (catalogMask's
            extraSelection).

    Returns:
        (N,) boolean keep mask.
    """
    if outlier not in OUTLIER_MODES:
        raise ValueError(f"[tsz_stack] outlier must be one of {OUTLIER_MODES}, not {outlier!r}")
    mask = np.ones(len(filtmask_last))
    if mvir is not None and mvir_range is not None:
        mask *= (mvir >= mvir_range[0]) * (mvir <= mvir_range[1])
    if z is not None and z_range is not None:
        mask *= (z >= z_range[0]) * (z <= z_range[1])
    if overlap is not None:
        mask *= overlap
    mask *= 1. * (np.abs(filtmask_last) < 1.)
    if extra is not None:
        mask *= extra
    if outlier == 'thumbstack':
        mask = mask.astype(bool)
        n_obj = np.sum(mask)
        if n_obj != 0:
            cut = outlier_nsigma(n_obj)
            sigmas = np.std(filtmap[mask, :], axis=0)
            mask *= np.prod(np.abs(filtmap) <= cut * sigmas[np.newaxis, :], axis=1).astype(bool)
    return mask.astype(bool)


def map_masks(ps: np.ndarray, filtmap: np.ndarray, outlier: str, multi_map: str = 'per_map',
              drop_nonfinite: bool = True, keep: Optional[np.ndarray] = None, **cuts) -> np.ndarray:
    """Keep masks of K row-aligned maps.

    Args:
        ps: (K, N) last-aperture filtmask per map.
        filtmap: (K, N, nRAp) filter values.
        outlier: 'none' or 'thumbstack'.
        multi_map: 'per_map' (each map's own cut) or 'union' (an object rejected as an outlier in
            any map is dropped from every map; each map's sigma is computed on its own pre-cut
            sample, as in a single-map catalogMask call).
        drop_nonfinite: Drop rows with any non-finite filter value (as an extraSelection, before
            the outlier sigma). False keeps catalogMask's literal behaviour: a NaN row makes the
            'none' mean NaN, and the 'thumbstack' sigma NaN, which rejects every object.
        keep: (N,) boolean selection (a selection file's 'keep'), applied with the non-finite
            rows as catalogMask's extraSelection, i.e. before the outlier sigma; None keeps all.
        **cuts: overlap, mvir, mvir_range, z, z_range, passed to object_mask.

    Returns:
        (K, N) boolean masks.
    """
    if multi_map not in MULTI_MAP_MODES:
        raise ValueError(f"[tsz_stack] multi_map must be one of {MULTI_MAP_MODES}, not {multi_map!r}")
    extras = []
    for k in range(len(filtmap)):
        finite = np.isfinite(filtmap[k]).all(axis=1)
        if not finite.all():
            print(f"[tsz_stack] warning: map {k} has {np.sum(~finite)} rows with non-finite values: "
                  + ("dropped" if drop_nonfinite else "kept (the stack will be NaN or empty)"))
        extra = finite if drop_nonfinite else None
        if keep is not None:
            extra = keep.astype(bool) if extra is None else (extra & keep.astype(bool))
        extras.append(extra)
    masks = np.stack([object_mask(ps[k], filtmap[k], outlier, extra=extras[k], **cuts)
                      for k in range(len(filtmap))])
    if outlier == 'thumbstack' and multi_map == 'union':
        base = np.stack([object_mask(ps[k], filtmap[k], 'none', extra=extras[k], **cuts)
                         for k in range(len(filtmap))])
        rejected = np.any(base & ~masks, axis=0)
        masks = base & ~rejected[np.newaxis, :]
    return masks


##################################################################################
# Mean, bootstrap, jackknife

def masked_values(filtmap: np.ndarray, masks: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Value and weight matrices over the objects kept by at least one map.

    Args:
        filtmap: (K, N, nRAp).
        masks: (K, N) boolean, or (S, K, N) for S selections of the same maps (the columns are
            then selection-major: S blocks of K maps).

    Returns:
        X (N_u, K nRAp) or (N_u, S K nRAp) with masked entries set to zero, W (N_u, K) or
        (N_u, S K) 0/1 weights, and the indices (N_u,) of the objects kept by any map (and any
        selection) in the catalogue.
    """
    if masks.ndim == 3:
        S = masks.shape[0]
        K, N, nrap = filtmap.shape
        idx = np.flatnonzero(masks.any(axis=(0, 1)))
        W = np.ascontiguousarray(masks[:, :, idx].reshape(S * K, len(idx)).T, dtype=np.float64)
        X = np.empty((len(idx), S * K * nrap))
        sub = filtmap[:, idx, :]
        for j in range(S):
            blk = np.where(masks[j][:, idx, None], sub, 0.)
            X[:, j * K * nrap:(j + 1) * K * nrap] = blk.transpose(1, 0, 2).reshape(len(idx), K * nrap)
        return X, W, idx
    K, N, nrap = filtmap.shape
    idx = np.flatnonzero(masks.any(axis=0))
    W = np.ascontiguousarray(masks[:, idx].T, dtype=np.float64)
    X = np.where(masks[:, idx, None], filtmap[:, idx, :], 0.)
    X = np.ascontiguousarray(X.transpose(1, 0, 2).reshape(len(idx), K * nrap))
    return X, W, idx


def ratio_means(num: np.ndarray, den: np.ndarray, nrap: int) -> np.ndarray:
    """Means from weighted sums: num (..., K nRAp) / den (..., K) -> (..., K, nRAp)."""
    shape = num.shape[:-1] + (den.shape[-1], nrap)
    with np.errstate(invalid='ignore', divide='ignore'):
        return num.reshape(shape) / den[..., None]


_SHARED = {}


def _boot_batch(task: Tuple[int, int]) -> Tuple[int, np.ndarray, np.ndarray]:
    """Weighted sums of resamples start..stop-1 (see the module docstring)."""
    start, stop = task
    X, W, seed = _SHARED['X'], _SHARED['W'], _SHARED['seed']
    n = X.shape[0]
    counts = np.empty((stop - start, n))
    for i, b in enumerate(range(start, stop)):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed, spawn_key=(b,))))
        counts[i] = np.bincount(rng.integers(0, n, size=n), minlength=n)
    return start, counts @ X, counts @ W


def bootstrap(X: np.ndarray, W: np.ndarray, n_boot: int, seed: int, nproc: int = 1,
              batch: int = 8) -> np.ndarray:
    """Joint object bootstrap of the masked means of K maps.

    Args:
        X: (N_u, K nRAp) masked values (masked_values).
        W: (N_u, K) 0/1 weights.
        n_boot: Number of resamples.
        seed: Base seed; resample b uses SeedSequence(seed, spawn_key=(b,)).
        nproc: Worker processes (forked); 1 runs in this process.
        batch: Resamples per matrix product. The partition depends only on n_boot and batch, so
            the result is identical for any nproc.

    Returns:
        (n_boot, K, nRAp) resampled means.
    """
    nrap = X.shape[1] // W.shape[1]
    tasks = [(s, min(s + batch, n_boot)) for s in range(0, n_boot, batch)]
    num = np.empty((n_boot, X.shape[1]))
    den = np.empty((n_boot, W.shape[1]))
    _SHARED.update(X=X, W=W, seed=int(seed))
    try:
        if nproc <= 1:
            results = map(_boot_batch, tasks)
            for start, s_num, s_den in results:
                num[start:start + len(s_num)], den[start:start + len(s_num)] = s_num, s_den
        else:
            with mp.get_context('fork').Pool(nproc) as pool:
                for start, s_num, s_den in pool.imap_unordered(_boot_batch, tasks):
                    num[start:start + len(s_num)], den[start:start + len(s_num)] = s_num, s_den
    finally:
        _SHARED.clear()
    return ratio_means(num, den, nrap)


def kmeans_patches(ra: np.ndarray, dec: np.ndarray, n_patch: int, seed: int = 0,
                   n_iter: int = 50, n_sample: int = 200000,
                   centres: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Sky patches by k-means on unit vectors (plain numpy, deterministic for a seed).

    Args:
        ra, dec: Positions [deg].
        n_patch: Number of patches.
        seed: Seed of the subsample and of the k-means++ initialisation.
        n_iter: Lloyd iterations on the subsample.
        n_sample: Size of the subsample the centres are fitted on.
        centres: (n_patch, 3) centres to assign to instead of fitting (e.g. the data's centres
            for the random positions, so both use the same patches).

    Returns:
        Labels (N,) in 0..n_patch-1 and the centres (n_patch, 3).
    """
    v = _unit_vectors(ra, dec)
    if centres is None:
        rng = np.random.default_rng(seed)
        sub = v[rng.choice(len(v), size=min(n_sample, len(v)), replace=False)]
        centres = np.empty((n_patch, 3))
        centres[0] = sub[rng.integers(len(sub))]
        d2 = np.sum((sub - centres[0])**2, axis=1)
        for i in range(1, n_patch):
            centres[i] = sub[rng.choice(len(sub), p=d2 / d2.sum())]
            d2 = np.minimum(d2, np.sum((sub - centres[i])**2, axis=1))
        for _ in range(n_iter):
            lab = _assign(sub, centres)
            for i in range(n_patch):
                sel = lab == i
                if np.any(sel):
                    c = sub[sel].sum(axis=0)
                    centres[i] = c / np.linalg.norm(c)
    return _assign(v, centres), centres


def healpix_patches(ra: np.ndarray, dec: np.ndarray, nside: int) -> np.ndarray:
    """Sky patches as HEALPix cells (needs healpy); labels are renumbered 0..P-1.

    Args:
        ra, dec: Positions [deg].
        nside: HEALPix nside of the cells.

    Returns:
        Labels (N,).
    """
    import healpy as hp
    pix = hp.ang2pix(nside, ra, dec, lonlat=True)
    return np.unique(pix, return_inverse=True)[1]


def _unit_vectors(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def _assign(v, centres, chunk=200000):
    lab = np.empty(len(v), dtype=np.int64)
    for s in range(0, len(v), chunk):
        lab[s:s + chunk] = np.argmax(v[s:s + chunk] @ centres.T, axis=1)
    return lab


def jackknife(X: np.ndarray, W: np.ndarray, labels: np.ndarray, n_patch: int) -> np.ndarray:
    """Delete-one jackknife over sky patches of the masked means.

    Args:
        X: (N_u, K nRAp) masked values.
        W: (N_u, K) weights.
        labels: (N_u,) patch of each object, in 0..n_patch-1.
        n_patch: Number of patches.

    Returns:
        (n_patch, K, nRAp) leave-one-patch-out means.
    """
    nrap = X.shape[1] // W.shape[1]
    onehot = sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))),
                               shape=(n_patch, len(labels)))
    s_num, s_den = onehot @ X, onehot @ W
    return ratio_means(X.sum(axis=0) - s_num, W.sum(axis=0) - s_den, nrap)


def jackknife_covariance(samples: np.ndarray) -> np.ndarray:
    """(n-1)/n sum (theta_i - mean)(theta_i - mean)^T of flattened jackknife samples."""
    s = samples.reshape(len(samples), -1)
    d = s - s.mean(axis=0)
    return (len(s) - 1.) / len(s) * d.T @ d


def sample_covariance(samples: np.ndarray) -> np.ndarray:
    """Unbiased (ddof = 1) covariance of flattened bootstrap samples."""
    return np.atleast_2d(np.cov(samples.reshape(len(samples), -1), rowvar=False))


##################################################################################
# Significance

def hartlap(n_samples: Optional[int], p: int) -> float:
    """Hartlap factor (n - p - 2) / (n - 1) for an inverse covariance; 1 if n_samples is None.

    Raises:
        ValueError: If n_samples <= p + 2.
    """
    if n_samples is None:
        return 1.
    if n_samples <= p + 2:
        raise ValueError(f"[tsz_stack] {n_samples} samples are too few for a {p}-dim inverse covariance")
    return (n_samples - p - 2.) / (n_samples - 1.)


COND_MAX = 1.e12


def covariance_ok(cov: np.ndarray, cond_max: float = COND_MAX) -> Tuple[bool, str]:
    """Whether a covariance is finite, positive definite and not ill-conditioned (cond <= cond_max)."""
    cov = np.atleast_2d(cov)
    if not np.all(np.isfinite(cov)):
        return False, 'has non-finite entries'
    w = np.linalg.eigvalsh(0.5 * (cov + cov.T))
    if w[0] <= 0:
        return False, f"is singular or not positive definite (smallest eigenvalue {w[0]:.3g})"
    if w[-1] / w[0] > cond_max:
        return False, f"is ill-conditioned (condition number {w[-1] / w[0]:.3g} > {cond_max:g})"
    return True, ''


def significance(d: np.ndarray, cov: np.ndarray, n_samples: Optional[int]) -> Dict:
    """chi2 against zero with the Hartlap factor, S/N per bin and total.

    Args:
        d: (p,) data vector.
        cov: (p, p) covariance.
        n_samples: Samples the covariance was estimated from (None: no Hartlap factor).

    Returns:
        Dict with chi2, dof, pte, snr_bin (d / sigma), snr_total = sqrt(chi2) and
        snr_excess = sqrt(max(chi2 - dof, 0)), and the Hartlap factor used.
    """
    d = np.asarray(d, dtype=np.float64).ravel()
    message = ''
    try:
        h = hartlap(n_samples, len(d))
    except ValueError as e:
        message = f"{e}: chi2 set to nan"
        h = np.nan
    ok, why = covariance_ok(cov)
    if not ok:
        message = (message + '; ' if message else '') + f"[tsz_stack] covariance {why}: chi2 set to nan"
    if message:
        print(message)
    chi2 = float(h * d @ np.linalg.solve(cov, d)) if ok and np.isfinite(h) else np.nan
    return {'message': message, 'chi2': chi2, 'dof': len(d), 'pte': float(stats.chi2.sf(chi2, len(d))),
            'snr_bin': d / np.sqrt(np.diag(cov)), 'snr_total': float(np.sqrt(chi2)) if chi2 >= 0 else np.nan,
            'snr_excess': float(np.sqrt(max(chi2 - len(d), 0.))) if np.isfinite(chi2) else np.nan,
            'hartlap': h}


##################################################################################
# Selections (NOTES/tsz/design_phase1.md, "Shared interface: selection files")

def load_selection(path: str, n_obj: int, filtering_meta: Optional[Dict] = None) -> Tuple[np.ndarray, Dict]:
    """Read a row-aligned selection file and check it against the filtered catalogue.

    Args:
        path: ``{sel_name}.npz`` with 'keep' (N,) bool and a 'meta' JSON string.
        n_obj: Rows of the filtering (catalogue rows).
        filtering_meta: Meta of a filtering file on that catalogue; its catalogue_file,
            catalogue_size and catalogue_mtime must equal the selection's when both carry them.

    Returns:
        keep (N,) bool and the selection's meta.

    Raises:
        ValueError: On a length, n_keep or catalogue mismatch.
    """
    with np.load(path, allow_pickle=False) as f:
        keep = np.asarray(f['keep']).astype(bool)
        meta = json.loads(str(f['meta'])) if 'meta' in f.files else {}
    if keep.shape != (n_obj,):
        raise ValueError(f"[tsz_stack] {path}: keep has shape {keep.shape}, the filtering {n_obj} rows")
    if meta.get('n_keep') is not None and int(meta['n_keep']) != int(keep.sum()):
        raise ValueError(f"[tsz_stack] {path}: meta n_keep {meta['n_keep']} != {int(keep.sum())}")
    fm = filtering_meta or {}
    if fm.get('catalogue_file') and meta.get('catalogue_file') and \
            os.path.realpath(fm['catalogue_file']) != os.path.realpath(meta['catalogue_file']):
        raise ValueError(f"[tsz_stack] {path} was made on {meta['catalogue_file']}, the filtering on "
                         f"{fm['catalogue_file']}")
    for k in ('catalogue_size', 'catalogue_mtime'):
        if fm.get(k) is not None and meta.get(k) is not None and float(fm[k]) != float(meta[k]):
            raise ValueError(f"[tsz_stack] {path}: {k} {meta[k]} != {fm[k]} of the filtered catalogue")
    return keep, meta


##################################################################################
# Point-source nulling: linear operations on a stack vector (data and simulations alike)

def nulling_matrix(p: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """M with rows e_i - (p_i / p_k) e_k for i != k, so that M x cancels any multiple of p.

    Args:
        p: (n,) point-source response per bin.
        k: Reference bin (negative indices count from the end).

    Returns:
        M (n - 1, n) and the kept bin indices (n - 1,).
    """
    p = np.asarray(p, dtype=np.float64)
    n = len(p)
    k = k % n
    rows = np.array([i for i in range(n) if i != k])
    M = np.zeros((n - 1, n))
    M[np.arange(n - 1), rows] = 1.
    M[:, k] = -p[rows] / p[k]
    return M, rows


def point_source_projector(p: np.ndarray, cov: np.ndarray) -> np.ndarray:
    """P = I - p (p^T C^-1) / (p^T C^-1 p): removes the GLS-fitted point-source amplitude."""
    p = np.asarray(p, dtype=np.float64)
    cip = np.linalg.solve(cov, p)
    return np.eye(len(p)) - np.outer(p, cip) / (p @ cip)


def marginalise_point_source(x: np.ndarray, cov: np.ndarray, p: np.ndarray,
                             n_samples: Optional[int] = None) -> Dict:
    """Fit and marginalise a point-source amplitude A in x = signal + A p.

    The GLS amplitude is A = p^T C^-1 x / p^T C^-1 p (error (p^T C^-1 p)^-1/2), the cleaned vector
    P x (P = point_source_projector) with covariance P C P^T, and the chi2 against zero after
    marginalising A, x^T (C^-1 - C^-1 p p^T C^-1 / p^T C^-1 p) x, with n - 1 dof and the Hartlap
    factor for n_samples.
    """
    x = np.asarray(x, dtype=np.float64)
    cip = np.linalg.solve(cov, p)
    f = p @ cip
    amp = cip @ x / f
    P = np.eye(len(p)) - np.outer(p, cip) / f
    chi2 = (x @ np.linalg.solve(cov, x) - (cip @ x)**2 / f)
    try:
        h = hartlap(n_samples, len(p))
    except ValueError:
        h = np.nan
    chi2 = float(h * chi2)
    return {'x': P @ x, 'cov': P @ cov @ P.T, 'amp': float(amp), 'amp_err': float(1. / np.sqrt(f)),
            'chi2': chi2, 'dof': len(p) - 1, 'pte': float(stats.chi2.sf(chi2, len(p) - 1))}


_RESPONSE_CACHE = {}


def point_source_response(spec: Dict, radii: np.ndarray, edges: Optional[np.ndarray] = None,
                          tsz_root: str = '') -> np.ndarray:
    """The filter's response p_i to a unit-flux point source, from a config entry.

    Args:
        spec: {'source': 'beam_npz', 'path': ..., 'key': 'p_night_pa5_f090'} (the output of
            checks/tsz_beam_day_night.py: measured beam, 0.25' stamp, pixel window as run), or
            {'source': 'gaussian', 'fwhm': 1.6, 'sampling': 'stamp' | 'continuous',
            'pixwin': True | False}: 'stamp' samples the profile at the 0.25' stamp pixel centres
            as ThumbStack does (with the isotropised 0.5' pixel window if pixwin), via
            checks/tsz_beam_day_night.py; 'continuous' is dsigma_lensing's exact Gaussian; or
            {'source': 'sidecar', 'path': ..., 'pixwin': True}: a common-beam map's output beam B_out
            from its sidecar ({tag}_beam.txt; normalised by its ell = 0 value), band-limited at the
            sidecar's ell_max (zero beyond: the map has no power there; 'tail': 'gaussian' extends it
            with a fitted Gaussian instead), times the isotropised 0.5' pixel window if pixwin, through
            the same Hankel transform and 0.25' stamp as the measured beams.
        radii: The stack's aperture radii [arcmin] (checked against the source).
        edges: The bin edges (needed for 'continuous').
        tsz_root: Substituted for {tsz_root} in a path.

    Returns:
        (nRAp,) response [arcmin^-2 per unit flux].
    """
    src = spec.get('source')
    if src == 'beam_npz':
        path = _fmt(spec['path'], tsz_root=tsz_root)
        with np.load(path) as f:
            if not np.allclose(f['R0'], radii):
                raise ValueError(f"[tsz_stack] radii of {path} differ from the stack's")
            return np.asarray(f[spec['key']], dtype=np.float64)
    if src == 'gaussian':
        fwhm = float(spec['fwhm'])
        sigma = fwhm / np.sqrt(8. * np.log(2.))
        if spec.get('sampling', 'stamp') == 'continuous':
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
            from dsigma_lensing import gaussian_lensing_bin_profile
            return gaussian_lensing_bin_profile(edges, radii, sigma) / (np.pi * np.asarray(radii)**2)
        key = (fwhm, bool(spec.get('pixwin', True)))
        if key not in _RESPONSE_CACHE:
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'checks'))
            import tsz_beam_day_night as bc
            if not np.allclose(bc.R0, radii):
                raise ValueError("[tsz_stack] the stamp response is computed on the 1-6' grid only")
            bl = bc.gaussian_bl(fwhm) * (bc.pixel_window() if key[1] else 1.)
            _RESPONSE_CACHE[key] = bc.response_grid(bc.hankel(bl))[0]
        return _RESPONSE_CACHE[key]
    if src == 'sidecar':
        path = _fmt(spec['path'], tsz_root=tsz_root)
        tail = spec.get('tail', 'none')
        key = ('sidecar', os.path.realpath(path), bool(spec.get('pixwin', True)), tail,
               float(spec.get('zero_tail', 1e-6)))
        if key not in _RESPONSE_CACHE:
            bc = _beam_check()
            if not np.allclose(bc.R0, radii):
                raise ValueError("[tsz_stack] the stamp response is computed on the 1-6' grid only")
            data = np.loadtxt(path, comments='#', ndmin=2)
            ell, b = data[:, 0], data[:, 1] / data[0, 1]
            if not np.array_equal(ell, np.arange(len(ell))):
                raise ValueError(f"[tsz_stack] {path}: the sidecar's ell column is not 0, 1, 2, ...")
            if tail == 'gaussian' and abs(b[-1]) > key[4]:
                full = bc.extend(ell, b)                 # Gaussian tail fitted to the last 20 %
            elif tail in ('none', 'gaussian'):
                full = np.zeros(bc.ELL_EXT + 1)          # band-limited at the sidecar's ell_max
                full[:min(len(b), bc.ELL_EXT + 1)] = b[:bc.ELL_EXT + 1]
            else:
                raise ValueError(f"[tsz_stack] unknown sidecar tail {tail!r}")
            pw = bc.pixel_window() if key[2] else 1.
            _RESPONSE_CACHE[key] = bc.response_grid(bc.hankel(full * pw))[0]
        return _RESPONSE_CACHE[key]
    raise ValueError(f"[tsz_stack] unknown point-source response source {src!r}")


def _beam_check():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'checks'))
    import tsz_beam_day_night as bc
    return bc


def response_spec(cfg: Dict, m: Dict) -> Tuple[Optional[Dict], str]:
    """A map's response entry: nulling.responses.by_tag[tag], else by_band[band], else
    by_route[route]; and a label saying which entry was used ('none' if none)."""
    resp = (cfg.get('nulling') or {}).get('responses') or {}
    for group, key in (('by_tag', m['tag']), ('by_band', m.get('band')), ('by_route', m.get('route'))):
        spec = (resp.get(group) or {}).get(key)
        if spec is not None:
            if spec.get('source') == 'beam_npz':
                what = f"beam_npz:{spec.get('key')}"
            elif spec.get('source') == 'sidecar':
                what = f"sidecar:{os.path.basename(str(spec.get('path')))}:pixwin={spec.get('pixwin', True)}"
            else:
                what = f"gaussian:{spec.get('fwhm')}':{spec.get('sampling', 'stamp')}:pixwin={spec.get('pixwin', True)}"
            return spec, f"{group}[{key}] -> {what}"
    return None, 'none'


def sidecar_header(path: str) -> Dict:
    """The JSON of a common-beam sidecar's first '#' line ({} if absent or unreadable)."""
    try:
        with open(path) as f:
            line = f.readline()
        return json.loads(line.lstrip('#').strip()) if line.startswith('#') else {}
    except (OSError, ValueError):
        return {}


def response_warning(tag: str, spec: Optional[Dict], tsz_root: str = '') -> str:
    """A warning when a map's time (tag) and its response's beam disagree (approximation A1):
    a beam-file response (key p_night... / p_day...), or a common-beam sidecar whose input beam
    (header beam_in.kind) was the night beam."""
    if not spec:
        return ''
    if spec.get('source') == 'sidecar':
        path = _fmt(str(spec.get('path')), tsz_root=tsz_root)
        kind = (sidecar_header(path).get('beam_in') or {}).get('kind')
        if '-daynight-' in tag and kind == 'night':
            return (f"{tag}: daynight map reconvolved from the night input beam (sidecar beam_in.kind = 'night'; "
                    "approximation A1)")
        if '-night-' in tag and kind == 'day':
            return f"{tag}: night map reconvolved from a daytime input beam"
        return ''
    if spec.get('source') != 'beam_npz':
        return ''
    key = str(spec.get('key', ''))
    night_resp, day_resp = key.startswith('p_night'), key.startswith('p_day')
    if '-daynight-' in tag and night_resp:
        return (f"{tag}: daynight map with the night-beam response {key} (approximation A1; the coadd "
                "is stated to be convolved to the night beam)")
    if '-night-' in tag and day_resp:
        return f"{tag}: night map with the daytime-beam response {key}"
    return ''


def map_responses(cfg: Dict, radii: np.ndarray, edges: Optional[np.ndarray]) -> List[Optional[np.ndarray]]:
    """p_i per map from nulling.responses (see response_spec; None for a map without one)."""
    out = []
    for m in cfg['maps']:
        spec, _ = response_spec(cfg, m)
        out.append(None if spec is None else
                   point_source_response(spec, radii, edges, cfg['paths']['tsz_root']))
    return out


def nulling_arrays(profile: np.ndarray, covs: Dict[str, np.ndarray], n_samples: Dict[str, Optional[int]],
                   responses: List[Optional[np.ndarray]], ref_bin: int, weight_cov: str) -> Dict:
    """Point-source nulled and marginalised profiles of every map with a response.

    Args:
        profile: (K, nRAp).
        covs: {'boot': (K nRAp)^2, 'jk': ...} joint covariances (jk optional).
        n_samples: Samples behind each covariance (Hartlap).
        responses: Per map p (nRAp,) or None (that map's rows are NaN).
        ref_bin: Reference bin k of the nulled combination.
        weight_cov: Covariance whose inverse weights the marginalised amplitude ('jk' or 'boot').

    Returns:
        Arrays for the _psnull.npz.
    """
    K, n = profile.shape
    out = {'p': np.full((K, n), np.nan), 'null_x': np.full((K, n - 1), np.nan),
           'marg_x': np.full((K, n), np.nan), 'marg_amp': np.full(K, np.nan),
           'marg_amp_err': np.full(K, np.nan)}
    for c in covs:
        out[f'null_cov_{c}'] = np.full((K, n - 1, n - 1), np.nan)
        out[f'marg_cov_{c}'] = np.full((K, n, n), np.nan)
        for q in ('null_chi2', 'null_pte', 'marg_chi2', 'marg_pte'):
            out[f'{q}_{c}'] = np.full(K, np.nan)
    wc = weight_cov if weight_cov in covs else 'boot'
    for k, p in enumerate(responses):
        if p is None:
            continue
        sl = slice(k * n, (k + 1) * n)
        bad = {c: covariance_ok(C[sl, sl])[1] for c, C in covs.items() if not covariance_ok(C[sl, sl])[0]}
        M, rows = nulling_matrix(p, ref_bin)
        out['p'][k], out['null_x'][k] = p, M @ profile[k]
        out['null_bins'] = rows
        if bad:
            print(f"[tsz_stack] nulling of map {k}: covariance {bad}; those entries are nan")
            if wc in bad:
                continue
        P = point_source_projector(p, covs[wc][sl, sl])
        mw = marginalise_point_source(profile[k], covs[wc][sl, sl], p, n_samples[wc])
        out['marg_x'][k], out['marg_amp'][k], out['marg_amp_err'][k] = mw['x'], mw['amp'], mw['amp_err']
        for c, C in covs.items():
            if c in bad:
                continue
            Ck = C[sl, sl]
            Cn = M @ Ck @ M.T
            out[f'null_cov_{c}'][k] = Cn
            sg = significance(out['null_x'][k], Cn, n_samples[c])
            out[f'null_chi2_{c}'][k], out[f'null_pte_{c}'][k] = sg['chi2'], sg['pte']
            out[f'marg_cov_{c}'][k] = P @ Ck @ P.T
            mc = marginalise_point_source(profile[k], Ck, p, n_samples[c])
            out[f'marg_chi2_{c}'][k], out[f'marg_pte_{c}'][k] = mc['chi2'], mc['pte']
    out['ref_bin'] = np.array(ref_bin % n)
    out['weight_cov'] = np.array(wc)
    return out


##################################################################################
# Config and paths

def _fmt(template: str, **kw) -> str:
    return os.path.expandvars(template).format(**kw)


SELECTION_TEMPLATE = '{tsz_root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz'


def selection_names(cfg: Dict) -> List[Optional[str]]:
    """selection.extra as a list; [None] (the full sample only) when the key is absent or null."""
    extra = (cfg.get('selection') or {}).get('extra')
    if extra is None:
        return [None]
    return [extra] if isinstance(extra, str) else list(extra)


def sel_label(sel: Optional[str]) -> str:
    """Name of a selection in file names and tables: the selection name, 'all' for the full sample."""
    return 'all' if sel is None else sel


def _sel_token(sel: Optional[str]) -> str:
    # the full sample keeps the file names of runs without selection.extra
    return '' if sel is None else f"_{sel}"


def union_members(cfg: Dict) -> Dict[str, List[str]]:
    """data.unions as {union positions: [member positions, ...]} ({} without the key).

    Raises:
        ValueError: If a union is not listed in data.positions, has fewer than two or repeated
            members, or a member is itself a union or the union's own name.
    """
    unions = (cfg['data'].get('unions') or {})
    out = {}
    for name, members in unions.items():
        members = [members] if isinstance(members, str) else list(members)
        if name not in cfg['data']['positions']:
            raise ValueError(f"[tsz_stack] union {name!r} is not in data.positions")
        if len(members) < 2 or len(set(members)) != len(members):
            raise ValueError(f"[tsz_stack] union {name!r} needs two or more distinct members, got {members}")
        if name in members or any(mb in unions for mb in members):
            raise ValueError(f"[tsz_stack] union {name!r}: a member cannot be a union or the union itself")
        out[name] = members
    return out


JOINT_GROUP_NAME = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.+-]*$')
JOINT_RTOL = 1e-10   # joint-group covariance entries against their references, each over sqrt(var_row var_col)


def joint_groups(cfg: Dict) -> Dict[str, List[str]]:
    """selection.joint_groups as {group: [selection, ...]} ({} without the key).

    Raises:
        ValueError: If a group name is not file-name safe, a group has fewer than two or repeated
            members, a member is null or not in selection.extra, or [null, member] is not in
            selection.differences (its per-selection random-corrected file is the reference of the
            run's check).
    """
    sel = cfg.get('selection') or {}
    groups = sel.get('joint_groups')
    if not groups:
        return {}
    if not isinstance(groups, dict):
        raise ValueError("[tsz_stack] selection.joint_groups must be a mapping {group: [selection, ...]}")
    sels = selection_names(cfg)
    pairs = {tuple(x) for x in (sel.get('differences') or [])}
    out = {}
    for name, members in groups.items():
        members = [members] if isinstance(members, str) else list(members or [])
        if not JOINT_GROUP_NAME.match(str(name)):
            raise ValueError(f"[tsz_stack] joint group name {name!r} is not file-name safe")
        if len(members) < 2 or len(set(members)) != len(members):
            raise ValueError(f"[tsz_stack] joint group {name!r} needs two or more distinct selections, got {members}")
        for s in members:
            if s is None or s not in sels:
                raise ValueError(f"[tsz_stack] joint group {name!r}: {s!r} is not a selection of selection.extra")
            if (None, s) not in pairs:
                raise ValueError(f"[tsz_stack] joint group {name!r}: [null, {s}] is not in selection.differences")
        out[str(name)] = members
    return out


def _as_list(path) -> List:
    """A selection or catalogue entry as a list (a union's entries are lists, one per member)."""
    return list(path) if isinstance(path, (list, tuple)) else [path]


def resolve(cfg: Dict) -> Dict:
    """Resolve every input and output path of a stack config (no file is read).

    Args:
        cfg: The parsed YAML (see configs/tsz/stack_pilot_LRG_z1.yaml).

    Returns:
        Dict with the tag and selection lists and, per (cat_name, positions), the input paths per
        map, the catalogue path and the selection files; the output paths per (cat_name,
        positions, selection, outlier label), per data-minus-random difference (cat_name, minuend,
        subtrahend, selection, label), per nested selection difference (cat_name, positions,
        reference selection, selection, label), and the point-source nulling outputs. For a union
        (data.unions): 'inputs' holds every member's paths, 'union_inputs' and 'union_catalogues'
        the paths per member, 'selection_files' a list (one per member) and 'catalogues' None. With
        selection.joint_groups only: 'joint_groups' {(cat_name, data, random, group, label): {'npz', 'csv' [],
        'selections'}}.
    """
    d, p = cfg['data'], cfg['paths']
    tags = [m['tag'] for m in cfg['maps']]
    common = dict(tsz_root=p['tsz_root'], filterType=d['filterType'], mask_tag=d['mask_tag'],
                  field=d['field'], filter_cut=d['filter_cut'], stack_tag=cfg['stack_tag'])
    out_dir = _fmt(p['output_dir'], **common)
    labels = outlier_labels(cfg)
    sels = selection_names(cfg)
    sel_pairs = [tuple(x) for x in ((cfg.get('selection') or {}).get('differences') or [])]
    for a, b in sel_pairs:
        if a not in sels or b not in sels:
            raise ValueError(f"[tsz_stack] selection difference {(a, b)} uses a selection not in selection.extra")
    sel_pos = (cfg.get('selection') or {}).get('positions') or {}
    for s_ in sel_pos:
        if s_ not in sels:
            raise ValueError(f"[tsz_stack] selection.positions names {s_!r}, which is not in selection.extra")
    sels_at = {pos: [s_ for s_ in sels if s_ is None or s_ not in sel_pos or pos in sel_pos[s_]]
               for pos in d['positions']}
    res = {'tags': tags, 'out_dir': out_dir, 'outlier_labels': labels, 'selections': sels,
           'selections_at': sels_at, 'inputs': {}, 'catalogues': {}, 'selection_files': {}, 'outputs': {},
           'differences': {}, 'sel_differences': {}, 'dd_differences': {}, 'rc_differences': {}, 'nulling': {},
           'unions': union_members(cfg), 'union_inputs': {}, 'union_catalogues': {}}
    jgroups = joint_groups(cfg)
    if jgroups:   # the key exists only with selection.joint_groups (the resolved dict of other configs is unchanged)
        res['joint_groups'] = {}
    cat_templates = d.get('catalogue') or {}
    sel_tmpl = p.get('selection_template', SELECTION_TEMPLATE)
    for cat_name in d['cat_names']:
        for pos in d['positions']:
            key = (cat_name, pos)
            members = res['unions'].get(pos)
            if members is None:
                res['inputs'][key] = [_fmt(p['filtering_template'], map_tag=t, positions=pos,
                                           cat_name=cat_name, **common) for t in tags]
                tmpl = cat_templates.get(pos)
                res['catalogues'][key] = None if tmpl is None else _fmt(tmpl, cat_name=cat_name,
                                                                        positions=pos, **common)
            else:
                per = {mb: [_fmt(p['filtering_template'], map_tag=t, positions=mb, cat_name=cat_name, **common)
                            for t in tags] for mb in members}
                res['union_inputs'][key] = per
                res['inputs'][key] = [x for mb in members for x in per[mb]]
                res['union_catalogues'][key] = {mb: None if cat_templates.get(mb) is None else
                                                _fmt(cat_templates[mb], cat_name=cat_name, positions=mb, **common)
                                                for mb in members}
                res['catalogues'][key] = None
            for s in sels_at[pos]:
                if s is not None:
                    res['selection_files'][key + (s,)] = (
                        _fmt(sel_tmpl, positions=pos, cat_name=cat_name, sel_name=s, **common) if members is None
                        else [_fmt(sel_tmpl, positions=mb, cat_name=cat_name, sel_name=s, **common)
                              for mb in members])
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pos}{_sel_token(s)}_{lab}")
                    res['outputs'][key + (s, lab)] = {'npz': stem + '.npz',
                                                      'csv': [f"{stem}_{t}.csv" for t in tags]}
            for a, b in sel_pairs:
                if a not in sels_at[pos] or b not in sels_at[pos]:
                    continue
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pos}_{sel_label(b)}-minus-{sel_label(a)}_{lab}")
                    res['sel_differences'][key + (a, b, lab)] = {'npz': stem + '.npz',
                                                                 'csv': [f"{stem}_{t}.csv" for t in tags]}
        for pair in d.get('differences', []):
            both = [s_ for s_ in sels if s_ in sels_at[pair[0]] and s_ in sels_at[pair[1]]]
            for s in both:
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pair[0]}-minus-{pair[1]}{_sel_token(s)}_{lab}")
                    res['differences'][(cat_name, pair[0], pair[1], s, lab)] = {
                        'npz': stem + '.npz', 'csv': [f"{stem}_{t}.csv" for t in tags]}
            # double differences: (data - random) of selection b minus that of selection a
            for a, b in sel_pairs:
                if a not in both or b not in both:
                    continue
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pair[0]}-minus-{pair[1]}_"
                                                 f"{sel_label(b)}-minus-{sel_label(a)}_{lab}")
                    res['dd_differences'][(cat_name, pair[0], pair[1], a, b, lab)] = {
                        'npz': stem + '.npz', 'csv': [f"{stem}_{t}.csv" for t in tags]}
            # random-corrected nested pairs for a selection b that exists at the data end only (e.g.
            # stellar-mass bins): both vectors corrected by the random stack of the reference a
            for a, b in sel_pairs:
                if a not in both or b not in sels_at[pair[0]] or b in sels_at[pair[1]]:
                    continue
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pair[0]}-rc-{pair[1]}_"
                                                 f"{sel_label(b)}-minus-{sel_label(a)}_{lab}")
                    res['rc_differences'][(cat_name, pair[0], pair[1], a, b, lab)] = {
                        'npz': stem + '.npz', 'csv': [f"{stem}_{t}.csv" for t in tags]}
            # joint groups of random-corrected selections (selection.joint_groups; absent: nothing added)
            for g, members in jgroups.items():
                if None not in both or any(s not in sels_at[pair[0]] or s in sels_at[pair[1]] for s in members):
                    continue
                for lab in labels:
                    stem = os.path.join(out_dir, f"{cat_name}_{pair[0]}-rc-{pair[1]}_joint-{g}_{lab}")
                    res['joint_groups'][(cat_name, pair[0], pair[1], g, lab)] = {
                        'npz': stem + '.npz', 'csv': [], 'selections': list(members)}
    if jgroups:
        done = {k[3] for k in res['joint_groups']}
        lost = [g for g in jgroups if g not in done]
        if lost:
            raise ValueError(f"[tsz_stack] joint groups {lost}: no data.differences pair where the full sample is at both "
                             "ends and every member at the minuend only (random-corrected selections)")
    if cfg.get('nulling'):
        for group in ('outputs', 'differences', 'sel_differences', 'dd_differences'):
            for key, out in res[group].items():
                res['nulling'][(group,) + key] = out['npz'][:-4] + '_psnull.npz'
    return res


def outlier_labels(cfg: Dict) -> List[str]:
    """Output labels of the selection variants: 'none' and 'thumbstack-{multi_map}'."""
    sel = cfg.get('selection', {})
    labels = []
    for o in sel.get('outlier', ['none', 'thumbstack']):
        if o == 'none':
            labels.append('none')
        else:
            labels += [f"{o}-{mm}" for mm in sel.get('multi_map', ['per_map'])]
    return labels


def _parse_label(label: str) -> Tuple[str, str]:
    return ('none', 'per_map') if label == 'none' else tuple(label.split('-', 1))


##################################################################################
# Output

def output_root(cfg: Dict) -> str:
    """The directory every output must lie strictly inside (config key output.root).

    Raises:
        ValueError: If the key is missing.
    """
    root = (cfg.get('output') or {}).get('root')
    if not root:
        raise ValueError("[tsz_stack] the config needs output.root: writes are refused outside it")
    return os.path.expandvars(root)


def check_outputs(res: Dict, root: str) -> None:
    """Check every output path of resolve() against root before anything is written."""
    for group in ('outputs', 'differences', 'sel_differences', 'dd_differences', 'rc_differences', 'joint_groups'):
        for out in res.get(group, {}).values():
            for path in [out['npz']] + out['csv']:
                check_inside(path, root)
    for path in res.get('nulling', {}).values():
        check_inside(path, root)


def save_npz_atomic(path: str, root: str, **arrays) -> None:
    """Write an .npz to a temporary file in the same directory, then os.replace it.

    Raises:
        ValueError: If path is not strictly inside root (nothing is written).
    """
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path[:-4] + f".tmp{os.getpid()}.npz"
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


def save_text_atomic(path: str, root: str, text: str) -> None:
    """Write a text file to a temporary path in the same directory, then os.replace it.

    Raises:
        ValueError: If path is not strictly inside root (nothing is written).
    """
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + f".tmp{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def profile_csv(radii: np.ndarray, mean: np.ndarray, err_boot: np.ndarray,
                err_jk: Optional[np.ndarray], snr: np.ndarray) -> str:
    """CSV text of one map's profile."""
    cols = ['RApArcmin', 'mean', 'err_boot'] + (['err_jk'] if err_jk is not None else []) + ['snr_boot']
    rows = [','.join(cols)]
    for i in range(len(radii)):
        vals = [radii[i], mean[i], err_boot[i]] + ([err_jk[i]] if err_jk is not None else []) + [snr[i]]
        rows.append(','.join(f"{v:.10e}" for v in vals))
    return '\n'.join(rows) + '\n'


def _git_commit() -> str:
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        return subprocess.check_output(['git', '-C', here, 'rev-parse', 'HEAD'],
                                       stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return 'unknown'


def _sig_arrays(profile, cov, n_samples, nrap, suffix):
    """Per-map significance arrays named {quantity}_{suffix}."""
    sig = []
    for k in range(len(profile)):
        sl = slice(k * nrap, (k + 1) * nrap)
        sig.append(significance(profile[k], cov[sl, sl], n_samples))
    out = {f"{q}_{suffix}": np.array([s[q] for s in sig])
           for q in ('chi2', 'pte', 'snr_bin', 'snr_total', 'snr_excess')}
    out[f"hartlap_{suffix}"] = sig[0]['hartlap']
    return out


def _error_arrays(profile, cov_b, cov_j, n_boot, n_patch, nrap):
    """Covariances, significances and the per-bin jackknife / bootstrap error ratio."""
    arr = {'profile': profile, 'cov_boot': cov_b}
    arr.update(_sig_arrays(profile, cov_b, n_boot, nrap, 'boot'))
    if cov_j is not None:
        arr['cov_jk'] = cov_j
        arr.update(_sig_arrays(profile, cov_j, n_patch, nrap, 'jk'))
        arr['err_ratio_jk_boot'] = np.sqrt(np.diag(cov_j) / np.diag(cov_b)).reshape(profile.shape)
    return arr


def hole_outputs(m: Dict) -> Tuple[Dict, Dict]:
    """The arrays and meta keys of the central-hole v2 filter written with every output ({} for any
    other filter): r_hole_arcmin, hole_edge_index and valid_bins (of the full grid)."""
    if m.get('r_hole_arcmin') is None:
        return {}, {}
    if m.get('hole_lensing_edge_index') is not None:   # the central-hole CAP: every bin valid
        return ({'r_hole_arcmin': np.float64(m['r_hole_arcmin']),
                 'hole_lensing_edge_index': np.int64(m['hole_lensing_edge_index'])},
                {'r_hole_arcmin': float(m['r_hole_arcmin']),
                 'hole_lensing_edge_index': int(m['hole_lensing_edge_index'])})
    arrays = {'r_hole_arcmin': np.float64(m['r_hole_arcmin']), 'hole_edge_index': np.int64(m['hole_edge_index']),
              'valid_bins': np.asarray(m['valid_bins'], dtype=bool)}
    meta = {'r_hole_arcmin': float(m['r_hole_arcmin']), 'hole_edge_index': int(m['hole_edge_index']),
            'valid_bins': [bool(v) for v in m['valid_bins']]}
    return arrays, meta


def _write_result(paths, arrays, radii, tags, meta, root, hole=None):
    if hole and hole[0]:   # the central-hole v2 filter: its radius and valid bins with every output
        arrays, meta = dict(arrays, **hole[0]), dict(meta, **hole[1])
    nrap = len(radii)
    for k, t in enumerate(tags):
        sl = slice(k * nrap, (k + 1) * nrap)
        err_b = np.sqrt(np.diag(arrays['cov_boot'])[sl])
        err_j = np.sqrt(np.diag(arrays['cov_jk'])[sl]) if 'cov_jk' in arrays else None
        save_text_atomic(paths['csv'][k], root, profile_csv(radii, arrays['profile'][k], err_b, err_j,
                                                            arrays['snr_bin_boot'][k]))
    save_npz_atomic(paths['npz'], root, meta=np.array(json.dumps(meta)), **arrays)


##################################################################################
# Joint groups of random-corrected selections (selection.joint_groups)

def joint_group_arrays(members: Sequence[str], data: Dict[str, Tuple], full: Tuple, random: Tuple) -> Dict:
    """The joint arrays of a group of random-corrected selections (module docstring, "Joint groups").

    Args:
        members: The S selections, in group order.
        data: {selection: (profile (K, n), bootstrap samples (B, K, n), jackknife samples (P_fit, K, n) over
            every fitted patch, non-empty patches (P_fit,) bool)} at the data positions.
        full: The same tuple for the full sample at the data positions.
        random: The same tuple for the full sample at the random positions (the common random term).

    Returns:
        Arrays: profile (S, K, n) = d_s - r, profile_data, jk_samples (P, S, K, n) over the patches non-empty in
        the full sample, any member or the random set (jk_nonempty, jk_patch_ids), cov_jk and cov_boot over the
        flattened (S, K, n) vector, the random term's profile, samples and covariances, the full sample's
        random-corrected profile, samples, bootstrap covariance and its bootstrap cross-covariance with the
        members.

    Raises:
        ValueError: If a member's own non-empty patches (full | member | random, as rc_differences) differ from
            the group's: its per-selection jackknife would then be over other patches.
    """
    pr, br, jr, ner = random
    pf, bf, jf, nef = full
    ne = nef | ner
    for s in members:
        ne = ne | data[s][3]
    for s in members:
        if not np.array_equal(nef | data[s][3] | ner, ne):
            raise ValueError(f"[tsz_stack] joint group: the non-empty jackknife patches of {s} differ from the group's "
                             "(a patch empty in the full sample and the randoms but not in another member)")
    S = len(members)
    prof_d = np.stack([data[s][0] for s in members])
    jk = np.stack([data[s][2][ne] - jr[ne] for s in members], axis=1)     # (d_s - r) per patch, as rc_differences
    boot_d = np.stack([data[s][1] for s in members], axis=1)                # (B, S, K, n): shared resamples
    Cr = sample_covariance(br)
    cov_d = sample_covariance(np.concatenate([boot_d.reshape(len(boot_d), -1), bf.reshape(len(bf), -1)], axis=1))
    p = boot_d[0].size
    jk_full = (jf - jr)[ne]
    return {'profile': prof_d - pr[None], 'profile_data': prof_d, 'jk_samples': jk,
            'cov_jk': jackknife_covariance(jk), 'cov_boot': cov_d[:p, :p] + np.kron(np.ones((S, S)), Cr),
            'jk_nonempty': ne, 'jk_patch_ids': np.flatnonzero(ne),
            'random_profile': pr, 'random_jk_samples': jr[ne], 'random_cov_jk': jackknife_covariance(jr[ne]),
            'random_cov_boot': Cr, 'full_profile': pf - pr, 'full_profile_data': pf, 'full_jk_samples': jk_full,
            'full_cov_boot': sample_covariance(bf) + Cr,
            'full_cov_boot_cross': cov_d[:p, p:] + np.kron(np.ones((S, 1)), Cr)}


def _block_dev(a: np.ndarray, ref: np.ndarray, var_rows: Optional[np.ndarray] = None,
               var_cols: Optional[np.ndarray] = None) -> float:
    """max over entries of |a - ref| / sqrt(var_row var_col): each entry scaled by its own two variances (the
    diagonal of ref for a covariance; for a cross-covariance block the diagonals of the two blocks it couples), so
    the y-map entries (variances ~1e-13) are tested as tightly as the micro-K ones (~1e-2). inf if the shapes
    differ."""
    if a.shape != ref.shape:
        return np.inf
    vr = np.abs(np.diag(ref)) if var_rows is None else np.abs(np.asarray(var_rows))
    vc = vr if var_cols is None else np.abs(np.asarray(var_cols))
    scale = np.sqrt(np.outer(vr, vc))
    scale[scale == 0] = 1.
    return float(np.max(np.abs(a - ref) / scale))


def check_joint_group(arr: Dict, members: Sequence[str], rc_files: Dict[str, str], diff_file: Optional[str],
                      rtol: float = JOINT_RTOL, boot_files: Optional[Dict] = None) -> Dict:
    """Check a joint group against the per-selection files of the same run (enforced by run()).

    Every covariance entry is compared relative to the square root of its own two variances (_block_dev).
    Group: cov_jk equals the jackknife covariance of jk_samples (every block, the cross-selection ones included).
    Per member s (its rc_differences file): profile_b and profile_a equal the group's profile[s] and full_profile
    exactly; cov_jk_joint (full and s, with their cross block) equals the jackknife covariance of the group's samples
    of (full, s), and its s block the group's cov_jk block; cov_boot_joint's blocks equal cov_boot[s, s],
    full_cov_boot and the cross block full_cov_boot_cross[s]; its n_patch equals the group's. The full sample's
    data-minus-random file (diff_file, if given): profile exactly, cov_boot and cov_jk. With boot_files ({'members':
    {s: the data-positions output of s}, 'random': the random-positions output of the full sample}, files with
    boot_samples): the whole cov_boot, cross-selection blocks included, against the covariance of those files'
    bootstrap samples plus the random covariance in every block.

    Returns:
        {'max_dev': largest scaled deviation, 'per_selection': {s: deviations}, 'group': deviations, 'files': [...]}.

    Raises:
        ValueError: On any mismatch.
    """
    K, n = arr['profile'].shape[1:]
    q = K * n
    S = len(members)
    P = len(arr['jk_patch_ids'])
    rec, worst, bad = {}, 0., []
    grp = {'cov_jk_self': _block_dev(arr['cov_jk'], jackknife_covariance(arr['jk_samples']))}
    files = []
    if boot_files:
        bs = []
        for s in members:
            with np.load(boot_files['members'][s], allow_pickle=False) as f:
                bs.append(f['boot_samples'] if 'boot_samples' in f.files else None)
        with np.load(boot_files['random'], allow_pickle=False) as f:
            br = f['boot_samples'] if 'boot_samples' in f.files else None
        if br is not None and all(b is not None for b in bs):
            ref = sample_covariance(np.stack(bs, axis=1)) + np.kron(np.ones((S, S)), sample_covariance(br))
            grp['cov_boot_from_samples'] = _block_dev(arr['cov_boot'], ref)
            files += [boot_files['members'][s] for s in members] + [boot_files['random']]
    worst = max(grp.values())
    if not all(v <= rtol for v in grp.values()):
        bad.append(f"group covariances: deviations {grp}")
    for j, s in enumerate(members):
        sl = slice(j * q, (j + 1) * q)
        with np.load(rc_files[s], allow_pickle=False) as f:
            meta = json.loads(str(f['meta']))
            ok_prof = np.array_equal(f['profile_b'], arr['profile'][j]) and np.array_equal(f['profile_a'], arr['full_profile'])
            cj = jackknife_covariance(np.concatenate([arr['full_jk_samples'], arr['jk_samples'][:, j]], axis=1))
            cb, cjj = f['cov_boot_joint'], f['cov_jk_joint']
            dev = {'cov_jk_joint': _block_dev(cj, cjj),
                   'cov_jk_block': _block_dev(arr['cov_jk'][sl, sl], cjj[q:, q:]),
                   'cov_boot_block': _block_dev(arr['cov_boot'][sl, sl], cb[q:, q:]),
                   'cov_boot_full': _block_dev(arr['full_cov_boot'], cb[:q, :q]),
                   'cov_boot_cross': _block_dev(arr['full_cov_boot_cross'][sl], cb[q:, :q],
                                                np.diag(cb)[q:], np.diag(cb)[:q])}
            n_ok = meta.get('n_patch') == P
        rec[s] = dict(dev, profiles_identical=bool(ok_prof), n_patch_file=meta.get('n_patch'))
        worst = max([worst] + list(dev.values()))
        if not ok_prof or not n_ok or not all(v <= rtol for v in dev.values()):
            bad.append(f"{s} ({rc_files[s]}): profiles identical {ok_prof}, n_patch {meta.get('n_patch')} vs {P}, "
                       f"deviations {dev}")
    files += [rc_files[s] for s in members]
    if diff_file is not None:
        with np.load(diff_file, allow_pickle=False) as f:
            meta = json.loads(str(f['meta']))
            dev = {'cov_boot': _block_dev(arr['full_cov_boot'], f['cov_boot']),
                   'cov_jk': _block_dev(jackknife_covariance(arr['full_jk_samples']), f['cov_jk'])
                   if 'cov_jk' in f.files else np.inf}
            ok_prof = np.array_equal(f['profile'], arr['full_profile'])
        rec['all'] = dict(dev, profiles_identical=bool(ok_prof), n_patch_file=meta.get('n_patch'))
        worst = max([worst] + list(dev.values()))
        files.append(diff_file)
        if not ok_prof or meta.get('n_patch') != P or not all(v <= rtol for v in dev.values()):
            bad.append(f"full sample ({diff_file}): profile identical {ok_prof}, n_patch {meta.get('n_patch')} vs {P}, "
                       f"deviations {dev}")
    if bad:
        raise ValueError("[tsz_stack] the joint group does not reproduce the per-selection files of this run: "
                         + '; '.join(bad))
    return {'max_dev': worst, 'rtol': rtol, 'scaling': 'each entry by sqrt(var_row var_col)', 'group': grp,
            'per_selection': rec, 'files': files}


##################################################################################
# Driver

def run(cfg: Dict, nproc: Optional[int] = None, dry_run: bool = False) -> Dict:
    """Stack every (catalogue, positions, selection, outlier label) of a config and write the outputs.

    Every output path is checked against output.root before anything is written. A positions
    entry whose inputs (filtering or selection files) are missing is reported and skipped, with
    every difference that needs it; the others are still written, and the missing keys are
    returned in res['missing'].

    Selections (selection.extra) are stacked jointly: one bootstrap and one jackknife over the
    objects kept by any selection and map (the parent sample when the full sample is listed), so
    nested differences (selection.differences) get their covariance from the joint resampling.
    Without selection.extra the run, its arrays and its file names are those of the code before
    selections were added.

    Args:
        cfg: Parsed stack config.
        nproc: Bootstrap workers; overrides errors.nproc.
        dry_run: Print every input and output path and return without reading anything.

    Returns:
        The resolved paths (resolve), plus 'missing': list of (cat_name, positions) skipped.
    """
    res = resolve(cfg)
    root = output_root(cfg)
    check_outputs(res, root)
    res['missing'] = []
    if dry_run:
        print(f"[tsz_stack] stack_tag {cfg['stack_tag']}, maps {res['tags']}, selections "
              f"{[sel_label(s) for s in res['selections']]}, output root {root}")
        for key, paths in res['inputs'].items():
            print(f"[tsz_stack] inputs {key[0]} / {key[1]}"
                  + (f" (union of {' + '.join(res['unions'][key[1]])}):" if key in res['union_inputs'] else ':'))
            for path in paths:
                print(f"    {path}{'' if os.path.exists(path) else '   (missing)'}")
            print(f"    catalogue: {res['union_catalogues'][key] if key in res['union_inputs'] else res['catalogues'][key]}")
            for s in res['selections_at'][key[1]]:
                if s is not None:
                    for path in _as_list(res['selection_files'][key + (s,)]):
                        print(f"    selection {s}: {path}{'' if os.path.exists(path) else '   (missing)'}")
        for group in ('outputs', 'differences', 'sel_differences', 'dd_differences', 'rc_differences'):
            for key, out in res[group].items():
                print(f"[tsz_stack] {group} {' / '.join(sel_label(k) if k is None else str(k) for k in key)}:")
                for path in [out['npz']] + out['csv']:
                    print(f"    {path}")
                nkey = (group,) + key
                if nkey in res['nulling']:
                    print(f"    {res['nulling'][nkey]}")
        for key, out in res.get('joint_groups', {}).items():
            print(f"[tsz_stack] joint_groups {' / '.join(str(k) for k in key)} ({', '.join(out['selections'])}):\n"
                  f"    {out['npz']}")
        return res

    d, sel, err = cfg['data'], cfg.get('selection', {}), cfg.get('errors', {})
    filterType = d['filterType']
    if (is_hole_filter(filterType) or is_cap_hole_filter(filterType)) and cfg.get('nulling'):
        raise ValueError(f"[tsz_stack] point-source nulling is not available for the central-hole filters "
                         f"({filterType}): the configured responses are those of the filters without a hole, "
                         "and the hole leaves only the beam's tail beyond r_h; remove the nulling section")
    nproc = int(nproc if nproc is not None else err.get('nproc', 1))
    n_boot, seed, batch = int(err['n_boot']), int(err['seed']), int(err.get('boot_batch', 8))
    jk_cfg = err.get('jackknife') or {}
    do_jk = bool(jk_cfg.get('enabled', False))
    n_patch = int(jk_cfg.get('n_patch', 0)) if do_jk else None
    if res.get('joint_groups') and not (do_jk and jk_cfg.get('method', 'kmeans') == 'kmeans'):
        raise ValueError("[tsz_stack] selection.joint_groups needs errors.jackknife enabled with k-means patches")
    cat_cols = d.get('catalogue_columns', CATALOGUE_COLUMNS)
    drop_nonfinite = bool(sel.get('drop_nonfinite', True))
    tags, metas_maps = res['tags'], cfg['maps']
    K = len(tags)
    null_cfg = cfg.get('nulling') or {}
    responses = None
    if null_cfg:
        for mm in cfg['maps']:
            sp, lab_r = response_spec(cfg, mm)
            w = response_warning(mm['tag'], sp, cfg['paths']['tsz_root'])
            print(f"[tsz_stack] nulling response of {mm['tag']}: {lab_r}" + (f"\n[tsz_stack] warning: {w}" if w else ''))
    commit = _git_commit()
    jk_samples, profiles, centres, nested = {}, {}, {}, {}
    group_aux = {}   # counts and map keys per stacked set, for the joint groups only
    radii = edges = None
    hole = None   # (arrays, meta) of the central-hole v2 filter, the same for every positions entry

    def write_nulling(nkey, profile, cov_b, cov_j):
        nonlocal responses
        if nkey not in res['nulling']:
            return
        if responses is None:
            responses = map_responses(cfg, radii, edges)
        covs = {'boot': cov_b} if cov_j is None else {'boot': cov_b, 'jk': cov_j}
        arr = nulling_arrays(profile, covs, {'boot': n_boot, 'jk': n_patch}, responses,
                             int(null_cfg.get('ref_bin', -1)), null_cfg.get('weight_cov', 'jk'))
        labels = [response_spec(cfg, mm) for mm in metas_maps]
        warnings = [response_warning(mm['tag'], sp, cfg['paths']['tsz_root']) for mm, (sp, _) in zip(metas_maps, labels)]
        meta = {'stack_tag': cfg['stack_tag'], 'key': [str(k) for k in nkey], 'nulling': null_cfg,
                'map_tags': tags, 'response_used': {mm['tag']: lab for mm, (_, lab) in zip(metas_maps, labels)},
                'response_warnings': [w for w in warnings if w], 'git_commit': commit,
                'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        save_npz_atomic(res['nulling'][nkey], root, meta=np.array(json.dumps(meta)),
                        map_tags=np.array(tags), RApArcmin=radii, **arr)

    for cat_name in d['cat_names']:
        for pos in d['positions']:
            key = (cat_name, pos)
            sels = res['selections_at'][pos]
            absent = [p for p in res['inputs'][key] if not os.path.exists(p)]
            absent += [p_ for s in sels if s is not None for p_ in _as_list(res['selection_files'][key + (s,)])
                       if not os.path.exists(p_)]
            if absent:
                print(f"[tsz_stack] error: {len(absent)} inputs missing for {cat_name}/{pos}, "
                      f"skipped (and its differences): {absent}")
                res['missing'].append(key)
                continue
            t0 = time.time()
            union = key in res['union_inputs']
            m = load_union(res['union_inputs'][key], metas_maps, filterType) if union else \
                load_maps(res['inputs'][key], metas_maps, filterType)
            n_nonfinite = [int(np.sum(~np.isfinite(fm).all(axis=1))) for fm in m['filtmap']]
            if hole is not None and (hole[1] != hole_outputs(m)[1] or not np.array_equal(m['RApArcmin'], radii)):
                raise ValueError(f"[tsz_stack] hole radius or valid bins of {key} differ from those of the "
                                 "earlier positions")
            radii, nrap = m['RApArcmin'], len(m['RApArcmin'])
            edges = m['RApEdgesArcmin']
            hole = hole_outputs(m) if (is_hole_filter(filterType) or is_cap_hole_filter(filterType)) else None
            need_cat = do_jk or sel.get('mvir_range') is not None or sel.get('z_range') is not None
            if union:   # every member's catalogue (config template, else its filtering's), concatenated
                cat_path = [res['union_catalogues'][key][mb] or m['member_metas'][mb][0].get('catalogue_file')
                            for mb in m['members']]
                cat = None
                if need_cat and all(cat_path):
                    for cp, mb in zip(cat_path, m['members']):
                        check_catalogue_identity(cp, m['member_metas'][mb][0], f"union member {mb}")
                    parts = [read_catalogue(cp, cat_cols) for cp in cat_path]
                    for cp, part, n_mb in zip(cat_path, parts, m['member_n']):
                        if len(part['ra']) != n_mb:
                            raise ValueError(f"[tsz_stack] {len(part['ra'])} rows in {cp}, {n_mb} in the filtering")
                    cat = {k: np.concatenate([part[k] for part in parts]) for k in parts[0]}
            else:
                cat_path = res['catalogues'][key] or m['metas'][0].get('catalogue_file')
                cat = None
                if cat_path is not None and need_cat:
                    cat = read_catalogue(cat_path, cat_cols)
                    if len(cat['ra']) != m['N']:
                        raise ValueError(f"[tsz_stack] {len(cat['ra'])} rows in {cat_path}, "
                                         f"{m['N']} in the filtering")
            if do_jk and cat is None:
                raise ValueError(f"[tsz_stack] the jackknife needs a catalogue for {key}")
            cuts = {}
            if cat is not None:
                cuts = dict(mvir=cat['mvir'] if 'mvir' in cat else None, mvir_range=sel.get('mvir_range'),
                            z=cat['z'] if 'z' in cat else None, z_range=sel.get('z_range'))
            keeps, sel_metas = {}, {}
            for s in sels:
                if s is None:
                    continue
                if union:   # each member's file checked against that member's filtering, then concatenated
                    got = [load_selection(sp, n_mb, m['member_metas'][mb][0]) for sp, n_mb, mb in
                           zip(res['selection_files'][key + (s,)], m['member_n'], m['members'])]
                    keeps[s] = np.concatenate([g[0] for g in got])
                    sel_metas[s] = {mb: g[1] for mb, g in zip(m['members'], got)}
                else:
                    keeps[s], sel_metas[s] = load_selection(res['selection_files'][key + (s,)], m['N'],
                                                            m['metas'][0])
            print(f"[tsz_stack] {cat_name}/{pos}: N = {m['N']}, K = {K} maps, selections "
                  f"{[(sel_label(s), int(keeps[s].sum()) if s else m['N']) for s in sels]}, "
                  f"loaded in {time.time() - t0:.1f} s")
            for lab in res['outlier_labels']:
                outlier, multi = _parse_label(lab)
                mask_list = [map_masks(m['ps'], m['filtmap'], outlier, multi, drop_nonfinite=drop_nonfinite,
                                       keep=keeps.get(s), **cuts) for s in sels]
                masks = mask_list[0] if len(sels) == 1 else np.stack(mask_list)
                X, W, idx = masked_values(m['filtmap'], masks)
                profile_all = ratio_means(X.sum(axis=0), W.sum(axis=0), nrap)
                t1 = time.time()
                boot = bootstrap(X, W, n_boot, seed, nproc=nproc, batch=batch)
                t_boot = time.time() - t1
                jk = None
                if do_jk:
                    ra, dec = cat['ra'][idx], cat['dec'][idx]
                    if jk_cfg.get('method', 'kmeans') == 'healpix':
                        if pos != d['positions'][0]:
                            raise ValueError("[tsz_stack] healpix patches cannot be matched across "
                                             "positions; use method kmeans")
                        lab_p = healpix_patches(ra, dec, int(jk_cfg['nside']))
                        n_patch = int(lab_p.max()) + 1
                    else:
                        ckey = (cat_name, lab)
                        lab_p, centres[ckey] = kmeans_patches(
                            ra, dec, n_patch, seed=int(jk_cfg.get('seed', 0)),
                            n_iter=int(jk_cfg.get('n_iter', 50)),
                            n_sample=int(jk_cfg.get('n_sample', 200000)),
                            centres=centres.get(ckey))
                    jk = jackknife(X, W, lab_p, n_patch)
                    patch_counts = sparse.csr_matrix((np.ones(len(lab_p)), (lab_p, np.arange(len(lab_p)))),
                                                     shape=(n_patch, len(lab_p))) @ W   # (n_patch, S K)

                def nonempty(*slices):
                    """Patches with objects in any of the given selection blocks. A patch empty in all of
                    them leaves every leave-one-out sample unchanged: it is not a jackknife sample and is
                    left out (for disjoint selections a patch with objects in one of them counts)."""
                    ok = np.zeros(n_patch, bool)
                    for sl_ in slices:
                        ok |= np.asarray(patch_counts[:, sl_].sum(axis=1)).ravel() > 0
                    return ok

                counts_all = W.sum(axis=0)
                for j, s in enumerate(sels):
                    sl = slice(j * K, (j + 1) * K)
                    profile, b = profile_all[sl], boot[:, sl]
                    jj, n_used, n_empty = None, n_patch, 0
                    skey = key + (s, lab)
                    if jk is not None:
                        ne = nonempty(sl)
                        n_used, n_empty = int(ne.sum()), int((~ne).sum())
                        jj = jk[:, sl] if n_empty == 0 else jk[ne, sl]
                        if n_empty:
                            print(f"[tsz_stack] {cat_name}/{pos}/{sel_label(s)}/{lab}: {n_empty} of {n_patch} "
                                  f"jackknife patches are empty and left out (n = {n_used})")
                        jk_samples[skey] = (jk[:, sl], ne)
                    cov_b = sample_covariance(b)
                    cov_j = None if jj is None else jackknife_covariance(jj)
                    arrays = _error_arrays(profile, cov_b, cov_j, n_boot, n_used, nrap)
                    arrays.update(counts=counts_all[sl], n_union=len(idx), RApArcmin=radii,
                                  filterType=np.array(filterType), map_tags=np.array(tags),
                                  map_units=np.array([x['map_unit'] for x in m['metas']]),
                                  map_routes=np.array([mm.get('route', '') for mm in metas_maps]),
                                  map_bands=np.array([mm.get('band', '') for mm in metas_maps]))
                    if edges is not None:
                        arrays['RApEdgesArcmin'] = edges
                    if err.get('save_samples', True):
                        arrays['boot_samples'] = b
                    profiles[skey] = (profile, b)
                    if 'joint_groups' in res:
                        group_aux[skey] = {'counts': counts_all[sl], 'n_union': len(idx),
                                           'map_units': [x['map_unit'] for x in m['metas']]}
                    meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'positions': pos,
                            'filterType': filterType, 'map_units': [x['map_unit'] for x in m['metas']],
                            'outlier': outlier, 'multi_map': multi, 'n_boot': n_boot, 'seed': seed,
                            'boot_batch': batch, 'nproc': nproc, 'jackknife': jk_cfg if do_jk else None,
                            'n_patch': n_used, 'jk_n_patch_fitted': n_patch, 'jk_n_patch_empty': n_empty,
                            'inputs': res['inputs'][key], 'catalogue': cat_path,
                            'cuts_applied': {k: v is not None for k, v in cuts.items()},
                            'drop_nonfinite': drop_nonfinite, 'n_nonfinite_rows': n_nonfinite,
                            'sel_name': s, 'selections_stacked_jointly': [sel_label(x) for x in sels],
                            'selection_meta': sel_metas.get(s),
                            'selection_file': res['selection_files'].get(key + (s,)),
                            'maps': metas_maps, 'input_meta': m['metas'], 'git_commit': commit,
                            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z',
                            'bootstrap_seconds': t_boot, 'config': cfg}
                    if union:
                        meta['union'] = {'members': m['members'], 'member_rows': m['member_n'],
                                         'member_input_meta': m['member_metas']}
                    _write_result(res['outputs'][skey], arrays, radii, tags, meta, root, hole)
                    write_nulling(('outputs',) + skey, profile, cov_b, cov_j)
                    print(f"[tsz_stack] {cat_name}/{pos}/{sel_label(s)}/{lab}: counts "
                          f"{counts_all[sl].astype(int).tolist()}, bootstrap {n_boot} x {X.shape} in "
                          f"{t_boot:.1f} s with {nproc} processes; "
                          f"snr_total {np.round(arrays['snr_total_boot'], 2).tolist()}")
                # nested selections: joint resampling over the parent sample
                for (c_, p_, a, bsel, l_), out in res['sel_differences'].items():
                    if (c_, p_, l_) != (cat_name, pos, lab):
                        continue
                    ia, ib = sels.index(a), sels.index(bsel)
                    sa, sb = slice(ia * K, (ia + 1) * K), slice(ib * K, (ib + 1) * K)
                    diff = profile_all[sb] - profile_all[sa]
                    joint_b = np.concatenate([boot[:, sa], boot[:, sb]], axis=1)
                    cov_b = sample_covariance(boot[:, sb] - boot[:, sa])
                    cov_j = cov_jj = None
                    n_used = n_empty = None
                    if jk is not None:
                        ne = nonempty(sa, sb)
                        n_used, n_empty = int(ne.sum()), int((~ne).sum())
                        cov_j = jackknife_covariance(jk[ne][:, sb] - jk[ne][:, sa])
                        cov_jj = jackknife_covariance(np.concatenate([jk[ne][:, sa], jk[ne][:, sb]], axis=1))
                    arrays = _error_arrays(diff, cov_b, cov_j, n_boot, n_used, nrap)
                    arrays.update(profile_a=profile_all[sa], profile_b=profile_all[sb],
                                  counts_a=counts_all[sa], counts_b=counts_all[sb],
                                  cov_boot_joint=sample_covariance(joint_b), RApArcmin=radii,
                                  map_tags=np.array(tags), filterType=np.array(filterType),
                                  map_units=np.array([x['map_unit'] for x in m['metas']]),
                                  map_bands=np.array([mm.get('band', '') for mm in metas_maps]))
                    if cov_jj is not None:
                        arrays['cov_jk_joint'] = cov_jj
                    nested[(c_, p_, a, bsel, l_)] = {'diff': diff, 'cov_b': cov_b,
                                                     'cov_bj': arrays['cov_boot_joint']}
                    meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'positions': pos,
                            'sel_a': a, 'sel_b': bsel, 'outlier_label': lab, 'filterType': filterType,
                            'n_boot': n_boot, 'n_patch': n_used, 'jk_n_patch_empty': n_empty,
                            'covariance': 'profile = b - a; joint bootstrap and jackknife over the objects '
                                          'kept by any stacked selection (the parent sample), so the '
                                          'nested samples covary as they should; *_joint is the '
                                          'covariance of (a, b) stacked',
                            'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
                    _write_result(out, arrays, radii, tags, meta, root, hole)
                    write_nulling(('sel_differences', c_, p_, a, bsel, l_), diff, cov_b, cov_j)
                    print(f"[tsz_stack] {cat_name}/{pos} {sel_label(bsel)} - {sel_label(a)} / {lab}: chi2 boot "
                          f"{np.round(arrays['chi2_boot'], 2).tolist()}"
                          + (f", jk {np.round(arrays['chi2_jk'], 2).tolist()}" if 'chi2_jk' in arrays else ''))

    for (cat_name, pa, pb, s, lab), out in res['differences'].items():
        if (cat_name, pa) in res['missing'] or (cat_name, pb) in res['missing']:
            print(f"[tsz_stack] {cat_name} {pa} - {pb} / {sel_label(s)} / {lab}: not written (inputs missing)")
            continue
        (prof_a, boot_a), (prof_b, boot_b) = profiles[(cat_name, pa, s, lab)], profiles[(cat_name, pb, s, lab)]
        nrap = prof_a.shape[1]
        diff = prof_a - prof_b
        # bootstrap: independent catalogues, the covariances add (ignores the shared map noise)
        cov_b = sample_covariance(boot_a) + sample_covariance(boot_b)
        cov_j = None
        if do_jk and (cat_name, pa, s, lab) in jk_samples and jk_cfg.get('method', 'kmeans') == 'kmeans':
            # same patches (the first positions' k-means centres) for both: difference of samples.
            # The reference error for the null: both catalogues share the map's large-scale noise.
            (ja, nea), (jb, neb) = jk_samples[(cat_name, pa, s, lab)], jk_samples[(cat_name, pb, s, lab)]
            ne = nea | neb
            n_used = int(ne.sum())
            if not ne.all():
                print(f"[tsz_stack] {cat_name} {pa} - {pb} / {sel_label(s)} / {lab}: {int((~ne).sum())} empty "
                      f"jackknife patches left out (n = {n_used})")
            cov_j = jackknife_covariance(ja[ne] - jb[ne])
        else:
            n_used = n_patch
        arrays = _error_arrays(diff, cov_b, cov_j, n_boot, n_used, nrap)
        arrays.update(RApArcmin=radii, map_tags=np.array(tags), filterType=np.array(filterType))
        meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'minuend': pa, 'subtrahend': pb,
                'selection': lab, 'sel_name': s, 'filterType': filterType, 'n_boot': n_boot, 'n_patch': n_used,
                'covariance': {'boot': 'C_data + C_random (assumes independent catalogues)',
                               'jk': 'jackknife of the difference on shared patches; the reference '
                                     'for the null (both catalogues share the map noise)'},
                'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        _write_result(out, arrays, radii, tags, meta, root, hole)
        write_nulling(('differences', cat_name, pa, pb, s, lab), diff, cov_b, cov_j)
        print(f"[tsz_stack] {cat_name} {pa} - {pb} / {sel_label(s)} / {lab}: chi2 boot "
              f"{np.round(arrays['chi2_boot'], 2).tolist()}"
              + (f", jk {np.round(arrays['chi2_jk'], 2).tolist()}" if 'chi2_jk' in arrays else '')
              + f" for {nrap} dof")
    # double differences: (data - random) of selection b minus (data - random) of selection a
    for (cat_name, pa, pb, sa_, sb_, lab), out in res['dd_differences'].items():
        if (cat_name, pa) in res['missing'] or (cat_name, pb) in res['missing']:
            print(f"[tsz_stack] {cat_name} ({pa} - {pb}) {sel_label(sb_)} - {sel_label(sa_)} / {lab}: "
                  "not written (inputs missing)")
            continue
        na, nb = nested[(cat_name, pa, sa_, sb_, lab)], nested[(cat_name, pb, sa_, sb_, lab)]
        nrap = na['diff'].shape[1]
        dd = na['diff'] - nb['diff']
        prof = {(p_, s_): profiles[(cat_name, p_, s_, lab)][0] for p_ in (pa, pb) for s_ in (sa_, sb_)}
        # bootstrap: the data and random catalogues are independent, so their nested covariances add
        cov_b = na['cov_b'] + nb['cov_b']
        cov_bj = na['cov_bj'] + nb['cov_bj']
        cov_j = cov_jj = None
        n_used = n_empty = None
        if do_jk and (cat_name, pa, sa_, lab) in jk_samples:
            (jda, nda), (jdb, ndb) = jk_samples[(cat_name, pa, sa_, lab)], jk_samples[(cat_name, pa, sb_, lab)]
            (jra, nra), (jrb, nrb) = jk_samples[(cat_name, pb, sa_, lab)], jk_samples[(cat_name, pb, sb_, lab)]
            ne = nda | ndb | nra | nrb
            n_used, n_empty = int(ne.sum()), int((~ne).sum())
            xa, xb = (jda - jra)[ne], (jdb - jrb)[ne]
            cov_j = jackknife_covariance(xb - xa)
            cov_jj = jackknife_covariance(np.concatenate([xa, xb], axis=1))
        arrays = _error_arrays(dd, cov_b, cov_j, n_boot, n_used, nrap)
        arrays.update(profile_a=prof[(pa, sa_)] - prof[(pb, sa_)], profile_b=prof[(pa, sb_)] - prof[(pb, sb_)],
                      cov_boot_joint=cov_bj, RApArcmin=radii, map_tags=np.array(tags),
                      filterType=np.array(filterType))
        if cov_jj is not None:
            arrays['cov_jk_joint'] = cov_jj
        meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'minuend': pa, 'subtrahend': pb,
                'sel_a': sa_, 'sel_b': sb_, 'outlier_label': lab, 'filterType': filterType, 'n_boot': n_boot,
                'n_patch': n_used, 'jk_n_patch_empty': n_empty,
                'covariance': 'profile = (data - random)_b - (data - random)_a; profile_a/_b the two '
                              'data-minus-random profiles; bootstrap: sum of the nested data and random '
                              'covariances (independent catalogues); jackknife: from the four selections\' '
                              'leave-one-patch-out samples on shared patches (the reference)',
                'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        _write_result(out, arrays, radii, tags, meta, root, hole)
        write_nulling(('dd_differences', cat_name, pa, pb, sa_, sb_, lab), dd, cov_b, cov_j)
        print(f"[tsz_stack] {cat_name} ({pa} - {pb}) {sel_label(sb_)} - {sel_label(sa_)} / {lab}: chi2 jk "
              f"{np.round(arrays['chi2_jk'], 2).tolist() if 'chi2_jk' in arrays else None}")
    # random-corrected nested pairs (selection b at the data end only): (d_a - r_a, d_b - r_a)
    for (cat_name, pa, pb, sa_, sb_, lab), out in res['rc_differences'].items():
        if (cat_name, pa) in res['missing'] or (cat_name, pb) in res['missing']:
            print(f"[tsz_stack] {cat_name} {sel_label(sb_)} - {sel_label(sa_)} random-corrected / {lab}: "
                  "not written (inputs missing)")
            continue
        da, db = profiles[(cat_name, pa, sa_, lab)][0], profiles[(cat_name, pa, sb_, lab)][0]
        ra, rboot = profiles[(cat_name, pb, sa_, lab)]
        nrap = da.shape[1]
        nd = nested[(cat_name, pa, sa_, sb_, lab)]
        Cr = sample_covariance(rboot)
        cov_bj = nd['cov_bj'] + np.kron(np.ones((2, 2)), Cr)   # data and random catalogues independent
        cov_j = cov_jj = None
        n_used = n_empty = None
        if do_jk and (cat_name, pa, sa_, lab) in jk_samples:
            (jda, nda), (jdb, ndb) = jk_samples[(cat_name, pa, sa_, lab)], jk_samples[(cat_name, pa, sb_, lab)]
            jra, nra = jk_samples[(cat_name, pb, sa_, lab)]
            ne = nda | ndb | nra
            n_used, n_empty = int(ne.sum()), int((~ne).sum())
            xa, xb = (jda - jra)[ne], (jdb - jra)[ne]
            cov_j = jackknife_covariance(xb - xa)
            cov_jj = jackknife_covariance(np.concatenate([xa, xb], axis=1))
        arrays = _error_arrays(db - da, nd['cov_b'], cov_j, n_boot, n_used, nrap)
        arrays.update(profile_a=da - ra, profile_b=db - ra, cov_boot_joint=cov_bj, RApArcmin=radii,
                      map_tags=np.array(tags), filterType=np.array(filterType))
        if cov_jj is not None:
            arrays['cov_jk_joint'] = cov_jj
        meta = {'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'minuend': pa, 'subtrahend': pb,
                'sel_a': sa_, 'sel_b': sb_, 'outlier_label': lab, 'filterType': filterType, 'n_boot': n_boot,
                'n_patch': n_used, 'jk_n_patch_empty': n_empty,
                'covariance': 'profile_a = d_a - r_a, profile_b = d_b - r_a (b has no random counterpart: the '
                              'reference selection\'s random stack corrects both); profile = d_b - d_a. '
                              'Jackknife: joint leave-one-patch-out samples of the three stacks (the reference); '
                              'bootstrap: nested data covariance plus the random covariance in every block',
                'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        _write_result(out, arrays, radii, tags, meta, root, hole)
    # joint groups of random-corrected selections (selection.joint_groups), checked against the files above
    for (cat_name, pa, pb, g, lab), out in res.get('joint_groups', {}).items():
        if (cat_name, pa) in res['missing'] or (cat_name, pb) in res['missing']:
            print(f"[tsz_stack] {cat_name} joint group {g} / {lab}: not written (inputs missing)")
            continue
        members = out['selections']
        tup = lambda k: profiles[k] + jk_samples[k]   # (profile, boot, jk over the fitted patches, non-empty)
        arr = joint_group_arrays(members, {s: tup((cat_name, pa, s, lab)) for s in members},
                                 tup((cat_name, pa, None, lab)), tup((cat_name, pb, None, lab)))
        rc_files = {s: res['rc_differences'][(cat_name, pa, pb, None, s, lab)]['npz'] for s in members}
        dkey = (cat_name, pa, pb, None, lab)
        boot_files = {'members': {s: res['outputs'][(cat_name, pa, s, lab)]['npz'] for s in members},
                      'random': res['outputs'][(cat_name, pb, None, lab)]['npz']}
        chk = check_joint_group(arr, members, rc_files, res['differences'][dkey]['npz'] if dkey in res['differences']
                                else None, boot_files=boot_files)
        aux_d, aux_r = group_aux[(cat_name, pa, None, lab)], group_aux[(cat_name, pb, None, lab)]
        hole_arr, hole_meta = hole if hole else ({}, {})
        arr.pop('jk_nonempty')
        arrays = dict(arr, selections=np.array(members), counts=np.stack([group_aux[(cat_name, pa, s, lab)]['counts']
                                                                          for s in members]),
                      full_counts=aux_d['counts'], random_counts=aux_r['counts'], n_union_data=np.int64(aux_d['n_union']),
                      n_union_random=np.int64(aux_r['n_union']), jk_centres=centres[(cat_name, lab)],
                      n_patch_fitted=np.int64(n_patch), n_patch=np.int64(len(arr['jk_patch_ids'])),
                      n_boot=np.int64(n_boot), RApArcmin=radii, filterType=np.array(filterType), map_tags=np.array(tags),
                      map_units=np.array(aux_d['map_units']),
                      map_routes=np.array([mm.get('route', '') for mm in metas_maps]),
                      map_bands=np.array([mm.get('band', '') for mm in metas_maps]), **hole_arr)
        if edges is not None:
            arrays['RApEdgesArcmin'] = edges
        meta = dict({'stack_tag': cfg['stack_tag'], 'cat_name': cat_name, 'positions': pa, 'random_positions': pb,
                     'group': g, 'selections': members, 'outlier_label': lab, 'filterType': filterType,
                     'map_tags': tags, 'n_boot': n_boot, 'seed': seed, 'jackknife': jk_cfg,
                     'n_patch': int(len(arr['jk_patch_ids'])), 'n_patch_fitted': n_patch,
                     'layout': 'profile (S, K, n) = d_s - r (selection, map, valid bin); flat index (j K + k) n + i; '
                               'jk_samples (P, S, K, n) leave-one-patch-out samples over jk_patch_ids (ids of the '
                               'k-means patches fitted on the data, centres jk_centres); random_* the common random '
                               'term r (the full sample\'s random stack, subtracted from every member); full_* the full '
                               'sample\'s d - r and its samples on the same patches',
                     'covariance': 'cov_jk: (n - 1) / n sum over the P patches non-empty in the full sample, any member '
                                   'or the randoms (rank <= P - 1: invert blocks or sums only); cov_boot: covariance of '
                                   'the shared data resamples plus the random bootstrap covariance in every block '
                                   '(data and random catalogues independent); full_cov_boot_cross: bootstrap '
                                   'cross-covariance (members, full); raw, no Hartlap factor',
                     'members_empty_patches': {s: int(np.sum(~jk_samples[(cat_name, pa, s, lab)][1][arr['jk_patch_ids']]))
                                               for s in members},
                     'members_empty_patches_note': 'patches of the group where a member has no object: its samples '
                                                   'there carry its full data value (tsz_stack convention), so its '
                                                   'block differs from a jackknife over its own non-empty patches',
                     'check': chk, 'git_commit': commit, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'},
                    **hole_meta)
        save_npz_atomic(out['npz'], root, meta=np.array(json.dumps(meta)), **arrays)
        print(f"[tsz_stack] {cat_name} {pa} - {pb} joint group {g} ({len(members)} selections) / {lab}: "
              f"{len(arr['jk_patch_ids'])} patches; equal to the per-selection files (max rel. deviation of the "
              f"covariance blocks {chk['max_dev']:.2e}) -> {out['npz']}")
    if res['missing']:
        print(f"[tsz_stack] error: inputs missing for {res['missing']}; those stacks and their "
              "differences were not written")
    return res


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--config', required=True, help='stack YAML (configs/tsz/stack_*.yaml)')
    parser.add_argument('--nproc', type=int, default=None, help='bootstrap worker processes')
    parser.add_argument('--dry-run', action='store_true', help='print input and output paths and exit')
    args = parser.parse_args(argv)
    with open(args.config) as f:
        cfg = yaml.safe_load(f)
    res = run(cfg, nproc=args.nproc, dry_run=args.dry_run)
    if res['missing'] and not args.dry_run:
        sys.exit(1)


if __name__ == '__main__':
    main()
