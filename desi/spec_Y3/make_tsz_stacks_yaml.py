"""
make_tsz_stacks_yaml.py
Per-object tSZ filtering of y and single-frequency maps at DESI positions (no stacking).

Runs ThumbStack's own per-object filtering (extractStamp, aperturePhotometryFilter, analyzeObject,
all unchanged) through ``TszThumbStack``, a subclass that only changes how the result is stored:
one ``.npz`` per map and catalogue instead of four text files (NOTES/tsz/design.md, component A).
Stacking, covariances and the SED fits are done offline from these files (tsz_stack.py).

    python -u make_tsz_stacks_yaml.py -p configs/tsz/pilot_LRG_z1.yaml \
        [--map-index i | --map-tag TAG] [--cat-names ...] [--limit N] [--nproc P] [--dry-run] [--skip-existing]

Config keys (configs/tsz/*.yaml):

- ``output``: ``root`` (every output lies inside it), ``workdir`` (the cwd while ThumbStack runs:
  it creates ``./figures/thumbstack/{cat_name}/tests``; default ``{root}/thumbstack_cwd``).
- ``stack``: ``filterType`` (``DSigma_lensing``, ``DSigma``, ``diskring`` or ``DSigma_lensing_hole``), ``nproc``;
  optional ``rApMinArcmin``, ``rApMaxArcmin``, ``nRAp`` as in make_stacks_yaml.py (all three or none: a run with
  them writes under ``spec_Y3_{filterType}_r{min}-{max}-n{n}/``, tsz_maps.aperture_grid_tag, so it
  cannot overwrite a run on ThumbStack's hard-coded radii).
  The central-hole v2 filter (``DSigma_lensing_hole``) needs ``holeEdgeIndices`` (bin-edge indices of the
  hole radii, e.g. [2, 3]; rejected for the other filters) and takes ``alsoStandard`` (smoke tests only:
  also the v2 filter, ``DSigma_lensing``, in the same pass; refused unless ``output.root`` ends in
  ``_smoke``, so that it can never write next to the production v2-filter outputs). All the filters are
  computed in ONE pass over the stamps, each written as its own instance name
  ``DSigma_lensing_hole{r_h:.2f}`` (r_h in arcmin, e.g. ``DSigma_lensing_hole1.96``) in place of
  ``{filterType}`` in the paths below (``filter_names``).
  The central-hole CAP (``diskring_hole``: the CAP, ``diskring``, with a central hole, i.e. the ring-ring filter
  r_h < r <= R minus R < r <= sqrt(2 R^2 - r_h^2)) needs ``holeEdgeIndices`` too, but they index the lensing bin
  edges of the v2 filter's 1-6' grid with 9 radii (thumbstack.diskringHoleReferenceEdges), whatever the run's
  aperture grid (e.g. [2, 3]: 1.96' and 2.59', the hole radii of the central-hole v2 filter); each hole must be
  smaller than the smallest aperture radius. ``alsoStandard`` adds the CAP (``diskring``) on the same grid to the
  pass (first); it is allowed in the production root, because a diskring output is refused when its file exists
  and was not written by the same pass (see below). Each filter is written as its own instance name
  ``diskring`` / ``diskring_hole{r_h:.2f}``. In a pass with several filters every hole file's ``filtmask`` is the
  CAP's (masked pixels within sqrt(2) R), so all the filters of the pass keep the same objects; a hole filter
  alone counts the masked pixels within its own ring, sqrt(2 R^2 - r_h^2) (meta ``filtmask_radius``).
  Overwrite rule for a diskring_hole pass: an output that exists is replaced only if its meta records the same
  pass (``filter_pass``), map, catalogue file (size, mtime), limit and aperture grid, i.e. it is this
  workflow's own earlier product (a rerun after a half-written pass); otherwise the run (and the dry run's
  status) refuses before anything is computed.
- ``mask``: ``path`` and ``tag``.
- ``data``: ``cat_type``, ``field``, ``filter_cut``, ``cat_names``, ``cat_dir``, ``cat_fn``,
  ``fig_dir`` (Catalog creates ``{fig_dir}{cat_name}``; must lie inside the output root).
- ``positions``: ``type: data``, or ``type: random`` with ``seed``, ``n_random`` (null: the data
  catalogue's length), ``source_cat_dir``, ``source_cat_fn`` (make_tsz_random_catalog.py).
- ``map_defaults``: keys merged into every map of route N or S (e.g. ``N: {root: ...}``).
- ``maps``: list of map configs (tsz_maps.resolve_map).

Output, per map and catalogue: ``{root}/spec_Y3_{filterType}[_{grid}]/{map_tag}/{mask_tag}/{positions}/
{field}_{filter_cut}[_limit{N}]/{cat_name}/{filterType}_filtering.npz`` with ``filtmap`` (N, nRAp)
float64 in map units (map units x sr for diskring), ``filtmask`` (N, nRAp) float32 (ThumbStack's
masked-pixel count), ``RApArcmin``, ``RApEdgesArcmin`` (DSigma_lensing), ``filtarea`` (nRAp,)
[sr] and ``meta`` (a JSON string). Rows are the catalogue rows, in order. A central-hole v2 filter
(``DSigma_lensing_hole*``) file also has ``valid_bins`` (nRAp,) bool (the bins whose inner edge is not
inside the hole; the others are exactly 0 and must not be used), ``r_hole_arcmin`` and
``hole_edge_index``, also in ``meta``. A central-hole CAP (``diskring_hole*``) file has ``r_hole_arcmin`` and
``hole_lensing_edge_index`` (the index in thumbstack.diskringHoleReferenceEdges()), also in ``meta`` with
``filtmask_radius``; every bin is valid and ``filtarea`` is the inner annulus's area.
"""

import argparse
import copy
import datetime
import json
import os
import socket
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
# the library of the worktree this script lives in, not of another checkout
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import tsz_maps  # noqa: E402
from make_tsz_random_catalog import random_plan  # noqa: E402

import sharedmem  # noqa: E402
from pixell import enmap  # noqa: E402
from astropy.io import fits  # noqa: E402

from universe import UnivMariana  # noqa: E402
from mass_conversion import MassConversionKravtsov14  # noqa: E402
from catalog import Catalog  # noqa: E402
from thumbstack import ThumbStack, holeFilterName, isDSigmaLensingFamily, isDSigmaLensingHole, parseHoleFilterName  # noqa: E402
from thumbstack import (diskringHoleFilterName, diskringHoleReferenceEdges, isDiskringFamily, isDiskringHole,  # noqa: E402
                        parseDiskringHoleFilterName)
from dsigma_lensing import bins_from_geomean_monotonic  # noqa: E402

HOLE_FILTER = 'DSigma_lensing_hole'   # the central-hole v2 filter; instance names carry the radius
CAP_HOLE_FILTER = 'diskring_hole'     # the central-hole CAP; instance names carry the radius
FILTER_TYPES = ('DSigma_lensing', 'DSigma', 'diskring', HOLE_FILTER, CAP_HOLE_FILTER)
PASS_FILTERS = (HOLE_FILTER, CAP_HOLE_FILTER)   # filterTypes written as one or several instance names per pass
# ThumbStack's hard-coded grid of the DSigma_lensing family (loadAPRadii) when the config sets none
DEFAULT_GRID = {'rApMinArcmin': 1., 'rApMaxArcmin': 6., 'nRAp': 9}
# alsoStandard writes the v2 filter's block: only under a root whose name ends in this
SMOKE_SUFFIX = '_smoke'
PRODUCTION_ROOT = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
UNIT_LATEX = {'y': r'y', 'uK': r'$\mu$K'}


##################################################################################
# ThumbStack with .npz storage of the per-object filtering

def write_npz_atomic(path: str, root: str, **arrays) -> None:
    """Write *arrays* to *path* (inside *root*) through a temp file in the same folder."""
    tsz_maps.check_inside(path, root)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'wb') as f:
        np.savez(f, **arrays)
    os.replace(tmp, path)


class TszThumbStack(ThumbStack):
    """ThumbStack whose per-object filtering is stored as one ``.npz`` per filter type.

    Only saveFiltering and loadFiltering differ from ThumbStack; __init__ stores the output root,
    the metadata to write and the per-filter paths, and calls ThumbStack.__init__. The per-object
    values come from the same ``analyzeObject`` pool map as in ThumbStack.saveFiltering.

    Args:
        *args, **kwargs: As ThumbStack (use ``save=True, doOnlyFiltering=True``, no hit map);
            ``output_dir`` and ``name`` by keyword.
        tszOutputRoot: Every file written must lie inside this folder.
        tszMeta: Metadata stored as the JSON string ``meta`` of the ``.npz``.
        tszFilteringPaths: Optional {filter name: .npz path}, for a pass over several filters
            (filterTypes a list) whose files go to different folders; a name without an entry is
            written to ``{output_dir}/{name}/{filter name}_filtering.npz``.
        tszFilterMeta: Optional {filter name: dict} merged into that filter's meta.
    """

    def __init__(self, *args, tszOutputRoot=None, tszMeta=None, tszFilteringPaths=None, tszFilterMeta=None,
                 **kwargs):
        if tszOutputRoot is None:
            raise ValueError("TszThumbStack needs tszOutputRoot")
        # ThumbStack.__init__ creates {output_dir}/{name} first: check it before anything is made
        tsz_maps.check_inside(os.path.join(kwargs['output_dir'], kwargs['name'], 'x'), tszOutputRoot)
        for path in (tszFilteringPaths or {}).values():
            tsz_maps.check_inside(path, tszOutputRoot)
        self.tszOutputRoot = tszOutputRoot
        self.tszMeta = dict(tszMeta or {})
        self.tszFilteringPaths = dict(tszFilteringPaths or {})
        self.tszFilterMeta = {k: dict(v) for k, v in (tszFilterMeta or {}).items()}
        super().__init__(*args, **kwargs)

    def filteringPath(self, filterType):
        if str(filterType) in self.tszFilteringPaths:
            return self.tszFilteringPaths[str(filterType)]
        return os.path.join(self.pathFiltering, f"{filterType}_filtering.npz")

    def saveFiltering(self, nProc=1):
        if self.cmbHit is not None:
            raise ValueError("TszThumbStack stores no hit-count noise: pass cmbHit=None")
        print("Evaluate all filters on all objects")
        nObj = self.Catalog.nObj
        tStart = time.time()
        with sharedmem.MapReduce(np=nProc) as pool:
            f = lambda iObj: self.analyzeObject(iObj, test=False)  # noqa: E731
            result = pool.map(f, list(range(nObj)))
        elapsed = time.time() - tStart
        print("took", elapsed / 60., "min")

        overlap = np.asarray(self.overlapFlag) != 0
        for filterType in self.filterTypes:
            filtMap = np.array([r[0][filterType] for r in result], dtype=np.float64).reshape(nObj, self.nRAp)
            filtMask = np.array([r[1][filterType] for r in result], dtype=np.float64).reshape(nObj, self.nRAp)
            noise = np.array([r[2][filterType] for r in result], dtype=np.float64).reshape(nObj, self.nRAp)
            area = np.array([r[3][filterType] for r in result], dtype=np.float64).reshape(nObj, self.nRAp)
            # what the .npz drops must be redundant
            if np.any(noise != 0.):
                raise ValueError("non-zero filtHitNoiseStdDev without a hit map")
            if np.any(filtMask.astype(np.float32) != filtMask):
                raise ValueError("filtMask is not exact in float32")
            areaRow = area[overlap][0] if overlap.any() else np.zeros(self.nRAp)
            if np.any(area[overlap] != areaRow[None, :]) or np.any(area[~overlap] != 0.):
                raise ValueError("filtArea differs between objects")
            meta = dict(self.tszMeta)
            meta.update(self.tszFilterMeta.get(str(filterType), {}))
            meta.update(filterType=str(filterType), n_obj=int(nObj), nRAp=int(self.nRAp),
                        RApArcmin=[float(r) for r in self.RApArcmin],
                        n_nonfinite_rows=int(np.sum(~np.all(np.isfinite(filtMap), axis=1))),
                        n_masked_last_aperture=int(np.sum(np.abs(filtMask[:, -1]) >= 1.)),
                        nproc=int(nProc), elapsed_s=float(elapsed),
                        timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
            if len(self.filterTypes) > 1:
                meta['filter_pass'] = [str(f) for f in self.filterTypes]
            arrays = dict(filtmap=filtMap, filtmask=filtMask.astype(np.float32),
                          RApArcmin=np.asarray(self.RApArcmin, dtype=np.float64),
                          filtarea=areaRow)
            if isDSigmaLensingFamily(filterType):
                arrays['RApEdgesArcmin'] = np.asarray(self.RApEdgesArcmin, dtype=np.float64)
            if isDSigmaLensingHole(filterType):
                # the central-hole v2 filter: which bins are valid, and the hole radius (snapped to the
                # bin edge by ThumbStack); the bins inside the hole must be exactly 0
                valid = np.asarray(self.DSigmaLensingHoleValid[filterType], dtype=bool)
                rHole = float(self.DSigmaLensingHoleRadius[filterType])
                iEdge = int(self.DSigmaLensingHoleEdgeIndex[filterType])
                want = self.tszFilterMeta.get(str(filterType), {}).get('hole_edge_index')
                if want is not None and int(want) != iEdge:
                    raise ValueError(f"{filterType}: ThumbStack snapped the hole to edge {iEdge}, the plan says {want}")
                # rows with a non-finite value (0 x a NaN stamp pixel) are left to the stack's non-finite cut
                finite = np.all(np.isfinite(filtMap), axis=1)
                if np.any(filtMap[finite][:, ~valid] != 0.):
                    raise ValueError(f"{filterType}: non-zero values in the bins inside the hole")
                arrays.update(valid_bins=valid, r_hole_arcmin=np.float64(rHole), hole_edge_index=np.int64(iEdge))
                meta.update(valid_bins=[bool(v) for v in valid], r_hole_arcmin=rHole, hole_edge_index=iEdge,
                            RApEdgesArcmin=[float(r) for r in self.RApEdgesArcmin])
            if isDiskringFamily(filterType) and any(isDiskringHole(f) for f in self.filterTypes):
                # a pass with the central-hole CAP: which radius bounds filtmask (analyzeObject)
                familyPass = len(self.filterTypes) > 1
                meta['filtmask_radius'] = ('sqrt(2) R (the CAP, diskring)' if familyPass or not isDiskringHole(filterType)
                                           else 'sqrt(2 R^2 - r_h^2) (own ring)')
            if isDiskringHole(filterType):
                # the central-hole CAP: the hole radius (snapped to a lensing bin edge by ThumbStack); all bins valid
                rHole = float(self.DiskringHoleRadius[filterType])
                iEdge = int(self.DiskringHoleEdgeIndex[filterType])
                fm = self.tszFilterMeta.get(str(filterType), {})
                if fm.get('hole_lensing_edge_index') is not None and int(fm['hole_lensing_edge_index']) != iEdge:
                    raise ValueError(f"{filterType}: ThumbStack snapped the hole to lensing edge {iEdge}, the plan says "
                                     f"{fm['hole_lensing_edge_index']}")
                if fm.get('r_hole_arcmin') is not None and float(fm['r_hole_arcmin']) != rHole:
                    raise ValueError(f"{filterType}: hole radius {rHole}, the plan says {fm['r_hole_arcmin']}")
                arrays.update(r_hole_arcmin=np.float64(rHole), hole_lensing_edge_index=np.int64(iEdge))
                meta.update(r_hole_arcmin=rHole, hole_lensing_edge_index=iEdge,
                            hole_reference_edges_arcmin=[float(r) for r in diskringHoleReferenceEdges()])
            arrays['meta'] = np.array(json.dumps(meta))
            path = self.filteringPath(filterType)
            tsz_maps.check_inside(path, self.tszOutputRoot)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            write_npz_atomic(path, self.tszOutputRoot, **arrays)
            print("wrote", path)
        del result

    def loadFiltering(self):
        self.filtMap = {}
        self.filtMask = {}
        self.filtHitNoiseStdDev = {}
        self.filtArea = {}
        overlap = np.asarray(self.overlapFlag, dtype=np.float64)
        for filterType in self.filterTypes:
            path = self.filteringPath(filterType)
            with np.load(path) as d:
                filtMap = d['filtmap'].astype(np.float64)
                filtMask = d['filtmask'].astype(np.float64)
                area = d['filtarea'].astype(np.float64)
                rAp = d['RApArcmin']
            if filtMap.shape != (self.Catalog.nObj, self.nRAp) or filtMask.shape != filtMap.shape:
                raise ValueError(f"{filtMap.shape} filtering in {path}, "
                                 f"{(self.Catalog.nObj, self.nRAp)} expected (objects, radii)")
            if not np.allclose(rAp, self.RApArcmin, rtol=0., atol=1e-12):
                raise ValueError(f"radii {rAp} in {path}, {self.RApArcmin} expected")
            self.filtMap[filterType] = filtMap
            self.filtMask[filterType] = filtMask
            self.filtHitNoiseStdDev[filterType] = np.zeros_like(filtMap)
            self.filtArea[filterType] = overlap[:, None] * area[None, :]


##################################################################################
# config and plan

def load_config(path: str) -> dict:
    """Read a tSZ config (check_config)."""
    with open(path) as f:
        return check_config(yaml.safe_load(f), path)


def check_config(cfg: dict, path: str = '<dict>') -> dict:
    """Check a tSZ config and fill the defaults that are not analysis choices (workdir, fig_dir).

    Also ends data.cat_dir, data.fig_dir and positions.source_cat_dir with exactly one '/'.

    Raises:
        ValueError: On a missing section, a relative output root, a workdir or fig_dir outside it,
            an unknown filterType, or hole keys that do not apply (filter_names).
    """
    for section in ('output', 'stack', 'mask', 'data', 'maps'):
        if section not in cfg:
            raise ValueError(f"{path}: no '{section}' section")
    root = cfg['output']['root']
    if not os.path.isabs(root):
        raise ValueError(f"output.root must be absolute, got {root}")
    cfg['output'].setdefault('workdir', os.path.join(root, 'thumbstack_cwd'))
    cfg['data'].setdefault('fig_dir', os.path.join(root, 'figs') + '/')
    cfg.setdefault('positions', {'type': 'data'})
    # Catalog builds out_dir + name and fig_dir + name and creates them: exactly one trailing '/'
    for section, key in (('data', 'cat_dir'), ('data', 'fig_dir'), ('positions', 'source_cat_dir')):
        if cfg[section].get(key) is not None:
            cfg[section][key] = cfg[section][key].rstrip('/') + '/'
    tsz_maps.check_inside(cfg['output']['workdir'], root)
    tsz_maps.check_inside(cfg['data']['fig_dir'], root)
    if cfg['stack'].get('filterType') not in FILTER_TYPES:
        raise ValueError(f"stack.filterType must be one of {FILTER_TYPES}")
    tsz_maps.aperture_grid_tag(cfg['stack'])   # all three grid keys or none
    filter_names(cfg)                          # the hole keys
    return cfg


def smoke_root_ok(root: str, production_root: str = None) -> bool:
    """Whether a root may take the v2 filter's (DSigma_lensing) block of an alsoStandard pass: its name ends in
    '_smoke', as given and after resolving links (so a link to the production root is refused), and it does not
    resolve into a spec_Y3_* folder of the production root, so that v2-filter output can never land in or under
    a production output folder."""
    real, prod = os.path.realpath(root), os.path.realpath(production_root or PRODUCTION_ROOT)
    if not (os.path.basename(root.rstrip('/')).endswith(SMOKE_SUFFIX) and os.path.basename(real).endswith(SMOKE_SUFFIX)):
        return False
    rel = os.path.relpath(real, prod)
    inside = rel != '.' and rel != '..' and not rel.startswith('..' + os.sep)
    return not (inside and rel.split(os.sep)[0].startswith('spec_Y3_'))


def filter_names(cfg: dict) -> list:
    """The filters of one pass over the stamps, in order: [{'name', 'hole_edge_index', 'r_hole_arcmin'}].

    For ``stack.filterType`` ``DSigma_lensing_hole`` (the central-hole v2 filter): the v2 filter
    (``DSigma_lensing``) first if ``stack.alsoStandard``, then one ``DSigma_lensing_hole{r:.2f}`` per
    entry of ``stack.holeEdgeIndices``, r the bin edge of that index on the run's grid (the config's
    aperture grid, else ThumbStack's hard-coded 1-6' grid with 9 radii, DEFAULT_GRID); the name parses
    back to the same edge (thumbstack.parseHoleFilterName). Any other filterType: itself, alone.

    Raises:
        ValueError: If holeEdgeIndices is missing, empty, repeated or out of range for the hole
            filter, or given for another filter; if alsoStandard is not a bool, is given for another
            filter, or the output root does not end in '_smoke' (or is the production root).
    """
    stack = cfg['stack']
    ft = stack.get('filterType')
    if ft == CAP_HOLE_FILTER:
        return cap_hole_filter_names(cfg)
    if ft != HOLE_FILTER:
        for key in ('holeEdgeIndices', 'alsoStandard'):
            if stack.get(key) is not None:
                raise ValueError(f"stack.{key} is for filterType {HOLE_FILTER} or {CAP_HOLE_FILTER} only, not {ft}")
        return [{'name': ft, 'hole_edge_index': None, 'r_hole_arcmin': None}]
    idx = stack.get('holeEdgeIndices')
    if not isinstance(idx, (list, tuple)) or not idx:
        raise ValueError(f"filterType {HOLE_FILTER} needs stack.holeEdgeIndices, a list of bin-edge indices")
    if any(isinstance(i, bool) or not isinstance(i, int) for i in idx) or len(set(idx)) != len(idx):
        raise ValueError(f"stack.holeEdgeIndices must be distinct integers, got {idx}")
    also = stack.get('alsoStandard', False)
    if not isinstance(also, bool):
        raise ValueError(f"stack.alsoStandard must be true or false, got {also!r}")
    if also:
        root = cfg['output']['root']
        if not smoke_root_ok(root):
            raise ValueError(f"stack.alsoStandard writes the v2 filter (DSigma_lensing) block: it needs its own output "
                             f"root ending in '{SMOKE_SUFFIX}' (also after resolving links), outside every spec_Y3_* "
                             f"folder of the production root {PRODUCTION_ROOT}, not {root}")
    grid = {k: stack.get(k, DEFAULT_GRID[k]) for k in DEFAULT_GRID}
    radii = np.linspace(float(grid['rApMinArcmin']), float(grid['rApMaxArcmin']), int(grid['nRAp']))
    edges = bins_from_geomean_monotonic(radii, pick='geom')[0]
    out = [{'name': 'DSigma_lensing', 'hole_edge_index': None, 'r_hole_arcmin': None}] if also else []
    for i in idx:
        if not 0 <= i < len(radii):
            raise ValueError(f"stack.holeEdgeIndices: {i} is not an inner bin edge (0 to {len(radii) - 1})")
        name = holeFilterName(edges[i])
        r, j = parseHoleFilterName(name, edges)
        if j != i:
            raise ValueError(f"hole edge {i} ({edges[i]:.4f}') is named {name}, which parses to edge {j}")
        out.append({'name': name, 'hole_edge_index': int(i), 'r_hole_arcmin': float(r)})
    if len({f['name'] for f in out}) != len(out):
        raise ValueError(f"filter names repeat: {[f['name'] for f in out]}")
    return out


def cap_hole_filter_names(cfg: dict) -> list:
    """The filters of a central-hole CAP (``diskring_hole``) pass, in order (filter_names).

    The CAP (``diskring``) first if ``stack.alsoStandard``, then one ``diskring_hole{r:.2f}`` per entry of
    ``stack.holeEdgeIndices``, r the lensing bin edge of that index on the v2 filter's 1-6' grid with 9 radii
    (thumbstack.diskringHoleReferenceEdges), whatever the run's aperture grid; the name parses back to the same edge
    and the radius must be smaller than the run's smallest aperture radius (thumbstack.parseDiskringHoleFilterName).
    Entries: {'name', 'hole_edge_index' (None), 'r_hole_arcmin', 'hole_lensing_edge_index'}.

    Raises:
        ValueError: If holeEdgeIndices is missing, empty, repeated, not an edge of the lensing grid, or a radius is
            not inside the smallest aperture; if alsoStandard is not a bool.
    """
    stack = cfg['stack']
    idx = stack.get('holeEdgeIndices')
    if not isinstance(idx, (list, tuple)) or not idx:
        raise ValueError(f"filterType {CAP_HOLE_FILTER} needs stack.holeEdgeIndices, a list of lensing bin-edge indices")
    if any(isinstance(i, bool) or not isinstance(i, int) for i in idx) or len(set(idx)) != len(idx):
        raise ValueError(f"stack.holeEdgeIndices must be distinct integers, got {idx}")
    also = stack.get('alsoStandard', False)
    if not isinstance(also, bool):
        raise ValueError(f"stack.alsoStandard must be true or false, got {also!r}")
    rmin = float(stack['rApMinArcmin']) if stack.get('rApMinArcmin') is not None else 1.   # ThumbStack's diskring grid
    edges = diskringHoleReferenceEdges()
    out = [{'name': 'diskring', 'hole_edge_index': None, 'r_hole_arcmin': None, 'hole_lensing_edge_index': None}] \
        if also else []
    for i in idx:
        if not 0 <= i < len(edges):
            raise ValueError(f"stack.holeEdgeIndices: {i} is not a lensing bin edge (0 to {len(edges) - 1})")
        name = diskringHoleFilterName(edges[i])
        r, j = parseDiskringHoleFilterName(name, rApMinArcmin=rmin)
        if j != i:
            raise ValueError(f"lensing edge {i} ({edges[i]:.4f}') is named {name}, which parses to edge {j}")
        out.append({'name': name, 'hole_edge_index': None, 'r_hole_arcmin': float(r), 'hole_lensing_edge_index': int(i)})
    if len({f['name'] for f in out}) != len(out):
        raise ValueError(f"filter names repeat: {[f['name'] for f in out]}")
    return out


def input_stats(map_path: str, mask_path: str) -> dict:
    """Map and mask identity recorded with a central-hole CAP pass: map size and mtime, mask path, size and mtime
    (None for a file that does not exist)."""
    ms = file_stat(map_path) if os.path.isfile(map_path) else {'size': None, 'mtime': None}
    ks = file_stat(mask_path) if mask_path and os.path.isfile(mask_path) else {'size': None, 'mtime': None}
    return dict(map_size=ms['size'], map_mtime=ms['mtime'], mask_path=mask_path, mask_size=ks['size'],
                mask_mtime=ks['mtime'])


def overwrite_refusals(entry: dict, limit=None, mask_path=None) -> list:
    """For a central-hole CAP (``diskring_hole``) pass: the outputs that exist but were not written by the same
    pass, as [(path, reason)]; for a plain CAP (``diskring``) run: its output if a central-hole CAP pass wrote it;
    [] for any other filter.

    An existing output may be replaced only if its meta records the same pass (``filter_pass``, or the one name of a
    single-filter pass), map (path, size, mtime), mask (path, size, mtime), catalogue file (path, size, mtime), limit
    and aperture grid: this workflow's own earlier product. Anything else (e.g. a CAP file of another workflow on the
    same map tag, or a regenerated map at the same path) is refused. A plain CAP run never replaces a pass's file.
    """
    if not any(isDiskringHole(f['name']) for f in entry.get('filters') or []):
        out = []
        for f in entry.get('filters') or []:   # a plain CAP run: never over a central-hole CAP pass's file
            if f['name'] == 'diskring' and os.path.isfile(f['output_file']):
                with np.load(f['output_file']) as d:
                    meta = json.loads(str(d['meta']))
                if any(isDiskringHole(n) for n in meta.get('filter_pass', [])):
                    out.append((f['output_file'], f"written by the central-hole CAP pass {meta['filter_pass']}"))
        return out
    names = [f['name'] for f in entry['filters']]
    st = file_stat(entry['catalogue_file']) if os.path.isfile(entry['catalogue_file']) else None
    out = []
    for f in entry['filters']:
        if not os.path.isfile(f['output_file']):
            continue
        try:
            with np.load(f['output_file']) as d:
                meta = json.loads(str(d['meta']))
        except Exception as exc:   # noqa: BLE001
            out.append((f['output_file'], f"unreadable ({exc})"))
            continue
        want = dict(filter_pass=names, map_path=entry['map_path'], catalogue_file=entry['catalogue_file'],
                    catalogue_size=None if st is None else st['size'], catalogue_mtime=None if st is None else st['mtime'],
                    limit=limit, aperture_grid=entry['aperture_grid'], filterType=f['name'],
                    **input_stats(entry['map_path'], mask_path))
        got = dict(meta, filter_pass=meta.get('filter_pass', [meta.get('filterType')]))
        diff = [k for k, v in want.items() if got.get(k) != v]
        if diff:
            out.append((f['output_file'], 'written by another run: ' + ', '.join(f"{k} {got.get(k)!r}" for k in diff)))
    return out


def map_configs(cfg: dict) -> list:
    """The map configs with ``map_defaults`` of their route merged in (map keys win)."""
    defaults = cfg.get('map_defaults', {}) or {}
    out = []
    for m in cfg['maps']:
        merged = dict(defaults.get(m.get('route'), {}) or {}) if 'path' not in m else {}
        merged.update(m)
        out.append(merged)
    return out


def build_plan(cfg: dict, map_index=None, map_tag=None, cat_names=None, limit=None) -> list:
    """One entry per (map, catalogue) with every input and output path resolved.

    Raises:
        ValueError: On an unknown map index or tag, or duplicate map tags.
    """
    maps = []
    for m in map_configs(cfg):
        path, unit, tag = tsz_maps.resolve_map(m, check_exists=False)
        maps.append(dict(map_cfg=m, map_path=path, map_unit=unit, map_tag=tag))
    tags = [m['map_tag'] for m in maps]
    if len(set(tags)) != len(tags):
        raise ValueError(f"duplicate map tags in the config: {tags}")
    if map_index is not None and map_tag is not None:
        raise ValueError("give --map-index or --map-tag, not both")
    if map_index is not None:
        if not 0 <= map_index < len(maps):
            raise ValueError(f"--map-index {map_index}: the config has {len(maps)} maps")
        maps = [maps[map_index]]
    elif map_tag is not None:
        if map_tag not in tags:
            raise ValueError(f"--map-tag {map_tag}: not one of {tags}")
        maps = [maps[tags.index(map_tag)]]

    data, stack, out = cfg['data'], cfg['stack'], cfg['output']
    field, filter_cut = data['field'], data['filter_cut']
    cat_fn = data['cat_fn'].format(field=field, filter_cut=filter_cut)
    names = cat_names if cat_names is not None else data['cat_names']
    positions = tsz_maps.positions_tag(cfg['positions'])
    grid = tsz_maps.aperture_grid_tag(stack)
    randoms = {e['cat_name']: e for e in random_plan(cfg, names)}
    fnames = filter_names(cfg)
    plan = []
    for m in maps:
        out_dirs = [tsz_maps.output_dir(out['root'], f['name'], m['map_tag'], cfg['mask']['tag'],
                                        positions, field, filter_cut, limit, grid=grid) for f in fnames]
        for name in names:
            # one pass over the stamps per (map, catalogue); one output per filter of the pass, the
            # first also as out_dir / output_file
            filters = [dict(f, out_dir=d, output_file=tsz_maps.filtering_path(d, name, f['name']))
                       for f, d in zip(fnames, out_dirs)]
            entry = dict(m, cat_name=name, positions=positions, out_dir=out_dirs[0], aperture_grid=grid,
                         output_file=filters[0]['output_file'], filters=filters)
            if positions == 'data':
                entry.update(cat_dir=data['cat_dir'], catalogue_file=os.path.join(data['cat_dir'], name, cat_fn),
                             random=None)
            else:
                r = randoms[name]
                entry.update(cat_dir=r['cat_dir'], catalogue_file=r['target_file'], random=r)
            plan.append(entry)
    return plan


def print_plan(cfg: dict, plan: list, limit=None) -> int:
    """Print every input and output path with EXISTS/MISSING; returns the number missing (plus, for a central-hole
    CAP pass, the outputs refused by overwrite_refusals for this limit)."""
    def status(path):
        return 'EXISTS' if os.path.isfile(path) else 'MISSING'
    n_missing = 0
    print(f"output root: {cfg['output']['root']}")
    print(f"workdir (cwd for ThumbStack's ./figures): {cfg['output']['workdir']}")
    grid = tsz_maps.aperture_grid_tag(cfg['stack'])
    fnames = filter_names(cfg)
    print(f"aperture grid: {'ThumbStack default radii (no grid tag)' if grid is None else grid}; "
          f"folder{'s' if len(fnames) > 1 else ''} "
          + ', '.join(f"spec_Y3_{f['name']}{'' if grid is None else '_' + grid}" for f in fnames))
    if len(fnames) > 1 or fnames[0]['hole_edge_index'] is not None or fnames[0].get('hole_lensing_edge_index') is not None:
        def describe(f):
            if f['hole_edge_index'] is not None:
                return f" (hole radius {f['r_hole_arcmin']:.6f}' = bin edge {f['hole_edge_index']})"
            if f.get('hole_lensing_edge_index') is not None:
                return (f" (hole radius {f['r_hole_arcmin']:.6f}' = lensing bin edge {f['hole_lensing_edge_index']} of "
                        "the v2 filter's 1-6' grid)")
            return ''
        print("one pass over the stamps for the filters " + ', '.join(f['name'] + describe(f) for f in fnames))
        if any(f.get('hole_lensing_edge_index') is not None for f in fnames):
            print("filtmask of the hole files: " + ("the CAP's (masked pixels within sqrt(2) R)" if len(fnames) > 1
                                                    else "the hole's own ring (within sqrt(2 R^2 - r_h^2))"))
    print(f"[{status(cfg['mask']['path'])}] mask {cfg['mask']['tag']}: {cfg['mask']['path']}")
    n_missing += status(cfg['mask']['path']) == 'MISSING'
    seen = set()
    for e in plan:
        if e['map_path'] not in seen:
            seen.add(e['map_path'])
            s = status(e['map_path'])
            n_missing += s == 'MISSING'
            print(f"[{s}] map {e['map_tag']} ({e['map_unit']}): {e['map_path']}")
    for e in plan:
        if e['catalogue_file'] in seen:
            continue
        seen.add(e['catalogue_file'])
        s = status(e['catalogue_file'])
        if e['random'] is not None:
            for key in ('source_file', 'data_file'):
                s2 = status(e['random'][key])
                n_missing += s2 == 'MISSING'
                print(f"[{s2}] random {key} {e['cat_name']}: {e['random'][key]}")
            if s == 'MISSING':
                s = 'TO BE GENERATED (make_tsz_random_catalog.py)'
        else:
            n_missing += s == 'MISSING'
        print(f"[{s}] catalogue {e['cat_name']}: {e['catalogue_file']}")
    n_out = n_refused = 0
    for e in plan:
        refused = dict(overwrite_refusals(e, limit, cfg['mask']['path']))
        cap_hole_pass = any(isDiskringHole(g['name']) for g in e['filters'])
        for f in e['filters']:
            s = 'exists, would be replaced' if os.path.isfile(f['output_file']) else 'new'
            if f['output_file'] in refused:
                s = f"exists, REFUSED: {refused[f['output_file']]}"
                n_refused += 1
            elif s != 'new' and cap_hole_pass:
                s = 'exists, same pass (replaced unless --skip-existing skips the whole pass)'
            print(f"[{s}] output {e['map_tag']} {e['cat_name']} {f['name']}: {f['output_file']}")
            n_out += 1
    print(f"{len(plan)} filtering runs, {n_out} outputs, {n_missing} missing inputs"
          + (f", {n_refused} outputs REFUSED (exist from another run)" if n_refused else ''))
    return n_missing + n_refused


##################################################################################
# reading

def read_map_intensity(path: str):
    """Read a map, keeping only Stokes I of an IQU file (only that plane is read)."""
    shape, _ = enmap.read_map_geometry(path)
    if len(shape) == 2:
        m = enmap.read_map(path)
    elif len(shape) == 3:
        m = enmap.read_map(path, sel=np.s_[0])
    else:
        raise ValueError(f"{path}: map of shape {shape}")
    if m.ndim != 2:
        raise ValueError(f"{path}: read a map of shape {m.shape}")
    return m


def read_mask(path: str):
    """Read the mask as cmbMap.mask() does (the first plane of a multi-plane file)."""
    m = enmap.read_map(path)
    if len(m.shape) > 2:
        m = m[0]
    return m


def check_unit(path: str, unit: str):
    """Compare the FITS BUNIT with the configured unit; returns BUNIT (None if absent).

    Raises:
        ValueError: If BUNIT is present and is not the one of *unit*.
    """
    bunit = fits.getheader(path).get('BUNIT')
    if bunit is not None and bunit != tsz_maps.UNIT_BUNIT[unit]:
        raise ValueError(f"{path}: BUNIT {bunit!r}, but the config says unit {unit!r}")
    return bunit


def git_state():
    """(commit, dirty) of the worktree this script lives in; (None, None) if git fails."""
    try:
        commit = subprocess.run(['git', '-C', REPO, 'rev-parse', 'HEAD'], capture_output=True,
                                text=True, check=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', REPO, 'status', '--porcelain'],
                               capture_output=True, text=True, check=True).stdout.strip() != ''
        return commit, dirty
    except (OSError, subprocess.CalledProcessError):
        return None, None


def file_stat(path: str) -> dict:
    """Size [bytes] and modification time of a file, to tell a rewritten catalogue."""
    st = os.stat(path)
    return {'size': int(st.st_size), 'mtime': float(st.st_mtime)}


def existing_matches(entry: dict, limit=None, mask_path=None) -> bool:
    """True if the output exists and was written for the same map, the same catalogue file (path,
    size and mtime, so its rows are the catalogue's rows) and the same limit. For a pass over several
    filters (entry['filters']), True only if every output of the pass exists and matches (a hole
    output also on its hole edge), so that a pass is never left half done. A central-hole CAP pass must also match
    the map's size and mtime and the mask (path, size, mtime; input_stats)."""
    outputs = entry.get('filters') or [{'output_file': entry['output_file'], 'hole_edge_index': None}]
    if not all(os.path.isfile(f['output_file']) for f in outputs):
        return False
    st = file_stat(entry['catalogue_file'])
    for f in outputs:
        with np.load(f['output_file']) as d:
            meta = json.loads(str(d['meta']))
        if not (meta.get('map_path') == entry['map_path'] and meta.get('catalogue_file') == entry['catalogue_file']
                and meta.get('catalogue_size') == st['size'] and meta.get('catalogue_mtime') == st['mtime']
                and meta.get('limit') == limit and meta.get('hole_edge_index') == f.get('hole_edge_index')):
            return False
        if f.get('hole_lensing_edge_index') is not None and not (
                meta.get('hole_lensing_edge_index') == f['hole_lensing_edge_index']
                and meta.get('r_hole_arcmin') == f['r_hole_arcmin']
                and meta.get('filter_pass', [meta.get('filterType')]) == [g['name'] for g in outputs]
                and all(meta.get(k) == v for k, v in input_stats(entry['map_path'], mask_path).items())):
            return False
    return True


##################################################################################
# run

def run(cfg: dict, map_index=None, map_tag=None, cat_names=None, limit=None, nproc=None,
        dry_run=False, skip_existing=False, config_path=None) -> int:
    """Filter every (map, catalogue) of the config; see the module docstring.

    Returns:
        0 on success (and for a dry run with every input present), 1 for a dry run with missing
        inputs.
    """
    plan = build_plan(cfg, map_index=map_index, map_tag=map_tag, cat_names=cat_names, limit=limit)
    n_missing = print_plan(cfg, plan, limit)
    if dry_run:
        return 1 if n_missing else 0
    for e in plan:
        for f in e['filters']:
            tsz_maps.check_inside(f['output_file'], cfg['output']['root'])
        if not os.path.isfile(e['catalogue_file']):
            hint = ' (run make_tsz_random_catalog.py first)' if e['random'] is not None else ''
            raise FileNotFoundError(f"no catalogue {e['catalogue_file']}{hint}")
        if not os.path.isfile(e['map_path']):
            raise FileNotFoundError(f"no map {e['map_path']}")
        refused = overwrite_refusals(e, limit, cfg['mask']['path'])
        if refused and not (skip_existing and existing_matches(e, limit, cfg['mask']['path'])):
            raise ValueError("refusing to overwrite outputs written by another run: "
                             + '; '.join(f"{p} ({why})" for p, why in refused))

    # BUNIT of every map against its configured unit, before the slow reads
    bunits = {}
    for e in plan:
        if e['map_path'] not in bunits:
            bunits[e['map_path']] = check_unit(e['map_path'], e['map_unit'])

    stack, data, out = cfg['stack'], cfg['data'], cfg['output']
    nproc = int(nproc if nproc is not None else stack.get('nproc', 1))
    apRadii = {k: stack[k] for k in ('rApMinArcmin', 'rApMaxArcmin', 'nRAp') if k in stack}
    commit, dirty = git_state()
    os.makedirs(out['workdir'], exist_ok=True)
    os.chdir(out['workdir'])  # ThumbStack writes ./figures/thumbstack/{name}/ relative to the cwd
    # the folders ThumbStack and Catalog create with check-then-makedirs, made here race-free for
    # parallel map steps (both then find them)
    for name in sorted({e['cat_name'] for e in plan}):
        for d in (os.path.join(out['workdir'], 'figures', 'thumbstack', name, 'tests'), data['fig_dir'] + name):
            tsz_maps.check_inside(os.path.join(d, 'x'), out['root'])
            os.makedirs(d, exist_ok=True)

    u = UnivMariana()
    massConversion = MassConversionKravtsov14()
    cat_fn = data['cat_fn'].format(field=data['field'], filter_cut=data['filter_cut'])
    t0 = time.time()
    cmask = read_mask(cfg['mask']['path'])
    print(f"read mask {cfg['mask']['path']} {cmask.shape} {cmask.dtype} in {time.time() - t0:.1f} s")

    current_map_path, cmap = None, None
    for e in plan:
        if skip_existing and existing_matches(e, limit, cfg['mask']['path']):
            print(f"skip {', '.join(f['output_file'] for f in e['filters'])}: "
                  "exist for the same map and catalogue")
            continue
        if e['map_path'] != current_map_path:
            cmap = None
            t0 = time.time()
            bunit = bunits[e['map_path']]
            cmap = read_map_intensity(e['map_path'])
            n_bad = int(np.count_nonzero(~np.isfinite(cmap)))
            current_map_path = e['map_path']
            print(f"read map {e['map_tag']} {cmap.shape} {cmap.dtype} in {time.time() - t0:.1f} s; "
                  f"{n_bad} non-finite pixels")

        cat_stat = file_stat(e['catalogue_file'])
        catalog = Catalog(u, massConversion, name=e['cat_name'], nameLong=e['cat_name'], out_dir=e['cat_dir'],
                          save=False, fig_dir=data['fig_dir'], cat_fn=cat_fn, nObj=limit)
        # placeholder columns, as in make_stacks_yaml.py (vR is read from the catalogue, unused here)
        catalog.Mstellar = np.zeros_like(catalog.RA)
        catalog.Mvir = np.zeros_like(catalog.RA)
        catalog.integratedY = np.zeros_like(catalog.RA)
        catalog.integratedKSZ = np.zeros_like(catalog.RA)
        catalog.integratedTau = np.zeros_like(catalog.RA)

        random_meta = None
        if e['random'] is not None:  # the draw, from the random catalogue's sidecar
            with open(e['catalogue_file'] + '.json') as f:
                random_meta = json.load(f)
        meta = dict(map_tag=e['map_tag'], map_path=e['map_path'], map_unit=e['map_unit'], map_bunit=bunit,
                    map_route=e['map_cfg'].get('route'), map_cfg=e['map_cfg'], map_n_nonfinite_pixels=n_bad,
                    mask_path=cfg['mask']['path'], mask_tag=cfg['mask']['tag'], positions=e['positions'],
                    cat_name=e['cat_name'], cat_type=data.get('cat_type'), field=data['field'],
                    filter_cut=data['filter_cut'], catalogue_file=e['catalogue_file'],
                    catalogue_size=cat_stat['size'], catalogue_mtime=cat_stat['mtime'],
                    limit=limit, random=random_meta, config_path=config_path, config=cfg,
                    aperture_grid=e['aperture_grid'],
                    git_commit=commit, git_dirty=dirty, host=socket.gethostname())
        if any(isDiskringHole(f['name']) for f in e['filters']):
            # a central-hole CAP pass also records the map's size and mtime and the mask's (existing_matches,
            # overwrite_refusals); the other filters' meta is unchanged
            meta.update(input_stats(e['map_path'], cfg['mask']['path']))
        nu = tsz_maps.map_nu_hz(e['map_cfg'])
        t0 = time.time()
        if stack['filterType'] == HOLE_FILTER:   # one pass, one file per filter, each in its own folder
            pass_kw = dict(filterTypes=[f['name'] for f in e['filters']],
                           tszFilteringPaths={f['name']: f['output_file'] for f in e['filters']},
                           tszFilterMeta={f['name']: {'hole_edge_index': f['hole_edge_index']}
                                          for f in e['filters'] if f['hole_edge_index'] is not None})
        elif stack['filterType'] == CAP_HOLE_FILTER:   # the same for the central-hole CAP (and the CAP)
            names = [f['name'] for f in e['filters']]
            pass_kw = dict(filterTypes=names if len(names) > 1 else names[0],
                           tszFilteringPaths={f['name']: f['output_file'] for f in e['filters']},
                           tszFilterMeta={f['name']: {'hole_lensing_edge_index': f['hole_lensing_edge_index'],
                                                      'r_hole_arcmin': f['r_hole_arcmin']}
                                          for f in e['filters'] if f.get('hole_lensing_edge_index') is not None})
        else:
            pass_kw = dict(filterTypes=stack['filterType'])
        TszThumbStack(u, catalog, cmap, cmask, None, name=e['cat_name'], nameLong=e['cat_name'],
                      save=True, nProc=nproc, doMBins=False,
                      doBootstrap=False, doVShuffle=False, doOnlyFiltering=True,
                      cmbNu=nu if nu is not None else 150.e9, cmbUnitLatex=UNIT_LATEX[e['map_unit']],
                      output_dir=e['out_dir'], Obs='tsz', tszOutputRoot=out['root'], tszMeta=meta,
                      **pass_kw, **apRadii)
        print(f"filtered {e['cat_name']} ({catalog.nObj} objects) on {e['map_tag']} in "
              f"{(time.time() - t0) / 60.:.2f} min")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    parser.add_argument('-p', '--path2config', required=True, help='tSZ config (configs/tsz/*.yaml)')
    parser.add_argument('--map-index', type=int, default=None, help='filter only this map of the maps list (0-based)')
    parser.add_argument('--map-tag', type=str, default=None, help='filter only the map with this tag')
    parser.add_argument('--cat-names', nargs='+', default=None, help='override data.cat_names')
    parser.add_argument('--limit', type=int, default=None, help='keep the first N objects (written under _limitN)')
    parser.add_argument('--nproc', type=int, default=None, help='processes for the pool map (default stack.nproc)')
    parser.add_argument('--dry-run', action='store_true', help='print every input and output path and exit')
    parser.add_argument('--skip-existing', action='store_true',
                        help='skip outputs already written for the same map, catalogue file (size, mtime) and limit')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    cfg = load_config(path)
    print(f"config {path}; arguments {vars(args)}")
    return run(copy.deepcopy(cfg), map_index=args.map_index, map_tag=args.map_tag, cat_names=args.cat_names,
               limit=args.limit, nproc=args.nproc, dry_run=args.dry_run, skip_existing=args.skip_existing,
               config_path=path)


if __name__ == '__main__':
    raise SystemExit(main())
