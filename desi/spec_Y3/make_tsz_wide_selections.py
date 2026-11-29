"""
make_tsz_wide_selections.py
Row-aligned selections of the objects kept by the 5-15' stacks, for the 1-6' stacks: does the subset that survives the
wide apertures' mask give the same 1-6' signal as the rest (docs/tsz_wide_hole_results.md, sections 2.2 and 10)?

- ``wide-kept``: the object passes tsz_stack.py's point-source / mask test on the CAP (`diskring`) filtering at
  R = 5-15' on the fiducial y map (`nilc-fid`): ``abs(filtmask[:, -1]) < 1`` (tsz_stack.object_mask; the last
  aperture's count of masked pixels within sqrt(2) x 15' = 21.2', so no pixel of the kSZ mask there; a NaN flag
  fails, as in the stack).
- ``wide-dropped``: its complement over the catalogue rows. The 1-6' stack applies its own keep rule on top (its
  point-source test at 6.34', the Mvir and z ranges, non-finite rows), so the dropped objects it stacks are those
  that pass the 1-6' test but not the 5-15' one.

Written for the data positions (both) and ``random-s1`` (wide-kept only; random-s2 has no 5-15' filtering), in the
format of tsz_selections.py (``keep`` (N,) bool, ``meta`` JSON; read by tsz_stack.py through selection.extra), with
the extra array ``wide_flag`` (the 5-15' last-aperture filtmask, float32).

Checks, all made before anything is written (a failure writes nothing and exits non-zero):
  (i)   rows: the catalogue (read for the stack rule), the 5-15' file, the cross-check files and the 1-6' v2-filter file
        (`DSigma_lensing`) have the same number of rows, and every filtering meta names the same catalogue file
        (realpath), size and mtime, which the catalogue on disk still has (tsz_stack.load_selection checks this
        triple at stack time);
  (ii)  the whole filtmask (every aperture) of the CIB-deprojected y map's 5-15' CAP file and of the central-hole CAP
        files (`diskring_hole1.96`, `diskring_hole2.59`) equals the source file's;
  (iii) the number kept equals the documented count of the 5-15' stacks (config expected_kept), both by the flag
        alone and by the stacks' whole keep rule (tsz_stack.map_masks: the flag, the config's Mvir and z ranges,
        non-finite rows dropped; no outlier cut) on every 5-15' file read;
  (iv)  every wide-kept object passes the 1-6' flag (the v2 filter's last aperture) and the 1-6' stack's whole keep
        rule.

    python -u make_tsz_wide_selections.py -p configs/tsz/wide_selections.yaml [--cat-names ...]
        [--positions data random-s1] [--root ROOT] [--skip-existing] [--dry-run]

``--root`` sends the selections and the summary to another root (a rehearsal); the inputs are always read from
paths.tsz_root. Selection files are never overwritten: an existing one stops the run, unless ``--skip-existing``,
which instead requires its ``keep`` to equal the new one (make_tsz_extra_selections.write_or_check). The summary
``{root}/{output.summary_dir}/wide_selections[_partial].{csv,md,json}`` is refused if it exists, unless
``--skip-existing`` (then replaced). Run from desi/spec_Y3/ in rhliu_tSZ; light enough for a login node (the BGS
catalogues are ~1 GB text files: about a minute each to parse the two columns).
"""
import argparse
import datetime
import json
import os
import sys
from typing import Dict, List, Optional, Sequence

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import tsz_radio  # noqa: E402
import tsz_selections as tsel  # noqa: E402
import tsz_stack as TS  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

KEPT, DROPPED = 'wide-kept', 'wide-dropped'
SEL_NAMES = (KEPT, DROPPED)
RULE = "abs(filtmask[:, -1]) < 1 (tsz_stack.object_mask's point-source / mask test; a NaN flag fails)"


##################################################################################
# The rule

def wide_keep(filtmask_last: np.ndarray) -> np.ndarray:
    """The objects that pass tsz_stack.py's point-source / mask test: ``abs(filtmask[:, -1]) < 1``.

    The same expression as tsz_stack.object_mask (float64, strict ``< 1``), so a NaN flag fails.

    Args:
        filtmask_last: (N,) last-aperture filtmask (count of masked pixels) of a filtering file.

    Returns:
        (N,) bool.
    """
    return np.abs(np.asarray(filtmask_last, dtype=np.float64)) < 1.


def wide_selections(filtmask_last: np.ndarray) -> Dict[str, np.ndarray]:
    """``{wide-kept: keep, wide-dropped: ~keep}`` over the catalogue rows (wide_keep)."""
    keep = wide_keep(filtmask_last)
    return {KEPT: keep, DROPPED: ~keep}


def stack_rule_keep(filtmask_last: np.ndarray, filtmap: np.ndarray, cat: Dict[str, np.ndarray],
                    rule: Dict) -> np.ndarray:
    """The objects a tsz_stack.py run keeps for one map with no selection file and no outlier cut: tsz_stack.map_masks
    with the config's Mvir and z ranges (read from the catalogue) and its drop_nonfinite.

    Args:
        filtmask_last: (N,) last-aperture filtmask.
        filtmap: (N, nRAp) filter values.
        cat: Catalogue columns with 'mvir' and 'z' (N,).
        rule: Config stack_rule (mvir_range, z_range, drop_nonfinite).

    Returns:
        (N,) bool.
    """
    cuts = dict(mvir=cat['mvir'], mvir_range=rule['mvir_range'], z=cat['z'], z_range=rule['z_range'])
    return TS.map_masks(np.asarray(filtmask_last, dtype=np.float64)[None], np.asarray(filtmap, dtype=np.float64)[None],
                        'none', 'per_map', drop_nonfinite=bool(rule.get('drop_nonfinite', True)), **cuts)[0]


##################################################################################
# Inputs

def load_config(path: str) -> Dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    for key in ('output', 'paths', 'data', 'positions', 'filtering', 'stack_rule', 'expected_kept'):
        if key not in cfg:
            raise ValueError(f"{path}: missing section {key!r}")
    for pos, sels in cfg['positions'].items():
        bad = [s for s in sels if s not in SEL_NAMES]
        if bad or KEPT not in sels:
            raise ValueError(f"{path}: positions {pos}: selections must include {KEPT} and be among {SEL_NAMES}")
    return cfg


def read_filtering(path: str) -> Dict:
    """filtmask (N, nRAp), filtmap (N, nRAp) float64, meta and N of a filtering file (tsz_stack's shape checks)."""
    with np.load(path, allow_pickle=False) as f:
        out = {'filtmask': np.asarray(f['filtmask']), 'filtmap': np.asarray(f['filtmap'], dtype=np.float64),
               'meta': json.loads(str(f['meta'])) if 'meta' in f.files else {}}
    n = out['filtmap'].shape[0]
    if out['filtmask'].shape != out['filtmap'].shape:
        raise ValueError(f"{path}: filtmask {out['filtmask'].shape} and filtmap {out['filtmap'].shape} differ")
    if out['meta'].get('n_obj') is not None and int(out['meta']['n_obj']) != n:
        raise ValueError(f"{path}: {n} rows, meta n_obj = {out['meta']['n_obj']}")
    out['N'] = n
    out['path'] = path
    return out


def catalogue_triple(meta: Dict) -> tuple:
    """(realpath, size, mtime) of the catalogue a filtering file was made on (its meta)."""
    return (os.path.realpath(meta['catalogue_file']), float(meta['catalogue_size']), float(meta['catalogue_mtime']))


def disk_triple(path: str) -> tuple:
    st = os.stat(path)
    return (os.path.realpath(path), float(st.st_size), float(st.st_mtime))


def _fmt(template: str, **kw) -> str:
    return os.path.expandvars(template).format(**kw)


def plan(cfg: Dict, root: str, cat_names: Optional[Sequence[str]] = None,
         positions: Optional[Sequence[str]] = None) -> List[Dict]:
    """One entry per (positions, catalogue): input paths, selection names and output paths."""
    d, tr = cfg['data'], cfg['paths']['tsz_root']
    out = []
    for pos, sels in cfg['positions'].items():
        if positions and pos not in positions:
            continue
        for cat in d['cat_names']:
            if cat_names and cat not in cat_names:
                continue
            kw = dict(tsz_root=tr, positions=pos, field=d['field'], filter_cut=d['filter_cut'], cat_name=cat)
            out.append({'positions': pos, 'cat_name': cat, 'selections': list(sels),
                        'wide': _fmt(cfg['filtering']['wide'], **kw),
                        'crosscheck': {k: _fmt(v, **kw) for k, v in cfg['filtering']['crosscheck'].items()},
                        'narrow': _fmt(cfg['filtering']['narrow'], **kw),
                        'expected': cfg['expected_kept'].get(pos, {}).get(cat),
                        'outputs': {s: tsel.selection_path(root, pos, d['field'], d['filter_cut'], cat, s)
                                    for s in sels}})
    return out


##################################################################################
# Checks

def check_entry(e: Dict, cfg: Dict, log=print) -> Dict:
    """Checks (i)-(iv) of one (positions, catalogue) (module docstring); returns the keeps, the checks and the counts.

    Nothing is written. 'ok' is False if any check fails ('failures' says which).
    """
    rule = cfg['stack_rule']
    tag = f"{e['cat_name']}/{e['positions']}"
    fails = []
    wide = read_filtering(e['wide'])
    last = wide['filtmask'][:, -1]
    ref_cat = catalogue_triple(wide['meta'])
    cat_path = wide['meta']['catalogue_file']
    cat = TS.read_catalogue(cat_path, {k: int(v) for k, v in rule['catalogue_columns'].items() if k in ('z', 'mvir')})
    n_cat = len(cat['z'])
    rows = {'catalogue': n_cat, 'wide': wide['N']}
    cats = {'wide': ref_cat}
    disk = disk_triple(cat_path)
    # (ii) the cross-check files, and their stack-rule counts (iii)
    same_mask, n_stack = {}, {'cap_fid': int(stack_rule_keep(last, wide['filtmap'], cat, rule).sum())}
    del wide['filtmap']
    for name, path in e['crosscheck'].items():
        x = read_filtering(path)
        rows[name], cats[name] = x['N'], catalogue_triple(x['meta'])
        same_mask[name] = bool(x['filtmask'].shape == wide['filtmask'].shape
                               and np.array_equal(x['filtmask'], wide['filtmask'], equal_nan=True))
        if x['N'] == n_cat:
            n_stack[name] = int(stack_rule_keep(x['filtmask'][:, -1], x['filtmap'], cat, rule).sum())
        del x
    # (i), (iv) the 1-6' file
    nar = read_filtering(e['narrow'])
    rows['narrow'], cats['narrow'] = nar['N'], catalogue_triple(nar['meta'])
    if len(set(rows.values())) != 1:
        fails.append(f"(i) row counts differ: {rows}")
    if any(c != ref_cat for c in cats.values()) or disk != ref_cat:
        fails.append(f"(i) catalogue file/size/mtime differ: filtering metas {cats}, on disk {disk}")
    bad_mask = [k for k, v in same_mask.items() if not v]
    if bad_mask:
        fails.append(f"(ii) filtmask differs from {e['wide']} in {bad_mask}")
    sels = wide_selections(last)
    keep = sels[KEPT]
    n_flag = int(keep.sum())
    if e['expected'] is None:
        fails.append(f"(iii) no expected count for {tag} in the config")
    else:
        if n_flag != int(e['expected']):
            fails.append(f"(iii) {n_flag} kept by the flag, documented {e['expected']}")
        off = {k: v for k, v in n_stack.items() if v != int(e['expected'])}
        if off:
            fails.append(f"(iii) stack-rule counts {off} differ from the documented {e['expected']}")
    narrow_flag = wide_keep(nar['filtmask'][:, -1])
    narrow_stack = stack_rule_keep(nar['filtmask'][:, -1], nar['filtmap'], cat, rule) if nar['N'] == n_cat else None
    n_not_flag = int(np.sum(keep & ~narrow_flag)) if nar['N'] == n_cat else None
    n_not_stack = int(np.sum(keep & ~narrow_stack)) if narrow_stack is not None else None
    if n_not_flag != 0 or n_not_stack != 0:
        fails.append(f"(iv) wide-kept objects failing the 1-6' flag: {n_not_flag}, the 1-6' stack rule: {n_not_stack}")
    counts = {'n_obj': n_cat, 'n_wide_flag_kept': n_flag, 'n_expected': e['expected'],
              **{f'n_stack_rule_5-15_{k}': v for k, v in n_stack.items()},
              'n_narrow_flag_kept': int(narrow_flag.sum()) if nar['N'] == n_cat else None,
              'n_narrow_stack_kept': int(narrow_stack.sum()) if narrow_stack is not None else None,
              'n_kept_failing_narrow_flag': n_not_flag, 'n_kept_failing_narrow_stack': n_not_stack}
    if narrow_stack is not None:
        counts['n_kept_in_narrow_stack'] = int(np.sum(keep & narrow_stack))
        counts['n_dropped_in_narrow_stack'] = int(np.sum(~keep & narrow_stack))
    checks = {'i_rows': rows, 'i_catalogue': {k: list(v) for k, v in cats.items()}, 'i_catalogue_on_disk': list(disk),
              'ii_same_filtmask': same_mask, 'iii_counts': {'flag': n_flag, 'stack_rule': n_stack,
                                                            'expected': e['expected']},
              'iv_kept_failing_narrow': {'flag': n_not_flag, 'stack_rule': n_not_stack}}
    log(f"[wide] {tag}: rows {rows}; filtmask identical {same_mask}; kept by the flag {n_flag}, by the 5-15' stack rule "
        f"{n_stack}, documented {e['expected']}; 1-6' kept (flag / stack rule) {counts['n_narrow_flag_kept']} / "
        f"{counts['n_narrow_stack_kept']}; wide-kept failing the 1-6' flag / stack rule {n_not_flag} / {n_not_stack}"
        + ('' if not fails else f"\n[wide] {tag}: FAILED: " + '; '.join(fails)))
    return {'entry': e, 'selections': sels, 'flag': last.astype(np.float32), 'checks': checks, 'counts': counts,
            'catalogue': {'catalogue_file': cat_path, 'catalogue_size': int(ref_cat[1]),
                          'catalogue_mtime': float(ref_cat[2])},
            'source_meta': {k: wide['meta'].get(k) for k in ('filterType', 'map_tag', 'mask_path', 'mask_tag',
                                                              'RApArcmin', 'git_commit', 'timestamp')},
            'ok': not fails, 'failures': fails}


##################################################################################
# Run

def selection_meta(r: Dict, sel: str, config_path: str) -> Dict:
    e = r['entry']
    definition = (f"the object passes the 5-15' stacks' point-source / mask test, {RULE}, on the CAP (diskring) "
                  f"filtering at R = 5-15' (fiducial y map): no masked pixel of the kSZ mask within sqrt(2) x 15' = "
                  f"21.2'" if sel == KEPT else
                  f"the complement of {KEPT} over the catalogue rows (the 1-6' stack applies its own keep rule on top)")
    return dict(r['catalogue'], sel_name=sel, definition=definition, rule=RULE, positions=e['positions'],
                cat_name=e['cat_name'], source_filtering=e['wide'], source_meta=r['source_meta'],
                crosscheck_filtering=e['crosscheck'], narrow_filtering=e['narrow'], checks=r['checks'],
                counts=r['counts'], config=os.path.abspath(config_path))


def run(cfg: Dict, config_path: str, root: Optional[str] = None, cat_names: Optional[Sequence[str]] = None,
        positions: Optional[Sequence[str]] = None, skip_existing: bool = False, dry_run: bool = False,
        log=print) -> List[Dict]:
    """Make, check and write the selections (module docstring); returns the summary rows ([] for a dry run).

    Raises:
        RuntimeError: If a check fails (nothing is written).
        FileExistsError: If an output exists (without skip_existing).
    """
    from make_tsz_extra_selections import write_or_check, write_json_atomic
    root = root or cfg['output']['root']
    partial = bool(cat_names or positions)
    stem = os.path.join(root, cfg['output'].get('summary_dir', 'selections/summary/wide'),
                        'wide_selections' + ('_partial' if partial else ''))
    entries = plan(cfg, root, cat_names, positions)
    for e in entries:
        for p in e['outputs'].values():
            check_inside(p, root)
    for ext in ('.csv', '.md', '.json'):
        check_inside(stem + ext, root)
    log(f"[wide] {len(entries)} (positions, catalogue) entries; inputs from {cfg['paths']['tsz_root']}; outputs under "
        f"{root}; summary {stem}.{{csv,md,json}}")
    if dry_run:
        for e in entries:
            log(f"[wide] {e['cat_name']}/{e['positions']}: expected kept {e['expected']}")
            for p in [e['wide'], *e['crosscheck'].values(), e['narrow']]:
                log(f"    [{'EXISTS' if os.path.isfile(p) else 'MISSING'}] {p}")
            for s, p in e['outputs'].items():
                log(f"    -> {s}: {p}{'   (EXISTS)' if os.path.exists(p) else ''}")
        return []
    if not skip_existing:
        existing = [p for e in entries for p in e['outputs'].values() if os.path.exists(p)]
        existing += [stem + x for x in ('.csv', '.md', '.json') if os.path.exists(stem + x)]
        if existing:
            raise FileExistsError(f"[wide] outputs exist, nothing written (use --skip-existing to check and keep "
                                  f"them): {existing}")
    results = [check_entry(e, cfg, log) for e in entries]
    failed = [f"{r['entry']['cat_name']}/{r['entry']['positions']}: {r['failures']}" for r in results if not r['ok']]
    if failed:
        raise RuntimeError("[wide] checks failed, nothing written: " + ' | '.join(failed))
    prov = tsel.code_provenance(config_path)
    prov['make_tsz_wide_selections.py'] = tsz_radio.file_info(os.path.abspath(__file__), checksum=True)
    rows = []
    for r in results:
        e = r['entry']
        for s in e['selections']:
            out = write_or_check(e['outputs'][s], root, r['selections'][s], selection_meta(r, s, config_path), prov,
                                 skip_existing, wide_flag=r['flag'])
            rows.append({'cat_name': e['cat_name'], 'positions': e['positions'], 'selection': s,
                         'n_obj': out['n_obj'], 'n_keep': out['n_keep'], 'fraction_kept': out['n_keep'] / out['n_obj'],
                         **{k: v for k, v in r['counts'].items() if k != 'n_obj'}, 'path': e['outputs'][s]})
            log(f"[wide] {e['cat_name']}/{e['positions']} {s}: {out['n_keep']} of {out['n_obj']} -> {e['outputs'][s]}")
    from tsz_pilot_summary import write_table  # lazy: it imports matplotlib and tsz_stack
    exact = [{k: str(v) if isinstance(v, (int, np.integer)) and not isinstance(v, bool) else v for k, v in r.items()}
             for r in rows]   # write_table prints numbers with 6 significant digits: counts as text, exact
    write_table(exact, stem, root,
                note=(f"Wide-aperture selections (make_tsz_wide_selections.py, {datetime.date.today().isoformat()}; "
                      f"config {os.path.abspath(config_path)}): {KEPT} = {RULE} on the 5-15' CAP filtering of the "
                      f"fiducial y map, {DROPPED} its complement. n_keep: catalogue rows in the selection; n_stack_rule_*: "
                      f"objects the 5-15' stacks keep (flag, Mvir and z ranges, finite rows) per 5-15' file; "
                      f"n_narrow_*: the same at 1-6' (v2 filter); n_kept_in_narrow_stack / n_dropped_in_narrow_stack: "
                      f"the objects of each selection the 1-6' stack will use."))
    write_json_atomic(stem + '.json', root, {'rows': rows, 'checks': {f"{r['entry']['cat_name']}/{r['entry']['positions']}":
                                                                      r['checks'] for r in results},
                                             'config': os.path.abspath(config_path), 'code': prov,
                                             'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'})
    log(f"[wide] summary -> {stem}.{{csv,md,json}}")
    return rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--cat-names', nargs='+', default=None)
    ap.add_argument('--positions', nargs='+', default=None)
    ap.add_argument('--root', default=None, help='write the selections and the summary here (rehearsal)')
    ap.add_argument('--skip-existing', action='store_true')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)
    cfg = load_config(a.path2config)
    run(cfg, a.path2config, a.root, a.cat_names, a.positions, a.skip_existing, a.dry_run)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
