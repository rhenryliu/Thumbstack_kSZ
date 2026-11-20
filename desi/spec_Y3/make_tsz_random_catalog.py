"""
make_tsz_random_catalog.py
Random-position catalogues for the tSZ null: a seeded subsample of the existing kSZ randoms.

For each catalogue of a tSZ config with ``positions.type: random``, draws ``n_random`` rows
(default: the data catalogue's length) without replacement from the ThumbStack random catalogue
``{positions.source_cat_dir}{cat_name}/{positions.source_cat_fn}``, keeps them in file order and
copies them verbatim to ``{output.root}/catalogues/random-s{seed}/{cat_name}/{data.cat_fn}``, with a
JSON sidecar (``.json`` appended) recording the source (path, size, mtime), the seed and the row
counts, and the drawn row indices (``.rows.npy`` appended), so the draw is on disk and does not
depend on numpy's Generator.choice staying the same. The files are
read line by line, never loaded whole (the BGS randoms are 8.5 GB of text).

    python -u make_tsz_random_catalog.py -p configs/tsz/pilot_random_LRG_z1.yaml [--if-needed] [--dry-run]

``--if-needed`` keeps an existing catalogue whose sidecar matches (seed, source path, size and
mtime, n_random) and raises if it does not; without it the catalogue is redrawn (temp file, then replace). For a config
with data positions there is nothing to do. Run it in a job: it streams through the source file
twice (count, then copy).

More random positions, disjoint from earlier draws (both keys optional; without them the draw is the
one above, unchanged):

- ``positions.n_random_multiple: k`` draws k times the data catalogue's length (not with ``n_random``);
- ``positions.exclude: [{seed: 1}, ...]`` (each entry ``seed`` and optional ``label``, i.e. a positions
  tag ``random-[{label}-]s{seed}``) leaves out the source rows of those earlier draws, read from their
  ``.rows.npy`` under ``{output.root}/catalogues/{tag}/{cat_name}/``. Each earlier draw's sidecar must
  record the same source file (path, size, mtime and row count) and the same data file, and its row
  file as many rows as it says. The new rows are drawn uniformly without replacement from the rows
  left (``draw_rows_excluding``: the same Generator call as ``draw_rows`` on the list of the rows left,
  so with nothing excluded the two draws are identical), and are checked to be disjoint from every
  excluded set before anything is written (and again by ``--if-needed``). The sidecar records
  ``n_random_rule: 'n_data_multiple'``, ``n_random_multiple``, the excluded sets (tag, rows file, row
  count) and ``n_excluded_rows``.

Sidecars written since then also record the data file's ``data_size`` and ``data_mtime``; where a
sidecar has them, ``--if-needed`` and the exclusion check compare them (and the path) with the data
file as it is now, and older sidecars are accepted as before. With ``n_random_multiple``, n_random
must equal the multiple times the sidecar's ``n_data_rows``, and an excluded draw's ``n_data_rows``
must equal the data rows of the new draw.
"""

import argparse
import datetime
import json
import os
from typing import List, Optional, Tuple

import numpy as np
import yaml

from tsz_maps import check_inside, positions_tag, random_catalogue_dir

CHUNK_BYTES = 1 << 26


def count_lines(path: str) -> int:
    """Number of lines of a text file (a last line without a newline counts)."""
    n, last = 0, b'\n'
    with open(path, 'rb') as f:
        while True:
            chunk = f.read(CHUNK_BYTES)
            if not chunk:
                break
            n += chunk.count(b'\n')
            last = chunk[-1:]
    return n + (last != b'\n')


def draw_rows(n_total: int, n: int, seed: int) -> np.ndarray:
    """Sorted row indices of a uniform draw of *n* of *n_total* rows without replacement.

    Raises:
        ValueError: If n is not in [1, n_total].
    """
    if not 0 < n <= n_total:
        raise ValueError(f"cannot draw {n} rows from {n_total}")
    return np.sort(np.random.default_rng(seed).choice(n_total, size=n, replace=False))


def draw_rows_excluding(n_total: int, n: int, seed: int, exclude: Optional[np.ndarray] = None) -> np.ndarray:
    """Sorted row indices of a uniform draw of *n* rows without replacement from the rows of
    0..n_total-1 that are not in *exclude*.

    The draw is ``default_rng(seed).choice(len(left), n, replace=False)`` mapped onto the sorted list
    of the rows left, so with nothing excluded it equals ``draw_rows(n_total, n, seed)``.

    Args:
        n_total: Rows of the source file.
        n: Rows to draw.
        seed: Seed of the Generator.
        exclude: Row indices to leave out (any order; repeats allowed).

    Returns:
        (n,) sorted int64 row indices, none of them in *exclude*.

    Raises:
        ValueError: If an excluded row is outside [0, n_total), if n is not in [1, number of rows
            left], or if the draw is not disjoint from *exclude* (a bug, checked anyway).
    """
    exclude = np.unique(np.asarray([] if exclude is None else exclude, dtype=np.int64))
    if exclude.size and (exclude[0] < 0 or exclude[-1] >= n_total):
        raise ValueError(f"excluded rows outside [0, {n_total})")
    left = np.setdiff1d(np.arange(n_total, dtype=np.int64), exclude, assume_unique=True)
    if not 0 < n <= len(left):
        raise ValueError(f"cannot draw {n} rows from the {len(left)} of {n_total} rows left after excluding "
                         f"{exclude.size}")
    rows = np.sort(left[np.random.default_rng(seed).choice(len(left), size=n, replace=False)])
    check_disjoint(rows, exclude, 'the new draw')
    return rows


def check_disjoint(rows: np.ndarray, exclude: np.ndarray, what: str) -> None:
    """Raise ValueError if *rows* share any index with *exclude*."""
    common = np.intersect1d(rows, exclude)
    if common.size:
        raise ValueError(f"{what} shares {common.size} rows with the excluded draws (first {common[:5].tolist()})")


def excluded_tag(spec: dict) -> str:
    """Positions tag of one ``positions.exclude`` entry ({seed, label?})."""
    if not isinstance(spec, dict) or set(spec) - {'seed', 'label'}:
        raise ValueError(f"positions.exclude entries are {{seed, label}} dicts, got {spec!r}")
    return positions_tag({'type': 'random', 'seed': spec.get('seed'), 'label': spec.get('label')})


def check_data_identity(meta: dict, data_file: str, what: str) -> None:
    """The data file of a sidecar that records its size and mtime (sidecars written since the
    more-randoms unit) must be *data_file* as it is now; older sidecars are not checked.

    Raises:
        ValueError: If the recorded path, size or mtime differs from *data_file* now.
    """
    if 'data_size' not in meta and 'data_mtime' not in meta:
        return
    st = os.stat(data_file)
    want = {'data_file': data_file, 'data_size': int(st.st_size), 'data_mtime': float(st.st_mtime)}
    got = {k: meta.get(k) for k in want}
    if got != want:
        raise ValueError(f"{what} was drawn for the data file {got}, which is now {want}")


def check_multiple(meta: dict, what: str, n_data: Optional[int] = None) -> None:
    """For a sidecar with ``n_random_multiple``: n_random equals the multiple times its n_data_rows,
    and that row count equals *n_data* (the data catalogue's rows, where already counted).

    Raises:
        ValueError: On either mismatch.
    """
    k = meta.get('n_random_multiple')
    if k is None:
        return
    if meta.get('n_data_rows') is None or meta.get('n_random') != int(k) * int(meta['n_data_rows']):
        raise ValueError(f"{what}: n_random {meta.get('n_random')} is not {k} x n_data_rows "
                         f"{meta.get('n_data_rows')}")
    if n_data is not None and int(meta['n_data_rows']) != int(n_data):
        raise ValueError(f"{what}: drawn for {meta['n_data_rows']} data rows, the data catalogue has {n_data}")


def load_excluded(entry: dict, n_source: Optional[int] = None,
                  n_data: Optional[int] = None) -> Tuple[np.ndarray, List[dict]]:
    """Rows of the earlier draws to exclude for one catalogue, after checking each draw's identity.

    Args:
        entry: One random_plan entry with ``exclude`` (list of {tag, target_file}).
        n_source: Rows of the source file, if counted (checked against each sidecar).
        n_data: Rows of the data catalogue, if counted (checked against each sidecar's
            n_data_rows).

    Returns:
        The concatenated row indices and, per excluded set, a record for the new sidecar.

    Raises:
        ValueError: If an excluded draw is missing, was drawn from another source file (path, size,
            mtime or row count) or for another data file, or its row file disagrees with its sidecar.
    """
    st = os.stat(entry['source_file'])
    rows_all, records = [], []
    for ex in entry.get('exclude') or []:
        target = ex['target_file']
        try:
            with open(target + '.json') as f:
                meta = json.load(f)
            rows = np.load(target + '.rows.npy')
        except (OSError, ValueError) as e:
            raise ValueError(f"excluded draw {ex['tag']} of {entry['cat_name']}: cannot read {target}.json / "
                             f".rows.npy: {e}")
        want = {'source_file': entry['source_file'], 'source_size': int(st.st_size),
                'source_mtime': float(st.st_mtime), 'data_file': entry['data_file']}
        got = {k: meta.get(k) for k in want}
        if got != want:
            raise ValueError(f"excluded draw {ex['tag']} of {entry['cat_name']} was made from {got}, this draw "
                             f"uses {want}")
        if n_source is not None and meta.get('n_source_rows') != n_source:
            raise ValueError(f"excluded draw {ex['tag']}: {meta.get('n_source_rows')} source rows in its sidecar, "
                             f"{n_source} counted now")
        if n_data is not None and meta.get('n_data_rows') is not None and int(meta['n_data_rows']) != int(n_data):
            raise ValueError(f"excluded draw {ex['tag']}: drawn for {meta['n_data_rows']} data rows, the data "
                             f"catalogue has {n_data}")
        check_data_identity(meta, entry['data_file'], f"excluded draw {ex['tag']} of {entry['cat_name']}")
        check_multiple(meta, f"excluded draw {ex['tag']} of {entry['cat_name']}")
        if rows.ndim != 1 or len(rows) != meta.get('n_random') or np.any(np.diff(rows) <= 0):
            raise ValueError(f"excluded draw {ex['tag']}: {target}.rows.npy has {rows.shape} rows (strictly "
                             f"increasing expected), its sidecar n_random = {meta.get('n_random')}")
        rows_all.append(rows.astype(np.int64))
        records.append({'tag': ex['tag'], 'target_file': target, 'rows_file': target + '.rows.npy',
                        'n_rows': int(len(rows)), 'seed': meta.get('seed')})
    return (np.concatenate(rows_all) if rows_all else np.zeros(0, np.int64)), records


def subsample_lines(src: str, dst: str, rows: np.ndarray, root: str) -> int:
    """Copy the lines *rows* (sorted indices) of *src* to *dst*, verbatim, via a temp file.

    Args:
        src: Source text file.
        dst: Output file; must lie inside *root*.
        rows: Strictly increasing row indices.
        root: Output root (writes outside it are refused).

    Returns:
        Number of lines written.

    Raises:
        ValueError: If dst is outside root, rows are not increasing, or src has too few lines.
    """
    check_inside(dst, root)
    if np.any(np.diff(rows) <= 0):
        raise ValueError("rows must be strictly increasing")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = f"{dst}.tmp-{os.getpid()}"
    k, n_rows = 0, len(rows)
    with open(src, 'rb') as fin, open(tmp, 'wb') as fout:
        for i, line in enumerate(fin):
            if k == n_rows:
                break
            if i == rows[k]:
                fout.write(line if line.endswith(b'\n') else line + b'\n')
                k += 1
    if k != n_rows:
        os.replace(tmp, tmp + '.incomplete')
        raise ValueError(f"{src} has fewer than {rows[-1] + 1} lines")
    os.replace(tmp, dst)
    return k


def random_plan(cfg: dict, cat_names: Optional[List[str]] = None) -> List[dict]:
    """Files and draw of each random catalogue of a config (empty for data positions).

    Returns:
        One dict per catalogue: cat_name, seed, source_file, data_file, target_file, cat_dir
        (ThumbStack cat_dir of the subsample) and n_random (None: the data catalogue's length);
        with ``positions.n_random_multiple`` or ``positions.exclude`` (module docstring) also
        n_random_multiple and exclude (list of {tag, target_file}).

    Raises:
        ValueError: If n_random and n_random_multiple are both given, the multiple is not a
            positive integer, or an excluded set is this set itself.
    """
    pos = cfg.get('positions', {'type': 'data'})
    if positions_tag(pos) == 'data':
        return []
    data = cfg['data']
    field, filter_cut = data['field'], data['filter_cut']
    cat_fn = data['cat_fn'].format(field=field, filter_cut=filter_cut)
    src_fn = pos.get('source_cat_fn', data['cat_fn']).format(field=field, filter_cut=filter_cut)
    cat_dir = random_catalogue_dir(cfg['output']['root'], pos['seed'], pos.get('label'))
    n_random = pos.get('n_random')
    multiple, exclude = pos.get('n_random_multiple'), pos.get('exclude')
    extended = multiple is not None or exclude is not None
    if extended:
        if multiple is not None and n_random is not None:
            raise ValueError("give positions.n_random or positions.n_random_multiple, not both")
        if multiple is not None and (isinstance(multiple, bool) or not isinstance(multiple, int) or multiple < 1):
            raise ValueError(f"positions.n_random_multiple must be a positive integer, got {multiple!r}")
        ex_tags = [excluded_tag(e) for e in (exclude or [])]
        if positions_tag(pos) in ex_tags:
            raise ValueError(f"positions.exclude lists the set being drawn ({positions_tag(pos)})")
    plan = []
    for cat_name in (cat_names if cat_names is not None else data['cat_names']):
        plan.append(dict(cat_name=cat_name, seed=pos['seed'], n_random=n_random, cat_dir=cat_dir,
                         source_file=os.path.join(pos['source_cat_dir'], cat_name, src_fn),
                         data_file=os.path.join(data['cat_dir'], cat_name, cat_fn),
                         target_file=os.path.join(cat_dir, cat_name, cat_fn)))
        if extended:
            plan[-1].update(n_random_multiple=multiple, exclude=[
                {'tag': t, 'target_file': os.path.join(cfg['output']['root'], 'catalogues', t, cat_name, cat_fn)}
                for t in ex_tags])
    return plan


def sidecar_matches(entry: dict) -> bool:
    """True if the target catalogue exists with a sidecar of the same seed, source (path, size and
    mtime) and n_random, and its row indices are on disk.

    Raises:
        ValueError: If the target exists but its sidecar or row file is missing, or they record
            another draw or another source file.
    """
    target = entry['target_file']
    if not os.path.exists(target):
        return False
    try:
        with open(target + '.json') as f:
            meta = json.load(f)
    except (OSError, ValueError) as e:
        raise ValueError(f"{target} exists without a readable sidecar: {e}")
    st = os.stat(entry['source_file'])
    want = {'seed': entry['seed'], 'source_file': entry['source_file'],
            'source_size': int(st.st_size), 'source_mtime': float(st.st_mtime)}
    if entry.get('n_random_multiple') is not None:
        want.update(n_random_rule='n_data_multiple', n_random_multiple=int(entry['n_random_multiple']))
    elif entry['n_random'] is not None:
        want['n_random'] = int(entry['n_random'])
    else:
        want['n_random_rule'] = 'n_data'
    if 'exclude' in entry:
        want['exclude_tags'] = [e['tag'] for e in entry['exclude']]
    got = {k: meta.get(k) for k in want}
    if got != want:
        raise ValueError(f"{target} was drawn as {got}, the config asks for {want}")
    if not os.path.isfile(target + '.rows.npy'):
        raise ValueError(f"{target} exists without its row indices {target}.rows.npy")
    check_data_identity(meta, entry['data_file'], target)   # only sidecars that record it
    check_multiple(meta, target)
    if entry.get('exclude'):   # the excluded draws as they are now: same source, still disjoint
        excluded, _ = load_excluded(entry, meta.get('n_source_rows'), meta.get('n_data_rows'))
        rows = np.load(target + '.rows.npy')
        if len(rows) != meta.get('n_random'):
            raise ValueError(f"{target}.rows.npy has {len(rows)} rows, its sidecar n_random = {meta.get('n_random')}")
        check_disjoint(rows, excluded, target)
    return True


def make_random_catalogue(entry: dict, root: str) -> dict:
    """Draw and write one random catalogue and its sidecar; returns the sidecar dict."""
    n_source = count_lines(entry['source_file'])
    n_data = count_lines(entry['data_file'])
    extended = 'exclude' in entry or entry.get('n_random_multiple') is not None
    if entry.get('n_random_multiple') is not None:
        n_random = int(entry['n_random_multiple']) * n_data
    else:
        n_random = n_data if entry['n_random'] is None else int(entry['n_random'])
    if extended:
        excluded, ex_records = load_excluded(entry, n_source, n_data)
        rows = draw_rows_excluding(n_source, n_random, entry['seed'], excluded)
    else:
        rows = draw_rows(n_source, n_random, entry['seed'])
    n_written = subsample_lines(entry['source_file'], entry['target_file'], rows, root)
    rows_file = entry['target_file'] + '.rows.npy'
    tmp = f"{rows_file}.tmp-{os.getpid()}"
    check_inside(tmp, root)
    with open(tmp, 'wb') as f:
        np.save(f, rows)
    os.replace(tmp, rows_file)
    st = os.stat(entry['source_file'])
    st_data = os.stat(entry['data_file'])
    meta = dict(seed=entry['seed'], n_random=n_written,
                n_random_rule='n_data' if entry['n_random'] is None else 'config',
                source_file=entry['source_file'], n_source_rows=n_source,
                source_size=int(st.st_size), source_mtime=float(st.st_mtime), rows_file=rows_file,
                data_file=entry['data_file'], n_data_rows=n_data,
                data_size=int(st_data.st_size), data_mtime=float(st_data.st_mtime),
                timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
    if entry.get('n_random_multiple') is not None:
        meta.update(n_random_rule='n_data_multiple', n_random_multiple=int(entry['n_random_multiple']))
    if extended:
        meta.update(exclude_tags=[e['tag'] for e in entry.get('exclude') or []], exclude=ex_records,
                    n_excluded_rows=int(np.unique(excluded).size), disjoint_checked=True)
    tmp = f"{entry['target_file']}.json.tmp-{os.getpid()}"
    check_inside(tmp, root)
    with open(tmp, 'w') as f:
        json.dump(meta, f, indent=1)
    os.replace(tmp, entry['target_file'] + '.json')
    return meta


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    parser.add_argument('-p', '--path2config', required=True, help='tSZ config (configs/tsz/*.yaml)')
    parser.add_argument('--cat-names', nargs='+', default=None, help='override data.cat_names')
    parser.add_argument('--if-needed', action='store_true', help='keep a matching existing catalogue')
    parser.add_argument('--dry-run', action='store_true', help='print the files and exit')
    args = parser.parse_args(argv)
    with open(args.path2config) as f:
        cfg = yaml.safe_load(f)
    plan = random_plan(cfg, args.cat_names)
    if not plan:
        print(f"positions: data in {args.path2config}; no random catalogue to make")
        return 0
    root = cfg['output']['root']
    for entry in plan:
        for key in ('source_file', 'data_file'):
            print(f"[{'EXISTS' if os.path.isfile(entry[key]) else 'MISSING'}] {key}: {entry[key]}")
        print(f"[{'EXISTS' if os.path.isfile(entry['target_file']) else 'NEW'}] target_file: {entry['target_file']}")
        if entry.get('n_random_multiple') is not None:
            print(f"    n_random: {entry['n_random_multiple']} x the data catalogue's rows")
        for ex in entry.get('exclude') or []:
            rows_file = ex['target_file'] + '.rows.npy'
            print(f"    [{'EXISTS' if os.path.isfile(rows_file) else 'MISSING'}] exclude {ex['tag']}: {rows_file}")
        if args.dry_run:
            continue
        if args.if_needed and sidecar_matches(entry):
            print(f"kept {entry['target_file']}")
            continue
        meta = make_random_catalogue(entry, root)
        print(f"wrote {entry['target_file']}: {meta['n_random']} of {meta['n_source_rows']} rows, seed {meta['seed']}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
