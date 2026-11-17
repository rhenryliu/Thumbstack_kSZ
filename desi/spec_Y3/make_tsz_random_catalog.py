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
"""

import argparse
import datetime
import json
import os
from typing import List, Optional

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
        (ThumbStack cat_dir of the subsample) and n_random (None: the data catalogue's length).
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
    plan = []
    for cat_name in (cat_names if cat_names is not None else data['cat_names']):
        plan.append(dict(cat_name=cat_name, seed=pos['seed'], n_random=n_random, cat_dir=cat_dir,
                         source_file=os.path.join(pos['source_cat_dir'], cat_name, src_fn),
                         data_file=os.path.join(data['cat_dir'], cat_name, cat_fn),
                         target_file=os.path.join(cat_dir, cat_name, cat_fn)))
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
    if entry['n_random'] is not None:
        want['n_random'] = int(entry['n_random'])
    else:
        want['n_random_rule'] = 'n_data'
    got = {k: meta.get(k) for k in want}
    if got != want:
        raise ValueError(f"{target} was drawn as {got}, the config asks for {want}")
    if not os.path.isfile(target + '.rows.npy'):
        raise ValueError(f"{target} exists without its row indices {target}.rows.npy")
    return True


def make_random_catalogue(entry: dict, root: str) -> dict:
    """Draw and write one random catalogue and its sidecar; returns the sidecar dict."""
    n_source = count_lines(entry['source_file'])
    n_data = count_lines(entry['data_file'])
    n_random = n_data if entry['n_random'] is None else int(entry['n_random'])
    rows = draw_rows(n_source, n_random, entry['seed'])
    n_written = subsample_lines(entry['source_file'], entry['target_file'], rows, root)
    rows_file = entry['target_file'] + '.rows.npy'
    tmp = f"{rows_file}.tmp-{os.getpid()}"
    check_inside(tmp, root)
    with open(tmp, 'wb') as f:
        np.save(f, rows)
    os.replace(tmp, rows_file)
    st = os.stat(entry['source_file'])
    meta = dict(seed=entry['seed'], n_random=n_written,
                n_random_rule='n_data' if entry['n_random'] is None else 'config',
                source_file=entry['source_file'], n_source_rows=n_source,
                source_size=int(st.st_size), source_mtime=float(st.st_mtime), rows_file=rows_file,
                data_file=entry['data_file'], n_data_rows=n_data,
                timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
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
