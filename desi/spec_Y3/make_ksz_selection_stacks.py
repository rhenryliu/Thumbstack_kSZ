"""
make_ksz_selection_stacks.py
The production kSZ stacking (make_stacks_yaml.py, run unchanged) on a row-aligned sub-sample selection of the tSZ
pipeline (tsz_selections.py), e.g. the galaxies of a lensing measurement (des-paired, hsc-paired). In this process
ThumbStack.catalogMask is wrapped so that every mask the stacking takes (the profile, the bootstrap and the velocity
shuffles) also requires the selection, passed as catalogMask's extraSelection: before the outlier rejection, as for a
stack of the sub-sample alone.

make_stacks_yaml.py reloads thumbstack on import (importlib.reload), which re-executes the module and would drop a
wrapper put on the class beforehand (a first version replaced importlib.reload, but `from universe import *` brings
the real reload back: its stacks of job 61503858 had no selection). So the wrapper is installed by an import hook: a
meta-path finder whose loader executes thumbstack.py and then wraps ThumbStack.catalogMask, on the first import and on
every reload. The first call of the wrapped mask logs how many objects it keeps, so each log shows that the selection
took effect; --selection none must reproduce the production profile exactly.

    python -u make_ksz_selection_stacks.py --selection SELECTION.npz|none -p CONFIG [make_stacks_yaml.py options]

CONFIG must name one catalogue, read existing per-object filtering (stack.filtering_dir, save: false), and write
outside the production kSZ folder and the filtering folder (data.output_dir may not be, contain or lie inside
either); the selection must have been made for that catalogue (path, size and mtime are checked) and have its number
of rows. The driver's --field, --filter-cut, --cat-type and --cat-names overrides are refused (the selection is
checked against the config's catalogue).
"""
import argparse
import importlib.abc
import importlib.machinery
import os
import runpy
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVER = os.path.join(HERE, 'make_stacks_yaml.py')
LIBRARY = '/global/homes/r/rhliu/projects/repos/ThumbStack_kSZ/'   # the path make_stacks_yaml.py appends
PROTECTED = '/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing'   # production
OVERRIDES = ('--field', '--filter-cut', '--filter_cut', '--cat-type', '--cat_type', '--cat-names', '--cat_names')


def catalogue_path(cfg: dict) -> str:
    """The ThumbStack catalogue make_stacks_yaml.py reads for the config's single catalogue."""
    d = cfg['data']
    if len(d['cat_names']) != 1:
        raise ValueError(f"the config must name one catalogue, got {d['cat_names']}")
    cat_dir = d['cat_dir'].format(cat_type=d['cat_type'])
    return os.path.join(cat_dir, d['cat_names'][0], d['cat_fn'].format(field=d['field'], filter_cut=d['filter_cut']))


def check_output_dir(cfg: dict) -> None:
    """Refuse a config that does not read existing filtering, or whose output folder is, contains or lies inside
    the production kSZ folder or the filtering folder."""
    stack = cfg.get('stack') or {}
    if not stack.get('filtering_dir') or stack.get('save', False):
        raise ValueError('a selection stack needs stack.filtering_dir and save: false')
    out = os.path.realpath(cfg['data']['output_dir'])
    fparent = os.path.realpath(os.path.dirname(stack['filtering_dir'].rstrip('/')))
    for p in (os.path.realpath(PROTECTED), fparent):
        if os.path.commonpath([out, p]) in (out, p):
            raise ValueError(f"output_dir {out} is, contains or lies inside {p}")


def wrap(module, keep) -> None:
    """Wrap module.ThumbStack.catalogMask so that every mask also requires the selection *keep*."""
    original = module.ThumbStack.catalogMask
    state = {'logged': False}

    def catalogMask(self, *args, extraSelection=1., **kwargs):
        if keep is not None and keep.size != self.Catalog.nObj:
            raise ValueError(f"the selection has {keep.size} rows, the catalogue {self.Catalog.nObj}")
        sel = extraSelection if keep is None else extraSelection * keep
        mask = original(self, *args, extraSelection=sel, **kwargs)
        if not state['logged']:
            state['logged'] = True
            print(f"[ksz-selection] first catalogMask call (outlierReject={kwargs.get('outlierReject', True)}): "
                  f"{int(np.sum(mask))} of {len(mask)} objects kept", flush=True)
        return mask

    catalogMask.wrapped_by = 'make_ksz_selection_stacks'
    module.ThumbStack.catalogMask = catalogMask


class _Loader(importlib.abc.Loader):
    def __init__(self, inner, keep):
        self.inner, self.keep = inner, keep

    def create_module(self, spec):
        return self.inner.create_module(spec)

    def exec_module(self, module):
        self.inner.exec_module(module)
        wrap(module, self.keep)


class _Finder(importlib.abc.MetaPathFinder):
    """Finds thumbstack as the path finder would and executes it through _Loader (imports and reloads)."""

    def __init__(self, keep):
        self.keep = keep

    def find_spec(self, name, path=None, target=None):
        if name != 'thumbstack':
            return None
        spec = importlib.machinery.PathFinder.find_spec(name, path)
        if spec is not None:
            spec.loader = _Loader(spec.loader, self.keep)
        return spec


def install(keep) -> None:
    """Install the import hook that wraps ThumbStack.catalogMask with the selection."""
    if LIBRARY not in sys.path:
        sys.path.append(LIBRARY)
    if 'thumbstack' in sys.modules:
        raise RuntimeError('thumbstack was imported before the hook was installed')
    sys.meta_path.insert(0, _Finder(keep))
    import thumbstack
    if getattr(thumbstack.ThumbStack.catalogMask, 'wrapped_by', None) != 'make_ksz_selection_stacks':
        raise RuntimeError('the import hook did not wrap ThumbStack.catalogMask')
    print(f"[ksz-selection] thumbstack {thumbstack.__file__}: catalogMask wrapped on import and on every reload "
          f"({'no selection' if keep is None else f'{int(keep.sum())} of {keep.size} rows selected'})")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[2], add_help=True)
    p.add_argument('--selection', required=True, help="selection .npz (tsz_selections.py) or 'none'")
    p.add_argument('-p', '--path2config', required=True)
    a, rest = p.parse_known_args(argv)
    if any(r.split('=')[0] in OVERRIDES for r in rest):
        raise ValueError(f"the overrides {OVERRIDES} are refused: the selection is checked against the config's catalogue")
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    check_output_dir(cfg)
    keep = None
    if a.selection != 'none':
        sys.path.insert(0, HERE)
        from tsz_selections import load_selection
        keep_b, meta, _ = load_selection(a.selection, catalogue_path(cfg))
        keep = keep_b.astype(float)
        print(f"[ksz-selection] {a.selection}: {meta['sel_name']}, {meta['definition']}")
    install(keep)
    sys.argv = [DRIVER, '-p', a.path2config] + rest
    runpy.run_path(DRIVER, run_name='__main__')


if __name__ == '__main__':
    main()
