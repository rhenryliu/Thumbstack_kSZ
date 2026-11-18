"""Tests of desi/spec_Y3/make_ksz_selection_stacks.py: the import hook wraps ThumbStack.catalogMask with the
selection, and the wrapper survives the reload that make_stacks_yaml.py performs (its first version did not:
`from universe import *` brings the real importlib.reload back). Each case runs in a fresh interpreter.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import subprocess
import sys

import pytest

SPEC = os.path.join(os.path.dirname(__file__), '..', 'desi', 'spec_Y3')


def run(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, '-c', code], cwd=SPEC, capture_output=True, text=True, timeout=600)


def test_wrapper_survives_reload_and_universe_star_import():
    code = """
import sys, numpy as np
sys.path.insert(0, '.')
import make_ksz_selection_stacks as m
m.install(np.array([1., 0., 1.]))
sys.path.append(m.LIBRARY)
from importlib import reload
import universe
from universe import *          # re-exports the real reload, as in make_stacks_yaml.py
import thumbstack
reload(thumbstack)
from thumbstack import *
assert getattr(ThumbStack.catalogMask, 'wrapped_by', None) == 'make_ksz_selection_stacks', ThumbStack.catalogMask
print('ok')
"""
    r = run(code)
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr[-2000:]


def test_wrapped_mask_applies_the_selection():
    code = """
import sys, numpy as np
sys.path.insert(0, '.')
import make_ksz_selection_stacks as m
m.install(np.array([1., 0., 1., 1.]))
import thumbstack

class Cat:
    RA = np.zeros(4); Z = np.full(4, 0.5); Mvir = np.ones(4); nObj = 4

ts = object.__new__(thumbstack.ThumbStack)
ts.Catalog, ts.mMin, ts.mMax = Cat(), 0., 10.
ts.overlapFlag = np.ones(4)
ts.filtMask = {'f': np.zeros((4, 2))}
ts.filtMap = {'f': np.zeros((4, 2))}
mask = ts.catalogMask(filterType='f', outlierReject=False)
assert np.array_equal(np.asarray(mask, bool), [True, False, True, True]), mask
print('ok')
"""
    r = run(code)
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr[-2000:]


def test_install_refuses_a_preimported_thumbstack():
    code = """
import sys, numpy as np
sys.path.insert(0, '.')
import make_ksz_selection_stacks as m
sys.path.append(m.LIBRARY)
import thumbstack
try:
    m.install(None)
except RuntimeError:
    print('ok')
"""
    r = run(code)
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr[-2000:]


def test_check_output_dir():
    sys.path.insert(0, SPEC)
    import make_ksz_selection_stacks as m
    fdir = m.PROTECTED + '/{field}_{filter_cut}_zeroV/'
    ok = {'stack': {'filtering_dir': fdir, 'save': False},
          'data': {'output_dir': m.PROTECTED + '_deslens/'}}
    m.check_output_dir(ok)
    for out in (m.PROTECTED + '/', m.PROTECTED + '/sub/', os.path.dirname(m.PROTECTED) + '/'):
        with pytest.raises(ValueError):
            m.check_output_dir({'stack': ok['stack'], 'data': {'output_dir': out}})
    with pytest.raises(ValueError):   # BGS: the filtering parent is .../CIGALE, the production root still protected
        m.check_output_dir({'stack': {'filtering_dir': m.PROTECTED + '/CIGALE/{field}_zeroV/', 'save': False},
                            'data': {'output_dir': m.PROTECTED + '/'}})
    with pytest.raises(ValueError):
        m.check_output_dir({'stack': {'filtering_dir': fdir, 'save': True}, 'data': ok['data']})
    with pytest.raises(ValueError):
        m.check_output_dir({'stack': {'save': False}, 'data': ok['data']})


def test_size_mismatch_and_no_selection():
    code = """
import sys, numpy as np
sys.path.insert(0, '.')
import make_ksz_selection_stacks as m
m.install(None)
import thumbstack

class Cat:
    RA = np.zeros(3); Z = np.full(3, 0.5); Mvir = np.ones(3); nObj = 3

ts = object.__new__(thumbstack.ThumbStack)
ts.Catalog, ts.mMin, ts.mMax = Cat(), 0., 10.
ts.overlapFlag = np.ones(3)
ts.filtMask = {'f': np.array([[0., 0.], [0., 2.], [0., 0.]])}
ts.filtMap = {'f': np.zeros((3, 2))}
mask = ts.catalogMask(filterType='f', outlierReject=False)
assert np.array_equal(np.asarray(mask, bool), [True, False, True]), mask   # no selection: the point-source cut only
m.wrap(thumbstack, np.ones(5))
try:
    ts.catalogMask(filterType='f', outlierReject=False)
except ValueError:
    print('ok')
"""
    r = run(code)
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr[-2000:]
