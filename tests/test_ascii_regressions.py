"""Precision, chunk boundaries, selected coordinates and compiled-parser errors."""

import os
import subprocess
import sys

import numpy as np
import pytest

from ofReader import ofFileReader as reader
from tests.test_ofFileReader import writeFile, selectParser


@pytest.mark.parametrize('parser', ['fastParse', 'numpy'])
@pytest.mark.parametrize('chunk', [61, 127, 4096])
@pytest.mark.parametrize('count', [0, 1, 17])
@pytest.mark.parametrize('labels', ['', ' 7', ' 7 2 -1'])
def test_positions_chunks(tmp_path, monkeypatch, parser, chunk, count, labels):
    selectParser(monkeypatch, parser)
    monkeypatch.setattr(reader, '_CHUNK_BYTES', chunk)
    expected = np.arange(count*3, dtype=float).reshape(count, 3)/7
    rows = ['('+' '.join(map(repr, row))+')'+labels for row in expected.tolist()]
    path = writeFile(tmp_path/'positions', 'Cloud<passiveParticle>',
                     (str(count)+'\n(\n'+'\n'.join(rows)+'\n)\n').encode())
    actual = reader.readOpenFOAMFile(path, printInfo=False)
    assert actual.shape == (count, 3) and actual.dtype == np.float64
    assert actual.flags.c_contiguous
    np.testing.assert_array_equal(actual, expected)
    for dtype in (np.float64, np.float32):
        for order in ('C', 'F'):
            target = np.empty((count, 3), dtype=dtype, order=order)
            assert reader._readFile(path, printInfo=False, out=target) is target
            np.testing.assert_array_equal(target, expected.astype(dtype))


def test_fast_precision_and_integer_limits(tmp_path):
    fast = reader._loadFastParse()
    if not fast:
        pytest.skip('The compiled parser is not built')
    rng = np.random.default_rng(14)
    texts = [str(rng.integers(10**17, 10**18))+f'e{exponent}'
             for exponent in range(-340, 290)]
    texts += ['0000000000000000000000000000.00000000000000000001',
              '1.'+'0'*100+'1', '-0.00000000000000000000000',
              '9'*100, '1e-999999', '1e999999']
    expected = np.array([float(text) for text in texts])
    path = writeFile(tmp_path/'scalar', 'scalarField',
                     (str(len(texts))+'\n(\n'+'\n'.join(texts)+'\n)\n').encode())
    actual = reader.readOpenFOAMFile(path, printInfo=False)
    np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
    limits = np.array([-(2**63), -(2**63)+1, 2**63-1], dtype=np.int64)
    result = np.empty_like(limits)
    assert fast.parse((' '.join(map(str, limits.tolist()))+')').encode(), result, 0)[3]
    np.testing.assert_array_equal(result, limits)
    for text in (b'9223372036854775808)', b'-9223372036854775809)'):
        with pytest.raises(ValueError):
            fast.parse(text, result, 0)


@pytest.mark.parametrize('body', [b'3(1 2 3 abc)', b'3(1 2 3 4)', b'3(1 2)',
                                 b'3(1 2 3e+)', b'3(1 2 3)broken'])
def test_compiled_errors(tmp_path, body):
    if not reader._loadFastParse():
        pytest.skip('The compiled parser is not built')
    path = writeFile(tmp_path/'scalar', 'scalarField', body)
    if body.endswith(b'broken'):
        # Fields may have arbitrary boundary content after the internal list.
        np.testing.assert_array_equal(reader.readOpenFOAMFile(path, printInfo=False), [1, 2, 3])
    else:
        with pytest.raises(ValueError):
            reader.readOpenFOAMFile(path, printInfo=False)


def test_position_errors(tmp_path):
    fast = reader._loadFastParse()
    if not fast:
        pytest.skip('The compiled parser is not built')
    for body in (b'2((1 2 3) 7 (4 5 6) bad)', b'2((1 2 3) 7 (4 5) 8)',
                 b'2((1 2 3) 7 (4 5 6) 8 (7 8 9) 9)'):
        path = writeFile(tmp_path/'positions', 'Cloud<passiveParticle>', body)
        with pytest.raises(ValueError):
            reader.readOpenFOAMFile(path, printInfo=False)
    for components, offset in ((0, 0), (2, 0), (4, -1), (4, 4)):
        with pytest.raises(ValueError):
            fast.parsePositions(b'(1 2 3) 7)', np.empty(3), 1, components, offset)
    with pytest.raises(TypeError):
        fast.parsePositions(b'(1 2 3) 7)', np.empty(3, dtype=np.int64), 1, 4, 0)


def test_float32_positions(tmp_path):
    path = writeFile(tmp_path/'positions', 'Cloud<passiveParticle>', b'1((.1 -.2 .3) 7)')
    with open(path, 'rb') as stream:
        content = stream.read().replace(b'scalar=64', b'scalar=32')
    with open(path, 'wb') as stream:
        stream.write(content)
    data = reader.readOpenFOAMFile(path, printInfo=False)
    assert data.dtype == np.float32
    np.testing.assert_array_equal(data, np.array([[.1, -.2, .3]], dtype=np.float32))


def test_raw_import_does_not_render():
    code = '''
import sys
import ofReader
from ofReader.ofFileReader import readOpenFOAMFile
assert 'matplotlib' not in sys.modules
assert 'pyvista' not in sys.modules
assert callable(ofReader.fvMesh)
assert callable(ofReader.samplePlaneReader)
from ofReader import MapParticleToPlane
from ofReader.mapParticleToPlane import MapParticleToPlane as original
assert MapParticleToPlane is original
assert ofReader.MapParticleToPlane is original
try:
    ofReader.missing
except AttributeError:
    pass
else:
    raise AssertionError('unknown package attribute')
'''
    subprocess.run([sys.executable, '-c', code], check=True, env=os.environ.copy())
