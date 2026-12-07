"""Complete-field reads and writes must retain patch values and properties."""
import io
import numpy as np
import pytest
from ofReader import readOpenFOAMFile, writeOpenFOAMFile, FileHeader, ofBoundaryData
import os

def writeFile(path, fileClass, body, format='ascii', labelSize=32, note=''):
    os.makedirs(os.path.dirname(path),exist_ok=True)
    with open(path,'wb') as f:
        f.write(("FoamFile\n{\n    version     2.0;\n"
                 f"    format      {format};\n"
                 f"    arch        \"LSB;label={labelSize};scalar=64\";\n"
                 f"{note}"
                 f"    class       {fileClass};\n"
                 "    object      test;\n}\n"
                 "// * * * * * * * * * * * * * * * * * * * //\n\n").encode())
        if fileClass.startswith('vol'):
            f.write(b"dimensions      [0 0 0 0 0 0 0];\n\ninternalField   ")
        f.write(body)
    return str(path)

def asciiList(values, listType=''):
    lines = []
    for v in values.tolist():
        lines.append('('+' '.join(repr(c) for c in v)+')' if isinstance(v,list) else repr(v))
    return (f"{listType}\n{len(values)}\n(\n" + '\n'.join(lines) + "\n)").encode()

def binaryList(values, listType=''):
    return f"{listType}\n{len(values)}\n(".encode() + values.tobytes() + b")"


@pytest.mark.parametrize('format', ['ascii', 'binary'])
def test_velocity_boundary_roundtrip(tmp_path, format):
    values = np.array([[1., 2., 3.], [-4., 5., -6.]])
    # The real U_DNSbinary starts with four cyclic patches without a value.
    boundary = b''';
    boundaryField
    {
        left { type cyclic; }
        right { type cyclic; }
        front { type cyclic; }
        back { type cyclic; }
        top
        {
            type waveTransmissive;
            gamma 1.38;
            fieldInf (-15 0 0);
            lInf 0.04032;
            value uniform (-15 0 0);
            // Unknown entries and nested dictionaries must also survive.
            custom "hello; {world}";
            coefficients { constant 7; }
        }
        bottom { type waveTransmissive; value uniform (-15 0 0); }
    }
    '''
    body = (binaryList if format == 'binary' else asciiList)(values, 'nonuniform List<vector> ')
    path = writeFile(tmp_path/'U', 'volVectorField', body+boundary, format=format)
    field = readOpenFOAMFile(path, printInfo=False, readBoundary=True)
    np.testing.assert_array_equal(field.internal_data, values)
    assert list(field.boundary.patches) == ['left', 'right', 'front', 'back', 'top', 'bottom']
    assert field.header.fieldType == 'volField'
    top = field.boundary['top']
    assert top.gamma == 1.38 and top.lInf == 0.04032
    np.testing.assert_array_equal(top.data, [-15, 0, 0])
    np.testing.assert_array_equal(top.fieldInf, [-15, 0, 0])
    # Exercise in-place array edits, then write in both supported formats.
    field.internal_data *= .5
    top.data[:] *= .5
    top.fieldInf *= .5
    for output_format in ('ASCII', 'binary'):
        field.header.format = output_format
        output = tmp_path/('scaled-'+output_format)
        writeOpenFOAMFile(output, field.header, field.internal_data, field.boundary, field.dimensions)
        actual = readOpenFOAMFile(output, printInfo=False, readBoundary=True)
        np.testing.assert_array_equal(actual.internal_data, values*.5)
        assert len(actual.boundary.patches) == 6
        np.testing.assert_array_equal(actual.boundary['top'].data, [-7.5, 0, 0])
        np.testing.assert_array_equal(actual.boundary['top'].fieldInf, [-7.5, 0, 0])
        assert actual.boundary['top'].entries['custom'] == top.entries['custom']
        assert actual.boundary['top'].entries['coefficients'] == top.entries['coefficients']
        assert actual.boundary['top'].lInf == top.lInf


@pytest.mark.parametrize('format', ['ascii', 'binary'])
@pytest.mark.parametrize('scalar_size', [32, 64])
@pytest.mark.parametrize('kind', ['scalar', 'vector'])
def test_nonuniform_patch_values(tmp_path, format, scalar_size, kind):
    dtype = np.float32 if scalar_size == 32 else np.float64
    values = np.array([1.25, -2.5], dtype=dtype)
    if kind == 'vector':
        values = np.array([[1.25, 2.5, 3.75], [-2.5, -5., -7.5]], dtype=dtype)
    to_list = binaryList if format == 'binary' else asciiList
    body = to_list(values, 'nonuniform List<'+kind+'> ')
    body += b';\nboundaryField { inlet { type fixedValue; value '
    body += to_list(values, 'nonuniform List<'+kind+'> ')
    body += b'; } outlet { type zeroGradient; } }'
    file_class = 'volVectorField' if kind == 'vector' else 'volScalarField'
    path = writeFile(tmp_path/'field', file_class, body, format=format)
    with open(path, 'rb') as fp:
        content = fp.read()
    with open(path, 'wb') as fp:
        fp.write(content.replace(b'scalar=64', ('scalar='+str(scalar_size)).encode()))
    field = readOpenFOAMFile(path, printInfo=False, readBoundary=True)
    np.testing.assert_array_equal(field.boundary['inlet'].data, values)
    assert field.boundary['inlet'].data.dtype == dtype
    assert field.boundary['outlet'].type == 'zeroGradient'
    for output_format in ('ASCII', 'binary'):
        # Do not access patch.data before writing: conversion must also work lazily.
        field = readOpenFOAMFile(path, printInfo=False, readBoundary=True)
        field.header.format = output_format
        output = tmp_path/('output-'+output_format)
        writeOpenFOAMFile(output, field.header, field.internal_data, field.boundary, field.dimensions)
        actual = readOpenFOAMFile(output, printInfo=False, readBoundary=True)
        np.testing.assert_array_equal(actual.internal_data, values)
        np.testing.assert_array_equal(actual.boundary['inlet'].data, values)


def test_uniform_internal_boundary(tmp_path):
    writeFile(tmp_path/'constant/polyMesh/owner', 'labelList', b'1(0)', note='note "nCells:2";\n')
    path = writeFile(tmp_path/'0/U', 'volVectorField',
                     b'uniform (1 2 3);\nboundaryField { wall { type empty; } }')
    field = readOpenFOAMFile(path, printInfo=False, readBoundary=True)
    np.testing.assert_array_equal(field.internal_data, [[1, 2, 3]])
    assert field.boundary['wall'].type == 'empty'


def test_add_cyclic_patch_once():
    boundary = ofBoundaryData()
    patch = boundary.addPatch('periodic', 'cyclic')
    assert list(boundary.patches) == ['periodic']
    assert patch.type == 'cyclic'
    output = io.StringIO()
    boundary.write(output)
    assert output.getvalue().count('periodic') == 1


def test_truncated_binary_boundary(tmp_path):
    values = np.array([[1., 2., 3.]])
    body = binaryList(values, 'nonuniform List<vector> ')
    body += b';\nboundaryField { inlet { type fixedValue; value nonuniform List<vector> 100('
    path = writeFile(tmp_path/'U', 'volVectorField', body, format='binary')
    with pytest.raises(ValueError, match='truncated'):
        readOpenFOAMFile(path, printInfo=False, readBoundary=True)
