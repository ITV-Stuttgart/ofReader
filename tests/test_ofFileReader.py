from ofReader import readOpenFOAMFile, readFields
import ofReader.ofFileReader as ofFileReader
import numpy as np
import os
import pytest

testCase = os.path.join(os.path.dirname(__file__),'testCase')

boundaryField = b"""
;

boundaryField
{
    wall
    {
        type            calculated;
        value           nonuniform List<scalar>
12
(
1
2
3
4
5
6
7
8
9
10
11
12
)
;
    }
}
"""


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


@pytest.fixture
def data():
    rng = np.random.default_rng(0)
    n = 5003
    return {'scalar' : rng.standard_normal(n)*10.0**rng.integers(-20,20,n),
            'vector' : rng.standard_normal((n,3)),
            'label'  : rng.integers(0,2**31-1,n)}


def selectParser(monkeypatch,parser):
    """Parse the ASCII files with the given parser as if the faster ones are
    not installed"""
    if parser == 'fastParse':
        pytest.importorskip('ofReader._fastParse')
    else:
        monkeypatch.setattr(ofFileReader,'_fastParse',False)
    if parser == 'pyarrow':
        pytest.importorskip('pyarrow')
        # Also use pyarrow for the small lists of the tests
        monkeypatch.setattr(ofFileReader,'_ARROW_MIN_BYTES',0)
    else:
        monkeypatch.setattr(ofFileReader,'_arrow',False)


@pytest.mark.parametrize('parser',['fastParse','pyarrow','numpy'])
@pytest.mark.parametrize('chunkBytes',[1 << 25, 4096, 61])
def test_readASCII(tmp_path,data,monkeypatch,chunkBytes,parser):
    # Small chunks check that values are not cut at the chunk borders
    monkeypatch.setattr(ofFileReader,'_CHUNK_BYTES',chunkBytes)
    selectParser(monkeypatch,parser)

    path = writeFile(tmp_path/'scalarField','scalarField',asciiList(data['scalar']))
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    path = writeFile(tmp_path/'volScalarField','volScalarField',
                     asciiList(data['scalar'],'nonuniform List<scalar> ')+boundaryField)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    path = writeFile(tmp_path/'volVectorField','volVectorField',
                     asciiList(data['vector'],'nonuniform List<vector> ')+boundaryField)
    read = readOpenFOAMFile(path,printInfo=False)
    assert read.shape == data['vector'].shape
    assert np.array_equal(read,data['vector'])

    for labelSize,labelType in ((32,np.int32),(64,np.int64)):
        path = writeFile(tmp_path/'labelList','labelList',asciiList(data['label']),labelSize=labelSize)
        read = readOpenFOAMFile(path,printInfo=False)
        assert read.dtype == labelType
        assert np.array_equal(read,data['label'])


@pytest.mark.parametrize('parseThreads',[False, True])
def test_readASCIIWithPyarrow(tmp_path,data,monkeypatch,parseThreads):
    selectParser(monkeypatch,'pyarrow')
    monkeypatch.setattr(ofFileReader,'_CHUNK_BYTES',4096)
    monkeypatch.setattr(ofFileReader,'parseThreads',parseThreads)

    path = writeFile(tmp_path/'volScalarField','volScalarField',
                     asciiList(data['scalar'],'nonuniform List<scalar> ')+boundaryField)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    # Lists pyarrow cannot parse are read with numpy
    values = data['scalar'].copy()
    values[[7,4000]] = np.nan
    path = writeFile(tmp_path/'nan','scalarField',asciiList(values))
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),values,equal_nan=True)

    severalPerLine = (f"{len(values)}\n(\n" + ' '.join(repr(v) for v in data['scalar'].tolist()) + "\n)\n").encode()
    path = writeFile(tmp_path/'severalPerLine','scalarField',severalPerLine)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    body = asciiList(data['scalar'])
    path = writeFile(tmp_path/'truncated','scalarField',body[:len(body)//2])
    with pytest.raises(ValueError):
        readOpenFOAMFile(path,printInfo=False)


def test_fastParse():
    """The compiled parser has to give the same values as Python"""
    fastParse = ofFileReader._loadFastParse()
    if not fastParse:
        pytest.skip('The compiled parser is not built')

    rng = np.random.default_rng(1)
    n = 100000
    values = rng.standard_normal(n)*10.0**rng.integers(-320,308,n)
    texts = [f'{v:.6g}' for v in values.tolist()] + [repr(v) for v in values.tolist()]
    texts += ['0','-0','.5','5.','+1','1E+05','9007199254740993','1e23','1e-23','4.9e-324',
              '2.2250738585072011e-308','1.7976931348623157e308','1e309','-1e400',
              'nan','-nan','inf','-inf','1.00000000000000011102230246251565404236316680908203125']
    expected = np.array([float(t) for t in texts])

    read = np.empty(len(texts))
    result = fastParse.parse('\n'.join(texts).encode()+b'\n)',read,0)
    assert result[0] == len(texts) and result[3]
    # Compare the bits to distinguish 0 and -0
    isnan = np.isnan(expected)
    assert np.array_equal(np.isnan(read),isnan)
    assert np.array_equal(read[~isnan].view(np.uint64),expected[~isnan].view(np.uint64))

    # Vectors and the end of the list
    read = np.empty(6)
    assert fastParse.parse(b'(1 2 3)\n(4 5 6)\n)\n;',read,2) == (6,17,0,True)
    assert read.tolist() == [1,2,3,4,5,6]

    # An incomplete value at the end of the buffer is not converted
    assert fastParse.parse(b'1.5\n2.5',read,0) == (1,4,0,False)

    for text,dtype in ((b'abc)',np.float64),(b'1.5)',np.int32),(b'3000000000)',np.int32),(b'1 2 3 4 5 6 7)',np.float64)):
        with pytest.raises(ValueError):
            fastParse.parse(text,np.empty(6,dtype=dtype),0)


@pytest.mark.filterwarnings('ignore:string or file could not be read')
@pytest.mark.parametrize('parser',['fastParse','numpy'])
def test_readASCIISpecialLists(tmp_path,data,monkeypatch,parser):
    selectParser(monkeypatch,parser)
    monkeypatch.setattr(ofFileReader,'_CHUNK_BYTES',4096)

    values = data['scalar'].copy()
    values[[7,4000]] = np.nan
    values[[9,4001]] = [np.inf,-np.inf]
    path = writeFile(tmp_path/'nan','scalarField',asciiList(values))
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),values,equal_nan=True)

    severalPerLine = (f"{len(values)}\n(\n" + ' '.join(repr(v) for v in data['scalar'].tolist()) + "\n)\n").encode()
    path = writeFile(tmp_path/'severalPerLine','scalarField',severalPerLine)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    path = writeFile(tmp_path/'0/H2','volScalarField',asciiList(data['scalar'],'nonuniform List<scalar> ')+boundaryField)
    Y = readFields(str(tmp_path),0,['H2'],dtype=np.float32)
    assert np.array_equal(Y[0],data['scalar'].astype(np.float32))

    for text in (b"3\n(\n1\nabc\n3\n)\n", b"3\n(\n1\n2\n3\n4\n)\n", b"3\n(\n1\n2\n)\n"):
        path = writeFile(tmp_path/'invalid','scalarField',text)
        with pytest.raises(ValueError):
            readOpenFOAMFile(path,printInfo=False)


def test_readBinary(tmp_path,data):
    path = writeFile(tmp_path/'volScalarField','volScalarField',
                     binaryList(data['scalar'],'nonuniform List<scalar> ')+boundaryField,format='binary')
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['scalar'])

    path = writeFile(tmp_path/'volVectorField','volVectorField',
                     binaryList(data['vector'],'nonuniform List<vector> ')+boundaryField,format='binary')
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),data['vector'])

    for labelSize,labelType in ((32,np.int32),(64,np.int64)):
        path = writeFile(tmp_path/'labelList','labelList',binaryList(data['label'].astype(labelType)),
                         format='binary',labelSize=labelSize)
        read = readOpenFOAMFile(path,printInfo=False)
        assert read.dtype == labelType
        assert np.array_equal(read,data['label'])


def test_readParticlePositions(tmp_path,data):
    pos = data['vector']
    body = f"{len(pos)}\n(\n" + '\n'.join(f"({x!r} {y!r} {z!r}) {i}" for i,(x,y,z) in enumerate(pos.tolist())) + "\n)\n"
    path = writeFile(tmp_path/'positionsASCII','Cloud<passiveParticle>',body.encode())
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),pos)

    for labelSize,labelType in ((32,'<i4'),(64,'<i8')):
        particles = np.zeros(len(pos),dtype=[('open','S2'),('pos','<f8',3),('origId',labelType),('close','S1')])
        particles['open'] = b'\n('
        particles['pos'] = pos
        particles['close'] = b')'
        path = writeFile(tmp_path/'positionsBinary','Cloud<passiveParticle>',binaryList(particles)+b'\n',
                         format='binary',labelSize=labelSize)
        assert np.array_equal(readOpenFOAMFile(path,printInfo=False),pos)


def test_readShortAndUniformLists(tmp_path):
    # Short lists are written by OpenFOAM in a single line
    path = writeFile(tmp_path/'short','scalarField',b"3(0.5 1.5 2.5)\n")
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),[0.5,1.5,2.5])

    path = writeFile(tmp_path/'shortVector','vectorField',b"2((1 2 3) (4 5 6))\n")
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),[[1,2,3],[4,5,6]])

    path = writeFile(tmp_path/'empty','scalarField',b"0()\n")
    assert readOpenFOAMFile(path,printInfo=False).shape == (0,)

    path = writeFile(tmp_path/'emptyPositions','Cloud<passiveParticle>',b"0()\n",format='binary')
    assert readOpenFOAMFile(path,printInfo=False).shape == (0,3)

    # Lists of identical values
    path = writeFile(tmp_path/'identical','scalarField',b"7{0.25}\n")
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),np.full(7,0.25))

    path = writeFile(tmp_path/'identicalLabel','labelList',b"7{-1}\n")
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),np.full(7,-1))


def test_readUniformField(tmp_path):
    # The size of an uniform field is taken from the mesh
    writeFile(tmp_path/'constant/polyMesh/owner','labelList',b"4\n(\n0\n0\n1\n2\n)\n",
              note='    note        "nPoints:8  nCells:42  nFaces:4  nInternalFaces:1";\n')
    path = writeFile(tmp_path/'0/N2','volScalarField',b"uniform 0.77;"+boundaryField)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),np.full(42,0.77))

    path = writeFile(tmp_path/'0/U','volVectorField',b"uniform (1 0 -2);"+boundaryField)
    assert np.array_equal(readOpenFOAMFile(path,printInfo=False),np.tile([1.0,0.0,-2.0],(42,1)))


def test_readTruncatedFile(tmp_path,data):
    body = asciiList(data['scalar'])
    path = writeFile(tmp_path/'truncated','scalarField',body[:len(body)//2])
    with pytest.raises(ValueError):
        readOpenFOAMFile(path,printInfo=False)


def test_readFields(tmp_path,data):
    writeFile(tmp_path/'constant/polyMesh/owner','labelList',b"1\n(\n0\n)\n",
              note=f'    note        "nCells:{len(data["scalar"])}";\n')
    writeFile(tmp_path/'0.5/H2','volScalarField',asciiList(data['scalar'],'nonuniform List<scalar> ')+boundaryField)
    writeFile(tmp_path/'0.5/O2','volScalarField',
              binaryList(2*data['scalar'],'nonuniform List<scalar> ')+boundaryField,format='binary')
    writeFile(tmp_path/'0.5/N2','volScalarField',b"uniform 0.77;"+boundaryField)

    Y = readFields(str(tmp_path),0.5,['H2','O2','N2'])
    assert Y.shape == (3,len(data['scalar']))
    assert np.array_equal(Y[0],data['scalar'])
    assert np.array_equal(Y[1],2*data['scalar'])
    assert np.all(Y[2] == 0.77)

    Y = readFields(str(tmp_path),'0.5',['O2','H2'],dtype=np.float32)
    assert Y.dtype == np.float32
    assert np.array_equal(Y[1],data['scalar'].astype(np.float32))


def test_readFieldsDecomposed():
    # Same order as reading field by field
    C = readFields(testCase,0,['Cx','Cy','Cz'],decomposed=True,meshOrder=False)
    for i,name in enumerate(['Cx','Cy','Cz']):
        assert np.array_equal(C[i],readOpenFOAMFile(testCase,time=0,fileName=name,decomposed=True,printInfo=False))

    # Sorted to the cells of the reconstructed mesh of 22 x 22 x 22 cells
    C = readFields(testCase,0,['Cx','Cy','Cz'],decomposed=True)
    k,j,i = np.meshgrid(*3*[(np.arange(22)+0.5)/22],indexing='ij')
    for field,expected in zip(C,(i,j,k)):
        assert np.allclose(field,expected.ravel(),atol=1e-6)

    C = readFields(testCase,0,['C'],decomposed=True)
    assert C.shape == (1,22**3,3)
    assert np.allclose(C[0],np.stack((i.ravel(),j.ravel(),k.ravel()),axis=1),atol=1e-6)


def test_decomposed_false_reads_single_file(tmp_path):
    path = writeFile(tmp_path/'scalar', 'scalarField', b'3(1 2 3)')
    actual = readOpenFOAMFile(path, decomposed=False, printInfo=False)
    np.testing.assert_array_equal(actual, [1, 2, 3])


@pytest.mark.parametrize('body', [b'3(1 2 3 abc)', b'3(1 2 3e+)'])
def test_numpy_rejects_malformed_values(tmp_path, monkeypatch, body):
    selectParser(monkeypatch, 'numpy')
    path = writeFile(tmp_path/'scalar', 'scalarField', body)
    with pytest.raises(ValueError):
        readOpenFOAMFile(path, printInfo=False)
