"""
Read an OpenFOAM field, e.g., a volScalarField or lagrangian fields with the
function

    readOpenFOAMFile(filePath)

For e.g. a volScalarField it is often necessary to know the mesh. To read in
the mesh the class fvMesh is provided.

"""

import numpy as np
from functools import lru_cache
import warnings
import io
import re
import sys
import os

# Number of bytes read from the start of a file to find the header and the
# start of the data block
_HEAD_BYTES = 1 << 16
# ASCII data is parsed in chunks of this size. The chunks are small enough to
# stay in the cache of the processor between reading and parsing them.
_CHUNK_BYTES = 1 << 22

# Start of a list: "<size>(" or "<size>{" for a list of identical values
_reListStart = re.compile(rb'(\d+)\s*([({])')
_reInternalField = re.compile(rb'\binternalField\s+(uniform|nonuniform)\s')
_reCellCount = re.compile(rb'nCells:\s*(\d+)')
_bracketsToSpace = bytes.maketrans(b'()', b'  ')

# ASCII lists are parsed with the first available of
#   - the compiled parser of this library (_fastParse.c)
#   - pyarrow, for large lists with one value per line
#   - numpy
# Set parseThreads to True to let pyarrow parse with several threads, e.g.,
# if not all cores are used by MPI ranks.
parseThreads = False
_fastParse = None
_arrow = None
# Smaller lists are not parsed with pyarrow
_ARROW_MIN_BYTES = 1 << 20
_slowParserWarned = False

# ==============================================================================
# Helper Classes
# ==============================================================================

class ofFileFormat:
    """OpenFOAM File Format

    Reads the file header and stores all relevant information such as the type
    of the object to be read, e.g., scalar field, vector field, etc. or the
    used byte size for scalar and label values.
    """
    _format : str
    _labelSize : int
    _scalarSize : int
    _type : str
    _labelByteSize : int
    _scalarByteSize : int
    _labelDataType : np.int32
    _scalarDataType : np.float64


    def __init__(self):
        self._format = "ASCII"
        self._type = "undefined"
        self._fieldClass = "undefined"
        # Default label size
        self.labelSize = 32
        self.scalarSize = 64

    def readFile(self,filePath,printInfo=True):
        with open(filePath, mode='rb') as fp:
            self._parseHeader(fp.read(_HEAD_BYTES),printInfo=printInfo)

    def _parseHeader(self,head : bytes,printInfo=True):
        """Parse the header from the first bytes of a file and return the
        position of the end of the header"""
        self._type = "undefined"
        self._fieldClass = "undefined"
        # Default label size
        self.labelSize = 32
        self.scalarSize = 64
        pos = 0
        for rawLine in head.splitlines(keepends=True):
            pos += len(rawLine)
            line = rawLine.decode('utf-8', errors='ignore')
            # Find the keyword format
            if "format" in line:
                # Read the keyword
                subStr = line.split()
                subStr[1]=subStr[1].rstrip(';')
                if subStr[1] == "binary":
                    self.format = "binary"
                else:
                    self.format = "ASCII"
            if "class" in line:
                # Read the keyword
                subStr = line.split()
                subStr[1]=subStr[1].rstrip(';')
                if printInfo:
                    print(f'subStr[1]: {subStr[1]}')
                if subStr[1] == "Cloud<passivePositionParticle>" or subStr[1] == "Cloud<passiveParticle>":
                    self.type = "particlePosition"
                elif subStr[1] == "scalarField" or subStr[1] == "volScalarField":
                    self.type = "scalar"
                elif subStr[1] == "vectorField" or subStr[1] == "volVectorField":
                    self.type = "vectorField"
                elif subStr[1] == "labelList" or subStr[1] == "labelField":
                    self.type = "label"
                elif subStr[1] == "faceCompactList":
                    self.type = "faceCompactList"
                elif subStr[1] == "faceList":
                    self.type = "faceList"
                self._fieldClass = subStr[1]
            if "arch" in line:
                subStr    = line.split()
                valueString = subStr[1].rstrip(';')
                labelPos = valueString.find("label")
                scalarPos = valueString.find("scalar")
                if labelPos != -1:
                    temp = valueString[labelPos:-1]
                    temp = temp.split('=')
                    self.labelSize = temp[1][0:2]
                if scalarPos != -1:
                    temp = valueString[scalarPos:-1]
                    temp = temp.split('=')
                    self.scalarSize = temp[1][0:2]
            if "}" in line:
                return pos
        # No header found
        return 0

    # Access
    @property
    def format(self):
        return self._format

    @property
    def labelSize(self):
        return self._labelSize

    @property
    def scalarSize(self):
        return self._scalarSize

    @property
    def type(self):
        return self._type

    @property
    def fieldType(self):
        return "volField" if self._fieldClass in ("volScalarField", "volVectorField") else "undefined"

    @property
    def fieldClass(self):
        return self._fieldClass

    @property
    def labelByteSize(self):
        return self._labelByteSize
    @property
    def scalarByteSize(self):
        return self._scalarByteSize

    @property
    def labelDataType(self):
        return self._labelDataType

    @property
    def scalarDataType(self):
        return self._scalarDataType



    # Modify
    @format.setter
    def format(self,newFormat : str):
        self._format = newFormat

    @labelSize.setter
    def labelSize(self,newLabelSize):
        self._labelSize = int(newLabelSize)
        self._labelByteSize = int(self._labelSize/8)
        if self._labelSize == 32:
            self._labelDataType = np.int32
        elif self._labelSize == 64:
            self._labelDataType = np.int64

    @scalarSize.setter
    def scalarSize(self,newScalarSize):
        self._scalarSize = int(newScalarSize)
        self._scalarByteSize = int(self._scalarSize/8)
        if self._scalarSize == 32:
            self._scalarDataType = np.float32
        elif self._scalarSize == 64:
            self._scalarDataType = np.float64

    @type.setter
    def type(self,newType : str):
        self._type = newType
        self._fieldClass = newType


    def __repr__(self):
        outputStr = ["format:     " + str(self._format),
                     "type:       " + str(self._type),
                     "scalarSize: " + str(self._scalarSize),
                     "labelSize:  " + str(self._labelSize)]
        return '\n'.join(outputStr)


# ==============================================================================
# Helper Functions
# ==============================================================================
FileHeader = ofFileFormat


def readOpenFOAMFile(filePath, printInfo=True, **kwargs):
    """Read an OpenFOAM file
    This can be an Euler field in a time directory or Lagrangian data.
    By default the result is a NumPy array. Pass readBoundary=True for a
    reconstructed volume field to return an ofVolField containing internal_data,
    boundary, header, and dimensions for a complete read/modify/write workflow.

    Usage:
    ------
        from ofReader.ofFileReader import readOpenFOAMFile
        # E.g. read the velocity file
        U = readOpenFOAMFile('0/U')

        To read the file in decomposed format pass the option decomposed
        U = readOpenFOAMFile('/path/to/case/', fileName='U', time=0, decomposed=True)

        Use only the <lagrangianCloud> kwarg in case of decomposed reading,
                for normal reading write the whole path to the OF file.

        # E.g. read the mass of decomposed lagrangian cloud no. 1
        m = readOpenFOAMFile('/path/to/case/', fileName='m', lagrangianCloud=1, time=0, decomposed=True)

    """
    decomposed = False
    collated   = False
    time       = 0
    fileName   = ''
    casePath   = filePath
    lagrangianCloud = None
    if 'lagrangianCloud' in kwargs:
        lagrangianCloud = kwargs['lagrangianCloud']

    if bool(kwargs.get('decomposed', False)):
            decomposed = bool(kwargs['decomposed'])
            if 'time' not in kwargs:
                raise ValueError('If decomposed is selected a time directory has to be specified.')
            if 'fileName' not in kwargs:
                raise ValueError('If decomposed is selected a fileName has to be specified.')

            time = kwargs['time']
            fileName = kwargs['fileName']
            decomposed=True
            kwargs.pop('decomposed')

    readBoundary = bool(kwargs.get('readBoundary', False))
    if not decomposed:
        return _readFile(filePath,printInfo=printInfo,readBoundary=readBoundary)

    else:
        if readBoundary:
            raise NotImplementedError("Boundary reading requires a reconstructed field file")
        # If decomposed built the filePath
        collated, nProcs = _processorDirs(casePath)

        if collated:
            raise NotImplementedError("This feature is not yet implemented.")
        else:
            # Read the files of all processors
            data = []
            for n in range(max(nProcs,1)):
                filePath = f"{casePath}/processor{n:g}/{_timeName(time)}/"
                if lagrangianCloud is not None:
                    filePath += f"lagrangian/popeParticlesSet_{lagrangianCloud}/"

                filePath += f"{fileName}"

                data.append(_readFile(filePath,printInfo=printInfo))

            if len(data) == 1:
                return data[0]
            return np.concatenate(data)


def readFields(casePath, time, fieldNames, decomposed=False, dtype=None,
               meshOrder=True, printInfo=False):
    """Read several fields of one time directory into one array

    All fields have to be of the same type and size, e.g., the species mass
    fractions. The fields are read directly into the returned array of shape
    [nFields,nValues] (or [nFields,nValues,3] for vector fields), which
    avoids the copies of reading and stacking each field by its own.

    Usage:
    ------
        from ofReader.ofFileReader import readFields
        Y = readFields('/path/to/case', 0.005, ['H2','O2','H2O'])
        # Y[1] is the O2 field

    Options:
    --------
    decomposed : bool
        Read the fields from the processor directories of the case
    dtype : numpy data type
        Data type of the returned array, e.g., np.float32 to halve the
        memory. Default is the data type of the files.
    meshOrder : bool
        Only for decomposed cases. If True the values are sorted with the
        cellProcAddressing of each processor and match the order of the
        reconstructed mesh. If False the processors are appended one after
        the other, as it is done by readOpenFOAMFile.
    """
    timeName = _timeName(time)
    if decomposed:
        collated, nProcs = _processorDirs(casePath)
        if collated:
            raise NotImplementedError("This feature is not yet implemented.")
        dirs = [f"{casePath}/processor{n:d}" for n in range(nProcs)]
    else:
        dirs = [casePath]

    # All fields have the layout of the first field
    layouts = [_fieldLayout(f"{d}/{timeName}/{fieldNames[0]}") for d in dirs]
    start = np.cumsum([0] + [shape[0] for _,shape in layouts])
    shape = (int(start[-1]),) + layouts[0][1][1:]
    if dtype is None:
        dtype = layouts[0][0]
    data = np.empty((len(fieldNames),) + shape,dtype=dtype)

    sortCells = decomposed and meshOrder
    cellAddressing = None

    for i,name in enumerate(fieldNames):
        files = [f"{d}/{timeName}/{name}" for d in dirs]

        if sortCells and cellAddressing is None:
            cellAddressing = np.concatenate(
                [_readFile(f"{d}/constant/polyMesh/cellProcAddressing",printInfo=False) for d in dirs])
            if len(cellAddressing) != shape[0]:
                raise ValueError(f"Field {name} has {shape[0]} values but the mesh "
                                 f"has {len(cellAddressing)} cells. Use meshOrder=False "
                                 "to read fields that are not stored per cell.")
            buffer = np.empty(shape,dtype=dtype)

        field = buffer if sortCells else data[i]
        for filePath,first,last in zip(files,start[:-1],start[1:]):
            _readFile(filePath,printInfo=printInfo,out=field[first:last])
        if sortCells:
            data[i][cellAddressing] = buffer

    return data


def _timeName(time):
    if isinstance(time,str):
        return time
    return f"{time:g}"


def _processorDirs(path):
    """Check if the case is collated and count the processor directories"""
    collated = False
    nProcs = 0
    with os.scandir(path) as entries:
        for entry in entries:
            if entry.name.startswith("processor") and entry.is_dir():
                nProcs += 1
                if entry.name.startswith("processors"):
                    collated = True
    return collated, nProcs


def _readFile(filePath, printInfo=True, out=None, readBoundary=False):
    """Read the header and the data block of a file. If out is given the
    data is stored in this array."""
    fileFormat = ofFileFormat()
    with open(filePath, mode='rb') as fp:
        head = fp.read(_HEAD_BYTES)
        headerEnd = fileFormat._parseHeader(head,printInfo=printInfo)
        data = _readDataBlock(fp,head,headerEnd,filePath,fileFormat,printInfo=printInfo,out=out)
        if not readBoundary:
            return data
        if fileFormat.fieldType != "volField":
            raise ValueError("Boundary reading requires a volScalarField or volVectorField")
        # Uniform internal fields do not pass through a list parser.
        internal = _reInternalField.search(head, headerEnd)
        if internal and internal.group(1) == b'uniform':
            fp.seek(head.index(b';', internal.end()) + 1)
        from .ofBoundaryData import ofBoundaryData
        from .ofvolField import ofVolField
        boundary = ofBoundaryData()
        boundary.read(fp, fileFormat)
        field = ofVolField()
        field.internal_data = data
        field.boundary = boundary
        field.header = fileFormat
        dimensions = re.search(rb'\bdimensions\s*\[([^]]+)\]', head[headerEnd:])
        field.dimensions = ([int(x) for x in dimensions.group(1).split()]
                            if dimensions else None)
        return field


def _fieldLayout(filePath):
    """Data type and shape of the data block of a file"""
    fileFormat = ofFileFormat()
    with open(filePath, mode='rb') as fp:
        head = fp.read(_HEAD_BYTES)
    headerEnd = fileFormat._parseHeader(head,printInfo=False)
    nValues, _, _ = _findDataBlock(head,headerEnd,filePath)
    return _dataLayout(filePath,fileFormat,nValues)


def _dataLayout(filePath, fileFormat : ofFileFormat, nValues : int):
    if fileFormat.type == "scalar":
        return fileFormat.scalarDataType, (nValues,)
    elif fileFormat.type == "label":
        return fileFormat.labelDataType, (nValues,)
    elif fileFormat.type == "vectorField" or fileFormat.type == "particlePosition":
        return fileFormat.scalarDataType, (nValues,3)
    else:
        print("Unknown data type: ",fileFormat.type)
        sys.exit("Error reading: "+filePath)


def _findDataBlock(head : bytes, headerEnd : int, filePath):
    """Find the data block in the first bytes of a file

    Returns the number of values, the position of the opening bracket of the
    data block, and the value of a uniform list or field. The latter is None
    if the values are stored one by one.
    """
    internalField = _reInternalField.search(head,headerEnd)
    if internalField:
        if internalField.group(1) == b'uniform':
            # The size of a uniform field is only known by the mesh
            value = head[internalField.end():head.index(b';',internalField.end())]
            return _nCellsOfField(filePath), -1, value
        headerEnd = internalField.end()

    listStart = _reListStart.search(head,headerEnd)
    if not listStart:
        raise ValueError("No data block found in "+filePath)
    nValues = int(listStart.group(1))
    if listStart.group(2) == b'{':
        # List of identical values: <size>{<value>}
        value = head[listStart.end():head.index(b'}',listStart.end())]
        return nValues, -1, value
    return nValues, listStart.end()-1, None


def _nCellsOfField(filePath):
    """Number of cells of the mesh a field in a time directory belongs to"""
    timeDir = os.path.dirname(os.path.abspath(filePath))
    caseDir = os.path.dirname(timeDir)
    for meshDir in (timeDir+'/polyMesh', caseDir+'/constant/polyMesh'):
        if os.path.isfile(meshDir+'/owner'):
            return _nCellsOfMesh(meshDir)
    raise ValueError(f"{filePath} is a uniform field and no mesh was found in "
                     f"{caseDir} to determine its size.")


@lru_cache(maxsize=None)
def _nCellsOfMesh(meshDir):
    with open(meshDir+'/owner', mode='rb') as fp:
        note = _reCellCount.search(fp.read(_HEAD_BYTES))
    if note:
        return int(note.group(1))
    # Without the note in the header the cells have to be counted
    owner = _readFile(meshDir+'/owner',printInfo=False)
    neighbour = _readFile(meshDir+'/neighbour',printInfo=False)
    return int(max(owner.max(),neighbour.max(initial=0)))+1


def _skipOpeningBracket(fp):
    while True:
        char = fp.read(1)
        if not char:
            raise ValueError("No opening bracket of the data block found")
        if char == b'(' or char == '(':
            break


def _readBinary(binaryFp, dtype, shape, out=None):
    """Read a block of binary values. The file has to be positioned at the
    first value."""
    count = int(np.prod(shape))
    data = np.fromfile(binaryFp,dtype=dtype,count=count)
    if data.size != count:
        raise ValueError(f"Expected {count} values in the data block but found {data.size}")
    data = data.reshape(shape)
    if out is None:
        return data
    out[...] = data
    return out


def _powersOfTen():
    """128 bit mantissas (rounded down) of the powers of ten 1e-348 to 1e347
    for the compiled parser, stored as the lower and upper 64 bit"""
    table = np.empty((696,2),dtype=np.uint64)
    for i,exp10 in enumerate(range(-348,348)):
        if exp10 >= 0:
            mantissa = 10**exp10 << 128
        else:
            divisor = 10**(-exp10)
            mantissa = (1 << (divisor.bit_length()+128)) // divisor
        mantissa >>= mantissa.bit_length() - 128
        table[i] = (mantissa & 0xFFFFFFFFFFFFFFFF, mantissa >> 64)
    return table


def _loadFastParse():
    global _fastParse
    if _fastParse is None:
        try:
            from . import _fastParse as fastParse
            fastParse.setPowersOfTen(_powersOfTen().tobytes())
            _fastParse = fastParse
        except ImportError:
            _fastParse = False
    return _fastParse


def _loadArrow():
    global _arrow
    if _arrow is None:
        try:
            import pyarrow
            import pyarrow.csv
            _arrow = pyarrow
        except ImportError:
            _arrow = False
    return _arrow


def asciiParser():
    """Name of the parser used for large ASCII files: 'compiled' for the
    parser of this library, else 'pyarrow' or 'numpy'"""
    if _loadFastParse():
        return 'compiled'
    if _loadArrow():
        return 'pyarrow'
    return 'numpy'


def _parseWithFastParse(asciiFp, flat, nBrackets=0, components=0):
    """Parse a list with the compiled parser of this library

    The file is read in chunks into one buffer and the values are stored
    directly in the output array. Returns the number of read values or None
    if the list cannot be parsed this way.
    """
    size = os.fstat(asciiFp.fileno()).st_size - asciiFp.tell()
    buffer = bytearray(min(_CHUNK_BYTES,size))
    view = memoryview(buffer)
    readValues = 0
    nRemainder = 0
    while True:
        nRead = asciiFp.readinto(view[nRemainder:])
        if not nRead:
            return None
        nBytes = nRemainder + nRead
        if components:
            stored = (readValues // components)*3 + min(readValues % components,3)
            nValues, nParsed, nBrackets, done = _fastParse.parsePositions(
                view[:nBytes],flat[stored:],nBrackets,components,readValues % components)
        else:
            nValues, nParsed, nBrackets, done = _fastParse.parse(
                view[:nBytes],flat[readValues:],nBrackets)
        readValues += nValues
        if done:
            asciiFp.seek(asciiFp.tell() - nBytes + nParsed)
            return readValues
        # Keep the incomplete value for the next chunk
        nRemainder = nBytes - nParsed
        buffer[:nRemainder] = buffer[nParsed:nBytes]


def _parseWithArrow(asciiFp, dtype, flat):
    """Parse a list with one value per line with pyarrow

    The file is read in chunks into one buffer, which is parsed by pyarrow
    without a copy. Returns the number of read values or None if the list
    cannot be parsed this way, e.g., if there are several values per line.
    """
    arrow = _arrow
    options = dict(
        read_options=arrow.csv.ReadOptions(column_names=['values'],use_threads=parseThreads),
        parse_options=arrow.csv.ParseOptions(quote_char=False),
        convert_options=arrow.csv.ConvertOptions(
            column_types={'values' : arrow.from_numpy_dtype(dtype)}))

    size = os.fstat(asciiFp.fileno()).st_size - asciiFp.tell()
    buffer = bytearray(min(_CHUNK_BYTES,size))
    view = memoryview(buffer)
    readValues = 0
    nRemainder = 0
    try:
        while True:
            nRead = asciiFp.readinto(view[nRemainder:])
            if not nRead:
                return None
            nBytes = nRemainder + nRead

            # Parse up to the closing bracket of the list or the last
            # complete line
            end = buffer.find(b')',nRemainder,nBytes)
            cut = end if end >= 0 else buffer.rfind(b'\n',0,nBytes) + 1
            if cut > 0:
                source = arrow.py_buffer(view[:cut])
                if parseThreads:
                    columns = arrow.csv.read_csv(source,**options).column(0).chunks
                else:
                    columns = (batch.column(0) for batch in arrow.csv.open_csv(source,**options))
                for column in columns:
                    if column.null_count > 0 or readValues + len(column) > flat.size:
                        return None
                    flat[readValues:readValues+len(column)] = column.to_numpy()
                    readValues += len(column)

            if end >= 0:
                asciiFp.seek(asciiFp.tell() - nBytes + end + 1)
                return readValues
            # Keep the incomplete line for the next chunk
            nRemainder = nBytes - cut
            buffer[:nRemainder] = buffer[cut:nBytes]
    except arrow.ArrowInvalid:
        return None


def _warnSlowParser():
    global _slowParserWarned
    if not _slowParserWarned:
        _slowParserWarned = True
        warnings.warn("ofReader parses ASCII files with numpy, which is slow for large "
                      "files. Build ofReader with a C compiler to get its fast parser "
                      "or install pyarrow.")


def _parseWithNumpy(asciiFp, dtype, flat, nBrackets=0):
    """Parse a list of white space separated values with numpy and return the
    number of read values"""
    hasBrackets = nBrackets > 0
    readValues = 0
    remainder = b''
    while True:
        buffer = asciiFp.read(_CHUNK_BYTES)
        if not buffer:
            raise ValueError("End of file reached inside of the data block")
        if isinstance(buffer,str):
            buffer = buffer.encode('utf-8', errors='ignore')
        if remainder:
            buffer = remainder + buffer

        # Find the closing bracket of the list
        if nBrackets == 0:
            end = buffer.find(b')')
        else:
            end = -1
            foundBrackets = buffer.count(b')')
            if foundBrackets > nBrackets:
                end = np.flatnonzero(np.frombuffer(buffer,dtype=np.uint8) == ord(')'))[nBrackets]

        if end < 0:
            # Parse up to the last complete value and keep the rest for the
            # next chunk
            cut = max(buffer.rfind(b'\n'),buffer.rfind(b' ')) + 1
            remainder = buffer[cut:]
            buffer = buffer[:cut]
            if nBrackets > 0:
                nBrackets -= foundBrackets - remainder.count(b')')
        else:
            asciiFp.seek(asciiFp.tell() - len(buffer) + int(end) + 1)
            buffer = buffer[:end]

        if hasBrackets:
            buffer = buffer.translate(_bracketsToSpace)

        if buffer and not buffer.isspace():
            # Older NumPy versions return a partial array for malformed text.
            # Treat their warning as an error even if the parsed count matches.
            with warnings.catch_warnings():
                warnings.filterwarnings('error', message='.*could not be read.*',
                                        category=DeprecationWarning)
                try:
                    values = np.fromstring(buffer,dtype=dtype,sep=' ')
                except DeprecationWarning as error:
                    raise ValueError("The data block contains invalid numeric data") from error
            if readValues + values.size > flat.size:
                raise ValueError(f"Found more than the expected {flat.size} values in the data block")
            flat[readValues:readValues+values.size] = values
            readValues += values.size

        if end >= 0:
            return readValues


def _readASCII(asciiFp, dtype, shape, nBrackets=0, out=None):
    """Read a list of ASCII values

    The file has to be positioned in front of the opening bracket of the list.
    The values are not parsed one by one but in large chunks.

    nBrackets is the number of closing brackets inside of the list, e.g., one
    per vector for a list of vectors. The list ends with the next closing
    bracket.
    """
    if out is None:
        out = np.empty(shape,dtype=dtype)
    # Parse directly into the output if its memory layout allows it
    data = out if out.flags.c_contiguous else np.empty(shape,dtype=dtype)
    flat = data.reshape(-1)

    _skipOpeningBracket(asciiFp)

    readValues = None
    if isinstance(asciiFp,io.BufferedReader):
        dataPos = asciiFp.tell()
        large = flat.size*2 >= _ARROW_MIN_BYTES
        # The compiled parser stores float64 and integer values without a
        # conversion, float64 can also be stored as float32
        if ((flat.dtype == dtype or (dtype == np.float64 and flat.dtype == np.float32))
                and dtype in (np.float64,np.int32,np.int64) and _loadFastParse()):
            readValues = _parseWithFastParse(asciiFp,flat,nBrackets)
        elif large and _loadArrow():
            if nBrackets == 0:
                readValues = _parseWithArrow(asciiFp,dtype,flat)
        elif large:
            _warnSlowParser()
        if readValues is None:
            asciiFp.seek(dataPos)
    if readValues is None:
        readValues = _parseWithNumpy(asciiFp,dtype,flat,nBrackets)

    if readValues != flat.size:
        raise ValueError(f"Expected {flat.size} values in the data block but found {readValues}")
    if data is not out:
        out[...] = data
    return out


def readFaceCompactList(filePath,fileFormat : ofFileFormat, binaryDataPos,nValues, printInfo=True):
    """Function to read OpenFOAMs faceCompactIOList

    Reading the face compact list requires an own function, as it is stored in
    a different format than typical vector or scalar fields.

    First a list of start indicies is read in and then in a second step the
    faces are constructed from the data block.
    Note that each face can have a different number of labels, thus they are
    returned as an array of label arrays.
    See also the CompactIOList.C file of OpenFOAM.
    """
    with open(filePath, mode='rb') as binaryFp:
        # Jump to pos
        binaryFp.seek(binaryDataPos)
        # Read the next byte and express as char
        binaryFp.read(1)
        # Discard this byte as it is the opening bracket of the data field

        startIndices = _readBinary(binaryFp,fileFormat.labelDataType,(nValues,))

        # The closing bracket is followed by the size and the opening bracket
        # of the face label block
        labelBlockPos = binaryFp.tell()
        listStart = _reListStart.search(binaryFp.read(256))
        if not listStart:
            raise ValueError("No face label block found in "+filePath)
        binaryFp.seek(labelBlockPos+listStart.end())

        if printInfo:
            print("Reading ",os.path.basename(filePath))
        labels = _readBinary(binaryFp,fileFormat.labelDataType,(int(listStart.group(1)),))

    nFaces = max(nValues-1,0)
    faces = np.empty(nFaces,dtype=object)
    startIndices = startIndices.tolist()
    for i in range(nFaces):
        faces[i] = labels[startIndices[i]:startIndices[i+1]]
    return faces

def readLabelField(binaryFp, fileFormat : ofFileFormat, nValues : int):
    return _readBinary(binaryFp,fileFormat.labelDataType,(nValues,))


def readScalarField(binaryFp, fileFormat : ofFileFormat, nValues : int):
    return _readBinary(binaryFp,fileFormat.scalarDataType,(nValues,))

def readVectorField(binaryFp, fileFormat : ofFileFormat, nValues : int):
    # Each vector has three elements, thus have to read three scalars
    return _readBinary(binaryFp,fileFormat.scalarDataType,(nValues,3))

def readParticlePosition(binaryFp, fileFormat : ofFileFormat, nValues : int, out=None):
    # Each particle is stored as a new line character and opening bracket,
    # the position, an integer for the orig particle ID and a closing bracket
    particleType = np.dtype([
        ('open',   'V2'),
        ('pos',    fileFormat.scalarDataType, (3,)),
        ('origId', f'V{fileFormat.labelByteSize}'),
        ('close',  'V1')])
    particles = _readBinary(binaryFp,particleType,(nValues,))
    if out is None:
        return np.ascontiguousarray(particles['pos'])
    out[...] = particles['pos']
    return out


def readLabelFieldASCII(asciiFp, fileFormat : ofFileFormat, nValues : int):
    return _readASCII(asciiFp,fileFormat.labelDataType,(nValues,))

def readScalarFieldASCII(asciiFp, fileFormat : ofFileFormat, nValues : int):
    return _readASCII(asciiFp,fileFormat.scalarDataType,(nValues,))

def readVectorFieldASCII(asciiFp, fileFormat : ofFileFormat, nValues : int):
    return _readASCII(asciiFp,fileFormat.scalarDataType,(nValues,3),nBrackets=nValues)

def readFaceList(asciiFp, fileFormat : ofFileFormat, nValues : int):
    _skipOpeningBracket(asciiFp)
    buffer = asciiFp.read()
    if isinstance(buffer,str):
        buffer = buffer.encode('utf-8', errors='ignore')

    # Each face is stored as <size>(<labels>), thus the closing bracket of the
    # list follows after one closing bracket per face
    closingBrackets = np.flatnonzero(np.frombuffer(buffer,dtype=np.uint8) == ord(')'))
    if len(closingBrackets) <= nValues:
        raise ValueError("End of file reached inside of the data block")
    buffer = buffer[:closingBrackets[nValues]].translate(_bracketsToSpace)
    values = np.zeros(0,dtype=fileFormat.labelDataType)
    if not buffer.isspace():
        values = np.fromstring(buffer,dtype=fileFormat.labelDataType,sep=' ')

    faces = []
    pos = 0
    for i in range(nValues):
        size = values[pos]
        faces.append(values[pos+1:pos+1+size])
        pos += size+1
    return faces

def readParticlePositionASCII(asciiFp, fileFormat : ofFileFormat, nValues : int, out=None):
    # Each particle is stored in the form (x y z) <labels>. Count the values
    # per particle with the first particle
    pos = asciiFp.tell()
    buffer = asciiFp.read(4096)
    asciiFp.seek(pos)
    if isinstance(buffer,str):
        buffer = buffer.encode('utf-8', errors='ignore')
    first = buffer.find(b'(',buffer.find(b'(')+1)
    if nValues > 1:
        end = buffer.find(b'(',first+1)
    else:
        end = buffer.find(b')',buffer.find(b')',first)+1)
    nComponents = max(len(buffer[first:end].translate(_bracketsToSpace).split()),3)

    if (isinstance(asciiFp,io.BufferedReader) and _loadFastParse()
            and fileFormat.scalarDataType in (np.float64,np.float32)):
        target = out if out is not None else np.empty((nValues,3),dtype=fileFormat.scalarDataType)
        if target.flags.c_contiguous and target.dtype in (np.float64,np.float32):
            _skipOpeningBracket(asciiFp)
            count = _parseWithFastParse(asciiFp,target.reshape(-1),nValues,nComponents)
            if count is not None:
                if count != nValues*nComponents:
                    raise ValueError(f"Expected {nValues*nComponents} values in the data block but found {count}")
                return target
            asciiFp.seek(pos)

    data = _readASCII(asciiFp,fileFormat.scalarDataType,(nValues,nComponents),nBrackets=nValues)
    if out is None:
        return np.ascontiguousarray(data[:,:3])
    out[...] = data[:,:3]
    return out


def _readDataBlock(fp, head : bytes, headerEnd : int, filePath, fileFormat : ofFileFormat,
                   printInfo=True, out=None):
    """Read the data block of a file opened in binary mode"""
    nValues, dataPos, uniformValue = _findDataBlock(head,headerEnd,filePath)
    binary = fileFormat.format == "binary"

    if printInfo:
        print("Reading ",os.path.basename(filePath))

    # The faces have a different size each and are returned as list of arrays
    if out is None and uniformValue is None:
        if binary and fileFormat.type == "faceCompactList":
            return readFaceCompactList(filePath,fileFormat,dataPos,nValues,printInfo=False)
        if not binary and fileFormat.type == "faceList":
            fp.seek(dataPos)
            return readFaceList(fp,fileFormat,nValues)

    dtype, shape = _dataLayout(filePath,fileFormat,nValues)
    if out is not None and out.shape != shape:
        raise ValueError(f"The data block of {filePath} has the shape {shape} "
                         f"but the shape {out.shape} is expected.")

    if uniformValue is not None:
        if out is None:
            out = np.empty(shape,dtype=dtype)
        out[...] = np.fromstring(uniformValue.translate(_bracketsToSpace),dtype=dtype,sep=' ')
        return out

    if binary:
        # Discard the opening bracket of the data field
        fp.seek(dataPos+1)
        if fileFormat.type == "particlePosition":
            return readParticlePosition(fp,fileFormat,nValues,out=out)
        return _readBinary(fp,dtype,shape,out=out)
    else:
        fp.seek(dataPos)
        if fileFormat.type == "particlePosition":
            return readParticlePositionASCII(fp,fileFormat,nValues,out=out)
        nBrackets = nValues if fileFormat.type == "vectorField" else 0
        return _readASCII(fp,dtype,shape,nBrackets=nBrackets,out=out)


def readBinaryDataBlock(filePath,fileFormat : ofFileFormat, printInfo=True):
    with open(filePath, mode='rb') as fp:
        head = fp.read(_HEAD_BYTES)
        headerEnd = ofFileFormat()._parseHeader(head,printInfo=False)
        return _readDataBlock(fp,head,headerEnd,filePath,fileFormat,printInfo=printInfo)


def readASCIIDataBlock(filePath,fileFormat : ofFileFormat, printInfo=True):
    return readBinaryDataBlock(filePath,fileFormat,printInfo=printInfo)


def readOpenFOAMDictionary(filename,**kwargs):
    """Reads an OpenFOAM dictionary, e.g., cloudProperties file

    This function reads a file and creates a python dictionary for each entry
    enclosed by curly braces.
    """
    with open(filename, "r") as f:
        text = f.read()

    # --- 1. Remove comments (// ...) ---
    text = re.sub(r"//.*", "", text)

    # --- 2. Tokenize braces, semicolons, and parentheses ---
    # Keep them as separate tokens
    tokens = re.split(r"(\{|\}|;)", text)
    tokens = [t.strip() for t in tokens if t.strip()]

    root = {}
    stack = [(root, None)]
    current_dict, current_name = root, None
    key_buffer = []

    for token in tokens:
        if token == "{":
            # Start new dictionary
            new_dict = {}
            if current_name is None and key_buffer:
                current_name = key_buffer.pop()
            if current_name is not None:
                current_dict[current_name] = new_dict
            stack.append((current_dict, current_name))
            current_dict, current_name = new_dict, None
            key_buffer = []

        elif token == "}":
            # End current dictionary
            current_dict, current_name = stack.pop()
            key_buffer = []

        elif token == ";":
            # Commit key-value pair
            if len(key_buffer) == 2:
                key, value = key_buffer
                current_dict[key] = value
            elif len(key_buffer) > 2:
                key = key_buffer[0]
                value = " ".join(key_buffer[1:])
                current_dict[key] = value
            elif len(key_buffer) == 1:
                current_dict[key_buffer[0]] = None
            key_buffer = []

        else:
            # Handle grouped values like (0 0 47.0)
            if token.startswith("(") and token.endswith(")"):
                key_buffer.append(token)
            else:
                # Split regular tokens on whitespace
                parts = token.split()
                key_buffer.extend(parts)
                if len(key_buffer) == 1:
                    current_name = key_buffer[0]
                # do not reset until we hit ; or { or }

    return root
