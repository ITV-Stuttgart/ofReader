"""Read and preserve OpenFOAM patch entries, including binary value lists."""
import io
import copy
import re
import numpy as np
from .fileHeader import FileHeader

_LIST = re.compile(rb'nonuniform\s+List<([^>]+)>\s+(\d+)\s*\(')
_COMPONENTS = {b'scalar': 1, b'label': 1, b'vector': 3,
               b'sphericalTensor': 1, b'symmTensor': 6, b'tensor': 9}


def _token(text, pos):
    """Return a token and its byte bounds, skipping whitespace and comments."""
    while pos < len(text):
        if text[pos:pos+1].isspace():
            pos += 1
        elif text.startswith(b'//', pos):
            end = text.find(b'\n', pos)
            pos = len(text) if end < 0 else end+1
        elif text.startswith(b'/*', pos):
            end = text.find(b'*/', pos+2)
            if end < 0:
                raise EOFError('Unterminated OpenFOAM comment')
            pos = end+2
        else:
            break
    start = pos
    if pos == len(text):
        return b'', pos, pos
    if text[pos] == ord('"'):
        pos += 1
        while pos < len(text):
            if text[pos] == ord('\\'):
                pos += 2
            elif text[pos] == ord('"'):
                return text[start:pos+1], start, pos+1
            else:
                pos += 1
        raise EOFError('Unterminated OpenFOAM string')
    if text[pos] in b'{}();[]':
        return text[pos:pos+1], pos, pos+1
    while pos < len(text) and not text[pos:pos+1].isspace() and text[pos] not in b'{}();[]':
        pos += 1
    return text[start:pos], start, pos


def _list_layout(match, header):
    kind = match.group(1)
    if kind not in _COMPONENTS:
        raise ValueError('Unsupported boundary list type: '+repr(kind))
    dtype = np.dtype(header.labelDataType if kind == b'label' else header.scalarDataType)
    return int(match.group(2)), _COMPONENTS[kind], dtype


def _entry(text, pos, header):
    """Locate one entry, stepping over binary payloads by their declared size."""
    first, start, end = _token(text, pos)
    match = _LIST.match(text, start)
    if match and header.format == 'binary':
        count, components, dtype = _list_layout(match, header)
        end = match.end()+count*components*dtype.itemsize
        if end >= len(text):
            raise ValueError("Invalid or truncated binary boundary list")
        token, _, end = _token(text, end)
        if token != b')':
            raise ValueError('Invalid or truncated binary boundary list')
        token, stop, end = _token(text, end)
        if token != b';':
            raise ValueError('Missing semicolon after boundary list')
        return text[start:stop].strip(), end
    depth = []
    pos = start
    while True:
        token, begin, pos = _token(text, pos)
        if not token:
            raise EOFError('Unterminated boundary entry')
        if token == b';' and not depth:
            return text[start:begin].strip(), pos
        if token in (b'(', b'{', b'['):
            depth.append({b'(': b')', b'{': b'}', b'[': b']'}[token])
        elif token in (b')', b'}', b']'):
            if not depth or token != depth.pop():
                raise ValueError('Unbalanced boundary entry')
            # Nested dictionaries do not require a terminating semicolon.
            if first == b'{' and not depth:
                return text[start:pos].strip(), pos


def _numbers(raw, header):
    match = _LIST.match(raw)
    if match:
        count, components, dtype = _list_layout(match, header)
        shape = (count,) if components == 1 else (count, components)
        if header.format == 'binary':
            result = np.frombuffer(raw, dtype=dtype, count=count*components,
                                   offset=match.end()).copy()
        else:
            body = raw[match.end():raw.rfind(b')')].translate(bytes.maketrans(b'()', b'  '))
            # Conversion must reject invalid tokens rather than return partial data.
            result = np.array(body.split(), dtype=dtype)
        if result.size != count*components:
            raise ValueError('Boundary list size does not match its values')
        return result.reshape(shape)
    body = raw.strip()
    if body.startswith(b'uniform'):
        body = body[len(b'uniform'):].strip()
    body = body.translate(bytes.maketrans(b'()', b'  '))
    return np.array(body.split(), dtype=header.scalarDataType)


def _numeric_text(data):
    array = np.asarray(data)
    if array.ndim == 0:
        return format(array.item(), '.17g').encode()
    if array.ndim == 1:
        return b' '.join(format(value.item(), '.17g').encode() for value in array)
    return b'\n'.join(b'('+_numeric_text(row)+b')' for row in array)


def _write(fp, content):
    if isinstance(fp, (io.BufferedIOBase, io.RawIOBase)) or 'b' in getattr(fp, 'mode', ''):
        fp.write(content)
    else:
        fp.write(content.decode('utf-8'))


class Patch:
    def __init__(self, name):
        self.name = name
        self.entries = {'type': b'empty'}
        self._arrays = {}
        self._header = FileHeader()

    @property
    def type(self):
        return self.entries['type'].decode()

    @type.setter
    def type(self, value):
        self.entries['type'] = str(value).encode()

    def _get_array(self, key):
        if key not in self._arrays:
            self._arrays[key] = _numbers(self.entries[key], self._header)
        return self._arrays[key]

    @property
    def data(self):
        return self._get_array('value') if 'value' in self.entries else np.empty(0)

    @data.setter
    def data(self, value):
        if 'value' not in self.entries:
            array = np.asarray(value)
            self.entries['value'] = (b'uniform 0' if array.ndim <= 1 else
                                     b'nonuniform List<vector> 0()')
        self._arrays['value'] = np.asarray(value)

    value = property(lambda self: self.data, lambda self, value: setattr(self, 'data', value))
    fieldInf = property(lambda self: self._get_array('fieldInf'),
                        lambda self, value: self._set_array('fieldInf', value))
    gamma = property(lambda self: float(self.entries['gamma']),
                     lambda self, value: self.entries.__setitem__('gamma', str(value).encode()))
    lInf = property(lambda self: float(self.entries['lInf']),
                    lambda self, value: self.entries.__setitem__('lInf', str(value).encode()))

    def _set_array(self, key, value):
        self.entries.setdefault(key, b'0')
        self._arrays[key] = np.asarray(value)

    def write(self, fp, file_header=None):
        header = file_header or FileHeader()
        binary = header.format.lower() == 'binary'
        _write(fp, self.name.encode()+b'\n{\n')
        for key, raw in self.entries.items():
            match = _LIST.match(raw)
            convert = match and (
                self._header.format.lower() != header.format.lower() or
                _list_layout(match, self._header)[2] != _list_layout(match, header)[2])
            if key in self._arrays or convert:
                data = self._get_array(key)
                if match:
                    kind = match.group(1)
                    _, _, dtype = _list_layout(match, header)
                    body = np.asarray(data, dtype=dtype).tobytes() if binary else _numeric_text(data)
                    raw = b'nonuniform List<'+kind+b'>\n'+str(len(data)).encode()+b'\n('+body+b')'
                else:
                    body = _numeric_text(data)
                    if data.size > 1:
                        body = b'('+body+b')'
                    raw = (b'uniform ' if raw.startswith(b'uniform') else b'')+body
            terminator = b'' if raw.startswith(b'{') else b';'
            _write(fp, b'    '+key.encode()+b' '+raw+terminator+b'\n')
        _write(fp, b'}\n')


class ofBoundaryData:
    def __init__(self):
        self._patches = {}

    @property
    def patches(self):
        return self._patches

    def __getitem__(self, key):
        return self._patches[key]

    def addPatch(self, patchName, patchType):
        patch = WaveTransmissive_Patch(patchName) if patchType == 'waveTransmissive' else Patch(patchName)
        patch.type = patchType
        self._patches[patchName] = patch
        return patch

    def read(self, fp, file_header):
        text = fp.read()
        if isinstance(text, str):
            text = text.encode()
        pos = 0
        self._patches = {}
        while True:
            token, _, pos = _token(text, pos)
            if not token:
                raise EOFError('EOF before boundaryField entry')
            if token == b'boundaryField':
                break
        token, _, pos = _token(text, pos)
        if token != b'{':
            raise ValueError('Missing opening brace of boundaryField')
        while True:
            name, _, pos = _token(text, pos)
            if name == b'}':
                return
            if not name:
                raise EOFError('Unterminated boundaryField')
            token, _, pos = _token(text, pos)
            if token != b'{':
                raise ValueError('Missing opening brace of patch '+repr(name))
            patch = Patch(name.decode())
            patch._header = copy.copy(file_header)
            while True:
                key, _, pos = _token(text, pos)
                if key == b'}':
                    break
                if key == b';':
                    continue
                if not key:
                    raise EOFError('Unterminated boundary patch')
                patch.entries[key.decode()], pos = _entry(text, pos, file_header)
            self._patches[patch.name] = patch

    def write(self, fp, file_header=None):
        if isinstance(fp, (str, bytes)) or hasattr(fp, '__fspath__'):
            with open(fp, 'ab') as stream:
                return self.write(stream, file_header)
        _write(fp, b'boundaryField\n{\n')
        for patch in self._patches.values():
            patch.write(fp, file_header)
        _write(fp, b'}\n')


class Cyclic_Patch(Patch):
    def __init__(self, name):
        super().__init__(name)
        self.type = 'cyclic'


class Empty_Patch(Patch):
    pass


class Calculated_Patch(Patch):
    def __init__(self, name):
        super().__init__(name)
        self.type = 'calculated'


class WaveTransmissive_Patch(Patch):
    def __init__(self, name):
        super().__init__(name)
        self.type = 'waveTransmissive'
        self.gamma = 1.0
        self.fieldInf = np.array([0.0])
        self.lInf = 0.0
        self.value = np.array([0.0])


# Compatibility with the previous patch class names.
_patch = Patch
_cyclic = Cyclic_Patch
_empty = Empty_Patch
_waveTransmissive = WaveTransmissive_Patch
