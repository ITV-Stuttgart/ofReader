"""
Read an OpenFOAM field, e.g., a volScalarField or lagrangian fields with the 
function
   
    readOpenFOAMFile(filePath)

For e.g. a volScalarField it is often necessary to know the mesh. To read in 
the mesh the class fvMesh is provided.

"""

import numpy as np
from tqdm import tqdm
import sys
import os
import re
from ofReader.fileHeader import FileHeader
from ofReader.ofBoundaryData import ofBoundaryData
from ofReader.ofvolField import ofVolField
from ofReader.ofReadSupportFunctions import *

# ==============================================================================
# Helper Functions 
# ==============================================================================
def readOpenFOAMFile(filePath, **kwargs):
    """Read raw data, or a complete volume field including patch entries.

    Volume fields retain main's object-returning API. readBoundary=False
    explicitly requests only the internal NumPy array.
    """
    if bool(kwargs.get('decomposed', False)):
        if 'time' not in kwargs or 'fileName' not in kwargs:
            raise ValueError('Decomposed reads require time and fileName')
        collated, _ = has_processors_dir(filePath)
        if collated:
            raise NotImplementedError('Collated processor directories are unsupported')
        processors = sorted((name for name in os.listdir(filePath)
                             if re.fullmatch(r'processor\d+', name)),
                            key=lambda name: int(name[9:]))
        if not processors:
            raise FileNotFoundError('No processor directories found')
        time = kwargs['time']
        time_name = time if isinstance(time, str) else f'{time:g}'
        parts = []
        for processor in processors:
            path = os.path.join(filePath, processor, time_name, kwargs['fileName'])
            parts.append(readOpenFOAMFile(path, readBoundary=False))
        return np.concatenate(parts)

    header = FileHeader()
    header.readFile(filePath)
    binary = header.format == 'binary'
    with open(filePath, 'rb' if binary else 'r') as fp:
        if header.fieldType != 'volField':
            return (readBinaryDataBlock if binary else readASCIIDataBlock)(fp, header)
        head = fp.read(65536)
        if isinstance(head, bytes):
            head = head.decode('utf-8', errors='ignore')
        fp.seek(0)
        data = (readBinaryInternalField if binary else readASCIIInternalField)(fp, header)
        if not kwargs.get('readBoundary', True):
            return data
        boundary = ofBoundaryData()
        boundary.read(fp, header)
        field = ofVolField()
        field.internal_data = data
        field.boundary = boundary
        field.header = header
        dimensions = re.search(r'\bdimensions\s*\[([^]]+)\]', head)
        field.dimensions = [int(x) for x in dimensions.group(1).split()] if dimensions else None
        return field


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


