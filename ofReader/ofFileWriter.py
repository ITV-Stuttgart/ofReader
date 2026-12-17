"""Write complete ASCII or binary scalar and vector volume fields."""
from pathlib import Path
import numpy as np
from .fileHeader import FileHeader


def writeOpenFOAMFile(filePath, fileFormat: FileHeader, data, boundaryData, dimensions):
    data = np.asarray(data)
    field_class = fileFormat.fieldClass
    if field_class not in ('volScalarField', 'volVectorField'):
        field_class = {'scalar': 'volScalarField', 'scalarField': 'volScalarField',
                       'volScalarField': 'volScalarField', 'vectorField': 'volVectorField',
                       'volVectorField': 'volVectorField'}.get(fileFormat.type)
    if field_class is None:
        raise ValueError('Only scalar and vector volume fields can be written')
    if data.ndim != (2 if field_class == 'volVectorField' else 1):
        raise ValueError('Data shape does not match field class '+field_class)
    if data.ndim == 2 and data.shape[1] != 3:
        raise ValueError('Vector fields require three components')
    if dimensions is None or len(dimensions) != 7:
        raise ValueError('A volume field requires seven dimensions')
    format_name = fileFormat.format.lower()
    if format_name not in ('ascii', 'binary'):
        raise ValueError('Unsupported output format: '+format_name)
    dtype = np.dtype(fileFormat.scalarDataType)
    filePath = Path(filePath)
    header = ('FoamFile\n{\n    version 2.0;\n    format '+format_name+';\n'
              '    arch "LSB;label='+str(fileFormat.labelSize)+';scalar='+str(fileFormat.scalarSize)+'";\n'
              '    class '+field_class+';\n    object '+filePath.name+';\n}\n\n'
              'dimensions ['+' '.join(str(int(v)) for v in dimensions)+'];\n\n'
              'internalField nonuniform List<'+('vector' if data.ndim == 2 else 'scalar')+'>\n'
              +str(len(data))+'\n(')
    with filePath.open('wb') as fp:
        fp.write(header.encode())
        if format_name == 'binary':
            # tofile avoids an additional copy of a large contiguous field.
            np.asarray(data, dtype=dtype).tofile(fp)
        else:
            fp.write(b'\n')
            if data.ndim == 2:
                np.savetxt(fp, data, fmt='(%.17g %.17g %.17g)')
            else:
                np.savetxt(fp, data, fmt='%.17g')
        fp.write(b');\n\n')
        boundaryData.write(fp, fileFormat)
        fp.write(b'\n// ************************************************************************* //\n')
