# ofReader - Python Library for OpenFOAM

Python functions to read OpenFOAM data for post processing.

## Installation

Starting with version 0.4.0 the project uses the TOML file for project builds.

1. Make sure you have the required packages installed:
   ```bash
   pip install --upgrade pip setuptools wheel
   ```
2. Use `pip install .` to install the **ofReader** package.

## Usage

After installing the python library import it with

```python
from ofReader import sampleLineReader

# Load data from a sample line
data = sampleLineReader('../postProcessing/sample/line_alpha.liquid_k_rho_sigma.csv')
# Access data sets by name of the field, e.g.:
# data['x'] => for position
# data['alpha.liquid'] => for the liquid.alpha field
# data['k'] => for the turb. kin. energy
```

## Reader return types

Raw reads now return NumPy arrays by default. Existing code using volume-field
objects should add `readBoundary=True`, including when accessing boundary data.
The following complete-field examples include that option.

## Load OpenFOAM Fields and Mesh

The OpenFOAM fields can be read with
```python
from ofReader.ofFileReader import readOpenFOAMFile
# E.g. read the velocity field of time step 0.005s
pathToFile = '0.005/U'
eulerianData_field = readOpenFOAMFile(pathToFile, readBoundary=True)

# To load a decomposed OpenFOAM file use
velocity_field = readOpenFOAMFile('/path/to/case',fileName='U', time=0.05, decomposed=True)

# This also works for Lagrangian data
pathToLagrangianData = '0.005/lagrangian/cloudName/pos'
lagrangianData = readOpenFOAMFile(pathToFile, readBoundary=True)
```
Reading a volScalarField or volVectorField returns a 
[ofVolField](./ofReader/ofvolField.py) python class which provides access to 
the internal field and the boundary data.
```python
eulerianData_field = readOpenFOAMFile(pathToFile, readBoundary=True)
# Return the internal field as numpy array
internal_field = eulerianData_field.internal_data

# Return the boundary data of a given patch name
wall_patch = eulerianData_field.boundary["wall"]
```

For the Eulerian fields the position of the entries is stored in the fvMesh 
object. Therefore, an fvMesh python class is provided which can read the 
mesh and provides an interface for the cells:
```python
from ofReader.fvMesh import fvMesh
mesh = fvMesh(pathToCase)
# Get cell center points as list of arrays
center = mesh.centers()
```
> [!TIP]
> However, the class is very slow and time consuming, if only the position of the
> cells is of interest use the built in `postProcess -func writeCellCentres` function of 
> OpenFOAM.


## Write OpenFOAM File

To write a data block as an OpenFOAM file, a file header and boundaries have
to be defined.

```python
import numpy as np
from ofReader.fileHeader import FileHeader
from ofReader import *

# First create an OpenFOAM file header
header = FileHeader()
# Store a scalar field
header.type = "scalar"

# Create the internal data
data = np.array(100)

# Create a list of boundaries
# Currently still WIP, best to use empty
boundary = ofBoundaryData
boundary.addPatch('inlet','empty')

# dimensions of the field in OpenFOAM format
field_dimensions = [0,0,0,0,0,0,0]

# Write OpenFOAM file
writeOpenFOAMFile('Path/to/file',
    header,
    data,
    boundary,
    field_dimensions)
```


## Sample Particle Data to Plane

In Lagrangian simulations, a common use case is to map particle 
data onto a plane - particularly useful for circumferential or axisymmetric 
setups. For this purpose, the `MapParticleToPlane` class is provided.

This class allows you to:

- Define an arbitrary sampling plane via a point and normal vector.
- Project particle data (e.g., position, velocity, diameter) onto that plane.
- Export the sampled data for visualization or further analysis.

### Basic Usage

```python
import ofReader as of

# Load lagrangian data:
pos = of.readOpenFOAMFile('path/to/case/lagrangian/droplet/positions')
# Load a field, e.g., the diameter
d = of.readOpenFOAMFile('path/to/case/lagrangian/droplet/d')


# Create the object
mapper = of.MapParticleToPlane()

# Create the plane to map to, either by reading an existing plane
# or creating one -- See als MapToParticlePlane class
mapper.createPlane(pos=pos, coords=(0,1), cylinderDomain=True)

mapper.map(pos,d)

```

To visualize the plane, it can be plotted with matplotlibs by using the plot 
function, or by writing out the plane as a VTK file. 

```python
import matplotlib.pyplot as plt

# Plot the plane in python
plt.figure()
ax = plt.gca()
mapper.plot(ax)

# Write out as VTK file
mapper.writeVTKFile('myVtkFile.vtk')
```


> [!NOTE]
> This class is particularly useful for post-processing particle-laden flows simulated with OpenFOAM.

## Tests

Install the python tests with:
```bash
pip install .[test]
```
Run the tests with:
```bash
pytest
```



## Preserve a complete velocity field

Volume-field reads preserve patches without values (including cyclic), uniform
and nonuniform patch values, and other entries such as gamma, fieldInf and lInf.
Both ASCII and binary output are supported. The source file is never overwritten
unless explicitly supplied as the destination.

```python
from ofReader import readOpenFOAMFile, writeOpenFOAMFile

field = readOpenFOAMFile('/path/to/U_DNSbinary', readBoundary=True)
field.internal_data *= 0.5  # Example scale factor
# Edit boundary velocities explicitly if they should also scale.
field.header.format = 'binary'
writeOpenFOAMFile('/path/to/scaled/U', field.header, field.internal_data,
                  field.boundary, field.dimensions)
```

Read patch values via `field.boundary['top'].data`; other properties and nested
dictionaries are preserved. The output directory must already exist.


## Read several fields together

```python
from ofReader import readFields
Y = readFields('/path/to/case', '0.005', ['H2', 'O2', 'H2O'])
```

This returns a single `[nFields,nCells]` array, or `[nFields,nCells,3]` for vectors.
Use `decomposed=True` for processor directories; `meshOrder=True` restores mesh
cell order using cellProcAddressing. `dtype=np.float32` selects smaller output
storage. Decomposed Lagrangian scalars can be read with
`readOpenFOAMFile(case, time='0.005', fileName='m', decomposed=True, lagrangianCloud=1)`.
Pass time-directory names as strings to preserve their exact spelling.


## Performance and limits

```python
from ofReader.ofFileReader import asciiParser
print(asciiParser())  # 'compiled', 'pyarrow', or 'numpy'
```

The compiled parser reads scalar/vector lists and particle coordinates in chunks.
Without it, large scalar lists can use optional `pyarrow`; other lists use NumPy.
Malformed numeric input raises an error. For Arrow threading set
`ofReader.ofFileReader.parseThreads = True`. Binary fields avoid ASCII parsing.
See [PERFORMANCE.md](PERFORMANCE.md) for measurements and methodology.

`.gz` decompression, collated processor directories, and MSB byte order are not
supported. Boundary entries are preserved literally; dictionary directives and
external includes are not expanded. Dictionary reading does not evaluate
OpenFOAM expressions.
