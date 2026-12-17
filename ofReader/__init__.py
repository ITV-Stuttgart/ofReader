"""OpenFOAM readers; load particle visualization dependencies on demand."""

from .sampleLineReader import sampleLineReader
from .fvMesh import fvMesh
from .ofFileReader import readOpenFOAMFile, readFields, readOpenFOAMDictionary
from .fileHeader import FileHeader
from .ofBoundaryData import ofBoundaryData
from .ofvolField import ofVolField
from .ofFileWriter import writeOpenFOAMFile
from .samplePlaneReader import samplePlaneReader

__all__ = ["sampleLineReader",
           "fvMesh",
           "MapParticleToPlane",
           "readOpenFOAMFile",
           "readFields",
           "readOpenFOAMDictionary",
           "FileHeader",
           "ofBoundaryData",
           "ofVolField",
           "writeOpenFOAMFile",
           "samplePlaneReader"]


def __getattr__(name):
    if name == "MapParticleToPlane":
        from .mapParticleToPlane import MapParticleToPlane
        globals()[name] = MapParticleToPlane
        return MapParticleToPlane
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
