"""Build the optional ASCII parser; project metadata lives in pyproject.toml."""
from setuptools import Extension, setup

setup(ext_modules=[Extension('ofReader._fastParse', ['ofReader/_fastParse.c'], optional=True)])
