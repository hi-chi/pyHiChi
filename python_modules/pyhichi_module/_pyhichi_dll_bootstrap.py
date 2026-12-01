"""Registers necessary dynamic libraries (on Windows)"""
import os
import sys

HANDLES = []

def add_path(path):
    if path and os.path.isdir(path):
        try:
            HANDLES.append(os.add_dll_directory(path))
        except (OSError, AttributeError):
            pass

def setup():
    if sys.platform != "win32":
        return
    
    # pip / conda packages (mkl, intel-openmp)
    for prefix in {sys.prefix, sys.exec_prefix}:
        if prefix:
            add_path(os.path.join(prefix, "Library", "bin"))
    
    # Intel oneAPI
    for var, sub in [
        ("ONEAPI_ROOT", ("compiler", "latest", "bin")),
        ("ONEAPI_ROOT", ("compiler", "latest", "windows", "bin")),
        ("ONEAPI_ROOT", ("mkl", "latest", "bin")),
        ("MKLROOT",     ("bin",)),
    ]:
        root = os.environ.get(var)
        if root:
            add_path(os.path.join(root, *sub))

setup()
