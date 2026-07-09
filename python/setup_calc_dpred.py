"""
Build Script for the calc_dpred Cython Extension

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    setuptools/Cython build script that compiles calc_dpred.pyx into
    the calc_dpred native extension used by pfact2dpred.py and
    exPfact.py to evaluate the forward deuterium-uptake model quickly.

Inputs:
    calc_dpred.pyx source file (compiled with -O3, boundscheck/wraparound
    disabled, C division enabled).

Outputs:
    Compiled calc_dpred extension module (e.g. via `python
    setup_calc_dpred.py build_ext --inplace`).
"""

from setuptools import setup, Extension
from Cython.Build import cythonize
import numpy as np

extensions = [
    Extension(
        name="calc_dpred",
        sources=["calc_dpred.pyx"],
        include_dirs=[np.get_include()],
        define_macros=[("NPY_NO_DEPRECATED_API", "NPY_1_7_API_VERSION")],
        extra_compile_args=["-O3"],  
        language="c",  
    )
]

setup(
    name="calc_dpred",
    ext_modules=cythonize(
        extensions,
        language_level=3,  
        compiler_directives={
            "boundscheck": False,
            "wraparound": False,
            "cdivision": True
        }
    ),
)
