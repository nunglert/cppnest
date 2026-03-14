import os
from setuptools import setup, find_packages
from pybind11.setup_helpers import Pybind11Extension, build_ext

# Root of the C++ project (one level up from python/)
project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

common_include_dirs = [
    os.path.join(project_root, "src", "core"),
    os.path.join(project_root, "src", "postprocess"),
    os.path.join(project_root, "src", "toy"),
    os.path.join(project_root, "include", "eigen"),
    os.path.join(project_root, "include", "argparse"),
]

ext_modules = [
    Pybind11Extension(
        "cppnest._pybind_analyse",
        [os.path.join("cppnest", "bindings", "pybind_analyse.cpp")],
        include_dirs=[
            os.path.join(project_root, "src", "postprocess"),
        ],
        extra_compile_args=["-fopenmp"],
        extra_link_args=["-fopenmp"],
    ),
    Pybind11Extension(
        "cppnest._pybind_simulation",
        [os.path.join("cppnest", "bindings", "pybind_simulation.cpp")],
        include_dirs=common_include_dirs,
        extra_compile_args=["-fopenmp"],
        extra_link_args=["-fopenmp"],
    ),
]

setup(
    ext_modules=ext_modules,
    cmdclass={"build_ext": build_ext},
)
