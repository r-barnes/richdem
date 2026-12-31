import glob
import re
import subprocess
import sys
from pathlib import Path

import setuptools
from pybind11.setup_helpers import Pybind11Extension
from setuptools.command.build_ext import build_ext as _build_ext

# This directory links to the parts of RichDEM which are needed. Don't link to the root of
# the repository: it contains this directory, so the package would contain itself.
RICHDEM = "lib/richdem"

COMPILE_ARGS = {
    "msvc": ["/std:c++20", "/O2"],
    "unix": ["-std=c++20", "-O3", "-fvisibility=hidden", "-Wno-unknown-pragmas"],
}
LINK_ARGS = {"msvc": [], "unix": []}

# Apple's compiler doesn't come with OpenMP and Microsoft's supports only an old version.
# RichDEM works without it.
if sys.platform.startswith("linux"):
    COMPILE_ARGS["unix"].append("-fopenmp")
    LINK_ARGS["unix"].append("-fopenmp")


class build_ext(_build_ext):
    """Chooses arguments based on the compiler, which isn't known until now"""

    def build_extensions(self):
        compiler = "msvc" if self.compiler.compiler_type == "msvc" else "unix"
        for ext in self.extensions:
            ext.extra_compile_args = COMPILE_ARGS[compiler]
            ext.extra_link_args = LINK_ARGS[compiler]
        super().build_extensions()


def git(*args):
    try:
        return subprocess.run(
            ["git", *args], check=True, capture_output=True, text=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "Unknown"


def version():
    header = Path(RICHDEM, "include/richdem/common/version.hpp").read_text(encoding="utf-8")
    return re.search(r'#define RICHDEM_VERSION "([^"]+)"', header).group(1)


setuptools.setup(
    version=version(),
    packages=["richdem"],
    ext_modules=[
        Pybind11Extension(
            "richdem._partition", ["src/partition.cpp"],
            include_dirs=[f"{RICHDEM}/include"],
            depends=sorted(glob.glob(f"{RICHDEM}/include/richdem/partitioning/*.hpp")),
        ),
        Pybind11Extension(
            "richdem._richdem",
            ["src/pywrapper.cpp", *sorted(glob.glob(f"{RICHDEM}/src/**/*.cpp", recursive=True))],
            include_dirs=[f"{RICHDEM}/include"],
            # Without this, changing a header doesn't cause a rebuild
            depends=sorted(glob.glob(f"{RICHDEM}/include/richdem/**/*.hpp", recursive=True)),
            define_macros=[
                ("RICHDEM_COMPILE_TIME", f'"{git("log", "-1", "--pretty=%ci")}"'),
                ("RICHDEM_GIT_HASH", f'"{git("log", "-1", "--pretty=%h")}"'),
                ("RICHDEM_NO_PROGRESS", None),
            ],
        )
    ],
    cmdclass={"build_ext": build_ext},
)
