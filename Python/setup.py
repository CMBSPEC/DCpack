"""Build DCpack from the C++ sources in the checkout or a standalone source archive."""

from pathlib import Path
import re
from shutil import copy2
import sys

import pybind11
from setuptools import Extension, setup
from setuptools.command.sdist import sdist


# A checkout uses the parent project directly. Only source archives need their own copy.
root = Path("native") if Path("native").is_dir() else Path("..")
source = "Source/DC_mixing_matrix.cpp"
version_header = "Include/DCpack.h"
headers = [version_header, "Include/DC_mixing_matrix.h", "Source/DC_wien_coefficients.inc"]
version = re.search(r'#define DCPACK_VERSION "([^"]+)"', (root / version_header).read_text()).group(1)


class DCpackSource(sdist):
    def make_release_tree(self, base_dir, files):
        super().make_release_tree(base_dir, [f for f in files if ".." not in Path(f).parts])
        for path in [source, *headers]:
            dest = Path(base_dir) / "native" / path
            dest.parent.mkdir(parents=True, exist_ok=True)
            copy2(root / path, dest)


setup(
    version=version,
    ext_modules=[
        Extension(
            "dcpack._core",
            ["bindings.cpp", str(root / source)],
            include_dirs=[pybind11.get_include(), str(root / "Include")],
            depends=[str(root / path) for path in headers],
            language="c++",
            extra_compile_args=[] if sys.platform == "win32" else ["-std=c++11", "-fvisibility=hidden"],
        )
    ],
    cmdclass={"sdist": DCpackSource},
)
