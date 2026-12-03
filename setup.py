"""This file is part of Simple MSSP.
Simple MSSP is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.

setup.py
Build tool for building the python-3 simple-mssp module
Author: Max Croucher
Email: mpccroucher@gmail.com
September 2025
"""

import numpy
from distutils.core import setup, Extension
from setuptools import setup, Extension

def main():
    setup(name="SimpleMSSP",
        version="1.0",
        description="Fast tools for single source shortest path routing on geometric weighted surfaces.",
        author="Max Croucher",
        author_email="mpccroucher@gmail.com",
        ext_modules=[Extension("SimpleMSSP", ["src/pathfinding.c", "src/heap.c", "src/sssplib.c"])],
        packages=['src'],
        include_dirs=[numpy.get_include()],
        package_data={"src": ["*.h"]}
    )

if __name__ == "__main__":
    main()
