## Python Interface
The extension module `SimpleMSSP` is designed to expose the primary functionality of the routing tools to a Python program. Input and outputs are done using Python lists or NumPy arrays, with the latter being the preferred choice.
### Dependencies
The following modules or libraries are required to build, use or test the Python interface.
#### Python Modules:
* [build](https://pypi.org/project/build/) (building)
* [numpy>=2.0](https://pypi.org/project/numpy/) (using and testing)
#### Libraries:
The NumPy C API is required to build this module from source, and is not required to use a compiled build.
* [numpy C API](https://numpy.org/doc/stable/reference/c-api/index.html) (building)
The NumPy C API should be automatically downloaded when downloading the Python module.
* On windows, you may need [Microsoft Visual C++](https://visualstudio.microsoft.com/visual-cpp-build-tools/). Python's build tool will complain if you need it.
### Usage
Everything is done using the `Surface` class, which exposes the routing algorithms used by this module.
#### Initialisation

An instance of the `Surface` class is initialised with a 2-dimensional iterable such as a Python list of lists or a NumPy array. This array represents the search space, which a `Surface`'s routing algorithms will traverse during the execution of a search algorithm.
```Python
>>> from SimpleMSSP import Surface
>>> S = Surface([[1,2,3],[4,5,6]])
```
#### Attributes

After initialisation, a `Surface` object has a number of read-only attributes available to the programmer. They are as follows:
* Integers `Surface.height` and `Surface.width`. These values represent the dimensions of the search space, or the lengths of the outer and inner arrays (respectively) that comprise a search space. For example, the `Surface` object initialised in the previous code block has a width of 3 and a height of 2.
* Tuple `Surface.shape`. This tuple is simply a wrapper for the height and width of the search space.
* NumPy Array `Surface.cost_surface`. This read-only floating-point array directly references the search space stored in a `Surface` object, and can thus be used to refer back to a search space after the object used to initialise the `Surface` object has been destroyed.
* NumPy Array `Surface.distances`. This read-only floating-point array contains the distances from each point in a search space to the starting point of the last search executed. If no searches have been executed, accessing this attribute raises an exception.
* NumPy Array `Surface.parents`. For each point `p` in the search space, this read-only integer array stores the coordinates of the last point visited on the shortest path from the starting point of the last search to `p`. If no searches have been executed, accessing this attribute raises an exception.
#### Methods
Dijkstra's algorithm is the primary algorithm used by this module, and is invoked with `Surface.dijkstra()`. This method requires a start point (represented by a tuple) and a Python list of at least one end point. Optionally, the positional argument `max_distance` can be specified to limit the range of Dijkstra's algorithm.
```Python
>>> from SimpleMSSP import Surface
>>> S = Surface([[1,2,3],[4,5,6]])
>>> result = S.dijkstra((0,0),[(1,1)]) # Perform a search from the point (0,0) to the point (1,1).
result = S.dijkstra((1,2),[(1,0),(0,2)]) # Perform a search from the point (0,0) to the points (1,0) and (0,2).
result = S.dijkstra((0,0),[(1,2)], max_distance=3) # perform a search from the point (0,0) to the point (1,2), but halt early if the length of any shortest path is greater than 3.
```
The return value of `Surface.dijkstra()` is a list of tuples, with one tuple per specified end point. Each tuple is a `(distance, trace)` pair. `distance` is a float representing the calculated minimum distance between the start point and an end point. `trace` is a NumPy array containing a sequence of coordinates of the points on the shortest path between the start point and the end point.

After running a search algorithm, the `Surface.distances` and `Surface.parents` arrays will be active, exposing results obtained for other points in the search space to the programmer. WARNING: points further away from the start point than all specified end points may not report the best-case shortest path.

In addition to this, the methods `Surface.traceback_cost()` and `Surface.traceback_path()` are used to produce output identical to the tuples returned by `Surface.dijkstra()` for any point. These methods take a single point (represented by a tuple) as input and are recommended over accessing `Surface.distances` and `Surface.parents` as they are more memory efficient. These methods will raise exceptions if used before running a search algorithm.

Finally the A* algorithm, equipped with Euclidean Distance as a heuristic, can be used as an alternative search algorithm using `Surface.astar()`. This method has identical input and output as `Surface.dijkstra()`, except for the following caveats:
* The positional argument `max_distance` cannot be used.
* The A* algorithm requires additional initialisation. This can be done by calling `Surface.astar_init()` before executing a search algorithm or by including the optional positional argument `astar_init=True` when first creating a `Surface` object.

#### Notes about the Python Interface
For ease-of-programming, Dijkstra's or the A* algorithms can sometimes be sequentially executed without significant re-computation. This happens only if the start point and underlying algorithm is the same.

When executing A* with several end points, extra computational overhead is required to ensure the heuristics remain accurate. For this reason, Dijkstra's Algorithm is usually preferred for multi-destination searches.

The `Surface_from_file()` function exists, and can be used to directly create and initialise a `Surface object` from a file. It accepts a filename, width and height as parameters and returns a `Surface object`. This function is not completely tested, and may cause crashes or memory issues. Currently, the only file format supported is a binary dump of consecutive 64-bit floating point numbers.

## CLI interface
In addition to the Python interface, a minimal CLI interface is also provided, and can be built without any dependencies. It has a wide range of compile-time options, which can be tuned for the desired use case. Details of these options and usage instructions can be found in `src/cli.c`.

## Building
The aforementioned tools can be built and/or installed on Linux using the makefile. Available targets are as follows:
* `make all`: build and install the Python interface. The `SimpleMSSP` module can then be freely imported into a Python project
* `make python`: build and install the Python interface. The `SimpleMSSP` module can then be freely imported into a Python project
* `make CLI`: build the CLI interface.
* `make clean`: remove any temporary files created by another build target.
### No make? No problem!
If the makefile isn't working for you, the Python interface can be built and installed using the command line. To build the Python interface, run the following:
```
python3 -m build
```
Next, the interface can be installed with the following command, where `<module-wheel>` is the filename of the `.whl` file which has appeared in the `dist` directory.
```
python3 -m pip install install dist/<module-wheel> --force-reinstall
```
For example, on `x86_64` Linux and Python 3.11, the compiled wheel is called `simplemssp-1.0-cp311-cp311-linux_x86_64.whl`.

## Contact
The author of this module, Max Croucher, is contactable at [mpccroucher@gmail.com](mailto:mpccroucher@gmail.com)

## License
This file is part of Simple MSSP.

Simple MSSP is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>. 