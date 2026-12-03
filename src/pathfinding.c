/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.
  
  Source file for pathfinding.c, implementing a Python 3 interface for cli shortest-path routing tools.
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025
*/

#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stddef.h> /* for offsetof() */
#include <stdint.h>
#include <structmember.h>
#include <pyconfig.h>
#include "heap.h"
#include "sssplib.h"

// NumPy support
#include <numpy/arrayobject.h>

/*
    Type definition for SurfaceObject, the underlying C struct responsible for
    handling an object of type Surface.
*/

typedef struct {
    PyObject_HEAD                 // Fields specific to a Python object
    uint32_t last_used_start;     // Tracks the last start point used in a search, used to conditionally trigger re-initialisation
    AlgorithmType last_used_algo; // Tracks the last algorithm used in a search, used to conditionally trigger re-initialisation
    SurfaceData* surface_data;    // store properties of a cost surface
    PyArrayObject* cost_array;    // store a reference to the NumPy array that owns the cost surface buffer
    uint32_t* parents;            // An array that tracks the edges used in shortest paths
    double* true_distances;       // An array that stores the distance between a point and the source
    double* estimated_distances;  // An array that stores the estimated distance between a point and the source
    Heap* heap;                   // A data structure that maintains the frontier set as a priority queue
} SurfaceObject;


/* -----------------------------------------------------------------------------
   Useful and helper functions for (un)packing python objects
*/


void free_s(void** ptr) {
    /* Check if a pointer is NULL and free only if ptr is not NULL, then set ptr to NULL */

    if (*ptr == NULL) return;
    free(*ptr);
    *ptr = NULL;
}


PyArrayObject* copy_arraylike_input(PyObject* input_array, int ndims, npy_intp* dim_constraints, enum NPY_TYPES target_dtype) {
    /* Helper function to convert an arraylike (a NumPy array, python lists/iterables, etc)
    into a contiguous c-style NumPy array. Returns a read-only, c-style contiguous
    NumPy array on success, or NULL on failure (after setting an appropriate PY_ERR string).
    The parameter dim_constraints should point to an array of dimension sizes of length ndims.
    The converted NumPy array must have the shape indicated by dim_constraints, where a
    -1 indicates any size is acceptable. If dim_constraints is NULL, this check is skipped.*/
    npy_intp* shape;
    char strbuf[128];
    PyArrayObject* numpy_array;
    int i;

    numpy_array = (PyArrayObject*)PyArray_CheckFromAny(
            input_array,
            PyArray_DescrNewFromType(target_dtype), // target type
            ndims, ndims, // desired number of dimensions (min/max)
            NPY_ARRAY_C_CONTIGUOUS | NPY_ARRAY_NOTSWAPPED | NPY_ARRAY_ELEMENTSTRIDES | NPY_ARRAY_ENSURECOPY, // flags
            NULL // unused
    );
    if (numpy_array == NULL) { // an error occurred
        return NULL;
    }

    if (dim_constraints != NULL) {
        // optional argument to add constraints to the dimension of the created NumPy array
        shape = PyArray_SHAPE(numpy_array);
        for (i = 0; i < ndims; i++) {
            if ((dim_constraints[i] != -1) && (shape[i] != dim_constraints[i])) {
                sprintf(strbuf, "Incompatible shape for NumPy Array: dimension %d must have size %ld (got %ld).",
                        i, dim_constraints[i], shape[i]
                );
                PyErr_SetString(PyExc_IndexError, strbuf);
                Py_XDECREF(numpy_array); // error: un-own array
                return NULL;
            }
        }
    }
    return numpy_array;
}


static int parse_py_tuple_point(SurfaceObject *self, PyObject* py_tuple, uint32_t* row, uint32_t* col) {
    /* Unpack a python tuple into row and col integers. Also performs bounds checking
    on coordinates to ensure they're in the dimensions of the cost surface.
    Returns 0 on success and -1 on failure, and raises Python exceptions */
    npy_intp shape = 2;
    PyArrayObject* ordered_pair;
    int64_t* arrbuf;

    ordered_pair = copy_arraylike_input(py_tuple, 1, &shape, NPY_INT64);
    if (ordered_pair == NULL) {
        return -1;
    }
    arrbuf = (int64_t*)PyArray_DATA(ordered_pair);
    if (arrbuf[0] >= self->surface_data->height || arrbuf[1] >= self->surface_data->width) {
        PyErr_SetString(PyExc_ValueError, "Point dimensions cannot exceed surface size.");
        return -1;
    } 
    *row = arrbuf[0];
    *col = arrbuf[1];
    Py_XDECREF(ordered_pair); // un-own converted array after use
    
    return 0;
}


static PyObject* traceback_array(SurfaceObject *self, uint32_t source, uint32_t destination) {
    /* Builds and returns an array of points from source to destination that represents
    the shortest path. If no path exists, PY_NONE is returned */
    uint32_t trace_length, temp_destination;
    PyObject* trace_array;
    int64_t* trace_data;

    if (self->parents[destination] == UINT32_MAX) { // no path exists
        Py_RETURN_NONE;
    }
    trace_length = 1;
    temp_destination = destination;
    while (source != temp_destination) { // determine trace length
        temp_destination = self->parents[temp_destination];
        trace_length++;
    }
    npy_intp shape[2] = {trace_length, 2};
    trace_array = PyArray_SimpleNew(2, shape, NPY_INT64);
    trace_data = (int64_t*)PyArray_DATA((PyArrayObject*)trace_array);
    
    trace_length--;
    // convert internal indexes to 2-dimensional coordinates
    trace_data[2*trace_length  ] = destination / self->surface_data->width;
    trace_data[2*trace_length+1] = destination % self->surface_data->width;
    
    while (source != destination) {
        destination = self->parents[destination];
        trace_length--;
        trace_data[2*trace_length  ] = destination / self->surface_data->width;
        trace_data[2*trace_length+1] = destination % self->surface_data->width;
    }
    return trace_array;
}


/* -----------------------------------------------------------------------------
   Initialise the Surface object, and define __new__, __init__ and a dealloc.
   Most of this is fairly standard boilerplate
*/


static void free_all_Surface(SurfaceObject *self) {
    /* safely free all malloc'd attributes in a SurfaceObject */

    Py_XDECREF(self->cost_array); // un-own cost surface array
    if (self->surface_data != NULL) {
        free_s((void**)&self->surface_data);
    }
    free_s((void**)&self->parents);
    free_s((void**)&self->true_distances);
    free_s((void**)&self->estimated_distances);
    if (self->heap != NULL) {
        heap_free(self->heap);
        self->heap = NULL;
    }
}


static void initialise_arrays(SurfaceObject *self) {
    /* Initialise SurfaceObject parent/distance arrays and flush heap.
    To be used during __init__ and before searching from a different start node/algorithm */
    uint32_t i;

    memset(self->parents, 0xFF, sizeof(uint32_t) * self->surface_data->width*self->surface_data->height);
    // set parents to UINT32_MAX
    for (i=0; i<self->surface_data->width*self->surface_data->height; i++) {
        self->true_distances[i] = INFINITY;
        self->estimated_distances[i] = INFINITY;
    }
    heap_flush(self->heap);
    self->last_used_start = UINT32_MAX;
    self->last_used_algo = ALG_NONE;
}


static void Surface_dealloc(SurfaceObject *self) {
    /* Define required dealloc routine. This is called when the bound Python object
    is deleted or de-scoped. */

    free_all_Surface(self);
    Py_TYPE(self)->tp_free((PyObject *) self);
}


static PyObject * Surface_new(PyTypeObject *type, PyObject *args, PyObject *kwds) {
    /* Define the __new__ method. Includes initialising all static attributes defined
    in the SurfaceObject struct */
    SurfaceObject *self;

    self = (SurfaceObject *) type->tp_alloc(type, 0);
    if (self == NULL) return NULL; // init error

    self->surface_data = (SurfaceData*)malloc(sizeof(SurfaceData));
    if (self->surface_data == NULL) return NULL;
    self->surface_data->cost_surface = NULL;
    self->surface_data->cost_arrays = NULL;
    self->surface_data->width = 0;
    self->surface_data->height = 0;
    self->surface_data->min_diag_cost = INFINITY;
    self->surface_data->min_grid_cost = INFINITY;
    self->cost_array = NULL;
    self->last_used_start = UINT32_MAX;
    self->last_used_algo = ALG_NONE;
    self->parents = NULL;
    self->true_distances = NULL;
    self->estimated_distances = NULL;
    self->heap = NULL;
    return (PyObject*)self;
}


static int Surface_init(SurfaceObject *self, PyObject *args, PyObject *kwds) {
    /* Define the __init__ method, and initialise static attributes from args/kwds */
    static const char *kwlist[] = {"surface_array", "astar_init", NULL};
    PyObject *input_array;
    npy_intp* shape;
    char strbuf[128];
    int astar_init=0;
    npy_intp target_shape[2] = {-1,-1};
    uint32_t i;

    // unpack positional arguments and keywords
    if ((kwds == NULL) || (PyDict_Size(kwds) == 0)) {
        if (!PyArg_ParseTuple(args, "O:SimpleMSSP.Surface", &input_array)) {
            return -1;
        }
    } else {
        if (!PyArg_ParseTupleAndKeywords(args, kwds, "O|$p:SimpleMSSP.Surface",
                                         (char**)kwlist, &input_array, &astar_init)
        ){
            return -1;
        }
    }

    // attempt to load cost surface into dedicated memory
    self->cost_array = copy_arraylike_input(input_array, 2, target_shape, NPY_DOUBLE);
    if (self->cost_array == NULL) {
        // error converting input array. Exception is raised but memory is not freed.
        goto err_parse_list;
    }

    // copy parameters and pointers into surface struct.
    // WARNING: be careful about use-after-free bugs
    shape = PyArray_SHAPE(self->cost_array);
    self->surface_data->width = shape[1];
    self->surface_data->height = shape[0];
    self->surface_data->cost_surface = (double*)PyArray_DATA(self->cost_array);

    // check dimensions aren't too small
    if (self->surface_data->width < 2 || self->surface_data->height < 2) {
        PyErr_SetString(PyExc_IndexError, "Surface width and height must each be at least 2");
        return -1;
    }
    // check product of sizes does not exceed U32
    if ((uint64_t)self->surface_data->width * (uint64_t)self->surface_data->width >= UINT32_MAX) {
        sprintf(strbuf, "The product of width and height (i.e. number of points on the surface) must be less than %u.", UINT32_MAX);
        PyErr_SetString(PyExc_TypeError, strbuf);
        return -1;
    }
    // check array is non-negative
    for (i=0; i < self->surface_data->width * self->surface_data->height; i++) {
        if (self->surface_data->cost_surface[i] < 0) {
            PyErr_SetString(PyExc_ValueError, "All elements in cost surface must be non-negative");
        }
    }

    // allocate all other arrays
    self->parents = (uint32_t*)malloc(sizeof(uint32_t) * self->surface_data->width*self->surface_data->height);
    if (self->parents == NULL) goto err_malloc;
    self->true_distances = (double*)malloc(sizeof(double) * self->surface_data->width*self->surface_data->height);
    if (self->true_distances == NULL) goto err_malloc;
    self->estimated_distances = (double*)malloc(sizeof(double) * self->surface_data->width*self->surface_data->height);
    if (self->estimated_distances == NULL) goto err_malloc;
    self->heap = heap_create(self->surface_data->width*self->surface_data->height, 0);
    if (self->heap == NULL) goto err_malloc;

    // finally initialise for A* if keyword was set
    if (astar_init) calculate_minimum_surface_edge(self->surface_data);

    return 0;

    // Handle errors caught during initialisation and free allocated memory.
err_malloc:
    PyErr_SetString(PyExc_MemoryError, "Unable to allocate the required memory for initialising Surface.");
err_parse_list:
    free_all_Surface(self);
    return -1;
}


static PyMemberDef Surface_members[] = {
    /* Bind C static attributes to Python class attributes.
    Only define attributes without getters and setters */
    {NULL, 0, 0, 0, NULL}  /* Sentinel */
};


/* -----------------------------------------------------------------------------
   Define a setter and getter for each exposed Surface attribute
*/


static PyObject * Surface_get_width(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.width. Just wraps default behaviour */

    return PyLong_FromLong(self->surface_data->width);
}


static int Surface_set_width( SurfaceObject *self,  PyObject *value,  void *closure) {
    /* Custom setter for Surface.width. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.width' is not modifiable.");
    return -1;
}


static PyObject * Surface_get_height(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.height. Just wraps default behaviour */

    return PyLong_FromLong(self->surface_data->height);
}


static int Surface_set_height(SurfaceObject *self, PyObject *value, void *closure) {
    /* Custom setter for Surface.height. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.height' is not modifiable.");
    return -1;
}


static PyObject * Surface_get_shape(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.shape. Creates a virtual property for a shape tuple */

    return Py_BuildValue("(kk)", self->surface_data->height, self->surface_data->width);
}


static int Surface_set_shape(SurfaceObject *self, PyObject *value, void *closure) {
    /* Custom setter for Surface.shape. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.height' is not modifiable.");
    return -1;
}


static PyObject * Surface_get_cost_surface(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.cost_surface. Just wraps default behaviour */

    Py_INCREF(self->cost_array);
    PyArray_CLEARFLAGS(self->cost_array, NPY_ARRAY_WRITEABLE);
    return (PyObject*)self->cost_array;
}


static int Surface_set_cost_surface( SurfaceObject *self, PyObject *value, void *closure) {
    /* Custom setter for Surface.cost_surface. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.cost_surface' is not modifiable.");
    return -1;
}


static PyObject * Surface_get_parents(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.parents. Wraps default behaviour but exits if no search has run.
    Extensive conversion is required to convert the internal index scheme (1-dimensional offsets)
    to user-friendly index scheme (2-dimensional coordinates). Done by splitting offsets into
    residue/modulo pairs, with a modulo of surface width */
    PyObject* parent_array;
    int64_t* arr_data;
    size_t pos;

    if (self->last_used_algo == ALG_NONE) {
        PyErr_SetString(PyExc_ValueError, "Surface.parents is uninitialised. Run a search algorithm first!");
        return NULL;
    }

    // initialise output array
    npy_intp coord_array_shape[3] = {self->surface_data->height, self->surface_data->width, 2};
    parent_array = PyArray_SimpleNew(3, coord_array_shape, NPY_INT64);
    if (parent_array == NULL) {
        PyErr_SetString(PyExc_MemoryError, "Unable to allocate memory");
        return NULL;
    }
    arr_data = (int64_t*)PyArray_DATA((PyArrayObject*)parent_array);

    for (pos=0; pos < self->surface_data->width * self->surface_data->height; pos++) {
        if (self->parents[pos] == UINT32_MAX) {
            arr_data[pos*2]   = -1;
            arr_data[pos*2+1] = -1;
        } else {
            arr_data[pos*2]   = self->parents[pos] / self->surface_data->width;
            arr_data[pos*2+1] = self->parents[pos] % self->surface_data->width;
        }
    }
    PyArray_CLEARFLAGS((PyArrayObject*)parent_array, NPY_ARRAY_WRITEABLE);
    return parent_array;
}


static int Surface_set_parents(SurfaceObject *self, PyObject *value, void *closure) {
    /* Custom setter for Surface.parents. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.parents' is not modifiable.");
    return -1;
}


static PyObject * Surface_get_distances(SurfaceObject *self, void *closure) {
    /* Custom getter for Surface.distances. Wraps default behaviour but exits if no search has run */
    PyObject* distance_array;

    if (self->last_used_algo == ALG_NONE) {
        PyErr_SetString(PyExc_ValueError, "Surface.distances is uninitialised. Run a search algorithm first!");
        return NULL;
    }
    distance_array = PyArray_SimpleNewFromData(2, PyArray_SHAPE(self->cost_array), NPY_DOUBLE, self->true_distances);
    if (distance_array == NULL) {
        PyErr_SetString(PyExc_MemoryError, "Unable to allocate memory");
        return NULL;
    }
    PyArray_CLEARFLAGS((PyArrayObject*)distance_array, NPY_ARRAY_WRITEABLE);
    return distance_array;
}


static int Surface_set_distances(SurfaceObject *self, PyObject *value, void *closure) {
    /* Custom setter for Surface.distances. Always raises an exception. */

    PyErr_SetString(PyExc_TypeError, "'Surface.distances' is not modifiable.");
    return -1;
}


static PyGetSetDef Surface_getsetters[] = {
    /* bind getters and setters to Surface object, and define docstrings */
    {"width", (getter) Surface_get_width, (setter) Surface_set_width,
     "The width of cost_surface.", NULL},
    {"height", (getter) Surface_get_height, (setter) Surface_set_height,
     "The height of cost_surface.", NULL},
    {"shape", (getter) Surface_get_shape, (setter) Surface_set_shape,
     "The dimensions of cost_surface as a (width, height) tuple.", NULL},
    {"cost_surface", (getter) Surface_get_cost_surface, (setter) Surface_set_cost_surface,
     "The cost surface used as a search space, as a NumPy Array.", NULL},
    {"parents", (getter) Surface_get_parents, (setter) Surface_set_parents,
     "The parent array of shortest paths, as a NumPy Array.", NULL},
    {"distances", (getter) Surface_get_distances, (setter) Surface_set_distances,
     "The distance array of shortest paths, as a NumPy Array.", NULL},
    {NULL, NULL, NULL, NULL, NULL}  /* Sentinel */
};


/* -----------------------------------------------------------------------------
   Define methods associated with the Surface class.
*/


static PyObject* Surface_repr(PyObject *py_self) {
    /* define __repr__ */

    SurfaceObject *self = (SurfaceObject*)py_self;
    return PyUnicode_FromFormat("%s([...])", self->ob_base.ob_type->tp_name);
}


static PyObject* Surface_str(PyObject *py_self) {
    /* define __str__ */

    SurfaceObject *self = (SurfaceObject*)py_self;
    return PyUnicode_FromFormat("%s([...], width=%u, height=%u)",
                                self->ob_base.ob_type->tp_name,
                                self->surface_data->width,
                                self->surface_data->height
    );
}


static PyObject* Surface_astar_init(SurfaceObject *self) {
    /* Initialise the cost surface for A* by pre-computing a minimum edge cost.
    This is required for a search heuristic, as a base multiplier for an admissible
    heuristic must be at most the minimum value across the search space */

    if ((!isinf(self->surface_data->min_diag_cost)) && (!isinf(self->surface_data->min_diag_cost))) {
        // minimum costs are already computed
        PyErr_SetString(PyExc_ValueError, "Surface is already initialised for A*");
        return NULL;
    }
    calculate_minimum_surface_edge(self->surface_data);
    Py_RETURN_NONE;
}


static PyObject* run_search_algorithm(SurfaceObject *self, PyObject *args, PyObject *kwds,
                                      AlgorithmType algorithm_type) {
    /* Generic wrapper for surface.dijkstra and surface.astar. This function accepts
    a starting point represented by an arraylike of shape (2,) i.e. a tuple of length 2 and
    an arbitrary number of end points represented by an arraylike of shape (??,2), i.e. a list of tuples.
    The appropriate search algorithm is then run from this start point to every start point.
    A list of tuples is returned containing the distance and shortest path to each end point. This method re-initialises
    internal memory if necessary */
    static const char *kwlist[] = {"start", "ends", "max_distance", NULL};
    PyObject *py_start_tuple, *py_ends_list, *py_return_val, *traceback, *return_entry_pair;
    uint32_t point_row, point_col, i;
    SearchAttrs search_attributes;
    int result;
    PyArrayObject* ends_pairs;
    int64_t* arrbuf;
    char strbuf[128];
    npy_intp shape[2] = {-1,2};


    // unpack positional arguments and keywords
    search_attributes.distance_limit = INFINITY;
    if ((kwds == NULL) || (PyDict_Size(kwds) == 0)) {
        if (!PyArg_ParseTuple(args, "OO", &py_start_tuple, &py_ends_list)) return NULL;
    } else {
        if (!PyArg_ParseTupleAndKeywords(args, kwds, "OO|$d", (char**)kwlist,
            &py_start_tuple, &py_ends_list, &search_attributes.distance_limit)) return NULL;
    }


    point_row=0; // dummy numbers for packing and unpacking tuples
    point_col=0;

    // parse start point
    if (parse_py_tuple_point(self, py_start_tuple, &point_row, &point_col) == -1) return NULL;
    search_attributes.start_pos = point_row * self->surface_data->width + point_col;

    // check start point is admissible
    if (
        isinf(self->surface_data->cost_surface[search_attributes.start_pos]) ||
        isnan(self->surface_data->cost_surface[search_attributes.start_pos])
    ) {
        sprintf(strbuf, "Cost of start point [row=%u, col=%u] must be finite.", point_row, point_col);
        PyErr_SetString(PyExc_ValueError, strbuf);
        return NULL;
    }

    // parse end points from an arbitrary arraylike
    search_attributes.ends = NULL;
    ends_pairs = copy_arraylike_input(py_ends_list, 2, shape, NPY_INT64);
    if (ends_pairs == NULL) {
        return NULL;
    }
    arrbuf = (int64_t*)PyArray_DATA(ends_pairs);
    search_attributes.num_ends = *((uint32_t*)PyArray_SHAPE(ends_pairs));
    search_attributes.ends = (uint32_t*)malloc(sizeof(uint32_t) * search_attributes.num_ends);
    if (search_attributes.ends == NULL) {
        PyErr_SetString(PyExc_MemoryError, "Unable to allocate sufficient memory");
        return NULL;
    }
    for (i=0; i < search_attributes.num_ends; i++) {
        if (arrbuf[2*i] >= self->surface_data->height || arrbuf[2*i+1] >= self->surface_data->width) {
            PyErr_SetString(PyExc_ValueError, "Point dimensions cannot exceed surface size.");
            goto err_alg_init;
        }
        search_attributes.ends[i] = arrbuf[2*i] * self->surface_data->width + arrbuf[2*i+1];
    }
    Py_XDECREF(ends_pairs); // un-own converted array now it has been used.

    // re-initialise arrays if a different algorithm is being used or if the start is different
    if ((self->last_used_algo != algorithm_type) || (self->last_used_start != search_attributes.start_pos)) {
        initialise_arrays(self);
    }
    
    // finally run the algorithm
    result = ALGORITHMS[algorithm_type](self->heap, self->parents, self->true_distances, self->surface_data, &search_attributes);
    if (result != 0) {
        PyErr_SetString(PyExc_RuntimeError, "Unexpected error in the search algorithm.");
        goto err_alg_init;
    }

    // pack output into Python lists
    py_return_val = PyList_New(search_attributes.num_ends);
    for (i=0; i<search_attributes.num_ends; i++) {
        traceback = traceback_array(self, search_attributes.start_pos, search_attributes.ends[i]);
        if (search_attributes.distance_limit < INFINITY && self->true_distances[search_attributes.ends[i]] > search_attributes.distance_limit) {
            // end point is outside the distance limit, but may be in the frontier set.
            // If this is the case, reported distances/traces may be inaccurate so return INFINITY
            return_entry_pair = Py_BuildValue("(fN)", INFINITY, Py_None);
        } else {
            return_entry_pair = Py_BuildValue("(fN)", self->true_distances[search_attributes.ends[i]], traceback);
            // object builder value 'N' is like 'O' (arbitrary Python object) but does not create a strong reference
        }
        if (return_entry_pair == NULL) {
            PyErr_SetString(PyExc_RuntimeError, "Unexpected error in the search algorithm.");
            goto err_alg_init;
        }
        PyList_SET_ITEM(py_return_val, i, return_entry_pair);
    }

    self->last_used_start = search_attributes.start_pos;
    self->last_used_algo = algorithm_type;
    free(search_attributes.ends);
    return py_return_val;

err_alg_init:
    free(search_attributes.ends);
    return NULL;
}


static PyObject* Surface_dijkstra(SurfaceObject *self, PyObject *args, PyObject *kwds) {
    /* Define Surface.dijkstra(start, ends). Executes Dijkstra's algorithm from
    the given start point to the given end points */

    self->heap->key_array = self->true_distances;
    return run_search_algorithm(self, args, kwds, ALG_DIJKSTRA);
}


static PyObject* Surface_astar(SurfaceObject *self, PyObject *args) {
    /* Define Surface.astar(start, ends). Executes the A* algorithm from
    the given start point to the given end points. This algorithm requires minumum edge
    costs to be pre-computed, thus Surface must be initialised with astar_init=True
    or Surface.astar_init() must be called once before Surface.astar(). */

    if (isinf(self->surface_data->min_diag_cost) || isinf(self->surface_data->min_diag_cost)) {
        // minimum costs are already computed
        PyErr_SetString(PyExc_ValueError, "Surface is not initialised for A*. Initialise surface with astar_init=True or by calling Surface.astar_init() before Surface.astar().");
        return NULL;
    }

    self->heap->key_array = self->estimated_distances;
    return run_search_algorithm(self, args, NULL, ALG_A_STAR);
}


static PyObject* Surface_traceback_path(SurfaceObject *self, PyObject *args) {
    /* Define Surface.traceback_path(point). Unpacks point as an row,col tuple and
    returns a list of points comprising the shortest path from the last used source to the destination */
    PyObject* py_tuple;
    uint32_t row, col;

    if (self->last_used_start == UINT32_MAX) {
        PyErr_SetString(PyExc_ValueError, "Surface.distances is uninitialised. Run a search algorithm first!");
        return NULL;
    }
    if (!PyArg_ParseTuple(args, "O!:Surface.traceback_path", &PyTuple_Type, &py_tuple)) {
        return NULL;
    }

    if (parse_py_tuple_point(self, py_tuple, &row, &col) == -1) return NULL;
    return traceback_array(self, self->last_used_start, row * self->surface_data->width + col);
}


static PyObject* Surface_traceback_cost(SurfaceObject *self, PyObject *args) {
    /* Define Surface.traceback_cost(point). Unpacks point as an row,col tuple and
    returns the distance from the starting point to this point without converting
    the entire surface to a Python list */
    PyObject* py_tuple;
    uint32_t row, col;

    if (self->last_used_start == UINT32_MAX) {
        PyErr_SetString(PyExc_ValueError, "Surface.distances is uninitialised. Run a search algorithm first!");
        return NULL;
    }
    
    if (!PyArg_ParseTuple(args, "O!:Surface.traceback_path", &PyTuple_Type, &py_tuple)) {
        return NULL;
    }
    if (parse_py_tuple_point(self, py_tuple, &row, &col) == -1) return NULL;

    double cost = trace_cost(self->surface_data->cost_surface, self->parents,
                             self->surface_data->width, self->last_used_start,
                             row*self->surface_data->width+col
    );
    if (isnan(cost)) {
        PyErr_SetString(PyExc_ValueError, "No path to destination exists");
        return NULL;
    }

    return Py_BuildValue("f", cost);
}


/* -----------------------------------------------------------------------------
   Bind methods and required attributes to the Surface object definition
*/


static PyMethodDef Surface_methods[] = {
    /* Bind the Surface class's methods to names and docstrings */
    {"astar_init", (PyCFunction) Surface_astar_init, METH_NOARGS,
    "astar_init()\n"
    "--\n"
    "\n"
    "Initialise the A* distance heuristic. This method must be called before Surface.astar(), or Surface can be initialised with the keyword astar_init=True."},
    {"dijkstra", (PyCFunction) Surface_dijkstra, METH_VARARGS|METH_KEYWORDS,
    "dijkstra(start, ends)\n"
    "--\n"
    "\n"
    "Execute Dijkstra's algorithm from the start point to all end points"},
    {"astar", (PyCFunction) Surface_astar, METH_VARARGS,
    "astar(start, ends)\n"
    "--\n"
    "\n"
    "Execute the A* algorithm from the start point to all end points"},
    {"traceback_path", (PyCFunction) Surface_traceback_path, METH_VARARGS,
    "traceback_path(end)\n"
    "--\n"
    "\n"
    "Returns the list of points on the shortest path from the last-used start point to end."},
    {"traceback_cost", (PyCFunction) Surface_traceback_cost, METH_VARARGS,
    "traceback_cost(end)\n"
    "--\n"
    "\n"
    "Returns the cost to reach end point from the last-used end point. Faster than retrieving and accessing Surface.parents."},
    {NULL, NULL, 0, NULL}  /* Sentinel */
};


static PyTypeObject SurfaceType = {
    /* Bind properties, attributes and callbacks to the Surface class */
    .ob_base = PyVarObject_HEAD_INIT(NULL, 0)
    .tp_name = "SimpleMSSP.Surface",
    .tp_basicsize = sizeof(SurfaceObject),
    .tp_itemsize = 0,
    .tp_dealloc = (destructor) Surface_dealloc,
    .tp_repr = Surface_repr,
    .tp_str = Surface_str,
    .tp_flags = Py_TPFLAGS_DEFAULT | Py_TPFLAGS_BASETYPE,
    .tp_doc = PyDoc_STR("Surface object for handling shortest-path traversal of cost surfaces"),
    .tp_methods = Surface_methods,
    .tp_members = Surface_members,
    .tp_getset = Surface_getsetters,
    .tp_init = (initproc) Surface_init,
    .tp_new = Surface_new,

};


/* -----------------------------------------------------------------------------
   Define and bind functions available in the SimpleMSSP module
*/


PyObject* Surface_Surface_from_file(PyObject *self, PyObject *args, PyObject *kwds) {
    /* Create a Surface instance by loading a binary file instead of parsing a
    Python list. Requires a filename and shape tuple as arguments. */
    char *bin_filename, strbuf[128];
    size_t vals_read;
    SurfaceObject* surface;
    FILE* bin_file;
    uint32_t file_length;

    surface = (SurfaceObject*)Surface_new(&SurfaceType, NULL, NULL);
    // read args and kwds
    if (!PyArg_ParseTuple(args, "s(kk):Surface_from_file", &bin_filename,
        &surface->surface_data->width, &surface->surface_data->height)) {
        return NULL;
    }

    if ((uint64_t)surface->surface_data->width * (uint64_t)surface->surface_data->width >= UINT32_MAX) {
        sprintf(strbuf, "The product of keywords width and height (i.e. number of points on the surface) must be less than %u.", UINT32_MAX);
        PyErr_SetString(PyExc_TypeError, strbuf);
        return NULL;
    }

    bin_file = fopen(bin_filename, "rb");
    if (bin_file == NULL) {
        PyErr_SetString(PyExc_FileNotFoundError, "Unable to open surface file.");
        return NULL;
    }
    fseek(bin_file, 0, SEEK_END);
    file_length = ftell(bin_file);
    fseek(bin_file, 0, SEEK_SET);

    if (file_length < surface->surface_data->width * surface->surface_data->height * sizeof(double)) {
        PyErr_SetString(PyExc_ValueError, "Surface file is too short.");
        return NULL;
    }

    // initialise Surface array
    npy_intp shape[2] = {surface->surface_data->height, surface->surface_data->width};
    surface->cost_array = (PyArrayObject*)PyArray_SimpleNew(2, shape, NPY_DOUBLE);
    if (surface->cost_array == NULL) goto err_file_init_malloc;
    surface->surface_data->cost_surface = (double*)PyArray_DATA(surface->cost_array);

    // initialise Surface memory
    surface->parents = (uint32_t*)malloc(
        sizeof(uint32_t) * surface->surface_data->width*surface->surface_data->height
    );

    if (surface->parents == NULL) goto err_file_init_malloc;
    surface->true_distances = (double*)malloc(
        sizeof(double) * surface->surface_data->width*surface->surface_data->height
    );

    if (surface->true_distances == NULL) goto err_file_init_malloc;
    surface->estimated_distances = (double*)malloc(
        sizeof(double) * surface->surface_data->width*surface->surface_data->height
    );

    if (surface->estimated_distances == NULL) goto err_file_init_malloc;
    surface->heap = heap_create(surface->surface_data->width*surface->surface_data->height, 0);
    if (surface->heap == NULL) goto err_file_init_malloc;

    vals_read = fread(surface->surface_data->cost_surface, sizeof(double),
                      surface->surface_data->width * surface->surface_data->height, bin_file);
    if (vals_read != surface->surface_data->width * surface->surface_data->height) {
        PyErr_SetString(PyExc_MemoryError, "Unable to read surface file.");
        goto err_file_init_fread;
    }
    return (PyObject*)surface;

err_file_init_malloc:
    PyErr_SetString(PyExc_MemoryError, "Unable to allocate the required memory for initialising Surface.");
err_file_init_fread:
    free_all_Surface(surface);
    return NULL;
}


static PyMethodDef sp_methods[] = {
    /* Bind functions to the module */
    {"Surface_from_file", (PyCFunction)Surface_Surface_from_file, METH_VARARGS | METH_KEYWORDS, "Surface_from_file(filename, shape)\n"
    "--\n"
    "\n"
    "Create a Surface instance by loading a binary file instead of parsing a Python list. Requires a filename and shape tuple as arguments."},
    {NULL, NULL, 0, NULL}
};


/* -----------------------------------------------------------------------------
   Put everything together
*/


static int SimpleMSSP_module_exec(PyObject *m) {
    /* Function that runs when a module is imported. Adds objects to the module dictionary */

    if (PyType_Ready(&SurfaceType) < 0) return -1;
    if (PyModule_AddObjectRef(m, "Surface", (PyObject *) &SurfaceType) < 0) return -1;
    return 0;
}


static PyModuleDef_Slot SimpleMSSP_module_slots[] = {
    /* define module slots */
    {Py_mod_exec, (void*)SimpleMSSP_module_exec},
    {0, NULL}
};


static PyModuleDef SimpleMSSP_module = {
    /* Define and name the module, and included functions */
    .m_base = PyModuleDef_HEAD_INIT,
    .m_name = "SimpleMSSP",
    .m_doc = "Fast tools for single source shortest path routing on geometric weighted surfaces.",
    .m_size = 0,
    .m_methods = sp_methods,
    .m_slots = SimpleMSSP_module_slots,
};


PyMODINIT_FUNC PyInit_SimpleMSSP(void) {
    /* Calls module initialiser */
    
    import_array(); // needed for NumPy
    return PyModuleDef_Init(&SimpleMSSP_module);
}