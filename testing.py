"""This file is part of Simple MSSP.
Simple MSSP is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.

testing.py
Simple unit testing for Simple MSSP
Author: Max Croucher
Email: mpccroucher@gmail.com
September 2025
"""

import unittest
from sys import getrefcount # test reference stability of C module
from unittest.mock import patch
import SimpleMSSP as MSSP
import numpy as np
np.set_printoptions(edgeitems=30, linewidth=100000)

class TestSurfaceMetaClass(unittest.TestCase):
    def _shape_test(self, surface, width, height):
        """ Helper to test the width and height of a cost surface """
        self.assertEqual(width, surface.width)
        self.assertEqual(height, surface.height)
        np.testing.assert_array_equal(np.array([height, width]), surface.shape)


class TestSurfaceInit(TestSurfaceMetaClass):
    """ test the initialisation of a MSSP.Surface object, and all class attributes """

    def test_surface_init_invalid_types(self):
        """ test the errors raised by initialising a MSSP.Surface object with an invalid initialiser """
        with self.assertRaises(TypeError):
            S = MSSP.Surface() # empty init
        with self.assertRaises(ValueError):
            S = MSSP.Surface([]) # empty list
        with self.assertRaises(IndexError):
            S = MSSP.Surface([[]]) # empty nested list
        with self.assertRaises(IndexError):
            S = MSSP.Surface([[1],[2]]) # width too small
        with self.assertRaises(IndexError):
            S = MSSP.Surface([[1,2]]) # height too small
        with self.assertRaises(IndexError):
            S = MSSP.Surface([[],[]]) # list of empty lists
        with self.assertRaises(ValueError):
            S = MSSP.Surface([['a','b'],['c','d']]) # strings
        with self.assertRaises(ValueError):
            S = MSSP.Surface([[[],[]],[[],[]]]) # lists
        S = MSSP.Surface([[1,3],[2,4]])
        with self.assertRaises(ValueError):
            S = MSSP.Surface([[1,2,3],[1,2]]) # later lists are shorter than the first list
        with self.assertRaises(ValueError):
            S = MSSP.Surface([[1,2], [1,2,3], [1,2]]) # later lists are longer than the first list


    def test_surface_init_astar(self):
        """ test initialising with and without astar_init"""
        S = MSSP.Surface([[1,2],[3,4]]) # explicit initialisation
        S.astar_init()
        with self.assertRaises(ValueError):
            S.astar_init()

        S = MSSP.Surface([[1,2],[3,4]], astar_init=False) # explicit initialisation
        S.astar_init()
        with self.assertRaises(ValueError):
            S.astar_init()

        S = MSSP.Surface([[1,2],[3,4]], astar_init=True) # implicit initialisation
        with self.assertRaises(ValueError):
            S.astar_init()


class TestSurfaceAttrs(TestSurfaceMetaClass):
    """ test the types and formats of attributes of an MSSP.Surface object """

    def test_height_width(self):
        """ test the getter and setter of Surface.width and Surface.height """
        S = MSSP.Surface([[1,2],[3,4]])
        self._shape_test(S, 2,2)
        with self.assertRaises(TypeError): # immutable
            S.width = 1
        self._shape_test(S, 2,2)
        with self.assertRaises(TypeError):
            S.height = 1
        self._shape_test(S, 2,2)
        with self.assertRaises(TypeError):
            S.shape = (1,1)
        self._shape_test(S, 2,2)

        # repeat above test
        S = MSSP.Surface([[1,2,3],[4,5,6],[7,8,9],[10,11,12]])
        self._shape_test(S, 3,4)
        with self.assertRaises(TypeError):
            S.width = 1
        self._shape_test(S, 3,4)
        with self.assertRaises(TypeError):
            S.height = 1
        self._shape_test(S, 3,4)
        with self.assertRaises(TypeError):
            S.shape = (1,1)
        self._shape_test(S, 3,4)

    def test_cost_surface(self):
        """ test the getter and setter of Surface.cost_surface """
        original_surface = np.array([[1,2],[3,4]])
        S = MSSP.Surface(original_surface)
        self.assertIsInstance(S.cost_surface, np.ndarray) # test type and shape
        self.assertEqual(len(S.cost_surface), 2)
        self.assertIsInstance(S.cost_surface[0], np.ndarray)
        self.assertEqual(len(S.cost_surface[0]), 2)
        self.assertIsInstance(S.cost_surface[1], np.ndarray)
        self.assertEqual(len(S.cost_surface[1]), 2)
        self.assertTrue(np.all(np.equal(original_surface, S.cost_surface)))
        self.assertIsNot(original_surface, S.cost_surface) # is a separate object
        self.assertIsNot(original_surface[0], S.cost_surface[0])
        self.assertIsNot(original_surface[1], S.cost_surface[1])

        with self.assertRaises(TypeError): # immutable
            S.cost_surface = 0
        with self.assertRaises(TypeError):
            S.cost_surface = [[1,1],[1,1]]
        with self.assertRaises(TypeError):
            S.cost_surface = original_surface

    def test_search_arrays(self):
        """ test the getter and setter of Surface.parents and Surface.distances """
        original_surface = [[1,2],[3,4]]
        S = MSSP.Surface(original_surface)
        with self.assertRaises(ValueError): # uninitialised
            P = S.parents
        with self.assertRaises(ValueError):
            D = S.distances
        with self.assertRaises(TypeError): # immutable
            S.parents = [[1,1],[1,1]]
        with self.assertRaises(TypeError):
            S.distances = [[1,1],[1,1]]
        with self.assertRaises(ValueError): # still uninitialised
            P = S.parents
        with self.assertRaises(ValueError):
            D = S.distances

        S.dijkstra((0,0),[(0,0)]) # initialise
        P = S.parents
        D = S.distances
        self.assertIsInstance(P, np.ndarray)
        self.assertEqual(len(P), 2)
        self.assertIsInstance(P[0], np.ndarray)
        self.assertEqual(len(P[0]), 2)
        self.assertIsInstance(P[1], np.ndarray)
        self.assertEqual(len(P[1]), 2)

        self.assertIsInstance(D, np.ndarray)
        self.assertEqual(len(D), 2)
        self.assertIsInstance(D[0], np.ndarray)
        self.assertEqual(len(D[0]), 2)
        self.assertIsInstance(D[1], np.ndarray)
        self.assertEqual(len(D[1]), 2)

        with self.assertRaises(TypeError): # still immutable
            S.parents = [[1,1],[1,1]]
        with self.assertRaises(TypeError):
            S.distances = [[1,1],[1,1]]

class TestSurfaceRefcounts(TestSurfaceMetaClass):
    """ test the internal reference counting of all Python objects touched by MSSP.Surface """

    def test_input_ownership(self):
        """ test internal refcounting of custom object is correct """
        # array should be copied and not owned
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        self.assertEqual(getrefcount(surface_array), 2)
        S = MSSP.Surface(surface_array)
        self.assertEqual(getrefcount(surface_array), 2)
        del S
        self.assertEqual(getrefcount(surface_array), 2)

    def test_init_ownership(self):
        """ test internal refcounting of custom object is correct """
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        self.assertEqual(getrefcount(surface_array), 2)
        S = MSSP.Surface(surface_array)
        self.assertEqual(getrefcount(S), 2)
        x = S.cost_surface
        y = S.cost_surface
        self.assertIs(x, y)
        self.assertEqual(getrefcount(x), 4)
        self.assertEqual(getrefcount(y), 4)
        del S
        self.assertEqual(getrefcount(x), 3)
        self.assertEqual(getrefcount(y), 3)
        del y
        self.assertEqual(getrefcount(x), 2)

    def test_shape_ownership(self):
        """ test internal refcounting of custom object is correct """
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        S = MSSP.Surface(surface_array)
        s_shape_1 = S.shape
        s_shape_2 = S.shape
        ref_shape = surface_array.shape
        self.assertEqual(getrefcount(s_shape_1), 2)
        self.assertEqual(getrefcount(s_shape_2), 2)
        self.assertEqual(getrefcount(ref_shape), 2)
        self.assertIsNot(s_shape_1, s_shape_2)
        self.assertIsNot(s_shape_1, ref_shape)

    def test_search_ownership(self):
        """ test internal refcounting of custom object is correct """
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        S = MSSP.Surface(surface_array)
        result_1 = S.dijkstra((1,1),[(3,2)])
        result_2 = S.dijkstra((1,1),[(3,2)])

        # test entire return value (list of pairs)
        self.assertIsInstance(result_1, list)
        self.assertEqual(getrefcount(result_1), 2)
        self.assertEqual(getrefcount(result_2), 2)
        self.assertIsNot(result_1, result_2)

        # test single return entry (a pair)
        # Refcounts should be higher as objects are also owned by the result list
        entry_1 = result_1[0]
        entry_2 = result_2[0]
        self.assertIsInstance(entry_1, tuple)
        self.assertEqual(getrefcount(entry_1), 3)
        self.assertEqual(getrefcount(entry_2), 3)
        self.assertIsNot(entry_1, entry_2)

        # test distance component of a pair
        # Refcounts should be higher as objects are also owned by the entry tuple
        distance_1 = entry_1[0]
        distance_2 = entry_2[0]
        self.assertIsInstance(distance_1, float)
        self.assertEqual(getrefcount(distance_1), 3)
        self.assertEqual(getrefcount(distance_2), 3)
        self.assertIsNot(distance_1, distance_2)

        # test trace component of a pair
        # Refcounts should be higher as objects are also owned by the entry tuple
        trace_1 = entry_1[1]
        trace_2 = entry_2[1]
        self.assertIsInstance(trace_1, np.ndarray)
        self.assertEqual(getrefcount(trace_1), 3)
        self.assertEqual(getrefcount(trace_2), 3)
        self.assertIsNot(trace_1, trace_2)

        D = S.distances
        self.assertEqual(getrefcount(D), 2)
        P = S.parents
        self.assertEqual(getrefcount(P), 2)

    def test_cost_surface_writability(self):
        """ test exposed arrays are read-only """
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        S = MSSP.Surface(surface_array)
        self.assertIsNot(surface_array, S.cost_surface)
        surface_array[0,0] = 20
        x = S.cost_surface
        self.assertEqual(x[0,0], 1)
        y = S.cost_surface
        with self.assertRaises(ValueError):
            x[0,0] = 50
        z = S.cost_surface
        self.assertEqual(y[0,0], 1)
        self.assertEqual(z[0,0], 1)

    def test_search_writability(self):
        """ test returned arrays are read-only """
        surface_array = np.array([[1,2,3],[4,5,6],[7,8,9],[10,11,12]]).astype(np.double)
        S = MSSP.Surface(surface_array)
        S.dijkstra((1,1),[(3,2)])

        D = S.distances
        self.assertNotEqual(D[0,0], -1)
        with self.assertRaises(ValueError):
            D[0,0] = -1
        D2 = S.distances
        self.assertNotEqual(D2[0,0], -1)

        P = S.parents
        with self.assertRaises(ValueError):
            P[1,1] = np.array([100,100])
        P2 = S.parents
        np.testing.assert_array_equal(P2[1,1], np.array([-1,-1]))


class TestAlgorithmBase(TestSurfaceMetaClass):
    """ abstract class to test surface.dijkstra and surface.astar. Must be subclassed and self.ALGORITHM overwritten to a method wrapper """

    def ALGORITHM(self, surface, start, ends):
        """template algorithm wrapper to be subclassed"""
        raise NotImplementedError

    def _test_algorithm(self, surface, start, ends, expected_distances, precision=6, expected_parents=None):
        """ run self.ALGORITHM between the specified points and verify correctness """
        traces = self.ALGORITHM(surface, start, ends)
        if expected_parents is not None:
            parent_array = surface.parents

        for (ret_dist, trace), end, distance in zip(traces, ends, expected_distances):
            if np.isinf(surface.cost_surface[end[0]][end[1]]):
                continue
            elif trace is None: # no route to destination
                if expected_parents is not None:
                    np.testing.assert_array_equal(expected_parents[end[0]][end[1]], np.array([-1,-1]), f"node should be unreachable. mismatch at position [{end[0]}][{end[1]}]")
            else:
                # verify trace starts and ends in right place
                np.testing.assert_array_equal(trace[0], start)
                np.testing.assert_array_equal(trace[-1], end)

                # verify neighbouring nodes in trace are adjacent
                for i in range(len(trace)-1):
                    self.assertLessEqual(abs(trace[i][0] - trace[i+1][0]), 1)
                    self.assertLessEqual(abs(trace[i][1] - trace[i+1][1]), 1)

                # verify sequence of parents in trace are identical (if applicable)
                if expected_parents is not None:
                    for row, col in trace:
                        np.testing.assert_array_equal(parent_array[row,col], expected_parents[row,col], f"mismatch at position [{row}][{col}] (cost {surface.cost_surface[row,col]}). Parent costs are {None if parent_array[row,col] is None else surface.cost_surface[parent_array[row,col]]} vs {None if expected_parents[row][col] is None else surface.cost_surface[expected_parents[row][col]]}")

            # verify distance of end node is expected
            self.assertAlmostEqual(surface.distances[end[0]][end[1]], ret_dist, precision)
            self.assertAlmostEqual(surface.distances[end[0]][end[1]], distance, precision)

    def test_algorithm_simple(self):
        """ test algorithm across a small cost surface """
        cost_surface = [
            [9,9,9,9,9,9,9],
            [9,1,1,1,1,9,9],
            [9,9,9,1,1,9,9],
            [9,9,9,9,1,9,9],
            [9,9,1,1,1,9,9],
            [9,1,9,9,9,9,9]
        ]
        self._test_algorithm( # test path across upper row of ones
            MSSP.Surface(cost_surface),
            (1,1),
            [(1,4)],
            [3]
        )
        self._test_algorithm( # test path through maze
            MSSP.Surface(cost_surface),
            (1,1),
            [(5,1)],
            [2+4*(2**0.5)] # 2 orthogonal moves and 4 diagonal
        )

    def test_algorithm_rectangle(self):
        """ test algorithm across a long, narrow surface """
        cost_surface = [
            [1,1,1,9,1,1,1,9,1,1,1,9,1,1,1,9,1,1,1,9,1,1],
            [1,9,1,1,1,9,1,1,1,9,1,1,1,9,1,1,1,9,1,1,1,9]
        ]
        self._test_algorithm( # test path through maze
            MSSP.Surface(cost_surface),
            (1,0),
            [(0,21)],
            [10+11*(2**0.5)] # 2 orthogonal moves and 11 diagonal
        )

class TestDijkstra(TestAlgorithmBase):
    def ALGORITHM(self, surface, start, ends):
        return surface.dijkstra(start, ends)
    
    def test_dijkstra_distance_limit(self):
        """ test executing Dijkstra's Algorithm with a distance limit set to a finite value """
        cost_surface = [
            [2,0],
            [3,1]
        ]
        S = MSSP.Surface(cost_surface)
        distance, trace = S.dijkstra((0,0), [(1,1)])[0]
        self.assertEqual(distance, 1.5)
        self.assertIsInstance(trace, np.ndarray)
        S = MSSP.Surface(cost_surface)
        distance, trace = S.dijkstra((0,0), [(1,1)], max_distance=0.1)[0]
        self.assertEqual(distance, np.inf)
        self.assertIsNone(trace)

class TestAstar(TestAlgorithmBase):
    def ALGORITHM(self, surface, start, ends):
        surface.astar_init()
        return surface.astar(start, ends)

if __name__ == "__main__":
    correctness_suites = unittest.TestSuite([
        unittest.TestLoader().loadTestsFromTestCase(TestSurfaceInit),
        unittest.TestLoader().loadTestsFromTestCase(TestSurfaceAttrs),
        unittest.TestLoader().loadTestsFromTestCase(TestSurfaceRefcounts),
        unittest.TestLoader().loadTestsFromTestCase(TestDijkstra),
        unittest.TestLoader().loadTestsFromTestCase(TestAstar)
    ])
    unittest.TextTestRunner().run(correctness_suites)