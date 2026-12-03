/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.
  
  Header file for sssplib.c, implementing methods useful for single-source shortest-path routing
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025
*/

#ifndef SSSPLIB_H
#define SSSPLIB_H
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include "heap.h"

#define ROOT_2 (1.41421356)


typedef struct SurfaceData{
    double* cost_surface;
    double** cost_arrays;
    uint32_t width;
    uint32_t height;
    double min_grid_cost;
    double min_diag_cost;
}SurfaceData;


typedef struct SearchAttrs{
    uint32_t start_pos;
    uint32_t num_ends;
    uint32_t* ends;
    double distance_limit;
}SearchAttrs;


typedef int SearchFunc(Heap* const heap, uint32_t* const parents, double*
                        const true_score, SurfaceData* surface_attrs,
                        const SearchAttrs* const search_attributes);
int dijkstra(Heap* const heap, uint32_t* const parents, double* const true_score,
              SurfaceData* surface_attrs, const SearchAttrs* const search_attributes);
int astar_multi_destination(Heap* const heap, uint32_t* const parents, double*
                        const true_score, SurfaceData* surface_attrs,
                        const SearchAttrs* const search_attributes);

typedef enum {
    ALG_DIJKSTRA=0,
    ALG_A_STAR,
    ALG_NONE,
}AlgorithmType;
extern SearchFunc* ALGORITHMS[3];


void summarise_searches(SearchAttrs* search_args, uint32_t num_search_args, uint32_t surface_width);
void free_search_args(SearchAttrs* search_args, uint32_t num_search_args);
double** precompute_edge_costs(const double* const cost_surface, const uint32_t width, const uint32_t height);
void free_precomputed_costs(double** cost_arrays);
double trace_cost(const double* const cost_surface, const uint32_t* const parents,
                  const uint32_t surface_width, const uint32_t source, uint32_t destination);
uint32_t get_path(const uint32_t* const parents, uint32_t** path, const uint32_t start, const uint32_t destination);
void pretty_print_state(const SearchAttrs* const search_attributes, const Heap* const heap, const uint32_t* const parents, const uint32_t surface_width, const uint32_t surface_height);
void calculate_minimum_surface_edge(SurfaceData* surface_attrs);

// The following functions are defined in the header to take advantage of inlining
// in several translation units, as these functions are used very frequently and
// comprise the majority of program execution time
static inline double calculate_edge_cost(const double* const cost_surface, const uint32_t width, const uint32_t index_a, const uint32_t index_b) {
    /* returns the edge cost of an edge between two flattened coordinates. Assumes
    the coordinates represent adjacent nodes. The edge cost is the mean cost in
    the cost surface, multiplied by sqrt(2) pairs are diagonally adjacent */
    if (
        (index_a / width == index_b / width) || // same row
        (index_a % width == index_b % width)    // same col
    ) return (cost_surface[index_a] + cost_surface[index_b]) / 2.0; // if either match then edge is vertical or horizontal
    return (cost_surface[index_a] + cost_surface[index_b]) / 2.0 * ROOT_2; // if neither match then edge is diagonal
}


static inline double weighted_distance(SurfaceData* surface_attrs, uint32_t source, uint32_t destination) {
#if HEURISTIC_TYPE==0
    /* returns the weighted euclidean distance. This works by computing the vertical
    and horizontal differences between the source and destination points, and
    calculating the diagonal distance multiplied by the minimum cost. */
    int32_t delta_horz = abs((int32_t)(source % surface_attrs->width) - (int32_t)(destination % surface_attrs->width));
    int32_t delta_vert = abs((int32_t)(source / surface_attrs->width) - (int32_t)(destination / surface_attrs->width));
    return sqrt(delta_horz * delta_horz + delta_vert * delta_vert) * surface_attrs->min_grid_cost;
#elif HEURISTIC_TYPE==1
    /* returns the weighted chebychev distance between two points. This distance
    is calculated by finding the maximum number of diagonal moves, scaled by sqrt(2),
    and adding the number of remaining vertical or horizontal moves. This distance
    is an admissible a-star heuristic if the unit cost of an edge is at most the
    minimum edge cost of any edge in the cost surface. */
    int32_t delta_horz = abs((int32_t)(source % surface_attrs->width) - (int32_t)(destination % surface_attrs->width));
    int32_t delta_vert = abs((int32_t)(source / surface_attrs->width) - (int32_t)(destination / surface_attrs->width));
    double num_diagonal_moves, num_aligned_moves;
    if (delta_horz > delta_vert) {
        num_diagonal_moves = delta_vert;
        num_aligned_moves = delta_horz - delta_vert;
    } else {
        num_diagonal_moves = delta_horz;
        num_aligned_moves = delta_vert - delta_horz;
    }
    return surface_attrs->min_grid_cost * num_aligned_moves + surface_attrs->min_diag_cost * num_diagonal_moves;
#elif HEURISTIC_TYPE==2
    /* returns the simple chebychev distance between two points. This distance
    is calculated by finding the maximum number of diagonal moves, scaled by sqrt(2),
    and adding the number of remaining vertical or horizontal moves. This distance
    is an admissible a-star heuristic if the unit cost of an edge is at most the
    minimum edge cost of any edge in the cost surface. */
    int32_t delta_horz = abs((int32_t)(source % surface_attrs->width) - (int32_t)(destination % surface_attrs->width));
    int32_t delta_vert = abs((int32_t)(source / surface_attrs->width) - (int32_t)(destination / surface_attrs->width));
    return ((delta_horz > delta_vert) ? delta_horz : delta_vert) * surface_attrs->min_diag_cost;
#else
    /* returns the weighted manhattan distance. This works by computing the vertical
    and horizontal differences between the source and destination points, and
    calculating the manhattan distance multiplied by the minimum cost. */
    int32_t delta_horz = abs((int32_t)(source % surface_attrs->width) - (int32_t)(destination % surface_attrs->width));
    int32_t delta_vert = abs((int32_t)(source / surface_attrs->width) - (int32_t)(destination / surface_attrs->width));
    return (delta_horz + delta_vert) * surface_attrs->min_diag_cost;
#endif
}

#endif // SSSPLIB_H