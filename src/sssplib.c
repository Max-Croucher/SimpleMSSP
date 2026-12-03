/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.
  
  Source file for sssplib.c, implementing methods useful for single-source shortest-path routing
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025
*/

#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "heap.h"
#include "sssplib.h"


SearchFunc* ALGORITHMS[3] = {
    &dijkstra,
    &astar_multi_destination,
    NULL
};


void summarise_searches(SearchAttrs* search_args, uint32_t num_search_args, uint32_t surface_width) {
    /* print a summary of the search arguments detected */
    for (uint32_t i = 0; i < num_search_args; i++) {
        printf("Search %u:\n    Start = (%u,%u)\n", i+1, search_args[i].start_pos % surface_width, search_args[i].start_pos / surface_width);
        printf("    Ends[%u] =", search_args[i].num_ends);
        for (uint32_t j = 0; j < search_args[i].num_ends; j++) {
            printf(" (%u,%u)", search_args[i].ends[j] % surface_width, search_args[i].ends[j] / surface_width);
        }
        printf("\n");
    }
}


void free_search_args(SearchAttrs* search_args, uint32_t num_search_args) {
    /* free the search args and their container */
    for (uint32_t i = 0; i < num_search_args; i++) {
        free(search_args[i].ends);
    }
    free(search_args);
}


double** precompute_edge_costs(const double* const cost_surface, const uint32_t width, const uint32_t height) {
    /* pre-compute the costs of traversing each edge and store these results in
    an array of eight cost arrays, to be indexed by the eight possible directions
    an edge may take. Index key is as follows, but note that index 4 is NULL:
            -x      +x
      -y    0   1   2
            3   4   5
      +y    6   7   8 */
    double** cost_arrays = (double**)malloc(8*sizeof(double*));
    if (cost_arrays == NULL) return NULL;
    uint32_t i, x, y;
    for (i = 0; i < 9; i++) {
        if (i == 4) {
            cost_arrays[i] = NULL;
        } else {
            cost_arrays[i] = (double*)malloc(sizeof(double) * width * height);
            if (cost_arrays[i] == NULL) {
                for (; i > 0; i--) if (i != 4) free(cost_arrays[i-1]); // use the i from the failed malloc
                free(cost_arrays);
                return NULL;
            }
        }
    }
    // For 'upwards' directions (indices 0,1,2) when y=0, no move is allowed, so set to INF (same for downwards directions and y=height-1)
    for (x = 0; x < width; x++) {
        cost_arrays[0][x] = INFINITY;
    }
    memcpy(&cost_arrays[1][0], &cost_arrays[0][0], sizeof(double) * width);
    memcpy(&cost_arrays[2][0], &cost_arrays[0][0], sizeof(double) * width);
    memcpy(&cost_arrays[6][(height-1)*width], &cost_arrays[0][0], sizeof(double) * width);
    memcpy(&cost_arrays[7][(height-1)*width], &cost_arrays[0][0], sizeof(double) * width);
    memcpy(&cost_arrays[8][(height-1)*width], &cost_arrays[0][0], sizeof(double) * width);
    
    // fill table for up (index 1) and down (index 7)
    for (y = 1; y < height; y++) {
        for (x = 0; x < width; x ++) { // fill index 1's row y
            cost_arrays[1][y*width+x] = calculate_edge_cost(cost_surface, width, y*width+x, (y-1)*width+x);
            // copy index 1's row y to index 7's row y-1
            memcpy(&cost_arrays[7][(y-1)*width], &cost_arrays[1][y*width], sizeof(double) * width);
        }
    }

    // fill table for left (index 3) and right (index 5), including setting x=0 to INF for the left direction and x=width-1 to INF for right
    for (y = 0; y < height; y++) {
        cost_arrays[3][y*width] = INFINITY; // set x=0 to INF
        for (x = 1; x < width; x ++) { // fill index 3's row y
            cost_arrays[3][y*width+x] = calculate_edge_cost(cost_surface, width, y*width+x, y*width+x-1);
        }
        // copy index 3's row y to index 5's row y, but subtract 1 from x pos
        memcpy(&cost_arrays[5][y*width], &cost_arrays[3][y*width+1], sizeof(double) * (width-1));
        cost_arrays[5][(y+1)*width-1] = INFINITY; // set x=width-1 to INF. Note that (y+1)*width-1 = y*width+width-1
    }

    // fill table for up-left (index 0) and down-right (index 8). Basically a combination of the previous two sections
    for (y = 1; y < height; y++) {
        cost_arrays[0][y*width] = INFINITY; // set x=0 to INF
        for (x = 1; x < width; x ++) { // fill index 0's row y
            cost_arrays[0][y*width+x] = calculate_edge_cost(cost_surface, width, y*width+x, (y-1)*width+x-1);
        }
        // copy index 0's row y to index 8's row y-1, but subtract 1 from x pos
        memcpy(&cost_arrays[8][(y-1)*width], &cost_arrays[0][y*width+1], sizeof(double) * (width-1));
        cost_arrays[8][y*width-1] = INFINITY; // set x=width-1 to INF
    } 

    // fill table for up-right (index 2) and down-left (index 6). As above
    for (y = 0; y < height-1; y++) {
        cost_arrays[6][y*width] = INFINITY; // set x=0 to INF
        for (x = 1; x < width; x ++) { // fill index 6's row y
            cost_arrays[6][y*width+x] = calculate_edge_cost(cost_surface, width, y*width+x, (y+1)*width+x-1);
        }
        // copy index 6's row y to index 2's row y+1, but subtract 1 from x pos
        memcpy(&cost_arrays[2][(y+1)*width], &cost_arrays[6][y*width+1], sizeof(double) * (width-1));
        cost_arrays[2][(y+2)*width-1] = INFINITY; // set x=width-1 to INF
    } 
    return cost_arrays;
}


void free_precomputed_costs(double** cost_arrays) {
    /* free the precomputed cost arrays and their container */
    for (uint32_t i = 0; i < 9; i++) {
        if (i != 4) free(cost_arrays[i]);
    }
    free(cost_arrays);
}


double trace_cost(const double* const cost_surface, const uint32_t* const parents,
                  const uint32_t surface_width, const uint32_t source, uint32_t destination) {
    /* compute the cost of traversing across a cost surface from a source point to
    a destination, using the path specified by a parent array. Returns NaN if no path exists */

    double current_cost = 0;
    while (source != destination) {
        uint32_t next_node = parents[destination];
        if (next_node == UINT32_MAX) return NAN; // next node is invalid
        current_cost += calculate_edge_cost(cost_surface, surface_width, destination, next_node);
        destination = next_node;
    }
    return current_cost;
}


uint32_t get_path(const uint32_t* const parents, uint32_t** path, const uint32_t start, const uint32_t destination) {
    /* Perform a traceback and populate an array containing the points on the shortest
    path. Return the length of the path (including start and end points), or 0 if
    no path exists. */
    uint32_t current_node = destination;
    uint32_t length = 1;
    while (start != current_node) {
        if (parents[current_node] == UINT32_MAX) return 0; // next node is invalid
        length++;
        current_node = parents[current_node];
    }
    *path = (uint32_t*)malloc(sizeof(uint32_t) * length);
    current_node = destination;
    (*path)[length-1] = current_node;
    for (uint32_t i = 0; i < length-1; i++) {
        current_node = parents[current_node];
        (*path)[length-i-2] = current_node;
    }
    return length;
}


void pretty_print_state(const SearchAttrs* const search_attributes, const Heap* const heap, const uint32_t* const parents, const uint32_t surface_width, const uint32_t surface_height) {
    /* pretty print the a character grid of the nodes expanded and checked after a search */
    uint32_t num_processed = 0;

    char* output = (char*)malloc(sizeof(char)*surface_width*surface_height);
    if (output == NULL) {
        printf("Unable to allocate pretty-print buffer\n");
        return;
    }

    for (uint32_t i = 0; i < surface_width * surface_height; i++) {

        if (parents[i] != UINT32_MAX) {
            num_processed++;
            output[i] = 'x';
        } else {
            output[i] = '.';
        }

        if (i == search_attributes->start_pos) {
            output[i] = 'S';
        } else if (heap->lookback[i] != UINT32_MAX) {
            output[i] = 'F';
        }
    }

    uint32_t* path = NULL;
    for (uint32_t i=0; i < search_attributes->num_ends; i++) {
        uint32_t pathlen = get_path(parents, &path, search_attributes->start_pos, search_attributes->ends[i]);
        if (pathlen > 0) {
            for (uint32_t j=1; j < pathlen-1; j++) {
                output[path[j]] = '*';
            }
            output[path[pathlen-1]] = 'E';
            printf("\n");
            free(path);
        }
    }


    for (uint32_t i = 0; i < surface_height; i++) {
        printf("%.*s\n", surface_width, &output[surface_height*i]);
    }

    printf("Frontier: %u (%2.5f)%%\n", heap->size, ((double)(heap->size*100))/(surface_width*surface_height));
    printf("Processed: %u (%2.5f)%%\n", num_processed, ((double)(num_processed*100))/(surface_width*surface_height));
    free(output);
}



// Define the procedure for determining the minimum edge cost in the surface,
// depending on whether or not edge costs have been pre-computed.
void calculate_minimum_surface_edge(SurfaceData* surface_attrs) {
    /* determines the minimum cost of an edge on a cost surface. Used to weight edges
    for the a-star heuristic. if PRECOMP is defined, this procedure is optimised by
    iterating over the precomputed arrays in a single loop */
#ifdef PRECOMP
    // process vertical and horizontal moves with arrays 1 and 3
    for (uint32_t i = 0; i < width * height; i++) {
        if (surface_attrs->min_grid_cost > cost_arrays[1][i]) surface_attrs->min_grid_cost = cost_arrays[1][i];
        if (surface_attrs->min_grid_cost > cost_arrays[3][i]) surface_attrs->min_grid_cost = cost_arrays[3][i];
        if (surface_attrs->min_diag_cost > cost_arrays[0][i]) surface_attrs->min_diag_cost = cost_arrays[0][i];
        if (surface_attrs->min_diag_cost > cost_arrays[2][i]) surface_attrs->min_diag_cost = cost_arrays[2][i];
    }
#else
    double cost;
    // process vertical edges
    for (uint32_t x = 0; x < surface_attrs->width; x++) {
        for (uint32_t y = 0; y < surface_attrs->height-1; y++) {
            cost = calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, y*surface_attrs->width+x, (y+1)*surface_attrs->width+x);
            if (surface_attrs->min_grid_cost > cost) surface_attrs->min_grid_cost = cost;
        }
    }
    // process horizontal edges
    for (uint32_t x = 0; x < surface_attrs->width-1; x++) {
        for (uint32_t y = 0; y < surface_attrs->height; y++) {
            cost = calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, y*surface_attrs->width+x, y*surface_attrs->width+x+1);
            if (surface_attrs->min_grid_cost > cost) surface_attrs->min_grid_cost = cost;
        }
    }
    // process rising diagonal edges
    for (uint32_t x = 0; x < surface_attrs->width-1; x++) {
        for (uint32_t y = 0; y < surface_attrs->height-1; y++) {
            cost = calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, y*surface_attrs->width+x, (y+1)*surface_attrs->width+x+1);
            if (surface_attrs->min_diag_cost > cost) surface_attrs->min_diag_cost = cost;
        }
    }
    // process falling diagonal edges
    for (uint32_t x = 1; x < surface_attrs->width; x++) {
        for (uint32_t y = 0; y < surface_attrs->height-1; y++) {
            cost = calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, y*surface_attrs->width+x, (y+1)*surface_attrs->width+x-1);
            if (surface_attrs->min_diag_cost > cost) surface_attrs->min_diag_cost = cost;
        }
    }
#endif
}


int dijkstra(Heap* const heap, uint32_t* const parents, double* true_score,
              SurfaceData* surface_attrs, const SearchAttrs* const search_attributes) {
    /* perform a modified Dijkstra's algorithm across a cost surface (basically a LCFS),
    using a heap to maintain the frontier set. This procedure halts when all cells
    are visited or when every cell in the end_vals array is visited, and returns an
    array of flattened indices which lists the previous cell used in the shortest path
    from start to this cell. For simplicity, the unused parameter true_score is included, 
    to maintain function signature parity with A*. */

    heap_insert(heap, search_attributes->start_pos, 0.0); // add the starting element to the heap

    uint32_t* const new_end_vals = (uint32_t*)malloc(search_attributes->num_ends * sizeof(uint32_t)); // copy end_vals to an array that can be modified
    if (new_end_vals == NULL) return -1;
    uint32_t num_ends = search_attributes->num_ends;
    memcpy(new_end_vals, search_attributes->ends, sizeof(uint32_t) * num_ends);
    while (heap->size > 0) { // main loop
        uint32_t current_node = heap_pop_min(heap);
        // check if distance to current node is greater than the search's maximum distance
        if (heap->key_array[current_node] > search_attributes->distance_limit) goto dijkstra_done;
        // check if current node is an end node
        for (uint32_t i = 0; i < num_ends; i++) {
            if (current_node == new_end_vals[i]) {
                num_ends--;
                if (num_ends == 0) goto dijkstra_done; // stop if all end nodes are found
                new_end_vals[i] = new_end_vals[num_ends];
            }
        }
        if (heap->key_array[current_node] == INFINITY) continue;

        /* Iterate over neighbours by adding/subtracting 1 for a right/left move
        and adding/subtracting surface_width for a down/up move.
        Detect if current position is on the boundary of the surface */
        
        for (int32_t dx = ((current_node % surface_attrs->width == 0) ? 0 : -1); dx < ((current_node % surface_attrs->width >= surface_attrs->width-1) ? 1 : 2); dx++) {
            for (int32_t dy = ((current_node / surface_attrs->width == 0) ? 0 : -1); dy < ((current_node / surface_attrs->width >= surface_attrs->height-1) ? 1 : 2); dy++) {
                if (dx == 0 && dy == 0) continue; // skip moving nowhere
                uint32_t new_pos = current_node + dx + dy * surface_attrs->width;
#ifdef PRECOMP
                double new_distance = heap->key_array[current_node] + surface_attrs->cost_arrays[3*dy+dx+4][current_node];
#else
                double new_distance = heap->key_array[current_node] + calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, current_node, new_pos);
#endif
                if (isfinite(new_distance) && new_distance < heap->key_array[new_pos]) { // found a better path
                    parents[new_pos] = current_node;
                    heap_insert(heap, new_pos, new_distance);
                }
            }
        }
    }
dijkstra_done:
    free(new_end_vals);
    return 0;
}


static void astar_single_destination(Heap* const heap, uint32_t* const parents, double* const true_score,
                                SurfaceData* surface_attrs, const uint32_t end) {
    /* perform an a-star search across a cost surface using a heap to maintain the frontier set. */
    while (heap->size > 0) { // main loop
        uint32_t current_node = heap_pop_min(heap);
        // check if current node is an end node
        if (current_node == end) return; // stop if all end nodes are found

        /* Iterate over neighbours by adding/subtracting 1 for a right/left move
        and adding/subtracting surface_width for a down/up move.
        Detect if current position is on the boundary of the surface */

        for (int32_t dx = ((current_node % surface_attrs->width == 0) ? 0 : -1); dx < ((current_node % surface_attrs->width >= surface_attrs->width-1) ? 1 : 2); dx++) {
            for (int32_t dy = ((current_node / surface_attrs->width == 0) ? 0 : -1); dy < ((current_node / surface_attrs->width >= surface_attrs->height-1) ? 1 : 2); dy++) {
                if (dx == 0 && dy == 0) continue; // skip moving nowhere
                uint32_t new_pos = current_node + dx + dy * surface_attrs->width;
#ifdef PRECOMP
                double new_distance = true_score[current_node] + cost_arrays[3*dy+dx+4][current_node];
#else
                double new_distance = true_score[current_node] + calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, current_node, new_pos);
#endif
                if (new_distance < true_score[new_pos]) { // found a better path
                    parents[new_pos] = current_node;
                    true_score[new_pos] = new_distance;
                    heap_insert(heap, new_pos, new_distance + weighted_distance(surface_attrs, new_pos, end));
                }
            }
        }
    }
}


int astar_multi_destination(Heap* const heap, uint32_t* const parents, double*
                        const true_score, SurfaceData* surface_attrs,
                        const SearchAttrs* const search_attributes) {
    /* Execute A* repeatedly until every end point is reached. */

    // add the starting element to the heap initialised to the heuristic cost
    heap_insert(
        heap, search_attributes->start_pos,
        weighted_distance(surface_attrs, search_attributes->start_pos, search_attributes->ends[0])
    );
    true_score[search_attributes->start_pos] = 0;

    uint8_t has_run = 0;
    for (uint32_t i = 0; i < search_attributes->num_ends; i++) { // search for each end point
        if (heap->size == 0) break; // heap is empty. Every point has been discovered
        if (true_score[search_attributes->ends[i]] != INFINITY) continue; // point has already been discovered

        if (has_run) { // no re-computation of the heap is required on the first iteration
            // otherwise, A* must be run again
            // recompute the estimated costs of each point in the frontier
            for (uint32_t pos = 1; pos <= heap->size; pos++) {
                uint32_t current_point = heap->heap_array[pos];
                heap->key_array[current_point] = 
                    true_score[parents[current_point]] // true cost of the current points's parent
                    + calculate_edge_cost(surface_attrs->cost_surface, surface_attrs->width, parents[current_point], current_point) // distance between current point and its parent
                    + weighted_distance(surface_attrs, parents[current_point], search_attributes->ends[i]); // estimated distance between current point and the destination
            }
            // re-heapify
            heapify(heap);
        }
        // now A* can be run with a good frontier
        astar_single_destination(heap, parents, true_score, surface_attrs, search_attributes->ends[i]);
#ifdef PRINTSTATE
    pretty_print_state(search_attributes, heap, parents, surface_attrs->width, surface_attrs->height);
#endif
        has_run = 1;
    }
    return 0;
}