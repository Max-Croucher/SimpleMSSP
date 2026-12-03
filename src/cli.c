/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.

  Source file for cli.c, implementing the command-line interface for single- and multi-source shortest-path algorithms
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025

  NOTE FOR COMPILING:
    This source file, as well as the accompanying source files, include a range of
    preprocessor macros to control the exact implementation of the shortest path algorithms,
    including heuristic choice, level of pre-processing and debug output. A minimal
    command-line interface can be build with the included makefile using the command
    "make CLI". Compiling without preprocessor macros will produce a simple implementation
    of Dijkstra's algorithm, but the following macros may be useful:
  
  Optional Macros:
    ASTAR: Replace the active algorithm with the A* Algorithm.
      Multi-destination searches are done by iteratively invoking the algorithm without
      resetting partial distance arrays, and only re-sorting the frontier set.
    HEURISTIC_TYPE: (Default 1) Select the heuristic used by A*.
      If set to 0, A* will use Euclidean distance. If set to 1, A* will use Chebychev
      distance, and if set to 2, A* will use Manhattan distance. This switch is ignored
      in Dijkstra mode
    SAME_COST: Do not track different minimum edge costs for diagonal and grid-aligned
      edges. This algorithm tracks the minimum cost of an edge, to provide a base 'unit'
      for heuristics. If set, different minima are stored for diagonal and grid-aligned edges.
      This switch is ignored in Dijkstra mode
    PRECOMP: pre-compute the costs of every edge and store in an array of arrays.
      This switch has a single low-moderate computational step before executing any
      searches, and pre-computes all edge costs. This may save time in cases where
      floating point math is expensive, but tends to not be faster.
    LOOP: Run every search LOOP times.
      This switch will prevent the program from printing results, but will run each search
      a given number of times (equal to the number assigned to LOOP), and the mean execution
      time per search will be printed. Useful only for testing
    PRINTSTATE: Print a character grid of the cost surface
      This swith will print a grid representing the cost surface after a search, with
      end points, explored vertices and the frontier set displayed.

  Required arguments:
    cost_surface: The name of a binary file containing 8-byte doubles.
      This file contains the cost surface to be searched, and supports infinite weights.
    size: a pair of integers separated by a comma, representing the width and height of the cost surface
      The contents of cost_surface will be read into a rectangular array of size width x height.
      The product of these dimensions may be less than the number of floats in the cost surface.
    
  Formatting a search request:
    Following the aforementioned arguments, at least one search may be requested.
    A search consists of a sequence of at least two pairs of integers separated by
    a comma. The first pair represents the coordinates of the start point, and the
    following pairs represent the end points.
  
  Example:
    ./mssp surface.bin 100,100 10,10 60,60
    This command will load the binary file surface.bin into a 100x100 array, and perform
    a shortest-path search from (10,10) to (60,60)
  
  Requesting multiple searches:
    It is possible to request searches from multiple start points in a single command.
    This is preferred over executing the program several times, as it only requires a single initialisation.
    To request multiple searches, simply separate searches with the string 'search'.
    Using the 'search' argument immediately after specifying the filename and size is optional.
  
  Example:
    ./mssp surface.bin 100,100 search 10,10 60,60 search 55,55 12,12 99,99
    This command will load the binary file surface.bin into a 100x100 array, and perform
    a shortest path search from (10,10) to (60,60), and then a shortest path search
    from (55,55) to (12,12) and (99,99).
*/

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "sssplib.h"
#include "heap.h"


#ifndef HEURISTIC_TYPE
#define HEURISTIC_TYPE 1
#endif

volatile clock_t start_clk;


void unpack_pair(char* target_str, uint32_t* const x, uint32_t* const y) {
    /* unpack a x,y pair into two variables */
    char* next_tok = strtok(target_str, ",");
    *x = atol(next_tok);
    next_tok = strtok(NULL, ",");
    if (!next_tok) {
        fprintf(stderr, "Error: Unable to parse an input pair.\n");
        exit(EXIT_FAILURE);
    }
    *y = atol(next_tok);
}


uint32_t decode_search_args(const int argc, char* argv[], const char* const delimiter, const uint32_t surface_width, const uint32_t surface_height, SearchAttrs** searches) {
    /* decode a sequence of search arguments, where each search consists of at least
    two <int>,<int> pairs representing the start point, and at least one end point.
    Several searches may be requested by separating them by the delimiter string.
    Performs bounds checks to ensure that the received points are within cost surface
    bounds. Updates the passed array to contain the requested start/end points and
    returns the number of searches found */
    uint32_t num_searches = 0;
    uint32_t last_term = 0;
    uint32_t most_ends = 0;
    uint32_t curr_search = 0;
    uint32_t arg_x,arg_y;
    if (argc == 0) return 0; // no searches if no args are present
    if (strcmp(delimiter, argv[0])) num_searches = 1; // count first search if args don't start with delimiter
    for (int i = 0; i < argc; i++) { // count the number of search terms
        if (!strcmp(delimiter, argv[i])) {
            num_searches++;
            if (i - last_term > most_ends) most_ends = (i-last_term);
            last_term = i;
        }
    }
    if (argc-1 - last_term > most_ends) most_ends = (argc-1-last_term);
    if (most_ends == 0 || num_searches == 0) return 0; // no searches
    *searches = (SearchAttrs*)malloc(num_searches * sizeof(SearchAttrs));
    if (*searches == NULL) {
        fprintf(stderr, "Error: Unable to allocate memory to store search parameters.\n");
        goto search_args_init_err;
    }
    (*searches)[curr_search] = (SearchAttrs){0,UINT32_MAX,NULL,INFINITY};
    (*searches)[curr_search].ends = (uint32_t*)malloc(most_ends * sizeof(uint32_t));
    if ((*searches)[curr_search].ends == NULL) goto search_args_err;
    for (int i = 0; i < argc; i++) {
        if (!strcmp(delimiter, argv[i])) {
            // found the end of a search. If search is nonempty, increment the array counter. Otherwise clear the search
            if ((*searches)[curr_search].num_ends == UINT32_MAX || (*searches)[curr_search].num_ends == 0) {// search is uninitialised or empty
                (*searches)[curr_search].num_ends = UINT32_MAX;
                (*searches)[curr_search].start_pos = 0;
            } else {
                curr_search++;
                (*searches)[curr_search] = (SearchAttrs){0,UINT32_MAX,NULL,INFINITY};
                (*searches)[curr_search].ends = (uint32_t*)malloc(most_ends * sizeof(uint32_t));
                if ((*searches)[curr_search].ends == NULL) goto search_args_err;
            }
        } else { // otherwise, got something interesting.
            unpack_pair(argv[i], &arg_x, &arg_y);
            if (arg_x >= surface_width || arg_y >= surface_height) {
                fprintf(stderr, "Error: Coordinates %s are not within surface bounds.\n", argv[i]);
                goto search_bounds_err;
            }
            if ((*searches)[curr_search].num_ends == UINT32_MAX) { // search is uninitialised: current pair is the start point
                (*searches)[curr_search].start_pos = arg_y*surface_width + arg_x;
                (*searches)[curr_search].num_ends = 0;
            } else {
                (*searches)[curr_search].ends[(*searches)[curr_search].num_ends] = arg_y*surface_width + arg_x;
                (*searches)[curr_search].num_ends++;
            }
        }
    }
    // increment to count the final search if argv does not finish with the delimiter
    if ((*searches)[curr_search].num_ends != UINT32_MAX && (*searches)[curr_search].num_ends != 0) curr_search++; 
    // free last search if its empty
    if ((*searches)[curr_search-1].num_ends == UINT32_MAX || (*searches)[curr_search-1].num_ends == 0) {// search is uninitialised or empty
        free((*searches)[curr_search-1].ends);
        curr_search--;
    }
    return curr_search;
    // handle errors
search_args_err:
    fprintf(stderr, "Error: Unable to allocate memory to store search parameters.\n");
    curr_search++; // free the in-progress search args too
search_bounds_err:
    for (; curr_search > 0; curr_search--) free((*searches)[curr_search-1].ends); // use curr_search from the failed malloc
    free(*searches);
search_args_init_err:
    exit(EXIT_FAILURE);
    return 0;
}


int main(int argc, char *argv[]) {
	if (argc < 5) {
        fprintf(stderr, "Usage: %s <cost-surface> <width,height> [At least one sequence of <int,int> coordinates. Delimit sequences with 'search']\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    AlgorithmType algorithm;
#ifdef ASTAR
    algorithm = ALG_A_STAR;
#else
    algorithm = ALG_DIJKSTRA;
#endif

    SurfaceData surface_data = {
        .cost_surface = NULL,
        .cost_arrays = NULL,
        .width = 0,
        .height = 0,
        .min_grid_cost = 0.0,
        .min_diag_cost = 0.0,
    };
    unpack_pair(argv[2], &surface_data.width, &surface_data.height);
    if (((uint64_t)surface_data.width * (uint64_t)surface_data.height) > (uint64_t)UINT32_MAX) {
        fprintf(stderr, "Error: surface size is too large. Maximum size is %u.\n", UINT32_MAX);
        exit(EXIT_FAILURE);
    }

    SearchAttrs* search_attributes;
    uint32_t num_searches = decode_search_args(argc-3, &argv[3], "search", surface_data.width, surface_data.height, &search_attributes);
    printf("Processing %u search requests on a surface with dimensions (%u,%u)\n", num_searches, surface_data.width, surface_data.height);
    if (num_searches == 0) return EXIT_SUCCESS;
    //summarise_searches(search_attributes, num_searches, surface_data.width);

    FILE* const data_file = fopen(argv[1], "r");
    if (!data_file) {
        fprintf(stderr, "Error: Unable to open file.\n");
        exit(EXIT_FAILURE);
    }
    fseek(data_file, 0, SEEK_END);
    if (ftell(data_file) < surface_data.width * surface_data.height * 8) {
        fprintf(stderr, "Error: File is too small for the specified size.\n");
        exit(EXIT_FAILURE);
    }
    surface_data.cost_surface = (double*)malloc(surface_data.width * surface_data.height * sizeof(double));
    if (surface_data.cost_surface == NULL) {
        fprintf(stderr, "Error: Unable to allocate memory\n");
        exit(EXIT_FAILURE);
    }
    fseek(data_file, 0, SEEK_SET);
    if (surface_data.width * surface_data.height != fread(surface_data.cost_surface, sizeof(double), surface_data.width * surface_data.height, data_file)) {
        fprintf(stderr, "Error: Unable to read file.\n");
        exit(EXIT_FAILURE);
    }
    fclose(data_file);
#ifdef PRECOMP
    printf("Pre-computing edge weights...");
    start_clk = clock();
    surface_data.cost_arrays = precompute_edge_costs(surface_data.cost_surface, surface_data.width, surface_data.height);
    if (surface_data.cost_arrays == NULL) {
        fprintf(stderr, "Error: Unable to allocate memory to pre-compute edge costs.\n");
        exit(EXIT_FAILURE);
    }
    printf(" Done in %Lf seconds\n", (clock() - start_clk) / (long double) CLOCKS_PER_SEC);
#endif
#ifdef ASTAR
    calculate_minimum_surface_edge(&surface_data);
#endif  
#ifdef SAME_COST
    if (surface_data.min_diag_cost > surface_data.min_grid_cost) {
        surface_data.min_diag_cost = surface_data.min_grid_cost;
    } else {
        surface_data.min_grid_cost = surface_data.min_diag_cost;
    }
#endif

#ifdef ASTAR
    if (surface_data.min_grid_cost < 0 || surface_data.min_diag_cost < 0) {
        fprintf(stderr, "Error: Cost surface contains negative edges.\n");
        exit(EXIT_FAILURE);
    }
    if (surface_data.min_grid_cost == INFINITY || surface_data.min_diag_cost == INFINITY) {
        fprintf(stderr, "Error: Cost surface must contain a finite path.\n");
        exit(EXIT_FAILURE);
    }
#endif

    // Initialise memory required for A*
    uint32_t* const parents = (uint32_t*)malloc(surface_data.width * surface_data.height * sizeof(uint32_t));
    if (parents == NULL) {
        fprintf(stderr, "Error: Unable to allocate sufficient memory\n");
        exit(EXIT_FAILURE);
    }
    double* true_score = NULL;
#ifdef ASTAR
    true_score = (double*)malloc(surface_data.width * surface_data.height * sizeof(double));
    if (true_score == NULL) {
        fprintf(stderr, "Error: Unable to allocate sufficient memory\n");
        exit(EXIT_FAILURE);
    }
#endif
    
    Heap* heap = heap_create(surface_data.width * surface_data.height, 0); // initialise a heap
    if (heap == NULL) {
        fprintf(stderr, "Error: Unable to allocate sufficient memory\n");
        exit(EXIT_FAILURE);
    }

    // initialise distance array
    heap->key_array = (double*)malloc(sizeof(double) * heap->max_size);
    if (heap->key_array == NULL) {
        fprintf(stderr, "Error: Unable to allocate sufficient memory\n");
        heap_free(heap);
        exit(EXIT_FAILURE);
    }
    for (uint32_t i=0; i<surface_data.width * surface_data.height; i++) {
        heap->key_array[i] = INFINITY;
    }

    // Execute A* for each search
    for (uint32_t search_num = 0; search_num < num_searches; search_num++) {
    
#ifdef LOOP
    volatile long double cumsum = 0;
    for (int loop_iters = 0; loop_iters < LOOP; loop_iters++) {
#endif

    // initialise parent and cost arrays, and wipe heap
    memset(parents, 0xFF, surface_data.width * surface_data.height * sizeof(uint32_t)); // set each cell's parent to 2^32-1, to indicate an invalid position
#ifdef ASTAR
    for (uint32_t i = 0; i < surface_data.width * surface_data.height; i++) { // set scores to infinity
        true_score[i] = INFINITY;
    }
#endif
    heap_flush(heap);

    // run algorithm from each starting point
    start_clk = clock();
    int result = ALGORITHMS[algorithm](heap, parents, true_score, &surface_data, &search_attributes[search_num]);
    if (result != 0) {
        fprintf(stderr, "Error: Unexpected error running the search algorithm. Exiting...\n");
        exit(EXIT_FAILURE);
    }
    long double perftime = (clock() - start_clk) / (long double) CLOCKS_PER_SEC;
#ifndef LOOP
    printf("Search %u complete. Time: %Lf\n", search_num+1,perftime);
    for (uint32_t i = 0; i < search_attributes[search_num].num_ends; i++) {
        printf("    Cost for (%u, %u) -> (%u, %u) is %.3f\n",
            search_attributes[search_num].start_pos % surface_data.width, search_attributes[search_num].start_pos / surface_data.width,
            search_attributes[search_num].ends[i] % surface_data.width, search_attributes[search_num].ends[i] / surface_data.width,
            trace_cost(surface_data.cost_surface, parents, surface_data.width, search_attributes[search_num].start_pos, search_attributes[search_num].ends[i])
        );
    }
#else
    cumsum += perftime;
    }
    printf("Mean time for Search %u: %Lf\n", search_num+1, cumsum / (double)LOOP);
#endif
    }
    // free everything
    heap_free(heap);
    free(true_score);
    free(parents);
    free(surface_data.cost_surface);
    free_search_args(search_attributes, num_searches);
#ifdef PRECOMP
    free_precomputed_costs(surface_data.cost_arrays);
#endif
}