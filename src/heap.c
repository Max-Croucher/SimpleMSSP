/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.
  
  Source file for heap.c, implementing methods for a binary heap
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025
*/

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include "heap.h"

Heap* heap_create(const uint32_t max_size, const uint8_t do_init) {
    /* initialise a Heap container and its attributes, optionally initialising heap arrays */
    
    Heap* heap = (Heap*)malloc(sizeof(Heap));
    if (heap == NULL) {
        return NULL;
    }
    heap->size = 0;
    heap->max_size = max_size+1;
    heap->heap_array = (uint32_t*)malloc(sizeof(uint32_t) * heap->max_size);
    if (heap->heap_array == NULL) {
        free(heap);
        return NULL;
    }
    heap->lookback = (uint32_t*)malloc(sizeof(uint32_t) * heap->max_size);
    if (heap->lookback == NULL) {
        free(heap->heap_array);
        free(heap);
        return NULL;
    }
    heap->key_array = NULL;
    if (do_init) heap_flush(heap);
    return heap;
}


void heapify(Heap* const heap) {
    /* re-order the elements in the heap to make the heap valid. Assumes key/value
    pairs not in the heap have lookback indexes set as invalid (UINT32_MAX) */
    for (uint32_t i = heap->size; i > 0; i--) {
        heap->lookback[heap->heap_array[i]] = i;
        heap_sift_up(heap, i);
    }
}


void heap_flush(Heap* heap) {
    /* empty a heap by setting size to 0 and wiping key and lookback arrays.
    Useful if a new heap with the same size is required */
    heap->size = 0; // reset indicated size
    memset(heap->lookback, 0xFF, sizeof(uint32_t) * heap->max_size); // reset lookback
}


void heap_free(Heap* heap) {
    /* Free a heap's internal arrays */
    free(heap->heap_array);
    heap->heap_array = NULL;
    free(heap->lookback);
    heap->lookback = NULL;
    free(heap);
}
