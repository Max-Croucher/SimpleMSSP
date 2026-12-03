/*
  This file is part of Simple MSSP.
  Simple MSSP is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

  Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
  without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.
  
  Header file for heap.c, implementing methods for a binary heap
  Author: Max Croucher
  Email: mpccroucher@gmail.com
  September 2025
*/

#ifndef HEAP_H
#define HEAP_H
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdio.h>


/*  Heap data structure: The heap consists of a 1-indexed priority queue of INDICES,
    where each index is a u32 that represents a FLATTENED coordinate in the plane.
    The heap also maintains an array of doubles, which store the keys at each coordinate
    and a lookback array that maps flattened coordinates to their 1-index in the heap.
    Then, heap operations require only swapping indices in the heap and their lookbacks,
    and particular elements can be found in constant time
*/
typedef struct Heap{
    uint32_t *heap_array; // stores heap values as an array
    uint32_t *lookback;
    double* key_array; // stores heap keys, indexed by a pair
    uint32_t size; // stores the current size of the heap
    uint32_t max_size; // stores the maximum allowed size of the heap
}Heap;


Heap* heap_create(uint32_t const max_size, const uint8_t do_init);
void heapify(Heap* const heap);
void heap_flush(Heap* heap);
void heap_free(Heap* heap);

// The following functions are defined in the header to take advantage of inlining
// in several translation units, as these functions are used very frequently and
// comprise the majority of program execution time
static inline void heap_swap(Heap* const heap, const uint32_t a, const uint32_t b) {
    /* in-place swap two elements in the heap and their positions in the lookup */

    // swap in the heap
    const uint32_t tmp = heap->heap_array[a];
    heap->heap_array[a] = heap->heap_array[b];
    heap->heap_array[b] = tmp;
    heap->lookback[heap->heap_array[a]] = a;
    heap->lookback[heap->heap_array[b]] = b;
}


static inline uint8_t heap_compare(const Heap* const heap, const uint32_t a, const uint32_t b) {
    /* returns 1 if the key at position a is less than the key at position b, otherwise 0*/
    return heap->key_array[heap->heap_array[a]] < heap->key_array[heap->heap_array[b]];
}


static inline void heap_sift_up(Heap* const heap, uint32_t pos) {
    /* sift an element upwards (towards root) until its in the correct position */
    while (pos > 1) {
        uint32_t parent_pos = pos / 2;
        if (heap_compare(heap, parent_pos, pos)) break; // element is in the correct position
        heap_swap(heap, parent_pos, pos);
        pos = parent_pos;
    }
}


static inline void heap_sift_down(Heap* const heap, uint32_t pos) {
    /* sift an element downwards (away from root) until its in the correct position */
    uint32_t smallest_child = 2 * pos;
    while (smallest_child < heap->size) {
        if (smallest_child + 1 <= heap->size) { // find element's smallest child if it has two
            smallest_child += heap_compare(heap, smallest_child+1, smallest_child);
        }
        if (heap_compare(heap, pos, smallest_child)) break; // element is in the correct position
        heap_swap(heap, smallest_child, pos);
        pos = smallest_child;
        smallest_child = 2 * pos;
    }
}


static inline void heap_insert(Heap* const heap, const uint32_t pos, const double value) {
    /* insert a new element to the heap. Fails if the heap is full. */
    if (heap->size == heap->max_size) return;
    const uint32_t existing_index = heap->lookback[pos];
    if (existing_index == UINT32_MAX) { // pair is not in heap
        heap->size++;
        heap->heap_array[heap->size] = pos;
        heap->key_array[pos] = value;
        heap->lookback[pos] = heap->size;
        heap_sift_up(heap, heap->size);
    } else if (heap->key_array[pos] > value) { // pair exists but key is smaller
        heap->key_array[pos] = value; // decrease key and percolate up
        heap_sift_up(heap, existing_index);
    } else { // pair exists but key is larger
        heap->key_array[pos] = value; // increase key and percolate down
        heap_sift_down(heap, existing_index);
    }
}


static inline uint32_t heap_pop_min(Heap* const heap) {
    /* remove the minimum element from the heap and return its flattened coordinate.
    Returns UINT32_MAX if the heap is empty, this it is essential to check the
    size of the heap before calling this function. */
    if (heap->size == 0) return UINT32_MAX;
    uint32_t pos = 1; // start with the current minimum
    uint32_t smallest_child = 2 * pos;
    while (smallest_child < heap->size) {
        if (smallest_child + 1 <= heap->size) { // find element's smallest child if it has two
            smallest_child += heap_compare(heap, smallest_child+1, smallest_child);
        }
        heap_swap(heap, smallest_child, pos);
        pos = smallest_child;
        smallest_child = 2 * pos;
    }
    // now the minimum value at pos is in the wrong place, so swap with the end
    heap_swap(heap, pos, heap->size);
    heap_sift_down(heap, pos);

    heap->lookback[heap->heap_array[heap->size]] = UINT32_MAX; // mark as not in heap
    return heap->heap_array[heap->size--];
}


#endif // HEAP_H