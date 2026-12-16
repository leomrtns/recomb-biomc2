/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Declare the label-to-index map used by NEXUS readers. */

#ifndef BIOMC2_HASHTABLE_H
#define BIOMC2_HASHTABLE_H

#include <curupixa/hashtable.h>

#include "biomc2_rng.h"

typedef crpx_hashtable_t hashtable;

hashtable new_hashtable (int size);
void del_hashtable (hashtable ht);

/* Keep the first value assigned to a label. Lookup returns -2 on a miss. */
void insert_hashtable (hashtable ht, char *key, int value);
int lookup_hashtable (hashtable ht, char *key);

/* Binary search for the first NULL in a vector with a filled prefix. */
int binary_search_next_available (char **string_vector, int size);

#endif
