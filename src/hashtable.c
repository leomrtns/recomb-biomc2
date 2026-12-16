/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Index NEXUS taxon labels with Curupixa's deterministic hash table. */

#include "hashtable.h"

#include <limits.h>

/* A missing label is normal when identifying a new taxon in an alignment.
 * Curupixa reports it as NOT_FOUND, so keep both its callback and prior status
 * intact around the probe. Read-only access does not mutate the table. */
static crpx_status
get_hashtable_value (hashtable ht, const char *key, uint64_t *value)
{
  crpx_status previous_error = crpx_status_last_error ();
  crpx_status_handler previous = crpx_status_set_handler (NULL, NULL);
  crpx_status status = crpx_hashtable_get_string (ht, key, value);
  if (status == CRPX_ERROR_NOT_FOUND) {
    crpx_status_clear_error ();
    CRPX_REPORT_STATUS (previous_error);
  }
  crpx_status_set_handler (previous.callback, previous.user_data);
  return status;
}

static void
free_curupixa_hashtable (void *table)
{
  crpx_hashtable_free (table);
}

hashtable
new_hashtable (int size)
{
  if (size < 0) biomc2_error ("invalid taxon table size");
  hashtable table;
  crpx_status status = crpx_hashtable_new ((size_t) size, 0, &table);
  if (status != CRPX_OK) biomc2_raise (status, "could not allocate taxon table: %s", crpx_status_string (status));
  biomc2_track_resource (table, free_curupixa_hashtable);
  return table;
}

void
del_hashtable (hashtable ht)
{
  if (ht) {
    biomc2_forget_resource (ht);
    crpx_hashtable_free (ht);
  }
}

void
insert_hashtable (hashtable ht, char *key, int value)
{
  uint64_t existing;
  crpx_status status = get_hashtable_value (ht, key, &existing);
  if (status == CRPX_OK) return;
  if (status == CRPX_ERROR_NOT_FOUND)
    status = crpx_hashtable_put_string (ht, key, (uint64_t) ((int64_t) value - INT_MIN), NULL);
  if (status != CRPX_OK) biomc2_raise (status, "could not index taxon label: %s", crpx_status_string (status));
}

int
lookup_hashtable (hashtable ht, char *key)
{
  uint64_t value;
  crpx_status status = get_hashtable_value (ht, key, &value);
  if (status == CRPX_ERROR_NOT_FOUND) return -2;
  if (status != CRPX_OK) biomc2_raise (status, "could not look up taxon label: %s", crpx_status_string (status));
  return (int) ((int64_t) value + INT_MIN);
}

int
binary_search_next_available (char **string_vector, int size)
{
  if (size < 1) biomc2_error ("string_vector full; no space available");
  int first = 0, last = size - 1;
  while (first < last) {
    int middle = first + (last - first) / 2;
    if (string_vector[middle]) first = middle + 1;
    else last = middle;
  }
  if (string_vector[last]) biomc2_error ("string_vector full; no space available");
  return last;
}
