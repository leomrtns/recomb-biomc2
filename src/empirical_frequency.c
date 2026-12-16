/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Aggregate weighted posterior frequencies with Curupixa. */

#include "empirical_frequency.h"

#include <curupixa/empirical_frequency.h>
#include <limits.h>

static int
compare_empfreq_element_decreasing (const void *a, const void *b)
{
  const empfreq_element *left = a;
  const empfreq_element *right = b;
  if (left->freq != right->freq) return left->freq > right->freq ? -1 : 1;
  return (left->idx > right->idx) - (left->idx < right->idx);
}

static int
compare_empfreq_element_increasing (const void *a, const void *b)
{
  const empfreq_element *left = a;
  const empfreq_element *right = b;
  return (left->freq > right->freq) - (left->freq < right->freq);
}

void
sort_empfreq_decreasing (empfreq ef)
{
  if (ef->n > 1) qsort (ef->i, ef->n, sizeof (*ef->i), compare_empfreq_element_decreasing);
}

void
sort_empfreq_increasing (empfreq ef)
{
  if (ef->n > 1) qsort (ef->i, ef->n, sizeof (*ef->i), compare_empfreq_element_increasing);
}

empfreq
new_empfreq (int n_elements)
{
  if (n_elements < 0 || (size_t) n_elements > SIZE_MAX / sizeof (empfreq_element))
    biomc2_error ("invalid empirical frequency size");
  empfreq ef = biomc2_malloc (sizeof (*ef));
  ef->n = n_elements;
  ef->min = 0;
  ef->max = n_elements - 1;
  ef->i = n_elements ? biomc2_malloc ((size_t) n_elements * sizeof (*ef->i)) : NULL;
  for (int i = 0; i < n_elements; i++) ef->i[i] = (empfreq_element) {0, i};
  return ef;
}

void
del_empfreq (empfreq ef)
{
  if (ef) {
    free (ef->i);
    free (ef);
  }
}

static void
free_curupixa_empfreq (void *frequencies)
{
  crpx_empfreq_free (frequencies);
}

/* Posterior duplicates contribute their original draw counts. Curupixa
 * excludes zero weights and ranks equal-frequency values in ascending order,
 * preserving the smallest-value tie break for the modal sample. */
empfreq
new_empfreq_from_int_weighted (int *vec, int n, int *weight)
{
  if (n < 1) biomc2_error ("cannot summarise an empty sample");
  if ((size_t) n > SIZE_MAX / sizeof (int64_t)) biomc2_error ("empirical frequency sample is too large");
  int64_t *values = biomc2_malloc ((size_t) n * sizeof (*values));
  uint64_t *weights = weight ? biomc2_malloc ((size_t) n * sizeof (*weights)) : NULL;
  for (int i = 0; i < n; i++) {
    values[i] = vec[i];
    if (weights) {
      if (weight[i] < 0) biomc2_error ("empirical frequency weights must be nonnegative");
      weights[i] = (uint64_t) weight[i];
    }
  }
  crpx_empfreq_t frequencies;
  crpx_status status = crpx_empfreq_new (values, weights, (size_t) n, &frequencies);
  if (status != CRPX_OK) biomc2_raise (status, "could not aggregate empirical frequencies: %s", crpx_status_string (status));
  biomc2_track_resource (frequencies, free_curupixa_empfreq);
  free (values);
  free (weights);

  size_t size = crpx_empfreq_size (frequencies);
  if (!size) biomc2_error ("vector of empirical frequencies with all freqs=0");
  int64_t minimum, maximum;
  status = crpx_empfreq_range (frequencies, &minimum, &maximum);
  if (status != CRPX_OK) biomc2_raise (status, "could not find empirical frequency range: %s", crpx_status_string (status));
  empfreq result = new_empfreq ((int) size);
  result->min = (int) minimum;
  result->max = (int) maximum;
  const crpx_empfreq_entry *entries = crpx_empfreq_entries (frequencies);
  for (size_t i = 0; i < size; i++) {
    if (entries[i].frequency > INT_MAX) biomc2_error ("empirical frequency exceeds the supported count");
    result->i[i] = (empfreq_element) {(int) entries[i].frequency, (int) entries[i].value};
  }
  biomc2_forget_resource (frequencies);
  crpx_empfreq_free (frequencies);
  return result;
}

empfreq
new_empfreq_from_int (int *vec, int n)
{
  return new_empfreq_from_int_weighted (vec, n, NULL);
}

int
find_mode_int_weighted (int *vec, int n, int *weight)
{
  empfreq counts = new_empfreq_from_int_weighted (vec, n, weight);
  int mode = counts->i[0].idx;
  del_empfreq (counts);
  return mode;
}

int
find_mode_int (int *vec, int n)
{
  return find_mode_int_weighted (vec, n, NULL);
}
