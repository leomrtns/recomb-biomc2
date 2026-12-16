/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Declare weighted histograms for posterior summaries. */

#ifndef BIOMC2_EMPIRICAL_FREQUENCY_H
#define BIOMC2_EMPIRICAL_FREQUENCY_H

#include "topology.h"

typedef struct empfreq_struct *empfreq;

typedef struct {
  int freq;
  int idx;
} empfreq_element;

struct empfreq_struct {
  empfreq_element *i;
  int n;
  int min; /* Smallest observed value. */
  int max; /* Largest observed value. */
};

void sort_empfreq_decreasing (empfreq ef);
void sort_empfreq_increasing (empfreq ef);

empfreq new_empfreq (int n_elements);
void del_empfreq (empfreq ef);

empfreq new_empfreq_from_int_weighted (int *vec, int n, int *weight);
empfreq new_empfreq_from_int (int *vec, int n);
int find_mode_int_weighted (int *vec, int n, int *weight);
int find_mode_int (int *vec, int n);

#endif
