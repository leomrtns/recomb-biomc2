/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Declare caller-owned random streams and uniform draws. */

#ifndef BIOMC2_RNG_H
#define BIOMC2_RNG_H

#include <stdint.h>

#include "biomc2.h"

typedef struct biomc2_rng_struct *biomc2_rng;

/* Legacy sampler binding. Each calling thread selects its own stream. */
extern _Thread_local biomc2_rng random_number;

/* A caller owns each stream and must serialize access if sharing it. */
biomc2_rng new_biomc2_rng (void);
void del_biomc2_rng (biomc2_rng r);

/* The same seed and stream ID reproduce the same Curupixa draws. */
void biomc2_rng_seed (biomc2_rng r, uint64_t seed, uint64_t stream_id);
void biomc2_rng_update (biomc2_rng r);

double biomc2_rng_uniform (biomc2_rng r);     /* [0, 1) */
double biomc2_rng_uniform_pos (biomc2_rng r); /* (0, 1) */
unsigned long int biomc2_rng_uniform_int (biomc2_rng r, unsigned long int n); /* [0, n), n > 0 */

#endif
