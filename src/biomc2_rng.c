/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Adapt Biomc2's uniform draws to Curupixa's explicit xoshiro256++ streams. */

#include "biomc2_rng.h"

#include <curupixa/random_stream.h>

struct biomc2_rng_struct {
  crpx_rng_stream stream;
};

_Thread_local biomc2_rng random_number;

biomc2_rng
new_biomc2_rng (void)
{
  biomc2_rng r = biomc2_malloc (sizeof (*r));
  biomc2_rng_update (r);
  return r;
}

void
del_biomc2_rng (biomc2_rng r)
{
  if (random_number == r) random_number = NULL;
  free (r);
}

void
biomc2_rng_seed (biomc2_rng r, uint64_t seed, uint64_t stream_id)
{
  crpx_rng_stream_init (&r->stream, seed, stream_id);
}

void
biomc2_rng_update (biomc2_rng r)
{
  struct timeval now = {0};
  gettimeofday (&now, NULL);
  uint64_t seed = (uint64_t) now.tv_sec * UINT64_C (1000000) + (uint64_t) now.tv_usec;
  biomc2_rng_seed (r, seed, (uint64_t) getpid ());
}

double
biomc2_rng_uniform (biomc2_rng r)
{
  return crpx_rng_stream_double (&r->stream);
}

double
biomc2_rng_uniform_pos (biomc2_rng r)
{
  double draw;
  do {
    draw = biomc2_rng_uniform (r);
  } while (draw == 0);
  return draw;
}

unsigned long int
biomc2_rng_uniform_int (biomc2_rng r, unsigned long int n)
{
  uint64_t draw;
  crpx_status status = crpx_rng_stream_range (&r->stream, n, &draw);
  if (status != CRPX_OK) biomc2_raise (status, "could not draw a random integer: %s", crpx_status_string (status));
  return (unsigned long int) draw;
}
