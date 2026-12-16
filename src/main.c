/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: GPL-2.0-or-later */
/*! \file main.c
 * \brief Execute the sampler workflow inside the recoverable context boundary.
 */
#include "run_sampler.h"

int
biomc2_sampler_main (int argc, char **argv)
{
	clock_t time0, time1;
	
  time0 = clock ();

  if (argc != 2)
		biomc2_error ( " USAGE: %s <file>", argv[0]);

  printf ("|\t %s\n| Recombination detection program based on segment-wise topology distance\n", ProgramVersion);
  printf ("|\t Leonardo de Oliveira Martins and Hirohisa Kishino\n|\n");
  printf ("| This program is protected by the GPL license\n\n");

	random_number = new_biomc2_rng ();
  if (biomc2_current_seed ()) biomc2_rng_seed (random_number, biomc2_current_seed (), 0);

  run_sampler (argv[1]);
	
	time1 = clock ();
	fprintf (stderr, "timing: %.8f secs\n", (double)(time1-time0)/(double)CLOCKS_PER_SEC);

	del_biomc2_rng (random_number);
	return EXIT_SUCCESS;
}
