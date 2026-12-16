/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms. */
/*! \file main.c
 * \brief Execute the sampler workflow inside the recoverable context boundary.
 */
#include "run_sampler.h"
#include "sampler_config.h"

int
biomc2_sampler_main (int argc, char **argv)
{
	clock_t time0, time1;
	
  time0 = clock ();

  biomc2_config *config = biomc2_config_load (argc, argv);
  if (config->action != BIOMC2_CONFIG_RUN) {
    switch (config->action) {
      case BIOMC2_CONFIG_HELP: biomc2_config_help (argv[0]); break;
      case BIOMC2_CONFIG_PRINT: biomc2_config_print (config); break;
      case BIOMC2_CONFIG_VERSION: printf ("%s\n", ProgramVersion); break;
      case BIOMC2_CONFIG_RUN: break;
    }
    biomc2_config_free (config);
    return EXIT_SUCCESS;
  }

  printf ("|\t %s\n| Recombination detection program based on segment-wise topology distance\n", ProgramVersion);
  printf ("|\t Leonardo de Oliveira Martins and Hirohisa Kishino\n|\n");
  printf ("| This program is distributed under the MIT License\n\n");

	random_number = new_biomc2_rng ();
  /* A configuration seed belongs to this call, including deterministic zero.
   * The reusable API context retains its own independent default seed. */
  uint64_t seed = config->has_seed ? config->seed : biomc2_current_seed ();
  if (config->has_seed || seed) biomc2_rng_seed (random_number, seed, 0);

  run_sampler_from_config (config);
	
	time1 = clock ();
	fprintf (stderr, "timing: %.8f secs\n", (double)(time1-time0)/(double)CLOCKS_PER_SEC);

	del_biomc2_rng (random_number);
  biomc2_config_free (config);
	return EXIT_SUCCESS;
}
