/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Annealing, burn-in and Metropolis-coupled posterior sampling.
 */

/*! \file run_sampler.h 
 *
 *  \brief Header for run_sampler.c 
 */

#ifndef _biomc2_run_sampler_h
#define _biomc2_run_sampler_h

#include "convergence.h"


/* Global function prototypes */

void run_sampler (char *filename);
void run_sampler_from_config (const biomc2_config *config);
#endif
