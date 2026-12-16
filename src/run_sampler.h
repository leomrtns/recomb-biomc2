/* SPDX-License-Identifier: GPL-2.0-or-later
 * Annealing, burn-in and Metropolis-coupled posterior sampling.
 */
/*! 
 * Copyright (C) 2006	Leonardo de Oliveira Martins
 * 
 * leo at lbm ab a u-tokyo ac jp 
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the 
 * Free Software Foundation, Inc., 51 Franklin Street, 
 * Fifth Floor, Boston, MA  02110-1301, USA.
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
