/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Integrated HKY pruning likelihoods with proposal commit and rollback.
 */

/*! \file likelihood.h 
 *
 *  \brief likelihood calculation functions 
 */

#ifndef _biomc2_likelihood_h
#define _biomc2_likelihood_h

#include "phylogeny.h"

/* Global function prototypes */

void update_Q_eigenvalues (phylogeny p, double kappa);
void update_Q_matrix (phylogeny p, double lambda);

void     ln_likelihood (phylogeny *p, topology t);
void accept_likelihood (phylogeny *p, topology t);
void     ln_likelihood_moved_branches (phylogeny *p, topology t);
void accept_likelihood_moved_branches (phylogeny *p, topology t);
void     ln_likelihood_proposal (phylogeny p, topology t);
void accept_likelihood_proposal (phylogeny p, topology t);

#endif
