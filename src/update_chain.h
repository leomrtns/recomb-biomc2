/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Proposal acceptance and parameter-update interfaces.
 */

/*! \file update_chain.h 
 *
 *  \brief Header file for update_chain_params.c and update_chain_topology.c
 */

#ifndef _biomc2_update_chain_h
#define _biomc2_update_chain_h

#include "chain_data.h"

#define WEIGHT 1.

/* Global function prototypes */

/* update_chain_params.c */

void full_likelihood (double *r, chain_data chain);
void lnTruncate (double *r, double *w, double *l, chain_data chain);
void calculate_moments (double *r1, double *r2, int i, chain_data chain);

void propose_swap_chains (chain_data chain1, chain_data chain2, acceptance_frequency *cold_freq, 
													acceptance_frequency *heat_freq);

void proposal_update_lambda  (chain_data chain, int n, acceptance_frequency *afreq);
void proposal_update_penalty (chain_data chain, int n, acceptance_frequency *afreq);
void proposal_update_substitution_rate  (chain_data chain, int n, topology t, acceptance_frequency *afreq);
void proposal_update_substitution_kappa (chain_data chain, int n, topology t, acceptance_frequency *afreq);
void proposal_update_prior_rate  (chain_data chain, acceptance_frequency *afreq);
void proposal_update_prior_kappa (chain_data chain, acceptance_frequency *afreq);

/* update_chain_topology.c */

void mcmc_topol_update_outside (chain_data chain, topology t, acceptance_frequency *afreq);
void proposal_update_topol_birth_forward  (topology t, chain_data chain, acceptance_frequency *afreq, double *log2);
void proposal_update_topol_birth_backward (topology t, chain_data chain, acceptance_frequency *afreq, double *log2);
void proposal_update_topol_death_forward  (topology t, chain_data chain, acceptance_frequency *afreq, double *log2);
void proposal_update_topol_death_backward (topology t, chain_data chain, acceptance_frequency *afreq, double *log2);
void proposal_update_topol_shift_forward  (topology t, chain_data chain, acceptance_frequency *afreq);
void proposal_update_topol_shift_backward (topology t, chain_data chain, acceptance_frequency *afreq);

bool debug_topol (topology t, chain_data chain);

#endif
