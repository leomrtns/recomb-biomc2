/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Construct model state and immutable labels for independent MCMC chains. */

/*! \file chain_data.c 
 *  \brief 
 */

#include "chain_data.h"
#include <limits.h>

/* Immutable labels require no initialisation step when chains start together. */
const char *const acceptance_names[AFREQSIZE] = {
  [FREQadd] = "breakpoint_addition",
  [FREQremove] = "breakpoint_removal",
  [FREQshift] = "breakpoint_shift_pos",
  [FREQcycle] = "al_awadhi_cycle_sampler",
  [FREQheat] = "heated minisampler",
  [FREQtopol] = "nonrecomb_topology",
  [FREQlambda] = "lambda",
  [FREQpenalty] = "penalty",
  [FREQrate] = "rate",
  [FREQrateprior] = "rate_prior",
  [FREQkappa] = "kappa",
  [FREQkappaprior] = "kappa_prior",
  [FREQswapchain] = "swap_chains"
};
const char *const a_names[AFREQSIZE] = {
  [FREQadd] = " Tadd  ",
  [FREQremove] = "Tremove",
  [FREQshift] = "Tshift ",
  [FREQcycle] = "Tcycle ",
  [FREQheat] = " Theat ",
  [FREQtopol] = "Tno.bkp",
  [FREQlambda] = "lambda ",
  [FREQpenalty] = "pnalty ",
  [FREQrate] = " rate  ",
  [FREQrateprior] = "rate.p ",
  [FREQkappa] = " kappa ",
  [FREQkappaprior] = "kappa.p",
  [FREQswapchain] = " swap  "
};

/* local function prototypes */

void initialize_segment_chain_data (chain_data chain, nexus_alignment a, nexus_treespace t);
void initialize_segment_equilibrium_frequencies (chain_data chain);
void initialize_breakpoint_chain_data (chain_data chain, nexus_alignment a);
void initialize_poisson_chain_data (chain_data chain);
void store_chain_data_site_pattern (chain_data chain, nexus_alignment a);
void initialize_phylogeny_idx_fixed_size (chain_data chain, int n, int nchar, double *siteweight, int *idx, int *nidx);

void ln_likelihood_moved_branches_nodata (phylogeny *p, topology t);
void ln_likelihood_proposal_nodata (phylogeny p, topology t);



chain_data
new_chain_data_from_file (char *filename)
{
  char *arguments[] = {"biomc2", "--config", filename};
  biomc2_config *config = biomc2_config_load (3, arguments);
  chain_data chain = new_chain_data_from_config (config);
  biomc2_config_free (config);
  return chain;
}

chain_data
new_chain_data_from_config (const biomc2_config *config)
{
  int i;
  chain_data chain = biomc2_malloc (sizeof *chain);
  *chain = (struct chain_data_struct) {
    .update_rate = config->update_rate, .update_kappa = config->update_kappa,
    .update_lambda = config->update_lambda, .update_penalty = config->update_penalty,
    .hp_lambda_alpha = config->hp_lambda_alpha, .hp_lambda_beta = config->hp_lambda_beta,
    .hp_penalty_alpha = config->hp_penalty_alpha, .hp_penalty_beta = config->hp_penalty_beta,
    .hp_rate = config->hp_rate, .hp_kappa = config->hp_kappa, .metric = config->metric,
    .max_distance = config->max_distance, .ratio_spr = config->ratio_spr,
    .ratio_topol_update = config->ratio_topol_update, .beta_final = config->beta_final,
    .kT_heat = config->kT_heat, .swap_interval = config->swap_interval,
    .n_cycles = config->n_cycles, .kT_cycles = config->kT_cycles,
    .n_mini = config->n_mini, .kT_mini = config->kT_mini, .prior = config->prior,
    .ngen = config->ngen, .nsamples = config->nsamples, .warmup = config->warmup,
    .burnin = config->burnin, .n_segments = config->n_segments, .kT = 1.
  };
  nexus_treespace t = read_nexus_treespace_file (config->tree_path);
  nexus_alignment a = read_nexus_alignment_file (config->sequence_path);

  if (a->ntax < 4 || a->nchar < 2) biomc2_error ("the sampler needs at least four taxa and two sites");
  if ((chain->n_segments < 2) || (chain->n_segments > a->nchar)) {
		if (a->n_charset > 1) chain->n_segments = a->n_charset;
		else { chain->n_segments = MAX (2, a->nchar/2); a->n_charset = 0; }
	}
	else a->n_charset = 0;

	if (a->ntax != t->nleaves) {
    del_nexus_alignment (a);
    del_nexus_treespace (t);
    biomc2_error ( 
					 "ntax disagree between sequence and tree files\n");
  }

  chain->nsites = a->nchar;
  chain->ntax = a->ntax;
  chain->taxlabel = a->taxlabel; 
	chain->split = new_split_space (t->nleaves);
  chain->split->metric = chain->metric;

  chain->beta_zero = chain->beta_final / log ((double)chain->warmup + EXP_1);
  chain->acceptance_probability = acceptance_probability_bayesian;

	if (chain->max_distance < 0) chain->max_distance = chain->split->inodes;
  if (chain->metric == METRIC_DSPR && chain->max_distance > chain->split->inodes) chain->max_distance = chain->split->inodes;
	
	if (chain->max_distance < 1) { chain->max_distance   = 1; chain->max_dist_split = 0; }
	else chain->max_dist_split = chain->max_distance; 

	chain->log2 = log (2.);
	/* SPR neighbourhood of a topology */
	chain->logDspr = log (2.*(double)(a->ntax - 3)) + log ((double)(2*a->ntax - 7));
	/* NNI neighbourhood of a topology */
	chain->logDnni = log (2.*(double)(a->ntax - 3));
	chain->logD = &(chain->logDnni);

  initialize_breakpoint_chain_data (chain, a);
  initialize_segment_chain_data (chain, a, t);
	initialize_segment_equilibrium_frequencies (chain);
  initialize_poisson_chain_data (chain);

	if (chain->prior) {
		chain->ln_likelihood_moved_branches = &(ln_likelihood_moved_branches_nodata);
		chain->ln_likelihood_proposal = &(ln_likelihood_proposal_nodata);
	}
	else {	
		chain->ln_likelihood_moved_branches = &(ln_likelihood_moved_branches);
		chain->ln_likelihood_proposal = &(ln_likelihood_proposal);
	}

	/* assuming there is only one topology */
	chain->topol->first->likelihood_accepted = 0.;
	if (!chain->prior) 
		for (i=chain->topol->first->first_segment; i <= chain->topol->first->last_segment; i++) {
			ln_likelihood_proposal (chain->segment[i], chain->topol->first);
			accept_likelihood_proposal (chain->segment[i], chain->topol->first);
//			printf ("segment %d \t lnLik: %f\n", i , chain->segment[i]->likelihood_accepted);
			chain->topol->first->likelihood_accepted += chain->segment[i]->likelihood_accepted;
		}

	printf ("initial topology likelihood : %f\n", chain->topol->first->likelihood_accepted);

	del_nexus_alignment (a);
	del_nexus_treespace (t);
 	
 	return chain;
}
void
initialize_breakpoint_chain_data (chain_data chain, nexus_alignment a)
{
  int i;

  chain->breakpoint =
  (int*) biomc2_malloc ((chain->n_segments - 1) * sizeof (int));
  if (a->n_charset) for (i=0; i < chain->n_segments-1; i++) 
    chain->breakpoint[i] = (int)((double)(a->charset_end[i] + a->charset_start[i+1])/2.);
  else for (i=0; i < chain->n_segments-1; i++) 
    chain->breakpoint[i] = (int)((double)((i+1) * chain->nsites)/(double)(chain->n_segments)); 
}

void
initialize_segment_chain_data (chain_data chain, nexus_alignment a, nexus_treespace t)
{ 
	int i, j, lik_vector_size;
  double rate, site_weight[a->nchar]; 
  int  idx[a->nchar], n_idx, label_order[t->nleaves];

	if (chain->n_mini > chain->n_cycles) lik_vector_size = chain->n_mini;
	else lik_vector_size = chain->n_cycles;

  /* vector label_order will receive positions based on a->taxlabel */
  map_hashtable_order (label_order, a->taxlabel_hash, t->taxlabel, t->nleaves);
  /* trees in nexus_treespace will have leaves ordered according to alignment
   * and rooted at a->taxlabel[0] */
  order_nexus_treespace_id (t, label_order);

  chain->site_pattern = 
  (int*) biomc2_malloc (chain->nsites * sizeof (int));
  /* Curupixa retains immutable raw sites while this adapter exposes compact columns. */
  store_chain_data_site_pattern (chain, a);


  chain->segment =
  (phylogeny*) biomc2_malloc (chain->n_segments * sizeof (phylogeny));

  for (i=0; i < 4; i++) chain->pi[i] = 0.;

	for (i=0; i < chain->n_segments; i++) {
		initialize_phylogeny_idx_fixed_size (chain, i, a->nchar, site_weight, idx, &n_idx);
		chain->segment[i] = new_phylogeny_from_nexus (a, site_weight, idx, n_idx, lik_vector_size);
		chain->segment[i]->pi = chain->pi;
	}
	chain->topol = new_linked_topol (chain->n_segments, chain->ntax);
	j = biomc2_rng_uniform_int (random_number, t->ntrees);
	for (i=0; i < chain->topol->size; i++)
		copy_topology_from_nexus_tree (chain->topol->tree[i], t->T[j]); 

	if (t->T[j]->has_branches) {
		rate = average_rate_nexus_tree (t->T[j]);
		for (i=0; i < chain->n_segments; i++) {
			chain->segment[i]->rate = rate;
		}
	}
	else {
		for (i=0; i < chain->n_segments; i++) {
			chain->segment[i]->rate = average_rate_distance_method (chain->segment[i]);
			/* if segment has no segregating sites our initial guess comes from hyperprior  */
			if (chain->segment[i]->rate <= 0)
				chain->segment[i]->rate = chain->hp_rate;
		}
	}

	/* random topology generator */
//	j = biomc2_rng_uniform_int (random_number, t->ntrees);
//	copy_topology_from_nexus_tree (chain->topol->tree[chain->topol->size - 2], t->T[j]);
}

void
initialize_segment_equilibrium_frequencies (chain_data chain)
{
	int i;
	double average = 0., total_freq = 0.;

	for (i=0; i < chain->n_segments; i++) {
		update_equilibrium_frequencies (chain->pi, chain->segment[i]);
	}
	for (i=0; i < 4; i++) {
		if (chain->pi[i] < 1.) chain->pi[i] = 0.5; /* if data does not have i-th base (throw error?) */
		total_freq += chain->pi[i];
	}
	for (i=0; i < 4; i++) { chain->pi[i] /= total_freq; printf ("[ %f ] ", chain->pi[i]); }

	for (i=0; i < chain->n_segments; i++) {
		chain->segment[i]->kappa = chain->hp_kappa;
		update_Q_eigenvalues (chain->segment[i], chain->segment[i]->kappa);
		update_Q_matrix (chain->segment[i], chain->segment[i]->rate);
		average += chain->segment[i]->rate;
	}
	
	chain->prior_rate  = average/(double)(i);
	chain->prior_kappa = chain->hp_kappa;
}

void
initialize_poisson_chain_data (chain_data chain)
{
  int i;
  
  chain->lnN =
  (double*) biomc2_malloc ((chain->n_segments - 1) * sizeof (double));
  chain->lnN_proposal =
  (double*) biomc2_malloc ((chain->n_segments - 1) * sizeof (double));

	for (i=0; i < chain->n_segments - 1; i++) {
		chain->segment[i]->lambda  = chain->hp_lambda_alpha / chain->hp_lambda_beta;
		chain->segment[i]->penalty = chain->hp_penalty_alpha / chain->hp_penalty_beta;
	}

  chain->factorial =
  (double*) biomc2_malloc (((size_t)chain->max_distance + 1) * sizeof (double));

  chain->factorial[0] = chain->factorial[1] = 0.;
  for (i=2; i <= chain->max_distance; i++) chain->factorial[i] = chain->factorial[i-1] + log ((double)(i));
}

/*! Copy Curupixa's first-occurrence pattern identifiers back to original alignment coordinates.
 * Library pattern weights count the original columns. Segment-specific weights
 * are subsequently obtained by restricting this coordinate map to each segment,
 * so repeated columns in different segments retain their own multiplicities.
 * Character rows expose the same compact patterns to the existing tip interface. */
void
store_chain_data_site_pattern (chain_data chain, nexus_alignment a)
{
  size_t patterns = crpx_alignment_patterns (a->upstream);
  const unsigned char *data = crpx_alignment_pattern_data (a->upstream);
  const size_t *mapping = crpx_alignment_site_patterns (a->upstream);
  const size_t *weights = crpx_alignment_pattern_weights (a->upstream);
  if (!patterns || patterns > INT_MAX || !data || !mapping || !weights)
    biomc2_error ("alignment has no usable site-pattern representation");
  size_t total = 0;
  for (size_t pattern = 0; pattern < patterns; pattern++) {
    if (weights[pattern] > (size_t)chain->nsites - total)
      biomc2_error ("alignment pattern weights exceed the original site count");
    total += weights[pattern];
  }
  if (total != (size_t)chain->nsites) biomc2_error ("alignment pattern weights disagree with the original site count");
  for (int site = 0; site < chain->nsites; site++) {
    if (mapping[site] >= patterns) biomc2_error ("alignment site map contains an invalid pattern identifier");
    chain->site_pattern[site] = (int)mapping[site];
  }
  for (int taxon = 0; taxon < a->ntax; taxon++) {
    for (size_t pattern = 0; pattern < patterns; pattern++)
      a->character[taxon][pattern] = (char)data[pattern * (size_t)a->ntax + (size_t)taxon];
    a->character[taxon] = biomc2_realloc (a->character[taxon], patterns + 1);
    a->character[taxon][patterns] = '\0';
  }
  a->nchar = (int)patterns;
}

void 
initialize_phylogeny_idx_fixed_size (chain_data chain, int n, int nchar, double *siteweight, int *idx, int *nidx)
{
	int i, start, end;
	(*nidx) = 0;
	
	for (i = 0; i < nchar; i++) siteweight[i] = 0.;
	
	if (n==0) start=0;
	else start = chain->breakpoint[n-1];
	
	if (n==chain->n_segments-1) end = chain->nsites;  
	else end = chain->breakpoint[n]; 

	/* frequency of pattern in segment */
	for (i = start; i < end; i++)
		siteweight[chain->site_pattern[i]] += 1.;
	
	/* vector pointing to patterns */
	for (i = 0; i < nchar; i++)
		if (siteweight[i] > 0.) idx[(*nidx)++] = i;
	/* DEBUG */
//	printf ("charset segment%d \t = %d \t- %d;\n", n+1, start+1, end);
}

void
ln_likelihood_moved_branches_nodata (phylogeny *p, topology t) { (void) p; (void) t; return; }
void 
ln_likelihood_proposal_nodata (phylogeny p, topology t)  { (void) p; (void) t; return; }

bool
acceptance_probability_bayesian (chain_data chain, double *acceptance, double *transition)
{
  (void) chain;
  if ( log (biomc2_rng_uniform (random_number)) < ((*acceptance) + (*transition))) return true;
  else return false;
}

bool
acceptance_probability_annealing (chain_data chain, double *acceptance, double *transition)
{
  if ( biomc2_rng_uniform (random_number) < (1./(1. - (chain->beta_n * ((*acceptance) + (*transition))))) ) return true;
  else return false;
}



void
del_chain_data (chain_data p)
{
  int i;
  
  if (p) {
    if (p->factorial)    free (p->factorial);
    if (p->lnN)          free (p->lnN);
    if (p->lnN_proposal) free (p->lnN_proposal);
    if (p->breakpoint)   free (p->breakpoint);
    if (p->site_pattern) free (p->site_pattern);

		if (p->segment) {
      for (i=p->n_segments-1; i >=0; i--) del_phylogeny (p->segment[i]);
      free (p->segment);
    }

		if (p->taxlabel) {
      for (i=p->ntax-1; i>=0; i--)
        if (p->taxlabel[i]) free (p->taxlabel[i]);
      free (p->taxlabel);
    }

		del_split_space (p->split);
		del_linked_topol (p->topol);


    free (p);
  }
}

/*! \brief Retain the historical setup entry point; labels are compile-time constants.
 * Safe to call concurrently because it performs no mutation or allocation. */
void
setup_acceptance_names (void)
{
}
