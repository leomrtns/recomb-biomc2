/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Pattern-compressed alignment segments and likelihood buffer ownership.
 */

/*! \file phylogeny.h 
 *
 *  \brief header for phylogeny.c
 */

#ifndef _biomc2_phylogeny_h
#define _biomc2_phylogeny_h

#include "spr.h"

typedef struct phylogeny_struct* phylogeny;
typedef struct node_likelihood_struct* node_likelihood;
typedef struct lk_vector_struct* lk_vector;

/*! \brief Model parameters, tip observations and an optional Curupixa session for one segment. */
struct phylogeny_struct
{
  /*! Optional Curupixa numerical session, owned by this alignment segment. */
  struct biomc2_likelihood_state *likelihood_state;
  /*! Explicit proposed transition parameters, independent of accepted fields. */
  double transition_rate, transition_kappa;
	/*! \brief Tip observations and lightweight selectors indexed by sampler node ID. */
	node_likelihood *l;
	/*! \brief Vector of pointers to likelihood, used by swap_likelihood().
	 * Necessary not to loose track of old configuration. */ 
	node_likelihood *l_ptr;
  /*! \brief Sequence segment size (in number of distinct patterns, not sites). */
	int nchar;
	/*! \brief Number of taxa. */
	int ntax;
	/*! \brief Number of nodes (internal and leaves). */
	int nnodes;
	/*! \brief Current \f$ ln(L) \f$. Equivalent to phylogeny_struct::likelihood_accepted 
	 * within a mini-sampler. */
	double likelihood_current;
	/*! \brief Proposal \f$ ln(L) \f$. Ultimately subject to acceptance/rejection
	 * by MCMC.*/
	double likelihood_proposal;
	/*! \brief Accepted \f$ ln(L) \f$. */
	double likelihood_accepted;
	/*! \brief Current \f$ \mu_i \f$ (expected substitution rate). */
	double rate;
	/*! \brief Current transition/transversion ratio \f$\kappa_i\f$ for HKY model. */
	double kappa;
	/*! \brief Estimated topology distance \f$d_{SPR}\f$ to next segment. */ 
  int dist;
  /*! \brief Prior \f$\lambda_i\f$ for topology distances (modified truncated Poisson). */
  double lambda;
  /*! \brief Penalty weight \f$w_i\f$ term of modified Poisson (corrects for underdispersion). */ 
  double penalty;
	/*! \brief Frequency of each site pattern (how many sites have the same AGCT pattern). */
	double *site_weight;
  /*! \brief Diagnostic HKY transition matrix; Curupixa owns numerical pruning kernels. */
	double Q[4][4];
	/*! \brief Equilibrium base distribution shared amongst segments (pointer to chain_data_struct::pi). */
	double *pi;

};

/*! \brief Observed tip vectors and compatibility selectors for mosaic node remapping.
 * Internal vectors have zero pattern capacity. Accepted/proposed numerical
 * partials and rollback are owned by the optional Curupixa session. */
struct node_likelihood_struct
{
  /*! \brief Upstream partial likelihood linked list. */
  lk_vector *u;
  /*! \brief Dounstream partial likelihood linked list. */
  lk_vector *d;
  /*! \brief Likelihood linked list size (1 for leaves and largest minisampler size for internal nodes). */
  int size;
  /*! \brief Upstream partial likelihood of current topology (inside Al-Awadi update, for instance). Proposal topologies are 
   * accessed through node_likelihood_struct::u_current->next. */
	lk_vector u_current, 
  /*! \brief downstream partial likelihood of current topology (inside Al-Awadi update, for instance). Proposal topologies are 
   * accessed through node_likelihood_struct::d_current->next. */
            d_current;
  lk_vector u_accepted, /*!< \brief Upstream partial likelihood of last accepted topology (before update). */
            d_accepted; /*!< \brief Downstream partial likelihood of last accepted topology (before update). */
};

/*! \brief Circular compatibility slots used by the historical mosaic bookkeeping.
 * The sampler now allocates one slot; tip slots contain observation indicators
 * and internal slots carry no numerical pattern arrays. */
/* A contiguous row per site pattern: four conditional likelihoods and their log scale. */
typedef double site_partial[5];

struct lk_vector_struct
{
  /*! \brief Partial likelihood values for each pattern and state (A,G,C,T). */
  site_partial *lk;
  /*! \brief Double-linked circular list information (lk_vector_struct::next
   * represents proposal, and accept*/
	lk_vector next, prev;
};

/* Global function prototypes */

phylogeny new_phylogeny (int nchar, int ntax, int ncycles);
void del_phylogeny (phylogeny p);
void biomc2_likelihood_state_free (phylogeny p);

phylogeny new_phylogeny_from_nexus (nexus_alignment a, double *siteweight, int *idx, int n_idx, int ncycles);
double average_rate_distance_method (phylogeny phy);
void update_equilibrium_frequencies (double *pi, phylogeny phy);

#endif
