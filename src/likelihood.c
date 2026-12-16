/* Copyright (C) 2006-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Delegate integrated HKY pruning and optional transactional caches to Curupixa.
 * References: Felsenstein (1981), doi:10.1007/BF01734359; Martins et al. (2008),
 * doi:10.1371/journal.pone.0002651. Mosaic and mini-sampler scalar states remain
 * caller-owned, independently of the numerical cache's most recent topology. */
#include "likelihood.h"
#include "curupixa_bridge.h"
#include <curupixa/likelihood_session.h>

struct biomc2_likelihood_state {
  biomc2_tree_bridge *bridge;
  crpx_character_data *data;
  crpx_tree_edit *edit;
  crpx_likelihood_session *session;
};
static void likelihood_status (crpx_status status)
{
  if (status != CRPX_OK) biomc2_raise (status, "Curupixa likelihood: %s", crpx_status_string (status));
}
static void free_likelihood_model (void *p) { crpx_substitution_model_free (p); }
/* Group borrowed-object dependencies: hash-bucket cleanup is unordered. */
static void
free_likelihood_owner (void *pointer)
{
  struct biomc2_likelihood_state *s = pointer;
  crpx_likelihood_session_free (s->session);
  crpx_tree_edit_free (s->edit);
  crpx_character_data_free (s->data);
  biomc2_tree_bridge_free (s->bridge);
  free (s);
}

/* Models are immutable, call-local values. A session caches numerical kernels,
 * rather than borrowing a model whose allocator address could later be reused. */
static crpx_substitution_model *
likelihood_model (phylogeny p)
{
  crpx_substitution_model *model;
  likelihood_status (crpx_substitution_model_hky (p->pi, p->transition_kappa, &model));
  biomc2_track_resource (model, free_likelihood_model);
  return model;
}
static void
release_likelihood_model (crpx_substitution_model *model)
{
  biomc2_forget_resource (model);
  crpx_substitution_model_free (model);
}
/* Preserve the established two-stage parameter-proposal interface without
 * reading accepted rate/kappa while evaluating proposed transition values. */
void update_Q_eigenvalues (phylogeny p, double kappa) { p->transition_kappa = kappa; }
void
update_Q_matrix (phylogeny p, double rate)
{
  p->transition_rate = rate;
  crpx_substitution_model *model = likelihood_model (p);
  crpx_status status = crpx_substitution_model_transition (model, rate,
      CRPX_BRANCH_SITEWISE_EXPONENTIAL, &p->Q[0][0], 16);
  release_likelihood_model (model);
  likelihood_status (status);
}
/* Snapshot every observed pattern, including invariant and singleton columns.
 * Integer multiplicities remain unchanged. Tip masks preserve legacy O as full
 * ambiguity because this adapter reads the existing indicator vectors. */
static void
initialize_likelihood_state (phylogeny p, topology t)
{
  struct biomc2_likelihood_state *s = biomc2_malloc (sizeof *s);
  memset (s, 0, sizeof *s);
  s->bridge = biomc2_tree_bridge_new (t);
  biomc2_forget_resource (s->bridge);
  biomc2_forget_resource (s);
  biomc2_track_resource (s, free_likelihood_owner);
  if ((size_t)p->nchar > SIZE_MAX / (size_t)p->ntax / sizeof (uint64_t))
    biomc2_raise (CRPX_ERROR_OVERFLOW, "alignment pattern snapshot is too large");
  char **names = biomc2_malloc ((size_t)p->ntax * sizeof *names);
  size_t *weights = biomc2_malloc ((size_t)p->nchar * sizeof *weights);
  uint64_t *masks = biomc2_malloc ((size_t)p->nchar * p->ntax * sizeof *masks);
  for (int taxon = 0; taxon < p->ntax; ++taxon) {
    names[taxon] = biomc2_malloc (32);
    snprintf (names[taxon], 32, "%d", taxon);
  }
  for (int site = 0; site < p->nchar; ++site) {
    if (!isfinite (p->site_weight[site]) || p->site_weight[site] < 0 ||
        (long double)p->site_weight[site] > (long double)SIZE_MAX ||
        floor (p->site_weight[site]) != p->site_weight[site])
      biomc2_error ("noninteger alignment pattern multiplicity");
    weights[site] = (size_t)p->site_weight[site];
    for (int taxon = 0; taxon < p->ntax; ++taxon) {
      uint64_t mask = 0;
      for (int state = 0; state < 4; ++state)
        if (p->l[taxon]->d[0]->lk[site][state] > 0) mask |= UINT64_C(1) << state;
      masks[(size_t)site * p->ntax + taxon] = mask;
    }
  }
  likelihood_status (crpx_character_data_from_masks ((const char *const *)names,
      p->ntax, p->nchar, 4, masks, weights, false, &s->data));
  for (int taxon = 0; taxon < p->ntax; ++taxon) free (names[taxon]);
  free (names); free (weights); free (masks);
  likelihood_status (crpx_tree_edit_new (true, &s->edit));
  crpx_likelihood_session_options options;
  crpx_likelihood_session_options_init (&options);
  options.enable_incremental = true;
  likelihood_status (crpx_likelihood_session_new (s->bridge->tree, s->data, &options, &s->session));
  p->likelihood_state = s;
}
void
biomc2_likelihood_state_free (phylogeny p)
{
  struct biomc2_likelihood_state *s = p->likelihood_state;
  if (!s) return;
  biomc2_forget_resource (s);
  free_likelihood_owner (s);
  p->likelihood_state = NULL;
}
/* Cache commits are separate from the sampler's outer/current scalar states.
 * An old numerical baseline is still a valid starting point for any new tree:
 * the edit compares actual canonical relationships, never legacy dirty flags. */
static void
evaluate_segment (phylogeny p, topology t)
{
  bool first = p->likelihood_state == NULL;
  if (first) initialize_likelihood_state (p, t);
  struct biomc2_likelihood_state *s = p->likelihood_state;
  likelihood_status (crpx_likelihood_session_reject (s->session));
  crpx_tree_edit *edit = NULL;
  if (!first) {
    likelihood_status (crpx_tree_edit_begin (s->edit, s->bridge->tree));
    biomc2_tree_bridge_stage (s->bridge, t, s->edit);
    edit = s->edit;
  }
  crpx_substitution_model *model = likelihood_model (p);
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  options.mean_branch_length = p->transition_rate;
  crpx_status status = crpx_likelihood_session_evaluate (s->session, model,
      &options, edit, &p->likelihood_proposal);
  release_likelihood_model (model);
  likelihood_status (status);
}
/* Evaluate a mosaic block using each segment's immutable pattern data and
 * its explicitly staged HKY parameters. Full and local callers share this path. */
void
ln_likelihood (phylogeny *p, topology t)
{
  t->likelihood_proposal = 0.;
  for (int i = t->first_segment; i <= t->last_segment; ++i) {
    evaluate_segment (p[i], t);
    t->likelihood_proposal += p[i]->likelihood_proposal;
  }
}
void ln_likelihood_moved_branches (phylogeny *p, topology t) { ln_likelihood (p, t); }
void ln_likelihood_proposal (phylogeny p, topology t) { evaluate_segment (p, t); }
/* Commit the numerical trial independently of outer posterior acceptance.
 * The public Curupixa session closes its associated tree edit atomically. */
static void
commit_segment (phylogeny p)
{
  if (p->likelihood_state)
    likelihood_status (crpx_likelihood_session_commit (p->likelihood_state->session));
}
void
accept_likelihood (phylogeny *p, topology t)
{
  for (int i = t->first_segment; i <= t->last_segment; ++i) {
    commit_segment (p[i]);
    p[i]->likelihood_current = p[i]->likelihood_proposal;
  }
  t->likelihood_current = t->likelihood_proposal;
}
void accept_likelihood_moved_branches (phylogeny *p, topology t) { accept_likelihood (p, t); }
void
accept_likelihood_proposal (phylogeny p, topology t)
{
  (void)t;
  commit_segment (p);
  p->likelihood_accepted = p->likelihood_current = p->likelihood_proposal;
}
