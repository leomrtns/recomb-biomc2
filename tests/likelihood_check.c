/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Compare likelihood and assignment calculations against independent references. */
#include "chain_data.h"
#include <curupixa/assignment.h>

static long double
log_transition (const double q[4], const long double state[4])
{
  long double largest = state[0], sum = 0.;
  for (int i=1; i < 4; i++) if (state[i] > largest) largest = state[i];
  if (!isfinite (largest)) return largest;
  for (int i=0; i < 4; i++) sum += q[i] * expl (state[i] - largest);
  return logl (sum) + largest;
}

static void
reference_subtree (topol_node node, phylogeny p, int site, long double result[4])
{
  if (!node->internal) {
    for (int i=0; i < 4; i++) result[i] = logl (p->l[node->id]->d_accepted->lk[site][i]);
    return;
  }
  long double left[4], right[4];
  reference_subtree (node->left, p, site, left);
  reference_subtree (node->right, p, site, right);
  for (int i=0; i < 4; i++) {
    result[i] = log_transition (p->Q[i], left) + log_transition (p->Q[i], right);
  }
}

static double
reference_likelihood (topology t, phylogeny p)
{
  long double result = 0.;
  for (int site=0; site < p->nchar; site++) {
    long double lower[4], likelihood = 0.;
    reference_subtree (t->root->left, p, site, lower);
    long double root[4], largest;
    for (int i=0; i < 4; i++)
      root[i] = logl (p->pi[i] * p->l[0]->u_accepted->lk[site][i]) + log_transition (p->Q[i], lower);
    largest = root[0];
    for (int i=1; i < 4; i++) if (root[i] > largest) largest = root[i];
    for (int i=0; i < 4; i++) likelihood += expl (root[i] - largest);
    result += p->site_weight[site] * (logl (likelihood) + largest);
  }
  return (double)result;
}

static void
check_score (double score, double expected)
{
  if (!isfinite (score) || fabs (score - expected) > 1.e-8 * (1. + fabs (expected)))
    biomc2_error ("likelihood mismatch: %.15g versus %.15g", score, expected);
}

/* Exhaustively assign the unused columns to the remaining rows. */
static double
minimum_assignment (const double *costs, int size, int row, unsigned used)
{
  if (row == size) return 0;
  double best = INFINITY;
  for (int column = 0; column < size; column++) {
    unsigned bit = 1U << column;
    if (!(used & bit)) {
      double score = costs[row * size + column] + minimum_assignment (costs, size, row + 1, used | bit);
      if (score < best) best = score;
    }
  }
  return best;
}

static void
check_assignment (void)
{
  enum { CAPACITY = 7 };
  crpx_assignment_workspace *workspace;
  if (crpx_assignment_workspace_new (CAPACITY, CAPACITY, &workspace) != CRPX_OK)
    biomc2_error ("could not allocate assignment test workspace");
  const int dimensions[] = {1, 6, 2, 7, 3, 1, 5, 4};
  uint32_t random = 15;
  for (size_t i = 0; i < sizeof dimensions / sizeof *dimensions; i++) {
    int size = dimensions[i];
    for (int trial = 0; trial < 20; trial++) {
      double costs[CAPACITY * CAPACITY];
      double matrix[CAPACITY * CAPACITY];
      size_t assignment[CAPACITY];
      int real_rows = size - (trial % 4 == 0 && size > 1);
      int real_columns = size - (trial % 4 == 1 && size > 1);
      for (int row = 0; row < size; row++) for (int column = 0; column < size; column++) {
        random = UINT32_C (1664525) * random + UINT32_C (1013904223);
        double cost = row < real_rows && column < real_columns ? (random >> 12) % 7 : 0;
        costs[row * size + column] = matrix[row * size + column] = cost;
      }
      double result;
      if (crpx_assignment_jv_with_workspace (workspace, matrix, (size_t)size, (size_t)size, assignment, &result) != CRPX_OK)
        biomc2_error ("could not solve assignment test matrix");
      if (result != minimum_assignment (costs, size, 0, 0))
        biomc2_error ("assignment cost disagrees with exhaustive matching for size %d", size);
      if (memcmp (costs, matrix, (size_t)size * size * sizeof (*costs)))
        biomc2_error ("invalid mutation of the assignment cost matrix");
      double selected = 0;
      unsigned used = 0;
      for (int row = 0; row < size; row++) {
        size_t column = assignment[row];
        if (column >= (size_t)size || (used & (1U << column))) biomc2_error ("invalid assignment permutation");
        used |= 1U << column;
        selected += costs[row * size + column];
      }
      if (selected != result) biomc2_error ("assignment does not realize the reported optimum");
    }
  }
  crpx_assignment_workspace_free (workspace);
}

static void
check_line_reader (void)
{
  FILE *stream = tmpfile ();
  if (!stream) biomc2_error ("could not create line-reading test file");
  char *buffer = NULL;
  size_t capacity = 0;
  if (biomc2_getline (&buffer, &capacity, stream) != -1 || !buffer || *buffer)
    biomc2_error ("empty stream did not return clean EOF");
  free (buffer);
  if (fclose (stream)) biomc2_error ("could not close line-reading test file");

  stream = tmpfile ();
  if (!stream) biomc2_error ("could not create line-reading test file");
  char long_line[514];
  memset (long_line, 'x', sizeof long_line - 2);
  long_line[sizeof long_line - 2] = '\n';
  long_line[sizeof long_line - 1] = '\0';
  if (fputs (long_line, stream) == EOF || fputs ("lf\ncr\rcrlf\r\nunterminated", stream) == EOF || fseek (stream, 0, SEEK_SET))
    biomc2_error ("could not initialise line-reading test file");

  capacity = 1;
  buffer = biomc2_malloc (capacity);
  const char *expected[] = {long_line, "lf\n", "cr\n", "crlf\n", "\n", "unterminated"};
  for (size_t i = 0; i < sizeof expected / sizeof *expected; i++) {
    int length = biomc2_getline (&buffer, &capacity, stream);
    if (length != (int)strlen (expected[i]) || strcmp (buffer, expected[i]))
      biomc2_error ("line-reading test disagreed on line %zu", i + 1);
    if (capacity <= (size_t)length) biomc2_error ("line buffer lacks room for its terminator");
  }
  if (biomc2_getline (&buffer, &capacity, stream) != -1 || *buffer)
    biomc2_error ("partial final line was returned more than once");
  free (buffer);
  if (fclose (stream)) biomc2_error ("could not close line-reading test file");
}

int
main (int argc, char **argv)
{
  if (argc != 2) return EXIT_FAILURE;
  check_assignment ();
  check_line_reader ();
  random_number = new_biomc2_rng ();
  biomc2_rng_seed (random_number, UINT64_C (1234567), 0);
  nexus_treespace trees = read_nexus_treespace_file (argv[1]);
  topology t = new_topology (trees->nleaves), old = new_topology (trees->nleaves);
  topology proposal = new_topology (trees->nleaves);
  split_space split = new_split_space (trees->nleaves);
  copy_topology_from_nexus_tree (t, trees->T[0]);
  t->first_segment = t->last_segment = 0;
  double pi[] = {.1, .2, .3, .4};
  phylogeny p = new_phylogeny (4, trees->nleaves, 2);
  p->pi = pi;
  for (int i=0; i < 4; i++) p->site_weight[i] = i + 1;
  update_Q_eigenvalues (p, 2.);
  update_Q_matrix (p, .4);
  for (int taxon=0; taxon < trees->nleaves; taxon++) for (int site=0; site < 4; site++) {
    for (int state=0; state < 4; state++)
      p->l[taxon]->u_accepted->lk[site][state] = p->l[taxon]->d_accepted->lk[site][state] =
        site == 3 || state == (taxon + site) % 4;
    p->l[taxon]->u_accepted->lk[site][4] = p->l[taxon]->d_accepted->lk[site][4] = 0.;
  }
  ln_likelihood_proposal (p, t);
  check_score (p->likelihood_proposal, reference_likelihood (t, p));
  accept_likelihood_proposal (p, t);
  link_current_to_accepted (t, &p);
  for (int move=0; move < 40; move++) {
    if (move == 20) {
      update_Q_eigenvalues (p, 3.);
      update_Q_matrix (p, 1.2);
      ln_likelihood (&p, t);
      check_score (t->likelihood_proposal, reference_likelihood (t, p));
      ln_likelihood_proposal (p, t);
      check_score (p->likelihood_proposal, reference_likelihood (t, p));
      accept_likelihood_proposal (p, t);
      link_current_to_accepted (t, &p);
    }
    copy_topology_from_topology (old, t);
    bool remap = move % 5 == 0;
    if (remap) {
      copy_topology_from_topology (proposal, t);
      for (int i=0; i < 3; i++) spr_apply_random_move_spr (proposal, true);
      copy_topology_from_topology_mapping (t, proposal, split);
      swap_likelihood (t, &p, proposal);
    }
    else if (move % 2) spr_apply_random_move_spr (t, false);
    else spr_apply_random_move_nni (t, false);
    double expected = reference_likelihood (t, p);
    /* A full recalculation must work before a cached proposal has filled next. */
    ln_likelihood (&p, t);
    check_score (t->likelihood_proposal, expected);
    ln_likelihood_moved_branches (&p, t);
    check_score (t->likelihood_proposal, expected);
    if (move % 3) {
      accept_likelihood_moved_branches (&p, t);
      link_accepted_to_current (t, &p);
    }
    else {
      if (remap) unswap_likelihood (t, &p, proposal);
      copy_topology_from_topology (t, old);
    }
    clear_topology (t);
  }
  del_phylogeny (p);
  del_topology (t); del_topology (old); del_topology (proposal);
  del_split_space (split);
  del_nexus_treespace (trees);
  del_biomc2_rng (random_number);
  return EXIT_SUCCESS;
}
