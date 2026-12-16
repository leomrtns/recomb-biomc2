/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Approximate SPR, Robinson-Foulds and assignment-based Hdist comparisons.
 */



#include "topology.h"

#include <limits.h>

const char *
tree_metric_name (tree_metric metric)
{
  static const char *names[] = {"dspr", "rf", "hdist"};
  return names[metric];
}

tree_metric
parse_tree_metric (const char *name)
{
  for (int i=METRIC_DSPR; i <= METRIC_HDIST; i++)
    if (!strcasecmp (name, tree_metric_name (i))) return i;
  biomc2_error ("unknown tree metric '%s' (expected dspr, rf or hdist)", name);
  return METRIC_DSPR;
}

static void
free_distance_workspace (void *workspace)
{
  crpx_spr_workspace_free (workspace);
}

split_space
new_split_space (int n)
{
  if (n < 3) biomc2_raise (CRPX_ERROR_INVALID_ARGUMENT, "tree distance requires at least three taxa");
  split_space split = biomc2_malloc (sizeof *split);
  *split = (struct split_space_struct) {.inodes = n - 3, .n_leaves = n, .metric = METRIC_DSPR};
  crpx_status status = crpx_spr_workspace_new (&split->workspace);
  if (status != CRPX_OK)
    biomc2_raise (status, "could not allocate tree-distance workspace: %s", crpx_status_string (status));
  biomc2_track_resource (split->workspace, free_distance_workspace);
  if (split->inodes) {
    split->left_rows = biomc2_malloc ((size_t)split->inodes * sizeof (*split->left_rows));
    split->right_rows = biomc2_malloc ((size_t)split->inodes * sizeof (*split->right_rows));
  }
  return split;
}

void
del_split_space (split_space split)
{
  biomc2_forget_resource (split->workspace);
  crpx_spr_workspace_free (split->workspace);
  free (split->left_rows);
  free (split->right_rows);
  free (split->leaf_recomb);
  free (split);
}

void
setup_split_store_recomb_info (split_space split)
{
  if (!split->leaf_recomb) split->leaf_recomb = biomc2_malloc ((size_t)split->n_leaves * sizeof (*split->leaf_recomb));
  memset (split->leaf_recomb, 0, (size_t)split->n_leaves * sizeof (*split->leaf_recomb));
  crpx_spr_workspace_set_record_pruned_taxa (split->workspace, true);
}

void
setup_split_dont_store_recomb_info (split_space split)
{
  crpx_spr_workspace_set_record_pruned_taxa (split->workspace, false);
  free (split->leaf_recomb);
  split->leaf_recomb = NULL;
}

static void
update_clade (topol_node node)
{
  if (!node->internal) return;
  update_clade (node->left);
  update_clade (node->right);
  bipartition_OR (node->split, node->left->split, node->right->split, false);
}

void
create_topology_bipartition_l (topology tree)
{
  update_clade (tree->root->left);
}

void
order_topology_by_bipartition (topol_node node)
{
  if (!node->internal) return;
  order_topology_by_bipartition (node->left);
  order_topology_by_bipartition (node->right);
  if (bipartition_is_larger (node->left->split, node->right->split)) {
    topol_node tmp = node->left;
    node->left = node->right;
    node->right = tmp;
  }
}

void
euler_semitour_mapping (topol_node node, int *tour, int *n)
{
  /* A fixed child order and internal marker encode shape independently of node IDs. */
  tour[(*n)++] = node->internal ? -1 : node->id;
  if (!node->internal) return;
  euler_semitour_mapping (node->left, tour, n);
  euler_semitour_mapping (node->right, tour, n);
}

/* Internal leaf IDs already define a shared bit order. Exclude the trivial
 * edge against the outgroup tip and borrow the remaining packed clades. */
static size_t
collect_split_rows (topology tree, const uint64_t **rows)
{
  size_t count = 0;
  create_topology_bipartition_l (tree);
  for (int i = tree->nleaves; i < tree->nnodes; i++) {
    topol_node node = tree->nodelist[i];
    if (node != tree->root->left) rows[count++] = node->split->bs;
  }
  return count;
}

static crpx_spr_result
compare_topologies (topology a, topology b, split_space split, crpx_spr_measure measure, size_t max_spr)
{
  if (a->nleaves != split->n_leaves || b->nleaves != split->n_leaves)
    biomc2_raise (CRPX_ERROR_INVALID_ARGUMENT, "tree-distance workspace taxon count does not match its inputs");
  size_t left = collect_split_rows (a, split->left_rows);
  size_t right = collect_split_rows (b, split->right_rows);
  crpx_spr_result result;
  crpx_status status = crpx_spr_compare_packed (split->left_rows, left, split->right_rows, right,
                                               (size_t)split->n_leaves, split->workspace, measure, max_spr, &result);
  if (status != CRPX_OK) biomc2_raise (status, "tree distance failed: %s", crpx_status_string (status));
  return result;
}

bool
dSPR_is_zero_l (topology a, topology b, split_space split)
{
  return compare_topologies (a, b, split, CRPX_SPR_COMPARE_RF, 0).rf == 0;
}

int
dSPR_topology_l (topology a, topology b, split_space split, int *max)
{
  crpx_spr_measure measure = CRPX_SPR_COMPARE_RF;
  if (*max && split->metric == METRIC_DSPR) measure = CRPX_SPR_COMPARE_DSPR_BIOMC2;
  if (*max && split->metric == METRIC_HDIST) measure = CRPX_SPR_COMPARE_HDIST;
  crpx_spr_result result = compare_topologies (a, b, split, measure, *max > 0 ? (size_t)*max : 0);
  split->rfdistance = *max ? (int)(result.rf / 2) : 0; /* Legacy biomc2.distance half-RF column. */
  if (split->leaf_recomb) {
    memset (split->leaf_recomb, 0, (size_t)split->n_leaves * sizeof (*split->leaf_recomb));
    for (size_t round = 0; round < crpx_spr_workspace_prune_count (split->workspace); round++) {
      size_t count;
      const size_t *taxa = crpx_spr_workspace_pruned_taxa (split->workspace, round, &count);
      for (size_t i = 0; i < count; i++) split->leaf_recomb[taxa[i]] = 1;
    }
  }
  if (!*max) return result.rf != 0; /* Historical binary equality/inequality metric. */
  uint64_t distance = measure == CRPX_SPR_COMPARE_DSPR_BIOMC2 ? result.spr :
                      measure == CRPX_SPR_COMPARE_HDIST ? result.hdist : result.rf;
  if (distance > INT_MAX) biomc2_raise (CRPX_ERROR_OVERFLOW, "tree distance exceeds the supported range");
  return (int)distance;
}

static int
compare_clades (const void *a, const void *b)
{
  topol_node x = *(topol_node const *)a, y = *(topol_node const *)b;
  return (int)bipartition_is_larger (x->split, y->split) - (int)bipartition_is_larger (y->split, x->split);
}

static void
mark_lower (topol_node node, topology old)
{
  if (!node->internal) return;
  mark_lower (node->left, old);
  mark_lower (node->right, old);
  topol_node prev = old->nodelist[node->map_id];
  int l = node->left->map_id, r = node->right->map_id;
  node->d_done = node->left->d_done && node->right->d_done &&
    ((prev->left->id == l && prev->right->id == r) || (prev->left->id == r && prev->right->id == l));
}

static void
mark_upper (topol_node node, topology old)
{
  if (!node->internal) return;
  if (node->up->internal) {
    topol_node prev = old->nodelist[node->map_id];
    node->u_done = node->up->u_done && node->sister->d_done &&
      prev->up->id == node->up->map_id && prev->sister->id == node->sister->map_id;
  }
  mark_upper (node->left, old);
  mark_upper (node->right, old);
}

void
update_topology_from_topology_split (topology a, topology b, split_space split)
{
  int n = split->inodes + 1, i = 0, j = 0;
  topol_node x[n], y[n];
  create_topology_bipartition_l (a);
  create_topology_bipartition_l (b);
  for (int k=0; k < n; k++) {
    x[k] = a->nodelist[k + a->nleaves];
    y[k] = b->nodelist[k + b->nleaves];
    x[k]->map_id = y[k]->map_id = -1;
  }
  qsort (x, n, sizeof *x, compare_clades);
  qsort (y, n, sizeof *y, compare_clades);
  while (i < n && j < n) {
    int cmp = compare_clades (&x[i], &y[j]);
    if (!cmp) { x[i]->map_id = y[j]->id; y[j]->map_id = x[i]->id; }
    if (cmp <= 0) i++;
    if (cmp >= 0) j++;
  }
  /* Complete the permutation for likelihood buffers belonging to changed edges. */
  j = 0;
  for (i=0; i < n; i++) if (x[i]->map_id < 0) {
    while (y[j]->map_id >= 0) j++;
    x[i]->map_id = y[j]->id;
    y[j]->map_id = x[i]->id;
  }
  a->root->left->u_done = true;
  mark_lower (a->root->left, b);
  mark_upper (a->root->left, b);
}
