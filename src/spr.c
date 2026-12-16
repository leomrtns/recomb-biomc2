/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Unrooted SPR and NNI proposal kernels with invocation-local candidate lists. */

/*! \file spr.c 
 * \brief Subtree Prune-Regraft operation functions. 
 *
 * For the purposes of branch swapping, "edge" and "node" are
 * synonyms, if we remember that to every non-root node there is an edge
 * connecting it to its parent.
 */

#include "spr.h"
#include "curupixa_bridge.h"
#include <curupixa/topology_randomise.h>

static void apply_curupixa_move (topology tree, topol_node prune, topol_node regraft,
                                bool not_phylo, crpx_tree_proposal_kind kind);

/* Local function prototypes */

/* \brief Randomly choose a node different from root. */
topol_node spr_draw_prune_node (topology T);

/*! \brief Randomly choose an internal node. */
topol_node spr_draw_prune_internal_node (topology T);

/*! \brief Randomly choose a node which is not neighbour to prune node */
topol_node spr_draw_regraft_node_spr (topology T, topol_node prune, int *node_index);

/*! \brief Randomly choose a node which is not neighbour to prune node but share
 * a common neighbour. */
topol_node spr_draw_regraft_node_nni (topology T, topol_node prune);
/*! \brief Flag nodes descending from this topol_node_struct as upper part undone, in pre-order. */
void undo_udone (topol_node this);

bool
spr_apply_multiple_moves_eulertour (topology T, int n_moves)
{
	int tour_length = T->nnodes-1, i, j, j2, k, k2, n_tries = 0;
	int node_index[T->nnodes-1], sample = 32;
	int (*euler_tour)[sample][tour_length];

	topol_node prune, regraft;
	bool is_new = true;

	if (n_moves == 1) {
		prune = spr_draw_prune_node (T);
		regraft = spr_draw_regraft_node_spr (T, prune, node_index);
		spr_apply_move_at_nodes (T, prune, regraft, true);
		return true;
	}
	else { /* we do not check, but n_moves should be > 1 */
		euler_tour = biomc2_malloc (((size_t)n_moves + 1) * sizeof *euler_tour);
		create_topology_bipartition_l (T);
		order_topology_by_bipartition (T->root->left);
		i = 0; euler_semitour_mapping (T->root->left, euler_tour[0][0], &i);

		/* first SPR */
		for (k2=0; k2 < sample; k2++) { 
			prune = spr_draw_prune_node (T);
			regraft = spr_draw_regraft_node_spr (T, prune, node_index);
			spr_apply_move_at_nodes (T, prune, regraft, true);

			create_topology_bipartition_l (T);
			order_topology_by_bipartition (T->root->left);
			i = 0; euler_semitour_mapping (T->root->left, euler_tour[1][k2], &i);
			/* sample #sample topologies, use the last one */
			if (k2 < (sample-1)) spr_apply_move_at_nodes (T, T->undo_prune, T->undo_regraft, true);
		}

		/* for more than one SPR we need to check for cycles */
		for (j=2; j<=n_moves; j++) {
			n_tries = 0;
			for (k2=0; k2 < sample; k2++) { 
				prune = spr_draw_prune_node (T);
				regraft = spr_draw_regraft_node_spr (T, prune, node_index);
				spr_apply_move_at_nodes (T, prune, regraft, true);

				create_topology_bipartition_l (T);
				order_topology_by_bipartition (T->root->left);
				i = 0; euler_semitour_mapping (T->root->left, euler_tour[j][k2], &i);
				if (k2 < (sample-1)) spr_apply_move_at_nodes (T, T->undo_prune, T->undo_regraft, true);

				/* euler_tour[i] is always != euler_tour [i-1] */
				for (is_new = false, k=0; (k < tour_length) && (!is_new); k++)
					if (euler_tour[j][k2][k] != euler_tour[0][0][k]) is_new = true;
				for (i = 1; (i<j-1) && (is_new); i++)
					for (j2=0; (j2 < sample) && (is_new); j2++) 
						for (is_new = false, k=0; (k < tour_length) && (!is_new); k++)
							if (euler_tour[j][k2][k] != euler_tour[i][j2][k]) is_new = true;

				if (!is_new) {
					if (n_tries < 16) k2--; 
					n_tries++;
					/* try again the same distance */
					if (k2 == (sample - 1)) {
						if (n_tries > 16) { free (euler_tour); return false; }
						spr_apply_move_at_nodes (T, T->undo_prune, T->undo_regraft, true);
						j--;
					}
				}
			}
		
		} // for (j <= n_moves)
		free (euler_tour);
		
		return true;
	} // else 
}

bool
spr_apply_multiple_moves (topology T, int n_moves)
{
	int i, j, n_tries = 0;
	int node_index[T->nnodes-1];
	topol_node prune, regraft;
	topol_node p_list[n_moves], r_list[n_moves];
	bool is_new = true;

	if (n_moves > T->nleaves - 3) n_moves = T->nleaves-3;

	if (n_moves == 1) {
		prune = spr_draw_prune_node (T);
		regraft = spr_draw_regraft_node_spr (T, prune, node_index);
		spr_apply_move_at_nodes (T, prune, regraft, true);
//    spr_apply_move_at_nodes (p, p->undo_prune, p->undo_regraft, 0);
		return true;
	}
	else { /* we do not check, but n_moves should be > 2 */
		/* first SPR */
		prune = spr_draw_prune_node (T);
		regraft = spr_draw_regraft_node_spr (T, prune, node_index);
		spr_apply_move_at_nodes (T, prune, regraft, true);
		p_list[0] = T->undo_prune;
		r_list[0] = T->undo_regraft;

		/* for more than one SPR we need to check for cycles */
		for (j=1; j < n_moves; j++) {
			prune = spr_draw_prune_node (T);
			regraft = spr_draw_regraft_node_spr (T, prune, node_index);

			is_new = true;
			for (i=0; i < j && is_new; i++) {
				if (prune   == p_list[i]) is_new = false;
				if (regraft == r_list[i]) is_new = false;
			}
			if (is_new) {
				spr_apply_move_at_nodes (T, prune, regraft, true);
				p_list[j] = T->undo_prune;
				r_list[j] = T->undo_regraft;
				n_tries = 0;
			}
			else {
				if (n_tries > 32) return false;
				n_tries++;
				j--;
			}
		} // for (j <= n_moves)

		return true;
	} // else 
}

void
spr_apply_random_move_internal (topology T, bool done)
{
	int node_index[T->nnodes-1];
  topol_node prune, regraft;
	prune = spr_draw_prune_internal_node (T);
	regraft = spr_draw_regraft_node_spr (T, prune, node_index);
	spr_apply_move_at_nodes (T, prune, regraft, done);
}

void
spr_apply_random_move_spr (topology T, bool done)
{
	int node_index[T->nnodes-1];
  topol_node prune, regraft;
  prune = spr_draw_prune_node (T);
	regraft = spr_draw_regraft_node_spr (T, prune, node_index);
  spr_apply_move_at_nodes (T, prune, regraft, done);
}

void
spr_apply_random_move_nni (topology T, bool done)
{
  topol_node prune, regraft;
  prune = spr_draw_prune_node (T);
	regraft = spr_draw_regraft_node_nni (T, prune);
  apply_curupixa_move (T, prune, regraft, done, CRPX_TREE_PROPOSAL_UNROOTED_NNI);
}

topol_node
spr_draw_prune_node (topology T)
{
	if (T->nleaves == 4) 
   {
    /* situation where node cannot be pruned (no eligible neighbours). Happens
     * only when there are four seqs */
		int i = biomc2_rng_uniform_int (random_number, 4);
		if ( i == 0) return T->root->left;
		else return T->nodelist[i];
	 }// if (workaround for 4 seqs) 
	
	else {
		int i = biomc2_rng_uniform_int (random_number, T->nnodes - 1);
		return T->nodelist[i+1]; /* nodelist[0] is the root node */
	}
}

topol_node
spr_draw_prune_internal_node (topology T)
{
	if (T->nleaves == 4) return spr_draw_prune_node (T);
	else return T->nodelist[T->nleaves + biomc2_rng_uniform_int (random_number, T->nnodes - T->nleaves)];
}

/*! \brief Sample uniformly among legal SPR regraft edges for a fixed prune edge.
 * Exclude the prune edge and its adjacent edges, sort those at most five IDs,
 * then enumerate the remaining non-root edges in caller-provided node_index.
 * The bounded exclusion array is local to this proposal. Time is O(nodes),
 * with O(nodes) output storage supplied by the caller. This preserves the
 * proposal neighborhood used by the model's Hastings correction.
 * Reference: de Oliveira Martins et al. (2008), doi:10.1371/journal.pone.0002651. */
topol_node
spr_draw_regraft_node_spr (topology T, topol_node prune, int *node_index)
{
	int i;
  int node_urn[8];
	int n_regraft, current, ne = 0; /* vector with non-eligible nodes */
	
	node_urn[ne++] = prune->id; /* self */

	/* ingroup root, do not have sister, and root was already removed */
	if (prune->up == T->root) {
		node_urn[ne++] = prune->left->id;
		node_urn[ne++] = prune->right->id;
	}
	/* another node, with up to four neighbours */
	else {
		node_urn[ne++] = prune->up->id;
		if (prune->left)  { node_urn[ne++] = prune->left->id; }
		if (prune->right) { node_urn[ne++] = prune->right->id; }
    /* sister */
    if (prune->up->right == prune) { node_urn[ne++] = prune->up->left->id; }
    else { node_urn[ne++] = prune->up->right->id; }
   }
  qsort (node_urn, ne, sizeof (int), compare_int);

	n_regraft = current = 0;
	/* excludes i = 0 since this is root node */
	for (i = 1; i < T->nnodes; i++) {
		if ((current < ne) && (i == node_urn[current])) current++;
		else node_index[n_regraft++] = i;
	}
  
  i = biomc2_rng_uniform_int (random_number, n_regraft);
  
  return T->nodelist[node_index[i]];
}

/*! \brief Sample uniformly among regraft edges at graph distance two.
 * Enumerate the at most eight candidates adjacent to the prune edge's
 * neighbors in an invocation-local array. The resulting move is an NNI on
 * the unrooted binary tree. Time and auxiliary storage are O(1).
 * Reference: Semple and Steel (2003), Phylogenetics, Oxford University Press. */
topol_node
spr_draw_regraft_node_nni (topology T, topol_node prune)
{
	int i;
  int node_urn[8];
	int ne = 0; /* vector with eligible nodes */
	topol_node sister;

	if ((prune->up) && (prune->up->up)) {

		if (prune->up->up->up) {
			node_urn[ne++] = prune->up->up->id;
			if (prune->up->up->left == prune->up) node_urn[ne++] = prune->up->up->right->id;
			else node_urn[ne++] = prune->up->up->left->id;
		}

		if (prune->up->left == prune) sister = prune->up->right;
		else sister = prune->up->left;

		if (sister->left)  node_urn[ne++] = sister->left->id;
		if (sister->right) node_urn[ne++] = sister->right->id;
	}

	if (prune->left) {
		if (prune->left->left)  node_urn[ne++] = prune->left->left->id;
		if (prune->left->right) node_urn[ne++] = prune->left->right->id;
	}
	if (prune->right) {
		if (prune->right->left)  node_urn[ne++] = prune->right->left->id;
		if (prune->right->right) node_urn[ne++] = prune->right->right->id;
	}

	i = biomc2_rng_uniform_int (random_number, ne);

	return T->nodelist[node_urn[i]];
}

/* One optional edit workspace per active sampler topology. Existing proposal
 * selection and compound-move policies remain in this application. Structural
 * mutation, validation and inverse move descriptions come from Curupixa. */
struct biomc2_proposal_state {
  biomc2_tree_bridge *bridge;
  crpx_tree_edit *edit;
  crpx_tree_proposal_workspace *workspace;
};
static void proposal_status (crpx_status status)
{
  if (status != CRPX_OK) biomc2_raise (status, "Curupixa tree proposal: %s", crpx_status_string (status));
}
/* Own dependent objects together because recovery buckets are unordered. */
static void
free_proposal_owner (void *pointer)
{
  struct biomc2_proposal_state *s = pointer;
  crpx_tree_proposal_workspace_free (s->workspace);
  crpx_tree_edit_free (s->edit);
  biomc2_tree_bridge_free (s->bridge);
  free (s);
}
void
biomc2_proposal_state_free (topology tree)
{
  struct biomc2_proposal_state *s = tree->proposal_state;
  if (!s) return;
  biomc2_forget_resource (s);
  free_proposal_owner (s);
  tree->proposal_state = NULL;
}
/* Apply an unrooted edge-SPR, including the complementary-component case when
 * regraft lies below prune in the outgroup orientation. NNI selections are
 * legal members of this same structural operation. The inverse is supplied by
 * Curupixa. The sampler retains its selection law and uses the returned
 * auxiliary correction for inner NNI acceptance. */
void
spr_apply_move_at_nodes (topology tree, topol_node prune, topol_node regraft, bool not_phylo)
{
  apply_curupixa_move (tree, prune, regraft, not_phylo, CRPX_TREE_PROPOSAL_UNROOTED_SPR);
}
static void
apply_curupixa_move (topology tree, topol_node prune, topol_node regraft, bool not_phylo,
                     crpx_tree_proposal_kind kind)
{
  if (!tree->proposal_state) {
    struct biomc2_proposal_state *s = biomc2_malloc (sizeof *s);
    memset (s, 0, sizeof *s);
    s->bridge = biomc2_tree_bridge_new (tree);
    biomc2_forget_resource (s->bridge);
    biomc2_forget_resource (s);
    biomc2_track_resource (s, free_proposal_owner);
    proposal_status (crpx_tree_edit_new (true, &s->edit));
    proposal_status (crpx_tree_proposal_workspace_new (&s->workspace));
    tree->proposal_state = s;
  }
  struct biomc2_proposal_state *s = tree->proposal_state;
  proposal_status (crpx_tree_edit_begin (s->edit, s->bridge->tree));
  biomc2_tree_bridge_stage (s->bridge, tree, s->edit);
  proposal_status (crpx_tree_edit_commit (s->edit));
  proposal_status (crpx_tree_edit_begin (s->edit, s->bridge->tree));
  crpx_tree_proposal_info info;
  proposal_status (crpx_tree_proposal_apply (s->edit, kind,
      s->bridge->nodes[0], s->bridge->nodes[prune->id], s->bridge->nodes[regraft->id], s->workspace, &info));
  biomc2_tree_bridge_export (s->bridge, tree);
  proposal_status (crpx_tree_edit_commit (s->edit));
  tree->proposal_log_hastings = info.log_reverse - info.log_forward;
  tree->undo_prune = tree->nodelist[s->bridge->legacy[info.inverse_first]];
  tree->undo_regraft = tree->nodelist[s->bridge->legacy[info.inverse_second]];
  if (!not_phylo) for (int i = tree->nleaves; i < tree->nnodes; ++i)
    tree->nodelist[i]->u_done = tree->nodelist[i]->d_done = false;
}

void
undo_udone (topol_node this)
{
	this->u_done = false;
	if (this->left->internal) undo_udone (this->left);
	if (this->right->internal) undo_udone (this->right);
}
