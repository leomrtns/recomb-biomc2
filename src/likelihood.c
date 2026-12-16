/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: GPL-2.0-or-later
 * HKY pruning likelihoods and proposal caches with invocation-local traversal scratch. */
/* Copyright (C) 2006  Leonardo de Oliveira Martins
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

/*! \file likelihood.c 
 *  \brief likelihod calculation functions
 */

#include "likelihood.h"

/* Rescale by an exact power of two before a large clade underflows. Moving
 * the fifth value with the four states also preserves scales on cache swaps. */
/*! \brief Combine two child messages under the four-state HKY transition matrix.
 * Each site uses four state likelihoods and one log scale. Power-of-two rescaling
 * preserves Felsenstein's pruning product while preventing numerical underflow.
 * Inputs and outputs belong to the caller's phylogeny, and may be used by only
 * one calculation at a time. Time is O(nchar), with constant extra storage.
 * Reference: Felsenstein (1981), J. Mol. Evol. 17, 368-376,
 * doi:10.1007/BF01734359. */
static void
combine_partials (phylogeny p, site_partial *out, site_partial *a, site_partial *b)
{
  for (int i=0; i < p->nchar; i++) {
    double largest = 0.;
    for (int x=0; x < 4; x++) {
      /* Four DNA states: spelling out the dot products avoids the inner loop. */
      const double *q = p->Q[x];
      double l = q[0]*a[i][0] + q[1]*a[i][1] + q[2]*a[i][2] + q[3]*a[i][3];
      double r = q[0]*b[i][0] + q[1]*b[i][1] + q[2]*b[i][2] + q[3]*b[i][3];
      out[i][x] = l * r;
      if (out[i][x] > largest) largest = out[i][x];
    }
    out[i][4] = a[i][4] + b[i][4];
    if (largest < 0x1p-256 && largest > 0.) {
      for (int x=0; x < 4; x++) out[i][x] *= 0x1p256;
      out[i][4] -= 256. * 0.69314718055994530942;
    }
  }
}

/*! \brief Contract upper and lower pruning messages across one HKY edge.
 * Returns the logarithm of the equilibrium-weighted edge likelihood, including
 * both stored log scales. The four DNA states give constant time and storage.
 * Reference: Felsenstein (1981), doi:10.1007/BF01734359. */
static double
log_site_likelihood (phylogeny p, const double *upper, const double *lower)
{
  double likelihood = 0.;
  for (int i=0; i < 4; i++) {
    const double *q = p->Q[i];
    likelihood += p->pi[i] * upper[i] *
      (q[0]*lower[0] + q[1]*lower[1] + q[2]*lower[2] + q[3]*lower[3]);
  }
  return log (likelihood) + upper[4] + lower[4];
}

/* local function prototypes */
void          update_likelihood (phylogeny *p, topol_node this, topology t);
void update_accepted_likelihood (phylogeny *p, topol_node this, topol_node upnode, topology t);
void          update_likelihood_moved_branches (phylogeny *p, topol_node this, topology t);
void update_accepted_likelihood_moved_branches (phylogeny *p, topol_node this, topol_node upnode, topology t);
void          update_likelihood_proposal (phylogeny p, topol_node this);
void update_accepted_likelihood_proposal (phylogeny p, topol_node this, topol_node upnode);
void mark_d_done (phylogeny *p, topol_node this, topology t);
void mark_d_done_moved_branches (phylogeny *p, topol_node this, topology t);


void
update_Q_eigenvalues (phylogeny p, double kappa)
{
  double k = ( kappa * ((p->pi[0]*p->pi[2]) + (p->pi[1]*p->pi[3])) + (p->pi[4]*p->pi[5]) );
//  k = (2. * k)/(2. + kappa);
  k *= 2.;
	p->psi[0] = 0.;
	p->psi[1] = 1./k;
	p->psi[2] = ((kappa * p->pi[5]) + p->pi[4])/k;
	p->psi[3] = ((kappa * p->pi[4]) + p->pi[5])/k;
}

/*! \brief  HKY model integrated over branch length 
 *
 *  Calculates \f$ Prob(j/i,\lambda) \f$ where \f$ i,j\in {A,C,G,T}\f$ and branch length 
 *  is assumed to have exponential distribution with mean \f${\lambda}\f$, leading
 *  to
 *  \f[ Prob(j/i,\lambda)=\int Prob(j/i,t)p(t/\lambda)\, \mathrm{d}t \f]
 *  Assuming 
 *  \f[ p(t/\lambda)\mathrm{d}t=\frac1{\lambda} e^{-\frac{t}{\lambda}}\mathrm{d}t \f]
 *  and the HKY model \f$ Prob(j/i)\f$ reduces to
 *  \f[ Prob(j/i,\lambda)=\sum_{i=1}^4\frac{Z_i Z_i^{-1}}{1 + \psi_i \lambda} \f]
 *  where \f$Z_i \f$ is the matrix of eigenvectors and \f$\psi_i \f$ are the
 *  eigenvalues for the HKY model.
 */
void
update_Q_matrix (phylogeny p, double lambda)
{
	int i,j,k;
	for (i=0; i < 4; i++) {
		for (j=0; j < 4;j++) {
			p->Q[j][i] = 0.;
			for (k=0; k < 4; k++) p->Q[j][i] += (p->z1[k][i] * p->z2[k][j])/(1. + (p->psi[k] * lambda));

		}
	}
}

/*! \brief ln(likelihood) at a node
 *
 *  Calculates \f$ l=log(L)\f$ at a given branch, since every non-root node
 *  has a branch associated with it. \f$ L=\prod_{i=1}^{nsites}L^i\f$ where 
 *  \f[ 
 *  L^i=\sum_{s_1}\sum_{s_2}\pi(s_1)L^i_{up}(s_1)P(s_2/s_1,t)L^i_{down}(s2)
 *  \f]
 *  \return (double) \f$l=\sum_ilog(L^i)\f$
 */

/*! \brief Evaluate every segment covered by a proposed topology.
 * The postorder pruning pass fills proposal buffers, then contracts at the
 * ingroup edge and sums site-pattern weights. It mutates proposal fields only.
 * Traversal pointers and site counters have invocation lifetime, allowing
 * simultaneous calculations on independent phylogenies. Complexity is
 * O(nodes * site patterns * segments).
 * Reference: de Oliveira Martins et al. (2008), doi:10.1371/journal.pone.0002651. */
void
ln_likelihood (phylogeny *p, topology t)
{
  int i, site;
  site_partial *up, *down;
	t->likelihood_proposal = 0.;

  update_likelihood (p, t->root->left, t);

	for (i=t->first_segment; i <= t->last_segment; i++) {
    up   = p[i]->l[0]->u_current->lk;
    down = p[i]->l[t->root->left->id]->d_current->next->lk;

		p[i]->likelihood_proposal = 0.;
		for (site = 0; site < p[i]->nchar; site++) {
			p[i]->likelihood_proposal	+= ( p[i]->site_weight[site] * log_site_likelihood (p[i], up[site], down[site]) );
		}
		t->likelihood_proposal += p[i]->likelihood_proposal;
	}
}

/*! \brief Fill downward proposal messages in postorder for covered segments.
 * Recursion visits each internal node once and combines its two child messages.
 * Child pointers are automatic locals so independent recursive traversals share
 * no scratch state. Time is O(subtree nodes * site patterns * segments). */
void
update_likelihood (phylogeny *p, topol_node this, topology t)
{
	int i;
  site_partial *left, *right;
	if (this->left->internal)  update_likelihood (p, this->left, t);
	if (this->right->internal) update_likelihood (p, this->right, t);

	for (i=t->first_segment; i <= t->last_segment; i++) {
    left = p[i]->l[this->left->id]->d_current->next->lk;
    right = p[i]->l[this->right->id]->d_current->next->lk;

    combine_partials (p[i], p[i]->l[this->id]->d_current->next->lk, left, right);
  }
}

void 
accept_likelihood (phylogeny *p, topology t)
{
	int i;

  for (i=t->first_segment; i <= t->last_segment; i++) {
    p[i]->likelihood_current = p[i]->likelihood_proposal;
  }
  t->likelihood_current = t->likelihood_proposal;

  mark_d_done (p, t->root->left, t);

	if (t->root->left->left->internal) 
		update_accepted_likelihood (p, t->root->left->left, t->root, t);
	if (t->root->left->right->internal) 
		update_accepted_likelihood (p, t->root->left->right, t->root, t);
}	

/*! \brief Refresh upward messages after a complete topology likelihood commit.
 * Each child's message combines its parent's upward message and its sister's
 * committed downward message. Preorder propagation updates caller-owned cache
 * buffers in O(subtree nodes * site patterns * segments) time. */
void
update_accepted_likelihood (phylogeny *p, topol_node this, topol_node upnode, topology t)
{
	int i;
  site_partial *up, *sister;

	for (i=t->first_segment; i <= t->last_segment; i++) {
		
		up     = p[i]->l[upnode->id]->u_current->lk;
		sister = p[i]->l[this->sister->id]->d_current->lk;

		combine_partials (p[i], p[i]->l[this->id]->u_current->lk, up, sister);

	}

  if (this->left->internal)  update_accepted_likelihood (p, this->left, this, t);
  if (this->right->internal) update_accepted_likelihood (p, this->right, this, t);
}

/*! \brief Evaluate a topology proposal using unaffected cached subtrees.
 * The u_done/d_done flags identify the smallest dirty region. Recompute its
 * downward messages, contract across its upper edge and sum covered segments.
 * Clean caches retain their accepted values. The worst-case complexity equals
 * full pruning, while a local SPR or NNI can visit fewer nodes. */
void
ln_likelihood_moved_branches (phylogeny *p, topology t)
{
	int i, site;
  site_partial *up, *down;
	topol_node ingroup = t->root->left;
	t->likelihood_proposal = 0.;


	while ((ingroup->internal) && (ingroup->u_done)) {
		if (!ingroup->left->d_done) ingroup = ingroup->left;
		else  ingroup = ingroup->right;
	}
	if (ingroup != t->root->left) ingroup = ingroup->up;


  if (!(ingroup->d_done))
    update_likelihood_moved_branches (p, ingroup, t);
	else {
		for (i=t->first_segment; i <= t->last_segment; i++) {
			p[i]->likelihood_proposal = p[i]->likelihood_current;
			t->likelihood_proposal += p[i]->likelihood_proposal;
		}
		return;
	}


	for (i=t->first_segment; i <= t->last_segment; i++) {
		if (ingroup == t->root->left) 
			up = p[i]->l[0]->u_current->lk;
		else 
			up = p[i]->l[ingroup->id]->u_current->lk;

    if (ingroup->d_done)
      down = p[i]->l[ingroup->id]->d_current->lk;
    else
      down = p[i]->l[ingroup->id]->d_current->next->lk;

		p[i]->likelihood_proposal = 0.;
		for (site = 0; site < p[i]->nchar; site++) {
			p[i]->likelihood_proposal	+= ( p[i]->site_weight[site] * log_site_likelihood (p[i], up[site], down[site]) );
		}
		t->likelihood_proposal += p[i]->likelihood_proposal;
	}
}

/*! \brief Recompute downward proposal messages only across dirty branches.
 * A child marked d_done contributes its committed message, otherwise its next
 * cache slot supplies the proposal. Recursion and message selectors are local
 * to this call. Worst-case time is O(subtree nodes * site patterns * segments). */
void
update_likelihood_moved_branches (phylogeny *p, topol_node this, topology t)
{
	int i;
  site_partial *left, *right;
	if ((this->left->internal) && (!(this->left->d_done))) {
		update_likelihood_moved_branches (p, this->left, t);
	}
	if ((this->right->internal) && (!(this->right->d_done))) {
		update_likelihood_moved_branches (p, this->right, t);
	}

	for (i=t->first_segment; i <= t->last_segment; i++) {
	
    if (this->left->d_done) 
      left = p[i]->l[this->left->id]->d_current->lk;
    else 
      left = p[i]->l[this->left->id]->d_current->next->lk;
    if (this->right->d_done) 
      right = p[i]->l[this->right->id]->d_current->lk;
    else 
      right = p[i]->l[this->right->id]->d_current->next->lk;


		combine_partials (p[i], p[i]->l[this->id]->d_current->next->lk, left, right);

	}
}

void 
accept_likelihood_moved_branches (phylogeny *p, topology t)
{
	int i;
	topol_node ingroup = t->root->left;
//	bool debg = false;
//	int ud[t->nnodes], dd[t->nnodes];

	for (i=t->first_segment; i <= t->last_segment; i++) {
		p[i]->likelihood_current = p[i]->likelihood_proposal;
	}
	t->likelihood_current = t->likelihood_proposal;
		
/*	for (i=t->nleaves; (i < t->nnodes); i++) { 
		ud[i] = (int) (t->nodelist[i]->u_done); 
		dd[i] = (int) (t->nodelist[i]->d_done); } */


	while ((ingroup->internal) && (ingroup->u_done)) {
		if (!ingroup->left->d_done) ingroup = ingroup->left;
		else  ingroup = ingroup->right;
	}
	if (ingroup != t->root->left) ingroup = ingroup->up;


	if (!(ingroup->d_done)) {
		if (ingroup->internal) mark_d_done_moved_branches (p, ingroup, t);
		if (ingroup != t->root->left) {
			update_likelihood_moved_branches (p, t->root->left, t);
      mark_d_done_moved_branches (p, t->root->left, t);
		}
	}

	t->root->left->u_done = true;
	if (t->root->left->left->internal) 
		update_accepted_likelihood_moved_branches (p, t->root->left->left, t->root, t);
	if (t->root->left->right->internal) 
		update_accepted_likelihood_moved_branches (p, t->root->left->right, t->root, t);
/*
	for (i=t->nleaves; (!debg) && (i < t->nnodes); i++) if (!t->nodelist[i]->d_done) { debg = true; }
	if (debg) {
		for (i=t->nleaves; (i < t->nnodes); i++) {
			printf ("{%d%d|%d%d| %d %d} ", ud[i], (int)(t->nodelist[i]->u_done), 
							dd[i], (int)(t->nodelist[i]->d_done), t->nodelist[i]->id, t->nodelist[i]->up->id);
		}
		printf ("\n[[%d %d %d]] ", t->root->left->left->id, t->root->left->id, t->root->left->right->id);
	}
 */
}	

/*! \brief Advance dirty upward cache slots after accepting a topology proposal.
 * Combine the parent's current upper message with the sister's current lower
 * message, mark this node clean, then propagate into internal descendants.
 * The procedure mutates only the supplied topology and phylogeny caches. */
void
update_accepted_likelihood_moved_branches (phylogeny *p, topol_node this, topol_node upnode, topology t)
{
	int i;
  site_partial *up, *sister;

	for (i=t->first_segment; i <= t->last_segment; i++) {
    p[i]->l[this->id]->u_current = p[i]->l[this->id]->u_current->next;

		up     = p[i]->l[upnode->id]->u_current->lk;
		sister = p[i]->l[this->sister->id]->d_current->lk;

		combine_partials (p[i], p[i]->l[this->id]->u_current->lk, up, sister);

	}

	this->u_done = true;
	if (this->left->internal)  update_accepted_likelihood_moved_branches (p, this->left, this, t);
	if (this->right->internal) update_accepted_likelihood_moved_branches (p, this->right, this, t);
}

/*! \brief Evaluate a rate or kappa proposal for one segment.
 * Rebuild downward messages under the proposed transition matrix while leaving
 * accepted cache slots intact, then contract the root edge with site weights.
 * Traversal scratch is invocation-local. Time is O(nodes * site patterns). */
void
ln_likelihood_proposal (phylogeny p, topology t)
{
  int site;
  site_partial *up, *down;
	p->likelihood_proposal = 0.;

	update_likelihood_proposal (p, t->root->left);

	up   = p->l[0]->u_accepted->lk;
	down = p->l[t->root->left->id]->d_accepted->next->lk;

	for (site = 0; site < p->nchar; site++) {
		p->likelihood_proposal += p->site_weight[site] * log_site_likelihood (p, up[site], down[site]);
	}
}

/*! \brief Fill the next accepted-cache slot for a segment parameter proposal.
 * Postorder recursion combines children using the proposed HKY transition
 * matrix. Scratch pointers are local. Time is O(subtree nodes * site patterns). */
void
update_likelihood_proposal (phylogeny p, topol_node this)
{
  site_partial *left, *right;
	if (this->left->internal)  update_likelihood_proposal (p, this->left);
	if (this->right->internal) update_likelihood_proposal (p, this->right);
	
	left  = p->l[this->left->id]->d_accepted->next->lk;
	right = p->l[this->right->id]->d_accepted->next->lk;
	
	combine_partials (p, p->l[this->id]->d_accepted->next->lk, left, right);
}

void 
accept_likelihood_proposal (phylogeny p, topology t)
{
	int i;
	p->likelihood_accepted = p->likelihood_current = p->likelihood_proposal;
	for (i=p->ntax; i < p->nnodes; i++)
		p->l[i]->d_accepted = p->l[i]->d_accepted->next;

	if (t->root->left->left->internal) 
		update_accepted_likelihood_proposal (p, t->root->left->left, t->root);
	if (t->root->left->right->internal) 
		update_accepted_likelihood_proposal (p, t->root->left->right, t->root);
}	


/*! \brief Propagate upward messages after accepting segment parameters.
 * Each preorder step combines an accepted parent message and sister message,
 * using caller-owned buffers and invocation-local selectors.
 * Time is O(subtree nodes * site patterns). */
void
update_accepted_likelihood_proposal (phylogeny p, topol_node this, topol_node upnode)
{
  site_partial *up, *sister;
	up     = p->l[upnode->id]->u_accepted->lk;
	sister = p->l[this->sister->id]->d_accepted->lk;
	
	combine_partials (p, p->l[this->id]->u_accepted->lk, up, sister);
	
	if (this->left->internal)  update_accepted_likelihood_proposal (p, this->left, this);
	if (this->right->internal) update_accepted_likelihood_proposal (p, this->right, this);
}

void
mark_d_done (phylogeny *p, topol_node this, topology t)
{
	int i;
	if (this->left->internal)  mark_d_done (p, this->left, t);
	if (this->right->internal) mark_d_done (p, this->right, t);

	for (i=t->first_segment; i <= t->last_segment; i++) {
    p[i]->l[this->id]->d_current = p[i]->l[this->id]->d_current->next;
	}
}

void
mark_d_done_moved_branches (phylogeny *p, topol_node this, topology t)
{
	int i;
  if ((this->left->internal) && !(this->left->d_done)) {
    mark_d_done_moved_branches (p, this->left, t);
  }
  if ((this->right->internal) && !(this->right->d_done)) {
    mark_d_done_moved_branches (p, this->right, t);
  }

  for (i=t->first_segment; i <= t->last_segment; i++) {
    p[i]->l[this->id]->d_current = p[i]->l[this->id]->d_current->next;
  }

  this->d_done = true;
}
