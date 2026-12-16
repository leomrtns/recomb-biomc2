/* Copyright (C) 2009 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Assignment and splitset workspaces for tree distances.
 */
/*
 * This file is part of guenomu, a hierarchical Bayesian procedure to estimate the distribution of species trees based
 * on multi-gene families data.
 */

/*! \file topology_splitset.h
 *  \brief Functions that use only the split bipartitions of topologies -- treating them as unrooted usually.
 *
 *  Use a "splitset" structure that copies the bipartition information of all nodes (so that original trees are
 *  untouched) and then modifies this splitset -- which is in fact composed of two vectors of bipartitions like in the
 *  recombination program biomc2.
 */

#ifndef _biomcmc_topology_splitset_h_
#define _biomcmc_topology_splitset_h_

#include "bipartition.h"
#include <curupixa/assignment.h>

typedef struct hungarian_struct* hungarian;
struct hungarian_struct
{
  int size; /* Maximum matrix dimension. */
  double *cost; /* Costs packed using the active dimension as the row stride. */
  size_t *col_mate; /* Column matched to each active row. */
  crpx_assignment_workspace *workspace;
};



typedef struct splitset_struct* splitset;

struct splitset_struct
{
  int size, spr, spr_extra;
  int n_g, n_s, n_agree, n_disagree;
  bipartition *g_split, *s_split, *agree, *disagree;
  int *leaf_idx, *leaf_recomb; /* original taxon -> active bit, and optional prune record */
  int cutoff;
  bipartition prune;
  hungarian h; /* Assignment workspace for disagreement splits. */
};

hungarian new_hungarian (int size);
void del_hungarian (hungarian p);
double hungarian_solve (hungarian p, int this_size);


splitset new_splitset_dSPR (int nleaves);
void del_splitset (splitset split);
int compare_splitset_bipartition_increasing (const void *a, const void *b);
int dSPR_topology_lowlevel (splitset split);
/*! \brief Remove identical splits and keep copies in the agreement workspace. */
void split_create_agreement_list (splitset split);
#endif
