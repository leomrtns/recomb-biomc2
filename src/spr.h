/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Interfaces for reversible unrooted SPR and NNI proposal operations. */

/*! \file spr.h 
 *  \brief Header file for spr.c  
 */

#ifndef _biomc2_spr_h
#define _biomc2_spr_h

#include "topology.h"


/* Global function prototypes */

/*! \brief Apply a series of SPR operations avoiding previously visited topologies with same euler tour
 * composition. */
bool spr_apply_multiple_moves_eulertour (topology p, int n_moves);

/*! \brief Apply a series of SPR operations avoiding previously used rune or regraft
 * branches. */
bool spr_apply_multiple_moves (topology p, int n_moves);

/*! \brief Apply SPR operation restricted to internal nodes (unused). */
void spr_apply_random_move_internal (topology p, bool done);

/*! \brief Apply one Subtree Prune-Regraft (SPR) operation. */
void spr_apply_random_move_spr (topology p, bool done);

/*! \brief Apply one Nearest-Neighbour Interchange (NNI) operation. */
void spr_apply_random_move_nni (topology p, bool done);

/*! \brief Apply one branch swapping operation at predetermined branches (when
 * reverting an SPR, for instance). */
void spr_apply_move_at_nodes (topology p, topol_node prune, topol_node regraft, bool not_phylo);

#endif
