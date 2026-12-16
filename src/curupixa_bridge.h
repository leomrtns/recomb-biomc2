/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Map the legacy leaf-anchored sampler topology to Curupixa's canonical tree. */
#ifndef BIOMC2_CURUPIXA_BRIDGE_H
#define BIOMC2_CURUPIXA_BRIDGE_H
#include "topology.h"
#include <curupixa/tree.h>
#include <curupixa/tree_edit.h>
/* Own only ID maps and adjacency scratch; the canonical tree owns its nodes. */
typedef struct biomc2_tree_bridge_struct {
  crpx_tree *tree;
  crpx_node_id *nodes;
  crpx_tree_links *links;
  int *legacy;
  size_t count;
} biomc2_tree_bridge;
biomc2_tree_bridge *biomc2_tree_bridge_new (topology source);
void biomc2_tree_bridge_free (biomc2_tree_bridge *bridge);
void biomc2_tree_bridge_stage (biomc2_tree_bridge *bridge, topology source, crpx_tree_edit *edit);
void biomc2_tree_bridge_export (biomc2_tree_bridge *bridge, topology target);
#endif
