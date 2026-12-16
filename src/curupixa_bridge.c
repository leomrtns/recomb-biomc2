/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Preserve stable sampler IDs while using Curupixa tree edits and likelihoods. */
#include "curupixa_bridge.h"
/* Resource registration handles a checked failure during construction. */
static void free_bridge_tree (void *tree) { crpx_tree_free (tree); }
static void free_bridge_owner (void *bridge) { biomc2_tree_bridge_free (bridge); }
static void bridge_status (crpx_status status)
{
  if (status != CRPX_OK) biomc2_raise (status, "Curupixa tree adapter: %s", crpx_status_string (status));
}
/* The observed outgroup is a leaf of a three-child internal root. Exactly
 * 2n-3 edges are integrated. Labels identify taxa independently of quoting. */
static void
bridge_add_subtree (biomc2_tree_bridge *bridge, topol_node node, crpx_node_id parent)
{
  crpx_node_id id;
  bridge_status (crpx_tree_add_node (bridge->tree, parent, &id));
  bridge->nodes[node->id] = id;
  bridge->legacy[id] = node->id;
  if (node->internal) {
    bridge_add_subtree (bridge, node->left, id);
    bridge_add_subtree (bridge, node->right, id);
  } else {
    char label[32];
    snprintf (label, sizeof label, "%d", node->id);
    bridge_status (crpx_tree_set_label (bridge->tree, id, label));
  }
}
biomc2_tree_bridge *
biomc2_tree_bridge_new (topology source)
{
  biomc2_tree_bridge *bridge = biomc2_malloc (sizeof *bridge);
  bridge->count = (size_t)source->nnodes;
  bridge->nodes = biomc2_malloc (bridge->count * sizeof *bridge->nodes);
  bridge->legacy = biomc2_malloc (bridge->count * sizeof *bridge->legacy);
  bridge->links = biomc2_malloc (bridge->count * sizeof *bridge->links);
  bridge_status (crpx_tree_new (&bridge->tree));
  biomc2_track_resource (bridge->tree, free_bridge_tree);
  topol_node ingroup = source->root->left;
  crpx_node_id root;
  bridge_status (crpx_tree_add_node (bridge->tree, CRPX_NODE_NONE, &root));
  bridge->nodes[ingroup->id] = root;
  bridge->legacy[root] = ingroup->id;
  bridge_add_subtree (bridge, source->root, root);
  bridge_add_subtree (bridge, ingroup->left, root);
  bridge_add_subtree (bridge, ingroup->right, root);
  /* The recovery ledger has unordered buckets. Transfer components to one
   * owner so its destructor cannot observe an already-freed dependency. */
  biomc2_forget_resource (bridge->tree);
  biomc2_forget_resource (bridge->nodes);
  biomc2_forget_resource (bridge->legacy);
  biomc2_forget_resource (bridge->links);
  biomc2_forget_resource (bridge);
  biomc2_track_resource (bridge, free_bridge_owner);
  return bridge;
}
void
biomc2_tree_bridge_free (biomc2_tree_bridge *bridge)
{
  if (!bridge) return;
  biomc2_forget_resource (bridge);
  crpx_tree_free (bridge->tree);
  free (bridge->nodes); free (bridge->legacy);
  free (bridge->links);
  free (bridge);
}
/* Assemble ordered adjacency by canonical ID. Whole-topology validation in
 * the edit API precedes any changes to the tree or undo journal. */
void
biomc2_tree_bridge_stage (biomc2_tree_bridge *bridge, topology source, crpx_tree_edit *edit)
{
  topol_node ingroup = source->root->left;
  crpx_node_id root = bridge->nodes[ingroup->id];
  for (int i = 0; i < source->nnodes; ++i) {
    topol_node node = source->nodelist[i];
    crpx_node_id id = bridge->nodes[i];
    bridge->links[id].parent = i == ingroup->id ? CRPX_NODE_NONE :
      i == 0 ? root : bridge->nodes[node->up->id];
    bridge->links[id].first_child = node->internal ? bridge->nodes[node->left->id] : CRPX_NODE_NONE;
    bridge->links[id].next_sibling = CRPX_NODE_NONE;
  }
  for (int i = source->nleaves; i < source->nnodes; ++i) {
    topol_node node = source->nodelist[i];
    bridge->links[bridge->nodes[node->left->id]].next_sibling = bridge->nodes[node->right->id];
  }
  bridge->links[root].first_child = bridge->nodes[0];
  bridge->links[bridge->nodes[0]].next_sibling = bridge->nodes[ingroup->left->id];
  bridge->links[bridge->nodes[ingroup->left->id]].next_sibling = bridge->nodes[ingroup->right->id];
  bridge_status (crpx_tree_edit_rewire (edit, bridge->links, bridge->count, root));
}
/* Orient a canonical unrooted tree away from taxon zero, retaining sampler
 * node identities. The integrated model carries no individual edge lengths. */
static void
bridge_export_subtree (biomc2_tree_bridge *bridge, topology target, crpx_node_id id, crpx_node_id previous)
{
  topol_node node = target->nodelist[bridge->legacy[id]];
  crpx_node_id neighbours[3];
  size_t count = 0;
  crpx_node_id parent = crpx_tree_parent (bridge->tree, id);
  if (parent != CRPX_NODE_NONE && parent != previous) neighbours[count++] = parent;
  for (crpx_node_id c = crpx_tree_first_child (bridge->tree, id); c != CRPX_NODE_NONE;
       c = crpx_tree_next_sibling (bridge->tree, c)) if (c != previous) {
    if (count == 3) biomc2_error ("nonbinary canonical tree in sampler adapter");
    neighbours[count++] = c;
  }
  node->up = target->nodelist[bridge->legacy[previous]];
  if (!node->internal) {
    if (count) biomc2_error ("taxon has descendants in sampler tree adapter");
    node->left = node->right = NULL;
    return;
  }
  if (count != 2) biomc2_error ("nonbinary unrooted internal in sampler adapter");
  node->left = target->nodelist[bridge->legacy[neighbours[0]]];
  node->right = target->nodelist[bridge->legacy[neighbours[1]]];
  bridge_export_subtree (bridge, target, neighbours[0], id);
  bridge_export_subtree (bridge, target, neighbours[1], id);
}
void
biomc2_tree_bridge_export (biomc2_tree_bridge *bridge, topology target)
{
  crpx_node_id outgroup = bridge->nodes[0];
  crpx_node_id ingroup = crpx_tree_parent (bridge->tree, outgroup);
  if (ingroup == CRPX_NODE_NONE) biomc2_error ("canonical sampler tree lost its outgroup");
  target->root = target->nodelist[0];
  target->root->left = target->nodelist[bridge->legacy[ingroup]];
  target->root->up = target->root->right = NULL;
  bridge_export_subtree (bridge, target, ingroup, outgroup);
  update_topology_sisters (target);
}
