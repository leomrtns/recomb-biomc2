/* Copyright (C) 2009, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Adapt the Curupixa assignment workspace to approximate SPR pruning. */

#include "topology_splitset.h"

static void
free_assignment_workspace (void *workspace)
{
  crpx_assignment_workspace_free (workspace);
}

hungarian
new_hungarian (int size)
{
  if (size < 1) biomc2_raise (CRPX_ERROR_INVALID_ARGUMENT, "invalid tree-split assignment capacity");
  size_t capacity = (size_t)size;
  if (capacity > SIZE_MAX / sizeof (double) / capacity || capacity > SIZE_MAX / sizeof (size_t))
    biomc2_raise (CRPX_ERROR_OVERFLOW, "tree-split assignment matrix is too large");
  hungarian assignment = biomc2_malloc (sizeof *assignment);
  assignment->size = size;
  assignment->cost = biomc2_malloc (capacity * capacity * sizeof (*assignment->cost));
  assignment->col_mate = biomc2_malloc (capacity * sizeof (*assignment->col_mate));
  crpx_status status = crpx_assignment_workspace_new (capacity, capacity, &assignment->workspace);
  if (status != CRPX_OK)
    biomc2_raise (status, "could not allocate tree-split assignment workspace: %s", crpx_status_string (status));
  biomc2_track_resource (assignment->workspace, free_assignment_workspace);
  return assignment;
}

void
del_hungarian (hungarian assignment)
{
  if (!assignment) return;
  biomc2_forget_resource (assignment->workspace);
  crpx_assignment_workspace_free (assignment->workspace);
  free (assignment->col_mate);
  free (assignment->cost);
  free (assignment);
}

/* The active square matrix uses its own dimension as the row stride. Curupixa
 * owns scratch for the maximum capacity and leaves the input costs intact. */
double
hungarian_solve (hungarian assignment, int size)
{
  if (size < 0 || size > assignment->size)
    biomc2_raise (CRPX_ERROR_OUT_OF_RANGE, "tree-split assignment exceeds its workspace capacity");
  size_t dimension = (size_t)size;
  double total;
  crpx_status status = crpx_assignment_jv_with_workspace (assignment->workspace, assignment->cost, dimension,
                                                         dimension, assignment->col_mate, &total);
  if (status != CRPX_OK)
    biomc2_raise (status, "tree-split assignment failed: %s", crpx_status_string (status));
  return total;
}
