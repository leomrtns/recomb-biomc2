/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Typed sampler inputs shared by the CLI, control readers and both chains. */
#ifndef BIOMC2_SAMPLER_CONFIG_H
#define BIOMC2_SAMPLER_CONFIG_H

#include "topology.h"

typedef enum { BIOMC2_CONFIG_RUN, BIOMC2_CONFIG_PRINT, BIOMC2_CONFIG_HELP, BIOMC2_CONFIG_VERSION } biomc2_config_action;

typedef struct {
  biomc2_config_action action;
  char *tree_path, *sequence_path;
  tree_metric metric;
  int max_distance, n_segments, ngen, nsamples, warmup, burnin;
  bool prior, has_seed;
  uint64_t seed;
  double hp_rate, hp_kappa;
  double hp_lambda_alpha, hp_lambda_beta, hp_penalty_alpha, hp_penalty_beta;
  double update_rate, update_kappa, update_lambda, update_penalty;
  int ratio_spr, ratio_topol_update;
  double beta_final, kT_heat, kT_cycles, kT_mini;
  int swap_interval, n_cycles, n_mini;
} biomc2_config;

/* Load defaults, then the optional input file, then explicit command options. */
biomc2_config *biomc2_config_load (int argc, char **argv);
void biomc2_config_free (biomc2_config *config);
void biomc2_config_print (const biomc2_config *config);
void biomc2_config_help (const char *program);

#endif
