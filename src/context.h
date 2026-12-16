/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms. */
/*! \file context.h
 * \brief Recoverable, independently seeded entry points for the biomc2 workflows.
 *
 * See docs/api.md for ownership, concurrency and diagnostic contracts.
 */
#ifndef BIOMC2_CONTEXT_H
#define BIOMC2_CONTEXT_H

#include <curupixa/global/global_variable.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct biomc2_context biomc2_context;
typedef enum {
  BIOMC2_SAMPLER,
  BIOMC2_SUMMARY,
  BIOMC2_SPRDIST,
  BIOMC2_DISTANCE
} biomc2_command;

/*! A synchronous diagnostic receiver. Severity uses CRPX_LOGLEVEL_* constants.
 * Message storage lasts until return. Receivers must return normally, and may
 * invoke a different context. stdout tables are delivered at INFO level.
 */
typedef void (*biomc2_log_callback) (void *user_data, unsigned int severity, const char *message);

/*! Create a context. Nonzero seeds are reproducible, zero requests OS entropy.
 * Returns NULL on allocation or runtime initialisation failure.
 */
biomc2_context *biomc2_context_new (uint64_t seed);
/*! Release an idle context. The caller must join its workers before freeing it. */
void biomc2_context_free (biomc2_context *context);
/*! Configure an idle context's additional diagnostic receiver. */
void biomc2_context_set_logger (biomc2_context *context, biomc2_log_callback callback, void *user_data);
/*! Borrow the retained Curupixa runtime for logger configuration. */
crpx_global_t biomc2_context_runtime (biomc2_context *context);

/*! Run one CLI workflow without terminating the host process.
 * argc/argv follow the CLI convention, including argv[0]. Relative input and
 * output paths resolve against directory (NULL means the current directory).
 * Each call restarts the context's seeded stream. Independent contexts may run
 * concurrently with separate output directories. Concurrent or nested use of
 * the same context returns INVALID_ARGUMENT. All call-owned memory and streams
 * are released on failure. Completed output files remain available to callers.
 * Sampler arguments support legacy controls, YAML, and explicit CLI overrides.
 * A sampler --seed override affects this call. Explicit zero is reproducible.
 */
crpx_status biomc2_execute (biomc2_context *context, biomc2_command command,
                            int argc, char *const argv[], const char *directory);

#ifdef __cplusplus
}
#endif
#endif
