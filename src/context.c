/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms. */
/*! \file context.c
 * \brief Scoped recovery, resource ownership and diagnostic delivery for C callers.
 *
 * The historical numerical routines raise nonreturning errors. A setjmp boundary
 * confines recovery to each execution, while a hash-indexed resource ledger frees
 * partially built objects. It does not unwind the caller's stack. Independent
 * contexts use thread-local bindings and never change the process directory.
 */
#include "biomc2.h"
#include "context.h"
#include "biomc2_rng.h"
#include <setjmp.h>
#include <stdatomic.h>

/* This translation unit implements the wrappers themselves. */
#undef free
#undef fclose
#undef fflush
#undef printf
#undef fprintf

#define RESOURCE_BUCKETS 4096

typedef struct resource {
  void *pointer;
  void (*destroy)(void *);
  struct resource *next;
} resource;

struct biomc2_context {
  crpx_global_t runtime;
  uint64_t seed;
  atomic_bool busy;
  biomc2_log_callback callback;
  void *user_data;
  const char *directory;
  jmp_buf recovery;
  crpx_status status;
  resource *resources[RESOURCE_BUCKETS];
};

static _Thread_local biomc2_context *active_context;

int biomc2_sampler_main (int argc, char **argv);
int biomc2_summary_main (int argc, char **argv);
int biomc2_sprdist_main (int argc, char **argv);
int biomc2_distance_main (int argc, char **argv);

/*! Mix aligned addresses into bounded buckets. Resource removal is expected
 * constant time, including likelihood calculations with many live arrays. */
static size_t
resource_bucket (uintptr_t address)
{
  return ((address >> 4) ^ (address >> 16)) % RESOURCE_BUCKETS;
}

/*! Detach a ledger record by numeric address, also safe after realloc moves it. */
static resource *
detach_resource (uintptr_t address)
{
  if (!active_context) return NULL;
  resource **entry = &active_context->resources[resource_bucket (address)];
  while (*entry && (uintptr_t)(*entry)->pointer != address) entry = &(*entry)->next;
  resource *found = *entry;
  if (found) *entry = found->next;
  return found;
}

/*! Attach an existing ownership record without allocating during recovery. */
static void
attach_resource (resource *entry)
{
  size_t bucket = resource_bucket ((uintptr_t)entry->pointer);
  entry->next = active_context->resources[bucket];
  active_context->resources[bucket] = entry;
}

void
biomc2_track_resource (void *pointer, void (*destroy)(void *))
{
  if (!active_context || !pointer) return;
  resource *entry = malloc (sizeof *entry);
  if (!entry) {
    destroy (pointer);
    active_context->status = CRPX_ERROR_ALLOCATION;
    biomc2_error ("cannot allocate resource ownership record");
  }
  entry->pointer = pointer;
  entry->destroy = destroy;
  attach_resource (entry);
}

void
biomc2_forget_resource (void *pointer)
{
  free (detach_resource ((uintptr_t)pointer));
}

void
biomc2_free (void *pointer)
{
  biomc2_forget_resource (pointer);
  free (pointer);
}

/*! Release every remaining call-owned object after successful or failed work.
 * Each entry owns an independent allocation or a complete dependency group,
 * so no borrowed-object dependency crosses ledger entries. */
static void
release_resources (biomc2_context *context)
{
  for (size_t bucket = 0; bucket < RESOURCE_BUCKETS; bucket++) {
    resource *entry = context->resources[bucket];
    context->resources[bucket] = NULL;
    while (entry) {
      resource *next = entry->next;
      entry->destroy (entry->pointer);
      free (entry);
      entry = next;
    }
  }
}

/*! Deliver the complete diagnostic to Curupixa and an optional host receiver.
 * A receiver can synchronously enter another context, restoring this binding. */
static void
deliver_message (unsigned int level, const char *message)
{
  biomc2_context *context = active_context;
  if (!context) {
    fputs (message, level < CRPX_LOGLEVEL_INFO ? stderr : stdout);
    return;
  }
  crpx_logger_message ((uint8_t)level, __FILE__, __LINE__, context->runtime, "%s", message);
  if (context->callback) context->callback (context->user_data, level, message);
}

/*! Format messages with their actual length. A small stack buffer also permits
 * reporting allocation failures when an additional heap buffer is unavailable. */
static int
log_variadic (unsigned int level, const char *format, va_list args)
{
  char local[2048];
  va_list copy;
  va_copy (copy, args);
  int count = vsnprintf (local, sizeof local, format, copy);
  va_end (copy);
  if (count < 0) return count;
  char *message = local;
  if ((size_t)count >= sizeof local) {
    message = malloc ((size_t)count + 1);
    if (!message) return -1;
    vsnprintf (message, (size_t)count + 1, format, args);
  }
  deliver_message (level, message);
  if (message != local) free (message);
  return count;
}

int
biomc2_printf (const char *format, ...)
{
  va_list args;
  va_start (args, format);
  int count = log_variadic (CRPX_LOGLEVEL_INFO, format, args);
  va_end (args);
  return count;
}

int
biomc2_fprintf (FILE *stream, const char *format, ...)
{
  va_list args;
  va_start (args, format);
  int count;
  if (stream == stdout || stream == stderr)
    count = log_variadic (stream == stderr ? CRPX_LOGLEVEL_VERBOSE : CRPX_LOGLEVEL_INFO, format, args);
  else count = vfprintf (stream, format, args);
  va_end (args);
  if (count < 0) {
    if (active_context) active_context->status = CRPX_ERROR_IO;
    biomc2_error ("cannot write output: %s", strerror (errno));
  }
  return count;
}

/*! Curupixa's status callback cannot longjmp. It relays diagnostics and leaves
 * error decisions to the checked operation, which can then raise recovery. */
static void
status_message (void *data, crpx_status status, const char *file, int line, const char *function)
{
  (void)data;
  char message[512];
  snprintf (message, sizeof message, "%s at %s:%d (%s)", crpx_status_string (status), file, line, function);
  unsigned int level = CRPX_LOGLEVEL_ERROR;
  if (status == CRPX_OK) level = CRPX_LOGLEVEL_INFO;
  if (status == CRPX_ERROR_CONVERGENCE || status == CRPX_ERROR_INCREASE) level = CRPX_LOGLEVEL_WARN;
  deliver_message (level, message);
}

biomc2_context *
biomc2_context_new (uint64_t seed)
{
  biomc2_context *context = calloc (1, sizeof *context);
  if (!context) return NULL;
  context->runtime = crpx_global_init (seed, "error");
  if (!context->runtime) { free (context); return NULL; }
  context->seed = seed;
  if (!seed) {
    /* Retain one entropy-derived seed for repeatable reuse of this context. */
    do {
      if (crpx_random_64bits_checked (context->runtime, &context->seed) != CRPX_OK) {
        crpx_global_finalise (context->runtime);
        free (context);
        return NULL;
      }
    } while (!context->seed);
  }
  atomic_init (&context->busy, false);
  return context;
}

void
biomc2_context_free (biomc2_context *context)
{
  if (!context) return;
  crpx_global_finalise (context->runtime);
  free (context);
}

void
biomc2_context_set_logger (biomc2_context *context, biomc2_log_callback callback, void *user_data)
{
  if (!context) return;
  context->callback = callback;
  context->user_data = user_data;
}

crpx_global_t
biomc2_context_runtime (biomc2_context *context)
{
  return context ? context->runtime : NULL;
}

uint64_t
biomc2_current_seed (void)
{
  return active_context ? active_context->seed : 0;
}

crpx_status
biomc2_execute (biomc2_context *context, biomc2_command command,
                 int argc, char *const argv[], const char *directory)
{
  if (!context || argc < 1 || !argv || !argv[0] ||
      command < BIOMC2_SAMPLER || command > BIOMC2_DISTANCE)
    return CRPX_ERROR_INVALID_ARGUMENT;
  for (int i = 1; i < argc; i++) if (!argv[i]) return CRPX_ERROR_INVALID_ARGUMENT;
  if (atomic_exchange (&context->busy, true)) return CRPX_ERROR_INVALID_ARGUMENT;

  biomc2_context *previous = active_context;
  biomc2_rng previous_random = random_number;
  active_context = context;
  random_number = NULL;
  context->directory = directory;
  context->status = CRPX_OK;
  crpx_logger_clear_error (context->runtime);
  crpx_status_handler previous_handler = crpx_status_set_handler (status_message, context);
  if (!setjmp (context->recovery)) {
    /* Legacy routines take writable argv, although they only inspect strings. */
    int (*entry_points[])(int, char **) = {
      biomc2_sampler_main, biomc2_summary_main, biomc2_sprdist_main, biomc2_distance_main
    };
    if (entry_points[command] (argc, (char **)argv)) context->status = CRPX_ERROR_PARSE;
  }
  release_resources (context);
  random_number = previous_random;
  crpx_status_set_handler (previous_handler.callback, previous_handler.user_data);
  active_context = previous;
  context->directory = NULL;
  crpx_status status = context->status;
  atomic_store (&context->busy, false);
  return status;
}

/*! Private helpers used by the legacy allocation/error layer. */
void *
biomc2_context_realloc (void *pointer, size_t size)
{
  resource *entry = detach_resource ((uintptr_t)pointer);
  void *replacement = crpx_realloc (active_context ? active_context->runtime : NULL, pointer, size ? size : 1);
  if (!replacement) {
    if (entry) attach_resource (entry);
    if (active_context) active_context->status = CRPX_ERROR_ALLOCATION;
    biomc2_error ("cannot reallocate %zu bytes", size);
  }
  if (entry) {
    entry->pointer = replacement;
    attach_resource (entry);
  }
  else biomc2_track_resource (replacement, free);
  return replacement;
}

void *
biomc2_context_malloc (size_t size)
{
  void *pointer = crpx_malloc (active_context ? active_context->runtime : NULL, size ? size : 1);
  if (!pointer) {
    if (active_context) active_context->status = CRPX_ERROR_ALLOCATION;
    biomc2_error ("cannot allocate %zu bytes", size);
  }
  biomc2_track_resource (pointer, free);
  return pointer;
}

static void
close_stream (void *stream)
{
  fclose (stream);
}

FILE *
biomc2_context_fopen (const char *path, const char *mode)
{
  const char *directory = active_context ? active_context->directory : NULL;
  char *resolved = NULL;
  if (directory && directory[0] && path[0] != '/') {
    size_t size = strlen (directory) + strlen (path) + 2;
    resolved = biomc2_context_malloc (size);
    snprintf (resolved, size, "%s/%s", directory, path);
  }
  FILE *stream = fopen (resolved ? resolved : path, mode);
  if (!stream) {
    if (active_context) active_context->status = CRPX_ERROR_IO;
    biomc2_error ("cannot open file %s: %s", path, strerror (errno));
  }
  biomc2_free (resolved);
  biomc2_track_resource (stream, close_stream);
  return stream;
}

int
biomc2_fclose (FILE *stream)
{
  biomc2_forget_resource (stream);
  int result = fclose (stream);
  if (result) {
    if (active_context) active_context->status = CRPX_ERROR_IO;
    biomc2_error ("cannot close output stream: %s", strerror (errno));
  }
  return result;
}

int
biomc2_fflush (FILE *stream)
{
  int result = fflush (stream);
  if (result) {
    if (active_context) active_context->status = CRPX_ERROR_IO;
    biomc2_error ("cannot flush output stream: %s", strerror (errno));
  }
  return result;
}

void
biomc2_context_verror (const char *format, va_list args)
{
  log_variadic (CRPX_LOGLEVEL_ERROR, format, args);
}

/*! Raise only after the originating variadic function has closed its va_list. */
void
biomc2_context_fail (int status)
{
  if (active_context) {
    if (active_context->status == CRPX_OK) active_context->status = (crpx_status)status;
    longjmp (active_context->recovery, 1);
  }
  exit (EXIT_FAILURE);
}
