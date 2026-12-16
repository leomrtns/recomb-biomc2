/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms. */
/*! \file cli.c
 * \brief Adapt the checked C workflow API to command-line exit codes and streams.
 */
#include "context.h"

/*! Preserve CLI streams and remember write errors until the workflow returns. */
static void
print_message (void *data, unsigned int severity, const char *message)
{
  bool *write_failed = data;
  FILE *stream = severity == CRPX_LOGLEVEL_INFO ? stdout : stderr;
  if (fputs (message, stream) == EOF) *write_failed = true;
  if (severity <= CRPX_LOGLEVEL_ERROR && fputc ('\n', stream) == EOF) *write_failed = true;
}

int
main (int argc, char **argv)
{
  biomc2_context *context = biomc2_context_new (0);
  if (!context) return EXIT_FAILURE;
  /* The CLI receiver owns formatting. Curupixa still records error state. */
  crpx_logger_set_level (biomc2_context_runtime (context), CRPX_LOGLEVEL_FATAL);
  bool write_failed = false;
  biomc2_context_set_logger (context, print_message, &write_failed);
  crpx_status status = biomc2_execute (context, BIOMC2_CLI_COMMAND, argc, argv, NULL);
  biomc2_context_free (context);
  /* Buffered errors can first appear when a redirected config export flushes. */
  int stdout_status = fflush (stdout);
  int stderr_status = fflush (stderr);
  if (stdout_status == EOF || stderr_status == EOF || ferror (stdout) || ferror (stderr)) write_failed = true;
  if (write_failed) {
    fputs ("biomc2: cannot write command output\n", stderr);
    fflush (stderr);
  }
  return status == CRPX_OK && !write_failed ? EXIT_SUCCESS : EXIT_FAILURE;
}
