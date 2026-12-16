/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: GPL-2.0-or-later */
/*! \file cli.c
 * \brief Adapt the checked C workflow API to command-line exit codes and streams.
 */
#include "context.h"

/*! Preserve CLI tables on stdout and diagnostic messages on stderr. */
static void
print_message (void *data, unsigned int severity, const char *message)
{
  (void)data;
  FILE *stream = severity == CRPX_LOGLEVEL_INFO ? stdout : stderr;
  fputs (message, stream);
  if (severity <= CRPX_LOGLEVEL_ERROR) fputc ('\n', stream);
}

int
main (int argc, char **argv)
{
  biomc2_context *context = biomc2_context_new (0);
  if (!context) return EXIT_FAILURE;
  /* The CLI receiver owns formatting. Curupixa still records error state. */
  crpx_logger_set_level (biomc2_context_runtime (context), CRPX_LOGLEVEL_FATAL);
  biomc2_context_set_logger (context, print_message, NULL);
  crpx_status status = biomc2_execute (context, BIOMC2_CLI_COMMAND, argc, argv, NULL);
  biomc2_context_free (context);
  return status == CRPX_OK ? EXIT_SUCCESS : EXIT_FAILURE;
}
