/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: GPL-2.0-or-later
 * Exercise the public context API through exported and parent-provided targets. */

#ifdef BIOMC2_TEST_BUILD_TREE
#include "context.h"
#else
#include <biomc2/context.h>
#endif
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*! Record the verified zero-distance bin from comparison of a tree with itself.
 * The receiver also exercises the callback typedef exposed by the public header. */
static void
receive_message (void *user_data, unsigned int severity, const char *message)
{
  bool *observed_zero = user_data;
  if (severity == CRPX_LOGLEVEL_INFO && strstr (message, "0\t 1\n"))
    *observed_zero = true;
}

/*! Run a genuine tree comparison after linking only through biomc2::biomc2.
 * argv[1] is the example tree, argv[2] an isolated working directory. RF avoids
 * producing recombinant-leaf files during this dependency integration check. */
int
main (int argc, char **argv)
{
  if (argc != 3) return EXIT_FAILURE;
  biomc2_context *context = biomc2_context_new (12345);
  if (!context) return EXIT_FAILURE;
  bool observed_zero = false;
  biomc2_context_set_logger (context, receive_message, &observed_zero);
  crpx_logger_set_level (biomc2_context_runtime (context), CRPX_LOGLEVEL_FATAL);
  char *arguments[] = {"biomc2.sprdist", argv[1], argv[1], "rf"};
  crpx_status status = biomc2_execute (context, BIOMC2_SPRDIST, 4, arguments, argv[2]);
  biomc2_context_free (context);
  if (status != CRPX_OK || !observed_zero) {
    fputs ("CMake consumer failed to verify the zero-distance histogram\n", stderr);
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
