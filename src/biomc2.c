/* SPDX-License-Identifier: MIT
 * Internal allocation, input and failure adapters for checked execution.
 */
/* Copyright (C) 2006-2026 Leonardo de Oliveira Martins
 * Distributed under the MIT licence in COPYING. */

/*! \file biomc2.c 
 *  \ingroup biomc2_global 
 *  \brief Global functions
 *
 *  This file contains basic functions that should be available to all other
 *  modules. 
 */

#include "biomc2.h"
#include <curupixa/status.h>
#include <limits.h>

/* The execution boundary owns partially constructed allocations and streams.
 * Low-level callers retain the historical nonreturning error contract. */
void *biomc2_context_malloc (size_t size);
void *biomc2_context_realloc (void *ptr, size_t size);
FILE *biomc2_context_fopen (const char *path, const char *mode);
void biomc2_context_verror (const char *format, va_list args);
void biomc2_context_fail (int status);

void *
biomc2_malloc (size_t size)
{
  return biomc2_context_malloc (size);
}

void *
biomc2_realloc (void *ptr, size_t size)
{
  return biomc2_context_realloc (ptr, size);
}

FILE *
biomc2_fopen (const char *path, const char *mode)
{
  return biomc2_context_fopen (path, mode);
}

void
biomc2_error (const char *format, ...)
{
  va_list args;
  va_start (args, format);
  biomc2_context_verror (format, args);
  va_end (args);
  biomc2_context_fail (CRPX_ERROR_PARSE);
}

void
biomc2_raise (int status, const char *format, ...)
{
  va_list args;
  va_start (args, format);
  biomc2_context_verror (format, args);
  va_end (args);
  biomc2_context_fail (status);
}

/* increasing order */
int
compare_int (const void *a, const void *b)
{
	return (*(int *) a - *(int *) b);
}

int
compare_double (const void *a, const void *b)
{
	if ((double *) a > (double *) b) return 1;
	if ((double *) a < (double *) b) return -1;
	return 0;
}

/*! \brief Read one line into caller-owned growable storage.
 * The byte count includes a consumed line terminator. CR is returned as LF,
 * with any following LF left for the next call. An unterminated final line is
 * returned once, while EOF without data and stream errors return -1. The buffer
 * is NUL-terminated even at EOF. Capacity grows geometrically and ownership
 * stays with the caller through the checked allocation/recovery layer.
 * This implementation is written against this interface contract using stdio.
 */
int
biomc2_getline (char **lineptr, size_t *capacity, FILE *stream)
{
  if (!lineptr || !capacity || !stream)
    biomc2_error ("line reading requires a buffer, capacity and input stream");
  if (!*lineptr || *capacity < 2) {
    *lineptr = biomc2_realloc (*lineptr, 64);
    *capacity = 64;
  }

  size_t length = 0;
  int character;
  while ((character = fgetc (stream)) != EOF) {
    if (length == INT_MAX)
      biomc2_raise (CRPX_ERROR_OVERFLOW, "input line exceeds the supported length");
    if (length + 1 >= *capacity) {
      if (*capacity > SIZE_MAX / 2)
        biomc2_raise (CRPX_ERROR_OVERFLOW, "input line buffer capacity overflows");
      size_t larger = *capacity * 2;
      *lineptr = biomc2_realloc (*lineptr, larger);
      *capacity = larger;
    }
    (*lineptr)[length++] = character == '\r' ? '\n' : (char)character;
    if (character == '\n' || character == '\r') break;
  }
  (*lineptr)[length] = '\0';
  if (ferror (stream) || !length) return -1;
  return (int)length;
}
