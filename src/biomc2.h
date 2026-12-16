/* Copyright (C) 2006 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Internal allocation, input and failure adapters for checked execution.
 */
/*! \mainpage
 * \section legal Legal Notice
 * Distributed under the MIT License. See COPYING for the full terms.
 */

/*! \defgroup biomc2_global Global variables/functions
 */

/*! \file biomc2.h 
 *  \ingroup biomc2_global
 *  \brief Header file for biomc2.c 
 */

#ifndef _biomc2_h_
#define _biomc2_h_

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include "biomc2_config.h"

/* [ANSI C C89] */
#include <stdio.h> 
/* random number, searching, sorting [ANSI C C89] */
#include <stdlib.h>
#include <stdbool.h>
/* string manipulation [ANSI C C89] */
#include <string.h>
#include <strings.h>
#include <libgen.h>
/* Access to va_arg, va_list [ANSI C C89] */
#include <stdarg.h>
/* char operation functions (e.g. isspace() ), case convertion [ANSI C C89] */
#include <ctype.h>
/* standard math functions (e.g. exp() ) [ANSI C C89] */
#include <math.h>
/* speed profiling in CLOCKS_PER_SEC (e.g. clock() ) [ANSI C C89] */
#include <time.h>
/* system values checking at runtime (e.g. sysconf() ) [POSIX C] */
#include <unistd.h>
/* random seed (e.g. gettimeofday(), struct timeval) [POSIX C] */
#include <sys/time.h>
/* speed profiling in clock ticks (e.g. times() ) [POSIX.1 (or GNU extension?)] */ 
#include <sys/times.h>
#include <stdint.h>

/* Global constants */

#define EXP_1 2.718281828459045091

/*! \brief Program name and version from the generated CMake metadata */
#define ProgramVersion PACKAGE_STRING 


#define MIN(x,y) (((x)<(y)) ? (x) : (y))
#define MAX(x,y) (((x)>(y)) ? (x) : (y))
#define MOD(a)   (((a)>0)   ? (a) :(-a))



/* Global Structures */



/*! \brief Memory-safe malloc() function.
 *
 *  Allocates size bytes and returns a pointer to the allocated memory.
 *  An error message is thrown in case of failure.
 *  \param[in] size allocated size, in bytes
 *  \return pointer to newly allocated memory
 */
void *biomc2_malloc (size_t size);

/*! \brief Memory-safe realloc() function.
 *
 * Changes the size of the memory block pointed to by ptr to size bytes.
 * An error message is thrown in case of failure.
 * \param[in] size allocated size, in bytes
 * \param[in,out] ptr pointer to previously allocated memory
 * \return pointer to newly allocated memory
 */
void *biomc2_realloc (void *ptr, size_t size);

/*! \brief Memory-safe fopen() function.
 *
 * Opens the file whose name is the string pointed to by path and associates a
 * stream with it.
 * An error message is thrown in case of failure.
 * \param[in] path file name 
 * \param[in] mode opening mode ("r" for reading, "w" for writing, etc)
 * \result pointer to file stream
 */
FILE *biomc2_fopen (const char *path, const char *mode);

/*! \brief Report a failed operation and stop the current workflow.
 *
 * Delivers the message through the context's Curupixa logger and host callback.
 * Within biomc2_execute(), recovery releases resources and returns a status.
 * Standalone internal calls retain the historical process-exit contract.
 * \param[in] template va_list following same format as printf()
 * \result Does not return to the failing internal routine.
 */
void biomc2_error (const char *template, ...);
/*! Raise a checked upstream status at the execution boundary with a diagnostic. */
void biomc2_raise (int status, const char *format, ...);

/*! \brief Comparison between two integers.
 *
 * Comparison function used by sort(). Results in crescent order (from smaller
 * to larger).
 * \param[in] a pointer to integer
 * \param[in] b pointer to integer
 * \return 
 * - 1 if a>b
 * - -1 if a<b
 * - 0 if they are the same
 */
int compare_int (const void *a, const void *b);

/*! \brief Comparison between two doubles.
 *
 * Comparison function used by sort(). Results in crescent order (from smaller
 * to larger).
 * \param[in] a pointer to double
 * \param[in] b pointer to double
 * \return 
 * - 1 if a>b
 * - -1 if a<b
 * - 0 if they are the same
 */
int compare_double (const void *a, const void *b);

/*! \brief Read one text line into a reusable, dynamically enlarged buffer.
 * A carriage return is stored as a line feed. The terminating line feed is
 * included in the result, followed by a NUL byte. A partial line at EOF is
 * returned once, and EOF before any bytes or a stream error returns -1.
 * \param[in,out] lineptr buffer pointer, initially NULL to request allocation
 * \param[in,out] n allocated buffer capacity in bytes
 * \param[in] stream readable input stream
 * \return stored byte count excluding the NUL terminator, or -1
 */
int biomc2_getline (char **lineptr, size_t *n, FILE *stream);

/*! Internal call-scope ownership. Upstream opaque objects register their own
 * destructors so recoverable errors release resources without inspecting a
 * partially constructed scientific data structure. Registration is a no-op
 * outside biomc2_execute(). */
void biomc2_track_resource (void *pointer, void (*destroy)(void *));
void biomc2_forget_resource (void *pointer);
void biomc2_free (void *pointer);
int biomc2_fclose (FILE *stream);
int biomc2_fflush (FILE *stream);
int biomc2_printf (const char *format, ...);
int biomc2_fprintf (FILE *stream, const char *format, ...);
uint64_t biomc2_current_seed (void);

/* Internal sources use the same ownership and diagnostic boundary in CLI and
 * library builds. Public context.h leaves the host's C library names untouched. */
#ifdef BIOMC2_MANAGED_RUNTIME
#define free biomc2_free
#define fclose biomc2_fclose
#define fflush biomc2_fflush
#define printf biomc2_printf
#define fprintf biomc2_fprintf
#endif

#endif
