/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Read alignments and preserve historical partition coordinates through Curupixa.
 * See COPYING for the full MIT License terms. */

#include "nexus.h"
#include <curupixa/alignment.h>
#include <curupixa/status.h>
#include <limits.h>

/*! Release an opaque library object through the recoverable call's resource registry. */
static void
free_upstream_alignment (void *alignment)
{
  crpx_alignment_free (alignment);
}

/*! Read through biomc2's directory-aware file boundary, retaining its CR-as-LF convention.
 * Storage grows geometrically, and embedded NUL bytes are rejected before the text parser sees them. */
static char *
read_alignment_text (FILE *stream)
{
  size_t capacity = 4096, length = 0;
  char *text = biomc2_malloc (capacity);
  for (;;) {
    size_t available = capacity - length - 1;
    size_t count = fread (text + length, 1, available, stream);
    if (memchr (text + length, '\0', count)) biomc2_error ("alignment contains an embedded NUL byte");
    for (size_t i = length; i < length + count; i++) if (text[i] == '\r') text[i] = '\n';
    length += count;
    if (count < available) {
      if (ferror (stream)) biomc2_raise (CRPX_ERROR_IO, "cannot read alignment input");
      break;
    }
    if (capacity > SIZE_MAX / 2) biomc2_raise (CRPX_ERROR_OVERFLOW, "alignment text exceeds addressable storage");
    capacity *= 2;
    text = biomc2_realloc (text, capacity);
  }
  text[length] = '\0';
  return text;
}

/*! Convert a library failure into the public biomc2 error boundary. Internal table misses while parsing and compacting are normal,
 * so preserve the host's diagnostics and report only the parser's final failing status. */
static crpx_alignment *
parse_alignment (const char *text)
{
  crpx_alignment *upstream = NULL;
  crpx_status previous_error = crpx_status_last_error ();
  crpx_status_handler previous = crpx_status_set_handler (NULL, NULL);
  unsigned flags = CRPX_ALIGNMENT_CAPTURE_CHARSETS | CRPX_ALIGNMENT_ALLOW_MISSING_GAP;
  crpx_status status = crpx_alignment_from_text_with_options (text, true, flags, &upstream);
  crpx_status_clear_error ();
  CRPX_REPORT_STATUS (status == CRPX_OK ? previous_error : status);
  crpx_status_set_handler (previous.callback, previous.user_data);
  if (status != CRPX_OK)
    biomc2_raise (status, "cannot parse alignment: %s", crpx_status_string (status));
  biomc2_track_resource (upstream, free_upstream_alignment);
  return upstream;
}

/*! Copy labels and sequence bytes for the legacy chain interface while Curupixa owns parsing and immutable patterns.
 * CHARSET declarations become independently sorted zero-based inclusive endpoints, matching earlier biomc2 releases.
 * The historical breakpoint formula therefore retains its documented one-column offset. */
nexus_alignment
read_nexus_alignment_file (char *filename)
{
  FILE *stream = biomc2_fopen (filename, "r");
  char *text = read_alignment_text (stream);
  fclose (stream);
  crpx_alignment *upstream = parse_alignment (text);
  free (text);
  size_t taxa = crpx_alignment_taxa (upstream), sites = crpx_alignment_sites (upstream);
  size_t charsets = crpx_alignment_charset_count (upstream);
  if (!crpx_alignment_is_aligned (upstream) || taxa < 3 || !sites)
    biomc2_error ("the input must contain an aligned DNA matrix with at least three taxa");
  if (taxa > INT_MAX || sites > INT_MAX || charsets > INT_MAX)
    biomc2_raise (CRPX_ERROR_OVERFLOW, "alignment dimensions exceed the supported integer range");
  nexus_alignment align = biomc2_malloc (sizeof *align);
  *align = (struct nexus_alignment_struct) {
    .ntax = (int)taxa, .nchar = (int)sites, .n_charset = (int)charsets, .upstream = upstream
  };
  align->taxlabel = biomc2_malloc (taxa * sizeof *align->taxlabel);
  align->character = biomc2_malloc (taxa * sizeof *align->character);
  align->taxlabel_hash = new_hashtable (align->ntax);
  for (size_t i = 0; i < taxa; i++) {
    const char *name = crpx_alignment_name (upstream, i);
    size_t length = strlen (name);
    if (length >= MAX_NAME_LENGTH) biomc2_error ("taxon label exceeds %d bytes", MAX_NAME_LENGTH - 1);
    align->taxlabel[i] = biomc2_malloc (length + 1);
    memcpy (align->taxlabel[i], name, length + 1);
    align->character[i] = biomc2_malloc (sites + 1);
    memcpy (align->character[i], crpx_alignment_sequence (upstream, i), sites + 1);
    insert_hashtable (align->taxlabel_hash, align->taxlabel[i], (int)i);
  }
  align->charset_start = biomc2_malloc (charsets * sizeof *align->charset_start);
  align->charset_end = biomc2_malloc (charsets * sizeof *align->charset_end);
  for (size_t i = 0; i < charsets; i++) {
    const char *name;
    size_t start, end;
    crpx_status status = crpx_alignment_charset (upstream, i, &name, &start, &end);
    if (status != CRPX_OK) biomc2_raise (status, "cannot retrieve alignment partition metadata");
    if (end - start < 2) biomc2_error ("CHARSET %s must span at least two sites", name);
    align->charset_start[i] = (int)start;
    align->charset_end[i] = (int)end - 1;
  }
  qsort (align->charset_start, charsets, sizeof *align->charset_start, compare_int);
  qsort (align->charset_end, charsets, sizeof *align->charset_end, compare_int);
  return align;
}

/*! Print the alignment's current representation in FASTA form for diagnostic use. */
void
print_nexus_alignment (nexus_alignment align)
{
  for (int i = 0; i < align->ntax; i++) {
    printf (">%s\n", align->taxlabel[i]);
    for (int site = 0; site < align->nchar; site += 80) printf ("%.*s\n", 80, align->character[i] + site);
  }
}

/*! Release owned sequence/pattern and partition data. Taxon-label ownership transfers to the chain, preserving the existing interface. */
void
del_nexus_alignment (nexus_alignment align)
{
  if (!align) return;
  for (int i = 0; i < align->ntax; i++) free (align->character[i]);
  free (align->character);
  del_hashtable (align->taxlabel_hash);
  free (align->charset_start);
  free (align->charset_end);
  biomc2_forget_resource (align->upstream);
  crpx_alignment_free (align->upstream);
  free (align);
}
