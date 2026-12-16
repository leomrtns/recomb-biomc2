/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Verify Curupixa alignment adapters, weighted pattern maps and historical CHARSET coordinates. */

#include "chain_data.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Internal construction helpers are tested independently of stochastic proposals. */
void store_chain_data_site_pattern (chain_data chain, nexus_alignment alignment);
void initialize_breakpoint_chain_data (chain_data chain, nexus_alignment alignment);
void initialize_phylogeny_idx_fixed_size (chain_data chain, int segment, int patterns,
                                          double *weights, int *indices, int *count);

/*! Keep interface checks active in Release builds and identify any failed compatibility invariant. */
static void
require (bool condition, const char *description)
{
  if (!condition) {
    fprintf (stderr, "alignment adapter failed: %s\n", description);
    abort ();
  }
}

/*! Distinguish observable parser failures from ordinary internal table probes. */
static void
count_failures (void *data, crpx_status status, const char *file, int line, const char *function)
{
  (void)file;
  (void)line;
  (void)function;
  if (status != CRPX_OK) (*(size_t *)data)++;
}

/*! Exercise standard NEXUS format settings and the library's additive FASTA reader through the same adapter. */
static void
check_unpartitioned_input (const char *text)
{
  const char *path = "alignment-adapter-format.txt";
  const char *expected[] = {"A?N-", "CGT-", "GCT?", "TGA?"};
  FILE *file = fopen (path, "w");
  require (file && fputs (text, file) >= 0 && !fclose (file), "write additional alignment format");
  nexus_alignment alignment = read_nexus_alignment_file ((char *)path);
  require (alignment->ntax == 4 && alignment->nchar == 4 && alignment->n_charset == 0,
           "additional format retains dimensions without invented partitions");
  for (int i = 0; i < 4; i++)
    require (!strcmp (alignment->character[i], expected[i]), "additional format preserves DNA states and missing symbols");
  char **labels = alignment->taxlabel;
  del_nexus_alignment (alignment);
  for (int i = 0; i < 4; i++) free (labels[i]);
  free (labels);
  require (!remove (path), "remove additional alignment fixture");
}

/*! Check parser metadata and compare each compact column with its original sequence coordinates. */
int
main (void)
{
  const char *path = "alignment-adapter.nex";
  const char *text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=4 NCHAR=8;\n"
                     "FORMAT DATATYPE=DNA INTERLEAVE MISSING=-;\nMATRIX\n"
                     "'s 0' AON?\n's''1' CRY-\ns2 GTNX\ns3 TC?N\n\n"
                     "'s 0' AON?\n's''1' CRY-\ns2 GTNX\ns3 TC?N\n;\nEND;\n"
                     "BEGIN ASSUMPTIONS;\nCHARSET last = 5-8;\nCHARSET first = 1-4;\nEND;\n";
  const char *sequences[] = {"AON?AON?", "CRY-CRY-", "GTNXGTNX", "TC?NTC?N"};
  const char *names[] = {"s 0", "s'1", "s2", "s3"};
  FILE *file = fopen (path, "w");
  require (file && fputs (text, file) >= 0 && !fclose (file), "write parser fixture");
  size_t failures = 0;
  crpx_status_clear_error ();
  crpx_status_handler previous = crpx_status_set_handler (count_failures, &failures);
  nexus_alignment alignment = read_nexus_alignment_file ((char *)path);
  require (!failures && crpx_status_last_error () == CRPX_OK, "normal parsing produces no false error diagnostics");
  crpx_status_set_handler (previous.callback, previous.user_data);
  require (alignment->ntax == 4 && alignment->nchar == 8, "original dimensions survive parsing");
  require (alignment->n_charset == 2, "partition declarations survive parsing");
  require (alignment->charset_start[0] == 0 && alignment->charset_start[1] == 4 &&
           alignment->charset_end[0] == 3 && alignment->charset_end[1] == 7,
           "legacy inclusive endpoints are sorted independently");
  for (int taxon = 0; taxon < 4; taxon++) {
    require (!strcmp (alignment->taxlabel[taxon], names[taxon]), "quoted names decode without losing punctuation");
    require (!strcmp (alignment->character[taxon], sequences[taxon]), "interleaved ambiguity symbols survive parsing");
    require (lookup_hashtable (alignment->taxlabel_hash, (char *)names[taxon]) == taxon, "taxon lookup follows parsed order");
  }

  struct chain_data_struct chain = {0};
  chain.nsites = 8;
  chain.n_segments = 2;
  chain.site_pattern = biomc2_malloc (8 * sizeof *chain.site_pattern);
  store_chain_data_site_pattern (&chain, alignment);
  require (alignment->nchar == 4, "Curupixa collapses repeated columns");
  const size_t *library_weights = crpx_alignment_pattern_weights (alignment->upstream);
  for (int site = 0; site < 8; site++) {
    require (chain.site_pattern[site] == site % 4, "original site maps to its first-occurrence pattern");
    for (int taxon = 0; taxon < 4; taxon++)
      require (alignment->character[taxon][chain.site_pattern[site]] == sequences[taxon][site],
               "pattern data reconstruct every original column");
  }
  for (int pattern = 0; pattern < 4; pattern++) require (library_weights[pattern] == 2, "library multiplicities retain both copies");

  initialize_breakpoint_chain_data (&chain, alignment);
  require (chain.breakpoint[0] == 3, "retain the historical CHARSET cut offset at column three");
  double first[4], second[4];
  int indices[4], count;
  initialize_phylogeny_idx_fixed_size (&chain, 0, 4, first, indices, &count);
  require (count == 3 && first[0] == 1 && first[1] == 1 && first[2] == 1 && first[3] == 0,
           "first segment uses the historical half-open coordinate interval");
  initialize_phylogeny_idx_fixed_size (&chain, 1, 4, second, indices, &count);
  require (count == 4, "second segment retains its distinct pattern count");
  for (int pattern = 0; pattern < 4; pattern++)
    require (fabs (first[pattern] + second[pattern] - (double)library_weights[pattern]) < 1e-15,
             "segment weights recover each global library multiplicity");

  free (chain.site_pattern);
  free (chain.breakpoint);
  char **labels = alignment->taxlabel;
  del_nexus_alignment (alignment);
  for (int taxon = 0; taxon < 4; taxon++) free (labels[taxon]);
  free (labels);
  require (!remove (path), "remove only the created fixture");
  check_unpartitioned_input (
      "#NEXUS BEGIN DATA; DIMENSIONS NTAX=4 NCHAR=4; FORMAT DATATYPE=DNA GAP=- MISSING=?; MATRIX\n"
      "a A?N-\nb CGT-\nc GCT?\nd TGA?\n; END;\n");
  check_unpartitioned_input (">a\na?n-\n>b\ncgt-\n>c\ngct?\n>d\ntga?\n");
  return EXIT_SUCCESS;
}
