/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Exercise recoverable API errors, callback reentrancy and independent concurrent workflows. */

#define _POSIX_C_SOURCE 200809L
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
/* Darwin exposes mkdtemp through its full extension namespace. */
#define _DARWIN_C_SOURCE
#endif
#include "context.h"
#include <pthread.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#ifdef BIOMC2_TEST_WRAP_RECOVERY
#include <curupixa/likelihood_session.h>
#include <curupixa/topology_randomise.h>

enum recovery_failure { RECOVERY_NONE, RECOVERY_LIKELIHOOD, RECOVERY_PROPOSAL };
static _Thread_local enum recovery_failure recovery_failure;
static _Thread_local bool recovery_injected;

crpx_status __real_crpx_likelihood_session_evaluate (crpx_likelihood_session *, const crpx_substitution_model *,
    const crpx_likelihood_options *, crpx_tree_edit *, double *);
crpx_status __real_crpx_tree_proposal_apply (crpx_tree_edit *, crpx_tree_proposal_kind, crpx_node_id,
    crpx_node_id, crpx_node_id, crpx_tree_proposal_workspace *, crpx_tree_proposal_info *);

/* Report an error only after the actual operation succeeds, leaving its
 * numerical trial or tree edit live for the context's recovery ledger. */
crpx_status
__wrap_crpx_likelihood_session_evaluate (crpx_likelihood_session *session, const crpx_substitution_model *model,
    const crpx_likelihood_options *options, crpx_tree_edit *edit, double *score)
{
  crpx_status status = __real_crpx_likelihood_session_evaluate (session, model, options, edit, score);
  if (status == CRPX_OK && recovery_failure == RECOVERY_LIKELIHOOD &&
      crpx_likelihood_session_pending (session) && crpx_tree_edit_is_active (edit)) {
    recovery_injected = true;
    return CRPX_ERROR_IO;
  }
  return status;
}

crpx_status
__wrap_crpx_tree_proposal_apply (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id anchor,
    crpx_node_id first, crpx_node_id second, crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_info *info)
{
  crpx_status status = __real_crpx_tree_proposal_apply (edit, kind, anchor, first, second, workspace, info);
  if (status == CRPX_OK && recovery_failure == RECOVERY_PROPOSAL && crpx_tree_edit_is_active (edit)) {
    recovery_injected = true;
    return CRPX_ERROR_IO;
  }
  return status;
}
#endif

/* Keep assertions active in Release builds and report the failed API contract. */
static void
require (bool condition, const char *message)
{
  if (!condition) {
    fprintf (stderr, "context regression failed: %s\n", message);
    abort ();
  }
}

typedef struct {
  char text[65536];
  size_t length, infos, errors;
  biomc2_context *nested;
  const char *tree, *directory;
  bool invoke_nested, invoked;
  crpx_status nested_status;
} receiver;

/*! Collect synchronous diagnostics and optionally make one nested API call.
 * Nested dispatch runs once at the first INFO message, before the outer workflow
 * completes, exposing context-binding and callback-recursion mistakes. */
static void
receive_message (void *data, unsigned int severity, const char *message)
{
  receiver *sink = data;
  size_t available = sizeof sink->text - sink->length - 1;
  size_t length = strlen (message);
  if (length > available) length = available;
  memcpy (sink->text + sink->length, message, length);
  sink->length += length;
  sink->text[sink->length] = '\0';
  if (severity == CRPX_LOGLEVEL_INFO) sink->infos++;
  if (severity <= CRPX_LOGLEVEL_ERROR) sink->errors++;
  if (sink->invoke_nested && !sink->invoked && severity == CRPX_LOGLEVEL_INFO) {
    char *arguments[] = {"biomc2.sprdist", (char *)sink->tree, (char *)sink->tree, "dspr"};
    sink->invoked = true;
    sink->nested_status = biomc2_execute (sink->nested, BIOMC2_SPRDIST, 4, arguments, sink->directory);
  }
}

/*! Reset captured diagnostics while retaining callback dispatch configuration. */
static void
reset_receiver (receiver *sink)
{
  sink->length = sink->infos = sink->errors = 0;
  sink->text[0] = '\0';
  sink->invoked = false;
}

/*! Join one path component, rejecting truncated test paths. */
static void
make_path (char *out, size_t capacity, const char *directory, const char *name)
{
  int length = snprintf (out, capacity, "%s/%s", directory, name);
  require (length >= 0 && (size_t)length < capacity, "temporary path fits buffer");
}

/*! Read generated output as bytes so seeded reproducibility is tested directly. */
static char *
read_output (const char *directory, const char *name)
{
  char path[1024];
  make_path (path, sizeof path, directory, name);
  FILE *file = fopen (path, "rb");
  require (file != NULL, "workflow produced its output file");
  require (!fseek (file, 0, SEEK_END), "seek output end");
  long length = ftell (file);
  require (length >= 0 && !fseek (file, 0, SEEK_SET), "measure output");
  char *text = malloc ((size_t)length + 1);
  require (text != NULL, "allocate output comparison buffer");
  require (fread (text, 1, (size_t)length, file) == (size_t)length, "read complete output");
  text[length] = '\0';
  require (!fclose (file), "close output");
  return text;
}

/*! Write a short genuine MCMC run, a malformed control, and a late I/O failure.
 * The late failure occurs after reading and allocating a valid tree space,
 * exercising cleanup of partially constructed objects. */
static void
write_controls (const char *directory, const char *tree, const char *alignment)
{
  char path[1024];
  make_path (path, sizeof path, directory, "short.ctrl");
  FILE *file = fopen (path, "w");
  require (file != NULL, "create sampler control");
  fprintf (file, "treefile = %s\nseqfile = %s\nmetric = rf\nmaxdist = 8\n"
           "nsegments = 4\nngen = 40\nnsamples = 10\nwarmup = 1\nburnin = 1\n", tree, alignment);
  require (!fclose (file), "close sampler control");
  make_path (path, sizeof path, directory, "short.yaml");
  file = fopen (path, "w");
  require (file != NULL, "create YAML sampler configuration");
  fprintf (file, "treefile: '%s'\nseqfile: '%s'\nmetric: dspr\nmaxdist: 8\n"
           "nsegments: 4\nngen: 40\nnsamples: 10\nwarmup: 1\nburnin: 1\nseed: 999\n", tree, alignment);
  require (!fclose (file), "close YAML configuration");
  make_path (path, sizeof path, directory, "invalid.yaml");
  file = fopen (path, "w");
  require (file != NULL, "create malformed YAML configuration");
  fputs ("ngen: [40]\n", file);
  require (!fclose (file), "close malformed YAML configuration");
  make_path (path, sizeof path, directory, "invalid.ctrl");
  file = fopen (path, "w");
  require (file != NULL, "create malformed control");
  fputs ("annealing = invalid\n", file);
  require (!fclose (file), "close malformed control");
  make_path (path, sizeof path, directory, "missing-sequence.ctrl");
  file = fopen (path, "w");
  require (file != NULL, "create I/O failure control");
  fprintf (file, "treefile = %s\nseqfile = missing-sequence.nex\n", tree);
  require (!fclose (file), "close I/O failure control");
}

/*! Verify a tree compared with itself has unit mass at distance zero. */
static void
check_sprdist (biomc2_context *context, receiver *sink, const char *tree, const char *directory)
{
  char *arguments[] = {"biomc2.sprdist", (char *)tree, (char *)tree, "dspr"};
  reset_receiver (sink);
  require (biomc2_execute (context, BIOMC2_SPRDIST, 4, arguments, directory) == CRPX_OK,
           "SPRDIST succeeds after previous calls");
  require (sink->infos > 0 && strstr (sink->text, "0\t 1\n") != NULL,
           "API callback receives distance histogram");
  char *leaves = read_output (directory, "recomb_leaves.txt");
  require (strstr (leaves, "taxon") != NULL, "SPRDIST writes into the call's directory");
  free (leaves);
}

/*! \brief Write a tree fixture and require a checked parse result through the API.
 * Each malformed command is followed by another API call, so process survival
 * and reusable context state are exercised alongside the returned status. */
static void
check_tree_parsing (biomc2_context *context, receiver *sink, const char *directory)
{
  static const char *const malformed[] = {
    "",
    "#NEXUS\n",
    "[comment only]\n",
    "#NEXUS\n[comment only]\n",
    "#NEXUS\nBegin trees; End;\n",
    "#NEXUS\nBegin trees;\n",
    "#NEXUS\nTree t = (a,b,(c,d));\n",
    "#NEXUS\nTranslate 1 a, 2 b, 3 c, 4 d;\n",
    "#NEXUS\nBegin trees; Translate; End;\n",
    "#NEXUS\nBegin trees; Translate 999999999 a, 2 b, 3 c, 4 d; End;\n",
    "#NEXUS\nBegin trees; Translate -1 a, 2 b, 3 c, 4 d; End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 1 b, 3 c, 4 d; End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 a, 3 c, 4 d; End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4; End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4 d,; End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4 d; Tree t = (1,2,3); End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4 d; Tree t = (1,2,(3,5)); End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4 d; Tree t = (1,2,(3,z)); End;\n",
    "#NEXUS\nBegin trees; Translate 1 a, 2 b, 3 c, 4 d; Tree t = (1,2,(3,3)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,a,(c,d)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,(c,d)); Tree t2 = (a,b,(c,c)); End;\n",
    "#NEXUS\nBegin trees; [unterminated comment\n",
    "#NEXUS\nBegin trees; ]\n",
    "#NEXUS\nBegin trees; Tree t = ; End;\n",
    "#NEXUS\nBegin trees; Tree t (a,b,(c,d)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,(c,d); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,); End;\n",
    "#NEXUS\nBegin trees; Tree t = ((a,b,c),d); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,c,d); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,(c,d))\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,(c,d));\n",
    "#NEXUS\nBegin trees; Tree t = (a:nan,b,(c,d)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a:xyz,b,(c,d)); End;\n"
  };
  static const char *const valid[] = {
    "#NEXUS\nBegin trees; Tree t = ((a,b),(c,d)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a,b,(c,d)); End;\n",
    "[leading [nested] comment]\n#NEXUS\nBegin trees; Tree t = [&U] (a,\nb,(c,d)); End;\n",
    "#NEXUS\nBegin trees; Translate 4 d,\n2 b, 1 a, 3 c; Tree t = (1,2,(3,4)); End;\n",
    "#NEXUS\nBegin trees; Tree t = (a:0.1,b,(c:0.2,d):0.3); End;\n"
  };
  char path[1024];
  make_path (path, sizeof path, directory, "fixture.tre");
  char *arguments[] = {"biomc2.sprdist", "fixture.tre", "fixture.tre", "dspr"};
  for (size_t i = 0; i < sizeof malformed / sizeof *malformed; i++) {
    FILE *file = fopen (path, "w");
    require (file != NULL, "create malformed tree fixture");
    fputs (malformed[i], file);
    require (!fclose (file), "close malformed tree fixture");
    reset_receiver (sink);
    require (biomc2_execute (context, BIOMC2_SPRDIST, 4, arguments, directory) == CRPX_ERROR_PARSE,
             "malformed tree returns PARSE through the API");
    require (sink->errors > 0, "malformed tree reaches API diagnostic receiver");
  }
  for (size_t i = 0; i < sizeof valid / sizeof *valid; i++) {
    FILE *file = fopen (path, "w");
    require (file != NULL, "create valid tree fixture");
    fputs (valid[i], file);
    require (!fclose (file), "close valid tree fixture");
    check_sprdist (context, sink, "fixture.tre", directory);
  }
  require (!unlink (path), "remove parser fixture");
}

/*! \brief Check invalid replicate counts before numerical work can begin. */
static void
check_invalid_replicates (biomc2_context *context, receiver *sink, const char *tree, const char *directory)
{
  static const char *const invalid[] = {"abc", "", "0", "-1", "999999999999999999999999999999999999"};
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; i++) {
    char *arguments[] = {"biomc2.distance", (char *)tree, (char *)invalid[i]};
    reset_receiver (sink);
    require (biomc2_execute (context, BIOMC2_DISTANCE, 3, arguments, directory) == CRPX_ERROR_PARSE,
             "invalid replicate count returns PARSE");
    require (sink->errors > 0, "invalid replicate count reaches diagnostic receiver");
  }
}

/*! \brief A full output device must report I/O failure and permit a later retry.
 * /dev/full is a Linux facility; platforms without it retain the other I/O
 * recovery coverage. The test removes only the symlink it creates. */
static void
check_output_failure (biomc2_context *context, receiver *sink, const char *tree, const char *directory)
{
  if (access ("/dev/full", W_OK)) return;
  char path[1024];
  make_path (path, sizeof path, directory, "recomb_leaves.txt");
  require (!unlink (path), "remove earlier output before failure fixture");
  require (!symlink ("/dev/full", path), "link output failure fixture");
  char *arguments[] = {"biomc2.sprdist", (char *)tree, (char *)tree, "dspr"};
  reset_receiver (sink);
  require (biomc2_execute (context, BIOMC2_SPRDIST, 4, arguments, directory) == CRPX_ERROR_IO,
           "output failure returns IO through the API");
  require (sink->errors > 0, "output failure reaches diagnostic receiver");
  require (!unlink (path), "remove output failure fixture");
  check_sprdist (context, sink, tree, directory);
}

#ifdef BIOMC2_TEST_WRAP_RECOVERY
/* A pending likelihood session borrows its edit and tree. Failure in a move
 * also leaves a tree edit active. Verify both recovery paths and context reuse. */
static void
check_edit_recovery (biomc2_context *context, receiver *sink, const char *tree, const char *directory)
{
  char *sampler[] = {"biomc2", "short.ctrl"};
  reset_receiver (sink);
  recovery_failure = RECOVERY_LIKELIHOOD;
  recovery_injected = false;
  require (biomc2_execute (context, BIOMC2_SAMPLER, 2, sampler, directory) == CRPX_ERROR_IO,
           "failure with a pending likelihood trial propagates through the API");
  require (recovery_injected && strstr (sink->text, "Curupixa likelihood:"),
           "the likelihood failure occurred with a live session and edit");
  recovery_failure = RECOVERY_NONE;
  require (biomc2_execute (context, BIOMC2_SAMPLER, 2, sampler, directory) == CRPX_OK,
           "sampler succeeds after likelihood trial recovery");

  char *distance[] = {"biomc2.distance", (char *)tree, "4"};
  reset_receiver (sink);
  recovery_failure = RECOVERY_PROPOSAL;
  recovery_injected = false;
  require (biomc2_execute (context, BIOMC2_DISTANCE, 3, distance, directory) == CRPX_ERROR_IO,
           "failure with an active proposal edit propagates through the API");
  require (recovery_injected && strstr (sink->text, "Curupixa tree proposal:"),
           "the proposal failure occurred with an active edit");
  recovery_failure = RECOVERY_NONE;
  require (biomc2_execute (context, BIOMC2_DISTANCE, 3, distance, directory) == CRPX_OK,
           "distance succeeds after active proposal recovery");
}
#endif

/*! Verify a seeded command restarts identically, comparing complete output.
 * MCMC comparisons cover the mutable likelihood caches, selected proposal
 * kernels and RNG binding across repeated public entry-point calls. */
static void
check_reproducible (biomc2_context *context, biomc2_command command, const char *input,
                    const char *directory, const char *output)
{
  char *arguments[] = {"biomc2", (char *)input, "4"};
  int count = command == BIOMC2_SAMPLER ? 2 : 3;
  require (biomc2_execute (context, command, count, arguments, directory) == CRPX_OK,
           "first seeded workflow completes");
  char *first = read_output (directory, output);
  require (biomc2_execute (context, command, count, arguments, directory) == CRPX_OK,
           "second seeded workflow completes");
  char *second = read_output (directory, output);
  require (!strcmp (first, second), "same context seed reproduces complete output");
  free (first);
  free (second);
}

/*! Compare API calls across formats and overrides. Parser failures must release
 * their allocations, and a per-call seed must preserve the context default. */
static void
check_configuration (biomc2_context *context, receiver *sink, const char *directory)
{
  char *legacy[] = {"biomc2", "short.ctrl"};
  require (biomc2_execute (context, BIOMC2_SAMPLER, 2, legacy, directory) == CRPX_OK,
           "legacy configuration succeeds through API");
  char *baseline = read_output (directory, "post.dist");
  char *yaml[] = {"biomc2", "--config", "short.yaml", "--metric", "rf", "--seed=42"};
  require (biomc2_execute (context, BIOMC2_SAMPLER, 6, yaml, directory) == CRPX_OK,
           "YAML and explicit overrides succeed through API");
  char *yaml_trace = read_output (directory, "post.dist");
  char *overridden[] = {"biomc2", "short.ctrl", "--seed", "42"};
  require (biomc2_execute (context, BIOMC2_SAMPLER, 4, overridden, directory) == CRPX_OK,
           "legacy configuration accepts explicit API overrides");
  char *legacy_trace = read_output (directory, "post.dist");
  require (!strcmp (yaml_trace, legacy_trace), "formats and overrides yield identical seeded traces");
  free (yaml_trace);
  free (legacy_trace);
  require (biomc2_execute (context, BIOMC2_SAMPLER, 2, legacy, directory) == CRPX_OK,
           "context remains reusable after explicit seed override");
  char *restored = read_output (directory, "post.dist");
  require (!strcmp (baseline, restored), "per-call configuration preserves the context seed");
  free (baseline);
  free (restored);

  char *invalid[] = {"biomc2", "--config", "invalid.yaml"};
  for (int attempt = 0; attempt < 10; attempt++) {
    reset_receiver (sink);
    require (biomc2_execute (context, BIOMC2_SAMPLER, 3, invalid, directory) == CRPX_ERROR_PARSE,
             "malformed YAML returns a recoverable parse error");
    require (sink->errors > 0, "YAML errors reach the context receiver");
  }
  char *print[] = {"biomc2", "--print-config"};
  require (biomc2_execute (context, BIOMC2_SAMPLER, 2, print, directory) == CRPX_OK,
           "configuration inspection succeeds through API");
}

typedef struct {
  pthread_mutex_t mutex;
  pthread_cond_t condition;
  size_t ready;
  bool start;
} worker_gate;

typedef struct {
  worker_gate *gate;
  const char *tree, *directory;
  uint64_t seed;
} worker_input;

/*! Stress independent contexts in simultaneous host threads with separate outputs. */
static void *
run_worker (void *data)
{
  worker_input *input = data;
  biomc2_context *context = biomc2_context_new (input->seed);
  require (context != NULL, "create independent worker context");
  receiver sink = {0};
  biomc2_context_set_logger (context, receive_message, &sink);
  crpx_logger_set_level (biomc2_context_runtime (context), CRPX_LOGLEVEL_FATAL);
  pthread_mutex_lock (&input->gate->mutex);
  input->gate->ready++;
  pthread_cond_broadcast (&input->gate->condition);
  while (!input->gate->start) pthread_cond_wait (&input->gate->condition, &input->gate->mutex);
  pthread_mutex_unlock (&input->gate->mutex);
  for (int iteration = 0; iteration < 10; iteration++)
    check_sprdist (context, &sink, input->tree, input->directory);
  check_reproducible (context, BIOMC2_SAMPLER, "short.ctrl", input->directory, "post.dist");
  check_configuration (context, &sink, input->directory);
  biomc2_context_free (context);
  return NULL;
}

/*! Delete only the fixed files this test creates, preserving unrelated paths. */
static void
remove_directory (const char *directory)
{
  static const char *const files[] = {
    "short.ctrl", "short.yaml", "invalid.yaml", "invalid.ctrl", "missing-sequence.ctrl", "recomb_leaves.txt",
    "post.dist", "post.tree", "spr.trees"
  };
  char path[1024];
  for (size_t i = 0; i < sizeof files / sizeof *files; i++) {
    make_path (path, sizeof path, directory, files[i]);
    unlink (path);
  }
  require (!rmdir (directory), "remove test working directory");
}

int
main (int argc, char **argv)
{
  require (argc == 3, "supply absolute example tree and alignment paths");
  char temporary[] = "/tmp/biomc2-context-XXXXXX";
  require (mkdtemp (temporary) != NULL, "create isolated test root");
  char directories[3][1024];
  for (size_t i = 0; i < 3; i++) {
    char name[32];
    snprintf (name, sizeof name, "worker-%zu", i);
    make_path (directories[i], sizeof directories[i], temporary, name);
    require (!mkdir (directories[i], 0700), "create per-call output directory");
    write_controls (directories[i], argv[1], argv[2]);
  }

  biomc2_context *outer = biomc2_context_new (12345);
  biomc2_context *nested = biomc2_context_new (54321);
  require (outer && nested, "create callback test contexts");
  crpx_logger_set_level (biomc2_context_runtime (outer), CRPX_LOGLEVEL_FATAL);
  crpx_logger_set_level (biomc2_context_runtime (nested), CRPX_LOGLEVEL_FATAL);
  receiver sink = {0}, nested_sink = {0};
  biomc2_context_set_logger (outer, receive_message, &sink);
  biomc2_context_set_logger (nested, receive_message, &nested_sink);

  check_sprdist (outer, &sink, argv[1], directories[0]);
  check_tree_parsing (outer, &sink, directories[0]);
  check_invalid_replicates (outer, &sink, argv[1], directories[0]);
  check_output_failure (outer, &sink, argv[1], directories[0]);
#ifdef BIOMC2_TEST_WRAP_RECOVERY
  check_edit_recovery (outer, &sink, argv[1], directories[0]);
#endif
  char *invalid_arguments[] = {"biomc2", "invalid.ctrl"};
  for (int attempt = 0; attempt < 20; attempt++) {
    reset_receiver (&sink);
    require (biomc2_execute (outer, BIOMC2_SAMPLER, 2, invalid_arguments, directories[0]) != CRPX_OK,
             "malformed sampler controls return a recoverable failure");
    require (sink.errors > 0, "API receiver observes error diagnostics");
    invalid_arguments[1] = "missing-sequence.ctrl";
    require (biomc2_execute (outer, BIOMC2_SAMPLER, 2, invalid_arguments, directories[0]) != CRPX_OK,
             "partially constructed sampler returns an I/O failure");
    invalid_arguments[1] = "invalid.ctrl";
  }
  check_sprdist (outer, &sink, argv[1], directories[0]);

  sink.invoke_nested = true;
  sink.nested = nested;
  sink.tree = argv[1];
  sink.directory = directories[1];
  check_sprdist (outer, &sink, argv[1], directories[0]);
  require (sink.invoked && sink.nested_status == CRPX_OK,
           "a diagnostic callback can run an independent context");
  require (nested_sink.infos > 0, "nested workflow uses its own receiver");

  sink.nested = outer;
  check_sprdist (outer, &sink, argv[1], directories[0]);
  require (sink.invoked && sink.nested_status == CRPX_ERROR_INVALID_ARGUMENT,
           "same-context callback recursion is rejected without corrupting the outer call");
  sink.invoke_nested = false;
  check_reproducible (outer, BIOMC2_DISTANCE, argv[1], directories[0], "spr.trees");
  check_reproducible (outer, BIOMC2_SAMPLER, "short.ctrl", directories[0], "post.dist");
  check_configuration (outer, &sink, directories[0]);
  biomc2_context_free (outer);
  biomc2_context_free (nested);

  worker_gate gate = {PTHREAD_MUTEX_INITIALIZER, PTHREAD_COND_INITIALIZER, 0, false};
  pthread_t threads[2];
  worker_input inputs[2];
  for (size_t i = 0; i < 2; i++) {
    inputs[i] = (worker_input){&gate, argv[1], directories[i + 1], 100 + i};
    require (!pthread_create (&threads[i], NULL, run_worker, &inputs[i]), "start worker thread");
  }
  pthread_mutex_lock (&gate.mutex);
  while (gate.ready < 2) pthread_cond_wait (&gate.condition, &gate.mutex);
  gate.start = true;
  pthread_cond_broadcast (&gate.condition);
  pthread_mutex_unlock (&gate.mutex);
  for (size_t i = 0; i < 2; i++) require (!pthread_join (threads[i], NULL), "join worker thread");
  pthread_cond_destroy (&gate.condition);
  pthread_mutex_destroy (&gate.mutex);
  for (size_t i = 0; i < 3; i++) remove_directory (directories[i]);
  require (!rmdir (temporary), "remove test root");
  return EXIT_SUCCESS;
}
