/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms.
 * Resolve sampler options from the CLI, YAML or a historical control file. */

#include "sampler_config.h"

#include <curupixa/status.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <stddef.h>
#include <yaml.h>

#define MAX_OPTION_VALUES 4

typedef enum { PATH, METRIC, FLAG, SEED, INTEGER, POSITIVE_INTEGER, REAL, POSITIVE_REAL } value_kind;

typedef struct {
  value_kind kind;
  size_t offset;
} option_value;

typedef struct {
  const char *key;
  const char *diagnostic;
  size_t width;
  option_value values[MAX_OPTION_VALUES];
} config_option;

/* One schema gives all three input formats the same names, arity and checks. */
#define VALUE(kind, field) {kind, offsetof (biomc2_config, field)}
static const config_option options[] = {
  {"treefile", "TREEFILE", 1, {VALUE (PATH, tree_path)}},
  {"seqfile", "SEQFILE", 1, {VALUE (PATH, sequence_path)}},
  {"metric", "METRIC", 1, {VALUE (METRIC, metric)}},
  {"maxdist", "MAXDIST", 1, {VALUE (INTEGER, max_distance)}},
  {"nsegments", "NSEGMENTS", 1, {VALUE (INTEGER, n_segments)}},
  {"ngen", "NGEN", 1, {VALUE (INTEGER, ngen)}},
  {"nsamples", "NSAMPLES", 1, {VALUE (POSITIVE_INTEGER, nsamples)}},
  {"warmup", "WARMUP", 1, {VALUE (INTEGER, warmup)}},
  {"burnin", "BURNIN", 1, {VALUE (INTEGER, burnin)}},
  {"prior", "PRIOR", 1, {VALUE (FLAG, prior)}},
  {"seed", "SEED", 1, {VALUE (SEED, seed)}},
  {"rate", "RATE", 1, {VALUE (POSITIVE_REAL, hp_rate)}},
  {"kappa", "KAPPA", 1, {VALUE (POSITIVE_REAL, hp_kappa)}},
  {"distance", "DISTANCE", 2, {VALUE (POSITIVE_REAL, hp_lambda_alpha), VALUE (POSITIVE_REAL, hp_lambda_beta)}},
  {"penalty", "PENALTY", 2, {VALUE (POSITIVE_REAL, hp_penalty_alpha), VALUE (POSITIVE_REAL, hp_penalty_beta)}},
  {"update", "UPDATE", 4, {VALUE (REAL, update_rate), VALUE (REAL, update_kappa),
                           VALUE (REAL, update_lambda), VALUE (REAL, update_penalty)}},
  {"proposal", "PROPOSAL", 2, {VALUE (INTEGER, ratio_spr), VALUE (INTEGER, ratio_topol_update)}},
  {"annealing", "ANNEALING", 1, {VALUE (REAL, beta_final)}},
  {"mc3", "MC3", 2, {VALUE (REAL, kT_heat), VALUE (INTEGER, swap_interval)}},
  {"awadhi", "AWADHI", 2, {VALUE (REAL, kT_cycles), VALUE (INTEGER, n_cycles)}},
  {"minisampler", "MINISAMPLER", 2, {VALUE (REAL, kT_mini), VALUE (INTEGER, n_mini)}}
};
#undef VALUE

enum { OPTION_COUNT = sizeof options / sizeof options[0] };

static bool
key_is (const char *key, size_t length, const char *name)
{
  return strlen (name) == length && !strncasecmp (key, name, length);
}

static int
find_option (const char *key, size_t length)
{
  if (key_is (key, length, "anneal")) {
    key = "annealing";
    length = strlen (key);
  }
  for (int i = 0; i < OPTION_COUNT; i++) if (key_is (key, length, options[i].key)) return i;
  return -1;
}

static void
set_option (biomc2_config *config, const config_option *option, const char *const values[])
{
  for (size_t i = 0; i < option->width; i++) {
    const char *text = values[i];
    void *field = (char *)config + option->values[i].offset;
    const char *description = option->diagnostic;
    char *end;
    errno = 0;
    switch (option->values[i].kind) {
      case PATH: {
        if (!text[0]) biomc2_error ("%s cannot be empty", description);
        char *path = biomc2_malloc (strlen (text) + 1);
        strcpy (path, text);
        char **destination = field;
        free (*destination);
        *destination = path;
        break;
      }
      case METRIC:
        *(tree_metric *)field = parse_tree_metric (text);
        break;
      case FLAG:
        if (!strcasecmp (text, "true") || !strcmp (text, "1")) *(bool *)field = true;
        else if (!strcasecmp (text, "false") || !strcmp (text, "0")) *(bool *)field = false;
        else biomc2_error ("%s expects true, false, 1 or 0", description);
        break;
      case SEED: {
        const char *digits = text;
        while (isspace ((unsigned char)*digits)) digits++;
        uintmax_t value = strtoumax (digits, &end, 10);
        if (*digits == '-' || end == digits || *end) biomc2_error ("SEED expects an unsigned 64-bit integer");
        if (errno == ERANGE || value > UINT64_MAX) biomc2_raise (CRPX_ERROR_OVERFLOW, "SEED exceeds the unsigned 64-bit range");
        *(uint64_t *)field = (uint64_t)value;
        config->has_seed = true;
        break;
      }
      case INTEGER:
      case POSITIVE_INTEGER: {
        long value = strtol (text, &end, 10);
        if (end == text || *end) biomc2_error ("%s expects an integer for value %zu", description, i + 1);
        if (errno == ERANGE || value < INT_MIN || value > INT_MAX)
          biomc2_raise (CRPX_ERROR_OVERFLOW, "%s value %zu exceeds the integer range", description, i + 1);
        if (option->values[i].kind == POSITIVE_INTEGER && value < 1) biomc2_error ("%s must be positive", description);
        *(int *)field = (int)value;
        break;
      }
      case REAL:
      case POSITIVE_REAL: {
        double value = strtod (text, &end);
        if (end == text || *end) biomc2_error ("%s expects a finite number for value %zu", description, i + 1);
        if (errno == ERANGE && (!isfinite (value) || !value))
          biomc2_raise (CRPX_ERROR_OVERFLOW, "%s value %zu exceeds the numeric range", description, i + 1);
        if (!isfinite (value)) biomc2_error ("%s expects a finite number for value %zu", description, i + 1);
        if (option->values[i].kind == POSITIVE_REAL && value <= 0)
          biomc2_error ("%s value %zu must be positive", description, i + 1);
        *(double *)field = value;
        break;
      }
    }
  }
}

/* NEXUS-bracket comments can cross lines. Quoted paths can contain brackets
 * and backslashes without starting comments. Compact the residue in place. */
static void
strip_legacy_comments (char *line, size_t *depth)
{
  char *out = line;
  char quote = '\0';
  for (const char *p = line; *p; p++) {
    if (*depth) {
      if (*p == '[') (*depth)++;
      else if (*p == ']') (*depth)--;
    }
    else if (quote) {
      *out++ = *p;
      if (*p == '\\' && (p[1] == quote || p[1] == '\\')) *out++ = *++p;
      else if (*p == quote) quote = '\0';
    }
    else if (*p == '[') {
      (*depth)++;
      *out++ = ' ';
    }
    else {
      if ((*p == '"' || *p == '\'') &&
          (out == line || out[-1] == '=' || isspace ((unsigned char)out[-1]))) quote = *p;
      *out++ = *p;
    }
  }
  *out = '\0';
}

/* Decode only escapes for the enclosing quote and backslash so legacy paths
 * keep ordinary backslashes. The caller has already skipped leading space. */
static char *
read_quoted_legacy_path (char *text, const char *description)
{
  char quote = *text++, *out = text;
  const char *p = text;
  while (*p && *p != quote) {
    if (*p == '\\' && (p[1] == quote || p[1] == '\\')) p++;
    *out++ = *p++;
  }
  if (!*p) biomc2_error ("%s has an unterminated quoted path", description);
  p++;
  while (isspace ((unsigned char)*p)) p++;
  if (*p) biomc2_error ("%s expects one path", description);
  *out = '\0';
  return text;
}

/* Preserve NEXUS-bracket comments, case-insensitive names and the historical
 * last-value-wins rule. Unknown legacy names remain inert for compatibility. */
static void
read_legacy_config (FILE *file, biomc2_config *config)
{
  char *line = NULL;
  size_t capacity = 0, depth = 0;
  while (biomc2_getline (&line, &capacity, file) >= 0) {
    strip_legacy_comments (line, &depth);
    char *equals = strchr (line, '=');
    if (!equals) continue;
    char *key = line, *end = equals;
    while (key < equals && isspace ((unsigned char)*key)) key++;
    while (end > key && isspace ((unsigned char)end[-1])) end--;
    if (end == key) biomc2_error ("invalid control parameter name");
    int index = find_option (key, (size_t)(end - key));
    if (index < 0) continue;
    const config_option *option = &options[index];
    const char *values[MAX_OPTION_VALUES];
    char *start = equals + 1;
    while (isspace ((unsigned char)*start)) start++;
    if (option->values[0].kind == PATH && (*start == '"' || *start == '\'')) {
      values[0] = read_quoted_legacy_path (start, option->diagnostic);
      set_option (config, option, values);
      continue;
    }
    char *cursor;
    char *token = strtok_r (start, " \t\r\n\f\v", &cursor);
    for (size_t i = 0; i < option->width; i++) {
      if (!token) biomc2_error ("%s expects %zu value(s)", option->diagnostic, option->width);
      values[i] = token;
      token = strtok_r (NULL, " \t\r\n\f\v", &cursor);
    }
    if (token) biomc2_error ("%s expects %zu value(s)", option->diagnostic, option->width);
    set_option (config, option, values);
  }
  if (ferror (file)) biomc2_raise (CRPX_ERROR_IO, "cannot read the legacy control file");
  if (depth) biomc2_error ("unterminated bracket comment in the legacy control file");
  free (line);
}

typedef struct {
  yaml_parser_t parser;
  yaml_document_t document;
  bool has_document;
} yaml_config_reader;

/* The recovery boundary also invokes this destructor for invalid documents. */
static void
free_yaml_reader (void *opaque)
{
  yaml_config_reader *reader = opaque;
  if (reader->has_document) yaml_document_delete (&reader->document);
  yaml_parser_delete (&reader->parser);
  free (reader);
}

static const char *
yaml_scalar (const yaml_node_t *node, const char *description)
{
  if (!node || node->type != YAML_SCALAR_NODE) biomc2_error ("%s must be a YAML scalar", description);
  const char *value = (const char *)node->data.scalar.value;
  if (memchr (value, '\0', node->data.scalar.length)) biomc2_error ("%s contains an embedded NUL", description);
  if ((node->data.scalar.style == YAML_PLAIN_SCALAR_STYLE && (!strcasecmp (value, "null") || !strcmp (value, "~"))) ||
      !strcmp ((const char *)node->tag, YAML_NULL_TAG)) biomc2_error ("%s cannot be null", description);
  return value;
}

static void
load_yaml_document (yaml_config_reader *reader, FILE *file)
{
  if (yaml_parser_load (&reader->parser, &reader->document)) {
    reader->has_document = true;
    return;
  }
  if (ferror (file)) biomc2_raise (CRPX_ERROR_IO, "cannot read the YAML control file");
  if (reader->parser.error == YAML_MEMORY_ERROR) biomc2_raise (CRPX_ERROR_ALLOCATION, "cannot allocate YAML parser storage");
  const char *problem = reader->parser.problem ? reader->parser.problem : "invalid YAML";
  biomc2_error ("YAML line %zu: %s", reader->parser.problem_mark.line + 1, problem);
}

static void
read_yaml_config (FILE *file, biomc2_config *config)
{
  yaml_config_reader *reader = malloc (sizeof *reader);
  if (!reader) biomc2_raise (CRPX_ERROR_ALLOCATION, "cannot allocate the YAML reader");
  reader->has_document = false;
  if (!yaml_parser_initialize (&reader->parser)) {
    free (reader);
    biomc2_raise (CRPX_ERROR_ALLOCATION, "cannot initialise the YAML parser");
  }
  biomc2_track_resource (reader, free_yaml_reader);
  yaml_parser_set_input_file (&reader->parser, file);
  load_yaml_document (reader, file);
  yaml_node_t *root = yaml_document_get_root_node (&reader->document);
  if (!root || root->type != YAML_MAPPING_NODE) biomc2_error ("YAML configuration must be a mapping");
  bool seen[OPTION_COUNT] = {false};
  for (yaml_node_pair_t *pair = root->data.mapping.pairs.start; pair < root->data.mapping.pairs.top; pair++) {
    const char *key = yaml_scalar (yaml_document_get_node (&reader->document, pair->key), "YAML option name");
    int index = find_option (key, strlen (key));
    if (index < 0) biomc2_error ("unknown YAML option '%s'", key);
    if (seen[index]) biomc2_error ("duplicate YAML option '%s'", key);
    seen[index] = true;
    const config_option *option = &options[index];
    yaml_node_t *node = yaml_document_get_node (&reader->document, pair->value);
    const char *values[MAX_OPTION_VALUES];
    if (option->width == 1) values[0] = yaml_scalar (node, option->diagnostic);
    else {
      if (!node || node->type != YAML_SEQUENCE_NODE ||
          (size_t)(node->data.sequence.items.top - node->data.sequence.items.start) != option->width)
        biomc2_error ("%s expects a YAML sequence of %zu values", option->diagnostic, option->width);
      for (size_t i = 0; i < option->width; i++)
        values[i] = yaml_scalar (yaml_document_get_node (&reader->document, node->data.sequence.items.start[i]), option->diagnostic);
    }
    set_option (config, option, values);
  }
  yaml_document_delete (&reader->document);
  reader->has_document = false;
  load_yaml_document (reader, file);
  if (yaml_document_get_root_node (&reader->document)) biomc2_error ("YAML configuration must contain one document");
  biomc2_forget_resource (reader);
  free_yaml_reader (reader);
}

static void
read_config (const char *filename, biomc2_config *config)
{
  FILE *file = biomc2_fopen (filename, "r");
  const char *extension = strrchr (filename, '.');
  if (extension && (!strcasecmp (extension, ".yaml") || !strcasecmp (extension, ".yml"))) read_yaml_config (file, config);
  else read_legacy_config (file, config);
  fclose (file);
}

/* Keep the original sampler limits while resolving options without data files.
 * Segment count and distance cutoffs that depend on the alignment stay deferred. */
static void
normalize_config (biomc2_config *config)
{
  config->ngen = MAX (20, config->ngen);
  config->warmup = MAX (1, config->warmup);
  config->burnin = MAX (1, config->burnin);
  if (config->ratio_spr < 1)
    config->ratio_spr = config->ngen > INT_MAX / 2 ? INT_MAX : 2 * config->ngen;
  config->ratio_topol_update = MAX (0, MIN (config->ratio_topol_update, config->ngen / 100));
  config->kT_heat = MAX (1.e-6, MIN (config->kT_heat, 1. - 1.e-8));
  config->swap_interval = MAX (1, MIN (config->swap_interval, config->ngen / 100));
  config->beta_final = MAX (1.e-4, MIN (config->beta_final, 1.e8));
  config->n_cycles = MAX (0, MIN (config->n_cycles, 10000));
  config->kT_cycles = config->n_cycles ? MAX (1.e-6, MIN (config->kT_cycles, 1.e6)) : 1.;
  config->n_mini = MAX (1, MIN (config->n_mini, 10000));
  config->kT_mini = MAX (1.e-6, MIN (config->kT_mini, 1.e6));
  if (config->n_segments < 2) config->n_segments = 0;
  if (config->max_distance < 0) config->max_distance = -1;

  double distance_mean = config->hp_lambda_alpha / config->hp_lambda_beta;
  double penalty_mean = config->hp_penalty_alpha / config->hp_penalty_beta;
  if (!isfinite (distance_mean) || distance_mean <= 0 || !isfinite (penalty_mean) || penalty_mean <= 0)
    biomc2_raise (CRPX_ERROR_OVERFLOW, "DISTANCE and PENALTY Gamma means must be finite and positive");
  /* The iteration and factorial loops still increment after the last index. */
  if (config->ngen == INT_MAX || config->warmup == INT_MAX || config->burnin == INT_MAX ||
      config->max_distance == INT_MAX)
    biomc2_raise (CRPX_ERROR_OVERFLOW, "sampler iteration or distance limit exceeds the supported range");
}

biomc2_config *
biomc2_config_load (int argc, char **argv)
{
  const char *overrides[OPTION_COUNT][MAX_OPTION_VALUES] = {{NULL}};
  const char *filename = NULL;
  biomc2_config_action action = BIOMC2_CONFIG_RUN;
  for (int i = 1; i < argc; i++) {
    const char *argument = argv[i];
    if (strncmp (argument, "--", 2)) {
      if (argument[0] == '-') biomc2_error ("unknown option '%s'", argument);
      if (filename) biomc2_error ("supply only one control file");
      filename = argument;
      continue;
    }
    const char *key = argument + 2, *equals = strchr (key, '=');
    size_t length = equals ? (size_t)(equals - key) : strlen (key);
    const char *attached = equals ? equals + 1 : NULL;
    if (key_is (key, length, "help") || key_is (key, length, "version") || key_is (key, length, "print-config")) {
      if (attached || action != BIOMC2_CONFIG_RUN) biomc2_error ("supply only one of --help, --version and --print-config without a value");
      if (key_is (key, length, "help")) action = BIOMC2_CONFIG_HELP;
      else if (key_is (key, length, "version")) action = BIOMC2_CONFIG_VERSION;
      else action = BIOMC2_CONFIG_PRINT;
      continue;
    }
    if (key_is (key, length, "config")) {
      if (filename) biomc2_error ("supply only one control file");
      if (!attached && (i + 1 >= argc || !strncmp (argv[i + 1], "--", 2))) biomc2_error ("--config requires a filename");
      filename = attached ? attached : argv[++i];
      if (!filename[0]) biomc2_error ("--config requires a filename");
      continue;
    }
    int index = find_option (key, length);
    if (index < 0) biomc2_error ("unknown option '%s'", argument);
    const config_option *option = &options[index];
    for (size_t j = 0; j < option->width; j++) {
      if (!j && attached) overrides[index][j] = attached;
      else {
        if (i + 1 >= argc || !strncmp (argv[i + 1], "--", 2))
          biomc2_error ("--%s expects %zu value(s)", option->key, option->width);
        overrides[index][j] = argv[++i];
      }
    }
  }

  biomc2_config *config = biomc2_malloc (sizeof *config);
  *config = (biomc2_config) {
    .action = action, .metric = METRIC_DSPR, .max_distance = -1, .ngen = 10000,
    .nsamples = 100, .warmup = 100, .burnin = 1000, .seed = biomc2_current_seed (),
    .hp_rate = 1, .hp_kappa = 1, .hp_lambda_alpha = 1, .hp_lambda_beta = 1,
    .hp_penalty_alpha = 1, .hp_penalty_beta = 1,
    .update_rate = 0.5, .update_kappa = 0.5, .update_lambda = 0.5, .update_penalty = 0.5,
    .ratio_spr = 5, .ratio_topol_update = 1, .beta_final = 1, .kT_heat = 0.9,
    .kT_cycles = 0.8, .kT_mini = 0.8, .swap_interval = 2, .n_cycles = 2, .n_mini = 2
  };
  if (action == BIOMC2_CONFIG_HELP || action == BIOMC2_CONFIG_VERSION) return config;
  if (filename) read_config (filename, config);
  for (int i = 0; i < OPTION_COUNT; i++)
    if (overrides[i][0]) set_option (config, &options[i], overrides[i]);
  if (action == BIOMC2_CONFIG_RUN) {
    if (!config->tree_path) biomc2_error ("a TREEFILE is required (set treefile in the control file or use --treefile)");
    if (!config->sequence_path) biomc2_error ("a SEQFILE is required (set seqfile in the control file or use --seqfile)");
  }
  normalize_config (config);
  return config;
}

void
biomc2_config_free (biomc2_config *config)
{
  if (config) {
    free (config->tree_path);
    free (config->sequence_path);
    free (config);
  }
}

/* Emit a YAML double-quoted path, including literal punctuation and spaces. */
static void
print_yaml_path (const char *path)
{
  size_t length = strlen (path);
  if (length > (SIZE_MAX - 3) / 4) biomc2_raise (CRPX_ERROR_OVERFLOW, "config path is too long to print");
  char *quoted = biomc2_malloc (4 * length + 3), *out = quoted;
  *out++ = '"';
  for (const unsigned char *character = (const unsigned char *)path; *character; character++) {
    if (*character < 0x20 || *character == 0x7f) out += sprintf (out, "\\x%02X", (unsigned int)*character);
    else {
      if (*character == '\\' || *character == '"') *out++ = '\\';
      *out++ = (char)*character;
    }
  }
  *out++ = '"';
  *out = '\0';
  printf ("%s", quoted);
  free (quoted);
}

void
biomc2_config_print (const biomc2_config *config)
{
  for (int i = 0; i < OPTION_COUNT; i++) {
    const config_option *option = &options[i];
    if (option->values[0].kind == PATH && !*(char *const *)((const char *)config + option->values[0].offset)) continue;
    if (option->values[0].kind == SEED && !config->has_seed && !config->seed) continue;
    printf ("%s: ", option->key);
    if (option->width > 1) printf ("[");
    for (size_t j = 0; j < option->width; j++) {
      const void *field = (const char *)config + option->values[j].offset;
      if (j) printf (", ");
      switch (option->values[j].kind) {
        case PATH: print_yaml_path (*(char *const *)field); break;
        case METRIC: printf ("%s", tree_metric_name (*(const tree_metric *)field)); break;
        case FLAG: printf ("%s", *(const bool *)field ? "true" : "false"); break;
        case SEED: printf ("%" PRIu64, *(const uint64_t *)field); break;
        case INTEGER:
        case POSITIVE_INTEGER: printf ("%d", *(const int *)field); break;
        case REAL:
        case POSITIVE_REAL: printf ("%.17g", *(const double *)field); break;
      }
    }
    printf ("%s\n", option->width > 1 ? "]" : "");
  }
}

void
biomc2_config_help (const char *program)
{
  printf ("Usage: %s [CONTROL_FILE | --config FILE] [OPTIONS]\n"
          "       %s --treefile FILE --seqfile FILE [OPTIONS]\n"
          "\nOptions override the control file. Use .yaml or .yml for YAML files.\n"
          "  --print-config               Print resolved YAML and exit\n"
          "  --help                       Show this help\n"
          "  --version                    Show the version\n"
          "  --treefile FILE              Starting NEXUS tree space\n"
          "  --seqfile FILE               NEXUS alignment\n"
          "  --metric dspr|rf|hdist       Distance between adjacent trees\n"
          "  --maxdist N                  Maximum distance (0: equality only)\n"
          "  --nsegments N                Number of candidate segments\n"
          "  --ngen N --nsamples N        Iterations and requested samples\n"
          "  --warmup N --burnin N        Iterations per cycle\n"
          "  --prior true|false           Sample the prior or posterior\n"
          "  --seed UINT64                Reproducible random seed\n"
          "  --rate X --kappa X           Substitution hyperprior means\n"
          "  --distance SHAPE RATE        Distance Gamma hyperprior\n"
          "  --penalty SHAPE RATE         Penalty Gamma hyperprior\n"
          "  --update RATE KAPPA DIST PENALTY\n"
          "  --proposal SPR_INTERVAL UPDATES\n"
          "  --annealing X --mc3 X INTERVAL\n"
          "  --awadhi X CYCLES --minisampler X CYCLES\n", program, program);
}
