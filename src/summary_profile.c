/* Copyright (C) 2006, 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * See COPYING for the full MIT License terms. */
/*! \file summary_profile.c
 * \brief Export weighted posterior breakpoint profiles and count distributions.
 *
 * Every compact draw contributes its original multiplicity. Quantiles use the
 * generalised inverse empirical CDF, with no interpolation between integer
 * distances. Intervals describe posterior spread. Monte Carlo precision needs
 * temporal diagnostics computed from the original chain order.
 * Reference: Hyndman and Fan (1996), The American Statistician 50, 361-365,
 * doi:10.1080/00031305.1996.10473566, empirical inverse-CDF convention (type 1).
 */

#include "summary.h"

#define SUMMARY_SCHEMA_VERSION 1

typedef struct {
  empfreq frequencies;
  long long weight, sum, positive_weight;
  int mode;
  double mean, sd;
} posterior_distribution;

typedef struct {
  int position;
  const int *distances;
} profile_boundary;

/*! \brief Order integer support points by value without subtracting them. */
static int
compare_posterior_value (const void *left, const void *right)
{
  const empfreq_element *a = left, *b = right;
  return (a->idx > b->idx) - (a->idx < b->idx);
}

/*! \brief Order retained and zero-count boundaries by alignment coordinate. */
static int
compare_profile_boundary (const void *left, const void *right)
{
  const profile_boundary *a = left, *b = right;
  return (a->position > b->position) - (a->position < b->position);
}

/*! \brief Aggregate a nonnegative integer posterior with compact multiplicities.
 * Modal groups condition on the original sample's breakpoint count. NULL values
 * represent the zero distance of a boundary absent from every draw. Curupixa's
 * histogram aggregator combines equal values, after which support is sorted for
 * CDF evaluation. The population standard deviation divides by total weight.
 * Time is O(draws log draws), storage O(draws). */
static posterior_distribution
make_posterior_distribution (summary sm, const int *values, bool modal)
{
  int count = 0, modal_count = sm->nCOP_freq->i[0].idx;
  int *selected = biomc2_malloc ((size_t)sm->n_samples * sizeof *selected);
  int *weights = biomc2_malloc ((size_t)sm->n_samples * sizeof *weights);
  for (int i = 0; i < sm->n_samples; i++) {
    if (modal && sm->nCOP[i] != modal_count) continue;
    if ((values && values[i] < 0) || sm->w_sample[i] < 1)
      biomc2_error ("invalid nonnegative posterior value or sample multiplicity");
    selected[count] = values ? values[i] : 0;
    weights[count++] = sm->w_sample[i];
  }
  if (!count) biomc2_error ("posterior group contains no draws");
  posterior_distribution distribution = {0};
  distribution.frequencies = new_empfreq_from_int_weighted (selected, count, weights);
  free (selected);
  free (weights);
  empfreq frequencies = distribution.frequencies;
  int maximum_frequency = -1;
  for (int i = 0; i < frequencies->n; i++) {
    empfreq_element entry = frequencies->i[i];
    distribution.weight += entry.freq;
    distribution.sum += (long long)entry.idx * entry.freq;
    if (entry.idx > 0) distribution.positive_weight += entry.freq;
    if (entry.freq > maximum_frequency ||
        (entry.freq == maximum_frequency && entry.idx < distribution.mode)) {
      distribution.mode = entry.idx;
      maximum_frequency = entry.freq;
    }
  }
  qsort (frequencies->i, (size_t)frequencies->n, sizeof *frequencies->i, compare_posterior_value);
  distribution.mean = (double)distribution.sum / (double)distribution.weight;
  double squared_deviations = 0.;
  for (int i = 0; i < frequencies->n; i++) {
    double difference = (double)frequencies->i[i].idx - distribution.mean;
    squared_deviations += frequencies->i[i].freq * difference * difference;
  }
  distribution.sd = sqrt (squared_deviations / (double)distribution.weight);
  return distribution;
}

/*! \brief Return the smallest integer whose cumulative mass reaches p.
 * For p=numerator/denominator, the rank is ceil(p * total weight), counting
 * repeated draws. Integer arithmetic makes the median and 1/40,39/40 tails
 * exact even when p * weight is an integer. Zeros participate in the CDF. */
static int
posterior_quantile (const posterior_distribution *distribution, unsigned int numerator,
                    unsigned int denominator)
{
  long long rank = (distribution->weight * numerator + denominator - 1) / denominator;
  long long cumulative = 0;
  empfreq frequencies = distribution->frequencies;
  for (int i = 0; i < frequencies->n; i++) {
    cumulative += frequencies->i[i].freq;
    if (cumulative >= rank) return frequencies->i[i].idx;
  }
  return frequencies->i[frequencies->n - 1].idx;
}

/*! \brief Write the legacy profile fields followed by derived posterior values.
 * The first eight columns retain their names and meanings. Conditional mean
 * distance is NA when no retained draw changes topology at this boundary. */
static void
write_profile_boundary (FILE *out, summary sm, const profile_boundary *boundary, bool modal)
{
  posterior_distribution distribution = make_posterior_distribution (sm, boundary->distances, modal);
  fprintf (out, "%s\t%d\t%lld\t%lld\t%lld\t%d\t%d\t%s\t%.17g\t%.17g\t",
           modal ? "modal" : "all", boundary->position, distribution.weight,
           distribution.positive_weight, distribution.sum, sm->nCOP_freq->i[0].idx,
           sm->n_sites, sm->metric,
           (double)distribution.positive_weight / (double)distribution.weight, distribution.mean);
  if (distribution.positive_weight)
    fprintf (out, "%.17g", (double)distribution.sum / (double)distribution.positive_weight);
  else fprintf (out, "NA");
  fprintf (out, "\t%d\t%d\t%d\t%d\n", posterior_quantile (&distribution, 1, 2),
           posterior_quantile (&distribution, 1, 40), posterior_quantile (&distribution, 39, 40),
           SUMMARY_SCHEMA_VERSION);
  del_empfreq (distribution.frequencies);
}

/*! \brief Export all candidate boundaries in ascending coordinate order.
 * Retain zero-count candidates removed during summary compaction. Both groups
 * include those zeros, while modal probabilities condition on the modal total
 * breakpoint count. Complexity is O(boundaries * draws log draws). */
void
write_breakpoint_profile (summary sm)
{
  FILE *out = biomc2_fopen ("breakpoint-profile.tsv", "w");
  fprintf (out, "group\tposition\tweight\tbreak_weight\tdistance_sum\tmodal_count\talignment_length\tmetric"
           "\tbreak_probability\tmean_distance\tmean_distance_given_change\tdistance_median"
           "\tdistance_q025\tdistance_q975\tschema_version\n");
  int count = sm->n_coldspot + sm->n_segments - 1;
  profile_boundary *boundaries = biomc2_malloc ((size_t)count * sizeof *boundaries);
  for (int i = 0; i < sm->n_coldspot; i++)
    boundaries[i] = (profile_boundary){sm->coldspot[i], NULL};
  for (int i = 0; i < sm->n_segments - 1; i++)
    boundaries[sm->n_coldspot + i] = (profile_boundary){sm->breakpoint[i], sm->dSPR[i]};
  qsort (boundaries, (size_t)count, sizeof *boundaries, compare_profile_boundary);
  for (int group = 0; group < 2; group++)
    for (int i = 0; i < count; i++) write_profile_boundary (out, sm, &boundaries[i], group != 0);
  free (boundaries);
  fclose (out);
}

/*! \brief Write posterior spread and the complete weighted integer distribution.
 * The interval endpoints are inverse-CDF 2.5% and 97.5% quantiles. Modes use the
 * smallest value when frequencies tie. The summaries retain zero-count draws,
 * with units recorded by variable and metric. Effective sample-size and
 * Monte Carlo error estimates require temporal analysis beyond the histogram. */
static void
write_posterior_distribution (FILE *statistics, FILE *histogram, summary sm,
                              const char *variable, const int *values, bool modal)
{
  posterior_distribution distribution = make_posterior_distribution (sm, values, modal);
  empfreq frequencies = distribution.frequencies;
  fprintf (statistics, "%s\t%s\t%lld\t%.17g\t%.17g\t%d\t%d\t%d\t%d\t%d\t%d\t%.17g\t%s\t%d\t%d\n",
           modal ? "modal" : "all", variable, distribution.weight, distribution.mean, distribution.sd,
           distribution.mode, frequencies->min, posterior_quantile (&distribution, 1, 40),
           posterior_quantile (&distribution, 1, 2), posterior_quantile (&distribution, 39, 40),
           frequencies->max,
           (double)(distribution.weight - distribution.positive_weight) / (double)distribution.weight,
           sm->metric, sm->n_sites, SUMMARY_SCHEMA_VERSION);
  for (int i = 0; i < frequencies->n; i++)
    fprintf (histogram, "%s\t%s\t%d\t%d\t%lld\t%.17g\t%s\t%d\t%d\n",
             modal ? "modal" : "all", variable, frequencies->i[i].idx, frequencies->i[i].freq,
             distribution.weight, (double)frequencies->i[i].freq / (double)distribution.weight,
             sm->metric, sm->n_sites, SUMMARY_SCHEMA_VERSION);
  del_empfreq (distribution.frequencies);
}

/*! \brief Export global breakpoint-count and total tree-distance summaries.
 * nCOP and nSPR are compact-draw arrays with multiplicities in w_sample. Raw
 * chronological hyperparameter arrays have different ownership and indexing.
 * This exporter uses the compact integer fields to preserve their weights. */
void
write_posterior_summaries (summary sm)
{
  FILE *statistics = biomc2_fopen ("posterior-summary.tsv", "w");
  FILE *histogram = biomc2_fopen ("posterior-distributions.tsv", "w");
  fprintf (statistics, "group\tvariable\tweight\tmean\tsd\tmode\tminimum\tq025\tmedian\tq975\tmaximum"
           "\tprobability_zero\tmetric\talignment_length\tschema_version\n");
  fprintf (histogram, "group\tvariable\tvalue\tweight\ttotal_weight\tprobability\tmetric"
           "\talignment_length\tschema_version\n");
  for (int group = 0; group < 2; group++) {
    write_posterior_distribution (statistics, histogram, sm, "breakpoint_count", sm->nCOP, group != 0);
    write_posterior_distribution (statistics, histogram, sm, "total_distance", sm->nSPR, group != 0);
  }
  fclose (statistics);
  fclose (histogram);
}
