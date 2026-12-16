# Posterior outputs

The sampler writes paired topology and distance traces. The summariser reads both files, retains the original multiplicity of duplicate draws and writes weighted posterior summaries as tab-separated values. All derived quantities use the metric recorded in the trace. Use a separate working directory for each analysis.

```sh
biomc2.summarise post.tree post.dist
biomc2.plot breakpoint-profile.tsv recomb_freq.pdf
```

The output schema version is `1`. Column names identify each quantity, and file headers are written for every run. The boundary profile retains its original first eight columns and appends the derived statistics. The R plotting command accepts the extended profile.

## Traces and representative mosaics

| File | Contents |
| --- | --- |
| `post.tree`, `post.dist` | Posterior topology draws and their segment distances, score and shared evolutionary-prior means. Prior-only sampling uses `prior.tree` and `prior.dist`. |
| `mosaicTreeFreq.txt` | Per-segment topology frequencies and estimated mosaic boundaries. |
| `mosaicTrees.tre` | Topologies referenced by the frequency table. |
| `mosaicTrees-MAP.tre` | Segment-wise MAP topologies in their alignment order. |
| `recSequences.txt` | Candidate pruned leaves from approximate SPR comparisons between neighbouring MAP trees. |

The centroid and quantile mosaics describe different summaries of the sampled breakpoint patterns. The segment-wise MAP topology can vary around an uncertain boundary. The posterior count distributions below preserve uncertainty in the number of sampled changes. [Summary methods](methods.md#weighted-posterior-summaries)

## Group and metric conventions

`all` includes every saved draw. `modal` conditions on draws whose breakpoint count equals the posterior mode. When counts have equal highest weight, the smallest count defines the mode. Each group has its own total draw weight, including the multiplicity of compacted draws.

A breakpoint count is the number of candidate boundaries with positive tree distance in a draw. Total distance is the sum of the distances at those boundaries. For `dspr`, the total counts approximate SPR reconstruction steps. RF uses split differences and Hdist uses leaf-membership assignment costs. Binary mode assigns one to each differing boundary, so its total distance equals its breakpoint count. Interpret the outputs in the selected metric's units. [Tree distances](methods.md#tree-distances)

## Boundary profile

`breakpoint-profile.tsv` has one row per candidate boundary and group, ordered by alignment position within each group. A position is the last aligned site to the boundary's left. Boundaries with zero observed changes appear explicitly.

| Column | Meaning |
| --- | --- |
| `group` | `all` or `modal`. |
| `position` | Candidate boundary position in aligned-site coordinates. |
| `weight` | Total saved-draw weight in the group. |
| `break_weight` | Group weight of draws having positive distance at this boundary. |
| `distance_sum` | Weighted sum of the boundary's sampled distances. |
| `modal_count` | Posterior modal breakpoint count used to define the conditional group. |
| `alignment_length` | Number of aligned sites. |
| `metric` | Trace metric, including `binary` for the historical equality model. |
| `break_probability` | `break_weight / weight`. |
| `mean_distance` | `distance_sum / weight`, including zero-distance draws. |
| `mean_distance_given_change` | `distance_sum / break_weight`, or `NA` when `break_weight` is zero. |
| `distance_median` | Weighted median of the boundary distance, including zero draws. |
| `distance_q025`, `distance_q975` | Weighted 2.5% and 97.5% distance quantiles, including zero draws. |
| `schema_version` | Output schema version, currently `1`. |

The conditional mean describes the sampled discrepancy when the boundary changes topology. Its group denominator differs from the unconditional mean. The distance quantiles describe uncertainty in the boundary's discrepancy. The R figure's pooled location intervals describe where regional breakpoint mass lies along the alignment. [Plot interpretation](methods.md#weighted-posterior-summaries)

## Count and total-distance statistics

`posterior-summary.tsv` contains one row for each group and variable. The two variables are `breakpoint_count` and `total_distance`.

| Column | Meaning |
| --- | --- |
| `group`, `variable` | Group selection and sampled quantity. |
| `weight` | Total saved-draw weight in this group. |
| `mean` | Weighted posterior mean. |
| `sd` | Weighted population standard deviation, dividing squared deviations by total weight. |
| `mode` | Highest-weight value, with ties resolved by the smallest value. |
| `minimum`, `maximum` | Smallest and largest sampled values in the group. |
| `q025`, `median`, `q975` | Weighted empirical 2.5%, 50% and 97.5% quantiles. |
| `probability_zero` | Group weight at value zero divided by total group weight. |
| `metric`, `alignment_length`, `schema_version` | Metric, aligned-site count and schema version. |

The standard deviation measures the spread of saved posterior draws. Sampling autocorrelation affects the Monte Carlo precision of the estimated mean and probabilities. A constant conditional breakpoint count can have zero standard deviation while its sampled boundary locations remain uncertain.

## Full empirical distributions

`posterior-distributions.tsv` records the empirical probability mass functions for both variables and groups.

| Column | Meaning |
| --- | --- |
| `group`, `variable` | Group selection and sampled quantity. |
| `value` | Sampled integer value of the selected quantity. |
| `weight` | Original-draw multiplicity at this value within the group. |
| `total_weight` | Total group weight. |
| `probability` | `weight / total_weight`. |
| `metric`, `alignment_length`, `schema_version` | Metric, aligned-site count and schema version. |

Rows enumerate the observed positive-weight integer support in increasing order. They retain the distribution needed to calculate other tail probabilities or decision summaries from the saved draws. For each group and variable, the weights sum to `total_weight` and the probabilities sum to one up to floating-point rounding.

For values sorted in increasing order and total weight $W$, the reported quantile at probability $p$ is the first value whose cumulative weight reaches $\lceil pW\rceil$. This inverse empirical-CDF convention uses duplicate multiplicities and includes sampled zeros. [Hyndman and Fan (1996)](references.md#posterior-descriptive-statistics) · [Source methods](source-map.md#summary_profilec)

## Interpreting a weak boundary signal

A boundary probability near zero reports how often the fitted model changed topology at that location in the saved draws. The alignment's local ability to distinguish trees and resolve a change also matters. Partition reduction based on weak topology information and evaluation of local observability are further statistical questions. The exported probabilities and quantiles provide descriptive posterior evidence for that discussion. [Interpretation and further model work](methods.md#interpretation-and-further-model-work)
