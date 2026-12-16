# biomc2
**biomc2** infers recombination breakpoints in a DNA alignment from changes in phylogenetic topology. The sampler uses a hierarchical Bayesian model with a prior on the distance between neighbouring segment trees. It runs two Metropolis-coupled MCMC chains and reports posterior samples of the mosaic of trees along the alignment.

The model is described in these publications.

- Leonardo de Oliveira Martins, Élcio Leal and Hirohisa Kishino (2008). Phylogenetic Detection of Recombination with a Bayesian Prior on the Distance between Trees. *PLoS ONE* 3(7), e2651. [doi:10.1371/journal.pone.0002651](https://doi.org/10.1371/journal.pone.0002651)
- Leonardo de Oliveira Martins and Hirohisa Kishino (2010). Distribution of distances between topologies and its effect on detection of phylogenetic recombination. *Annals of the Institute of Statistical Mathematics* 62, 145–159. [doi:10.1007/s10463-009-0259-8](https://doi.org/10.1007/s10463-009-0259-8)

Version 2 supports trees spanning multiple 64-bit words and offers RF and Hdist alongside the default approximate dSPR. The likelihood calculation retains the HKY model integrated over exponentially distributed branch lengths.

The Docsify tutorials derive possible faster inference methods, including distance-weighted Viterbi decoding, and ways to reduce candidate partition grids according to topology information. They explain how one retained boundary can represent a recombination distance greater than one, with uncertainty about the individual event locations. These methods are proposed extensions. [Faster inference](docs/inference-alternatives.md) · [Candidate partitions](docs/partition-candidates.md)
## Requirements

| Component | Requirements |
| --- | --- |
| Compile the C executables | CMake 3.16 or later, a C17 compiler and the system maths library |
| Retrieve Curupixa automatically | Git and HTTPS access to its GitHub repository |
| Run the regression tests | Python 3.10 or later |
| Run `biomc2.plot` | **R**, with `Rscript` on `PATH`. The script uses base R. |

The C executables are `biomc2`, `biomc2.summarise`, `biomc2.distance` and `biomc2.sprdist`. The fifth command, `biomc2.plot`, is an R script installed alongside them. With R on `PATH`, the regression suite also verifies PDF generation. Linux and macOS are the intended platforms.

YAML parsing uses LibYAML. CMake discovers an installed development package or automatically retrieves its current upstream source when needed.

## Compile and install

The default build retrieves the latest Curupixa `main` branch through CMake `FetchContent`. No release tag or commit is fixed in the build configuration.

```sh
git clone https://github.com/leomrtns/recomb-biomc2.git
cd recomb-biomc2
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake --parallel 4
(cd build/cmake && ctest --output-on-failure)
cmake --install build/cmake --prefix "$PWD/build/install"
export PATH="$PWD/build/install/bin:$PATH"
```

For development against an existing Curupixa checkout, use the standard FetchContent source override. CMake keeps generated dependency files in the selected build directory.

```sh
cmake -S . -B build/local \
  -DFETCHCONTENT_SOURCE_DIR_CURUPIXA=/absolute/path/to/curupixa
```

For an installed library, enable standard package discovery and supply its prefix when needed.

```sh
cmake -S . -B build/system \
  -DCURUPIXA_USE_SYSTEM=ON \
  -DCMAKE_PREFIX_PATH=/path/to/curupixa-prefix
```

The required Curupixa components are `core`, `runtime` and `phylogenetics`. A parent CMake project can supply these targets directly. `BUILD_SHARED_LIBS` selects static or shared dependency libraries. The detailed build guide covers package discovery, parent projects, installation and debugging. [Build guide](docs/build.md)

### Conda
A local recipe is included in `conda/`. In an environment with conda-build installed, run the following command from the repository root.

```sh
conda build --override-channels -c conda-forge conda
```

The recipe builds the current source directory with CMake and installs the executables under `$PREFIX/bin`. R is a runtime dependency because the package includes `biomc2.plot`. Its tests run the installed programs on the supplied example. Publication to Bioconda is a separate step.
## Run the example
The supplied `example/` contains the alignment, initial tree, control file and a historical posterior sample. Work in a fresh directory so that each run has its own output files. From the repository root, with the installed commands on `PATH`, run the following.

```sh
mkdir example-run
cd example-run
cp ../example/paup.nexus ../example/paup.tre ../example/analysis.yaml .
biomc2 --config analysis.yaml
biomc2.summarise post.tree post.dist
biomc2.plot breakpoint-profile.tsv recomb_freq.pdf
```

The last command runs the R script. Check `Rscript --version` if the shell cannot find its interpreter. To call the source script explicitly, use `Rscript ../scripts/biomc2.plot breakpoint-profile.tsv recomb_freq.pdf`.

To draw the figure from the historical posterior sample without running MCMC, replace the sampler and summariser commands with `biomc2.summarise ../example/post.tree ../example/post.dist`. The final plotting command is the same.
## Sampler input
`biomc2 --config analysis.yaml` reads an aligned DNA dataset and one or more initial trees. The sampler also accepts the positional file form and legacy control files, such as `biomc2 ctrl.biomc2`. Filenames in the configuration are resolved relative to the directory in which the program runs. The alignment and every tree must have the same set of taxon labels.

Settings are resolved from built-in defaults, then the file, then CLI overrides. Use a flat YAML mapping with sequence values for tuple parameters. An explicit `seed` is an unsigned 64-bit value, including deterministic zero.

```yaml
treefile: paup.tre
seqfile: paup.nexus
seed: 1729
metric: dspr
distance: [1, 64]
penalty: [1, 1]
ngen: 10000
nsamples: 100
```

```sh
biomc2 --config analysis.yaml --ngen 20000 --nsamples 200 --seed 12345
biomc2 --config analysis.yaml --seed 12345 --print-config
biomc2 --help
```

`--print-config` writes the resolved YAML settings before opening the alignment or trees. The configuration guide lists all keys, tuple ordering and CLI syntax. [Configuration and CLI](docs/configuration.md)

Curupixa reads the DNA alignment from FASTA or its supported NEXUS `DATA`/`CHARACTERS` matrix format, including quoted labels and labelled interleaved rows. The sampler requires at least four taxa and two aligned sites. Gaps and recognised IUPAC ambiguity codes contribute the corresponding sets of possible states. The adapter retains contiguous NEXUS `CHARSET` metadata and the historical `MISSING=-` convention.

The tree file uses NEXUS format. Trees must be fully bifurcating, with a trifurcation permitted at the root for an unrooted representation. A rooted representation is converted to an unrooted tree internally. The sampler selects an initial tree at random if several are provided. Branch lengths, when present, determine an initial average rate. Otherwise the initial rate is estimated from the alignment.
### Control file
The required entries are `treefile` and `seqfile`. Legacy controls use `name = value`, with comments in NEXUS brackets and case-insensitive parameter names. Quote filenames containing spaces in YAML or legacy controls, and use shell quoting for CLI path arguments. An example minimal legacy control file follows.

```text
treefile = paup.tre
seqfile = paup.nexus
metric = dspr
maxdist = 5
ngen = 10000
nsamples = 100
warmup = 100
burnin = 1000
```

| Parameter | Meaning and default |
| --- | --- |
| `metric` | Tree distance, `dspr` by default. Alternatives are `rf` and `hdist`. |
| `maxdist` | Largest permitted distance between neighbouring trees, in units of the selected metric. The default is the number of taxa minus three. Zero requests the historical binary same/different model. |
| `nsegments` | Number of segments at whose boundaries breakpoints may occur. If omitted, multiple NEXUS `CHARSET` blocks determine the segments. Otherwise the alignment is divided into approximately half as many segments as sites, with a minimum of two. |
| `ngen` | Number of sampling iterations after warm-up and burn-in, default 10000. |
| `nsamples` | Requested number of posterior draws, default 100. Integer thinning determines the actual number, which is recorded in the trace header. |
| `warmup` | Iterations per simulated-annealing warm-up cycle, default 100. There are five cycles. |
| `burnin` | Iterations per burn-in cycle, default 1000. There are five cycles. |
| `prior` | Set to 1 to sample the prior, default 0. |
| `rate`, `kappa` | Means of exponential hyperpriors for average rate and transition/transversion ratio, both default 1. |
| `distance` | Shape and rate of the gamma hyperprior on the segment distance parameter, default `1 1`. |
| `penalty` | Shape and rate of the gamma hyperprior on the distance penalty, default `1 1`. |

The supplied control files also document proposal tuning. `update` supplies four perturbation sizes for rate, kappa, distance parameter and penalty. `proposal` controls the interval between SPR proposals and the number of extra topology update cycles. `annealing` sets the final inverse temperature for warm-up. `mc3` specifies the heated-chain inverse temperature and swap interval. `awadhi` and `minisampler` each take an inverse-temperature factor and a number of internal cycles.
### Tree distances
| Value | Calculation | Interpretation |
| --- | --- | --- |
| `dspr` | Approximate unrooted SPR distance, adapted from the splitset implementation in genefam-dist | The original model's approximation to the number of recombination events between segment trees |
| `rf` | Robinson–Foulds symmetric difference, counting splits present in just one tree | A topology discrepancy in split units. One NNI gives RF = 2. |
| `hdist` | Minimum assignment cost between unmatched splits. A split-pair cost is the smaller Hamming distance across the two orientations. | A discrepancy in leaf-membership units |

RF avoids the assignment calculation. Hdist solves one assignment. Approximate dSPR can require several assignment and pruning rounds. The best choice depends on the size and similarity of the trees. Changing the metric changes the prior and can change the posterior distribution.

Set `maxdist` in the selected distance's units. For example, `metric = rf` with `maxdist = 1` excludes all topology changes. Values above the taxon count can be meaningful for Hdist. RF and Hdist quantify topological discrepancy and require that interpretation when reporting results.

Multiword splits remove the original machine-word limit. Partial likelihoods are rescaled to prevent numerical underflow on large trees. Runtime still depends on the number of taxa and distinct site patterns, as well as the MCMC settings. The likelihood and distance implementations retain working memory between proposals.
## Posterior files
The sampler writes `post.tree` and `post.dist` in the working directory. A prior run writes `prior.tree` and `prior.dist`. Use separate working directories for independent runs.

`post.tree` is a NEXUS file whose trees follow the order of draws and segments in the distance trace. `post.dist` starts with the number of segments, number of stored draws and metric name. Its second line gives boundary positions and the alignment length. Every remaining line contains the iteration, log score, total tree distance, number of breakpoints, prior mean rate and prior kappa. Each `|` introduces a boundary index and the distance at that boundary. The boundary index is zero-based and refers to the second header line.

The ancestral names `nSPR` and `dSPR` remain in parts of the C implementation. The values in a trace use the metric recorded in its header. In the binary model the header records `Metric binary`. The summariser reads historical traces without a metric field as dSPR.
## Summarisation and figures
### `biomc2.summarise`
```sh
biomc2.summarise post.tree post.dist
```

The C summariser reads the posterior and estimates a centroid mosaic and a mosaic based on piecewise breakpoint quantiles. It uses the posterior weights of duplicate draws when calculating probabilities. It also compares neighbouring MAP trees with dSPR to identify candidate recombinant leaves.

| Output | Contents |
| --- | --- |
| `mosaicTreeFreq.txt` | Segment boundaries, frequencies and IDs of the two most frequent trees, estimated mosaic boundaries and breakpoint probability |
| `mosaicTrees.tre` | Relevant topologies, with tree IDs used in `mosaicTreeFreq.txt` |
| `mosaicTrees-MAP.tre` | Topologies along the segment-wise MAP mosaic |
| `recSequences.txt` | Candidate pruned leaves at changes in the MAP mosaic and their totals |
| `breakpoint-profile.tsv` | Posterior weights, breakpoint counts and distance sums for plotting or further analysis |
| `posterior-summary.tsv` | Weighted means, population standard deviations, modes, ranges, quantiles and zero probabilities for breakpoint count and total distance |
| `posterior-distributions.tsv` | Full weighted empirical probability mass functions for breakpoint count and total distance |

Pruned leaves depend on an approximate SPR reconstruction. Several sequences of moves can explain the same pair of trees.

The centroid is the sampled mosaic with minimum weighted total distance to the other sampled mosaics. Ties are resolved using the sampled total tree distance. The piecewise quantile mosaic divides pooled breakpoint mass into as many equal-mass partitions as the modal number of breakpoints, then selects a median boundary for each partition.

The nine columns of `mosaicTreeFreq.txt` are `loc`, `mapfreq`, `maptre`, `map2freq`, `map2tre`, `mapBP`, `mosBP`, `medBP` and `recfreq`. `loc` is the last site of the segment. Tree IDs are one-based. `mapBP` indicates a change between the MAP tree for this segment and the next. The centroid and piecewise median tree IDs appear at their mosaic boundaries in `mosBP` and `medBP`; zero denotes a boundary absent from that estimate. `recfreq` is the posterior probability of a breakpoint at `loc`.

An optional third argument gives a NEXUS file of guide trees. The summariser prints their indices among the posterior topologies, which is useful when comparing inference with simulated truth.
### `biomc2.plot` — base R
```sh
biomc2.plot [breakpoint-profile.tsv] [recomb_freq.pdf]
```

Both arguments are optional. The R script produces a PDF with two panels. The first uses all draws; the second uses draws with the modal breakpoint count. Grey lines show posterior mean tree distance. Blue points show breakpoint probability. Orange bars summarise the central 95% of each equal-mass partition of pooled breakpoint locations, with a diamond at its median. Grey rug marks identify candidate boundaries with no observed breakpoints in that panel.

These intervals describe the pooled breakpoint signal within each partition. Their interpretation depends on how well the posterior separates individual breakpoint regions.

The profile retains its original first eight columns below and can also be read directly by other analysis software.

| Column | Meaning |
| --- | --- |
| `group` | `all` or `modal` |
| `position` | Alignment boundary, expressed as the last site to its left |
| `weight` | Number of original posterior draws in the group |
| `break_weight` | Number of those draws with a breakpoint at this boundary |
| `distance_sum` | Sum of the sampled distances at this boundary |
| `modal_count` | Modal number of breakpoints |
| `alignment_length` | Number of aligned sites |
| `metric` | Metric recorded in the sampler trace |

Divide `break_weight` by `weight` for breakpoint probability, or `distance_sum` by `weight` for posterior mean distance. Conditional groups use their own total weight. Every candidate boundary is included, even if its breakpoint count is zero.

The appended columns are `break_probability`, `mean_distance`, `mean_distance_given_change`, `distance_median`, `distance_q025`, `distance_q975` and `schema_version`. Distance quantiles include zero-distance draws. The conditional mean is `NA` when no draw changes topology at the boundary. Schema version `1` also identifies the global summary and distribution files. Both contain `all` and modal-breakpoint-count groups. [Output schemas and interpretation](docs/outputs.md)

These files describe the saved posterior draws. Interpreting a weak boundary signal also requires considering the alignment's local topology information and ability to locate a change. Tree-space prior normalisation, neighbouring-rate regularisation and information-based partition reduction are further model questions described in the methods guide. [Model interpretation](docs/methods.md#interpretation-and-further-model-work)
## Distance utilities
`biomc2.sprdist tree1 tree2 [dspr|rf|hdist]` compares two NEXUS sets of trees on the same labelled tips. It prints a distance histogram weighted by observed tree frequencies. The default is dSPR, which also writes candidate recombinant-leaf frequencies to `recomb_leaves.txt`.

`biomc2.distance tree_file number_of_replicates` generates trees by applying random SPR moves. It reports the number applied, estimated dSPR and half the RF symmetric difference. The resulting trees are written to `spr.trees`.
## Sampling compatibility

NNI acceptance now includes the reverse/forward probability correction supplied by Curupixa. Earlier zero-correction NNI updates can be asymmetric, so saved trajectories can change with the same seed and inputs. Record both repository revisions with scientific results. [Correction and model details](docs/methods.md#metropolis-updates)

## Development checks
`(cd build/cmake && ctest --output-on-failure)` exercises the example posterior and all three sampler metrics, including trees across the 64-bit boundary. It compares cached and full likelihoods against an independent reference calculation, including accepted and rejected proposals. With R on `PATH`, it also generates a figure.

The docsify site under `docs` describes the statistical methods, runtime API, Curupixa integration and implementation modules. It can be served with `python3 -m http.server --directory docs 8000`. [Developer documentation](docs/README.md)

For a debug build with GCC or Clang, pass `-DCMAKE_C_FLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer"` and `-DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"`. Numerical rescaling is required for large-tree likelihoods. Optimisation flags that discard IEEE floating-point semantics, such as `-ffast-math`, need separate validation.
## Licence
biomc2 is distributed under the MIT License. See `COPYING` for the full terms. Curupixa and libyaml also use MIT project licences, and their dependency attribution notices are retained.
