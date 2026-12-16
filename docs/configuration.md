# Configuration and command-line options

The sampler accepts a YAML configuration, the historical `name = value` control format, or explicit command-line options. Configuration precedence is built-in defaults, then the selected file, then command-line overrides. Use the same option names as the file's parameter names.

## Run an analysis

Start from a fresh directory containing the input alignment and trees. The supplied YAML example uses the same data as the legacy control file.

```sh
mkdir example-run
cd example-run
cp ../example/paup.nexus ../example/paup.tre ../example/analysis.yaml .
biomc2 --config analysis.yaml
biomc2.summarise post.tree post.dist
```

The positional file form is also accepted.

```sh
biomc2 analysis.yaml
biomc2 ctrl.biomc2
```

Relative input paths are resolved from the analysis working directory, including the tree and sequence paths inside the configuration. In the C API, the execution directory supplies that base. Output files are created there too. [Runtime API](api.md)

## YAML values

The configuration is a flat mapping within a single YAML document. Scalars hold filenames, metric names, numbers and the prior-only boolean. Inline or block sequence values hold the existing tuple parameters. Quoted YAML strings can contain spaces. `prior` accepts `true`/`false` or `0`/`1`. Unknown and duplicate YAML keys produce diagnostics.

```yaml
treefile: "initial trees.tre"
seqfile: alignment.nexus
seed: 1729
metric: dspr
nsegments: 64
maxdist: 5
ngen: 10000
nsamples: 100
warmup: 100
burnin: 1000
prior: false
distance: [1, 64]
penalty: [1, 1]
update: [1, 1, 1, 1]
proposal: [10, 2]
annealing: 2.0
mc3: [0.6, 1]
awadhi: [0.9, 5]
minisampler: [0.9, 5]
```

| Key | Meaning |
| --- | --- |
| `treefile`, `seqfile` | Required initial NEXUS trees and aligned DNA input. |
| `seed` | Unsigned 64-bit decimal seed. An explicit value, including zero, selects a reproducible stream. |
| `metric` | `dspr`, `rf` or `hdist`. |
| `maxdist` | Maximum permitted distance in the selected metric's units. Zero selects the historical binary equality model. |
| `nsegments` | Candidate segment count. Overrides input CHARSET boundaries when supplied. |
| `ngen`, `nsamples` | Saved-sampling iteration count and requested posterior sample count. Integer thinning determines the realised count. |
| `warmup`, `burnin` | Iterations per cycle, with five cycles in each stage. |
| `prior` | Prior-only sampling when true, posterior sampling when false. |
| `rate`, `kappa` | Means of exponential hyperpriors on the shared rate and κ means. |
| `distance`, `penalty` | Two-element gamma shape/rate sequences. |
| `update` | Four proposal widths ordered as rate, κ, distance parameter and penalty. |
| `proposal` | Two values giving the SPR proposal interval and extra topology-update cycles. |
| `annealing` | Final inverse temperature for simulated-annealing warm-up. `anneal` is an alias. |
| `mc3` | Heated-chain inverse temperature and swap interval. |
| `awadhi` | Intermediate inverse-temperature factor and cycle count for compound topology/boundary moves. |
| `minisampler` | Intermediate inverse-temperature factor and cycle count for within-block topology updates. |

The sampler's mathematical parameterisation and proposal meanings are described in the methods guide. Tuning parameters influence mixing and computational work. [Statistical methods](methods.md)

## Command-line overrides

Pass a key after `--` and provide its scalar or tuple values as arguments. Shell quoting keeps a filename containing spaces in one argument.

```sh
biomc2 --config analysis.yaml --ngen 20000 --nsamples 200 --seed 12345
biomc2 --treefile "initial trees.tre" --seqfile alignment.nexus \
  --metric dspr --distance 1 128 --penalty 1 1
```

Tuple options consume their documented number of values. The first value may follow an equals sign, as in `--distance=1 128`. YAML sequences provide the same values in a configuration file.

| Option | Action |
| --- | --- |
| `--config FILE` | Select one configuration file. |
| `--KEY VALUE...` | Override a named sampler parameter. |
| `--seed VALUE` | Override the file seed for this execution. |
| `--help` | Display usage and supported options. |
| `--version` | Display the program version. |
| `--print-config` | Print the resolved configuration as YAML for inspection. |

These information options apply to the sampler command. `--print-config` resolves file settings and CLI overrides before opening the alignment or tree files. Input-independent parameter bounds are applied when printing. Input-dependent defaults appear as `nsegments: 0` and `maxdist: -1`, selecting automatic segmentation and the taxon-derived maximum distance. Save its output with analysis inputs and the actual Curupixa revision to record the requested setup.

Standalone `biomc2 --print-config` prints a YAML template of the defaults and omits absent input paths. Both `treefile` and `seqfile` are required when executing an analysis.

```sh
biomc2 --config analysis.yaml --ngen 20000 --seed 12345 --print-config
```

An omitted seed inherits the run or C API context's seed policy. An explicitly supplied configuration or CLI seed, including zero, is deterministic. The same seed must be interpreted with the generator, software revision, inputs and parameter settings. [Runtime repeatability](api.md#concurrency-and-repeatability)

## Historical controls

Legacy control files retain case-insensitive `name = value` entries and bracketed NEXUS comments. Single- or double-quoted paths can contain spaces, brackets and `#`. Backslash escapes preserve an enclosing quote or backslash inside a quoted path. The original tuple syntax is whitespace-separated, such as `distance = 1 64`. Configuration filenames ending in `.yaml` or `.yml`, case-insensitively, select YAML parsing. Other filenames select the legacy parser.

```text
treefile = paup.tre
seqfile = paup.nexus
metric = dspr
distance = 1 64
penalty = 1 1
ngen = 10000
nsamples = 100
```
