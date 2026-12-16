# biomc2

biomc2 detects changes in phylogenetic topology along an aligned DNA dataset. Its hierarchical Bayesian model represents the alignment as a mosaic of unrooted trees and puts a prior on the distance between neighbouring trees. Metropolis-coupled chains sample the mosaic and its substitution and distance parameters. The scientific model and implementation conventions are described in the methods guide. [Statistical methods](methods.md)

The command-line programs sample the model, summarise posterior draws, compare tree sets and generate random SPR comparisons. The R command draws breakpoint profiles from the summariser's TSV output. The repository README documents input and output formats and the worked example. [Command-line reference](https://github.com/leomrtns/recomb-biomc2/blob/main/README.md)

The sampler reads a flat YAML configuration or legacy controls and accepts explicit CLI overrides. The summariser exports boundary probabilities and distance quantiles together with global descriptive statistics and complete weighted count distributions. [Configuration and CLI](configuration.md) · [Posterior outputs](outputs.md)

Two tutorials develop possible future inference and preprocessing methods. They derive distance-weighted Viterbi and posterior recursions, discuss tree-space normalisation and neighbouring rate regularisation, and construct candidate partition grids from topology information. Coarse grids can preserve a recombination distance greater than one across a retained boundary while leaving the individual event locations unresolved. These are proposed extensions. [Faster inference](inference-alternatives.md) · [Candidate partitions](partition-candidates.md)

Development uses CMake and the current Curupixa `main` branch. The same dependency interface accepts a shared local checkout or an installed CMake package. Curupixa provides reusable runtime and algorithm support. The migration guide records where the sampler retains its own representation or algorithm because posterior sampling and output semantics depend on it. [Build guide](build.md) · [Curupixa integration](curupixa.md)

```mermaid
flowchart LR
    A[NEXUS alignment and trees] --> B[Sampler]
    C[Control parameters] --> B
    B --> D[Posterior trees and distance trace]
    D --> E[Summariser]
    E --> F[Mosaic estimates and breakpoint profile]
    F --> G[R PDF figure]
```

Each implementation module has an entry in the source map, including its method inventory, ownership conventions and technical role. Mathematical details and references are maintained together so that an implementation change can be checked against its statistical assumptions. [Source and method map](source-map.md) · [References](references.md)

To read these pages locally, serve the `docs` directory and open its HTTP address in a browser. Docsify renders Markdown, KaTeX equations and Mermaid diagrams. GitHub Pages can publish the repository's `docs` directory directly.

```sh
python3 -m http.server --directory docs 8000
```

The application is distributed under the MIT licence. Source files retain author attribution. Curupixa and libyaml use MIT project licences with their incorporated third-party notices. [biomc2 licence](https://github.com/leomrtns/recomb-biomc2/blob/main/COPYING) · [Curupixa licence](https://github.com/leomrtns/curupixa/blob/main/LICENSE)
