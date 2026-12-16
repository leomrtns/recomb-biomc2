# Curupixa integration

The dependency is selected through the standard CMake interfaces described in the build guide. Automatic retrieval follows upstream `main`. Local development and installed-package modes use the source or installation chosen by the caller. All modes require Curupixa's core, runtime and phylogenetics targets. [Build guide](build.md)

## Reused infrastructure

The random-number adapter uses Curupixa's caller-owned random streams. Each independent calculation owns its state, so draws depend on its seed and call order. A stream belongs to one worker at a time. Changes in generator implementation can change a realised MCMC trajectory while retaining the proposal distribution. Preserve the seed, dependency revision, inputs and control file when recording a computational experiment. [Curupixa random streams](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h)

Taxon lookup and empirical frequency adapters retain biomc2's integer-index and weighted-count conventions around Curupixa's implementations. Duplicate taxon keys keep their original index. Frequency sorting retains the deterministic tie rule used when selecting a posterior mode. The adapter contracts and source functions are listed in the source map. [Source map](source-map.md)

Hdist comparisons and approximate dSPR split matching use Curupixa's `crpx_assignment_jv_with_workspace()` with orientation-minimised split costs and zero dummy padding. Each comparison retains its cost matrix and solver storage for reuse. Hdist consumes the minimum total cost. Approximate dSPR also consumes the selected pairs, so assignment tie choices can affect its pruning history. [Curupixa assignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/assignment.h)

Curupixa contexts provide synchronised logging, sticky error state and runtime ownership. biomc2's public execution boundary converts internal failure reporting into a returned status and releases resources created by that execution. Each caller supplies a separate context and working directory for an independent run. [Runtime API](api.md)

## Model-specific implementation

The sampler's topology, incremental likelihood and proposal machinery retain the data and undo information required by the present model. Likelihood proposals modify selected conditional vectors and then commit or restore buffer links. The local unrooted SPR/NNI selection law enters the Metropolis-Hastings transition ratio. An alternative proposal kernel requires its own derivation and validation. [Statistical methods](methods.md)

The splitset distance code records candidate pruned leaves for `recomb_leaves.txt` and posterior summaries. Its assignment tie choices can affect the approximate SPR reconstruction and leaf report. Scalar distance equality alone is therefore insufficient to establish output compatibility across implementations. RF and Hdist also retain their documented biomc2 units and edge conventions. [Distance methods](methods.md)

## Upstream interfaces needed for further reuse

Curupixa already supplies the CMake targets and installed component exports used by the three dependency modes. Further algorithm migration would benefit from the following interfaces and compatibility evidence.

| Area | Required interface or evidence |
| --- | --- |
| Approximate SPR | Expose the pruned-tip mapping or pruning trace with documented tie handling so scalar distances and recombinant-leaf reports can be checked together. |
| Incremental likelihood | Offer prepared partial-likelihood updates with proposal commit/rollback and ownership rules compatible with segment topology changes. |
| Unrooted proposals | Expose selectable unrooted SPR and NNI moves with their forward/reverse proposal probabilities and explicit undo information. |
| NEXUS compatibility | Compare quoted labels, whitespace, comments, translation blocks and malformed-input diagnostics against existing accepted biomc2 inputs before replacing its parser. |

These requirements identify the contracts used by the current sampler and reports. A future migration can validate them with fixed tree pairs, likelihood reference calculations and proposal-balance tests before replacing each component. [Source and method map](source-map.md)

## MIT transition and numerical compatibility

The MIT transition replaces the historical GraphBase-derived local assignment implementation with Curupixa's cached solver. The selected matching among equal-cost optima can change approximate dSPR, candidate pruned leaves and the resulting MCMC trajectory. RF and scalar Hdist retain their metric definitions. A fixed 200-pair synthetic comparison found unchanged RF and Hdist throughout, changes in approximate dSPR for 24 pairs, and changes in candidate-leaf reports for 66 pairs. These figures describe that comparison set. Record the application and Curupixa revisions with analyses.

The line reader is a new stdio implementation preserving its existing CR, LF, final-line and buffer-ownership contract. Historical CvsGui credit is retained in `THANKS`. Dependency licences and incorporated-component notices remain installed with the corresponding libraries.
