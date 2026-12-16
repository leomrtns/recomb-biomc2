# Curupixa integration

The dependency is selected through the standard CMake interfaces described in the build guide. Automatic retrieval follows upstream `main`. Local development and installed-package modes use the source or installation chosen by the caller. All modes require Curupixa's core, runtime and phylogenetics targets. [Build guide](build.md)

## Reused infrastructure

The random-number adapter uses Curupixa's caller-owned random streams. Each independent calculation owns its state, so draws depend on its seed and call order. A stream belongs to one worker at a time. Changes in generator implementation can change a realised MCMC trajectory while retaining the proposal distribution. Preserve the seed, dependency revision, inputs and control file when recording a computational experiment. [Curupixa random streams](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h)

Taxon lookup and empirical frequency adapters retain biomc2's integer-index and weighted-count conventions around Curupixa's implementations. Duplicate taxon keys keep their original index. Frequency sorting retains the deterministic tie rule used when selecting a posterior mode. The adapter contracts and source functions are listed in the source map. [Source map](source-map.md)

Hdist comparisons and approximate dSPR split matching use Curupixa's `crpx_assignment_jv_with_workspace()` with orientation-minimised split costs and zero dummy padding. Each comparison retains its cost matrix and solver storage for reuse. Hdist consumes the minimum total cost. Approximate dSPR also consumes the selected pairs, so assignment tie choices can affect its pruning history. [Curupixa assignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/assignment.h)

Curupixa contexts provide synchronised logging, sticky error state and runtime ownership. biomc2's public execution boundary converts internal failure reporting into a returned status and releases resources created by that execution. Each caller supplies a separate context and working directory for an independent run. [Runtime API](api.md)

## Model-specific implementation

The sampler retains its mosaic, evolutionary parameters, scalar acceptance bookkeeping and existing candidate-selection law. Numerical likelihoods now use Curupixa sessions, while a stable-ID canonical-tree bridge stages topology edits. The application explicitly enables edit journals and incremental numerical banks. Curupixa's ordinary callers keep their existing defaults. Structural proposals apply the already selected unrooted move and return an inverse descriptor, retaining candidate draws while supplying explicit reverse accounting. NNI acceptance uses the corrected auxiliary Hastings factor, which can change seeded trajectories compared with earlier releases. [Session and edit lifecycles](https://github.com/leomrtns/curupixa/blob/main/docs/optional-analyses.md)

Alignment parsing and exact pattern compression use Curupixa. The adapter selects contiguous CHARSET capture and historical missing/gap compatibility, retains the upstream alignment and obtains original-site mappings and pattern counts. It converts upstream half-open intervals back to biomc2's existing endpoint convention. The documented CHARSET cut offset is preserved. [Coordinate conventions](partition-candidates.md)

Distance comparisons borrow packed clades in the existing shared taxon order. Curupixa owns RF, Hdist and dSPR computation and original-taxon trace recording. The explicit `CRPX_SPR_COMPARE_DSPR_BIOMC2` policy preserves biomc2's pruning order and cached-assignment conventions. A compatibility round with no original taxa can affect the scalar distance while contributing no recorded trace step. Leaf reports consume the trace's original indices. [Distance methods](methods.md#tree-distances)

## Implemented infrastructure and proposed inference engines

The edit, likelihood-session, pruning-trace and metadata interfaces are implemented upstream and available through the existing phylogenetics target. They use explicit caller-owned handles and runtime policies. The public context API and configuration defaults retain their existing entry points. [Source and method map](source-map.md)

The Viterbi, forward–backward, neighbouring-rate and candidate-grid designs remain proposals in the development tutorials. The new primitives support further implementation and validation of those designs. End-to-end acceleration still depends on topology staging, mapping and the numerical dependency closure. Whole-adjacency validation can cost linear time even when a numerical trial touches fewer nodes. [Inference alternatives](inference-alternatives.md) · [Candidate partitions](partition-candidates.md)
