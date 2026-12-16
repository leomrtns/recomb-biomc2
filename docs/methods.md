# Statistical and computational methods

The sampler represents an aligned DNA sequence by a mosaic of unrooted, bifurcating trees. Candidate boundaries divide the alignment into fixed segments. Adjacent segments with identical topology can share one linked topology object, while their substitution parameters and site-pattern weights remain separate. A breakpoint is a boundary whose neighbouring trees differ. The inferential model and the motivation for a prior on tree distance are developed by Martins, Leal and Kishino (2008) and Martins and Kishino (2010). [References](references.md)

## Data and state

Let $Y_s$ be the observations in segment $s$, $T_s$ its topology, $r_s$ its mean branch length and $\kappa_s$ its transition/transversion parameter. Write $d_s=d(T_s,T_{s+1})$ for the chosen tree discrepancy. Each candidate boundary also has a distance parameter $\lambda_s$ and a positive penalty $\eta_s$. The mean branch length $r_s$ and the distance parameter $\lambda_s$ are distinct quantities in the implementation.

```mermaid
flowchart LR
  A[Aligned DNA and initial trees] --> B[Candidate segments and pattern weights]
  B --> C[Segment likelihoods]
  D[Adjacent tree distances] --> E[Boundary prior factors]
  C --> F[Coupled MCMC chains]
  E --> F
  F --> G[Cold-chain topology and distance traces]
  G --> H[Weighted mosaics and breakpoint profiles]
```

The parser requires at least four taxa and two aligned sites. All trees and the alignment must contain the same taxon labels. NEXUS `CHARSET` blocks can define the segments. Otherwise `nsegments` specifies a regular partition, or the default is approximately half the number of sites. The stored boundary is the last alignment position to its left.

`store_chain_data_site_pattern()` obtains exact pattern identities and original-column mappings from the retained Curupixa alignment. `initialize_phylogeny_idx_fixed_size()` then builds each segment's list of represented patterns and their occurrence counts. Compression preserves segment membership through `site_pattern`, so a pattern occurring in two segments contributes independently with the parameters of each segment. Empirical equilibrium frequencies are pooled from the alignment's state indicators and normalised. Bases with a pooled count below one receive the historical value 0.5 before normalisation. An ambiguous symbol contributes an indicator for every permitted state.

## HKY transitions and branch integration

The four states are ordered A, C, G, T. For stationary frequencies $\pi$, define $\pi_R=\pi_A+\pi_G$ and $\pi_Y=\pi_C+\pi_T$. Before normalisation, the HKY generator has off-diagonal entries $q_{ij}=\kappa\pi_j$ for transitions A↔G and C↔T, and $q_{ij}=\pi_j$ for transversions. Dividing by

$$
D=2\left[\kappa(\pi_A\pi_G+\pi_C\pi_T)+\pi_R\pi_Y\right]
$$

sets its stationary mean substitution rate to one. Its diagonal entries are the negative row sums. Branch lengths are therefore measured in expected substitutions per site. [Hasegawa, Kishino and Yano (1985)](references.md#substitution-and-likelihood)

For this normalized generator, the nonnegative decay rates can be expressed as

$$
a_0=0,\qquad a_1=D^{-1},\qquad
a_2=(\kappa\pi_R+\pi_Y)/D,\qquad
a_3=(\kappa\pi_Y+\pi_R)/D.
$$

Curupixa constructs the immutable HKY model and its transition kernel. The compatibility wrappers stage proposed kappa and rate separately from accepted segment values. Given $P(t)=e^{Qt}=\sum_k\Pi_k e^{-a_kt}$ and an exponential branch length with mean $r$, `update_Q_matrix()` evaluates

$$
\bar P(r)
=\int_0^\infty P(t)r^{-1}e^{-t/r}\,dt
=\sum_k\frac{\Pi_k}{1+a_kr}.
$$

The implementation applies this averaged transition to every edge of a segment tree. The branch prior is integrated independently across edges and sites, conditional on the segment parameters. For a repeated pattern of weight $w$, its contribution is $w\log L$. Averaging one transition per edge computes the sitewise model described in the original paper. The canonical adapter uses a degree-three internal root with the observed outgroup retained as a leaf, so each of the $2n-3$ unrooted edges receives one averaged transition. [Martins, Leal and Kishino (2008)](references.md#recombination-model)

## Pruning, scaling and cached likelihoods

For a pattern $h$ and a parent state $i$, an internal partial likelihood combines its two descendant messages as

$$
L_v(i,h)=
\left[\sum_j\bar P_{ij}L_{\ell}(j,h)\right]
\left[\sum_k\bar P_{ik}L_{r}(k,h)\right].
$$

Leaf entries are zero or one according to the observed nucleotide or ambiguity set. Curupixa performs scaled pruning and accumulates per-pattern log scales. Multiplicity-weighted log likelihoods are summed across patterns and segments. This is Felsenstein's recursion with explicit numerical scaling. [Felsenstein (1981)](references.md#substitution-and-likelihood)

Each segment lazily owns a canonical tree, immutable data, an enabled edit journal and an explicitly enabled incremental likelihood session. The first evaluation establishes a numerical baseline. Later evaluations stage actual canonical connectivity, compute the affected dependency closure and prepare a trial. Commit/reject closes that numerical transaction. Changing rate or kappa changes the transition model and can require full segment recalculation. The sampler's outer accepted/current/proposed scalar scores retain their earlier semantics independently of the numerical cache baseline. [Upstream session lifecycle](https://github.com/leomrtns/curupixa/blob/main/docs/optional-analyses.md)

`swap_likelihood()` and `unswap_likelihood()` retain compatibility selectors for topology-block bookkeeping. Internal numerical partial banks live upstream, while tip indicators preserve every represented observation and integer multiplicity. The independent long-double reference tests full, cached and remapped proposals, acceptance and rejection.

With four states, full pruning takes $O(nH)$ work for $n$ taxa and $H$ represented patterns. Accepted/trial banks require storage proportional to nodes and patterns. Local edits can update fewer nodes, while broad changes retain full-tree work as the worst case. Canonical-tree staging currently validates whole adjacency, so incremental numerical work alone does not establish sublinear end-to-end proposal cost.

## Tree distances

Each internal unrooted edge defines a split of the taxon set. Multiword bit vectors store these splits using $\lceil n/64\rceil$ words, so trees can cross machine-word boundaries. Canonicalisation chooses one orientation of each split and comparison ignores the arbitrary root representation.

| `metric` | Implemented discrepancy | Units |
| --- | --- | --- |
| `dspr` | Greedy split disagreement, assignment and pruning procedure | Approximate number of pruning rounds |
| `rf` | Number of splits present in exactly one tree | Split units |
| `hdist` | Minimum assignment cost between unmatched splits | Leaf-membership differences |

For RF, if $S_1$ and $S_2$ are the split sets, $d_{\rm RF}=|S_1\triangle S_2|$. One unrooted NNI on a resolved tree has RF distance two. The historical `rfdistance` field and the last column of `biomc2.distance` use half this value. [Robinson and Foulds (1981)](references.md#tree-comparison)

For the assignment discrepancy, the cost between bitsets $A$ and $B$ is

$$
c(A,B)=\min\{|A\triangle B|,\ n-|A\triangle B|\}.
$$

The packed Curupixa Hdist comparison removes shared splits, builds these integer-valued costs and solves the minimum-cost bipartite assignment with its reusable Jonker–Volgenant workspace. The square matrix retains the historical zero dummy-edge cost. Ordinary bifurcating trees on the same taxa have equal numbers of splits. Each comparison workspace caches the matrix and solver scratch. Assignment takes cubic time in the number of unmatched splits and quadratic cost-matrix storage. Hdist consumes the minimum total, so tied optimal pairings produce the same scalar result. The interpretation is a matching discrepancy in leaf membership. [Jonker and Volgenant (1987)](references.md#tree-comparison)

The packed Curupixa dSPR comparison repeatedly removes shared splits, compresses common cherries, matches remaining disagreements, selects a small disagreement to prune, and repeats. A configured cutoff can stop the calculation once the result exceeds the permitted distance. Candidate recombinant leaves are recorded while pruning. Different minimum-cost matches can lead to different pruning histories. This greedy procedure should be reported as an approximate dSPR reconstruction. `maxdist=0` uses equality alone, assigning zero to equal topologies and one to unequal topologies.

The distance choice enters the prior. RF and Hdist therefore change both the numerical units of `maxdist` and the statistical model. A discrepancy between trees may have several possible SPR explanations, so a recorded pruned taxon is a candidate sequence implicated by this reconstruction.

## Boundary distance factors and hierarchy

The finite-support distance factor implemented by `lnTruncate()` is

$$
g(d\mid\lambda,w,M)
=\frac{\exp\{w[d\log\lambda-\lambda-\log(d!)]\}}
 {Z(\lambda,w,M)},\qquad
Z(\lambda,w,M)=\sum_{j=0}^{M}
\exp\{w[j\log\lambda-\lambda-\log(j!)]\},
$$

where $w=1+\eta$, $M$ is the permitted maximum distance and `WEIGHT` is one. The penalty sharpens the distance distribution by exponentiating the Poisson mass before truncation and normalisation. `initialize_poisson_chain_data()` caches $\log(j!)$, and updates to either $\lambda$ or $\eta$ recalculate the finite normaliser. The gamma hyperparameters use shape and rate, with initial values $\alpha/\beta$.

The substitution updates use exponential priors for segment $r_s$ and $\kappa_s$, with shared means `prior_rate` and `prior_kappa`. Those shared means in turn receive exponential hyperpriors controlled by `rate` and `kappa` in the control file. Boundary $\lambda_s$ and $\eta_s$ receive gamma hyperpriors specified by `distance` and `penalty`. The local topology-ratio functions cancel distance-factor terms which are unchanged between the proposed and current states.

The scalar normaliser above sums over distance values. A probability model on neighbouring trees needs its normalisation over the trees available at each distance. For example, a conditional model for the next tree given a reference tree $T$ would use a distance penalty $F(d;\lambda,w)$ and counts $N_T(d)$ of trees at distance $d$, with normaliser

$$
Z_{\mathrm{trees}}(T,\lambda,w)
=\sum_{T'} F\!\left(d(T,T');\lambda,w\right)
=\sum_d N_T(d)F(d;\lambda,w).
$$

Tree-space multiplicities and their dependence on the reference topology therefore matter when interpreting the legacy factor as a topology prior. A joint mosaic prior requires normalisation over the allowed tree sequences. The current scalar calculation supplies the implemented penalty convention. The tree-space normalisation is an unresolved model question. [Martins and Kishino (2010)](references.md#recombination-model)

`full_likelihood()` supplies the historical scalar score written in the distance trace and used in chain swapping. Its expression omits the `prior_kappa` terms present in `proposal_update_prior_kappa()` and uses a separate rate-prior expression. The existing regression suite validates parsing, distances, likelihood caching and output consistency. The complete stationary distribution therefore needs a separate scientific audit of the score and swap expressions. [Score implementation](https://github.com/leomrtns/recomb-biomc2/blob/main/src/update_chain_params.c)

## Metropolis updates

`acceptance_probability_bayesian()` accepts when $\log U<A+H$, where $U$ is uniform in $[0,1)$, $A$ is the inverse-temperature-scaled log target ratio, and $H$ is the log reverse/forward proposal ratio. This implements $\min(1,\exp(A+H))$ without explicitly exponentiating the ratio. [Metropolis et al. (1953) and Hastings (1970)](references.md#markov-chain-sampling)

For positive continuous parameters, `update_variable()` proposes

$$
x'=x\exp\{\delta(U-1/2)\}.
$$

The update adds $H=\log(x'/x)$ for this multiplicative proposal. `proposal_update_lambda()` and `proposal_update_penalty()` include the finite-support normaliser. `proposal_update_substitution_rate()` and `proposal_update_substitution_kappa()` recalculate segment transitions and likelihoods, restore the current transitions on rejection, and update the accepted score on success. The two prior-mean proposals use the sum of segment parameters and the number of segments in their exponential-prior ratios.

The topology kernels use unrooted NNI and SPR moves with stored undo nodes. Forward and backward scans propose births, deaths and shifts of topology blocks. Their acceptance expressions include the historical topology-neighbourhood and segment-selection factors. An optional Al-Awadhi-style mini-sampler makes intermediate updates at a changed inverse temperature and includes the endpoint density corrections when returning to the ordinary chain. These proposal probabilities and undo rules are part of the application model implementation. NNI acceptance now includes the selected auxiliary representation's `log_reverse-log_forward` factor from Curupixa. The earlier zero NNI correction was asymmetric on some trees. The same prune/regraft draws are retained, while the corrected acceptance decisions can change seeded trajectories. The upstream guide derives a seven-tip example whose summed reverse/forward topology probabilities have ratio 17/15. [NNI balance example](https://github.com/leomrtns/curupixa/blob/main/docs/optional-analyses.md#a-seven-tip-nni-balance-example) [Martins, Leal and Kishino (2008)](references.md#recombination-model)

`clean_linked_topology()` merges neighbouring zero-distance blocks, remaps their likelihood messages and recomputes the stored total discrepancy and breakpoint count. This reduces duplicate topology storage while retaining the segment parameters.

The NNI correction covers the inner `mcmc_topol_update()` step. Initial split/merge proposals in compound birth/death moves retain the historical `branch_swap` selection and `logD` terms. Their joint forward/reverse accounting remains a separate model audit, alongside the tree-space prior normalisation and combined-score questions below.

## Coupled chains and stages

`run_sampler()` creates two independent chain states and runs them serially. Warm-up has five cycles of `warmup` iterations, with a logarithmic inverse-temperature schedule. Burn-in then has five cycles of `burnin` iterations with both inverse temperatures set to one. Saved sampling uses one cold chain with inverse temperature one and one heated chain with the configured `mc3` factor.

Every `swap_interval` iterations, `propose_swap_chains()` proposes exchanging the two inverse-temperature labels. For scores $S_1,S_2$ and inverse temperatures $\beta_1,\beta_2$, its log acceptance test is

$$
\log U<(\beta_2-\beta_1)(S_1-S_2).
$$

Only the state currently carrying inverse temperature one is written to the posterior trace. Thinning uses integer division, with interval $\max(1,\lfloor\texttt{ngen}/\texttt{nsamples}\rfloor)$. The trace header records the resulting number of stored draws. A `prior=1` run substitutes no-data likelihood callbacks while retaining the other state updates. [Geyer (1991)](references.md#markov-chain-sampling)

`convergence.c` tracks returns to selected initial topologies and boundaries through scaled regeneration quantile diagnostics. Its reported slopes, correlations and visit frequencies describe those tracked events. They accompany the saved traces for assessing the run.

## Weighted posterior summaries

`summary.c` reads the topology and distance traces together, removes duplicate trees, removes redundant boundaries and compacts duplicate mosaic draws. Each compact draw retains its original multiplicity $w_j$. All histograms and breakpoint probabilities use these weights.

For boundary $b$, the exported all-draw summaries are

$$
\Pr(B_b=1\mid Y)\approx
\frac{\sum_jw_j\mathbf1[d_{bj}>0]}{\sum_jw_j},\qquad
\mathbb E[d_b\mid Y]\approx
\frac{\sum_jw_jd_{bj}}{\sum_jw_j}.
$$

The `modal` group restricts both sums to draws with the modal breakpoint count. Candidate boundaries with no observed breakpoint receive explicit zero entries in `breakpoint-profile.tsv`. Their presence preserves the plotting coordinate system after internal summary compaction.

The profile also reports direct probabilities and means, the mean distance conditional on a positive-distance draw, and weighted distance quantiles. Global files summarise breakpoint count and total tree distance and retain their full empirical mass functions. The quantile convention selects the smallest observed value whose cumulative weight reaches the requested probability. Population standard deviation uses the total draw weight as its divisor. These summaries retain sampled zeros and the original multiplicity of compacted draws. [Posterior output schemas](outputs.md)

`new_mosaic_from_centroid()` selects an observed breakpoint mosaic minimising the weighted total distance to the sampled breakpoint mosaics. For each breakpoint in one mosaic, `single_distance_bp_loc()` finds its nearest breakpoint or alignment endpoint in the other mosaic. `pair_distance_bp_loc()` adds these directed distances in both directions. Ties in the weighted loss are resolved using the sampled total tree discrepancy. The selected estimate is a medoid under this breakpoint-location loss.

`new_mosaic_from_quantile()` uses the modal breakpoint count $K$, partitions pooled breakpoint mass into $K$ equal-mass regions, and selects the median boundary in each region. It also stores central quantile endpoints and reserves distinct boundaries for the resulting mosaic segments. `create_mosaic_topology_distribution()` pools the weighted topology frequencies within each estimated mosaic segment.

The R script divides the TSV counts by their group weight and draws the posterior mean discrepancy and breakpoint probabilities. Within each equal-mass region, it marks its median and the central 95% of its pooled mass. These intervals summarise pooled breakpoint signal within a region. The plot contains the all-draw and modal-count panels. `recSequences.txt` and the optional dSPR leaf-frequency output come from comparing neighbouring representative trees and recording the approximate reconstruction's pruning choices.

## Interpretation and further model work

A weighted dSPR penalty directly expresses the intended regularisation of neighbouring topologies. The topology prior's tree-space normalisation and the historical combined score above require further theoretical review. The current segment rate and $\kappa$ parameters have shared hypermeans with conditional independence across segments. Neighbour regularisation of evolutionary rates is a further model specification to develop alongside topology regularisation.

Partition reduction would use stretches with weak information about topology to reduce computational work. Its criterion should assess topology information and the available support for locating changes. The existing fixed candidate lattice and segment-specific evolutionary parameters determine both the likelihood and prior factors, so a revised partition scheme requires its own statistical definition.

A small posterior breakpoint probability describes inference under the fitted model. Its interpretation depends on whether the local alignment can distinguish competing trees and locate a change. Lack of an inferred breakpoint and lack of local observability have different evidential meanings. The exported summaries quantify posterior draws and their uncertainty. Local detectability requires a separate analysis of topology information and its resolution. [Posterior outputs](outputs.md)

The development tutorials derive alternative inference recursions and candidate-grid designs, including distance magnitudes across coarse boundaries, tree-space normalisation and neighbouring rate smoothing. [Faster inference](inference-alternatives.md) · [Candidate partitions](partition-candidates.md)
