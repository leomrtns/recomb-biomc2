<!-- Copyright (C) 2026 Leonardo de Oliveira Martins
     SPDX-License-Identifier: MIT
     Technical tutorial on proposed tree-path inference, nuisance integration,
     rate regularisation and topology-information grids for future biomc2 work. -->

# Tree-path models and inference alternatives

The current software uses coupled MCMC on a fixed grid and exports weighted posterior summaries. This tutorial develops possible future engines and their statistical assumptions. It explains Viterbi decoding, forward–backward inference, nuisance integration, neighbouring-rate regularisation and reduction of weakly topology-informative stretches.

The 2008 and 2010 studies motivate retaining neighbouring-tree distance and posterior uncertainty. In the 2010 study, the distance-informed analysis recovered the correct breakpoint count in 56% of simulations, compared with 30% for the equality-only model under that study's design. Those percentages belong to the reported models and conditions. New algorithms require their own evaluation. [1, 2]

## Grid edges, changed edges and total discrepancy

For $L$ aligned sites, choose analysis boundaries $0=x_0<x_1<\cdots<x_B=L$. Cell $i$ contains sites $x_{i-1}+1,\ldots,x_i$. A topology path $z=(z_1,\ldots,z_B)$ selects a tree for each cell.

| Quantity | Definition | Meaning |
| --- | --- | --- |
| Candidate edges | $B-1$ | Positions at which the analysis permits a change. |
| Changed edges | $C(z)=\sum_{i=1}^{B-1}\mathbf 1[z_i\ne z_{i+1}]$ | Grid edges whose selected topologies differ. |
| Total discrepancy | $S(z)=\sum_{i=1}^{B-1}d(T_{z_i},T_{z_{i+1}})$ | Accumulated discrepancy in the declared distance convention. |

The indicator in $C$ is computed from a path as a descriptive summary. Regularisation below acts directly on the distance. For an integer discrepancy that is zero exactly for equal trees, $S\ge C$, and one changed edge can carry discrepancy greater than one.

The original model permits several cells to share a topology while retaining different evolutionary parameters. Grid reduction therefore needs a definition of both topology information and substitution heterogeneity. [1, 2]

## A finite tree catalogue

Fix $K$ distinct unrooted topologies on the same labelled taxa, $\mathcal T=\{T_1,\ldots,T_K\}$. A cell selects one catalogue state. Duplicate topology records should be combined so that the catalogue has a clear counting measure.

There are $(2n-5)!!$ labelled unrooted binary trees on $n$ taxa, including 10,395 at eight taxa and 654,729,075 at twelve. A modest catalogue defines a restricted state space. Exact inference within it describes uncertainty conditional on that restriction. [3]

Let $E_i(k;\eta)$ be the likelihood contribution of cell $i$ for tree $T_k$, conditional on evolutionary parameters or hyperparameters $\eta$. A proposed direct weighted-dSPR potential is

$$
\Phi_i(k,l;\theta)=\exp\{-\tau_i d(T_k,T_l)\},\qquad \tau_i\ge0.
$$

Here $\theta$ collects the regularisation parameters. A prohibited pair can have potential zero. The exponential potential is one possible future model. The historical powered-Poisson factor is another potential, with different parameter meanings and shape. The approximate dSPR convention needs to be stated with either choice.

```mermaid
flowchart LR
  X1[Cell data X1] --- Z1[Topology z1]
  X2[Cell data X2] --- Z2[Topology z2]
  X3[Cell data X3] --- Z3[Topology z3]
  Z1 ---|weighted dSPR| Z2
  Z2 ---|weighted dSPR| Z3
```

Emissions carry sequence evidence. Pair potentials regularise neighbouring trees. A weakly informative stretch can receive substantial support from its neighbours while providing little information for locating an internal change.

## Normalisation over tree paths

For an initial reference distribution $\rho(k)$, define

$$
F_\theta(z)=\rho(z_1)\prod_{i=1}^{B-1}\Phi_i(z_i,z_{i+1};\theta),
\qquad Z_0(\theta)=\sum_zF_\theta(z).
$$

The normalised finite-path prior is $p(z\mid\theta)=F_\theta(z)/Z_0(\theta)$. With observations $X$, define

$$
Z_X(\theta,\eta)=\sum_zF_\theta(z)\prod_{i=1}^B E_i(z_i;\eta).
$$

Then

$$
p(z\mid X,\theta,\eta)
=\frac{F_\theta(z)\prod_iE_i(z_i;\eta)}{Z_X(\theta,\eta)},
\qquad p(X\mid\theta,\eta)=\frac{Z_X(\theta,\eta)}{Z_0(\theta)}.
$$

At fixed parameters, $Z_0$ cancels from comparisons between paths. Parameter inference and evidence calculations require $Z_X/Z_0$.

A distance-only normaliser omits tree multiplicity. Even for one edge conditional on a reference tree $T$, its normaliser is

$$
\sum_{T'\in\mathcal T}\Phi\{d(T,T')\}
=\sum_rN_T(r)\Phi(r),
$$

where $N_T(r)$ counts catalogue trees at distance $r$. The joint path model requires the complete path sum. Computing it on a catalogue solves the catalogue's normalisation problem. The full tree-space problem includes the omitted trees as well. [2, 3]

### Independent row normalisation defines another prior

An HMM can instead use transition probabilities

$$
Q_i(k,l)=\frac{\Phi_i(k,l)}{R_i(k)},\qquad R_i(k)=\sum_l\Phi_i(k,l).
$$

With an initial distribution, this is a valid generative model. Its path weights contain $\prod_iR_i(z_i)^{-1}$, which generally changes relative weights compared with $F_\theta$. The constructions agree when row sums are state-independent at every edge, or when other terms explicitly compensate for them.

For example, take three states with distances $d_{12}=d_{23}=1,d_{13}=2$ and $\Phi(k,l)=2^{-d_{kl}}$. The row sums are $1.75,2,1.75$. With uniform initial weights, the pair-factor model gives the constant two-cell paths $(1,1)$ and $(2,2)$ equal weight. A row-normalised HMM with the same initial distribution gives their self-transition factors $1/1.75$ and $1/2$.

An exact directed representation of the pair-factor prior uses prior completion messages. Set $h_B(k)=1$ and

$$
h_i(k)=\sum_l\Phi_i(k,l)h_{i+1}(l).
$$

For positive completion weights, define

$$
\widetilde Q_i(k,l)=\frac{\Phi_i(k,l)h_{i+1}(l)}{h_i(k)},
\qquad \widetilde\rho(k)=\frac{\rho(k)h_1(k)}{Z_0}.
$$

The completion factors telescope to give exactly $F_\theta(z)/Z_0$. These transitions depend on the finite chain and its future potentials. [4]

## Viterbi decoding

Write $e_i(k)=\log E_i(k)$ and $\phi_i(k,l)=\log\Phi_i(k,l)$, with zero factors represented by $-\infty$. Initialise

$$
v_1(k)=\log\rho(k)+e_1(k).
$$

For each subsequent cell, calculate

$$
v_i(l)=e_i(l)+\max_k\{v_{i-1}(k)+\phi_{i-1}(k,l)\}.
$$

Store the maximizing predecessor for every state, select the largest final value and backtrack. A deterministic tie rule makes the result reproducible. This is the best complete path under the specified finite model and fixed parameters. Its score accumulates the distance penalty directly. [5]

These calculations assume $Z_0>0$ and $Z_X>0$. A zero $Z_X$ means that the catalogue and constraints provide no path with positive likelihood for the observations, requiring a diagnostic before normalised marginals are calculated.

### Worked example

Take two trees $A,B$ at distance one. Equal-tree potential is one and different-tree potential is $1/4$. Initial weights are equal. Use these illustrative emissions.

| Cell | $E_i(A)$ | $E_i(B)$ |
| --- | --- | --- |
| 1 | 0.9 | 0.1 |
| 2 | 0.4 | 0.6 |
| 3 | 0.1 | 0.9 |

The best partial weights are shown on the probability scale for transparency. A full implementation should use logs.

| Through cell | Best ending in $A$ | Best ending in $B$ |
| --- | --- | --- |
| 1 | 0.45 | 0.05 |
| 2 | 0.18 | 0.0675 |
| 3 | 0.018 | 0.06075 |

Backtracking selects $A,B,B$. All eight paths sum to $Z_X=0.1503125$, so the selected path has posterior probability approximately 0.4042. The prior normaliser is $Z_0=1.5625$, giving conditional data likelihood $0.0962$.

A representative path can therefore have substantial uncertainty. Boundary probabilities require summation over paths.

## Forward–backward inference

The stable log-sum-exp operation is

$$
\operatorname{LSE}(a_1,\ldots,a_m)
=a_{\max}+\log\sum_j\exp(a_j-a_{\max}).
$$

Its value for an all-$-\infty$ input is $-\infty$. Replace Viterbi's maximum by log-sum-exp to obtain

$$
a_1(k)=\log\rho(k)+e_1(k),
$$

$$
a_i(l)=e_i(l)+\operatorname{LSE}_k\{a_{i-1}(k)+\phi_{i-1}(k,l)\},
\qquad \log Z_X=\operatorname{LSE}_l a_B(l).
$$

Running the same recursion with every $e_i(k)=0$ gives $\log Z_0$. Backward messages have $c_B(k)=0$ and

$$
c_i(k)=\operatorname{LSE}_l
\{\phi_i(k,l)+e_{i+1}(l)+c_{i+1}(l)\}.
$$

The cell and adjacent-pair marginals are

$$
\gamma_i(k)=\exp\{a_i(k)+c_i(k)-\log Z_X\},
$$

$$
\xi_i(k,l)=\exp\{a_i(k)+\phi_i(k,l)+e_{i+1}(l)+c_{i+1}(l)-\log Z_X\}.
$$

They give change probabilities, full discrepancy distributions and expected discrepancy.

$$
p(z_i\ne z_{i+1}\mid X,\theta,\eta)=1-\sum_k\xi_i(k,k),
$$

$$
p(D_i=r\mid X,\theta,\eta)
=\sum_{k,l:\ d(T_k,T_l)=r}\xi_i(k,l),
\qquad \mathbb E[D_i\mid X,\theta,\eta]
=\sum_{k,l}d(T_k,T_l)\xi_i(k,l).
$$

In the worked example, change probabilities are approximately 0.4262 and 0.2931. The first boundary belongs to the best whole path despite having marginal probability below one half. [5, 6]

Selecting each cell's most probable state independently optimises another decision criterion. On a sparse graph, those selected states may form a prohibited neighbouring pair. The original papers also observed excess boundaries from segment-wise MAP topologies. Their centroid approach uses a loss over whole mosaics to obtain a representative result. [1, 2]

### Path sampling and count distributions

Forward-filtering backward-sampling draws the final state with weights $\exp\{a_B(k)\}$. Given $z_{i+1}$, draw its predecessor with weights

$$
\exp\{a_i(k)+\phi_i(k,z_{i+1})\}.
$$

These are complete conditional posterior paths. Their counts and total distances can populate the existing TSV schemas.

For nonnegative integer discrepancies, exact joint count distributions can be obtained by attaching polynomials to forward states. For formal variables $u,v$, propagate

$$
G_1(k;u,v)=\rho(k)E_1(k),
$$

$$
G_i(l;u,v)=E_i(l)\sum_kG_{i-1}(k;u,v)\Phi_{i-1}(k,l)
 u^{\mathbf 1[k\ne l]}v^{d(T_k,T_l)}.
$$

The coefficient of $u^cv^s$ in $\sum_lG_B(l;u,v)/Z_X$ is the posterior mass for $C=c,S=s$. Setting $u=v=1$ recovers the ordinary forward sum. Count dimensions increase time and memory, so selected count summaries or path sampling may be more practical.

## Integrating evolutionary nuisance parameters

The current HKY likelihood analytically averages an edge transition over an exponential branch distribution separately for each edge and site. Segment mean rate $r_i$ and transition/transversion parameter $\kappa_i$ remain in that likelihood.

With independent cell parameters conditional on shared hyperparameters $\eta$, integrated emissions are

$$
E_i(k;\eta)=\int_0^\infty\!\int_0^\infty
 L_i(T_k;r,\kappa)p(r\mid\eta_r)p(\kappa\mid\eta_\kappa)\,dr\,d\kappa.
$$

Felsenstein pruning evaluates $L_i$. Its branch averaging and the remaining integration over mean rate are distinct operations. Quadrature or another validated numerical method can evaluate the latter integral. [1, 2, 7]

With $u=\log r,v=\log\kappa$, it becomes

$$
E_i(k;\eta)=\int\!\int L_i(T_k;e^u,e^v)
 p_r(e^u\mid\eta_r)p_\kappa(e^v\mid\eta_\kappa)e^{u+v}\,du\,dv.
$$

The Jacobian is required for priors specified as densities in rate space. A density defined directly on log rates already uses the log-coordinate measure. Quadrature weights and Jacobians must follow the chosen measure.

The recursion needs $\log\int Lp$, integrating likelihood before taking its logarithm. Plug-in maximisation or averaging $\log L$ defines another objective or approximation. Integration range, grid resolution and tail treatment need convergence checks.

### Normalise the conditional prior before hyperparameter integration

For an intended hyperprior $q(\theta,\eta)$ and tree prior $F_\theta/Z_0(\theta)$,

$$
p(X)=\int q(\theta,\eta)
 \frac{Z_X(\theta,\eta)}{Z_0(\theta)}\,d\theta\,d\eta,
$$

$$
p(\theta,\eta\mid X)\propto q(\theta,\eta)
 \frac{Z_X(\theta,\eta)}{Z_0(\theta)}.
$$

The conditional model is normalised inside the integral. A ratio of separately averaged partition functions generally gives another result.

An alternative joint prior can be defined directly by $q(\theta)F_\theta(z)$ and normalised over both variables. With independent edge hyperparameters, its local potentials may be integrated separately. Its marginal density for $\theta$ is then proportional to $q(\theta)Z_0(\theta)$, so tree multiplicity alters the interpretation of the factor called $q$.

Independent gamma integration of historical powered-Poisson factors can preserve that joint-factor target. A corrected hierarchy declaring the gamma distributions as actual marginal hyperpriors requires the $Z_0(\theta)$ division inside integration.

Conditioning on shared hyperparameters preserves the local recurrence. Marginalising a shared hyperparameter generally couples cells. A hybrid can run exact finite-state recursions at sampled hyperparameters and average their marginals with posterior weights. The best hyperparameter-marginalised path also generally differs from selecting or averaging conditional Viterbi paths.

## Regularising neighbouring rates

Shared hypermeans provide global pooling in the current model. A future model can add dependence between neighbouring log rates. One possible specification is

$$
\nu_i=\log r_i,\qquad
\nu_i-\nu_{i-1}\sim N(0,\sigma_r^2\Delta_i),
$$

with a proper initial distribution and physical separation $\Delta_i$ between rate locations. A corresponding process can be specified for $\log\kappa_i$ when that dependence is part of the model.

With respect to the rate-space measure $dr_i$, the random-walk transition density is

$$
p(r_i\mid r_{i-1})
=\frac{\mathcal N(\log r_i;\log r_{i-1},\sigma_r^2\Delta_i)}{r_i}.
$$

The factor $1/r_i$ is the rate-to-log-rate Jacobian. Calculations formulated directly in log coordinates use the corresponding Gaussian density with respect to $d\nu_i$.

This random walk centres the log-rate increment at zero. Its conditional median rate ratio is one, while its conditional mean ratio is $\exp(\sigma_r^2\Delta_i/2)$. A mean-preserving lognormal transition would centre the increment at $-\sigma_r^2\Delta_i/2$. A stationary alternative is an Ornstein–Uhlenbeck log-rate process,

$$
\nu_i=\mu+\rho_i(\nu_{i-1}-\mu)+\epsilon_i,
\quad \rho_i=e^{-\Delta_i/\ell},
\quad \epsilon_i\sim N\!\left(0,s^2(1-\rho_i^2)\right),
$$

with stationary initial distribution $N(\mu,s^2)$. These specifications differ in persistence, marginal variation and long-range behaviour. Proper priors and sensitivity checks are needed for the smoothing strength and length scale.

Rate regularisation can operate across a topology change, allowing rate variation and topology variation separate inferential roles. A grid reduction criterion must preserve enough evolutionary-rate flexibility to avoid attributing rate heterogeneity to topology differences. The 2010 simulations deliberately used heterogeneous evolutionary conditions. [2]

### A joint tree and rate grid

Discretise a declared log-rate process into $R$ states with initial masses $\pi_r(m)$ and transition probabilities $Q_i(m,n)$. Use explicit bin masses or quadrature weights so the representation has a defined measure. An augmented state $(k,m)$ has joint emission $E_i(k,m)$ and pair term $\Phi_i(k,l)Q_i(m,n)$.

Initial log messages are $A_1(k,m)=\log\rho(k)+\log\pi_r(m)+\log E_1(k,m)$.

If the tree potential and rate transition factor independently, the forward or Viterbi transition can use two stages. With $\mathcal O$ denoting maximum or log-sum-exp,

$$
H_i(k,n)=\mathcal O_m\{A_{i-1}(k,m)+\log Q_{i-1}(m,n)\},
$$

$$
A_i(l,n)=\log E_i(l,n)+
 \mathcal O_k\{H_i(k,n)+\log\Phi_{i-1}(k,l)\}.
$$

Transition work decreases from $O(BK^2R^2)$ to $O\{B(KR^2+K^2R)\}$. The emission may depend jointly on tree and rate. Viterbi backtracking needs predecessors from both stages. Tree-dependent rate transitions require a new factorisation or the joint-state recursion.

Increasing rate-grid resolution approximates the continuous integral when numerical integration converges. The best joint grid state describes joint discrete MAP under that representation. Continuous MAP also depends on coordinates and reference measure. An integrated topology MAP requires summation over rates before the topology decision.

## Reducing a topology-information grid

A reduction criterion should examine how much a stretch contributes to discrimination between topologies and localisation of changes. Low fitted change probability can arise from strong evidence for one shared tree, weak sequence information, or the prior's influence. Those cases have different detectability implications.

Possible diagnostics include likelihood contrasts across a diverse catalogue, posterior state entropy under a stated model, stability of pair marginals under grid refinement, and simulation-based recovery under fitted evolutionary conditions. These diagnostics answer different questions. Low posterior entropy can be induced by a strong prior even with weak local likelihood information. The partition guide develops candidate reductions separately. [Partition candidates](partition-candidates.md)

### Three changes inside an unresolved stretch

A coarse analysis cell or omitted internal grid can encompass three genuine topology changes. Consider an illustration with three single-SPR changes whose informative flanks support $T_L,T_R$ with estimated discrepancy three. That preserves information about residual topological disagreement while individual changes remain unlocalised. A reduced representation can have one changed edge with discrepancy three.

```mermaid
flowchart LR
  subgraph H[Illustrative hidden history]
    A[Tree A] -->|change| B[Tree B]
    B -->|change| C[Tree C]
    C -->|change| D[Tree D]
  end
  subgraph G[Reduced analysis]
    L[Informative left flank TL] --> U[Weak topology information]
    U --> R[Informative right flank TR]
  end
  A -.-> L
  D -.-> R
```

The analysis can report a posterior distribution of flanking discrepancy and an unresolved region. This quantifies remaining disagreement while leaving the three hidden locations unresolved. The supplied 2008 manuscript revisions describe close-breakpoint simulations whose locations remained poorly resolved when the grid was refined from ten-base to five-base segments. Regional accumulated distance remained informative under those conditions. [1, supporting manuscript material below]

Cancellations impose another limit. The three possible unrooted quartet trees have pairwise SPR distance one. Three changes can return to the original tree.

```mermaid
flowchart LR
  A[Quartet ab against cd] -->|one SPR| B[Quartet ac against bd]
  B -->|one SPR| C[Quartet ad against bc]
  C -->|one SPR| D[Quartet ab against cd]
```

Endpoint distance is zero despite three changes. Arbitrarily many cancelling cycles can preserve the endpoints, so endpoint distance provides no upper bound on historical operation count.

For an idealised sequence of $M$ individual SPR operations, exact unrooted shortest-path distance satisfies $d^*(T_L,T_R)\le M$. The implemented greedy estimate $\widehat d$ needs its own calibration and offers no automatic certificate of this inequality. Estimated trees add uncertainty. Even exact graph distance concerns the represented genealogy, while biological history can contain events whose topological effects disappear or remain unobserved. [1–3]

### Computational compression and model reduction

A finite-state chain can eliminate a stretch exactly by summing its internal states. Its effective endpoint factor is

$$
K_{a:b}(k,l)=\sum_{\substack{z_a=k,\ z_b=l}}
 \left[\prod_{i=a+1}^{b}E_i(z_i)\right]
 \left[\prod_{i=a}^{b-1}\Phi_i(z_i,z_{i+1})\right].
$$

The convention leaves $E_a(k)$ outside to avoid double counting when factors are combined. Setting every included emission $E_{a+1},\ldots,E_b$ to one supplies the corresponding prior factor. Retaining internal count distributions requires augmented messages or sufficient summaries.

Exact elimination supplies a baseline for evaluating reduction. A dense endpoint matrix can itself be expensive. Its construction and reuse must fit the workload to yield a speed benefit. Replacing a stretch by one homogeneous tree/rate cell is a modelling approximation to assess against a finer representation.

Deleting boundaries changes the path space, evolutionary parameters and regularisation. Length-aware rate processes address part of this dependence. The potential $\exp\{-\tau d\}$ generally lacks a composition rule making arbitrary grids equivalent. A projectively consistent continuous-coordinate model requires its own construction.

## Inference alternatives and objectives

| Method | Primary result | Conditions and role |
| --- | --- | --- |
| Viterbi or max-product | Best complete path at fixed parameters | Exact for the declared finite chain with local emissions and pair factors. |
| Forward–backward or sum-product | Normalisers and state/pair marginals | Exact for that same conditional model, retaining alternatives. |
| Forward-filtering backward-sampling | Complete posterior paths | Exact conditional samples within the catalogue. |
| Hyperparameter MCMC with path recursions | Mixture of conditional path posteriors | Uses $Z_X/Z_0$ for a normalized conditional tree prior. |
| Continuous-state SMC | Weighted path approximation | Needs importance weights for the specified target and particle-degeneracy diagnostics. |
| Variational or Laplace approximations | Approximate posterior summaries | Needs an explicit objective and checks against richer calculations. |
| Segmental changepoint dynamic programming | Segmentation optimum or posterior under an additive block model | Needs its block costs and transition/duration assumptions specified. |

### Sparse catalogues and beams

Dense tree-only recursions cost $O(BK^2)$. A forward pass needs $O(K)$ working memory. Stored forward messages or Viterbi predecessors require $O(BK)$. A graph with $E$ retained directed transitions reduces transition work to $O(BE)$ when those edges define the declared model.

Pruning states or edges from a denser intended model restricts support. A beam keeping its most promising states is an approximation unless discarded paths are proved unable to affect the requested optimum. Forward mass needs stronger control because many individually small discarded paths can have substantial combined mass. Preserve equality continuations and record catalogue size, edge rules, beam width and refinement sensitivity.

Distance caching, pattern compression and batched likelihood calculations can reduce cost per retained transition. Cache invalidation must follow emission parameters and the discrepancy convention. Symmetry can halve a pair cache when that symmetry is established for the selected implementation.

### Sequential Monte Carlo and hybrids

For raw pair-factor weights, a proposal $q_i(l\mid k,X)$ has incremental importance factor

$$
\frac{E_i(l)\Phi_{i-1}(k,l)}{q_i(l\mid k,X)}.
$$

A proposal based on row-normalised outgoing potentials leaves the row sum in that importance weight. Dropping it changes the target. Particle count, resampling, ancestry diversity and repeated-run variation determine approximation quality. Particle MCMC can combine sequential proposals and MCMC when its target and likelihood-estimator conditions are satisfied. [8]

An RF surrogate can guide proposals or a properly corrected delayed-acceptance scheme. Its speed and relationship to the dSPR target need evaluation. A large RF distance can result from one SPR moving a subtree across a long path, so RF alone cannot justify a universal hard rejection for dSPR. [1, 3]

### Changepoint dynamic programming and PELT

An additive block objective can use

$$
D(b)=\min_{a<b}\{D(a)+C(a+1:b)+\beta\},
$$

With $D(0)=0$, $C$ is a block cost and $\beta$ is a penalty charged to each selected segment. PELT prunes candidates under conditions on that cost. Its expected linear behaviour requires further assumptions, and quadratic worst-case work remains possible. [9]

Neighbouring-tree discrepancy links adjacent block topologies. Shared nuisance parameters and rate smoothing add dependencies. A scalar block cost that omits those links changes the model. An augmented-state segmental recurrence may preserve them, but its pruning validity and complexity require proof. Bayesian changepoint recursions likewise depend on their specific factorisation and duration assumptions. [9, 10]

## Comparing proposed engines

A comparison should state model, catalogue, grid, nuisance treatment and normalisation before interpreting speed. Small enumerated examples can verify Viterbi paths, $Z_X$, $Z_0$, pair marginals and count distributions at matching settings. The worked example above provides one such check.

For larger synthetic alignments, vary topology informativeness, rate heterogeneity, weak internal stretches, nearby changes, cancelling paths and catalogue completeness. Measure regional discrepancy recovery and localisation separately. Assess posterior spread and calibration alongside runtime and effective sampling performance. Grid and beam refinement should reveal approximation sensitivity.

Current TSV outputs distinguish boundary probabilities, changed-edge count and total distance. A future engine can preserve those meanings while adding information diagnostics and approximation metadata. The normalised topology prior, neighbouring-rate model and reduction of weakly informative stretches require statistical specification before implementation choices are fixed.

## References

1. Leonardo de Oliveira Martins, Élcio Leal and Hirohisa Kishino (2008). *Phylogenetic Detection of Recombination with a Bayesian Prior on the Distance between Trees*. PLoS ONE 3(7), e2651. [DOI 10.1371/journal.pone.0002651](https://doi.org/10.1371/journal.pone.0002651)
2. Leonardo de Oliveira Martins and Hirohisa Kishino (2010). *Distribution of distances between topologies and its effect on detection of phylogenetic recombination*. Annals of the Institute of Statistical Mathematics 62, 145–159. Sections 2.1–2.3 describe the hierarchy, sampler and mosaic summaries, and sections 3.3–3.4 report alternative-prior comparisons. [DOI 10.1007/s10463-009-0259-8](https://doi.org/10.1007/s10463-009-0259-8)
3. Charles Semple and Mike Steel (2003). *Phylogenetics*. Oxford University Press. Background on labelled tree spaces and rearrangement distances.
4. Daphne Koller and Nir Friedman (2009). *Probabilistic Graphical Models. Principles and Techniques*. MIT Press. Background on chain elimination and normalisation.
5. Andrew J. Viterbi (1967). *Error bounds for convolutional codes and an asymptotically optimum decoding algorithm*. IEEE Transactions on Information Theory 13(2), 260–269. [DOI 10.1109/TIT.1967.1054010](https://doi.org/10.1109/TIT.1967.1054010)
6. Lawrence R. Rabiner (1989). *A tutorial on hidden Markov models and selected applications in speech recognition*. Proceedings of the IEEE 77(2), 257–286. [DOI 10.1109/5.18626](https://doi.org/10.1109/5.18626)
7. Joseph Felsenstein (1981). *Evolutionary trees from DNA sequences. A maximum likelihood approach*. Journal of Molecular Evolution 17, 368–376. [DOI 10.1007/BF01734359](https://doi.org/10.1007/BF01734359)
8. Christophe Andrieu, Arnaud Doucet and Roman Holenstein (2010). *Particle Markov chain Monte Carlo methods*. Journal of the Royal Statistical Society, Series B 72(3), 269–342. [DOI 10.1111/j.1467-9868.2009.00736.x](https://doi.org/10.1111/j.1467-9868.2009.00736.x)
9. Rebecca Killick, Paul Fearnhead and Idris A. Eckley (2012). *Optimal detection of changepoints with a linear computational cost*. Journal of the American Statistical Association 107(500), 1590–1598. [DOI 10.1080/01621459.2012.737745](https://doi.org/10.1080/01621459.2012.737745)
10. Paul Fearnhead (2006). *Exact and efficient Bayesian inference for multiple changepoint problems*. Statistics and Computing 16, 203–213. [DOI 10.1007/s11222-006-8450-8](https://doi.org/10.1007/s11222-006-8450-8)

The supplied `martins.tex` and `martins.pdf` contain the 2010 manuscript corresponding to reference 2. The supplied `rejected_manuscripts.pdf` contains three manuscript blocks related to reference 1. Its close-breakpoint discussion appears on physical PDF pages 14–15 and 24–25 in revised excerpts of the same work. Those revisions support the observability discussion here and represent overlapping manuscript evidence.
