<!-- Copyright (C) 2026 Leonardo de Oliveira Martins
     SPDX-License-Identifier: MIT
     Explain information-based candidate partitions, screening scores and their statistical limits. -->

# Designing a smaller set of candidate boundaries

A useful first acceleration is to concentrate candidate boundaries around changes in supported phylogenetic relationships. The preprocessing must also preserve information about where an alignment can resolve such changes. This tutorial develops that design, from a streaming alignment scan through a provisional partition and its calibration. The proposed screen supplies candidate locations and an initial state for subsequent inference. The existing sampler continues to use its fixed candidate grid. [Current statistical methods](methods.md)

## What the partition represents

Let an alignment contain $n$ labelled taxa and $L$ columns. A candidate cut $c$ lies after column $c$, with $1\leq c<L$. For an ordered grid

$$
\mathcal C=\{c_1<\cdots<c_m\},\qquad c_0=0,\quad c_{m+1}=L,
$$

the initial segments are $I_j=(c_{j-1},c_j]$. A posterior draw assigns a tree $T_j$ to every segment. Its inferred change indicators and total discrepancy are

$$
B_j=\mathbf 1\{T_j\ne T_{j+1}\},\qquad
K=\sum_{j=1}^{m} B_j,\qquad
D=\sum_{j=1}^{m}d(T_j,T_{j+1}).
$$

The grid supplies the possible locations. Sampling determines which locations carry a topology change and how strongly neighbouring trees differ. Several adjacent initial segments can share a tree while retaining separate evolutionary parameters. This distinction underlies the 2008 model and the 2010 mosaic summaries. [Martins, Leal and Kishino (2008)](https://doi.org/10.1371/journal.pone.0002651) [Martins and Kishino (2010)](https://doi.org/10.1007/s10463-009-0259-8)

```mermaid
flowchart LR
  A[Aligned columns and coordinate map] --> B[Coverage and information summaries]
  B --> C[Candidate cuts and uncertainty ranges]
  C --> D[Fixed initial grid]
  D --> E[Posterior trees and change indicators]
  E --> F[Breakpoint probabilities and regional discrepancy]
```

*Figure 1. A proposed preprocessing stage supplies a grid to the inference stage. The posterior interpretation depends on both stages.*

In the current source, `new_chain_data_from_config()` selects a regular partition from `nsegments`, uses the available NEXUS `CHARSET` information when automatic segmentation is requested, or defaults to approximately two columns per segment. `initialize_breakpoint_chain_data()` converts that choice to integer cut positions. `store_chain_data_site_pattern()` then compresses equal columns while retaining a mapping from each original position to its pattern. There is currently one initial partition for topology assignments, segment rate and segment κ. [Source and method map](source-map.md)

A small posterior probability of a topology change describes the fitted model and supplied data. A biological recombination can preserve the observed topology, affect an unsampled lineage, or occur between sequences with too few distinguishing substitutions. Separately, the alignment may have insufficient information to distinguish candidate trees. The screen should therefore record callability and phylogenetic information alongside inferred change probabilities. [Martins and Kishino (2010)](https://doi.org/10.1007/s10463-009-0259-8)

## A streaming description of each column

For column $b$, let $S_b$ be the taxa with an unambiguous observed A, C, G or T, and let $n_{ba}$ count state $a$ among those taxa. Record

$$
N_b=|S_b|,\qquad q_b=N_b/n,\qquad
p_{ba}=n_{ba}/N_b,
$$

when $N_b>0$. The base entropy is

$$
H_b=-\sum_{a\in\{A,C,G,T\}:p_{ba}>0}p_{ba}\log_2p_{ba}.
$$

Its range is zero to two bits. An entirely unobserved column has undefined base frequencies and should carry an explicit missing value for $H_b$. Separate counts for gaps, fully unknown observations and partial ambiguity retain information hidden by one overall callability fraction. [Shannon (1948)](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x)

With a fixed taxon order, these counts require one pass through the observed alignment, $O(nL)$ time and $O(L)$ memory for the per-column arrays. When sequences arrive row by row, each row updates those arrays. A long chromosome can be processed in tiles, provided the coordinate map and window summaries span tile boundaries consistently.

On complete, unambiguous DNA columns, useful additional indicators are

$$
V_b=\mathbf1\{\#\{a:n_{ba}>0\}\geq2\},
$$

$$
P_b=\mathbf1\{\#\{a:n_{ba}\geq2\}\geq2\}.
$$

$V_b$ marks variation and $P_b$ is the usual criterion for a parsimony-informative character. A singleton difference can have $V_b=1$ and $P_b=0$. Under incomplete observations, report the taxon set on which these quantities were evaluated. The number of taxa represented by two observations depends on sampling composition, so an overwhelmingly sampled lineage can dominate this screen. A declared, balanced representative panel can improve screening comparisons while retaining the full data for the intended subsequent analysis. [Fitch (1971)](https://doi.org/10.2307/2412116)

A first candidate-building pass can use cumulative informative evidence

$$
A(t)=\sum_{b\leq t} u_b,
$$

where $u_b$ is a fixed screening weight derived from callability and character quality. Using $u_b=P_b$ is a transparent baseline. Place provisional window boundaries when $A(t)$ increases by a chosen target, subject to minimum observed taxa, minimum physical span and a maximum span. The evidence target and span limits are tuning parameters to calibrate. A maximum span keeps long, weakly informative regions visible in the output even when they fail to reach the target.

### Entropy needs the taxon pattern

Entropy measures state frequencies. Which taxa carry those states determines the split supported by a character. Consider four taxa in the fixed order $1,2,3,4$.

| Column pattern | Base entropy | Supported quartet split under one change |
| --- | --- | --- |
| AACC | 1 bit | $12\mid34$ |
| ACAC | 1 bit | $13\mid24$ |
| AAAA | 0 bits | No internal split distinguished by this character |
| AAAC | About 0.811 bits | A single terminal difference |

A sequence of repeated AACC columns followed by repeated ACAC columns can change its tree support while the entropy profile remains flat. A high-entropy column can also arise through homoplasy, sequencing errors or alignment problems. A screening score must retain the ordered taxon-state pattern to distinguish these situations.

Within a window $W$, let $c_h$ be the number of occurrences of pattern $h$ and $M_W=\sum_hc_h$. Pattern entropy is a different quantity

$$
H_{\mathrm{pat}}(W)=-\sum_{h:c_h>0}\frac{c_h}{M_W}\log_2\frac{c_h}{M_W}.
$$

A window containing only repeated AACC has $H_{\mathrm{pat}}=0$, while those repetitions can strongly support its split. A neighbouring window containing only repeated ACAC also has $H_{\mathrm{pat}}=0$. Pattern entropy describes pattern diversity. The patterns and their counts provide the evidence needed to score trees.

Ordered column hashes can group likely equal patterns during a streaming scan. Exact equality checks, or a second pass through each hash group, preserve exact compression when hashes collide. For subsequent likelihood calculations, retain the nucleotide identities, ambiguity states, multiplicities and positions associated with every pattern. Curupixa provides checked alignment and character-data interfaces that can support this representation. [Curupixa character data](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_data.h)

### Use informative sites to place candidates while retaining likelihood data

The relevant screening question is often where informative variation changes its support. Invariant columns can therefore receive little weight in a cheap topology screen. On complete unordered characters, the Fitch score of an invariant column or a singleton pattern is constant across the fully resolved trees being compared. Their likelihood still contributes to substitution-rate, branch-length and composition inference, which can also affect topology inference. Removing either class from the analysis changes the observation process and can require an ascertainment correction. [Fitch (1971)](https://doi.org/10.2307/2412116) [Lewis (2001)](https://doi.org/10.1080/106351501753462876)

For a pattern-compressed interval $I$, the likelihood contribution remains

$$
\log L_I(T,\theta)=\sum_h c_{Ih}\log p(h\mid T,\theta),
$$

with all retained alignment columns represented by their multiplicities $c_{Ih}$. The existing segment-indexing code already preserves those weights. The screening weights $u_b$ and likelihood counts $c_{Ih}$ serve distinct purposes and should be stored separately. [Current likelihood calculation](methods.md#pruning-scaling-and-cached-likelihoods)

## Gaps, callability and a coherent taxon comparison

The current likelihood treats `-` and `?` as allowing all four nucleotide states. This handles them as missing observations. An indel-aware evolutionary model would introduce additional assumptions. A run of gaps can correspond to an insertion, deletion, incomplete sequence, uncertain homology or assembly boundary. Its edge alone supplies limited evidence about the location of a change in genealogy. Gene annotations can guide the screen while the topology comparison supplies separate evidence.

For adjacent screening windows, record their adequately observed taxon sets $S_L$ and $S_R$, the common set $S=S_L\cap S_R$, and an overlap summary such as

$$
J(S_L,S_R)=\frac{|S_L\cap S_R|}{|S_L\cup S_R|}.
$$

Compare trees restricted to the same labelled set $S$, with an explicit minimum taxon count and enough phylogenetic signal on both sides. With fewer than four common taxa, unrooted quartet relationships provide no distinction between binary trees. A large common set can still offer weak resolution if its sequences are identical. Recording only $|S|$ would miss that limitation.

If the taxon mask varies as a cut moves, the screening objective changes its data support as well as its proposed boundary. Use a stable panel for a parent-window search, or make the masking and score normalization explicit and calibrate them under the observed missing-data pattern. Resolved trees inferred from weakly observed taxa can change arbitrary low-support edges and inflate a raw topology discrepancy. Support-weighted split or quartet comparisons can flag this instability, with their changed statistical meaning documented.

## Cheap topology-sensitive scores

Choose a modest set $\mathcal G$ of candidate trees from a backbone, local tree searches or neighbouring windows. For an interval $I$, define its unordered unit-cost parsimony score on a supplied tree by

$$
C(I,T)=\sum_{b\in I} u_b\,\ell_{f_b}(T),\qquad
C(I)=\min_{T\in\mathcal G}C(I,T).
$$

The character $f_b$ assigns observed states to the same labelled panel throughout the comparison. The screening weight $u_b$ is nonnegative and fixed before evaluating cuts. Site patterns can share one score calculation and contribute through their summed weights. Curupixa's `crpx_parsimony_score()` supplies checked totals and per-pattern scores with one workspace per concurrent analysis. Its equal-cost unordered state model includes four-state DNA. The API accepts integer pattern weights. For arbitrary real screening weights, request per-pattern scores and form the weighted sum separately. [Fitch (1971)](https://doi.org/10.2307/2412116) [Curupixa parsimony API](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h)

For a candidate cut $c$ in $I$, a basic improvement score is

$$
\Delta_I(c)=C(I)-C(I\cap(-\infty,c])-C(I\cap(c,\infty)).
$$

The two children can select different trees. A positive gain describes an improved fit under this screening objective. A complexity penalty and minimum evidence on both sides control how readily the screen proposes another cut. When using a distance penalty, optimize over the pair of candidate trees jointly

$$
\Delta_I^{\mathrm{pen}}(c)=C(I)-
\min_{T_L,T_R\in\mathcal G}
\{C(I_L,T_L)+C(I_R,T_R)+\beta\,d(T_L,T_R)\}.
$$

Here $\beta\geq0$ controls the screening penalty. Include the best parent tree in both child candidate sets. The same-tree option then remains available. Independently choosing each child's best tree and subsequently applying a distance penalty is a different plug-in heuristic and should be labelled in the screen's metadata. These scores define a proposed search aid, with their thresholds calibrated on simulated and held-out examples. The likelihood-based search used by GARD is a primary example of fitting phylogenetic partitions with model comparison. Its implementation and criterion differ from this proposed parsimony screen. [Kosakovsky Pond et al. (2006)](https://doi.org/10.1093/bioinformatics/btl474)

An alternative is to count support for the three resolutions of a fixed set of labelled quartets, or for selected backbone splits, in overlapping windows. Track resolution and support as well as disagreement. Sampling $Q$ representative quartets controls the screen's cost, while exhaustive enumeration grows as $\binom n4$. Curupixa's current exact quartet comparator explicitly targets modest taxon sets and allocates a pairwise tip-distance index. Its documented cost must be included when selecting an implementation. [Curupixa quartet API](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quartet_distance.h)

### A precise parsimony lower bound

For two unrooted binary trees $T,U$ on the same labelled leaf set, let $f$ be one fixed, completely observed character with unordered states and substitution cost zero for equality and one for inequality. Its minimum parsimony score satisfies

$$
|\ell_f(T)-\ell_f(U)|
\leq d_{\mathrm{MP}}(T,U)
\leq d_{\mathrm{TBR}}(T,U)
\leq d_{\mathrm{SPR}}(T,U),
$$

where $d_{\mathrm{MP}}$ maximizes the score difference over characters, TBR denotes tree bisection and reconnection, and SPR denotes the exact unrooted subtree-prune-and-regraft distance. A four-state DNA character is an admissible character. This bound concerns the two trees' rearrangement distance. It supplies a lower bound on the minimum rearrangements required by those trees under the stated conditions. [Fischer and Kelk (2016)](#primary-sources)

The reason can be seen from one TBR move. Cutting its edge produces the same two components before and after reconnection. If their minimum character scores are $a$ and $b$, any reconnection has a score between $a+b$ and $a+b+1$. Subdivision of an attachment edge preserves its minimum unordered score. One TBR therefore changes a character's score by at most one. Apply the triangle inequality along a shortest TBR path. Every SPR move is also a TBR move, which gives the last inequality.

For a chosen collection $\mathcal F$, a readily computed bound is

$$
B_{\mathcal F}(T,U)=\max_{f\in\mathcal F}|\ell_f(T)-\ell_f(U)|
\leq d_{\mathrm{SPR}}(T,U).
$$

For nonnegative character weights $v_f$ with positive total weight, the normalized aggregate also obeys

$$
\frac{\left|\sum_fv_f[\ell_f(T)-\ell_f(U)]\right|}{\sum_fv_f}
\leq B_{\mathcal F}(T,U).
$$

A raw summed alignment score grows with the number of characters and needs this normalization before using the bound. Opposing character preferences can cancel in the aggregate, so the maximum individual difference is the stronger bound of these two quantities. Each term compares the same character on both trees. Differences between scores of different windows or different taxon sets require a separate argument.

Apply the theorem to complete characters on a shared taxon set. General Sankoff costs, uncertain tip-state sets, probabilistic likelihoods and support-weighted scores need their own bound or an explicit restricted construction. The application's greedy dSPR approximation has its own algorithmic semantics. The theorem above alone establishes an inequality for exact SPR. Reporting a Fitch lower bound and a greedy approximation side by side preserves their respective meanings. [Tree-distance implementation](methods.md#tree-distances)

## Recursive splitting with an explicit score

For a parent interval, search its admissible cuts and select the largest supported improvement. Accept a provisional split when that improvement passes a calibrated threshold and both children have enough evidence. Otherwise retain the parent interval and its information diagnostic. A midpoint can supply an inexpensive first proposal. Searching several locations and refining the best neighbourhood avoids tying positional resolution to successive powers of two.

```mermaid
flowchart TD
  A[Parent interval and stable taxon panel] --> B[Score admissible cuts]
  B --> C{Best gain passes threshold?}
  C -->|Yes| D[Retain cut and recurse into children]
  C -->|No| E[Retain parent and its information diagnostic]
  D --> F[Revisit adjacent cuts and two-cut alternatives]
  E --> F
  F --> G[Merge weak cuts and refine supported ranges]
```

*Figure 2. Scored recursion includes an explicit stopping decision and a later revision stage. The result supplies proposals for the initial partition.*

### A short tract can require two cuts together

Use the quartet patterns above. Let tree $A$ resolve $12\mid34$ and tree $B$ resolve $13\mid24$. An AACC column costs one change on $A$ and two on $B$. An ACAC column has the opposite scores. Consider nine columns

$$
\underbrace{\mathrm{AACC},\mathrm{AACC},\mathrm{AACC}}_{A}\;\big|\;
\underbrace{\mathrm{ACAC},\mathrm{ACAC},\mathrm{ACAC}}_{B}\;\big|\;
\underbrace{\mathrm{AACC},\mathrm{AACC},\mathrm{AACC}}_{A}.
$$

The best single tree has score $6\times1+3\times2=12$. Searching every single cut still gives a best two-block score of 12. The central tract never becomes the majority of either child. Two cuts at positions 3 and 6 isolate the three runs and give score 9. With a unit penalty for each exact SPR change, the two-cut score is $9+1+1=11$, which still improves on 12. A recursion that stops whenever every one-cut gain is zero can miss this tract even with perfectly repeated patterns.

```mermaid
flowchart LR
  A[Three columns supporting A] --> B[Three columns supporting B]
  B --> C[Three columns supporting A]
  A -. Endpoint trees agree .-> C
```

*Figure 3. An A–B–A topology trajectory requires a joint two-cut alternative to isolate the central tract in this example. Endpoint agreement also shows why a very coarse comparison can lose the signal.*

Useful remedies include overlapping windows, a two-cut search around suspicious regions, neighbouring-boundary refinement and merge moves. Several provisional partitions can seed separate inference runs. Binary recursion is one way to limit the search, and its decisions should remain revisable. Wild binary segmentation provides a primary example of varying the searched intervals to improve multiple-change detection in its statistical setting. Transferring that idea to phylogenetic scores requires calibration of the new objective. [Fryzlewicz (2014)](https://doi.org/10.1214/14-AOS1245)

For an additive block cost, a global penalized segmentation can use

$$
F(j)=\min_{i<j}\{F(i)+C((i,j])+\gamma\},
$$

with $F(0)=-\gamma$ so the penalty counts internal breakpoints, together with suitable endpoint and minimum-span restrictions. With precomputed interval costs, the unpruned recurrence takes $O(m^2)$ transitions over $m$ candidate positions. PELT can prune this search under the conditions derived for its cost and penalty. The current neighbouring-tree prior couples block states, so applying this scalar recurrence to its complete posterior would require a new derivation. A finite collection of candidate tree states can instead be carried in the recurrence, adding their transition costs and computational cost explicitly. [Killick, Fearnhead and Eckley (2012)](https://doi.org/10.1080/01621459.2012.737745)

## Coarse boundaries and several rearrangements

Suppose a resolved fine trajectory is $T_0,T_1,T_2,T_3$. A coarse comparison of its flanks can retain a discrepancy greater than one if the endpoints require several rearrangements. For exact SPR, the triangle inequality gives

$$
d_{\mathrm{SPR}}(T_0,T_3)
\leq\sum_{j=1}^{3}d_{\mathrm{SPR}}(T_{j-1},T_j).
$$

The left side measures the endpoints, while the right side measures the chosen trajectory. For an illustrative trajectory with three unit SPR steps and endpoint distance exactly three, the fine representation has $K=3,D=3$, and the endpoint comparison can have $K=1,D=3$. The stated endpoint relation is an assumption of this example. Three arbitrary SPR steps can also cancel. In an A–B–A trajectory the endpoint distance is zero, despite the intermediate change. A coarse boundary can therefore preserve evidence of substantial local discordance in favourable cases, while the number and locations of intervening changes remain unresolved.

The 2008 manuscript's clustered-boundary simulation placed three boundaries ten bases apart. Its analysis could recover regional discrepancy while localizing individual boundaries poorly. Reducing the segment size from ten to five bases retained that localization difficulty in the reported experiment. This illustrates limited phylogenetic information in the intermediate regions. It supplies a useful calibration scenario for a proposed screen, with performance assessed for the stated simulation conditions. [Martins, Leal and Kishino (2008)](https://doi.org/10.1371/journal.pone.0002651)

There are two distinct effects to benchmark. A coarse grid can exclude the actual change locations, and a coarse segment can contain columns generated by different trees while its likelihood assumes one tree. The latter is within-block model misspecification. Adequacy of the mixed block's emission likelihood requires its own validation. Evaluate both effects when comparing fine and reduced grids.

For a region $R$, useful draw-level summaries are

$$
D_R^{(s)}=\sum_{c_j\in R}d_j^{(s)},\qquad
K_R^{(s)}=\sum_{c_j\in R}\mathbf1\{d_j^{(s)}>0\},
$$

along with $\Pr(K_R>0\mid Y,\mathcal C)$. Their distributions preserve uncertainty and can summarize diffuse location mass. Record the candidate grid and selected distance in their provenance. In the current application the trace can contain a greedy dSPR approximation, RF or Hdist, whose units and interpretation follow the recorded metric. Molecular recombination counts additionally require a generative interpretation and identifiability assumptions. [Posterior outputs](outputs.md)

## Separate topology candidates from evolutionary-parameter blocks

The current implementation gives every initial segment its own rate $r_j$ and κ parameter, even when its topology is shared with adjacent segments. Increasing segment size therefore changes both where trees may change and where rate heterogeneity is modelled. The manuscripts explicitly allow neighbouring regions with the same topology to retain different evolutionary parameters. [Martins, Leal and Kishino (2008)](https://doi.org/10.1371/journal.pone.0002651)

A future implementation can keep a declared evolutionary-parameter partition $\mathcal R$ while reducing only the topology candidate grid $\mathcal C$. Let $\mathcal A$ be the atomic intervals formed by the union of their boundaries. Each atom $a$ inherits topology group $g(a)$ and evolutionary-parameter block $r(a)$, giving

$$
\log L=
\sum_{a\in\mathcal A}\sum_h c_{ah}
\log p\!\left(h\mid T_{g(a)},r_{r(a)},\kappa_{r(a)},\pi\right).
$$

```mermaid
flowchart TB
  A[All alignment columns and their pattern counts] --> B[Atoms from union of boundaries]
  C[Topology candidate grid] --> B
  D[Evolutionary parameter blocks] --> B
  B --> E[Each atom uses its assigned tree and rate parameters]
```

*Figure 4. Independent topology and evolutionary partitions share a common refinement for likelihood evaluation. The existing source uses a single initial partition, so this separation requires implementation work.*

Keeping $\mathcal R$ fixed holds its parameter count and prior factors fixed while exploring a smaller set of topology cuts. It can preserve the intended rate-heterogeneity model during a grid comparison. The computational gain then depends on topology-state storage, proposal scheduling and reuse of likelihood messages. Every retained atom's likelihood still contributes.

## Coordinates, unresolved spans and prior mass

Keep alignment columns as the primary coordinate system. Store a separate map from each column to its reference-sequence coordinate and insertion offset. A cut falls between columns. Reference insertions, deleted reference positions, masked columns and separate contigs need explicit mappings. Two alignments can use different column numbers for the same reference region, so an exported integer requires a coordinate-system label and mapping version.

Suppose the nearest distinguishing character positions are $s_i<s_{i+1}$. All integer cuts

$$
\{s_i,s_i+1,\ldots,s_{i+1}-1\}
$$

separate those two observations. Their count is $s_{i+1}-s_i$. A screen can retain one representative cut and its represented range, for example

$$
\widehat c_i=\left\lfloor\frac{s_i+s_{i+1}-1}{2}\right\rfloor.
$$

Record the inclusive minimum and maximum cut, its width, the flanking evidence and the rule used to choose $\widehat c_i$. Under the full likelihood, invariant columns and different rate parameters can distinguish some assignments within the span. Entirely missing columns can be likelihood-neutral under the current missing-data convention. The screen's inability to resolve a location should therefore be distinguished from an assertion that all locations have identical likelihood.

There is a coordinate detail in the current `CHARSET` conversion to audit before using it to import a designed grid. The alignment reader subtracts one from both NEXUS endpoints. The tree-boundary initializer then floors the midpoint of a converted end and the next converted start. For adjacent `CHARSET` ranges 1–200 and 201–450, that expression yields the stored cut 199. Under the cut definition in this tutorial, the intended boundary after column 200 is 200. The trace header records the positions actually used. A future explicit grid interface needs coordinate translation tests covering adjacent ranges, insertions, chromosome ends and masks. This tutorial's candidate construction is a proposed design and supplies no new grid-import command.

### A nonuniform grid needs a location-prior calculation

A grid with many candidates in one region gives that region more potential change locations. As a simple example, assume exactly one latent topology change has a uniform prior over the $L-1$ possible integer cuts. If the representatives partition all possible cuts into disjoint cells, and candidate $j$ represents $m_j$ cuts, its prior mass is

$$
\Pr(C=j\mid K=1)=\frac{m_j}{L-1}.
$$

Equal masses for all representatives would describe a different location prior when the cell widths differ. With several changes, distinct positions, collisions inside cells and intermediate trees also require treatment. This one-change calculation explains the coordinate-weight issue while leaving the multi-change model to be derived.

The legacy model supplies a distance penalty at every initial boundary, with boundary parameters and finite normalizers. Altering the number of boundaries changes their number of factors and parameters. A model on tree sequences also involves the number of trees at each distance, discussed in the 2010 work and the current methods guide. A physically weighted grid therefore needs a complete prior and normalization argument. The existing distance parameter λ describes the tree-distance penalty and has its established units. [Martins and Kishino (2010)](https://doi.org/10.1007/s10463-009-0259-8) [Topology prior](methods.md#boundary-distance-factors-and-hierarchy)

Selecting a grid from the observed data and then restricting inference to it produces inference conditional on that selected grid. Calibration must measure the effect of excluding other positions. Another design uses the screen to propose moves while retaining full support on the declared target grid, with the appropriate Hastings terms and an irreducible set of moves. The latter can preserve a specified target when its transition probabilities are derived correctly. Dynamically changing the grid, its parameters and its prior requires additional transition accounting. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97)

## A practical proposed construction

The following stages specify a reproducible preprocessing design. The screen returns a candidate description and starting state to an inference implementation.

1. **Declare the data coordinates and screening panel.** Retain the original alignment and a reversible reference-coordinate map. Record quality masks, common taxa, sampling weights and any representative-panel selection rule.
2. **Scan column summaries.** Accumulate callable bases, ambiguity, gaps, variable and parsimony-informative indicators, base counts and pattern identifiers. Keep the original columns available for likelihood weighting and exact hash verification.
3. **Form evidence-balanced parent windows.** Use an information target with minimum and maximum physical spans. Mark windows that fail the information target and preserve their coordinates.
4. **Construct a bounded candidate-tree set.** Reuse neighbouring trees, a backbone and a small number of local searches. Score the same character patterns on each tree, with explicit taxon correspondences.
5. **Search scored cuts.** Evaluate admissible locations with prefix sums of the screening scores. Use an explicit same-tree option, a calibrated penalty, and minimum evidence on both sides. Retain the best cut's surrounding range and competing local maxima.
6. **Revisit the provisional partition.** Try merges, nearby shifts and joint two-cut alternatives in suspicious or weakly resolved regions. Use overlapping windows to reduce dependence on early recursive choices.
7. **Build the inference input.** Preserve all likelihood sites. Keep the rate/κ partition explicit and construct the common refinement if the inference engine supports separate partitions. Freeze the chosen grid for a conditional run, or derive a full-support proposal kernel before using it adaptively.
8. **Fit and check sensitivity.** Compare multiple initial states, representative-panel choices, thresholds and grid resolutions against a declared fine-grid baseline. Retain posterior distributions and information diagnostics for interpretation.

A proposed candidate table should include the representative alignment cut, represented cut range and width, reference anchors, common-taxon identifiers, callable fraction, information counts, screening objective and score, threshold, candidate-tree provenance, and whether the candidate survived refinement. A separate starting-state table can describe its proposed topology blocks. These are proposed data products for an implementation, while the existing profile and posterior tables describe the current inferred quantities. [Current posterior outputs](outputs.md)

## Computational cost and large collections

Let $r$ be the screening-panel size, $H$ its distinct patterns, $R$ the candidate-tree count and $m$ the admissible cut count. The costs below separate reading the data from topology search.

| Stage | Representative cost | Storage and assumptions |
| --- | --- | --- |
| Per-column base and callability scan | $O(nL)$ | $O(L)$ count arrays, or chromosome tiles |
| Hash-based grouping of complete columns | Expected $O(nL)$ plus equality verification | Full pattern and mask storage requires additional memory or another pass |
| Fixed-alphabet parsimony on candidate trees | $O(RrH)$ | Pattern/state storage and a workspace per worker |
| Prefix scores at candidate cuts | $O(RL)$ accumulation | $O(Rm)$ prefix values can retain only the queried cut locations |
| One parent search over all cuts | $O(Rm)$ without pair penalties | A joint arbitrary pair penalty can require $O(R^2m)$ |
| Balanced recursive one-cut search | About $O(Rm\log m)$ | Worst-case unbalanced recursion can require $O(Rm^2)$ |
| Exhaustive two-cut revision | $O(m^2)$ cut pairs before tree factors | Restricting the searched interval controls this expense |

The $O(L)$ count-array bound excludes explicit taxon masks and stored site patterns. Keeping one $n$-bit mask for every column costs $O(nL)$ bits. A stable small panel, window-local masks, compressed bitmaps or a second data pass can reduce that requirement, with their data-access costs recorded.

Reducing the grid alone leaves other bottlenecks in the present sampler. Alignment loading now obtains exact repeated-pattern weights and original-site mapping from Curupixa. The initial distance-based rate calculation compares taxon pairs. Likelihood caches grow with taxa, patterns, segments and proposal buffers. Explicit split storage for a tree can require $O(n^2)$ bits. At one million taxa, approximately one million internal splits of one million bits occupy about 125 GB even before further tree copies and likelihood buffers.

An analysis targeting millions of sequences therefore needs a separate strategy for the number of jointly inferred taxa, data layout and tree representation. Representative or lineage screens, backbone placement and focused posterior fits can make this candidate stage useful. Collapsing haplotypes or analysing a subset changes the inference target unless its weighting, expansion and probability model are derived. The screen should record that choice and calibrate its effect on rare or poorly represented changes.

## Calibrate the complete selection-and-inference procedure

Measure candidate reduction, runtime and peak memory together with inferential performance. Repeat the entire screen on every simulated alignment before fitting its reduced grid. A calibration using a grid chosen with the true boundaries would measure an easier procedure. Use separate simulation sets to choose thresholds and to assess final performance.

| Scenario | What the experiment isolates |
| --- | --- |
| One tree with rate, κ or composition changes | Spurious topology changes caused by evolutionary-model heterogeneity |
| A supported isolated change | Candidate recall, posterior localization and uncertainty |
| Several close changes with well-separated endpoint trees | Retention of regional discrepancy when locations are unresolved |
| A–B–A or another cancelling trajectory | Events a coarse endpoint comparison can miss |
| Long invariant runs and low divergence | The limit of positional information and sensitivity to the location prior |
| Changing taxon masks, gaps and alignment errors | Artifacts caused by changing support and uncertain homology |
| Uneven lineage sampling and rare affected taxa | Sensitivity to the screening panel and sample weighting |
| True changes inside coarse segments | Within-block mixture misspecification, separate from candidate-location error |

Report the fraction of known observable changes represented by a candidate range, the distribution of distance to the nearest retained candidate, and losses caused by merging or early recursion. Then assess posterior count and regional-discrepancy distributions, credible-set coverage, false positives, and sensitivity to grid width. Exact SPR on tractable small trees supplies a useful reference for the approximate distance. Simulated molecular events, changes in the generated genealogy and inferred topology-distance units should each retain their own labels.

For a few selected examples, repeat inference on the declared fine grid and on several reduced grids with the same evolutionary-parameter model. Compare the full distribution of $K$ and $D$, regional mass, topology support and uncertainty, using multiple independent runs. A different grid can change the fitted target and its prior. Record those changes when interpreting differences between runs. The documented score and topology-prior questions in the existing implementation also need resolution when a calibrated Bayesian target is required. [Current model questions](methods.md#interpretation-and-further-model-work)

A useful interpretation table for the future output keeps information availability visible.

| Observation and inference | Suggested description |
| --- | --- |
| Few callable observations | Insufficient observations for this comparison |
| Callable data with weak discrimination among trees | Topology or location unresolved at the tested scale |
| Adequate discriminatory information with low posterior change probability | Low inferred topology-change probability under the declared model and grid |
| Supported regional discrepancy with broad boundary mass | Regional change supported, individual locations uncertain |

These categories should follow measurable diagnostics and calibrated criteria. They distinguish biological histories that happen to yield the same observable trees from comparisons for which the data supply little discrimination. Posterior intervals describe uncertainty under the fitted model. Chain autocorrelation, effective sample size and Monte Carlo error require the temporal draws and separate convergence analysis. [Current posterior quantities](outputs.md)

## Primary sources

- **Martins, L. de Oliveira, Leal, É. and Kishino, H. (2008).** *Phylogenetic Detection of Recombination with a Bayesian Prior on the Distance between Trees*. PLoS ONE 3(7), e2651. Primary model, neighbouring-tree penalty and small-segment likelihood. The supplied manuscript excerpts also describe the closely spaced breakpoint experiment discussed above. [DOI 10.1371/journal.pone.0002651](https://doi.org/10.1371/journal.pone.0002651)
- **Martins, L. de Oliveira and Kishino, H. (2010).** *Distribution of distances between topologies and its effect on detection of phylogenetic recombination*. Annals of the Institute of Statistical Mathematics 62, 145–159. Distance distributions, prior sensitivity and posterior mosaic summaries. [DOI 10.1007/s10463-009-0259-8](https://doi.org/10.1007/s10463-009-0259-8)
- **Shannon, C. E. (1948).** *A Mathematical Theory of Communication*. Bell System Technical Journal 27, 379–423 and 623–656. Definition and properties of discrete entropy. [First-part DOI 10.1002/j.1538-7305.1948.tb01338.x](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x)
- **Fitch, W. M. (1971).** *Toward Defining the Course of Evolution. Minimum Change for a Specific Tree Topology*. Systematic Zoology 20(4), 406–416. Unordered character parsimony on a supplied tree. [DOI 10.2307/2412116](https://doi.org/10.2307/2412116)
- **Fischer, M. and Kelk, S. (2016).** *On the maximum parsimony distance between phylogenetic trees*. Annals of Combinatorics 20, 87–113. Maximum parsimony distance and its relationship to rearrangement distances. The character conditions and the elementary bound used here are stated and proved in the tutorial.
- **Lewis, P. O. (2001).** *A Likelihood Approach to Estimating Phylogeny from Discrete Morphological Character Data*. Systematic Biology 50(6), 913–925. Ascertainment conditioning when character selection changes the observation process. [DOI 10.1080/106351501753462876](https://doi.org/10.1080/106351501753462876)
- **Kosakovsky Pond, S. L., Posada, D., Gravenor, M. B., Woelk, C. H. and Frost, S. D. W. (2006).** *GARD. A genetic algorithm for recombination detection*. Bioinformatics 22(24), 3096–3098. A primary example of scored phylogenetic partition search. [DOI 10.1093/bioinformatics/btl474](https://doi.org/10.1093/bioinformatics/btl474)
- **Fryzlewicz, P. (2014).** *Wild binary segmentation for multiple change-point detection*. Annals of Statistics 42(6), 2243–2281. Searching varied intervals for multiple changes under its stated statistical assumptions. [DOI 10.1214/14-AOS1245](https://doi.org/10.1214/14-AOS1245)
- **Killick, R., Fearnhead, P. and Eckley, I. A. (2012).** *Optimal Detection of Changepoints With a Linear Computational Cost*. Journal of the American Statistical Association 107(500), 1590–1598. Dynamic programming and pruning assumptions for additive penalized segmentation. [DOI 10.1080/01621459.2012.737745](https://doi.org/10.1080/01621459.2012.737745)
- **Hastings, W. K. (1970).** *Monte Carlo sampling methods using Markov chains and their applications*. Biometrika 57(1), 97–109. Proposal-probability accounting for a declared sampling target. [DOI 10.1093/biomet/57.1.97](https://doi.org/10.1093/biomet/57.1.97)
