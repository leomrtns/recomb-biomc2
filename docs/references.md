# Scientific references and provenance

The application sources use the MIT licence and retain original author attribution. Curupixa and libyaml use MIT project licences and retain their incorporated-component notices. Scientific citations describe the models and algorithms used by this program. Source-level ownership and function navigation are recorded in the source map.

## Recombination model

- Leonardo de Oliveira Martins, Élcio Leal and Hirohisa Kishino (2008). *Phylogenetic Detection of Recombination with a Bayesian Prior on the Distance between Trees*. PLoS ONE 3(7), e2651. The primary description of the branch-integrated substitution model, tree mosaic and distance prior. [DOI 10.1371/journal.pone.0002651](https://doi.org/10.1371/journal.pone.0002651)
- Leonardo de Oliveira Martins and Hirohisa Kishino (2010). *Distribution of distances between topologies and its effect on detection of phylogenetic recombination*. Annals of the Institute of Statistical Mathematics 62, 145–159. Discusses tree-distance distributions and their role in recombination inference. [DOI 10.1007/s10463-009-0259-8](https://doi.org/10.1007/s10463-009-0259-8)

## Substitution and likelihood

- Masami Hasegawa, Hirohisa Kishino and Taka-aki Yano (1985). *Dating of the human-ape splitting by a molecular clock of mitochondrial DNA*. Journal of Molecular Evolution 22, 160–174. Source of the HKY substitution model. [DOI 10.1007/BF02101694](https://doi.org/10.1007/BF02101694)
- Joseph Felsenstein (1981). *Evolutionary trees from DNA sequences. A maximum likelihood approach*. Journal of Molecular Evolution 17, 368–376. Describes the pruning recursion for summing ancestral states. [DOI 10.1007/BF01734359](https://doi.org/10.1007/BF01734359)

## Markov chain sampling

- Nicholas Metropolis, Arianna W. Rosenbluth, Marshall N. Rosenbluth, Augusta H. Teller and Edward Teller (1953). *Equation of State Calculations by Fast Computing Machines*. Journal of Chemical Physics 21, 1087–1092. [DOI 10.1063/1.1699114](https://doi.org/10.1063/1.1699114)
- W. Keith Hastings (1970). *Monte Carlo sampling methods using Markov chains and their applications*. Biometrika 57(1), 97–109. [DOI 10.1093/biomet/57.1.97](https://doi.org/10.1093/biomet/57.1.97)
- Charles J. Geyer (1991). *Markov chain Monte Carlo maximum likelihood*. In E. M. Keramidas, editor, Computing Science and Statistics, Proceedings of the 23rd Symposium on the Interface, 156–163. Reference for Metropolis-coupled chains. [Author's publications](https://www.stat.umn.edu/geyer/)
- S. A. Al-Awadhi, M. Hurn and C. Jennison (2004). *Improving the acceptance rate of reversible jump MCMC proposals*. Statistics & Probability Letters 69(2), 189–198. Reference for using intermediate MCMC updates within a dimension-changing proposal. [DOI 10.1016/j.spl.2004.06.025](https://doi.org/10.1016/j.spl.2004.06.025)

## Tree comparison

- David F. Robinson and Leslie R. Foulds (1981). *Comparison of phylogenetic trees*. Mathematical Biosciences 53(1–2), 131–147. Source of the split symmetric-difference distance. [DOI 10.1016/0025-5564(81)90043-2](https://doi.org/10.1016/0025-5564(81)90043-2)
- Harold W. Kuhn (1955). *The Hungarian method for the assignment problem*. Naval Research Logistics Quarterly 2(1–2), 83–97. Background for the split assignment computation. [DOI 10.1002/nav.3800020109](https://doi.org/10.1002/nav.3800020109)
- Roy Jonker and Anton Volgenant (1987). *A shortest augmenting path algorithm for dense and sparse linear assignment problems*. Computing 38, 325–340. Background for the Curupixa assignment solver used by Hdist comparisons and approximate dSPR split matching. [DOI 10.1007/BF02278710](https://doi.org/10.1007/BF02278710)

The splitset assignment and pruning sources retain attribution to guenomu and its later genefam-dist implementation. Their greedy dSPR result depends on the selected disagreement and assignment tie handling. Record the selected metric and software revision with a published analysis. Curupixa's cladistic-distance guide describes differences between its modern checked interfaces and historical variants. [Curupixa cladistic distances](https://github.com/leomrtns/curupixa/blob/main/docs/cladistic-distances.md)

## Random streams and reusable runtime

Curupixa supplies the checked runtime, logging, random stream and collection interfaces used by the application integration. The current implementation and its recorded numerical and licensing sources are maintained upstream. Consult that documentation when interpreting a change in the unpinned dependency. [Curupixa runtime](https://github.com/leomrtns/curupixa/blob/main/docs/runtime-and-hashing.md) [Curupixa random generators](https://github.com/leomrtns/curupixa/blob/main/docs/random-hashing.md)

The historical sampler used a combined Tausworthe generator described by Pierre L'Ecuyer in *Maximally Equidistributed Combined Tausworthe Generators*, Mathematics of Computation 65(213), 203–213 (1996). Migrating to Curupixa's per-worker stream changes seeded sequences. A seed must be interpreted together with the generator and implementation revision. [DOI 10.1090/S0025-5718-96-00696-5](https://doi.org/10.1090/S0025-5718-96-00696-5)

## Input representations

- David R. Maddison, David L. Swofford and Wayne P. Maddison (1997). *NEXUS. An extensible file format for systematic information*. Systematic Biology 46(4), 590–621. Describes NEXUS blocks, commands, tree declarations and taxon translation. [DOI 10.1093/sysbio/46.4.590](https://doi.org/10.1093/sysbio/46.4.590)
- Charles Semple and Mike Steel (2003). *Phylogenetics*. Oxford University Press. Background on binary phylogenetic trees and Newick representations.

## Posterior descriptive statistics

- Rob J. Hyndman and Yanan Fan (1996). *Sample quantiles in statistical packages*. The American Statistician 50(4), 361–365. The exported integer quantiles use the inverse empirical-CDF convention described as type 1. [DOI 10.1080/00031305.1996.10473566](https://doi.org/10.1080/00031305.1996.10473566)
