# Summarising and sampling tree topologies

A collection of trees can answer at least three questions. Which single topology represents the sample under a stated loss? How many separate representatives would be useful? How can we generate plausible additional trees? The information required for one question can be insufficient for another. In particular, a table of split frequencies preserves every expected Robinson–Foulds loss, yet can discard the information needed to sample trees from a fitted conditional clade distribution.

## Observed trees and their weights

Within a tree space use the same distinct tip labels and the same interpretation of rootedness. With $n_i$ copies of observation $i$ and an optional non-negative factor $a_i$, its relative frequency is $p_i=n_i a_i/\sum_j n_j a_j$. To obtain a topology frequency, add the frequencies of all entries with that topology, even when their branch lengths differ. If the input is a posterior sample, multiplicities already reflect posterior sampling. A further likelihood factor usually changes the target. If the input comes from importance sampling, derive the factors as the desired density divided by the sampling density. Feeding raw likelihoods to a collection chosen by an optimiser rarely has that interpretation.

`crpx_tree_summary_new` constructs the summaries. `crpx_tree_summary_new_from_log_factors` subtracts the largest log factor before exponentiation. Keep the original trees when annotations matter. An empirical draw selects an actual entry and can preserve its lengths. A newly constructed topology may have no such information.

For topology frequencies $p_t$ the Shannon entropy is $H=-\sum_t p_t\log p_t$ and the effective number of equally frequent topologies is $e^H$. With probabilities $(0.60,0.25,0.15)$, $H\simeq0.938$ nats and $e^H\simeq2.55$. The smallest high-frequency set covering at least 80% consists of the first two topologies, with actual coverage 85%. `crpx_tree_summary_diagnose` gives these quantities, including the number of distinct topologies. They describe frequency concentration. To estimate the effective sample size of a Markov chain one additionally needs the temporal order and a function whose autocorrelation matters.

Two compact groups of very similar topologies can have the same entropy as an equally frequent collection of mutually distant trees. As a second diagnostic, inspect the distribution of pair distances and the reduction in average distance when moving from one to two or more representatives.

A rooted clade is a set of descendants. An unrooted split is an unordered division of the entire tip set. The [distinction between the two](tree-distances.md) determines which features enter the calculation. We use Robinson–Foulds (RF) distance to count features present in exactly one of two trees.

For [Markov chain samples](bayesian.md), include the iterations in which a proposed tree was rejected. For [reweighted gene trees](species.md) distinguish a topology's multiplicity from its importance weight per observation. Both enter its mass, but they play different roles in estimating the precision of a summary.

In a [sequential Monte Carlo population](sequential.md), descendants of one original tree can later acquire different topologies. The number of different ancestors and the number of different trees are therefore two different measures of diversity.

## Point estimates as decisions

Let $F(T)$ be the features of topology $T$ and $f_s=\Pr(s\in F(T))$. A feature means a non-trivial clade for rooted trees or a split for unrooted trees. For candidate $U$, expand its RF loss against a draw $T$,
$$
\begin{gathered}
E[\mathrm{RF}(U,T)]\\
=E[|F(T)|]+\sum_{s\in F(U)}(1-2f_s).
\end{gathered}
$$
A feature with support above one half decreases the loss. Two such features must occur together in some complete tree since their probabilities sum to more than one. They are therefore mutually compatible. The majority-rule consensus retains precisely the features with support above one half [@margush1981]. For a common complete sample, it therefore minimises expected RF when unresolved outputs are allowed. Once weakly supported compatible relationships are also desired, extended majority consensus considers features in decreasing support and accepts each one compatible with the previously retained set. A support below one half can increase expected RF even while increasing the resolution. Under a constraint of fixed resolution, the number of terms becomes constant and maximising summed support is the objective. Greedy addition alone carries no general guarantee of attaining that constrained optimum.

Other choices give different answers.

- Empirical maximum a posteriori (MAP), when the input is a posterior sample, picks the most frequent observed topology. It minimises expected zero–one loss on exact topology matches.
- Maximum clade credibility (MCC) selects the observed binary topology with greatest $\sum_{s\in F(U)}\log f_s$. Curupixá uses the corresponding split score for unrooted trees. A very weak relationship is costly under this criterion.
- Highest independent posterior subtree reconstruction (HIPSTR) expands the search by combining observed divisions of different subtrees [@baele2025]. Its score uses marginal credibility. Its output need never have occurred as a complete tree.
- MrHIPSTR first maximises the number of majority relationships and then the log credibility among ties.
- Quartet agreement rewards each four-taxon subset on which both trees display the same resolution. An unresolved quartet contributes no agreement. Curupixá can search just the observed candidates or improve the best observed tree by nearest-neighbour interchanges (NNIs). The latter gives a local search over a much larger space. Even for identical tip sets, maximising a sum of competing quartet scores globally is a difficult problem.

MCC and HIPSTR use the product of marginal supports as a criterion. Because a tree imposes strong dependencies among its relationships, that product by itself has no general interpretation as a normalised topology probability.

## One hierarchy of observed divisions, several algorithms

For each parent set $C$ store each observed binary division into disjoint children $A,B$ with $A\cup B=C$. Smaller sets can be solved before larger ones. If $S$ is zero at tips, compute
$$
S(C)=\max_{A,B}\{w(C,A,B)+S(A)+S(B)\}.
$$
The maximum ranges over recorded divisions $(A,B)$ with $A\mathbin{\dot\cup}B=C$. Remembering the winning division for each set recovers a full tree. HIPSTR uses $w=\log f_C$ for informative groups, zero for trivial groups. MrHIPSTR uses a pair of scores with lexicographic comparison. The most probable tree under a fitted conditional clade distribution uses $w=\log p(A,B\mid C)$. These objectives can differ while using exactly the same subproblems. Once the division graph and its processing order exist, the optimisation examines each stored division once. Building that graph across many different trees can dominate the cost. A linear traversal of one input tree gives no bound independent of the number of distinct observations and divisions.

The conditional clade probability (CCP) of a division in a fully resolved sample is
$$
p(A,B\mid C)=\frac{\sum_i p_i\,\mathbf{1}\{C\to A,B\text{ in }T_i\}}
                         {\sum_i p_i\,\mathbf{1}\{C\text{ in }T_i\}}.
$$
Start at the full set, sample a child pair from this distribution, then recurse independently within each child. Every division yields strictly smaller sets, and the probabilities for each parent sum to one. Induction from the tips gives the normalised distribution
$$
p_{\mathrm{CCD1}}(T)=\prod_{C\text{ internal in }T} p(A_C,B_C\mid C).
$$
This is the CCD1 form of a conditional clade distribution (CCD) [@larget2013; @berling2025]. It captures divisions given a parent and assumes independence between the resolutions in its two children conditional on that division. Amalgamated likelihood estimation (ALE) uses these conditional probabilities to combine subdivisions of gene trees when summing over reconciliations with a species tree [@szollosi2013]. The same construction can generate trees from the observed divisions alone.

Suppose all sampled trees divide `ABCDEF` into `ABC` and `DEF`. Half resolve the children as `AB|C` and `DE|F`, and the other half as `AC|B` and `DF|E`. Drawing each subdivision independently gives four combinations with probability one quarter each. Two have never been observed. The empirical draw preserves the association between the two choices. CCD1 discards that association. Novelty can help exploration, but the lost dependence may represent real structure.

For unrooted binary trees with the same labels and weights, orient every tree from the same reference tip. Let $f_v$ be the frequency of the three groups meeting at internal vertex $v$ of a proposed tree, and $f_e$ the frequency of the split at an internal edge $e$. Each conditional factor contributes a vertex frequency divided by its parent split frequency. Trivial factors are one. For supported trees this yields
$$
p_{\mathrm{CCD1}}(T)=\frac{\prod_{v\text{ internal}}f_v}{\prod_{e\text{ internal}}f_e}.
$$
Both products are unrooted quantities. Moving the reference tip changes the conditional tables but preserves the resulting probability. An unobserved vertex division gives probability zero. Smoothing or conditioning on the sister group changes the derivation and calls for its own invariance check.

The empirical and CCD1 samplers in Curupixá can report the log probability of a topology. `crpx_tree_distribution_log_probability` evaluates a supplied topology and `CRPX_SUMMARY_CCP_MAP` finds the highest-probability CCD1 tree. The current CCP sampler requires binary observations after orientation. CCD0 parameterises the distribution through clade frequencies. CCD2 also conditions the division of a clade on its sister clade [@berling2025]. Each richer conditioning variable increases the number of possible contexts, some rarely observed. Compare held-out log probability, the proportion of held-out trees receiving zero probability and the accuracy of individual feature frequencies before adopting a more elaborate model.

## Subsplit Bayesian networks

A subsplit specifies the two daughter sets of a parent clade. A subsplit Bayesian network (SBN) can parameterise the root choice and subsequent daughter subsplits conditional on their parent subsplits [@zhang2018]. A local conditional distribution that depends only on the clade is a simpler special case. When the parent division is known, the sister clade can affect how its partner divides. Extra conditional information improves expressiveness and increases the number of combinations for which there may be little data. An explicit masking rule restricts the conditional probabilities to legal refinements.

For unrooted topologies one can introduce a latent root edge and sum probabilities over all rooted representations compatible with that topology. Such a sum needs a normalised model of rooted representations. Treating each representation as a full independent observation multiplies counts and can change the interpretation. Conditioning on a fixed reference leaf is a simpler construction with a different dependence structure. The general network and latent-root fit are further modelling options.

## Sampling when only split frequencies survive

Two rooted samples of equal-weight observations illustrate the information loss. In each row the listed parent is one child of the root and the remaining taxon is the other child.

| Parent | Child pair in sample I | Child pair in sample II |
| --- | --- | --- |
| ABC | AB and C | AC and B |
| ABD | AD and B | AB and D |
| ACD | AC and D | AD and C |

Both samples contain each of AB, AC, AD, ABC, ABD and ACD once. The CCD1 probability of `(((A,B),C),D);` is $1/3$ for sample I and zero for sample II. The example extends to unrooted splits by adjoining a common extra tip above the root.

A practical alternative uses one uniform variate $U_s$ for every positive support, sorts splits by decreasing $\log f_s-\log(-\log U_s)$ and accepts compatible splits in order. This is equivalent to sorting independent exponential times with rates $f_s$ from smallest to largest. In particular, a pair of conflicting candidates with rates 0.6 and 0.3 will be considered in that order with probability $0.6/(0.6+0.3)=2/3$. Other candidates may subsequently affect which survive. A weak split that never conflicts is retained in every draw. The input supports thus determine priority and generally differ from the frequencies among output trees. Unresolved regions can remain polytomous.

Curupixá also offers quartet guidance by sampling an observed resolution independently for each set of four taxa. A candidate split gains priority for agreeing resolutions and loses priority for conflicts. The cost grows with $\binom n4$, which motivates the explicit work limit. Several orders of compatible additions can lead to the same topology. Knowing the probability of one order is insufficient to recover the probability of its tree.

A more demanding research option asks for the maximum-entropy distribution over a stated set of candidate trees with specified feasible marginal supports. Constraining $E[\mathbf{1}_s]=f_s$ by Lagrange multipliers yields
$$
\begin{gathered}
p_\theta(T)=\exp\!\left(\sum_s\theta_s\mathbf{1}_s(T)-A(\theta)\right),\\
A(\theta)=\log\sum_T\exp\!\left(\sum_s\theta_s\mathbf{1}_s(T)\right).
\end{gathered}
$$
The gradient of $A$ contains the model's marginal frequencies. Fitting requires matching these to the target. Exact enumeration quickly becomes prohibitive, suggesting Monte Carlo estimates of the gradient using topology moves. Feasibility comes first. Two incompatible splits cannot have frequencies summing to more than one. Exact zeros and ones can put the solution on a boundary. With a specified restricted family of trees one could instead sum products by dynamic programming over disjoint divisions, checking that each topology has exactly one derivation. This remains a proposed extension.

## Representing disagreement with several trees or fewer taxa

A medoid is an observed tree. For $k$ representatives indexed by $J$, minimise
$$
F(J)=\sum_i p_i\min_{j\in J}d(T_i,T_j).
$$
For a single representative one can try every candidate. For several, Partitioning Around Medoids (PAM) adds one candidate at a time and then exchanges a representative with an unselected observation whenever this lowers the objective. A local optimum can depend on the starting set. `crpx_tree_space_medoids` reports a separate representative score equal to the combined frequency assigned to its cluster. Observation weights $p_i$ and the branch lengths used by a distance enter different parts of the calculation. Choose the distance explicitly. An unspecified metric triggers an RF fallback with a warning. A caller can also supply a symmetric dissimilarity. The version using greedy dSPR averages the two directions.

A curve of $F(J)$ against $k$, assignments and silhouette widths helps distinguish a sample containing a small number of modes from a diffuse continuum. A medoid retains the original metadata. Fitting new branch lengths from the trees assigned to its cluster produces a derived estimate on that medoid topology. Keep the distinction visible.

The maximum agreement subtree (MAST) problem asks for the largest set $S$ of taxa such that all restricted trees $T_i|_S$ coincide after suppressing redundant vertices. A topology represented only once still constrains the result. Ties can be numerous. For two incompatible resolved unrooted quartets every three-taxon restriction agrees. There are four maximum retained sets of size three and their intersection is empty. The kernel agreement subtree (KAST) is the restriction to the taxa common to all tied maxima [@swenson2012]. Selecting a single maximum subtree would hide the ambiguity.

For small trees one can enumerate subsets in decreasing size. A polynomial method for binary inputs uses shared rooted triples. For candidate representatives $a,b$ on different sides of a split, allow another tip $x$ on the $a$ side only if every tree displays $ax\mid b$, meaning that $a$ and $x$ share a more recent ancestor than either shares with $b$. Compute the analogous set for $b$, solve smaller compatible problems on the two sides and combine their best solutions. Intersect mandatory taxa across ties as the recurrence proceeds. For unrooted input, try each possible retained reference tip and read the other branches from that direction. Every non-empty optimum retains some tip. A graph of ties can encode exponentially many MASTs even when computing their size is polynomial. A cap on the number of returned examples should therefore be distinguished from the ability to compute the exact kernel. Curupixá uses bounded enumeration for multifurcations.

MAPminer seeks a high-frequency agreement subtree for a given number of removed taxa [@cranston2007]. By varying that number, we can ask how few taxa must be removed before one restricted topology accounts for at least a chosen fraction $q$ of the original weight. At retained set $S$ the objective is
$$
m(S)=\max_U \sum_i p_i\,\mathbf{1}\{T_i|_S=U\}.
$$
Start with all taxa. For increasing removal counts, maximise $m(S)$ at that count, optionally requiring protected taxa. With $q=1$ and positive weight on every tree, the smallest successful removal count corresponds to a MAST. At lower thresholds a fraction of up to $1-q$ can disagree. Exact enumeration is feasible for a few removals. Curupixá uses reproducible restarts and exchanges when the number of subsets exceeds a limit. A successful heuristic set certifies that its number of removals suffices. A smaller successful set could still exist. The same original topology can support several restricted results, so their reported frequencies may overlap.
