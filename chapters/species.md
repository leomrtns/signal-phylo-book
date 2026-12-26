# Species relationships from gene families

Suppose that species A contributes two copies of a gene and species B contributes one. A gene tree has three tips for these species, while the species tree has two. Which tree should we change to compare their relationships? Let $\sigma(u)$ denote the species of gene copy $u$. We can use this map in either direction, depending on the question.

## Expand species to copies or project copies to species

To evaluate ordinary unrooted split distances between a gene tree and a proposed species tree, expand every species split to the ordered copy set. For species side $A$, its copy side is $\{u:\sigma(u)\in A\}$. Multiple copies enter together. Species without a sampled copy contribute no bits. In a branch-length representation the observed copies of a species can attach to a common vertex by zero-length edges. The incoming species edge retains its length. This creates an unresolved group of copies without inventing an order of divergence among them. Curupixá exposes these comparisons through `crpx_gene_species_splitsets` and `crpx_gene_species_comparison_new`. Their natural units concern copies.

Projection reverses the direction of the question. Given one gene edge with copy sides $X,Y$ and represented species set $P$, form the two species splits
$$
\sigma(X)\mid P\setminus\sigma(X)
\quad\text{and}\quad
\sigma(Y)\mid P\setminus\sigma(Y).
$$
If each species occurs on just one side, these describe the same unordered split. If a species occurs on both sides, the two candidates can differ. In `A1 B C1 | A2 D E`, reading the first side gives `ABC | DE` and reading the second gives `ADE | BC`. Both are informative. Each operation groups all species seen on the chosen side, so the rule produces at most two candidates even when several species overlap. Enumerating every possible independent assignment of overlapping species would be a different rule.

`crpx_species_edge_projection` and `crpx_species_splitset_projection` discard candidates with fewer than two observed species on either side and count equal projections of one edge once. They preserve a common species order. If F is absent from the above family, a presence mask over ABCDEF records `111110`, while side DE has bits `000110`. Form its opposite as the presence mask intersected with the bitwise complement. F remains unconstrained, so both `ABCF | DE` and `ABC | DEF` match. A single mask represents $2^r$ placements of $r$ missing species.

When comparing a complete candidate, `crpx_species_projection_support` restricts it to each family's observed species. It credits the family's weight at most once per candidate. Distinct training edges yielding the same projected split therefore have a separate multiplicity from the number of supporting families. An incomplete family can support several incompatible completions. These weights can prioritise candidates for a compatible consensus or a sampling heuristic. They do not supply counts of parent and child divisions occurring together within a rooted tree. Those joint counts are needed for an empirical conditional clade distribution.

## Paralogy-aware quartets

A quartet on four species can arise from many choices of gene copies. If their copy counts are $m_1,\ldots,m_4$, there are $\prod_i m_i$ possible selections even before testing their branching relationships. Duplicating a locus in one species can increase the raw vote for the same evolutionary event.

The ASTRAL-Pro score addresses this redundancy using a rooted binary gene tree with internal vertices already tagged as duplications or speciations [@zhang2020]. The descendant species sets on opposite sides of a speciation must be disjoint. For four copies of distinct species, examine the gene-tree lowest common ancestors (LCAs) of all four triples. Each must be a speciation. The deepest of these LCAs identifies the event used to group equivalent quartets on those four species. Curupixá calls this gene node the quartet's `anchor`. Each qualifying class contributes once. Different ancestral loci can still define different classes for the same set of species.

`crpx_paralog_quartets_new` prepares the classes by examining the possible copy quartets and sorting qualifying records. This can be expensive for a large gene family since the number of possible quartets is $\binom{N_g}{4}$. `crpx_paralog_quartets_score` then evaluates a proposed species tree in time linear in the retained classes, reporting agreement, conflict and unresolved species quartets. Species relationships here are unrooted even though gene events require a root. Rooting and tagging the input and searching over a constrained set of candidate species trees are additional parts of a full ASTRAL-Pro analysis.

## From distances among copies to distances among species

For a fixed species pair, let $d_{fr}$ be the distance for observed copy pair $r$ in family $f$, and $m_f$ the number of such pairs. Distances can count edges or sum lengths along a path. Define
$$
\bar d_f=\frac{1}{m_f}\sum_r d_{fr},\qquad d_f^*=\min_r d_{fr}.
$$
For family weights $w_f>0$ one can average either quantity across observed families, or select its minimum. A pooled mean weights each observed copy pair by its family weight,
$$
\bar d_{\mathrm{pooled}}=
\frac{\sum_f w_f m_f\bar d_f}{\sum_f w_f m_f}.
$$
The [super_distance implementation](https://github.com/leomrtns/super_distance) illustrates how to combine distances within and across families. An average of family means gives each family its stated weight regardless of duplication. A pooled mean additionally favours copy-rich families. A within-family minimum can help when a close homologous pair is accompanied by divergent copies. Its sampling behaviour also changes with the number of available pairs. More opportunities to draw an extreme distance tend to reduce the minimum.

For example, one family contributes $2,4,6,8$ and another contributes $12$. With equal family weights the mean of means is $8.5$, the mean of minima is $7$, the pooled mean is $6.4$, the minimum of means is $5$, and the minimum of minima is $2$. When every represented species has one copy the within-family choices agree. The across-family mean and minimum may still differ.

The `crpx_family_distances_add` accumulator processes one family at a time, including a direct path for single-copy mappings. `crpx_family_distances_export` returns a species matrix and optionally the number of contributing families per pair. A missing pair remains unknown. Variation in pair coverage can create systematic differences between entries. A common data scale, the coverage matrix and a sensitivity analysis of the aggregation rule are often more informative than a single reconstructed tree.

Average internode distances followed by neighbour joining underlie NJst [@liu2011]. ASTRID explores reconstruction from these average distances with different tree-building procedures [@vachaspati2015]. Distinguish counting internal vertices from counting edges. On a path between distinct leaves the former is one less than the latter. Normalising branch lengths to a common total is another possible transformation when families differ greatly in their length scales. The interpretation of the resulting units should accompany the aggregation rule.

## Estimating a missing distance

Three useful approximations follow from three different assumptions. For missing $d_{ij}$, a path through $k$ has length $d_{ik}+d_{kj}$, an upper bound for any metric. An ultrametric gives the tighter bound $\max(d_{ik},d_{kj})$. A tree with unequal root-to-tip distances need not satisfy the ultrametric bound.

For additive tree distances, the two largest of the three quartet sums coincide [@buneman1971]. Define
$$
A=d_{ij}+d_{kl},\quad B=d_{ik}+d_{jl},\quad C=d_{il}+d_{jk}.
$$
Then $A\le\max(B,C)$. When $B\ne C$, the missing sum $A$ must equal the larger of them. Thus $\max(B,C)-d_{kl}$ is an upper bound, sometimes exact. Take the smallest non-negative available bound over witness pairs $k,l$. If every witness gives equal cross sums, a positive internal edge separating $ij$ from all other leaves may remain undetermined. With noisy distances the minimum over many witnesses can introduce downward bias.

The Core operation `crpx_distance_matrix_complete` uses synchronous rounds so a newly estimated pair can enter only a later round. The path and ultrametric rules cost at most $O(n^3)$ per round and four-point completion $O(n^4)$. In the [recorded 20-tip additive example](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/distance-kernels.tsv), masking one pair at a time gave mean absolute errors about 0.021, 2.684 and 4.011 for four-point, path and ultrametric estimates respectively. Four-point completion took roughly four to five times as long. That comparison supports trying the four-point rule for nearly additive measurements. A validation experiment should also mask whole blocks of pairs if that resembles the actual missingness.

Alternatives include fitting lengths on a proposed topology using only observed pairs, or using a joining procedure designed for incomplete matrices such as NJ\* or BioNJ\* [@criscuolo2008]. An imputed entry can help construct a tree, but treating it as an independent observation in uncertainty calculations would count some of the original information twice.

## Can we reuse a posterior sample of gene trees?

One family gives us three gene trees with frequencies 60%, 30% and 10%. Must the first tree still be the most probable once we have seen the other families? To answer this question we need to know which prior produced those frequencies. We shall work through a small example of the two-stage analysis used in *guenomu* [@martins2016; @martins2017].

### From discrepancies to a conditional distribution

Let $S$ be a rooted, resolved species tree with one tip per species, and $G_i$ an unrooted, resolved gene tree for family $i$. Condition on the sampled copies and their map to species. Two paralogues in one species remain distinct labelled tips. A species absent from family $i$ can occur in other families. We shall use a uniform prior on rooted species topologies and no species branch lengths. Missing copies themselves contribute no sampling likelihood under this conditioning.

Write $\mathcal G_i$ for all possible such gene topologies on the observed copy set. For each discrepancy $d_j(g,S)$ choose a fixed positive scale $m_{ij}$ in its own units, for instance an upper bound on the number of duplications for a family of that size. The following model assigns mass to individual topologies [@martins2016],
$$
\begin{aligned}
f_i(g;x)&=\exp\left\{-\sum_j\frac{d_j(g,S)}{m_{ij}\lambda_{ij}}\right\},\\
Z_i(x)&=\sum_{g\in\mathcal G_i}f_i(g;x),\\
p(G_i=g\mid x)&=f_i(g;x)/Z_i(x),
\end{aligned}
$$
where $x=(S,\lambda)$ collects the species tree and positive, dimensionless family scales. Increasing one standardised discrepancy by $\lambda_{ij}$ reduces the relative weight by a factor $e$ at fixed values of the others. The scales need not equal the mean standardised discrepancies. The numbers of topologies at the various distances also enter those means.

A [reconciliation](reconciliation.md) may count duplications and losses, or extra lineages. A gene tree without a root can be evaluated at each possible root. The root optimising the duplication and loss criterion may differ from the one minimising extra lineages. Using these minima in a score differs from integrating over a common unknown root. Split discrepancies after expansion to copies give another choice. If all scores ignore the species root, rerooting $S$ leaves the conditional probabilities unchanged. With equal prior mass per rooting the data then cannot prefer one root on a given unrooted tree.

The scores need not be independent measurements. They are functions of the same two trees. If two standardised scores coincide for every pair, only the sum of their inverse scales enters the exponent. Even a long alignment cannot separate their contributions through this factor alone. Nor is a fitted duplication penalty a duplication rate per unit time.

In the hierarchical model the $\lambda_{ij}$ are conditionally independent exponentials of mean $\lambda_{0j}$, shared across families for discrepancy $j$. Each $\lambda_{0j}$ has its own exponential prior of fixed mean. A small common mean favours close agreement but allows individual families to depart from it. Conditional on $g$, integrate that family's substitution parameters and lengths under their sequence-model priors to give $m_i(D_i\mid g)$. Assuming conditional independence across families, the [posterior](bayesian.md) is proportional to
$$
p(S)p(\lambda_0)p(\lambda\mid\lambda_0)
\prod_i m_i(D_i\mid G_i)\frac{f_i(G_i;x)}{Z_i(x)}.
$$
Linkage or overlapping alignments may invalidate the product. The same sites should not contribute twice through two apparently separate families.

### Importance sampling and the first prior

Suppress the family index. Suppose an earlier analysis used a topology prior $u(g)$ and exactly the same conditional sequence model and priors for lengths. Its posterior mass is
$$
r(g)=m(D\mid g)u(g)/C,\qquad
C=\sum_g m(D\mid g)u(g).
$$
We want to average over possible gene trees at fixed $x$. Multiply and divide by $u(g)$, assuming it is positive wherever the new integrand is positive. This gives the importance sampling identity
$$
\begin{aligned}
a(g;x)&=\frac{f(g;x)}{Z(x)u(g)},\\
\sum_g m(D\mid g)p(g\mid x)&=C\,E_r[a(G;x)].
\end{aligned}
$$
Thus the sample mean of $a$ estimates the family's marginal likelihood relative to the first analysis. The unknown $C$ is common to all $x$. For a conditional expectation of a statistic $h(G)$ we can instead use
$$
\frac{\sum_{s=1}^N a(g_s;x)h(g_s)}
     {\sum_{s=1}^N a(g_s;x)},\qquad g_s\sim r.
$$
Both $Z(x)$ and $C$ cancel in this ratio. It is generally biased at finite $N$ but consistent under the law of large numbers. Sampling a stored draw with probability proportional to its weight gives a draw from this empirical reweighted distribution [@smith1992].

Take $u=(1/2,1/4,1/4)$ and relative distance weights $f=(1/4,1,1/4)$. The second tree agrees best with this species tree. The ten stored observations have multiplicities $(6,3,1)$. We can do the calculation on the compressed sample.

```python
count = [6, 3, 1]
prior = [0.5, 0.25, 0.25]
f = [0.25, 1, 0.25]
a = [v / u for v, u in zip(f, prior)]  # common Z omitted
mass = [n * v for n, v in zip(count, a)]
print([m / sum(mass) for m in mass])
print(sum(mass)**2 / sum(n*v*v for n, v in zip(count, a)))
```

The new masses are $3/16$, $12/16$ and $1/16$. Multiplying the frequencies by $f$ alone would give $6/19$, $12/19$ and $1/19$, retaining the first analysis's preference for tree 1. Changing the branch length prior as well would generally require more information than a file of topologies.

The second line of output is about 5.07. The importance weight diagnostic $(\sum_s a_s)^2/\sum_s a_s^2$ ranges from one to $N$ and measures how concentrated the weights are among **draws**. The denominator uses $n_g a_g^2$ for multiplicity $n_g$, even when the file has just one row for $g$. This diagnostic ignores [serial dependence](bayesian.md). A tree absent from every stored draw receives no mass, whatever its importance. Compare independent first-stage samples and repeat with more trees before attaching precision to a species split.

### Using the sample as a proposal

We can also carry a current gene tree in a Markov chain. At fixed $x$ propose $g'$ independently from $r$. The target conditional on $x,D$ is proportional to $r(g)a(g;x)$. The reverse-to-forward proposal ratio is $r(g)/r(g')$, leaving
$$
R=\frac{a(g';x)}{a(g;x)}
  =\frac{f(g';x)u(g)}{f(g;x)u(g')}.
$$
With a uniform first prior this requires only two distance scores. For several independent tries with weights $a$, the [GMTM selection correction](proposals.md) reduces the ratio to the sum of the forward weights divided by the sum of the reference weights. If we substitute empirical frequencies for $r$ in both the proposal and the conditional target, we sample an approximation restricted to the file. Drawing more proposals from that file cannot enlarge its support.

This explains the two gene tree updates in the [importance sampling branch of guenomu](https://github.com/leomrtns/guenomu/blob/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/src/mcmc_chain_proposal.c). One draws a single topology according to the input frequencies and the other uses several trials. In the simple move, raising the distance factor to a power $\beta$ leaves the proposal frequencies unchanged. For a uniform first prior this particular update targets a conditional proportional to $r(g)f(g;x)^\beta$. Raising the entire conditional to $\beta$ would also raise $r(g)$ to that power.

## When the normalising constant moves

Now hold the gene trees fixed and change the species tree or a distance scale. Can we still drop $Z_i$? Consider two hypothetical rows of weights on three gene trees, $f_x=(1,1,1)$ and $f_y=(1/2,1/8,1/8)$. For the first gene tree alone the raw score favours $x$ by two to one. Its conditional probability is $1/3$ under $x$ and $2/3$ under $y$. Normalisation reverses the preference. In this illustration the scores are invented to isolate the denominator.

The overall evidence for the data cancels in a posterior ratio. The normaliser inside the conditional distribution can itself depend on the proposed state. This is the *doubly intractable* problem [@murray2012]. A sum over the trees in the input file would be especially misleading here. The missing trees may be perfectly plausible under the distance model before we observe any sequences.

### An exchange inside a multiple-try move

Write $F_x(G)=\prod_i f_i(G_i;x)$, $Z_x=\prod_i Z_i(x)$ and $b(x)=p(S)p(\lambda\mid\lambda_0)$, holding $\lambda_0$ fixed. Draw several proposals for $x$, select $y$ using computable weights such as $F_y(G)$ and construct the reverse list. Let $s_f,s_r$ be the probabilities of the paired slots. Without further work the ratio would be
$$
R_0=\frac{b(y)q(x\mid y)s_r}{b(x)q(y\mid x)s_f}
    \frac{F_y(G)}{F_x(G)}\frac{Z_x}{Z_y}.
$$
Only for the selected $y$, draw a vector of auxiliary gene trees $A$ from $F_y(A)/Z_y$, **without** conditioning on the alignments. Pair this event with generating the same $A$ under $x$ on reversal. The extra ratio of generation probabilities is
$$
\frac{F_x(A)/Z_x}{F_y(A)/Z_y}.
$$
Multiplication cancels both unknown constants. The exchange move in *guenomu* [@martins2016] uses the resulting ratio
$$
R=\frac{b(y)q(x\mid y)s_r}{b(x)q(y\mid x)s_f}
   \frac{F_y(G)F_x(A)}{F_x(G)F_y(A)}.
$$
Accept with probability $\min(1,R)$ and discard $A$. The current gene trees $G$ remain in place. Factors independent of the gene topology, even scale-dependent prefactors, cancel between $G$ and $A$ if used consistently. A familiar continuous exponential density prefactor alone cannot normalise a discrete distribution of trees.

In the [multiple-try species update](https://github.com/leomrtns/guenomu/blob/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/src/mcmc_chain_proposal.c#L139-L229), the distance scores for several proposed species trees are evaluated against the same current gene trees. Only the selected species tree requires auxiliary simulation when the correction is enabled. The [distance score](https://github.com/leomrtns/guenomu/blob/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/src/mcmc_chain_common.c#L503-L510) also subtracts $\log\lambda_{ij}$ per term. These terms cancel at fixed scales. When scales change, omitting the exchange correction would leave them in the ratio.

In the three-tree illustration suppose there is one try, the proposal is symmetric and the two parameter states have equal prior mass. For a move from $x$ to $y$ with the first gene tree observed, $A$ has probabilities $(2/3,1/6,1/6)$. The ratios are $(1,4,4)$, so every move is accepted. On reversal the auxiliary draw is uniform and the mean acceptance is $(1+1/4+1/4)/3=1/2$. This is just the required twofold preference for $y$.

### How close is an auxiliary simulation?

The cancellation requires a draw with the stated distribution. Starting a second chain at $G$ and running a fixed number of transitions generally gives a different law [@liang2010]. In the example, zero transitions would give $A=G$ and acceptance one in both directions. As a check, take an inner kernel which stays put with probability $1/2$ and otherwise draws afresh from the desired law. After $m$ steps the chance of never refreshing is $2^{-m}$. The reverse acceptance becomes $1/2+2^{-m-1}$, while the forward acceptance remains one. Even this rapidly mixing kernel leaves an error that a longer outer run cannot remove.

The [auxiliary simulation](https://github.com/leomrtns/guenomu/blob/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/src/mcmc_chain_proposal.c) starts from the current gene tree. The [control settings](https://github.com/leomrtns/guenomu/blob/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/src/control_file.c) initialise `n_mc_samples` to two. Setting it to zero skips the auxiliary correction altogether. This differs from substituting $A=G$ in the formula. The analyses reported in the model paper explicitly neglected the partition function to reduce the computational cost [@martins2016]. Agreement of point estimates in a preliminary comparison gives little information about the error in posterior probabilities.

On small families we can sum over all gene trees and compare split probabilities under exact normalisation, progressively longer auxiliary simulations and omission of the normaliser. Keep the first-stage sample fixed for this comparison. Varying that sample separately measures another source of error. Also distinguish the optimisation runs described in the *guenomu* protocol [@martins2017] from posterior samples. Frequencies of endpoints of simulated annealing cycles measure where repeated searches finish. When [summarising trees](tree-distributions.md), pooling over root placements changes the estimand again.
