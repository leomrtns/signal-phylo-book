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
