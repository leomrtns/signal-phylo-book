# Reconciling gene and species histories

Suppose each leaf of a gene tree is a copy of a gene, with a map $\sigma$ from copies to species. Several copies can map to the same species and some species can lack a sampled copy. The same input supports at least four distinct scientific questions.

| Question | Unit of comparison | Main assumption |
| --- | --- | --- |
| Where do the gene lineages fit in a species history? | Duplication, loss, transfer or extra lineage | A model of allowed events and a rooted species tree |
| Which parts of a proposed topology agree with the family? | Split, quartet or path between copies | Explicit correspondence between the tips |
| Which species relationships might this family suggest? | Partial bipartition of represented species | A rule for projecting copy relationships onto species |
| What distance separates two species across families? | Pair of species represented together | A choice of within-family and across-family aggregation |

These comparisons assign different weights to additional copies. The differences matter even if every input tree is correct. They become particularly important when inferred copies are abundant in a few species or the species with missing data are phylogenetically clustered.

## A fixed-root mapping by lowest common ancestors

For a rooted binary species tree $S$, map a gene leaf $u$ to $M(u)=\sigma(u)$. Visit the internal gene vertices after their children. For a vertex $u$ with children $v,w$, set
$$
\begin{gathered}
a=M(v),\quad b=M(w),\\
m=M(u)=\operatorname{LCA}_S(a,b).
\end{gathered}
$$
The lowest common ancestor (LCA) is the deepest species node ancestral to both children, allowing either child itself. Any placement respecting ancestry must lie at this node or above it. Choosing the lowest such node at every step gives the usual LCA reconciliation for duplication and loss.

When $a$ and $b$ descend through different children of $m$, a species divergence can account for the observed gene branching. If $m=a$ or $m=b$, the two descendant gene lineages cannot be assigned to distinct outgoing species branches at $m$. The duplication indicator is therefore $\delta_u=\mathbf{1}\{m=a\text{ or }m=b\}$ [@zmasek2001]. This convention also covers two leaves mapping to the same species.

Let $h$ count species edges below the root. The combined path from $m$ to the two mapped children has $h(a)+h(b)-2h(m)$ edges. Each descent through a speciation with one surviving copy requires a loss in the other daughter lineage. A gene speciation accounts for both initial descents with no loss. The local contribution is
$$
L(u)=h(a)+h(b)-2h(m)-2(1-\delta_u).
$$
Depths count edges. Substituting evolutionary distances for depths would alter the event count and invalidate the subtraction of two edges. Estimation of event rates per unit time is a separate problem.

When some species are absent from the gene sample, one can retain all species below the family's mapped ancestor, or first prune absent species and contract vertices with one remaining child. The former convention can interpret failure to sample a copy as a loss. The latter deliberately discards that evidence. A missing assembly and a confidently verified absence are scientifically different observations, even when both result in the same tip map.

## The correction for paralogs in an extra-lineage score

Lineages that fail to coalesce in the species branch where they first meet can persist together into older branches [@maddison1997]. The deep-coalescence score counts gene lineages crossing each occupied species edge beyond the first. Duplications can also produce extra lineages. Inferring the probability of incomplete lineage sorting (ILS) from the score requires additional modelling.

Let $N_g$ count gene copies and $N_r$ the distinct represented species. In the contracted represented species tree, let $P$ be the sum of the lengths in species edges of all paths corresponding to gene edges. Let $D$ count duplications and $L_r$ count losses using those contracted depths. A rooted binary gene tree has $N_g-1$ internal vertices, of which $N_g-1-D$ are speciations. Summing the local loss formula gives
$$
L_r=P-2(N_g-1-D).
$$
Every edge of the represented species tree lies on a path to a sampled descendant, so every edge carries at least one lineage. There are $2N_r-2$ such edges. Subtracting the first lineage on each gives
$$
I=P-(2N_r-2)=L_r-2D+2(N_g-N_r).
$$
The familiar identity $I=L_r-2D$ is the single-copy case. The correction depends on the excess number of sampled gene copies over represented species. Using the number of species in the entire study would make the score change simply by adding an unobserved species outside the family. On the uncontracted species tree the general counting identity is $I=\sum_e\max(c_e-1,0)=\sum_e c_e-|\{e:c_e>0\}|$, where $c_e$ is the crossing count on edge $e$. The number of occupied edges can differ from $2N_r-2$.

Consider the species tree `(A,B)` and four copies. The same unrooted quartet has the central split `A1 B1 | A2 B2`. Two candidate gene rootings give the following counts.

| Root position | Rooted gene tree | $D$ | $L_r$ | $P$ | $I$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Central edge | `((A1,B1),(A2,B2))` | 1 | 0 | 4 | 2 |
| Edge leading to A1 | `(A1,(B1,(A2,B2)))` | 2 | 2 | 4 | 2 |

At the central edge both copy pairs map to the species root by speciation, and their common ancestor is a duplication. The other rooting has a duplication followed by another duplication along the line leading to the final pair. Each of these events leaves a copy descending into only one species, costing one loss. The two histories have equal extra-lineage scores. Each species edge carries two lineages under either rooting. Adding the copy correction $2(4-2)=4$ yields the same answer from the loss counts. This example demonstrates a tie for the lineage criterion despite different duplication scores.

Now replace the species tree by `((A,C),B)` and keep the central gene root. If C is absent and retained when counting losses, both ancestral loci lose a copy on the branch to C. The full-tree loss count is two. The two paths to A now each cross an additional species edge. There are three occupied species edges carrying two lineages apiece, yielding an uncontracted extra-lineage count of three. Contracting the path to A restores the earlier answer of two. Combining the full-tree losses and the contracted-tree correction would instead give four, which has neither interpretation.

Curupixá’s `crpx_dli_reconcile` offers both loss scopes and reports extra lineages on the contracted represented tree. `crpx_dli_reconcile_detailed` offers per-node and per-edge information for two rooted binary inputs, retaining full species paths. Inspecting these counts is useful for checking what a loss convention implies for the data.

## All gene roots in two passes

There are $2N_g-3$ edges in an unrooted binary gene tree with $N_g\ge2$ copies. Rebuilding a rooted tree and recomputing the reconciliation from scratch at each candidate costs quadratic work in the number of gene vertices. The calculation used in biomcmc, [genefam-dist](https://github.com/leomrtns/genefam-dist/blob/1502602863eb4180f4114724506180d12632390c/lib/topology_mrca.c) and Curupixá reuses both orientations of every gene edge.

Cut the edge $uv$ conceptually. On the side containing $u$, let $F(u\to v)$ hold the mapped species node at $u$, together with the accumulated duplication and loss counts for that component. If $u$ is a leaf, the summary is its mapped species with zero counts. Otherwise it has two neighbours $x,y$ other than $v$. Combine $F(x\to u)$ and $F(y\to u)$ by applying the LCA and local event formulas.

1. Choose a traversal root for storage. In postorder, combine the two child contributions at each vertex. The resulting summaries point towards the traversal root.
2. In preorder, the component on the parent side and the sibling component are both available. Combine them to obtain the contribution pointing towards each child.
3. For each edge $uv$, join $F(u\to v)$ and $F(v\to u)$ at a temporary biological root. Record the scores there together.

The only species queries inside each combination concern ancestry and depth. A depth-first Euler tour records the species vertex each time it is visited, including returns from a child. The shallowest vertex between visits to two queried nodes is their LCA [@bender2000]. Precomputing interval minima at powers of two lets two overlapping intervals cover any query. Taking the smaller of their minima answers the query in constant time. For $S$ species vertices this preparation uses $O(S\log S)$ time and storage. The two passes over $G$ gene vertices, including preparation of the family-specific represented depths, take $O(G+S)$ per family.

Curupixá uses the supplied gene root for a logically rooted tree. For a logically unrooted tree a degree-two storage root is suppressed and a degree-three storage root is an ordinary branching vertex. Both cases permit evaluation of the same set of edges. Other multifurcations need additional event rules and these binary routines reject them. The species root carries biological information in all cases.

The ordinary result retains separate optima for duplication, loss and extra lineages. Each record preserves all three counts and its own root. The identity for $I$ applies to one root at a time. `crpx_dli_reconcile_all_roots` also supplies the candidate table, which allows independent examination of ties or minimisation of a chosen joint cost. This explicit operation examines all edges even on a declared rooted gene tree and reports that choice. Optional mapping extraction retrieves the assignments for one selected root.

For many families share one immutable `crpx_dli_species` and provide one mutable workspace per concurrent worker. The distinction is important because the topology index is common but represented species and directional summaries differ by family. In the [archived experiment](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/reconciliation-alternatives/README.md), a 500-tip simulated family with paralogs cost approximately 27 μs at its supplied root and 58 μs for all edges, after species preparation. These are elapsed costs of specific calculations on the recorded platform. The important scaling property is that the second pass reuses the first one.

## Transfers and the set of permissible histories

With horizontal transfer, a gene ancestor can occupy one species branch and leave descendants on two incomparable branches. The single lowest common ancestor ceases to capture all alternatives. A dynamic programme can retain a cost for each possible species placement of each gene component. A dated reconciliation can restrict transfers to contemporaneous lineages by subdividing the species tree at divergence times [@doyon2010].

Let $F_g(s)$ be the minimum cost of explaining gene component $g$ starting in species state $s$. Think of an undated state as a branch ending at a species vertex, or a dated state as a time segment of a branch. Let $g$ have children $u,v$ and let $s$ end at a divergence into $a,b$. For each child $i$ we need the minimum over eligible transfer recipients $R(s)$,
$$
G_i(s)=\min_{t\in R(s)} F_i(t).
$$
Set this cost to infinity if no recipient is eligible. With event costs $c_D,c_T,c_L$ the candidate costs include
$$
\begin{aligned}
\text{speciation}&:\; \min\left\{
\begin{aligned}
&F_u(a)+F_v(b),\\
&F_u(b)+F_v(a)
\end{aligned}\right\},\\
\text{loss}&:\; c_L+\min\{F_g(a),F_g(b)\},\\
\text{duplication}&:\; c_D+F_u(s)+F_v(s),\\
\text{transfer}&:\; c_T+\min\left\{
\begin{aligned}
&F_u(s)+G_v(s),\\
&F_v(s)+G_u(s)
\end{aligned}\right\}.
\end{aligned}
$$
Use the minimum of the applicable costs. At a species tip the correctly mapped gene tip has zero terminal cost. Incompatible terminal states are impossible. A segment that continues along the same species branch can pass its lineage to the next segment at zero cost. The loss term refers to the same gene component lower in the species tree. Evaluating descendants first makes this recurrence acyclic.

In the undated case a recipient can be any branch outside the donor's ancestry and descendant subtree. The eligible set is the union of sibling subtrees along the donor's path to the root. A postorder pass computes subtree minima for the component being transferred. A preorder pass combines each sibling minimum with the minima inherited from above. This obtains every donor's best recipient in linear work per gene component. In a dated tree one can instead retain the best and second-best recipients in each open time interval, using the second when the best is the donor itself.

The combination of efficient recipient minima and shared gene directions costs $O(GK)$ time and storage for $K$ prepared species states. Slicing at every divergence age can increase $K$ substantially. In one archived 500-tip undated example the prepared calculation took about 6.9 ms for a fixed root and 25 ms for all roots. The cost reflects the larger set of possible mappings relative to the LCA calculation.

`crpx_dtl_reconcile` minimises duplication, transfer and loss cost under a stated finite model. The history begins at the top of the species root stem. Losses preceding the mapped gene root therefore count. Each duplication and transfer has to correspond to observed gene branching, excluding hidden duplication followed by extinction and transfer–loss chains on a single observed edge. Undated solutions can be globally inconsistent in time. Dated input supplies ages separately and restricts transfers to coexisting segments. These assumptions matter when comparing the scores to other implementations. In particular, suppressing transfers by a high event cost need not reproduce the LCA score with a family-specific origin.

There is a useful mathematical link between optimisation and summation over histories. Given a cost $C(h)$ and $\beta>0$, define
$$
\begin{gathered}
Z_\beta=\sum_h \exp[-\beta C(h)],\\
-\beta^{-1}\log Z_\beta\longrightarrow\min_h C(h)
\quad\text{as }\beta\to\infty .
\end{gathered}
$$
To see the limit, factor out the exponential of the minimum. What remains is bounded between one and the finite number of histories. For a fixed gene root, `crpx_dtl_log_partition` computes the log sum with the supplied costs. It enumerates recipients in the sum, costing up to $O(GK^2)$ time. The sum depends on the chosen event space and dated segmentation. Interpreting weights as evolutionary probabilities requires specifying the probability model, including any relevant unobserved events. For comparison, ALE integrates histories under a model that includes unobserved lineages [@szollosi2013]. Minimum-cost reconciliation itself needs only the event costs and permissible histories.
