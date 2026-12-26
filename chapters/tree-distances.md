# Comparing trees and fitting branch lengths

Two trees can differ in a single internal edge yet disagree about a large fraction of four-taxon relationships. Conversely, moving one taxon can alter many internal edges. Deciding which change matters requires us to specify what we compare. We assume a common set of distinct tip labels throughout this chapter.

## Clades, splits and the arbitrary reference tip

Removing an edge divides the taxon set into $A$ and its complement. An unrooted bipartition $A\mid A^c$ is unchanged by exchanging the two sides. A clade of a rooted tree is specifically the descendant set. For example, `((A,B),(C,D));` has two non-trivial rooted clades and one non-trivial unrooted split. The same orientations therefore cannot be counted indiscriminately.

Choose one common taxon order, assign one bit to each taxon and store words of 64 bits. Complement only within the taxon universe, ignoring unused high bits. An orientation-independent representation can choose the smaller side of the split and break equal-size ties consistently. To reconstruct a hierarchy, another choice is particularly useful. Select a named taxon $r$ present in all trees and retain the side that excludes $r$. Geometrically, one can put a temporary root on the terminal edge to $r$. The terminal split is trivial and contributes no credibility score.

For any fixed $r$, complementing the retained side recovers the other side. Distinct splits thus correspond one-to-one with distinct retained sets. Changing the reference cannot reduce the number of distinct sets obtained in this way. `crpx_tree_space_root_compact` makes copies rooted at the common terminal edge and reports this tie. Inferring an evolutionary root from lengths asks a different question. Midpoint rooting bisects a longest tip-to-tip path. Minimum-variance rooting seeks the point minimising variance in distances to all tips. Minimal ancestor deviation measures discrepancies between the distances of a pair of descendants from their common ancestor. Each reflects an assumption about how rates or sampling times vary.

On a [four-tip tree with unequal terminal lengths](rooting.md) these three criteria can even disagree about which groups diverged first. We can calculate the optimum on every edge and then see what happens when we learn that some of the sequences were collected several years earlier.

Two unrooted splits $A\mid A^c$ and $B\mid B^c$ are compatible precisely when at least one of the four intersections between their sides is empty. With a fixed reference, the oriented sets must be disjoint or one must contain the other. This is why complete lists of splits grouped by their original tree allow reconstruction of binary subdivisions. Pooling lists across trees loses that grouping.

## Which distance measures the difference of interest?

| Representation | Comparison | An important sensitivity |
| --- | --- | --- |
| Set of non-trivial clades or splits | Robinson–Foulds (RF) counts the symmetric difference [@robinson1981] | A single displaced tip can change many splits |
| One length per edge relationship, zero when absent | Weighted RF uses the sum of absolute differences, branch score uses the Euclidean norm | A long terminal edge can contribute even if the topology is unchanged |
| All paths between pairs of tips | Euclidean difference in edge counts or patristic distances | A deep change can affect a large number of pairs |
| Rooted triples or unrooted quartets | Count disagreements among restrictions to three or four tips | Specify how unresolved restrictions are counted |
| Pairs of splits | Minimum-cost one-to-one matching of the two collections | Penalty for an unmatched split matters when resolution differs |
| Rearrangement | Estimate the number of subtree pruning and regrafting moves, abbreviated dSPR | Greedy choices and ties affect this approximation |

For a split assignment, let $h$ count differing bits in two oriented masks over $n$ taxa. A natural cost is $\min(h,n-h)$. This discounts an arbitrary choice of side. Curupixá solves the matching problem with an assignment algorithm. Its general split comparison charges a missing partner the size of the smaller side. The historical h-distance reported with dSPR uses a zero penalty for unmatched rows.

The approximate unrooted dSPR calculation removes common splits, contracts cherries common to both trees, matches outstanding splits, removes a small group of differing taxa and repeats. After deleting a taxon, formerly distinct rows can coincide, become trivial or change their canonical orientation. Moving surviving bits into a compact prefix reduces work on later rounds. For compatible input splits, several common cherries can be collapsed before a single round of sorting and duplicate removal. In the [500-tip experiment](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/tree-pairs-2026-12-21), a comparison after five moves fell from about 9.70 ms to 3.20 ms. Independent 500-tip trees exceeded the experiment's time limit in both versions. The heuristic can err in either direction. A polytomy against a resolved tree can even yield an estimate of zero when one list of disagreements becomes empty. Preserve input taxon order when reproducing ties.

## Shared paths without choosing a biological root

The rooted Kendall–Colijn construction compares a coordinate for each pair of tips, the depth of their common ancestor [@kendall2016]. In one vector $m$, depth counts edges. In another $M$, depth sums branch lengths. Each vector also has tip entries, one for topology or the terminal length for measured lengths. The endpoints $\|m_1-m_2\|_2$ and $\|M_1-M_2\|_2$ isolate the two scales. Interpolation mixes them, so the choice of units affects the meaning of the mixing coefficient.

Curupixá also has an unrooted extension. Choose each tip $k$ as a starting point for paths to the other tips $i,j$. Their common path has length
$$
g_k(i,j)=\frac{d_{ik}+d_{jk}-d_{ij}}{2}.
$$
Compute the squared Euclidean difference of these coordinates for each reference and average over all references before taking the square root. Direct enumeration appears cubic. Let $\Delta_{ij}$ be the difference in pair distances, $Q=\sum_{i<j}\Delta_{ij}^2$ and $R_i=\sum_{j\ne i}\Delta_{ij}$. For a triple with pair differences $a,b,c$, summing the three changes in squared-coordinate form gives
$$
\begin{gathered}
\frac{(a+b-c)^2+(b+c-a)^2+(c+a-b)^2}{4}\\
=\frac{3(a^2+b^2+c^2)-2(ab+ac+bc)}4 .
\end{gathered}
$$
Each squared pair occurs $n-2$ times. Every cross product joins two pairs at a tip. Expanding $\sum_i R_i^2$ counts each square twice and each such cross product twice. Hence
$$
D^2=\frac{(3n-4)Q-\sum_iR_i^2}{4n}.
$$
All reference tips can therefore contribute in quadratic work. This identity applies to either edge counts or lengths. For a prepared reference against many trees, reuse the tip order and its path coordinates. With very long shared paths, computing $d_{ij}$ by adding the two descendant paths at their common ancestor avoids subtracting nearly equal numbers measured from the root.

## Estimating lengths for a proposed topology

A sampled or reconstructed topology may need plausible lengths before use in another algorithm. If the observed trees differ in total length and only relative allocation matters, divide each by its own non-stem total before averaging. Retain the original scale separately. Doing this to comparable absolute time trees would answer a different question.

Give the observed trees $T_i$ non-negative weights $p_i$ that sum to one. Write $f_s=\sum_{i:s\in T_i}p_i$ for the total weight of trees containing a clade or split $s$. For $f_s>0$ and observed edge length $\ell_{is}$ on tree $i$, its conditional mean length is
$$
\bar\ell_s=\frac{\sum_{i:s\in T_i}p_i\ell_{is}}{\sum_{i:s\in T_i}p_i}.
$$
This answers how long the edge tends to be when it exists. Taking an absent edge to have length zero instead produces $f_s\bar\ell_s$. This is a useful coordinate in some distances but shrinks rare relationships towards zero. Conditional means on a new combination of splits need not add to one. A completely unseen split has undefined conditional mean.

An alternative fits the distances between tips on a fixed topology [@cavallisforza1967]. For each pair of tips $i,j$ and candidate edge $e$, let $X_{ij,e}=1$ if the edge separates the pair and zero otherwise. Given observations $d_{ij}$ or mean patristic distances across trees, ordinary least squares (OLS) minimises
$$
\sum_{i<j}\left(d_{ij}-\sum_e X_{ij,e}\ell_e\right)^2 .
$$
A matrix of mean distances suffices when every tree supplies all pairs with the same weights. For each pair, expanding the weighted sum of squared errors about its mean gives a constant variance term plus the squared error against the mean. With different availability of pairs, the weight of each pair needs separate consideration.

The normal equations involve $X^\top X$. A pivoted QR factorisation avoids squaring the numerical condition number and reveals rank deficiency. Identical columns occur along unary paths or on the two sides of a binary root. Only their combined length is identified. Curupixá fits that sum and divides it equally among the repeated segments. Tip distances alone cannot locate a root along such an edge. The stem has no role in any pair.

For a three-tip star the unconstrained solution is $\ell_A=(d_{AB}+d_{AC}-d_{BC})/2$ and cyclic permutations. With distances $1,1,4$, OLS gives $(-1,2,2)$. Clipping the first value to zero gives $(0,2,2)$ with residual sum of squares 2. At $\ell_A=0$ symmetry suggests $\ell_B=\ell_C=x$. Minimising $2(1-x)^2+(4-2x)^2$ yields $x=5/3$ and residual sum of squares $4/3$. This illustrates why non-negative least squares (NNLS) refits the remaining edges when a constraint binds [@lawson1974]. Use `crpx_tree_length_model_assign` with a prepared feature-mean, OLS or NNLS model. Zero fitted lengths can be informative about weakly supported resolutions.

For incomplete observations, fit the design using only available rows if the topology is known and the resulting system has sufficient rank. Otherwise four-point completion exploits an additive tree identity. For a missing $d_{ij}$ and distinct $k,l$, put $A=d_{ik}+d_{jl}$ and $B=d_{il}+d_{jk}$. Among $A,B,d_{ij}+d_{kl}$ the two largest sums are equal [@buneman1971]. If $A\ne B$, this determines $d_{ij}=\max(A,B)-d_{kl}$. If they agree, the expression is an upper bound. Take the smallest available non-negative candidate. This requires $O(n^4)$ work in a dense round. For comparison, the metric bound $d_{ik}+d_{jk}$ and the ultrametric assumption $\max(d_{ik},d_{jk})$ cost $O(n^3)$ per round.

In one [20-tip additive example](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/distance-kernels.tsv), holding out each pair in turn gave mean absolute errors 0.021, 2.684 and 4.011 for four-point, path and ultrametric completion respectively. Four-point is a useful starting choice for approximately additive distances. Noise can make minimising over many bounds biased, and replacing many missing pairs can propagate errors. Evaluate the missingness pattern expected in the proposed application.

Searching for the topology with least residual sum of squares is distinct from minimum evolution, which compares estimated total tree lengths [@desper2002]. Balanced minimum evolution uses the Pauplin expression $\sum_{i<j}2^{-h_{ij}}d_{ij}$ on an unrooted binary tree, with $h_{ij}$ counting internal vertices on the path. Under an exact additive metric, the weights on pairs crossing each edge sum to one and recover its length contribution. `crpx_bme_score` gives the criterion and `crpx_bme_optimise_nni` searches adjacent topologies. Neighbour joining is a useful starting heuristic. A local optimum under nearest-neighbour interchanges (NNIs) can still miss a shorter tree.
