# Representing a sample with fewer observations

## What should a reduced sample preserve?

Suppose there are 100 observations at position 0, 100 at 1 and one at 10. Keep two observations. Choosing 0 and 10 preserves the extremes and leaves every observation within one unit of its nearest representative. Choosing 0 and 1 reduces the sum of nearest distances from 100 to 9. The isolated point at 10 accounts for the entire residual cost of the latter selection. Either answer could be preferable depending on the purpose of the reduced sample.

An outlier score measures how unusual an observation is relative to a population or neighbourhood. A diversity objective assigns a value to a set. A rare observation can be important for representing a group, a long evolutionary path or a direction in a model. Its contribution can fall sharply once a close relative is present. Define the population, the cost of omitting observations and the use of the selected subset before selecting an algorithm.

## Separation, coverage and representation

For chosen observations $S$ let $a_i(S)=\min_{j\in S}d(i,j)$. Three distance objectives recur in sampling, experimental design and the selection of reference objects.

| Quantity | Optimisation | What receives emphasis? |
| --- | --- | --- |
| $\max_i a_i(S)$ | Minimise the covering radius with $k$ centres | The worst represented observation |
| $\min_{i,j\in S,\,i\ne j}d(i,j)$ | Maximise minimum separation | The closest pair of selected observations |
| $\sum_{i<j,\,i,j\in S}d(i,j)$ | Maximise total separation | Large distances, even if other pairs are close |

Farthest-first traversal begins with any observation and repeatedly adds the point maximising $a_i$. Each new centre updates all minima once. This takes $O(nk)$ distance queries and $O(n)$ auxiliary storage. Under the triangle inequality the greedy covering radius is at most twice the optimum [@Gonzalez1985]. Append one further farthest point after choosing the $k$ centres. These $k+1$ points are pairwise at least the final radius apart. Any optimal covering by $k$ balls puts two of them in one ball, at distance at most twice its radius. A related argument gives the greedy minimum separation at least half the optimal separation. For total separation, maintain sums and add the observation with largest sum to the current set. The previous packing proof no longer applies.

In the robust $k$-centre problem we allow $z$ observations outside the covering radius [@Charikar2001]. For a fixed selection, sort all nearest distances, including zeros at centres, and take the $(n-z)$th smallest. Optimising the trimmed objective can recover centres otherwise spent on isolated points. For a trial radius $r$, choose a centre covering as many still-uncovered points as possible within $r$, then remove the points covered within $3r$. Repeat up to $k$ times. The expansion by three has a geometric reason. If the small ball meets a group covered by one optimal radius-$r$ ball, the expanded ball covers the whole group. If it misses every remaining group, its count is at least that of any remaining group because those centres were candidates. Charging one group per step gives a factor-three approximation for a metric. In Curupixá we search candidate radii in a packed distance matrix. This takes quadratic storage and $O(n^2\log n)$ time, a substantial increase over farthest-first traversal.

With features or similarities, an alternative is facility location. Write $A_{ij}\ge0$ for the similarity of candidate $i$ to observation $j$ and $w_j\ge0$ for the importance of representing $j$. Define
$$
F(S)=\sum_j w_j\max_{i\in S} A_{ij},\qquad F(\varnothing)=0.
$$
Binary $A$ gives weighted coverage of distinct features. For a sufficiently large constant $B$ and $A_{ij}=B-d(i,j)$, maximising $F$ for a nonempty set minimises the weighted sum of nearest distances. A group of similar observations then matters through its combined weight. Candidate and client populations can differ.

The gain from adding a candidate is the weighted sum of positive increases above each current maximum. As the selected set grows, these gains can only decrease. This diminishing-returns property is submodularity. For a cardinality budget $k$, exact greedy maximisation of a non-negative monotone submodular function starting from zero reaches at least $1-(1-1/k)^k\ge1-1/e$ times the optimum [@Nemhauser1978]. At each round, the best remaining gain is at least one $k$th of the outstanding gap to the optimum. Iterating the residual gap bound gives the result. Lazy greedy retains earlier gains as upper bounds, so it can skip many evaluations without changing the greedy choices [@Minoux1978]. Stochastic greedy samples about $(n/k)\log(1/\epsilon)$ candidates each round for an expected guarantee of $1-1/e-\epsilon$ [@Mirzasoleiman2015].

## Convex hulls, random projections and N-FINDR

A convex hull contains every convex combination of the observed points. A unique extreme under a linear projection must be a hull vertex. Project the observations onto many independent Gaussian directions and count the appearances of each row at either end. This is the pixel purity index from hyperspectral imaging [@Boardman1995]. The frequency reflects the angular extent of the vertex's normal cone, the set of directions in which it wins. A sharp local angle at the vertex can give a broad normal cone. A nearly flat boundary vertex may escape detection in a finite run. Duplicated points need a tie convention.

Computing the entire hull leaves the budget question open. To choose $k$ vertices enclosing a large simplex, let $r=k-1$ and subtract vertex $x_0$ from each of the other $r$ vertices. Stack these difference vectors as rows of $E$. Then
$$
V(S)=\frac{\sqrt{\det(EE^\mathsf{T})}}{r!}.
$$
A segment and a triangle give length and area. A convenient numerical score is the natural log volume. Under translation all differences remain unchanged. For squared Euclidean distances $D_{ij}$ the entry $(EE^\mathsf{T})_{ij}$ equals $(D_{i0}+D_{j0}-D_{ij})/2$, allowing a search without the original coordinates.

N-FINDR improves an initial simplex by exchanging vertices with candidate observations [@Winter1999]. The face opposite a replaced vertex remains fixed. The change in volume therefore depends only on the perpendicular height over that face. Let $\lambda_j(z)$ be the barycentric coordinate of the candidate's projection $z$ in the current simplex plane, and $g_j$ its gradient in that plane. The old height is $1/\|g_j\|$. For a candidate at perpendicular distance $h$ from the simplex plane, Pythagoras gives
$$
\left(\frac{V_{\mathrm{new}}}{V}\right)^2=\lambda_j(z)^2+h^2\|g_j\|^2.
$$
The final term matters when the ambient dimension exceeds $r$. A segment from $(0,0)$ to $(1,0)$ doubles in length when the latter point is replaced by $(0,2)$, although its new projected coordinate is zero. Curupixá uses this relationship to examine exchanges from one factorisation and verifies each accepted move by recomputing the volume. The result is locally optimal if no improving exchange remains. Several initial sets can yield different optima. In [Itauba](https://github.com/leomrtns/itauba/tree/ab1ea6635dbeb2af6b8570a816a7e100060a032a) we can project the spectra onto the first few principal components before choosing the vertices. Discarding low-variance directions changes the geometry and may hide rare features.

In the [four-specimen example](unmixing.md#which-variation-do-we-keep) the first component accounts for over 90% of the variation. Both pure specimens project onto the same point. After subtraction of a measured background, the same search selects those two specimens.

## Determinants for experimental design and sampling

For a matrix of candidate rows $X$, let $L=XX^\mathsf{T}$. The determinant $\det L_{SS}$ is the squared volume spanned by the selected vectors from the chosen origin. Adding row $i$ multiplies it by the Schur complement
$$
q_i=L_{ii}-L_{iS}L_{SS}^{-1}L_{Si}.
$$
This is the squared residual after projecting $x_i$ onto the span of the selected rows. Maximising it greedily is the orthogonal residual rule used in automatic target generation [@Ren2003]. Partial Cholesky updates avoid explicitly forming the inverse. The search can favour a large row norm even when the direction is ordinary. Centring and per-row normalisation are scientific choices.

In a linear regression with independent equal-variance errors, the parameter covariance is proportional to $(X_S^\mathsf{T}X_S)^{-1}$. D-optimal design maximises the information determinant $\det(X_S^\mathsf{T}X_S)$ to minimise the volume of the parameter confidence ellipsoid at fixed scale [@Pukelsheim2006]. When the number selected equals the number of columns the two determinant objectives coincide. If more rows are selected, $X_S X_S^\mathsf{T}$ is singular. A regularised information objective can use the identity
$$
\det(I+X_S^\mathsf{T}X_S)=\det(I+X_S X_S^\mathsf{T}).
$$
Thus a supplied kernel $I+XX^\mathsf{T}$ connects the subset determinant API to a model with a unit prior precision in the chosen coordinates. A conventional unregularised D-optimal design with arbitrary replication constraints is a distinct optimisation problem.

For a positive semidefinite kernel with eigenvalues $\ell_1,\ldots,\ell_r$, a fixed-size determinantal point process ($k$-DPP) assigns each subset $S$ of size $k$ the probability [@Kulesza2012]
$$
P(S\mid |S|=k)=\frac{\det L_{SS}}{e_k(\ell_1,\ldots,\ell_r)}.
$$
The elementary symmetric polynomial $e_k$ sums all products of $k$ distinct indexed eigenvalues. This normaliser follows by comparing the coefficient of $t^k$ in the two expansions of $\det(I+tL)$. Compute it by dynamic programming with $E_{ij}=E_{i-1,j}+\ell_i E_{i-1,j-1}$, where $E_{i0}=1$. Sampling backwards through the table gives $k$ eigenvectors. In their orthonormal basis draw a row proportional to its squared norm, then restrict to the subspace vanishing at that row and repeat. Curupixá prepares the spectrum once and reuses it across draws.

For rows $(1,0),(2,0),(0,1)$ the three pair determinants are $0,1,4$. Sampling picks the two nonparallel pairs with probabilities $1/5$ and $4/5$. A greedy maximum-volume search picks only the second. Repeated sampling exposes alternatives, subject to the chosen kernel. Multiplying row $i$ by a quality weight $q_i$ multiplies each subset determinant containing it by $q_i^2$.

## From distances to coordinates

Many comparisons start with trees, strings or other objects for which a distance is available, while the intended analysis expects rows of numbers. One option is a matrix of distances to reference objects. Another is to reconstruct coordinates that reproduce as much of the observed geometry as possible. Both require thought about the scale on which distances should be reproduced.

For classical multidimensional scaling, also called principal coordinates analysis [@Gower1966], take the elementwise squares $D^{(2)}$ of the distances and define $H=I-\mathbf1\mathbf1^T/n$. Centre both rows and columns to obtain
$$
B=-\tfrac12 HD^{(2)}H.
$$
To derive this, write $\|x_i-x_j\|^2=x_i^Tx_i+x_j^Tx_j-2x_i^Tx_j$. Multiplication on both sides by $H$ kills the two additive terms. With centred coordinates $X$ this leaves $B=XX^T$. If all eigenvalues are non-negative, coordinates $U_r\Lambda_r^{1/2}$ recover the distances when all positive directions are retained. Truncation minimises a Gram matrix reconstruction error. Directly minimising the discrepancy of distances themselves leads to a different stress objective.

Negative eigenvalues mean the supplied distances do not have an exact Euclidean realisation at this scale, apart from numerical error. Inspect their size before throwing them away. Ordinary singular values lose signs, so a generic singular value decomposition alone cannot decide which directions to keep. For an additive tree with non-negative lengths, assign a coordinate $\sqrt{\ell_e}$ to every leaf descending from edge $e$, zero to the others. Squared Euclidean distance then equals the patristic distance because just the separating edges differ. Thus $\sqrt{d_\mathrm{patristic}}$ is an exact Euclidean distance. Squaring the original patristic distances in classical scaling answers a different question. Binary split incidence likewise gives unweighted Robinson–Foulds distance as a squared Euclidean distance within a common split universe. A linear kernel based on these features compares expected edge or split content. Distinct distributions over trees with the same mean split vector can remain indistinguishable.

For a small number $m$ of landmarks, construct the centred Gram matrix using their pairwise distances [@Silva2004]. Let $r_i$ be the mean squared distance from landmark $i$ to the landmarks and $g$ the grand mean. Given a new row of squared distances $\delta_i$ to the landmarks, define
$$
b_i=-\tfrac12(\delta_i-\bar\delta-r_i+g),\qquad z=\Lambda_r^{-1/2}U_r^Tb.
$$
This estimates inner products against centred landmarks and projects onto their span. The projection cannot recover directions orthogonal to that span. In exact Euclidean data the unrepresented squared norm can be examined through $\bar\delta-g/2-\|z\|^2$. Large negative values suggest incompatible distances or centring. A tiny positive eigenvalue magnifies noise through its inverse square root.

Dense classical scaling needs a quadratic distance table and typically cubic diagonalisation. Landmark scaling reduces the eigensystem to $m$ dimensions. For each query compute $m$ distances and $O(mr)$ arithmetic. Landmarks can come from a separate reference collection, as in the gene-family examples. In-sample farthest-first covers remote observations, squared-distance sampling favours poorly covered regions without deterministically choosing the most extreme, and uniform sampling reflects abundance. Check distance distortion on held-out pairs, stratifying by rare groups. A simpler row of raw distances is often useful directly for search or classification. It can overweight regions with many correlated landmarks.

A canopy procedure uses a cheap dissimilarity and two thresholds, with a larger inclusion radius and a smaller removal radius [@McCallum2000]. Select a centre, include all nearby points within the loose radius in its canopy, and remove only those within the tight radius from the set of future centres. Overlapping canopies can restrict more expensive comparisons. Unless a bound relates the two distances, some true neighbours can be missed. A self-organising map instead places prototypes on a grid [@Kohonen1982]. Given an observation, find the closest prototype and update it and its grid neighbours towards that observation, decreasing both learning rate and neighbourhood radius. This requires meaningful updates in a vector space. Distance-to-landmark coordinates supply one, although the final map may distort the original geometry.

For a computational comparison of selection rules, the [Curupixá measurements](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/diversity.tsv) include the sample size and the number of observations retained. We can use the selected rows as landmarks. Fitting a principal component analysis to their original features and extending a configuration estimated from their distances require different inputs.
