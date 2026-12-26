# Nearest neighbours and unusual observations

## Which population supplies the comparison?

Imagine samples at positions 0, 1, 2 and 10 along one measured axis. Point 10 has no close companion. Now imagine a hundred additional observations at 10. Relative to the enlarged sample, each may have a very ordinary neighbourhood. Relative to an earlier reference at 0, 1 and 2, all are unusual. If the new observations came from one batch, their abundance is part of the evidence for a change in the population.

These are three study designs. For **outlier scoring**, compare each observation with others in the same dataset. For **novelty detection**, estimate a reference distribution once and score new arrivals against that fixed reference. For **distribution shift**, compare two populations. A shift in the proportions of two familiar groups can escape every local novelty score. Conversely, one spectacular observation may have little effect on the distributions as a whole.

There is a related distinction in phylogenetics. A tip far from all other tips can be easy to place consistently. A tip with many close relatives may move between conflicting positions across bootstrap trees. The first property concerns distance, the second placement stability. To measure influence on an estimate, recompute the estimate after removing the tip or derive a suitable influence approximation. Using any one of these quantities as a proxy for the other two needs validation.

## One search for many questions

Let $N_k(i)$ contain the $k$ nearest reference observations to $i$, $d_{ij}$ their dissimilarities and $r_i$ the largest retained distance. Write $d_{i(1)}\le\cdots\le d_{i(k)}=r_i$ for the sorted distances. In a training row, omit $i$ by identity. Distinct observations can legitimately have distance zero. New queries may match the reference exactly.

In Curupixá’s Core library, `crpx_knn_training_rows()` stores the first $K$ neighbours of each of $n$ references. Reuse the first $k\le K$ entries of each row. A bounded priority queue retains the best candidates, so a distance calculation can stop as soon as its lower bound exceeds the worst retained distance. The worst-case cost is $n(n-1)$ distance evaluations and $O(n^2\log(K+1))$ queue operations, with $O(nK)$ output. A spatial index can supply the same rows directly. An approximate index can miss a neighbour, changing both distances and graph connectivity. Measure its recall and the stability of the resulting rankings separately.

`crpx_knn_reference_new()` prepares the scales and reverse neighbourhoods at one value of $k$. `crpx_knn_query_rows()` compares new observations with the references. `crpx_knn_score()` applies the same formula to either kind of row. In the novelty setting, a query never becomes a neighbour of an existing reference. This is important for reproducibility when query order and batch size change.

Fixing exactly $k$ entries makes storage and incremental scoring simple. Core breaks a tie by reference ID. The original local outlier factor definition includes everyone tied at the boundary, so its neighbourhood may contain more than $k$ points [@Breunig2000]. In datasets with discrete distances or repeated rows, reorder the IDs and inspect the sensitivity of edge-based conclusions. Random tie breaking also requires a documented random stream.

## From distances to density and dimension

Nearest distance is sensitive to duplicates. The median resists one unusually distant neighbour. The mean measures the typical distance to the closest group. The radius $r_i$ describes the scale required to reach $k$ neighbours. These simple scores are often the first useful calculations.

If the reference observations are independent draws from a locally constant density $f$ on a Euclidean region of dimension $m$, a ball of radius $r$ has approximate probability $f(x)V_mr^m$, where $V_m=\pi^{m/2}/\Gamma(1+m/2)$. Equating the expected number of observations in the ball with the observed count gives a nearest-neighbour density estimate [@Loftsgaarden1965].
$$
\widehat f(x)=\frac{k}{n_\mathrm{ref}V_m r_k(x)^m}.
$$
Here $n_\mathrm{ref}=n-1$ in a training row and $n$ in a new query. This is an approximation. Under a locally homogeneous Poisson process, the volume up to neighbour $k$ has a gamma distribution with shape $k$, making $k-1$ a useful bias correction in the numerator when $k>1$. Boundary truncation, dependence and spatially changing density need separate treatment. For a dissimilarity between arbitrary trees there may be no natural ball volume. The radius still makes sense as a description of the sample.

A related estimator uses the ratios of distances to infer the effective local dimension. Conditional on the outer radius $r_k$, each of the $k-1$ interior points has approximate radial distribution $P(R\le u)=(u/r_k)^m$ for $0\le u\le r_k$. Therefore $\log(r_k/R)$ is approximately exponential with rate $m$. Maximising the corresponding likelihood gives the Levina–Bickel local estimate [@Levina2004].
$$
\widehat m_i=\frac{k-1}{\sum_{j=1}^{k-1}\log(r_i/d_{i(j)})}.
$$
This derivation explains why a shell of nearly equidistant observations produces a very large estimate. The denominator approaches zero. Small $k$ also produces high variance. Under the ideal exponential approximation replacing $k-1$ by $k-2$ corrects the local bias for $k>2$. Core returns the maximum-likelihood value and marks zero distances and wholly tied shells as undefined. A large local dimension can signal mixed populations, noise or a geometric boundary. It is a different property from isolation.

Kernel density estimation uses a related choice of scale. A fixed bandwidth $h$ gives $\widehat f_h(x)=(nh^m)^{-1}\sum_j K((x-x_j)/h)$, with a kernel integrating to one. A nearest-neighbour radius adapts bandwidth to the local sample density. Truncating a Gaussian kernel at neighbour $k$ drops contributions from the remaining observations. Such a calculation needs an error analysis if the intended result is a density. Core provides the Gaussian calculation in `crpx_gaussian_kernel_log_density()` when all reference distances are available.

## Comparing density with the surrounding region

A single threshold on $r_i$ can flag most members of a dispersed group while missing an unusual observation next to a dense group. Local outlier factor (LOF) compares a point with its neighbours on their respective scales [@Breunig2000]. The choice of neighbourhood and the quantity compared within it distinguish several related scores [@Schubert2014].

For each neighbour $j$, use the reachability distance $\max(d_{ij},r_j)$. A query near $j$ then receives at least the radius typical of $j$'s surroundings. This reduces fluctuations caused by very close pairs. The result can be asymmetric even if $d$ is symmetric. The mean reachability distance $a_i$ and local reachability density $\rho_i$ give
$$
\begin{gathered}
a_i=\frac1k\sum_{j\in N_k(i)}\max(d_{ij},r_j),\\
\rho_i=\frac1{a_i},\\
\mathrm{LOF}_i=\frac1k\sum_{j\in N_k(i)}\frac{\rho_j}{\rho_i}
=\frac1k\sum_{j\in N_k(i)}\frac{a_i}{a_j}.
\end{gathered}
$$
Near one means similar surrounding scales. A value above one means the surrounding references are, on average, denser by that ratio. The denominator involves neighbouring scales individually. Dividing $a_i$ by the arithmetic mean of $a_j$ would be a different estimator. The simplified LOF in Core replaces $a_i$ by the mean raw distance and `radius_ratio` replaces it by $r_i$.

For the four positions above and $k=2$, the intermediate quantities can be checked by hand.

| Position | Neighbour positions in order | Radius | Mean reachability | LOF |
| --- | --- | ---: | ---: | ---: |
| 0 | 1, 2 | 2 | 1.5 | 0.875 |
| 1 | 0, 2 | 1 | 2 | 1.333 |
| 2 | 1, 0 | 2 | 1.5 | 0.875 |
| 10 | 2, 1 | 9 | 8.5 | 4.958 |

At 10, LOF is $8.5(1/1.5+1/2)/2$. A new query at 0 has neighbours 0 and 1, mean reachability $(2+1)/2$ and LOF 0.875. If many identical observations give both scales zero, Core sets their ratio to one. A positive scale divided by zero gives infinity. This explicit convention avoids adding a numerical constant that would depend on the physical units.

## A bounded score and two measures of local geometry

Local outlier probabilities (LoOP) use the root mean square $R_i=(k^{-1}\sum_{j\in N_k(i)}d_{ij}^2)^{1/2}$. The probabilistic local outlier factor $P_i$ compares this radius with the mean radius of the neighbours. The final score uses the root mean square of the training factors to set the scale [@Kriegel2009].
$$
\begin{gathered}
P_i=\frac{R_i}{k^{-1}\sum_{j\in N_k(i)}R_j}-1,\\
\sigma_P=\sqrt{\frac1n\sum_{i=1}^n P_i^2},\\
\mathrm{LoOP}_i=\max\left(0,\operatorname{erf}\frac{P_i}{\sqrt2\,\lambda\sigma_P}\right).
\end{gathered}
$$
In the original parametrisation the multiplier $\lambda$ enters each probabilistic distance and cancels from the first ratio. It remains in the final normalisation. Larger $\lambda$ lowers positive scores. Core returns $P_i$ separately and uses the training $\sigma_P$ for held-out queries. The error function is motivated by a normal approximation. A score of 0.95 by itself gives no guarantee of a 5% false-positive rate. A separate calibration sample can answer a different question about the upper tail among future observations.

The local distance-based outlier factor (LDOF) compares the query's distance to its neighbours with their internal spread [@Zhang2009].
$$
\mathrm{LDOF}_i =
\frac{k^{-1}\sum_{j\in N_k(i)} d_{ij}}
{ \binom{k}{2}^{-1}\sum_{\{j,\ell\}\subseteq N_k(i)}d_{j\ell}}.
$$
For position 10 the numerator is 8.5 and the neighbours are one unit apart, giving 8.5. Squaring the distances changes this score considerably. Specify the distance supplied when comparing studies.

Connectivity-based outlier factor (COF) considers whether short steps connect the neighbourhood [@Tang2002]. Start with the query and add the closest remaining point to any already included point. This is Prim's minimum spanning tree algorithm restricted to the neighbourhood. Write $e_t$ for the successive edge lengths in the order of addition. An early expensive connection has more influence than an equally long final edge.
$$
\begin{gathered}
C_i=\frac{2}{k(k+1)}\sum_{t=1}^k(k+1-t)e_t,\\
\mathrm{COF}_i=\frac{C_i}{k^{-1}\sum_{j\in N_k(i)} C_j}.
\end{gathered}
$$
At position 10, the first edge costs 8 and the second 1, giving $C_i=17/3$. A long, thin group may have a large radius but short steps along its length. COF can distinguish this pattern from a genuinely disconnected observation. Core's `crpx_knn_geometry()` computes $C_i$ and LDOF together. Each step compares the newly added point with every remaining point, visiting each unordered neighbour pair exactly once. The calculation requires $O(k^2)$ time and $O(k)$ scratch. `crpx_knn_cof()` then needs only the stored chaining distances and the neighbour IDs.

## Outlier detection using indegree number (ODIN)

ODIN is a non-parametric outlier detection algorithm based on the directed $k$-nearest-neighbour graph [@Hautamaki2004]. It can operate on arbitrary dissimilarities, including phylogenetic distances.

### Counting incoming edges

For each observation $x_i$, identify its $k$ nearest neighbours, denoted by $N_k(i)$. Construct a directed graph where an edge $i\to j$ exists whenever $j\in N_k(i)$.

The indegree of observation $i$ is the number of other observations that include it among their nearest neighbours.
$$
d_i^-=\sum_{j\ne i}\mathbf{1}\{i\in N_k(j)\}
$$
Observations with unusually small indegree are considered potential outliers.

Since every observation has exactly $k$ outgoing edges, the mean indegree is necessarily $k$.
$$
\frac{1}{n}\sum_{i=1}^{n}d_i^-=k
$$
For comparisons across several choices of $k$, we could report $1-d_i^-/k$. This quantity is negative for observations with more incoming edges than average. The original ODIN score is the indegree itself.

### Five observations on a line

Consider five observations on a line, with $k=2$.

| Observation | Nearest neighbours | Indegree |
|---:|---|---:|
| 0 | 1, 2 | 1 |
| 1 | 0, 2 | 3 |
| 2 | 1, 3 | 4 |
| 3 | 2, 1 | 2 |
| 20 | 3, 2 | 0 |

Observation 20 has the smallest possible indegree. No other observation selects it as a neighbour.

### Comparing scores

- **kNN distance** measures how far an observation is from its neighbours.
- **LOF** compares its local density with the densities of its neighbours.
- **ODIN** measures how frequently other observations select it as a neighbour.

ODIN uses only neighbour identities. Consequently, it is invariant under strictly increasing transformations of distances.

Its main limitation is that a sufficiently large group of isolated observations can provide neighbours for one another and escape detection. The choice of $k$ therefore determines the scale of isolation being investigated.

Given an existing nearest-neighbour graph, counting incoming edges requires $O(nk)$ time and $O(n)$ additional storage. Retaining the identities of the incoming neighbours as well requires $O(nk)$ storage.

## Reverse and shared neighbours

Reverse neighbours $B_i=\{j:i\in N_k(j)\}$ are available through `crpx_knn_incoming()`. The indegree used in ODIN is $|B_i|$. A few observations may receive many incoming edges, a phenomenon called hubness. In high dimensions, central observations can become hubs even in a single population [@Radovanovic2010].

The mutual count $|B_i\cap N_k(i)|$ describes reciprocity. The influenced outlierness score (INFLO) uses $U_i=B_i\cup N_k(i)$ and computes $|U_i|^{-1}\sum_{j\in U_i} r_i/r_j$ [@Jin2006]. This includes points that choose $i$ even when they do not appear among its nearest neighbours. `crpx_knn_connectivity()` returns both summaries. These are properties of the training graph. For a new point, recomputing reverse membership changes the graph and the scientific question.

Two points with little direct similarity may choose the same neighbours. For $c=|N_k(i)\cap N_k(j)|$, the Jaccard similarity $c/(2k-c)$ normalises their overlap. `crpx_knn_shared()` uses the sorted reverse lists to test membership. A possible extension assigns each shared neighbour a weight decreasing with both ranks. A clustering can then be built from edges with sufficient overlap [@Jarvis1973]. The cutoff and the choice of mutual or directed edges have substantive effects on disconnected groups.

## Prediction, local fitting and graph diffusion

With class labels, the fractions of each class among the neighbours give empirical local class proportions. The case $k=1$ assigns the class of the nearest observation [@Cover1967]. `crpx_knn_classify()` returns counts, the winning class and entropy $H=-\sum_c p_c\log p_c$ in nats. High entropy means disagreement. A confidently classified point may still be far outside the reference population if all its distant neighbours belong to the same class. Pair entropy with a distance score. For quantitative observations, `crpx_knn_regress()` returns the local mean, the minimiser of the sum of squared errors over constant predictions. Consistency of local averaging depends on how the neighbourhood changes as the sample grows [@Stone1977].

A natural extension fits a local slope using the neighbours' coordinates. For a query $x$ minimise
$$
\sum_{j\in N_k(x)}w_j\{y_j-\beta_0-(x_j-x)^\mathsf{T}\beta\}^2 + \eta\|\beta\|^2.
$$
The fitted intercept estimates the response at $x$. Centring on the query makes that interpretation exact. The penalty regularises slopes when local coordinates are nearly collinear. Multiply each design row and response by $\sqrt{w_j}$ and append rows of $\sqrt\eta I$ for the slopes to use an ordinary least-squares solver. Choose the neighbourhood size and penalty on independent validation data.

When only some observations have labels, a graph can transfer information farther than a single neighbourhood. Choose symmetric non-negative similarities $W_{ij}$, for instance a Gaussian of distance on mutual edges, and define $D_{ii}=\sum_j W_{ij}$. Harmonic label propagation minimises $\tfrac12\sum_{ij}W_{ij}\|F_i-F_j\|^2$ subject to the known labels [@Zhu2003]. For labelled indices $L$ and unlabelled indices $U$, stationarity gives
$$
(D-W)_{UU} F_U = W_{UL} F_L.
$$
A connected component without any labelled example has no unique solution. A small regularisation term can impose a prior there, which should be reported. Including unlabelled test observations in the graph during fitting gives a transductive estimate. A later prediction on a completely new query needs its own rule.

Spectral clustering uses leading eigenvectors of $D^{-1/2}WD^{-1/2}$, or the corresponding lowest eigenvectors of its normalised Laplacian $I-D^{-1/2}WD^{-1/2}$ [@Luxburg2007]. Diffusion maps use the transition matrix $D^{-1}W$ [@Coifman2006]. With eigenvalues $\lambda_j$ and right eigenvectors $\psi_j$, diffusion coordinates at time $t$ are $\lambda_j^t\psi_j(i)$ after excluding the constant mode. These constructions share edges and linear algebra. Their objectives differ. One seeks discrete groups while the other describes how easily a random walk connects regions at different scales. Handle isolated vertices before dividing by degrees.
