# Outlier scores and isolation forests

A museum specimen with a highly unusual trait might represent a recording error, a rare lineage or the first available member of a previously unsampled group. An analyst can quantify how unusual the measurement is without deciding which explanation applies. Its influence on an estimate and its value for diversity preservation are separate questions.

## Which distribution is the reference?

In **outlier detection** the set under investigation may contain the very observations one wishes to identify. Several nearby extremes can mask one another by providing mutual neighbours or inflating an estimated covariance. **Novelty detection** uses a fitted reference and scores subsequent observations without letting them modify it. **Distribution shift** asks whether the population from which observations are drawn changed. A shift can alter frequencies among perfectly familiar groups while leaving every individual well inside a high-density region. A two-sample comparison is often more informative than the maximum individual score.

An operational distinction matters for genomics. If test observations belong to the same families, clonal groups or collection sites as the training set, held-out rows may still be highly dependent on training. Select the unit of replication deliberately. Keeping entire families or sites together when splitting data targets a different generalisation task than randomly withholding observations.

![Unusual marginal values, unusual combinations and changes in group composition](../figures/outliers.png){#fig-outliers fig-alt="Unusual marginal values, unusual combinations and changes in group composition"}

The orange point lies well inside the individual ranges but far from the main trend. In the second example both samples occupy two familiar modes. Only their relative frequencies have changed. The drawings use synthetic data to illustrate how different questions lead to different scores.

## Robust univariate scales

Let $m$ be the sample median and $D=\operatorname{median}_i|x_i-m|$ the median absolute deviation. For a standard normal variable, the median of its absolute value is $\Phi^{-1}(0.75)\simeq0.67449$. A modified z score is
$$
z_i=0.67449\frac{x_i-m}{D}.
$$
This provides a comparable distance in units of normal standard deviations under a reference model. Skew or discrete values can make both tails behave very differently. The interquartile range $I=Q_{0.75}-Q_{0.25}$ gives another scale. Define a signed excess to be zero in the central interval and $(x-Q_{0.25})/I$ below it or $(x-Q_{0.75})/I$ above it. Its absolute value exceeds 1.5 outside the ordinary Tukey fences. The sample quartile convention affects small samples. Curupixá’s projection functions interpolate linearly at position $(n-1)p$ with zero-based indexing.

Consider $(1,2,2,2,8)$. Here $D=0$. Adding an arbitrary epsilon creates a score that depends on the measurement unit. One transparent convention returns zero at the centre and signed infinity for other observations. A second possibility is to use empirical ranks with ties. A third uses a count model if the repeated value is intrinsic to the observation process.

For scales that use pair differences, set $h=\lfloor n/2\rfloor+1$. Rousseeuw and Croux defined two scales from pairwise differences [@Rousseeuw1993]. The constants below give consistency for the standard deviation under normal sampling.
$$
\begin{gathered}
Q_n=2.21914\{|x_i-x_j|:i<j\}_{(\binom h2)},\\
S_n=1.1926\,\operatorname{lowmed}_i\,\operatorname{highmed}_j|x_i-x_j|.
\end{gathered}
$$
Ranks in parentheses start at one. The inner median for $S_n$ includes self. The lower and upper medians take the left and right central order statistics for even counts. $Q_n$ uses a low quantile of all pairwise distances. $S_n$ compares typical neighbourhood radii. Both avoid specifying a central location, retain high breakdown and can also vanish under many ties. Finite-sample consistency factors are a separate choice. The present Core functions use asymptotic factors only.

The triangular table need never be stored. Sort $x$ once. For fixed $i$, the distances $x_j-x_i$ for $j>i$ increase with $j$. Count how many entries are below or equal to a candidate by sliding pointers monotonically across rows. Select a candidate from the active row midpoints and discard ranges of impossible entries, retaining the requested rank in the full table. For $S_n$, the lists extending left and right from $x_i$ are each sorted by distance. Find the split of the required rank between these lists by binary search. The algorithms in `crpx_robust_scales()` use linear scratch. Other efficient implementations use weighted medians of row candidates to obtain a stronger worst-case guarantee.

## Empirical tails and projections

For a query $x$ and reference column $j$, define $F_j^-(x)=\#\{X_{ij}\le x_j\}/n$ and $F_j^+(x)=\#\{X_{ij}\ge x_j\}/n$. Both count an exact tie. Summing $-\log F_j^-$ over $j$ measures joint lower-tail extremeness under a product approximation. Sum the upper-tail costs separately and form a third sum using the observed direction of skew in each column. Empirical cumulative distribution function outlier detection (ECOD) uses the largest of the three sums [@Li2023]. Curupixá uses the more extreme tail in a direction with numerically zero skew. Outside the range, one cost is infinite. Keeping the inclusive counts allows the caller to apply an explicit smoothing convention if a finite ranking among such observations matters.

Interpret the score as a ranking. Even under independent continuous uniform ranks a sum of negative logarithms has its own distribution. Selecting the maximum of three dependent sums changes it further. Duplicating one feature reweights its contribution. Copula-based outlier detection (COPOD) also uses empirical marginal ranks to estimate tail probabilities [@Li2020]. Estimating the full joint copula in high dimension requires substantially more data. An empirical product of marginal tails alone does not learn an arbitrary dependence structure.

Choose directions $v_1,\ldots,v_m$ and compute the same marginal summaries after projecting the training rows and query onto each. A useful contrast for two related measurements is $(1,-1)$. A value large in both coordinates can be typical for their difference, and two ordinary measurements can yield an extreme difference. The maximum standardised deviation over the chosen directions estimates Stahel–Donoho outlyingness. The population of directions in the definition consists of all unit vectors [@Zuo2003].
$$
O(x)=\sup_v\frac{|v^Tx-\operatorname{median}(v^TX)|}{\operatorname{MAD}(v^TX)}.
$$
Finite directions give a lower bound on this supremum before scaling. For Tukey depth take the infimum over directions of the smaller of the two inclusive tail fractions [@Tukey1975]. A finite search then gives an upper bound. Projection depth $1/(1+O)$ and half-space depth have different definitions. In high dimension the search over directions is the substantive approximation. Sparse random directions reduce the number of nonzero loadings. Coordinate axes, principal axes and scientifically meaningful contrasts often provide a useful start. A data-adaptive choice of directions must also be fitted independently of any later calibration observations.

The Lightweight On-line Detector of Anomalies (LODA) estimates one histogram per random projection [@Pevny2016]. For bin width $w$ and count $c$, the density estimate is $c/(nw)$. Average its negative log over the chosen directions. Small bins reveal local gaps but give unstable estimates and many empty bins. A bin of width larger than the occupied range can produce very little discrimination. `crpx_projection_histogram_score()` provides a fixed-reference version with explicit equal-width bins on each observed interval. It reuses sorted projections for different numbers of bins. An extrapolated value gives infinite surprise. A streaming version with adaptive binning and forgetting would require an additional policy for drift.

## Covariance, principal components and classification

The squared Mahalanobis distance $D^2=(x-\mu)^TC^{-1}(x-\mu)$ compares a query with an ellipsoid of typical variation. Compute it using $C=LL^T$ and $Lz=x-\mu$, so $D^2=z^Tz$. The log density under a $p$-variate normal law is
$$
\begin{gathered}
\log f(x)=-\tfrac12[p\log(2\pi)+\log|C|+D^2],\\
\log|C|=2\sum_i\log L_{ii}.
\end{gathered}
$$
A single factorisation can serve many queries. In the eigenbasis, a displacement of length $d$ on axis $j$ costs $d^2/\lambda_j$. Tiny estimated variances can dominate. When $p\ge n$, ordinary centred sample covariance has rank at most $n-1$. One regularisation is $C_s=(1-s)C+s\operatorname{diag}(C)+\rho I$. Shrinkage reduces correlations, while $\rho$ places a floor on variances. A positive ridge has units. Standardise disparate features first or choose a scientifically defensible diagonal target. Ledoit–Wolf shrinkage estimates an intensity for a target proportional to the identity matrix [@Ledoit2004]. Curupixá currently leaves both controls with the caller.

The minimum covariance determinant (MCD) approach instead seeks $h$ observations giving the smallest determinant of their covariance, with $h$ chosen to balance robustness and efficiency. In a FAST-MCD concentration step, select the $h$ observations with the smallest Mahalanobis distances under the current estimates and refit the location and covariance [@Rousseeuw1999]. Under regular conditions this cannot increase the determinant. Multiple starts, consistency factors, reweighting and singular subsets complicate a complete estimator. This is an extension for contaminated training sets. A smaller ridge cannot by itself correct contamination.

In principal component analysis (PCA), let $V_r$ hold the $r$ leading principal axes of the centred training data [@Jolliffe2016]. With coordinates $z=V_r^T(x-\bar x)$ and variances $\lambda_j=\sigma_j^2/(n-1)$, use
$$
T^2=\sum_{j=1}^r z_j^2/\lambda_j,\qquad
Q_\mathrm{res}=\|x-\bar x-V_rz\|^2.
$$
$T^2$ asks how far the observation travels along familiar directions. The residual asks whether it leaves those directions. For a pincer-shaped or curved cluster both can be misleading. With observations $(1,0),(2,0),(3,0)$, the query $(4,3)$ gives $T^2=4$ and residual 9. Keeping both numbers makes the interpretation much easier. A large residual can indicate different measurement units, missing preprocessing or a real new combination of states. Cross-validation should choose the dimension with the intended use in mind.

Gaussian classification follows directly from the same calculations. Add $\log\pi_g$ to the log density for each group $g$ and compare. A common within-class covariance gives linear discriminant analysis because the shared quadratic term cancels. Separate covariances give quadratic discriminant analysis. Diagonal covariances give Gaussian naive Bayes. Estimate a pooled covariance from residuals after centring within each group. Fitting a single covariance to the uncentred mixture includes between-group variation. A softmax across log scores yields relative class probabilities under the model. These probabilities sum to one even when every class assigns negligible density. Retain the log mixture density or a separate novelty measure alongside the predicted class. Curupixá’s Core library supplies the covariance, density and PCA calculations. Class prior estimation, pooling and a policy for abstaining are application choices.

## Outlier scores from a cluster hierarchy

The hierarchical density-based clustering algorithm HDBSCAN\* uses a core distance based on the chosen neighbourhood size [@Campello2015]. Its mutual reachability distance for observations $i,j$ is the maximum of the ordinary distance and the two core distances. A minimum spanning tree preserves the connected components at all thresholds. Removing heavy edges in order of decreasing weight and condensing components smaller than a chosen minimum yields a cluster hierarchy. Equal-weight edges should be handled together. Let $\lambda=1/d$ denote the density level. In Curupixá the core-distance rank includes self, whereas training rows in [the chapter on neighbourhoods](neighbours.md) omit self.

For an observation departing its last cluster at $\lambda_i$, let $\lambda_\mathrm{peak}$ be the largest density reached anywhere below that cluster. The Global-Local Outlier Score from Hierarchies (GLOSH) measures how early the observation leaves relative to that peak [@Campello2015].
$$
G_i=1-\lambda_i/\lambda_\mathrm{peak}.
$$
An observation leaving at $1/8$ above descendants reaching 1 scores 0.875. It leaves very early relative to the densest part of that subtree. When the last cluster is itself a very sparse terminal group, remaining as long as its other members gives a low score. Propagate the descendant maxima upwards, then read off each point score in a second linear pass. This reuses the existing hierarchy even if the subsequent flat clustering selects a different set of branches. Infinite departure and peak together receive zero. Membership in a selected flat cluster is a separate summary. A new observation has no departure event in the old hierarchy, so scoring it requires an insertion or prediction rule.

## Isolation forests and their relatives

The training procedure for one isolation tree draws a subset of $\psi$ reference observations, selects a varying coordinate uniformly and a cut uniformly across the observed range [@Liu2008]. Recurse on the two sides until the node is pure in all features, has one observation or reaches depth $\lceil\log_2\psi\rceil$. The leaf path counts cuts needed to isolate a query. A leaf retaining $m$ rows leaves some isolation unfinished. Add the expected extra length of an unsuccessful search in a random binary search tree. With $H_m=\sum_{j=1}^m1/j$, this correction is
$$
c(m)=2H_{m-1}-2(m-1)/m=2(H_m-1).
$$
One way to obtain this expression is to take a uniform integer split size $j\in\{1,\ldots,m-1\}$, weight each daughter by its fraction of rows and add one cut. The recurrence is $c(m)=1+2\sum_{j<m}jc(j)/[m(m-1)]$, with $c(1)=0$. Subtract the equation for $m-1$ to get $c(m)-c(m-1)=2/m$. Uniform cutting in feature space only approximately has these rank probabilities. The correction supplies a common reference scale for comparing path lengths.

Average the adjusted depths over trees and return $2^{-\bar d/c(\psi)}$. A path half as long as the reference gives $1/\sqrt2$. For a completely constant sample the score is 0.5 for every observation, including queries outside the sample, because the trees learned no cuts. A score of 0.5 is no universal operating threshold. Subsample size decides whether a small remote group appears as isolated points or occupies several leaves. An axis-aligned forest can show artefacts at coordinate boundaries. Extended isolation forests split by random hyperplanes [@Hariri2021]. Projection to a fixed bank of random directions is a cheaper experiment with a different distribution of cuts.

For a general distance, one possible splitter chooses pivots $a,b$ and cuts $d(x,a)-d(x,b)$. With squared Euclidean distance the difference cancels the common $\|x\|^2$ term and becomes affine in $x$. With path distances on a single tree the difference depends on the attachment point along the path between the pivots. All branches hanging off a given path vertex have the same value. This is useful for separating sides of a tree but can miss an exceptionally long side branch. Other choices include a ball around a pivot or a vector of distances to external landmarks. The present forest trains on coordinates. These split rules are alternatives to evaluate, particularly when a data object has no natural vector representation.

## Forest proximity and supervised learning

Retain the terminal label $\ell_t(i)$ from tree $t$ and define proximity
$$
K(i,j)=\frac{\sum_t w_t\mathbf1\{\ell_t(i)=\ell_t(j)\}}{\sum_t w_t}.
$$
For non-negative weights with positive total, each summand is a Gram matrix of one-hot leaf assignments. Consequently $K$ is positive semidefinite. The squared Euclidean distance between the implied unit vectors is $2(1-K)$. The quantity $1-K$ is also the fraction of separating partitions, a weighted Hamming dissimilarity. This explains why the [co-association calculation](clustering.md) is useful for forests. Storing leaf codes takes $O(nT)$ space versus an explicit $O(n^2)$ proximity matrix. One can compare a query with selected examples without materialising all pairs.

A supervised random forest chooses cuts to improve a labelled objective, for example Gini impurity $1-\sum_c p_c^2$ or within-node regression sum of squares. Random subsets of candidate features and bootstrap samples decorrelate trees [@Breiman2001]. Extremely Randomised Trees sample cut points and compare them using a supervised criterion [@Geurts2006]. Isolation trees use path length and random partitions. Traversal, leaf identifiers, batching and proximity calculations are reusable. Efficient training, treatment of missing values, threshold scans and out-of-bag estimates require distinct code. Simply retaining leaf labels does not provide a trained supervised forest.

An unsupervised random forest experiment creates artificial rows by independently permuting columns and trains a classifier to separate real and artificial observations [@Shi2006]. The artificial distribution approximately preserves the marginals but breaks dependence. A strong classifier then indicates learnable dependence. A rare marginal value alone can occur equally often in either class. This experiment and direct isolation address different definitions of unusual. Out-of-bag proximities that divide each pair by its own number of eligible trees need not retain the Gram matrix argument.
