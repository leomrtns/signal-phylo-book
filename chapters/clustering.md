# Assessing and comparing partitions

Suppose we have assigned each observation to one of several clusters. What can we learn from the assignments?

1. Which observations are closer on average to another group?
2. Would a different number of clusters describe the geometry more accurately?
3. How much information about an external classification survives in these groups?
4. Would repeating the analysis preserve the same associations?

The first two questions concern internal validity and depend on the observations or the distances between them. The third concerns external agreement and can be answered with just two vectors of labels. The fourth concerns stability and needs a definition of a repeat. Repeating an initialisation, drawing another sample and changing the features quantify different sources of variation.

Curupixá implements the main pointwise, geometric and label comparisons below in its Core library, through `partition.h`. This chapter also develops several extensions. Statistical inference about any score requires a separate argument about the sampling process.

## Reading a silhouette plot

Suppose that $D$ is a symmetric matrix of non-negative dissimilarities with zero diagonal. An observation $i$ belongs to group $A$. Calculate the mean distance to the other members of its own group and the smallest mean distance to a competing group,
$$
a_i=\frac{\sum_{j\in A,\ j\ne i}D_{ij}}{|A|-1},
\qquad
b_i=\min_{B\ne A}\frac{\sum_{j\in B}D_{ij}}{|B|}.
$$
The silhouette width is $s_i=(b_i-a_i)/\max(a_i,b_i)$ [@Rousseeuw1987]. When $a_i<b_i$ this is $1-a_i/b_i$. When $a_i>b_i$ it is $b_i/a_i-1$. The range is $[-1,1]$. A positive value indicates smaller mean distance to the assigned group. The denominator makes the result invariant to a common positive rescaling of all distances. A nonlinear transformation such as squaring can change the mean ordering and even the preferred group.

For a singleton, the within-group mean has no observations. Curupixá records $a_i=s_i=0$ by convention. When both distances vanish the width is also zero. These conventions affect comparisons across different numbers of clusters. In particular, separating every observation into its own group gives zero mean width.

Consider four measurements at $0,2,8,10$ with the first two in group A and the last two in B, using absolute differences.

| Position | $a_i$ | $b_i$ | $s_i$ | Closest competing group |
| --- | ---: | ---: | ---: | --- |
| 0 | 2 | 9 | $7/9$ | B |
| 2 | 2 | 7 | $5/7$ | B |
| 8 | 2 | 7 | $5/7$ | A |
| 10 | 2 | 9 | $7/9$ | A |

The mean is $47/63\simeq0.746$. Now assign the point at 2 to B. Its distances to the other members of B are 6 and 8, while its distance to A is 2. Its new width is $-5/7$. The former pair at 0 and 2 now contributes a singleton and a negative width. One reassignment also changes the widths at 8 and 10 through their within-group and competing means.

`crpx_partition_silhouette` returns the competing label as well as both distances and the width per observation. A useful plot orders observations within each group by width, retains their identifiers and colours negative bars by the competing label. Many negative widths favouring the same competitor suggest checking whether the boundary between those two groups is reproducible. An isolated observation can have a positive width if all other groups are still farther away. Conversely, an observation deep in a dense region can have a negative width because of a labelling error. A silhouette measures the adequacy of an assignment for a specified geometry.

![Changes in four individual silhouette widths after reassigning one observation](../figures/silhouette.png){#fig-silhouette fig-alt="Changes in four individual silhouette widths after reassigning one observation"}

Each row gives position and assigned group. Distances between observations stay fixed. Moving the observation at position 2 into B changes the silhouette of every observation. The singleton at 0 receives zero by convention.

Let $\bar s_g$ denote the mean width in group $g$ of size $n_g$. The mean over observations is $\sum_g(n_g/n)\bar s_g$. The mean over groups is $\sum_g\bar s_g/k$. They answer different questions when abundances vary. Report both when a small group matters independently of its prevalence. Include the fraction of negative widths by group and a few lower quantiles, since a high mean can coexist with a poorly assigned minority.

For an arbitrary dissimilarity matrix one can scan each row, retaining $k$ accumulators and a vector of group sizes. This yields all widths in $O(n^2)$ time and $O(k)$ extra memory beyond the input and output. On a tree the additive structure of paths supports an alternative based on group totals.

## Representatives, diameter and variance

If the partition arose by choosing representative observations, let $d_1(i)\le d_2(i)$ be the two smallest distances to the chosen medoids. The medoid silhouette is $1-d_1(i)/d_2(i)$ when the latter is positive. Curupixá gives tied zero distances a width of zero. A point near a medoid can receive a high score even when very far from most of that medoid's group. Because assignment to the nearest representative is implicit, this score lies in $[0,1]$ and cannot diagnose a negative ordinary silhouette directly. With $k$ medoids it costs $O(nk)$ distance evaluations. Using 0 and 10 as medoids in the example gives widths $1,0.75,0.75,1$. Even a singleton medoid can score one. This matters when choosing $k$ by maximising the score [@Lenssen2024].

Dunn’s index compares the smallest between-group distance with the largest within-group diameter [@Dunn1974].
$$
D=\frac{\min_{g\ne h}\min_{i\in g,\ j\in h}D_{ij}}
        {\max_g\max_{i,j\in g}D_{ij}}.
$$
Here the minimum separation is 6 and maximum diameter 2, giving $D=3$. A single observation on a boundary or one distant member of a group can change the result substantially. Generalised Dunn indices replace the extreme distances by other definitions of separation and spread [@Bezdek1998]. For example, using average intergroup distances reduces dependence on a single touching pair. A centroid distance may perform poorly on concentric clusters. The API provides the original index in `crpx_partition_dunn`.

For Euclidean coordinates $x_i$, let $\mu_g$ and $\mu$ be the group and grand centroids. Squared dispersion separates exactly into within-group $W$ and between-group $B$ components,
$$
\begin{gathered}
\sum_i \|x_i-\mu\|^2\\
=\underbrace{\sum_g\sum_{i\in g}\|x_i-\mu_g\|^2}_{W}
+\underbrace{\sum_g n_g\|\mu_g-\mu\|^2}_{B}.
\end{gathered}
$$
To verify the identity write $x_i-\mu=(x_i-\mu_g)+(\mu_g-\mu)$. The cross term sums to zero within each group. For fixed $k$ and data, minimising $W$ maximises $B$. This explains why a partition selected by ordinary $k$-means often scores favourably by the Caliński–Harabasz criterion [@Calinski1974].
$$
\mathrm{CH}=\frac{B/(k-1)}{W/(n-k)}.
$$
The denominator of each mean square adjusts for the number of groups. Selecting a partition on the same data invalidates a naive interpretation of this score as the usual F statistic for predetermined groups. Correlations among observations create a second concern. In the four-point example the centroids are 1 and 9, $W=4$, $B=64$ and $\mathrm{CH}=32$.

The Davies–Bouldin index compares the mean radius $r_g=n_g^{-1}\sum_{i\in g}\|x_i-\mu_g\|$ of each group with its separation from a competitor [@Davies1979].
$$
\mathrm{DB}=\frac1k\sum_g\max_{h\ne g}
\frac{r_g+r_h}{\|\mu_g-\mu_h\|}.
$$
Each group contributes its worst ratio with equal weight. Smaller values favour separation. In the example both radii are one and the distance between centroids is eight, giving $0.25$. `crpx_partition_centroid_scores` computes both indices and both sums of squares from a row-major observation matrix. The divisions in these indices need attention when the data contain repeated coordinates or coincident centroids. A positive numerator over zero gives infinity and $0/0$ gives an undefined score.

## Density and connectivity as alternative criteria

Long crescent-shaped clusters can have remote members in the same group while another group lies locally close. A distance to the centroid can then be particularly uninformative. A neighbourhood connectivity penalty uses the ordered neighbours $j_r(i)$ of $i$,
$$
L=\sum_{i=1}^n\sum_{r=1}^m\frac{1}{r}
\mathbf{1}\{g(i)\ne g(j_r(i))\}.
$$
The penalty is small if nearby neighbours usually stay together. One group achieves zero, so interpreting this criterion requires a constraint on $k$ or an additional separation criterion. Changing $m$ changes the geographical scale of the comparison. This score can be computed from a nearest-neighbour graph in $O(nm)$ once the graph exists.

Density-based clustering validation (DBCV) uses the cost of connecting points through dense regions [@Moulavi2014]. A common formulation takes a dimension parameter $d$ and defines an all-points core distance for $x$ in cluster $C$,
$$
c_C(x)=\left[\frac{1}{|C|-1}\sum_{y\in C\setminus\{x\}}D(x,y)^{-d}\right]^{-1/d}.
$$
This expression assumes positive distances between distinct points. Many implementations need explicit conventions for duplicate measurements, tiny clusters and noise. The mutual reachability distance between $x$ and $y$ is the maximum of their two core distances and their direct distance. Form a minimum spanning tree within each cluster. The largest reachability edge in the internal part of that tree describes the sparsest link needed for connectivity. The minimum reachability between internal vertices of different clusters describes their separation. Write $u_g$ for the former and $v_g$ for the smallest such separation from group $g$ to another group. The cluster score $(v_g-u_g)/\max(v_g,u_g)$ is positive when the internal bottleneck is easier to cross than the nearest external gap. A common overall score weights by $n_g/n$, retaining noise observations in $n$ with zero contribution. The definition of internal vertices must be fixed when the tree has very few of them.

A spanning tree from an HDBSCAN calculation may use a different core distance, typically a specified nearest-neighbour radius. Replacing the all-points distances or the within-group trees by those quantities changes the statistic. Reporting the resulting approximation separately is especially important for non-Euclidean data, where an appropriate ambient dimension may be unclear.

## One contingency table, several measures of agreement

Let $A$ be a predicted partition and $B$ a reference classification on the same $n$ observations. Define $n_{ij}=|A_i\cap B_j|$, row sizes $a_i=\sum_j n_{ij}$ and column sizes $b_j=\sum_i n_{ij}$. The identifiers used for the groups have no inherent meaning. Renumbering them cannot change a score that depends only on the occupied counts and their margins.

| Prediction | Reference X | Reference Y | Row total |
| --- | ---: | ---: | ---: |
| A | 2 | 0 | 2 |
| B | 1 | 1 | 2 |
| Column total | 3 | 1 | 4 |

Imagine all unordered pairs. The total number is $T=\binom n2$. The numbers together under the prediction, the reference and both are
$$
\begin{gathered}
P=\sum_i\binom{a_i}{2},\\
R=\sum_j\binom{b_j}{2},\\
C=\sum_{ij}\binom{n_{ij}}{2}.
\end{gathered}
$$
A pair together in both belongs to precisely one intersection, which proves the last identity. The disagreement count is $(P-C)+(R-C)$. Pairs apart in both number $T-P-R+C$. In the example $T=6,P=2,R=3,C=1$. There is one false join and two missed joins.

| Statistic | Formula | Example |
| --- | --- | ---: |
| Rand | $1-(P+R-2C)/T$ | $1/2$ |
| Wallace, prediction to reference | $C/P$ | $1/2$ |
| Wallace, reference to prediction | $C/R$ | $1/3$ |
| Jaccard | $C/(P+R-C)$ | $1/4$ |
| Dice or pairwise F1 | $2C/(P+R)$ | $2/5$ |
| Fowlkes–Mallows | $C/\sqrt{PR}$ | $1/\sqrt{6}$ |

A prediction that subdivides every reference group perfectly can give prediction-to-reference Wallace one while the reverse is low. That observation has a practical interpretation. A pair placed together by the prediction reliably belongs together under the reference, yet many reference pairs have been separated. When the source has no co-clustered pairs, conditioning on such a pair is undefined.

Under random permutation of reference labels preserving all margins, each predicted pair has probability $R/T$ of being together in the reference. Linearity gives $E(C)=PR/T$. Subtracting this expectation and using the arithmetic mean of $P$ and $R$ for normalisation gives the adjusted Rand index [@Hubert1985].
$$
\mathrm{ARI}=\frac{C-PR/T}{(P+R)/2-PR/T}.
$$
It equals zero here. Negative values are possible. The directional adjusted Wallace coefficient uses $(C/P-R/T)/(1-R/T)$ and the other direction exchanges $P$ and $R$ [@Severiano2011]. These chance corrections are analytical properties of the fixed-margin permutation model. A test of association may require a different set of permissible permutations, for instance within collections or sampling strata.

Pairs weight large groups heavily. Doubling the size of a large cluster approximately quadruples its pair count. B-cubed instead assigns precision $n_{ij}/a_i$ and recall $n_{ij}/b_j$ to each observation in cell $(i,j)$ [@Amigo2009]. Average the two quantities separately over observations and then take the harmonic mean. Here precision is $3/4$, recall $2/3$ and F1 is $12/17$. The calculation includes the observation itself in both denominators, which gives meaningful values even for singletons.

`crpx_partition_compare` computes all these measures from a sorted sparse contingency table. At most $n$ cells can be occupied even when both partitions have $n$ labels. Sorting costs $O(n\log n)$ time with $O(n)$ storage. The optional caller-owned array of `crpx_partition_cell` records exposes the original row and column labels, counts and both margins for subsequent analyses. A grouping of noise observations under a common sentinel value becomes a real group under these rules. Decide explicitly whether to exclude noise, treat each noise observation as a singleton, or keep a common class. Report the fraction excluded when comparing results on a reduced set.

## Information lost by merging or splitting

Choose an observation uniformly. Its labels are random variables with joint probabilities $p_{ij}=n_{ij}/n$ and margins $p_i=a_i/n$, $q_j=b_j/n$. With natural logarithms, entropy measures uncertainty in nats. With logarithms to base two, the unit is bits. The key identities are
$$
\begin{gathered}
H(A)=-\sum_i p_i\log p_i,\\
I(A,B)=\sum_{ij:p_{ij}>0}p_{ij}\log\frac{p_{ij}}{p_iq_j},
\end{gathered}
$$
$$
\begin{gathered}
H(B\mid A)=H(B)-I(A,B),\\
\mathrm{VI}(A,B)=H(A\mid B)+H(B\mid A).
\end{gathered}
$$
Variation of information (VI) is a metric on partitions of a fixed sample, up to renaming the groups [@Meila2007]. The two conditional entropies describe distinct losses. If $A$ is a subdivision of $B$, then $H(B\mid A)=0$ because the predicted label determines the reference label. The reverse conditional entropy $H(A\mid B)$ is positive whenever a reference group splits into two or more predicted groups. Splitting one group of relative size $p$ into proportions $u$ and $1-u$ while preserving every other group increases VI from the original partition by $p[-u\log u-(1-u)\log(1-u)]$. Splitting a rare group has a proportionately smaller effect.

In the table above $H(A)=\log 2$, $H(B)\simeq0.5623$ and $H(B\mid A)=\frac12\log2$. Thus $I\simeq0.2158$ and $\mathrm{VI}\simeq0.82396$. Homogeneity $I/H(B)$ measures the fraction of reference uncertainty resolved by the prediction. Completeness $I/H(A)$ measures the reverse. Their equally weighted harmonic mean, the V-measure, is $2I/[H(A)+H(B)]$ [@Rosenberg2007]. This is one convention for normalised mutual information. Other normalisations, including a geometric denominator, give different values. All of these quantities except alternative normalisations are returned by `crpx_partition_compare`.

Adjusted mutual information (AMI) corrects for the agreement expected by chance [@Vinh2010]. Even unrelated partitions can have substantial empirical mutual information when many cells have small expected counts. Under fixed margins, intersection size $X_{ij}$ has a hypergeometric distribution,
$$
\Pr(X_{ij}=t)=\frac{\binom{a_i}t\binom{n-a_i}{b_j-t}}{\binom n{b_j}}.
$$
Take $l_{ij}=\max(1,a_i+b_j-n)$ and $u_{ij}=\min(a_i,b_j)$. A cell with zero count contributes zero. The expected information is
$$
E(I)=\sum_{ij}\sum_{t=l_{ij}}^{u_{ij}}
\frac{t}{n}\log\left(\frac{nt}{a_i b_j}\right)\Pr(X_{ij}=t).
$$
The arithmetic version of AMI is
$$
\frac{I-E(I)}{(H(A)+H(B))/2-E(I)}.
$$
Computing this expectation may require many terms for pairs of groups whose observed intersection is empty. A useful optimisation groups rows and columns with identical sizes and multiplies the contribution of each size pair by its frequency. Adjacent hypergeometric probabilities obey a recurrence. Starting near the mode and moving outward can improve numerical stability. In Curupixá the sparse comparison remains separate from this more costly extension.

## Matching, repeated partitions and hierarchical comparisons

One-to-one matching addresses a different question. Find a pairing of group labels that maximises the number of observations with corresponding labels. The table above matches A to X and B to Y, retaining three of four observations. For unequal numbers of groups, assign each label on the smaller side to a distinct label on the larger side. The remaining groups are unmatched. `crpx_partition_match` converts the rewards to costs by subtracting each count from a common maximum, then uses rectangular assignment. If the smaller and larger numbers of groups are $r$ and $c$, this dense step costs $O(r^2c)$ time and $O(rc)$ storage. It can be much more expensive than a sparse comparison.

For repeated partitions $g_t$ on identical observations, the co-association matrix records how often each pair belongs to the same group [@Fred2005]. With weights $w_t$ the entries are
$$
\begin{gathered}
K_{ij}=\frac{\sum_t w_t\mathbf{1}\{g_t(i)=g_t(j)\}}{\sum_t w_t},\\
w_t\ge0,\quad\sum_t w_t>0.
\end{gathered}
$$
`crpx_partition_coassociation_distances` returns $1-K_{ij}$ in packed form. Labels can be independently permuted in each run. A cluster indicator matrix $Z_t$ with one unit entry per observation satisfies $(Z_tZ_t^\top)_{ij}=\mathbf{1}\{g_t(i)=g_t(j)\}$. The weighted sum $K$ is therefore positive semidefinite. Its squared Euclidean feature distance is $K_{ii}+K_{jj}-2K_{ij}=2(1-K_{ij})$. This gives a direct route from an ensemble of partitions to a kernel method. Terminal leaf memberships of decision trees yield the same identity for forest proximities. If each pair uses only the runs in which both members were observed, the pair-specific denominators can break this guarantee.

One possible consensus clusters $1-K$ by average linkage. The chosen linkage and the rule for selecting a cut are additional modelling choices. Another approach chooses an observed partition minimising mean VI to the ensemble. Such a medoid preserves one observed grouping. Pairwise frequencies alone may hide which disagreements occurred together in individual runs.

For a hierarchical clustering, compare its cophenetic distances, the merge heights at which pairs first share a group. A correlation between those heights and the original distances measures how faithfully the hierarchy represents that geometry. A correlation between two sets of heights compares the hierarchies themselves [@Sokal1962]. A positive affine change in all heights leaves Pearson correlation unchanged, so a separate absolute error criterion is useful when scale matters. In Core linkage dendrograms the stored height is half the linkage dissimilarity. Centroid or median linkage can produce height inversions. Neighbour joining produces a tree with branch lengths and requires an explicit decision about rootedness before using a hierarchical interpretation.

An alternative ignores height and compares which pair among each triple joins first. A rooted binary tree resolves every triple. Multifurcations and tied merge heights require a rule for unresolved triples. Agreement over jointly resolved triples and the fraction jointly resolved answer complementary questions. Repeatedly cutting both hierarchies at specified values of $k$ and plotting VI is another useful diagnostic. These are analyses one can construct from hierarchy and partition operations. Report the tie convention, the set of cuts, and whether selection of the best cut used the same reference as the reported score.
