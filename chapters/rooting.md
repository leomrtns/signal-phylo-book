# Where is the root and how old is it?

Suppose we infer the unrooted tree `(A:1,B:5,(C:2,D:2):2);`. One unit is one expected substitution per thousand sites. Call the neighbour of A and B $u$, and that of C and D $v$. Species B is five times as far from $u$ as A is. Would we explain the difference by moving the root towards B? Would we still do so if A came from an older sample?

## Moving the root without changing the likelihood

Put the root somewhere on the edge of length $\ell$ between two vertices. Let $x$ be its distance from the first. Assume a common continuous-time substitution process with transition matrix $P(t)$, reversible with stationary frequencies $\pi$. Draw the root state from $\pi$. The probability of states $i,j$ at the two vertices is
$$
\begin{gathered}
\sum_k \pi_k P_{ki}(x)P_{kj}(\ell-x)\\
=\pi_i\sum_k P_{ik}(x)P_{kj}(\ell-x)\\
=\pi_i P_{ij}(\ell).
\end{gathered}
$$
The first equality uses detailed balance, $\pi_k P_{ki}(x)=\pi_i P_{ik}(x)$. The second sums over an intermediate state using $P(x)P(\ell-x)=P(\ell)$. Multiply by the two [conditional likelihoods](likelihood.md) on either side and sum over $i,j$. The site likelihood still contains no $x$. We can move to either endpoint and repeat the argument on the next edge [@felsenstein1981].

This argument holds even with infinitely many observations under the stated model. A longer alignment can help us estimate the length of the edge ever more precisely while leaving the position of the root along it undetermined. A different distribution at the root or a non-reversible process can invalidate the first equality. A clock retains the possibility of reversibility but restricts which lengths can arise together. Even the way we [divide a random length](branch-lengths.md) between two segments matters.

## Three ways of asking how nearly the tips agree

For the moment suppose the tips were sampled at the same time. If every lineage accumulated substitutions at the same rate, each tip would be the same distance from the root. Write $h_i(r)=d(r,i)$ for this distance at a proposed root $r$, using the sum of the lengths along the path. Our example fails the equality somewhere, wherever we put the root. How shall we measure the discrepancy?

The greatest pair distance $D$ is 9, attained by B and C and by B and D. Since $h_B+h_C\geq 9$, at least one distance must be at least 4.5. Moving half a unit from $u$ towards B gives distances $(1.5,4.5,4.5,4.5)$ in alphabetical order. We have minimised the greatest distance, although A is still three units nearer than any of the others.

This is midpoint rooting. In general, project a third tip onto a diameter path by following its branch until it meets that path. If the meeting point is $s$ from one end, the branch leading off the path can have length at most $\min(s,D-s)$, or we would have found a longer diameter. Its tip is therefore at most $|s-D/2|+\min(s,D-s)=D/2$ from the midpoint. Two searches for a farthest tip, the first from any tip and the second from the one found, give the diameter of a tree with non-negative lengths.

We could give A more influence by minimising the population variance of the $n$ distances [@mai2017]. Expanding the squares gives a useful alternative expression,
$$
\begin{gathered}
V(r)=\frac{1}{n}\sum_i(h_i-\bar h)^2\\
=\frac{1}{n^2}\sum_{i<j}(h_i-h_j)^2,\\
\bar h=\frac{1}{n}\sum_i h_i.
\end{gathered}
$$
Each $h_i^2$ occurs $n-1$ times in the pair sum. The cross products supply the rest of $n\sum_i h_i^2-(\sum_i h_i)^2$. Dividing the pair sum by the number of pairs instead would give $2nV/(n-1)$.

Measure $y$ from $u$ towards B. Then $h=(1+y,5-y,4+y,4+y)$. Substitution gives $16V=36-24y+12y^2$. The minimum on this branch occurs at $y=1$, giving $(2,4,5,5)$ and $V=1.5$. We have allowed two distances to increase beyond 4.5. What we gained was a reduction in variance from $1.6875$ to $1.5$.

In that calculation a difference of one unit counts equally on a path of length 5 and one of length 9. If $a$ is the most recent common ancestor of $i,j$ under the proposed rooting, their shared path from $r$ to $a$ cancels in $h_i-h_j$. We can ask what fraction of the path between them accounts for the imbalance. For minimal ancestor deviation (MAD) [@tria2017] we use
$$
\begin{gathered}
R(r)=\sqrt{\frac{1}{|P|}\sum_{(i,j)\in P}
   \left(\frac{h_i-h_j}{d_{ij}}\right)^2},\\
P=\{(i,j):i<j,\ d_{ij}>0\}.
\end{gathered}
$$
The triangle inequality puts $R$ between zero and one. Changing from substitutions per thousand sites to substitutions per site divides the midpoint score by a thousand and the variance by a million. The relative deviations remain unchanged. None of these scores gives the probability that the root is on a particular edge.

![Root positions on the same quartet. The numbers on the branches give their lengths. The curves follow the last two units from B to $u$, then the two units from $u$ to $v$. Negative coordinates point towards B.](../figures/root-location.png){#fig-root-location fig-alt="Midpoint and minimum variance choose positions 0.5 and 1 towards B. Relative deviation has a local minimum towards B but a lower minimum 1.028 towards v."}

## One calculation for every position on an edge

Move a distance $x$ from $u$ towards $v$. Now $h=(1+x,5+x,4-x,4-x)$. The A–B difference remains four units. C and D agree. The two paths from A across the edge have length 5, the two from B length 9. Consequently
$$
6R^2=\frac{16}{36}+2\frac{(2x-3)^2}{25}
                       +2\frac{(2x+1)^2}{81}.
$$
The stationary point satisfies $(2x-3)/25+(2x+1)/81=0$, giving $x=109/106$. With equal weights on the squared differences we would have obtained $x=1/2$. The shorter A–C and A–D paths have drawn the root towards C and D, increasing the distance to A and reducing the distances to C and D.

There is still a comparison to make. A minimum on one edge need not be a minimum on the tree. Even when a pair contributes a constant on the current edge, the same pair can contribute a variable amount on another. Dropping the $16/36$ above would give a spurious advantage to the internal edge.

For any edge of length $L$, let $b_i$ be the distance from its starting vertex to tip $i$. Put $s_i=-1$ for tips reached by crossing the edge and $+1$ for the others. Then $h_i=b_i+s_i x$. For a pair put $q=b_i-b_j$ and $z=s_i-s_j$. With weight $w$ the term $w(q+zx)^2$ contributes $wz^2$ to the quadratic coefficient and $2wqz$ to the linear coefficient. Sum the coefficients to get $A,B$ respectively. The minimum is at $-B/(2A)$ restricted to $[0,L]$ when $A>0$. If every contributing pair has $z=0$, the score is constant.

This Python calculation enumerates all pairs on every edge so that we can check the two minima independently. The order of the six distances is AB, AC, AD, BC, BD, CD.

```python
from itertools import combinations
from math import sqrt

pairs = list(combinations(range(4), 2))
dist = [6, 5, 5, 9, 9, 4]
u, v = [1, 5, 4, 4], [3, 7, 2, 2]
edges = [("uA", u, {0}, 1), ("uB", u, {1}, 5),
         ("uv", u, {2, 3}, 2),
         ("vC", v, {2}, 2), ("vD", v, {3}, 2)]

def minimum(edge, relative):
    name, b, across, length = edge
    s = [-1 if i in across else 1 for i in range(4)]
    terms = [(b[i]-b[j], s[i]-s[j], 1/d**2 if relative else 1)
             for (i, j), d in zip(pairs, dist)]
    A = sum(w*z*z for q, z, w in terms)
    B = sum(2*w*q*z for q, z, w in terms)
    x = min(length, max(0, -B/(2*A)))
    total = sum(w*(q+z*x)**2 for q, z, w in terms)
    score = sqrt(total/6) if relative else total/16
    return score, name, x

for relative in (False, True):
    print(min(minimum(e, relative) for e in edges))
```

All six distances here are positive and every edge separates tips. The first result is $1.5$ on the edge from $u$ to B at distance 1. The second is approximately $0.35269$ on $uv$ at distance $1.02830$. On the edge from $u$ to B the best relative deviation is $0.37364$ at $22/17$ from $u$. A search starting there and accepting only immediate improvements could stop on the wrong edge. The two solutions even imply different first divisions, B against ACD and AB against CD.

### Reusing sums across edges

For $m$ vertices this direct calculation takes $O(mn^2)$ time. For variance, let $k$ tips lie across the current edge, $S$ be the sum of all distances from its starting vertex and $I$ the sum restricted to those $k$ tips. At distance $x$ the sum becomes $S+(n-2k)x$. The sum of squares increases by $2(S-2I)x+nx^2$. A traversal from the tips gives each subtree count and distance sum. A traversal back towards the tips then updates both totals in constant time per edge. This gives $O(m)$ time and storage. When distances are almost equal, subtracting their squared mean from their mean square can lose most of the significant digits. Recheck close candidates by summing squared deviations directly.

For relative deviations we can work from each tip $i$ in turn. Orient the edges away from $i$ and let $q$ be the distance from $i$ to the near endpoint of one edge. For a tip $j$ beyond that edge the difference along it is $2(q+x)-d_{ij}$. Accumulate $H_1=\sum_j 1/d_{ij}$ and $H_2=\sum_j 1/d_{ij}^2$ over those tips, excluding zero distances. Expanding the square after division by $d_{ij}$ gives coefficients $4H_2$ and $4(2qH_2-H_1)$ for $x^2$ and $x$. We can obtain both sums for every edge in one return traversal.

To add contributions in a common orientation, substitute $L-x$ wherever the edge is reversed. Divide the accumulated coefficients by two since we visited each pair from both ends. Evaluate the full sum once at a starting vertex and propagate its value by evaluating each edge polynomial at $L$. This supplies the missing constant on the next edge, including the contribution of pairs on the same side. The calculation takes $O(nm)$ time with $O(m)$ working storage.

Curupixá’s [rooting implementation](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/src/rooting.c) gives fractions $0.1$, $0.2$ and approximately $0.51415$ for `crpx_tree_root_midpoint`, `crpx_tree_root_minvar` and `crpx_tree_root_mad` on our input. The first two refer to the five-unit branch, the last to the two-unit branch. The fractions are measured from the stored parent. Selecting a position leaves the tree unchanged.

These calculations accommodate multifurcations and require complete finite non-negative lengths. A stem above the storage root is ignored. We count each sampled tip once, so several isolates with identical sequences can give their lineage considerable weight. In the relative score a coincident pair is omitted from both sum and count, but both tips still contribute to comparisons with other tips. If all coincide, the relative score is undefined. A zero-length edge cannot distinguish positions along it.

## What if A was collected four years earlier?

Suppose A, B, C and D were sampled respectively $4,0,3,3$ years before the most recent sample. Let $a_i$ denote those ages, $H$ the root age and $m$ a strict rate in substitutions per thousand sites per year. Then
$$
h_i=m(H-a_i),\qquad h_i+m a_i=mH.
$$
We should compare the distances after accounting for the time each sample lacked. On $uv$, $h_B-h_A=4$ independently of $x$. The four years separating the samples therefore give $m=1$. Equating the corrected distances for B and C gives $5+x=4-x+3$, hence $x=1$. The four distances are $(2,6,3,3)$, and adding the sampling ages gives 6 each time. Both $u$ and $v$ are five years old. They need not be the same ancestor just because they have the same age.

The dates explain the entire disparity between A and B without a rate change. In contrast, if we discard the dates and place the root one unit towards B, the distances become $(2,4,5,5)$. Restoring the dates at that root would require B to have accumulated fewer substitutions than C in a longer time. No positive strict rate can do this exactly.

With estimated lengths we seldom obtain exact agreement. On a given edge we could minimise
$$
\begin{gathered}
\sum_i(b_i+s_i x + m a_i-c)^2,\\
0\le x\le L,\quad m>0,\quad c=mH.
\end{gathered}
$$
This is a constrained linear least squares problem in $x,m,c$. Require $c\ge m\max_i a_i$ for an ancestor at least as old as every sample. If a bound is reached, refit the free coefficients as in [constrained length estimation](tree-distances.md). Inspect the rank of the columns $s,a,\mathbf 1$. If the two sides are sampled at two different dates with no variation within either side, then $a$ is a linear combination of $s$ and $\mathbf 1$. A rate change can then be offset by moving the root and changing its age. With contemporary tips only the common height in substitution units is available.

Even with full rank, the residuals share errors in the estimated edges. If independent length errors on distinct rooted edges have variances $\tau_e^2$, the covariance of two path errors is the sum of $\tau_e^2$ over their shared edges, as in [Brownian trait covariance](traits.md). Estimated lengths can themselves be correlated. An ordinary regression standard error also ignores the search over roots. The residual sum is useful for exploring dates, but its minimisation alone gives no significance test for temporal signal.

## Allowing relatives to share a rate

For a parent $p$ and child $v$ write $t_v=a_p-a_v$ and $\ell_v=r_v t_v$. Use years for $t_v$ and now express $r_v$ per site per year, so the preceding rate becomes $0.001$. A branch lasting two years has length $0.002$ at this rate. A branch lasting one year at twice the rate gives precisely the same transition matrix. To estimate absolute times we need information about the scale, for example informative sampling dates, a calibration on an ancestral age or independent knowledge of rates.

One relaxed clock draws rates independently across branches [@drummond2006]. Suppose the intended arithmetic mean is $m$ and the standard deviation of log rates is $s$. For $Z\sim N(0,1)$ take
$$
r_v=m\exp(sZ-s^2/2).
$$
Since $E[\exp(sZ)]=\exp(s^2/2)$, the correction preserves $E[r_v]=m$ and the variance is $m^2(\exp(s^2)-1)$. Omitting the correction sets the median to $m$. With $s=1$ the mean would then be about $65\%$ higher than intended.

If a rate change tends to persist into the next lineage, we can condition a child's rate on its parent's [@thorne1998]. In the [midpoint convention used by Curupixá](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/src/molecular_clock.c), put
$$
\begin{gathered}
\Delta_v=(t_p+t_v)/2,\\
\log(r_v/r_p)\mid r_p\sim N(-w_v/2,w_v),\\
w_v=\eta^2\Delta_v.
\end{gathered}
$$
Here $t_p$ is the duration of the incoming branch of $p$. At the root use $t_p=0$ and a fixed rate $m$. The dispersion $\eta$ has units of $\mathrm{year}^{-1/2}$. Changing to months divides $\eta$ by $\sqrt{12}$ and all rates by 12. Independent lognormal dispersion $s$ is unchanged. For $\Delta_v=0$ the conditional rate is exactly $r_p$.

For two daughters with independent innovations given $r_p$, their conditional means are both $r_p$. Hence $E[r_1r_2]=E[r_p^2]$ and $\operatorname{Cov}(r_1,r_2)=\operatorname{Var}(r_p)$ at fixed times. For daughters of the root this contribution vanishes if the root rate is fixed. For a random parental rate it persists even though the two innovations were generated independently. One rate per edge is also shared by all sites using that clock. This determines [where to integrate it in the likelihood](branch-lengths.md).

In a dated analysis we can retain the durations on the tree and pass a separate array of substitution lengths to pruning. `crpx_tree_ages` checks that the ages inferred through different children agree, while `crpx_clock_lengths` performs the multiplication on a biologically rooted tree, including dated tips and multifurcations.

A rate density from `crpx_clock_log_density` is conditional on ages. We still need a [distribution for the branching times and topology](proposals.md). A density with respect to rates also changes if we sample in other coordinates. For $z_v=\log r_v$ we have $dr_v=e^{z_v}dz_v$, so the log density in $z$ gains $\sum_v z_v$ over the free rates. A deterministic rate contributes no continuous density factor.
