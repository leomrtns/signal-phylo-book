# Discretisation, interpolation and tree search

Suppose an application must examine thousands of nearby trees. Three separate costs determine whether a table of transition matrices will help. How expensive is it to form a matrix? How many times can the application reuse it? How much work remains after the matrix exists? For a simple equal-input model, multiplying a vector analytically can be so cheap that finding a table entry offers little benefit. For a general 61-state generator, avoiding a matrix exponential on hundreds of edges may dominate a short alignment.

## Four uses of the same three lengths

Imagine the lengths $0.001,0.01,0.1$. An edge is proposed at $0.025$.

| Use of the table | Calculation | Scientific consequence |
| --- | --- | --- |
| Exact cache | Reject the missing key or compute $P(0.025)$ and cache it | Preserve the specified model and lengths |
| Nearest allowed length | Use $0.01$, at absolute distance $0.015$ | Round an existing estimate |
| Interpolation | Use the weighted average below | Approximate the transition at the proposed length |
| Constrained optimisation | Compare the conditional likelihood at all three lengths and select the best | Optimise a different parameter space |

The proposed length lies $(0.025-0.01)/(0.1-0.01)=1/6$ of the way from the lower key to the upper one. For interpolation we therefore use
$$
(5/6)P(0.01)+(1/6)P(0.1).
$$
The two coefficients sum to one, so each row remains a probability distribution.

An additional operation is integration. Give the three candidates probabilities $q_1,q_2,q_3$ independent of the proposed length and take the weighted sum. The [order of integration](branch-lengths.md) determines which factor can be averaged. In interpolation the weights depend on the desired length and reproduce its first moment. That algebraic equivalence to a two-point mixture explains the approximation. The true transition is curved in time.

A nearest length can differ from the best allowed length, even when rounding a continuous optimum. The log likelihood can be asymmetric. If the function is unimodal, evaluating the adjacent candidates suffices. More general models may have competing maxima or nearly flat plateaux.

## Choosing the grid points

- Use sorted distinct observed values for a cache. Merging exact duplicates preserves the likelihood after applying any declared floor. The table might offer little reuse for continuously estimated lengths.
- A linear grid gives absolute resolution. A geometric grid concentrates keys near zero. On a log grid, distinguish interpolation **in length** from interpolation **in log length**. The latter approximates a different function and fails the same first-moment check.
- Empirical quantiles put keys where the input has many edges. Repetitions can reduce the number of distinct keys. Keep the tails if extrapolation is forbidden.
- For gamma quadrature, use equal-probability intervals and their conditional means, as in the discrete gamma approximation for site rates [@yang1994]. With gamma shape $a$ and scale $b$, the conditional mean on $[l,u]$ is $ab\frac{F_{a+1,b}(u)-F_{a+1,b}(l)}{F_{a,b}(u)-F_{a,b}(l)}$. This follows from $t f_{a,b}(t)=ab f_{a+1,b}(t)$. It preserves the mean and removes within-bin variance. For a single decay mode Jensen's inequality gives $e^{-\lambda E[T\mid B]}\le E[e^{-\lambda T}\mid B]$. Quadrature therefore damps that mode more strongly.
- An error-controlled grid adapts to the generator. A grid optimised for the distribution of starting lengths instead adapts to the data. These criteria can be combined by requiring a minimum precision and adding keys near important lengths.

Zero has several meanings. A true zero transition is the identity, forbidding a change on that edge. Curupixá’s grid convention replaces an exact biological zero by a specified small positive value, normally $10^{-12}$. Positive values below the replacement are retained. The example application has optimisation bounds $10^{-8}$ and 3. Missing lengths require a separate decision. A numerical floor is a modelling choice when a change would otherwise have zero probability. The identity on the redundant half of a collapsed storage root must remain exact.

## Linear interpolation and a bound one can compute

On an interval $[a,b]$, use $\theta=(t-a)/(b-a)$ and $P_\mathrm{lin}=(1-\theta)P(a)+\theta P(b)$. This preserves non-negativity and row sums. If the endpoints satisfy detailed balance for the same stationary vector, so does the interpolant. It generally fails $P_\mathrm{lin}(x+y)=P_\mathrm{lin}(x)P_\mathrm{lin}(y)$. Applying the approximation before merging a divided edge can introduce a dependence on the arbitrary root.

For one matrix entry, the interpolation remainder is bounded by $h^2\sup|P''_{ij}|/8$ with $h=b-a$. Since $P''=Q^2P$, a direct norm bound is available. A sharper argument takes advantage of long branches. In the uniformisation representation [@jensen1953] put $x=\nu t$, $N\sim\mathrm{Poisson}(x)$ and $B=I+Q/\nu$. Differentiating twice gives
$$
P''(t)=\nu^2 E[B^{N+2}-2B^{N+1}+B^N].
$$
Every entry of a stochastic matrix lies in $[0,1]$. The absolute entrywise bound is $2\nu^2$. Differentiating the Poisson probabilities instead gives, for $x>0$,
$$
P''(t)=\frac{\nu^2}{x^2} E\!\left[\left((N-x)^2-N\right)B^N\right].
$$
Both terms inside the difference are non-negative before subtraction, and each entry of either expectation is at most $x$. This yields the combined bound $\nu^2\min(2,1/x)$. The envelope $2\nu^2/(1/2+x)$ also covers both regimes. With $y=\sqrt{1/2+\nu t}$ and equal steps $d$ in $y$, the interval width obeys $\nu h=d(2y+d)$. Substitution in the remainder bounds the error by $d^2(1+d/\sqrt2)^2$. Choose $d$ to make this no larger than the requested tolerance, then check the rounded endpoints. This is the principle of `crpx_length_grid_adaptive()`. For gamma means use the conservative exit rate $\nu\sqrt{1+1/a}$. Differentiating the average $E[P(tS)]$ twice introduces $S^2$ with expectation $1+1/a$ for a mean-one gamma multiplier of shape $a$. The large-time bound instead introduces $E[S]=1$. The enlarged rate covers both regimes.

![Approximation and errors for a short binary branch](../figures/interpolation.png){#fig-interpolation fig-alt="Approximation and errors for a short binary branch"}

For the probability of a change in a two-state unit-exit process, interpolation follows the curvature much more closely than nearest lookup. A grid of rounded values creates flat areas and sudden changes in the objective. A coarse interpolant has corners at the knots. Differentiating an interpolant does not give the exact likelihood gradient.

The bound concerns absolute transition probabilities. If an entry is $10^{-12}$, an absolute error of $10^{-8}$ may be disastrous for its log. For a scalar pattern likelihood $L>0$ and error $|\delta|<L$, one has $|\log(L+\delta)-\log L|\le|\delta|/(L-|\delta|)$. Summing over patterns multiplies small errors by counts. To certify that two candidate trees remain ordered, the sum of their score error bounds must be smaller than the estimated gap. A practical fallback is to rescore the close competitors under the original model. Rescoring one finalist alone cannot recover rejected alternatives.

## Optimising one edge without recomputing the tree

Keep the topology and every other edge fixed. After pruning on both sides of the edge [@felsenstein1981], let $a_h,b_h$ include all contributions on the two sides except this edge. A constant common to its trial lengths drops out of comparisons. For $F_h(t)=a_h^TP(t)b_h$,
$$
\begin{gathered}
\ell'(t)=\sum_h m_h\frac{F'_h(t)}{F_h(t)},\\
\ell''(t)=\sum_h m_h\left[\frac{F''_h(t)}{F_h(t)}-\left(\frac{F'_h(t)}{F_h(t)}\right)^2\right].
\end{gathered}
$$
The derivatives use $P'=QP$ and $P''=Q^2P$. With a sparse generator one can apply $Q$ to $P b_h$, then again to $QP b_h$. For a reversible generator diagonalised in the stationary inner product one can precompute edge-specific coefficients $c_{hj}$ such that $F_h(t)=\sum_j c_{hj}e^{-\lambda_jt}$. After preparation the cost per trial is $O(K)$ per pattern. Differentiation multiplies each term by $-\lambda_j$ or $\lambda_j^2$. Several terms may nearly cancel at short lengths. Stability and preprocessing cost should be checked against direct pruning.

With site classes $c$, first form $F_h=\sum_c w_c F_{hc}$ and the same weighted sums of derivatives. A model using rates $r_c$ introduces factors $r_c$ and $r_c^2$ when differentiating $P(r_ct)$. The first derivative of the log is an average of class log derivatives with their **posterior** probabilities for this pattern. The second adds the posterior variance of the class log derivatives to their mean log curvature. This positive term explains why a mixture can lose concavity. A prior-weighted average of class log likelihoods fails both calculations.

For equal-input models, set $u=1-e^{-\lambda t}$. The transition is $(1-u)I+u\mathbf1\pi^T$. Thus $F_h=A_h+B_hu$ with $A_h=a_h^Tb_h$ and $B_h=(a_h^T\mathbf1)(\pi^Tb_h)-A_h$. The second derivative in $u$ is
$$
-\sum_h m_h\frac{B_h^2}{(A_h+B_hu)^2}\le0.
$$
The resulting log likelihood is concave in $u$ for the Jukes–Cantor nucleotide model (JC69) and for equal-rate Mk with any number of states. Check the derivative at both bounds. If they bracket the maximum, take a Newton step when inside the bracket, otherwise bisect. For a discrete set of lengths, binary search for the derivative crossing and compare the adjacent allowed values. If all $B_h$ vanish the edge is uninformative. Keep a deterministic convention for it. Reuse the specialised formula for a large unordered alphabet when applicable. The number of states alone does not determine whether this trick works.

Kimura’s two-parameter nucleotide model (K80) has two non-trivial decay rates in general. Ordered models, empirical protein matrices, codons and directed processes also need care. The programme `discrete-branches` uses bounded golden-section search for continuous K80 and examines all allowed grid values for discrete K80. Golden-section search is dependable on a unimodal bracket. For arbitrary models, compare endpoints and coarse trial values, refine promising brackets, and verify the accepted score. The conditioning and objective determine which searches are defensible.

## Searching trees

In an unrooted binary tree with $n$ tips there are $2n-3$ biological edges and $n-3$ internal edges. Four subtrees $A,B,C,D$ meet around each internal edge. The neighbouring arrangements of $AB\mid CD$ are $AC\mid BD$ and $AD\mid BC$. Reusing four conditional likelihoods lets the application compare all three locally. A change between these arrangements is called a nearest-neighbour interchange (NNI). For comparisons with more extensive searches, see the descriptions of PhyML [@guindon2010] and IQ-TREE 2 [@minh2020].

In `discrete-branches` the comparison proceeds as follows.

1. Start each search from the same neighbour-joining topology or the supplied tree. For grid search, reserve one near-zero point. Initialise the other points on a log scale over informative starting lengths, then group square roots of starting lengths about their nearest centres for 16 iterations. Square the centres. The transformation gives greater resolution to short branches. Keep this grid fixed through the search.
2. Before a full sweep over lengths, scan all internal edges. Refit the central length for the existing and two alternative pairings, keeping the four surrounding lengths fixed. Comparing against the refitted original avoids crediting a swap for a simple branch correction. Early swaps can help when terminal length inflation would mask an incorrect split.
3. Accept the best qualifying alternative, update lengths and refresh the affected likelihood calculations. By default stop after two consecutive scans without an improving interchange, sufficiently small length progress after a failed scan, or the iteration limit. The two searches can follow different paths.
4. Compare the final **topologies**. For two unrooted binary trees on the same tips the Robinson–Foulds distance counts splits present in just one tree [@robinson1981]. Divide by two for the number of replaced splits and by $2(n-3)$ for the fraction replaced. Divide quartet disagreements by $\binom n4$. On simulations use the generating tree as the reference. On real alignments label which inferred tree is the comparator.

A five-edge optimisation around each candidate would let surrounding lengths readjust. It is more expensive and can change the selected swap. Screening cheaply, then refitting the five edges on a shortlist, is an experiment worth trying. Non-overlapping swaps can still interact through distant likelihood messages. Batch acceptance needs a full score check and a fallback. Subtree pruning and regrafting explores a larger neighbourhood. Multiple starts separate attraction to local optima from numerical errors in the objective. None of these choices follows automatically from the availability of marginal likelihood vectors.

## Measurements on fixed inputs

The archived library experiment measured repeated scores after preparation. Times are median CPU milliseconds per score on a shared AMD EPYC 9V74 host, with one worker. All three lengths were exact keys. The setup column is paid once for the table.

| Model | Tips | Characters | Ordinary | Setup | Reused |
| --- | ---: | ---: | ---: | ---: | ---: |
| HKY | 50 | 4 | 0.660 | 0.015 | 0.033 |
| HKY | 50 | 1,000 | 16.56 | 0.014 | 11.62 |
| LG | 500 | 100 | 878.97 | 0.148 | 46.93 |
| Ordered, 512 states | 50 | 1 | 88.74 | 228.44 | 37.96 |

The break-even count is the first integer $N$ for which $N(t_\mathrm{ordinary}-t_\mathrm{reuse})>t_\mathrm{setup}$. The ordered example needs about five scores. The table stores $G K^2$ doubles plus metadata and keys. With 512 states, one dense matrix occupies 2 MiB. Three matrices cost 6 MiB. The largest absolute log likelihood discrepancy in the exact-lookup measurements was $4.55\times10^{-13}$.

In a separate ranking experiment, 97 trees around a 50-tip LG starting tree yielded 4,656 distinguishable pairwise rankings. Nearest lookup lost 122, 50, 23, 6 and 10 rankings at 8, 16, 32, 64 and 128 points. Linear interpolation lost one at eight and zero in the other four runs. Different interior keys explain why increasing the number of points need not monotonically improve nearest lookup. These measurements are conditional on candidate topologies and lengths. A search can visit a very different set.

## What happened during topology optimisation?

For the ribosomal RNA operon data [@Martins2020], the searches used the first $n$ records and all 9,460 columns of the alignment. Times include reading, initialisation, search and default distance reports. Medians use five timed runs with rotating method order. The continuous solution serves as the comparator. There is no known true tree here.

| Tips | Continuous seconds | Four seconds | Eight seconds | Splits replaced, four / eight | Quartets changed, four / eight |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.038 | 0.037 | 0.043 | 0 / 0 | 0 / 0 |
| 32 | 0.136 | 0.131 | 0.145 | 0 / 0 | 0 / 0 |
| 64 | 0.598 | 0.567 | 0.545 | 3 / 2 | 183 / 957 |
| 128 | 2.091 | 2.055 | 1.782 | 25 / 16 | 133,801 / 32,492 |

![Topology search time and disagreement in the 70S experiment](../figures/search.png){#fig-search fig-alt="Topology search time and disagreement in the 70S experiment"}

The eight-length search finished sooner because it performed fewer rounds. Holding the number of rounds fixed reverses the timing order. The right panel compares internal splits and quartets with the independent continuous result on the same 128 tips.

Continuous search accepted 34 moves on 128 tips. Eight lengths led to 24. With a fixed 12-round budget every method accepted 12 moves, taking 0.954, 1.006 and 1.084 seconds respectively. This separates cost per unit of search from the stopping point. Restarting continuously after eight lengths took 2.622 seconds in total and left nine split differences versus the direct continuous search.

Of 125 internal splits, 16 changed with eight lengths, yet only 32,492 of 10,668,000 quartets disagreed. In an isolated interchange involving subtrees of sizes $a,b,c,d$, exactly $abcd$ quartets change. A rearrangement near a tip can move very few quartets. One near the centre can affect a substantial fraction of them. Effects overlap for multiple moves. Ten of the 16 disputed continuous edges were shorter than $1/9460$ in substitutions per character. This is a descriptive threshold. Branch support requires additional information.

For example, consider two interchanges on 128 tips. If the four subtrees have sizes $(1,1,1,125)$, just 125 quartets change. With sizes $(32,32,32,32)$ the count is 1,048,576. Both interchanges replace one split. The split count tells us how many internal relationships changed, while the quartet count helps locate the effect of those changes on the tips.

## Known generating trees

The second experiment used JC69, 600 sites, independently drawn log-uniform branch lengths in $[0.002,0.08]$ and random pair mergers until three subtrees remained. There were 30 independent 32-tip trees and ten 128-tip trees. Each row reports mean missing internal splits, mean quartet disagreement and the median of per-alignment median times in milliseconds.

| Search | 32 tips, out of 29 | Quartets | ms | 128 tips, out of 125 | Quartets | ms |
| ----- | ---: | ---: | ---: | ---: | ---: | ---: |
| Neighbour joining | 2.60 | 3.854% | included | 10.3 | 3.661% | included |
| Continuous | 2.10 | 3.234% | 27.7 | 6.8 | 1.455% | 388 |
| Four lengths | 2.10 | 3.073% | 26.8 | 6.7 | 1.237% | 372 |
| Eight lengths | 2.17 | 3.292% | 27.3 | 6.8 | 1.454% | 384 |
| Four then continuous | 2.07 | 3.141% | 40.1 | — | — | — |
| Eight then continuous | 2.13 | 3.244% | 43.5 | — | — | — |

On 32 tips, four lengths improved on continuous search in two cases by split count, lost in two and tied in 26. On 128 tips it improved in four, tied in four and lost in two. The simulation is informative about this search, this alignment length and this range of branch lengths. More complex generative models, near-polytomies and model misspecification are useful next cases. Compare paired differences and report the tail of the loss distribution as well as averages. Otherwise a small mean can conceal occasional severe mistakes.

One useful extension is a curve of the best continuous rescored topology against elapsed time. On known trees also plot split or quartet recovery against elapsed time. These curves let a user decide whether a coarse search is worthwhile as an early stage. With a fixed topology the true continuous maximum over an interval is at least as high as the maximum over any subset of that interval. Failure of a numerical optimiser to attain either maximum is a different issue. Topology recovery on new data cannot be settled by this inequality.

## Software and data

- In `length_grid.h`, `crpx_length_grid_distinct()`, `_linear()`, `_log()`, `_empirical()`, `_gamma()` and `_adaptive()` implement the six grid choices. The last five share the `crpx_length_grid` prefix. Exact, nearest and interpolated lookup are explicit policies. The interpolation policy rejects extrapolation.
- [Archived library measurements](https://github.com/leomrtns/curupixa/blob/c65f484/benchmarks/length-grid.tsv) and [the experimental program](https://github.com/leomrtns/curupixa-apps/tree/b2ff49b367e867a34ed3e04bc82a05bb6c6dc543/apps/discrete-branches) separate matrix reuse from optimisation. The timings and comparisons here come from those archived runs.
