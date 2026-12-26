# Shared and independent branch lengths

Suppose two evolutionary characters had a great deal of time in which to change along a particular branch. Does learning that the first character changed make it more likely that the second one changed? The answer turns on what the length represents. The distinction survives even if we use the same gamma density, the same tree and the same mean number of substitutions in both calculations.

The distinction matters when we [predict a second observation on a quartet](bayesian.md) and when we allow different genealogies along an alignment. In the second case a neighbouring site can share a topology and a mean length while having its own realised lengths.

## A generative description before the algebra

For instance, under a [relaxed molecular clock](rooting.md) two sites evolving along the same branch experience the same elapsed time and the same lineage rate. We may nevertheless allow one site to evolve twice as fast as the other. Which of these quantities do we draw again when simulating a second site?

Index the biological edges by $e$ and the observed characters by $h$. A length in substitutions per character is an effective duration. It could be a product of elapsed time and a rate. Start with fixed edge means $\mu_e$. The following four choices induce different forms of dependence.

| Quantity drawn once | Effective length $T_{eh}$ | What a fast observation predicts |
| --- | --- | --- |
| No random multiplier | $\mu_e$ | No extra variation beyond the continuous-time chain |
| A rate $R_h$ for a character | $\mu_e R_h$ | A rapidly changing character tends to evolve rapidly elsewhere on the tree |
| One uncertain duration $T_e$ on each edge | $T_e$ | Evidence for a long edge can affect every character there |
| A multiplier $S_{eh}$ for each pair | $\mu_e S_{eh}$ | A character can evolve quickly on one edge and slowly on the next, independently |

![Patterns of shared multipliers across branches and characters](../figures/sharing.png){#fig-sharing fig-alt="Patterns of shared multipliers across branches and characters"}

Each coloured cell describes a rate multiplier before simulating substitutions. Repeated colours across a row or column represent shared random draws. The panels isolate the source of dependence by keeping the baseline duration constant.

Under the usual model with one fixed length per edge, the characters are independent conditional on those lengths. Integrating over an uncertain shared parameter generally induces dependence. The word “independent” therefore needs its conditioning statement every time. Heterotachy means the rate for the same character varies among lineages. Independent cell multipliers provide one model of it. A hidden Markov process on rate classes provides another in which rates persist along connected parts of the tree [@tuffley1998].

Consider the product $T_{eh}=\mu_eR_hS_{eh}$. Set both multiplier means to one to fix the rate scale. For a discrete set of $R_h$ values, hold one value fixed through the entire tree as in a mixture of site rates [@yang1994], integrate the independent $S_{eh}$ on each edge, prune, then average that character's likelihood across $R_h$. Averaging over $R_h$ separately on each edge would erase the dependence one aimed to introduce. This nesting rule extends to whole partitions, hidden environments or parameters shared by a subset of traits.

## Integrating in the correct order

Let $L_h(\mathbf t)$ be the conditional probability of the observed pattern, at all the tips, given a vector of lengths. With character-specific independent draws the likelihood is
$$
L_\mathrm{ind}=\prod_h\left[\int L_h(\mathbf t)\,p(\mathbf t)\,d\mathbf t\right]^{m_h}.
$$
Here $h$ may now index distinct patterns with multiplicities $m_h$. With shared draws it is
$$
L_\mathrm{shared}=\int\left[\prod_h L_h(\mathbf t)^{m_h}\right]p(\mathbf t)\,d\mathbf t.
$$
There are two distinct independence arguments. Independence across observations justifies the first formula. Independence across edges within one observation permits replacing each transition matrix by its expectation before pruning. To see this, expand the probability as a sum over ancestral assignments $z$. For one character each term is $\pi_{z_r}\prod_e P_e(T_e)_{z_u z_v}$ multiplied by the tip observation probabilities. Each factor involves a different random length. For each fixed assignment index $z$, integrate the product against the independent length priors, one factor at a time. Summing over $z$ after taking expectations gives exactly the ordinary pruning recursion with averaged transitions. If all lengths share a random scale, first condition on that scale.

The distinction matters even on a single edge. Use a symmetric binary chain with unit exit rate, known parent state 0, and two observations of 0 at the child. Put $T\sim\mathrm{Exp}(\mathrm{rate}=2)$. A match has probability $p(t)=(1+e^{-2t})/2$. Then
$$
\begin{gathered}
E[p]=3/4,\\
E[p^2]=\tfrac14(1+2/2+1/3)=7/12,\\
(E[p])^2=9/16.
\end{gathered}
$$
The difference $1/48$ is the variance of $p(T)$. For a match and a mismatch the difference changes sign because $E[p(1-p)]-E[p]E[1-p]=-\operatorname{Var}(p)$. Shared durations reward concordant evidence about the edge. For two sites with an independently sampled stationary parent at each site, observing both endpoints as zero multiplies each single-site likelihood by $1/2$. The two joint answers become $7/48$ and $9/64$. These factors explain why two otherwise similar worked examples can give different numerical answers.

## Exponential and gamma integration

For example, in a [model of recombination](mosaics.md), de Oliveira Martins and colleagues integrated independent exponential lengths for each branch and alignment position conditional on a common mean within a segment [@martins2008]. Use a row generator $Q$, satisfying $Q\mathbf1=0$. For positive mean $\mu$, exponential averaging gives
$$
\int_0^\infty \mu^{-1}e^{-t/\mu}\exp(tQ)\,dt=(I-\mu Q)^{-1}.
$$
Differentiate $\exp[t(Q-I/\mu)]$ and integrate between zero and infinity to verify the identity. The transient factor vanishes since the eigenvalues of a finite generator have non-positive real parts. The usual gamma family with shape $a>0$, scale $b=\mu/a$ and variance $\mu^2/a$ gives
$$
M_a(\mu)=E[\exp(TQ)]=(I-bQ)^{-a}.
$$
For integer shape, $T$ is a sum of $a$ independent exponential times of mean $b$. Multiplying their averaged matrices gives the formula directly. For any positive shape, the gamma Laplace transform gives $(1+b\lambda)^{-a}$ for a decay $e^{-\lambda t}$. A reversible generator can be transformed to a symmetric matrix and the transform applied separately to each eigenvalue. The expansion below avoids a diagonalisation requirement.

Shape one recovers the exponential. At fixed $\mu$, shape tending to infinity gives a fixed duration. An efficient equal-input calculation uses the stationary vector $\pi$ and a single decay rate $\lambda$.
$$
\begin{gathered}
P_{ij}(t)=\pi_j+(\mathbf1_{i=j}-\pi_j)e^{-\lambda t},\\
M_{ij}=\mathbf1_{i=j}f+\pi_j(1-f),\\
\log f=-a\log(1+\lambda\mu/a).
\end{gathered}
$$
Use `log1p` for the logarithm and `-expm1(log_f)` for $1-f$. Small exit probabilities disappear when two almost equal floating point numbers are subtracted. In the large-state case, multiplication by this matrix needs one scalar product with $\pi$ and one scaled copy of the partial vector. A dense multiplication would cost $O(K^2)$ instead of $O(K)$ for $K$ states.

![Effect of the gamma shape on a binary transition](../figures/gamma.png){#fig-gamma fig-alt="Effect of the gamma shape on a binary transition"}

For the binary example, the chance of ending in the opposite state is $(1-f)/2$. At fixed mean, more variable durations put many draws close to zero. Long durations approach saturation, so the two effects do not cancel. The right panel shows the single fixed duration that reproduces each averaged probability.

## A useful identifiability check

For an equal-input process with one non-zero decay rate the entire averaged transition equals $P(t_\mathrm{eff})$ for
$$
t_\mathrm{eff}=\frac a\lambda\log(1+\lambda\mu/a).
$$
Thus a gamma mean and shape cannot both be estimated freely from the transition of a single equal-input edge. More strongly, if every edge mean is unconstrained, a change of the shared shape can be absorbed into all the means. Optimising all lengths under this independent gamma model can reproduce the same likelihood as ordinary fixed lengths for Mk. This is a reason to ask what additional assumption makes an integrated analysis informative. A common mean, known times, a clock, limited grids and informative priors all change the problem. For a generator with several distinct decay rates, one effective time generally fails to reproduce all modes. A conventional gamma rate across sites also induces cross-edge dependence which the effective-length trick cannot reproduce.

For a fixed generator, differentiation yields
$$
\begin{gathered}
M_a'(\mu)=Q(I-\mu Q/a)^{-a-1},\\
M_a''(\mu)=\frac{a+1}{a}Q^2(I-\mu Q/a)^{-a-2}.
\end{gathered}
$$
The powers commute because each is a function of the same generator. These derivatives could replace fixed-time derivatives in a one-edge optimiser. This is a derivation for extending the method. The public derivative and continuous-history routines require an underlying process at a fixed time. Table models store integrated probabilities and do not expose these derivatives.

## Computing the integral for a directed chain

Choose $\nu\ge\max_i(-Q_{ii})$, with $\nu>0$, and put $B=I+Q/\nu$. Conditional on a duration $t$, the number of uniformisation steps is Poisson with mean $\nu t$ [@jensen1953]. Integrate the Poisson probability of $j$ steps over the gamma density. Collecting powers of $t$ leaves a gamma integral with shape $a+j$. The result is
$$
\begin{gathered}
M_a=\sum_{j=0}^\infty w_j B^j,\\
w_0=(1+b\nu)^{-a},\\
\frac{w_{j+1}}{w_j}=\frac{(a+j)b\nu}{(j+1)(1+b\nu)}.
\end{gathered}
$$
The negative binomial probabilities $w_j$ arise from mixing a Poisson count over a gamma distribution of its mean [@johnson2005]. The formula remains valid for directed transitions and absorbing states. With an exact stochastic $B$, omitted probability bounds absolute entrywise truncation error. Round-off is a separate contribution. Large mean step counts can make $w_0$ underflow. Curupixá reduces the shape at fixed scale and squares the resulting matrices to recover the original shape. For large scales, write $R_b=(I-bQ)^{-1}$. Since $2I-R_b=(I-2bQ)R_b$, we have $R_{2b}^a=(2I-R_b)^{-a}R_b^a$. The first factor has the same expansion with stochastic step matrix $R_b$ and unit scale product. Scaling reduces the number of terms at the price of dense matrix multiplications.

## The root can change the model

On an unrooted tree a binary storage root often cuts one biological edge into halves. Fixed lengths obey $P(t_1)P(t_2)=P(t_1+t_2)$ for a common generator. Under independent exponential durations with means $\mu_1,\mu_2$, a scalar mode becomes
$$
\frac{1}{(1+\lambda\mu_1)(1+\lambda\mu_2)}
$$
instead of $1/[1+\lambda(\mu_1+\mu_2)]$. Even multiplying the two gamma matrices can change the variance. To preserve one gamma law while dividing an edge into independent pieces, keep the same scale and divide its shape in proportion to the means. Equivalently, apply the integrated transition once and the identity on the unused half. The latter is the convention for collapsing a binary storage root in the table interface. Reversibility with the same stationary root distribution is also needed for arbitrary root placement. The semigroup law by itself concerns subdivision, not reversal of time.

## Exact one-edge integration and posterior simulation

Cut one edge. Let $a_h$ and $b_h$ be the conditional vectors summarising the observations on either side. Include root frequencies once in the appropriate vector. For candidate $g$ with prior probability $q_g$ compute $\ell_{hg}=\log(a_h^TP_g b_h)+c_h$, where $c_h$ restores any numerical scale. Write $\operatorname{LSE}(x)=\log\sum_i e^{x_i}$.

- For independent draws return $\sum_h m_h\operatorname{LSE}_g(\log q_g+\ell_{hg})$.
- For a single shared candidate return $\operatorname{LSE}_g(\log q_g+\sum_h m_h\ell_{hg})$.
- For a conditional posterior subtract the corresponding log normaliser from each log numerator. Sample independent repetitions separately if the model gives them separate lengths.

With independent lengths, conditioning on observed tips can nevertheless correlate the posterior lengths on adjacent edges. To draw a joint configuration for one character, first sample the ancestral states by the ordinary downward draw under the integrated matrices. Given parent and child states $i,j$, draw the duration category with weights $q_g(P_g)_{ij}$. This avoids independently sampling marginal posterior lengths that may correspond to incompatible ancestral histories.

When one continuous edge is shared and all others are fixed, numerical quadrature of its one-dimensional conditional likelihood can be straightforward. With $E$ shared edges and $G$ grid points each, direct summation has $G^E$ assignments. Optimising branch lengths, integrating around a mode by a Laplace approximation, drawing joint lengths by Markov chain Monte Carlo, and integrating independent sitewise lengths address different estimands. A Laplace expansion needs a well-behaved interior mode and a curvature matrix. Near-zero branches and several local modes warrant particular caution.

## Two branches in series

Consider two successive edges of mean length $0.25$ in the symmetric binary process with unit exit rate. With independent exponential durations the probability of a final match is $(1+1/1.5^2)/2=13/18$. A single exponential duration of mean $0.5$ gives $(1+1/2)/2=3/4$, while a fixed duration of $0.5$ gives $(1+e^{-1})/2$. The first answer also follows from a single gamma duration of shape two and mean $0.5$. The total mean alone cannot distinguish the three assumptions.

The same distinction explains why [adding a tip with no observations](sequential.md) can change the evidence. Suppressing that tip joins two lengths. Their sum need not have the length distribution we assigned to the original edge.

## Software and data

- `crpx_ctmc_transition_gamma()` in Core and `crpx_substitution_model_transition_gamma()` in General phylogenetics calculate averaged transitions. Zero mean gives the mathematical identity in these two raw transition functions. The common-law model constructor uses the positive grid floor at zero.
- `crpx_substitution_model_gamma()` specifies a common distribution, with independent draws. `crpx_substitution_model_gamma_grid()` uses edge-specific mean lookups. `crpx_substitution_model_length_mixture()` averages over a discrete law.
- `crpx_likelihood_directions_new()` and `crpx_likelihood_evaluate_branch_grid()` expose the edge calculation. A pattern index of `SIZE_MAX` selects the all-character shared candidate on that one edge. All-edge shared integration is a separate research problem.
