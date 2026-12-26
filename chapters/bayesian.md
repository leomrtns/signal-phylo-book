# Bayesian inference and Markov chains

A and B have state 0, C and D have state 1. If this were the only character we had observed, what probability would we assign to the split $AB\mid CD$? We can do the whole calculation on paper. This gives us a way of checking a program that samples trees, including what it does when it rejects a tree.

## Conditioning on a character

Take four distinct tips in the order A, B, C, D. Restrict attention to the three resolved unrooted trees $T_1=AB\mid CD$, $T_2=AC\mid BD$ and $T_3=AD\mid BC$. Give them equal prior probability. Suppose we recorded the character regardless of its pattern, including the possibility that all four observations would be identical. We observed the particular labelled pattern $D=0011$.

On each of the five edges let the probability of ending in the other state be $p=0.1$. In the symmetric two-state continuous-time model with one expected change per unit length, $p=(1-e^{-2t})/2$. Our common length is therefore $t=-\log(0.8)/2$ expected changes per character. More than one change can occur on an edge. For now all lengths are known.

We can place the computational root at either end of the internal edge and give each root state probability $1/2$. Write $a=1-p$. On $T_1$, if the two internal states agree, one pair of tips agrees with its parent and the other pair differs. If the internal states differ, either all four tips agree with their respective parents or all four differ. Summing the four assignments as in [pruning](likelihood.md) gives
$$
\begin{aligned}
L_1 &= P(D\mid T_1) \\
    &= \tfrac12[2a\,a^2p^2+p(a^4+p^4)]\\
    &= 0.0401.
\end{aligned}
$$
On each alternative tree both pairs are mixed. Each pair contributes $ap$ whatever its parent's state. The probabilities of the internal assignments sum to one, so $L_2=L_3=(ap)^2=0.0081$.

Bayes' rule divides the joint probability of a tree and the observation by the marginal probability of the observation. Writing $u_j=P(T_j)$, we obtain
$$
P(T_j\mid D)=\frac{u_jL_j}{\sum_k u_kL_k}.
$$
The common third cancels. The posterior probabilities are $401/563$, $81/563$ and $81/563$. The first is about 0.712. Our prior assigns zero probability to an unresolved star. To ask for the posterior probability of a true polytomy we would need prior mass on that possibility. A continuous length prior on positive lengths gives no mass to an internal length of exactly zero. On a larger tree we would sum over **all** topologies containing the split. For the probability of a clade we would also need to know where the [biological root](rooting.md) lies, or average over its posterior distribution.

How much did the character change our opinion? The posterior odds for $T_1$ against $T_2$ are the prior odds multiplied by $401/81$. This multiplier is the Bayes factor for these two hypotheses. Give $T_1$ only a tenth of the prior mass and divide the remainder equally. Its posterior probability falls to $401/(401+9\times81)$, about 0.355. The same observation still increases its odds by the same factor. A tail probability under a null model would answer a different question.

## What did we hold fixed?

With unknown branch lengths and substitution parameters, collect the continuous quantities into $\theta$. Choose a proper conditional prior density $p(\theta\mid T)$ with respect to the specified coordinates. Define
$$
\begin{aligned}
m_T(D)&=\int L(D\mid T,\theta)p(\theta\mid T)\,d\theta,\\
p(D)&=\sum_T p(T)m_T(D),\\
\pi(T,\theta)&=\frac{L(D\mid T,\theta)p(\theta\mid T)p(T)}{p(D)}.
\end{aligned}
$$
The last line is a posterior density in $\theta$ and a mass in $T$. The Bayes factor now compares the two integrated likelihoods $m_T$. A narrow peak at a particularly good set of lengths can contribute very little to the integral. [Searching for the peak](tree-search.md) gives us no measure of its width. Bayesian sequence analyses can also include node ages and parameters of the process that generated the tree [@yang1997].

Try varying only the internal length $t$. Keep the four pendant lengths fixed. With an exponential prior of rate 8 per unit length we have $E[e^{-2t}]=8/10$. In our expression for $L_1$, replace the first $a$ inside the brackets by $1-p(t)$ and the coefficient of $a^4+p^4$ by $p(t)$. The result is linear in $p(t)$, whose expectation is 0.1. All three marginal likelihoods are unchanged for this one site.

Now observe the same pattern twice, independently conditional on the same length and topology. For $T_1$ the single-site probability is $l(t)=0.0081+0.32p(t)$. Since $E[e^{-4t}]=8/12$, $\operatorname{Var}(p(t))=1/150$. Hence
$$
E[l(t)^2]=0.0401^2+\frac{0.32^2}{150}.
$$
Drawing a fresh length at each site would lose the second term. This distinction about [sharing lengths](branch-lengths.md) affects both inference and prediction. Conditional on $T_1$ and one observation, the predictive probability of another 0011 at the same length is $E[l(t)^2]/E[l(t)]$, about 0.0571. We have learnt something about the internal length from the first character.

In general we can draw $(T,\theta)$ from the posterior and simulate a replicate alignment under those parameters. For a posterior predictive check, compare a statistic such as the number of constant columns in the observed and replicate alignments. Apply the same recording rule to both. If constant columns were excluded before the analysis this particular check will tell us very little.

Once we have drawn a sample from the prior, we can also introduce the likelihood gradually by [sequential Monte Carlo](sequential.md). That calculation estimates the evidence and uses the following Markov transitions to explore each intermediate distribution.

## How often should the chain stay put?

Even without branch lengths there are $(2n-5)!!$ resolved unrooted trees on $n$ distinct tips. Instead of evaluating $p(D)$, we can estimate a posterior average by a time average. A Markov chain specifies a distribution for the next state given the present one. We design its transition kernel $P$ so that an input distributed as $\pi$ also has distribution $\pi$ after a step. This is stationarity. Using a chain to calculate integrals in this way is Markov chain Monte Carlo (MCMC).

For discrete states $x,y$, one sufficient condition is detailed balance,
$$
\pi(x)P(x,y)=\pi(y)P(y,x).
$$
Sum over $x$ to see why. The right-hand side becomes $\pi(y)$ because the row out of $y$ sums to one. A chain satisfying this condition is reversible. For continuous coordinates the corresponding equality is between joint measures on pairs of states.

Propose $y$ with probability $q(y\mid x)$. Let $w$ be proportional to $\pi$ with the **same** proportionality constant at every state. The Metropolis–Hastings rule [@metropolis1953; @hastings1970] accepts with probability
$$
\alpha(x,y)=\min\left(1,\frac{w(y)q(x\mid y)}{w(x)q(y\mid x)}\right).
$$
For distinct states $P(x,y)=q(y\mid x)\alpha(x,y)$. The accepted flow times the common constant is the smaller of $w(x)q(y\mid x)$ and $w(y)q(x\mid y)$. This proves the equality in both directions. On rejection retain $x$. The diagonal of $P$ collects all remaining probability.

Pick one of the other two quartets with equal probability. A move out of $T_1$ is accepted with probability $b=81/401$. Every move from either alternative is accepted. In tree order the matrix is
$$
P=\begin{pmatrix}
1-b & b/2 & b/2\\
1/2 & 0 & 1/2\\
1/2 & 1/2 & 0
\end{pmatrix}.
$$
The flux in each direction along each edge is $81/(2\times563)$. A trace that records only changes will therefore give the three trees equal frequencies in the limit. The evidence for the first tree is carried entirely by how long we stay there.

```python
from random import Random

rng = Random(27)
w = [401, 81, 81]
x = 0
visits, arrivals = [0]*3, [0]*3
for step in range(101_000):
    y = (x + rng.choice([1, 2])) % 3
    accepted = rng.random() < min(1, w[y] / w[x])
    if accepted:
        x = y
    if step >= 1000:
        visits[x] += 1
        arrivals[x] += int(accepted)

for counts in (visits, arrivals):
    print([round(c / sum(counts), 3) for c in counts])
```

We can store a repeated state once if we retain its multiplicity. The same issue arises when we read a compressed sample of [gene trees](species.md) or [recombination breakpoints](mosaics.md).

### Updating part of the state

A topology update can hold the lengths fixed under a specified mapping of edges. A length update can then hold the topology fixed. Each update must preserve the same joint posterior. Their composition preserves it, even when the composition in a fixed order is no longer reversible. Drawing a component from its exact conditional distribution is a Gibbs update. Substitution in the acceptance ratio gives one. Using a Metropolis step for that conditional is often called Metropolis within Gibbs.

For a positive length $t$, propose $t'=t\exp(U)$ with $U$ uniform on $[-c,c]$ and $c>0$. The proposal density in units of length is $1/(2ct')$ on its support. Reversing the move gives a proposal ratio $t'/t$. If we work in log length instead, the proposal is symmetric and the transformed target contains the Jacobian $t$. Include the factor once. For either calculation compare $\log V$, for independent $V$ uniform on $(0,1)$, with the log ratio. This avoids exponentiating the likelihood of a long alignment.

## How accurate is a split frequency?

A chain that never changes topology could preserve the posterior and still be useless from a single starting tree. On a finite state space, irreducibility means we can reach every state of positive mass from every other. With aperiodicity this gives convergence in distribution to the unique stationary law. Our quartet chain can reach all three trees and has a self-transition at $T_1$. In a larger analysis, restrictive constraints on rearrangements may disconnect the space. Even a connected space can take a long time to traverse.

For $N$ stationary iterations let $I_s$ indicate the presence of a particular split, with mean $p_*$ and lag-$k$ correlation $\rho_k$. Expand the variance of the average by collecting pairs of observations at each lag,
$$
\begin{aligned}
\operatorname{Var}(\bar I)
 &=\frac{p_*(1-p_*)}{N}\tau_N,\\
\tau_N&=1+2\sum_{k=1}^{N-1}(1-k/N)\rho_k.
\end{aligned}
$$
The square root is the Monte Carlo standard error. The effective sample size for this statistic is $N/\tau_N$. The posterior variance of the indicator itself remains $p_*(1-p_*)$ however long we run.

For $T_1$, the probability of entering from either alternative is $1/2$ and that of leaving is $b$. Thus $E[I_{s+1}\mid I_s]=1/2+(1/2-b)I_s$. Iterating after subtracting the stationary mean gives $\rho_k=(1/2-b)^k$. The geometric series gives $\tau_\infty=(1+\rho_1)/(1-\rho_1)\simeq1.849$. With 10,000 stationary iterations we expect a standard error of about 0.0062 for our estimate of 0.712.

In practice compare independent runs from dispersed starting trees. Allow the initial transient to pass and freeze any tuning before collecting the sample. Compare split frequencies across runs, including incompatible splits, and count passages between groups of trees. A stable likelihood can hide disagreement about topology. To estimate the standard error, divide a long stationary trace into $B$ equal batches, each long compared with the observed dependence. Divide the sample standard deviation of the batch means by $\sqrt B$. Check the result with longer batches while retaining enough batches to estimate a variance. A split that never changes gives no evidence that we have estimated its probability accurately.

The most useful comparison of [tree proposals](proposals.md) is often the precision of the same biological estimate for a fixed computing time. A move which evaluates twenty trees needs to reduce serial dependence enough to repay its extra cost. How should we select one of the twenty?
