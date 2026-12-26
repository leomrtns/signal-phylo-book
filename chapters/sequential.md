# Sequential Monte Carlo on trees

We have a posterior sample of trees for A and B. We add C to the alignment, but somebody has replaced **every** observation on C by a question mark. Should the evidence for the alignment change? With the same substitution process and the same mean branch length it can increase by a factor of $11/6$.

The question arises when we use sequential Monte Carlo (SMC) to add taxa. We also use SMC to introduce the sequence likelihood gradually on a fixed set of taxa. In either case we need to specify the distribution we start from, the one we want next and how we propose to get there. Only the second calculation lets us keep exactly the same tree at the next stage.

## A population of trees

Return to the [character 0011](bayesian.md). For the three resolved unrooted quartets $AB\mid CD$, $AC\mid BD$ and $AD\mid BC$, our likelihoods were $401/10000$, $81/10000$ and $81/10000$. We shall represent the uniform prior by one copy of each tree. Deliberately covering the three trees gives an exact calculation against which to check a simulation.

A particle is one possible state $x$. Its normalised importance weight $W$ gives its share of the current approximation. With $N$ particles, our estimate of the expectation of any integrable function $h$ is
$$
\widehat\pi(h)=\sum_{i=1}^N W_i h(x_i),\qquad \sum_i W_i=1.
$$
For split support take $h$ equal to one on every tree containing that split and zero elsewhere. Retain the weights when [summarising trees](tree-distributions.md). A weight belongs to a particle, which might include lengths, substitution parameters and population size. Two particles with identical topologies can have different weights.

Write $\gamma_t$ for the unnormalised density at stage $t$, $Z_t$ for its integral and $\pi_t=\gamma_t/Z_t$. Integration includes summation over discrete states. For likelihood annealing [@delmoral2006; @wang2020asmc] set
$$
\gamma_t(x)=p(x)L(x)^{\beta_t},
\qquad 0=\beta_0<\cdots<\beta_T=1.
$$
Here $p$ is the normalised joint prior and $L$ the probability of the observed alignment conditional on $x$. Hence $Z_0=1$ and $Z_T$ is the marginal likelihood. We assume positive likelihoods on the prior support for the temperature calculations below. At zero power the target is the prior.

### One normalisation gives two estimates

If $\pi_t$ puts no mass outside the support of $\pi_{t-1}$, a change of measure gives
$$
\begin{aligned}
G_t(x)&=\gamma_t(x)/\gamma_{t-1}(x),\\
Z_t/Z_{t-1}&=E_{\pi_{t-1}}[G_t(X)],\\
\pi_t(h)&=\frac{E_{\pi_{t-1}}[G_t(X)h(X)]}
                   {E_{\pi_{t-1}}[G_t(X)]}.
\end{aligned}
$$
On the annealing path $G_t=L^{\beta_t-\beta_{t-1}}$. Compute the following quantities on the **old** particles, before moving or copying them,
$$
\begin{aligned}
c_t&=\sum_i W_{t-1}^i G_t(x_{t-1}^i),\\
\widetilde W_t^i&=W_{t-1}^iG_t(x_{t-1}^i)/c_t,\\
\widehat Z_t&=\widehat Z_{t-1}c_t.
\end{aligned}
$$
The same denominator which turns weights into probabilities estimates the ratio of two normalising constants. Multiplying every likelihood by the same constant would leave split probabilities unchanged but multiply the final evidence by that constant.

For the quartet take powers $0,1/2,1$. Keep all three trees and skip moves. With $s=\sqrt{401}$ the first increment is $(s+18)/300\simeq0.12675$ and the new weights are $(s,9,9)/(s+18)$. The second increment is $563/[100(s+18)]\simeq0.14806$. Multiplication gives $563/30000$, the average likelihood under the original prior. If we had reset the weights to thirds at the halfway point, we would have squared the first increment and underestimated the evidence.

For long alignments, write $\ell_i=\log L(x_i)$ and subtract a common maximum before exponentiating. This implementation also returns the conditional effective sample size used below. Its inputs have non-negative normalised weights and finite log likelihoods.

```python
from math import exp, log

def reweight(w, ell, delta):
    keep = [i for i, a in enumerate(w) if a > 0]
    shift = max(ell[i] for i in keep)
    u = [exp(delta*(x-shift)) if a else 0
         for a, x in zip(w, ell)]
    c = sum(a*b for a, b in zip(w, u))
    w_new = [a*b/c for a, b in zip(w, u)]
    ess = 1 / sum(a*a for a in w_new)
    cess = len(w)*c*c / sum(a*b*b for a, b in zip(w, u))
    return w_new, delta*shift + log(c), ess, cess

w, log_z = [1/3]*3, 0
ell = [log(a/10000) for a in (401, 81, 81)]
for delta in (0.5, 0.5):
    w, log_c, ess, cess = reweight(w, ell, delta)
    log_z += log_c
    print(w[0], ess, cess)
print(exp(log_z))
```

### Which decision does each effective sample size inform?

The weight effective sample size (ESS) after the increment and the conditional ESS (CESS) of the increment are [@zhou2016]
$$
\begin{aligned}
\mathrm{ESS}&=\frac{(\sum_i W_i G_i)^2}{\sum_i W_i^2 G_i^2},\\
\mathrm{CESS}&=N\frac{(\sum_i W_i G_i)^2}{\sum_i W_i G_i^2}.
\end{aligned}
$$
Here $W_i$ are the weights **before** the increment and $G_i=G_t(x_i)$. With equal starting weights both diagnostics give 2.568 at the halfway point. For the second step, ESS falls to 1.822 while CESS is 2.636. The extra power is quite tolerable even though the accumulated weights have become unequal.

Use CESS to choose the next power and ESS to decide whether to resample. To see why bisection works for CESS, let $A(d)=\log\sum_i W_i e^{d\ell_i}$. Then $A''(d)$ is the variance of $\ell$ under the tilted weights. It is non-negative, so
$$
\frac{d}{dd}\log\mathrm{CESS}(d)=2[A'(d)-A'(2d)]\le0
$$
for $d\ge0$. At zero increment CESS is $N$ even for very uneven old weights. First try the whole remaining increment. If it would give less than the stipulated fraction of $N$, find the largest smaller increment meeting the criterion. ESS itself may *increase* if a new observation favours particles with small weights.

For a small increment, expanding $2A(d)-A(2d)$ about zero gives
$$
-\log[\mathrm{CESS}(d)/N]=d^2\operatorname{Var}_W(\ell)+O(d^3).
$$
Thus to first order we should halve the power increment if the weighted standard deviation of the log likelihood doubles. This calculation explains the spacing of powers while the population represents the target. A population confined to one narrow mode can give almost constant scores and recommend a large step precisely when another mode has been missed.

A true zero likelihood needs special treatment. If the surviving particles have total old weight $a$, CESS jumps from $N$ at zero to a right limit of $Na$. A threshold above that limit is unattainable for any positive increment. Distinguish a structural zero from underflow in [pruning](likelihood.md). A population with no support for the next target cannot be repaired by normalising its weights.

### What does resampling preserve?

Draw offspring counts $C_i$ with $\sum_i C_i=N$ and conditional means $E[C_i]=N\widetilde W_t^i$. Copy particle $i$ that many times and give each offspring weight $1/N$. The conditional mean of the new average of $h$ is exactly $\sum_i\widetilde W_t^i h(x_i)$. Individual realisations can lose a topology altogether.

Multinomial resampling draws $N$ independent parent indices. Systematic resampling takes one $U$ uniform on $[0,1)$ and places points $(j+U)/N$, $j=0,\ldots,N-1$, on the cumulative weight intervals [@douc2005]. Each point is uniform within its own stratum. Summing the overlap lengths with a parent's interval gives the required mean count. The counts are dependent and their joint distribution can depend on the order of the particles.

For our final quartet weights and $U=0.4$, the points are about 0.133, 0.467 and 0.800. The parents are 1, 1 and 2. Weight ESS jumps to three. We have two surviving parents, two represented splits and no copy of the third tree.

A *rejuvenation* move applies a Markov kernel $K_t$ satisfying $\pi_t K_t=\pi_t$. Use separate random draws for the copies. One copy of tree 1 can stay and the other move to tree 3. The descendants then represent three topologies but still have just two ancestors. If resampling was skipped, carry each particle's updated weight along with it. Invariance preserves an input distributed as $\pi_t$. It gives no guarantee that one transition will remove the error of the realised population.

## What is random in the evidence estimate?

Consider independent prior draws, fixed powers and fixed invariant kernels. Let $\widehat\Gamma_t(h)=\widehat Z_t\widehat\pi_t(h)$ denote an unnormalised estimate after the moves. Conditional on the previous population and its accumulated evidence, the expected value after reweighting, optional unbiased resampling and moving is
$$
E[\widehat\Gamma_t(h)\mid\mathcal F_{t-1}]
=\widehat\Gamma_{t-1}(G_t K_t h),
$$
where $K_t h(x)$ is the mean of $h$ after moving from $x$. The factor $c_t$ cancels the denominator of the updated weights. Either decision about resampling gives the same conditional expectation when the same move follows. This permits deciding from the observed weights whether to resample.

Induct from the prior. Integrating $G_t K_t h$ against $\gamma_{t-1}$ gives the integral of $K_t h$ against $\gamma_t$, hence of $h$ against $\gamma_t$ by invariance. Taking $h=1$ proves unbiasedness of $\widehat Z_T$ under these conditions. Neither its logarithm nor a ratio of two estimates inherits the result. In particular $E[\log\widehat Z_T]\le\log Z_T$.

### An adaptive schedule with only two particles

What changes when we estimate the next power from these same particles? The function on the right of the conditional identity now depends on the population. Unbiasedness for each *fixed* test function no longer completes the induction. Adaptive samplers have their own convergence theory [@beskos2016]. The following small counterexample makes the finite-population distinction explicit.

Give two states equal prior mass and likelihoods $1/4$ and 1. Draw two independent particles. Jump straight to power one if CESS is at least $0.9N$, otherwise take the largest increment meeting that threshold. Equal draws always go straight to one. For a mixed pair the full step gives CESS $25/17$ and the half step gives $9/5$. We therefore stop halfway for a mixed pair. After each step resample and, to make mixing perfect, replace each descendant by an independent exact draw at the new power. The remaining half step meets the same threshold for every possible new pair.

With a mixed pair the first estimated ratio is $3/4$. The exact halfway distribution has masses $1/3,2/3$, so the expected second ratio is $5/6$. Their product is $5/8$, exactly the evidence. In fact this particular choice of decision has produced **no bias**. Whenever the initial empirical proportions equal the prior, the expected product with a perfect refresh is correct.

Change just the prior to $(3/4,1/4)$ and keep the same rule. The true evidence is now $7/16$. The mixed pair still stops halfway and gives a first ratio of $3/4$, but the true halfway normaliser is $5/8$. The expected second ratio is $(7/16)/(5/8)=7/10$. Averaging over initial counts gives
$$
E[\widehat Z]=\frac9{16}\frac14+
\frac6{16}\frac34\frac7{10}+\frac1{16}
=\frac25.
$$
The difference from $7/16$ survives perfect rejuvenation. For a comparison requiring fixed design, estimate powers and proposal tuning in an independent pilot and freeze them for fresh runs. Report variation **between independent populations**. The number of equally weighted descendants is a poor estimate of precision.

## Which trees are being sampled?

In a non-clock analysis let $x=(T,\mathbf b,\theta,\lambda)$, with topology $T$, actual edge lengths $\mathbf b$ in expected substitutions per site, substitution parameters $\theta$ and branch-prior rate $\lambda$. One model implemented in [phyloSMC](https://github.com/leomrtns/phyloSMC/tree/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc) gives labelled binary topologies equal prior mass and independent exponential lengths conditional on $\lambda$. An unrooted tree on $n\ge3$ distinct tips has $2n-3$ actual edges. A zero edge used to store a computational root carries no density. A rooted binary tree has $2n-2$ actual edges excluding any stem. Multifurcations have zero prior mass in both models.

For $E$ actual edges the length density is $\lambda^E\exp(-\lambda\sum_e b_e)$. Updating $\lambda$ changes **every** factor. Under the default joint analysis $\log\lambda$ is normal with mean $\log 10$ and variance one in these units. Thus $E[b_e]=e^{1/2}/10\simeq0.165$, compared with 0.1 for $\lambda$ fixed at ten. Two distinct edges have marginal covariance $\operatorname{Var}(1/\lambda)$. Integrating over this common scale already couples the lengths.

For DNA the choice among JC69, F81, HKY and GTR changes the dimension of $\theta$. For example, joint HKY inference can move the four equilibrium frequencies on their simplex and the positive transition multiplier. The symmetric Dirichlet prior on frequencies is uniform by default. GTR has an additional simplex of six relative exchangeabilities. Normalising the generator to one stationary mean substitution per unit length fixes a scale that would otherwise be confounded with $\mathbf b$.

With a [clock](rooting.md), $b_e=r_e(t_{\mathrm{parent}}-t_{\mathrm{child}})$. Put the density on ordered ages and stochastic rates. The [tree prior](proposals.md) may be a coalescent or a conditioned branching process. A strict clock has one rate. In a relaxed clock a change of parent can change a conditional rate density even if all numerical rates are retained. All tips in this implementation are contemporary, with age zero. Evaluating the likelihood at the implied substitution lengths needs no extra Jacobian when the prior was specified in ages and rates. The likelihood alone is raised to $\beta$ in each of these models.

The [annealing loop](https://github.com/leomrtns/phyloSMC/blob/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc/src/phylosmc.c#L44-L92) defaults to 256 particles, a CESS target of $0.8N$, systematic resampling below $0.5N$ and eight [Metropolis moves](rejuvenation.md) per positive-weight particle at every stage. It records the log increment before resampling. The final ESS can therefore be $N$ even after severe loss of ancestors. The stored ancestor labels refer to the original population. Reconstructing parentage over just the last few stages would require retaining additional indices.

## Adding taxa changes the state space

Adding more independent columns on the same taxa at fixed $x$ simply multiplies the likelihood by the contribution of the new columns. Adding an entire row introduces a new tip. Remove that labelled tip and suppress its resulting degree-two vertex to recover the smaller unrooted tree. For positive lengths this also recovers the original length and the position at which it was split. The reverse construction is what allows us to compare densities of different dimensions.

Write $\gamma_n$ for the full prior times likelihood with $n$ tips. Suppose we draw attachment variables $u$ with mass or density $q(u\mid x)$ and set $x'=F(x,u)$. If the map is one-to-one onto the required support, the weight multiplier is
$$
G(x,u)=\frac{\gamma_{n+1}(x')}{\gamma_n(x)q(u\mid x)}
        \left|\det D F(x,u)\right|.
$$
Take the Jacobian only in continuous coordinates, conditional on the discrete choices. To verify the expression, multiply by $\gamma_n(x)q(u\mid x)$ and integrate, changing variables to $x'$. If several histories yield the same state, one must either sum the proposal densities or assign a normalised reverse distribution to histories.

### Splitting an edge

Choose an actual edge of length $l>0$ uniformly among the $2n-3$ possibilities. Draw $f$ uniformly on $(0,1)$ and a pendant length $y$ from the exponential prior of rate $\lambda$. Replace $l$ by $a=fl$ and $b=(1-f)l$. For the map from $(l,f)$ to $(a,b)$,
$$
\left|\det\begin{pmatrix}f&l\\1-f&-l\end{pmatrix}\right|=l.
$$
Equivalently, along a given edge the density of $a$ is $1/l$. Use one convention only. The ratio of the three new length densities to the old one is $\lambda^2 e^{-\lambda y}$. The pendant proposal cancels one factor of $\lambda$ and the exponential. Under a uniform unrooted topology prior the ratio of topology masses is $1/(2n-3)$, cancelling the edge choice. Hence
$$
G=\lambda l\frac{L_{n+1}(x')}{L_n(x)}.
$$
Use each particle's own $\lambda$. A longer edge covers a larger interval of possible attachment positions. If instead we choose the edge with probability $l/\sum_e b_e$, the length factor becomes $\lambda\sum_e b_e/(2n-3)$, common to all edge choices on that particle. A guided method can use sequence information to choose among edges [@fourment2018]. Include the actual choice probabilities, retaining support for all admissible placements.

For a movable biological root there are $2n-1$ positions, including one above the root. At that position propose the two new lengths independently from their priors. Both densities cancel and the length factor is one. No original edge was split.

### Trying several insertions per parent

Suppose one particular old tree has two plausible places to put the new tip. Could we try both before deciding? For a calculation that extends the single-insertion rule, draw $k$ attachment variables independently from $q$ for the same parent $x$, obtaining complete enlarged states $y_j$ with multipliers $G_j$. Select index $J$ with probabilities $s_j$ positive whenever $G_j>0$. Return the selected state and multiply the parent's weight by $G_J/(k s_J)$. Conditional on the trials,
$$
E\left[\frac{G_J h(y_J)}{k s_J}\right]
=\frac1k\sum_{j=1}^k G_j h(y_j).
$$
Averaging over the lists recovers the single-proposal integral. With $s_j$ proportional to $G_j$, the multiplier is the **mean** of the $k$ weights. With cheap proxy probabilities we may evaluate just the selected full likelihood, retaining the selection correction. If all exact weights vanish, the parent contributes zero.

For two realised trial draws with multipliers 1 and 9, exact selection returns the second with probability 0.9 and passes weight 5 to the population whichever trial wins. Passing the selected multiplier instead would give conditional mean $0.1+8.1=8.2$. This is propagation between two spaces. A [multiple-try Metropolis move](proposals.md) later on holds the enlarged target fixed and requires a reverse experiment. The two selection corrections answer different questions.

### Conditioning on an outgroup

Suppose instead that the two labelled groups at the root are fixed, of sizes $a,b>0$, and the new tip must join the first group. Write $R(a)=(2a-3)!!$ with $R(1)=1$. The conditional topology mass changes from $1/[R(a)R(b)]$ to $1/[R(a+1)R(b)]$, a ratio of $1/(2a-1)$. There are $2a-1$ admissible edges including the one leading into the group. Drawing uniformly among **all** rooted positions gives a factor $(2n-1)/(2a-1)$ on admissible insertions and zero elsewhere.

Take $a=2,b=3$. Only three of nine positions work, each carrying a topology correction of three. With four independent attempts the probability that all fail is $(2/3)^4$. Restricting the draw to those three edges avoids this failure and makes the topology correction one. The [implemented online proposal](https://github.com/leomrtns/phyloSMC/blob/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc/src/phylosmc.c#L97-L189) draws from all positions and evaluates the conditional prior. Both groups must already be represented. If the split was chosen by midpoint rooting a neighbour-joining tree built from the entire alignment, the early stages already use information from later taxa through that choice.

The online implementation appends one distinct taxon at a time with the same original sites and tip likelihoods, even if the compressed patterns change. It supports non-clock models. A dated insertion would also need a valid attachment age, a rate proposal, any affected conditional densities and the corresponding change of variables.

### The question mark

For a completely missing tip the partial likelihood vector is all ones. Its contribution along its pendant edge is one and $P(a)P(b)=P(l)$ in a homogeneous process. The likelihood ratio on an ordinary split is therefore one. Why does the remaining $\lambda l$ matter?

Take the symmetric binary model of the opening quartet with unit exit rate. For two tips in states 0 and 1 separated by distance $l$ the likelihood is $(1-e^{-2l})/4$. Write $r=E[e^{-2l}]=\lambda/(\lambda+2)$ for a single exponential edge. For the two-tip unrooted tree and its three-tip extension,
$$
Z_2=\frac{1-r}{4},\qquad
Z_3=\frac{1-r^2}{4}.
$$
After integrating out the missing tip we join **two** independent exponential edges. Their sum has a gamma density $\lambda^2 l e^{-\lambda l}$. Dividing by the original exponential density gives precisely $\lambda l$. At $\lambda=10$ the evidence changes from $1/24$ to $11/144$, a ratio of $11/6$. Equivalently $E[\lambda l\mid 01]=11/6$ in the original two-tip posterior.

With a movable biological root the old path already spans two edges. The observed tips form a cherry with probability $1/3$ in the enlarged rooted tree. Otherwise their path has three edges. The new evidence is $[1-(r^2+2r^3)/3]/4$. These [small-tree checks](https://github.com/leomrtns/phyloSMC/blob/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc/tests/test_smc.c#L81-L100) can detect a missing length factor even when all sampled topologies look plausible.

The ratio greater than one cannot be the probability of a particular new observation. The larger prior does not reduce to the smaller one on deleting C. The evidence increment compares two different models for the old observations. With a consistent prior under deletion and no new information, the ratio would be one.

### Checking the calculation with DNA

We can repeat the missing-tip experiment in the DNA program. Use one site with A observed as adenine, B as cytosine and C unknown. Under JC69 scaled to one expected substitution per site, the probability of that ordered pair at total distance $l$ is $(1-e^{-4l/3})/16$. With $\lambda=10$ each exponential edge contributes $10/(10+4/3)=15/17$ to the expected decay factor. For three unrooted tips the exact evidence is therefore
$$
Z=\frac{1-(15/17)^2}{16}=\frac4{289}\simeq0.013841.
$$
There is only one unrooted topology for three tips. Any difference in accuracy here arises without having to search tree space.

The table compares 128 runs per setting, with seeds 1 to 128, 512 particles, one worker and fixed JC69 and branch-prior parameters. Direct annealing starts with all three tips. Online inference anneals the first two and inserts the third. The number of moves applies at each stage. We exponentiate each reported log evidence before computing the sample mean and standard deviation. The last column counts distinct initial ancestors at the end, averaged over runs.

| Route | Moves | Mean evidence | Standard deviation | Ancestors |
|---|---:|---:|---:|---:|
| Direct | 0 | 0.013837 | 0.000353 | 512.0 |
| Online | 0 | 0.013846 | 0.001192 | 222.0 |
| Online | 2 | 0.013845 | 0.001138 | 232.8 |

All 256 online runs finished with a reported ESS of 512. Their evidence estimates varied considerably more than in the direct calculation. The online importance factor upweights long edges, which already favour the observed mismatch. A move after the final insertion cannot undo the variance of its recorded increment. Earlier moves can affect it. The small difference between the two online rows does not establish a benefit from the extra moves.

The [measurements](https://github.com/leomrtns/signal-phylo-book/blob/main/examples/missing-tip.tsv) and [reproduction script](https://github.com/leomrtns/signal-phylo-book/blob/main/tools/smc_missing.py) use [phyloSMC d0db0a1](https://github.com/leomrtns/phyloSMC/tree/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc) with [Curupixá db1f98e](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd). The routes reuse seed numbers. This comparison fixes population size, with different amounts of work and no claim about elapsed time.

## A different sequence along the genome

In the [mosaic example](mosaics.md), time can index successive segments. Here we extend a latent path, rather than inserting a tip. If the last tree is $u$, propose $v$ with mass $q_s(v\mid u,D_s)$ after observing the next segment $D_s$. For transition matrix $Q$ and segment likelihood $L_s$ the importance multiplier is
$$
G_s=\frac{Q(u,v)L_s(v)}{q_s(v\mid u,D_s)}.
$$
Proposing from $Q$ leaves $L_s(v)$. Proposing proportionally to $Q(u,v)L_s(v)$ leaves $\sum_v Q(u,v)L_s(v)$, independent of the proposed child given the parent. The latter still varies **between parents**. If we also bias the choice of parent by this predictive sum, its selection probability must enter the correction. On three trees we can do the sums exactly and compare the particle estimates with the forward recursion.

Filtering asks about the current tree given observations so far. Smoothing asks about an earlier tree given later observations too. A move of the last tree alone never repairs lost earlier histories. To update the interior tree $T_s$ given its two neighbours, sample $v$ with mass proportional to $Q(T_{s-1},v)L_s(v)Q(v,T_{s+1})$. Omitting the right transition would ignore evidence from the rest of the path. The same distinction between propagation and a move at a fixed target will determine how we [choose among several proposals](rejuvenation.md).
