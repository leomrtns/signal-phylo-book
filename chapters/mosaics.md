# Where does the genealogy change?

Seven sites give a posterior probability of 0.961 that the tree changes somewhere along the alignment. At every possible boundary the probability of a change is less than one half. How can we be so confident of a change and so uncertain about where it occurred?

Recombination can give neighbouring regions of a sequence different genealogies. Consider the part of that history visible as a change of unrooted topology [@martins2008; @martins2010]. An exchange between close relatives may leave the topology unchanged. Conversely, a misspecified substitution model can favour different topologies in different regions. Even an accurately located change need not identify which sequence received genetic material.

If our only question is about the proportions of sites generated on two specified trees, we can start with a [mixture of pattern frequencies](unmixing.md#what-proportion-of-sites-came-from-each-tree). To locate a change we need to retain the order of the sites.

## A mosaic we can enumerate

Return to the [binary quartet](bayesian.md). Read the following columns from left to right, each with states in taxon order A, B, C, D.

| Site | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Pattern | 0011 | 0011 | 0011 | 0000 | 0101 | 0101 | 0101 |

Give each site its own resolved unrooted topology $T_s$ on the same four taxa. The ordered sequence of topologies is a *mosaic*. A breakpoint after site $s$ means $T_s\ne T_{s+1}$. We allow at most one such indicator per boundary. Conditional on the mosaic, sites evolve independently with probability 0.1 of ending in the other state on every edge.

In the order $AB\mid CD$, $AC\mid BD$, $AD\mid BC$, the first three sites each have likelihoods proportional to $(401,81,81)$. The last three each give $(81,401,81)$. Symmetry gives the same likelihood on all trees for the constant site. We can replace its three likelihoods by ones when comparing mosaics. This particular cancellation depends on the model of lengths and the observations.

Start with a uniform tree. Moving one site to the right, keep the topology with probability 0.8 and choose each alternative with probability 0.1. Call the transition matrix $Q$ and write $L_s(t)$ for the likelihood at site $s$. The posterior weight of one mosaic is
$$
W(t_1,\ldots,t_7)=\frac13 L_1(t_1)
\prod_{s=2}^7 Q(t_{s-1},t_s)L_s(t_s).
$$
This Markov chain along the sequence is part of our biological model. A Markov chain used to sample from its posterior would have **whole mosaics** as states.

There are just $3^7=2187$ possibilities. The following calculation uses integer weights by dropping factors common to all possibilities. It is an example constructed here to check a sampler.

```python
from itertools import product
from math import prod

# Tree indices 0, 1, 2 denote T1, T2, T3.
obs = [0, 0, 0, None, 1, 1, 1]
def weight(t):
    sites = prod(401 if x == i else 81
                 for x, i in zip(obs, t) if x is not None)
    return sites * prod(8 if a == b else 1
                        for a, b in zip(t, t[1:]))

W = {t: weight(t) for t in product(range(3), repeat=7)}
total = sum(W.values())
def mean(h):
    return sum(w*h(t) for t, w in W.items()) / total

changes = [mean(lambda t: t[i] != t[i+1]) for i in range(6)]
print(changes, sum(changes))
print(mean(lambda t: len(set(t)) > 1))
```

![Posterior probabilities from all 2,187 mosaics. Each four-digit label is a column, read in taxon order. A bar lies between the two columns it compares. The two most probable mosaics differ only in their assignment of the constant column.](../figures/mosaic.png){#fig-mosaic fig-alt="Support moves from AB against CD to AC against BD. Their probabilities coincide at the fourth site. Probabilities of change from left to right are 0.075, 0.112, 0.417, 0.417, 0.112 and 0.075."}

Under the prior the probability of at least one change was $1-0.8^6\simeq0.738$. Under the posterior it is about 0.961. Neither boundary flanking the constant site has more than 0.417 posterior probability. Site 4 alone tells us nothing about tree topology, but given the whole alignment each of the first two trees has probability about 0.461 there. The third has only 0.078.

Write $B_s=1\{T_s\ne T_{s+1}\}$ and $K=\sum_s B_s$. Summing the six marginal probabilities gives $E[K\mid D]\simeq1.206$. Counting mosaics with exactly one change gives $P(K=1\mid D)\simeq0.755$ after weighting. A threshold of one half at each boundary calls no changes at all. That decision minimises the expected number of misclassified boundaries under equal costs for false positives and false negatives. It can select a mosaic of breakpoints with very little posterior mass.

### Summing over the trees to either side

For fixed parameters and a small set of $H$ trees we can do better than enumeration. Let $\alpha_s(t)$ be the joint probability of the observations up to $s$ and tree $t$ there. Let $\beta_s(t)$ be the likelihood of observations strictly to the right given that tree. Initialise with the first prior times the first likelihood and $\beta_7(t)=1$. Conditional independence gives the recursions
$$
\begin{aligned}
\alpha_{s+1}(v)&=L_{s+1}(v)\sum_u\alpha_s(u)Q(u,v),\\
\beta_s(u)&=\sum_v Q(u,v)L_{s+1}(v)\beta_{s+1}(v).
\end{aligned}
$$
At a boundary the joint posterior mass on the neighbouring trees is proportional to
$$
\alpha_s(u)Q(u,v)L_{s+1}(v)\beta_{s+1}(v).
$$
Sum the entries with $u\ne v$ and divide by the sum of all entries. Multiplying two separate marginal tree probabilities would lose the dependence induced by $Q$. Rescale messages by a common factor at each position to avoid underflow. For $J$ segments this takes $O(JH^2)$ operations for dense transitions, $O(JH)$ storage for forward messages and $O(H)$ for a rolling backward message, apart from the transition matrix. The difficulty is the number of labelled trees. Restricting the list to a few estimated trees also restricts the uncertainty we can report.

An alternative is to sample paths one segment at a time. The [particle filter](sequential.md) uses the forward calculation to explain how an observation can guide the choice of the next tree. The backward calculation provides a check on the resulting estimates of earlier breakpoints.

## From columns to segments of DNA

The recombination model described by @martins2008 divides the alignment at a fixed set of candidate boundaries. Each segment has one tree and can contain many columns. Consecutive segments with the same tree form a block. Two neighbours can have different substitution parameters even when they form part of the same block. A breakpoint inside a segment cannot be localised by this analysis. Finer grids make more locations available and change the number of opportunities for a change. For instance, halving every interval and keeping the quartet transition matrix would reduce the prior probability of no change across an old interval from 0.8 to $0.8^2$.

For segment $s$ take the HKY nucleotide model with shared equilibrium frequencies estimated from the alignment and segment-specific transition multiplier $\kappa_s$. Let $A_s$ be the rate matrix scaled to one expected substitution per unit length. For each edge and each site independently, draw a length from an exponential distribution of mean $\mu_s$ substitutions per site. The [averaged transition](branch-lengths.md) used in [pruning](likelihood.md) is
$$
\bar P_s=\int_0^\infty e^{A_s t}\frac{e^{-t/\mu_s}}{\mu_s}\,dt
       =(I-\mu_s A_s)^{-1}.
$$
For a mode of decay rate $a$ the integral replaces $e^{-at}$ by $1/(1+\mu_s a)$. We can therefore integrate away the individual lengths while keeping their segment mean in the chain. Sharing a realised length among sites would invalidate this calculation. The segment means and the $\kappa_s$ have exponential priors, each type with its own shared mean and an exponential hyperprior [@martins2008].

### How large is the change?

Two trees may be a single subtree prune and regraft (SPR) apart, or they may disagree in several parts of the tree. Let $d_s=d(T_s,T_{s+1})$ be a non-negative integer discrepancy. The distance factor in the original model is a truncated, powered Poisson mass [@martins2008; @martins2010]. For one boundary, suppress $s$ and write
$$
\begin{aligned}
v(d)&=(\lambda^d/d!)^{1+\eta},\\
F(d)&=\frac{v(d)}{\sum_{a=0}^{M}v(a)},\quad 0\le d\le M.
\end{aligned}
$$
The factor $e^{-(1+\eta)\lambda}$ cancels. Here $\lambda>0$ is a distance parameter, $\eta\ge0$ a penalty and $M$ the upper limit in units of the chosen discrepancy. Setting $M$ below an attainable distance assigns zero probability to those neighbours, even with overwhelming sequence evidence. The adjacent mass ratio is $(\lambda/(d+1))^{1+\eta}$. Increasing $\eta$ concentrates the mass near its modes. Truncation and powering generally change the mean from $\lambda$. The model gives the boundary parameters gamma priors with shared shape and rate for each type. Variation in $\lambda$ between boundaries can produce additional dispersion. The variance of a mixture includes the variance of its conditional means.

The implementation offers several [tree discrepancies](tree-distances.md). Its greedy SPR calculation counts pruning rounds in a particular reconstruction. The count need not be the minimum number of operations, let alone the number of historical recombinations. The full Robinson–Foulds discrepancy counts splits present in just one tree. A single nearest-neighbour interchange changes two such splits in total. Transferring a numerical upper limit or prior from one discrepancy to the other changes its meaning.

### Normalising over distances or trees

There are two alternatives at distance one from a quartet and only one tree at distance zero. If we use $F(d)$ as a weight **per tree**, the total weight at distance one is $2F(1)$. More generally define
$$
\begin{aligned}
N_u(a)&=\#\{v:d(u,v)=a\},\\
C(u)&=\sum_{a=0}^M N_u(a)F(a).
\end{aligned}
$$
One possible conditional model is $Q(u,v)=F(d(u,v))/C(u)$ on the allowed pairs. For the quartet, $M=1$, $\eta=0$ and $\lambda=1/8$ give the scalar mass $F(1)=1/9$. The resulting probability of changing tree is $2/(8+2)=1/5$, precisely the transition law in our example.

If we want the distance itself to have mass $F(a)$, we could draw a distance and then draw uniformly among the trees at that distance. This gives each of them mass $F(a)/N_u(a)$. We must exclude unattainable distances and renormalise on the attainable ones. In the example each alternative would now have probability $1/18$. Even the prior probability of any change over six boundaries falls to $1-(8/9)^6\simeq0.507$.

A third specification uses a product of boundary factors as a joint weight on the whole mosaic, as in the posterior expression of @martins2008. A globally normalised joint model for trees and parameters can be defined this way. Its induced marginal distribution of the parameters need not equal their nominal hyperprior. To specify that hyperprior first and then a conditional law of mosaics one must divide the product by its sum over mosaics at those parameter values. Row normalisation is yet another choice if $C(u)$ varies with $u$. These distinctions also arise with [gene trees conditional on a species tree](species.md).

## Moving a breakpoint

Suppose a run of six segments has tree $u$. A change to tree $v$ at one internal segment introduces two boundaries, even when the proposed final state has just one. The intervening two-boundary configuration might have very low probability. We can propose changing the last three segments together.

A birth splits a run, a death replaces one run's tree with a neighbour's and a shift transfers part of a run to a neighbour. Always check the resulting neighbours. Replacing the middle tree in $(u,v,u)$ by $u$ removes two boundaries. In the fixed grid representation there is a tree coordinate at every segment both before and after the proposal. Linking equal trees in memory does not change the statistical dimension. If a split also introduced a new continuous parameter per block we would need to specify the reverse transformation, auxiliary density and Jacobian in a reversible jump construction [@green1995].

Let $H_s(u,v)$ denote the boundary factor in our chosen target. Consider replacing $u$ throughout segments $i$ to $j$ by $v$ with the substitution parameters held fixed. Write $\Delta_s=\log L_s(v)-\log L_s(u)$ and $\delta_s$ for the log ratio of the new and old boundary factors. For a uniform first tree the log Metropolis ratio is
$$
\log R=\sum_{s=i}^j\Delta_s+\sum_{s=i-1}^j\delta_s
          +\log(q_r/q_f),
$$
omitting non-existent boundaries. For a pure distance factor the internal terms vanish since both distances are zero. With row-normalised transitions even $Q(v,v)/Q(u,u)$ can differ from one.

For instance, choose a boundary uniformly among all $J-1$ possible positions. If it is inside a run, replace the suffix of that run by either other quartet with equal probability. If it separates runs, copy the left tree over the entire right run. Reject changes that would also erase a boundary at the far end of the affected run. In a paired birth and death the chosen position contributes the same factor both ways. The birth chooses between two trees and the reverse death is deterministic, so $q_r/q_f=2$ for this birth. Choosing uniformly among *existing* breakpoints for deletion would introduce their current number into the ratio.

The original scan has its own extra end correction. At a terminal block only one neighbour is available for removal, giving an additional factor two for addition and one half for removal under those scan probabilities [@martins2008]. This is distinct from the choice of topology. On larger trees even the probability of a particular neighbour can depend on several [routes to the same rearrangement](proposals.md). A correction for a move within a block does not automatically correct the initial choice of how to split it.

### An Al-Awadhi move

A new topology obtained by one SPR is close to its parent by construction. The data on the new block may favour a tree several operations away. If the first step is almost always rejected we may never evaluate that tree. The Al-Awadhi construction allows intermediate changes before committing to the split [@alawadhi2004; @martins2008]. Here is a derivation of the recombination acceptance rule [@martins2010, eq. 7] for a fixed inner temperature.

From mosaic $x$ propose a particular split $z_0$ with probability $q_b(z_0\mid x)$. Retain its position and the identity of the block. Make $m$ transitions on the split configuration, from $z_0$ to $z_m$, using a kernel $K$ reversible with respect to a positive weight $\rho$. Keep the reverse merge well defined. The reverse experiment starts at $z_m$, traverses the path backwards and merges from $z_0$ with probability $q_d(x\mid z_0)$. Include the probabilities of selecting the move and block. Here their selection can be paired throughout the path. If the reverse block is chosen at the final endpoint with a state-dependent probability, use that actual probability in the reverse proposal.

Each reverse step divided by its forward counterpart contributes $\rho(z_{l-1})/\rho(z_l)$ by detailed balance. The product telescopes, including inner rejections. With outer target $\pi$ the ratio is
$$
\begin{aligned}
R&=\frac{\pi(z_m)q_d(x\mid z_0)}{\pi(x)q_b(z_0\mid x)}
\prod_{l=1}^m\frac{K(z_l,z_{l-1})}{K(z_{l-1},z_l)}\\
&=\frac{\pi(z_m)q_d(x\mid z_0)}{\pi(x)q_b(z_0\mid x)}
\frac{\rho(z_0)}{\rho(z_m)}.
\end{aligned}
$$
Accept the entire proposal with probability $\min(1,R)$ or restore $x$. For a death perform the intermediate updates **before** the merge and use the reciprocal ratio for the paired path. A sequence of different kernels must be reversed in order. If the temperatures also vary, keep the individual factors since they need not telescope.

Take $\rho(z)=\pi(z)^h$ within the split configuration, with $0<h<1$ for a flatter inner distribution. With equal proposal factors and relative outer weights $\pi(x)=1$, $\pi(z_0)=0.01$, $\pi(z_m)=4$, $h=1/2$ gives
$$
R=4\sqrt{0.01/4}=0.2.
$$
Accepting the initial split directly would have probability 0.01. Looking only at the final score would give acceptance one. The intermediate calculation pays for the probability of retracing the path. This example conditions on reaching that endpoint. The overall efficiency also depends on how often we reach it and how much work the path costs.

We can check both directions with a single inner step and just two split states $z_0,z_1$. Their heated weights are 0.1 and 2. Set $K(z_0,z_1)=0.75$. Reversibility gives $K(z_1,z_0)=0.75\times0.1/2=0.0375$. Assign the remaining probability in each row to staying put. With unit split and merge proposal factors the accepted flow from $x$ via $z_0$ to $z_1$ is $1\times0.75\times0.2=0.15$. The reverse flow is $4\times0.0375\times1=0.15$. The path that stays at $z_0$ contributes another $0.25\times0.01$ to the birth probability, giving 0.1525 in total.

At $m=0$ we recover the ordinary split. At $h=1$ the final score cancels, leaving the **initial split ratio**, here 0.01. Automatic acceptance at that temperature requires the initial move itself to have ratio at least one. If there was no initial split and $z_0=x$ with symmetric selection, this condition holds. Keeping the initial proposal explicit clarifies the qualification needed when interpreting the discussion following equation 7 of @martins2010.

The inner chain need never reach equilibrium for this argument. Its actual path is part of the proposal. In contrast, an [exchange update](species.md) that assumes a fresh auxiliary tree from an equilibrium distribution requires that distribution in the cancellation. The two short simulations solve different problems.

### Exchanging states between temperatures

We can also run two persistent chains with invariant weights $\pi^{\beta_1}$ and $\pi^{\beta_2}$, where $\beta_1=1$ and $0<\beta_2<1$. This is Metropolis coupling or parallel tempering [@geyer1991; @martins2008]. Assume both weights are integrable in the chosen coordinates. Raising a proper density to a smaller power can make its tails non-integrable.

With a symmetric swap proposal, dividing the product of weights after the swap by that before the swap gives
$$
\log R_{\mathrm{swap}}=(\beta_1-\beta_2)
  [\log\pi(x_2)-\log\pi(x_1)].
$$
If only the likelihood is heated, substitute log likelihoods in this expression. Use the same target in the local transitions and in the swap. A state can explore other topologies while hot and later return to the cold chain. Record the state currently at inverse temperature one, following the temperature label if labels are exchanged. Temperatures varied during warm-up or simulated annealing do not supply stationary posterior draws.

In [recomb-biomc2](https://github.com/leomrtns/recomb-biomc2/blob/1858e01db5ecd37523437c442518a6f243be9051/src/update_chain_topology.c) one can follow the intermediate topology updates on opposite sides of the split and merge decisions. The inner inverse temperature is the current outer inverse temperature multiplied by the factor for the intermediate steps. The project's [method notes](https://github.com/leomrtns/recomb-biomc2/blob/1858e01db5ecd37523437c442518a6f243be9051/docs/methods.md) identify two checks still needed. The initial compound proposal uses historical neighbourhood factors, and the score used for swaps omits terms for the shared mean of $\kappa_s$ and handles the rate prior differently from the local updates. The derivations here specify how to test those calculations. They do not establish stationarity of that implementation.

## Which mosaic should we report?

For a posterior sample retain the multiplicity of every mosaic. At each boundary report both the fraction of draws with positive distance and the mean distance. In particular,
$$
E[d_s\mid D]=P(d_s>0\mid D)E[d_s\mid d_s>0,D]
$$
whenever the conditional mean is defined. An occasional large disagreement and a frequent small one can give the same mean. With the binary quartet discrepancy the mean and probability coincide.

Suppose we would tolerate moving a breakpoint a few bases. Represent a mosaic by the set $A$ of its internal cut positions in bases from the start. For a second set $B$ put $B^+=B\cup\{0,L\}$ where $L$ is the alignment length. One location loss [@martins2010, eq. 8] is
$$
\begin{aligned}
c(A,B)&=\sum_{a\in A}\min_{b\in B^+}|a-b|,\\
D(A,B)&=c(A,B)+c(B,A).
\end{aligned}
$$
On seven sites the loss between single cuts at 3 and 4 is two bases, one in each direction. Between a cut at 3 and no cuts it is three. A cut near an end costs less to omit. Several cuts may have the same nearest neighbour, so this is not a one-to-one matching.

Minimising the sample mean loss over observed breakpoint sets gives a [medoid](tree-distributions.md), the restriction used by the [mosaic summary](https://github.com/leomrtns/recomb-biomc2/blob/1858e01db5ecd37523437c442518a6f243be9051/src/summary_cluster.c#L143-L165). Optimising over all possible sets may give another answer. In the seven-site example we can compare all $2^6$ sets against the exact posterior. Here is the rest of the calculation, using the weights above.

```python
from collections import Counter

mass = Counter()
for t, w in W.items():
    cuts = tuple(i for i in range(1, 7) if t[i-1] != t[i])
    mass[cuts] += w

def cost(a, b):
    return sum(min(abs(i-j) for j in (0, *b, 7)) for i in a)

def risk(a):
    return sum(w * (cost(a, b) + cost(b, a))
               for b, w in mass.items()) / total

print(sorted((risk(a), a) for a in mass)[:2], risk(()))
```

The single cuts at 3 and at 4 tie with posterior expected loss 1.682 bases. Calling no breakpoints, our earlier choice under boundary misclassification loss, costs 3.096 bases. Both answers follow from the same distribution of trees. Report the grid and the marginal support alongside a chosen set. Here choosing either central boundary conceals an equally well supported location one site away.
