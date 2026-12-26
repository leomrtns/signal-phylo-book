# Rejuvenating a sample of trees

Two copies of the same tree have survived resampling. We can afford to evaluate three new trees for each copy. Shall we try three successive interchanges, or look at two alternatives, choose one and spend the third evaluation on the reverse proposal? What if we could rank the alternatives after looking at only two columns of the alignment?

We shall compare the answers on all 15 unrooted binary trees with five tips. We can calculate the variance of an evidence estimate for a finite population without simulating a single run. This lets us separate the effect of the move from a lucky choice of starting trees.

## Which distribution should the move preserve?

In an [annealed SMC sampler](sequential.md) at power $\beta$, a particle has just been weighted for $\gamma_\beta(x)=p(x)L(x)^\beta$. A proposal from $q(y\mid x)$ has [Metropolis–Hastings ratio](bayesian.md)
$$
\begin{aligned}
\log r(x,y)&=\beta[\ell(y)-\ell(x)]\\
&\quad+\log\frac{p(y)}{p(x)}+\log\frac{q(x\mid y)}{q(y\mid x)},
\end{aligned}
$$
where $\ell=\log L$. Consider symmetric proposals. If the new topology is eight times less probable under the prior but has sixteen times the likelihood, its acceptance ratio at power one is two. At power one half the acceptance probability is only $4/8$. Applying the final posterior kernel at every intermediate stage would invalidate the weight calculation. For online taxon addition, the insertion has already been weighted for the enlarged posterior, so use power one.

The [phyloSMC implementation](https://github.com/leomrtns/phyloSMC/blob/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc/src/moves.c#L67-L198) chooses a fresh draw from the full prior with probability 0.05 by default. Both the topology and the other random coordinates must come from this prior for its density to cancel. At $\beta=0$ all such proposals are accepted. Later, a whole new set of lengths can fit so poorly that this move contributes very little. The remaining proposals modify part of a copy of the particle.

For a local nearest-neighbour interchange (NNI), the code samples an eligible internal child and one of two alternatives. The number of eligible choices is fixed in each supported class of resolved trees. A computational root or fixed outgroup restricts eligibility. This convention differs from choosing a cut followed by a target as in the [seven-tip calculation](proposals.md). Recompute the proposal ratio if the mechanism changes. With a clock, keep track of which nodes retain ages and rates. A rearrangement placing a parent below a child in time is rejected.

The continuous coordinates need moves too. Multiplying a positive length by $e^\epsilon$ for symmetric uniform $\epsilon$ contributes $+\epsilon$ to the log proposal ratio. For a pair of frequencies $(a,b)$ the update $(a+\epsilon s,b-\epsilon s)$, $s=a+b$, preserves their sum. Reject proposals outside the simplex. The same $s$ applies in both directions, giving a symmetric density along that line. Conditioning the draw to be legal from the outset would require checking the two truncation constants.

If the expensive dependence is between ages and rates, changing one at a time can produce slow exploration even with good topology moves. On a differentiable block we can alternate topology updates with Hamiltonian Monte Carlo [@buchholz2021]. For unconstrained coordinates $z$ include the transformation Jacobian in $\gamma_\beta(z)$. Draw momentum $p_m$ from a centred normal with covariance $M$ and integrate using the Hamiltonian
$$
H(z,p_m)=-\log\gamma_\beta(z)+\tfrac12p_m^\top M^{-1}p_m.
$$
A reversible volume-preserving numerical proposal with momentum reversal uses acceptance $\min(1,e^{-\Delta H})$. The gradient of the log likelihood enters multiplied by $\beta$. A step size appropriate near the prior can become unstable when the likelihood concentrates. There is no derivative with respect to a discrete NNI choice.

### Several rate vectors on one ellipse

There is a useful continuous example of sharing auxiliary information among candidates. Fix the topology, ages and clock hyperparameters. In an independent lognormal clock with mean rate $\bar r$ and log standard deviation $\sigma>0$, write
$$
r_e=\bar r\exp(\sigma z_e-\sigma^2/2).
$$
Under the prior the $z_e$ are independent standard normals. The subtraction makes $E[r_e]=\bar r$. In these coordinates the target for this block is the Gaussian prior multiplied by $L(z)^\beta$. For an autocorrelated lognormal clock one can instead use the standardised Gaussian innovations, reconstructing rates from the root downwards as in the [clock calculation](rooting.md).

Elliptical slice sampling rotates the latent vector with a fresh Gaussian vector [@murray2010slice]. Recent [multiproposal elliptical slice code](https://github.com/guillerminasenn/mess/blob/95aabf70e38421830ea19ab4d413b00be0826da4/src/mess/algorithms/mess.py#L68-L174) tests batches of angles and shrinks an interval. Here is a simpler fixed-batch construction for comparison. It allows the current point to win and makes no further attempts.

Draw an independent standard normal vector $v$ and a height $u$ uniform between zero and $L(z)^\beta$. Include angle zero and draw $k$ additional independent angles uniformly on the full circle. For each angle $\phi$ set
$$
\begin{aligned}
z_\phi&=z\cos\phi+v\sin\phi,\\
v_\phi&=v\cos\phi-z\sin\phi.
\end{aligned}
$$
Choose uniformly among slots satisfying $L(z_\phi)^\beta\ge u$. Zero is always eligible. Keep $z_\phi$ and discard the auxiliary variables.

Why can we do this with correlated candidates? Introducing the height cancels the current likelihood factor, leaving the product of the two Gaussian densities restricted by the height. Rotation preserves this product and has unit Jacobian. On selecting a non-zero slot, rotate both vectors, negate the selected angle and subtract the selected angle from every other non-zero slot modulo $2\pi$. This pairs the old and new origins, preserves the uniform angle measure and leaves the number of eligible slots unchanged. Repeating the transformation for the same slot gives the original experiment. With a very narrow slice the batch often contains no eligible alternative. That is one reason to consider shrinking the angular interval.

### Does freezing a proposal suffice?

For any fixed proposal tuning, a correctly constructed kernel may preserve the target. Choosing the tuning *from the points being moved* needs another argument. Consider a uniform target on two states and two invariant kernels, the identity and the deterministic flip. Choose identity if the current state is 0 and flip if it is 1. Freeze the choice and apply the selected kernel once. The output is always 0.

This extreme example explains why fitting a covariance, a classifier or an independence proposal from the same cloud cannot be justified solely by checking the kernel at each fixed setting. Population adaptation is useful [@fearnhead2013], but its asymptotic justification depends on how the estimates evolve [@beskos2016]. For a controlled comparison we can fix the tuning using separate pilot runs. With a fitted independence density $q$, a mixture $(1-\epsilon)q+\epsilon p$ with the prior $p$ and $0<\epsilon<1$ retains coverage. Use the mixture density in both directions for an unlabelled mixture proposal.

## Screening one tree or ranking several

Let $\widetilde L$ be the likelihood on a **fixed** subset of sites. In this example we leave the subset likelihood unscaled and use $\widetilde\gamma_\beta=p\widetilde L^\beta$. Denote the Hastings ratio with that target by $\widetilde r$. Both targets must permit the moves of interest. If we select a new random subset for each proposal, we need to specify its law in the reverse experiment too. An independent choice of a common subset for the entire paired move gives a mixture of valid kernels.

### Delayed acceptance

Propose one candidate. Pass the first screen with probability $\min(1,\widetilde r)$. Only then evaluate the exact ratio and accept with probability $\min(1,r/\widetilde r)$ using a second independent uniform draw [@christen2005; @bon2021]. To see why the product works, note that $\min(1,z)/\min(1,1/z)=z$. The ratio of the two directional acceptance probabilities is therefore $\widetilde r(r/\widetilde r)=r$.

For $r=2$ and $\widetilde r=1/4$ only a quarter of attempts pass the screen. All those that pass are accepted. On reversal all attempts pass and only one eighth are accepted. The ratio is still two. We have saved three quarters of the exact calculations in the forward direction at the cost of rejecting many favourable moves. For a fixed proposal the two-stage acceptance cannot exceed $\min(1,r)$.

The [DAphyloSMC project](https://github.com/wentYu/DAphyloSMC/tree/30647518edaa54eeb9fca04f8e23bc2c5c3535cd) uses a pilot and a random forest based on tree and branch features to screen phylogenetic proposals [@yu2026da]. For a general directional screen with pass probability $a(x,y)>0$, the second acceptance probability required by the simple two-stage construction is
$$
\min\left(1,r(x,y)\frac{a(y,x)}{a(x,y)}\right).
$$
A predicted change need not be antisymmetric. This formula states a condition to check for an independently randomised screen. Other constructions, including auxiliary state carried across iterations, require their own reversal argument.

### A generalised multiple-try move

With $k$ trials, use the [generalised multiple-try Metropolis (GMTM) update](proposals.md) at the current power. Propose $k$ neighbours, choose a slot using a cheap positive score, retain the current tree in the paired reference slot and draw $k-1$ reference neighbours from the chosen tree. For forward and reverse slot probabilities $s_f,s_r$ the log acceptance ratio is
$$
\log R=\log r+\log s_r-\log s_f.
$$
With the square-root score $\sqrt{\widetilde r}$ this is $\log r-\log\widetilde r+\log S_f-\log S_r$, where $S_f,S_r$ are the two sums of scores. With a cached current likelihood we need only one new full likelihood if scoring is cheap. Exact locally balanced scores usually require all $2k-1$ fresh evaluations. Recompute the current log **target** when the power changes. Cached values of the prior and untempered log likelihood remain useful.

The research question here is how well the *proxy* selects trials. The [SFU implementation of adaptive multiple tries in annealed SMC](https://github.com/SFU-Stat-ML/ASMC-MTM_for_SEIR/blob/23b948edd38f68b871dc4714fc962a443eb17956/CAM-and-ASMC-AMTM/ASMC_AMTM/mtmmove.jl) uses the powered log likelihood, log prior and reverse proposal density for the trial weights. It evaluates both sets and compares their sums. This gives a direct example of multiple tries within SMC. It does not measure the benefit of scoring trees on a subset of columns. The [species tree exchange move](species.md) saves another kind of work by delaying the auxiliary simulation until after selection.

## An exact comparison on five taxa

Label the tips A to E. A resolved unrooted tree has two cherries and one remaining tip. There are five choices of that tip and three ways to pair the other four. Two trees are NNI neighbours if they share exactly one cherry. For example, retaining DE in the tree with cherries AB and DE gives alternatives AC and DE, or BC and DE. Retaining AB gives another two. Propose each of the four neighbours with probability $1/4$ and put uniform prior mass on the 15 trees.

As in the [quartet calculation](bayesian.md), take the stationary symmetric binary process with probability 0.1 of ending in the other state on each actual edge. Fix all seven lengths. Write AB for the character with zeros on A and B and ones on the other three tips. In order, the eight independent observations are AB, DE, AB, AC, CE, AB, DE and BD. We have kept every site. The labels describe the observations and do not impose cherries.

For one column let $P$ be the two-state transition matrix and let $i,j,k$ be the states at the three internal vertices in path order. On the tree with cherries AB and DE and remaining tip C, define $F_{AB}(i)=P_{i,x_A}P_{i,x_B}$ and likewise for DE. The likelihood is
$$
\frac12\sum_{i,j,k} F_{AB}(i)P_{ij}P_{j,x_C}P_{jk}F_{DE}(k).
$$
For the AB character this gives 0.03285 on that tree. On the tree with cherries AC and DE it gives 0.00693. With cherries AC and BD it gives 0.00405. Multiply the eight factors on each tree and average over the 15 trees to obtain $Z\simeq6.43472\times10^{-16}$. Summing the normalised masses of the three trees with cherry AB gives 0.953533.

Compare two proxies. The first uses one AB and one DE column. The second uses AC and CE. The rest of the calculation is identical. With two tries we can compute the entire transition matrix by summing over the selected neighbour $y$, the other forward neighbour $u$ and the extra reference neighbour $v$. Define $s_f$ on $(y,u)$ and $s_r$ on $(x,v)$. For $y$ a neighbour of $x$,
$$
K(x,y)=\frac{2}{4^3}\sum_{u\sim x}\sum_{v\sim y}
 s_f\min(1,r\,s_r/s_f).
$$
There are two possible selected slots, including when the forward candidates coincide. Fill the diagonal with the remaining probability. Check $\gamma_\beta(x)K(x,y)=\gamma_\beta(y)K(y,x)$ for every pair and at every power.

Here is a deliberate error. Use the first proxy and accept solely by the ratio of the proxy score sums. Start with the **exact** posterior at power one. After just one transition the probability of cherry AB falls from 0.953533 to 0.835434. With the second proxy it falls to 0.518772. The omitted factor $r/\widetilde r$ changes the distribution being sampled. With the correction both kernels preserve 0.953533.

### From one transition to a population

At stationarity the probability of leaving the current tree is $1-\sum_x\pi(x)K(x,x)$. To see what this tells us about SMC, take 32 independent prior particles, powers $0,1/4,1/2,3/4,1$ and **multinomial resampling at every step**. Apply one move to each offspring at the new power. This design lets us compute the exact second moment. The default systematic resampling in phyloSMC would give different dependence among the offspring.

Let $U_t$ be the column vector of empirical proportions after moving, multiplied by $\widehat Z_t$. Define $M_t=E[U_tU_t^\top]$ and let $\mathbf1$ be the vector of ones. With $K_t$ a row transition matrix put
$$
\begin{aligned}
A_t&=\operatorname{diag}(G_t)K_t,\\
B_t&=A_t^\top M_{t-1}A_t.
\end{aligned}
$$
Conditional on the previous population the mean vector is $m=A_t^\top U_{t-1}$. The new evidence is $\mathbf1^\top m$. Each of the $N$ offspring independently falls in a cell with probabilities $m/(\mathbf1^\top m)$. In the product of the sample proportions, $N(N-1)$ ordered pairs involve different offspring and $N$ use the very same one. Multiplying by the square of the evidence and averaging therefore gives
$$
M_t=(1-1/N)B_t+\frac1N\operatorname{diag}(B_t\mathbf1).
$$
Initialise by the same formula with $B_0=pp^\top$ for the prior probability vector $p$. The sum of all entries of $M_T$ is $E[\widehat Z_T^2]$. Subtract $Z^2$, take the square root and divide by $Z$ for the relative standard deviation. The following Python fragment implements the recursion. Each element of `steps` contains the vector of incremental factors and the new row kernel.

```python
import numpy as np

def second_moment(prior, steps, n):
    def sampled(B):
        return (1-1/n)*B + np.diag(B.sum(axis=1))/n

    M = sampled(np.outer(prior, prior))
    for G, K in steps:
        A = G[:, None] * K
        M = sampled(A.T @ M @ A)
    return M
```

The [complete calculation](https://github.com/leomrtns/signal-phylo-book/blob/main/tools/smc_quintet.py) enumerates the trees, site likelihoods and transition probabilities. For $H$ trees, dense second moments require $O(H^2)$ storage and $O(H^3)$ work per stage. This is a small test problem for comparing algorithms.

![Two measures of a tree move. The left panel uses the exact posterior at power one. The right gives the standard deviation of the evidence estimate divided by its mean over complete SMC runs, calculated by the second moment recursion. Lines join the two choices of proxy.](../figures/smc-quintet.png){#fig-smc-quintet fig-alt="One ordinary Metropolis move changes trees with probability 0.129 and gives relative evidence error 0.368. Two proxy-ranked tries give 0.182 and 0.347 with AB and DE, or 0.121 and 0.370 with AC and CE. Two exact tries give 0.206 and 0.329."}

With no moves the relative standard deviation is 0.570. With one ordinary Metropolis step per stage it is 0.368. Two exact tries reduce it to 0.329. But **three successive ordinary steps**, also budgeting three fresh likelihoods, give 0.280. The two-try proxy move with AB and DE gives 0.347 for one full evaluation plus the proxy work. Changing only the two columns raises this to 0.370. At stationarity for power one, the probability of passing the first delayed-acceptance screen is $\sum_x\pi(x)\sum_y q(y\mid x)\min(1,\widetilde r(x,y))$. It is 0.294 for AB and DE, versus 0.764 for AC and CE. The first screen saves many final-stage likelihood evaluations while retaining almost the same evidence precision as ordinary Metropolis over the complete run.

For split support let $f$ indicate AB and $h=f-\pi_T(f)\mathbf1$. Then $h^\top M_T h/Z^2$ is the mean squared error of the *centred unnormalised* estimate divided by $Z^2$. This is useful for comparing the precision of pooled runs. A single run divides by its random $\widehat Z_T$, so this quantity is not its exact mean squared error for posterior support. The last move can alter a split estimate but cannot change an evidence increment already recorded.

In a real comparison record exact evaluations, proxy work, reuse of partial likelihoods and elapsed time. Repeated patterns may already have been compressed. Two sites out of eight need not cost one quarter of a likelihood. Candidate evaluations within one list can run concurrently, while successive steps depend on their predecessors. With many particles the available processors may already be occupied. Compare independent populations at equal cost, including the alternative of increasing $N$. Track incompatible splits and the number of surviving initial ancestors as well as the evidence.

## Which intermediate states can we keep?

After running a chain for several steps, we often retain only its endpoint. Waste-free SMC [@dau2022] resamples $M$ starts and keeps $P$ successive states per start, including the starting state. Thus $N=MP$ entries require $M(P-1)$ transitions. Each transition targets the distribution for which the starts were resampled. For GMTM the retained sequence consists of the selected and accepted states with repeats on rejection. Trial trees that were never chain states follow a different distribution.

For a stationary chain and statistic with variance $\sigma^2$ and autocorrelations $\rho_j$, the variance of its length-$P$ average is
$$
\frac{\sigma^2}{P}\left[1+2\sum_{j=1}^{P-1}(1-j/P)\rho_j\right].
$$
Dividing this by $M$ would assume independent stationary starts. In SMC the starts can share ancestors and carry error from earlier stages. A large array of stored states can still descend from very few trees. The [implementation in particles](https://github.com/nchopin/particles/blob/3388c4bd30ab9acc5a27c970089230f93610b627/particles/smc_samplers.py#L673-L688) illustrates the distinction between retaining a chain and retaining a proposal list.

### Moving without invariance

Can we keep points from a process that fails to preserve the target? Introduce a forward kernel $M(x,dy)$ and a normalised backward kernel $B(y,dx)$. In a common density notation the old proposal and a joint target with the desired new marginal give the ratio [@delmoral2006]
$$
G(x,y)=\frac{\gamma_t(y)B(y,x)}
                 {\gamma_{t-1}(x)M(x,y)}.
$$
The numerator must be supported by the denominator. Integrating the numerator over $x$ removes $B$. If $M$ leaves $\pi_t$ invariant, take its time reversal at $\pi_t$ for $B$. Cancelling then gives the ordinary increment evaluated at $x$. For a reversible invariant kernel the reverse transition is $M$ itself.

For an example motivated by always moving to a selected candidate, fix a stage and augment a tree $x$ by a list $C$ drawn from $q(C\mid x)$. Let $\xi(u)=\gamma_t(x)q(C\mid x)$ for $u=(x,C)$. Suppose the actual transition $M$ on these augmented states satisfies detailed balance with respect to $\xi(u)S(u)$ for a positive, finite score sum $S$. Its equilibrium then favours states with large sums. In a stationary run under that law we could reweight averages by $1/S$. This alone would not justify a single transition from an input weighted for $\xi$.

For that single step, take the same target $\xi$ before and after and use $B=M$. The required extra factor is
$$
\frac{\xi(v)M(v,u)}{\xi(u)M(u,v)}=\frac{S(u)}{S(v)}.
$$
We can verify the assumption for a concrete multiple-try importance tempering construction. At $u=(x,C)$ select slot $j$ with probability $w(y;x)/S(u)$ for $y=C_j$, where $S(u)=\sum_i w(C_i;x)$. **Always** go to $y$ and form its new list by placing $x$ at $j$ and drawing the other entries independently from $q(\cdot\mid y)$. Use the exact locally balanced weights from the [proposal chapter](proposals.md). In the forward flux the factor $S(u)$ cancels the selection denominator. The unselected draws in both lists give the same product on reversal. What remains is precisely
$$
\gamma_t(x)q(y\mid x)w(y;x)=
\gamma_t(y)q(x\mid y)w(x;y).
$$
This proves balance on the augmented space under mutual support. A candidate can reappear, so pair the fluxes by slot. With a dependent list we would need the correct conditional law of the other entries given the distinguished slot.

For an extreme check take a two-state target $(1/4,3/4)$, a proposal that always flips and one trial with the square-root score. The sums are $\sqrt3$ and $1/\sqrt3$. The uncorrected flip leaves a uniform law invariant. Starting from the target and flipping once puts mass $1/4$ at the second state. Its multiplier is three, and the opposite move carries multiplier $1/3$, restoring the two masses in expectation. The chain itself is periodic. This is a check on a single weighted transition, independent of any convergence claim.

Draw a fresh list from its conditional law when augmenting a correctly weighted tree. Keep the new weight when discarding the list. In several successive steps at one target, retaining the entire list allows the ratios to telescope. Drawing a fresh list after each step requires accumulating the individual ratios. The possible saving in rejected moves must be weighed against the new variation in particle weights.

### Moving the particles before reweighting

An invertible differentiable map $y=F(x)$ between continuous coordinates of equal dimension gives another option,
$$
G(x)=\frac{\gamma_t(F(x))|\det DF(x)|}{\gamma_{t-1}(x)}.
$$
If a new target halves the scale of a positive length while preserving the shape of its distribution, $F(x)=x/2$ can remove the entire mismatch. Omitting the Jacobian would double the estimated evidence increment. Annealed flow transport learns such maps along a sequence of distributions [@arbel2021]. CRAFT revisits the sequence to update the maps across passes [@matthews2022]. A map conditional on a fixed tree can improve length proposals without discovering another topology.

For an integrator trajectory on position and momentum space, let $F_j$ be its map to step $j$, starting from $z\sim\mu_{t-1}$, with $\mu$ denoting normalised augmented densities. Choose fixed non-negative coefficients $\omega_j$ summing to one. Assume each map is invertible and the seed law covers the inverse image of the new support. A change of variables gives
$$
\begin{gathered}
v_j(z)=\frac{\mu_t(F_j(z))|\det DF_j(z)|}{\mu_{t-1}(z)},\\
E\left[\sum_j\omega_j v_j(z)h(F_j(z))\right]=E_{\mu_t}[h].
\end{gathered}
$$
Thus one may pool correlated points with their **own** factors. With unnormalised densities the identity includes the ratio of normalisers. A common volume-preserving integrator has unit determinants. The [integrator snippets implementation](https://github.com/MauroCE/IntegratorSnippets/blob/f09646c68b6fdb18982170ad8e5396c970567bcd/integrator_snippets/distributions.py#L271-L290) evaluates the previous density at the seed and the new density along the trajectory [@andrieuSnippets]. A mixture of inverse images need not be carried to the desired law by any one arbitrarily chosen forward map. The pairing of each point with its weight matters.

### When the likelihood is itself estimated

A [sequence of local trees](mosaics.md) with unknown transition parameters $\theta$ suggests a nested calculation. Sequential Monte Carlo squared ($\mathrm{SMC}^2$) uses a population of parameter particles. Each particle for $\theta$ can carry an inner filter for the hidden trees [@chopin2013]. Write $m_\theta(u)$ for the law of the filter randomness and $\widehat L_s(\theta,u)\ge0$ for a likelihood estimate unbiased for the observations through segment $s$. The joint density proportional to
$$
p(\theta)m_\theta(u)\widehat L_s(\theta,u)
$$
has the desired parameter marginal by integration over $u$. A particle marginal Metropolis–Hastings move [@andrieu2010] proposes $\theta'$ and fresh filter randomness under $m_{\theta'}$. The two simulation laws cancel. The acceptance ratio uses the new likelihood estimate and the **stored** current estimate. On rejection retain the current pair. Regenerating its estimate at every attempt changes this chain.

This argument targets the full likelihood for the current data prefix. In an annealed calculation $E[\widehat L^\beta]$ generally differs from $L^\beta$ for $0<\beta<1$. One may deliberately anneal on the enlarged space, but its intermediate parameter marginals then follow a different path. Before reusing a move, specify what a particle contains and which law the move preserves.
