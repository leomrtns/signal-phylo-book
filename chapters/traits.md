# Continuous traits and comparative methods

If two species inherited much of their history from the same ancestors, how much independent information do they contribute to a regression? To see where the dependence enters, we can follow a measurement along each of the two paths from the root.

## Continuous traits and independent contrasts

A real-valued measurement often warrants a continuous model. Under Brownian motion a child reached from ancestral value $x$ along branch $t$ has distribution $N(x,\sigma^2t)$. Independent increments on different edges give the tip covariance
$$
\operatorname{Cov}(Y_i,Y_j)=\sigma^2 C_{ij}.
$$
Here $C_{ij}$ is the length shared by the paths from the root to tips $i,j$. The stem above the root is excluded. Modelling shared ancestry through $C$ avoids treating closely related measurements as if they were independent replicates. A fixed root mean $\theta$ gives $Y\sim N(\theta\mathbf{1},\sigma^2C)$. The maximum likelihood estimates are
$$
\hat\theta=\frac{\mathbf{1}^\top C^{-1}Y}{\mathbf{1}^\top C^{-1}\mathbf{1}},
\qquad
\hat\sigma^2_{\mathrm{ML}}=\frac{(Y-\hat\theta\mathbf{1})^\top C^{-1}(Y-\hat\theta\mathbf{1})}{n}.
$$
The denominator $n$ corresponds to maximum likelihood. Estimating an intercept uses a degree of freedom, so the corresponding restricted estimate in the full-rank case divides the residual sum of squares by $n-1$.

There is a way to avoid the dense covariance matrix. Suppose two child summaries at their parent have means $x,y$ and variance factors $a,b$, with actual variances $a\sigma^2,b\sigma^2$. Completing the square in their Gaussian densities as functions of the ancestral value $z$ gives
$$
\begin{gathered}
\frac{(x-z)^2}{a}+\frac{(y-z)^2}{b}\\
=\frac{(x-y)^2}{a+b}+
\frac{\left[z-(bx+ay)/(a+b)\right]^2}{ab/(a+b)}.
\end{gathered}
$$
The first term is the square of the standardised contrast between the two descendants [@felsenstein1985]. The second passes a new mean and variance up the tree. Add the next edge length to the variance factor before the next combination. The Gaussian normalising factors also separate into a contrast density and the new ancestral density. With $x=2,y=8,a=1,b=3$, the estimate is 3.5 with factor 0.75, and the contrast is $-3$. The shorter branch has more weight. Reversing the children changes the contrast sign consistently for every trait. A regression of independent contrasts uses a zero intercept, since differencing already removes a common mean.

`crpx_brownian_fit` uses Gaussian pruning on a rooted tree, permits multifurcations and optionally reconstructs ancestral distributions. It requires complete finite observations and positive non-stem lengths. For ancestral marginals it integrates over the root value with a flat prior, conditioning on the fitted diffusion variance. A second pass conditions each child on its parent and the child subtree. With child summary $(m,v)$, parent value $p$ and incoming length $t$, this gives mean $(tm+vp)/(t+v)$ and variance factor $tv/(t+v)$. Uncertainty in $p$ adds its variance multiplied by $(v/(v+t))^2$. This distinguishes uncertainty about an ancestor from the estimated rate of diffusion along a branch.

`crpx_pic_calculate` exposes phylogenetically independent contrasts for a rooted bifurcating tree. `crpx_brownian_multivariate` uses a supplied positive definite diffusion covariance $\Sigma$ for several traits. Every edge then contributes covariance $t\Sigma$. The same scalar variance factors and weighted mean formula apply to complete observations. A contrast vector $d$ contributes the quadratic form $d^\top\Sigma^{-1}d/(a+b)$. Factor $\Sigma$ once and use triangular solves. Correlation changes the uncertainty and likelihood even though these complete-data mean recursions use the same scalar weights for every trait. Missing components or edge-specific diffusion matrices would generally require richer messages.

## Predicting a pair of missing measurements

Return to the [four measurements](signals.md) on `((A:1,B:1)U:1,(C:1,D:1)V:1)R;`. Suppose we have managed to measure only A and B, obtaining 2 and 4. We know where C and D attach. How much information do we have about their difference?

Use the biological root R, lengths in units of time and one Brownian trait without drift or measurement error. Assume that the absence of a measurement tells us nothing further about its value given the observations and tree. Let $O$ index the observed tips and $M$ the missing ones. Integrating each unobserved descendant density over all its possible values gives one. Our marginal likelihood uses just $C_{OO}$. Here the two blocks and the covariance between them are
$$
C_{OO}=C_{MM}=\begin{pmatrix}2&1\\1&2\end{pmatrix},
\qquad C_{MO}=0.
$$
Each pair shares one unit of history. Across the pairs the paths share only a point. Moving the root to U after pruning C and D would make $C_{OO}$ the identity. It would leave the A–B contrast unchanged while changing the distribution of their average.

The mean estimate is 3. The residual vector $(-1,1)$ is an eigenvector of $C_{OO}$ with eigenvalue one. Thus the residual sum of squares in the inverse covariance metric is 2. The ML estimate of $\sigma^2$ is $2/2=1$, in squared trait units per unit time. We have just one contrast, so treating this rate as precisely known is a substantial assumption.

### Is the root fixed at three?

For the moment fix the diffusion variance at one. If we *knew* the root were 3, observing A and B could tell us nothing more about C and D. Each would have mean 3 and variance 2. If instead we inferred the root from A and B, the average of their measurements has variance
$$
1+\frac{1+1}{4}=\frac32.
$$
The increment from R to U contributes once in full. Averaging the two measurements reduces only the independent contributions after U. With a flat prior on the root, its conditional distribution is $N(3,3/2)$. Both predictions inherit the *same* uncertainty about R. The predictive covariance is therefore
$$
\begin{pmatrix}2&1\\1&2\end{pmatrix}
+\frac32\begin{pmatrix}1&1\\1&1\end{pmatrix}
=\begin{pmatrix}3.5&2.5\\2.5&3.5\end{pmatrix}.
$$
The difference C minus D still has variance $3.5+3.5-2(2.5)=2$. The common contributions from R and from the path to V disappear. Their average has variance 3, twice what we obtained with a known root. Drawing C and D independently from their two correct marginal distributions would give their difference variance 7. We would be simulating the ancestral uncertainty twice.

For any missing set put $B=C_{MO}C_{OO}^{-1}$, $a=\mathbf1_O^\top C_{OO}^{-1}\mathbf1_O$ and $h=\mathbf1_M-B\mathbf1_O$, where each vector of ones has the indicated number of tips. With root value $\theta$ the conditional mean is $By_O+h\theta$ and the covariance is $\sigma^2(C_{MM}-BC_{OM})$. Completing the square in the observed likelihood gives root variance $\sigma^2/a$ under the flat prior. The law of total variance now gives
$$
\begin{gathered}
E[Y_M\mid y_O]=By_O+h\hat\theta,\\
\operatorname{Var}(Y_M\mid y_O)
=\sigma^2\left(C_{MM}-BC_{OM}+\frac{hh^\top}{a}\right).
\end{gathered}
$$
Only one uncertain scalar was integrated out, so the extra covariance has rank at most one. This also gives a way to simulate jointly. Draw the root once, condition the observed part of the tree downwards, then simulate each entirely unobserved subtree forwards from its sampled attachment value. This avoids forming the full covariance, which alone would cost quadratic space in the number of missing tips.

[Obuina's Brownian calculation](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/src/continuous.c) retains the original root, fits to the observed descendants and returns *marginal* variances at the original nodes [@obuina]. For our example the variances at U, R, V and C are respectively $0.5,1.5,2.5,3.5$. Propagating the last two requires only adding one per edge. The reported uncertainties condition on the estimated diffusion variance. Inserting both predicted threes into the data and refitting gives the same residual sum of squares but now divides by four. We have apparently halved the rate without having made a single further measurement.

In a regression the comparable operation is to restrict the design and covariance to the same complete cases. This is what Obuina does when predictors are missing. A prediction of the response does not supply a missing predictor. If the largest values were the ones most likely to be unmeasurable, the missingness event itself could contribute a likelihood term, for example the probability of exceeding an instrument limit.

### Why can we agree on the ancestors but disagree on the rate?

Now suppose we observe every tip. When calculating the tip likelihood we integrate out the internal states below the root. What happens if we maximise over them instead? For each edge $e$ let $\Delta_e$ denote the difference between its endpoint values and $t_e$ its positive length. Apart from terms independent of the states and rate, the joint log density for $m$ edges conditional on the root is
$$
-\frac m2\log\sigma^2
-\frac{1}{2\sigma^2}\sum_e\frac{\Delta_e^2}{t_e}.
$$
Minimising the weighted sum over ancestral states, including the root, gives the same quadratic minimum $S$ as the tip calculation. We can see why at each bifurcation in the completed square above. Integrating the square in the ancestral value or setting it to zero leaves exactly the same contrast term. The normalising factors differ. Maximising the joint density gives $S/m$, whereas maximising the marginal density of the $n$ tips gives $S/n$. A rooted bifurcating tree without unary vertices has $m=2n-2$. Inserting a degree-two vertex along an edge would even change the first estimate while preserving every tip distance.

In the archived [six-tip example](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/validation/evidence/anc-ml-synthetic.objective-values.tsv), $S\simeq3.33714$. Obuina's `morley-bm` calculation reports $0.333714$ for ten edges and $0.556190$ for six tips. The ratio $6/10$ explains the difference. The [input tree and measurements](https://github.com/leomrtns/obuina/tree/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/validation/evidence) have prefix `anc-ml-synthetic`. The joint and marginal log densities concern spaces of different dimensions. Compare evolutionary models on the same observed tips using the marginal likelihood.

## Stationary attraction

For an Ornstein–Uhlenbeck process with attraction $\alpha>0$ towards $\theta$,
$$
dX_t=-\alpha(X_t-\theta)\,dt+\sigma\,dW_t .
$$
The conditional mean after time $t$ is $\theta+e^{-\alpha t}(X_0-\theta)$, and conditional variance is $\sigma^2(1-e^{-2\alpha t})/(2\alpha)$. At stationarity the variance is $\sigma^2/(2\alpha)$. For two tips whose paths from their common ancestor have lengths $a,b$, the two conditional mean deviations decay by factors $e^{-\alpha a}, e^{-\alpha b}$. Multiplying by the stationary ancestral variance gives
$$
\operatorname{Cov}(Y_i,Y_j)=\frac{\sigma^2}{2\alpha}e^{-\alpha d(i,j)} .
$$
Under stationarity this covariance depends only on the distance between the two tips [@hansen1996]. Moving the root therefore leaves the covariance unchanged. With a known fixed root state there would be a different covariance. Taking $\alpha$ towards zero at stationarity makes the common variance diverge. It is the conditional increment variance that tends to $\sigma^2t$ in this limit.

## Can the tips tell us when the variance was largest?

Restore the measurements $2,4,8,10$ on the four-tip tree. Suppose that at the root the trait had value 6 and that the expected value remains 6. We shall construct three processes giving exactly the same joint distribution for the four observations. One predicts a mean of 4 at U, the ancestor of A and B. Another predicts a mean below 1. How could observing both of U's descendants fail to distinguish those processes?

### A changing rate on a branch

In comparative models one can let an Ornstein–Uhlenbeck process approach an optimum, possibly changing that optimum between lineages [@hansen1997; @butler2004]. Here keep a common optimum $\theta$ and allow the *variance* of the random changes per unit time to decline. Measure time $s$ forwards from the biological root. Write the diffusion variance at that point as $\sigma_0^2 e^{-\rho s}$. With $\alpha,\rho\geq 0$ in inverse time units,
$$
dX_s=-\alpha(X_s-\theta)\,ds
       +\sigma_0 e^{-\rho s/2}\,dW_s .
$$
This is the model called Early High Disparity in [Obuina's comparison of processes](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/docs/methods.md#early-high-disparity) [@obuina]. A large $\rho$ limits the introduction of *new* differences at late times. A large $\alpha$ erodes differences accumulated earlier. The root is fixed throughout this example. A random root would contribute additional covariance.

Consider a branch starting at time $s$ and lasting $t$. Multiplying $X_s-\theta$ by the integrating factor $e^{\alpha s}$ cancels the drift term. Integrating and returning to the original units gives the conditional mean $\theta+e^{-\alpha t}(X_s-\theta)$. A random increment $z$ time units along the branch has its effect reduced by $e^{-\alpha(t-z)}$ by the end. Square this factor when adding independent variances. The innovation variance is
$$
\begin{aligned}
q(s,t)&=\sigma_0^2 e^{-\rho s}
\int_0^t e^{-\rho z-2\alpha(t-z)}\,dz\\
&=\sigma_0^2 e^{-\rho s-2\alpha t}G_\delta(t),
\end{aligned}
$$
where $\delta=2\alpha-\rho$ and
$$
G_\delta(t)=
\begin{cases}
(e^{\delta t}-1)/\delta & \delta\ne0,\\
t & \delta=0.
\end{cases}
$$
With $\rho=0$ we recover the constant-diffusion OU process. With $\alpha=0$ the variance accumulated to time $t$ is $\sigma_0^2(1-e^{-\rho t})/\rho$ for $\rho>0$. This early burst can slow the accumulation of variance but cannot make it decrease. With both rates zero we recover Brownian motion.

There is a numerical difficulty when $\delta t$ is very small, and another when it is large and positive. Subtraction in the numerator can lose precision in the first case. In the second the exponential can overflow even though $q$ is finite. Taking the slower decay outside the difference gives a stable evaluation. For $z=|\delta|t$ it is
$$
q(s,t)=\sigma_0^2 t\,e^{-\rho s-\min(2\alpha,\rho)t}
       \frac{1-e^{-z}}{z}.
$$
Use `-expm1(-z)/z` with limiting value one at zero. The [Gaussian implementation](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/src/gaussian.c) uses this form. The branch conditional densities are Gaussian, so we can combine them by completing squares as before. Each fixed-parameter likelihood evaluation requires linear work in the number of vertices for one trait. Searching over parameters requires repeated evaluations.

### The same covariance at every pair of tips

Let tips $i,j$ be sampled at depths $T_i,T_j$ and share ancestry from the root to depth $u$. Their common increments contribute until $u$. After the split, each shared increment is attenuated for a different length of time on the way to each tip. Multiplying the two attenuations gives
$$
\begin{aligned}
\operatorname{Cov}(X_i,X_j)
&=\sigma_0^2 e^{-\alpha(T_i+T_j)}
\int_0^u e^{(2\alpha-\rho)z}\,dz\\
&=\sigma_0^2 e^{-\alpha(T_i+T_j)}G_\delta(u).
\end{aligned}
$$
This includes a tip variance when $i=j$ and $u=T_i$. With a common depth $T$, the entire covariance depends on just $\delta$ and $b=\sigma_0^2 e^{-2\alpha T}$. Even these need not be separately identifiable on a star with no shared path below the root. If the fixed root value is $x_0$, the tip mean is $\theta+(x_0-\theta)e^{-\alpha T}$. With $x_0=\theta=6$ it provides no information about $\alpha$ either.

Take $T=2$, $\delta=0$ and $b=4$. For *any* $\alpha\ge0$ choose
$$
\rho=2\alpha,\qquad \sigma_0^2=4 e^{4\alpha}.
$$
Then the covariance is $4u$. Across the two pairs it is zero, within a pair it is 4 and at each tip the variance is 8. Each pair has covariance matrix
$$
K=\begin{pmatrix}8&4\\4&8\end{pmatrix}.
$$
The Gaussian likelihoods agree for every possible vector of tip measurements. Adding more contemporary species at the same depth, even with many different shared depths, cannot separate these choices.

Yet the variance at an earlier depth $t$ is $4t e^{2\alpha(2-t)}$. Its derivative has the sign of $1-2\alpha t$. With $\alpha=0$ the variance increases throughout. With $\alpha=1/2$ it peaks at time 1, and with $\alpha=1$ it peaks at time $1/2$. These are variances across hypothetical repetitions of the evolutionary process. A sample variance across species living at one time also depends on their shared history.

### What would we reconstruct at U?

Only A and B inform U given the fixed root and parameters. Its variance at depth 1 is $4e^{2\alpha}$ and its covariance with either descendant is $4e^\alpha$. The residuals of A and B are $(-4,-2)$ and $K^{-1}(-4,-2)^\top=(-1/2,0)^\top$. Gaussian conditioning gives
$$
\begin{gathered}
E[X_U\mid y]=6-2e^\alpha,\\
\operatorname{Var}(X_U\mid y)=\frac{4}{3}e^{2\alpha}.
\end{gathered}
$$
The stronger the attraction back towards 6, the larger the ancestral deviation needed to explain the low values we still see. The uncertainty in that deviation also grows.

![Three processes with the same joint law at the tips. On the left the marginal variances all reach 8 at time 2. On the right each dot marks the conditional mean at U given the four measurements.](../figures/ancestral-uncertainty.png){#fig-ancestral-uncertainty fig-alt="Brownian variance increases linearly. Two other trajectories peak at times 1 and 0.5 respectively. The corresponding ancestral densities have means 4, 2.70 and 0.56 and become progressively wider."}

Here is a check using Obuina's Python interface. We fix the two rates at each trial but let the program estimate the initial diffusion variance. The root and optimum are both supplied, so only the scale remains to be fitted.

```python
from math import exp, isclose
from obuina import Tree

tree = "[&R] ((A:1,B:1)U:1,(C:1,D:1)V:1)R;"
y = dict(A=2, B=4, C=8, D=10)
with Tree(tree) as model:
    for a in (0, 0.5, 1):
        fit = model.analyse("ehd", y, alpha=a, decay=2*a,
                            root=6, optimum=6)
        u = next(n for n in fit["nodes"] if n["label"] == "U")
        assert isclose(fit["sigma2"], 4*exp(4*a))
        assert isclose(u["mean"], 6-2*exp(a))
        print(fit["log_likelihood"], u["mean"], u["variance"])
```

Each log likelihood rounds to $-9.54696$. To check it independently, each block has determinant 48 and contributes 2 to the residual quadratic form. The log density is therefore $-2\log(2\pi)-\log 48-2$. The three conditional variances at U are about $1.33,3.62,9.85$. These differences would persist even if we could estimate the tip distribution without sampling error.

When both rates are free and the mean supplies no separate information, Obuina fits the covariance shape on an ultrametric tree, reports a representative solution and flags non-identifiability. It leaves the peak time undefined. An ancestral estimate evaluated at that solution is conditional on the chosen representative. A measurement at a different depth would change the attenuation in the covariance calculation. For example, an extra lineage sampled at time 1 would have marginal variance $4e^{2\alpha}$ under our three choices. The models now make different predictions. One such measurement need not be sufficient to choose reliably between them.

## Regression and binary trait association

`crpx_phylogenetic_covariance` constructs either the Brownian covariance or the stationary OU covariance in unit diffusion scale. Pagel's $\lambda$ can scale the off-diagonal entries, preserving the marginal variances. Optional tip measurement variances add to the diagonal in relative units. A small fitted $\lambda$ can reflect large unmodelled tip errors, among other causes.

For phylogenetic generalised least squares write $Y=X\beta+\epsilon$ with $\epsilon\sim N(0,\sigma^2 C)$. Factor $C=LL^\top$, solve for $L^{-1}Y$ and $L^{-1}X$, and use ordinary least squares on these transformed quantities. `crpx_gaussian_regression` uses QR factorisation and supports ML and restricted maximum likelihood. Compare changes to the fixed effects by ML, since restricted likelihoods depend on the fixed-effect design. The covariance factorisation costs $O(n^3)$ and can be reused across responses. For a common mean and complete Brownian observations, direct pruning has linear cost in the number of nodes.

Ancestral prediction conditions the joint Gaussian law. With known means, a cross-covariance block $C_{ao}$ between ancestral and observed values, and observation covariance $C_{oo}$, the conditional mean is $\mu_a+C_{ao}C_{oo}^{-1}(y-\mu_o)$ and conditional covariance is $C_{aa}-C_{ao}C_{oo}^{-1}C_{oa}$. `crpx_phylogenetic_prediction` and `crpx_gaussian_predict` make this calculation reusable. It conditions on supplied means. Integrating an uncertain root mean adds uncertainty.

For a binary response one can model the log odds by $X\beta+u$, where $u$ is a correlated Gaussian effect. `crpx_logistic_mixed_fit` uses penalised quasi-likelihood [@breslow1993]. At each step we fit a working Gaussian regression under a supplied random-effect covariance. The penalised score at fitted random effects differs from the marginal likelihood obtained by integrating them out. With rare events, separation or large random-effect variation, check the quality of the approximation.

A second measurement on one species changes the meaning of a diagonal entry. Two rows now share the entire history of a single tip. In [mixed models](mixed-models.md) we use this fact to estimate residual and evolutionary variation separately. We also return to the binary association below and compare PQL, Laplace integration and quadrature.

For two binary traits we can instead count independent comparisons, as in the association procedure used in Scoary [@brynildsrud2016]. `crpx_trait_contrasting_pairs` finds the largest collection of edge-disjoint paths connecting tips that differ in both binary traits. Across all maximum collections it reports bounds on the number supporting a positive association. This accounts for possible pairing ambiguity without choosing one arbitrary optimum. Pairing requires bifurcations and uses undirected paths.

For a single binary trait, the $D$ statistic measures how strongly the observed states cluster on the tree relative to two reference models [@fritz2010]. `crpx_trait_binary_dispersion` sums absolute parent–child differences after reconstructing weighted means. Given independently obtained reference means $b$ for a thresholded Brownian trait and $r$ for random permutations, `crpx_trait_d_statistic` computes $D=(s-b)/(r-b)$ for an observed dispersion $s$. Values can lie outside $[0,1]$, and $r=b$ leaves the index undefined. Dispersion uses a rooted binary tree with positive lengths. The scores can be studied independently of simulation or multiple-testing procedures.

## How much evidence is there in a perfect association?

On the same tree suppose a gene is present in C and D and absent from A and B. A binary phenotype has exactly the same pattern. All four observations agree. How many separate comparisons support this association?

Keep the gene pattern fixed at $x=(0,0,1,1)$ in tip order A, B, C, D. Write $y$ for the phenotype. A path contrasting both traits supports a positive association if the tip with the gene also has the phenotype. Let $m$ be the maximum number of edge-disjoint contrasting paths, and $l,h$ the smallest and largest counts of positive paths among the collections of size $m$. For $m>0$ consider
$$
S_+=\frac{h}{m},\qquad S_*=\frac{\max(h,m-l)}{m}.
$$
The first score asks about a specified positive direction. The second allows either direction, taking the strongest support attainable. Set both to zero for $m=0$. A different score, $A=\sum_i\mathbf{1}\{x_i=y_i\}$, simply counts agreements at the tips.

Every path contrasting gene presence must cross the same division between the two pairs of sisters. Thus $m$ cannot exceed one. If two tips have the phenotype, there is always at least one contrasting path. The table groups all $\binom42=6$ placements by the tips with the phenotype. The second column gives the number $n$ of placements in each group.

| Tips | $n$ | $A$ | $l$ | $h$ | $S_+$ | $S_*$ |
|:---|---:|---:|---:|---:|---:|---:|
| C and D | 1 | 4 | 1 | 1 | 1 | 1 |
| One per pair | 4 | 2 | 0 | 1 | 1 | 1 |
| A and B | 1 | 0 | 0 | 0 | 0 | 1 |

For example, if A and C have the phenotype, B–C supports the association and A–D opposes it. We can use either path, but they share edges. This accounts for the two different counts in the middle row.

### Two ways to assign probabilities to the six placements

Suppose that, conditional on two positives, the phenotype labels are exchangeable across all four tips. We can then divide the number of placements scoring at least as highly as the observation by six. The upper-tail probabilities for $A,S_+,S_*$ are $1/6,5/6,1$ respectively. The last score is perfect even under every possible permutation. Using the tree to construct comparisons and using the tree to generate phenotypes are separate decisions.

Now let the phenotype evolve independently of the gene on the given tree. Use a symmetric binary process with a uniform root and probability $p=0.1$ of *different endpoints* on each unit branch. This includes paths with several changes. The [binary transition probabilities](likelihood.md) give rate $-\log(1-2p)/2$ per unit time. The two ancestral states at U and V differ with probability $d=2p(1-p)=0.18$, since exactly one must differ from the root.

Consider the specific pattern $(0,0,1,1)$. When U and V agree, two terminal branches must change endpoint state and two must retain it. When U and V differ, their two orientations are equally likely. In one orientation every terminal state must be retained and in the other every one must change. Thus the probability of this pattern before conditioning on the total is
$$
\begin{gathered}
w=(1-d)p^2(1-p)^2\\
\qquad+\frac{d}{2}\big[(1-p)^4+p^4\big]=0.0657.
\end{gathered}
$$
Its complement has the same probability. For any particular placement with one positive in each sister pair, each pair contributes $p(1-p)$ regardless of its ancestral state. Its weight is $v=p^2(1-p)^2=0.0081$. Let $N$ count positive tips. Conditioning again on $N=2$ divides all six weights by $Z=2w+4v$. We obtain
$$
\begin{gathered}
\Pr(A\ge4\mid N=2)=w/Z\simeq0.4011,\\
\Pr(S_+\ge1\mid N=2)=1-w/Z\simeq0.5989.
\end{gathered}
$$
The probability for $S_*$ remains one. Even independent traits can coincide frequently when both are concentrated in clades. Here the rate was specified in advance. Fitting it to the observed phenotype and treating it as known would introduce a further approximation.

We can check both calculations with [Obuina's association scores](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/docs/association.md) [@obuina]. The code enumerates the placements and weights each by its probability from pruning. Giving them unit weights recovers the permutation calculation.

```python
from itertools import combinations
from math import exp, log
from obuina import Tree

tree = "[&R] ((A:1,B:1)U:1,(C:1,D:1)V:1)R;"
gene = dict(A=0, B=0, C=1, D=1)
rows = []
with Tree(tree) as model, model.scorer(
        "scoary", scoary_direction=1) as score:
    for tips in combinations(gene, 2):
        z = {i: int(i in tips) for i in gene}
        s = score.details(z, gene)["scoary"]["score"]
        fit = model.discrete(z, states=[0, 1], rate=-log(0.8)/2)
        rows.append((z == gene, s == 1, exp(fit["log_likelihood"])))

for weights in ([1]*6, [row[2] for row in rows]):
    for j in (0, 1):
        tail = sum(w for row, w in zip(rows, weights) if row[j])
        print(tail / sum(weights))
```

Obuina's Scoary randomisation recipe fixes the direction selected from the observations when scoring replicates. Here we specified a positive direction before seeing the data. If we wanted to test the strongest support in either direction, we would have to repeat that choice on each replicate, as in the $S_*$ column.

### When the placements are too numerous to enumerate

For a prespecified upper-tail test draw $B$ independent uniform permutations with replacement. If $r$ of their scores equal or exceed the observed score, use
$$
p_{\mathrm{MC}}=\frac{1+r}{1+B}.
$$
Under exchangeability the observation and the $B$ random placements have interchangeable ranks. The observed score counts once in its own tail. Including all ties makes the test conservative when ranks are tied [@phipson2010]. With $B=999$ the smallest attainable value is $0.001$. When enumerating all six placements above the observation already occurs once, so adding it again would be incorrect.

One can evaluate many scores on each simulated phenotype. This preserves their dependence and gives a marginal test for each. If the reported result is the largest of several comparable scores, record that maximum on each replicate too. For example, testing the best agreement over several genes requires holding the entire gene matrix fixed and comparing every gene with the *same* simulated phenotype each time. Testing just the winning gene as if chosen in advance omits the search.
