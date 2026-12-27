# Mixed models for repeated measurements

We have measured each of our [four species](signals.md) twice. The results for A are 1 and 3, for B they are 3 and 5, for C they are 7 and 9, and for D they are 9 and 11. Averaging gives us back 2, 4, 8 and 10. What have we lost by taking the averages?

Suppose somebody exchanges the labels on the second measurements of A and B. We now have 1 and 5 for A, 3 and 3 for B. Their means have become identical. The sum of the squared differences within these two species has gone from $2^2+2^2=8$ to $4^2+0^2=16$. The eight values have stayed the same, as has the average for the clade. What changed is which observations we believe should resemble one another most.

## Which observations share an effect?

Take the rooted tree `((A:1,B:1)U:1,(C:1,D:1)V:1)R;` with lengths in units of time. Let $Y_{ij}$ be measurement $j$ on species $i$. As a first model write
$$
\begin{aligned}
Y_{ij}&=\beta+b_i+e_{ij},\\
b&\sim N(0,rK),\qquad e_{ij}\sim N(0,v).
\end{aligned}
$$
The unknown common mean $\beta$ is a **fixed effect**. Each species has one **random effect** $b_i$, shared by all its observations. We specify a distribution for these deviations and integrate over them to obtain the likelihood for $\beta,r,v$. Assume the residuals are independent of one another and of $b$. Here $v$ is in squared measurement units. With [Brownian motion](traits.md) starting at deviation zero at R, $K_{ij}$ is shared time and $r$ is a variance per unit time.

Each sister pair has covariance block $r\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$ and the pairs are independent given the parameters. Two measurements on A have covariance $2r$, one on A and one on B have covariance $r$, and one on A and one on C have covariance zero. A measurement has variance $2r+v$. Subtracting measurements cancels different parts of that variance.
$$
\begin{aligned}
\operatorname{Var}(Y_{A1}-Y_{A2})&=2v,\\
\operatorname{Var}(Y_{A1}-Y_{B1})&=2v+2r,\\
\operatorname{Var}(Y_{A1}-Y_{C1})&=2v+4r.
\end{aligned}
$$
The first comparison removes the entire species effect. The second removes only the increment on the shared edge. The four within-species differences give the estimate $\sum_i(Y_{i1}-Y_{i2})^2/8=2$ of $v$. With just the averages we would have to learn about $v$ from its contribution $v/2$ to the variance of a species mean.

### From a species to a row

Let $Z$ have one row per observation and one column per species. Put a one in the column of the species measured and zeros elsewhere. Thus the first two rows are both $(1,0,0,0)$. With an $n$ by $p$ matrix $X$ of fixed predictors, the **linear mixed model** (LMM) and its marginal covariance are
$$
\begin{aligned}
Y&=X\beta+Zb+e,\\
V=\operatorname{Var}(Y)&=rZKZ^\top+vI_n .
\end{aligned}
$$
The diagonal of $K$ contributes to *off-diagonal* elements of $V$ whenever a tip occurs twice. The matrix $ZKZ^\top$ has rank at most four here. Adding $vI_n$ with $v>0$ gives a positive definite observation covariance.

Suppose two laboratories both measure every species. Let $L$ indicate laboratory membership in the same way that $Z$ indicates species. With independent laboratory intercepts of variance $c$ we add $cLL^\top$ to $V$. A measurement on A and one on C now have covariance $c$ if made by the same laboratory. The factors are **crossed**. In contrast, for individuals sampled within species, each individual belongs to a single species. This **nested** design needs a distinct identifier for each species–individual combination. Giving individual 1 of A and individual 1 of B the same identifier would introduce an unintended covariance.

A column of $Z$ can also contain a loading. With species-specific intercept $b_i$ and slope $d_i$, the deviation at temperature $x$ is $b_i+xd_i$. Its covariance with the deviation at $x'$ for the same species is
$$
\operatorname{Var}(b_i)+(x+x')\operatorname{Cov}(b_i,d_i)
+xx'\operatorname{Var}(d_i).
$$
Two independent terms set the middle contribution to zero. The choice of origin then matters. Centring at $x_0$ changes the intercept to $b_i+x_0d_i$, whose covariance with $d_i$ is now $x_0\operatorname{Var}(d_i)$. Reimposing independence after centring changes the model. Curupixá allows a covariance among levels *within* a term. Separate intercept and slope terms are independent a priori.

For example, suppose we observe each species at several temperatures in several laboratories. In the formula notation of `lme4` [@bates2015] the following Gaussian model has a common temperature coefficient, independent species intercepts and slopes, and a laboratory intercept.

```r
lme4::lmer(y ~ temperature + (1 | species) +
             (0 + temperature | species) + (1 | lab),
           data = measurements, REML = TRUE)
```

Writing `(1 + temperature | species)` instead also estimates a correlation. Neither formula introduces phylogeny. To give the species intercepts a shared evolutionary component we can replace their identity covariance by the tree covariance while leaving the other terms unchanged.

### What does a zero phylogenetic signal remove?

For Pagel's $\lambda$ [@pagel1999] replace $K$ by
$$
K_\lambda=\lambda K+(1-\lambda)\operatorname{diag}(K),
\qquad 0\leq\lambda\leq1,
$$
where $\operatorname{diag}(K)$ here retains only the diagonal of the matrix. At $\lambda=0$ the two observations on A still have covariance $2r$. Applying the transformation to the eight by eight observation matrix instead would erase this covariance. The order of the two operations matters.

On an ultrametric tree of height $H$ the distinction also tells us which parameters we can hope to estimate. Add an independent species effect of variance $s^2$ to the phylogenetic effect. Their combined covariance on the species is
$$
r\lambda K+\{r(1-\lambda)H+s^2\}I.
$$
There are only two coefficients for three unknowns. At $H=2$, both $(r,\lambda,s^2)=(2,1/2,0)$ and $(1,1,2)$ give $K+2I$. Even infinitely many replicates per species cannot distinguish these two Gaussian models. Replication can separate a species effect from residual error. A distinction between two sources of the same species effect needs other information. With one observation per species, equal residual variances present the same difficulty if $r$ and $\lambda$ are both free.

## Fitting the Gaussian model

With $V$ known we have [generalised least squares](traits.md#regression-and-binary-trait-association). To estimate variance components we need to know how the normalising constant changes as we vary $V$. Suppose $V=vC$, where $C$ depends on the ratios of the variance components to $v$. Write $y$ for the observations after subtracting any known offsets. For a full-rank $X$ set
$$
\begin{aligned}
B&=X^\top C^{-1}X,\\
\hat\beta&=B^{-1}X^\top C^{-1}y,\\
e&=y-X\hat\beta,\qquad S=e^\top C^{-1}e.
\end{aligned}
$$
Solve the linear systems using factors of $C$ and $B$. We write inverses to describe the calculation. At the fitted coefficients, twice the negative Gaussian log likelihood is $n\log(2\pi v)+\log|C|+S/v$. Differentiating with respect to $v$ gives $\hat v=S/n$.

Restricted maximum likelihood (REML) uses the variation remaining after removing the fixed effects. Completing the square in $\beta$ leaves the extra term $(\beta-\hat\beta)^\top B(\beta-\hat\beta)/v$ in the quadratic. Integrating over the $p$ coefficients with respect to Lebesgue measure multiplies the maximised density at fixed $v,C$ by $(2\pi v)^{p/2}|B|^{-1/2}$. This gives the restricted criterion up to a constant determined by the fixed design [@bates2015]. For $j=0$ under maximum likelihood (ML) and $j=1$ under REML, let $d=n-jp$. Then
$$
\begin{aligned}
\hat v&=S/d,\\
-2\ell_j&=d\{1+\log(2\pi\hat v)\}\\
&\quad+\log|C|+j\log|B|.
\end{aligned}
$$
This is a **profile** over the remaining covariance parameters. Each candidate requires a new fit. Multiplying a fixed column by ten leaves the space of fitted means unchanged but adds $2\log 10$ to $\log|B|$. Keep the fixed design unchanged when comparing restricted criteria. Compare different sets of fixed predictors by ML on the same observations. Integrating with an arbitrary measure on $\beta$ would also leave an arbitrary constant in a [Bayesian model comparison](bayesian.md).

### Fitting the eight measurements by contrasts

Take only an intercept and the tree effect. Replace each pair of observations by its difference and sum, each divided by $\sqrt{2}$. The four differences have variance $v$ and total sum of squares 8. The four sums have covariance $vI+2rK_\lambda$. These are independent of the differences. Apply the [orthonormal basis](signals.md#variation-at-two-scales) to the sums. Within a sister pair the variance is $v_-$, while the constant direction and the difference between the pairs both have variance $v_+$, where
$$
v_\pm=v+2r(2\pm\lambda).
$$
The squared contrasts are twice those for the species means. The two within-pair contrasts contribute 8 together and the contrast between pairs contributes 72. The fitted intercept is 6. Its direction contributes zero to the residual sum of squares, but still contributes to the ML determinant.

Hence, up to constants independent of $r,v$, twice the negative log criterion is
$$
4\log v+2\log v_-+(2-j)\log v_+
+\frac8v+\frac8{v_-}+\frac{72}{v_+}.
$$
At $\lambda=0$ we can estimate $v$ and the common sum variance $v+4r$ separately. Their ML estimates are $8/4=2$ and $80/4=20$, giving $\hat r=4.5$. REML gives $80/3$ in the second calculation. At $\lambda=1$ the three variances must obey $v_+=3v_--2v$. Estimating $r$ now also changes the estimate of residual variance.

The following code uses just the contrasts. For a fixed $\lambda$ we can search over the single non-negative ratio $t=r/v$. The constant omitted from the restricted criterion below includes the normalisation of the intercept column.

```python
from math import log
from scipy.optimize import minimize_scalar

def quartet(lam, reml=False):
    j = int(reml)
    def profile(t):
        a, b = 1 + 2*t*(2-lam), 1 + 2*t*(2+lam)
        v = (8 + 8/a + 72/b) / (8-j)
        return (8-j)*log(v) + 2*log(a) + (2-j)*log(b), v

    opt = minimize_scalar(lambda t: profile(t)[0],
                          bounds=(0, 20), method="bounded")
    assert opt.success and opt.x < 19.99
    t = min([0, opt.x], key=lambda t: profile(t)[0])
    v = profile(t)[1]
    return v, t*v
```

The interval covers the minima in this example. In other data a minimum near the upper limit calls for extending the search. The [Curupixá fits](https://github.com/leomrtns/signal-phylo-book/blob/main/examples/mixed-quartet.tsv) use the tree directly. The last column estimates the mean of a further measurement on A.

| $\lambda$ | Criterion | Residual variance $v$ | Rate $r$ | Prediction for A |
|---:|:---|---:|---:|---:|
| 0 | ML | 2.000 | 4.500 | 2.400 |
| 0 | REML | 2.000 | 6.167 | 2.300 |
| 1 | ML | 1.924 | 3.700 | 2.446 |
| 1 | REML | 1.931 | 5.128 | 2.336 |

### How much should we borrow from B?

Let $G$ be the covariance of the random coefficients. The cross-covariance of $b$ with $Y$ is $GZ^\top$. Gaussian conditioning, with the estimated fixed effects substituted, gives the best linear unbiased predictor (BLUP) at known variance components,
$$
\hat b=GZ^\top V^{-1}(y-X\hat\beta).
$$
Using estimated variances gives an empirical BLUP. With independent species, the variance of the latent species mean is $2r$ and the variance of the average residual is $v/2$. The ML prediction for A is $6+(2-6)9/(9+1)=2.4$.

With shared ancestry the two directions shrink differently. A is three units below the grand mean because it belongs to the A–B pair and one further unit below its pair mean. Its predicted mean is
$$
6-3(1-v/v_+)-(1-v/v_-).
$$
At the ML estimates with $\lambda=1$ we retain about 92% of the first difference and 79% of the second. The prediction moves to 2.446. A prediction interval for a fresh observation must also include the new residual variance. Uncertainty in the estimated components is substantial with just four species.

## A probability or a count in each row

Suppose we record how often an event occurred during an observation period. Six events in three hours and two in one hour give the same estimated rate. Treating these as two counts with the same expected value loses the exposure time. For a Poisson model with exposure $E_i>0$ in hours we can write
$$
\log\mu_i=\log E_i+x_i^\top\beta+z_i^\top b.
$$
The known offset $\log E_i$ has coefficient one. With just an intercept and no random term the score is $\sum_i(y_i-E_i e^\beta)$. Setting it to zero gives $e^{\hat\beta}=8/4=2$ events per hour. Giving the first row weight three instead would replicate the count of six three times.

A **generalised linear model** (GLM) specifies a response distribution and a link between its mean and the linear predictor [@mccullagh1989]. With Gaussian effects $b$ in the predictor we have a **generalised linear mixed model** (GLMM). Let $\eta_i=o_i+x_i^\top\beta+z_i^\top b$, with offset $o_i$ and rows of the two designs written as transposes. Conditional on $b$ we take independent observations. The table gives the five choices in [Curupixá](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/docs/regression.md) for unit observation weights. In the binomial row $m$ is the number of trials and $\pi=1/(1+e^{-\eta})$.

| Response | Conditional mean | Conditional variance |
|:---|:---|:---|
| Gaussian | $\mu=\eta$ | $v$ |
| Binomial | $m\pi$ | $m\pi(1-\pi)$ |
| Poisson | $\mu=e^\eta$ | $\mu$ |
| Negative binomial | $\mu=e^\eta$ | $\mu+\mu^2/k$ |
| Gamma | $\mu=e^\eta$ | $\mu^2/k$ |

The negative binomial counts have size $k$ and success probability $k/(k+\mu)$. The Gamma measurements are strictly positive with shape $k$ and rate $k/\mu$. Both use fixed $k>0$ in a fit. To profile $k$, refit at each value and keep the normalising constants that depend on it. Binomial fitted values in the software are probabilities, so multiply by $m$ to predict the number of successes. A trial count changes the sampling distribution. A positive weight multiplies the row log likelihood, including its constant, except in the Gaussian mixed fit where weight $w_i$ specifies residual variance $v/w_i$. Fractional frequency weights require an interpretation of the resulting weighted criterion.

### What would a new laboratory observe?

Let $f_i$ collect the random terms on the log scale, with joint Gaussian distribution of mean zero and covariance $D$. Write $\mu_i^0$ for the Poisson mean at $f_i=0$. Averaging over the Gaussian gives
$$
\begin{aligned}
M_i=E[Y_i]&=\mu_i^0 e^{D_{ii}/2},\\
\operatorname{Var}(Y_i)&=M_i+M_i^2(e^{D_{ii}}-1),\\
\operatorname{Cov}(Y_i,Y_j)&=M_iM_j(e^{D_{ij}}-1),\quad i\ne j.
\end{aligned}
$$
For the last equality, conditional independence gives $E[Y_iY_j]=\mu_i^0\mu_j^0 E[\exp(f_i+f_j)]$. The variance of the sum includes twice the covariance. For a single new laboratory effect of variance $\log 2$ and a mean of two at effect zero, the marginal mean is $2\sqrt2$. Two otherwise independent counts with these same predictors in the same laboratory have covariance 8. In separate laboratories it is zero.

An independent negative binomial with $k=1$ and mean $2\sqrt2$ has exactly the same first two moments for each count. It misses the covariance within laboratories. To assess prediction in an unseen laboratory, hold out whole laboratories. A random partition of rows can allow the training observations to tell us the very effect we would have to average over for a new laboratory. For a new species related to those observed we instead need its *conditional* distribution given the relatives.

### Iterating a weighted regression

First omit $b$. For the row log likelihood $\ell_i$ let $g_i$ be its derivative with respect to $\eta_i$ and $I_i$ the expected negative second derivative, including any frequency weight. Approximating the score at the next step by its expected linear change gives the Fisher scoring equation
$$
X^\top I X\delta=X^\top g,\qquad
I=\operatorname{diag}(I_1,\ldots,I_n).
$$
Thus we can regress $g_i/\sqrt{I_i}$ on rows $\sqrt{I_i}x_i^\top$ to obtain the increment $\delta$. For binomial observations of unit weight, $g_i=y_i-m_i\pi_i$ and $I_i=m_i\pi_i(1-\pi_i)$. These weights change as we update the probabilities, hence **iteratively reweighted least squares**. Curupixá uses Householder QR and halves a step if needed. Stacking extra rows $\sqrt{\rho_j}$ in column $j$ with targets $-\sqrt{\rho_j}\beta_j$ implements a ridge penalty $\sum_j\rho_j\beta_j^2/2$ on the updated coefficients.

Recall the [perfect association](traits.md#how-much-evidence-is-there-in-a-perfect-association) between a gene and a phenotype, both absent in A and B and present in C and D. A logistic regression with intercept $-a$ and gene coefficient $2a$ gives probability $1/(1+e^{-a})$ to each observed outcome. Every increase in $a$ improves the likelihood. This is complete separation. Adding a finite Gaussian random intercept need not help. Along the same direction, for every finite value of the random effects the probabilities still approach one.

For an independent binomial GLM, Firth's adjustment [@firth1993] adds $\tfrac12\log|X^\top I X|$ to the log likelihood. In this design we have a separate logit for each of two groups. Changing from intercept and slope to these logits has determinant one. Each group contributes a factor $2\pi_g(1-\pi_g)$ to the determinant. The adjustment therefore adds half a success and half a failure to each group, giving probabilities $1/6$ and $5/6$ and a gene coefficient $2\log 5$. For a general design the correction depends on leverage. Curupixá offers this option in the fixed binomial fit as an alternative to ridge. The finite coefficient still comes from a single difference between clades. It supplies no further independent evolutionary comparisons.

## Integrating over the random effects

With a non-Gaussian response we have to integrate a product of conditional probabilities or densities. Factor the random contribution as $Tu$, where the $q$ entries of $u$ are independent standard normals and $TT^\top=ZGZ^\top$. Branch innovations give one such representation, even when $ZGZ^\top$ is singular. At given fixed coefficients and variance components write
$$
\begin{aligned}
F(u)&=\sum_i\ell_i(o_i+x_i^\top\beta+(Tu)_i)
-\tfrac12 u^\top u,\\
L&=(2\pi)^{-q/2}\int e^{F(u)}\,du .
\end{aligned}
$$
Here $L$ is marginal over the random effects. It still depends on the fixed coefficients and variance components. A [Bayesian analysis](bayesian.md) can put priors on these parameters and sample them jointly with the latent effects, as in `MCMCglmm` [@hadfield2010].

### What is lost at the mode?

For $W_{ii}=-\ell_i''(\eta_i)$ let $W$ be diagonal and put $H=I_q+T^\top WT$. The gradient of $F$ is $T^\top g-u$ and its negative Hessian is $H$. A Newton step solves $H\delta=T^\top g-u$. At the conditional mode $\hat u$, approximate $F$ by its height minus the quadratic form in $u-\hat u$ divided by two. The integral of this Gaussian contributes $(2\pi)^{q/2}|H|^{-1/2}$, giving the **Laplace approximation**
$$
\log L_{\mathrm{L}}=F(\hat u)-\tfrac12\log|H(\hat u)|.
$$
Two modes of equal height can have quite different widths. For comparison, consider the working Gaussian regressions in penalised quasi-likelihood (PQL) [@breslow1993]. For one Bernoulli trial per row put $w_i=\pi_i(1-\pi_i)$ and let $D$ be the supplied covariance of the random contribution to the log odds. Linearising the inverse link at the current $\eta_i$ gives a working observation and covariance
$$
y_i^*=\eta_i+\frac{y_i-\pi_i}{w_i},\qquad
V^*=D+\operatorname{diag}(1/w_i).
$$
Fit the fixed coefficients by generalised least squares and update the random contributions by $D(V^*)^{-1}(y^*-X\hat\beta)$, here with no offsets. This changes the probabilities and we repeat the calculation. The [working covariance](computation.md#one-likelihood-evaluation-or-a-whole-fit) changes only on its diagonal. The penalised conditional log likelihood reported by `crpx_logistic_mixed_fit` at a supplied covariance omits the Laplace determinant. It cannot be substituted for a marginal log likelihood in a comparison of variances.

The determinant needs the **observed** curvature. For a Gamma observation the log likelihood up to constants is $-k(\eta+ye^{-\eta})$. Its negative second derivative is $ky/\mu$, with expectation $k$. At $y=6,\mu=2,k=2$ the two curvatures are 6 and 2. For a negative binomial observation, differentiating $y\eta-(y+k)\log(k+e^\eta)$ gives negative second derivative $(y+k)k\mu/(k+\mu)^2$, with expectation $k\mu/(k+\mu)$. Replacing the observed value by its expectation can change the approximate likelihood even if we have found the same mode.

### Adaptive quadrature for independent groups

Suppose all the rows in group $g$ depend on just one standard normal $u_g$, independent across groups. Then $L$ factors into one-dimensional integrals. Let $F_g$ be the group's log integrand including $-u_g^2/2$, with mode $m$ and curvature $h=-F_g''(m)$. Change variables to $z=\sqrt h(u_g-m)$. Factoring out the Laplace result leaves an expectation under a standard normal. For nodes $z_j$ and weights $a_j$ integrating that normal, $\sum_j a_j=1$, the correction to the group's **log** likelihood is approximately
$$
\log\sum_j a_j\exp\left\{
 F_g(m+z_j/\sqrt h)-F_g(m)+z_j^2/2
\right\}.
$$
The last term divides out the normal density already represented by the quadrature weights. Evaluate the sum on a log scale. The nodes in the original coordinates follow the mode and width of each group, giving adaptive Gauss–Hermite quadrature [@liu1994]. A single node at zero gives a correction of zero.

Curupixá also offers 7, 15 or 31 nodes for one independent grouping term with one coefficient per level. A random slope alone qualifies. A second crossed factor, a correlated covariance among levels or a tree process precludes this option in the current implementation. For independent groups the number of node evaluations grows linearly with the number of groups. A direct product of $J$ nodes in each of $q$ coupled dimensions would require $J^q$ evaluations. A tree gives us another way to check a small case.

## Can an approximation suggest a variance the data cannot estimate?

Return to the phenotype pattern $0011$ in the order A, B, C, D, with one Bernoulli observation per tip. We now ask for the probability of this pattern **without a gene effect**. Fix the intercept at zero and give the four log odds a Gaussian distribution with covariance $rK_\lambda$ on our unit tree. Here $r$ is in squared log odds per unit time. Let $p(x)=1/(1+e^{-x})$.

At $\lambda=0$ the four effects are independent. Each has a distribution symmetric about zero, and $p(x)+p(-x)=1$. Consequently each tip succeeds with probability $1/2$ for *every* $r$. The probability of $0011$ is exactly $1/16$. Any apparent preference for one value of $r$ over another in this experiment deserves investigation.

### The same pattern with a shared branch

At $\lambda=1$ condition on the Gaussian increment $\sqrt r\,Z$ from R to U, with $Z$ standard normal. For a terminal branch use an independent standard normal $E$. Write
$$
m(z)=E_E[p\{\sqrt r(z+E)\}],\qquad
s=E_Z[m(Z)^2].
$$
The two sisters are independent once we know $Z$. Thus $s$ is the probability of two successes and by symmetry also of two failures. Averaging each sister's probability separately before multiplying would give $1/4$ and lose $\operatorname{Var}[m(Z)]$. The other sister pair has independent increments. Our likelihood is $s^2$.

Here is a direct numerical integral. The nodes and probability weights are for a standard normal. The inner average uses a different terminal increment for each descendant, while the same value of `z` is used for both.

```python
from numpy import sqrt
from scipy.special import expit, roots_hermitenorm

def pattern(rate, nodes=384):
    z, w = roots_hermitenorm(nodes)
    w = w / w.sum()
    m = expit(sqrt(rate) * (z[:, None] + z)) @ w
    s = w @ (m*m)
    return s*s, s*s / (2*s*s + 4*(0.5-s)**2)
```

The second number conditions on observing exactly two positives. There are two placements with both positives in a single pair, each of probability $s^2$. Each of the four remaining placements has probability $(1/2-s)^2$. At $r=4$ the two numbers are 0.095482 and 0.283426. The latter is the probability of perfect agreement with the fixed gene pattern among the six placements. We obtained $1/6$ by permutation and about 0.4011 under a [binary process along branches](traits.md#two-ways-to-assign-probabilities-to-the-six-placements). The Gaussian model evolves a propensity on the log odds scale and draws a phenotype at each tip. These three null models assign different probabilities to the same event.

### Checking the Laplace calculation

We can compute the approximation independently of any tree software. For $r>0$, let $a=r(2+\lambda)$ and $b=r(2-\lambda)$ be the eigenvalues of a sister pair's covariance for the sum and difference directions. For two successes the log odds at the unique mode are equal by symmetry and strict concavity. Call either of them $x$. The log integrand there, apart from constants, is $2\log p(x)-x^2/a$. Its maximum solves $x=a\{1-p(x)\}$. The conditional likelihood curvature per tip is $w=p(x)\{1-p(x)\}$. The two determinant factors in standard normal coordinates are $1+aw$ and $1+bw$. Hence
$$
s_{\mathrm{L}}=\frac{p(x)^2\exp(-x^2/a)}
                 {\sqrt{(1+aw)(1+bw)}}.
$$
Two failures give the same approximation. The likelihood of the observed pattern is approximated by $s_{\mathrm{L}}^2$. At $r=0$ take the limit $1/16$.

![Likelihood of one binary pattern with the intercept fixed at zero. Both panels use one observation per tip. On the left the exact answer is known for every rate. On the right the solid curve integrates first over the terminal increments and then over the shared increment. The dashed curves use the curvature at the mode.](../figures/mixed-quartet.png){#fig-mixed-quartet fig-alt="For independent species the exact likelihood stays at 0.0625 while Laplace drops to 0.0457. With shared branches the integral rises to 0.1057 while Laplace peaks near rate eight and falls slightly."}

With independent species and $r=4$, Laplace gives 0.052267. We can represent this particular model by four independent intercepts of standard deviation $\sqrt8$, one per species. Using 7, 15 and 31 adaptive nodes per group gives 0.0623033, 0.0624999 and 0.0625000 respectively. The mode for A still gives a fitted probability of 0.1852 for all four rules. Integrating the likelihood more accurately has left the conditional mode unchanged.

With shared branches, increasing $r$ from 8 to 16 increases the numerical integral from 0.101544 to 0.105693. Laplace goes from 0.085590 to 0.083815. Thus even the ordering of two proposed values can change. The [tree calculation](https://github.com/leomrtns/signal-phylo-book/blob/main/tools/mixed_quartet.c) agrees with the formula for the approximation. The [independent check](https://github.com/leomrtns/signal-phylo-book/blob/main/tools/mixed_quartet.py) also compares 384 and 512 nodes in each of the two normal averages. We held the coefficients and rates fixed for these comparisons. Refitting after changing the approximation would mix integration error with the change in the maximising parameters.

## Eliminating a tree of random effects

How can we find the mode and its determinant when the tree has thousands of tips? A species covariance can be dense even though each node depends directly on just its parent. As in [Gaussian pruning](traits.md#continuous-traits-and-independent-contrasts), this gives a linear-time calculation for a fixed number of predictors [@ho2014]. The following calculation includes other effects shared across the tree.

### From lengths to innovations

Write the deviation at node $j$ with parent $p$ as
$$
b_j=a_j b_p+\sqrt{V_j}u_j,\qquad u_j\sim N(0,1)
$$
with independent innovations. For Brownian motion the root deviation is zero and $(a_j,V_j)=(1,rt_j)$ for elapsed time $t_j$. The unknown overall mean can enter through $X$. For a [stationary Ornstein–Uhlenbeck process](traits.md#stationary-attraction) with attraction $\alpha>0$ the root has variance $r/(2\alpha)$ and
$$
a_j=e^{-\alpha t_j},\qquad
V_j=\frac{r}{2\alpha}(1-a_j^2).
$$
Computing the difference as $-\operatorname{expm1}(-2\alpha t_j)$ retains precision for short branches. Stationarity makes the tip covariance independent of the traversal root. The Brownian model needs a biological root.

To implement $\lambda$, multiply all innovation variances, including the root's, by $\lambda$. Then add $(1-\lambda)rK_{ii}$ to the terminal innovation at tip $i$ *once*, however many measurements it has. The inherited part supplies the scaled covariance and the added independent part restores the variance. A zero-length edge copies its parent in the base process. A terminal edge of length zero can still receive this extra variation.

The [phylogenetic preparation](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/src/phylogenetic_regression.c#L241-L323) accepts multifurcations, ignores any root stem and requires finite non-negative edge lengths. Repeated rows for a species refer to one leaf. A species with no observed response can have no rows. Missingness is assumed ignorable and each included row needs its predictors. The preparation fixes $\lambda$ and, where applicable, $\alpha$. Profiling either requires a fresh preparation at each value.

### One calculation for a Gaussian fit and a Newton step

Consider the quadratic in the random contribution $f_i$ to a row. For a Newton step, expansion at $f_i^{(0)}$ gives, up to constants,
$$
\tfrac12 w_i f_i^2-r_i^*f_i,\qquad
r_i^*=g_i+w_i f_i^{(0)},
$$
where $w_i$ is the observed negative second derivative there. The fixed predictor is already included when computing $g_i,w_i$. For Gaussian regression use the relative precision for $w_i$, put $r_i^*=w_i(y_i-o_i)$ and include the fixed predictors in the unknown part of the quadratic. In this case work in units of the residual variance, replacing $r$ by $r/v$ in the innovation variances.

Suppose the fitted contribution is $l_i b_j+z_i^\top d$, where $d$ collects the coefficients left in a dense block and $l_i=1$ for a tree intercept. At node $j$ the rows supply
$$
h=\sum_i w_i l_i^2,\qquad
R=\sum_i l_i r_i^*,\qquad
c=\sum_i w_i l_i z_i.
$$
The sums are over rows at this node. Add the contributions already received from its children. The part of the negative log density involving $b_j$ and its innovation is
$$
\tfrac12 h b_j^2-(R-c^\top d)b_j+\tfrac12 u_j^2 .
$$
Substitute the branch equation. The coefficient of $u_j^2/2$ is $A=1+V_jh$. Completing the square and integrating contributes $\log A$ to the log determinant. The remaining terms depending on $b_p$ have the same form as at $j$, with contributions
$$
\left(\frac{a_j^2h}{A},\ \frac{a_jR}{A},\ \frac{a_j c}{A}\right)
$$
to the parent's $(h,R,c)$. There is also a term $-V_j(R-c^\top d)^2/(2A)$ independent of the parent. For a dense quadratic $\tfrac12d^\top Dd-B^\top d$, its effect is
$$
D\gets D-\frac{V_j}{A}cc^\top,\qquad
B\gets B-\frac{V_j}{A}cR.
$$
This is the Schur complement update. Initially $D=\sum_i w_i z_i z_i^\top$ over all rows with unit penalties added on standardised random coefficients, and $B=\sum_i z_i r_i^*$. Eliminate children before parents, solve the reduced system by Cholesky factorisation and then visit parents before children to recover
$$
b_j=\frac{a_j b_p+V_j(R-c^\top d)}{A}.
$$
A root uses zero for the incoming parent contribution. No division by $V_j$ is required. With zero innovation variance the edge passes its deterministic value through the calculation.

For example, centre the two observations on A at 6 and hold this mean fixed. With unit residual precision, $h=2$ and $R=-8$. At $r/v=1$ the terminal edge has $A=3$. A passes precision $2/3$ and right-hand side $-8/3$ to U. B passes $2/3$ and $-4/3$. The edge above U therefore has $A=1+4/3=7/3$. Going down again gives $b_U=-12/7$ and $b_A=(-12/7-8)/3=-68/21$. The predicted mean $6-68/21$ agrees with the two shrinkage factors derived above at this variance ratio.

### What can we reuse?

With $N$ nodes, $n$ rows and $k$ remaining dense coefficients, the [working solve](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/src/mixed_regression.c#L266-L377) costs $O((n+N)(1+k)^2+k^3)$ operations and $O((n+N)(1+k)+k^2)$ storage. Each node can require an outer product of length $k$ and the reduced system has order $k$. The fixed columns count towards $k$ for Gaussian regression. For a non-Gaussian conditional mode they are held fixed, with $O(np)$ work to form the fixed predictor. Without a tree, Curupixá eliminates the largest independent grouping factor as a forest of single nodes when available. With two large crossed factors the remaining dense block can dominate.

The preparation can be shared over genes with the same row order, assignments, loadings and process. A new response or fixed design can reuse it. Changing the set of complete cases may change the preparation. The working curvature generally changes at every Newton step. In the Gaussian calculation the random pivots and the observation term $-\sum_i\log w_i$ give $\log|C|$. The additional fixed pivots give $\log|B|$ in the notation of the restricted likelihood. This is one reason to put the unpenalised columns last.

In [Curupixá's mixed fitter](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/docs/regression.md#marginal-likelihood), a Gaussian scale is relative to the residual standard deviation. The tree rate is `variance * scales[0] * scales[0]`. For the binary calculation the rate is simply the square of the tree scale. `crpx_mixed_evaluate` profiles the Gaussian coefficients and residual variance at supplied scales. For other families it takes supplied coefficients as well. `crpx_mixed_fit` searches over scales and any unprofiled coefficients by Nelder–Mead. Compare starts and inspect the profile near zero. A zero component is admissible and may indicate little information to distinguish two sources of variation.

A likelihood difference alone supplies no significance level. For example, to assess evidence for the tree term we could simulate complete responses under a fitted model with $r=0$, retaining the design and drawing fresh laboratory effects for each simulated data set if the model includes them. Fit both models to each simulated response, repeating any search over $\lambda$. At zero rate the variance is on a boundary and $\lambda$ disappears from the distribution. A routine chi-squared reference with one degree of freedom ignores both features. This parametric bootstrap is itself conditional on fitted nuisance parameters. If we also searched across genes, the [same simulated phenotype](traits.md#when-the-placements-are-too-numerous-to-enumerate) must enter all the comparisons used to select the largest statistic.
