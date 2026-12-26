# Continuous traits and comparative methods

If two species inherited much of their history from the same ancestors, how much independent information do they contribute to a regression? To see where the dependence enters, we can follow a measurement along each of the two paths from the root.

## Continuous traits and independent contrasts

A real-valued measurement often warrants a continuous model. Under Brownian motion a child reached from ancestral value $x$ along branch $t$ has distribution $N(x,\sigma^2t)$. Independent increments on different edges give the tip covariance
$$
\operatorname{Cov}(Y_i,Y_j)=\sigma^2 C_{ij},\qquad
C_{ij}=\text{length shared by the paths from the root to tips }i,j .
$$
The stem above the root is excluded. Modelling shared ancestry through $C$ avoids treating closely related measurements as if they were independent replicates. A fixed root mean $\theta$ gives $Y\sim N(\theta\mathbf{1},\sigma^2C)$. The maximum likelihood estimates are
$$
\hat\theta=\frac{\mathbf{1}^\top C^{-1}Y}{\mathbf{1}^\top C^{-1}\mathbf{1}},
\qquad
\hat\sigma^2_{\mathrm{ML}}=\frac{(Y-\hat\theta\mathbf{1})^\top C^{-1}(Y-\hat\theta\mathbf{1})}{n}.
$$
The denominator $n$ corresponds to maximum likelihood. Estimating an intercept uses a degree of freedom, so the corresponding restricted estimate in the full-rank case divides the residual sum of squares by $n-1$.

There is a way to avoid the dense covariance matrix. Suppose two child summaries at their parent have means $x,y$ and variance factors $a,b$, with actual variances $a\sigma^2,b\sigma^2$. Completing the square in their Gaussian densities as functions of the ancestral value $z$ gives
$$
\frac{(x-z)^2}{a}+\frac{(y-z)^2}{b}
=\frac{(x-y)^2}{a+b}+
\frac{\left[z-(bx+ay)/(a+b)\right]^2}{ab/(a+b)}.
$$
The first term is the square of the standardised contrast between the two descendants [@felsenstein1985]. The second passes a new mean and variance up the tree. Add the next edge length to the variance factor before the next combination. The Gaussian normalising factors also separate into a contrast density and the new ancestral density. With $x=2,y=8,a=1,b=3$, the estimate is 3.5 with factor 0.75, and the contrast is $-3$. The shorter branch has more weight. Reversing the children changes the contrast sign consistently for every trait. A regression of independent contrasts uses a zero intercept, since differencing already removes a common mean.

`crpx_brownian_fit` uses Gaussian pruning on a rooted tree, permits multifurcations and optionally reconstructs ancestral distributions. It requires complete finite observations and positive non-stem lengths. For ancestral marginals it integrates over the root value with a flat prior, conditioning on the fitted diffusion variance. A second pass conditions each child on its parent and the child subtree. With child summary $(m,v)$, parent value $p$ and incoming length $t$, this gives mean $(tm+vp)/(t+v)$ and variance factor $tv/(t+v)$. Uncertainty in $p$ adds its variance multiplied by $(v/(v+t))^2$. This distinguishes uncertainty about an ancestor from the estimated rate of diffusion along a branch.

`crpx_pic_calculate` exposes phylogenetically independent contrasts for a rooted bifurcating tree. `crpx_brownian_multivariate` uses a supplied positive definite diffusion covariance $\Sigma$ for several traits. Every edge then contributes covariance $t\Sigma$. The same scalar variance factors and weighted mean formula apply to complete observations. A contrast vector $d$ contributes the quadratic form $d^\top\Sigma^{-1}d/(a+b)$. Factor $\Sigma$ once and use triangular solves. Correlation changes the uncertainty and likelihood even though these complete-data mean recursions use the same scalar weights for every trait. Missing components or edge-specific diffusion matrices would generally require richer messages.

## Stationary attraction, regression and binary trait association

For an Ornstein–Uhlenbeck process with attraction $\alpha>0$ towards $\theta$,
$$
dX_t=-\alpha(X_t-\theta)\,dt+\sigma\,dW_t .
$$
The conditional mean after time $t$ is $\theta+e^{-\alpha t}(X_0-\theta)$, and conditional variance is $\sigma^2(1-e^{-2\alpha t})/(2\alpha)$. At stationarity the variance is $\sigma^2/(2\alpha)$. For two tips whose paths from their common ancestor have lengths $a,b$, the two conditional mean deviations decay by factors $e^{-\alpha a}, e^{-\alpha b}$. Multiplying by the stationary ancestral variance gives
$$
\operatorname{Cov}(Y_i,Y_j)=\frac{\sigma^2}{2\alpha}e^{-\alpha d(i,j)} .
$$
Under stationarity this covariance depends only on the distance between the two tips [@hansen1996]. Moving the root therefore leaves the covariance unchanged. With a known fixed root state there would be a different covariance. Taking $\alpha$ towards zero at stationarity makes the common variance diverge. It is the conditional increment variance that tends to $\sigma^2t$ in this limit.

`crpx_phylogenetic_covariance` constructs either the Brownian covariance or this stationary covariance in unit diffusion scale. Pagel's $\lambda$ can scale the off-diagonal entries, preserving the marginal variances. Optional tip measurement variances add to the diagonal in relative units. A small fitted $\lambda$ can reflect large unmodelled tip errors, among other causes.

For phylogenetic generalised least squares write $Y=X\beta+\epsilon$ with $\epsilon\sim N(0,\sigma^2 C)$. Factor $C=LL^\top$, solve for $L^{-1}Y$ and $L^{-1}X$, and use ordinary least squares on these transformed quantities. `crpx_gaussian_regression` uses QR factorisation and supports ML and restricted maximum likelihood. Compare changes to the fixed effects by ML, since restricted likelihoods depend on the fixed-effect design. The covariance factorisation costs $O(n^3)$ and can be reused across responses. For a common mean and complete Brownian observations, direct pruning has linear cost in the number of nodes.

Ancestral prediction conditions the joint Gaussian law. With known means, a cross-covariance block $C_{ao}$ between ancestral and observed values, and observation covariance $C_{oo}$, the conditional mean is $\mu_a+C_{ao}C_{oo}^{-1}(y-\mu_o)$ and conditional covariance is $C_{aa}-C_{ao}C_{oo}^{-1}C_{oa}$. `crpx_phylogenetic_prediction` and `crpx_gaussian_predict` make this calculation reusable. It conditions on supplied means. Integrating an uncertain root mean adds uncertainty.

For a binary response one can model the log odds by $X\beta+u$, where $u$ is a correlated Gaussian effect. `crpx_logistic_mixed_fit` uses penalised quasi-likelihood [@breslow1993]. At each step we fit a working Gaussian regression under a supplied random-effect covariance. The penalised score at fitted random effects differs from the marginal likelihood obtained by integrating them out. With rare events, separation or large random-effect variation, check the quality of the approximation.

For two binary traits we can instead count independent comparisons, as in the association procedure used in Scoary [@brynildsrud2016]. `crpx_trait_contrasting_pairs` finds the largest collection of edge-disjoint paths connecting tips that differ in both binary traits. Across all maximum collections it reports bounds on the number supporting a positive association. This accounts for possible pairing ambiguity without choosing one arbitrary optimum. Pairing requires bifurcations and uses undirected paths.

For a single binary trait, the $D$ statistic measures how strongly the observed states cluster on the tree relative to two reference models [@fritz2010]. `crpx_trait_binary_dispersion` sums absolute parent–child differences after reconstructing weighted means. Given independently obtained reference means $b$ for a thresholded Brownian trait and $r$ for random permutations, `crpx_trait_d_statistic` computes $D=(s-b)/(r-b)$ for an observed dispersion $s$. Values can lie outside $[0,1]$, and $r=b$ leaves the index undefined. Dispersion uses a rooted binary tree with positive lengths. The scores can be studied independently of simulation or multiple-testing procedures.
