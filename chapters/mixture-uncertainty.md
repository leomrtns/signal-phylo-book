# Uncertainty in a mixture

Somebody has entered the same reference spectrum twice in our library. We fit two non-negative amounts, one for each copy. We cannot hope to tell how much of either copy is present. Can the duplication affect our estimate of their **total**?

## Two indistinguishable components

Use three channels and a reference giving intensity one in each channel per unit amount. Observe $x=(1,1,1)$. Errors are independent Gaussian with variance 3 in squared intensity units. With a single reference the intensity expected in each channel is the amount $t$. The average of the three readings has variance one. The likelihood of the row under this [mixture model](unmixing.md) is therefore proportional to
$$
L(t)=\exp\{-\tfrac12(1-t)^2\}.
$$
Non-negative least squares gives $\hat t=1$. If the reference occurs twice, write $t=a_1+a_2$. Every point on the line segment joining $(1,0)$ to $(0,1)$ fits perfectly. These amounts are free to vary in total. Requiring them to sum to one would have answered our question in advance.

Give the single amount an exponential prior of mean one in the chosen units. The [posterior density](bayesian.md) is proportional to $L(t)e^{-t}$ on $t\ge0$. Expanding the square cancels the term linear in $t$. This leaves the positive half of a standard normal distribution, with mean $\sqrt{2/\pi}\simeq0.798$.

Now give the two amounts independent exponential priors of mean one each. For $t>0$ let $u=a_1/t$. The inverse transformation is $a_1=ut$, $a_2=(1-u)t$, with absolute Jacobian $t$. The joint posterior in the new coordinates is
$$
p(t,u\mid x)=t e^{-t^2/2},
\qquad t>0,\quad 0<u<1 .
$$
Integrating over $u$ leaves the same expression. Its integral over $t$ equals one. The posterior mean of $t$ is now $\sqrt{\pi/2}\simeq1.253$ and its mode is 1. The joint density in the original coordinates is highest at $(0,0)$. The length of the segment with total $t$ grows as $\sqrt2\,t$. Maximising over the pairs and integrating over the possible allocations give different answers.

The fraction $u$ is uniform and independent of $t$ under both the prior and the posterior. The data have supplied no information about it. Yet the two amounts have nonzero posterior covariance. Write $E$ for expectation given $x$ and $C$ for $\operatorname{Cov}(a_1,a_2\mid x)$. Using $E[u]=1/2$ gives
$$
\begin{aligned}
C&=E[a_1 a_2]-E[a_1]E[a_2]\\
&=E[t^2]E[u(1-u)]-E[t]^2/4\\
&=2/6-\pi/8\simeq-0.0594.
\end{aligned}
$$
Taking independent draws from the two marginal distributions would overestimate the uncertainty in their sum.

In duplicating the spectrum we changed the prior on $t$ from an exponential to a gamma distribution of shape two. For $k$ identical references with independent unit-rate exponential priors the density of their sum is $t^{k-1}e^{-t}/(k-1)!$. We can preserve the original inference by assigning the original prior directly to $t$ and distributing it between the copies according to a separate model for the fractions. The same question arises when two lineages in a reference library have identical profiles at every marker we measured. Adding the second name can change the prior on their combined contribution even though we have obtained no new measurement that separates them.

## Sampling factors and backgrounds together

Suppose the measurements occupy an $n$ by $p$ matrix $X$. Each row uses $k$ amounts $A_{ir}$ and the rows share $k$ spectra $S_{r\cdot}$. Allow an additive background $B_{ij}$ that can take either sign. Consider the model
$$
\begin{aligned}
X_{ij}&=\sum_{r=1}^k A_{ir}S_{rj}+B_{ij}+\epsilon_{ij},\\
\epsilon_{ij}&\sim N(0,v),\\
A_{ir}&\sim\operatorname{Exp}(\alpha),\qquad
S_{rj}\sim\operatorname{Exp}(\beta).
\end{aligned}
$$
The errors are independent given the variance. The exponential priors are independent, with rates in reciprocal units of the corresponding factor [@schmidt2009]. They apply only to unknown entries. We can fix all reference spectra or just some of them. The exponential priors in [Itauba's factor sampler](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/bayes.c) permit arbitrarily small positive amounts. They assign probability zero to exact absence. An absence probability would require a model with mass at zero.

### One amount at a time

Subtract the background and every contribution except that of component $r$ from row $i$. With the current residual $R=X-AS-B$ and $a=A_{ir}$, the resulting response is $y_j=R_{ij}+aS_{rj}$. Define
$$
h=\sum_j S_{rj}^2,\qquad g=\sum_j S_{rj}y_j.
$$
Holding the other quantities fixed, the log density for a proposed amount $a'\ge0$ is, up to a constant,
$$
-\frac{h(a')^2-2ga'}{2v}-\alpha a'.
$$
Completing the square gives a normal distribution with location $(g-v\alpha)/h$ and variance parameter $v/h$, restricted to the non-negative half-line. These are the parameters **before** truncation. When $h=0$ the spectrum vanishes and the posterior conditional is the prior.

In our duplicated example, conditional on $a_2=2$, we have $h=3$, $g=-3$, $v=3$ and $\alpha=1$. The location for $a_1$ is $-2$ and the variance parameter is 1. Only about 2.3% of ordinary normal draws would survive the truncation. Replacing every negative draw by zero would put almost all the probability at the single point zero.

To draw a standard normal $z$ restricted to $z\ge c>0$, propose $z=c+E$ with $E$ exponential of rate $\gamma=(c+\sqrt{c^2+4})/2$. Accept with probability $\exp\{-(z-\gamma)^2/2\}$ [@robert1995trunc]. Multiplying the proposal density by the acceptance probability cancels the linear term in $z$ and leaves a density proportional to $e^{-z^2/2}$. In the example $c=2$ and the required amount is the excess $z-c$.

After accepting the draw replace $R_{ij}$ by $R_{ij}+(a-a')S_{rj}$. A free spectral ordinate has the same [Gibbs calculation](bayesian.md#updating-part-of-the-state) with sums over observations, predictor $A_{ir}$ and rate $\beta$. Maintaining the residual makes one sweep over the factors cost $O(npk)$ arithmetic apart from random number generation. Rebuilding it once per sweep limits the accumulation of rounding errors.

If $v$ is unknown, give it an inverse-gamma prior with density proportional to $v^{-a_0-1}\exp(-b_0/v)$. With the background and factors updated and their priors independent of $v$, the conditional shape and scale become
$$
a_0+np/2,\qquad b_0+\tfrac12\sum_{ij}R_{ij}^2.
$$
Even with fixed reference spectra this common variance can couple the inferences for different rows.

### How much can the background explain?

Treat a row of background values as a column vector $b$. Give each row an independent Gaussian prior of mean zero and precision
$$
Q=\lambda D_2^\top D_2+\rho I_p ,
$$
where $D_2$ takes second differences by channel index. A constant or linear function has zero second differences. The positive ridge precision $\rho$ controls these two directions even at very large $\lambda$. Both precisions are in reciprocal squared intensity units.

With $y$ the row after subtracting the current mixture, the conditional distribution of $b$ has precision $P=Q+I_p/v$ and mean $P^{-1}y/v$. Factor $P=LL^\top$. For independent standard normals in $z$, adding $L^{-\top}z$ to the mean gives the required joint draw, since $L^{-\top}L^{-1}=P^{-1}$. The factor has only two bands below the diagonal. Factoring costs $O(p)$ and can be done once per sweep for all Gaussian rows.

In our three channels $D_2=(1,-2,1)$. The precision in the direction of this row is $6\lambda+\rho$ under the prior. In the constant direction it is $\rho$, giving $\operatorname{Var}(\bar b)=1/(3\rho)$. The reference is constant, so only the row average tells us about $t$. At $\rho=1/3$, integrating out the background doubles the conditional variance of the average from one to two. With the two references the marginal posterior density of the total is now proportional to
$$
t\exp\{-t-(1-t)^2/4\},\qquad t>0.
$$
Its mean is about 1.402. Changing the curvature penalty alone leaves this answer unchanged. Conditional on $t$ and the data the average background has mean $(1-t)/2$. It can be negative, allowing a larger amount to explain the same intensity.

![Two copies of one reference. On the left, the joint density is constant along lines of equal total amount. On the right, integrating over the allocations changes the distribution of the total. The third curve also integrates over the signed background with $\rho=1/3$.](../figures/mixture-uncertainty.png){#fig-mixture-uncertainty fig-alt="Joint posterior contours are parallel lines in the positive quadrant. A single amount has highest density at zero. Two identical references give the total a mode at one. Uncertainty about the background broadens its distribution."}

Here we can check the sampler against one-dimensional integration. Let us also ask how often the total exceeds one unit. The two-reference case without a background gives $\Pr(t>1\mid x)=e^{-1/2}$. For one of the two amounts the tail probability is smaller, since $a_1>1$ requires $u>1/t$. Integrating $(1-1/t)t e^{-t^2/2}$ over $t>1$ gives about 0.209. The code keeps the chain and iteration indices while summing over components.

```python
import itauba
import numpy as np
from scipy.integrate import quad

row = [1., 1., 1.]
for k, lam in [(1, 0), (2, 0), (2, 1)]:
    opts = dict(chains=4, warmup=500, samples=10000, seed=509,
                fixed_variance=3, rate_a=1, baseline_lambda=lam,
                baseline_ridge=1/3)
    fit = itauba.run_model("bayes", [row], components=k,
                           references=[row]*k, options=opts)
    t = np.asarray(fit["a"])[:, :, 0, :].sum(axis=-1)
    V = 2 if lam else 1
    def mass(x):
        return x**(k-1) * np.exp(-x - (1-x)**2/(2*V))
    Z = quad(mass, 0, np.inf)[0]
    exact = quad(mass, 1, np.inf)[0] / Z
    check = itauba.bayes_diagnose((t > 1).astype(float))
    print(exact, check["mean"], check["monte_carlo_se"])
```

The [archived calculation](https://github.com/leomrtns/signal-phylo-book/blob/main/examples/itauba.tsv) used [Itauba 1d8dcf2](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b). Each of four chains discarded 500 sweeps and retained the next 10,000. The table compares the probability by integration with the proportion of draws exceeding one. The last column gives the estimated Monte Carlo standard error (SE) of the Markov chain Monte Carlo (MCMC) estimate. The first column counts the references, with $+B$ indicating a fitted background.

| Fit | Exact | MCMC | SE |
|:---|---:|---:|---:|
| 1 | 0.31731 | 0.31615 | 0.00233 |
| 2 | 0.60653 | 0.60555 | 0.00244 |
| $2+B$ | 0.64568 | 0.64578 | 0.00270 |

All three estimates are within one estimated standard error of the corresponding integral. This checks the calculation in a case where we already know that the allocation remains unidentified. In this implementation setting `baseline_lambda` to zero omits the entire background. A model retaining an independent Gaussian background of precision $\rho$ at every channel would give the third answer for our constant references.

## What if we estimate only the background?

In the previous calculation, a high reading could be due to a larger total amount, a change in the background or observation error. If we have no reference spectra we might instead expect occasional positive peaks without specifying their shapes. Now the distribution of the residual *above* the background matters.

For a [separate fit to the baseline](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/bayes_smoothing.c), take $y$ to be the entire row. Give $b$ prior mean $\mu$ and precision $Q=\lambda K+\rho I_p$. We can take $K=D_2^\top D_2$ or use the integrated squared curvature of the [natural cubic spline](spectral-signals.md#penalising-curvature-on-the-physical-axis) through the values on the physical axis. Stretching the physical axis by a factor $c$ divides each second derivative by $c^2$ and multiplies the integration element by $c$. Preserving the spline penalty requires multiplying $\lambda$ by $c^3$. The index penalty is unchanged.

With independent Gaussian errors of known variance $v$, the posterior precision is again $P=Q+I_p/v$ and the mean is
$$
P^{-1}(Q\mu+y/v).
$$
At zero prior mean this minimises $\|y-b\|^2+v b^\top Qb$. Here increasing $v$ strengthens the penalty relative to the data. We can draw whole curves independently from the posterior, with correlated ordinates within each draw. The separate smoother uses a dense factorisation costing $O(p^3)$ once and $O(p^2)$ per curve. A banded precision in the joint mixture fit is a considerable saving when $p$ is large.

### A two-piece observation density

Let $r=y_j-b_j$ and set $w_+=2\eta$, $w_-=2(1-\eta)$ for $0<\eta<1$. Take the density on each side to be proportional to $\exp\{-w_\pm r^2/(2v)\}$ with the same height at zero. The positive half integrates to $\sqrt{\pi v/(2w_+)}$ before normalisation. The negative half has the corresponding integral with $w_-$. Thus
$$
\Pr(r>0)=
\frac{\sqrt{1-\eta}}{\sqrt{\eta}+\sqrt{1-\eta}}.
$$
At $\eta=0.1$ this is $3/4$. The weight on positive squared errors has a different meaning from the probability of a positive residual. With $\eta<1/2$ the residual mean is positive. The baseline describes the location of maximum density and $v$ is a scale squared. Setting $\eta=1/2$ recovers the Gaussian model.

With the index penalty and $\mu=0$, multiply the negative log posterior by $v$ and drop constants in $b$. This gives
$$
\sum_j c_j(y_j-b_j)^2
+\tfrac12 v\lambda\|D_2 b\|^2
+\tfrac12 v\rho\|b\|^2,
$$
where $c_j=\eta$ for positive residuals and $1-\eta$ otherwise. The posterior mode therefore solves an [asymmetric least squares](spectral-signals.md#paying-for-curvature) problem with a ridge term. To obtain intervals we still need to integrate over the possible curves.

Fix the other ordinates. The conditional prior for $b_j$ has precision $a=Q_{jj}$ and mean
$$
c=\mu_j-\frac{1}{a}\sum_{l\ne j}Q_{jl}(b_l-\mu_l).
$$
For either sign put $d=w_\pm/v$, $h=a+d$ and $m=(ac+dy_j)/h$. Completing the square leaves a normal kernel with mean $m$ and variance $1/h$. For $b_j\le y_j$ use $w_+$ and integrate up to $y_j$. Apart from a factor common to both sides the resulting mass is
$$
h^{-1/2}\exp\left\{-\frac{ad(c-y_j)^2}{2h}\right\}
\Phi\big((y_j-m)\sqrt h\big),
$$
where $\Phi$ is the standard normal cumulative distribution function. For $b_j>y_j$ recompute $d,h,m$ with $w_-$ and reverse the sign of the argument of $\Phi$. Choose the side in proportion to these two masses and draw from its truncated normal. Evaluating both masses on the log scale helps when $y_j$ is far into a tail. Strong smoothing can couple adjacent ordinates so tightly that these scalar updates move the whole curve only slowly.

## What if the references were measured too?

We used the same instrument on two days and suspect that the reference spectrum varied slightly between days. Suppose a calibration error affects all readings on Monday. If we incorrectly draw an independent calibration error for each reading, its contribution to the variance of their average will diminish as the number of readings increases. We need a model for what they share.

For acquisition $g$ let $S_{g,rj}$ denote the intensity per unit amount of component $r$ at channel $j$. In [Itauba's extended model](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/bayes_extended.c) row $i$ uses the spectra of its acquisition $g_i$. Given the supplied reference values $m_{rj}$, the hierarchy is
$$
\begin{aligned}
M_{rj}&\sim N(m_{rj},\tau_0^2),\\
S_{g,rj}\mid M_{rj}&\sim N(M_{rj},\tau^2),\\
X_{ij}&=\sum_r A_{ir}S_{g_i,rj}+B_{ij}+\epsilon_{ij}.
\end{aligned}
$$
The two variances are supplied in squared reference units. Each level has a common variance across acquisitions, components and channels. The shared means are independent across components and channels. Given them, the acquisition deviations are independent. Unlike exponential spectra, these Gaussian spectra can have either sign, as may happen after background subtraction. The amounts remain non-negative, and can be held fixed for calibration.

For independent Gaussian measurement noise, subtract the current background and all other components from column $j$, giving residuals $y_i$. Write $a_i=A_{ir}$. For positive variances, one acquisition ordinate has a normal conditional distribution with precision $H_g$ and mean $q_g/H_g$, where
$$
\begin{aligned}
H_g&=\tau^{-2}+v^{-1}\sum_{i:g_i=g}a_i^2,\\
q_g&=M_{rj}\tau^{-2}+v^{-1}\sum_{i:g_i=g}a_i y_i.
\end{aligned}
$$
Given all $G$ acquisition ordinates, the precision for $M_{rj}$ is $\tau_0^{-2}+G\tau^{-2}$ and its numerator is $m_{rj}\tau_0^{-2}+\tau^{-2}\sum_g S_{g,rj}$. The measurements influence this last update through the acquisition spectra. Adding their likelihood a second time would count them twice.

At $\tau^2=0$ there is just one spectrum for each component, with a single prior centred at $m_{rj}$. Pool all observations for its update. Setting $\tau_0^2=0$ instead fixes the shared mean, leaving variation between acquisitions if $\tau^2>0$. We can also fix individual reference spectra across every acquisition, anchoring their labels and scales.

### Two measurements and three kinds of prediction

Take a single channel, one component, known unit amounts, no background and a single reading per day. The readings are 1 and 3. Let $m=1$ and $v=\tau^2=\tau_0^2=1$. Integrating out each day's $S_g$, the readings are conditionally independent $N(M,2)$ variables. Adding the prior precision one gives
$$
\begin{aligned}
E[M\mid x]&=\frac{1+(1+3)/2}{1+2/2}=1.5,\\
\operatorname{Var}(M\mid x)&=\frac1{1+2/2}=0.5 .
\end{aligned}
$$
Each day has $S_g\mid M,x\sim N((M+x_g)/2,1/2)$. Averaging over $M$ gives means 1.25 and 2.25. Both variances are $1/2+0.5/4=5/8$. Their covariance is $0.5/4=1/8$. As in [predicting a pair of missing traits](traits.md#predicting-a-pair-of-missing-measurements), the shared uncertainty cancels in a contrast. The difference has variance one.

We can now predict the latent intensity and two future readings for a unit amount.

| Quantity | Mean | Variance |
|:---|---:|---:|
| Latent signal on the first day | 1.25 | $5/8$ |
| Another reading on the first day | 1.25 | $13/8$ |
| A reading on a new day | 1.50 | $5/2$ |

In the table we predict measurements on the same scale as the original two readings. The second row adds fresh observation noise. The third row averages over a new acquisition as well, adding both $\tau^2$ and $v$ to the posterior variance of $M$. Itauba's prediction function reconstructs the fitted rows, optionally with new errors. For a new day we must also generate the new spectrum conditional on the shared mean in each draw. If ten measurements will be made on that day, draw its spectrum once.

### A large residual

One reading may be very far from the others. To allow heavy tails, use a separate latent precision $\omega_{ij}$ for every measurement [@lange1989]. In the shape and rate convention,
$$
\begin{aligned}
\omega_{ij}&\sim\operatorname{Gamma}(\nu/2,\nu/2),\\
\epsilon_{ij}\mid\omega_{ij},v&\sim N(0,v/\omega_{ij}).
\end{aligned}
$$
Integrating over the precision gives a Student distribution with fixed $\nu>0$ degrees of freedom and scale $\sqrt v$. For $\nu>2$ the marginal variance is $v\nu/(\nu-2)$, since $E[1/\omega_{ij}]=\nu/(\nu-2)$. At smaller $\nu$ there is no finite variance, and at $\nu\le1$ even the mean is undefined. The noiseless reconstruction is still a location.

For current residual $R_{ij}$, the normal density contributes $\omega_{ij}^{1/2}\exp\{-\omega_{ij}R_{ij}^2/(2v)\}$ to the precision update. The conditional distribution is gamma with shape $(\nu+1)/2$ and rate $(\nu+R_{ij}^2/v)/2$. Its mean is
$$
E[\omega_{ij}\mid\cdot]=\frac{\nu+1}{\nu+R_{ij}^2/v}.
$$
At $\nu=4$ a zero residual gives $5/4$, whereas one of size $6\sqrt v$ gives $1/8$. Use the sampled precisions as weights in the sums of squares and cross-products, including $\sum_{ij}\omega_{ij}R_{ij}^2$ in the noise scale update. Each baseline row now has a different diagonal addition to its precision. A run of small weights in the same channels across many observations might indicate a missing component.

To simulate a fresh reading, draw a fresh precision from its gamma prior. Reusing the small fitted precision would make a large error in the next reading more likely merely because the last one was large. A persistent fault in one channel would require a different sharing assumption.

## What should we summarise across draws?

For each sampled pair of factors form $AS$ before averaging. In a single channel, consider two equally weighted pairs $(a,s)=(1,4)$ and $(4,1)$. Each predicts intensity 4. Multiplying the separate averages gives 6.25. The missing term in the second calculation is $\operatorname{Cov}(a,s)$, equal to $-2.25$ under this two-point distribution.

Free components can exchange labels. The same permutation applied to the columns of $A$ and rows of $S$ leaves $AS$ unchanged. Multiplying one column of $A$ by a positive number and dividing the corresponding row of $S$ by the same number also preserves the likelihood. Exponential priors can favour a scale even when the likelihood does not. A stable reconstruction may coexist with substantial uncertainty about the factors. Before interpreting an individual amount, specify how its scale and identity are anchored.

For a band area or a ratio, calculate the quantity from each complete reconstruction. For example, to predict the [area after background subtraction](spectral-signals.md), use the same draw of the baseline at both ends of every trapezium. Summarise the resulting areas by their empirical quantiles. Taking the limits of a pointwise interval at every channel would ignore dependence between the ordinates.

For $D$ draws of a scalar, [Itauba](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/uncertainty.md) estimates the quantile at probability $q$ by linear interpolation at position $q(D-1)$ in the sorted values, counting from zero. For our two identical references without a background we can check both endpoints of a central 95% credible interval. Integrating $t e^{-t^2/2}$ gives the distribution function $1-e^{-t^2/2}$ for $t\ge0$. Hence
$$
t_q=\sqrt{-2\log(1-q)}.
$$
At $q=0.025$ and $0.975$ the endpoints are about 0.225 and 2.716. A longer simulation will estimate these endpoints more accurately. It will leave the posterior uncertainty about the amount unchanged.

Taking a draw of $B$, subtracting it from the observations and fitting by non-negative least squares gives a distribution of conditional optima. Even for known $B$ the posterior of $A$ has its own dispersion. We used that dispersion to calculate the threshold probabilities above.

### Is the simulation long enough?

Check the scalar that answers the question. For the threshold calculation this is the indicator $\mathbf 1\{t>1\}$. Compare its trace and mean between independent chains. A sampler may frequently change the total while rarely reallocating it between components. Check the fraction $u$ separately if that is of interest. Here its entire posterior is known, so we can even check whether the sampler spends about a tenth of its time in each successive tenth of the unit interval.

The [Itauba diagnostic](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/bayes.c#L248-L331) divides each chain into two halves, omitting the middle draw for an odd number of samples. Let $l$ be the half-chain length, $W$ the mean of the within-half sample variances and $D$ the sample variance of the half-chain means. It uses
$$
\widehat V=\frac{l-1}{l}W+D,\qquad
\widehat R=\sqrt{\widehat V/W}.
$$
If the halves disagree about their means then $D$ can be large. Agreement near one cannot reveal an unexplored region missed by all chains. This ordinary split statistic differs from diagnostics based on ranks and folded deviations [@vehtari2021].

For [effective sample size](bayesian.md#how-accurate-is-a-split-frequency) the implementation sums neighbouring autocorrelation estimates in pairs starting with lags zero and one. It stops at a non-positive pair, limits each positive pair by the previous one and considers at most lag 1,023. If the retained pair sums add to $C$, it divides the number of draws used by $\max(1,2C-1)$ to obtain $N_{\mathrm{eff}}$. The estimated standard error of the simulation mean is $\sqrt{\widehat V/N_{\mathrm{eff}}}$. Dependence extending beyond the lag limit can make the resulting Monte Carlo standard error too small. If the indicator never changes, its within-chain variance vanishes and the diagnostic is undefined. We learn little about a very small tail probability from such a trace.

### How often is the same row selected?

An uncertainty calculation can also precede the choice of reference spectra. Consider three rows with two channels each. Label them $A=(4,1)$, $B=(1,3.8)$ and $C=(3,3)$. Suppose a common instrumental background is either zero or one in both channels, with equal probability. Subtract it and select two rows.

The [orthogonal residual rule](selection.md#determinants-for-experimental-design-and-sampling) used in the automatic target generation process (ATGP) starts at the row furthest from the origin. Before subtraction C wins with squared length 18. A has the larger residual perpendicular to C because $|4-1|>|1-3.8|$. After subtracting one, A wins with squared length 9 and the remaining heights above its horizontal axis are 2.8 and 2. The second choice is now B. Nothing about the pairwise distances has changed. The [centred simplex search](selection.md#convex-hulls-random-projections-and-n-findr) in Itauba projects these rows onto their first principal axis and selects its two extremes, A and B in both cases.

```python
import itauba
import numpy as np

raw = np.array([[4., 1.], [1., 3.8], [3., 3.]])
draws = np.stack([raw, raw - 1])
for rule in ("atgp", "nfindr"):
    out = itauba.extract_ensemble(draws, 2, 3, 2, 2, rule)
    print(rule, out["selection_frequency"].tolist())
```

The frequencies are $(1,1/2,1/2)$ and $(1,1,0)$. They sum to two because precisely two distinct rows are selected on every draw. The [ensemble procedure](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/uncertainty_selection.c) retains row identities and uses the same search settings and seed across draws. Repeat with different seeds to investigate variability due to the search. Our two draws exhaust a stipulated distribution of background corrections. For a bootstrap that changes which specimens occur in each draw we would first have to map indices back to the original specimens and decide how to count repeated selections. Here a frequency of one means the row survived both corrections. We still need independent evidence that the selected row represents a pure component.
