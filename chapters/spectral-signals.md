# How much of a peak is signal?

Suppose that at seven equally spaced channels we measured the intensities $(1,2,5,8,5,2,1)$. The peak rises seven units above the endpoints. We also ran a blank, measuring the background alone, and obtained $(1,2,3,4,3,2,1)$. Now we might say the peak height is four. How closely could we have estimated that height without the blank?

Write $y_j=b_j+s_j+e_j$ for the intensity at coordinate $t_j$. Here $b$ represents the background, $s$ the contribution of interest and $e$ measurement error. Any curve we add to $b$ and subtract from $s$ leaves the same prediction. Both contributions could be non-negative with a single maximum and we would still have a choice between a broad and a narrow peak. We need some information about how the measurements were made.

Take the blank to be the true background for this calculation, with no measurement error. Suppose the channels are one nanometre apart. With straight lines between observations, the signed area for $n$ channel values of a curve $f$ is
$$
A(f)=\sum_{j=0}^{n-2}(t_{j+1}-t_j)\frac{f_j+f_{j+1}}{2}.
$$
The observed area is 23 and that of the blank is 15, leaving 8 intensity units times nanometres. If our interest is in the abundance of a component with a known spectrum, errors elsewhere on the curve can matter as much as an error at the maximum.

## What does subtraction leave behind?

First put the blank aside. A **rubberband** baseline joins successive points on the lower convex hull of the measured pairs $(t_j,y_j)$. In increasing order of coordinate, append a point and discard the middle of the last three whenever it lies on or above the chord between the other two. Repeat until the slopes increase. Each point can be appended and removed at most once. The two endpoints here define a horizontal line at one. The corrected area is $23-6=17$. Even with noiseless measurements, any concave rise in the background between these endpoints will contribute to the apparent peak.

A **morphological opening** takes the minimum in a moving window and then the maximum of those minima in a window of the same size. With a width of five and windows truncated at the ends, the minima are $(1,1,1,2,1,1,1)$. The second pass gives $(1,2,2,2,2,2,1)$. Subtraction leaves a height of six and area 12. Here we specified a width in samples. On a non-uniform grid the same window can cover quite different physical intervals.

A third choice is to fit a low-degree polynomial in the physical coordinate. In [Itauba's clipping procedure](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/signal_baseline.c#L287-L340) the first fit uses all the measured values. If the current fit is $b$, the next regression has targets $\min(y_j,b_j)$. With just an intercept we start at $24/7$ and the next mean is $(6+3\times24/7)/7=114/49$. In the limit only the lowest level remains. Increasing the degree allows a curved background, including one that follows part of a broad peak.

### Paying for curvature

We can favour slowly varying backgrounds without choosing a polynomial degree. Let $(Db)_j=b_j-2b_{j+1}+b_{j+2}$, the change in slope per channel on a unit grid. **Asymmetric least squares** (AsLS) gives less weight to measurements above the baseline [@eilers2005]. With $0<p<1/2$ and $\lambda>0$ minimise
$$
\begin{aligned}
Q(b)&=\sum_j \rho_p(y_j-b_j)+\lambda\|Db\|^2,\\
\rho_p(r)&=\begin{cases}
p r^2 & r>0,\\
(1-p)r^2 & r\leq0.
\end{cases}
\end{aligned}
$$
For a given set of signs let $W$ contain the corresponding weights on the diagonal and zeros elsewhere. Differentiating the quadratic gives
$$
(W+\lambda D^\top D)b=Wy.
$$
The data term is strictly convex and the penalty is convex. The derivative of either branch of $\rho_p$ is zero at the join. A solution reproducing its assigned signs is therefore the unique minimum. We can start with equal weights and update them after each solve. This argument checks the answer once the signs agree. It does not guarantee that every intermediate step reduces $Q$.

For our seven measurements take $\lambda=1$ and $p=0.1$. The following dense calculation makes the dependence of the weights on the residuals explicit.

```python
import numpy as np

y = np.array([1., 2., 5., 8., 5., 2., 1.])
D = np.diff(np.eye(len(y)), n=2, axis=0)
w = np.ones_like(y)
for _ in range(20):
    b = np.linalg.solve(np.diag(w) + D.T @ D, w*y)
    new = np.where(y > b, 0.1, 0.9)
    if np.array_equal(new, w):
        break
    w = new
else:
    raise ArithmeticError("Signs still changing")

r = y - b
print(r[3], r[1:-1].sum() + (r[0] + r[-1])/2)
```

![Three backgrounds for the same seven measurements and the residuals after subtraction. The blank gives the known background in this example. The lower hull and asymmetric least squares use only the measured row.](../figures/spectral-background.png){#fig-spectral-background fig-alt="The measured peak reaches eight. At its centre the blank reaches four, the lower hull one and the asymmetric fit about 3.60. After subtraction the heights are four, seven and about 4.40 respectively. The asymmetric fit leaves negative values towards the ends."}

The fitted peak height is 4.401, a little too high, while the signed area is 7.263, a little too low. Clipping the negative residuals at zero raises the area to 7.977. The close agreement with eight is fortuitous. Even for a known background, zero signal and centred Gaussian errors of standard deviation $\sigma$, replacing negative values by zero gives expected intensity $\sigma/\sqrt{2\pi}$ per channel.

We can check a fit without knowing the background. Both the constant vector and the vector of channel indices $j$ lie in the null space of $D$. Premultiplying the fitted equations by each in turn gives $\sum_j w_j r_j=0$ and $\sum_j j w_j r_j=0$. In particular, with $p=0.1$ the sum of positive residuals must be nine times the sum of the magnitudes of negative residuals. This constraint concerns sums over samples, with both endpoints counted in full. It places no such requirement on the physical areas.

### How much weight should a peak receive?

With AsLS a tiny positive residual and a high peak receive the same weight. **Asymmetrically reweighted penalised least squares** (arPLS) estimates a noise scale from the part of the row below the current background [@baek2015]. Let $m$ and $s>0$ be the mean and sample standard deviation of the strictly negative residuals. The next weight is
$$
w_j=\left[1+\exp\{2(r_j+m)/s-4\}\right]^{-1}.
$$
A residual $2s-m$ has weight one half. Smaller positive residuals can retain nearly full weight. A broad trough that we ought to model as signal will also contribute to this estimate of noise.

**Adaptive iteratively reweighted penalised least squares** (airPLS) [@zhang2010airpls] uses $a=\sum_{r_j<0}|r_j|$. For $a>0$ at pass $k$ the next interior weight is $\exp(k|r_j|/a)$ for a negative residual and zero otherwise. In [Itauba's implementation](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/signal_baseline.c#L182-L222) both endpoints receive $\exp(-kq/a)$, where $q$ is the smallest magnitude among the negative residuals. The endpoints help anchor the two unpenalised directions. Dividing both weights and penalty by the same factor controls overflow without changing the solution.

For all three methods, each row of $D$ involves only three successive channels. The resulting system has five diagonals, allowing linear work and storage in the number of channels per pass. Their stopping rules differ. With the usual relative tolerances Itauba checks the change in fitted values for AsLS, the change in weights for arPLS and $a/\sum_j|y_j|$ for airPLS. Adding a constant can change the last denominator even when the residuals at each pass stay the same. Inspect the reason for stopping. A returned curve can be the last usable iterate after an iteration limit or a numerical failure.

## Changing the grid

For a smooth curve observed at spacing $h$, a second difference approximates $h^2 b''$ at the middle coordinate. Over a fixed interval, $\sum_j(Db)_j^2$ therefore approximates $h^3\int (b'')^2$. A sum of squared residuals with fixed weights per sample scales approximately as $h^{-1}$ for the same underlying residual curve. To keep the relative penalty comparable when halving $h$, multiply the index penalty $\lambda$ by about 16. This scaling compares discretisations of a curve. It does not account for a change in instrument resolution or for additional independent information.

Linear interpolation to a common grid can create apparent replication. For neighbouring measurements with independent errors of variance $v$, the interpolated midpoint has error variance $v/2$ and covariance $v/2$ with each neighbour. In general, for an interpolation matrix $A$ and error covariance $C$, the new covariance is $ACA^\top$. Doubling the number of rows of $A$ cannot increase its rank beyond the number of original channels. Keep the grid inside the measured interval.

### Derivatives and local fits

The adjacent difference $y_{j+1}-y_j$ removes a constant offset. Its units are still intensity. To estimate a derivative divide by $t_{j+1}-t_j$. Under the same independent errors, successive unscaled differences have variance $2v$ and covariance $-v$ because one measurement appears with opposite signs. At small spacings even weak noise can obscure a derivative.

A Savitzky–Golay filter fits a local polynomial to a window of equally spaced points [@savitzky1964]. In a window centred at $t_j$, fit $c_0+c_1u+c_2u^2$ with $u=(t-t_j)/h$. For five observations at $u=-2,-1,0,1,2$, the odd column is orthogonal to the others. The equations for the intercept and quadratic coefficient are
$$
\begin{pmatrix}5&10\\10&34\end{pmatrix}
\begin{pmatrix}c_0\\c_2\end{pmatrix}
=\begin{pmatrix}\sum y\\\sum u^2y\end{pmatrix}.
$$
Solving gives smoothing weights $(-3,12,17,12,-3)/35$ for $c_0$. At the central channel of our spectrum the estimate is $244/35\simeq6.97$. The derivative estimate is $\sum uy/(10h)$ and has noise variance $v/(10h^2)$. A two-point forward difference has variance $2v/h^2$ but spans a much narrower interval and estimates the slope at a different location. A narrow real peak can lose height even with zero noise. At the ends Itauba evaluates a polynomial fitted to the nearest complete window. The central weights no longer apply.

For an uneven grid, locally weighted regression (LOWESS) [@cleveland1979] fits a line near each coordinate. Take a fixed number of nearest samples, including the target. Let $h_j$ be the largest distance from $t_j$ among them and put $u_l=(t_l-t_j)/h_j$. Minimise
$$
\sum_l (1-|u_l|^3)^3\,r_l(y_l-a-bu_l)^2
$$
over the neighbourhood and retain $a$. The farthest point has weight zero. With only two points including the target, the result can simply reproduce the observation. In a robust fit start with $r_l=1$. After each pass let $e_l$ be the residual at each target and set $s=6\,\operatorname{median}_l|e_l|$. For $s>0$ the new factors are $(1-(e_l/s)^2)^2$ inside $|e_l|<s$ and zero outside. The same reduction in the influence of isolated measurements that helps estimate a trend can hide a narrow peak.

### A spike or a narrow peak?

In [Itauba's spike detector](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/signal.c#L156-L218), the local reference is a running median. The noise scale is approximately $1.4826\,\operatorname{MAD}(\Delta y)/\sqrt2$, with a small positive floor. The median absolute deviation (MAD) is taken about the median of the differences. The factor 1.4826 converts a Gaussian population MAD to a standard deviation and the $\sqrt2$ accounts for differencing independent errors of equal variance.

A short run sufficiently far above the median and bracketed by unflagged values is replaced by interpolation. In $(1,1,1,8,1,1,1)$ the MAD of the differences is zero. The default five-point median and six-scale threshold flag the centre and the repaired row is constant. We would get exactly the same result if the eight came from a genuine spectral line. Retain the mask of repairs and compare independent acquisitions before interpreting an absence.

### Penalising curvature on the physical axis

For a natural cubic smoothing spline [@reinsch1967] minimise
$$
\sum_j w_j\{y_j-f(t_j)\}^2+\lambda\int\{f''(t)\}^2\,dt
$$
over the measured interval, with positive weights. The second derivative is zero at the endpoints and linear between successive knots. With dimensionless weights, changing coordinates from $t$ to $ct$ for $c>0$ divides the integral by $c^3$. Multiply $\lambda$ by $c^3$ to preserve the fit. This is a change of units with the same observations.

Write $f$ also for the vector of fitted values and $h_j=t_{j+1}-t_j$. Let column $j$ of $Q$ contain three entries starting at row $j$,
$$
\left(\frac1{h_j},-\frac1{h_j}-\frac1{h_{j+1}},
      \frac1{h_{j+1}}\right)^\top .
$$
Then $(Q^\top f)_j$ is the change between successive secant slopes. For the vector $m$ of interior second derivatives, matching first derivatives at the knots gives $Rm=Q^\top f$, where $R$ is symmetric tridiagonal with diagonal $(h_j+h_{j+1})/3$ and upper diagonal $h_{j+1}/6$. Integrating the square of a linear function with endpoint values $a,b$ over length $h$ gives $h(a^2+ab+b^2)/3$. Summing the intervals gives $m^\top Rm=f^\top QR^{-1}Q^\top f$.

Put the weights on the diagonal of $W$. Differentiate with respect to $f$ and substitute $m=R^{-1}Q^\top f$. The stationarity equations give
$$
\begin{aligned}
f&=y-\lambda W^{-1}Qm,\\
(R+\lambda Q^\top W^{-1}Q)m&=Q^\top y.
\end{aligned}
$$
Solve the second equation first. The matrix is pentadiagonal and its factorisation can be reused across spectra with common grid, weights and penalty. Forming the dense curvature matrix instead takes quadratic storage.

For $(0,1,0)$ on a unit grid with unit weights and $\lambda=1$, $Q=(1,-2,1)^\top$ and $R=2/3$. The single interior second derivative is $-2/(2/3+6)=-0.3$, giving fitted values $(0.3,0.4,0.3)$. These are estimates of the signal if the peak is a feature to be smoothed. If we regard the fit as background, the corrected signal becomes $(-0.3,0.6,-0.3)$. For the uncertainty associated with this choice see [Bayesian smoothing](mixture-uncertainty.md#what-if-we-estimate-only-the-background).

## What can a second spectrum tell us?

Our blank gave information that no single-spectrum smoother had. Suppose it too was measured with error. If two observations share the *same* estimated blank, independent errors of variance $v$ on each original measurement and variance $v_b$ on the blank give
$$
\begin{aligned}
\operatorname{Var}(Y_i-B)&=v+v_b,\\
\operatorname{Cov}(Y_i-B,Y_l-B)&=v_b,\quad i\ne l.
\end{aligned}
$$
At a given channel, the mean of $n$ corrected rows has variance $v/n+v_b$. The difference between any two has variance $2v$. As with [random effects in repeated measurements](mixed-models.md), a term we can remove by taking a contrast can still contribute substantial uncertainty about the overall level.

With several blanks at different positions we could instead subtract a weighted mean of neighbouring blanks. For positions at distances one and three, weights proportional to inverse distance give fractions $3/4$ and $1/4$. Independent blank errors of equal variance $v_b$ contribute $5v_b/8$. Equal weights would contribute only $v_b/2$ but could give greater bias if the background varies across the sample. A blank used to predict itself at zero distance can have an identically zero residual. Leave it out when estimating prediction error.

If no blanks are available, subtracting a low percentile across rows at each channel assumes that some observations contain little signal there. A component common to all specimens can disappear. A different assumption is that the data have row effects $a_i$, channel effects $c_j$ and residuals $e_{ij}$,
$$
Y_{ij}=a_i+c_j+e_{ij}.
$$
Median polish alternately subtracts row and column medians of the residuals, accumulating the effects removed. Each subtraction minimises a sum of absolute residuals with the other effects held fixed. Adding a constant to every $a_i$ and subtracting it from every $c_j$ changes no prediction. The common spectral pattern, including any common peak, can end up among the channel effects.

### Multiplicative effects and reference spectra

Suppose two runs differ mainly because the second detector has twice the gain of the first. Dividing each row by its sum, mean, Euclidean norm or trapezoidal area removes a positive multiplicative factor when the divisor is non-zero. The same operation would remove a doubling of concentration in a single-component linear response. After subtraction, signed sums and areas can be close to zero even for substantial signals. Dividing by them can amplify errors or reverse the sign of a peak.

Subtracting the minimum removes a constant offset if the signal really reaches zero. Dividing the result by the range removes the scale too. Standardising a row by subtracting its mean and dividing by its population standard deviation also removes location and scale. For two non-constant rows of length $n$ thus standardised, the squared Euclidean distance is $2n(1-\rho)$, where $\rho$ is their Pearson correlation. Normalisation can therefore change which spectra will appear to be [neighbours](neighbours.md).

In extended multiplicative signal correction (EMSC) [@martens1991], fit each row to a reference spectrum $r$ and an additive polynomial in a scaled coordinate $u$,
$$
\begin{aligned}
y_j&=a r_j+\sum_{k=0}^d c_k u_j^k+e_j,\\
u_j&=2\frac{t_j-t_0}{t_{n-1}-t_0}-1.
\end{aligned}
$$
Subtract the fitted polynomial and divide by $\hat a$. For $r=(0,1,0)$ on a unit grid, the row $(2,6,4)$ equals $3r+3+u$. A linear additive term gives the corrected row $(0,1,0)$. Allowing a quadratic background here makes the gain unidentifiable since $r_j=1-u_j^2$. Near dependence also matters. If $P$ projects orthogonally onto the polynomial columns, independent errors with variance $v$ give
$$
\operatorname{Var}(\hat a\mid r)=\frac{v}{\|(I-P)r\|^2}
$$
for a fixed reference outside that space. Only the part of the reference left after polynomial regression tells us about the gain. [Itauba](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/signal_background.c#L34-L74) can use the mean spectrum as the reference. For a prediction study, estimate that mean on the training rows alone and retain it for new observations.

## Following a peak through time

Suppose we return to the same specimen on three equally spaced occasions. We can now smooth in two directions. Within each spectrum the columns are ordered by wavelength. Across spectra the rows are ordered by elapsed time. A broad peak in one direction can change abruptly in the other.

As a preliminary check on a longer series, compare rows $h$ steps apart. For a single channel observed at all $n$ times, [Itauba](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/analysis_timeseries.c) uses the sample autocorrelation
$$
\hat\rho(h)=
\frac{\sum_{i=1}^{n-h}(y_i-\bar y)(y_{i+h}-\bar y)}
{\sum_{i=1}^n (y_i-\bar y)^2}.
$$
The numerator has fewer terms as $h$ increases. For $(1,1,3,3)$ at lag one the products are $1,-1,1$, giving $1/4$. Permuting to $(1,3,1,3)$ gives $-3/4$. Averaging consecutive pairs of readings gives $(1,3)$ in the first case and $(2,2)$ in the second. The latter series has lost all variation and its autocorrelation is undefined. For whole spectra we can average the distance between rows over the $n-h$ pairs, choosing a [distance sensitive to the changes of interest](unmixing.md#comparing-shapes). Interpreting a lag as a fixed elapsed time requires a regular grid.

Return to our three visits and take just the central channel. Assume the background is known and the first corrected measurement is four, the second missing and the third nine. Linear interpolation gives 6.5 at the missing occasion. What if we think the peak height itself was measured imprecisely?

### Filtering a latent state

Let $z_t$ be the unobserved state at occasion $t$ and $y_t$ the measurement vector at that time. In a linear Gaussian state space model,
$$
\begin{aligned}
z_0&\sim N(m_0^-,P_0^-),\\
z_{t+1}&=F_tz_t+u_t,\quad u_t\sim N(0,Q_t),\\
y_t&=H_tz_t+e_t,\quad e_t\sim N(0,R_t).
\end{aligned}
$$
The initial state and all the errors are mutually independent. $Q_t$ describes variation between occasions, $R_t$ variation in measurement. The [Kalman filter](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/kalman.c#L266-L386) conditions on observations through the current occasion [@kalman1960]. Given a predicted state with mean $m_t^-$ and covariance $P_t^-$, define the **innovation**, its covariance and the gain by
$$
\begin{aligned}
v_t&=y_t-H_tm_t^-,\\
V_t&=H_tP_t^-H_t^\top+R_t,\\
K_t&=P_t^-H_t^\top V_t^{-1}.
\end{aligned}
$$
The factor $P_t^-H_t^\top$ is the covariance of the state with the innovation. Gaussian conditioning gives $m_t=m_t^-+K_tv_t$. The error after updating is $(I-K_tH_t)(z_t-m_t^-)-K_te_t$. Taking the covariance of these independent contributions gives the Joseph form of the update,
$$
\begin{aligned}
B_t&=I-K_tH_t,\\
P_t&=B_tP_t^-B_t^\top+K_tR_tK_t^\top.
\end{aligned}
$$
This sum avoids the cancellation possible when subtracting nearly equal covariance matrices. The next prediction has mean $F_tm_t$ and covariance $F_tP_tF_t^\top+Q_t$.

For ignorable missing measurements retain just the observed coordinates of $y_t$, the corresponding rows of $H_t$ and the corresponding principal submatrix of $R_t$. If the whole row is missing the filtered distribution equals the prediction. Otherwise the contribution of $p_t$ observed coordinates to the log likelihood is
$$
-\tfrac12\{p_t\log(2\pi)+\log|V_t|+v_t^\top V_t^{-1}v_t\}.
$$
Summing these terms integrates out the latent trajectory by the chain rule. Cholesky factorisation of $V_t$ supplies both the determinant and the solves. Itauba takes the dynamics and noise scales as given, with positive definite measurement covariances. A deterministic transition with zero process variance is allowed. We can compare their predictive likelihoods or estimate them separately.

For our three occasions let $F=H=1$ and $Q=R=P_0^-=1$, with $m_0^-=0$. The units of the three variances are squared intensity. Observing four with gain $1/2$ gives mean two and variance $1/2$. At the missing occasion the variance rises to $3/2$, then to $5/2$ before the final observation. The last gain is $5/7$, giving mean $2+(5/7)(9-2)=7$ and variance $5/7$.

### Using the last observation to revise the first

To estimate the missing height using all three occasions, condition the state at $t$ on the next state. Their cross-covariance given observations through $t$ is $P_tF_t^\top$. Given $z_{t+1}$ the later observations supply no further information about $z_t$. Thus the conditional mean and variance are
$$
\begin{aligned}
J_t&=P_tF_t^\top(P_{t+1}^-)^+,\\
m_{t\mid t+1}&=m_t+J_t(z_{t+1}-m_{t+1}^-),\\
C_{t\mid t+1}&=P_t-J_tP_{t+1}^-J_t^\top.
\end{aligned}
$$
The superscript $+$ denotes the pseudoinverse, needed if some state directions are deterministic. Starting from the last filtered distribution, average this conditional law over the smoothed next state. The Rauch–Tung–Striebel recursions [@rauch1965] follow from total expectation and variance,
$$
\begin{aligned}
m_t^s&=m_t+J_t(m_{t+1}^s-m_{t+1}^-),\\
P_t^s&=C_{t\mid t+1}+J_t P_{t+1}^s J_t^\top .
\end{aligned}
$$
Here $J_1=3/5$ and $J_0=1/3$. The smoothed height at the missing occasion is $2+(3/5)(7-2)=5$. The first height becomes three. Both measured values were uncertain and the initial distribution favoured values near zero. The following calculation uses [Itauba](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b) with zero as a placeholder excluded by the observation mask.

```python
import itauba
import numpy as np

one = [[1.0]]
model = dict(initial_mean=[0.], initial_covariance=one,
             transition=one, process_covariance=one,
             observation=one, measurement_covariance=one)
fit = itauba.run_model("kalman", [[4.], [0.], [9.]],
                       observed=[[1], [0], [1]], model=model)
post = itauba.kalman_smooth(fit)
print(np.asarray(post["mean"]).ravel())        # 3, 5, 7
print(7*np.asarray(post["covariance"]).ravel())  # 3, 6, 5
```

The variance $6/7$ at the missing occasion describes the state. A fresh reading there has variance $6/7+1$. To simulate a trajectory, draw the last state and then draw each preceding state from the conditional Gaussian above. The covariance of the first and last states is $J_0J_1P_2^s=1/7$. Hence the variance of the change is $(3+5-2)/7=6/7$. Drawing independently from the smoothed marginals would give $8/7$. The same difficulty arose when [predicting two missing species](traits.md#predicting-a-pair-of-missing-measurements).

With the whole spectrum available at each occasion, we could put one reference spectrum in each column of $H_t$ and use the state to represent their contributions. Extra columns can represent the background. The Gaussian state allows signed values. If a contribution must be positive or the contributions must sum to one, the [constraints in a mixture model](unmixing.md) require separate consideration. For a random walk over unequal intervals $\delta_t$, use $Q_t=\delta_t Q$ with $Q$ a variance rate. This is the same accumulation of variance as in a Brownian trait along a path. On a branching phylogeny we [combine information from all daughters](mixed-models.md#eliminating-a-tree-of-random-effects) before passing it towards the root. Ordering the tips as successive observations of one walk would change the covariance.

### When a large innovation might be a measurement error

A Gaussian filter gives a tenfold larger change in the mean for a tenfold larger innovation at fixed gain. If occasional readings are grossly in error, keep the Gaussian dynamics but give the measurement errors a multivariate Student distribution with $\nu$ degrees of freedom and scale matrix $R_t$. For residual $e=y_t-H_t z$ and $d^2=e^\top R_t^{-1}e$, the part of the log likelihood depending on $z$ is
$$
-\frac{\nu+p_t}{2}\log(1+d^2/\nu).
$$
For one channel with unit scale and $\nu=4$, a residual of six costs $2.5\log(10)\simeq5.76$ log units relative to zero, compared with 18 under a Gaussian of variance one. The comparison holds the scale fixed. For $\nu>2$ the Student covariance is $\nu R_t/(\nu-2)$. Matching the variance to one here would require scale matrix $1/2$.

This law can be obtained by dividing the Gaussian measurement covariance by a random precision with Gamma shape and rate both $\nu/2$. One precision is shared across the observed channels on the occasion. Conditional on a proposed state and its residual, the precision has mean $(\nu+p_t)/(\nu+d^2)$. An extreme error in one channel can thus reduce the influence of the entire row. For [isolated channel errors](mixture-uncertainty.md#a-large-residual) we can instead give each channel its own precision.

Gaussian conditioning alone no longer gives the filtering distribution. [Itauba's bootstrap particle filter](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/kalman.c#L686-L823) draws states from the initial distribution or propagates them by their Gaussian transitions. Multiply each incoming weight by the Student likelihood. The sum of these products, using normalised incoming weights and the full likelihood constants, estimates the predictive density. Divide each product by that sum and use the resulting weights to average over particle states. If $1/\sum_i w_i^2$ for the updated weights falls below a chosen fraction of the particle count, the filter resamples systematically before the next transition. Compare several seeds and population sizes as in [sequential Monte Carlo](sequential.md).

A persistent rise in the peak may reflect a genuine change in the specimen. Increasing the process variance makes such changes more plausible. Giving measurement errors heavier tails makes an isolated reading easier to discount. The next measurement can help distinguish these explanations, just as an independently measured blank can help distinguish a broad peak from its background.
