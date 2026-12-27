# Which sources make up a mixture?

We have measured four specimens at two wavelengths. Two of the specimens are pure, one from each source. The other two contain equal amounts of both. Which pair would we send to a colleague who needed a reference spectrum for each source?

| Specimen | Intensities | Blank |
|:---|:---:|:---:|
| U | (3, 1) | (1, 1) |
| V | (1, 3) | (1, 1) |
| L | (1, 1) | (0, 0) |
| H | (7, 7) | (6, 6) |

The two most different spectra by Euclidean distance are L and H. Subtract the [independently measured blanks](spectral-signals.md) and those two spectra become identical. In making this example we used a fraction $t$ from the first source and $1-t$ from the second. With background intensity $b$ we measured
$$
x=t(2,0)+(1-t)(0,2)+b(1,1).
$$
The two pure specimens are U and V. In fact we could have recovered every fraction without the blanks. In the difference $x_1-x_2=4t-2$ the background cancels. We needed to know which comparison to make.

## Which variation do we keep?

Let $X$ have $n$ rows corresponding to specimens and $p$ columns corresponding to channels. After correction, suppose that $k$ sources contribute additively,
$$
X=AS+R,\qquad X_{ij}=\sum_{r=1}^k A_{ir}S_{rj}+R_{ij}.
$$
A row of the $k$ by $p$ matrix $S$ is a source spectrum, also called an *endmember*. If $A_{ir}$ is an amount, $S_{rj}$ is the intensity per unit amount. $R$ is the signed residual. Additivity can fail, for instance if doubling an amount saturates the detector.

If the rows of $A$ are non-negative and sum to one, each noiseless spectrum lies in the convex hull of the rows of $S$. With affinely independent sources this hull is a simplex of dimension $k-1$. To see the dimension bound, subtract the last source from every spectrum. Only the $k-1$ differences from that source remain as predictors. After subtracting the sample mean the rank is still at most $k-1$. If all specimens have the same composition the rank is zero.

**Principal component analysis** (PCA) gives us a way to estimate this subspace. Write $\bar x$ for the row of channel means. With the singular value decomposition
$$
X_c=X-\mathbf 1\bar x=U\operatorname{diag}(s)V^\top,
$$
the scores on axis $j$ are $X_c v_j=s_j u_j$. Projecting on the first $d$ right singular vectors and adding back $\bar x$ gives a reconstruction with sum of squared errors $\sum_{j>d}s_j^2$. Orthogonality separates the errors by discarded axis. The fraction of variation retained is $\sum_{j\le d}s_j^2/\sum_j s_j^2$ for non-constant data. Changing the units of one channel can change the axes.

Before subtraction of the blanks our mean is $(3,3)$ and
$$
X_c^\top X_c=\begin{pmatrix}24&20\\20&24\end{pmatrix}.
$$
The eigenvalues are 44 and 4. The first axis in the direction $(1,1)$ accounts for $44/48\simeq91.7\%$ of the variation. U and V project onto the same point $(2,2)$ in the original coordinates. The entire difference between the pure spectra lies along the discarded axis. Subtracting a *common* blank from all four rows would have no effect on $X_c$. Our blanks vary between rows.

![The two endpoints chosen by N-FINDR are circled. The dashed segments show the projections of the two pure specimens onto the first principal axis before correction. After correction that axis runs along the difference between the sources.](../figures/spectral-vertices.png){#fig-spectral-vertices fig-alt="Before subtraction the first axis joins L to H on the diagonal and U and V project to the same point. After subtraction L and H coincide halfway along the line joining U at (2,0) to V at (0,2)."}

### Selecting observed spectra

For two sources the [N-FINDR volume search](selection.md#convex-hulls-random-projections-and-n-findr) [@Winter1999] in [Itauba](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/analysis_selection.c) chooses the endpoints on the first centred axis. For $k$ sources it compares simplex volumes in $k-1$ score dimensions, replacing one vertex at a time. The returned spectra are the selected input rows with all their channels. Here the search selects L and H before correction, U and V afterwards. If no pure specimen was measured, no choice of rows can supply one.

The [automatic target generation process](selection.md#determinants-for-experimental-design-and-sampling) (ATGP) first chooses H, the longest vector. U and V tie for the largest perpendicular distance from its span. Row order favours U. On the corrected data the first two rows span the plane and ATGP selects both.

The pixel purity index (PPI) counts how often a spectrum is at either extreme of a projection [@Boardman1995]. For 1,000 Gaussian directions in the full PCA coordinates with seed zero, the counts in table order were $(337,331,474,858)$. Each direction contributes twice. After correction we obtain $(1000,1000,0,0)$ since almost every direction separates U and V with the other observations strictly between them. Even an artefact can score highly.

An [iterative variant](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/analysis_extraction.c) of the fast iterative PPI (FIPPI) approach [@chang2006] uses the rows selected by ATGP as directions. Project all observations on each, append any new extrema and repeat until the set stops growing. Along H the smallest projection is that of L. Along U the extremes are again L and H. Using L adds nothing since it is parallel to H. We finish with H, U and L. Asking for two initial rows has produced three candidates.

We can reproduce the change of endpoints and compare the two deterministic searches. Here and below the [numerical results](https://github.com/leomrtns/signal-phylo-book/blob/main/examples/itauba.tsv) use [Itauba 1d8dcf2](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b).

```python
import itauba
import numpy as np

X = np.array([[3., 1.], [1., 3.], [1., 1.], [7., 7.]])
blank = np.array([1., 1., 0., 6.])[:, None]
for rows in (X, X - blank):
    for method in ("nfindr", "atgp", "fippi"):
        out = itauba.run_model(method, rows, components=2)
        print(method, ["UVLH"[i] for i in out["indices"]])
```

### What if the specimens differ in brightness?

An unknown positive gain $g_i$ gives a different geometry. Write $x_i=g_i\sum_r a_{ir}s_r$ without error, with fractions summing to one. Even pure observations from the same source can now be scattered along a ray. If $h_r$ is the sum of the channels of source $r$ and every $h_r>0$, dividing each observed row by its total gives
$$
\frac{x_i}{\sum_j x_{ij}}=
\sum_r \frac{a_{ir}h_r}{\sum_l a_{il}h_l}\,\frac{s_r}{h_r}.
$$
We have removed the gain. We have also changed the fractions. Equal amounts from two sources of totals one and two now have weights $1/3$ and $2/3$.

Vertex component analysis (VCA) uses a related projection [@nascimento2005]. In [Itauba's implementation](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/extraction.md) the high signal-to-noise branch takes the first $k$ *uncentred* singular vector scores $z_i$, treated here as columns. With their mean $u$, put $y_i=z_i/(u^\top z_i)$. Each ray intersects the plane $u^\top y=1$ once if the denominator is positive. The preceding derivation applies with $h_r$ replaced by the projection of source $r$ onto $u$ in score space. A denominator close to zero greatly amplifies noise. Additive backgrounds generally survive the transformation.

The low signal-to-noise branch instead takes the first $k-1$ *centred* scores and appends a constant coordinate, giving $y_i=(z_i^\top/c,1)^\top$ with $c=\max_i\|z_i\|$. The last coordinate lets us represent affine independence by linear independence. In either branch, choose the unused row of greatest absolute projection on a random Gaussian direction orthogonal to the vertices already selected. For the first choice constrain the direction to be orthogonal to the last coordinate axis. Replace that auxiliary axis with the first selected vector and continue.

For automatic selection let $P_y$ be the mean squared row norm and $P_x=\|\bar x\|^2+\sum_{j=1}^k s_j^2/n$ using the *centred* singular values. The implementation compares
$$
10\log_{10}\frac{P_x-(k/p)P_y}{P_y-P_x}
\quad\text{with}\quad 15+10\log_{10}k
$$
in decibels, choosing the low branch below the threshold. When the residual power is numerically zero it reports infinite signal-to-noise ratio. Here $p=k=2$ so there is no remaining dimension in which to measure noise. The high branch selects U and V on the raw data and the low branch selects H and L with seed zero. The automatic choice happens to recover the pure specimens. We have learnt nothing from that power estimate about the size of the background.

### Comparing shapes

For two nonzero spectra the spectral angle is $\arccos c$ radians, where $c=x^\top y/(\|x\|\|y\|)$. Cosine distance is $1-c$. Correlation distance uses the cosine after centring each spectrum separately, which requires non-constant spectra. L and H have angle zero and undefined correlation. Euclidean distance gives $6\sqrt{2}$.

For non-negative spectra with positive totals, form compositions $p$ and $q$ by dividing by their respective totals. Spectral information divergence adds the two directed Kullback–Leibler divergences,
$$
\sum_j (p_j-q_j)\log(p_j/q_j).
$$
Shared zeros contribute zero. A channel positive on only one side makes the divergence infinite. For corrected U and V the angle is $\pi/2$ and the divergence infinite. For fractions of *sources* we can also calculate [entropy](tree-distributions.md), $-\sum_r a_r\log a_r$ in nats, taking $0\log 0=0$. An exactly known equal mixture has entropy $\log 2$ even if we have no uncertainty about its composition.

## How much of each known source?

For one measured row $x$, minimise $\|x-aS\|^2$ over a row of coefficients $a$. Unconstrained least squares (UCLS) projects onto the linear span of the reference spectra. Non-negative least squares (NNLS) projects onto the cone of their non-negative combinations [@lawson1974]. The same constraint arises in [fitting branch lengths](tree-distances.md#estimating-lengths-for-a-proposed-topology). Fully constrained least squares (FCLS) also imposes $\sum_r a_r=1$, often called *closure*, so we project onto the convex hull [@heinz2001].

Take $s_1=(1,0)$, $s_2=(0,2)$ and $x=(2,2)$. Both the unconstrained and non-negative fits reproduce $x$ with amounts $(2,1)$. Normalising them gives $(2/3,1/3)$. Under closure write $a=(t,1-t)$ and $d=s_1-s_2$. Differentiating $\|x-s_2-td\|^2$ gives
$$
\begin{aligned}
\hat t&=\left[\frac{(x-s_2)^\top d}{d^\top d}\right]_0^1,\\
[z]_0^1&=\min(1,\max(0,z)),
\end{aligned}
$$
where we have written individual spectra as columns in the inner products. We obtain $2/5$. At $t=2/3$ the reconstruction is $(2/3,2/3)$ and the squared error is $32/9$. At $t=2/5$ it is $(0.4,1.2)$ and the error falls to $3.2$. Normalising the exact fit makes sense if we allow a common gain of three. Closure alone fixes that gain at one.

```python
import itauba

S = [[1., 0.], [0., 2.]]
for method in ("ucls", "nnls", "fcls"):
    fit = itauba.run_model(method, [[2., 2.], [-.5, 1.5]],
                           references=S)
    print(method, fit["a"].tolist())
```

The second row could have arisen after background subtraction. Its estimates are $(-0.5,0.75)$, $(0,0.75)$ and $(0.1,0.9)$. Here the references are orthogonal, so truncating negative unconstrained amounts at zero happens to give NNLS. With correlated references, changing one coefficient generally requires refitting the others.

Before clipping, with independent errors of common variance $v$, the variance of the two-source estimate is $v/\|d\|^2$. References can look quite different yet be difficult to separate if the difference resembles an unknown background. If we also fit an unrestricted coefficient of a known background shape $h$, project both $x-s_2$ and $d$ perpendicular to $h$ in the formula above. Only $\|d_\perp\|^2$ remains in the denominator. Parallel $d$ and $h$ leave the fraction unidentified. In our first example $d$ and $h$ were orthogonal.

### Searching the faces of the feasible set

For the residual $r=x-aS$ let $c_j=\langle s_j,r\rangle$. Increasing $a_j$ by a small amount $\epsilon$ changes the squared error by $-2\epsilon c_j+O(\epsilon^2)$. At the NNLS optimum $c_j=0$ for every positive coefficient and $c_j\le0$ for the zeros. Under closure we must take $\epsilon$ from some positive coefficient $a_l$. The first-order change becomes $-2\epsilon(c_j-c_l)$. Hence all positive coefficients have a common $c_l$ and none of the inactive ones can exceed it. These conditions suffice by convexity.

[Itauba's active set solver](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/unmix.c#L24-L170) starts NNLS at zero and FCLS at the nearest vertex. Add the inactive coefficient with the greatest violation. Solve the restricted problem by pivoted QR factorisation, eliminating one coefficient under closure as one minus the others. If a candidate $a^*$ has negative entries, move from $a$ towards $a^*$ by the fraction
$$
\min_{j:a^*_j<0}\frac{a_j}{a_j-a^*_j}.
$$
This is the first point at which a coefficient reaches zero. Drop the blocking coefficient and solve again. Check the optimality conditions on reaching a feasible solution of the restricted problem. A tolerance on the change in error or a limit on additions may stop the procedure earlier.

For $q$ active columns a dense QR solve costs $O(pq^2)$, besides testing the correlations with the other references. The fixed-reference implementation requires numerical row rank $k$ in $S$ even under closure. L and H before correction are linearly dependent. They would fail this check although the nearest point on their line segment has unique barycentric coordinates. An observed simplex can pass an extraction criterion and fail the subsequent regression.

## If the reference spectra are unknown

In **multivariate curve resolution by alternating least squares** (MCR-ALS) we estimate both factors [@dejuan2014]. Start with candidate spectra. Holding them fixed, fit one vector of amounts per specimen. Hold those amounts fixed and regress each column of $X$ on the columns of $A$ to estimate the intensities of the sources in that channel. If some spectra are known, keep their rows fixed and subtract their fitted contributions before estimating the free rows. Starting a free row at a reference lets it move in the very first alternation.

In [Itauba's factorisation](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/unmixing.md) we can allow signed factors or require both factors to be non-negative on non-negative data. In a closed fit the amounts use FCLS and the spectra use NNLS. Exact minimisation at each step cannot increase the residual sum of squares (RSS). The joint problem is bilinear and different starts can lead to different solutions. Compare the fitted spectra, residuals and stopping reasons across starts.

Even a global minimum may tell us little about purity. Suppose all the fractions in our two-source experiment were between $1/4$ and $3/4$. Use the spectra at these two limits as new endpoints. A specimen with original fraction $t$ can be reproduced exactly with weight $(t-1/4)/(3/4-1/4)$ on the upper endpoint. Both fits have non-negative fractions summing to one. One calls the limiting specimens pure and the other calls them mixtures. More observations *inside* the same interval cannot settle the question on these constraints alone.

### Controlling scale and roughness

Without closure, multiplying a free spectrum by $c>0$ and dividing its amounts by $c$ preserves the reconstruction. Consider the penalised loss, writing $S_f$ for the free rows and $\|\cdot\|_F^2$ for the sum of squared entries,
$$
\begin{aligned}
J={}&\|X-AS\|_F^2+\lambda_A\|A\|_F^2\\
   &+\lambda_S\|S_f\|_F^2+\gamma\|S_f D_2^\top\|_F^2 .
\end{aligned}
$$
The two ridge penalties contribute terms proportional to $1/c^2$ and $c^2$ for this component. With positive weights and nonzero factors their sum has a finite minimum. Penalising just one side can drive the other to arbitrarily large values. Changing the units of a factor changes the appropriate penalty. To add a ridge term $\lambda\|\beta\|^2$ to a regression, append $\sqrt{\lambda}I$ to its design and zeros to its response.

The [second differences](spectral-signals.md#paying-for-curvature) in $D_2$ act on channel indices. The roughness term couples neighbouring regressions. With $A$ fixed, let $K=D_2^\top D_2$ and take a free entry $S_{rj}$. Half the gradient and half the second derivative along this coordinate are
$$
\begin{aligned}
g&=-A_{\cdot r}^\top R_{\cdot j}+\lambda_S S_{rj}
      +\gamma(SK)_{rj},\\
h&=\|A_{\cdot r}\|^2+\lambda_S+\gamma K_{jj}.
\end{aligned}
$$
For $h>0$ move to $S_{rj}-g/h$, truncating at zero if required. Update the residual immediately and cycle through the free entries. Only five diagonals of $K$ can contribute. This procedure smooths the *sources*, leaving any fixed spectra unchanged.

Take three rows equal to one, two and three times $(1,3,1)$ and initialise the single spectrum at $(1,3,1)$. With no penalties the peak is three times the first ordinate and RSS is zero to numerical precision. With both ridge weights $0.25$ the ratio remains three and RSS rises to about $0.0625$. Adding $\gamma=1$ lowers the ratio to $2.46$ and increases RSS to $1.33$. The [calculation](https://github.com/leomrtns/signal-phylo-book/blob/main/tools/itauba_examples.py) uses the signed residuals to compare reconstruction errors. The objective histories include different penalties.

### One bad channel

Suppose we fit just the amount of a flat unit reference to $(2,2,20)$. Least squares gives eight. If we knew the last channel had failed we could mask it and obtain two. Replacing it by a measured zero would give $4/3$.

Huber's loss [@huber1964], scaled here to equal the squared error near zero, gives another answer,
$$
\rho_\delta(r)=
\begin{cases}
r^2 & |r|\le\delta,\\
2\delta |r|-\delta^2 & |r|>\delta .
\end{cases}
$$
At $\delta=1$ intensity unit, the two small residuals balance the capped contribution of the third when $2(a-2)=1$. The estimate is $2.5$. For each included cell multiply its channel weight by $\min(1,\delta/|r|)$, using one as the multiplier at zero. The resulting weighted quadratic has the same slope at the current residual. Itauba freezes these weights through both factor updates and then evaluates the actual weighted Huber loss. A whole row of excluded measurements supplies no information about its amounts.

### Counting events

If a channel records a count, suppose the cells are conditionally independent Poisson variables with means $\mu_{ij}=(AS)_{ij}+B_{ij}$. All three matrices $A,S,B$ are non-negative and here $B$ is known. Subtracting a known *expected* background cannot remove the variation of the actual background counts. The difference of the log likelihoods at the saturated means $X$ and fitted means $\mu$ is half the deviance,
$$
D=\sum_{ij}\left[\mu_{ij}-X_{ij}
         +X_{ij}\log\frac{X_{ij}}{\mu_{ij}}\right].
$$
A zero count contributes $\mu_{ij}$. A positive count requires a positive mean. The same divergence is defined for fractional non-negative measurements, for which the Poisson probability interpretation no longer applies.

Treat the counts attributable to each source and to the background as independent Poisson counts before observing their sum. Conditional on that sum, the expected count for component $r$ is $X_{ij}A_{ir}S_{rj}/\mu_{ij}$ by multinomial allocation. Summing over channels and dividing by $\sum_j S_{rj}$ gives the next amount. The [multiplicative updates](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/poisson.c) extend the usual non-negative matrix factorisation rule [@lee2001nmf],
$$
\begin{aligned}
A_{ir}&\gets A_{ir}\frac{\sum_j S_{rj}X_{ij}/\mu_{ij}}{\sum_j S_{rj}},\\
S_{rj}&\gets S_{rj}\frac{\sum_i A_{ir}X_{ij}/\mu_{ij}}{\sum_i A_{ir}} .
\end{aligned}
$$
Recompute the means between updates and skip fixed spectral rows. The formulae assume positive denominators and take $0/0$ in a count-to-mean ratio as zero. A zero initial free entry cannot grow by multiplication. Use positive starts wherever a contribution is possible.

With counts $(1,8)$, background $(2,0)$ and fixed spectrum $(1,2)$, the means are $(a+2,2a)$. The likelihood equation is $1/(a+2)+8/a=3$, giving $a=(3+\sqrt{201})/6\simeq2.863$. Subtract the background and use least squares on $(-1,8)$ and we obtain $3$. Truncating that negative observation at zero gives $3.2$. Even the sign of the corrected observation affects the estimate.

## Predicting a concentration from an independent assay

Suppose we know the fractions in our first four specimens from another assay but cannot obtain trustworthy pure reference spectra for future specimens. Can we use the measured spectra to predict a new fraction? The direction explaining most of the spectral variation lost the entire difference of interest. *Partial least squares regression* with one response (PLS1) uses the measured responses when choosing a direction [@geladi1986].

Let $E$ be the column-centred training matrix and $f$ the centred response column. For a unit vector $w$ the sample covariance between $Ew$ and $f$ is $w^\top E^\top f/(n-1)$. By the Cauchy–Schwarz inequality we maximise it by choosing $w$ along $E^\top f$. One step of the nonlinear iterative partial least squares (NIPALS) algorithm gives
$$
\begin{aligned}
w&=E^\top f/\|E^\top f\|,\qquad z=Ew,\\
l&=E^\top z/(z^\top z),\qquad q=f^\top z/(z^\top z),\\
E&\gets E-zl^\top,\qquad f\gets f-zq.
\end{aligned}
$$
Regressing every channel and the response on $z$ leaves both residuals orthogonal to this score. Repeat on the residuals. The number of independent scores is at most $\min(n-1,p)$, and the next covariance can vanish earlier.

To predict for a centred row $x$, we can use the first score $xw$ and then pass $x-(xw)l^\top$ to the remaining steps. If those steps have combined slope $\beta$, the prediction is $(xw)q+[x-(xw)l^\top]\beta$. Starting at zero and working backwards therefore updates $\beta\gets\beta+w(q-l^\top\beta)$. [Itauba](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/src/calibration.c#L142-L155) retains the relative channel scales and adds back the training response mean after prediction.

For the raw U, V, L and H rows with fractions $(1,0,1/2,1/2)$ we have $E^\top f=(1,-1)^\top$. One step suffices to recover $\hat t=1/2+(x_1-x_2)/4$. A new specimen measured as $(5.5,4.5)$ gives $0.75$. If a change of instrument adds one unit to the first channel alone we obtain $1$ for the same specimen. Nothing in the training residuals could reveal that error. Predictions outside $[0,1]$ are also possible.

Keep replicate measurements of a specimen together when [withholding observations](distribution-shift.md#calibrating-a-score-on-held-out-observations). If we intend to predict on a new instrument, withhold whole instruments. Estimate the preprocessing and means in each training fold and use validation folds to select the number of scores. For an independent test set of $m$ specimens report $\sqrt{\sum_i(y_i-\hat y_i)^2/m}$ in response units. Plotting the signed errors against concentration can reveal a failure near one end of the range.

## What proportion of sites came from each tree?

We can construct a mixture in which the reference spectra are probabilities. Take the [binary character calculation](bayesian.md#conditioning-on-a-character) on four distinct, fully observed tips A, B, C and D. Suppose each site independently chooses one of two resolved unrooted trees, $T_1=AB\mid CD$ with probability $\theta$ and $T_2=AC\mid BD$ otherwise. This is a model for variation in genealogy among sites. A posterior probability assigned to a *single* tree shared by all sites answers a different question.

Use the stationary symmetric two-state model. Each of the five edges has known length $-\log(0.8)/2$ expected changes per site, giving probability $0.1$ of ending in the other state. The computational root can be placed at either internal vertex with equal probabilities for its two states. Include constant sites. Group each two-against-two pattern with its complement and put all other patterns in the last category.

| Site pattern | $T_1$ | $T_2$ |
|:---|---:|---:|
| 0011 or 1100 | 0.0802 | 0.0162 |
| 0101 or 1010 | 0.0162 | 0.0802 |
| 0110 or 1001 | 0.0162 | 0.0162 |
| Other | 0.8874 | 0.8874 |

The first entry doubles $0.0401$, the probability of 0011 on $T_1$ after summing over both internal states at both vertices. On $T_2$ the same pattern contributes $0.0081$ before doubling. The third category is possible on either tree even though the corresponding split is absent from both.

Our mixture probabilities for the first two categories are
$$
p_1=0.0162+0.064\theta,\qquad
p_2=0.0802-0.064\theta .
$$
Suppose that out of $N=5000$ sites the counts are $(321,161,81,4437)$. The observed proportions are exactly the mixture at $\theta=0.75$. Now move 40 sites out of the last category, 20 into each of the first two. How much should this change our estimate?

With counts $n_j$ the FCLS projection uses the difference along the line between the two references. Since $p_1-p_2=0.128(\theta-1/2)$ we obtain
$$
\hat\theta_{\mathrm{LS}}=
\left[\frac12+\frac{n_1-n_2}{0.128N}\right]_0^1.
$$
The estimate remains $0.75$. Under multinomial sampling, $p_1+p_2=0.0964$ is fixed. The distribution of $m=n_1+n_2$ therefore contains no information about $\theta$. Conditional on $m$, the first count is binomial with success probability $p_1/0.0964$. Maximising the likelihood for $m>0$ gives
$$
\hat\theta_{\mathrm{ML}}=
\left[\frac{0.0964\,n_1/m-0.0162}{0.064}\right]_0^1.
$$
We have changed $321/482$ to $341/522$, bringing the estimate down to $0.731$. The same excess of 160 sites now occurs among more sites that distinguish the two trees. If $m=0$ the likelihood is flat but the projection would still give $1/2$.

```python
import itauba

trees = [[.0802, .0162, .0162, .8874],
         [.0162, .0802, .0162, .8874]]
for counts in ([321, 161, 81, 4437], [341, 181, 81, 4397]):
    freq = [c / sum(counts) for c in counts]
    fit = itauba.run_model("fcls", [freq], references=trees)
    p1 = .0964 * counts[0] / sum(counts[:2])
    print(fit["a"][0, 0], (p1 - .0162) / .064)
```

We used the equality of the category totals on the two trees. If the lengths differ, retaining only sites in a chosen set can change the mixture weights. Write $r_j$ for the probability that a site generated on $T_j$ is retained. Among retained sites the fraction from $T_1$ becomes $\theta r_1/[\theta r_1+(1-\theta)r_2]$. This is the same reweighting we obtained by normalising spectra of unequal brightness.

No rearrangement of the columns changes either estimate here. A run of 321 consecutive copies of one pattern could have very different implications in a [model with breakpoints](mosaics.md#a-mosaic-we-can-enumerate). Even under independence, inferring branch lengths from the same alignment would make the reference probabilities uncertain. The [next chapter](mixture-uncertainty.md) examines what happens when we propagate uncertainty in the references and background through to the amounts.
