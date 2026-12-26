# Calibration and distribution changes

How surprising is an observation under a given reference population? How different are the populations sampled in two surveys? The first question can be answered with ranks of individual scores. For the second, a change in the abundance of familiar groups may be the only signal.

## Calibrating a score on held-out observations

Suppose a score $s(x)$ increases with unusualness and its training is complete. Reserve $m$ exchangeable calibration observations with scores $s_i$. For a future observation with score $s_*$, the split conformal $p$-value counts calibration scores at least as large as the new score [@Bates2023].
$$
p_*=\frac{1+\#\{i:s_i\ge s_*\}}{m+1}.
$$
Under exchangeability conditional on the training process, the position of the future observation among all $m+1$ is uniform after random tie-breaking. Counting every tie against rejection gives a conservative tail. With four calibration scores $(1,2,2,5)$ a query scoring 2 receives $4/5$, and a query scoring 20 receives $1/5$. At least 99 calibration observations are needed even to attain 0.01. Sharing a calibration set across many future queries induces dependence. A marginal false-alarm bound does not specify the chance of at least one alarm over an entire stream.

If the same calibration observations were used to choose the most favourable neighbourhood size or projection, the rank argument no longer applies directly. Keep model selection separate. A grouped or temporal design may require different exchangeability units. A Pareto fit to a far tail can extrapolate beyond attainable empirical ranks, but introduces a distributional assumption and threshold sensitivity. It is a distinct choice from a split conformal guarantee.

## Two samples and out-of-distribution detection

For empirical distribution functions $F,G$ on a line, compare the Kolmogorov–Smirnov statistic $D_\mathrm{KS}$, the first Wasserstein distance $W_1$ and the energy statistic $\mathcal E$.
$$
\begin{gathered}
D_\mathrm{KS}=\sup_t|F(t)-G(t)|,\\
W_1=\int|F-G|\,dt,\\
\mathcal E=2\int(F-G)^2\,dt.
\end{gathered}
$$
The first measures the largest cumulative proportion difference. The second measures the transport cost in original units. The third emphasises intervals with larger discrepancies. Sort and merge all distinct values. At each step integrate the old gap across the preceding interval, then advance both empirical functions across all ties before measuring a new maximum. For samples $(0,2)$ and $(1,2,3)$ the three successive unit intervals have absolute gaps $1/2,1/6,1/3$. The three answers are $1/2,1,7/9$.

The energy statistic extends to objects with a suitable dissimilarity $d$. Take independent observations $X$ and $Y$ from distributions $P$ and $Q$, respectively [@Szekely2013].
$$
\begin{gathered}
\mathcal E(P,Q)=2E\,d(X,Y)\\
{}-E\,d(X,X')-E\,d(Y,Y').
\end{gathered}
$$
Primes denote independent replicates. On the line, expand $|x-y|$ as the integral of the squared difference of the indicators $\mathbf1\{x\le t\}$ and $\mathbf1\{y\le t\}$. Independence cancels the within-sample terms and gives the integrated formula above. A distance of negative type yields non-negativity. Strong negative type is needed for separation of all distributions under suitable moment conditions. Squared Euclidean distance gives only $2\|\mu_X-\mu_Y\|^2$, so equal means can conceal a severe change. For distributions over phylogenies, verify properties of the chosen metric before relying on a zero discrepancy to establish equality.

Squared maximum mean discrepancy (MMD) uses $E k(X,X')+E k(Y,Y')-2E k(X,Y)$. In a reproducing kernel Hilbert space this is the squared distance between expected feature vectors [@Gretton2012]. A Gaussian kernel $k(x,y)=\exp[-\|x-y\|^2/(2h^2)]$ is characteristic on Euclidean data. Its bandwidth governs power at the finite sample size. A linear kernel detects mean differences. Kernel $k(x,y)=[d(x,o)+d(y,o)-d(x,y)]/2$ for a negative-type distance converts energy to twice the corresponding squared MMD. The arbitrary origin $o$ cancels in the contrast [@Sejdinovic2013].

The empirical V statistic uses all within-group pairs including diagonal entries and denominators $n^2,m^2$. The U statistic omits self and uses $n(n-1),m(m-1)$. The latter is unbiased for independent draws and can be negative. Clipping it changes its expectation. Under either definition an exact generic calculation takes quadratic pair evaluations but constant extra storage. Faster alternatives include block averages, incomplete pair samples and explicit feature approximations. With forest proximities compute each tree's two empirical leaf-frequency vectors and average their squared differences. This computes the V statistic in time proportional to the number of observations times the number of trees, without constructing a kernel matrix. For a statistical test, a learned kernel needs independent fitting or a permutation design respecting its training.

A classifier two-sample procedure labels observations by source and evaluates prediction on independent data [@LopezPaz2017]. Equal prior frequencies give chance accuracy one half under identical distributions. With equal prior probabilities, the best attainable population accuracy is $(1+\operatorname{TV}(P,Q))/2$, where total variation $\operatorname{TV}(P,Q)=\sup_A|P(A)-Q(A)|$ measures the largest probability difference over measurable sets. To see this, predict source $P$ on $A$ and source $Q$ elsewhere. The accuracy is $[P(A)+1-Q(A)]/2$. Maximising over $A$ gives the stated result. A weak classifier can be at chance even for distinct distributions. Source-specific preprocessing can create a spurious signal. Preserve pairing, time and collection sites when defining comparison and permutation units.

## Alternative boundaries and ways to evaluate them

A one-class support vector machine embeds observations as $\phi(x)$ and chooses a separating direction $w$, offset $\rho$ and non-negative slacks $\xi_i$. For $0<\nu\le1$ minimise the following objective [@Scholkopf2001].
$$
\begin{gathered}
\tfrac12\|w\|^2-\rho+\frac{1}{\nu n}\sum_i\xi_i\\
\text{subject to}\quad w^T\phi(x_i)\ge\rho-\xi_i.
\end{gathered}
$$
The score $\rho-w^T\phi(x)$ increases on the unfamiliar side of the boundary. The parameter $\nu$ constrains a training trade-off between exceptions and support vectors. It is not a future false alarm probability. Support vector data description instead encloses most training points in a small feature-space ball [@Tax2004]. For constant kernel diagonal, expanding squared distances explains their close relation. These methods need an optimiser and kernel choices beyond the present scoring routines.

Predictive uncertainty and novelty can easily disagree. A query lying between two abundant classes can have high class entropy in a familiar region. A distant query can be confidently assigned to its nearest class. A shift of $P(X)$ with stable $P(Y\mid X)$ is usually called covariate shift. A change in class proportions with stable $P(X\mid Y)$ is label shift. A change in the relation $P(Y\mid X)$ can be undetectable from unlabelled features alone. Consequently an unlabelled drift detector cannot certify unchanged predictive accuracy.

With known labels and an independently held-out test set, the area under a receiver operating characteristic curve estimates the probability that a randomly chosen positive scores above a randomly chosen negative, giving half-credit for ties. For rare positives examine precision against recall at the intended prevalence [@Saito2015]. With true positive rate $r$, false positive rate $f$ and prevalence $\pi$, precision equals $\pi r/[\pi r+(1-\pi)f]$. Even $r=0.9$ at $f=0.01$ gives only about 8.3% precision at $\pi=0.001$. For a binary event, a common version of the Brier score averages the squared error between the forecast probability and the observed outcome. The original definition sums over both outcomes and gives twice this value [@Brier1950]. A raw isolation score has no such probability interpretation. Evaluate a ranking, a probability and an operational alarm rule with separate criteria.

## What to try first

For a distance-only reference, start with the local scores in [Nearest neighbours and unusual observations](neighbours.md). For a numeric matrix, compare [marginal ranks, meaningful contrasts, principal component residuals and isolation depth](outliers.md). Examine disagreements between rankings. In a two-mode sample a point at the centre of the distribution may sit in a region of low density. An elongated cluster can make a conventional distance large while preserving a tiny reconstruction error. Keep per-observation results with reference identities and tuning parameters. For population drift report an independent sample contrast even if individual anomaly scores have barely moved.

In Curupixá’s Core library, `outliers.h` provides robust scales, fitted projections, histogram scores, Gaussian kernel density, sample covariance, Mahalanobis scores and Gaussian log density, PCA, isolation forests, held-out score calibration and the sample contrasts. `hdbscan.h` exposes GLOSH and `partition.h` exposes co-association. FAST-MCD, full copula models, automatic projection selection, extended or supervised forests and formal resampling procedures remain separate extensions.
