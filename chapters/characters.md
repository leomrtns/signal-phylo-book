# Modelling discrete characters

Consider a table with one row per population and columns recording a colour category, a developmental stage, a count and a continuous measurement. All four columns can inform a common tree. The evolutionary process, the observation process and the units of branch length may differ across columns. The first decision is what could have changed along a branch. The second is how reliably the recorded entry describes the state at its tip.

## A model for each kind of observation

| Observations | A useful starting point | What to vary in a sensitivity analysis |
| --- | --- | --- |
| Nominal categories such as red, yellow and blue | Symmetric Mk, then reversible unequal frequencies | Recoding the category numbers should leave results unchanged when the associated parameters are permuted too |
| Ordered categories such as early, intermediate and late | Adjacent-state continuous-time process | Rates of progression and reversal, direct jumps over a category |
| Counts such as the number of copies of an element | Birth, death and acquisition model | Upper boundary, behaviour at zero, individual observation errors |
| Two binary traits | Four-state process on joint configurations | Whether transition rates of one trait depend on the other |
| A continuous value | Brownian motion or stationary Ornstein–Uhlenbeck covariance | Shared ancestry, measurement error, regression on other traits |
| Many observations of the same alphabet | Separate rates or models for groups of columns | Differences among characters, differences among lineages, how characters were selected |

An ordinal state can be a coarse measurement of a continuous quantity, or a real stage through which the process must pass. These lead to different models. Thresholding a latent diffusion, for instance, retains information about how close a lineage is to the next threshold. In general the observed categories alone then lack the Markov property. The adjacent-state model below assumes that the current category suffices. Comparing the two is a research question. Curupixá implements the adjacent-state process.

## Observation likelihoods, uncertainty and missing entries

For a taxon $i$ with recorded value $y_i$, supply one number per possible underlying state $x$,
$$
e_i(x)=\Pr(y_i\mid X_i=x).
$$
A precisely recorded state has one entry equal to one and the rest zero. Complete ignorance gives a vector of ones. An ambiguous call allowing states zero and two gives $(1,0,1)$ for a three-state alphabet. The entries describe compatibility with a fixed observation. They need not sum to one across possible underlying states.

Suppose a recorded binary trait has false-positive probability 0.03 and false-negative probability 0.20. A positive record gives $(0.03,0.80)$. With prior prevalence 0.1, Bayes' rule gives posterior presence probability $0.08/(0.08+0.027)\simeq0.748$. Entering that posterior in place of the observation likelihood would incorporate the assumed prevalence again during tree evaluation. When a classifier supplies posteriors, recover likelihood ratios by dividing by its training prior if the model and calibration justify that operation. Multiplying the entire vector by a known constant merely adds its logarithm to the log likelihood. Keep that scale consistent across comparisons.

Use `crpx_character_data_from_states` for exact observations, `crpx_character_data_from_masks` for sets of up to 64 possible states and `crpx_character_data_from_tip_likelihoods` for arbitrary non-negative weights. An IUPAC ambiguity code is a special case of a set. A column with missing observations still provides information through the other tips.

Store a repeated pattern once, with multiplicity $w_p$, whenever its observation vectors, model and sampling rule coincide. For conditionally independent replicates the contribution is $w_p\log L_p$. Two columns having the same recorded values and different evolutionary rates need separate evaluations. If all replicates share a latent random quantity, the order of marginalisation and multiplication also matters. For an example, compare [shared and independent branch lengths](branch-lengths.md).

## From instantaneous changes to transition probabilities

For $K$ states let $Q$ be a continuous-time Markov chain (CTMC) generator in row convention. For $i\ne j$, $q_{ij}\geq0$ is the rate of a jump from $i$ to $j$. Set $q_{ii}=-\sum_{j\ne i}q_{ij}$. The waiting time in state $i$ has exponential rate $-q_{ii}$ when this is positive. Conditional on leaving $i$, the next state is $j$ with probability $q_{ij}/(-q_{ii})$. A zero row describes an absorbing state.

Over duration $t$, $P(t)=\exp(tQ)$. Expanding the exponential,
$$
P(t)=I+tQ+\tfrac12t^2Q^2+O(t^3).
$$
A zero $q_{ij}$ rules out the direct jump. For two successive permitted jumps through $h$, the transition probability already contains a contribution $q_{ih}q_{hj}t^2/2$. Long branches can therefore connect remote states even if instantaneous changes must be small.

The transformation $(Q,t)\mapsto(cQ,t/c)$ leaves the probabilities unchanged. If $Q$ admits a stationary distribution $\pi$, a common convention sets $-\sum_i\pi_i q_{ii}=1$. At stationarity, one unit of branch length then corresponds to one expected jump. When a rate is intrinsically per year or per generation, keeping that scale makes sense. A model with absorption can have stationary mean rate zero. Dividing by that mean would destroy the model.

Curupixá’s `crpx_substitution_model_rates` accepts a generator and explicit root weights and retains the input rate scale. Distinct generators can apply on different branches via `crpx_likelihood_evaluate_branches`. Changing the root law can affect the result even when the generator has a stationary distribution.

![Three generators over the same five states](../figures/rates.png){#fig-rates fig-alt="Three generators over the same five states"}

Examples of off-diagonal instantaneous rates in common time units. Set the diagonal to the negative sum of the other entries on its row. In the middle example a change of two levels requires at least two events. On the right, births occur at constant rate 0.45 up to the ceiling and losses at rate 0.25 per copy. The heatmap shows which changes can happen in a single event. A finite-time transition matrix can be dense in all three cases.

## Nominal states and reversibility

For $K>1$, equal rates $q_{ij}=1/(K-1)$ for $i\ne j$ give the Mk model with unit exit rate [@lewis2001]. Write $\Pi$ for the matrix whose rows are all the uniform distribution. Since $\Pi^2=\Pi$,
$$
\begin{gathered}
Q=-\frac{K}{K-1}(I-\Pi),\\
P(t)=\Pi+e^{-Kt/(K-1)}(I-\Pi).
\end{gathered}
$$
The component of a vector common to all states remains constant. The deviations from that component decay together. Consequently $P(t)f$ can be computed from the average of $f$ and one multiplication per state. This costs $O(K)$ instead of a dense $O(K^2)$ product. The constructor `crpx_substitution_model_poisson` refers to this equal-rate change process. It is unrelated to assuming a Poisson distribution for the observed numerical values of a count character.

In the Felsenstein model for nucleotides (F81), the rows of $\Pi$ contain the same vector of equilibrium base frequencies $\pi$ [@felsenstein1981]. The construction extends to any number of states with positive frequencies. Now $q_{ij}=c\pi_j$ and the unit-rate convention gives $c=1/(1-\sum_i\pi_i^2)$. Every source state has the same relative preference for the other destinations. The analogue of the previous formula uses the weighted mean $\sum_i\pi_i f_i$ and decay $e^{-ct}$. This remains a useful intermediate model for a large arbitrary alphabet.

For a general reversible model, choose non-negative symmetric exchangeabilities $r_{ij}=r_{ji}$ and set
$$
q_{ij}=c\,r_{ij}\pi_j,\qquad
c^{-1}=2\sum_{i<j}r_{ij}\pi_i\pi_j .
$$
The equality $\pi_iq_{ij}=\pi_jq_{ji}$ is detailed balance. It also holds for $P(t)$, so that reversing an edge and moving the root across it preserves the joint state probability under the matching stationary root law. This is why one can calculate the likelihood on an unrooted tree by choosing an arbitrary root [@felsenstein1981]. With several branch processes, checking a common equilibrium and detailed balance on every relevant edge is important. A directed process or externally imposed ancestral distribution usually needs a biological root.

For the four nucleotides, a common multiplier for transitions relative to transversions gives the Hasegawa–Kishino–Yano model (HKY). Allowing all six exchangeabilities to vary gives the general time-reversible model (GTR). For arbitrary $K$, `crpx_substitution_model_reversible` uses the same construction. Once relative rate scale is fixed, the general model has $\binom K2-1$ independent exchangeability parameters plus $K-1$ frequencies when all rates are free. One or two observations of a large alphabet rarely support a fit this flexible. Group rates by defensible mechanisms or use parameters estimated on an independent collection.

## Ordinal states, bounded counts and correlated features

For ordered categories, define upward rates $u_i=q_{i,i+1}$ and downward rates $d_{i+1}=q_{i+1,i}$. For three levels,
$$
Q=\begin{pmatrix}
-u_0 & u_0 & 0\\
d_1 & -d_1-u_1 & u_1\\
0 & d_2 & -d_2
\end{pmatrix}.
$$
For a short branch starting at zero, $\Pr(X_t=2)=u_0u_1t^2/2+O(t^3)$. Under equal nominal rates this probability is already proportional to $t$. The distinction matters most when the tree is shallow. The numerical distance between category codes does not specify the waiting times. Use `crpx_substitution_model_ordered` with two arrays of rates and an explicit root law.

In a [worked reconstruction](likelihood.md) we observe only the two extremes of a three-stage character. Giving the adjacent and nominal processes the same mean number of jumps still produces quite different probabilities for the unobserved stage at the root.

If all adjacent rates in both directions are positive, detailed balance yields $\pi_i=\pi_0\prod_{j=0}^{i-1}u_j/d_{j+1}$. Normalise these weights to obtain the stationary root law. This derives an unrooted interpretation for a model that can have very different rates of increase and decrease. The rooted interpretation with a known starting stage is scientifically different.

The number of copies of a gene can increase by duplication and decrease by loss [@hahn2005]. Here we also allow acquisition independently of the copies already present and set an upper bound on the count. For $i=0,\ldots,K-1$, use
$$
u_i=\eta+i\lambda\quad (i<K-1),\qquad d_i=i\mu\quad (i>0).
$$
Here $\eta$ is input independent of the current count, $\lambda$ is duplication per copy and $\mu$ is loss per copy. Without acquisition, zero is absorbing. In the corresponding unbounded process, conditioning on the current count and taking an infinitesimal step gives
$$
\frac{d}{dt}E[X_t]=\eta+(\lambda-\mu)E[X_t].
$$
For $\mu>\lambda$ this mean tends to $\eta/(\mu-\lambda)$. With $\lambda=0$ and $\mu>0$, the stationary law is Poisson with mean $\eta/\mu$. For $0<\lambda<\mu$ and $\eta>0$, iterating the adjacent-state ratio gives a negative binomial law with size $\eta/\lambda$ and success probability $1-\lambda/\mu$ under the convention that the variate counts failures. The finite `crpx_substitution_model_copy_number` blocks gains at $K-1$. Its mean equation has an extra negative term $-[\eta+(K-1)\lambda]\Pr(X_t=K-1)$. This quantifies the boundary effect. Increase the ceiling while monitoring the log likelihood, ancestral means and posterior probability at the boundary. An observed maximum below the ceiling alone gives little assurance.

A recorded value “at least five” can be encoded by giving positive weight to all states from five upwards. This represents censoring. Replacing all such states by one lumped state with a single rate of leaving it is justified only if the resulting aggregated process retains the assumed transition law.

To ask whether two binary traits evolve independently, use states $00,01,10,11$. In an independent model $Q=Q_A\otimes I+I\otimes Q_B$. In a dependent model each gain and loss rate of $A$ may depend on $B$, and vice versa [@pagel1994]. This gives eight one-bit rates in `crpx_substitution_model_binary_pair`. A direct change of both bits has instantaneous rate zero. One can compare fitted process scores separately from any test of dependence. The effective number of independent origins of a state can be much smaller than the number of tips bearing it.
