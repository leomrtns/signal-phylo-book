# Likelihood and ancestral reconstruction

How many assignments of ancestral states must we examine to calculate the probability of one column of observations? With $K$ states and $m$ internal vertices there are $K^m$ assignments. We can sum over them without enumerating them. The useful observation is that the descendants of two branches evolve independently once we know the state at their common parent.

Let $P_c(i,j)$ be the probability of a transition from $i$ to $j$ along the branch ending at child $c$, and $\rho$ the distribution at the root. At a tip $v$, $e_v(i)$ is the probability of the recorded observation given the true state $i$. The [choice of these probabilities](characters.md) matters for ambiguous and missing observations.

## Pruning with arbitrary states

Let $F_v(i)$ be the probability of observations below vertex $v$ given state $i$ there. At a leaf use $F_v=e_v$. For a child $c$ whose branch transition is $P_c$, define $M_c(i)=\sum_j P_c(i,j)F_c(j)$. Conditional independence of child subtrees gives
$$
F_v(i)=\prod_{c\in\mathrm{children}(v)}M_c(i),
\qquad L=\sum_i\rho_i F_{\mathrm{root}}(i),
$$
where $\rho$ is the root law. In Felsenstein’s pruning algorithm we visit each edge once, working from the tips towards the root [@felsenstein1981]. Hard polytomies need one factor per child. A soft polytomy represents uncertainty about a resolution and averaging over resolutions is a different calculation.

For example, take two tips at distances $a,b$ from a stationary root under a binary unit-rate process. For the specific observations $(0,1)$, reversibility and multiplication of transitions give
$$
L=\tfrac12P_{01}(a+b)=\tfrac14(1-e^{-2(a+b)}).
$$
At $a+b=0.2$, this is about $0.08242$. The probability of any discordance is twice that figure because $(1,0)$ is also possible. Such tiny examples detect errors in root weights and normalisation before one trusts scores from a large dataset.

With $E$ edges and $D$ distinct patterns, dense pruning costs $O(DEK^2)$ after computing transitions. Storing all transitions as doubles costs $8EK^2$ bytes. At $K=512$ and $E=1000$ this is about 1.95 GiB just for the matrices. Curupixá permits up to 512 states in an explicit generator, including hidden states. Analytic equal-rate and F81 processes can use larger alphabets. A reusable `crpx_likelihood_binding` stores the fixed tree, observation correspondence and traversal. Give each worker its own numerical workspace. Reusing a transition matrix repays its cost when many patterns traverse the same edge. For a handful of characters, applying the exponential directly to vectors can be substantially cheaper.

## Uniformisation, accuracy and sparse changes

Take $\nu\geq\max_i(-q_{ii})$ with $\nu>0$, and put $R=I+Q/\nu$. This is a stochastic matrix. Substitution into $e^{tQ}$ gives
$$
P(t)f=e^{-\nu t}\sum_{m=0}^{\infty}\frac{(\nu t)^m}{m!}R^m f.
$$
One interpretation is that a Poisson clock rings at rate $\nu$. At each ring the process follows $R$, which can include a self-transition. The Poisson representation, called uniformisation, separates the number of potential events from the state sequence [@jensen1953]. The same identity will give a sampler for paths with known endpoints.

If $Q$ has $d$ positive off-diagonal entries, one sparse update of a vector takes $O(K+d)$ operations. An ordered feature has only $2(K-1)$ such entries when all adjacent rates are positive. Large $\nu t$ increases the required number of terms. Concentrating effort on rare destinations can also be essential. In an ordered model whose endpoints are 180 states apart, every term with fewer than 180 events is zero for that pair. A small absolute tail probability may constitute the entire likelihood of the observation.

For non-negative $f$ the error after truncating at $m=M$ is bounded in the maximum norm by $\|f\|_\infty\Pr(\mathrm{Poisson}(\nu t)>M)$. If a child vector already has error $e$, a stochastic projection adds at most $e$ to the bound. For two lower partials $u,v$ with non-negative errors bounded by $a,b$, respectively, the product error is at most
$$
a\|v\|_\infty+b\|u\|_\infty+ab .
$$
Propagate one scalar bound per node. An upper probability endpoint and the retained lower probability give a log-likelihood interval. A zero lower endpoint gives $-\infty$ as its logarithm. Two candidates with disjoint intervals can be ordered directly under the bound, while overlapping intervals call for refinement. This separates approximation error from biological model choice.

Curupixá offers `crpx_likelihood_evaluate_truncated` for fixed lengths and explicit generators with $\nu t\le64$ under its chosen rate bound. Its interval concerns omitted terms in exact arithmetic. Floating-point underflow and round-off require separate care. The `CRPX_BRANCH_FIXED_LOG` option uses log-domain uniformisation for very small probabilities up to the documented rate–length limit of 2048. Keeping node partials on a logarithmic scale alone cannot recover a transition entry already rounded to zero.

In the recorded [feature experiment](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/feature-likelihood.tsv) with four features and eight tips, one 512-state ordered score took about 31.9 ms and a bounded approximation about 1.09 ms, with reported interval width $1.21\times10^{-6}$ log units. A dense control took about 42.0 and 29.6 ms respectively, with a wider interval of 0.0105. These figures describe one machine, data configuration and tolerance. The contrast illustrates why state count alone is an insufficient predictor of speed.

An alternative for very closely related sequences is to exploit the rarity of changes relative to a reference. [MAPLE](https://github.com/NicolaDM/MAPLE) uses compact representations and approximate likelihood operations for sparse sequence differences [@demaio2023]. In a different setting, [Delphy](https://github.com/broadinstitute/delphy) illustrates how representing mutations along branches can help sample time-scaled trees. Treat these as separate research directions from bounded uniformisation. Dropping multiple hits from a small-$t$ approximation $P(t)\simeq I+tQ$ can assign zero probability to a genuine observation. Restricting states to those seen at the tips can also exclude plausible ancestors. Assess an approximation on repeated changes, ambiguous observations and long internal branches. Check the ordering of competing trees and their final topologies as well as the numerical errors in single scores. Curupixá does not automatically switch to either external method.

## Among-character mixtures and hidden rate changes

There are at least three ways to give a rapidly evolving character a higher probability of change. A category fixed across the tree makes it faster everywhere. A hidden rate process allows the character to speed up and slow down along a lineage. An independently varying effective length gives each character and edge its own draw. All can produce a mixture of fast and slow changes, but the dependence across branches differs.

For a category $c$ drawn once per character with weight $w_c$ and rate $r_c$, condition on the category while pruning the whole tree. With $\sum_c w_c=1$,
$$
L(y)=\sum_c w_c L_c(y),\qquad
\Pr(c\mid y)=\frac{w_cL_c(y)}{\sum_d w_d L_d(y)} .
$$
The logarithm for a repeated pattern is the logarithm of this sum, times the multiplicity. Averaging the component log likelihoods would instead correspond to a weighted geometric mean. Reconstruct ancestral states by weighting category-specific conditional probabilities by these posterior category probabilities. The prior weights can be a poor approximation for an especially variable character.

In a mean-one discrete gamma approximation, partition a gamma law of shape and rate $\alpha$ into intervals of equal probability $1/C$ and use the conditional mean rate in each [@yang1994]. The mean of the $C$ representative rates is exactly one in real arithmetic. If $F_a$ denotes the gamma distribution function with shape $a$ and the same rate $\alpha$, then for bin boundaries $b_{c-1}, b_c$ the conditional mean is $C[F_{\alpha+1}(b_c)-F_{\alpha+1}(b_{c-1})]$. This follows from $r f_\alpha(r)=f_{\alpha+1}(r)$ for this mean-one law. The construction preserves the mean while approximating the shape. `crpx_site_categories_gamma` prepares these rates. `crpx_site_likelihood_evaluate` also accepts supplied positive rates and component models. An explicit point category at rate zero is a different extension, partly confounded in practice with a gamma category very close to zero.

For hidden classes switching along a branch, let $R$ describe the class process and $Q$ the visible process. The joint generator is
$$
G=\operatorname{diag}(r_1,\ldots,r_H)\otimes Q+R\otimes I_K .
$$
A jump changes the visible state or the class. With two classes, one permitting substitutions and the other preventing them, we obtain a covarion model [@tuffley1998]. The likelihood of a visible observation repeats for every class because that class was unobserved. Conditional on the class at a branching node, both descendant lineages inherit it and can subsequently switch independently. This provides a mechanism for heterotachy, variation in the rate of a given character across a tree. At $R=0$ the class is fixed across the tree, recovering a rate mixture under a suitable root law. With rapid switching at equilibrium the effective rate tends towards the stationary class average. Slow changes can instead produce clusters of rapidly evolving lineages. Use `crpx_substitution_model_hidden` and `crpx_character_data_expand_hidden`. A product alphabet of size $HK$ counts towards the explicit state ceiling. Marginalise over classes to report visible-state probabilities.

## How selection of characters changes the likelihood

When recording morphological characters, researchers often omit constant columns. For such data we condition on the character varying among the sampled taxa [@lewis2001]. A catalogue of traits present anywhere in a sample omits all-zero columns. These two observations imply different conditioning. Let $A$ be retention, let $E$ contain the excluded constant states, and let $C_{cx}$ be the probability that all true tips have state $x$ under category $c$. This can be computed by pruning an artificial constant column. With tip observation weights $e_i(x)$,
$$
Z=\Pr(A)=1-\sum_c w_c\sum_{x\in E} C_{cx},\qquad
\Pr(y\mid A)=
\frac{\sum_c w_c\left[L_c(y)-\sum_{x\in E}C_{cx}\prod_i e_i(x)\right]}{Z}.
$$
First mix the joint probabilities, then divide by the mixture retention probability. Faster classes may generate more variable patterns and be overrepresented after selection. A component-wise division with unchanged prior weights would miss that enrichment.

Consider again the symmetric binary pair with total length 0.2, retaining discordances only. If the record is $(0,?)$, then the raw probability is $1/2$. Among retained assignments only $(0,1)$ can have produced it. The numerator becomes $0.08242$ and the denominator $0.16484$. The conditional probability is $1/2$. Simply dividing the raw probability by the retention probability would produce a value above one. This example depends on selecting by true state before the second observation went missing.

For $n$ retained labelled characters and a recorded total of $m$ omitted constants, the joint log likelihood including the known count is
$$
\ell_{\mathrm{joint}}=\ell_{\mathrm{conditional}}+n\log Z+m\log(1-Z).
$$
Ignoring the labels of the omitted positions can add a combinatorial term constant across models fitted to the same records. Curupixá implements the conditional filter and the total-count calculation via `crpx_site_likelihood_with_omitted_count`. A separate count for each constant state would require additional information and a different correction. That more detailed correction was outside the requested scope.

The filter concerns constant states of the model alphabet. In a hidden model, identical visible states at all tips can coexist with different hidden classes. A rule defined on visible states would require marginalising over the hidden classes within each excluded visible event. A screen on a subset of taxa, a frequency threshold or selection by noisy measurements likewise requires deriving its own event probabilities. With almost certain exclusion, direct subtraction can lose precision. Summing disjoint retained cases according to the first tip whose state breaks constancy is a stable alternative used for small differences in Curupixá.

## Ancestors, joint assignments and histories

Reconstruction needs a second traversal. Define $A_v(i)$ as the joint probability of state $i$ at $v$ and the observations outside its descendants. At the root $A_r=\rho$. For a child $c$ of $v$,
$$
A_c(j)=\sum_i A_v(i)\,P_c(i,j)
          \prod_{h\ne c,\ h\in\mathrm{children}(v)}M_h(i),\qquad
\Pr(X_v=i\mid y)=\frac{A_v(i)F_v(i)}{L}.
$$
Prefix and suffix products over the children calculate every contribution without dividing by a potentially zero message. Another implementation counts the zero factors separately in log space. These methods avoid a quadratic loop over the children of a polytomy. `crpx_likelihood_reconstruct` computes the node marginals. At a fixed model these are conditional probabilities. Parameter and topological uncertainty would require a further integration over trees and models.

The collection of marginal modes can be improbable as a joint assignment. For example, suppose the posterior on two internal binary states assigns probabilities $0.40,0.35,0.25,0$ to $00,11,01,10$. The marginal modes are $0$ and $1$ with joint probability $0.25$, while $00$ is the joint maximum. A maximum-probability assignment follows from replacing sums over states by maxima and tracing the choices downwards. The optimum can change when an additional unobserved node is inserted in an edge, because maximising over that extra state differs from summing over it. Curupixá requires logical rooting for the joint maximum.

For a conditional draw, sample the root from its marginal and then each child given its sampled parent $i$ with weights $P_c(i,j)F_c(j)$. The draw respects dependencies between ancestors and descendants. `crpx_likelihood_joint_states` supplies either a joint maximum or a conditional draw. Repeated sites compressed into one pattern share one returned assignment per call. Draw independently again when multiple realisations are required.

Even if an edge starts and ends in the same state, changes and reversals might have occurred. For fixed endpoints $i,j$ and positive transition probability, the conditional number $M$ of potential uniformisation events has law
$$
\Pr(M=m\mid i,j,t)=
\frac{e^{-\nu t}(\nu t)^m(R^m)_{ij}}{m!\,P_{ij}(t)} .
$$
Given $M=m$, draw $m$ sorted uniform times along the edge. If $h$ transitions remain, including the next, the weight of moving from $a$ to $b$ is $R_{ab}(R^{h-1})_{bj}$. Remove self-transitions to recover a history of state changes conditional on the endpoints [@hobolth2009]. `crpx_substitution_bridge_sample` implements this conditional path calculation with an omitted-probability tolerance and a limit on potential events. A rare endpoint pair can require substantially more terms than an unconditional simulation. For a length integrated over a prior density $p(t)$, first draw from the conditional density proportional to $p(t)P_{ij}(t)$ when that edge belongs to a single independent character. Sharing the edge across characters changes this conditional law.

## Parsimony and the same traversal with different arithmetic

Let $C_v(i)$ be the least cost of explaining the observations below $v$ when $v$ has state $i$. At a tip use zero for an allowed state and infinity otherwise. For edge costs $c_{ij}$,
$$
C_v(i)=\sum_{h\in\mathrm{children}(v)}
       \min_j\{C_h(j)+c_{ij}\}.
$$
Minimising at the root gives the Sankoff score [@sankoff1975]. Trace choices back for one coherent reconstruction. For all states admissible at a particular node in some global optimum, combine inside costs with a second traversal of outside costs. Different admissible states can require mutually exclusive choices elsewhere. `crpx_parsimony_reconstruct` supplies both results.

For unordered unit costs each minimisation is $\min(C_h(i),1+\min_j C_h(j))$. For ordered costs $|i-j|$, initialise $f=C_h$ and scan from left to right with $f_i\leftarrow\min(f_i,f_{i-1}+1)$, then from right to left with the analogous update. The first pass accounts for origins to the left and the second incorporates origins to the right. Both cost $O(K)$ per child. A general cost matrix costs $O(K^2)$. The familiar Fitch intersection-or-union rule is a compact special case for unordered states on a binary tree. Resolving a hard polytomy arbitrarily to apply that rule can lower its cost artificially.

Directed costs require a root. To preserve the cost of subdividing an unrooted edge, symmetry and the triangle inequality suffice, since no intermediate state can make the change cheaper. Parsimony disregards the magnitude of a positive observation weight. For very short branches the dominant likelihood terms can correspond to assignments with few changes, but their multiplicities, rates, branch lengths and root probabilities still contribute to the likelihood. Matching a minimum number of changes alone need not preserve the ranking of trees.

## Proteins, codons and the meaning of a gap

The empirical protein models LG, WAG, JTT and Dayhoff describe reversible changes among 20 amino acids. In the Goldman–Yang model for the 61 sense codons of the standard genetic code [@goldman1994], a single nucleotide change has rate proportional to the destination codon frequency, multiplied by $\kappa$ for a transition and by $\omega$ for an amino-acid replacement. Several nucleotide differences require intermediate changes. In `crpx_substitution_model_gy94` the mean rate is scaled per codon. This is a structured generator on a comparatively large alphabet. A nominal model for a different field could use a similarly restricted graph of allowed changes.

The interpretation of absence deserves separate attention.

| Treatment | What is being scored | Main qualification |
| --- | --- | --- |
| Unknown nucleotide | Sum over possible bases | The absence pattern provides no direct evidence |
| Fifth symbol | An independent state at each aligned column | A contiguous deletion may be counted repeatedly |
| One character for a block | Any gap, number of gap columns or number of runs in the interval | Counts depend on alignment and block boundaries |
| Poisson indel process | Joint probability of a given alignment and its length | Single-character insertions and losses with a specified evolutionary process |

For a block such as `--A-T` the three possible scores are one, three and two. A gap run need not correspond to one evolutionary event. In particular, overlapping gaps in different sequences raise the question of which boundaries define the same character [@simmons2000]. `crpx_alignment_gap_blocks` finds intervals by the number of gapped rows per column. `crpx_character_data_from_gap_blocks` also accepts intervals specified in advance. Defining intervals from the observed gaps selects the very feature being scored. A separate block model and a fifth-state model applied to the same gap evidence can count that evidence twice.

For the Poisson indel process (PIP) [@bouchardcote2013], let $\lambda$ be the insertion rate along each lineage and $\mu$ the deletion rate per existing character. At equilibrium the mean number of characters is $\lambda/\mu$. The survival probability across a branch of length $t_v$ is $s_v=e^{-\mu t_v}$. Integrating an insertion over its possible origin along the edge gives the expected number still present at its lower end,
$$
a_v=\int_0^{t_v}\lambda e^{-\mu(t_v-u)}\,du
    =\frac{\lambda}{\mu}(1-s_v).
$$
At the root use $a_r=\lambda/\mu$. Starting with a character present at node $v$, its probability of appearing at any sampled descendant is $u_v=1-\prod_c(1-s_cu_c)$ with $u_v=1$ at tips. The expected number of visible columns is $M=\sum_v a_vu_v$.

To compute the intensity $I_p$ of a particular observed pattern, consider each possible origin $v$. All tips outside the descendants of $v$ must allow absence. Below it, each child contributes a survival term $s_c\sum_jP_c(i,j)F_c(j)$ and a loss term $(1-s_c)$ times the product of absence likelihoods in that subtree. Multiply the child contributions, average over the stationary state at the origin, multiply by $a_v$ and the outside absence likelihoods, and sum over origins. For $L$ ordered columns the score is
$$
\ell=-M-\log(L!)+\sum_p w_p\log I_p .
$$
The factorial arises from the Poisson count. The normalisation of conditional pattern probabilities by $M$ cancels the factor $M^L$ from that count. `crpx_poisson_indel_evaluate` evaluates a fixed alignment and requires a stationary reversible substitution model. A column must have some evidence requiring presence. In the Thorne–Kishino–Felsenstein model (TKF91) each potential insertion site has its own rate. The total insertion rate therefore increases with sequence length [@thorne1991]. Searching alignments, or summing over all alignments of raw sequences, is a considerably larger problem.
