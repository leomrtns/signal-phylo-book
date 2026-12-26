# Likelihood and ancestral reconstruction

How many assignments of ancestral states must we examine to calculate the probability of one column of observations? With $K$ states and $m$ internal vertices there are $K^m$ assignments. We can sum over them without enumerating them. The useful observation is that the descendants of two branches evolve independently once we know the state at their common parent.

Let $P_c(i,j)$ be the probability of a transition from $i$ to $j$ along the branch ending at child $c$, and $\rho$ the distribution at the root. At a tip $v$, $e_v(i)$ is the probability of the recorded observation given the true state $i$. The [choice of these probabilities](characters.md) matters for ambiguous and missing observations.

## Pruning with arbitrary states

Let $F_v(i)$ be the probability of observations below vertex $v$ given state $i$ there. At a leaf use $F_v=e_v$. For a child $c$ whose branch transition is $P_c$, define $M_c(i)=\sum_j P_c(i,j)F_c(j)$. Conditional independence of child subtrees gives
$$
\begin{gathered}
F_v(i)=\prod_{c\in\mathrm{children}(v)}M_c(i),\\
L=\sum_i\rho_i F_{\mathrm{root}}(i),
\end{gathered}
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
\begin{gathered}
L(y)=\sum_c w_c L_c(y),\\
\Pr(c\mid y)=\frac{w_cL_c(y)}{\sum_d w_d L_d(y)} .
\end{gathered}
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
\begin{gathered}
Z=\Pr(A)=1-\sum_c w_c\sum_{x\in E} C_{cx},\\
\Pr(y\mid A)=
\frac{\sum_c w_c\left[L_c(y)-\sum_{x\in E}C_{cx}\prod_i e_i(x)\right]}{Z}.
\end{gathered}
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

Reconstruction needs a second traversal. Define $A_v(i)$ as the joint probability of state $i$ at $v$ and the observations outside its descendants. At the root $A_r=\rho$. For each child $c$ of $v$, let $H_c$ be the set of its siblings. Then
$$
\begin{gathered}
A_c(j)=\sum_i A_v(i)\,P_c(i,j)
          \prod_{h\in H_c}M_h(i),\\
\Pr(X_v=i\mid y)=\frac{A_v(i)F_v(i)}{L}.
\end{gathered}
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

### Can three possible states give only three reconstructions?

Suppose a developmental stage can be recorded as 0, 1 or 2. We observe 0 in A and C, 2 in B and D. On the rooted tree `((A,B)U,(C,D)V)R;`, did either pair inherit the intermediate stage from its ancestor? No tip was recorded in that stage. If we construct our list of stages from the observations we shall have answered the question before looking at the tree.

Let $u,v,r$ denote the states at U, V and R. With ordered costs $|i-j|$, the two terminal edges below U contribute $|u-0|+|u-2|=2$ for *every* allowed $u$. The same is true below V. The entire cost is
$$
4+|r-u|+|r-v|.
$$
The minimum is four. At each of the three internal nodes all three states occur in some optimum. Yet of the $3^3=27$ combinations, only $(0,0,0)$, $(1,1,1)$ and $(2,2,2)$ attain the minimum. If we change to unordered unit costs, the two terminal edges below U cost one for $u=0,2$ and two for $u=1$. The minimum on the tree is now two and only the two constant assignments at the extremes remain. The numerical scores refer to different units of change.

We can count optimal assignments during the Sankoff recursion [@sankoff1975]. For each parent state $i$ and child $h$ retain the set of minimisers
$$
J_h(i)=\arg\min_j\{C_h(j)+c_{ij}\}.
$$
Let $N_v(i)$ count assignments below $v$ achieving $C_v(i)$. At a tip initialise this count to one for an allowed state and zero otherwise. Distinct child states give mutually exclusive assignments. Choices in different daughter subtrees can be combined freely once we know the parent state. Hence
$$
N_v(i)=\prod_h\left(\sum_{j\in J_h(i)}N_h(j)\right).
$$
Sum $N_R(i)$ over the minimising root states. This counts assignments to vertices, without counting possible event times or intermediate states along each edge. To sample uniformly from these assignments, choose a minimising root state in proportion to its count and then choose each child within $J_h(i)$ in proportion to its count. The factors cancel down the tree. Uniform choices among tied child states would favour assignments in subtrees with fewer completions.

We need only accumulate counts while comparing costs, so the direct algorithm takes $O(mK^2)$ arithmetic operations and $O(mK)$ storage for $m$ nodes and $K$ states. Exact counts can have many digits. Counts for a missing tip include its possible completions. If we wish to count internal assignments alone, count a feasible terminal choice once even when several terminal states tie. For a hard multifurcation take the product over all its children. Inserting new internal nodes changes what is being counted.

### How likely is the unobserved stage?

What if we replace minimum cost by a model of adjacent changes? Use the [three-state generator](characters.md) with all four adjacent rates equal to $q$ per unit time. The waiting rate in state 1 is $2q$, twice that at either endpoint. Its stationary distribution is uniform by symmetry. For comparison, an unordered equal-rates chain with total exit rate $r$ has the same expected number of jumps per unit time at stationarity when $r=4q/3$.

The constant vector and the two contrasts $(1,0,-1)$ and $(1,-2,1)$ are eigenvectors of the adjacent generator with eigenvalues $0,-q,-3q$. Project onto each vector by dividing its outer product by its squared length, respectively 3, 2 and 6. Multiplying these projections by $1,x,x^3$, where $x=e^{-qt}$, and adding gives
$$
P(t)=\begin{pmatrix}
f&g&k\\
g&1-2g&g\\
k&g&f
\end{pmatrix},
$$
with
$$
\begin{gathered}
k=(2-3x+x^3)/6=(1-x)^2(2+x)/6,\\
f=k+x,\qquad g=(1-x^3)/3.
\end{gathered}
$$
The factored expression for $k$ avoids subtracting nearly equal quantities on short edges. Evaluate $1-e^{-qt}$ as `-expm1(-q*t)`.

Take all six lengths equal to $t$. Given state $i$ at U, the observations at A and B have probability $D_i=P_{i0}P_{i2}$. Thus $D=(fk,g^2,fk)$. After traversing the edge from R to U the message is $M=P(t)D$. The other pair gives exactly the same message. With a uniform root distribution,
$$
\Pr(r=1\mid 0,2,0,2)=\frac{M_1^2}{2M_0^2+M_1^2}.
$$
For small $qt$, $fk$ is approximately $(qt)^2/2$ whereas $g^2$ is approximately $(qt)^2$. Two successive jumps on one branch have to occur in order. One jump on each of two separate branches has no such constraint. Since $P(t)$ tends to the identity, the limiting root weights are proportional to $(1/4,1,1/4)$. The middle state has probability $2/3$, although exactly one of the three optimal ordered assignments uses it. At $t=0$ the observations have probability zero and there is no conditional distribution. The limit is taken through positive lengths.

The following Python calculation compares the two generators using the same observations, lengths, expected jump count and root law. The three rows of $P$ are in the order 0, 1, 2.

```python
from math import exp, expm1

def middle(P):
    D = [row[0]*row[2] for row in P]
    M = [sum(a*b for a, b in zip(row, D)) for row in P]
    return M[1]**2 / sum(m*m for m in M)

t, r = 1.0, 0.1
q = 3*r/4
x = exp(-q*t)
k = expm1(-q*t)**2 * (2+x)/6
f, g = k+x, -expm1(-3*q*t)/3
adjacent = [[f, g, k], [g, 1-2*g, g], [k, g, f]]
b = -expm1(-1.5*r*t)/3
equal = [[1-2*b if i == j else b for j in range(3)]
         for i in range(3)]
print(middle(adjacent), middle(equal))
```

The two probabilities are about $0.58526$ and $0.01050$. Under equal rates, a change from 0 to 2 can occur in a single jump. The observations therefore give little reason on short branches to posit an ancestor in state 1. On long branches both transition matrices approach uniform rows and both probabilities tend to $1/3$.

In [Obuina's discrete reconstruction](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/src/discrete.c), `Tree.parsimony` with an explicit alphabet `states=[0, 1, 2]` and `ordered=True` gives the score four, a coherent assignment and the possible states at each node. `Tree.discrete` with the same alphabet and `rate=0.1` gives the second probability above for unit lengths. Ordering the labels does not impose adjacent transitions in that likelihood. The first calculation illustrates the additional process one would need. Both probabilities condition on supplied rates. Estimating rates from this same character or integrating over uncertain rates would be another comparison.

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
