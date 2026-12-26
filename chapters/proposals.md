# Proposing and accepting tree rearrangements

In a search for the highest likelihood we can try two nearest-neighbour interchanges (NNIs) and choose the better tree. What would happen if we used that same rule to sample from a [posterior distribution](bayesian.md)? We would need to know how often the rule selects each tree, including how it could select the tree we have just left.

## What do we mean by a random tree?

Which is more probable, `((A,B),(C,D));` or `(B,(A,(C,D)));`? These are the two rooted topologies we obtained by [moving the root along a single path](rooting.md). Suppressing the root gives the same unrooted split AB against CD in both cases. This time let all the samples be contemporary. We shall initially disregard the lengths and distinguish the four labels. Exchanging the two children at any vertex leaves the tree unchanged.

One way of giving all rooted binary topologies equal probabilities is to insert the labels in a fixed order. With $k$ tips there are $2k-2$ edges and one further place above the root where we can attach the next tip. Choose uniformly among these $2k-1$ places. Deleting the last tip and suppressing its parent recovers the unique previous tree and insertion place. Starting with one tip, the number of possible results is therefore
$$
T_n=\prod_{k=1}^{n-1}(2k-1)=(2n-3)!!,\qquad T_1=1.
$$
Each has probability $1/T_n$. With four tips we have $1\times 3\times 5=15$ possibilities. Our two trees each have probability $1/15$. The three balanced topologies together have probability $1/5$. Giving the two *shapes* equal probabilities would give them $1/2$.

Now start with the four tips and choose uniformly one of the six pairs to merge. Choose one of the three remaining pairs of lineages and finally merge the last two lineages. This is the order of mergers in the constant population size coalescent [@kingman1982]. We have $6\times 3\times 1=18$ equally probable histories. The first tree arises by merging A and B first or C and D first, provided the other pair merges next. The second tree requires C and D first and A with CD next. Erasing the order of events gives probabilities $2/18$ and $1/18$. The first topology is twice as probable as the second.

A ranked history records the order of the internal nodes, with every descendant merger preceding its ancestral merger as we go back in time. The number of such histories across all labelled topologies is
$$
H_n=\prod_{k=2}^n\binom{k}{2}
=\frac{n!(n-1)!}{2^{n-1}},\qquad H_1=1.
$$
To count the histories $h(T)$ of a *given* tree, let the two daughter trees $T_A,T_B$ have $a,b$ tips. Before the final merger we can interleave their $a-1$ and $b-1$ events in any order that preserves each internal ordering. Thus
$$
\begin{gathered}
h(T)=\binom{a+b-2}{a-1}h(T_A)h(T_B),\\
h(\text{tip})=1.
\end{gathered}
$$
The topology probability is $h(T)/H_n$. A traversal from the tips calculates the subtree sizes and counts together. For large $n$, store log factorials through $n$ and use differences to obtain log binomial coefficients. This takes linear time and storage, whereas enumerating all histories soon becomes impractical.

## Specifying an outgroup in advance

Suppose we have decided that B must be the sister of the remaining three tips. Under the uniform topology law there are three trees satisfying this constraint. Under uniform histories there are three histories satisfying it. The probabilities of the constraint are $3/15$ and $3/18$. Conditional on the constraint the three allowed trees are equally probable in either case. This agreement need not persist when there are more tips.

Let $S$ specify a particular unordered division of the labels at the root into two non-empty sets of sizes $a,b$, with $a+b=n$. Any subtree can occur on either prescribed set. The corresponding probabilities follow from the two counts,
$$
\begin{aligned}
P_{\mathrm{topology}}(S)&=\frac{T_aT_b}{T_n},\\
P_{\mathrm{history}}(S)&=\binom{n-2}{a-1}\frac{H_aH_b}{H_n}
=\frac{2}{(n-1)\binom n a}.
\end{aligned}
$$
There is no additional factor of two for exchanging the children. For the event that the *smaller side has size* $a$, multiply by $\binom n a$ if $a<b$ and by $\binom n a/2$ if $a=b$. In the latter case each choice and its complement describe the same event. With four tips there are four singleton divisions and three balanced divisions. Their probabilities must add to one.

Here is an exact check using Python integers and rational arithmetic. Change $n$ to check the convention for an odd number of tips.

```python
from fractions import Fraction
from math import comb, prod

def trees(n):
    return prod(range(1, 2*n-2, 2))

def histories(n):
    return prod(comb(k, 2) for k in range(2, n+1))

n = 4
p = q = 0
for a in range(1, n//2 + 1):
    b = n - a
    count = comb(n, a) // (2 if a == b else 1)
    u = Fraction(trees(a)*trees(b), trees(n))
    h = comb(n-2, a-1)*histories(a)*histories(b)
    v = Fraction(h, histories(n))
    assert v == Fraction(2, (n-1)*comb(n, a))
    print(a, count, u, v)
    p += count*u
    q += count*v
assert p == q == 1
```

For $a=1$ this prints the probabilities $1/5$ and $1/6$ per division. For $a=2$ it gives $1/15$ and $1/9$. If instead we wanted a particular set to be a clade *somewhere* in the tree, other divisions at the root could also contribute. For example, AB is a clade of `(D,(C,(A,B)));`.

For an allowed tree, conditioning subtracts $\log P(S)$ from its log prior. Incompatible trees have probability zero. The normaliser cancels when comparing two allowed trees under the same fixed prior and constraint. It matters when comparing different constraints or prior models. Choosing the division after looking at the data and treating it as known also discards uncertainty in the root.

There is a way to draw from the conditional law without repeatedly rejecting incompatible trees. Under uniform topologies, draw the two subtrees independently. Under uniform histories, suppose that $i,j$ lineages remain on the two sides. We have $i-1$ and $j-1$ within-side mergers left. In a uniform interleaving the probability that the next merger belongs to the first side is
$$
\frac{i-1}{i+j-2}.
$$
Choose the side with this probability, then choose an unordered pair uniformly within it. At $(1,1)$ perform the final merger. With $(i,j)=(3,2)$ the first side has probability $2/3$. Choosing uniformly from the currently permissible pairs would give $3/(3+1)=3/4$. That rule neglects the effect of the choice on the number of future possibilities.

These are the two constructions in Curupixá's [tree prior calculations](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/src/tree_prior.c). `crpx_tree_prior_split_log_probability` scores a specified division and `crpx_tree_prior_sample_split` samples conditional on it. A partially resolved constraint tree raises a related question. A rooted vertex with $d$ child subtrees treated as distinct units admits $T_d$ binary resolutions. Independent choices at unresolved vertices multiply the counts. This calculation applies to uncertainty about the branching order. A known simultaneous divergence would require a model that allows it.

## Adding branching times

Under the constant population size coalescent, let $s$ be the mean waiting time for a specified pair when only two lineages remain. For two autosomal copies in the usual diploid approximation $s=2N_e$ generations, where $N_e$ is the effective population size. Assume a single randomly mating population, a neutral locus without recombination and a sample of distinct copies. With $k$ lineages there are $c_k=\binom{k}{2}$ possible pairs, each with hazard $1/s$. The chance of no merger for time $t$ is $\exp(-c_kt/s)$. Differentiating its complement gives the density of the wait. For the density of the wait *and the particular pair that merged* we also multiply by $1/c_k$,
$$
\frac{c_k}{s}\exp(-c_kt/s)\frac{1}{c_k}
=\frac{1}{s}\exp(-c_kt/s).
$$
Consequently, for a ranked labelled tree with waits $w_n,\ldots,w_2$ the log density with respect to these waits is
$$
-(n-1)\log s-\frac{1}{s}\sum_{k=2}^n c_k w_k.
$$
The transformation from waits to ordered merger ages is a cumulative sum with unit Jacobian. For four tips and waits $(0.1,0.2,0.5)$ in units with $s=1$, the merger ages are $(0.1,0.3,0.8)$ and the log density is $-1.7$. Scoring the waits alone adds $\log 18$. Integrating the joint density over all positive waits gives $\prod_k 1/c_k=1/H_n$ for this particular history, recovering the discrete calculation. Once we specify distinct merger ages for all internal nodes, multiplying again by the number of rankings would count orderings contradicted by those ages.

### Entering the genealogy at different dates

Take the sampling ages from the [clock example](rooting.md), now regarding the four tips as copies of a gene from a single population. Going backwards we start with B. C and D enter at year 3, and A at year 4. Will C and D be the first pair to merge? For a whole year they have a chance to do so before A is even present. Conditional on the sampling schedule, the probability is
$$
P(\text{CD first})=(1-e^{-3/s})\frac{1}{3}
                       +e^{-3/s}\frac{1}{6},
$$
where $s$ is measured in years. If there is a merger in that year, three pairs compete. If there is none, six pairs compete thereafter. The probability for AB to merge first is only $e^{-3/s}/6$. The uniform law on 18 histories has ceased to apply.

For a numerical example keep the root at age 6 and separate the two other merger ages slightly. Let CD merge at 4.5 and AB at 5.5. We condition on the sampling dates throughout. In an interval of length $w$ with $k$ lineages, reaching the far end without a merger contributes $-c_k w/s$ to the log density. Only an interval ending in a specified merger supplies the additional $-\log s$. A sampling event simply changes the number at risk.

| Years before present | Lineages at risk | Event at older end | $c_k w$ in pair-years |
| --- | ---: | --- | ---: |
| 0 to 3 | 1 | Add C and D | 0 |
| 3 to 4 | 3 | Add A | 3 |
| 4 to 4.5 | 4 | Merge C and D | 3 |
| 4.5 to 5.5 | 3 | Merge A and B | 3 |
| 5.5 to 6 | 2 | Merge AB and CD | 0.5 |

Thus the log density is $-3\log s-9.5/s$. Moving all samples to the present with the same merger ages gives $-3\log s-30.5/s$. We would have included 21 extra pair-years of waiting. The [interval calculation in BEAST 2](https://github.com/CompEvol/beast2/blob/a8e27d1e38a9caa1b4604f3ebc83b90c6baac3b1/src/beast/base/evolution/tree/coalescent/Coalescent.java) also allows the reciprocal population scale to vary, replacing $w/s$ by its integral over the interval. If sampling effort itself depends on the population trajectory, conditioning on dates can discard information about that trajectory.

### Conditioning on a fixed origin

A model of species diversification can give the same distribution of ranked topologies with quite different ages. Consider a pure birth process with rate $\lambda$ per lineage, started with one lineage $O$ time units ago. Condition on exactly $n$ tips alive today, all sampled. Write $0<t_1<\cdots<t_{n-1}<O$ for branching ages. The oldest, $t_{n-1}$, is the crown age. The interval from origin to crown belongs to the initial lineage even if we omit the stem from the returned tree.

Each birth adds a lineage that contributes its age to the total time exposed to birth. The integrated hazard is therefore $\lambda(O+\sum_i t_i)$. The event rates going forwards are $\lambda,2\lambda,\ldots,(n-1)\lambda$. For fixed $n,O$ the age-dependent part is proportional to $\prod_i e^{-\lambda t_i}$. Normalising on the ordered region gives
$$
p(\mathbf t\mid n,O,\lambda)
=(n-1)!\prod_{i=1}^{n-1}
\frac{\lambda e^{-\lambda t_i}}{1-e^{-\lambda O}}.
$$
We could draw $n-1$ independent truncated exponentials and sort them. The factorial accounts for the orders that sorting erases. To score a particular labelled history under uniform pair choices divide this age density by $H_n$. For $n=2$ and $\lambda O=1$, the chance that the crown is younger than half the origin age is $(1-e^{-1/2})/(1-e^{-1})\simeq 0.622$. Fixing the crown age instead would remove precisely the random quantity we just calculated.

There is a useful way to see why the pair choices are uniform in this pure birth example. Given a birth, every extant lineage is equally likely to have given birth. Temporarily distinguish left and right daughters, then assign the $n$ tip labels by a uniform permutation. A particular ranked history with these orientations has probability $1/[(n-1)!\,n!]$, since the choices of lineage have denominators $1,2,\ldots,n-1$. Forgetting the $n-1$ orientations multiplies by $2^{n-1}$, giving $1/H_n$.

With extinction, some births leave only one surviving daughter lineage and disappear from the reconstructed tree [@gernhard2008]. For birth rate $\lambda>0$ and death rate $\mu\geq 0$, Curupixá uses the following function for the same fixed-origin conditioning,
$$
F(t)=
\begin{cases}
\displaystyle\frac{\lambda(1-e^{-(\lambda-\mu)t})}
{\lambda-\mu e^{-(\lambda-\mu)t}},&\lambda\ne\mu,\\
\displaystyle\frac{\lambda t}{1+\lambda t},&\lambda=\mu.
\end{cases}
$$
Use $F(t)/F(O)$ as the distribution function on $[0,O]$ for each age before sorting. In particular, $F(t)$ by itself need not tend to one when deaths outnumber births. Setting $\mu=0$ recovers the truncated exponential calculation. The equal-rate expression follows by writing the denominator as $(\lambda-\mu)+\mu(1-e^{-(\lambda-\mu)t})$ and taking the limit. For nearly equal rates use `expm1` to evaluate the exponential minus one. When $\mu>\lambda$, multiplying numerator and denominator by $e^{-(\mu-\lambda)t}$ avoids a growing exponential.

### Where does the conditioning function come from?

Let $p(t)$ be the probability that a lineage leaves at least one descendant after time $t$. In a short initial interval of duration $dt$ it can die, persist or split. If it splits, the probability of survival through at least one daughter is $1-(1-p)^2$. Keeping terms of first order gives
$$
\begin{gathered}
p'(t)=(\lambda-\mu)p(t)-\lambda p(t)^2,\\
p(0)=1.
\end{gathered}
$$
The equation for $1/p$ is linear. Writing $d=\lambda-\mu$, its solution gives $p(t)=d/(\lambda-\mu e^{-dt})$ for $d\ne 0$ and $p(t)=1/(1+\lambda t)$ for $d=0$.

For a visible bifurcation both daughters must survive. Its probability in the short interval is $\lambda\,dt\,p(t)^2$ to first order. Conditioning on survival of the parent divides by $p(t)$, leaving a rate $b(t)=\lambda p(t)$ per surviving lineage. We can repeat the pure birth argument with this time-dependent rate. If $B(t)=\int_0^t b(s)\,ds$, the integrated hazard in the reconstructed tree is $B(O)+\sum_i B(t_i)$. Each event now supplies a factor $b(t_i)$ apart from the lineage count. Thus the age factor before truncation is $b(t)e^{-B(t)}$, the derivative of $1-e^{-B(t)}$. Substituting the survival probability gives exactly $F(t)$ above. Randomly missing some extant species would already change the boundary condition $p(0)=1$ for leaving a *sampled* descendant.

In these models ages and ranked history are independent conditional on the parameters and sample size. Specifying a root division changes the compatible histories but leaves the distribution of the ordered ages alone. This explains why one can reuse the ages in the conditional sampler. Preferential sampling, clade-specific diversification rates or calibrations on particular clades can break that argument. The dated priors in `crpx_tree_prior_log_density` require contemporary tips and positive durations on a rooted binary tree. The ability to convert [dates to substitution lengths](rooting.md) for samples of different ages does not supply a prior for their sampling process.

## Which probability enters the acceptance ratio?

For a rooted topology $T$, internal ages $\mathbf a$, rates $\mathbf r$ and alignment $Y$, fix the model parameters and the sampling schedule. Let $\ell(T,\mathbf a,\mathbf r)$ denote the resulting substitution lengths. A possible joint target density is
$$
\begin{aligned}
\pi(T,\mathbf a,\mathbf r\mid Y)
&\propto L(Y\mid T,\ell(T,\mathbf a,\mathbf r))\\
&\quad{}\times p(\mathbf r\mid T,\mathbf a)\,p(T,\mathbf a).
\end{aligned}
$$
The three factors describe [substitutions](likelihood.md), [clock rates](rooting.md) and the genealogy respectively. For a strict clock with known rate the second factor disappears and we use that rate directly. If we keep only $T$ in the state, integrate the joint density over compatible ages and rates. Maximising the likelihood over branch lengths instead would give a different target.

Suppose we propose to exchange the first four-tip topology for the second with equal forward and reverse probabilities. Suppose also that their likelihoods after integrating out all other parameters are equal. Under the uniform topology law we would accept every time. Under the law obtained by forgetting merger order we would accept half the time. If the state already contains the actual merger ages, we must instead evaluate the joint density and account for how those ages are proposed.

We have assumed equal proposal probabilities to isolate the effect of the prior. How do we check that assumption when a rearrangement can be made in several ways?

## A uniform prior and an asymmetric topology proposal

In Metropolis–Hastings, the target weight $\pi(T)$ can include both likelihood and prior [@hastings1970]. The transition proposal $q(T'\mid T)$ describes how the implementation chooses a candidate. For a proposed transition from $T$ to $T'$, accept with probability
$$
\alpha(T,T')=\min\!\left\{1,\frac{\pi(T')q(T\mid T')}{\pi(T)q(T'\mid T)}\right\}.
$$
A uniform topology prior makes the prior ratio one. It does not determine the proposal probabilities. For an unrooted binary tree with $n$ tips, choosing uniformly one of $n-3$ internal edges and then one of two alternative pairings is symmetric. Every NNI neighbour has probability $1/[2(n-3)]$ in both directions.

Consider a different procedure used by Curupixá’s topology proposal API. Draw one eligible cut edge, then an edge separated from it by just one intervening edge. Detach the side of the cut away from the target and reattach it on that target. For a broader subtree prune and regraft move the target can be any edge with no common endpoint with the cut. The reference tip, called `anchor` in the API, is just the leaf from which edges are numbered. Use the same one for the reverse proposal.

Take the seven-tip unrooted tree `(a,(b,c),(d,(e,(f,g))));`. Label the four groups meeting around the central edge as follows.

::: {.tree-pair}
```text
     Original AB | CD

A=(b,c)       C=(e,(f,g))
       \     /
        o---o
       /     \
    B=a       D=d
```

```text
     Proposed AC | BD

   A=(b,c)          B=a
          \        /
           o------o
          /        \
C=(e,(f,g))         D=d
```
:::

The central edge initially separates A and B from C and D. Exchanging B and C leaves the relationships within each group unchanged and puts A and C on the same side.

There are seven terminal and four internal edges. All eleven can be chosen first. To count targets for a cut, inspect the adjacent edges at both ends. Every adjacent edge leading to an internal vertex supplies two further edges and therefore two targets. An adjacent edge ending at a leaf supplies none. Starting with A, the edges towards `b`, `c` and `a` all end at tips. Only the central edge contributes targets, C and D. After the exchange, C is adjacent to A and leads to an internal node, making two additional targets.

| First cut | Target giving the proposed tree | Total options before | Target restoring the original tree | Total options after |
| --- | --- | ---: | --- | ---: |
| A | C | 2 | B | 4 |
| B | D | 4 | A | 2 |
| C | A | 4 | D | 6 |
| D | B | 4 | C | 2 |

The four rows yield the same change of labelled topology. Adding mutually exclusive routes gives
$$
\begin{gathered}
q(T'\mid T)=\frac1{11}\left(\frac12+\frac14+\frac14+\frac14\right)=\frac5{44},\\
q(T\mid T')=\frac1{11}\left(\frac14+\frac12+\frac16+\frac12\right)=\frac{17}{132}.
\end{gathered}
$$
The reverse-to-forward ratio is $17/15$. There is another correct acceptance rule when the specific route $r$ is retained together with its unique inverse $r'$. Let $p_T(r)$ be its chance of selection. Accept with $\min(1,\pi(T')p_{T'}(r')/[\pi(T)p_T(r)])$. Multiplying by $\pi(T)p_T(r)$ gives the minimum of the two directional weights. That same minimum appears on reversing the route. Summing over inverse pairs therefore gives detailed balance. For the first row the route probabilities are $1/22$ and $1/44$, giving proposal ratio $1/2$. At equal target weights the accepted probability via this route is $1/44$ in both directions. This is the convention of `crpx_tree_proposal_random`. Applying an additional $17/15$ factor would count the asymmetry twice.

Curupixá’s topology-only proposals require absence of all stored lengths, including a stored zero or stem length. When lengths are parameters, specify how to transfer, propose or integrate them. For a reversible transformation of continuous parameters and auxiliary variables, the acceptance ratio includes the relevant proposal densities and the absolute Jacobian determinant [@green1995]. A topology-only copy can be used when lengths are genuinely outside the state.

## Reversible edits and a trial likelihood

A proposal has three kinds of state. The tree has connectivity, labels and lengths. A likelihood calculation has directional partials and numeric scaling factors. A sampler has a current target value, random stream and the probabilities of its proposed changes. An undo record for the tree can restore the first without restoring the others.

In Curupixá, open an exclusive edit with rollback enabled on one tree. The first modification of a node records its original fields. One `crpx_tree_edit` can accept or undo several changes together. A `crpx_likelihood_session` manages the accepted calculation and one pending trial separately. Use its edit-aware operations when one decision should commit or roll back both. A partial conditional on a subtree remains reusable as long as all information below that subtree and the relevant model remain unchanged. A length update affects the factor on that edge and its propagation towards the root. An interchange can change several paths. Directional caches need invalidation on the appropriate side of each change.

One edit has a single starting point. There is no copy of an active edit or stack of intermediate savepoints. For multiple candidates one can retain independent trees and worker-owned likelihood state, or replay recorded moves from the accepted state. Replay is cheaper in storage and requires enough information to reproduce every candidate and its reverse probability. In multiple-try Metropolis the choice of candidates, weights, reference set for the reverse move and acceptance formula must be designed together [@liu2000]. Retaining the intermediate trial with highest likelihood defines an optimisation heuristic. It does not sample the target in general.

## Choosing among several trial trees

Suppose we have already paid for several likelihood calculations. Can we favour a promising candidate without losing the [posterior probabilities](bayesian.md)? In generalised multiple-try Metropolis (GMTM) we can even use a cheaper statistic to choose which tree deserves a full calculation [@pandolfi2010]. The following derivation is for independent draws from one proposal kernel, with a fixed number $k$ of trials.

From $x$, draw an ordered list $Y=(y_1,\ldots,y_k)$ from $q(\cdot\mid x)$ with replacement. Choose index $j$ with probability
$$
s_f=\frac{w(y_j;x)}{\sum_i w(y_i;x)}.
$$
The weights are finite and strictly positive on the proposal support. Put $y=y_j$. Form a reference list $X$ with $x_j=x$ and draw its other $k-1$ entries independently from $q(\cdot\mid y)$. The probability of selecting the old state in that particular slot on reversal is
$$
s_r=\frac{w(x;y)}{\sum_i w(x_i;y)}.
$$
Even identical trees in different slots represent different choices. The reference list contains the old state by construction. Replacing it by $k$ fresh draws loses the pairing.

To see the correction, write the probability of generating everything except the acceptance decision, conditional on $x$. It is
$$
q(y\mid x)s_f\prod_{i\ne j}q(y_i\mid x)q(x_i\mid y).
$$
In the reverse experiment the two lists exchange roles. The product is unchanged. Applying detailed balance to these paired experiments gives the ratio
$$
R=\frac{\pi(y)q(x\mid y)}{\pi(x)q(y\mid x)}\frac{s_r}{s_f}.
$$
Accept with probability $\min(1,R)$, then discard both lists. Summing over the lists and the selected slot preserves balance. At $k=1$ both selection probabilities equal one. With larger $k$ we can rank trials by an approximate parsimony score transformed to a positive weight, provided we use the actual selection probabilities and evaluate the intended target ratio for the selected pair.

For symmetric $q$ and weights proportional to the target, $R$ reduces to the sum of the forward weights divided by the sum of the reference weights. Take the quartet with target weights $(401,81,81)$ and propose either alternative with probability $1/2$. From tree 1 we draw $(2,3)$, select the first slot and generate reference list $(1,3)$. Then $s_f=1/2$, $s_r=401/482$, and
$$
R=\frac{81}{401}\frac{401/482}{1/2}=\frac{162}{482}.
$$
Here we can enumerate the entire update. There are four forward lists per starting tree, two choices of slot and two possibilities for the extra reference tree. The factor $1/8$ below accounts for the three independent fair draws. The slot itself is selected with probability `sf`.

```python
from fractions import Fraction as F
from itertools import product

w = [401, 81, 81]
states = range(3)
other = lambda x: [i for i in states if i != x]
P = [[F(x == y) for y in states] for x in states]
for x in states:
    for pair in product(other(x), repeat=2):
        for y in pair:
            sf = F(w[y], sum(w[i] for i in pair))
            for z in other(y):
                sr = F(w[x], w[x] + w[z])
                R = F(w[y], w[x]) * sr / sf
                flow = sf * min(1, R) / 8
                P[x][y] += flow
                P[x][x] -= flow

for x in states:
    assert sum(P[x]) == 1 and min(P[x]) >= 0
    for y in states:
        assert w[x]*P[x][y] == w[y]*P[y][x]
print(P[0])
```

The probability of leaving tree 1 rises from $81/401$ to $26001/96641$. From either other tree the probability of entering it rises from $1/2$ to $321/482$. Subtracting both probabilities from one gives the new lag-one correlation of the split indicator, about 0.065. The [variance calculation](bayesian.md) gives about 1.14 iterations per effectively independent observation, compared with 1.85 for a single try. If each trial costs the same and we do them in sequence, we have spent $3\times1.14$ trial evaluations per effective observation. On this criterion the single try wins.

In general $2k-1$ fresh candidates are needed. We can evaluate those in each list concurrently, but the second list depends on which member of the first was chosen. For log weights $a_i$, compute the log sum as $m+\log\sum_i\exp(a_i-m)$ with $m=\max_i a_i$.

In [species tree inference](species.md) several inexpensive distance calculations can precede a much more expensive simulation for the selected species tree. In [recombination analysis](mosaics.md) we can instead spend the additional work on successive changes to a single trial tree. The reverse experiment then has to retrace a path.

## How informative should the selection weights be?

There is an important special case in which a single ratio of sums suffices even with asymmetric proposals. Write $S_f,S_r$ for the sums of the forward and reference scores. The multiple-try construction of @liu2000 uses
$$
w(y;x)=\gamma(y)q(x\mid y)\lambda(x,y)
$$
with symmetric non-negative $\lambda$ chosen to permit the intended transitions. Here $\gamma$ is the unnormalised target. For a selected pair of positive weights the ratio $w(y;x)/w(x;y)$ equals the ordinary Hastings ratio $r(x,y)$. The selected weights therefore cancel that ratio, leaving $S_f/S_r$. A convenient sufficient condition is
$$
\begin{aligned}
r(x,y)&=\frac{\gamma(y)q(x\mid y)}{\gamma(x)q(y\mid x)},\\
w(y;x)&=g(r(x,y)),\\
g(z)&=z\,g(1/z).
\end{aligned}
$$
Examples of these *locally balanced* functions are $\sqrt z$, $z/(1+z)$ and $\min(1,z)$ [@chang2022mtm; @gagnon2023]. Local balance concerns the two directions of an edge in the proposal graph. The sums over the neighbourhoods need not be equal. Mixing results for particular model selection problems require conditions on that graph and the target. We cannot infer a factor of $k$ improvement for a tree posterior just by drawing $k$ candidates.

With symmetric $q$ and two trial weights in target ratio $100:1$, selecting by target mass gives the first slot probability $100/101$. The square-root rule gives $10/11$. The difference matters on reversal. A move into a high-density region can leave the old tree with very little probability of selection among candidates drawn there. Both rules can be valid with their respective corrections.

There is a small trap in simplifying the sums. For symmetric $q$, the scores $\sqrt{\gamma(y)}$ and $\sqrt{\gamma(y)/\gamma(x)}$ give identical forward slot probabilities. But the dropped divisor on reversal is $\sqrt{\gamma(y)}$. The ratio of **raw sums** is valid for the second convention. With the first, multiply the ratio of sums by $\sqrt{\gamma(y)/\gamma(x)}$. Subtracting a list-specific maximum on the log scale introduces the same bookkeeping issue. Retain that maximum in a log sum, or calculate normalised slot probabilities explicitly.

### What if only the ranking uses the data subset?

Replace $\gamma$ in $r$ by a common positive approximation $\widetilde\gamma$ to get $\widetilde r$. Use $g(\widetilde r)$ for selection. The simplification now stops one step earlier,
$$
\begin{aligned}
\frac{s_r}{s_f}
 &=\frac{g(1/\widetilde r)}{g(\widetilde r)}
   \frac{S_f}{S_r}
 =\frac{1}{\widetilde r}\frac{S_f}{S_r},\\
R&=\frac{r}{\widetilde r}\frac{S_f}{S_r}.
\end{aligned}
$$
With just one candidate $S_f/S_r=\widetilde r$. This gives a useful check. Dropping $r/\widetilde r$ would leave an ordinary Metropolis step for the approximation even at $k=1$. The error persists with several tries, as we can [measure on five taxa](rejuvenation.md).

A predictor trained to estimate a **change** in log likelihood may return different magnitudes on reversal. The simplification requires reciprocal ratios. We can always go back to the actual slot probabilities for fixed, positive directional scores. Another option for a predictor $d(x,y)$ is to use $[d(x,y)-d(y,x)]/2$ as a log increment. This makes the increment antisymmetric at the cost of scoring both directions. It need not be a difference of global log densities for the pairwise cancellation to work.

Here is a complete update for finite log targets and mutually reachable proposals. The callback `log_q(to, origin)` gives the log proposal probability or density. The deterministic function `score(to, origin)` returns a **log** selection weight. The input `log_x` is the cached exact log target at this stage. The algorithm permits separate local approximations at the two endpoints.

```python
from math import exp, log

def gmtm(x, log_x, k, draw, log_q, score, target, rng):
    def slots(points, origin):
        a = [score(z, origin) for z in points]
        top = max(a)
        b = [v - top for v in a]
        c = log(sum(exp(v) for v in b))
        return [v - c for v in b]

    Y = [draw(x, rng) for _ in range(k)]
    f = slots(Y, x)
    j = rng.choices(range(k), weights=[exp(v) for v in f])[0]
    y = Y[j]
    X = [x if i == j else draw(y, rng) for i in range(k)]
    back = slots(X, y)
    log_y = target(y)
    log_R = (log_y - log_x + log_q(x, y) - log_q(y, x)
             + back[j] - f[j])
    if log(1 - rng.random()) < log_R:
        return y, log_y
    return x, log_x
```

For a topology proposal with invalid alternatives, define the proposal on the admissible support or explicitly account for failed draws. Repeating until a legal tree appears conditions on success. Its probability may depend on the starting tree. If a proxy has zeros on plausible trees, a finite floor on its log score can restore eligibility. The exact target still decides whether a tree is admissible.

### Using one set twice

There is a different way to avoid drawing a reference list. Suppose every draw is from a common independence density $q(v)$ positive on the target support. Write $a(v)=\gamma(v)/q(v)$. Draw $k$ fresh entries and select one with probabilities proportional to $a$. For an independent multiple-try Metropolis move we may keep the $k-1$ unselected entries as the reverse companions. Pair the forward list with the same list in which the selected slot is replaced by $x$. The factors for the shared entries cancel. If their total weight is $B$, the acceptance probability is
$$
\min\left(1,\frac{B+a(y)}{B+a(x)}\right).
$$
This particular pairing works because their generation law is identical in both directions. Copying the unused NNI neighbours of $x$ into a list of purported neighbours of $y$ generally fails even the support check.

Iterated sampling–importance–resampling (i-SIR) also uses one set [@andrieu2018]. Insert the current point at a uniformly random index among $k+1$ slots and fill the others from $q$. At stationarity the joint density of the set and distinguished index $j$ is
$$
\frac{1}{k+1}\pi(v_j)\prod_{i\ne j}q(v_i).
$$
Factoring out the complete product of proposal densities leaves conditional index probabilities proportional to $a(v_j)$. Draw that index directly, including the possibility of selecting the old point. For one fresh candidate the probability of choosing it is $a(y)/[a(y)+a(x)]$. The one-try Metropolis rule instead takes $\min(1,a(y)/a(x))$.

For target masses $(1/4,3/4)$ and uniform proposals, two **fresh** candidates followed by weighted selection give the second state probability $1/4+(1/2)(3/4)=5/8$. Including the current point and one fresh draw gives i-SIR transitions $3/8$ and $1/8$ in the two directions, with equal stationary flux $3/32$. Merely increasing a finite batch of fresh draws does not supply the missing invariance argument.

We can also draw a common centre $c$ from $h(c\mid x)$ and generate the remaining slots from $h(\cdot\mid c)$. Repeating the factorisation conditional on $c$ gives index weights
$$
\gamma(v_j)\frac{h(c\mid v_j)}{h(v_j\mid c)}.
$$
Symmetry of $h$ reduces these to target weights. For a random walk choosing uniformly among the neighbours on an undirected graph, $h(c\mid v_j)$ is the reciprocal of the degree of $v_j$. Different degrees preclude that simplification. With correlated trials the joint generation law is essential [@glattholtz2024]. The [compound auxiliary Metropolis experiments](https://github.com/SFU-Stat-ML/cam-experiments/blob/15ee859bf5c8271af2c83dbd851b59a84af8ff20/experiments/banana_distribution/CAM_fullblock.jl#L85-L110) of Doig and Wang illustrate how a common reference can inform several candidates. A preliminary SMC run used to construct a reference distribution and a multiple-try move *within* an SMC run have different roles.
