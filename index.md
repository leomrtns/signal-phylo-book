# Preface {.unnumbered}

Suppose that we have sequenced two stretches of DNA, each 1,000 bases long, and they differ at ten positions. We send a colleague the alignment, keeping only the columns in which we observed a difference. How far apart are the two sequences?

Our colleague might reasonably answer that they differ at every site. We would probably reply that the proportion of differences is only 1%. We agree about the ten differences. What we neglected to send was the denominator. With many sequences on a tree it becomes rather more difficult to establish what information we have discarded, and how much of it we can recover.

This is one of the problems we encounter when we try to extract an evolutionary signal from observations. We make choices about what to measure, which observations to retain and how to represent them. By the time we estimate a tree, we may already have made quite strong assumptions about the process we want to study.

![A difference between two pairs of related species, with a smaller difference within each pair.](figures/contrasts.png){#fig-contrasts fig-alt="Tree with sister pairs A and B, C and D. The four observations are 2, 4, 8 and 10. Pair means are 3 and 9 and the overall mean is 6." fig-cap-location="bottom"}

## Where to start

The [first chapter](chapters/signals.md) follows four measurements through a change of coordinates. We can use the same four numbers to describe variation at different scales, to estimate a rate of evolution or to decide how much to smooth the observations. The calculations look similar. Their interpretation depends on what we assume about the tree and about measurement error.

Suppose we had measured only A and B. We could [predict C and D](chapters/traits.md) from their relatives. How much of the uncertainty would disappear if we took the difference between the predictions? Even with all four measurements, quite different ancestral values can be consistent with exactly the same distribution at the tips.

What if we had measured each species twice? [Mixed models](chapters/mixed-models.md) let us ask what the second measurement tells us about variation among species. With one binary observation per tip, we can even find an apparent preference for a particular variance that disappears when we improve the numerical integration.

To see how much we can learn about the direction of evolution, we can [move the root of a tree](chapters/rooting.md) without changing the likelihood of the sequences. Two positions on that tree lead to a question about [sampling histories](chapters/proposals.md). If we choose pairs of lineages at random, why is one of the resulting trees twice as probable as the other?

For the example of the missing constant sites, see [likelihood and ancestral reconstruction](chapters/likelihood.md). To follow the consequences for computation, compare [averaging over a length](chapters/branch-lengths.md) with [restricting the search to a few lengths](chapters/tree-search.md). In the latter case we can compare how quickly we find a tree and how often we recover its relationships.

How often should an algorithm revisit a tree it has already sampled? We can calculate the [posterior probability of a quartet](chapters/bayesian.md) exactly, then try to recover it by proposing several trees at a time. With seven such characters we can be fairly certain that the [genealogy changes](chapters/mosaics.md) somewhere in the alignment while being quite unsure where to place a breakpoint.

What would happen if we added a species with a completely missing sequence? The chapter on [sequential Monte Carlo](chapters/sequential.md) follows the change in the distribution of branch lengths. When many copies of a tree survive resampling, we can compare [several ways to move them](chapters/rejuvenation.md) on a problem small enough to calculate the error exactly.

Other chapters begin with a table of measurements or a collection of distances. We can ask which observations have [unusual neighbours](chapters/neighbours.md), how well a [classification agrees with the distances](chapters/clustering.md), or which observations we would keep if we could afford to study [only a few](chapters/selection.md). On a phylogeny these questions lead to different ways of [assigning importance to individual taxa](chapters/taxa.md).

If a measurement combines several signals, how much comes from each source? We can [measure a peak](chapters/spectral-signals.md) three ways, [recover a mixture of two quartet trees](chapters/unmixing.md#what-proportion-of-sites-came-from-each-tree) from site counts or ask why entering a reference twice in a library changes our [estimate of the total amount](chapters/mixture-uncertainty.md).

One gene family may contain several copies in a species and none in another. We can try to [explain the history of the copies](chapters/reconciliation.md) or ask which [relationships between species](chapters/species.md) we can infer from them. With a distribution of possible trees, even the choice of [how to summarise them](chapters/tree-distributions.md) depends on which disagreements matter.

## Conventions

Unless stated otherwise, logarithms are natural. In a transition matrix the row gives the starting state. A clade consists of the descendants of a node on a rooted tree. An unrooted split divides the tips into two sets and we can exchange the two sides. A branch length may represent elapsed time, an expected number of changes, or a different quantity defined by the model.

The examples on separating signals use [Itauba](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b). The mixed model examples use the [regression update](https://github.com/leomrtns/curupixa/tree/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076). The original software examples refer to [Curupixá](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd) and the [tree search experiment](https://github.com/leomrtns/curupixa-apps/tree/b2ff49b367e867a34ed3e04bc82a05bb6c6dc543/apps/discrete-branches). The chapters on [species relationships](chapters/species.md) and [changing genealogies](chapters/mosaics.md) also follow the sampling strategies of [guenomu](https://github.com/leomrtns/guenomu/tree/033bd1c94db14ef17e547c5f4d2ddc9305e919ac) and [recomb-biomc2](https://github.com/leomrtns/recomb-biomc2/tree/1858e01db5ecd37523437c442518a6f243be9051). Timings refer to the particular experiments described in the text. A method discussed alongside an implementation may require additional work to use it in that software.
