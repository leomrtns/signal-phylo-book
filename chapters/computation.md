# The cost of repeated calculations

## Decide which work belongs to the calculation

A single comparison includes several costs. For example, comparing two unrooted trees requires aligning taxon labels, extracting compatible bit representations, identifying the shared splits and scoring the remaining differences. In a search that evaluates thousands of trees against a fixed reference, repeating the first tree's preparation can cost more than improving the final arithmetic. An application may run the same scoring function inside optimisation, resampling, simulation or interactive exploration. Separating the score from the statistical procedure allows the caller to choose the repetition scheme.

Let $A$ be one-off preparation time, $c_0$ the time per ordinary call and $c_1$ the time per prepared call. At $m$ calls the saving is $m(c_0-c_1)-A$. For $c_1<c_0$, preparation pays for itself once $m>A/(c_0-c_1)$. Include the cost of reconstructing the preparation whenever its inputs change. A costly reusable object tied to one topology may have a long life in ancestral reconstruction and a very short life in tree search.

Workspaces solve a related problem. An immutable preparation stores information about a particular reference. A mutable workspace owns temporary arrays that can be reused even for a different reference after resetting the relevant entries. Allocate one workspace per simultaneous worker. Its capacity may retain the largest calculation it has seen. Estimate the peak memory requirement as
$$
\begin{gathered}
M_{\mathrm{peak}}\approx M_{\mathrm{input}}+M_{\mathrm{shared}}+p M_{\mathrm{worker}}\\
{}+M_{\mathrm{output}}+M_{\mathrm{overhead}}.
\end{gathered}
$$
This expression gives a reason to cap the number of workers $p$ on memory-limited machines. If the output is a dense matrix of pair distances, the output alone may dominate.

A header brings declarations into a compilation unit. Dynamic linking usually maps code and read-only data into the process, with pages brought into physical memory on demand. Code pages can be shared across processes. Heap allocations for trees, matrices, workspaces and stored results depend on calls and ownership. Repository size includes sources, tests, documentation and measurements. Measure the installed program, the pages it actually touches and its working arrays when assessing deployment.

### One likelihood evaluation or a whole fit?

Consider the [mixed model calculation](mixed-models.md#what-can-we-reuse) with eight observations per group. The [Curupixá benchmark](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/benchmarks/regression.c) uses synthetic Gaussian responses and two fixed columns. For 512 rows the 64 independent intercepts have a common standard deviation fixed at 0.6 times the residual standard deviation. The three calculations profile the fixed coefficients and residual variance. They agree on a log likelihood of $-333.1554574$.

The [archived measurements](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/benchmarks/regression.tsv) give median CPU times of 39.1 milliseconds including dense factorisation, 713 microseconds with the dense factor already available and 10.8 microseconds with the grouping prepared. The last calculation eliminates each intercept separately. The [experiment](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/docs/regression.md#reproducible-comparisons) used seven blocks after warm-up, one thread, GCC 14.2 and a Release shared library on an AMD EPYC 9V74. Changing the scale requires a new dense factor. The group assignments can be retained through the search.

The binary rows in the same timing file measure an entire penalised quasi-likelihood fit. The supplied random-effect covariance stays fixed while the working diagonal changes. Reconstructing the covariance from its factor once per fit reduced the recorded 512-row time from 386 to 232 milliseconds. Each iteration still factors a new working matrix. Dividing this time by the Gaussian time would compare different responses, different criteria and different amounts of optimisation.

## Compact trees and directional calculations

With $V$ vertices, a tree can store parent, first child and next sibling as three 32-bit indices per vertex. Five hundred tips in a rooted binary tree give $V=999$ and 11,988 bytes of raw connectivity. Two traversal orders add 7,992 bytes. Labels, lengths, likelihood vectors, alignment padding and allocator costs are separate. Storing the orders only for active trees can save substantial memory in a posterior sample. Multifurcations use the same structure. A separate two-child representation may help a particular binary calculation, but converting back and forth after rearrangements has its own cost.

The stored top node supplies an orientation for traversals. Biological rootedness determines which answers are meaningful. For a quantity depending on the component beyond a directed edge, let $m_{u\to v}$ summarise the side containing $u$ after cutting edge $uv$. A common recurrence is
$$
m_{u\to v}=F_u\left(\{m_{w\to u}:w\in N(u),\,w\ne v\}\right).
$$
A postorder traversal obtains all messages toward the storage root. A preorder traversal supplies the remaining ones. At a binary internal junction only two other sides enter each calculation. At a multifurcation, an associative combination allows prefix and suffix products to exclude each neighbour in constant additional time per edge after a linear scan. The total cost still depends on the size of a message and the cost of combining it. An array indexed by species lineages or by character states can be much larger than a scalar.

For all-pairs patristic distances, generate pairs exactly once at their lowest common ancestor, using the two descendant paths. Subtracting twice the common depth from the sum of tip depths is algebraically correct but can lose the entire signal when both depths include a shared length of $10^{20}$ and the terminal difference is one. For the archived 500-tip experiment, constructing the full matrix on a random tree fell from 3,504 to 439 microseconds after reorganising the pair calculation. A caterpillar tree took 794 microseconds after the change. If only sums by group are needed, directional summaries may avoid writing this quadratic matrix entirely.

Bit sets accelerate comparisons involving groups of tips. A common taxon order packs each split into $\lceil n/64\rceil$ machine words. Complement a split only over the observed taxa when missing taxa have a separate mask. In a pruning algorithm, moving surviving taxa to a compact prefix shortens later operations. Removing tips can turn a side into the larger of the two sides, produce a trivial split or make two splits identical. Restoring a canonical orientation and removing duplicates after every shared cherry can become costly. With compatible splits from a tree, several collapses can be combined. Arbitrary conflicting rows need their own validity argument. In the archived approximate subtree prune and regraft comparison, preserving assignment tie order was essential for reproducing the sequence of pruning decisions.

## Measuring useful work

The original Curupixá and biomcmc-lib comparison used 1,000 random binary trees with matching histories. The table gives microseconds per operation, with the median over five pinned runs. Construction excludes the generation of the histories. The experiment measured calls through each library, including validation and accessors.

| Operation | Curupixá 50 tips | biomcmc 50 | Curupixá 500 | biomcmc 500 |
| --- | ---: | ---: | ---: | ---: |
| Construct | 7.27 | 19.14 | 93.02 | 271.23 |
| Follow postorder links | 0.96 | 1.39 | 10.50 | 37.10 |
| Read cached postorder | 1.13 | 0.50 | 9.49 | 18.96 |
| Rearrange, refresh and traverse | 2.49 | 1.00 | 11.13 | 14.21 |

The ranking changes with tree size and operation. Repeated traversal of a single tree already resident in cache can differ from scanning a large collection. In later trials on 500-tip trees separated by five moves, grouping shared-cherry reductions shortened approximate rearrangement distance from 9,699 to 3,197 microseconds. For twenty moves it shortened 21,510 to 13,886 microseconds. Both implementations exceeded the 20-second process limit on independent 500-tip pairs. A timeout is a censored observation. Neither a relative speed nor a distance can be inferred for those pairs.

Three memory measurements answer different questions. Allocation count often exposes repeated setup. Cumulative bytes requested can be large even when every block is released immediately. Peak resident set size (RSS) includes physical pages resident at the high-water mark of the process, including shared libraries and inputs. A worker pool can reduce cumulative allocation and increase peak memory at the same time. For repeated calls, compare cold setup, a warmed workspace and the complete application separately.

## Batching and parallelism

For independent tasks, a rough model of elapsed time is
$$
T_p\approx A+H_p+\frac{mc}{p}+I_p+B_p.
$$
Here $H_p$ covers dispatch and synchronisation, $I_p$ the excess time from uneven assignment and $B_p$ additional costs such as contention for memory bandwidth. The potential saving $mc(1-1/p)$ must exceed these overheads. Amdahl's law gives the ideal speedup bound $1/(s+(1-s)/p)$ for serial fraction $s$ [@amdahl1967]. Both models explain why increasing thread count can slow a small job.

Curupixá offers serial calls and explicit batches. A caller can group $g$ consecutive items into a block. Larger blocks reduce scheduling overhead while smaller ones accommodate uneven workloads. With $m$ items and a requested thread limit $p$, the batch scheduler uses at most $\min(p,\max(1,\lfloor m/g\rfloor))$ workers for a positive budget, subject to runtime availability. A final partial block is still processed. The library can run in a serial build. An optional [OpenMP](https://www.openmp.org/specifications/) build may reuse runtime workers across parallel regions.

Archived median elapsed microseconds per batch show how reuse and scheduling interact.

| Workload | Individual calls | Serial batch | Four-thread budget |
| --- | ---: | ---: | ---: |
| 32 approximate rearrangement distances, 100 tips | 5,391 | 3,690 | 1,228 |
| 128 unrooted gene family reconciliations, 500 tips | 10,328 | 9,360 | 2,702 |
| 16 likelihoods, 500 tips | 18,085 | 18,312 | 6,048 |
| 128 determinantal subset draws, 512 rows | 3,644 | 3,872 | 1,212 |

The first row gives a speedup of about 4.39 relative to individual calls, and 3.00 relative to the serial batch. Only the latter comparison holds the batching strategy fixed. For eight Robinson–Foulds comparisons on 50 tips, automatically grouping short jobs took 8.8 microseconds against 40.3 with one item per block at the same four-thread budget. The shared Linux host had five visible logical processors and a four-CPU quota. Small timing differences on another machine may reverse.

In an application, let one layer decide how many threads to use. MPI ranks, Python executors, a numerical library, compression and OpenMP can all claim the same cores. Curupixá leaves MPI to the application. A nested Curupixá batch runs serially in an active parallel region of the same OpenMP runtime. Other thread pools may be invisible. Set the inner thread budget to one if an outer executor already distributes the work. Keep language callbacks within the host runtime's threading rules and catch exceptions before they cross a C interface.

For a batch callback, index scratch by worker and scientific results by item. Supply an array of per-item statuses if partial failures matter. Curupixá reports the first failed input by input index after completion. Thread-local diagnostic state supports independent callers. Correct lifetimes, synchronisation of mutation and thread safety of user-supplied callbacks still belong to the application.

## Reproducibility under scheduling changes

A globally locked pseudorandom generator can produce a perfectly reproducible sequence of words while giving a different sequence to each replicate on every run. Associate random state with the scientific task. For example, seed the stream for bootstrap replicate 937 by the experiment seed and global index 937, regardless of its worker or MPI rank. Preserve the same mapping if tasks migrate between processes.

Core's `crpx_rng_stream` stores four 64-bit words for the xoshiro256++ generator [@blackman2021]. It uses SplitMix64 for initialisation. Its seed zero is reproducible. The historical Runtime context interprets a zero seed as a request for operating-system entropy. Record the generator implementation and seeding convention as well as the seed. Distinct stream IDs give distinct starting states for a fixed seed. For an explicit partition of a generator sequence, `crpx_rng_stream_jump()` advances by $2^{128}$ transitions and `crpx_rng_stream_long_jump()` by $2^{192}$. Allocate blocks before dispatch and bound consumption in raw draws, since rejection sampling can consume several words per variate.

To draw uniformly among $b$ indices, a direct remainder is biased unless $b$ divides $2^{64}$. Multiply a uniform word $x$ by $b$, obtaining high and low 64-bit halves. Reject when the low half is below $2^{64}\bmod b$ and otherwise use the high half [@lemire2019]. The accepted count is a multiple of $b$ and the accepted preimages are equally numerous for each result. Buffering many draws at one bound amortises threshold calculation.

Run reproducibility checks at several levels. Compare raw output words, sampled indices, complete partitions or topologies and final numerical summaries. Identical random draws can still give different floating-point results if reductions occur in a different order. A fixed reduction tree and deterministic tie rules help. Statistical test batteries such as TestU01 examine properties of generated sequences [@lecuyer2007]. They do not establish independence for an arbitrary assignment of parallel streams.

## Vectorisation and processors

Single instruction, multiple data (SIMD) operations are most useful when many adjacent elements undergo the same calculation. Examples include bitwise comparisons, feature distances and matrix products. Tree traversals often contain unpredictable branches and indirect memory accesses. Grouping repeated site patterns and arranging state vectors contiguously can make the inner arithmetic easier to vectorise even if the traversal itself remains scalar.

In one DNA comparison experiment, representing ambiguity codes with a lookup table and accumulating integer counts reduced the time for 4,096 mixed sites from 23.8 to 10.5 microseconds with portable GCC and 32.4 to 12.5 with portable Clang. Compiling for AVX2 and fused multiply-add gave 10.4 and 3.6 microseconds respectively after the change. These results depend on compiler, processor and data. A function that stops after an error threshold must still identify the first excess difference even if a machine instruction compares many sites simultaneously.

Inspect compiler vectorisation reports, then time the installed public call. Verify numerical equivalence including ties, extreme values and missing observations. Specialised instructions require a compatible machine or a runtime dispatch path. A GPU implementation also incurs data transfer, kernel launch and software maintenance. Repeated large dense calculations that keep inputs resident are stronger candidates than short irregular traversals. OpenMP target offload requires compiler and device support and a suitable data mapping.

## Sketches and landmarks

For very large sets, a sketch can reduce the cost of finding candidate pairs. For MinHash, take two non-empty sets $A,B$ and assign independent, identically distributed continuous random priorities to the items. Use the same priority for an item in both sets [@broder1997]. The lowest-priority item in $A\cup B$ is equally likely to be any item. The minima agree precisely when this item belongs to the intersection. Hence the match probability is the Jaccard similarity $J=|A\cap B|/|A\cup B|$. With $m$ independent trials the standard error is $\sqrt{J(1-J)/m}$. Bottom-$k$ sampling retains the $k$ smallest distinct hashes of the union under one ordering. This is sampling without replacement and has a different variance.

For weighted keys, ProbMinHash estimates probability Jaccard similarity by comparing winners of shared exponential races [@ertl2022]. Weighted Jaccard, $\sum_x\min(a_x,b_x)/\sum_x\max(a_x,b_x)$, is a separate quantity. For a distinct-key count, HyperLogLog uses $m$ registers with typical relative error approximately $1.04/\sqrt m$ [@flajolet2007]. For individual frequencies under non-negative updates, Count-Min gives upper bounds by taking the smallest counter across independent hash rows [@cormode2005]. Each method discards different information. Canonicalise tree splits in a common taxon order before hashing. For sequence words, decide whether reverse complements, gaps and ambiguous states represent the same observation.

A landmark representation stores $z(x)=(d(x,\ell_1),\ldots,d(x,\ell_m))$ for fixed reference objects. This costs $nm$ distances for $n$ observations. The landmarks may be external to the sample. When $d$ is a metric, the triangle inequality gives
$$
\begin{gathered}
\max_j |z_j(x)-z_j(y)|\le d(x,y)\\
\le\min_j\{z_j(x)+z_j(y)\}.
\end{gathered}
$$
The lower bound can exclude candidates from a radius search before calculating the full distance [@chavez2001]. The upper bound gives an early feasible radius. The Euclidean distance between landmark rows is another useful representation, with its own scale and geometry. Validate the approximation on held-out pairs, particularly unusual observations. An approximate rearrangement distance needs a separate proof of the triangle inequality before these bounds can be used for exact pruning.

## Reproducibility records

The [native tree comparison](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/tree-pairs-2026-12-21/REPORT.md), [later improvements](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/tree-pairs-2026-12-21/improvements/summary.csv), [batch results](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/batches.tsv) and [compiler experiments](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/benchmarks/vectorisation.tsv) give the historical measurements quoted here.
