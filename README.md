# Signal and Noise in Phylogenetics

*Computational statistics, machine learning and signal processing in phylogenomics*

[Read the book](https://leomrtns.github.io/signal-phylo-book/) · [PDF](https://leomrtns.github.io/signal-phylo-book/signal-and-noise.pdf) · [EPUB](https://leomrtns.github.io/signal-phylo-book/signal-and-noise.epub)

How much of the variation in four measurements can we associate with a particular tree? In the [first chapter](chapters/signals.md) we calculate it twice, changing only the positions of two species. We then ask what happens if we use the tree to smooth the observations or to estimate a rate of evolution.

The [preface](index.md) suggests other starting points. The six parts cover signals on trees, estimation and sampling, learning from observations, diversity and uncertainty, separating signals, and the analysis of gene families and computational costs. [Quarto's chapter list](_quarto.yml) gives the reading order. Each chapter is a Markdown file that can also be opened in Obsidian.

## Reading and publishing

Open this directory as an Obsidian vault and begin at `index.md`. Quarto resolves the citation keys in [references.bib](references.bib) and produces the [bibliography](https://leomrtns.github.io/signal-phylo-book/references.html). The web and EPUB editions use MathML.

Install [Quarto](https://quarto.org/docs/get-started/) to render the book. The first edition was built with Quarto 1.8.27 and XeLaTeX. If you need a TeX distribution for the PDF, run `quarto install tinytex` once. From the repository root, use the command for the edition you are working on.

```sh
# Preview the website locally while editing.
quarto preview --to html
# Build the website and both downloads in _book/.
quarto render
```

Commit the Markdown, configuration, bibliography and figures to `main`. 
After checking the complete render, run `quarto publish gh-pages --no-render` from the same checkout to publish those files. 
GitHub Pages serves the root of `gh-pages`. 
A push to `main` only changes the repo, which is independent from the deployment of pages. 
That is, without the `quarto publish gh-pages` the new site will not be deployed.  
The [Pages deployment](https://github.com/leomrtns/signal-phylo-book/actions) starts when the rendered branch changes.

So to make sure your changes go live:
```
git add .; git commit -m "updating book"; git push origin main # this is the usual push (explicitly to main branch, here)
quarto publish gh-pages # pushes to gh-pages branch
```

### Reading themes and figures

The web edition follows the device colour scheme on first visit. Select **Dark mode** or **Light mode** beside the download icon in the sidebar to save a choice in this browser. On a phone, open the contents menu first. Select a figure to enlarge it. The PDF, EPUB and browser print layout use the light figures.

The author's eight WebP backgrounds in [backgrounds](backgrounds/) come from the supplied archive `phylobook_background.tgz`. The preface pairs wave trains with the declination header. Chapters and references pair the barometer with the contour header. [book.css](book.css) controls their placement and contrast. [dark.scss](dark.scss) sets Quarto's dark colours.

Give each plot a `#fig-` identifier, caption and alternative text, as in the [preface](index.md). Link the light PNG from `figures/` in the manuscript and save its dark counterpart under the same filename in `figures/dark/`. [book.lua](book.lua) pairs them inside one HTML figure. If the counterpart is missing, the filter warns and leaves the original visible.

Both sets are checked in. Rendering the book needs no Node.js installation. To reproduce the dark plots from the existing light palette, run `node tools/dark-figures.cjs` with `pngjs` 7 available. The [script](tools/dark-figures.cjs) maps ink colours and interpolates antialiased edges at the original resolution. It rewrites every corresponding dark PNG. Check the palette before using it with new plots, especially the labelled cells in `rates.png` and the matrix bounds in `sharing.png`. After rendering, check that each caption has one visible plot and that selecting it enlarges the same version in each mode.

The seven-tip interchange in [tree proposals](chapters/proposals.md) is a pair of plain text diagrams. Check their foreground and background in each theme as well as the PNGs. At narrow widths the trees stack. In the PDF the filter keeps both on one page. To reproduce the [mosaic figure](figures/mosaic.png), run `python3 tools/mosaic.py` with Matplotlib, then run the dark plot script.

## Continuing the book

Read [AGENTS.md](AGENTS.md) for the editorial conventions. The [original study notes](https://github.com/leomrtns/signal-phylo-book/blob/00eb6f41c15570a46cc468c257e03b0cbeeb7e08/261226.curupixa-study.md) survive in the history. The current chapters replace that file. The scientific question determines where a method belongs, including methods we have yet to implement.

The following revisions give starting points for comparing the book with the author's software. The first two contain the main examples of the first edition. For the other projects the links identify material to investigate. They do not imply chapter coverage.

| Source and starting revision | What to examine next |
| --- | --- |
| [Curupixá](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd) | Compare the public interfaces, method descriptions and measurements in `benchmarks/`. Check which assumptions change when a method is applied to a new state space or distance. |
| [Curupixá mixed models](https://github.com/leomrtns/curupixa/tree/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076) | See the [quartet experiments](#repeated-measurements-and-mixed-models). How does adding a crossed laboratory effect change the likelihood approximation? |
| [Curupixá applications](https://github.com/leomrtns/curupixa-apps/tree/b2ff49b367e867a34ed3e04bc82a05bb6c6dc543/apps/discrete-branches) | Extend [tree search](chapters/tree-search.md) with topology recovery at a fixed time budget. Record the starting tree, simulated truth where available and cost of rescoring. |
| [Obuina](https://github.com/leomrtns/obuina/tree/5c671aa35950836d9c5eb7f1a9d66bba240f17ff) | See the [discrete](chapters/likelihood.md) and [continuous](chapters/traits.md) reconstructions and the six placements in the binary association example. What happens to the test if the transition rate has to be estimated from the phenotype? |
| [guenomu](https://github.com/leomrtns/guenomu/tree/033bd1c94db14ef17e547c5f4d2ddc9305e919ac) | Compare the [conditional distribution of gene trees](chapters/species.md) under exact normalisation and auxiliary sampling with the same input frequencies. |
| [recomb-biomc2](https://github.com/leomrtns/recomb-biomc2/tree/1858e01db5ecd37523437c442518a6f243be9051) | Use the [mosaic calculation](chapters/mosaics.md) to test which prior a particular boundary update preserves. Compare the local and swap scores. |
| [Itauba](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b) | See [separating signals](#separating-signals). Which mixture fractions remain identifiable when the two quartet trees have unknown branch lengths? |
| [phyloSMC](https://github.com/leomrtns/phyloSMC/tree/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc) | See [sequential Monte Carlo](chapters/sequential.md) and [rejuvenation](chapters/rejuvenation.md). Compare the existing NNI move with proxy-ranked multiple tries and delayed acceptance on the same set of taxa and at the same computing cost. |

For example, to inspect changes to Curupixá without writing to that repository, fetch the public sources into a separate checkout.

```sh
git clone https://github.com/leomrtns/curupixa.git ../curupixa
git -C ../curupixa log --oneline db1f98e..origin/main -- docs include src benchmarks tests
```

Check the default branch and use the corresponding revision for each project. Read the implementation, tests and cited work behind a change before revising the exposition. Keep links to historical experiments pinned. Advance a review point here only after recording what has been covered and what remains open. The first bibliography was assembled from the study notes and bibliographic records. A full check of each attribution against the primary text remains an editorial task.

### Rooting, dates and tree priors

At [Curupixá db1f98e](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd), compare [root selection](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/docs/rooting.md) with [clocks and priors](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/docs/priors.md). The [rooting chapter](chapters/rooting.md) follows the same quartet through three optimisations and a strict clock with dated tips. Its Python calculation checks the edge search by enumerating pairs. The [proposal chapter](chapters/proposals.md) counts histories, conditions on a labelled root division and derives branching age densities for contemporary samples. The examples and the root location plot are calculations for this book.

For the software comparison see `src/rooting.c`, `src/clock.c`, `src/molecular_clock.c` and `src/tree_prior.c` and the CTest cases `rooting`, `clocks` and `tree_priors`. The serial sampling example extends the calculation beyond those contemporary-tip priors. Next, compare an uncertain root integrated over all edges with a root fixed at the minimum of a distance criterion. How much do the inferred age and its interval depend on that choice when the sample dates are concentrated in just one clade?

The new bibliographic records were cross-checked against the Curupixá references, the [FastRoot bibliography](https://github.com/uym2/MinVar-Rooting/blob/4a122a44c29cd9bdc2c1db5aa977dc47caa23d12/README.md#publications), [BEAST 2](https://github.com/CompEvol/beast2/tree/a8e27d1e38a9caa1b4604f3ebc83b90c6baac3b1/src/beast/base/evolution), the [RevBayes tutorials](https://github.com/RevBayes/revbayes_tutorial/tree/390a3d78ce63dc7c08cb37e172eefff67b61c42d/tutorial_TeX) and the [msprime bibliography](https://github.com/tskit-dev/msprime-1.0-paper/blob/d51b2436310da4f0e909a1964b1f7dc93c2d8ecb/paper.bib). A check against the full primary texts remains open. In particular, keep the zero-distance convention for MAD and the midpoint interval for autocorrelated rates tied to the implementation.

### Obuina and the uncertainty of ancestral states

The [discrete reconstruction](chapters/likelihood.md) compares coherent assignments with nodewise sets, then compares unordered and adjacent transitions at the same mean jump rate. The [continuous examples](chapters/traits.md) examine an unobserved clade, two Brownian rate conventions and the identifiability of attraction and diffusion decay. The [association example](chapters/traits.md#how-much-evidence-is-there-in-a-perfect-association) enumerates all six placements under exchangeability and under an independent binary process. Compare [the score and randomisation conventions](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/docs/association.md) with the [SciPy permutation test references](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.stats.permutation_test.html#references). The variance and ancestral density figure uses the equations in that chapter. At [Obuina 5c671aa](https://github.com/leomrtns/obuina/tree/5c671aa35950836d9c5eb7f1a9d66bba240f17ff) see `src/discrete.c`, `src/continuous.c`, `src/gaussian.c` and their numerical tests. The examples were checked with Curupixá db1f98e. The older [validation archive](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/validation/README.md) records its own revisions.

For the OU references see the [authors' model documentation](https://github.com/kingaa/ouch/blob/a81e0bd40ae22798c481fc640a0ffa17ddefa045/R/hansen.R) and [citation records](https://github.com/kingaa/ouch/blob/a81e0bd40ae22798c481fc640a0ffa17ddefa045/man/macros/citations.Rd). The calculation for declining diffusion follows [Obuina's model specification](https://github.com/leomrtns/obuina/blob/5c671aa35950836d9c5eb7f1a9d66bba240f17ff/docs/methods.md#early-high-disparity). Check the linked Ely and Machado preprint against the primary text before attributing the example or parameter conventions to it.

Next, vary the depth and measurement error of one earlier observation. How much information about attraction remains after profiling the diffusion variance? For discrete characters compare an adjacent chain with a thresholded continuous trait on the same tree. Keep the ordered likelihood in the worked example distinct from Obuina's ordered parsimony option.

### Sampling trees, gene families and breakpoints

The [Bayesian introduction](chapters/bayesian.md) and [multiple-try example](chapters/proposals.md) use the same binary quartet. The Python examples check the effect of discarding rejections and enumerate both proposal lists with rational arithmetic. The [recombination chapter](chapters/mosaics.md) continues with seven columns and all 2,187 mosaics. Forward and backward summation gives the same tree and breakpoint probabilities as enumeration. The first-stage prior example and finite auxiliary chain in [species relationships](chapters/species.md) are also constructed examples. None of these numbers is a measurement of a software run.

For *guenomu* compare the [published model and protocol](https://github.com/leomrtns/guenomu/tree/033bd1c94db14ef17e547c5f4d2ddc9305e919ac/docs/papers) with `src/mcmc_chain_proposal.c`, `src/mcmc_chain_common.c` and `src/control_file.c`. Distinguish the normalised model, a finite inner simulation and the omission of the partition function in the reported analyses. For a small copy set, enumerate the reconciliation scores including all permissible roots. How do the species split probabilities change as the number of auxiliary transitions increases? Separately test the proposal probabilities for rerooting and successive short SPR moves before relying on symmetry.

For *recomb-biomc2* see the [method notes](https://github.com/leomrtns/recomb-biomc2/blob/1858e01db5ecd37523437c442518a6f243be9051/docs/methods.md), `src/update_chain_topology.c`, `src/update_chain_params.c` and `src/summary_cluster.c`. The Al-Awadhi derivation retains the initial split ratio even when the intermediate and outer temperatures agree. The next comparison should enumerate the actual split and merge probabilities including the ends of the alignment, then compare each local log ratio with the change in the score used in a swap. Use more than four taxa to test variation in the number of neighbours at each distance. The quartet alone cannot detect shape-dependent row sums.

The four author-supplied articles were read from `guenomu_and_recomb.tgz` outside the repository. For the published details see the [author's records](https://github.com/leomrtns/leomrtns.github.io/blob/01ab5d4b63c4dbb4ced4ba11238a239c794830d4/publications/data/orcid-works.json) and the [recombination bibliography](https://github.com/leomrtns/recomb-biomc2/blob/1858e01db5ecd37523437c442518a6f243be9051/docs/references.md). The generalised multiple-try ratio was checked against [Pandolfi, Bartolucci and Friel, equation 4](https://github.com/mlresearch/v9/blob/c6bef1f1ccd84dba4757a1041d23618c274261e0/pandolfi10a/pandolfi10a.pdf). The two recombination articles give F. Al-Awadhi for the 2004 reference, whereas the software bibliography gives different initials. The book follows the articles. Confirm the publisher record when available. The fixed-grid formula here comes from the 2010 paper, equation 7.

### Sequential Monte Carlo and rejuvenation

The [first SMC chapter](chapters/sequential.md) covers power increments, conditional ESS, genealogies, evidence, taxon insertion and filtering. The [proposal chapter](chapters/proposals.md) derives selection corrections, including local balancing, i-SIR and a common auxiliary centre. The [rejuvenation chapter](chapters/rejuvenation.md) compares moves and distinguishes retaining Markov states from weighting a whole proposal path.

At [phyloSMC d0db0a1](https://github.com/leomrtns/phyloSMC/tree/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc) compare [the tutorial](https://github.com/leomrtns/phyloSMC/blob/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc/docs/tutorial.md) with `src/phylosmc.c`, `src/particle.c`, `src/moves.c`, `src/parameters.c` and `src/observations.c`. The [weight routines](https://github.com/leomrtns/curupixa/blob/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd/src/particle_weights.c) are in Curupixá. All 12 phyloSMC tests passed against that revision. The implementations of [annealed SMC](https://github.com/liangliangwangsfu/annealedSMC/tree/bfab06d7944ff4370c90a3b247ba50c77120861b) and [guided placement](https://github.com/OnlinePhylo/sts/tree/36594a5851da6539b892c4519841910b87b2dbae) are useful comparisons. The additional kernels and multiple-insertion calculation in the text go beyond this phyloSMC revision.

Reproduce the [missing-tip measurements](examples/missing-tip.tsv) with `python3 tools/smc_missing.py /path/to/phyloSMC > missing-tip.tsv`. The [script](tools/smc_missing.py) includes the input alignment and command options. The archived runs used Linux x86-64, GCC 14.2, CMake 3.31.10, Release mode and one worker, with the Curupixá checkout above supplied through `FETCHCONTENT_SOURCE_DIR_CURUPIXA`. Use the evidence on its original scale when recomputing standard deviations. The online proposal counts reported by the CLI are for the final addition. Its surviving ancestors refer to the entire run.

Run `python3 tools/smc_quintet.py` with NumPy and Matplotlib to reproduce the [five-tip figure](figures/smc-quintet.png), then generate its dark version as above. The [script](tools/smc_quintet.py) checks detailed balance and calculates finite-population second moments. The example uses fixed lengths and multinomial resampling at fixed powers. The transition matrices were independently checked by explicitly summing over both selected slots, including duplicates. The second moment recursion was checked by direct summation over two parents and two children. Do not use the multinomial second moment formula for systematic resampling.

#### Review of the multiple-try notes

The supplied `261211.SMC_rejuvenation_MTM.md` was treated as a set of claims to check. Its independent-list GMTM ratio, conditional ESS and two-state i-SIR numbers check out. The following points affect reuse.

- At a fixed power the ratio of raw score sums works for the actual reciprocal balancing convention. Removing a different scale from each list can preserve both selection laws and change the raw sum ratio. The book derives the correction and gives an example where omitting it moves an exact posterior away from stationarity.
- Conditional unbiasedness after a resampling decision differs from fitting the powers or the move on the same cloud. The two-particle example gives an exact finite-sample counterexample. It does not imply a particular direction of bias in phyloSMC.
- A move reversible for a score-tilted law uses both the old and new score sums when transporting particles at a fixed target. A reciprocal weight for averages of a stationary chain serves another purpose. The book proves the weighted construction for independent slots. A correlated implementation needs its own joint law.
- The integrator calculation needs a matched map and correction for each point. The identity for arbitrary maps does not generally hold if one applies a particular forward map to the entire inverse mixture. Compare the [seed and trajectory densities](https://github.com/MauroCE/IntegratorSnippets/blob/f09646c68b6fdb18982170ad8e5396c970567bcd/integrator_snippets/distributions.py#L271-L290) with the [waste-free chain](https://github.com/nchopin/particles/blob/3388c4bd30ab9acc5a27c970089230f93610b627/particles/smc_samplers.py#L673-L688).
- The venue for Glatt-Holtz and colleagues is *Transactions of Mathematics and Its Applications*. Compare the [bibliography of the multiproposal elliptical slice project](https://github.com/guillerminasenn/mess/blob/95aabf70e38421830ea19ab4d413b00be0826da4/README.md#references). The fixed-batch rotation in the book is a separate derivation. It does not reproduce that project's shrinking bracket.

#### Evidence for the recent methods

The [SFU annealed sampler](https://github.com/SFU-Stat-ML/ASMC-MTM_for_SEIR/blob/23b948edd38f68b871dc4714fc962a443eb17956/CAM-and-ASMC-AMTM/ASMC_AMTM/asmc_mtm.jl#L85-L115) and its [multiple-try kernel](https://github.com/SFU-Stat-ML/ASMC-MTM_for_SEIR/blob/23b948edd38f68b871dc4714fc962a443eb17956/CAM-and-ASMC-AMTM/ASMC_AMTM/mtmmove.jl#L37-L93) provide direct implementation evidence beyond the defence abstract. They use likelihoods for both lists. In the [compound auxiliary example](https://github.com/SFU-Stat-ML/cam-experiments/blob/15ee859bf5c8271af2c83dbd851b59a84af8ff20/experiments/banana_distribution/CAM_fullblock.jl#L85-L110), annealed SMC builds a reference population. Neither is a controlled phylogenetic comparison of proxy-scored GMTM. The [Yu and Wang project](https://github.com/wentYu/DAphyloSMC/tree/30647518edaa54eeb9fca04f8e23bc2c5c3535cd) is directly relevant to that comparison. Its predictor uses tree features. The textbook two-stage formula is derived independently and is not a validation of that code.

Other checks used the proceedings papers for [elliptical slice sampling](https://github.com/mlresearch/v9/blob/c6bef1f1ccd84dba4757a1041d23618c274261e0/murray10a/murray10a.pdf), [annealed flow transport](https://github.com/mlresearch/v139/blob/fe09bd692f98b8aa4a070e07423a8087c4314622/arbel21a/arbel21a.pdf) and [CRAFT](https://github.com/mlresearch/v162/blob/6e5018001ae66c64ab31fb3b1b8e91b30fe9bf9e/matthews22a/matthews22a.pdf), and the authors' materials for [rapidMTM](https://github.com/changwoo-lee/rapidMTM/tree/e24c881c120a89bcee807b1f9f99253554779f1d), [surrogate SMC](https://github.com/bonStats/smcdar/tree/392ae5a8447c705e326a82e85d4751ecc1a506a4) and [waste-free SMC](https://github.com/hai-dang-dau/waste-free-smc/tree/3d290dff4eec79151c0c4b7722226dbef5a40b9d).

Direct publisher, Crossref and arXiv lookups were unavailable during this revision. Some records rely on the supplied bibliography and associated project bibliographies. Check the primary texts before quoting the precise hypotheses or publication status of the results attributed in the notes to [Pozza and Zanella](https://doi.org/10.1093/biomet/asaf019), [Caprio and colleagues](https://doi.org/10.1214/26-EJS2502), [Li, Smith and Zhou](https://doi.org/10.1007/s11222-026-11018-0) and [Syed and colleagues](https://doi.org/10.1093/jrsssb/qkag082). The notes motivated the weighted move in the chapter. Verify the scope of the proposed MT-IT connection separately from the independent-slot proof. The integrator snippets reference presently uses the authors' preprint link. Check the [journal version](https://doi.org/10.1007/s42081-026-00381-x) and the [Doig and Wang preprint](https://arxiv.org/abs/2607.15499) when accessible. No priority or absence of a published comparison is inferred from this search.

Next, hold a pilot schedule fixed and compare the same local edit with repeated MH, delayed acceptance, proxy GMTM and a larger particle population. Record full and approximate pruning calls, wall time, changes in incompatible splits, distinct parents by lag and between-run evidence variation. Repeat with lengths estimated, including any affected age and rate prior factors. How much of the proxy ranking survives when branch lengths are uncertain?

### Repeated measurements and mixed models

The [mixed model chapter](chapters/mixed-models.md) uses [Curupixá 03ef66d](https://github.com/leomrtns/curupixa/tree/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076). Keep the earlier revision for the original examples and the phyloSMC experiment. Compare the [regression notes](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/docs/regression.md) and [tree preparation](https://github.com/leomrtns/curupixa/blob/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076/docs/traits.md#phylogenetic-mixed-models) with `src/regression.c`, `src/regression_internal.h`, `src/gaussian.c`, `src/mixed_regression.c` and `src/phylogenetic_regression.c`. The prior discussion supplied with the update described possible extensions. The code uses a tree or independent factor and a dense remainder. It does not implement every integration or sparse solver proposed there. The [timing comparison](chapters/computation.md#one-likelihood-evaluation-or-a-whole-fit) uses the project's archived observations.

The two quartet examples were constructed for the book. [The C driver](tools/mixed_quartet.c) fits the eight measurements and scores the binary pattern at fixed parameters. [The archived table](examples/mixed-quartet.tsv) gives the Gaussian diffusion rate and residual variance in squared measurement units per unit time and squared measurement units respectively. The Bernoulli rate is in squared log odds per unit time. The fitted probability conditions on the latent mode. Compare like criteria within a method. The experiments used Linux x86-64, GCC 14.2, CMake 3.31.10 and the default static Release build. All 74 tests passed, including `foundation_regression` and `comparative`.

After installing that revision in a separate prefix, with its `lib/pkgconfig` on `PKG_CONFIG_PATH`, reproduce the table and check the numerical results from the book root.

```sh
cc -std=c17 -O2 tools/mixed_quartet.c \
  $(pkg-config --cflags --libs --static curupixa-phylogenetics) -o /tmp/mixed-quartet
/tmp/mixed-quartet > /tmp/mixed-quartet.tsv
diff -u examples/mixed-quartet.tsv /tmp/mixed-quartet.tsv
python3 tools/mixed_quartet.py
node tools/dark-figures.cjs
```

Small changes in the last digits are possible across machines. [The Python calculation](tools/mixed_quartet.py) checks the archive by dense Gaussian profiling, a scalar mode equation and independently generated normal quadrature rules. It uses NumPy, SciPy and Matplotlib. The binary figure uses 256 standard normal nodes per average for the shared-branch integral. The script checks selected points with 384 and 512. The two integrals exploit the symmetry and independence of the two clades. They do not provide a general quadrature algorithm for tree models.

The reference checks used the [lme4 article source](https://github.com/lme4/lme4/blob/dd9dae7e20c2af724d6cefd18eecf5d7e51b35a4/vignettes/lmer.Rnw), its [quadrature references](https://github.com/lme4/lme4/blob/dd9dae7e20c2af724d6cefd18eecf5d7e51b35a4/inst/REFERENCES.bib), [brglm2](https://github.com/cran/brglm2/blob/ac158f24a98d265f03224ad99d6799f36f214f44/vignettes/iteration.Rmd), [gnm](https://github.com/cran/gnm/blob/9aa622ee41c504353ff2cc665688d61387f2360c/vignettes/gnm.bib), [ape](https://github.com/cran/ape/blob/82676497f56768c119ce5ba600e7c8db9f4ca486/man/corPagel.Rd), [phylolm](https://github.com/cran/phylolm/blob/44f1d389abff5e9a5825986ff6b4f37e8201bfac/README.md) and [Hadfield's course notes](https://github.com/jarrodhadfield/MCMCglmm/blob/3e68cfa931e60fe65423ffcbd0123b689f609390/bookdown/8.pedigree.Rmd). Journal and Crossref access was unavailable. Check the title of the [separate Hadfield and Nakagawa paper](https://doi.org/10.1111/j.1420-9101.2009.01915.x) against the publisher before adding its record. The citation in the chapter is to Hadfield's software article. The R formula illustrates the design conventions in the article. The numerical fits used C and Python.

Next, hold the tree, exposure times and coefficients fixed and add a laboratory term shared across clades. Compare integration conditional on the laboratory effects with the joint Laplace result, then repeat the comparison after fitting the variance components. Does the preferred rate change when each laboratory contributes observations to just one clade?

### Separating signals

The [peak example](chapters/spectral-signals.md) compares baseline estimates on the same observations, then follows a missing measurement through filtering and smoothing. The [two-source calculation](chapters/unmixing.md) continues the [simplex search](chapters/selection.md). Both extremes on the leading axis turn out to be equal mixtures. It compares the geometric assumptions of five selectors and the statistical assumptions of fixed fits, alternating estimation and supervised calibration. The [uncertainty chapter](chapters/mixture-uncertainty.md) follows the effect of duplicating a reference through the prior, the conditional distributions and three posterior probabilities. These are synthetic examples. The [site mixture](chapters/unmixing.md#what-proportion-of-sites-came-from-each-tree) is a calculation for this book. Itauba supplies the constrained fit to the frequency vectors. It does not calculate tree likelihoods.

At [Itauba 1d8dcf2](https://github.com/leomrtns/itauba/tree/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b) compare the [model catalogue](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/models.md) with `src/signal*.c`, `src/analysis*.c`, `src/unmix.c`, `src/poisson.c`, `src/calibration.c`, `src/kalman.c`, `src/bayes*.c` and `src/uncertainty*.c`. The [validation notes](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/validation.md) describe the scope of the software's own tests. The checks here used [Curupixá 03ef66d](https://github.com/leomrtns/curupixa/tree/03ef66d8e01193cf3e7d9062f7f224a3dd3ee076), CMake 3.31.10, GCC 14.2 and Python 3.12 on x86-64 Linux. All 61 CTest cases, 46 Python tests and both independent numerical comparisons (`tests/reference_checks.py` and `tests/extension_checks.py` against a shared build) passed.

To reproduce the [archived numbers](examples/itauba.tsv) and three figures, use separate sibling checkouts at those revisions. The [script](tools/itauba_examples.py) uses NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Run the following from the book directory with the Python dependencies and `pngjs` 7 available.

```sh
build=$(mktemp -d)
cmake -S ../itauba -B "$build" -DCMAKE_BUILD_TYPE=Release \
  -DFETCHCONTENT_SOURCE_DIR_CURUPIXA="$PWD/../curupixa" \
  -DITAUBA_WITH_BAYES=ON -DITAUBA_BUILD_PYTHON=ON \
  -DPython3_EXECUTABLE="$(command -v python3)" \
  -DCMAKE_INSTALL_PREFIX="$build/local" -DITAUBA_PYTHON_INSTALL_DIR=itauba
cmake --build "$build" --parallel
cmake --install "$build"
PYTHONPATH="$build/local" python3 tools/itauba_examples.py > "$build/itauba.tsv"
diff -u examples/itauba.tsv "$build/itauba.tsv"
node tools/dark-figures.cjs
```

The archive records the specimen order for projection counts. For UCLS, NNLS and FCLS it lists both coefficients for the first row followed by both for the second. The threshold rows give the probability by integration, the proportion of retained draws and its Monte Carlo standard error. The script enumerates the 16 labelled quartet patterns and the four assignments to internal vertices. It also checks the baseline normal equations, analytical fits and numerical integrals. Rounding can vary across machines. Signs and bases chosen by a singular value decomposition can affect a seeded search. Compare selected sets and repeat with other seeds before interpreting a difference.

Next, vary the internal lengths on the two quartets separately. With the four categories in the chapter, which contrasts still distinguish the fraction from the lengths? Repeat with all 16 patterns and with an alignment divided into contiguous blocks. Compare an interval from the independent-site likelihood with coverage under the [mosaic model](chapters/mosaics.md).

#### Sources for the spectral examples

The reference checks start with [Itauba's bibliography](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/provenance.md) and the references in the individual guides. The [airPLS manuscript](https://github.com/zmzhang/airPLS/blob/8a2f69d994745cbbc2d8fad1119c403d2fb2ce57/airPLS_manuscript.pdf) should be read with [Zhang's correction to equation 9](https://github.com/zmzhang/airPLS/issues/8#issuecomment-1860294594). For the two endpoint weights compare [the Python implementation](https://github.com/zmzhang/airPLS/blob/8a2f69d994745cbbc2d8fad1119c403d2fb2ce57/airPLS.py#L81-L83) with Itauba's C code. Eilers and Boelens (2005) is a technical report. Its historical URL in the airPLS manuscript is unverified.

Other checks used [spectral differentiation](https://github.com/cran/prospectr/blob/1ec6dc5f239a103e5700e236a47b141b732452e2/vignettes/prospectr.bib#L147-L155), [LOWESS](https://github.com/derb12/pybaselines/blob/c3016d4cbd7eeea6eeb1f1ca8067faf8565da9ac/pybaselines/polynomial.py#L602-L604), [baseline reweighting](https://github.com/derb12/pybaselines/blob/c3016d4cbd7eeea6eeb1f1ca8067faf8565da9ac/pybaselines/whittaker.py), [extended multiplicative correction](https://github.com/cran/EMSC/blob/3b2e47bdb8e000c1235e4a4964ef185ecfc98a70/man/EMSC.Rd#L58-L60), [smoothing splines](https://github.com/nignatiadis/SmoothingSplines.jl/blob/fd57e66bcc3bfd143e56c857a93448572d1b4831/README.md), Kalman's 1960 paper and [FilterPy's backward recursion](https://github.com/rlabbe/filterpy/blob/f8f1cfb9b3c4001fe1f0c9cdc1307beacfccb86f/filterpy/kalman/kalman_filter.py#L1793).

For the mixture models compare [the FCLS record](https://github.com/xiuheng-wang/awesome-hyperspectral-image-unmixing/blob/5d876c47bc753fbd4df58871be83920c2f2235ea/README.md#L56), [VCA projection code](https://github.com/inria-thoth/HySUPP/blob/d957591bb6df08aa445865b109cbb6f3ac15a091/src/model/extractors.py#L74-L145), [NMF updates](https://github.com/cran/NMF/blob/65d922b77f88c5cf12adeaddcaaa3f4ae35c7e4e/R/algorithms-base.R#L18-L85), [Huber's 1964 reference](https://github.com/cran/robustbase/blob/54c5cc98e27050a78bbd03be15f07a7ba88de62a/vignettes/robustbase.bib#L85-L92), [the PLS tutorial citation](https://github.com/cran/mdatools/blob/22aac0933bed4eb1121e40c7511fbccf950b95ec/man/pca.nipals.Rd#L24), [Robert's truncated Gaussian reference](https://github.com/jarrodhadfield/MCMCglmm/blob/3e68cfa931e60fe65423ffcbd0123b689f609390/bookdown/CourseNotes.bib#L426-L434) and [the posterior package](https://github.com/cran/posterior/blob/2e201d3236bd4febeac42971273c4dd1db83a970/man/rhat.Rd). Lee and Seung appeared at NIPS 2000, with the printed volume dated 2001. The 2005 VCA paper credits J. M. B. Dias, also known as José Bioucas-Dias.

The [Brouwer and Liò paper](https://github.com/mlresearch/v54/blob/620546f3464c52190dd15b5ddca4641e546669c9/brouwer17a/brouwer17a.pdf) explicitly states the exponential priors, Gaussian likelihood and gamma precision of Schmidt and colleagues. [NMFLibrary](https://github.com/hiroyuki-kasai/NMFLibrary/blob/ed44132dfe1b5495df685006b42259f0bd16bea3/README.md#L195) confirms the DOI.

Publisher, Crossref and OpenAlex access was blocked. Some details rely on bibliographies, particularly the [Chang and Plaza](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/extraction.md) entry. Check the original article before attributing implementation details to it. For ATGP, retain the existing [Ren and Chang (2003)](https://doi.org/10.1109/TAES.2003.1261124) record pending direct IEEE verification. Itauba's [analysis guide](https://github.com/leomrtns/itauba/blob/1d8dcf25f5f0efdef21df4bcf94bee766b6ae16b/docs/analysis.md) instead gives 2000 and DOI 10.1109/7.892673. Its provenance file gives 2000 and DOI 10.1109/7.892671. These cannot all identify the same article.
