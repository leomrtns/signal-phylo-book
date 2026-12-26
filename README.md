# Signal and Noise in Phylogenetics

*Computational statistics, machine learning and signal processing in phylogenomics*

[Read the book](https://leomrtns.github.io/signal-phylo-book/) · [PDF](https://leomrtns.github.io/signal-phylo-book/signal-and-noise.pdf) · [EPUB](https://leomrtns.github.io/signal-phylo-book/signal-and-noise.epub)

How much of the variation in four measurements can we associate with a particular tree? In the [first chapter](chapters/signals.md) we calculate it twice, changing only the positions of two species. We then ask what happens if we use the tree to smooth the observations or to estimate a rate of evolution.

The [preface](index.md) suggests other starting points. The five parts cover signals on trees, estimation and sampling, learning from observations, diversity and uncertainty, and the analysis of gene families and computational costs. [Quarto's chapter list](_quarto.yml) gives the reading order. Each chapter is a Markdown file that can also be opened in Obsidian.

## Reading and publishing

Open this directory as an Obsidian vault and begin at `index.md`. Quarto resolves the citation keys in [references.bib](references.bib) and produces the [bibliography](https://leomrtns.github.io/signal-phylo-book/references.html). The web and EPUB editions use MathML.

Install [Quarto](https://quarto.org/docs/get-started/) to render the book. The first edition was built with Quarto 1.8.27 and XeLaTeX. If you need a TeX distribution for the PDF, run `quarto install tinytex` once. From the repository root, use the command for the edition you are working on.

```sh
# Preview the website locally while editing.
quarto preview --to html

# Build the website and both downloads in _book/.
quarto render
```

Commit the Markdown, configuration, bibliography and figures to `main`. After checking the complete render, run `quarto publish gh-pages --no-render` from the same checkout to publish those files. GitHub Pages serves the root of `gh-pages`. A push to `main` alone changes the manuscript. The [Pages deployment](https://github.com/leomrtns/signal-phylo-book/actions) starts when the rendered branch changes.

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
| [Curupixá applications](https://github.com/leomrtns/curupixa-apps/tree/b2ff49b367e867a34ed3e04bc82a05bb6c6dc543/apps/discrete-branches) | Extend [tree search](chapters/tree-search.md) with topology recovery at a fixed time budget. Record the starting tree, simulated truth where available and cost of rescoring. |
| [Obuina](https://github.com/leomrtns/obuina/tree/5c671aa35950836d9c5eb7f1a9d66bba240f17ff) | See the [discrete](chapters/likelihood.md) and [continuous](chapters/traits.md) reconstructions and the six placements in the binary association example. What happens to the test if the transition rate has to be estimated from the phenotype? |
| [guenomu](https://github.com/leomrtns/guenomu/tree/033bd1c94db14ef17e547c5f4d2ddc9305e919ac) | Compare the [conditional distribution of gene trees](chapters/species.md) under exact normalisation and auxiliary sampling with the same input frequencies. |
| [recomb-biomc2](https://github.com/leomrtns/recomb-biomc2/tree/1858e01db5ecd37523437c442518a6f243be9051) | Use the [mosaic calculation](chapters/mosaics.md) to test which prior a particular boundary update preserves. Compare the local and swap scores. |
| [Itauba](https://github.com/leomrtns/itauba/tree/ab1ea6635dbeb2af6b8570a816a7e100060a032a) | Take the [simplex example](chapters/selection.md) through spectral unmixing. What changes when we remove a baseline or project the spectra before estimating the pure components? |
| [phyloSMC](https://github.com/leomrtns/phyloSMC/tree/d0db0a180f6df68d9b7853fa29ce20a2289cb0cc) | Follow [tree proposals](chapters/proposals.md) with sequential Monte Carlo. Compare annealing the likelihood with introducing one taxon at a time. Derive the incremental weights and examine loss of diversity after resampling. |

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
