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

## Continuing the book

Read [AGENTS.md](AGENTS.md) for the editorial conventions. The [original study notes](https://github.com/leomrtns/signal-phylo-book/blob/00eb6f41c15570a46cc468c257e03b0cbeeb7e08/261226.curupixa-study.md) survive in the history. The current chapters replace that file. The scientific question determines where a method belongs, including methods we have yet to implement.

The following revisions give starting points for comparing the book with the author's software. The first two contain the main examples of the first edition. For the other projects the links identify material to investigate. They do not imply chapter coverage.

| Source and starting revision | What to examine next |
| --- | --- |
| [Curupixá](https://github.com/leomrtns/curupixa/tree/db1f98e53e8ab3397f483c4f7fecaf92eb5fc9fd) | Compare the public interfaces, method descriptions and measurements in `benchmarks/`. Check which assumptions change when a method is applied to a new state space or distance. |
| [Curupixá applications](https://github.com/leomrtns/curupixa-apps/tree/b2ff49b367e867a34ed3e04bc82a05bb6c6dc543/apps/discrete-branches) | Extend [tree search](chapters/tree-search.md) with topology recovery at a fixed time budget. Record the starting tree, simulated truth where available and cost of rescoring. |
| [Obuina](https://github.com/leomrtns/obuina/tree/5c671aa35950836d9c5eb7f1a9d66bba240f17ff) | Compare [ancestral reconstruction](chapters/likelihood.md) and [comparative methods](chapters/traits.md) for ordered and continuous traits. Separate the association score from the null distribution used to assess it. |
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
