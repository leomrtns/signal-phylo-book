# Editing Signal and Noise in Phylogenetics

Keep this as the only instruction file. Start with the [handover](README.md#continuing-the-book), the [preface](index.md) and the relevant chapters in [reading order](_quarto.yml). A new contributor should be able to continue from the repository alone. Keep the working questions and source revisions in the README. Update them as questions are resolved. Use the public source repositories for evidence and leave them unchanged during book work.

## Purpose and structure

Write for a reader who knows some statistics or phylogenetics and wants to understand the other field. Organise chapters around scientific questions. Explain worthwhile methods even when none of the software implements them. Give software examples after establishing the scientific argument. API contracts and installation instructions belong in the relevant software manual.

Give each idea one primary home in a shallow hierarchy of parts, chapters and sections. Prefer about four related topics per group where that suits the material. A chapter must make sense when reached directly. Define terms on first use, give a short route to the necessary background and link directly to related derivations. Expand the most relevant chapter before creating another. Keep worked examples and omit exercises.

Start with an observation or a question the reader can calculate something about. Explain the quantities, units, assumptions and estimand. Work through a numerical example or derivation far enough to see why the result follows. Change one assumption and trace the consequence. Where useful, give the algorithm, time and memory costs, numerical limitations and a counterexample. Explain what we lose by using an approximation and how to measure it.

Distinguish the calculation of a score, optimisation over candidates, sampling and a test of significance. Distinguish a statistical model from the procedure used to fit it. State what is integrated out and which observations share it. For trees, specify biological rootedness, the meaning and availability of lengths, and the treatment of multifurcations and missing or duplicated taxa. Define every weight, probability, denominator and comparison population.

## Voice

Use UK English. The author's [example of constant sites](https://github.com/leomrtns/leomrtns.github.io/blob/main/posts/220816-invariant-sites/index.md) illustrates how an apparently simple observation can lead to a statistical question. Use the author's own terms and preserve the reasoning behind an example. Check the arithmetic independently. Never invent personal recollections, experimental results or quotations.

Prefer natural, precise academic prose. Use ‘we’ when we make a choice or carry out a calculation. A passive sentence is often clearer when the actor is immaterial. Avoid attributing human intentions to a model or dataset. Repeat a technical term when that is clearer than a synonym. Explain an unfamiliar idea before shortening its name.

Develop one idea per paragraph. Retain the sentence that explains why the next step follows. Avoid promotional claims, formulaic contrasts, repeated openings, noun stacks and lists used just for rhythm. Split sentences with several independent claims. Shorten by removing redundancy. Preserve the author's voice, derivations, alternatives, figures and qualifications when reorganising material.

## Markdown and references

Use plain `.md`, one paragraph per source line and Quarto's normal heading spacing. Begin each chapter with a single `#` heading on the first line. Use real subheadings. Leave a blank line after each table. Use relative Markdown links to other chapters and figures so the source opens in Obsidian. Let Quarto supply the numbering.

Write short expressions as `$...$`. For display maths put `$$` on separate lines with no blank lines immediately before or after the display. Avoid `\(...\)`, `\[...\]` and decorative boxes. Keep related short equations together when they fit. Check the rendered equations in all editions, particularly wide matrices and alignments.

Cite the primary source beside the claim with `[@key]`. Keep one record per work in [references.bib](references.bib). Verify authors, title, venue, year and DOI against a reliable bibliographic record. Where a DOI is unavailable, give the publication details and a stable identifier or URL when possible. Verify that the paper supports the claim before attributing a result. Mark a new derivation or conjecture as such. Leave an uncertain attribution out and record the question in the handover. Never infer a citation from a plausible title.

Give each figure an informative caption and alternative text. Preserve provenance and permission for reused material. Keep source papers outside the repository. For empirical claims, record the data, comparison, software revision, units and limitations. Link to the archived measurements. Distinguish observed timings from complexity bounds.

## Before handing over

Read the revised argument again for scientific accuracy, then for clarity and continuity. Check the examples, claims about software and references against their sources. Compare moved material with the original. Run `quarto render` and check navigation, links, figures, tables, citations and equations in HTML, PDF and EPUB. Keep generated editions off `main`. Record any remaining uncertainty and the next useful comparison in the README.
