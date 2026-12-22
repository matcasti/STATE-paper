# manuscript/ — sources of the paper

Everything here is edited by people or drawn by `R/figures/`; nothing here is a finished file. `make submission` renders it (into `_build/`, a scratch folder that git ignores) and copy the finished files to `../submission/`. The first chunk of `index.qmd` makes R evaluate from the repository root, so `R/` and `results/` resolve.

```
manuscript/
├── index.qmd              the manuscript (main text and Appendix A)
├── _supplementary-body.qmd  Appendices B–D: Supplementary material for the journal, inside the PDF for the preprint
├── supplementary.qmd      wraps _supplementary-body.qmd as Supplementary_material.docx
├── _quarto.yml            authors, bibliography, Word and PDF formats
├── _quarto-biorxiv.yml    extra settings for the preprint version (--profile biorxiv)
├── references.bib         bibliography
├── Highlights.md          highlights for the journal (3–5 bullets, ≤85 characters each, by hand)
├── Impact_statement.md    impact statement (not part of the CBM submission)
├── Cover_letter.md        cover letter to the editor (by hand; `make submission` turns it into Word)
├── templates/             ref.docx (Word styles), typst-show.typ (PDF title block), apa.csl (APA 7 citations)
└── figures/
    ├── png/               images embedded in the text (drawn by R/figures/)
    └── print/             vector figures for upload: Figure_1.pdf … Figure_6.pdf, Graphical_abstract.pdf (drawn by R/figures/)
```

## Two versions from one source

Text that differs is wrapped in `::: {.content-visible when-profile="biorxiv"}` (bioRxiv) or `unless-profile="biorxiv"` (journal) blocks.

| Version | Abstract and introduction |
|---|---|
| Journal (*Computers in Biology and Medicine*) | Computational abstract (identifiability, exact results, simulation, open R code); introduction and discussion frame STATE around HRV interpretation and reactivity–recovery |
| bioRxiv | Leads with the original results; states that no empirical data were used |

Appendices B–D are written once, in `_supplementary-body.qmd`. The journal version leaves them out of `index.qmd` and gets them as a separate file; the preprint includes them where the appendices are. They cite the main text through `xref("fig-main")` (`R/lib/crossref-lib.R`), which numbers each label as Quarto does in `index.qmd`, because a separate Word file cannot resolve `@fig-` references.

The project is a plain Quarto project, not `type: manuscript`: Quarto 1.7 fails to render Word output for a manuscript project that contains `content-visible` blocks.

## How the numbers get into the text

`index.qmd` contains no hand-typed result. Every number is an inline expression such as `` `r N$retB` `` (or a chunk, for Table 2), evaluated against `results/` through `R/lib/state-numbers.R`. To change a number, change the analysis and re-run `make results`; never edit the text.

- `make check` (`R/check-manuscript.R`) verifies that each `@sec-`, `@fig-`, `@tbl-`, `@eq-` reference has a label, each `N$key` exists, no result-like number was typed by hand, and the qualitative statements of the text still hold (the ledger is `claims()` in `R/lib/state-numbers.R`).
- Quarto's visual editor drops `{#tbl-…}` labels from table captions and can move equations. Edit tables in source mode; Table 2 is a chunk (`#| label: tbl-ensemble`) so that its label survives.
- A new quantity in the text needs two edits: add it to `V` and `N` in `R/lib/state-numbers.R`, and use `` `r N$key` `` in `index.qmd`.
