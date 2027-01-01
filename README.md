# HOX Rescue Reanalysis

I’ve been a HOX gene enthusiast ever since I sat in on a particularly interesting set of lectures about fruit flies during my freshman year, and I’ve been thinking about what might happen after deletion and subsequent rescue. Recently, I stumbled across a 2026 *Nature* paper on human somite development that got me wondering: when you delete **all** of a cell’s HOX genes and then put a single one back, does it matter *which* one you put back?

I started from the authors’ publicly deposited sequencing data and worked forward. Everything here runs from public files, so there’s no lab access needed! I’ve tried my best to put together a small, reproducible pipeline that re-examines that question, with some help from Claude Code in developing the algorithms.

## HOX redundancy and somite rescue

HOX genes are the body-plan genes. They tell a cell roughly where it sits along the head-to-tail axis — whether to build a neck bone, a rib, or a tailbone. Humans have 39 of them, packed into four clusters. They’re famously redundant: knock one out and the others usually cover for it, which has made them very hard to study. Before this study, nobody had removed all four clusters from a vertebrate cell.

[Zhu et al. (2026)](https://doi.org/10.1038/s41586-026-11564-7) did exactly that in human stem cells, then grew them into **somitoids** — little organoid balls that mimic the process by which embryonic tissue pinches off into the repeating blocks that later give rise to vertebrae and muscle. The cells without HOX genes still ran the internal timer that paces this process, but they never actually formed the blocks. And remarkably, switching on **any single HOX gene they tested** was enough to rescue somite formation.

I asked the first author whether the rescue depended on which HOX gene you used. The answer was that all the genes they tested worked, though the rescued somites varied in number and size. The authors read this as evidence of a *shared* function across HOX genes. But only seven of the 39 were testable, and the rescue was scored by looking at the organoids under a microscope.

So, **do the different HOX genes really do the same thing, or do they all just do enough to pass a visual test?** The sequencing data let me ask that question in a way the microscope can’t.

## RNA-seq data and methods

The authors deposited RNA-seq data for three of the rescue lines — HOXD4, HOXB6, and HOXC9 — each with and without the drug that switches the gene on. I rebuilt the gene counts from scratch, ran the comparisons, and then asked whether the three rescues moved the same genes in the same direction.

One thing I had to account for was that the deposited files contain *estimated* counts, which need a correction for effective gene length before you can compare samples fairly. It turns out that the experiment contains two batches of sequencing libraries with quite different properties, and the correction behaves differently in each. Redoing the correction changes which individual genes make the cut — about a third of each list — without changing the overall conclusions. Details are in [docs/METHODS.md](docs/METHODS.md).

## Rescue concordance and magnitude

**The three HOX genes appear to run the same programme at different strengths.** Of the genes that HOXB6 moves, HOXD4 moves 77% in the same direction, and HOXC9 moves 90% in the same direction. The HOXD4 response is about a quarter as strong as the HOXB6 response, and the HOXC9 response is about half as strong.

The nice part is the control that was hiding in the dataset. Every rescue comparison is “drug on” versus “drug off,” which means anything the drug does by itself can look like part of the rescue — and that drug is known to shift transcriptomes on its own. There’s no drug-only control in the deposit. But the plain knockout-versus-normal comparison has one useful property: **none of the samples in it ever got the drug.** A drug effect can’t show up there. And if adding HOX back reverses an effect of losing it, the same genes should move in opposite directions in the two comparisons.

Of the 21 genes that all three rescues agree on, **20 flip direction exactly as predicted**. The two sets of measurements correlate at −0.89. And within the HOXC9 line, the three drug-treated samples got the *same* drug treatment but ended up with very different levels of HOXC9 expression. The size of the response tracked those expression levels.

Measured against that drug-free reference, each gene restores part of the lost programme: **HOXB6 about 0.50, HOXC9 about 0.25, and HOXD4 about 0.17**, where a coefficient of 1.0 would mean completely undoing the knockout effect. All three rescues were partial, and all pointed in the same direction.

## Limitations

1. There were only three replicates per condition.
2. The strength ranking lines up perfectly with how much transgene expression each line still showed at harvest, so I **can’t** separate “HOXB6 is a more potent protein” from “the HOXB6 line was simply induced better.” A dose series for each gene would help settle that.
3. The two comparisons come from different harvest times (120 h and 144 h), so a restoration coefficient of 0.50 doesn’t literally mean “half the programme.”
4. One gene, *OTX2*, responds to added HOX but shows no detectable response to losing it. I suspect that’s a side effect of overexpression.

## Repository structure and usage

```text
src/00_fetch_geo.py      downloads the deposited data and builds a sample sheet
src/01_build_tx2gene.py  fetches the gene annotation, pinned to one release
src/02_tximport.py       the length correction, three ways, with the reasoning
src/03_qc.py             quality checks: mapping rate, library batches, induction
src/04_differential.py   the within-line comparisons
src/05_concordance.py    do the three rescues agree?
src/06_restoration.py    the drug-free control test and the restoration fit
src/07_figures.py        the three figures
tests/                   unit tests for the count construction
config/config.yaml       every threshold in one place
results_example/         small output tables so you can see what the results look like
docs/METHODS.md          the technical version, including all four anomalies
```

Run the pipeline with `make` (the stages are cached, so rerunning is cheap) and the tests with `make test`.

## Data anomalies

Four odd things turned up, and I chased down all four. One drug-treated sample had no detectable transgene expression at harvest (it *was* induced, but expression decayed before harvest, so it stays in). Another sample had a huge HOX level but the *lowest* somite marker level (consistent with an overexpression effect, so it stays in and gets reported). I also looked into a gene the original paper expected to recover that didn’t, and the two library batches. [docs/METHODS.md](docs/METHODS.md) has the evidence for each.

## Pipeline reuse and next steps

Most of this isn’t HOX-specific, so I think you could point the pipeline at a different GEO series with Salmon or kallisto output by editing `config/config.yaml`, the title-parsing rule in `00_fetch_geo.py`, and the contrast list. The drug-free reference trick in `06_restoration.py` should generalise to other inducible rescue experiments that also include a drug-free loss-of-function comparison.

To be continued — the obvious next step is a dose series. I’d like to see whether the same approach can tease apart the effects of gene identity and expression level in other gene families. This is still quite new to me, but it was fun to work on.

## Acknowledgment

Thank you to Kongju Zhu for answering the question that got me started on this.

## Source study and dataset

Zhu K, Rodríguez-delaRosa A, Tang W, Kong S, Miao Y, Diaz-Cuadros M, Pourquié O. *Defective human somitogenesis in the absence of HOX genes.* Nature (2026). [doi:10.1038/s41586-026-11564-7](https://doi.org/10.1038/s41586-026-11564-7)

Data: GEO [GSE288371](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288371).

This repository is my independent reanalysis. It is not affiliated with or endorsed by the original authors.
