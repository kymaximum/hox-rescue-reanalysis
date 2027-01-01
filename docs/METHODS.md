# HOXKO somitoid rescue — reanalysis of GSE288371

A reproducible reanalysis of the single-HOX rescue arm of Zhu *et al.*, "Defective
human somitogenesis in the absence of HOX genes" (*Nature*, 2026). It starts from
the authors' deposited Salmon quantifications and ends at a statement about
whether three different HOX genes produce the same transcriptional response.

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
make          # fetch -> annotate -> counts -> qc -> de -> concordance
make test     # unit tests for the count construction
```

| Stage | Script | Output |
|---|---|---|
| fetch | `src/00_fetch_geo.py` | `data/GSE288371_RAW.tar`, `work/salmon/`, `work/sample_sheet.csv` |
| annotate | `src/01_build_tx2gene.py` | `work/tx2gene.tsv` |
| counts | `src/02_tximport.py` | `work/counts_{numreads,scaledtpm,lengthscaledtpm}.csv` |
| qc | `src/03_qc.py` | `results/salmon_qc.csv`, `results/transgene_dose.csv` |
| de | `src/04_differential.py` | `results/de_HOX*.csv`, `results/de_summary.csv` |
| concordance | `src/05_concordance.py` | `results/concordance_pairs.csv`, `results/shared_core.csv` |

In this deposit 44.9% of `NumReads` values are non-integer. Ysual shortcut is to round them and hand them to DESeq2, which
ignores the fact that a transcript's **effective length** — and therefore the count a given molar concentration yields — depends on the library's fragment-length distribution. `src/02_tximport.py` implements tximport's three `countsFromAbundance` constructions in Python and defaults to `lengthScaledTPM`, following Soneson, Love & Robinson (2015), *F1000Research* 4:1521.

Dposit contains **two library batches**. Five of the eight 120 h baseline samples have a mean fragment length near 258 bp and map at
70.7–74.4%; the other three, and all eighteen 144 h rescue samples, sit near 365–415 bp and map at 82.2–86.9%. Effective lengths not comparable.

Switching from rounded `NumReads` to `lengthScaledTPM`:

| Contrast | significant (NumReads) | significant (lengthScaledTPM) | shared | Jaccard | log2FC *r* |
|---|---|---|---|---|---|
| HOXD4 | 380 | 337 | 279 | 0.641 | 0.922 |
| HOXB6 | 1204 | 1115 | 968 | 0.718 | 0.957 |
| HOXC9 | 236 | 210 | 174 | 0.644 | 0.928 |

So roughly a third of each significant gene list changes identity, while effect
sizes correlate at 0.92–0.96 and **every marker conclusion is unchanged**. The
correction is not cosmetic at the gene-list level and not decisive at the
conclusion level. Report which construction was used.

Only within-line `DOX` vs `H2O` contrasts are run. Rescue somitoids were
harvested at 144 h and the WT/HOXKO baselines at 120 h, in a different library
batch, so any baseline-vs-rescue contrast confounds genotype, timepoint and
batch simultaneously. That contrast is absent from `config.yaml` by design.

**1. A doxycycline sample with no detectable transgene.** `GSM8766480` (HOXD4,
DOX) carries 0.07 TPM of *HOXD4*, indistinguishable from its own water controls
(0.00–0.28). *Cause: decay, not failed induction.* Its global profile correlates
most strongly with `GSM8766479`, the other induced replicate (Spearman 0.990),
and it clusters on the induced side. Doxycycline was given from 24–48 h and the
somitoids were harvested at 144 h, 96 h later. **Resolution: flag, do not drop.**
Residual expression at harvest is not a usable proxy for whether induction
occurred. Removing it changes HOXD4 from 367 to 279 significant genes and moves
its correlation with HOXB6 only from 0.426 to 0.460.

**2. The highest-expressing sample has the lowest somite marker.** `GSM8766491`
(HOXC9, DOX) carries 122 TPM of *HOXC9* against 8.1 and 8.3 in its siblings, and
the lowest *PAX3* of the line. *Cause: dose-dependent biology, not a technical
defect.* Its mapping rate (86.7%), library size (33.7 M) and fragment length
(377 bp) are unremarkable. *SOX2* tracks the transgene across the line — 17–22
in water, 481 / 2586 / 607 under doxycycline — so the sample with the most
*HOXC9* has the most *SOX2* and the least *PAX3*. **Resolution: report as a
finding.** High HOXC9 appears to push cells toward a SOX2-positive state at the
expense of somite identity, which is an overexpression effect worth stating
rather than a sample to discard.

**3. *RDH10* is never rescued.** Flat in all three lines (+0.60, −0.01, −0.13;
none significant) even though the source paper reports it downregulated in HOXKO
alongside *ALDH1A2*. *Cause: real.* It is not a low-count artifact — mean 1,229–1,893
estimated counts per group, 17–27 TPM, comparable to *ALDH1A2*'s 1,851–7,326.
**Resolution: report as a negative result.** If HOX re-expression restores
retinoid synthesis here, it does so through *ALDH1A2*, not *RDH10*.

**4. Retinoid binding splits by gene.** *CRABP1* and *CRABP2* rise sharply in the
HOXB6 and HOXC9 rescues (+3.63 and +2.86; +5.93 and +2.22) and not at all in
HOXD4 (+0.48 and +0.24, neither significant). This is a gene-specific difference
inside the very pathway the source paper treats as the shared HOX function.

Across 15,901 genes tested in all three contrasts, 22 are significant in every
one: *ALDH1A2*, *TUBB3*, *DUSP6*, *DRAXIN*, *EDN3*, *TNMD* and *RPRM* up, and
fifteen matrix and mesenchyme genes down (*DCN*, *COL14A1*, *HAPLN1*, *LAMC3*,
*PDGFRB*, *PRRX2*, *C7* and others). Pairwise log2 fold-change correlation is
0.70 for HOXB6–HOXC9, 0.43 for HOXD4–HOXB6 and 0.26 for HOXD4–HOXC9.
