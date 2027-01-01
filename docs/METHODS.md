# HOXKO somitoid rescue — reanalysis of GSE288371

A reproducible reanalysis of the single-HOX rescue arm of Zhu *et al.*, "Defective
human somitogenesis in the absence of HOX genes" (*Nature*, 2026). It starts from
the authors' deposited Salmon quantifications and ends at a statement about
whether three different HOX genes produce the same transcriptional response.

Everything runs from public data. No access to the authors' material is needed.

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
make          # fetch -> annotate -> counts -> qc -> de -> concordance
make test     # unit tests for the count construction
```

Stages are independent and cached; rerunning a stage is cheap.

| Stage | Script | Output |
|---|---|---|
| fetch | `src/00_fetch_geo.py` | `data/GSE288371_RAW.tar`, `work/salmon/`, `work/sample_sheet.csv` |
| annotate | `src/01_build_tx2gene.py` | `work/tx2gene.tsv` |
| counts | `src/02_tximport.py` | `work/counts_{numreads,scaledtpm,lengthscaledtpm}.csv` |
| qc | `src/03_qc.py` | `results/salmon_qc.csv`, `results/transgene_dose.csv` |
| de | `src/04_differential.py` | `results/de_HOX*.csv`, `results/de_summary.csv` |
| concordance | `src/05_concordance.py` | `results/concordance_pairs.csv`, `results/shared_core.csv` |

## Why this exists

Salmon reports *estimated* counts. In this deposit 44.9% of `NumReads` values are
non-integer. The usual shortcut is to round them and hand them to DESeq2, which
ignores the fact that a transcript's **effective length** — and therefore the count
a given molar concentration yields — depends on the library's fragment-length
distribution. `src/02_tximport.py` implements tximport's three
`countsFromAbundance` constructions in Python and defaults to `lengthScaledTPM`,
following Soneson, Love & Robinson (2015), *F1000Research* 4:1521.

It matters here because the deposit contains **two library batches**. Five of the
eight 120 h baseline samples have a mean fragment length near 258 bp and map at
70.7–74.4%; the other three, and all eighteen 144 h rescue samples, sit near
365–415 bp and map at 82.2–86.9%. Effective lengths are not comparable across
that split.

## What changes, and what does not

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

## QC gates

The pipeline stops rather than producing numbers nobody has reason to trust:

1. **Mapping rate** below `qc.min_pct_mapped`.
2. **Annotation mismatch** — fewer than `annotation.min_tx_mapping_rate` of
   quantified transcripts map to a gene. The deposit does not record the Ensembl
   release its Salmon index was built from (the recorded index path is local to
   the authors' cluster), so this is checked, not assumed. Observed: 97.8% of
   transcripts carrying 98.1% of estimated reads.
3. **Fragment-length batches** are detected and reported with a genotype
   cross-tab, so a confound is visible before modelling.
4. **Transgene induction** per sample. Samples are **flagged, never dropped**.

## Design constraint, deliberately enforced

Only within-line `DOX` vs `H2O` contrasts are run. Rescue somitoids were
harvested at 144 h and the WT/HOXKO baselines at 120 h, in a different library
batch, so any baseline-vs-rescue contrast confounds genotype, timepoint and
batch simultaneously. That contrast is absent from `config.yaml` by design.

## Anomalies found, and their causes

Investigated before any adjustment, under
`anthropic-skills:investigating-anomalous-results`.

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

## Headline result

Across 15,901 genes tested in all three contrasts, 22 are significant in every
one: *ALDH1A2*, *TUBB3*, *DUSP6*, *DRAXIN*, *EDN3*, *TNMD* and *RPRM* up, and
fifteen matrix and mesenchyme genes down (*DCN*, *COL14A1*, *HAPLN1*, *LAMC3*,
*PDGFRB*, *PRRX2*, *C7* and others). Pairwise log2 fold-change correlation is
0.70 for HOXB6–HOXC9, 0.43 for HOXD4–HOXB6 and 0.26 for HOXD4–HOXC9.

Read the overlap as containment rather than Jaccard: the contrasts differ
greatly in power, and Jaccard is bounded by the size ratio. 69% of HOXC9's hits
are also HOXB6 hits. That is consistent with one shared programme detected at
three sensitivities, and equally consistent with overlapping but distinct
programmes. **At three replicates per arm these cannot be separated**, and
`05_concordance.py` reports both statistics so the ambiguity stays visible.

## Reusing this on another dataset

Nothing above is specific to HOX. To point it at a different GEO series with
Salmon or kallisto output, edit `config/config.yaml`: the GEO URLs, the
`parse_title` rule in `00_fetch_geo.py`, and the `design.contrasts` list. The QC
gates, the count constructions and the concordance statistics are generic.

## Caveats

- Three replicates per arm. PyDESeq2 warns that with residual degrees of freedom
  below three, dispersion estimates are poorly constrained.
- The Ensembl release used for `tx2gene` is pinned to an archive host but is not
  guaranteed to match the authors' Salmon index; the mapping rate is the check.
- GEO labels the two HOXKO baseline clones generically; which corresponds to the
  paper's clone #20 (the one carrying a 4q22.1 gain) is not recorded in the
  deposit, so the sample sheet does not claim to know.

## Citation

Zhu K, Rodríguez-delaRosa A, Tang W, Kong S, Miao Y, Diaz-Cuadros M, Pourquié O.
Defective human somitogenesis in the absence of HOX genes. *Nature* (2026).
doi:10.1038/s41586-026-11564-7. Data: GEO GSE288369, GSE288370, GSE288371.

## The drug-free reference test (stage 06)

Every rescue contrast is doxycycline against water, so anything doxycycline does
on its own is indistinguishable from rescue. That is not hypothetical:
doxycycline reshapes transcriptomes by itself, and a doxycycline-response
signature has been reported across many public inducible-transgene datasets. The
deposit contains no doxycycline-only transcriptome — the authors' `TRE3G-EGFP`
control line was scored morphologically and never sequenced.

The wild-type versus HOXKO comparison supplies a substitute. No sample in it ever
received doxycycline, so a drug signature cannot appear there, while a genuine
HOX programme must — and must appear with the opposite sign.

Run at 120 h with the fragment-length batch in the model, that contrast gives 677
genes. Of the 21 shared-core genes testable against it, **20 reverse sign**
(binomial p = 1.05 × 10⁻⁵; correlation of the two vectors r = −0.887,
p = 8.5 × 10⁻⁸; background flip rate 0.567 across 13,326 expressed genes). The
single exception, *OTX2*, falls 1.74 on rescue while being unchanged by HOX loss
(−0.09, padj 0.97) — the signature of an overexpression effect rather than a
restoration.

### Restoration coefficients

Regressing each rescue's response on the reversal that complete restoration would
require, across all 677 loss genes:

| Rescue | slope | s.e. | Pearson r | fraction restoring |
|---|---|---|---|---|
| HOXB6 | 0.499 | 0.027 | 0.601 | 0.788 |
| HOXC9 | 0.250 | 0.019 | 0.463 | 0.736 |
| HOXD4 | 0.171 | 0.018 | 0.352 | 0.651 |

All three p < 10⁻¹³ by sign test. A slope of 1.0 would mean the rescue exactly
undoes the knockout; none comes close, and they differ about threefold.

Because the baseline is harvested at 120 h and the rescues at 144 h, the slope
mixes potency with that time difference. It is a coefficient, not literally the
fraction of the programme restored.

### Direction agreement on a fixed reference set

Correlation understates agreement when the contrasts differ in power. Scored
instead on the 1,115 genes HOXB6 moves: HOXD4 agrees in direction on 846/1,104
(76.6%) with a slope on HOXB6 of 0.233 ± 0.012, and HOXC9 on 981/1,094 (89.7%)
with a slope of 0.460 ± 0.012. Same genes, same direction, different magnitude.

### Internal dose series

The three HOXC9 doxycycline samples received identical doxycycline (0.1 µg/mL,
60–72 h) and differ only in residual transgene: 8.1, 8.3 and 122 TPM. Their
shared-core scores are 1.97, 1.97 and 2.54, against −0.15, −0.27 and −0.02 in the
water controls (r = 0.93 with log transgene, p = 0.007, n = 6). Doxycycline is
constant across that comparison; only HOX varies, and the core tracks HOX.

### What this revises

An earlier reading of the low pairwise overlap (Jaccard 0.13 at best) suggested
the three rescues might be running partly distinct programmes. Measured against
the drug-free reference that interpretation does not survive: the low overlap was
magnitude and statistical power, not divergence. For the same reason, the
apparent gene-specific split in the retinoid module — *CRABP1* and *CRABP2*
rising in HOXB6 and HOXC9 but not HOXD4 — is more simply explained as a dose
threshold, since potency and residual transgene rank identically across the three
lines. It should not be presented as gene-specific function without a
matched-dose experiment.
