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

1. The HOXD4-treated sample with low expression at harvest was retained. At harvest, GSM8766480 had 0.07 TPM of HOXD4, within the range of its water controls (0.00–0.28 TPM). Doxycycline was given from 24 to 48 h, and the somitoids were harvested at 144 h. Expression measured 96 h after treatment ended therefore tells us little about whether induction occurred. The sample clustered with the induced replicates, and its expression profile correlated most strongly with that of another induced replicate, GSM8766479 (Spearman ρ = 0.990). I flagged the sample and retained it. Excluding it reduced the number of significant genes in the HOXD4 contrast from 367 to 279, but the fold-change correlation with HOXB6 shifted only slightly, from 0.426 to 0.460.

2. The sample with the highest HOXC9 expression also had the highest SOX2 and lowest PAX3. GSM8766491 expressed HOXC9 at 122 TPM, compared with 8.1 and 8.3 TPM in the other two treated replicates. Its mapping rate (86.7%), library size (33.7 million), and fragment length (377 bp) were all typical. Across the line, SOX2 expression rose from 17–22 TPM in the water controls to 481, 2,586, and 607 TPM under doxycycline, peaking in GSM8766491. I retained the sample because its quality metrics gave no reason to exclude it. The marker pattern is consistent with a shift toward a SOX2-positive state and weaker somite identity at high HOXC9 expression.

3. None of the three rescues significantly changed RDH10 expression. The source paper reported that RDH10 and ALDH1A2 were both downregulated in the HOX knockout. Only ALDH1A2 rose significantly across all three rescues. The RDH10 log₂ fold changes were +0.60, −0.01, and −0.13, despite readily detectable expression (17–27 TPM, with group means of 1,229–1,893 estimated counts). Of these two retinoid synthesis genes, only ALDH1A2 showed evidence of transcriptional rescue.

4. Retinoid-binding genes responded differently across rescue lines. CRABP1 and CRABP2 rose sharply with HOXB6 (log₂ fold changes of +3.63 and +2.86, respectively) and HOXC9 (+5.93 and +2.22). Both changes were smaller with HOXD4 (+0.48 and +0.24), and neither was significant. The three lines thus differed in the strength of their response even within the retinoid pathway that the source paper identified as a shared HOX function.

Of the 15,901 genes tested in all three contrasts, 22 changed significantly in the same direction across all three. Seven increased (ALDH1A2, TUBB3, DUSP6, DRAXIN, EDN3, TNMD, and RPRM), and 15 matrix and mesenchyme genes decreased, including DCN, COL14A1, HAPLN1, LAMC3, PDGFRB, PRRX2, and C7. Across the full set of genes, log₂ fold changes correlated most strongly between HOXB6 and HOXC9 (0.70), followed by HOXD4–HOXB6 (0.43) and HOXD4–HOXC9 (0.26).
