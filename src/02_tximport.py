"""Transcript -> gene summarisation, equivalent to tximport in R.

Salmon reports *estimated* counts (NumReads), which are not integers and which
carry no correction for differences in effective transcript length between
samples. Rounding them and handing them to DESeq2 is the common shortcut; it is
wrong whenever library fragment length differs between samples, because the
effective length of a transcript -- and therefore the count that a given
molar concentration produces -- changes with it.

Three constructions are produced, matching tximport's `countsFromAbundance`:

  numreads         sum of Salmon NumReads per gene. No length correction.
  scaledTPM        gene TPM rescaled to the original library size.
  lengthScaledTPM  gene TPM multiplied by the across-sample mean gene length,
                   then rescaled to the original library size.  <-- default

`lengthScaledTPM` is the one to use with DESeq2's standard workflow: it puts
the length correction into the counts themselves, so no offset matrix is needed.
Reference: Soneson, Love & Robinson (2015), F1000Research 4:1521.
"""
import numpy as np
import pandas as pd

from utils import WORK, QCFailure, ensure_dirs, load_config


def read_quants(meta: pd.DataFrame) -> tuple[pd.DataFrame, ...]:
    """Return (TPM, NumReads, EffectiveLength) transcript x sample frames."""
    tpm, reads, efflen, index = {}, {}, {}, None
    for gsm, row in meta.iterrows():
        q = pd.read_csv(WORK / row.quant_path, sep="\t")
        q["tx"] = q["Name"].str.split(".").str[0]   # drop Ensembl version suffix
        q = q.set_index("tx")
        if index is None:
            index = q.index
        elif not q.index.equals(index):
            raise QCFailure(f"{gsm}: transcript index differs from the first sample; "
                            "the deposit mixes Salmon indices")
        tpm[gsm], reads[gsm], efflen[gsm] = q["TPM"], q["NumReads"], q["EffectiveLength"]
    return pd.DataFrame(tpm), pd.DataFrame(reads), pd.DataFrame(efflen)


def summarise_to_gene(tpm, reads, efflen, tx2gene, min_rate=0.95):
    mapped = tpm.index.isin(tx2gene.index)
    rate = mapped.mean()
    read_rate = reads[mapped].values.sum() / reads.values.sum()
    print(f"tx2gene {mapped.sum():,}/{len(mapped):,} transcripts map ({rate:.3%}); "
          f"{read_rate:.3%} of estimated reads retained")
    if rate < min_rate:
        raise QCFailure(f"only {rate:.1%} of quantified transcripts map to a gene "
                        f"(threshold {min_rate:.0%}) -- the annotation release probably "
                        "does not match the Salmon index")
    genes = tx2gene.loc[tpm.index[mapped], "ensembl_gene_id"].values
    g_tpm = tpm[mapped].groupby(genes).sum()
    g_cnt = reads[mapped].groupby(genes).sum()
    # abundance-weighted effective length per gene per sample, falling back to the
    # unweighted mean where a gene has zero abundance in that sample
    num = (tpm[mapped] * efflen[mapped]).groupby(genes).sum()
    den = g_tpm.replace(0, np.nan)
    g_len = (num / den).fillna(efflen[mapped].groupby(genes).mean())
    return g_tpm, g_cnt, g_len


def counts_from_abundance(g_tpm, g_cnt, g_len, method):
    """Mirror tximport's countsFromAbundance options."""
    if method == "numreads":
        return g_cnt
    target = g_cnt.sum(axis=0)                      # original library sizes
    if method == "lengthScaledTPM":
        new = g_tpm.mul(g_len.mean(axis=1), axis=0)  # mean length ACROSS samples
    elif method == "scaledTPM":
        new = g_tpm.copy()
    else:
        raise ValueError(f"unknown counts method: {method}")
    return new * (target / new.sum(axis=0))


def main() -> None:
    ensure_dirs()
    cfg = load_config()
    meta = pd.read_csv(WORK / "sample_sheet.csv", index_col=0)
    tx2gene = pd.read_csv(WORK / "tx2gene.tsv", sep="\t", dtype=str)
    tx2gene = tx2gene.drop_duplicates("ensembl_transcript_id").set_index("ensembl_transcript_id")

    tpm, reads, efflen = read_quants(meta)
    print(f"quant   {tpm.shape[0]:,} transcripts x {tpm.shape[1]} samples; "
          f"{(reads % 1 != 0).values.mean():.1%} of NumReads are non-integer (estimated counts)")

    g_tpm, g_cnt, g_len = summarise_to_gene(
        tpm, reads, efflen, tx2gene, cfg["annotation"]["min_tx_mapping_rate"])
    symbols = (tx2gene.drop_duplicates("ensembl_gene_id")
               .set_index("ensembl_gene_id")["external_gene_name"])

    for method in ("numreads", "scaledTPM", "lengthScaledTPM"):
        mat = counts_from_abundance(g_tpm, g_cnt, g_len, method)
        out = mat.copy()
        out.insert(0, "symbol", symbols.reindex(out.index).values)
        out.to_csv(WORK / f"counts_{method.lower()}.csv")
        print(f"counts  {method:16s} {mat.shape[0]:,} genes  "
              f"library sizes {mat.sum().min()/1e6:.1f}-{mat.sum().max()/1e6:.1f} M")

    for frame, name in ((g_tpm, "gene_tpm"), (g_len, "gene_efflen")):
        out = frame.copy()
        out.insert(0, "symbol", symbols.reindex(out.index).values)
        out.to_csv(WORK / f"{name}.csv")
    print(f"default for downstream steps: {cfg['counts']['method']}")


if __name__ == "__main__":
    main()
