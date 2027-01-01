"""QC gates. Stops the pipeline rather than letting a known defect through.

Checks, in order:
  1. Salmon mapping rate per sample.
  2. Fragment-length batches. Effective length depends on the fragment-length
     distribution, so samples from libraries with different insert sizes are not
     directly comparable and the batch must be modelled (or the comparison
     avoided). In GSE288371 this splits the 120 h baseline block in two while
     leaving all 18 rescue samples in one batch.
  3. Transgene induction per sample. In HOXKO every HOX cluster is deleted, so
     any HOX signal is transgene-derived. A DOX sample below the threshold is
     FLAGGED, not dropped: induction was transient and harvest is 72-96 h later,
     so low residual expression is expected and does not mean induction failed.
     03 reports it; 04 reports whether such a sample behaves like its group.
"""
import json
import numpy as np
import pandas as pd

from utils import RESULTS, WORK, QCFailure, ensure_dirs, load_config


def salmon_qc(meta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gsm, row in meta.iterrows():
        d = (WORK / row.quant_path).parent
        m = json.load(open(d / "aux_info" / "meta_info.json"))
        rows.append(dict(gsm=gsm, group=row.group, processed=m["num_processed"],
                         pct_mapped=m["percent_mapped"],
                         frag_length_mean=m.get("frag_length_mean"),
                         library_type=",".join(m["library_types"])))
    return pd.DataFrame(rows).set_index("gsm")


def fragment_batches(qc: pd.DataFrame, gap: float) -> pd.Series:
    """Single-linkage split of mean fragment length at `gap` base pairs."""
    order = qc.frag_length_mean.sort_values()
    batch, current = {}, 0
    prev = None
    for gsm, value in order.items():
        if prev is not None and value - prev > gap:
            current += 1
        batch[gsm] = f"frag{current}"
        prev = value
    return pd.Series(batch).reindex(qc.index)


def main() -> None:
    ensure_dirs()
    cfg = load_config()
    meta = pd.read_csv(WORK / "sample_sheet.csv", index_col=0)
    qc = salmon_qc(meta)

    bad = qc.index[qc.pct_mapped < cfg["qc"]["min_pct_mapped"]]
    if len(bad):
        raise QCFailure(f"mapping rate below {cfg['qc']['min_pct_mapped']}%: {list(bad)}")
    print(f"qc      mapping rate {qc.pct_mapped.min():.1f}-{qc.pct_mapped.max():.1f}%  (pass)")

    qc["frag_batch"] = fragment_batches(qc, cfg["qc"]["fragment_length_batch_gap"])
    meta["frag_batch"] = qc.frag_batch
    n_batch = qc.frag_batch.nunique()
    print(f"qc      {n_batch} fragment-length batch(es):")
    for b, sub in qc.groupby("frag_batch"):
        print(f"          {b}: n={len(sub)}  mean fragment {sub.frag_length_mean.mean():.0f} bp  "
              f"mapped {sub.pct_mapped.mean():.1f}%")
    if n_batch > 1:
        print("        WARNING: effective lengths are not comparable across these batches.")
        print(pd.crosstab(meta.group, meta.frag_batch).to_string())

    # transgene induction
    tpm = pd.read_csv(WORK / "gene_tpm.csv", index_col=0)
    sym = tpm.pop("symbol")
    rows = []
    for gsm, row in meta.iterrows():
        if row.transgene == "none":
            continue
        gid = sym.index[sym == row.transgene]
        value = float(tpm.loc[gid[0], gsm]) if len(gid) else np.nan
        rows.append(dict(gsm=gsm, transgene=row.transgene, treatment=row.treatment,
                         residual_tpm=value))
    dose = pd.DataFrame(rows).set_index("gsm")
    thr = cfg["transgene"]["uninduced_flag_tpm"]
    dose["flag_no_residual_transgene"] = (
        (dose.treatment == "DOX") & (dose.residual_tpm <= thr))
    print(f"\nqc      residual transgene (TPM at harvest), flag threshold {thr}:")
    print(dose.round(3).to_string())
    flagged = dose.index[dose.flag_no_residual_transgene]
    if len(flagged):
        print(f"        FLAGGED (not dropped): {list(flagged)}")

    meta.to_csv(WORK / "sample_sheet_qc.csv")
    qc.to_csv(RESULTS / "salmon_qc.csv")
    dose.to_csv(RESULTS / "transgene_dose.csv")
    print(f"\nwrote   {RESULTS/'salmon_qc.csv'}, {RESULTS/'transgene_dose.csv'}")


if __name__ == "__main__":
    main()
