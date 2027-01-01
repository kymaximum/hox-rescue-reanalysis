"""Within-line differential expression with PyDESeq2.

Only within-line contrasts are run. The deposit harvests rescue somitoids at
144 h and the WT/HOXKO baselines at 120 h, in a different library batch, so a
baseline-vs-rescue contrast would confound genotype, timepoint and batch. That
contrast is deliberately absent rather than reported with a caveat.

For every contrast the script also reports whether each sample's global profile
sides with its own group, which is how a flagged low-residual-transgene sample
is adjudicated: if it clusters with the induced samples, induction happened and
decayed.
"""
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.cluster.hierarchy import dendrogram, linkage

from utils import RESULTS, WORK, ensure_dirs, load_config


def run_contrast(counts, meta, spec, alpha, lfc, min_count, min_samples):
    sub = meta[meta.transgene == spec["subset_transgene"]]
    c = counts[sub.index].T.round().astype(int)
    c = c.loc[:, (c >= min_count).sum(axis=0) >= min_samples]
    dds = DeseqDataSet(counts=c, metadata=sub[[spec["factor"]]],
                       design=f"~{spec['factor']}", refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=[spec["factor"], spec["test"], spec["ref"]], quiet=True)
    st.summary()
    res = st.results_df.copy()
    n = int(((res.padj < alpha) & (res.log2FoldChange.abs() > lfc)).sum())
    return res, c, sub, n


def group_coherence(counts, sub, factor):
    """Does every sample side with its own group in a correlation dendrogram?"""
    logs = np.log2(counts.T + 1)
    order = dendrogram(linkage(logs.T, "average", metric="correlation"),
                       no_plot=True, labels=list(counts.index))["ivl"]
    labels = sub.loc[order, factor].tolist()
    # contiguous blocks == clean separation
    blocks = 1 + sum(a != b for a, b in zip(labels, labels[1:]))
    return order, labels, blocks


def main() -> None:
    ensure_dirs()
    cfg = load_config()
    d = cfg["design"]
    meta = pd.read_csv(WORK / "sample_sheet_qc.csv", index_col=0)
    counts = pd.read_csv(WORK / f"counts_{cfg['counts']['method'].lower()}.csv", index_col=0)
    symbols = counts.pop("symbol")
    print(f"counts  {cfg['counts']['method']}  {counts.shape[0]:,} genes")

    summary = []
    for spec in d["contrasts"]:
        res, c, sub, n = run_contrast(counts, meta, spec, d["alpha"], d["lfc_threshold"],
                                      d["min_count"], d["min_samples"])
        res["symbol"] = symbols.reindex(res.index).values
        res.to_csv(RESULTS / f"de_{spec['name']}.csv")
        order, labels, blocks = group_coherence(c, sub, spec["factor"])
        print(f"\n{spec['name']}: tested {c.shape[1]:,}  significant {n}")
        print("  clustering:", " ".join(f"{s[-3:]}:{l}" for s, l in zip(order, labels)),
              f"-> {blocks} block(s)", "(clean separation)" if blocks == 2 else "(mixed)")
        summary.append(dict(contrast=spec["name"], tested=c.shape[1], significant=n,
                            clusters_cleanly=blocks == 2))
    pd.DataFrame(summary).to_csv(RESULTS / "de_summary.csv", index=False)
    print(f"\nwrote   {RESULTS}/de_*.csv, de_summary.csv")


if __name__ == "__main__":
    main()
