"""The control experiment hiding inside the dataset.

Every rescue contrast compares doxycycline against water, so any gene that
doxycycline moves on its own looks like part of the rescue. That confound is
real: doxycycline reshapes transcriptomes by itself, and a doxycycline-response
signature has been reported across many inducible-transgene datasets.

This deposit has no doxycycline-only control. But it does contain something
almost as good: the wild-type versus HOXKO comparison, in which *no sample ever
saw doxycycline*. A drug signature cannot appear there. A real HOX programme
must -- and must appear with the opposite sign, because losing HOX and adding
HOX back should push genes in opposite directions.

So this stage:
  1. Defines the "HOX-loss programme" from that doxycycline-free contrast.
  2. Asks whether the genes shared by all rescues reverse sign against it.
  3. Fits a restoration coefficient per rescue gene: the slope of the rescue
     response on the reversal that complete restoration would require. 1.0 would
     mean the rescue exactly undoes the loss; 0 means it does nothing.

Caveat carried into the output: the baseline is harvested at 120 h and the
rescues at 144 h, so the slope mixes potency with that time difference. It is a
coefficient, not literally "fraction of the programme restored".
"""
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import binomtest, linregress, pearsonr

from utils import RESULTS, WORK, ensure_dirs, load_config


def baseline_contrast(counts, meta, cfg):
    """WT vs HOXKO at 120 h, with the library batch in the model."""
    base = meta[meta.is_rescue_line == 0].copy()
    base["genotype"] = pd.Categorical(base.genotype, ["WT", "HOXKO"])
    design = "~genotype"
    if "frag_batch" in base and base.frag_batch.nunique() > 1:
        design = "~frag_batch + genotype"
        print("baseline design includes the fragment-length batch:")
        print(pd.crosstab(base.genotype, base.frag_batch).to_string())
    c = counts[base.index].T.round().astype(int)
    c = c.loc[:, (c >= cfg["min_count"]).sum(axis=0) >= cfg["min_samples"]]
    cols = [x for x in ["frag_batch", "genotype"] if x in base]
    dds = DeseqDataSet(counts=c, metadata=base[cols], design=design,
                       refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["genotype", "HOXKO", "WT"], quiet=True)
    st.summary()
    return st.results_df.copy()


def main() -> None:
    ensure_dirs()
    cfg = load_config()
    d = cfg["design"]
    meta = pd.read_csv(WORK / "sample_sheet_qc.csv", index_col=0)
    counts = pd.read_csv(WORK / f"counts_{cfg['counts']['method'].lower()}.csv", index_col=0)
    symbols = counts.pop("symbol")

    bl = baseline_contrast(counts, meta, d)
    bl["symbol"] = symbols.reindex(bl.index).values
    bl.to_csv(RESULTS / "de_baseline_HOXKO_vs_WT.csv")
    loss = bl.index[(bl.padj < d["alpha"]) & (bl.log2FoldChange.abs() > d["lfc_threshold"])]
    print(f"\nHOX-loss programme: {len(loss)} genes of {len(bl):,} tested "
          "(no doxycycline in this comparison)")

    names = [c["name"] for c in d["contrasts"]]
    res = {n: pd.read_csv(RESULTS / f"de_{n}.csv", index_col=0) for n in names}
    sig = {n: set(r.index[(r.padj < d["alpha"]) &
                          (r.log2FoldChange.abs() > d["lfc_threshold"])]) for n, r in res.items()}

    # 2. does the shared core reverse against the doxycycline-free reference?
    core = [g for g in sorted(set.intersection(*sig.values())) if g in bl.index]
    tab = pd.DataFrame({
        "symbol": symbols.reindex(core).values,
        "rescue_mean_LFC": np.mean([res[n].loc[core, "log2FoldChange"] for n in names], axis=0),
        "baseline_KOvsWT_LFC": bl.loc[core, "log2FoldChange"],
        "baseline_padj": bl.loc[core, "padj"]}, index=core)
    tab["reverses"] = np.sign(tab.rescue_mean_LFC) != np.sign(tab.baseline_KOvsWT_LFC)
    tab.to_csv(RESULTS / "core_vs_baseline.csv")
    k, n = int(tab.reverses.sum()), len(tab)
    bg = [g for g in bl.index[bl.baseMean > 50] if g in res[names[0]].index]
    allr = pd.DataFrame({x: res[x]["log2FoldChange"] for x in names}).mean(axis=1)
    flip_bg = float((np.sign(allr[bg]) != np.sign(bl.loc[bg, "log2FoldChange"])).mean())
    print(f"\nshared core reverses sign in {k}/{n} genes "
          f"(binomial p = {binomtest(k, n, 0.5, alternative='greater').pvalue:.3g}; "
          f"background rate {flip_bg:.3f})")
    print(f"  correlation of rescue against loss across the core: "
          f"r = {pearsonr(tab.rescue_mean_LFC, tab.baseline_KOvsWT_LFC)[0]:.3f}")

    # 3. restoration coefficient per rescue gene
    rows = []
    for name in names:
        g = [x for x in loss if x in res[name].index
             and np.isfinite(res[name].loc[x, "log2FoldChange"])]
        needed = -bl.loc[g, "log2FoldChange"]      # what full restoration requires
        got = res[name].loc[g, "log2FoldChange"]   # what the rescue delivers
        lr = linregress(needed, got)
        restoring = np.sign(got) == np.sign(needed)
        rows.append(dict(rescue=name, n_genes=len(g), slope=lr.slope, slope_se=lr.stderr,
                         pearson_r=pearsonr(needed, got)[0],
                         frac_restoring=float(restoring.mean()),
                         p_sign=binomtest(int(restoring.sum()), len(g), 0.5,
                                          alternative="greater").pvalue))
    rest = pd.DataFrame(rows)
    rest.to_csv(RESULTS / "restoration_coefficients.csv", index=False)
    print("\nrestoration of the HOX-loss programme (slope 1.0 = complete reversal):")
    print(rest.round(4).to_string(index=False))

    # 4. direction agreement on a fixed reference set -- robust to unequal power
    ref = max(names, key=lambda n: len(sig[n]))
    print(f"\ndirection agreement on the {len(sig[ref])} genes {ref} moves:")
    for name in names:
        if name == ref:
            continue
        g = [x for x in sig[ref] if x in res[name].index
             and np.isfinite(res[name].loc[x, "log2FoldChange"])]
        same = np.sign(res[name].loc[g, "log2FoldChange"]) == np.sign(res[ref].loc[g, "log2FoldChange"])
        lr = linregress(res[ref].loc[g, "log2FoldChange"], res[name].loc[g, "log2FoldChange"])
        print(f"  {name}: same direction {int(same.sum())}/{len(g)} ({same.mean():.3f}), "
              f"slope on {ref} = {lr.slope:.3f} +/- {lr.stderr:.3f}")


if __name__ == "__main__":
    main()
