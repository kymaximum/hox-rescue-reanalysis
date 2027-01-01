"""Do the rescues converge on one response?

Reports, across the genes tested in every contrast:
  - how many genes each contrast calls significant
  - pairwise overlap, both as Jaccard and as containment (which matters when
    the contrasts differ greatly in power -- Jaccard is bounded by the size
    ratio, so a small, well-contained set still scores low)
  - pairwise correlation of log2 fold change
  - the genes significant in every contrast
"""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from utils import RESULTS, ensure_dirs, load_config


def main() -> None:
    ensure_dirs()
    cfg = load_config()["design"]
    names = [c["name"] for c in cfg["contrasts"]]
    res = {n: pd.read_csv(RESULTS / f"de_{n}.csv", index_col=0) for n in names}

    common = sorted(set.intersection(*(set(r.index) for r in res.values())))
    lfc = pd.DataFrame({n: res[n].loc[common, "log2FoldChange"] for n in names})
    padj = pd.DataFrame({n: res[n].loc[common, "padj"] for n in names})
    sig = {n: set(lfc.index[(padj[n] < cfg["alpha"]) &
                            (lfc[n].abs() > cfg["lfc_threshold"])]) for n in names}
    print(f"genes tested in all contrasts: {len(common):,}")
    for n in names:
        print(f"  {n}: {len(sig[n])} significant")

    rows = []
    for a, b in combinations(names, 2):
        shared = sig[a] & sig[b]
        agree = (np.mean(np.sign(lfc.loc[sorted(shared), a]) ==
                         np.sign(lfc.loc[sorted(shared), b])) if shared else np.nan)
        rows.append(dict(a=a, b=b, shared=len(shared),
                         jaccard=len(shared) / len(sig[a] | sig[b]),
                         containment_a_in_b=len(shared) / max(len(sig[a]), 1),
                         containment_b_in_a=len(shared) / max(len(sig[b]), 1),
                         sign_agreement=agree,
                         pearson_lfc=pearsonr(lfc[a], lfc[b])[0],
                         spearman_lfc=spearmanr(lfc[a], lfc[b])[0]))
    pairs = pd.DataFrame(rows)
    print("\npairwise concordance:")
    print(pairs.round(3).to_string(index=False))
    pairs.to_csv(RESULTS / "concordance_pairs.csv", index=False)

    core = sorted(set.intersection(*sig.values()))
    tab = lfc.loc[core].round(3)
    tab.insert(0, "symbol", res[names[0]].loc[core, "symbol"].values)
    tab = tab.sort_values(names[0])
    tab.to_csv(RESULTS / "shared_core.csv")
    print(f"\nsignificant in all {len(names)} contrasts: {len(core)} genes")
    print(tab.to_string())


if __name__ == "__main__":
    main()
