"""The three figures, from the tables the earlier stages wrote."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from itertools import combinations
from scipy.stats import linregress, pearsonr

from utils import RESULTS, WORK, ensure_dirs, load_config

FIGDIR = RESULTS / "figures"
COLORS = {"HOXB6": "#1B6CA8", "HOXC9": "#0F8A6A", "HOXD4": "#C2410C"}


def style():
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out", "pdf.fonttype": 42,
    })


def letter(ax, ch, dx=-0.17, dy=1.04):
    ax.text(dx, dy, ch, transform=ax.transAxes, fontweight="bold", fontsize=10,
            va="bottom", ha="left")


def fig_qc(meta, qc, dose):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.9, 2.9), layout="constrained")
    short = qc.frag_length_mean < qc.frag_length_mean.mean()
    for marker, sel, lbl in [("o", meta.is_rescue_line == 0, "baseline"),
                             ("^", meta.is_rescue_line == 1, "rescue")]:
        for col, grp, nm in [("#C2410C", short, "short insert"), ("#1B6CA8", ~short, "long insert")]:
            idx = meta.index[sel & grp.reindex(meta.index).fillna(False)]
            if len(idx):
                ax1.scatter(qc.loc[idx, "frag_length_mean"], qc.loc[idx, "pct_mapped"],
                            marker=marker, s=26, facecolor=col, edgecolor="white",
                            lw=0.4, label=f"{lbl}, {nm}")
    ax1.set_xlabel("Mean fragment length (bp)"); ax1.set_ylabel("Reads mapped (%)")
    ax1.set_title("Two library batches"); ax1.margins(0.12)
    ax1.legend(fontsize=7, frameon=False, loc="lower right"); letter(ax1, "a")

    x = {g: i for i, g in enumerate(sorted(dose.transgene.unique()))}
    rng = np.random.default_rng(0)
    for treat, col in [("H2O", "#9AA0A6"), ("DOX", "#1B6CA8")]:
        sel = dose.index[dose.treatment == treat]
        xs = np.array([x[dose.loc[s, "transgene"]] for s in sel]) + (0.18 if treat == "DOX" else -0.18)
        ax2.scatter(xs + rng.uniform(-0.05, 0.05, len(xs)),
                    dose.loc[sel, "residual_tpm"].clip(lower=0.02), s=22,
                    facecolor=col, edgecolor="white", lw=0.4, label=treat, zorder=3)
    for s in dose.index[dose.flag_no_residual_transgene]:
        ax2.scatter([x[dose.loc[s, "transgene"]] + 0.18], [max(dose.loc[s, "residual_tpm"], 0.02)],
                    s=70, facecolor="none", edgecolor="#C2410C", lw=1.1, zorder=4)
    ax2.set_yscale("log"); ax2.set_xticks(list(x.values())); ax2.set_xticklabels(list(x))
    ax2.set_xlabel("Rescue line"); ax2.set_ylabel("Residual transgene (TPM at harvest)")
    ax2.set_title("Induction decays unevenly"); ax2.margins(x=0.18)
    ax2.legend(fontsize=7, frameon=False, loc="upper left"); letter(ax2, "b", dx=-0.19)
    fig.savefig(FIGDIR / "qc_batch_and_induction.png"); plt.close(fig)


def fig_concordance(res, names, alpha, fold):
    common = sorted(set.intersection(*(set(r.index) for r in res.values())))
    lfc = pd.DataFrame({n: res[n].loc[common, "log2FoldChange"] for n in names})
    padj = pd.DataFrame({n: res[n].loc[common, "padj"] for n in names})
    sig = {n: set(lfc.index[(padj[n] < alpha) & (lfc[n].abs() > fold)]) for n in names}
    u = sorted(set.union(*sig.values()))
    pairs = list(combinations(names, 2))
    fig, axes = plt.subplots(1, len(pairs), figsize=(6.9, 2.8), layout="constrained")
    for ax, (a, b), ch in zip(np.atleast_1d(axes), pairs, "abc"):
        both = np.array([(g in sig[a]) and (g in sig[b]) for g in u])
        x, y = lfc.loc[u, a], lfc.loc[u, b]
        ax.axhline(0, lw=0.6, color="#BBBBBB"); ax.axvline(0, lw=0.6, color="#BBBBBB")
        ax.scatter(x[~both], y[~both], s=5, c="#C9C9C9", lw=0, alpha=0.6)
        ax.scatter(x[both], y[both], s=7, c="#1B6CA8", lw=0, alpha=0.85)
        ax.set_xlabel(f"{a} rescue (log$_2$ FC)"); ax.set_ylabel(f"{b} rescue (log$_2$ FC)")
        ax.set_title(f"      r = {pearsonr(x, y)[0]:.2f}"); ax.margins(0.10); letter(ax, ch, dx=-0.16)
    fig.savefig(FIGDIR / "rescue_concordance.png"); plt.close(fig)


def fig_restoration(res, bl, rest, names, alpha, fold):
    loss = bl.index[(bl.padj < alpha) & (bl.log2FoldChange.abs() > fold)]
    fig, ax = plt.subplots(figsize=(3.6, 3.0), layout="constrained")
    edges = np.quantile(-bl.loc[loss, "log2FoldChange"], np.linspace(0, 1, 9))
    ax.plot([-2.1, 2.6], [-2.1, 2.6], ls="--", lw=0.7, color="#BBBBBB")
    ax.annotate("complete reversal", xy=(2.35, 2.05), fontsize=7, color="#8A8A8A", ha="right")
    for name in sorted(names, key=lambda n: -rest.loc[n, "slope"]):
        g = [x for x in loss if x in res[name].index
             and np.isfinite(res[name].loc[x, "log2FoldChange"])]
        xv = -bl.loc[g, "log2FoldChange"].values
        yv = res[name].loc[g, "log2FoldChange"].values
        idx = np.digitize(xv, edges[1:-1])
        bx = [xv[idx == i].mean() for i in range(8)]
        by = [yv[idx == i].mean() for i in range(8)]
        be = [yv[idx == i].std() / np.sqrt(max((idx == i).sum(), 1)) for i in range(8)]
        ax.errorbar(bx, by, yerr=be, marker="o", ms=3.5, lw=1.2, capsize=1.6,
                    color=COLORS.get(name, "#555555"),
                    label=f"{name}  slope {rest.loc[name, 'slope']:.2f}")
    ax.axhline(0, lw=0.6, color="#DDDDDD"); ax.axvline(0, lw=0.6, color="#DDDDDD")
    ax.set_xlim(-3.3, 3.3); ax.set_ylim(-2.1, 2.6)
    ax.set_xlabel("Reversal of HOX loss needed (log$_2$)")
    ax.set_ylabel("Change on re-expression (log$_2$)")
    ax.set_title("Partial restoration, three potencies")
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    fig.savefig(FIGDIR / "restoration.png"); plt.close(fig)


def main() -> None:
    ensure_dirs(); FIGDIR.mkdir(parents=True, exist_ok=True); style()
    cfg = load_config(); d = cfg["design"]
    names = [c["name"] for c in d["contrasts"]]
    meta = pd.read_csv(WORK / "sample_sheet_qc.csv", index_col=0)
    qc = pd.read_csv(RESULTS / "salmon_qc.csv", index_col=0)
    dose = pd.read_csv(RESULTS / "transgene_dose.csv", index_col=0)
    res = {n: pd.read_csv(RESULTS / f"de_{n}.csv", index_col=0) for n in names}

    fig_qc(meta, qc, dose); print(f"wrote {FIGDIR/'qc_batch_and_induction.png'}")
    fig_concordance(res, names, d["alpha"], d["lfc_threshold"])
    print(f"wrote {FIGDIR/'rescue_concordance.png'}")
    bl_path, rest_path = RESULTS / "de_baseline_HOXKO_vs_WT.csv", RESULTS / "restoration_coefficients.csv"
    if bl_path.exists() and rest_path.exists():
        bl = pd.read_csv(bl_path, index_col=0)
        rest = pd.read_csv(rest_path).set_index("rescue")
        fig_restoration(res, bl, rest, names, d["alpha"], d["lfc_threshold"])
        print(f"wrote {FIGDIR/'restoration.png'}")
    else:
        print("skipping the restoration figure: run 06_restoration.py first")


if __name__ == "__main__":
    main()
