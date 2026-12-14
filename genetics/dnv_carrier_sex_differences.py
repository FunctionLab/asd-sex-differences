"""Sex differences in carriers of rare damaging de novo variants, by group and gene set (Figure 4a).

Each point is the log2 fold enrichment (female vs male) of the fraction of
carriers, with 95% CI, tested with Fisher's exact test and BH-FDR across all
groups and gene sets; black points and stars mark q < 0.05 (*), < 0.01 (**)
and < 0.001 (***).

Writes figures/dnv_carrier_sex_differences.png, .pdf and .csv.
"""

import pickle

import matplotlib.pyplot as plt
import numpy as np

import config
from genetics.carriers import sex_difference_table
from plotting import save_figure, save_table, shade_by_sex, stars

GENE_SETS = ["All genes", "LoF-intolerant genes", "SFARI genes", "ASC genes"]


def plot(stats):
    """One panel per gene set, groups as rows."""
    fig, axes = plt.subplots(1, len(GENE_SETS), figsize=(2.2 * len(GENE_SETS), 0.35 * len(config.GROUPS) + 1.5),
                             sharey=True)
    y_pos = np.arange(len(config.GROUPS))[::-1]
    x_lo, x_hi = stats["ci_lo"].min(), stats["ci_hi"].max()
    x_lo, x_hi = x_lo - 0.1 * (x_hi - x_lo), x_hi + 0.1 * (x_hi - x_lo)
    for i, (ax, gene_set) in enumerate(zip(axes, GENE_SETS)):
        shade_by_sex(ax, x_lo, x_hi)
        for y in y_pos[::2]:
            ax.axhspan(y - 0.5, y + 0.5, color="lightgray", alpha=0.15, zorder=0)
        for y, row in zip(y_pos, stats[stats["gene_set"] == gene_set].itertuples()):
            color = "black" if row.q < 0.05 else "silver"
            ax.errorbar(row.log2fe_female_vs_male, y, xerr=[[row.log2fe_female_vs_male - row.ci_lo],
                                                             [row.ci_hi - row.log2fe_female_vs_male]],
                        fmt="o", color=color, elinewidth=1.3, capsize=0, markersize=6, markeredgewidth=0,
                        zorder=3 if row.q < 0.05 else 2)
            ax.text(row.ci_hi + 0.02 * (x_hi - x_lo), y, stars(row.q), ha="left", va="center", fontsize=9)
        ax.axvline(0, color="black", linewidth=0.8, linestyle=":", zorder=1)
        ax.set_xlim(x_lo, x_hi)
        ax.set_title(gene_set, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        if i > 0:
            ax.spines["left"].set_visible(False)
            ax.tick_params(left=False)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(["All probands" if g == "Probands" else g for g in config.GROUPS], fontsize=9)
    for label, group in zip(axes[0].get_yticklabels(), config.GROUPS):
        label.set_color(config.GROUP_COLORS[group])
    fig.suptitle("% DNV Carriers", fontsize=12)

    x_center = (axes[0].get_position().x0 + axes[-1].get_position().x1) / 2
    bottom = axes[0].get_position().y0
    fig.text(x_center, bottom - 0.1, "log2(Fold Enrichment) of % carriers", ha="center", fontsize=10)
    fig.text(x_center, bottom - 0.14, "|", ha="center", fontsize=9, color="black")
    fig.text(x_center - 0.01, bottom - 0.14, "← higher in males", ha="right", fontsize=9,
             color=config.SEX_COLORS["Male"])
    fig.text(x_center + 0.01, bottom - 0.14, "higher in females →", ha="left", fontsize=9,
             color=config.SEX_COLORS["Female"])
    save_figure(fig, "dnv_carrier_sex_differences")


def main():
    with open(config.DNV_CARRIERS_PATH, "rb") as f:
        stats = sex_difference_table(pickle.load(f), GENE_SETS)
    save_table(stats, "dnv_carrier_sex_differences")
    plot(stats)


if __name__ == "__main__":
    main()
