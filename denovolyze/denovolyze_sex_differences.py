"""De novo variant enrichment by sex and subtype (denovolyzeR summary figure).

Panels A-D: observed / expected missense (MIS) and LoF DNVs in each subtype,
males and females side by side, across four gene sets. Panel E: log2
ratio of female to male LoF enrichment (Poisson rate-ratio test) in the same
gene sets, for all probands pooled across subtypes and for each subtype. Stars
are BH-FDR q-values from one correction across every test in the figure:
* q < 0.05, ** q < 0.01, *** q < 0.001. Tests not shown (chrX, missense female
vs male comparisons and the pooled enrichment tests) are in the table without
a q-value; the fdr_family column marks the tests in the figure's correction.

Reads denovolyze/denovolyze.R's output and writes
figures/denovolyze_sex_differences.png, .pdf and .csv.
"""

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec
from statsmodels.stats.multitest import multipletests

import config
from plotting import save_figure, save_table, stars

# gene sets shown; denovolyze.R also tests non-PAR chrX genes, which are not shown
GENE_SETS = {"All Genes": "All", "LoF-Intolerant": "LoF-\nIntolerant", "SFARI": "SFARI", "ASC": "ASC"}
CLASSES = {"mis": ("MIS", "s"), "lof": ("LOF", "^")}
# denovolyze.R's subtype value for all probands pooled, and the heatmap rows
ALL_PROBANDS = "all"
ROWS = {ALL_PROBANDS: "All probands", **config.SUBTYPES}
# variant class of the heatmap
HEATMAP_CLASS = "lof"
# x offset of each class and sex within a gene set
OFFSETS = {("mis", "Male"): -0.27, ("mis", "Female"): -0.09, ("lof", "Male"): 0.09, ("lof", "Female"): 0.27}


def draw_enrichment(ax, enrichment, subtype, y_top):
    """Observed / expected DNVs per gene set, class and sex for one subtype."""
    ax.axhline(1.0, color="gray", linestyle="--", linewidth=0.8, zorder=1)
    rows = enrichment[enrichment["subtype"] == subtype]
    for sex in ("Male", "Female"):
        color = config.SEX_COLORS[sex]
        for i, gene_set in enumerate(GENE_SETS):
            for cls, (_, marker) in CLASSES.items():
                row = rows[(rows["sex"] == sex) & (rows["gene_set"] == gene_set) & (rows["class"] == cls)]
                if row.empty:
                    continue
                row = row.iloc[0]
                x = i + OFFSETS[(cls, sex)]
                ax.plot([x, x], [1.0, row["enrichment"]], color=color, linewidth=1.2, zorder=2)
                ax.plot(x, row["enrichment"], marker=marker, color=color, markersize=6, zorder=3)
                if stars(row["q"]):
                    # stacked vertically so stars of neighboring markers don't collide
                    ax.text(x, max(row["enrichment"], 1.0) + 0.015 * y_top, "\n".join(stars(row["q"])),
                            ha="center", va="bottom", fontsize=10, fontweight="bold", color=color, linespacing=0.6)
    ax.set_xticks(range(len(GENE_SETS)))
    ax.set_xticklabels(GENE_SETS.values(), fontsize=12)
    ax.set_xlim(-0.5, len(GENE_SETS) - 0.5)
    ax.set_ylim(0, y_top)
    ax.tick_params(axis="y", labelsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    n = rows.groupby("sex")["n"].first()
    ax.set_title(f"{config.SUBTYPES[subtype]}\nMales n = {n['Male']:,}, Females n = {n['Female']:,}",
                 fontsize=13, fontweight="bold")


def draw_sex_comparison(ax, cax, comparison):
    """Heatmap of log2 female / male LoF enrichment, groups x gene sets."""
    matrix = comparison[comparison["class"] == HEATMAP_CLASS].pivot(index="subtype", columns="gene_set")
    values = matrix["log2_rate_ratio_female_vs_male"].reindex(index=list(ROWS), columns=list(GENE_SETS))
    q = matrix["q"].reindex(index=list(ROWS), columns=list(GENE_SETS))
    vmax = max(0.1, np.nanmax(np.abs(values.to_numpy())))
    cmap = LinearSegmentedColormap.from_list("male_female", [config.SEX_COLORS["Male"], "#ffffff",
                                                             config.SEX_COLORS["Female"]])
    cmap.set_bad("#eeeeee")
    mesh = ax.pcolormesh(np.ma.masked_invalid(values.to_numpy()), cmap=cmap,
                         norm=TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax), edgecolors="#dddddd", linewidth=1)
    for (i, j), q_value in np.ndenumerate(q.to_numpy()):
        if stars(q_value):
            ax.text(j + 0.5, i + 0.5, stars(q_value), ha="center", va="center", fontsize=14,
                    fontweight="bold", color="black")
    ax.set_xticks(np.arange(len(GENE_SETS)) + 0.5)
    ax.set_xticklabels([label.replace("\n", "") for label in GENE_SETS.values()], fontsize=12)
    ax.set_yticks(np.arange(len(ROWS)) + 0.5)
    ax.set_yticklabels(ROWS.values(), fontsize=12)
    ax.invert_yaxis()
    ax.tick_params(length=0)
    ax.set_title("Female vs male LOF enrichment", fontsize=13, fontweight="bold", pad=12)
    ax.spines[:].set_visible(False)
    colorbar = plt.colorbar(mesh, cax=cax)
    colorbar.set_label("log2(female / male\nfold enrichment)", fontsize=11)
    colorbar.ax.tick_params(labelsize=10)


def main():
    enrichment, comparison = (
        pd.read_csv(config.DENOVOLYZE_DIR / name, dtype={"subtype": str}).pipe(
            lambda t: t.assign(subtype=t["subtype"].map(lambda s: s if s == ALL_PROBANDS else int(s))))
        for name in ("enrichment.csv", "sex_comparison.csv"))
    shown = (enrichment["subtype"] != ALL_PROBANDS) & enrichment["gene_set"].isin(GENE_SETS)
    in_heatmap = (comparison["class"] == HEATMAP_CLASS) & comparison["gene_set"].isin(GENE_SETS)
    q = multipletests(pd.concat([enrichment.loc[shown, "pValue"], comparison.loc[in_heatmap, "pValue"]]),
                      method="fdr_bh")[1]
    enrichment.loc[shown, "q"], comparison.loc[in_heatmap, "q"] = q[:shown.sum()], q[shown.sum():]
    enrichment["fdr_family"] = np.where(shown, "figure", None)
    comparison["fdr_family"] = np.where(in_heatmap, "figure", None)
    print(f"BH-FDR across {len(q)} tests: {shown.sum()} enrichment, {in_heatmap.sum()} female vs male")

    fig = plt.figure(figsize=(17, 10.5))
    grid = GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.22, top=0.90, bottom=0.08, left=0.05, right=0.97)
    enrichment_axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[0, 2]),
                       fig.add_subplot(grid[1, 0])]
    # the leading spacer leaves room for the heatmap's row labels
    heatmap_grid = grid[1, 1:].subgridspec(1, 3, width_ratios=[7, 30, 1], wspace=0.04)
    heatmap_ax, colorbar_ax = fig.add_subplot(heatmap_grid[0, 1]), fig.add_subplot(heatmap_grid[0, 2])

    y_top = enrichment.loc[shown, "enrichment"].max() * 1.15
    for ax, subtype in zip(enrichment_axes, config.SUBTYPES):
        draw_enrichment(ax, enrichment, subtype, y_top)
    for ax in (enrichment_axes[0], enrichment_axes[3]):
        ax.set_ylabel("Observed / Expected DNVs", fontsize=12)
    draw_sex_comparison(heatmap_ax, colorbar_ax, comparison)
    for ax, letter in zip(enrichment_axes + [heatmap_ax], "ABCDE"):
        ax.text(-0.08, 1.12, letter, transform=ax.transAxes, fontsize=18, fontweight="bold", va="bottom", ha="left")

    handles = [mlines.Line2D([], [], marker="o", linestyle="None", color=config.SEX_COLORS[sex], markersize=9,
                             label=sex) for sex in ("Male", "Female")]
    handles += [mlines.Line2D([], [], marker=marker, linestyle="None", markerfacecolor="white",
                              markeredgecolor="black", markersize=8, label=label) for label, marker in CLASSES.values()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=12,
               bbox_to_anchor=(0.5, 0.965))
    fig.text(0.97, 0.985, "* < 0.05, ** < 0.01, *** < 0.001", ha="right",
             va="center", fontsize=10, color="0.3")
    save_figure(fig, "denovolyze_sex_differences")
    save_table(pd.concat([enrichment.assign(test="enrichment"), comparison.assign(test="female vs male")]),
               "denovolyze_sex_differences")


if __name__ == "__main__":
    main()
