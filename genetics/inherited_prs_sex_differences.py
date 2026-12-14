"""Sex differences in rare inherited variants and polygenic scores, by group (Figure 4b).

Left: log2 fold enrichment (female vs male) of carriers of rare damaging
inherited variants (Fisher's exact test, BH-FDR across this panel). Right:
Cohen's d (female - male) of polygenic scores in European-ancestry individuals
(Welch's t-test, BH-FDR across this panel; genetics/prs_sex_differences.py).
EA and IQ are sign-flipped so that, as for the other traits, positive means
females carry more of the score's unfavorable direction. Each panel has its
own color scale; stars mark q < 0.1 (*), < 0.05 (**), < 0.01 (***).

Writes figures/inherited_prs_sex_differences.png, .pdf and .csv.
"""

import pickle

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap

import config
from genetics.carriers import sex_difference_table
from plotting import save_figure, save_table, stars

GENE_SETS = ["All genes", "LoF-intolerant genes", "SFARI genes", "ASC genes"]
TRAITS = ["ASD", "ADHD", "EA", "IQ", "MDD", "Epilepsy"]
LOWER_IS_UNFAVORABLE = ["EA", "IQ"]
CMAP = LinearSegmentedColormap.from_list("male_female", [config.SEX_COLORS["Male"], "#FFFFFF",
                                                         config.SEX_COLORS["Female"]])


def draw_panel(ax, values, q, show_row_labels):
    """Heatmap of values (groups x columns) with stars from q; returns the color mesh."""
    vmax = np.ceil(np.nanmax(np.abs(values.to_numpy())) / 0.05) * 0.05
    sns.heatmap(values, cmap=CMAP, center=0, vmin=-vmax, vmax=vmax, cbar=False, ax=ax, fmt="",
                annot=q.map(lambda x: stars(x, (0.01, 0.05, 0.1))).to_numpy(),
                annot_kws={"fontsize": 12, "fontweight": "bold", "color": "black",
                           "path_effects": [path_effects.withStroke(linewidth=2, foreground="white")]},
                xticklabels=list(values.columns), linewidths=0.3, linecolor=(0, 0, 0, 0.25),
                yticklabels=["All probands" if g == "Probands" else g for g in values.index] if show_row_labels
                else False)
    for spine in ax.spines.values():
        spine.set_linewidth(0.3)
        spine.set_edgecolor((0, 0, 0, 0.25))
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=15)
    if show_row_labels:
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=15)
        for label, group in zip(ax.get_yticklabels(), values.index):
            label.set_color(config.GROUP_COLORS[group])
    return ax.collections[0]


def main():
    with open(config.INHERITED_CARRIERS_PATH, "rb") as f:
        inherited = sex_difference_table(pickle.load(f), GENE_SETS)
    prs = pd.read_csv(config.PRS_SEX_DIFFERENCES_PATH)
    prs = prs[prs["trait"].isin(TRAITS)]
    prs["plotted_d"] = prs["d_female_minus_male"].where(~prs["trait"].isin(LOWER_IS_UNFAVORABLE),
                                                        -prs["d_female_minus_male"])

    fig, (ax_left, cax_left, spacer, ax_right, cax_right) = plt.subplots(
        1, 5, figsize=(0.9 * (len(GENE_SETS) + len(TRAITS)) + 7, 1.0 * len(config.GROUPS) + 2.5),
        gridspec_kw={"width_ratios": [len(GENE_SETS), 0.3, 1.3, len(TRAITS), 0.3], "wspace": 0.08})
    spacer.axis("off")
    panels = [(ax_left, cax_left, inherited, "gene_set", GENE_SETS, "log2fe_female_vs_male",
               "Inherited rare variants\n(% carriers)", "log2(Fold Enrichment of % Carriers)\n(Female vs Male)"),
              (ax_right, cax_right, prs, "trait", TRAITS, "plotted_d",
               "Polygenic scores\n(EUR ancestry)", "Cohen's d (Female − Male)")]
    for i, (ax, cax, stats, column, columns, value, title, label) in enumerate(panels):
        matrix = stats.pivot(index="group", columns=column, values=[value, "q"]).reindex(config.GROUPS)
        mesh = draw_panel(ax, matrix[value][columns], matrix["q"][columns], show_row_labels=i == 0)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title(title, pad=12, fontsize=18)
        colorbar = fig.colorbar(mesh, cax=cax)
        colorbar.set_label(label, fontsize=16)
        colorbar.ax.tick_params(labelsize=14)
    save_figure(fig, "inherited_prs_sex_differences")
    save_table(pd.concat([inherited.assign(panel="inherited carriers"), prs.assign(panel="polygenic scores")]),
               "inherited_prs_sex_differences")


if __name__ == "__main__":
    main()
