"""Global phenotypic sex differences in probands and siblings (Figure 2).

a: siblings and probands (phenotypes/sibling_proband_sex_differences.py);
b: RBS-R subscales of probands (phenotypes/rbsr_sex_differences.py);
c: core autism variables of probands (phenotypes/core_variable_sex_differences.py).

Writes figures/global_sex_differences.png, .pdf and .csv.
"""

import matplotlib.pyplot as plt
import pandas as pd

from phenotypes import core_variable_sex_differences, rbsr_sex_differences, sibling_proband_sex_differences
from plotting import save_figure, save_table

# measures of panel a, two per row
PANEL_A = [["used_words_age_mos", "walked_age_mos"], ["behav_adhd", "neuro_sz"],
           ["scq_total_final_score", "dev_id"]]


def main():
    fig = plt.figure(figsize=(14, 14))
    outer = fig.add_gridspec(2, 1, height_ratios=[2, 1], hspace=0.22, left=0.08, right=0.97, top=0.96, bottom=0.05)
    top = outer[0].subgridspec(3, 3, hspace=0.75, wspace=0.5)
    axes_a = {col: fig.add_subplot(top[i, j]) for i, row in enumerate(PANEL_A) for j, col in enumerate(row)}
    ax_b, ax_c = fig.add_subplot(top[:, 2]), fig.add_subplot(outer[1])
    stats = {"a": sibling_proband_sex_differences.draw(axes_a), "b": rbsr_sex_differences.draw(ax_b),
             "c": core_variable_sex_differences.draw(ax_c)}
    for letter, ax in zip("abc", (axes_a[PANEL_A[0][0]], ax_b, ax_c)):
        fig.text(ax.get_position().x0 - 0.07, ax.get_position().y1 + 0.02, letter, fontsize=26, fontweight="bold")
    save_figure(fig, "global_sex_differences")
    save_table(pd.concat(stats, names=["panel"]).reset_index(level=0), "global_sex_differences")


if __name__ == "__main__":
    main()
