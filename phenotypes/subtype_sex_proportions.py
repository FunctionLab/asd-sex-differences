"""Proportion of male and female probands in the cohort and in each subtype (Figure 1c).

Sex is taken from the SPARK registration table. The dashed line marks the
male:female ratio of 3.4 reported by the CDC ADDM Network for 2022
(MMWR Surveill Summ 2025;74(SS-2), Table 2).

Writes figures/subtype_sex_proportions.png, .pdf and .csv.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config
from plotting import save_figure, save_table

CDC_MALE_FRACTION = 49.2 / (49.2 + 14.3)  # prevalence per 1,000 boys and girls


def main():
    probands = pd.read_csv(config.SUBTYPE_LABELS_PATH).merge(
        pd.read_csv(config.release_path("individuals_registration"), usecols=["subject_sp_id", "sex"]),
        left_on="spid", right_on="subject_sp_id")
    probands["group"] = probands["mixed_pred"].map(config.SUBTYPES)
    groups = ["Full Cohort", *config.SUBTYPES.values()]
    fractions = pd.concat([probands, probands.assign(group="Full Cohort")]).groupby("group")["sex"].value_counts(
        normalize=True).unstack().loc[groups, ["Male", "Female"]]

    fig, ax = plt.subplots(figsize=(10, 5))
    y = np.arange(len(groups))
    left = np.zeros(len(groups))
    for sex in ("Male", "Female"):
        ax.barh(y, fractions[sex], left=left, color=config.SEX_COLORS[sex], height=0.6)
        for yi, value, start in zip(y, fractions[sex], left):
            ax.text(start + value / 2, yi, f"{value:.0%}", ha="center", va="center", fontsize=10, color="white",
                    fontweight="bold")
        left += fractions[sex].to_numpy()
    ax.axvline(CDC_MALE_FRACTION, color="black", linestyle="--", linewidth=1.2, zorder=3)
    ax.text(CDC_MALE_FRACTION, -0.55, "2022 CDC estimate\n(77% M / 23% F)", ha="right", va="bottom", fontsize=13)
    ax.invert_yaxis()
    ax.set_yticks(y)
    ax.set_yticklabels(groups, fontsize=14)
    for label, group in zip(ax.get_yticklabels(), groups):
        label.set_color(config.SUBTYPE_COLORS.get(group, "black"))
    ax.set_xticklabels([])
    ax.set_xlabel("Proportion", fontsize=12)
    ax.set_xlim(0, 1)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    fig.tight_layout()
    save_figure(fig, "subtype_sex_proportions")
    save_table(fractions.rename(columns=str.lower).rename_axis("group").reset_index(), "subtype_sex_proportions")


if __name__ == "__main__":
    main()
