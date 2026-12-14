"""Trait intensity of each subtype across four phenotype categories (Figure 1b).

Each GFMM feature is averaged within each subtype and min-max scaled across
the four subtypes. Features are grouped into categories, and each subtype is
shown with the mean +/- SE of its scaled features per category. Milestones not
yet reached are treated as missing, and positively worded SCQ items are
reverse-coded so that higher always means greater challenges.

Writes figures/subtype_trait_intensity.png, .pdf and .csv.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config
from plotting import save_figure, save_table

NOT_YET_REACHED = 888
REVERSE_CODED = [
    "q09_expressions_appropriate", "q23_gestures_wanted", "q26_look_directly", "q27_smile_back",
    "q33_range_expressions", "q34_copy_actions", "q37_respond_positively", "q40_cooperatively_games",
]
# feature category -> plotted category; categories not listed are not plotted
CATEGORIES = {
    "social/communication": "Social/Communication\nChallenges",
    "anxiety/mood": "Behavioral/Emotional\nDysregulation",
    "disruptive behavior": "Behavioral/Emotional\nDysregulation",
    "attention": "Behavioral/Emotional\nDysregulation",
    "restricted/repetitive": "Restricted/Repetitive\nBehaviors",
    "developmental": "Developmental\nDelays",
}


def scaled_subtype_means():
    """Per feature (rows) and subtype (columns): mean feature value, min-max scaled across subtypes."""
    categories = pd.read_csv(config.FEATURE_CATEGORIES_PATH)
    features = pd.read_csv(config.SUBTYPE_FEATURES_PATH, low_memory=False).set_index("spid")
    features = features[categories["feature"]].apply(pd.to_numeric, errors="coerce")
    features = features.mask(features == NOT_YET_REACHED)
    assert features[REVERSE_CODED].stack().isin([0, 1]).all()
    features[REVERSE_CODED] = 1 - features[REVERSE_CODED]
    subtypes = pd.read_csv(config.SUBTYPE_LABELS_PATH).set_index("spid")["mixed_pred"]
    means = features.join(subtypes, how="inner").groupby("mixed_pred").mean().T
    lo, hi = means.min(axis=1), means.max(axis=1)
    scaled = means.sub(lo, axis=0).div((hi - lo).replace(0, 1), axis=0)
    return scaled.assign(category=categories.set_index("feature")["feature_category"].map(CATEGORIES))


def main():
    scaled = scaled_subtype_means()
    order = list(dict.fromkeys(CATEGORIES.values()))
    grouped = scaled.dropna(subset=["category"]).groupby("category")
    mean, se = grouped.mean().loc[order], (grouped.std() / np.sqrt(grouped.count())).loc[order]

    fig, ax = plt.subplots(figsize=(9, 3.5))
    x = np.arange(len(order))
    offsets = np.linspace(-0.12, 0.12, len(config.SUBTYPES))
    for offset, (code, subtype) in zip(offsets, config.SUBTYPES.items()):
        ax.errorbar(x + offset, mean[code], yerr=se[code], fmt="o-", markersize=7, linewidth=2.5, capsize=0,
                    color=config.SUBTYPE_COLORS[subtype], zorder=2)
    ax.set_yticks([0.1, 0.3, 0.5, 0.7, 0.9])
    ax.set_yticklabels(["Low", "", "Moderate", "", "High"], fontsize=14)
    ax.set_ylim(-0.1, 1.1)
    ax.set_xticks(x)
    ax.set_xticklabels(order, fontsize=12.5)
    ax.set_ylabel("Trait Intensity (mean ± SE)", fontsize=15)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="both", length=0)
    fig.tight_layout()
    save_figure(fig, "subtype_trait_intensity")

    stats = pd.concat({"mean": mean, "se": se}, axis=1)
    stats.columns = [f"{stat}_{config.SUBTYPES[code]}" for stat, code in stats.columns]
    stats.index = stats.index.str.replace("\n", " ")
    save_table(stats.rename_axis("category").reset_index(), "subtype_trait_intensity")


if __name__ == "__main__":
    main()
