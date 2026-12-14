"""Does the female-protective DNV signal depend on a cohort's subtype composition? (Figure 5)

Cohorts of equal size are drawn 1,000 times from the probands with DNV data,
mixing the subtypes in fixed proportions (the observed one, then five
simulated ones) and keeping each subtype's own sex ratio. In each draw,
carriers of rare damaging DNVs in ASC genes are compared between females and
males with Fisher's exact test. Each row shows a composition and the
distribution of -log10 p across draws; draws in which females carry
significantly more DNVs (p < 0.05) are purple.

Writes figures/subtype_composition.png, .pdf and .csv.
"""

import pickle

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

import config
from genetics.carriers import sex_difference
from plotting import save_figure, save_table

GENE_SET = "ASC genes"
N_DRAWS = 1000
ALPHA = 0.05
# composition -> proportion of each subtype, in config.SUBTYPES order
SIMULATED = {
    "Moderate-challenges-heavy": [0.7, 0.1, 0.1, 0.1],
    "Non-DD-heavy": [0.4, 0.1, 0.4, 0.1],
    "Uniform": [0.25, 0.25, 0.25, 0.25],
    "DD-heavy": [0.1, 0.4, 0.1, 0.4],
    "Mixed-ASD-with-DD-heavy": [0.1, 0.1, 0.1, 0.7],
}
BAR_ORDER = [0, 2, 1, 3]
SIGNIFICANT_COLOR, NOT_SIGNIFICANT_COLOR = config.SEX_COLORS["Female"], "#B3B3B3"


def draw_sizes(pools, composition, n):
    """(males, females) drawn from each subtype for a cohort of n, or None if a pool is too small."""
    sizes = {}
    for subtype, proportion in composition.items():
        male, female = pools[subtype]
        n_subtype = round(proportion * n)
        n_male = round(n_subtype * (len(male) / (len(male) + len(female))))
        if n_male > len(male) or n_subtype - n_male > len(female):
            return None
        sizes[subtype] = (n_male, n_subtype - n_male)
    return sizes


def max_cohort_size(pools, composition):
    """Largest cohort that every subtype pool can supply at this composition."""
    n = int(min(sum(map(len, pools[s])) / p for s, p in composition.items() if p > 0))
    while draw_sizes(pools, composition, n) is None:
        n -= 1
    return n


def subsample(pools, sizes):
    """p-value and log2 fold enrichment (female vs male) of carriers in each of N_DRAWS random cohorts."""
    rng = np.random.default_rng(0)
    results = []
    for _ in range(N_DRAWS):
        male, female = [], []
        for subtype, (n_male, n_female) in sizes.items():
            male_pool, female_pool = pools[subtype]
            male.append(male_pool[rng.choice(len(male_pool), size=n_male, replace=False)])
            female.append(female_pool[rng.choice(len(female_pool), size=n_female, replace=False)])
        results.append(sex_difference(np.concatenate(female), np.concatenate(male))[:2])
    return np.array(results)


def plot(results, compositions):
    """A bar of subtype proportions and a histogram of -log10 p, per composition."""
    names = list(compositions)
    fig = plt.figure(figsize=(11, max(4, len(names) * 1.1)))
    grid = GridSpec(len(names) + 1, 2, width_ratios=[1, 2], hspace=0.15, wspace=0.15)
    p = np.concatenate([results[name][:, 0] for name in names])
    x_max = np.percentile(-np.log10(p[p > 0]), 99)
    cutoff = -np.log10(ALPHA)
    n_below = max(round(75 * cutoff / x_max), 1)
    bins = np.concatenate([np.linspace(0, cutoff, n_below, endpoint=False),
                           np.linspace(cutoff, x_max, max(75 - n_below, 1) + 1)])

    for i, name in enumerate(names):
        row = i + (i > 0)  # an empty row sets the observed cohort apart
        ax_bar, ax_hist = fig.add_subplot(grid[row, 0]), fig.add_subplot(grid[row, 1])
        left = 0.0
        for code in BAR_ORDER:
            subtype = config.SUBTYPES[code]
            proportion = compositions[name][subtype]
            ax_bar.barh(0, proportion, left=left, color=config.SUBTYPE_COLORS[subtype], edgecolor="white",
                        linewidth=0.5)
            if proportion > 0.03:
                ax_bar.text(left + proportion / 2, 0, f"{proportion:.0%}", ha="center", va="center", fontsize=8,
                            color="white")
            left += proportion
        ax_bar.set_xlim(0, 1)
        ax_bar.set_ylim(-0.5, 0.5)
        ax_bar.set_xticks([])
        ax_bar.set_yticks([])
        ax_bar.spines[:].set_visible(False)

        p, log2fe = results[name].T
        significant = (p < ALPHA) & (log2fe > 0)
        ax_hist.hist([-np.log10(p[~significant]), -np.log10(p[significant])], bins=bins, stacked=True,
                     color=[NOT_SIGNIFICANT_COLOR, SIGNIFICANT_COLOR], edgecolor="none")
        ax_hist.set_xlim(0, x_max)
        ax_hist.axvline(cutoff, color="black", linestyle=":", linewidth=1)
        ax_hist.set_yticks([])
        if i < len(names) - 1:
            ax_hist.set_xticks([])
        ax_hist.spines[["top", "right", "left"]].set_visible(False)
        if i == 0:
            ax_bar.set_xlabel("Current study cohort")
    ax_bar.set_xlabel("Simulated cohorts")
    ax_hist.set_xlabel("-log10(p-value)")

    handles = [Patch(facecolor=config.SUBTYPE_COLORS[config.SUBTYPES[code]], label=config.SUBTYPES[code])
               for code in BAR_ORDER]
    handles += [Patch(facecolor=SIGNIFICANT_COLOR, label=f"Significant (p<{ALPHA}, female-protective)"),
                Patch(facecolor=NOT_SIGNIFICANT_COLOR, label="No significant sex effect")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.06))
    save_figure(fig, "subtype_composition")


def main():
    with open(config.DNV_CARRIERS_PATH, "rb") as f:
        flags = pickle.load(f)[GENE_SET]
    pools = {subtype: tuple(np.asarray(x) for x in flags[subtype]) for subtype in config.SUBTYPES.values()}
    total = sum(len(m) + len(f) for m, f in pools.values())
    compositions = {"Observed": {s: (len(m) + len(f)) / total for s, (m, f) in pools.items()},
                    **{name: dict(zip(config.SUBTYPES.values(), p)) for name, p in SIMULATED.items()}}
    n = min(max_cohort_size(pools, composition) for composition in compositions.values())
    print(f"Cohort size: {n}")
    results = {name: subsample(pools, draw_sizes(pools, composition, n)) for name, composition in compositions.items()}
    plot(results, compositions)
    save_table(pd.DataFrame([{"composition": name, "n": n, **{f"proportion_{s}": p for s, p in composition.items()},
                              "fraction_female_protective": ((results[name][:, 0] < ALPHA)
                                                             & (results[name][:, 1] > 0)).mean(),
                              "median_log2fe_female_vs_male": np.median(results[name][:, 1])}
                             for name, composition in compositions.items()]), "subtype_composition")


if __name__ == "__main__":
    main()
