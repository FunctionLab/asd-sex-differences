"""Figure helpers shared by the analysis scripts."""

import matplotlib.pyplot as plt
import numpy as np

import config

DPI = 600


def save_figure(fig, name):
    """Write fig to the figure directory as name.png and name.pdf, and close it."""
    config.FIGURE_DIR.mkdir(exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(config.FIGURE_DIR / f"{name}.{extension}", dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {config.FIGURE_DIR / name}.png/.pdf")


def save_table(table, name):
    """Write the statistics behind a figure to the figure directory as name.csv."""
    config.FIGURE_DIR.mkdir(exist_ok=True)
    table.to_csv(config.FIGURE_DIR / f"{name}.csv", index=False)
    print(f"Wrote {config.FIGURE_DIR / name}.csv")


def stars(q, thresholds=(0.001, 0.01, 0.05)):
    """Significance stars: *** below the first threshold, ** below the second, * below the third."""
    return next((s for s, t in zip(("***", "**", "*"), thresholds) if q < t), "")


def shade_by_sex(ax, lo, hi):
    """Shade x < 0 in the male color and x > 0 in the female color."""
    ax.axvspan(0, hi, color=config.SEX_COLORS["Female"], alpha=0.1, zorder=-1)
    ax.axvspan(lo, 0, color=config.SEX_COLORS["Male"], alpha=0.1, zorder=-1)


def bootstrap_ci(a, b, rng, n_boot=10_000):
    """Difference in means a - b with a 95% percentile CI from resampling a and b independently."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    diffs = rng.choice(a, size=(n_boot, len(a))).mean(axis=1) - rng.choice(b, size=(n_boot, len(b))).mean(axis=1)
    return (a.mean() - b.mean(), *np.percentile(diffs, [2.5, 97.5]))


def plot_sex_differences(ax, table, title, xlabel, male_label, female_label):
    """Forest plot of female - male differences on ax, one row per row of table.

    table has columns label, diff, ci_lo, ci_hi, q and color; rows with q < 0.05
    are starred.
    """
    n = len(table)
    max_abs = table[["diff", "ci_lo", "ci_hi"]].abs().to_numpy().max()
    lim = max_abs + 0.15 * max_abs
    shade_by_sex(ax, -lim, lim)
    for y, row in enumerate(table.itertuples()):
        ax.plot([row.ci_lo, row.ci_hi], [y, y], color=row.color, linewidth=2, solid_capstyle="round", zorder=2)
        ax.scatter([row.diff], [y], color=row.color, s=80, zorder=3)
        if row.q < 0.05:
            ax.text(row.ci_hi + 0.05 * max_abs, y, stars(row.q), ha="left", va="center", fontsize=11)
    ax.axvline(0, color="dimgray", linestyle="--", linewidth=1, zorder=1)
    ax.set_xlim(-lim, lim)
    ax.set_yticks(range(n))
    ax.set_yticklabels(table["label"], fontsize=10)
    ax.set_ylim(-0.6, n - 0.4)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_title(title, fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    trans = ax.get_xaxis_transform()
    ax.text(-lim, 0.93, f"← {male_label}", color=config.SEX_COLORS["Male"],
            fontsize=9, ha="left", va="bottom", transform=trans)
    ax.text(lim, 0.93, f"{female_label} →", color=config.SEX_COLORS["Female"],
            fontsize=9, ha="right", va="bottom", transform=trans)
