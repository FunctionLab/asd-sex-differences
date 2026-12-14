"""Sex differences in CBCL and Vineland subscales and in diagnosis age, by subtype (Figure 3).

Top row: Cohen's d (female vs male) with 95% CI for CBCL and Vineland
subscales in each subtype, signed so that positive means greater challenges in
females, from each proband's latest assessment. Differences are tested with the
Mann-Whitney U test, with BH-FDR across subscales within each subtype.
Bottom row: distribution of age at diagnosis by sex, with each sex's mean;
stars mark Mann-Whitney U tests with BH-FDR across the four subtypes.

Writes figures/cbcl_vineland_sex_differences.png, .pdf and .csv.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

import config
from plotting import save_figure, save_table, shade_by_sex, stars

CI_Z = 1.96
CBCL = {
    "total_problems_t_score": "Total Problems",
    "somatic_complaints_t_score": "Somatic Complaints",
    "social_problems_t_score": "Social Problems",
    "anxious_depressed_t_score": "Anxious/Depressed",
}
# higher Vineland scores mean better adaptive function, so their d is sign-flipped
VINELAND = {
    "dls_standard": "Daily Living Skills",
    "motor_standard": "Motor",
    "communication_standard": "Communication",
    "interpersonal_v_score": "Interpersonal",
}
INSTRUMENTS = {**{col: "CBCL" for col in CBCL}, **{col: "Vineland" for col in VINELAND}}
LABELS = {**CBCL, **VINELAND}


def latest_assessment(table):
    """One row per proband: the assessment at the oldest age."""
    return (table.rename(columns={"subject_sp_id": "IID"}).drop(columns="sex")
            .sort_values("age_at_eval_months", na_position="first").drop_duplicates("IID", keep="last"))


def load_scores():
    """Per proband: subtype, sex and diagnosis age ("core"), latest CBCL and latest Vineland scores."""
    core = pd.read_csv(config.release_path("core_descriptive_variables"), low_memory=False,
                       usecols=["subject_sp_id", "sex", "diagnosis_age"]).rename(columns={"subject_sp_id": "IID"})
    core["sex"] = core["sex"].astype(str).str.strip().str.capitalize()
    cbcl = pd.read_csv(config.release_path("cbcl_6_18"), low_memory=False)
    cbcl = latest_assessment(cbcl[cbcl["cbcl_validity_flag"].isna()])
    vineland = latest_assessment(pd.read_csv(config.release_path("vineland-3"), low_memory=False))
    subtypes = pd.read_csv(config.SUBTYPE_LABELS_PATH).rename(columns={"spid": "IID"})
    subtypes = subtypes.assign(subtype=subtypes["mixed_pred"].map(config.SUBTYPES))[["IID", "subtype"]]
    return {
        "core": subtypes.merge(core, on="IID"),
        "CBCL": subtypes.merge(cbcl[["IID", *CBCL]], on="IID").merge(core[["IID", "sex"]], on="IID", how="left"),
        "Vineland": subtypes.merge(vineland[["IID", *VINELAND]], on="IID").merge(core[["IID", "sex"]], on="IID",
                                                                                 how="left"),
    }


def effect_sizes(scores):
    """Cohen's d (female vs male), its standard error and BH-FDR q per subtype x subscale."""
    rows = []
    for subtype in config.SUBTYPES.values():
        for col, instrument in INSTRUMENTS.items():
            table = scores[instrument][scores[instrument]["subtype"] == subtype]
            m = table.loc[table["sex"] == "Male", col].dropna()
            f = table.loc[table["sex"] == "Female", col].dropna()
            d = (f.mean() - m.mean()) / np.sqrt((m.std() ** 2 + f.std() ** 2) / 2) * (1 if col in CBCL else -1)
            se = np.sqrt((len(m) + len(f)) / (len(m) * len(f)) + d ** 2 / (2 * (len(m) + len(f) - 2)))
            rows.append(dict(subtype=subtype, measure=col, instrument=instrument, n_male=len(m), n_female=len(f),
                             mean_male=m.mean(), mean_female=f.mean(), d=d, se=se, ci_lo=d - CI_Z * se,
                             ci_hi=d + CI_Z * se, p=mannwhitneyu(m, f, alternative="two-sided").pvalue))
        table = scores["core"][scores["core"]["subtype"] == subtype]
        m = table.loc[table["sex"] == "Male", "diagnosis_age"].dropna()
        f = table.loc[table["sex"] == "Female", "diagnosis_age"].dropna()
        rows.append(dict(subtype=subtype, measure="diagnosis_age", instrument="core", n_male=len(m),
                         n_female=len(f), mean_male=m.mean(), mean_female=f.mean(),
                         p=mannwhitneyu(m, f, alternative="two-sided").pvalue))
    stats = pd.DataFrame(rows)
    # one FDR family of subscales per subtype, and one of diagnosis age across subtypes
    family = stats["subtype"].where(stats["measure"] != "diagnosis_age", "diagnosis_age")
    stats["q"] = stats.groupby(family)["p"].transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return stats


def plot(stats, scores):
    """Effect-size panels above diagnosis-age histograms, one column per subtype."""
    n_rows = len(INSTRUMENTS)
    fig = plt.figure(figsize=(3.2 * len(config.SUBTYPES), 0.6 * n_rows + 1.5 + 2.5))
    grid = fig.add_gridspec(2, len(config.SUBTYPES), height_ratios=[0.6 * n_rows + 1.5, 2.5], hspace=0.4)
    axes_top = [fig.add_subplot(grid[0, i]) for i in range(len(config.SUBTYPES))]
    axes_bottom = [fig.add_subplot(grid[1, i]) for i in range(len(config.SUBTYPES))]

    y_pos = np.arange(n_rows)[::-1]
    effects = stats[stats["measure"] != "diagnosis_age"]
    x_lo, x_hi = effects["ci_lo"].min(), effects["ci_hi"].max()
    x_lo, x_hi = x_lo - 0.1 * (x_hi - x_lo), x_hi + 0.1 * (x_hi - x_lo)
    for i, (ax, subtype) in enumerate(zip(axes_top, config.SUBTYPES.values())):
        shade_by_sex(ax, x_lo, x_hi)
        for y in y_pos[::2]:
            ax.axhspan(y - 0.5, y + 0.5, color="lightgray", alpha=0.15, zorder=0)
        for y, row in zip(y_pos, effects[effects["subtype"] == subtype].itertuples()):
            color = "black" if row.q < 0.05 else "darkgray"
            ax.errorbar(row.d, y, xerr=CI_Z * row.se, fmt="o", color=color, elinewidth=1.3, capsize=0,
                        markersize=6, markeredgewidth=0, zorder=3 if row.q < 0.05 else 2)
        ax.axvline(0, color="black", linewidth=0.8, linestyle=":", zorder=1)
        # separates the CBCL rows from the Vineland rows
        ax.axhline(y_pos[len(CBCL) - 1] - 0.5, color="gray", linewidth=0.8, alpha=0.4, zorder=0)
        ax.set_xlim(x_lo, x_hi)
        ax.set_title(subtype, fontsize=12, color=config.SUBTYPE_COLORS[subtype], fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        if i > 0:
            ax.spines["left"].set_visible(False)
            ax.tick_params(left=False)
            ax.set_yticklabels([])
    axes_top[0].set_yticks(y_pos)
    axes_top[0].set_yticklabels([f"{LABELS[col]}  ({INSTRUMENTS[col]})" for col in INSTRUMENTS], fontsize=9)

    ages = scores["core"]["diagnosis_age"].dropna()
    age_pad = 0.1 * (ages.max() - ages.min())
    bins = np.linspace(ages.min(), ages.max(), 25)
    for i, (ax, subtype) in enumerate(zip(axes_bottom, config.SUBTYPES.values())):
        table = scores["core"][scores["core"]["subtype"] == subtype]
        for sex in ("Male", "Female"):
            values = table.loc[table["sex"] == sex, "diagnosis_age"].dropna()
            ax.hist(values, bins=bins, color=config.SEX_COLORS[sex], alpha=0.5, density=True, edgecolor="none")
            ax.axvline(values.mean(), color=config.SEX_COLORS[sex], linewidth=2)
        row = stats[(stats["subtype"] == subtype) & (stats["measure"] == "diagnosis_age")].iloc[0]
        if stars(row.q):
            ax.text((row.mean_male + row.mean_female) / 2, 0.96, stars(row.q), ha="center", va="bottom",
                    fontsize=12, transform=blended_transform_factory(ax.transData, ax.transAxes))
        ax.set_xlim(ages.min() - age_pad, ages.max() + age_pad)
        ax.spines[["top", "right"]].set_visible(False)
        if i == 0:
            ax.set_ylabel("Density", fontsize=9)
        else:
            ax.spines["left"].set_visible(False)
            ax.tick_params(left=False)
            ax.set_yticklabels([])

    bottom = axes_bottom[0].get_position()
    fig.text((bottom.x0 + axes_bottom[-1].get_position().x1) / 2, bottom.y0 - 0.05, "Diagnosis age (months)",
             ha="center", fontsize=13)
    fig.legend(handles=[Patch(facecolor=config.SEX_COLORS[s], alpha=0.5, label=s) for s in ("Male", "Female")],
               loc="center", bbox_to_anchor=(bottom.x0 / 4, (bottom.y0 + bottom.y1) / 2), frameon=False, fontsize=9)
    top_bottom = axes_top[0].get_position().y0
    fig.text(0.5, top_bottom - 0.05, "Effect Size (Female vs Male)", ha="center", fontsize=11)
    fig.text(0.42, top_bottom - 0.07, "← greater challenges in males", ha="center", fontsize=9,
             color=config.SEX_COLORS["Male"])
    fig.text(0.5, top_bottom - 0.07, "|", ha="center", fontsize=9, color="black")
    fig.text(0.585, top_bottom - 0.07, "greater challenges in females →", ha="center", fontsize=9,
             color=config.SEX_COLORS["Female"])
    save_figure(fig, "cbcl_vineland_sex_differences")


def main():
    scores = load_scores()
    stats = effect_sizes(scores)
    save_table(stats, "cbcl_vineland_sex_differences")
    plot(stats, scores)


if __name__ == "__main__":
    main()
