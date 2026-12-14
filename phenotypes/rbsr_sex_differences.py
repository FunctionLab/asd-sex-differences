"""Sex differences in RBS-R subscale scores of probands (Figure 2b, drawn by phenotypes/global_sex_differences.py).

For each subscale, the female - male difference in mean score is shown with a
95% bootstrap CI and tested with the Mann-Whitney U test, with BH-FDR across
subscales. RBS-R forms flagged by SPARK as of questioned validity (items not
applicable because of limited motor function) are excluded.
"""

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

import config
from plotting import bootstrap_ci, plot_sex_differences

SUBSCALES = {
    "i_stereotyped_behavior_score": "I: Stereotyped\nBehavior",
    "ii_self_injurious_score": "II: Self-\nInjurious",
    "iii_compulsive_behavior_score": "III: Compulsive\nBehavior",
    "iv_ritualistic_behavior_score": "IV: Ritualistic\nBehavior",
    "v_sameness_behavior_score": "V: Sameness\nBehavior",
    "vi_restricted_behavior_score": "VI: Restricted\nBehavior",
}


def draw(ax):
    """Test every subscale and draw the panel on ax; returns the statistics."""
    rbsr = pd.read_csv(config.release_path("rbsr"), usecols=["subject_sp_id", "sex", "rbsr_validity_flag", *SUBSCALES],
                       low_memory=False)
    rbsr = rbsr[rbsr["subject_sp_id"].isin(pd.read_csv(config.SUBTYPE_LABELS_PATH)["spid"])
                & rbsr["rbsr_validity_flag"].isna()]
    sex = rbsr["sex"].astype(str).str.strip().str.capitalize()

    rng = np.random.default_rng(0)
    rows = []
    for col, label in SUBSCALES.items():
        m = rbsr.loc[sex == "Male", col].dropna().to_numpy(dtype=float)
        f = rbsr.loc[sex == "Female", col].dropna().to_numpy(dtype=float)
        diff, lo, hi = bootstrap_ci(f, m, rng)
        rows.append(dict(measure=col, label=label, n_male=len(m), n_female=len(f), mean_male=m.mean(),
                         mean_female=f.mean(), diff=diff, ci_lo=lo, ci_hi=hi,
                         p=mannwhitneyu(m, f, alternative="two-sided").pvalue))
    stats = pd.DataFrame(rows)
    stats["q"] = multipletests(stats["p"], method="fdr_bh")[1]

    plot_sex_differences(ax, stats.assign(color="black"), "RBSR subscales", "Mean Score Diff. (Female - Male)",
                         "Higher in males", "Higher in females")
    return stats.drop(columns="label")
