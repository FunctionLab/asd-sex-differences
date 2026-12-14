"""Sex differences in siblings and probands (Figure 2a, drawn by phenotypes/global_sex_differences.py).

For each measure, the female - male difference in mean (in proportion, for
diagnoses) is shown with a 95% bootstrap CI, separately in siblings and
probands. Differences are tested with Fisher's exact test (diagnoses) or the
Mann-Whitney U test (scores, milestone ages), with BH-FDR within each family of
measures. Milestone ages exclude children who had not yet reached the milestone;
SCQ forms and background histories flagged by SPARK as of questioned validity
are excluded.
"""

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests

import config
from plotting import bootstrap_ci, plot_sex_differences

NOT_YET_REACHED = 888
GROUP_COLORS = {"Siblings": "gray", "Probands": "black"}

DIAGNOSES = {"neuro_sz": "Neurological/Seizures", "behav_adhd": "ADHD",
             "dev_id": "Intellectual Disability", "mood_anx": "Anxiety"}
SCQ = {"scq_total_final_score": "SCQ Total Score"}
MILESTONES = {"walked_age_mos": "Age Walked", "used_words_age_mos": "Age First Words",
              "crawled_age_mos": "Age Crawled", "combined_phrases_age_mos": "Age Combined Phrases"}

# family -> (measures, x-axis label, male label, female label); each family is one FDR family
FAMILIES = {
    "diagnosis": (DIAGNOSES, "Proportion diff. (Female − Male)", "Male-enriched", "Female-enriched"),
    "scq": (SCQ, "Mean Difference (Female − Male)", "Males score higher", "Females score higher"),
    "milestone": (MILESTONES, "Mean Difference (Female − Male) (mos)", "Males reach later",
                  "Females reach later"),
}


def load_measures():
    """One row per proband and sibling: group, sex and every measure."""
    probands = pd.read_csv(config.SUBTYPE_LABELS_PATH)["spid"]
    siblings = pd.read_csv(config.SIBLINGS_PATH, header=None)[0]
    df = pd.read_csv(config.release_path("individuals_registration"), usecols=["subject_sp_id", "sex"])
    df["group"] = np.where(df["subject_sp_id"].isin(siblings), "Siblings",
                           np.where(df["subject_sp_id"].isin(probands), "Probands", None))
    df = df.dropna(subset=["group", "sex"])

    medical = pd.read_csv(config.release_path("basic_medical_screening"), usecols=["subject_sp_id", *DIAGNOSES])
    scq = pd.read_csv(config.release_path("scq"),
                      usecols=["subject_sp_id", "final_score", "scq_measure_validity_flag"])
    scq = scq[scq["scq_measure_validity_flag"].isna()].rename(columns={"final_score": "scq_total_final_score"})
    milestones = pd.concat([pd.read_csv(config.release_path(table),
                                        usecols=["subject_sp_id", "bghx_validity_flag", *MILESTONES])
                            for table in ("background_history_child", "background_history_sibling")])
    milestones = milestones[milestones["bghx_validity_flag"].isna()].drop_duplicates("subject_sp_id")

    df = (df.merge(medical, on="subject_sp_id", how="left")
          .merge(scq.drop(columns="scq_measure_validity_flag"), on="subject_sp_id", how="left")
          .merge(milestones.drop(columns="bghx_validity_flag"), on="subject_sp_id", how="left"))
    assert not df["subject_sp_id"].duplicated().any()
    # for children with a medical screening record, a blank diagnosis means "no"
    has_record = df["subject_sp_id"].isin(medical["subject_sp_id"])
    for col in DIAGNOSES:
        df[col] = df[col].astype(str).str.strip().isin(["1", "1.0"]).astype(int).where(has_record)
    return df


def test_family(df, family, measures):
    """Female - male difference, bootstrap CI and BH-FDR test for each measure x group."""
    rng = np.random.default_rng(0)
    rows = []
    for col in measures:
        for group in ("Siblings", "Probands"):
            values = df.loc[(df["group"] == group) & (df[col] != NOT_YET_REACHED), ["sex", col]].dropna()
            m = values.loc[values["sex"] == "Male", col].to_numpy(dtype=float)
            f = values.loc[values["sex"] == "Female", col].to_numpy(dtype=float)
            if len(m) < 5 or len(f) < 5:
                continue
            diff, lo, hi = bootstrap_ci(f, m, rng)
            if family == "diagnosis":
                p = fisher_exact([[m.sum(), len(m) - m.sum()], [f.sum(), len(f) - f.sum()]])[1]
            else:
                p = mannwhitneyu(m, f, alternative="two-sided").pvalue
            rows.append(dict(family=family, measure=col, group=group, n_male=len(m), n_female=len(f),
                             mean_male=m.mean(), mean_female=f.mean(), diff=diff, ci_lo=lo, ci_hi=hi, p=p))
    stats = pd.DataFrame(rows)
    stats["q"] = multipletests(stats["p"], method="fdr_bh")[1]
    return stats


def draw(axes):
    """Test every measure and draw those in axes ({measure: axis}); returns the statistics."""
    df = load_measures()
    tables = []
    for family, (measures, xlabel, male_label, female_label) in FAMILIES.items():
        stats = test_family(df, family, measures)
        for col in measures.keys() & axes.keys():
            rows = stats[stats["measure"] == col].assign(label=lambda t: t["group"],
                                                         color=lambda t: t["group"].map(GROUP_COLORS))
            plot_sex_differences(axes[col], rows, measures[col], xlabel, male_label, female_label)
        tables.append(stats)
    return pd.concat(tables)
