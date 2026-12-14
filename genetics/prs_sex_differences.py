"""Female vs male difference in polygenic scores, by group (Figure 4b, right).

Polygenic scores come from the GenoPred pipeline (best-performing p-value
threshold per trait) and are compared in individuals of European ancestry:
probands who report white race only, and the siblings in their families. For
each trait and group, Cohen's d (female - male, pooled SD) is tested with
Welch's t-test, with BH-FDR across all traits and groups.

Writes the statistics to config.PRS_SEX_DIFFERENCES_PATH.
"""

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

import config
from genetics.reference import spark_metadata

TRAITS = ["ASD", "ADHD", "EA", "IQ", "MDD", "Epilepsy"]


def cohens_d(female, male):
    """(female - male) / pooled SD, with Welch's t-test p-value."""
    pooled_sd = np.sqrt(((len(female) - 1) * female.var(ddof=1) + (len(male) - 1) * male.var(ddof=1))
                        / (len(female) + len(male) - 2))
    return (female.mean() - male.mean()) / pooled_sd, ttest_ind(female, male, equal_var=False).pvalue


def european_groups(subtypes, siblings):
    """spid -> group for European-ancestry probands and the siblings in their families."""
    registration = pd.read_csv(config.release_path("individuals_registration"),
                               usecols=["subject_sp_id", "race_white", "race_more_than_one_calc"])
    european = registration.loc[(registration["race_white"] == 1) & (registration["race_more_than_one_calc"] != 1),
                                "subject_sp_id"]
    probands = subtypes[subtypes.index.isin(european)]
    families = spark_metadata(["spid", "sfid"]).set_index("spid")["sfid"]
    siblings = siblings[siblings.map(families).isin(families.reindex(probands.index).dropna())]
    return pd.concat([probands.map(config.SUBTYPES), pd.Series("Siblings", index=siblings.values)])


def main():
    subtypes = pd.read_csv(config.SUBTYPE_LABELS_PATH).set_index("spid")["mixed_pred"]
    siblings = pd.read_csv(config.SIBLINGS_PATH, header=None)[0]
    groups = european_groups(subtypes, siblings)
    sex = pd.read_csv(config.release_path("individuals_registration"),
                      usecols=["subject_sp_id", "sex"]).set_index("subject_sp_id")["sex"]
    prs_files = pd.read_csv(config.PRS_DIR / "optimalPRSFiles.txt", sep="\t", index_col="label")["file"]

    rows = []
    for trait in TRAITS:
        scores = pd.read_csv(config.PRS_DIR / prs_files[trait], sep="\t", usecols=["IID", "SCORE1_AVG"])
        scores = scores.assign(group=scores["IID"].map(groups), sex=scores["IID"].map(sex)).dropna(subset=["group"])
        scores = pd.concat([scores, scores[scores["group"] != "Siblings"].assign(group="Probands")])
        for group in config.GROUPS:
            in_group = scores[scores["group"] == group]
            male = in_group.loc[in_group["sex"] == "Male", "SCORE1_AVG"]
            female = in_group.loc[in_group["sex"] == "Female", "SCORE1_AVG"]
            d, p = cohens_d(female, male)
            rows.append(dict(trait=trait, group=group, n_male=len(male), n_female=len(female),
                             d_female_minus_male=d, p=p))
    stats = pd.DataFrame(rows)
    stats["q"] = multipletests(stats["p"], method="fdr_bh")[1]
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    stats.to_csv(config.PRS_SEX_DIFFERENCES_PATH, index=False)
    print(f"Wrote {config.PRS_SEX_DIFFERENCES_PATH}")


if __name__ == "__main__":
    main()
