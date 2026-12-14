"""Unaffected siblings of the cohort's probands, aged 18 or younger at registration.

A sibling shares a family ID with a proband in the subtype labels, is not
autistic and was 18 years old or younger at registration, all according to
the SPARK registration table, and was sequenced (SPARK iWES or iWGS). Writes
one sample ID per line.
"""

import pandas as pd

import config
from genetics.reference import spark_metadata

MAX_AGE_MONTHS = 19 * 12  # before the 19th birthday


def main():
    probands = pd.read_csv(config.SUBTYPE_LABELS_PATH)["spid"]
    registration = pd.read_csv(config.release_path("individuals_registration"),
                               usecols=["subject_sp_id", "family_sf_id", "asd", "age_at_registration_months"])
    families = registration.loc[registration["subject_sp_id"].isin(probands), "family_sf_id"].dropna()
    age = registration["age_at_registration_months"]
    siblings = registration.loc[registration["family_sf_id"].isin(families) & (registration["asd"] == False)
                                & (age < MAX_AGE_MONTHS)
                                & registration["subject_sp_id"].isin(spark_metadata(["spid"])["spid"])
                                & ~registration["subject_sp_id"].isin(probands), "subject_sp_id"]
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    siblings.sort_values().to_csv(config.SIBLINGS_PATH, index=False, header=False)
    print(f"Wrote {len(siblings)} siblings to {config.SIBLINGS_PATH}")


if __name__ == "__main__":
    main()
