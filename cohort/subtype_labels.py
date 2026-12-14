"""Subtype labels of SPARK probands aged 18 or younger at their SCQ and at registration.

Each proband is assigned to one of the four subtypes by the published GFMM
(general finite mixture model), without refitting: the fitted StepMix model
scores the proband's 238 SCQ, RBS-R, CBCL 6-18 and background history items,
marginalising over unanswered items, with sex and age at SCQ evaluation as
covariates of the class prior. A proband is scored when they were 18 years old
or younger both at their SCQ and at SPARK registration, and answered at least
half of the items of each of the four instruments.

Writes the labels (spid, mixed_pred) and the scored feature matrix (spid and
the 238 features). Needs StepMix (the `spark` conda environment).
"""

import json

import joblib
import numpy as np
import pandas as pd
from stepmix.stepmix import StepMix

import config

MAX_AGE = 18
MIN_ITEMS_ANSWERED = 0.5
# model component -> subtype code in config.SUBTYPES, identified by matching the
# component sizes of the original cohort to the published subtype sizes
COMPONENT_TO_SUBTYPE = {0: 0, 1: 2, 2: 3, 3: 1}


def load_model():
    """The fitted GFMM with missing-data emissions, so unanswered items are marginalised."""
    fitted = joblib.load(config.GFMM_MODEL_PATH)
    measurement = {name: {"model": f"{name}_nan", "n_columns": block["n_columns"]}
                   for name, block in fitted.measurement.items()}
    model = StepMix(n_components=fitted.n_components, measurement=measurement, structural="covariate",
                    n_steps=1, n_init=1, random_state=0, max_iter=1, progress_bar=0)
    # StepMix builds its parameter arrays on fit; one iteration on random data is enough to set them
    rng = np.random.default_rng(0)
    n_features = sum(block["n_columns"] for block in measurement.values())
    dummy = rng.integers(0, 2, (8, n_features)) + rng.normal(0, 0.05, (8, n_features))
    model.fit(dummy, rng.normal(0, 1, (8, 2)))
    model.set_parameters(fitted.get_parameters())
    return model


def assemble_features(spids):
    """The model's features for spids, in fit order: each child's most complete row of each instrument."""
    feature_map = pd.read_csv(config.GFMM_FEATURE_MAP_PATH)
    feature_map = feature_map[feature_map["role"] == "feature"].sort_values("order")
    columns = {}
    for source, rows in feature_map.groupby("source_file", sort=False):
        table = pd.read_csv(config.release_path(source.split("-20")[0]),
                            usecols=["subject_sp_id", *rows["source_column"]], low_memory=False)
        table["_n"] = table[rows["source_column"]].notna().sum(axis=1)
        table = table.sort_values("_n", ascending=False).drop_duplicates("subject_sp_id").set_index("subject_sp_id")
        columns.update({row.feature: table[row.source_column] for row in rows.itertuples()})
    features = pd.DataFrame(columns)[feature_map["feature"]].reindex(pd.Index(spids, name="spid"))
    with open(config.GFMM_VALUE_MAP_PATH) as f:
        for feature, coding in json.load(f).items():
            features[feature] = features[feature].astype(str).map(coding)
    instruments = feature_map.set_index("feature")["source_file"].str.split("-20").str[0]
    return features.apply(pd.to_numeric, errors="coerce"), instruments


def score(scq):
    """Subtype posteriors and features of the children in scq who answered enough of every instrument.

    scq is indexed by spid and holds each child's sex and age at SCQ evaluation.
    """
    features, instruments = assemble_features(scq.index)
    answered = features.notna().T.groupby(instruments).mean().T
    features = features[(answered >= MIN_ITEMS_ANSWERED).all(axis=1)]
    covariates = np.column_stack([scq.loc[features.index, "sex"].map({"Male": 1, "Female": 0}),
                                  scq.loc[features.index, "age_at_eval_years"]]).astype(float)
    return load_model().predict_proba(features.to_numpy(), covariates), features


def main():
    probands = pd.read_csv(config.release_path("individuals_registration"),
                           usecols=["subject_sp_id", "asd", "age_at_registration_months"])
    probands = probands[(probands["asd"] == True)
                        & (probands["age_at_registration_months"] < (MAX_AGE + 1) * 12)]
    scq = pd.read_csv(config.release_path("scq"), usecols=["subject_sp_id", "sex", "age_at_eval_years"])
    scq = scq[scq["subject_sp_id"].isin(probands["subject_sp_id"])
              & (scq["age_at_eval_years"] <= MAX_AGE)].set_index("subject_sp_id")

    posteriors, features = score(scq)
    labels = pd.DataFrame({"spid": features.index,
                           "mixed_pred": pd.Series(posteriors.argmax(axis=1)).map(COMPONENT_TO_SUBTYPE)})
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    labels.to_csv(config.SUBTYPE_LABELS_PATH, index=False)
    features.reset_index().to_csv(config.SUBTYPE_FEATURES_PATH, index=False)
    print(f"Wrote {len(labels)} labels to {config.SUBTYPE_LABELS_PATH}")
    print(labels["mixed_pred"].map(config.SUBTYPES).value_counts())


if __name__ == "__main__":
    main()
