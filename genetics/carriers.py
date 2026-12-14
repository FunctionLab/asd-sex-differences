"""Carriers of rare damaging de novo and inherited variants, by gene set, group and sex.

A carrier has at least one high-confidence LoF (LOFTEE HC) or likely pathogenic
missense (AlphaMissense) autosomal variant in a gene of the set. Groups are the
probands' siblings, all probands and the probands of each subtype. De novo
denominators include every child Turner assessed without a coding DNV.

`python -m genetics.carriers` writes, for de novo and for rare inherited
variants, a pickle of {gene set: {group: (male flags, female flags)}} with one
0/1 carrier flag per person.
"""

import pickle

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm
from statsmodels.stats.multitest import multipletests

import config
from genetics.inherited_variants import LOF, MISSENSE, VEP_COLUMNS, cohort_vep_files
from genetics.reference import gene_sets, sample_sex

NONCODING = ["upstream_gene_variant", "downstream_gene_variant", "intron_variant", "5_prime_UTR_variant",
             "3_prime_UTR_variant", "non_coding_transcript_exon_variant"]
SEX_CHROMOSOMES = ["chrX", "chrY"]


def assign_groups(spids):
    """Sex and group (Siblings or the subtype name) of each spid, dropping anyone in neither group."""
    subtypes = pd.read_csv(config.SUBTYPE_LABELS_PATH).set_index("spid")["mixed_pred"].map(config.SUBTYPES)
    siblings = pd.read_csv(config.SIBLINGS_PATH, header=None)[0]
    people = pd.DataFrame({"spid": spids})
    people["sex"] = people["spid"].map(sample_sex())
    people["group"] = people["spid"].map(subtypes).where(~people["spid"].isin(siblings), "Siblings")
    return people.dropna(subset=["group"])


def carrier_flags(people, carriers_by_gene_set):
    """{gene set: {group: (male flags, female flags)}}, following the row order of people."""
    flags = {}
    for name, carriers in carriers_by_gene_set.items():
        is_carrier = people["spid"].isin(carriers).astype(int)
        flags[name] = {group: tuple(is_carrier[(people["group"] == group) & (people["sex"] == sex)].tolist()
                                    for sex in ("Male", "Female"))
                       for group in ["Siblings", *config.SUBTYPES.values()]}
        flags[name]["Probands"] = tuple(sum((flags[name][s][i] for s in config.SUBTYPES.values()), [])
                                        for i in (0, 1))
    return flags


def dnv_carriers():
    """Carrier flags for de novo variants, from the VEP annotations of Turner's calls."""
    dnvs = pd.concat([pd.read_csv(path, sep="\t", comment="#", header=None, names=VEP_COLUMNS,
                                  usecols=["Uploaded_variation", "Consequence", "Gene", "Extra"])
                      for path in config.DNV_VEP_PATHS.values()], ignore_index=True)
    dnvs = dnvs.drop_duplicates("Uploaded_variation").rename(columns={"Uploaded_variation": "id"})
    dnvs["Consequence"] = dnvs["Consequence"].str.split(",").str[0]
    dnvs = dnvs[~dnvs["id"].str.split("_").str[0].isin(SEX_CHROMOSOMES) & ~dnvs["Consequence"].isin(NONCODING)]
    with open(config.DNV_SAMPLES_PATH, "rb") as f:
        dnvs["spid"] = dnvs["id"].map(pickle.load(f))
    dnvs = dnvs.dropna(subset=["spid"])
    qualifying = dnvs[(dnvs["Consequence"].isin(LOF) & (dnvs["Extra"].str.extract(r"LoF=([^;]+)")[0] == "HC"))
                      | (dnvs["Consequence"].isin(MISSENSE)
                         & (dnvs["Extra"].str.extract(r"am_class=([^;]+)")[0] == "likely_pathogenic"))]

    # people with a coding DNV in spid order, then everyone assessed without one
    assessed = pd.read_csv(config.DNV_COUNTS_PATH, sep="\t")["SPID"]
    people = assign_groups([*sorted(set(dnvs["spid"])), *assessed[~assessed.isin(dnvs["spid"])]])
    return carrier_flags(people, {name: set(qualifying.loc[qualifying["Gene"].isin(genes), "spid"])
                                  for name, genes in gene_sets().items()})


def inherited_carriers():
    """Carrier flags for rare inherited variants, from the variant cache."""
    with open(config.INHERITED_CACHE_DIR / "_cohort_spids.pkl", "rb") as f:
        scanned = pickle.load(f)
    variants = duckdb.connect().execute(f"SELECT * FROM read_parquet('{config.INHERITED_CACHE_DIR}/*.parquet')").df()
    if not {spid for _, spid in cohort_vep_files()} <= set(scanned) or not set(variants["spid"]) <= set(scanned):
        raise ValueError(f"{config.INHERITED_CACHE_DIR} lacks cohort members or holds unlisted samples; "
                         "run `python -m genetics.inherited_variants cache`.")
    variants = variants[~variants["chrom"].isin(SEX_CHROMOSOMES)]
    people = assign_groups(scanned)
    return carrier_flags(people, {name: set(variants.loc[variants["gene"].isin(genes), "spid"])
                                  for name, genes in gene_sets().items()})


def sex_difference(female, male):
    """Fisher's exact p and log2 fold enrichment (female vs male) of carriers, with its 95% CI.

    0.5 is added to each cell of the 2x2 table (Haldane-Anscombe) so the ratio
    and its standard error are defined when a group has no carriers.
    """
    f, m = np.asarray(female), np.asarray(male)
    p = fisher_exact([[f.sum(), len(f) - f.sum()], [m.sum(), len(m) - m.sum()]])[1]
    a, b, c, d = f.sum() + 0.5, len(f) - f.sum() + 0.5, m.sum() + 0.5, len(m) - m.sum() + 0.5
    log2fe = np.log2((a / (a + b)) / (c / (c + d)))
    half_width = norm.ppf(0.975) * np.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d)) / np.log(2)
    return p, log2fe, log2fe - half_width, log2fe + half_width


def sex_difference_table(flags, names):
    """Female vs male carrier test for every group x gene set in names, with BH-FDR across all of them."""
    rows = []
    for group in config.GROUPS:
        for name in names:
            male, female = flags[name][group]
            p, log2fe, lo, hi = sex_difference(female, male)
            rows.append(dict(group=group, gene_set=name, n_male=len(male), n_female=len(female),
                             carriers_male=sum(male), carriers_female=sum(female),
                             log2fe_female_vs_male=log2fe, ci_lo=lo, ci_hi=hi, p=p))
    table = pd.DataFrame(rows)
    table["q"] = multipletests(table["p"], method="fdr_bh")[1]
    return table


def main():
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for path, flags in ((config.DNV_CARRIERS_PATH, dnv_carriers()), (config.INHERITED_CARRIERS_PATH,
                                                                      inherited_carriers())):
        with open(path, "wb") as f:
            pickle.dump(flags, f)
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
