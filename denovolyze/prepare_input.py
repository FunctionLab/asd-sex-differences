"""Prepare de novo variants of each subtype and sex for denovolyzeR (denovolyze/denovolyze.R).

Follows Turner et al. 2026: samples are the children in her cohort table
that passed QC, are not a removed identical twin and have a raw DNV count in
range (WES: at most 8; WGS: 40-150); DNVs are restricted to her high-confidence
exome footprint (regions where >= 90% of samples pass her coverage criteria).
Only probands with a subtype label are kept, whatever their autism status in
Turner's table, which predates some diagnoses. Consequences are mapped to
denovolyzeR's classes and genes to GENCODE symbols.

Writes to config.DENOVOLYZE_DIR: dnvs.csv (sex, subtype, gene, class),
sample_counts.csv (probands per sex and subtype, plus per sex across all
subtypes, with subtype "all"), gene_chrom_class.csv
(autosomal, PAR or non-PAR X/Y gene, for the sex-specific mutation rates) and
gene_sets.csv (gene set, gene symbol).
"""

import pickle

import numpy as np
import pandas as pd

import config
from genetics.inherited_variants import VEP_COLUMNS
from genetics.reference import gencode_genes

CONSEQUENCE_TO_CLASS = {
    "synonymous_variant": "syn", "missense_variant": "mis", "inframe_deletion": "mis", "inframe_insertion": "mis",
    "protein_altering_variant": "mis", "stop_gained": "non", "start_lost": "non", "transcript_ablation": "non",
    "stop_lost": "non", "splice_acceptor_variant": "splice", "splice_donor_variant": "splice",
    "frameshift_variant": "frameshift",
}
CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
WES_MAX_DNVS, WGS_MIN_DNVS, WGS_MAX_DNVS = 8, 40, 150
COVERAGE_PASS_FRACTION = 0.9
# subtype value of the sample_counts.csv rows that pool every subtype
ALL_PROBANDS = "all"
# hg38 pseudoautosomal regions (inclusive)
PAR = {"chrX": [(10_001, 2_781_479), (155_701_383, 156_030_895)],
       "chrY": [(10_001, 2_781_479), (56_887_903, 57_217_415)]}


def read_vep(call_set, columns):
    return pd.read_csv(config.DNV_VEP_PATHS[call_set], sep="\t", comment="#", header=None, names=VEP_COLUMNS,
                       usecols=columns)


def dnv_count_outliers(variant_samples):
    """Samples whose raw DNV count is out of Turner's range for their platform."""
    counts = {call_set: read_vep(call_set, ["Uploaded_variation"]).drop_duplicates()["Uploaded_variation"]
              .map(variant_samples).value_counts() for call_set in config.CALL_SETS}
    wgs = pd.concat([counts["SPARK_WGS"], counts["SSC_WGS"]])
    return set(counts["SPARK_WES"].index[counts["SPARK_WES"] > WES_MAX_DNVS]) | set(
        wgs.index[(wgs < WGS_MIN_DNVS) | (wgs > WGS_MAX_DNVS)])


def in_coverage_mask(dnvs):
    """Whether each DNV lies in an exome region where enough samples pass Turner's coverage criteria."""
    coverage = pd.read_csv(config.TURNER_COVERAGE_PATH, skiprows=1, encoding="latin1")
    coverage = coverage[coverage["frac_passing"] >= COVERAGE_PASS_FRACTION].sort_values("start")
    keep = np.zeros(len(dnvs), dtype=bool)
    for chrom, rows in dnvs.groupby("chrom").indices.items():
        regions = coverage[coverage["chrom"] == chrom]
        if regions.empty:
            continue
        position = dnvs["pos"].to_numpy()[rows]
        region = np.searchsorted(regions["start"].to_numpy(), position, side="right") - 1
        keep[rows] = (region >= 0) & (position <= regions["stop"].to_numpy()[np.maximum(region, 0)])
    return keep


def chrom_class(genes):
    """autosomal, par_x, nonpar_x, par_y or nonpar_y for each gene."""
    in_par = np.zeros(len(genes), dtype=bool)
    for chrom, regions in PAR.items():
        for start, end in regions:
            in_par |= (genes["chrom"] == chrom) & (genes["start"] <= end) & (genes["end"] >= start)
    suffix = genes["chrom"].map({"chrX": "_x", "chrY": "_y"})
    return np.where(suffix.isna(), "autosomal", np.where(in_par, "par", "nonpar") + suffix.fillna(""))


def main():
    with open(config.DNV_SAMPLES_PATH, "rb") as f:
        variant_samples = pickle.load(f)
    cohort = pd.read_csv(config.TURNER_COHORT_PATH, skiprows=1).rename(columns={"Child": "spid"})
    cohort = cohort[(cohort["Final_Platform"] != "FAILED_QC") & (cohort["Identical_Twin_To_Remove"] != "YES")
                    & ~cohort["spid"].isin(dnv_count_outliers(variant_samples))]
    subtypes = pd.read_csv(config.SUBTYPE_LABELS_PATH).set_index("spid")["mixed_pred"]
    probands = cohort.assign(sex=cohort["sex"].str.capitalize(), subtype=cohort["spid"].map(subtypes))
    probands = probands.dropna(subset=["sex", "subtype"]).astype({"subtype": int})

    dnvs = pd.concat([read_vep(c, ["Uploaded_variation", "Consequence", "Gene"]) for c in config.CALL_SETS])
    dnvs = dnvs.drop_duplicates("Uploaded_variation")
    dnvs["Consequence"] = dnvs["Consequence"].str.split(",").str[0]
    dnvs[["chrom", "pos"]] = dnvs["Uploaded_variation"].str.split("_", n=3, expand=True)[[0, 1]]
    dnvs = dnvs[dnvs["chrom"].isin(CHROMOSOMES)].astype({"pos": int})
    dnvs = dnvs[in_coverage_mask(dnvs)]
    genes = gencode_genes()
    dnvs = dnvs.assign(spid=dnvs["Uploaded_variation"].map(variant_samples),
                       gene=dnvs["Gene"].map(dict(zip(genes["gene_id"], genes["name"]))),
                       **{"class": dnvs["Consequence"].map(CONSEQUENCE_TO_CLASS)})
    dnvs = dnvs.merge(probands[["spid", "sex", "subtype"]], on="spid").dropna(subset=["gene", "class"])

    gene_sets = {
        "chrX": pd.read_csv(config.TURNER_NONPAR_X_GENES_PATH, skiprows=1, header=None)[0],
        "SFARI": pd.read_csv(config.TURNER_SFARI_GENES_PATH, skiprows=1, header=None)[0],
        "ASC": pd.read_csv(config.ASC_GENES_PATH)["Gene"],
        "LoF-Intolerant": pd.read_csv(config.LOF_INTOLERANT_GENES_PATH, sep="\t")["name"],
    }
    config.DENOVOLYZE_DIR.mkdir(parents=True, exist_ok=True)
    dnvs[["sex", "subtype", "gene", "class"]].to_csv(config.DENOVOLYZE_DIR / "dnvs.csv", index=False)
    counts = probands.groupby(["sex", "subtype"]).size().rename("n").reset_index()
    all_probands = probands.groupby("sex").size().rename("n").reset_index().assign(subtype=ALL_PROBANDS)
    pd.concat([counts, all_probands]).to_csv(config.DENOVOLYZE_DIR / "sample_counts.csv", index=False)
    pd.DataFrame({"ensembl_id": genes["gene_id"], "chrom_class": chrom_class(genes)}).drop_duplicates(
        "ensembl_id", keep="last").to_csv(config.DENOVOLYZE_DIR / "gene_chrom_class.csv", index=False)
    pd.concat([pd.DataFrame({"gene_set": name, "gene": genes_in_set}) for name, genes_in_set in gene_sets.items()]
              ).to_csv(config.DENOVOLYZE_DIR / "gene_sets.csv", index=False)
    print(f"Wrote {len(dnvs)} DNVs of {len(probands)} probands to {config.DENOVOLYZE_DIR}")


if __name__ == "__main__":
    main()
