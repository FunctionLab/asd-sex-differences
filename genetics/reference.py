"""Sample metadata, gene sets and gene annotations shared by the genetic analyses."""

import re

import pandas as pd

import config


def spark_metadata(columns):
    """SPARK iWES and iWGS sample metadata; iWES wins for samples in both.

    iWGS codes sex and ASD status as 1/2; both are recoded to iWES's Male/Female and False/True.
    """
    wes = pd.read_csv(config.SPARK_WES_METADATA_PATH, sep="\t", usecols=columns)
    wgs = pd.read_csv(config.SPARK_WGS_METADATA_PATH, sep="\t", usecols=columns)
    if "asd" in columns:
        wgs["asd"] = wgs["asd"].map({1: False, 2: True})
    if "sex" in columns:
        wgs["sex"] = wgs["sex"].map({1: "Male", 2: "Female"})
    return pd.concat([wes, wgs[~wgs["spid"].isin(wes["spid"])]], ignore_index=True)


def sample_sex():
    """Sample ID -> Male/Female, from the SPARK metadata, else from Turner et al. 2026's cohort table."""
    spark = spark_metadata(["spid", "sex"])
    sex = dict(zip(spark["spid"], spark["sex"]))
    turner = pd.read_csv(config.TURNER_COHORT_PATH, skiprows=1, dtype=str)
    for spid, turner_sex in zip(turner["Child"].str.strip(), turner["sex"]):
        if pd.isna(sex.get(spid)) and isinstance(turner_sex, str):
            sex[spid] = turner_sex.strip().capitalize()
    return sex


def gencode_genes():
    """Genes of the GENCODE annotation: unversioned Ensembl ID, symbol, chromosome, start and end."""
    rows = []
    with open(config.GENCODE_GTF_PATH) as gtf:
        for line in gtf:
            fields = line.split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            gene_id = re.search(r'gene_id "([^"]+)"', fields[8])
            name = re.search(r'gene_name "([^"]+)"', fields[8])
            if gene_id and name:
                rows.append((gene_id.group(1).split(".")[0], name.group(1), fields[0], int(fields[3]), int(fields[4])))
    return pd.DataFrame(rows, columns=["gene_id", "name", "chrom", "start", "end"])


def gene_sets():
    """Gene set name -> Ensembl IDs, for all genes and the LoF-intolerant, SFARI and ASC genes."""
    genes = gencode_genes()
    symbol_to_ids = genes.groupby("name")["gene_id"].apply(set)

    def to_ids(symbols):
        return set().union(*(symbol_to_ids[s] for s in symbols if s in symbol_to_ids.index))

    return {
        "All genes": set(genes["gene_id"]),
        "LoF-intolerant genes": to_ids(pd.read_csv(config.LOF_INTOLERANT_GENES_PATH, sep="\t")["name"]),
        "SFARI genes": to_ids(pd.read_csv(config.TURNER_SFARI_GENES_PATH, skiprows=1, header=None)[0]),
        "ASC genes": set(pd.read_csv(config.ASC_GENES_PATH)["Gene_ID"]),
    }
