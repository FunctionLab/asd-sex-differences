"""Prepare Turner et al. 2026 de novo variant calls for annotation and analysis.

Writes, for each call set (SPARK WES, SPARK WGS, SSC WGS), a VCF of its unique
variants for VEP (slurm/annotate_dnvs.slurm), with the variant key
chrom_pos_ref_alt as ID. Also writes the map from variant key to the sample
carrying it, keeping only variants carried by a single sample, and the number
of such variants per sample. The counts include every child Turner assessed
without a DNV (passing QC, not a removed identical twin) with a count of 0, so
they are not dropped from denominators.
"""

import pickle

import pandas as pd

import config

CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
COLUMNS = {"sample": "spid", "chromosome": "chrom", "genomic_position": "pos",
           "reference_allele": "ref", "alternate_allele": "alt"}


def read_dnvs(path):
    """One row per DNV call: sample, chrom, pos, ref, alt and the variant key."""
    dnvs = pd.read_csv(path, skiprows=1, dtype=str, usecols=list(COLUMNS)).rename(columns=COLUMNS)
    dnvs = dnvs.apply(lambda col: col.str.strip()).dropna()
    dnvs = dnvs[(dnvs != "").all(axis=1)]
    dnvs[["ref", "alt"]] = dnvs[["ref", "alt"]].apply(lambda col: col.str.upper())
    dnvs["id"] = dnvs["chrom"] + "_" + dnvs["pos"] + "_" + dnvs["ref"] + "_" + dnvs["alt"]
    return dnvs


def write_vcf(dnvs, path):
    """Write unique variants sorted by contig and position as a minimal VCF."""
    variants = dnvs.drop_duplicates("id").assign(pos=lambda t: t["pos"].astype(int))
    variants = variants.sort_values(["chrom", "pos"], key=lambda col: col.map(
        {c: i for i, c in enumerate(CONTIGS)}) if col.name == "chrom" else col, kind="stable")
    header = ["##fileformat=VCFv4.2", *(f"##contig=<ID={c}>" for c in CONTIGS),
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    body = (variants["chrom"] + "\t" + variants["pos"].astype(str) + "\t" + variants["id"] + "\t"
            + variants["ref"] + "\t" + variants["alt"] + "\t.\t.\t.")
    path.write_text("\n".join([*header, *body]) + "\n")
    print(f"Wrote {len(variants)} variants to {path}")


def main():
    calls = []
    for call_set, path in config.TURNER_DNV_PATHS.items():
        dnvs = read_dnvs(path)
        write_vcf(dnvs, config.DNV_VCF_PATHS[call_set])
        calls.append(dnvs)
    calls = pd.concat(calls)

    singletons = calls[~calls["id"].duplicated(keep=False)]
    with open(config.DNV_SAMPLES_PATH, "wb") as f:
        pickle.dump(dict(zip(singletons["id"], singletons["spid"])), f)

    cohort = pd.read_csv(config.TURNER_COHORT_PATH, skiprows=1, dtype=str)
    assessed = cohort.loc[(cohort["Final_Platform"] != "FAILED_QC") & (cohort["Identical_Twin_To_Remove"] != "YES"),
                          "Child"].str.strip()
    counts = singletons["spid"].value_counts().reindex(calls["spid"].unique(), fill_value=0)
    counts = pd.concat([counts, pd.Series(0, index=assessed[~assessed.isin(counts.index)].unique())])
    counts.rename_axis("SPID").rename("count").reset_index().to_csv(config.DNV_COUNTS_PATH, sep="\t", index=False)
    print(f"Wrote {len(singletons)} singleton DNVs and counts for {len(counts)} samples")


if __name__ == "__main__":
    main()
