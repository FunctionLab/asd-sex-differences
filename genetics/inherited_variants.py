"""Rare damaging inherited variants of every cohort member, cached for analysis.

`python -m genetics.inherited_variants gnomad` exports gnomAD v4.1 exome
variants with allele frequency < 1% (needs Hail with access to the public
gnomAD bucket) and converts them to Parquet.

`python -m genetics.inherited_variants cache` scans the per-sample VEP files of
every proband and sibling in the cohort not yet in the cache and keeps rare
high-confidence LoF (LOFTEE HC) and likely pathogenic missense (AlphaMissense)
variants: one row of (spid, chrom, pos, gene, variant_class) per variant, in
Parquet parts of up to 1,000 samples, plus the list of samples scanned.
Scanning thousands of files on shared storage is I/O-bound, which is why each
sample is scanned once here rather than by every analysis.
"""

import pickle
import sys

import duckdb
import pandas as pd

import config

VEP_COLUMNS = ["Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type", "Consequence",
               "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons", "Existing_variation",
               "Extra"]
LOF = ["stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost",
       "stop_lost", "transcript_ablation"]
MISSENSE = ["missense_variant", "inframe_deletion", "inframe_insertion", "protein_altering_variant"]


def sql_list(values):
    return ", ".join(f"'{v}'" for v in values)


def export_gnomad_rare_variants():
    """Write gnomAD v4.1 exome variants with AF < 1%, keyed chrom_pos_ref_alt as in the VEP files."""
    import hail as hl

    hl.init()
    gnomad = hl.read_table("gs://gcp-public-data--gnomad/release/4.1/ht/exomes/gnomad.exomes.v4.1.sites.ht")
    rare = gnomad.filter(gnomad.freq[0].AF < 0.01)
    rare = rare.annotate(variant_id=hl.str(rare.locus.contig) + "_" + hl.str(rare.locus.position) + "_"
                         + rare.alleles[0] + "_" + rare.alleles[1])
    rare.select("variant_id", AF=rare.freq[0].AF).key_by("variant_id").export(str(config.GNOMAD_RARE_AF_PATH))
    hl.stop()
    duckdb.connect().execute(f"""
        COPY (SELECT variant_id, AF FROM read_csv('{config.GNOMAD_RARE_AF_PATH}', delim='\t', header=true,
                                                  compression='gzip'))
        TO '{config.GNOMAD_RARE_AF_PARQUET_PATH}' (FORMAT PARQUET)""")


def cohort_vep_files():
    """(path, spid) of every cohort member's inherited VEP file, sorted by path."""
    cohort = (set(pd.read_csv(config.SUBTYPE_LABELS_PATH)["spid"])
              | set(pd.read_csv(config.SIBLINGS_PATH, header=None)[0]))
    paths = sorted(str(p) for p in config.INHERITED_VEP_DIR.glob("*.vcf"))
    return [(p, p.split("/")[-1].split(".")[0]) for p in paths if p.split("/")[-1].split(".")[0] in cohort]


def build_cache(batch_size=1000):
    """Add the rare damaging variants of every cohort member not yet in the cache to the cache directory."""
    config.INHERITED_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest = config.INHERITED_CACHE_DIR / "_cohort_spids.pkl"
    scanned = set(pickle.load(open(manifest, "rb"))) if manifest.exists() else set()
    files = [(path, spid) for path, spid in cohort_vep_files() if spid not in scanned]
    columns = ", ".join(f"'{c}': 'VARCHAR'" for c in VEP_COLUMNS)
    con = duckdb.connect()
    for start in range(0, len(files), batch_size):
        batch = sql_list(path for path, _ in files[start:start + batch_size])
        # numbered after the samples already scanned, so new parts never overwrite existing ones
        part = config.INHERITED_CACHE_DIR / f"part_{len(scanned) + start:07d}.parquet"
        con.execute(f"""
            COPY (
                WITH raw AS (
                    SELECT filename, Uploaded_variation, Location, Gene,
                           split_part(Consequence, ',', 1) AS first_consequence,
                           regexp_extract(Extra, 'LoF=([^;]+)', 1) AS lof_flag,
                           regexp_extract(Extra, 'am_class=([^;]+)', 1) AS am_class
                    FROM read_csv([{batch}], delim='\t', header=false, comment='#', auto_detect=false,
                                  filename=true, columns={{{columns}}})
                    WHERE split_part(Consequence, ',', 1) IN ({sql_list(LOF + MISSENSE)})
                )
                SELECT regexp_extract(raw.filename, '([^/.]+)\\.', 1) AS spid,
                       regexp_extract(raw.Location, '^(chr[^:]+)', 1) AS chrom,
                       CAST(regexp_extract(raw.Location, ':(\\d+)', 1) AS BIGINT) AS pos,
                       raw.Gene AS gene,
                       CASE WHEN raw.first_consequence IN ({sql_list(LOF)}) THEN 'lof' ELSE 'missense' END
                           AS variant_class
                FROM raw
                JOIN read_parquet('{config.GNOMAD_RARE_AF_PARQUET_PATH}') af ON raw.Uploaded_variation = af.variant_id
                WHERE (raw.first_consequence IN ({sql_list(LOF)}) AND raw.lof_flag = 'HC')
                   OR (raw.first_consequence IN ({sql_list(MISSENSE)}) AND raw.am_class = 'likely_pathogenic')
            ) TO '{part}' (FORMAT PARQUET)""")
        print(f"Wrote {part} ({min(start + batch_size, len(files))}/{len(files)} files)")
    with open(manifest, "wb") as f:
        pickle.dump(sorted(scanned | {spid for _, spid in files}), f)


if __name__ == "__main__":
    {"gnomad": export_gnomad_rare_variants, "cache": build_cache}[sys.argv[1]]()
