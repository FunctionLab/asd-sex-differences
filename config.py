"""Paths and constants shared by every analysis.

Inputs that cannot be shared (most are controlled access, see DATA.md) are read
from the placeholder locations below. Point them at your copies, either here or
in a file config_local.py next to this one (ignored by git) that assigns the
same names. Small public inputs are kept in data/. Every file this repository
writes is listed here, next to the script that writes it.
"""

from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent
FIGURE_DIR = REPO_DIR / "figures"
REPO_DATA_DIR = REPO_DIR / "data"

# Placeholders: inputs that are not in this repository (see DATA.md)
SPARK_DIR = Path("/path/to/SPARK")  # SPARK phenotype release, sequencing metadata, GFMM model, PRS
SPARK_WGS_METADATA_PATH = Path("/path/to/SPARK/iWGS_v1.1/mastertables/SPARK.iWGS_v1.1.mastertable.2023_03.tsv")
TURNER_DIR = Path("/path/to/turner_2026")  # Turner et al. 2026 de novo variant calls and assessed cohort
GENCODE_GTF_PATH = Path("/path/to/gencode.v47.basic.annotation.gtf")
FEATURE_CATEGORIES_PATH = Path("/path/to/gfmm_feature_categories.csv")  # GFMM features and their categories
INHERITED_VEP_DIR = Path("/path/to/inherited_vep_annotations")  # per-sample VEP annotations of inherited variants
# Writable directories for derived, individual-level files: keep them outside the repository
DNV_DIR = Path("/path/to/dnv_annotations")  # genetics/prepare_dnvs.py, slurm/annotate_dnvs.slurm
DATA_DIR = Path("/path/to/analysis_data")  # everything else this repository writes, except figures

try:
    from config_local import *  # noqa: F401,F403  (local paths, ignored by git)
except ImportError:
    pass

# SPARK phenotype release and the fitted GFMM subtype model (Litman et al. 2025)
RELEASE = "2026-06-25"
GFMM_DIR = SPARK_DIR / "classifier/gfmm_fiml"
GFMM_MODEL_PATH = GFMM_DIR / "GFMM_fitted_model.pkl"
GFMM_FEATURE_MAP_PATH = GFMM_DIR / "feature_map.csv"
GFMM_VALUE_MAP_PATH = GFMM_DIR / "value_map.json"


def release_path(table):
    """Path to one table of the SPARK phenotype release."""
    return SPARK_DIR / f"SPARKDataRelease_{RELEASE}" / f"{table}-{RELEASE}.csv"


# Sequencing metadata
SPARK_WES_METADATA_PATH = SPARK_DIR / "Mastertables/SPARK.iWES_v3.2024_08.sample_metadata.tsv"

# Turner et al. 2026: de novo variant calls and assessed cohort (controlled access),
# exome coverage and gene lists (supplementary tables S6, S12 and S17, in data/)
CALL_SETS = ["SPARK_WES", "SPARK_WGS", "SSC_WGS"]
TURNER_DNV_PATHS = {c: TURNER_DIR / f"Turner_{c}_DNVs_HATFLEX_SNOW.csv" for c in CALL_SETS}
TURNER_COHORT_PATH = TURNER_DIR / "Turner_cohort.csv"
TURNER_COVERAGE_PATH = REPO_DATA_DIR / "turner_2026/turner_exome_coverage_info.csv"
TURNER_NONPAR_X_GENES_PATH = REPO_DATA_DIR / "turner_2026/turner_non_par_x_gene_list.csv"
TURNER_SFARI_GENES_PATH = REPO_DATA_DIR / "turner_2026/turner_sfari_genes.csv"

# Gene sets
GENE_SET_DIR = REPO_DATA_DIR / "gene_sets"
LOF_INTOLERANT_GENES_PATH = GENE_SET_DIR / "Constrained_PLIScoreOver0.9.bed"
ASC_GENES_PATH = GENE_SET_DIR / "ASC_GeneList_12082026.txt"

# De novo variants: VCFs for VEP and variant -> sample map (genetics/prepare_dnvs.py),
# VEP annotations (slurm/annotate_dnvs.slurm)
DNV_VCF_PATHS = {c: DNV_DIR / f"Turner_{c}_DNVs_HATFLEX_SNOW.vcf" for c in CALL_SETS}
DNV_VEP_PATHS = {c: DNV_DIR / f"VEP_most_severe_consequence_Turner_{c}_DNVs_HATFLEX_SNOW.vcf" for c in CALL_SETS}
DNV_SAMPLES_PATH = DATA_DIR / "var_to_spid_Turner_SPARK_SSC_WES_WGS_HATFLEX_SNOW.pkl"
DNV_COUNTS_PATH = DATA_DIR / "SPID_to_DNV_count_Turner_SPARK_SSC_WES_WGS_HATFLEX_SNOW.txt"

# Inherited variants: per-sample VEP annotations (INHERITED_VEP_DIR) from the 2024 calling
# pipeline (asd-pheno-classes), gnomAD allele frequencies and variant cache (genetics/inherited_variants.py)
GNOMAD_RARE_AF_PATH = DATA_DIR / "rare_variants_fixed.tsv.bgz"
GNOMAD_RARE_AF_PARQUET_PATH = DATA_DIR / "rare_variants_fixed.parquet"
INHERITED_CACHE_DIR = DATA_DIR / "inherited_variant_cache"

# Polygenic scores (GenoPred pipeline)
PRS_DIR = SPARK_DIR / "PRS/GenoPred/pipeline"

# Analysis outputs
OUTPUT_DIR = DATA_DIR / "pipeline"
SUBTYPE_LABELS_PATH = OUTPUT_DIR / "subtype_labels.csv"  # cohort/subtype_labels.py
SUBTYPE_FEATURES_PATH = OUTPUT_DIR / "subtype_features.csv"  # cohort/subtype_labels.py
SIBLINGS_PATH = OUTPUT_DIR / "siblings.txt"  # cohort/siblings.py
DNV_CARRIERS_PATH = OUTPUT_DIR / "dnv_carriers.pkl"  # genetics/carriers.py
INHERITED_CARRIERS_PATH = OUTPUT_DIR / "inherited_carriers.pkl"  # genetics/carriers.py
PRS_SEX_DIFFERENCES_PATH = OUTPUT_DIR / "prs_sex_differences.csv"  # genetics/prs_sex_differences.py
DENOVOLYZE_DIR = OUTPUT_DIR / "denovolyze"  # denovolyze/prepare_input.py, denovolyze/denovolyze.R

# Display
SUBTYPES = {0: "Moderate challenges", 1: "Broadly affected", 2: "Social/behavioral", 3: "Mixed ASD with DD"}
GROUPS = ["Siblings", "Probands", *SUBTYPES.values()]
SEX_COLORS = {"Male": "#06948E", "Female": "#825CA6"}
SUBTYPE_COLORS = dict(zip(SUBTYPES.values(), ["#FBB040", "#EE2A7B", "#39B54A", "#27AAE1"]))
GROUP_COLORS = {"Siblings": "dimgray", "Probands": "black", **SUBTYPE_COLORS}
