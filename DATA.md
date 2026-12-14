# Data

This file lists every input the analyses read, where to obtain it and where
the code expects it. All locations are set in `config.py`.

## Access

SPARK and SSC data are available only to researchers approved by SFARI Base
(https://base.sfari.org), as required by the informed consents that
participants and their families signed. Inputs marked **controlled** below
cannot be redistributed. Neither can any file derived from them that contains
individual-level data. The fitted GFMM model and its feature categories
(Litman et al. 2025) are not distributed either.

## Setting up the paths

The placeholder paths (`/path/to/...`) at the top of `config.py` are the only
ones you need to set. Every other input path is built from them or points
into `data/`. Either edit them in `config.py`, or create a file
`config_local.py` next to it that assigns the same names (it is read after the
placeholders, and git ignores it):

```python
from pathlib import Path

SPARK_DIR = Path("/my/storage/SPARK")
SPARK_WGS_METADATA_PATH = Path("/my/storage/SPARK/iWGS_v1.1/mastertables/SPARK.iWGS_v1.1.mastertable.2023_03.tsv")
TURNER_DIR = Path("/my/storage/turner_2026")
GENCODE_GTF_PATH = Path("/my/storage/gencode.v47.basic.annotation.gtf")
FEATURE_CATEGORIES_PATH = Path("/my/storage/gfmm_feature_categories.csv")
INHERITED_VEP_DIR = Path("/my/storage/inherited_vep_annotations")
DNV_DIR = Path("/my/scratch/dnv_annotations")
DATA_DIR = Path("/my/scratch/asd_sex_differences")
```

`DNV_DIR` and `DATA_DIR` are writable working directories. The scripts write
individual-level files there (de novo VCFs, carrier tables, class labels), so
keep both outside the repository. Only the summary statistics in `figures/`
are meant to be shared.

## Inputs not in this repository

| Input | Access | Source | Expected location (`config.py`) |
|---|---|---|---|
| SPARK phenotype data release 2026-06-25: tables `basic_medical_screening`, `cbcl_6_18`, `core_descriptive_variables`, `individuals_registration`, `rbsr`, `scq`, `vineland-3` | controlled | SFARI Base | `SPARK_DIR/SPARKDataRelease_2026-06-25/<table>-2026-06-25.csv` |
| SPARK iWES v3 sample metadata (2024_08) | controlled | SFARI Base | `SPARK_DIR/Mastertables/SPARK.iWES_v3.2024_08.sample_metadata.tsv` |
| SPARK iWGS v1.1 master table (2023_03) | controlled | SFARI Base | `SPARK_WGS_METADATA_PATH` |
| Fitted GFMM model, feature map and value map (Litman et al. 2025) | not distributed | Litman et al. 2025 | `SPARK_DIR/classifier/gfmm_fiml/` (`GFMM_fitted_model.pkl`, `feature_map.csv`, `value_map.json`) |
| GFMM feature categories: a CSV with one row per GFMM feature and columns `feature` and `feature_category` | not distributed | Litman et al. 2025 | `FEATURE_CATEGORIES_PATH` |
| Polygenic scores (GenoPred) for ASD, ADHD, EA, IQ, MDD and epilepsy: `optimalPRSFiles.txt` (columns `label`, `file`) and the `.sscore` files it lists | controlled (computed from SPARK genotypes) | GenoPred pipeline run on SPARK genotypes | `SPARK_DIR/PRS/GenoPred/pipeline/` |
| De novo variant calls (`Turner_{SPARK_WES,SPARK_WGS,SSC_WGS}_DNVs_HATFLEX_SNOW.csv`) and assessed cohort (`Turner_cohort.csv`) | controlled | Turner et al. 2026 | `TURNER_DIR/` |
| Per-sample VEP annotations of inherited variants, one `<SPID>.*.vcf` file per individual | controlled (derived from SPARK iWES) | 2024 variant-calling pipeline of the asd-pheno-classes repository (Litman et al. 2025) | `INHERITED_VEP_DIR/` |
| GENCODE v47 basic annotation (GRCh38) | public, ~1 GB | https://www.gencodegenes.org/human/release_47.html | `GENCODE_GTF_PATH` |
| gnomAD v4.1 exome sites | public | read directly from `gs://gcp-public-data--gnomad/release/4.1/ht/exomes/` by `python -m genetics.inherited_variants gnomad` | no setup; output written to `DATA_DIR` |
| AlphaMissense hg38 scores (`AlphaMissense_hg38.tsv.gz`) | public, ~700 MB | https://zenodo.org/records/8208688 | `ALPHAMISSENSE` in `slurm/annotate_dnvs.slurm` |
| Ensembl VEP 111 with GRCh38 cache, LOFTEE (v1.0.4_GRCh38) and its `human_ancestor.fa.gz` | public | https://github.com/Ensembl/ensembl-vep, https://github.com/konradjk/loftee | `TOOLS` in `slurm/annotate_dnvs.slurm` |

## Inputs in `data/`

These inputs are public and small, so they are part of the repository.

| File | Contents | Source | `config.py` name |
|---|---|---|---|
| `data/gene_sets/Constrained_PLIScoreOver0.9.bed` | 3,138 LoF-intolerant genes (pLI > 0.9), with GENCODE gene coordinates | ExAC release 0.3 gene constraint table (Lek et al. 2016) | `LOF_INTOLERANT_GENES_PATH` |
| `data/gene_sets/ASC_GeneList_12082026.txt` | 253 autism-associated genes (FDR < 0.001), with Ensembl ID, chromosome, total Bayes factor, FDR, cluster and whether the gene is among the Fu et al. 2022 genes (`Fu2022`) | Satterstrom et al. 2026 (preprint) | `ASC_GENES_PATH` |
| `data/turner_2026/turner_sfari_genes.csv` | SFARI genes, Table S17 of Turner et al. 2026 | Turner et al. 2026 | `TURNER_SFARI_GENES_PATH` |
| `data/turner_2026/turner_non_par_x_gene_list.csv` | Non-PAR genes on the X chromosome, Table S12 of Turner et al. 2026 | Turner et al. 2026 | `TURNER_NONPAR_X_GENES_PATH` |
| `data/turner_2026/turner_exome_coverage_info.csv` | Fraction of individuals passing the depth filter per exome interval, Table S6 of Turner et al. 2026 | Turner et al. 2026 | `TURNER_COVERAGE_PATH` |

## Files the scripts write

`config.py` lists every file the scripts write, next to the script that
writes it. All are written under `DNV_DIR`, `DATA_DIR` or `figures/`.
