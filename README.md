# Phenotypic heterogeneity shapes detection of sex differences in autism

## Abstract

Autism is diagnosed three to four times more often in males than in females, yet the mechanisms underlying this sex ratio remain controversial. A higher burden of damaging de novo variants in autistic females is widely interpreted as evidence of biological protection. Here, we show that whether this genetic signature is detected depends on the cohort’s phenotypic composition, challenging its interpretation as evidence of general biological protection in females. Using four recently established multidimensional phenotypic classes of autism in a cohort of 21,929 autistic children, we examine sex differences in clinical presentation, age at diagnosis and de novo, rare inherited, and common genetic variation. We find that the female excess of damaging de novo variants is completely absent in one class where both sexes carry a high de novo burden but reaches significance in two classes. We demonstrate that in fixed-size resampled cohorts, changing class composition alters the probability of detecting a significant female excess by more than fivefold. These findings establish phenotypic composition as a determinant of the genetic evidence used to interpret sex differences in autism.

## Cohort

- **Probands:** SPARK probands who were 18 years old or younger at their SCQ
  and at registration, and answered all items of each of the four instruments the
  GFMM model uses (SCQ, RBS-R, CBCL 6–18, background history). The published
  GFMM assigns each proband to a class without refitting (`cohort/subtype_labels.py`).
- **Siblings:** unaffected SPARK siblings of those probands, 18 years old or
  younger at registration (`cohort/siblings.py`).

## Layout

```
config.py         every input and output path, class names and colors
plotting.py       figure helpers shared by the figure scripts
cohort/           class labels and sibling list
phenotypes/       phenotype figures
genetics/         de novo, inherited and polygenic analyses and figures
denovolyze/       denovolyzeR enrichment analysis and figure
slurm/            example batch jobs
data/             small public inputs (gene sets, Turner et al. 2026 tables)
figures/          figures and the statistics behind them (written by the scripts)
DATA.md           every input, where to obtain it and where the code expects it
requirements.yml  conda environment for the Python steps
```

## Environment

The Python steps run in one conda environment, pinned to the versions the
published figures were produced with:

```
conda env create -f requirements.yml
conda activate asd-sex-differences
```

Other software:

- R 4.4.2 with denovolyzeR 0.2.0 and dplyr 1.1.4 (`denovolyze/denovolyze.R`).
- Ensembl VEP 111 with the GRCh38 cache, the LOFTEE plugin (v1.0.4_GRCh38) and
  AlphaMissense hg38 scores (`slurm/annotate_dnvs.slurm`, run once).
- Hail 0.2.131 and Java (`genetics.inherited_variants gnomad`, run once). Hail
  requires pandas >= 2, so install it in a separate environment
  (`pip install hail==0.2.131`); no other step imports it.

## Inputs

Most inputs are controlled-access SFARI data and are not part of this
repository. `DATA.md` lists every input and how to obtain it. Point the
placeholder paths (`/path/to/...`) at the top of `config.py` at your copies,
either there or in a file `config_local.py` next to it that assigns the same
names (ignored by git). Small public inputs are in `data/` and need no setup.

## Running

Run every step from the repository root as a module, for example
`python -m phenotypes.global_sex_differences`; `python phenotypes/global_sex_differences.py`
fails because it cannot find `config.py`. `slurm/run_analyses.slurm` runs all
steps in order, in about two minutes. The scripts in `slurm/` are examples
written for the Flatiron Institute cluster: adapt their resources, module
loads and tool locations to your system.

1. `python -m cohort.subtype_labels`: assigns each proband to a class with the
   fitted GFMM model (needs StepMix). Writes
   `config.SUBTYPE_LABELS_PATH`, which every later step reads.
2. `cohort.siblings`
3. `genetics.inherited_variants cache`: adds the rare damaging inherited
   variants of any cohort member not yet in the cache (move the cache directory
   aside to rebuild it from scratch)
4. `genetics.carriers`, `genetics.prs_sex_differences`
5. `denovolyze.prepare_input`, then `Rscript denovolyze/denovolyze.R <config.DENOVOLYZE_DIR>`
   (needs R with denovolyzeR)
6. the figure scripts

Two inputs are built once and only rebuilt when their sources change:

- `slurm/annotate_dnvs.slurm`: Turner et al. 2026 DNV calls to VCF, then VEP
  (LOFTEE, AlphaMissense).
- `python -m genetics.inherited_variants gnomad`: gnomAD v4.1 exome variants with
  allele frequency < 1%, which the inherited-variant cache joins against (needs
  Hail with access to the public gnomAD Google Cloud bucket).

### **Data Availability Statement**

In order to abide by the informed consents that individuals with autism and their family members signed when agreeing to participate in a SFARI cohort, researchers must be approved by SFARI Base (https://base.sfari.org).

## Questions

Please direct any questions or requests to `alitman@flatironinstitute.org` and `nsauerwald@flatironinstitute.org`.
