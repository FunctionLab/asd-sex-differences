#!/bin/bash
#SBATCH --job-name=asd_sex_differences
#SBATCH -N1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 0-02:00
#SBATCH --output=slurm/%x-%j.out
#
# Rebuild the cohort, the genetic summaries and every figure, in order, adding
# any new cohort member to the inherited-variant cache. Uses the DNV annotations
# of slurm/annotate_dnvs.slurm.
#
# Example job script, written for the Flatiron Institute cluster: adapt the
# #SBATCH resources and the R setup to your system. Runs the Python of the
# conda environment in requirements.yml; activate it before submitting, from the
# repository root:
#   conda activate asd-sex-differences
#   sbatch slurm/run_analyses.slurm
# or set PYTHON to that environment's python.

set -euo pipefail
# Site-specific: R 4.4.2 with denovolyzeR and dplyr installed
source /etc/profile.d/modules.sh
module load r/4.4.2
PYTHON=${PYTHON:-python}

$PYTHON -m cohort.subtype_labels
$PYTHON -m cohort.siblings
$PYTHON -m genetics.inherited_variants cache
$PYTHON -m genetics.carriers
$PYTHON -m genetics.prs_sex_differences
$PYTHON -m denovolyze.prepare_input
Rscript denovolyze/denovolyze.R "$($PYTHON -c 'import config; print(config.DENOVOLYZE_DIR)')"

for figure in \
    phenotypes.subtype_trait_intensity \
    phenotypes.subtype_sex_proportions \
    phenotypes.global_sex_differences \
    phenotypes.cbcl_vineland_sex_differences \
    genetics.dnv_carrier_sex_differences \
    genetics.inherited_prs_sex_differences \
    genetics.subtype_composition \
    denovolyze.denovolyze_sex_differences; do
    $PYTHON -m "$figure"
done
