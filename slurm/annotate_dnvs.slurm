#!/bin/bash
#SBATCH --job-name=annotate_dnvs
#SBATCH -N1 --exclusive
#SBATCH -t 1-00:00
#SBATCH --output=slurm/%x-%j.out
#
# One-time: write Turner et al. 2026's DNV calls as VCFs with the variant -> sample
# map (genetics/prepare_dnvs.py), then annotate each call set with VEP (most severe
# consequence, LOFTEE, AlphaMissense). Overwrites config.DNV_VEP_PATHS.
#
# Example job script, written for the Flatiron Institute cluster: adapt the
# #SBATCH resources to your system. Needs VEP with its cache, the LOFTEE plugin
# and AlphaMissense scores; set the three variables below (or export them) to
# their locations, activate the conda environment in requirements.yml, then
# submit from the repository root: sbatch slurm/annotate_dnvs.slurm

set -euo pipefail
PYTHON=${PYTHON:-python}
TOOLS=${TOOLS:-/path/to/tools}  # contains ensembl-vep/ and loftee/
ALPHAMISSENSE=${ALPHAMISSENSE:-/path/to/AlphaMissense_hg38.tsv.gz}

$PYTHON -m genetics.prepare_dnvs
for call_set in SPARK_WES SPARK_WGS SSC_WGS; do
    read -r vcf vep < <($PYTHON -c "import config; print(config.DNV_VCF_PATHS['$call_set'], config.DNV_VEP_PATHS['$call_set'])")
    $TOOLS/ensembl-vep/vep --cache --pick --force_overwrite -i "$vcf" -o "$vep" \
        --plugin LoF,loftee_path:$TOOLS/loftee/,human_ancestor_fa:$TOOLS/loftee/human_ancestor.fa.gz \
        --plugin AlphaMissense,file=$ALPHAMISSENSE \
        --dir_plugins $TOOLS/loftee/
done
