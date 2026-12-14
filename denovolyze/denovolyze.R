#!/usr/bin/env Rscript
# De novo variant enrichment by sex and subtype, with denovolyzeR (Samocha et al. 2014).
#
# For each sex, subtype (and all subtypes pooled) and gene set, observed missense and LoF DNVs are
# compared with the number expected from denovolyzeR's mutation-rate table
# (denovolyzeByClass). Following Turner et al. 2026, the table is rescaled by
# sex for non-PAR X and Y genes, given a paternal:maternal mutation-rate ratio
# r = 3: male non-PAR X rates x 1/(1 + r), male non-PAR Y rates x r/(1 + r),
# female non-PAR Y rates x 0. Female and male enrichment are then compared with
# a Poisson rate-ratio test.
#
# Usage: Rscript denovolyze/denovolyze.R <directory>
# Reads dnvs.csv, sample_counts.csv, gene_chrom_class.csv and gene_sets.csv
# (denovolyze/prepare_input.py) and writes enrichment.csv and sex_comparison.csv
# to the same directory.

suppressMessages({
  library(denovolyzeR)
  library(dplyr)
})

dir <- commandArgs(trailingOnly = TRUE)[1]
read <- function(name) read.csv(file.path(dir, name), stringsAsFactors = FALSE)
dnvs <- read("dnvs.csv")
sample_counts <- read("sample_counts.csv")
chrom_class <- read("gene_chrom_class.csv")
gene_sets <- read("gene_sets.csv")
gene_sets <- c(list(`All Genes` = "all"), split(gene_sets$gene, gene_sets$gene_set))

rates <- viewProbabilityTable(format = "long")
gene_class <- setNames(chrom_class$chrom_class, chrom_class$ensembl_id)[rates$ensgID]
nonpar_x <- !is.na(gene_class) & gene_class == "nonpar_x"
nonpar_y <- !is.na(gene_class) & gene_class == "nonpar_y"
male_rates <- rates
male_rates$value[nonpar_x] <- rates$value[nonpar_x] * 0.25
male_rates$value[nonpar_y] <- rates$value[nonpar_y] * 0.75
female_rates <- rates
female_rates$value[nonpar_y] <- 0
rates_by_sex <- list(Male = male_rates, Female = female_rates)
dnvs <- dnvs[dnvs$gene %in% rates$geneName, ]

enrichment <- bind_rows(lapply(seq_len(nrow(sample_counts)), function(i) {
  group <- sample_counts[i, ]
  # subtype "all" pools every proband of that sex
  rows <- dnvs[dnvs$sex == group$sex & (group$subtype == "all" | dnvs$subtype == group$subtype), ]
  bind_rows(lapply(names(gene_sets), function(gene_set) {
    result <- denovolyzeByClass(genes = rows$gene, classes = rows$class, nsamples = group$n,
                                includeGenes = gene_sets[[gene_set]], includeClasses = c("mis", "lof"),
                                probTable = rates_by_sex[[group$sex]], roundExpected = 10)
    cbind(result, gene_set = gene_set, subtype = group$subtype, sex = group$sex, n = group$n)
  }))
}))
write.csv(enrichment, file.path(dir, "enrichment.csv"), row.names = FALSE)

pairs <- inner_join(filter(enrichment, sex == "Male"), filter(enrichment, sex == "Female"),
                    by = c("gene_set", "subtype", "class"), suffix = c("_male", "_female"))
sex_comparison <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  pair <- pairs[i, ]
  test <- poisson.test(c(pair$observed_female, pair$observed_male), c(pair$expected_female, pair$expected_male))
  data.frame(gene_set = pair$gene_set, subtype = pair$subtype, class = pair$class,
             log2_rate_ratio_female_vs_male = log2(unname(test$estimate)), pValue = test$p.value)
}))
write.csv(sex_comparison, file.path(dir, "sex_comparison.csv"), row.names = FALSE)
cat(sprintf("Wrote %d enrichment and %d sex comparison rows to %s\n", nrow(enrichment), nrow(sex_comparison), dir))
