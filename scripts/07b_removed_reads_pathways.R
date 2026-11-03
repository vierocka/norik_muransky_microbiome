#!/usr/bin/env Rscript
# 07b — Impact of the removed ASVs on the predicted pathways (variants A/B/C; primary paired test and concordant set).
# Out: results/tables/removed_reads_pathway_impact.csv, removed_reads_pathway_share_by_site.csv
suppressPackageStartupMessages({library(tidyverse); library(data.table)})
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
TAB <- "results/tables"; set.seed(42)
meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws)) %>%
  filter(topology != "Environment") %>%
  mutate(group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"),
         mare = sub("-.*$", "", sample_id))
rdp <- function(f) {
  d <- fread(cmd = paste("zcat", shQuote(f)), data.table = FALSE)
  m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; colnames(m) <- sub("_S[0-9]+$", "", colnames(m))
  m[, meta$sample_id]
}
A_main <- rdp(c("picrust2_output/pathways_out/path_abun_unstrat.tsv.gz",
                "picrust2_output/pathways_unstrat/path_abun_unstrat.tsv.gz")[file.exists(c(
                "picrust2_output/pathways_out/path_abun_unstrat.tsv.gz", "picrust2_output/pathways_unstrat/path_abun_unstrat.tsv.gz"))][1])
P <- list(A = rdp("picrust2_removed/pathways_A/path_abun_unstrat.tsv.gz"),   # same unstratified route as B and C
          B = rdp("picrust2_removed/pathways_B/path_abun_unstrat.tsv.gz"),
          C = rdp("picrust2_removed/pathways_C/path_abun_unstrat.tsv.gz"))
common <- intersect(rownames(A_main), rownames(P$A))
cat(sprintf("Check: variant A (unstratified route) vs main run: %d/%d pathways shared, correlation of abundances %.4f\n",
            length(common), nrow(A_main), cor(as.vector(A_main[common, ]), as.vector(P$A[common, ]))))
main_tbl <- read.csv(file.path(TAB, "picrust2_pathway_main_table.csv"))

test <- function(m) {
  m <- m[rowSums(m > 0) >= ceiling(0.10 * ncol(m)), ]
  rel <- sweep(m, 2, colSums(m), "/")
  r <- paired_rel(rel, meta) %>% left_join(aldex_paired(m, meta), by = "feature") %>%
    left_join(deseq_test(m, meta), by = "feature") %>% add_rules()             # same rules as script 07 (concordant set)
  md <- -setNames(r$paired_diff_median_pctpts, r$feature)[rownames(m)]       # > 0 = higher at EtS
  sig <- setNames(r$consensus_sig, r$feature)[rownames(m)]
  tibble(pathway = rownames(m), differs = sig,
         higher_at = ifelse(md > 0, "EtS", "GCtS"))
}
R <- lapply(P, test)
sigA <- R$A %>% filter(differs) %>% transmute(key = paste(pathway, higher_at))
out <- map_dfr(names(R), function(k) {
  s <- R[[k]] %>% filter(differs) %>% transmute(key = paste(pathway, higher_at))
  tibble(variant = c(A = "A: as used", B = "B: + contaminant ASVs", C = "C: + contaminant and organelle ASVs")[[k]],
         pathways_tested = nrow(R[[k]]), pathways_differing = nrow(s),
         EtS_higher = sum(R[[k]]$differs & R[[k]]$higher_at == "EtS"),
         GCtS_higher = sum(R[[k]]$differs & R[[k]]$higher_at == "GCtS"),
         shared_with_A = length(intersect(s$key, sigA$key)), lost_vs_A = length(setdiff(sigA$key, s$key)),
         gained_vs_A = length(setdiff(s$key, sigA$key)),
         table3_pathways_still_differing = sum(paste(main_tbl$pathway, main_tbl$higher_at) %in% s$key),
         table3_pathways = nrow(main_tbl))
})
write.csv(out, file.path(TAB, "removed_reads_pathway_impact.csv"), row.names = FALSE)
print(as.data.frame(out))
share <- tibble(sample_id = meta$sample_id, topology = meta$topology,
                added_by_contaminant_pct = 100 * (colSums(P$B) - colSums(P$A)) / colSums(P$C),
                added_by_organelles_pct = 100 * (colSums(P$C) - colSums(P$B)) / colSums(P$C)) %>%
  group_by(topology) %>% summarise(across(starts_with("added"), list(mean = mean, max = max)), .groups = "drop")
write.csv(share, file.path(TAB, "removed_reads_pathway_share_by_site.csv"), row.names = FALSE)
print(share)
