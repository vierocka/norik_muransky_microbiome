#!/usr/bin/env Rscript
# 01b — Repeat the main analyses with the contaminant kept and with nothing removed (impact of filtering).
# In: data/asv_table_no_mito_chloro.tsv, picrust2_input/removed_asvs_counts.tsv | Out: results/tables/removed_reads_*.csv
suppressPackageStartupMessages({library(tidyverse); library(vegan); library(lmerTest)})
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
TAB <- "results/tables"; set.seed(42)

meta_all <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws))
meta <- meta_all %>% filter(topology != "Environment") %>%
  mutate(group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"),
         mare = sub("-.*$", "", sample_id))
rd <- function(f, skip = 0) { x <- read.delim(f, skip = skip, check.names = FALSE, row.names = 1)
  colnames(x) <- sub("_S[0-9]+$", "", colnames(x)); x }
A <- as.matrix(rd("data/asv_table_no_mito_chloro.tsv", skip = 1))
rem <- read.delim("picrust2_input/removed_asvs_counts.tsv", check.names = FALSE)
colnames(rem) <- sub("_S[0-9]+$", "", colnames(rem))
remm <- as.matrix(rem[, colnames(A)]); rownames(remm) <- rem$asv
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
taxof <- function(ids) tax$Taxon[match(ids, tax$`Feature ID`)]

# ---- share of reads removed per body site
tot <- colSums(A) + colSums(remm)
by_cat <- sapply(c("organelle", "contaminant"), function(k) 100 * colSums(remm[rem$category == k, , drop = FALSE]) / tot)
site_tab <- tibble(sample_id = colnames(A), organelle_pct = by_cat[, "organelle"], contaminant_pct = by_cat[, "contaminant"]) %>%
  left_join(meta_all %>% select(sample_id, topology), by = "sample_id") %>%
  group_by(topology) %>% summarise(n = n(), organelle_pct_mean = mean(organelle_pct), organelle_pct_max = max(organelle_pct),
                                   contaminant_pct_mean = mean(contaminant_pct), contaminant_pct_max = max(contaminant_pct),
                                   .groups = "drop")
write.csv(site_tab, file.path(TAB, "removed_reads_by_site.csv"), row.names = FALSE)
print(site_tab)

analyse <- function(cnt, label) {
  cnt <- cnt[, meta$sample_id]
  tx <- taxof(rownames(cnt))
  lab5 <- sapply(strsplit(tx, ";"), function(x) { x <- trimws(x)[1:5]; x[is.na(x)] <- "__"; paste(x, collapse = ";") })
  fn <- str_match(tx, "f__([^;]+)")[, 2] %>% str_trim()
  fk <- ifelse(is.na(fn), lab5, fn)
  fc <- rowsum(cnt, fk); rel <- sweep(fc, 2, colSums(fc), "/")
  keep <- rowSums(rel > 0.005) > 4
  cm <- rbind(fc[keep, ], Other = colSums(fc[!keep, , drop = FALSE]))      # same rules as script 03 (concordant set)
  r <- paired_rel(rel[keep, , drop = FALSE], meta) %>%
    left_join(aldex_paired(cm, meta), by = "feature") %>% left_join(deseq_test(cm, meta), by = "feature") %>% add_rules()
  sig <- setNames(r$consensus_sig, r$feature); md <- setNames(r$paired_diff_median_pctpts, r$feature)
  fams <- paste0(sub("^.*;", "", names(sig))[sig], " (", ifelse(md[sig] > 0, "GCtS", "EtS"), ")")
  cl <- colSums(cnt[grepl("c__Clostridia", tx), ]) / colSums(cnt)
  clm <- tapply(cl, list(meta$mare, meta$group2), mean)
  perm <- how(nperm = 999, blocks = factor(meta$mare))
  fb <- rowsum(cnt, ifelse(is.na(fn), "Unassigned", fn))        # all families, unassigned pooled (as script 04)
  bc <- vegdist(t(sweep(fb, 2, colSums(fb), "/")), "bray")
  a_s <- adonis2(bc ~ topology, data = meta, permutations = perm)
  a_g <- adonis2(bc ~ group2, data = meta, permutations = perm)
  sh <- diversity(t(cnt), "shannon")
  l <- summary(lmer(sh ~ group2 + (1 | mare), data = cbind(meta, sh = sh)))$coefficients
  list(fams = fams, row = tibble(variant = label, asvs = nrow(cnt), abundant_families = sum(keep),
       families_differing = sum(sig), GCtS_higher = sum(sig & md > 0), EtS_higher = sum(sig & md < 0),
       clostridia_median_GCtS_pct = 100 * median(cl[meta$group2 == "GCtS"]),
       clostridia_median_EtS_pct = 100 * median(cl[meta$group2 == "EtS"]),
       clostridia_paired_p = wilcox.test(clm[, "GCtS"], clm[, "EtS"], paired = TRUE, exact = TRUE)$p.value,
       permanova_site_R2 = a_s$R2[1], permanova_site_p = a_s$`Pr(>F)`[1],
       permanova_group_R2 = a_g$R2[1], permanova_group_p = a_g$`Pr(>F)`[1],
       shannon_GCtS_mean = mean(sh[meta$group2 == "GCtS"]), shannon_EtS_mean = mean(sh[meta$group2 == "EtS"]),
       shannon_lmm_estimate_GCtS = l["group2GCtS", "Estimate"], shannon_lmm_p = l["group2GCtS", "Pr(>|t|)"]))
}
vA <- analyse(A, "A: organelles and contaminant removed (as used)")
vB <- analyse(rbind(A, remm[rem$category == "contaminant", , drop = FALSE]), "B: contaminant kept")
vC <- analyse(rbind(A, remm), "C: nothing removed")
imp <- bind_rows(vA$row, vB$row, vC$row) %>%
  mutate(families_gained_vs_A = c("", paste(setdiff(vB$fams, vA$fams), collapse = "; "), paste(setdiff(vC$fams, vA$fams), collapse = "; ")),
         families_lost_vs_A = c("", paste(setdiff(vA$fams, vB$fams), collapse = "; "), paste(setdiff(vA$fams, vC$fams), collapse = "; ")))
write.csv(imp, file.path(TAB, "removed_reads_impact.csv"), row.names = FALSE)
print(as.data.frame(imp))
