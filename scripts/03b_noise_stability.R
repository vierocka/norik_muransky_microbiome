#!/usr/bin/env Rscript
# 03b — Stability of the main results to random count errors (noise) or index swapping (PERTURB=hopping).
# Out: results/tables/noise_stability_*.csv or hopping_stability_*.csv (20 simulations per level)
suppressPackageStartupMessages({library(tidyverse); library(vegan); library(lmerTest)})
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
TAB <- "results/tables"
LEVELS <- c(0.01, 0.02, 0.05, 0.10); NREP <- 20; set.seed(42)

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws)) %>%
  filter(topology != "Environment") %>%
  mutate(group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"),
         mare = sub("-.*$", "", sample_id))
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv))
asv <- as.matrix(asv[, meta$sample_id])
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
famname <- str_match(tax$Taxon[match(rownames(asv), tax$`Feature ID`)], "f__([^;]+)")[, 2] %>% str_trim()
# family label as in data/family_table.tsv / script 02 (unassigned family -> deepest rank label)
lab5 <- sapply(strsplit(tax$Taxon[match(rownames(asv), tax$`Feature ID`)], ";"), function(x) {
  x <- trimws(x)[1:5]; x[is.na(x)] <- "__"; paste(x, collapse = ";") })
famkey <- ifelse(is.na(famname), lab5, famname)
fam_set <- setdiff(names(read.csv("data/family_relabund_abundant.csv", check.names = FALSE)), c("sample_id", "topology"))
orig <- read.csv(file.path(TAB, "family_wilcoxon_GCtS_vs_EtS.csv"), check.names = FALSE)
orig_sig <- orig %>% filter(consensus_sig) %>% select(family, higher_at)
is_clos <- grepl("c__Clostridia", tax$Taxon[match(rownames(asv), tax$`Feature ID`)])
perm <- how(nperm = 199, blocks = factor(meta$mare))

analyse <- function(cnt) {
  fc <- rowsum(cnt, famkey)                                   # family counts
  rel <- sweep(fc, 2, colSums(fc), "/")
  keep <- rownames(fc) %in% fam_set
  # same rules as script 03: paired test (primary) + paired ALDEx2 + DESeq2 -> concordant set
  cm <- rbind(fc[keep, ], Other = colSums(fc[!keep, , drop = FALSE]))
  r <- paired_rel(rel[keep, , drop = FALSE], meta) %>%
    left_join(aldex_paired(cm, meta), by = "feature") %>% left_join(deseq_test(cm, meta), by = "feature") %>% add_rules()
  fams <- r$feature; sig <- r$consensus_sig; dir <- r$higher_at
  # Clostridia (paired)
  cl <- colSums(cnt[is_clos, ]) / colSums(cnt)
  clm <- tapply(cl, list(meta$mare, meta$group2), mean)
  pcl <- wilcox.test(clm[, "GCtS"], clm[, "EtS"], paired = TRUE, exact = TRUE)$p.value
  # PERMANOVA and Shannon
  fb <- rowsum(cnt, ifelse(is.na(famname), "Unassigned", famname))        # all families, unassigned pooled (as script 04)
  bc <- vegdist(t(sweep(fb, 2, colSums(fb), "/")), "bray")
  a_site <- adonis2(bc ~ topology, data = meta, permutations = perm)
  a_grp <- adonis2(bc ~ group2, data = meta, permutations = perm)
  sh <- diversity(t(cnt), "shannon")
  lm_sh <- lmer(sh ~ group2 + (1 | mare), data = cbind(meta, sh = sh))
  list(sig = tibble(family = sub("^.*;", "", fams), fam_full = fams, differs = sig, higher_at = dir),
       stats = tibble(n_differ = sum(sig), clostridia_paired_p = pcl,
                      permanova_site_R2 = a_site$R2[1], permanova_site_p = a_site$`Pr(>F)`[1],
                      permanova_group_R2 = a_grp$R2[1], permanova_group_p = a_grp$`Pr(>F)`[1],
                      shannon_lmm_p = summary(lm_sh)$coefficients["group2GCtS", "Pr(>|t|)"]))
}
label_of <- function(full) ifelse(full %in% orig$family, full, sub("^.*;", "", full))

# noise: count x exp(N(0, CV)); hopping: a fraction of each swab's reads is replaced by reads drawn from all
# other swabs (index swapping on patterned flow cells, 0.2–6 %; Costello 2018)
hop <- function(x, h) {
  tot <- rowSums(x); out <- x
  for (j in seq_len(ncol(x))) {
    keep <- rbinom(nrow(x), x[, j], 1 - h); n_in <- sum(x[, j]) - sum(keep)
    pool <- tot - x[, j]; out[, j] <- keep + rmultinom(1, n_in, pool / sum(pool))[, 1]
  }
  out
}
MODE <- Sys.getenv("PERTURB", "noise")
if (MODE == "hopping") LEVELS <- c(0.002, 0.005, 0.01, 0.02, 0.06)
runs <- list()
for (s in LEVELS) for (r in seq_len(NREP)) {
  noisy <- if (MODE == "hopping") hop(asv, s) else round(asv * exp(matrix(rnorm(length(asv), 0, s), nrow(asv))))
  out <- analyse(noisy)
  sg <- out$sig %>% mutate(family = ifelse(fam_full %in% orig$family, fam_full, family))
  kept_df <- inner_join(orig_sig, sg %>% filter(differs), by = c("family", "higher_at"))
  runs[[length(runs) + 1]] <- list(level = s, rep = r, sig = sg,
    stats = out$stats %>% mutate(level_pct = 100 * s, rep = r, kept = nrow(kept_df),
                                 lost = nrow(orig_sig) - nrow(kept_df),
                                 new = sum(sg$differs & !(sg$family %in% orig_sig$family))))
  cat(sprintf("%s %4.1f %% rep %2d: differ %d (kept %d of %d, new %d)\n", MODE, 100 * s, r, out$stats$n_differ,
              nrow(kept_df), nrow(orig_sig), runs[[length(runs)]]$stats$new))
}
stats <- bind_rows(lapply(runs, `[[`, "stats"))
summ <- stats %>% group_by(level_pct) %>%
  summarise(replicates = n(),
            families_differing_median = median(n_differ), families_differing_range = paste(range(n_differ), collapse = "–"),
            original_kept_median = median(kept), original_kept_min = min(kept), new_families_max = max(new),
            permanova_site_R2_median = median(permanova_site_R2), permanova_site_p_max = max(permanova_site_p),
            permanova_group_R2_median = median(permanova_group_R2), permanova_group_p_max = max(permanova_group_p),
            shannon_lmm_p_max = max(shannon_lmm_p), clostridia_paired_p_max = max(clostridia_paired_p), .groups = "drop") %>%
  mutate(original_families_differing = nrow(orig_sig))
write.csv(summ, file.path(TAB, if (MODE == "hopping") "hopping_stability_summary.csv" else "noise_stability_summary.csv"), row.names = FALSE)
sigs <- bind_rows(lapply(runs, function(x) x$sig %>% mutate(level_pct = 100 * x$level)))
fstab <- sigs %>% group_by(family, level_pct) %>%
  summarise(pct_replicates_differing = 100 * mean(differs), .groups = "drop") %>%
  pivot_wider(names_from = level_pct, values_from = pct_replicates_differing, names_prefix = "pct_differ_noise_") %>%
  left_join(orig %>% select(family, original_higher_at = higher_at, original_differs = consensus_sig), by = "family") %>%
  arrange(desc(original_differs), family)
write.csv(fstab, file.path(TAB, if (MODE == "hopping") "hopping_stability_families.csv" else "noise_stability_families.csv"), row.names = FALSE)
print(summ, width = Inf)
print(fstab %>% filter(original_differs | if_any(starts_with("pct_differ"), ~ .x >= 50)), n = 40, width = Inf)
