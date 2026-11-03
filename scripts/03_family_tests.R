# 03 — Families and genera, GCtS vs EtS: mare-level paired test (primary); paired ALDEx2 and DESeq2 (concordant set).
# In: data/family_relabund_abundant.csv, ASV table | Out: results/tables/family_wilcoxon_*, genus_tests_*, class_clostridia_*
suppressPackageStartupMessages(library(tidyverse))
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>%
  filter(topology != "Environment") %>%
  mutate(group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"))
fam_cols <- setdiff(names(fam), c("sample_id", "topology", "group2"))
fam$mare <- sub("-.*$", "", fam$sample_id)


# Primary test: mean share of the 4 GCtS and 4 EtS swabs per mare, exact Wilcoxon signed-rank over 12 mares (BH).
res <- map_dfr(fam_cols, function(f) {
  g <- fam[[f]][fam$group2 == "GCtS"]; e <- fam[[f]][fam$group2 == "EtS"]
  wt <- wilcox.test(g, e, exact = FALSE)
  tibble(family = sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                      "Saccharimonadales (unassigned family)", f),
         median_GCtS_pct = 100 * median(g), median_EtS_pct = 100 * median(e),
         mean_GCtS_pct = 100 * mean(g), mean_EtS_pct = 100 * mean(e),
         log2FC_GCtS_over_EtS = log2((mean(g) + 1e-6) / (mean(e) + 1e-6)),
         W = unname(wt$statistic), p = wt$p.value)
}) %>%
  mutate(p_adj = p.adjust(p, "BH"),
         higher_at = ifelse(log2FC_GCtS_over_EtS > 0, "GCtS", "EtS")) %>%
  arrange(p_adj)
# Compositional method: ALDEx2 on counts (abundant families + "Other"), CLR, 128 Monte-Carlo instances, BH.
stopifnot(requireNamespace("ALDEx2", quietly = TRUE))   # used via ALDEx2:: (attaching it masks dplyr::select)
cnt_raw <- read.delim("data/family_table.tsv", check.names = FALSE, comment.char = "", row.names = 1)
colnames(cnt_raw) <- sub("_S\\d+$", "", colnames(cnt_raw))
cm <- as.matrix(cnt_raw); mode(cm) <- "numeric"
cm <- rowsum(cm, sub("^.*f__", "", rownames(cm)))
cm <- cm[, fam$sample_id]
in46 <- rownames(cm) %in% fam_cols
cm <- rbind(cm[in46, ], Other = colSums(cm[!in46, , drop = FALSE]))
ald <- aldex_paired(cm, fam) %>% rename(fam_raw = feature)
res <- res %>% mutate(fam_raw = fam_cols[match(family, sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                                                       "Saccharimonadales (unassigned family)", fam_cols))]) %>%
  left_join(ald, by = "fam_raw") %>% select(-fam_raw)
# SILVA class of each family (from the taxonomy strings of data/family_table.tsv; several classes -> "mixed")
tx <- rownames(cnt_raw)
fam_class <- tibble(fam = sub("^.*f__", "", tx), class = sub("^.*c__([^;]+);.*$", "\\1", tx)) %>%
  group_by(fam) %>% summarise(class = if (n_distinct(class) > 1) "mixed" else first(class), .groups = "drop")
res <- res %>% mutate(class = fam_class$class[match(ifelse(grepl("^Saccharimonadales \\(", family),
                                                        "__", family), fam_class$fam)]) %>% relocate(class, .after = family)
pr <- paired_rel(t(as.matrix(fam[, fam_cols])), fam)
res <- res %>% mutate(fam_raw = fam_cols[match(family, sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                                                       "Saccharimonadales (unassigned family)", fam_cols))]) %>%
  left_join(pr, by = c("fam_raw" = "feature")) %>% select(-fam_raw)
res <- res %>% mutate(fam_raw = fam_cols[match(family, sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                                                       "Saccharimonadales (unassigned family)", fam_cols))]) %>%
  left_join(deseq_test(cm, fam), by = c("fam_raw" = "feature")) %>% select(-fam_raw)
# Primary = paired test; concordant set (consensus_sig) = paired test, ALDEx2 and DESeq2 agree; swab-level test descriptive.
res <- res %>% add_rules() %>%
  rename(swab_wilcoxon_W = W, swab_wilcoxon_p = p, swab_wilcoxon_p_adj = p_adj) %>% arrange(paired_p_adj)
cat(sprintf("paired %d | ALDEx2 (paired) %d | concordant set (all three): %d (GCtS-higher %d, EtS-higher %d)\n",
            sum(res$primary_sig), sum(res$aldex_wi_p_adj < 0.05), sum(res$consensus_sig),
            sum(res$consensus_sig & res$higher_at == "GCtS"), sum(res$consensus_sig & res$higher_at == "EtS")))
# Sensitivity: paired test repeated leaving out each mare (12 runs) and each body site (8 runs).
relm <- t(as.matrix(fam[, fam_cols]))
loo <- function(keep) {
  pr_ <- paired_rel(relm[, keep, drop = FALSE], fam[keep, ])
  setNames(pr_$paired_p_adj < 0.05, pr_$feature) & setNames(sign(pr_$paired_diff_median_pctpts), pr_$feature)
}
mares <- sort(unique(fam$mare)); sites <- sort(unique(fam$topology))
dir0 <- setNames(sign(pr$paired_diff_median_pctpts), pr$feature)
lom <- sapply(mares, function(m) { k <- fam$mare != m; pr_ <- paired_rel(relm[, k], fam[k, ])
  (pr_$paired_p_adj < 0.05 & sign(pr_$paired_diff_median_pctpts) == dir0[pr_$feature]) })
los <- sapply(sites, function(st) { k <- fam$topology != st; pr_ <- paired_rel(relm[, k], fam[k, ])
  (pr_$paired_p_adj < 0.05 & sign(pr_$paired_diff_median_pctpts) == dir0[pr_$feature]) })
rob <- tibble(fam_raw = pr$feature, loo_mare_runs_sig_of12 = rowSums(lom), loo_site_runs_sig_of8 = rowSums(los),
              loo_site_lost_when_removed = apply(los, 1, function(x) paste(sites[!x], collapse = "; ")))
res <- res %>% mutate(fam_raw = fam_cols[match(family, sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                                                       "Saccharimonadales (unassigned family)", fam_cols))]) %>%
  left_join(rob, by = "fam_raw") %>% select(-fam_raw)
# Closure check: Deinococcaceae dominate EtS and lower all other shares there; test repeated after removing
# Deinococcaceae (and all concordant EtS-higher families) and recalculating shares.
closure <- function(drop) {
  m <- cm[!rownames(cm) %in% c(drop, "Other"), , drop = FALSE]; m <- rbind(m, Other = cm["Other", ])
  rel_ <- sweep(m, 2, colSums(m), "/"); keepf <- intersect(fam_cols, rownames(rel_))
  pr_ <- paired_rel(rel_[keepf, , drop = FALSE], fam)
  tibble(fam_raw = pr_$feature, p_adj = pr_$paired_p_adj, dir = sign(pr_$paired_diff_median_pctpts))
}
c1 <- closure("Deinococcaceae") %>% rename(closure_noDein_p_adj = p_adj, closure_noDein_dir = dir)
ets_conc <- res$family[res$consensus_sig & res$higher_at == "EtS"]   # concordant EtS-higher families
c4 <- closure(ets_conc) %>%
  rename(closure_noEtS4_p_adj = p_adj, closure_noEtS4_dir = dir)
res <- res %>% mutate(fam_raw = fam_cols[match(family, sub("^d__Bacteria;p__Patescibacteria;c__Saccharimonadia;o__Saccharimonadales;__$",
                                                       "Saccharimonadales (unassigned family)", fam_cols))]) %>%
  left_join(c1, by = "fam_raw") %>% left_join(c4, by = "fam_raw") %>%
  mutate(closure_noDein_same = closure_noDein_p_adj < 0.05 & closure_noDein_dir == sign(paired_diff_median_pctpts),
         closure_noEtS4_same = closure_noEtS4_p_adj < 0.05 & closure_noEtS4_dir == sign(paired_diff_median_pctpts)) %>%
  select(-fam_raw, -closure_noDein_dir, -closure_noEtS4_dir)
print(res %>% filter(consensus_sig) %>% select(family, higher_at, mares_GCtS_higher, paired_diff_IQR_lo, paired_diff_IQR_hi,
                                               closure_noDein_same, closure_noEtS4_same,
                                               loo_mare_runs_sig_of12, loo_site_runs_sig_of8, loo_site_lost_when_removed,
                                               deseq2_n_cooks_outliers) %>% as.data.frame())
write.csv(res, "results/tables/family_wilcoxon_GCtS_vs_EtS.csv", row.names = FALSE)
cat(sprintf("swab-level Wilcoxon %d, paired %d, ALDEx2 %d, DESeq2 %d of %d; concordant set %d (DESeq2 agrees %d)\n",
            sum(res$swab_wilcoxon_p_adj < 0.05), sum(res$paired_p_adj < 0.05), sum(res$aldex_wi_p_adj < 0.05),
            sum(res$deseq2_p_adj < 0.05), nrow(res), sum(res$consensus_sig), sum(res$consensus_sig & res$deseq2_agrees)))

# ---- class Clostridia as a whole (statement in Results/Conclusion): share of reads per sample, Wilcoxon
cls_raw <- read.delim("data/family_table.tsv", check.names = FALSE, comment.char = "", row.names = 1)
colnames(cls_raw) <- sub("_S\\d+$", "", colnames(cls_raw))
cmat <- as.matrix(cls_raw); mode(cmat) <- "numeric"
cmat <- cmat[, fam$sample_id]
clos <- colSums(cmat[grepl("c__Clostridia;", rownames(cmat)), , drop = FALSE]) / colSums(cmat)
wt_c <- wilcox.test(clos[fam$group2 == "GCtS"], clos[fam$group2 == "EtS"], exact = FALSE)
clos_m <- tapply(clos, list(fam$mare, fam$group2), mean)
wt_cp <- wilcox.test(clos_m[, "GCtS"], clos_m[, "EtS"], paired = TRUE, exact = TRUE)
cls_tab <- tibble(class = "Clostridia",
                  paired_p = wt_cp$p.value, mares_GCtS_higher = sum(clos_m[, "GCtS"] > clos_m[, "EtS"]),
                  median_GCtS_pct = 100 * median(clos[fam$group2 == "GCtS"]),
                  median_EtS_pct = 100 * median(clos[fam$group2 == "EtS"]),
                  mean_GCtS_pct = 100 * mean(clos[fam$group2 == "GCtS"]),
                  mean_EtS_pct = 100 * mean(clos[fam$group2 == "EtS"]),
                  W = unname(wt_c$statistic), p = wt_c$p.value,
                  n_families_concordant_GCtS = sum(res$consensus_sig & res$higher_at == "GCtS"))
write.csv(cls_tab, "results/tables/class_clostridia_GCtS_vs_EtS.csv", row.names = FALSE)
print(cls_tab)

# ---- Genus level: same filter and tests as for families; unnamed genera are labelled with their family.
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv))
asv <- as.matrix(asv[, fam$sample_id])
txa <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
tstr <- txa$Taxon[match(rownames(asv), txa$`Feature ID`)]
g_fam <- str_match(tstr, "f__([^;]+)")[, 2] %>% str_trim() %>% replace_na("unassigned family")
g_gen <- str_match(tstr, "g__([^;]+)")[, 2] %>% str_trim()
g_lab <- case_when(is.na(g_gen) ~ paste0(g_fam, " (genus unassigned)"),
                   grepl("^uncultured|^UCG|_group$|^unidentified|metagenome", g_gen) ~ paste0(g_fam, ": ", g_gen),
                   TRUE ~ g_gen)
gcnt <- rowsum(asv, g_lab)
grel <- sweep(gcnt, 2, colSums(gcnt), "/")
gkeep <- rowSums(grel > 0.005) > 4
gen_res <- map_dfr(rownames(grel)[gkeep], function(gn) {
  x <- grel[gn, ]; g <- x[fam$group2 == "GCtS"]; e <- x[fam$group2 == "EtS"]
  wt <- wilcox.test(g, e, exact = FALSE)
  tibble(genus = gn, family = g_fam[match(gn, g_lab)],
         median_GCtS_pct = 100 * median(g), median_EtS_pct = 100 * median(e),
         mean_GCtS_pct = 100 * mean(g), mean_EtS_pct = 100 * mean(e),
         log2FC_GCtS_over_EtS = log2((mean(g) + 1e-6) / (mean(e) + 1e-6)), W = unname(wt$statistic), p = wt$p.value)
}) %>% mutate(p_adj = p.adjust(p, "BH"), higher_at = ifelse(log2FC_GCtS_over_EtS > 0, "GCtS", "EtS"))
gcm <- rbind(gcnt[gkeep, ], Other = colSums(gcnt[!gkeep, , drop = FALSE]))
gen_res <- gen_res %>% left_join(aldex_paired(gcm, fam) %>% rename(genus = feature), by = "genus")
gen_res <- gen_res %>% left_join(paired_rel(grel[gkeep, , drop = FALSE], fam), by = c("genus" = "feature")) %>%
  left_join(deseq_test(gcm, fam), by = c("genus" = "feature")) %>%
  add_rules() %>%
  rename(swab_wilcoxon_W = W, swab_wilcoxon_p = p, swab_wilcoxon_p_adj = p_adj) %>%
  arrange(desc(consensus_sig), paired_p_adj)
write.csv(gen_res, "results/tables/genus_tests_GCtS_vs_EtS.csv", row.names = FALSE)
cat(sprintf("Genera tested: %d | paired: %d | ALDEx2: %d | concordant set: %d (GCtS-higher %d, EtS-higher %d) | reads with genus label: %.1f%%\n",
            nrow(gen_res), sum(gen_res$paired_p_adj < 0.05), sum(gen_res$aldex_wi_p_adj < 0.05), sum(gen_res$consensus_sig),
            sum(gen_res$consensus_sig & gen_res$higher_at == "GCtS"), sum(gen_res$consensus_sig & gen_res$higher_at == "EtS"),
            100 * sum(gcnt[!grepl("genus unassigned", rownames(gcnt)), ]) / sum(gcnt)))
print(gen_res %>% filter(consensus_sig) %>% select(genus, family, median_GCtS_pct, median_EtS_pct, higher_at), n = 60)
