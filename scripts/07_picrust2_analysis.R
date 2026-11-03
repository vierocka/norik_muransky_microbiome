# 07 — PICRUSt2 MetaCyc pathways, GCtS vs EtS: paired test (primary); paired ALDEx2 + DESeq2 (concordant set); main table.
# In: picrust2_output/ | Out: results/tables/picrust2_*.csv, results/figures/picrust2_* (exploratory)
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(patchwork)
})
set.seed(42)

if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
PO <- Sys.getenv("PICRUST2_OUT", "picrust2_output")
TAB <- "results/tables"; FIG <- "results/figures"
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ---- Families whose pathway contributions are summarised (from scripts 03 and 04)
fam_test <- read.csv(file.path(TAB, "family_wilcoxon_GCtS_vs_EtS.csv"))
gut_families <- intersect(c("Lachnospiraceae", "Oscillospiraceae", "Christensenellaceae", "Hungateiclostridiaceae",
                            "Anaerovoracaceae", "Peptostreptococcales-Tissierellales", "Eggerthellaceae",
                            "[Eubacterium]_coprostanoligenes_group"),
                          fam_test$family[fam_test$consensus_sig & fam_test$higher_at == "GCtS"])
ets_families <- fam_test$family[fam_test$consensus_sig & fam_test$higher_at == "EtS"]
rf_top_families <- head(read.csv(file.path(TAB, "rf_importance_mda.csv"), check.names = FALSE)$family, 10)
focus_families <- unique(c(gut_families, ets_families, rf_top_families))
group2_cols <- c("GCtS" = "#2ca02c", "EtS" = "#d62728")

# ---- Metadata (environmental swab excluded)
meta <- read.csv("data/metadata.csv", check.names = FALSE) %>%
  mutate(across(everything(), trimws)) %>%
  filter(topology != "Environment") %>%
  mutate(group2 = case_when(
    topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder") ~ "GCtS",
    topology %in% c("Dorsum", "Forehead", "Neck", "Pectoral area")             ~ "EtS"
  ) %>% factor(levels = c("GCtS", "EtS"))) %>%
  select(sample_id, topology, group2)

strip_suffix <- function(x) sub("_S[0-9]+$", "", x)   # "10-1_S02" -> "10-1"

# ---- Taxonomy (ASV -> family)
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE) %>%
  transmute(taxon = `Feature ID`,
            family = str_extract(Taxon, "f__[^;]+") %>% sub("f__", "", .) %>% str_trim(),
            family = ifelse(is.na(family) | family == "", "unclassified", family))

# ---- Helpers (read .tsv.gz via zcat)
zread <- function(path, ...) fread(cmd = paste("zcat", shQuote(path)), ...)

# unstratified table -> long, relative abundance per sample
load_unstrat <- function(path) {
  d <- zread(path, check.names = FALSE)
  setnames(d, 1, "feature")
  d <- melt(d, id.vars = "feature", variable.name = "sample_raw",
            value.name = "abundance", variable.factor = FALSE)
  d[, sample_id := strip_suffix(sample_raw)]
  d[, rel := abundance / sum(abundance), by = sample_id]
  as_tibble(d) %>% inner_join(meta, by = "sample_id")
}

wilcox_by_feature <- function(df, value = "rel", min_samples = 4) {
  df %>%
    group_by(feature) %>%
    filter(sum(.data[[value]] > 0) >= min_samples) %>%
    summarise(
      mean_GCtS = mean(.data[[value]][group2 == "GCtS"]),
      mean_EtS  = mean(.data[[value]][group2 == "EtS"]),
      W = suppressWarnings(wilcox.test(.data[[value]][group2 == "GCtS"],
                                       .data[[value]][group2 == "EtS"], exact = FALSE)$statistic),
      p = suppressWarnings(wilcox.test(.data[[value]][group2 == "GCtS"],
                                       .data[[value]][group2 == "EtS"], exact = FALSE)$p.value),
      .groups = "drop") %>%
    mutate(log2FC = log2((mean_EtS + 1e-12) / (mean_GCtS + 1e-12)),
           p_adj  = p.adjust(p, method = "BH"),
           sig    = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                              p_adj < 0.05 ~ "*", TRUE ~ "ns"),
           direction = ifelse(log2FC > 0, "EtS_higher", "GCtS_higher")) %>%
    arrange(p_adj)
}

# contrib (long) table -> per sample x function x family, filtered early
load_contrib_family <- function(path, keep_functions = NULL) {
  d <- zread(path, select = c("sample", "function", "taxon", "taxon_rel_function_abun"))
  if (!is.null(keep_functions)) d <- d[`function` %in% keep_functions]
  if (mean(d$taxon %in% tax$taxon) > 0.5) {              # ASV-level contributions (script 06)
    d <- merge(d, as.data.table(tax), by = "taxon", all.x = TRUE)
    d[is.na(family), family := "unclassified"]
  } else {                                                # family-level contributions (script 06c)
    d[, family := ifelse(taxon == "Unassigned", "unclassified", taxon)]
  }
  d <- d[, .(contrib = sum(taxon_rel_function_abun)), by = .(sample, `function`, family)]
  d[, sample_id := strip_suffix(sample)]
  as_tibble(d) %>% rename(feature = `function`) %>% select(-sample) %>%
    inner_join(meta, by = "sample_id")
}

# ---- 1–2. MetaCyc pathways (unstratified): GCtS vs EtS
cat("Loading MetaCyc pathway abundances ...\n")
PW_DIR <- if (file.exists(file.path(PO, "pathways_out/path_abun_unstrat.tsv.gz"))) "pathways_out" else "pathways_unstrat"
pw <- load_unstrat(file.path(PO, PW_DIR, "path_abun_unstrat.tsv.gz"))
cat(sprintf("  %d pathways x %d samples (GCtS %d, EtS %d)\n",
            n_distinct(pw$feature), n_distinct(pw$sample_id),
            n_distinct(pw$sample_id[pw$group2 == "GCtS"]),
            n_distinct(pw$sample_id[pw$group2 == "EtS"])))

pw_desc <- zread(file.path(PO, PW_DIR, "path_abun_unstrat_descrip.tsv.gz"),
                 select = 1:2, col.names = c("pathway", "description"))

# (a) prevalence filter: pathway present (> 0) in at least 10 % of the samples (Nearing et al. 2022)
min_prev <- ceiling(0.10 * n_distinct(pw$sample_id))
# (b) test 1: Wilcoxon rank-sum on per-sample relative abundances, BH correction
pw_test <- wilcox_by_feature(pw, min_samples = min_prev) %>% rename(pathway = feature) %>%
  left_join(pw_desc, by = "pathway") %>% relocate(description, .after = pathway)
# Test 2: ALDEx2 on counts summed per mare and site group (12 pairs), paired, CLR, 128 MC instances, BH.
stopifnot(requireNamespace("ALDEx2", quietly = TRUE))   # used via ALDEx2:: (attaching it masks dplyr::select)
cnt <- pw %>% filter(feature %in% pw_test$pathway) %>% select(feature, sample_id, abundance) %>%
  pivot_wider(names_from = sample_id, values_from = abundance) %>% column_to_rownames("feature")
conds <- as.character(meta$group2[match(colnames(cnt), meta$sample_id)])
# paired ALDEx2 at mare level (scripts/da_helpers.R); effect sign flipped to this script's convention (> 0 = EtS)
ald <- aldex_paired(as.matrix(cnt), tibble(mare = sub("-.*$", "", colnames(cnt)), group2 = conds)) %>%
  transmute(pathway = feature, aldex_wi_p_adj, aldex_effect = -aldex_effect)
pw_test <- pw_test %>% left_join(ald, by = "pathway")
# Test 3: mare-level paired test (mean of 4 + 4 swabs per mare, exact Wilcoxon signed-rank, BH).
relw <- pw %>% filter(feature %in% pw_test$pathway) %>% mutate(mare = sub("-.*$", "", sample_id)) %>%
  group_by(feature, mare, group2) %>% summarise(x = mean(rel), .groups = "drop") %>%
  pivot_wider(names_from = group2, values_from = x)
paired <- relw %>% group_by(feature) %>%
  summarise(paired_diff_median_pctpts_EtS_minus_GCtS = 100 * median(EtS - GCtS), mares_EtS_higher = sum(EtS > GCtS),
            paired_p = suppressWarnings(wilcox.test(EtS, GCtS, paired = TRUE, exact = TRUE)$p.value), .groups = "drop") %>%
  mutate(paired_p_adj = p.adjust(paired_p, "BH")) %>% rename(pathway = feature)
# Test 4: DESeq2 (~ mare + site group), poscounts size factors, apeglm-shrunk log2 fold change.
cdat <- data.frame(mare = factor(sub("-.*$", "", colnames(cnt))),
                   group2 = factor(conds, levels = c("GCtS", "EtS")))
dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(round(as.matrix(cnt)), colData = cdat, design = ~ mare + group2))
dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq2::DESeq(dds, test = "Wald", quiet = TRUE)
dr <- DESeq2::results(dds, name = "group2_EtS_vs_GCtS", cooksCutoff = FALSE, independentFiltering = FALSE)
dsh <- suppressMessages(DESeq2::lfcShrink(dds, coef = "group2_EtS_vs_GCtS", type = "apeglm", quiet = TRUE))
dres <- tibble(pathway = rownames(dr), deseq2_log2FC_apeglm_EtS_over_GCtS = dsh$log2FoldChange,
               deseq2_p_adj = p.adjust(dr$pvalue, "BH"))
pw_test <- pw_test %>% left_join(paired, by = "pathway") %>% left_join(dres, by = "pathway")
# Primary: paired test BH < 0.05. Concordant set (consensus_sig): paired test, ALDEx2 and DESeq2 BH < 0.05, same direction.
# Main table: concordant set, |log2FC| >= 1, DESeq2 BH < 0.001 and mean >= 0.01 % in one group (removes rare pathways).
pw_test <- pw_test %>%
  mutate(primary_sig = paired_p_adj < 0.05 & sign(log2FC) == sign(paired_diff_median_pctpts_EtS_minus_GCtS),
         aldex_agrees = aldex_wi_p_adj < 0.05 & sign(aldex_effect) == sign(paired_diff_median_pctpts_EtS_minus_GCtS),
         deseq2_agrees = deseq2_p_adj < 0.05 & sign(deseq2_log2FC_apeglm_EtS_over_GCtS) == sign(log2FC),
         consensus_sig = primary_sig & aldex_agrees & deseq2_agrees,
         main_table = consensus_sig & deseq2_p_adj < 0.001 & abs(log2FC) >= 1 & pmax(mean_GCtS, mean_EtS) >= 1e-4) %>%
  arrange(desc(consensus_sig), paired_p_adj)
n_sig <- sum(pw_test$consensus_sig)
cat(sprintf("%d / %d pathways in the concordant set (paired test + ALDEx2 + DESeq2, BH < 0.05): EtS-higher %d | GCtS-higher %d\n",
            n_sig, nrow(pw_test),
            sum(pw_test$consensus_sig & pw_test$direction == "EtS_higher"),
            sum(pw_test$consensus_sig & pw_test$direction == "GCtS_higher")))
cat(sprintf("Prevalence >= %d samples: %d pathways | swab Wilcoxon: %d | paired: %d | ALDEx2: %d | DESeq2: %d | consensus: %d (DESeq2 agrees %d) | main table: %d\n",
            min_prev, nrow(pw_test), sum(pw_test$p_adj < 0.05), sum(pw_test$paired_p_adj < 0.05),
            sum(pw_test$aldex_wi_p_adj < 0.05), sum(pw_test$deseq2_p_adj < 0.05), n_sig,
            sum(pw_test$consensus_sig & pw_test$deseq2_agrees), sum(pw_test$main_table)))
# All pathways passing the prevalence filter, all tests
write.csv(pw_test %>% transmute(pathway, description, mean_GCtS_pct = 100 * mean_GCtS, mean_EtS_pct = 100 * mean_EtS,
                                log2FC_EtS_over_GCtS = log2FC, swab_wilcoxon_p_adj = p_adj,
                                paired_diff_median_pctpts_EtS_minus_GCtS, mares_EtS_higher, paired_p_adj,
                                aldex_wi_p_adj, aldex_effect, deseq2_log2FC_apeglm_EtS_over_GCtS, deseq2_p_adj,
                                primary_sig, aldex_agrees, deseq2_agrees, consensus_sig, main_table, direction),
          file.path(TAB, "picrust2_pathway_GCtS_vs_EtS.csv"), row.names = FALSE)

# ---- 3–5. Pathway contributions per family (stratified output)
cat("Loading stratified pathway contributions (large file) ...\n")
# stratified contributions: ASV-level run (script 06) if available, otherwise the equivalent family-level run (06c)
contrib_file <- c(file.path(PO, "pathways_out/path_abun_contrib.tsv.gz"),
                  file.path(PO, "pathways_out_family/path_abun_contrib.tsv.gz"))
contrib_file <- contrib_file[file.exists(contrib_file)][1]
cat("Pathway contributions from", contrib_file, "\n")
pw_family <- load_contrib_family(contrib_file)

family_pathway_tbl <- pw_family %>%
  filter(family %in% focus_families) %>%
  group_by(family, feature) %>%
  summarise(mean_GCtS = sum(contrib[group2 == "GCtS"]) / sum(meta$group2 == "GCtS"),
            mean_EtS  = sum(contrib[group2 == "EtS"])  / sum(meta$group2 == "EtS"),
            .groups = "drop") %>%
  mutate(total_mean = (mean_GCtS + mean_EtS) / 2) %>%
  group_by(family) %>% slice_max(total_mean, n = 10, with_ties = FALSE) %>% ungroup() %>%
  left_join(pw_desc, by = c("feature" = "pathway"))
write.csv(family_pathway_tbl, file.path(TAB, "picrust2_top_pathways_per_family.csv"), row.names = FALSE)

# Main table: filtered pathways with the family contributing most (share over all 96 swabs).
contrib_top <- pw_family %>% filter(feature %in% pw_test$pathway[pw_test$main_table]) %>%
  group_by(feature, family) %>% summarise(c = sum(contrib), .groups = "drop") %>%
  group_by(feature) %>% mutate(share = 100 * c / sum(c)) %>% slice_max(share, n = 1, with_ties = FALSE) %>%
  ungroup() %>% transmute(pathway = feature, main_contributor = family, main_contributor_share_pct = share)
main_tbl <- pw_test %>% filter(main_table) %>% left_join(contrib_top, by = "pathway") %>%
  transmute(pathway, description, higher_at = ifelse(log2FC > 0, "EtS", "GCtS"),
            mean_GCtS_pct = 100 * mean_GCtS, mean_EtS_pct = 100 * mean_EtS, log2FC_EtS_over_GCtS = log2FC,
            paired_p_adj, mares_EtS_higher, aldex_wi_p_adj, aldex_effect, deseq2_p_adj, main_contributor,
            main_contributor_share_pct) %>%
  arrange(higher_at, desc(abs(log2FC_EtS_over_GCtS)))
write.csv(main_tbl, file.path(TAB, "picrust2_pathway_main_table.csv"), row.names = FALSE)

# complete sample grid (absent contribution = 0) before testing
complete_family <- function(df) {
  df %>% select(feature, family, sample_id, contrib) %>%
    complete(nesting(feature, family), sample_id = meta$sample_id, fill = list(contrib = 0)) %>%
    inner_join(meta, by = "sample_id")
}
family_pw_test <- pw_family %>% filter(family %in% focus_families) %>%
  complete_family() %>%
  group_by(family) %>%
  group_modify(~ wilcox_by_feature(.x, value = "contrib")) %>% ungroup() %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05 ~ "*", TRUE ~ "ns")) %>%
  left_join(pw_desc, by = c("feature" = "pathway")) %>%
  arrange(family, p_adj)
write.csv(family_pw_test, file.path(TAB, "picrust2_family_pathway_test.csv"), row.names = FALSE)

# ---- 6. Figure: heatmap of the top 20 pathways
top_pw <- pw_test %>% filter(main_table) %>% slice_head(n = 20)
if (nrow(top_pw) > 0) {
  lab <- setNames(sprintf("%s (%s)", str_trunc(top_pw$description, 45), top_pw$pathway),
                  top_pw$pathway)
  heat_df <- pw %>% filter(feature %in% top_pw$pathway) %>%
    group_by(feature, group2) %>% summarise(mean_rel = mean(rel), .groups = "drop") %>%
    group_by(feature) %>% mutate(z = (mean_rel - mean(mean_rel)) / sd(mean_rel)) %>% ungroup() %>%
    mutate(label = factor(lab[feature], levels = rev(lab)),
           pct = 100 * mean_rel)
  p_heat <- ggplot(heat_df, aes(group2, label, fill = log10(pct))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", pct)), size = 2.4) +
    scale_fill_gradient(low = "#f7fbff", high = "#08519c", name = "log10 mean\nrel. abund. (%)") +
    theme_classic(base_size = 9) +
    labs(title = "Top 20 MetaCyc pathways: GCtS vs EtS",
         subtitle = sprintf("Consensus Wilcoxon + ALDEx2 (BH) | %d / %d pathways", n_sig, nrow(pw_test)),
         x = NULL, y = NULL)
  ggsave(file.path(FIG, "picrust2_pathway_heatmap.pdf"), p_heat, width = 7, height = 7)
  ggsave(file.path(FIG, "picrust2_pathway_heatmap.png"), p_heat, width = 7, height = 7, dpi = 300)
}

# ---- 7. Figures: per-family log2FC (EtS/GCtS)
plot_family_lollipop <- function(fam, col_val, n_top = 12) {
  df <- family_pw_test %>% filter(family == fam, !is.na(p)) %>%
    mutate(total_mean = (mean_GCtS + mean_EtS) / 2) %>%
    slice_max(total_mean, n = n_top, with_ties = FALSE) %>%
    mutate(feature = factor(feature, levels = rev(feature)))
  if (nrow(df) == 0) return(NULL)
  ggplot(df, aes(log2FC, feature)) +
    geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
    geom_segment(aes(x = 0, xend = log2FC, yend = feature), colour = col_val, linewidth = 0.8) +
    geom_point(aes(colour = sig), size = 2.5) +
    scale_colour_manual(values = c("***" = "#d62728", "**" = "#ff7f0e", "*" = "#1f77b4", "ns" = "grey60"),
                        name = "BH adj. p", drop = FALSE) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold")) +
    labs(title = fam, x = "log2FC (EtS / GCtS)", y = NULL)
}
save_panel <- function(fams, col_val, title, file, ncol = 3) {
  pl <- compact(map(fams[fams %in% family_pw_test$family], plot_family_lollipop, col_val = col_val))
  if (length(pl) == 0) return(invisible())
  nc <- min(ncol, length(pl)); nr <- ceiling(length(pl) / nc)
  fig <- wrap_plots(pl, ncol = nc) +
    plot_annotation(title = title,
                    subtitle = "log2FC > 0 = higher in EtS | log2FC < 0 = higher in GCtS",
                    theme = theme(plot.title = element_text(size = 11, face = "bold")))
  for (ext in c("pdf", "png"))
    ggsave(file.path(FIG, paste0(file, ".", ext)), fig, width = 5 * nc, height = 4 * nr, dpi = 300)
}
save_panel(gut_families, "#2ca02c", "MetaCyc pathway contributions: gut-associated families", "picrust2_gut_families_pathways")
save_panel(ets_families, "#d62728", "MetaCyc pathway contributions: EtS-associated families", "picrust2_EtS_specific_pathways", ncol = 2)
save_panel(rf_top_families, "#9467bd", "MetaCyc pathway contributions: top RF predictor families", "picrust2_RF_top_pathways")

# ---- 8. Summary
nsti <- zread(file.path(PO, "intermediate/16S_predicted.tsv.gz"))
summary_lines <- c(
  "PICRUSt2 analysis summary (mitochondria/chloroplast ASVs removed)",
  readLines(file.path(TAB, "organelle_filter_summary.txt")),
  sprintf("ASVs with predictions: %d; mean NSTI %.3f, median %.3f; ASVs NSTI > 2 (excluded): %d",
          nrow(nsti), mean(nsti$metadata_NSTI), median(nsti$metadata_NSTI), sum(nsti$metadata_NSTI > 2)),
  sprintf("MetaCyc pathways predicted: %d | present in >= %d samples (10%%): %d",
          n_distinct(pw$feature), min_prev, nrow(pw_test)),
  sprintf("Wilcoxon BH < 0.05: %d | ALDEx2 wi.eBH < 0.05: %d | consensus (both, same direction): %d (EtS-higher %d, GCtS-higher %d)",
          sum(pw_test$p_adj < 0.05), sum(pw_test$aldex_wi_p_adj < 0.05), n_sig,
          sum(pw_test$consensus_sig & pw_test$direction == "EtS_higher"),
          sum(pw_test$consensus_sig & pw_test$direction == "GCtS_higher")),
  sprintf("Main table (both adj. P < 0.001, |log2FC| >= 1, mean >= 0.01%% in one group): %d (EtS-higher %d, GCtS-higher %d)",
          nrow(main_tbl), sum(main_tbl$higher_at == "EtS"), sum(main_tbl$higher_at == "GCtS"))
)
writeLines(summary_lines, file.path(TAB, "picrust2_summary.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n\n")
cat("Top 5 EtS-higher:\n"); print(pw_test %>% filter(p_adj < 0.05, direction == "EtS_higher") %>%
                                    slice_head(n = 5) %>% select(pathway, description, log2FC, p_adj))
cat("Top 5 GCtS-higher:\n"); print(pw_test %>% filter(p_adj < 0.05, direction == "GCtS_higher") %>%
                                     slice_head(n = 5) %>% select(pathway, description, log2FC, p_adj))
