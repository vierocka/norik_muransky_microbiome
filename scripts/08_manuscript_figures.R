# 08 — Figures: composition, alpha diversity, PCoA, significant families/pathways, QC, stability, random forest.
# In: results/tables/, data/ | Out: results/figures/Fig1–4, FigS1, FigS2, FigS4–S6 (.tiff 600 dpi, .png, .pdf; FigS3 by 05d)
suppressPackageStartupMessages({ library(tidyverse); library(vegan); library(patchwork) })
set.seed(42)
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")   # fam_label()
TAB <- "results/tables"; FIG <- "results/figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
site_levels <- c("Muzzle", "Left front pastern", "Ventral abdomen", "Udder",
                 "Forehead", "Neck", "Pectoral area", "Dorsum")
grp_cols <- c(GCtS = "#0072B2", EtS = "#E69F00")   # Okabe-Ito blue/orange (colour-blind safe)
base <- theme_classic(base_size = 10, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = "black"))
th <- base + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".tiff")), p, width = w, height = h, dpi = 600, compression = "lzw")
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}
rd <- function(f, ...) read.csv(file.path(TAB, f), check.names = FALSE, ...)
# MetaCyc descriptions contain HTML entities (e.g. &beta;) -> Greek letters
greek <- function(x) {
  x <- gsub("&alpha;", "\u03b1", x); x <- gsub("&beta;", "\u03b2", x); x <- gsub("&gamma;", "\u03b3", x)
  x <- gsub("&delta;", "\u03b4", x); gsub("&[a-z]+;", "", x) }

# ============================================================ Workflow overview
filt <- readLines(file.path(TAB, "organelle_filter_summary.txt"))
n_excl <- sub(".*: ", "", filt[1]); n_asv <- sub(";.*", "", sub(".*table: ", "", grep("retained in table", filt, value = TRUE)))
n_cont <- sub(".*: ", "", grep("reagent contaminant", filt, value = TRUE)[1])
depth <- rd("diversity_alpha_tests.csv")$rarefaction_depth[1]
fam <- rd("family_wilcoxon_GCtS_vs_EtS.csv"); n_fam_sig <- sum(fam$consensus_sig)
rf <- rd("rf_oob_vs_loho.csv"); loho <- rf$value[rf$metric == "LOHO accuracy"]
pw <- rd("picrust2_pathway_GCtS_vs_EtS.csv"); psum <- readLines(file.path(TAB, "picrust2_summary.txt"))
n_pred <- as.integer(sub(" .*", "", sub(".*predicted: ", "", grep("MetaCyc pathways predicted", psum, value = TRUE))))
`%+%` <- function(a, b) paste0(a, b)   # string concatenation (masks ggplot2's %+% in this script)
boxes <- tribble(
  ~id, ~x, ~y, ~w, ~h, ~fill, ~label,
  "s",  5.0, 9.25, 9.6, 1.1, "#EEEEEE",
  "12 healthy Norik of Muráň broodmares, one stud farm, one sampling day (October 2024)\n8 body sites per mare: 96 skin swabs + 1 environmental air-exposure swab\nGround-contact sites (GCtS): muzzle, left front pastern, ventral abdomen, udder | Elevated sites (EtS): forehead, neck, pectoral area, dorsum",
  "q",  5.0, 7.85, 9.6, 0.7, "#EEEEEE",
  "16S rRNA gene V3–V4 amplicon sequencing (Illumina NovaSeq 6000, 2 × 250 bp); provider-trimmed reads",
  "d",  3.3, 6.55, 6.2, 0.95, "#DCEBF5",
  "QIIME 2: DADA2 (truncation 225 / 220 nt), amplicon sequence variants (ASVs)\nTaxonomy: naive Bayes classifier, SILVA 138\nRemoval of mitochondria / chloroplast (" %+% n_excl %+% " ASVs) → " %+% format(as.integer(n_asv), big.mark = ",") %+% " ASVs",
  "k",  8.25, 6.55, 3.1, 0.95, "#F5E6DC",
  "Kraken2 (standard database)\nconfidence / minimum-hit-group\nparameter sweep",
  "a",  1.75, 3.9, 3.1, 2.6, "#DCEBF5",
  "Composition and diversity\n\nphylum / family composition\nShannon index, observed ASVs\n(paired tests, mare and\nbody site as unit)\nBray–Curtis PERMANOVA\n(permutations within mare)\nsensitivity: dorsum,\nlibrary size, age",
  "b",  8.25, 3.9, 3.1, 2.6, "#DCEBF5",
  "Family level\n\n" %+% nrow(fam) %+% " abundant families\n(>0.5% in >4 samples)\npaired test + ALDEx2\n+ DESeq2: " %+% sum(fam$consensus_sig) %+% " differ\nKraken2 cross-check\nrandom forest (1,000 trees)\nleave-one-horse-out:\n" %+% sprintf("%.1f%%", 100 * loho) %+% " correct",
  "c",  5.0, 3.9, 3.1, 2.6, "#E6F0DC",
  "PICRUSt2 (exploratory)\n\n" %+% n_pred %+% " MetaCyc pathways\n≥10% prevalence: " %+% nrow(pw) %+% "\npaired test + ALDEx2\n+ DESeq2: " %+% sum(pw$consensus_sig) %+% "\nmain filter: " %+% sum(pw$main_table) %+% "\n(main table)",
  "o",  5.0, 1.45, 9.6, 0.75, "#FFFFFF",
  "Outputs: Tables 1–3, Figs. 1–4; supplementary Tables S1–S11 and Figs. S1–S6"
)
boxes$label[boxes$id == "d"] <- paste0("QIIME 2: DADA2 (truncation 225 / 220 nt), amplicon sequence variants (ASVs)\n",
  "Taxonomy: naive Bayes classifier, SILVA 138\nRemoval of mitochondria / chloroplast (", n_excl, " ASVs) and of the\n",
  "putative contaminant Burkholderia-Caballeronia-Paraburkholderia (", n_cont, " ASVs) → ",
  format(as.integer(n_asv), big.mark = ","), " ASVs")
arr <- tribble(~x, ~y, ~xend, ~yend,
  5.0, 8.7, 5.0, 8.22,  3.3, 7.5, 3.3, 7.05,  8.25, 7.5, 8.25, 7.05,
  1.75, 6.07, 1.75, 5.22,  5.0, 6.07, 5.0, 5.22,  6.3, 6.07, 7.6, 5.22,
  8.9, 6.07, 8.9, 5.22,
  1.75, 2.6, 1.75, 1.85,  5.0, 2.6, 5.0, 1.85,  8.25, 2.6, 8.25, 1.85)
f1 <- ggplot() +
  geom_rect(data = boxes, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill),
            colour = "grey30", linewidth = 0.3) +
  geom_text(data = boxes, aes(x, y, label = label), size = 2.7, lineheight = 0.95, family = "Helvetica") +
  geom_segment(data = arr, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.35, colour = "grey20") +
  scale_fill_identity() + coord_cartesian(xlim = c(0, 10), ylim = c(0.9, 9.9), expand = FALSE) + theme_void()
save_fig(f1, "FigS1_workflow", 8, 7)

# ============================================================ family matrix (ASV counts -> families)
alpha <- rd("diversity_alpha_per_sample.csv") %>%
  mutate(topology = factor(topology, levels = site_levels), group2 = factor(group2, levels = c("GCtS", "EtS")))
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv))
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
famname <- fam_label(tax$Taxon[match(rownames(asv), tax$`Feature ID`)], "Unassigned")
ids <- as.character(alpha$sample_id)
relm <- sweep(as.matrix(asv[, ids]), 2, colSums(asv[, ids]), "/")
famm <- rowsum(relm, famname)
info <- alpha %>% mutate(sample_id = as.character(sample_id)) %>% select(sample_id, topology, group2)

# ============================================================ Families by body site
top <- names(sort(rowMeans(famm), decreasing = TRUE))[1:12]
fdf <- as.data.frame(t(famm)) %>% rownames_to_column("sample_id") %>%
  pivot_longer(-sample_id, names_to = "family", values_to = "rel") %>%
  mutate(family = ifelse(family %in% top, family, "Other")) %>%
  group_by(sample_id, family) %>% summarise(rel = sum(rel), .groups = "drop") %>%
  left_join(info, by = "sample_id") %>%
  group_by(topology, family) %>% summarise(rel = 100 * mean(rel), .groups = "drop") %>%
  mutate(family = factor(family, levels = c(top, "Other")))
pal <- c("#1f78b4", "#e31a1c", "#33a02c", "#ff7f00", "#6a3d9a", "#b15928", "#a6cee3",
         "#fb9a99", "#b2df8a", "#fdbf6f", "#cab2d6", "#ffff99", "grey75")
f2 <- ggplot(fdf, aes(topology, rel, fill = family)) +
  geom_col(width = .75, colour = "white", linewidth = .2) +
  scale_fill_manual(values = pal, name = "Family") +
  labs(x = NULL, y = "Mean relative abundance (%)") + th +
  theme(legend.position = "right")
save_fig(f2, "Fig1_families_by_site", 7.5, 4.8)

# ============================================================ Alpha diversity
pa <- ggplot(alpha, aes(topology, shannon, fill = group2)) +
  geom_boxplot(outlier.shape = NA, width = .65) + geom_jitter(width = .15, size = .8, alpha = .7) +
  scale_fill_manual(values = grp_cols, name = "Site group") +
  labs(x = NULL, y = "Shannon index (ASV level)", tag = "A") + th
pb <- ggplot(filter(alpha, !is.na(observed_asv_rarefied)), aes(topology, observed_asv_rarefied, fill = group2)) +
  geom_boxplot(outlier.shape = NA, width = .65) + geom_jitter(width = .15, size = .8, alpha = .7) +
  scale_fill_manual(values = grp_cols, name = "Site group") +
  labs(x = NULL, y = sprintf("Observed ASVs (%s reads)", format(depth, big.mark = ",")), tag = "B") + th
save_fig(pa + pb + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "Fig2_alpha_diversity", 8, 4.2)

# ============================================================ PCoA (Bray–Curtis)
bc <- vegdist(t(famm), "bray"); pc <- cmdscale(bc, k = 2, eig = TRUE)
ve <- 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])
site_cols <- c("Muzzle" = "#1b7837", "Left front pastern" = "#5aae61", "Ventral abdomen" = "#a6dba0",
               "Udder" = "#7fbc41", "Forehead" = "#fdb863", "Neck" = "#e08214",
               "Pectoral area" = "#b35806", "Dorsum" = "#7f3b08")
pc_df <- tibble(sample_id = ids, PCo1 = pc$points[, 1], PCo2 = pc$points[, 2]) %>% left_join(info, by = "sample_id")
f4 <- ggplot(pc_df, aes(PCo1, PCo2)) +
  stat_ellipse(aes(linetype = group2), colour = "grey35") +
  geom_point(aes(colour = topology, shape = group2), size = 2.2, alpha = .9) +
  scale_colour_manual(values = site_cols, name = "Body site") +
  scale_shape_manual(values = c(GCtS = 16, EtS = 17), name = "Site group") +
  scale_linetype_manual(values = c(GCtS = "solid", EtS = "dashed"), name = "Site group") +
  labs(x = sprintf("PCo1 (%.1f%%)", ve[1]), y = sprintf("PCo2 (%.1f%%)", ve[2])) + base
save_fig(f4, "Fig3_PCoA_BrayCurtis", 6.5, 4.5)

# ============================================================ Significant families and pathways
k2 <- rd("kraken2_family_GCtS_vs_EtS.csv")
famsig <- fam %>% filter(consensus_sig) %>%   # concordant set: paired test, ALDEx2 and DESeq2 agree (script 03)
  mutate(log2FC = -log2FC_GCtS_over_EtS,                                  # EtS / GCtS, same sign as panel B
         kr = case_when(!family %in% k2$family ~ "",
                        family %in% k2$family[k2$p_adj < 0.05 & !is.na(k2$p_adj)] &
                          k2$higher_at[match(family, k2$family)] == higher_at ~ "K+",
                        TRUE ~ "K-"),
         n_dir = ifelse(higher_at == "GCtS", mares_GCtS_higher, 12 - mares_GCtS_higher),
         kr = trimws(paste0(n_dir, "/12 ", kr)),                            # mares in the same direction; Kraken2
         label = str_replace_all(family, "_", " "),   # unnamed SILVA families arrive labelled by fam_label()/fam_key() (script 02)
         label = ifelse(stable_all_variants, paste0(label, " \u25CF"), label),   # dot: stable under all ALDEx2 variants (03c)
         label = fct_reorder(label, log2FC))
p5a <- ggplot(famsig, aes(log2FC, label, fill = higher_at)) +
  geom_col(width = .7) + geom_vline(xintercept = 0, colour = "grey40", linewidth = .3) +
  geom_text(aes(x = ifelse(log2FC > 0, log2FC + 0.15, log2FC - 0.15), label = kr,
                hjust = ifelse(log2FC > 0, 0, 1)), size = 2.6) +
  scale_fill_manual(values = grp_cols, name = "Higher at") +
  scale_x_continuous(expand = expansion(mult = .3)) +
  labs(x = "log2 fold change (EtS / GCtS)", y = NULL, tag = "A") +
  base + theme(axis.text.y = element_text(size = 7.5), legend.position = "bottom")
mt <- rd("picrust2_pathway_main_table.csv") %>%
  mutate(desc = str_trunc(greek(description), 48), label = paste0(desc, " (", pathway, ")"),
         label = fct_reorder(label, log2FC_EtS_over_GCtS))
p5b <- ggplot(mt, aes(log2FC_EtS_over_GCtS, label, fill = higher_at)) +
  geom_col(width = .7) + geom_vline(xintercept = 0, colour = "grey40", linewidth = .3) +
  geom_text(aes(x = ifelse(log2FC_EtS_over_GCtS > 0, log2FC_EtS_over_GCtS + 0.1, log2FC_EtS_over_GCtS - 0.1),
                label = main_contributor, hjust = ifelse(log2FC_EtS_over_GCtS > 0, 0, 1)),
            size = 2.3, colour = "grey25") +
  scale_fill_manual(values = grp_cols, name = "Higher at") +
  scale_x_continuous(expand = expansion(mult = .75)) +
  labs(x = "log2 fold change (EtS / GCtS)", y = NULL, tag = "B") +
  base + theme(axis.text.y = element_text(size = 7), legend.position = "bottom")
save_fig(p5a + p5b + plot_layout(widths = c(1, 1.25), guides = "collect") & theme(legend.position = "bottom"),
         "Fig4_significant_families_pathways", 12, 7)

# ============================================================ Random forest
imp <- rd("rf_importance_mda.csv") %>% slice_max(MDA, n = 10) %>%
  left_join(fam %>% transmute(family, higher = ifelse(consensus_sig, higher_at, "not in concordant set")), by = "family") %>%
  mutate(family = fct_reorder(family, MDA))
p6a <- ggplot(imp, aes(MDA, family, fill = higher)) + geom_col(width = .7) +
  scale_fill_manual(values = c(grp_cols, "not in concordant set" = "grey60"), name = "Higher at") +
  labs(x = "Mean decrease in accuracy", y = NULL, tag = "A") +
  base + theme(legend.position = "bottom")
pdp <- rd("rf_partial_dependence_top4.csv") %>% mutate(family = factor(family, levels = unique(family)))
p6b <- ggplot(pdp, aes(100 * rel_abund, partial_logit_EtS)) + geom_line(colour = "grey20") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
  facet_wrap(~family, scales = "free_x", nrow = 2) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 4)) +
  labs(x = "Relative abundance (%)", y = "Partial dependence (logit, EtS)", tag = "B") +
  base + theme(strip.background = element_blank(),
               panel.spacing.x = unit(1.2, "lines"))
lp <- rd("rf_loho_predictions.csv") %>%
  mutate(topology = factor(topology, levels = site_levels), group2 = factor(group2, levels = c("GCtS", "EtS")),
         wrong = predicted != group2)
p6c <- ggplot(lp, aes(topology, prob_EtS_loho, colour = group2)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  geom_jitter(width = .15, height = 0, size = 1.6, alpha = .85) +
  geom_point(data = filter(lp, wrong), shape = 1, size = 4, colour = "black") +
  scale_colour_manual(values = grp_cols, name = "Site group") + scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Predicted probability of EtS\n(leave-one-horse-out)", tag = "C") + th
# (D) ROC curve of the leave-one-horse-out probabilities with the Youden-optimal point (script 04b)
if (file.exists(file.path(TAB, "rf_stability_roc.csv"))) {
  rc <- rd("rf_stability_roc.csv") %>% arrange(1 - specificity, sensitivity)
  st <- rd("rf_stability_summary.csv")
  yd <- rc %>% mutate(j = sensitivity + specificity - 1) %>% slice_max(j, n = 1, with_ties = FALSE)
  auc_lab <- st %>% filter(grepl("^LOHO AUC \\(95% CI, cluster", check))
  p6d <- ggplot(rc, aes(1 - specificity, sensitivity)) + geom_abline(linetype = "dotted", colour = "grey50") +
    geom_step(direction = "vh", colour = "grey20") + geom_point(data = yd, colour = grp_cols[["EtS"]], size = 2.5) +
    annotate("text", x = .55, y = .15, size = 3, hjust = 0,
             label = sprintf("AUC %.3f\n(95%% CI %s)", auc_lab$estimate, auc_lab$ci_or_range)) +
    coord_equal() + labs(x = "1 − specificity", y = "Sensitivity (EtS)", tag = "D") + base
  # (E) accuracy of the repeated leave-one-horse-out runs: observed, 20 seeds, noise 1–10 %, labels permuted
  bl <- rd("rf_baseline_single_variable.csv")[2, ]
  ru <- rd("rf_stability_runs.csv") %>%
    bind_rows(tibble(check = paste(bl$feature, "alone (threshold)"), rep = 1, accuracy = bl$loho_accuracy, auc = bl$auc)) %>%
    mutate(check = factor(check, levels = rev(c("observed (script 04)", "random seeds", "noise 1%", "noise 2%",
                                                "noise 5%", "noise 10%", paste(bl$feature, "alone (threshold)"),
                                                "labels permuted within mare"))),
           type = ifelse(check == "labels permuted within mare", "null (permuted)", "model"))
  p6e <- ggplot(ru, aes(accuracy, check, colour = type)) +
    geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey50") +
    geom_jitter(height = .15, width = 0, size = 1.2, alpha = .7) +
    scale_colour_manual(values = c(model = "grey20", `null (permuted)` = "grey65"), guide = "none") +
    scale_y_discrete(labels = c(`observed (script 04)` = "random forest (observed)")) + scale_x_continuous(limits = c(0, 1)) +
    labs(x = "Leave-one-horse-out accuracy", y = NULL, tag = "E") + base
  save_fig((p6a | p6b) / p6c / (p6d | p6e) + plot_layout(heights = c(1, 0.8, 0.9)), "FigS6_random_forest", 11, 11.5)
} else save_fig((p6a | p6b) / p6c + plot_layout(heights = c(1, 0.9)), "FigS6_random_forest", 10, 8)


# ============================================================ Read quality (provider-trimmed reads)
fq <- read.csv("data/fastqc_summary_long.csv")
qd <- fq %>% filter(module == "quality_median")
pq <- ggplot(qd, aes(x, y, group = sample)) + geom_line(alpha = .25, linewidth = .3, colour = "grey30") +
  facet_wrap(~read, labeller = as_labeller(c(R1 = "Forward reads (R1)", R2 = "Reverse reads (R2)"))) +
  coord_cartesian(ylim = c(0, 41)) + labs(x = "Position in read (bp)", y = "Median quality score", tag = "A") +
  base + theme(strip.background = element_blank())
gc <- fq %>% filter(module == "gc") %>% group_by(read, x) %>% summarise(y = sum(y), .groups = "drop") %>%
  group_by(read) %>% mutate(y = 100 * y / sum(y))
pg <- ggplot(gc, aes(x, y, colour = read)) + geom_line() + scale_colour_manual(values = c(R1 = "grey20", R2 = "grey60"), name = NULL) +
  labs(x = "GC content (%)", y = "Reads (%)", tag = "B") + base
ln <- fq %>% filter(module == "length") %>% group_by(read, x) %>% summarise(y = sum(y), .groups = "drop") %>%
  group_by(read) %>% mutate(y = 100 * y / sum(y)) %>% filter(y > 0.05)
pl <- ggplot(ln, aes(x, y, fill = read)) + geom_col(position = "dodge", width = 1.6) +
  scale_fill_manual(values = c(R1 = "grey20", R2 = "grey60"), name = NULL) +
  coord_cartesian(xlim = c(200, 235)) +   # about 2 % of reads are shorter than 200 bp (see legend)
  labs(x = "Read length (bp)", y = "Reads (%)", tag = "C") + base
rc <- read.csv("data/read_counts_raw_trimmed.csv") %>% filter(topology != "Environment") %>%
  mutate(topology = factor(trimws(topology), levels = site_levels), kept = 100 * trimmed_read_pairs / raw_read_pairs)
pr <- ggplot(rc, aes(topology, trimmed_read_pairs / 1000)) + geom_boxplot(outlier.shape = NA, width = .6) +
  geom_jitter(width = .15, size = .8, alpha = .7) + labs(x = NULL, y = "Read pairs per swab (thousands)", tag = "D") + th
pk <- ggplot(rc, aes(topology, kept)) + geom_boxplot(outlier.shape = NA, width = .6) +
  geom_jitter(width = .15, size = .8, alpha = .7) + labs(x = NULL, y = "Read pairs kept after trimming (%)", tag = "E") + th
save_fig((pq | pg | pl) / (pr | pk), "FigS2_read_quality", 11, 7.5)

# ============================================================ Kraken2 parameter sweep
kp <- read.csv("data/kraken2_parameter_summary.csv") %>%
  mutate(sample_id = sub("_S[0-9]+$", "", ID), classified = 100 - Unclassified) %>%
  left_join(read.csv("data/metadata.csv") %>% transmute(sample_id = as.character(sample_id), topology = trimws(topology)),
            by = "sample_id") %>% filter(topology != "Environment")
pa3 <- kp %>% filter(MinimumHitGroups %in% c(2, 5)) %>% group_by(confidence, MinimumHitGroups) %>%
  summarise(m = mean(classified), s = sd(classified), .groups = "drop") %>%
  ggplot(aes(confidence, m, colour = factor(MinimumHitGroups))) + geom_line() + geom_point() +
  geom_errorbar(aes(ymin = m - s, ymax = m + s), width = .015) +
  scale_colour_manual(values = c("2" = "grey20", "5" = "grey60"), name = "Minimum hit groups") +
  coord_cartesian(ylim = c(0, 100)) + labs(x = "Confidence threshold", y = "Classified reads (%, mean ± SD)", tag = "A") +
  base + theme(legend.position = "bottom")
pb3 <- kp %>% filter(confidence == 0) %>% group_by(MinimumHitGroups) %>%
  summarise(m = mean(classified), s = sd(classified), .groups = "drop") %>%
  ggplot(aes(factor(MinimumHitGroups), m)) + geom_col(fill = "grey60", width = .6) +
  geom_errorbar(aes(ymin = m - s, ymax = m + s), width = .2) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Minimum hit groups (confidence 0)", y = "Classified reads (%, mean ± SD)", tag = "B") + base
pc3 <- kp %>% filter((confidence == 0.1 & MinimumHitGroups == 2) | (confidence == 0.33 & MinimumHitGroups == 5)) %>%
  mutate(setting = ifelse(confidence == 0.1, "Permissive (0.1 / 2)", "Stringent (0.33 / 5)"),
         topology = factor(topology, levels = site_levels)) %>%
  ggplot(aes(topology, classified, fill = setting)) + geom_boxplot(outlier.size = .6, width = .7) +
  scale_fill_manual(values = c("Permissive (0.1 / 2)" = "grey85", "Stringent (0.33 / 5)" = "grey45"), name = "Setting") +
  coord_cartesian(ylim = c(0, 100)) + labs(x = NULL, y = "Classified reads (%)", tag = "C") + th
save_fig((pa3 | pb3) / pc3, "FigS4_kraken2_parameters", 9, 7.5)
cat("Figures saved\n")

# ============================================================ Stability to noise and index swapping (03b)
if (file.exists(file.path(TAB, "hopping_stability_families.csv"))) {
  lf <- function(f, type) rd(f) %>% filter(original_differs) %>%
    pivot_longer(starts_with("pct_differ"), names_to = "level", values_to = "pct") %>%
    mutate(level = as.numeric(sub("pct_differ_noise_", "", level)), type = type)
  fs <- bind_rows(lf("noise_stability_families.csv", "Noise on counts (CV, %)"),
                  lf("hopping_stability_families.csv", "Index swapping (% of reads)")) %>%
    mutate(family = fct_reorder(gsub("_", " ", family), pct, .fun = mean), level = factor(level, levels = sort(unique(level))),
           type = factor(type, levels = c("Noise on counts (CV, %)", "Index swapping (% of reads)")),
           higher = ifelse(original_higher_at == "GCtS", "GCtS", "EtS"))
  p7a <- ggplot(fs, aes(level, family, fill = pct)) + geom_tile(colour = "white") +
    geom_text(aes(label = round(pct)), size = 2.4) +
    scale_fill_gradient(low = "white", high = "grey35", limits = c(0, 100), name = "% of simulations\nstill differing") +
    facet_grid(higher ~ type, scales = "free", space = "free") + labs(x = NULL, y = NULL, tag = "A") +
    base + theme(strip.background = element_blank())
  ss <- bind_rows(rd("noise_stability_summary.csv") %>% mutate(type = "Noise on counts (CV, %)"),
                  rd("hopping_stability_summary.csv") %>% mutate(type = "Index swapping (% of reads)")) %>%
    mutate(type = factor(type, levels = c("Noise on counts (CV, %)", "Index swapping (% of reads)")))
  p7b <- ggplot(ss, aes(level_pct, original_kept_median)) +
    geom_linerange(aes(ymin = original_kept_min, ymax = original_kept_median), colour = "grey50") +
    geom_point(size = 2) + geom_hline(aes(yintercept = original_families_differing), linetype = "dotted") +
    facet_wrap(~type, scales = "free_x") + scale_y_continuous(limits = c(0, NA)) +
    labs(x = "Level (%)", y = "Original families still differing\n(median; line to minimum)", tag = "B") +
    base + theme(strip.background = element_blank())
  save_fig(p7a / p7b + plot_layout(heights = c(2.2, 1)), "FigS5_noise_index_swapping", 9, 10)
}
