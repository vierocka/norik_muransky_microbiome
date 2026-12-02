# 04 — Descriptive statistics, alpha/beta diversity (LMM, PERMANOVA), sensitivity analyses, age, random forest.
# In: data/, denoising-stats.qza | Out: results/tables/descriptive_*, diversity_*, age_*, rf_*
suppressPackageStartupMessages({
  library(tidyverse); library(vegan); library(lme4); library(lmerTest)
})
set.seed(42)
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")   # fam_label()
TAB <- "results/tables"; FIG <- "results/figures"
dir.create(TAB, showWarnings = FALSE, recursive = TRUE); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

grp <- function(site) case_when(
  site %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder") ~ "GCtS",
  site %in% c("Dorsum", "Forehead", "Neck", "Pectoral area") ~ "EtS",
  TRUE ~ "Environment")
site_levels <- c("Muzzle", "Left front pastern", "Ventral abdomen", "Udder",
                 "Forehead", "Neck", "Pectoral area", "Dorsum")

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>%
  mutate(across(everything(), trimws), age = as.numeric(age),
         horse = sub("-.*", "", sample_id), group2 = grp(topology))
animals <- meta %>% filter(topology != "Environment") %>%
  mutate(topology = factor(topology, levels = site_levels),
         group2 = factor(group2, levels = c("GCtS", "EtS")))

# ---------------------------------------------------------------- reads
reads <- read.csv("data/read_counts_raw_trimmed.csv") %>%
  transmute(sample_id = sub("_S[0-9]+$", "", sample), raw = raw_read_pairs, trimmed = trimmed_read_pairs)
tmp <- tempfile(); dir.create(tmp)
unzip("denoising-stats.qza", exdir = tmp)
den <- read.delim(list.files(tmp, "stats.tsv", recursive = TRUE, full.names = TRUE)[1],
                  comment.char = "#", header = FALSE)
names(den) <- c("sample", "input", "filtered", "pct_filtered", "denoised", "merged",
                "pct_merged", "nonchim", "pct_nonchim")
den <- den %>% transmute(sample_id = sub("_S[0-9]+$", "", sample), dada2_nonchimeric = nonchim)

asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv))
asv <- as.matrix(asv)
final_reads <- tibble(sample_id = colnames(asv), final = colSums(asv),
                      n_asv = colSums(asv > 0))
read_tbl <- meta %>% select(sample_id, horse, topology, group2) %>%
  left_join(reads, by = "sample_id") %>% left_join(den, by = "sample_id") %>%
  left_join(final_reads, by = "sample_id")
write.csv(read_tbl, file.path(TAB, "descriptive_reads_per_sample.csv"), row.names = FALSE)

# ---------------------------------------------------------------- Mare table (age and other characteristics, reads, ASVs)
horse_info <- tribble(
  ~horse, ~code, ~birth_year, ~coat,
  "2",  "PIN", 2010, "Dark bay, star",
  "3",  "ZON", 2016, "Light bay, star and stripe, snip",
  "4",  "UMK", 2014, "Black, large star",
  "5",  "ZOS", 2016, "Dark bay",
  "6",  "UGL", 2014, "Dark bay",
  "7",  "BET", 2018, "Bay, large star",
  "8",  "ADR", 2017, "Black, large star, white upper lip",
  "9",  "CUM", 2019, "Black, small blaze, snip",
  "10", "OSK", 2009, "Black, stripe",
  "11", "OLI", 2009, "Black, blaze, small snip",
  "12", "ULT", 2014, "Black, star and stripe, snip",
  "13", "AME", 2017, "Black, small blaze")
t1h <- read_tbl %>% filter(topology != "Environment") %>%
  group_by(horse) %>%
  summarise(n_samples = n(),
            reads_median = median(final), reads_min = min(final), reads_max = max(final),
            asv_median = median(n_asv), .groups = "drop") %>%
  left_join(horse_info, by = "horse") %>%
  left_join(animals %>% distinct(horse, age), by = "horse") %>%
  mutate(horse_n = as.integer(horse)) %>% arrange(horse_n) %>%
  transmute(Horse = paste0("H", horse_n - 1), Code = code, `Birth year` = birth_year,
            `Age (years)` = age, Coat = coat, `Samples (n)` = n_samples,
            `Reads per sample, median (range)` = sprintf("%s (%s–%s)",
              format(reads_median, big.mark = ","), format(reads_min, big.mark = ","),
              format(reads_max, big.mark = ",")),
            `ASVs per sample, median` = asv_median)
write.csv(t1h, file.path(TAB, "Table1_mares.csv"), row.names = FALSE)

t1s <- read_tbl %>% filter(topology != "Environment") %>%
  mutate(topology = factor(topology, levels = site_levels)) %>%
  group_by(`Site group` = group2, `Body site` = topology) %>%
  summarise(`Samples (n)` = n(),
            `Raw read pairs, median` = median(raw),
            `Final reads, median (range)` = sprintf("%s (%s–%s)", format(median(final), big.mark = ","),
                                                    format(min(final), big.mark = ","), format(max(final), big.mark = ",")),
            `ASVs, median (IQR)` = sprintf("%d (%d–%d)", as.integer(median(n_asv)),
                                           as.integer(quantile(n_asv, .25)), as.integer(quantile(n_asv, .75))),
            .groups = "drop")
env <- read_tbl %>% filter(topology == "Environment")
t1s <- bind_rows(t1s %>% mutate(across(everything(), as.character)),
                 tibble(`Site group` = "Environmental reference", `Body site` = "Air exposure (~20 s)",
                        `Samples (n)` = "1", `Raw read pairs, median` = as.character(env$raw),
                        `Final reads, median (range)` = as.character(env$final),
                        `ASVs, median (IQR)` = as.character(env$n_asv)))
write.csv(t1s, file.path(TAB, "Table2_sites.csv"), row.names = FALSE)

# ---------------------------------------------------------------- composition
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE) %>%
  transmute(asv = `Feature ID`,
            phylum = str_match(Taxon, "p__([^;]+)")[, 2] %>% replace_na("Unassigned"),
            family = fam_label(Taxon, "Unassigned"))
rel <- sweep(asv, 2, colSums(asv), "/")
phy <- rowsum(rel, tax$phylum[match(rownames(rel), tax$asv)])
phy_long <- as.data.frame(t(phy)) %>% rownames_to_column("sample_id") %>%
  pivot_longer(-sample_id, names_to = "phylum", values_to = "rel") %>%
  left_join(meta %>% select(sample_id, topology, group2), by = "sample_id")
phy_site <- phy_long %>% group_by(topology, phylum) %>%
  summarise(mean_pct = 100 * mean(rel), .groups = "drop") %>%
  pivot_wider(names_from = topology, values_from = mean_pct) %>%
  mutate(overall = rowMeans(across(any_of(site_levels)))) %>% arrange(desc(overall))
write.csv(phy_site, file.path(TAB, "descriptive_phylum_by_site.csv"), row.names = FALSE)

fam <- rowsum(rel, tax$family[match(rownames(rel), tax$asv)])
fam_site <- as.data.frame(t(fam)) %>% rownames_to_column("sample_id") %>%
  pivot_longer(-sample_id, names_to = "family", values_to = "rel") %>%
  left_join(meta %>% select(sample_id, topology, group2), by = "sample_id") %>%
  filter(topology != "Environment") %>%
  group_by(family) %>%
  summarise(mean_pct_all = 100 * mean(rel), mean_pct_GCtS = 100 * mean(rel[group2 == "GCtS"]),
            mean_pct_EtS = 100 * mean(rel[group2 == "EtS"]), prevalence = mean(rel > 0),
            .groups = "drop") %>% arrange(desc(mean_pct_all))
write.csv(fam_site, file.path(TAB, "descriptive_family_overall.csv"), row.names = FALSE)

# ---------------------------------------------------------------- alpha diversity (ASV level)
an_ids <- animals$sample_id
# Observed ASVs: rarefied to the 5th-lowest library, mean of 100 subsamples (samples below that depth = NA).
depth <- sort(colSums(asv[, an_ids]))[5]
ok <- an_ids[colSums(asv[, an_ids]) >= depth]
set.seed(42)
obs_rep <- replicate(100, colSums(t(rrarefy(t(asv[, ok]), depth)) > 0))
obs <- setNames(rep(NA_real_, length(an_ids)), an_ids); obs[ok] <- rowMeans(obs_rep)
alpha <- tibble(sample_id = an_ids,
                observed_asv_rarefied = obs,
                shannon = diversity(t(asv[, an_ids]), "shannon")) %>%
  left_join(animals, by = "sample_id")
contrib <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE)
fam_cols <- setdiff(names(contrib), c("sample_id", "topology"))
alpha <- alpha %>% left_join(contrib %>% transmute(sample_id = as.character(sample_id),
                                     family_richness46 = rowSums(across(all_of(fam_cols)) > 0)),
                             by = "sample_id")
write.csv(alpha, file.path(TAB, "diversity_alpha_per_sample.csv"), row.names = FALSE)

alpha_tests <- map_dfr(c("observed_asv_rarefied", "shannon", "family_richness46"), function(v) {
  m <- lmer(as.formula(paste(v, "~ group2 + (1|horse)")), data = alpha)
  # 8 sites per mare: Friedman test blocked by mare (mares with all 8 sites) and LMM site + (1|mare), LRT (ML)
  cc <- alpha %>% filter(!is.na(.data[[v]])) %>% group_by(horse) %>% filter(n_distinct(topology) == 8) %>% ungroup()
  fr <- friedman.test(as.formula(paste(v, "~ topology | horse")), data = cc)
  d_ <- alpha %>% filter(!is.na(.data[[v]]))
  m1 <- lmer(as.formula(paste(v, "~ topology + (1|horse)")), data = d_, REML = FALSE)
  m0 <- lmer(as.formula(paste(v, "~ 1 + (1|horse)")), data = d_, REML = FALSE)
  lr <- anova(m0, m1)
  tibble(metric = v, n = sum(!is.na(alpha[[v]])),
         mean_GCtS = mean(alpha[[v]][alpha$group2 == "GCtS"], na.rm = TRUE),
         mean_EtS = mean(alpha[[v]][alpha$group2 == "EtS"], na.rm = TRUE),
         sd_GCtS = sd(alpha[[v]][alpha$group2 == "GCtS"], na.rm = TRUE),
         sd_EtS = sd(alpha[[v]][alpha$group2 == "EtS"], na.rm = TRUE),
         lmm_estimate_EtS = fixef(m)[2], lmm_p = summary(m)$coefficients[2, 5],
         friedman_site_chi2 = unname(fr$statistic), friedman_site_p = fr$p.value, friedman_n_mares = n_distinct(cc$horse),
         lmm_site_chi2 = lr$Chisq[2], lmm_site_df = lr$Df[2], lmm_site_p = lr$`Pr(>Chisq)`[2])
}) %>% mutate(rarefaction_depth = depth)
write.csv(alpha_tests, file.path(TAB, "diversity_alpha_tests.csv"), row.names = FALSE)
alpha_site <- alpha %>% group_by(topology) %>%
  summarise(across(c(observed_asv_rarefied, shannon, family_richness46),
                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))), .groups = "drop")
write.csv(alpha_site, file.path(TAB, "diversity_alpha_by_site.csv"), row.names = FALSE)

# ---------------------------------------------------------------- beta diversity
fam_rel_an <- t(fam[, an_ids])
bc <- vegdist(fam_rel_an, "bray")
perm <- how(nperm = 999, blocks = factor(animals$horse))
ad_group <- adonis2(bc ~ group2, data = animals, permutations = perm)
ad_site  <- adonis2(bc ~ topology, data = animals, permutations = perm)
ad_horse <- adonis2(bc ~ horse, data = animals, permutations = how(nperm = 999, blocks = factor(animals$topology)))
# Marginal tests: body site permuted within mare; mare permuted within body site (cannot be tested within mare).
ad_both  <- adonis2(bc ~ topology + horse, data = animals, by = "margin",
                    permutations = how(nperm = 999, blocks = factor(animals$horse)))
ad_both_h <- adonis2(bc ~ topology + horse, data = animals, by = "margin",
                     permutations = how(nperm = 999, blocks = factor(animals$topology)))
disp <- betadisper(bc, animals$group2); disp_p <- permutest(disp, permutations = 999)$tab[1, "Pr(>F)"]
beta_tbl <- bind_rows(
  tibble(model = "site group (GCtS vs EtS), permutations within horse", R2 = ad_group$R2[1], F = ad_group$F[1], p = ad_group$`Pr(>F)`[1]),
  tibble(model = "body site (8 levels), permutations within horse", R2 = ad_site$R2[1], F = ad_site$F[1], p = ad_site$`Pr(>F)`[1]),
  tibble(model = "horse (12 levels), permutations within body site", R2 = ad_horse$R2[1], F = ad_horse$F[1], p = ad_horse$`Pr(>F)`[1]),
  tibble(model = "marginal: body site | horse", R2 = ad_both$R2[1], F = ad_both$F[1], p = ad_both$`Pr(>F)`[1]),
  tibble(model = "marginal: horse | body site", R2 = ad_both_h$R2[2], F = ad_both_h$F[2], p = ad_both_h$`Pr(>F)`[2]),
  tibble(model = "dispersion GCtS vs EtS (betadisper)", R2 = NA, F = NA, p = disp_p,
         note = sprintf("mean distance to centroid GCtS %.3f, EtS %.3f",
                        disp$group.distances["GCtS"], disp$group.distances["EtS"])))
write.csv(beta_tbl, file.path(TAB, "diversity_beta_permanova.csv"), row.names = FALSE)

pc <- cmdscale(bc, k = 2, eig = TRUE)
ve <- 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])
pc_df <- tibble(sample_id = an_ids, PCo1 = pc$points[, 1], PCo2 = pc$points[, 2]) %>%
  left_join(animals, by = "sample_id")
p_pcoa <- ggplot(pc_df, aes(PCo1, PCo2, colour = topology, shape = group2)) +
  geom_point(size = 2.3, alpha = .85) + stat_ellipse(aes(group = group2, linetype = group2), colour = "grey30") +
  scale_colour_brewer(palette = "Paired", name = "Body site") + scale_shape_manual(values = c(16, 17), name = "Site group") +
  scale_linetype_discrete(name = "Site group") +
  labs(x = sprintf("PCoA 1 (%.1f%%)", ve[1]), y = sprintf("PCoA 2 (%.1f%%)", ve[2]),
       subtitle = sprintf("Bray–Curtis, family level | PERMANOVA site group R² = %.3f, p = %.3f",
                          ad_group$R2[1], ad_group$`Pr(>F)`[1])) +
  theme_classic(base_size = 10)
for (e in c("pdf", "png")) ggsave(file.path(FIG, paste0("diversity_pcoa_braycurtis.", e)), p_pcoa, width = 7, height = 5, dpi = 300)

p_alpha <- alpha %>% pivot_longer(c(shannon, observed_asv_rarefied), names_to = "metric") %>%
  mutate(metric = recode(metric, shannon = "Shannon index (ASV)",
                         observed_asv_rarefied = sprintf("Observed ASVs (rarefied to %d)", depth))) %>%
  ggplot(aes(topology, value, fill = group2)) + geom_boxplot(outlier.size = .8) +
  geom_jitter(width = .15, size = .7, alpha = .6) + facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = c(GCtS = "#66c2a5", EtS = "#fc8d62"), name = "Site group") +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
for (e in c("pdf", "png")) ggsave(file.path(FIG, paste0("diversity_alpha_by_site.", e)), p_alpha, width = 9, height = 4, dpi = 300)

# ---------------------------------------------------------------- age (years at sampling)
age_site <- alpha %>% group_by(topology) %>%
  summarise(rho_family = cor.test(family_richness46, age, method = "spearman", exact = FALSE)$estimate,
            p_family = cor.test(family_richness46, age, method = "spearman", exact = FALSE)$p.value,
            rho_shannon = cor.test(shannon, age, method = "spearman", exact = FALSE)$estimate,
            p_shannon = cor.test(shannon, age, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_family_BH = p.adjust(p_family, "BH"), p_shannon_BH = p.adjust(p_shannon, "BH"))
write.csv(age_site, file.path(TAB, "age_spearman_by_site.csv"), row.names = FALSE)

g_age <- glmer(family_richness46 ~ group2 + scale(age) + (1 | horse), data = alpha, family = poisson)
l_age <- lmer(shannon ~ group2 + age + (1 | horse), data = alpha)
# age is a mare-level variable: marginal F of age (bc ~ age + body site) tested by permuting ages among the 12 mares
ad_age <- adonis2(bc ~ age + topology, data = animals, permutations = 2, by = "margin")   # F only; P from the mare-level permutation below
mare_age <- tapply(animals$age, animals$horse, first)
set.seed(42)
f_perm <- replicate(999, {
  pa <- setNames(sample(mare_age), names(mare_age)); d <- animals; d$age <- pa[as.character(d$horse)]
  adonis2(bc ~ age + topology, data = d, permutations = 2, by = "margin")$F[1] })
ad_age$`Pr(>F)`[1] <- (1 + sum(f_perm >= ad_age$F[1])) / 1000
age_models <- bind_rows(
  as.data.frame(summary(g_age)$coefficients) %>% rownames_to_column("term") %>%
    mutate(model = "GLMM Poisson: family richness ~ site group + age(z) + (1|horse)"),
  as.data.frame(summary(l_age)$coefficients) %>% rownames_to_column("term") %>%
    mutate(model = "LMM: Shannon ~ site group + age + (1|horse)"),
  tibble(term = "age (marginal, PERMANOVA Bray–Curtis ~ age + body site)",
         Estimate = ad_age$R2[1], `Pr(>|z|)` = ad_age$`Pr(>F)`[1], model = "PERMANOVA (R2 in Estimate)"))
write.csv(age_models, file.path(TAB, "age_models.csv"), row.names = FALSE)

# ---------------------------------------------------------------- summary printout
cat("Reads (horse samples, final):", sprintf("total %s; median %s (range %s–%s)\n",
    sum(read_tbl$final[read_tbl$group2 != "Environment"]),
    median(read_tbl$final[read_tbl$group2 != "Environment"]),
    min(read_tbl$final[read_tbl$group2 != "Environment"]),
    max(read_tbl$final[read_tbl$group2 != "Environment"])))
cat("Environment sample final reads:", env$final, " ASVs:", env$n_asv, "\n")
cat("ASVs total:", nrow(asv), " families total (incl. unassigned):", nrow(fam),
    " phyla:", nrow(phy), "\n")
cat("Rarefaction depth:", depth, "\n"); print(alpha_tests)
print(beta_tbl); print(age_site); print(age_models)
cat("Top phyla:\n"); print(head(phy_site %>% select(phylum, overall), 8))
cat("Top families:\n"); print(head(fam_site, 12))

# ---------------------------------------------------------------- sensitivity: dorsum excluded
nd <- animals$topology != "Dorsum"
bc_nd <- vegdist(fam_rel_an[nd, ], "bray")
an_nd <- droplevels(animals[nd, ])
ad_nd <- adonis2(bc_nd ~ group2, data = an_nd,
                 permutations = how(nperm = 999, blocks = factor(an_nd$horse)))
al_nd <- alpha %>% filter(topology != "Dorsum") %>% droplevels()
sens <- bind_rows(
  tibble(analysis = "PERMANOVA Bray–Curtis GCtS vs EtS, dorsum excluded",
         estimate = ad_nd$R2[1], p = ad_nd$`Pr(>F)`[1]),
  map_dfr(c("shannon", "observed_asv_rarefied", "family_richness46"), function(v) {
    m <- lmer(as.formula(paste(v, "~ group2 + (1|horse)")), data = al_nd)
    tibble(analysis = paste("LMM", v, "EtS vs GCtS, dorsum excluded"),
           estimate = fixef(m)[2], p = summary(m)$coefficients[2, 5])
  }))
write.csv(sens, file.path(TAB, "diversity_sensitivity_no_dorsum.csv"), row.names = FALSE)
print(sens)

# ---------------------------------------------------------------- random forest: OOB vs leave-one-horse-out (LOHO)
suppressPackageStartupMessages({ library(randomForest); library(pROC) })
X <- contrib %>% select(-topology) %>% mutate(sample_id = as.character(sample_id)) %>%
  inner_join(animals %>% select(sample_id, horse, group2, topology), by = "sample_id")
Xm <- as.matrix(X[, fam_cols]); colnames(Xm) <- make.names(colnames(Xm)); y <- X$group2
rf <- randomForest(Xm, y, ntree = 1000, importance = TRUE)
oob_acc <- 1 - tail(rf$err.rate[, "OOB"], 1)
oob_auc <- as.numeric(auc(roc(y, rf$votes[, "EtS"], levels = c("GCtS", "EtS"), quiet = TRUE)))
prob <- numeric(nrow(X))
for (h in unique(X$horse)) {
  te <- X$horse == h
  m <- randomForest(Xm[!te, ], droplevels(y[!te]), ntree = 1000)
  prob[te] <- predict(m, Xm[te, ], type = "prob")[, "EtS"]
}
loho_pred <- ifelse(prob > 0.5, "EtS", "GCtS")
loho_auc <- as.numeric(auc(roc(y, prob, levels = c("GCtS", "EtS"), quiet = TRUE)))
mis <- X %>% mutate(prob_EtS = prob, pred = loho_pred) %>% filter(pred != group2) %>%
  select(sample_id, topology, group2, prob_EtS)
rf_tbl <- tibble(metric = c("OOB accuracy", "OOB AUC", "LOHO accuracy", "LOHO AUC", "LOHO misclassified (n)"),
                 value = c(oob_acc, oob_auc, mean(loho_pred == y), loho_auc, nrow(mis)))
write.csv(rf_tbl, file.path(TAB, "rf_oob_vs_loho.csv"), row.names = FALSE)
write.csv(mis, file.path(TAB, "rf_loho_misclassified.csv"), row.names = FALSE)
imp <- importance(rf, type = 1, scale = TRUE)
write.csv(tibble(family = fam_cols[match(rownames(imp), make.names(fam_cols))], MDA = imp[, 1]) %>% arrange(desc(MDA)), file.path(TAB, "rf_importance_mda.csv"), row.names = FALSE)
# LOHO probabilities per swab and partial dependence of the four most important families.
write.csv(X %>% transmute(sample_id, horse, topology, group2, prob_EtS_loho = prob, predicted = loho_pred),
          file.path(TAB, "rf_loho_predictions.csv"), row.names = FALSE)
top4 <- rownames(imp)[order(-imp[, 1])][1:4]
pd <- map_dfr(top4, function(v) {
  pp <- do.call(partialPlot, list(x = rf, pred.data = as.data.frame(Xm), x.var = v, which.class = "EtS",
                                 plot = FALSE, n.pt = 50))   # do.call: partialPlot uses non-standard evaluation
  tibble(family = fam_cols[match(v, make.names(fam_cols))], rel_abund = pp$x, partial_logit_EtS = pp$y)
})
write.csv(pd, file.path(TAB, "rf_partial_dependence_top4.csv"), row.names = FALSE)
print(rf_tbl); print(mis); print(head(sort(imp[, 1], decreasing = TRUE), 8))

# ---------------------------------------------------------------- sensitivity: library size / low-depth samples
lib <- colSums(asv[, an_ids])
animals$log_depth <- log10(lib[animals$sample_id])
alpha$log_depth <- log10(lib[alpha$sample_id])
ad_depth <- adonis2(bc ~ log_depth + topology, data = animals, by = "margin",
                    permutations = how(nperm = 999, blocks = factor(animals$horse)))
lowd <- names(lib)[lib < depth]
keep <- !(animals$sample_id %in% lowd)
an_k <- droplevels(animals[keep, ])
ad_k <- adonis2(vegdist(fam_rel_an[keep, ], "bray") ~ group2, data = an_k,
                permutations = how(nperm = 999, blocks = factor(an_k$horse)))
m_k <- lmer(shannon ~ group2 + (1 | horse), data = filter(alpha, !sample_id %in% lowd))
m_d <- lmer(shannon ~ group2 + log_depth + (1 | horse), data = alpha)
ct <- cor.test(alpha$shannon, alpha$log_depth, method = "spearman", exact = FALSE)
depth_tbl <- tibble(
  analysis = c("PERMANOVA marginal R2: log10 library size (after body site)",
               "PERMANOVA marginal R2: body site (after log10 library size)",
               sprintf("PERMANOVA GCtS vs EtS excluding %d samples < %d reads (%s)", length(lowd), depth, paste(lowd, collapse = ", ")),
               "LMM Shannon EtS vs GCtS excluding low-depth samples",
               "LMM Shannon EtS vs GCtS adjusted for log10 library size",
               "LMM Shannon: log10 library size coefficient",
               "Spearman Shannon vs log10 library size"),
  estimate = c(ad_depth$R2[1], ad_depth$R2[2], ad_k$R2[1], fixef(m_k)[2], fixef(m_d)[2], fixef(m_d)[3], ct$estimate),
  p = c(ad_depth$`Pr(>F)`[1], ad_depth$`Pr(>F)`[2], ad_k$`Pr(>F)`[1], summary(m_k)$coefficients[2, 5],
        summary(m_d)$coefficients[2, 5], summary(m_d)$coefficients[3, 5], ct$p.value))
write.csv(depth_tbl, file.path(TAB, "diversity_sensitivity_library_size.csv"), row.names = FALSE)
print(depth_tbl, width = 200)

# ---- Consistency across mares: Shannon and Deinococcaceae share per mare, GCtS vs EtS
famx <- contrib %>% filter(topology != "Environment") %>% mutate(sample_id = as.character(sample_id)) %>%
  select(sample_id, Deinococcaceae) %>% inner_join(alpha %>% select(sample_id, horse, group2, shannon), by = "sample_id")
per_mare <- famx %>% group_by(horse, group2) %>%
  summarise(shannon = mean(shannon), deino = mean(Deinococcaceae), .groups = "drop") %>%
  pivot_wider(names_from = group2, values_from = c(shannon, deino))
mare_tbl <- tibble(n_mares = nrow(per_mare),
                   shannon_GCtS_higher = sum(per_mare$shannon_GCtS > per_mare$shannon_EtS),
                   deinococcaceae_EtS_higher = sum(per_mare$deino_EtS > per_mare$deino_GCtS))
write.csv(mare_tbl, file.path(TAB, "consistency_per_mare.csv"), row.names = FALSE)
print(mare_tbl)
