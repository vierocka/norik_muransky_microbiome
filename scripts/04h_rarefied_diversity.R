# 04h — Sensitivity: Shannon index and Bray–Curtis after rarefaction (mean of 100 subsamples) vs unrarefied counts.
# Rarefaction controls uneven sequencing depth for alpha and beta diversity (Schloss 2024, mSphere 9:e00354-23); the
# main analyses (04, 03c) use unrarefied counts, and Shannon rises with library size within body sites (03c).
# Depths: smallest library (all 96 swabs) and the 5th-smallest (as for observed ASVs in 04; 4 swabs dropped).
# In: data/asv_table_no_mito_chloro.tsv, data/taxonomy_export/taxonomy.tsv, data/metadata.csv
# Out: results/tables/diversity_rarefied_sensitivity.csv
suppressPackageStartupMessages({ library(tidyverse); library(vegan); library(lme4); library(lmerTest) })
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")   # fam_label()
TAB <- "results/tables"; NREP <- 100
GC <- c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder")

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws)) %>%
  filter(topology != "Environment") %>%
  mutate(mare = sub("-.*", "", sample_id), group2 = factor(ifelse(topology %in% GC, "GCtS", "EtS"), c("GCtS", "EtS")))
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv)); asv <- t(as.matrix(asv)[, meta$sample_id])   # swabs x ASVs
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
fam_of <- fam_label(tax$Taxon, "Unassigned")                      # as in script 04
famc <- t(rowsum(t(asv), fam_of[match(colnames(asv), tax$`Feature ID`)]))                            # swabs x families
lib <- rowSums(asv); meta$log_depth <- log10(lib)
depths <- c(min = min(lib), fifth = unname(sort(lib)[5]))

# ---- diversity values: unrarefied, and per depth the mean over NREP subsamples (swabs below the depth dropped)
vals <- list(unrarefied = list(shannon = diversity(asv), bc = vegdist(famc / rowSums(famc), "bray"), keep = rep(TRUE, nrow(asv))))
for (k in names(depths)) {
  keep <- lib >= depths[[k]]; set.seed(42)
  sh <- rowMeans(replicate(NREP, diversity(rrarefy(asv[keep, ], depths[[k]]))))
  set.seed(42)
  bc <- avgdist(famc[keep, ], sample = depths[[k]], iterations = NREP, dmethod = "bray")
  vals[[paste0("rarefied_", depths[[k]])]] <- list(shannon = sh, bc = bc, keep = keep)
}

# ---- the same tests on each version
site_p <- function(v, s) {                     # exact test with the body site as the unit (as in 03c)
  m <- tapply(v, s, mean); nm <- names(m); d <- function(a) mean(m[a]) - mean(m[setdiff(nm, a)])
  stat <- vapply(combn(nm, sum(nm %in% GC), simplify = FALSE), d, 0); mean(abs(stat) >= abs(d(intersect(nm, GC))) - 1e-12)
}
res <- imap_dfr(vals, function(v, version) {
  md <- meta[v$keep, ]; md$shannon <- v$shannon; mares <- sort(unique(md$mare))
  dm <- sapply(mares, function(m) mean(md$shannon[md$mare == m & md$group2 == "GCtS"]) - mean(md$shannon[md$mare == m & md$group2 == "EtS"]))
  lmm <- coef(summary(lmer(shannon ~ group2 + (1 | mare), md)))
  dep <- coef(summary(lmer(shannon ~ log_depth + topology + (1 | mare), md)))
  set.seed(42); pb <- how(nperm = 999, blocks = factor(md$mare))
  a_g <- adonis2(v$bc ~ group2, data = md, permutations = pb)
  a_s <- adonis2(v$bc ~ topology, data = md, permutations = pb)
  a_m <- adonis2(v$bc ~ topology + mare, data = md, by = "margin", permutations = how(nperm = 999, blocks = factor(md$topology)))
  disp <- permutest(betadisper(v$bc, md$group2), permutations = 999)$tab[1, "Pr(>F)"]
  tibble(version = version, n_swabs = nrow(md), analysis = c(
      "Shannon mean GCtS", "Shannon mean EtS", "Shannon mare-level paired exact Wilcoxon (estimate = mares higher at GCtS)",
      "Shannon LMM EtS - GCtS, (1 | mare)", "Shannon site-level exact test (8 sites, 70 allocations)",
      "Shannon per log10 reads within body site (LMM, site fixed, (1 | mare))",
      "PERMANOVA site group R2 (permutations within mare)", "PERMANOVA body site R2 (permutations within mare)",
      "PERMANOVA marginal mare R2 | body site (permutations within site)", "betadisper site group"),
    estimate = c(mean(md$shannon[md$group2 == "GCtS"]), mean(md$shannon[md$group2 == "EtS"]), sum(dm > 0),
                 lmm["group2EtS", 1], mean(md$shannon[md$group2 == "GCtS"]) - mean(md$shannon[md$group2 == "EtS"]),
                 dep["log_depth", 1], a_g$R2[1], a_s$R2[1], a_m$R2[2], NA),
    p = c(NA, NA, wilcox.test(dm, exact = TRUE)$p.value, lmm["group2EtS", 5], site_p(md$shannon, md$topology),
          dep["log_depth", 5], a_g$`Pr(>F)`[1], a_s$`Pr(>F)`[1], a_m$`Pr(>F)`[2], disp))
})
write.csv(res, file.path(TAB, "diversity_rarefied_sensitivity.csv"), row.names = FALSE)
print(as.data.frame(res %>% select(-n_swabs) %>% pivot_wider(names_from = version, values_from = c(estimate, p))), digits = 3)
cat("depths:", paste(names(depths), depths, collapse = ", "), "| swabs:", paste(sapply(vals, function(v) sum(v$keep)), collapse = "/"), "\n")
