# 04g — Values at the five body sites shared with a published Shetland pony study (neck, dorsum/back, ventral abdomen,
# pastern, muzzle) for a descriptive cross-study comparison. In: data/ | Out: results/tables/shared_sites_*.csv
suppressPackageStartupMessages({ library(tidyverse); library(vegan) })
set.seed(42)
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"
SH <- c("Muzzle", "Left front pastern", "Ventral abdomen", "Neck", "Dorsum")

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws),
                                                                       horse = sub("-.*", "", sample_id))
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv)); asv <- as.matrix(asv)
m <- meta %>% filter(topology %in% SH, sample_id %in% colnames(asv)) %>% mutate(topology = factor(topology, SH))
asv <- asv[, m$sample_id]
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
tx <- tax$Taxon[match(rownames(asv), tax$`Feature ID`)]
lv <- function(p) str_match(tx, paste0(p, "__([^;]+)"))[, 2] %>% replace_na("Unassigned")
rel <- sweep(asv, 2, colSums(asv), "/")

# mean share (%) of phyla and genera across the five sites and per site
share <- function(lab, level) {
  r <- rowsum(rel, lab)
  bind_rows(
    tibble(level = level, taxon = rownames(r), site = "Five shared sites", pct = 100 * rowMeans(r)),
    map_dfr(SH, ~ tibble(level = level, taxon = rownames(r), site = .x,
                         pct = 100 * rowMeans(r[, m$topology == .x, drop = FALSE]))))
}
sh <- bind_rows(share(lv("p"), "phylum"), share(lv("g"), "genus"))
top <- sh %>% filter(site == "Five shared sites") %>% group_by(level) %>% slice_max(pct, n = 6) %>% ungroup()
out <- sh %>% filter(paste(level, taxon) %in% paste(top$level, top$taxon)) %>%
  pivot_wider(names_from = site, values_from = pct) %>% arrange(level, desc(`Five shared sites`))
write.csv(out, file.path(TAB, "shared_sites_composition.csv"), row.names = FALSE)

# variation: site vs mare (PERMANOVA with permutations restricted within mare / within site) and the three
# site pairs reported as different in ponies; pairwise tests use within-mare permutations (Bray-Curtis, ASVs)
bc <- vegdist(t(rel), "bray")
a_site <- adonis2(bc ~ topology, data = m, permutations = how(nperm = 999, blocks = factor(m$horse)))
a_mare <- adonis2(bc ~ topology + horse, data = m, by = "margin", permutations = how(nperm = 999, blocks = m$topology))
pairs <- list(c("Muzzle", "Dorsum"), c("Dorsum", "Ventral abdomen"), c("Dorsum", "Left front pastern"),
              c("Muzzle", "Neck"), c("Neck", "Dorsum"))
pw <- map_dfr(pairs, function(pr) {
  k <- m$topology %in% pr; mm <- droplevels(m[k, ])
  a <- adonis2(as.dist(as.matrix(bc)[k, k]) ~ topology, data = mm, permutations = how(nperm = 999, blocks = factor(mm$horse)))
  tibble(comparison = paste(pr, collapse = " vs "), R2 = a$R2[1], p = a$`Pr(>F)`[1])
}) %>% mutate(p_adj_BH = p.adjust(p, "BH"))
res <- bind_rows(tibble(comparison = "Body site (5 shared sites)", R2 = a_site$R2[1], p = a_site$`Pr(>F)`[1]),
                 tibble(comparison = "Mare, after body site", R2 = a_mare$R2[2], p = a_mare$`Pr(>F)`[2]), pw)
write.csv(res, file.path(TAB, "shared_sites_variation.csv"), row.names = FALSE)
print(out, n = 20); print(res)
cat("DONE\n")
