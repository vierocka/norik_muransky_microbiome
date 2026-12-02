# 03c — Tests with the body site as the unit, dispersion by site, library size within site, ALDEx2 variants, and classifiers
# with both the site and the mare held out. Run after 03 and 04 (adds columns to the family table).
# In: data/, results/tables/family_wilcoxon_GCtS_vs_EtS.csv, diversity_alpha_per_sample.csv
# Out: results/tables/site_level_summary.csv, site_means_selected.csv, classifier_site_and_mare_out.csv;
#      columns site_level_p, aldex_swab_p_adj, aldex_t_agrees, aldex_swab_agrees, stable_all_variants in the family table
suppressPackageStartupMessages({ library(tidyverse); library(vegan); library(lme4); library(lmerTest) })
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R"); set.seed(42)
TAB <- "results/tables"; GC <- c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder")
ab <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment")
meta <- ab %>% transmute(sample_id, topology, mare = sub("-.*$", "", sample_id), group2 = ifelse(topology %in% GC, "GCtS", "EtS"))
cols <- setdiff(names(ab), c("sample_id", "topology")); sites <- sort(unique(meta$topology))
raw <- read.delim("data/family_table.tsv", check.names = FALSE, comment.char = "", row.names = 1)
colnames(raw) <- sub("_S\\d+$", "", colnames(raw)); cm0 <- as.matrix(raw); mode(cm0) <- "numeric"
cm_all <- rowsum(cm0, fam_key(rownames(cm0)))[, meta$sample_id]
# Bray-Curtis on the same family matrix as script 04: lineages without a family label pooled as "Unassigned"
fam_lab <- fam_label(rownames(cm0), "Unassigned")
cm_pool <- rowsum(cm0, fam_lab)[, meta$sample_id]; rel <- t(cm_pool) / colSums(cm_pool); bc <- vegdist(rel, "bray")
al <- read.csv(file.path(TAB, "diversity_alpha_per_sample.csv"), check.names = FALSE); al <- al[match(meta$sample_id, al$sample_id), ]
meta$shannon <- al$shannon
cl <- colSums(cm0[grepl("c__Clostridia", rownames(cm0)), ]) / colSums(cm0); meta$clostridia <- cl[meta$sample_id]
meta$log_depth <- log10(colSums(cm_all))

# ---- exact allocation test: site means over mares; every allocation of the sites into groups of the observed sizes
site_p <- function(v, s = meta$topology, g = GC) {
  m <- tapply(v, s, mean); nm <- names(m); k <- sum(nm %in% g)
  d <- function(a) mean(m[a]) - mean(m[setdiff(nm, a)])
  al_ <- combn(nm, k, simplify = FALSE); obs <- d(intersect(nm, g)); stat <- vapply(al_, d, 0)
  mean(abs(stat) >= abs(obs) - 1e-12)
}
out <- list(); add <- function(a, e, p = NA, note = "") out[[length(out) + 1]] <<- tibble(analysis = a, estimate = e, p = p, note = note)
nd <- meta$topology != "Dorsum"
add("site-level exact test, Shannon (8 sites, 70 allocations)", mean(meta$shannon[meta$group2 == "GCtS"]) - mean(meta$shannon[meta$group2 == "EtS"]), site_p(meta$shannon))
add("site-level exact test, Shannon without dorsum (7 sites, 35 allocations)", NA, site_p(meta$shannon[nd], meta$topology[nd]))
add("site-level exact test, class Clostridia (8 sites)", NA, site_p(meta$clostridia))
add("site-level exact test, class Clostridia without dorsum", NA, site_p(meta$clostridia[nd], meta$topology[nd]))

# ---- all 35 splits of the eight sites into 4 + 4: is the ground-contact split unusual among arbitrary splits?
spl <- combn(sites, 4, simplify = FALSE); spl <- spl[sapply(spl, function(s) "Dorsum" %in% s)]
mares <- sort(unique(meta$mare)); relf <- t(as.matrix(ab[, cols]))
exact <- function(d) { n <- ncol(d); v <- apply(d, 1, function(z) sum(rank(abs(z))[z > 0])); pmin(1, 2 * pmin(psignrank(v, n), psignrank(v - 1, n, lower.tail = FALSE))) }
sp <- map_dfr(spl, function(s) {
  g <- ifelse(meta$topology %in% s, "A", "B"); md <- meta; md$g <- g
  a <- adonis2(bc ~ g, data = md, permutations = 0)
  ms <- sapply(mares, function(m) mean(meta$shannon[meta$mare == m & g == "A"]) - mean(meta$shannon[meta$mare == m & g == "B"]))
  d <- sapply(mares, function(m) rowMeans(relf[, meta$mare == m & g == "A", drop = FALSE]) - rowMeans(relf[, meta$mare == m & g == "B", drop = FALSE]))
  tibble(EtS_like = paste(sort(s), collapse = "+"), R2 = a$R2[1], shannon_p = wilcox.test(ms, exact = TRUE)$p.value,
         shannon_same_direction = max(sum(ms > 0), sum(ms < 0)), n_families = sum(p.adjust(exact(d), "BH") < 0.05))
})
real <- sp$EtS_like == paste(sort(setdiff(sites, GC)), collapse = "+"); stopifnot(sum(real) == 1)
add("splits 4+4: rank of the ground-contact split by site-group R2 (P = rank/35)", sp$R2[real], mean(sp$R2 >= sp$R2[real]), sprintf("next highest R2 %.3f", sort(sp$R2, TRUE)[2]))
add("splits 4+4: number with Shannon paired P < 0.05 (of 35)", sum(sp$shannon_p < 0.05))
add("splits 4+4: number of significant families, real split", sp$n_families[real])
add("splits 4+4: number of significant families, median", median(sp$n_families), NA, sprintf("range %d-%d", min(sp$n_families), max(sp$n_families)))

# ---- dispersion and composition by site
disp <- betadisper(bc, factor(meta$topology)); pt <- permutest(disp, permutations = how(nperm = 999, blocks = factor(meta$mare)))
add("betadisper by body site (permutations within mare)", NA, pt$tab[1, "Pr(>F)"])
walk(names(disp$group.distances), ~ add(paste("mean distance to centroid:", .x), disp$group.distances[[.x]]))
rnd <- adonis2(vegdist(rel[nd, ], "bray") ~ topology, data = meta[nd, ], permutations = how(nperm = 999, blocks = factor(meta$mare[nd])))
add("PERMANOVA body site without dorsum, R2", rnd$R2[1], rnd$`Pr(>F)`[1])
add("mare R2 expected by chance (11 of 88 residual df of the body-site model)", 11 / 88 * (1 - adonis2(bc ~ topology, data = meta, permutations = 0)$R2[1]))

# ---- Shannon: mixed models with the site as random effect; library size within site
fit <- function(f, d = meta) coef(summary(lmer(f, d, control = lmerControl(check.conv.singular = "ignore"))))
f1 <- fit(shannon ~ group2 + (1 | mare) + (1 | topology)); add("Shannon GCtS - EtS, site and mare random effects", f1["group2GCtS", 1], f1["group2GCtS", 5], sprintf("df %.1f", f1["group2GCtS", 3]))
f2 <- fit(shannon ~ group2 + (1 | mare) + (1 | topology), meta[nd, ]); add("Shannon GCtS - EtS, as above, without dorsum", f2["group2GCtS", 1], f2["group2GCtS", 5], sprintf("df %.1f", f2["group2GCtS", 3]))
f3 <- fit(shannon ~ log_depth + topology + (1 | mare)); add("Shannon per log10 reads within body site (mixed model)", f3["log_depth", 1], f3["log_depth", 5])
wr <- cor.test(resid(lm(rank(shannon) ~ topology, meta)), resid(lm(rank(log_depth) ~ topology, meta)))
add("Shannon vs log10 reads, Spearman within site (ranks, site removed)", unname(wr$estimate), wr$p.value)
walk(sites, function(s) { k <- meta$topology == s; ct <- cor.test(meta$shannon[k], meta$log_depth[k], method = "spearman", exact = FALSE); add(paste("Shannon vs log10 reads, Spearman:", s), unname(ct$estimate), ct$p.value) })
f4 <- fit(shannon ~ group2 + log_depth + (1 | mare) + (1 | topology)); add("Shannon GCtS - EtS adjusted for log10 reads, site and mare random effects", f4["group2GCtS", 1], f4["group2GCtS", 5], sprintf("df %.1f", f4["group2GCtS", 3]))
add("mares with higher Shannon at GCtS, without dorsum", sum(with(meta[nd, ], tapply(shannon[group2 == "GCtS"], mare[group2 == "GCtS"], mean) > tapply(shannon[group2 == "EtS"], mare[group2 == "EtS"], mean))))
add("mares with higher Clostridia at GCtS, without dorsum", sum(with(meta[nd, ], tapply(clostridia[group2 == "GCtS"], mare[group2 == "GCtS"], mean) > tapply(clostridia[group2 == "EtS"], mare[group2 == "EtS"], mean))))
add("mares with higher Deinococcaceae at EtS, without dorsum", sum(with(cbind(meta, D = ab$Deinococcaceae)[nd, ], tapply(D[group2 == "EtS"], mare[group2 == "EtS"], mean) > tapply(D[group2 == "GCtS"], mare[group2 == "GCtS"], mean))))
# ---- site-group contrasts with the mare as the unit (mean per mare and site group), and with site and mare random effects
mare_p <- function(v, k = rep(TRUE, length(v)), d = meta[k, ]) {
  x <- v[k]; ok <- !is.na(x); x <- x[ok]; d <- d[ok, ]
  df <- tapply(x[d$group2 == "GCtS"], d$mare[d$group2 == "GCtS"], mean) - tapply(x[d$group2 == "EtS"], d$mare[d$group2 == "EtS"], mean)
  list(p = wilcox.test(df, exact = TRUE)$p.value, n = sum(df > 0)) }
meta$observed <- al$observed_asv_rarefied; meta$fam_n <- al$family_richness46
for (m in c("shannon", "observed", "fam_n")) { a <- mare_p(meta[[m]]); b <- mare_p(meta[[m]], nd)
  add(paste("mare-level paired exact test,", m), a$n, a$p, "estimate = mares higher at GCtS")
  add(paste("mare-level paired exact test without dorsum,", m), b$n, b$p, "estimate = mares higher at GCtS") }
f5 <- fit(observed ~ group2 + (1 | mare) + (1 | topology), meta[!is.na(meta$observed), ]); add("Observed ASVs GCtS - EtS, site and mare random effects", f5["group2GCtS", 1], f5["group2GCtS", 5], sprintf("df %.1f", f5["group2GCtS", 3]))
f6 <- fit(observed ~ group2 + (1 | mare) + (1 | topology), meta[nd & !is.na(meta$observed), ]); add("Observed ASVs GCtS - EtS, as above, without dorsum", f6["group2GCtS", 1], f6["group2GCtS", 5], sprintf("df %.1f", f6["group2GCtS", 3]))
write.csv(bind_rows(out), file.path(TAB, "site_level_summary.csv"), row.names = FALSE)

# ---- contaminant screen within body site: pooled Spearman vs ranks within site (abundant genera, after contaminant removal)
tb <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1); colnames(tb) <- sub("_S[0-9]+$", "", colnames(tb))
tx <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE); tt <- setNames(tx$Taxon, tx[[1]])[rownames(tb)]
gn <- ifelse(grepl("g__", tt), sub(";.*", "", sub(".*g__", "", tt)), "none"); G <- rowsum(as.matrix(tb), gn)
G <- G[, meta$sample_id]; dp <- log10(colSums(G)); RG <- t(t(G) / colSums(G))
gens <- setdiff(rownames(RG)[rowSums(RG > .005) > 4], "none")
cs <- map_dfr(gens, function(k) { x <- RG[k, ]; a <- suppressWarnings(cor.test(x, dp, method = "spearman", exact = FALSE))
  b <- cor.test(resid(lm(rank(x) ~ meta$topology)), resid(lm(rank(dp) ~ meta$topology)))   # partial Spearman, as for Shannon above
  tibble(genus = k, rho_pooled = unname(a$estimate), p_pooled = a$p.value, rho_within_site = unname(b$estimate), p_within = b$p.value) }) %>%
  mutate(p_adj_pooled = p.adjust(p_pooled, "BH"), p_adj_within = p.adjust(p_within, "BH"))
add("contaminant screen: genera tested", nrow(cs))
add("contaminant screen: negative, adjusted P < 0.05, pooled", sum(cs$rho_pooled < 0 & cs$p_adj_pooled < 0.05))
add("contaminant screen: negative, adjusted P < 0.05, within site", sum(cs$rho_within_site < 0 & cs$p_adj_within < 0.05))
add("contaminant screen: positive, adjusted P < 0.05, within site", sum(cs$rho_within_site > 0 & cs$p_adj_within < 0.05))
add("ASVs detected in the 96 skin swabs", sum(rowSums(tb[, meta$sample_id, drop = FALSE]) > 0))
rem <- read.delim("picrust2_input/removed_asvs_counts.tsv", check.names = FALSE); colnames(rem) <- sub("_S[0-9]+$", "", colnames(rem))
rt <- tx$Taxon[match(rem$asv, tx[[1]])]; bk <- colSums(rem[grepl("Burkholderia-Caballeronia", rt), meta$sample_id])
tot <- colSums(tb[, meta$sample_id]) + bk; bs <- rank(bk / tot); ld <- rank(log10(tot))
add("removed Burkholderia group: share vs log10 reads, pooled Spearman", cor(bk / tot, log10(tot), method = "spearman"))
add("removed Burkholderia group: share vs log10 reads, partial Spearman within site", cor(resid(lm(bs ~ meta$topology)), resid(lm(ld ~ meta$topology))))
add("removed Burkholderia group: absolute reads vs other reads, partial Spearman within site", cor(resid(lm(rank(bk) ~ meta$topology)), resid(lm(rank(colSums(tb[, meta$sample_id])) ~ meta$topology))))
write.csv(bind_rows(out), file.path(TAB, "site_level_summary.csv"), row.names = FALSE)

# ---- site means for the Discussion
sel <- c("Lachnospiraceae", "Oscillospiraceae", "Hungateiclostridiaceae", "Christensenellaceae", "Flavobacteriaceae", "Rikenellaceae", "Deinococcaceae")
sm <- bind_rows(tibble(taxon = "class Clostridia", site = meta$topology, v = 100 * meta$clostridia),
                map_dfr(sel, ~ tibble(taxon = .x, site = meta$topology, v = 100 * ab[[.x]]))) %>%
  group_by(taxon, site) %>% summarise(mean_pct = mean(v), .groups = "drop") %>% pivot_wider(names_from = site, values_from = mean_pct)
write.csv(sm, file.path(TAB, "site_means_selected.csv"), row.names = FALSE)

# ---- Deinococcaceae threshold with the swab's site and mare both withheld from training (96 swabs)
v <- ab$Deinococcaceae; y <- meta$group2 == "EtS"
pred <- sapply(seq_along(v), function(i) { tr <- meta$mare != meta$mare[i] & meta$topology != meta$topology[i]
  tv <- sort(unique(v[tr])); th <- (head(tv, -1) + tail(tv, -1)) / 2; acc <- sapply(th, function(t) mean((v[tr] > t) == y[tr])); v[i] > th[which.max(acc)] })
cso <- meta %>% mutate(ok = pred == y) %>% group_by(topology) %>% summarise(correct = sum(ok), n = n(), .groups = "drop")
write.csv(bind_rows(cso, tibble(topology = "All swabs", correct = sum(cso$correct), n = 96)), file.path(TAB, "classifier_site_and_mare_out.csv"), row.names = FALSE)

# ---- family table: site-level P and ALDEx2 variants
w <- read.csv(file.path(TAB, "family_wilcoxon_GCtS_vs_EtS.csv"), check.names = FALSE) %>%
  select(-any_of(c("site_level_p", "aldex_swab_p_adj", "aldex_t_agrees", "aldex_swab_agrees", "stable_all_variants")))
nmf <- function(f) f   # family labels come from script 02 (fam_key); kept as a hook
in63 <- rownames(cm_all) %in% cols; cm <- rbind(cm_all[in63, ], Other = colSums(cm_all[!in63, , drop = FALSE]))
sw <- aldex_swab(cm, meta) %>% mutate(family = nmf(feature)); spv <- tibble(family = nmf(cols), site_level_p = sapply(cols, function(f) site_p(ab[[f]])))
w <- w %>% left_join(spv, by = "family") %>% left_join(select(sw, family, aldex_swab_p_adj, aldex_swab_effect), by = "family") %>%
  mutate(aldex_t_agrees = aldex_t_p_adj < 0.05 & sign(aldex_effect) == sign(paired_diff_median_pctpts),
         aldex_swab_agrees = aldex_swab_p_adj < 0.05 & sign(aldex_swab_effect) == sign(paired_diff_median_pctpts),
         stable_all_variants = consensus_sig & aldex_t_agrees & aldex_swab_agrees) %>% select(-aldex_swab_effect)
write.csv(w, file.path(TAB, "family_wilcoxon_GCtS_vs_EtS.csv"), row.names = FALSE)
print(as.data.frame(bind_rows(out)), right = FALSE); print(as.data.frame(cso)); print(as.data.frame(sm), digits = 3)
print(as.data.frame(w %>% filter(consensus_sig | aldex_swab_agrees & primary_sig & deseq2_agrees) %>% select(family, higher_at, class, site_level_p, aldex_wi_p_adj, aldex_t_p_adj, aldex_swab_p_adj, consensus_sig, stable_all_variants)), digits = 3)

# ---- Monte Carlo seeds: the ALDEx2 rule near the significance threshold depends on the random instances
seeds <- c(42, 101, 202, 303, 404)
sd_res <- map_dfr(seeds, function(sdv) {
  pa <- aldex_paired(cm, meta, seed = sdv) %>% mutate(family = nmf(feature)); ps <- aldex_swab(cm, meta, seed = sdv) %>% mutate(family = nmf(feature))
  x <- w %>% select(family, primary_sig, deseq2_agrees, paired_diff_median_pctpts) %>% left_join(pa, by = "family") %>% left_join(ps, by = "family") %>%
    mutate(s = sign(paired_diff_median_pctpts), base = primary_sig & deseq2_agrees, wi = base & aldex_wi_p_adj < .05 & sign(aldex_effect) == s,
           tt = base & aldex_t_p_adj < .05 & sign(aldex_effect) == s, sw = base & aldex_swab_p_adj < .05 & sign(aldex_swab_effect) == s, all3 = wi & tt & sw)
  tibble(seed = sdv, concordant_wilcoxon = sum(x$wi), concordant_ttest = sum(x$tt), concordant_per_swab = sum(x$sw), stable_all = sum(x$all3),
         stable_families = paste(sort(x$family[x$all3]), collapse = "; "))
})
write.csv(sd_res, file.path(TAB, "aldex_seed_stability.csv"), row.names = FALSE); print(as.data.frame(sd_res %>% select(-stable_families)))
print(unique(sd_res$stable_families))
cat("stable:", paste(w$family[w$stable_all_variants], collapse = ", "), "\n")
