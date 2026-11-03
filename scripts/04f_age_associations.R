#!/usr/bin/env Rscript
# 04f — Age vs diversity and families at mare level (Spearman, bootstrap CI, LMM interaction, detectable rho).
# Out: results/tables/age_associations.csv, age_family_correlations.csv
suppressPackageStartupMessages({library(tidyverse); library(lmerTest)})
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"; set.seed(42)
meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws))
al <- read.csv(file.path(TAB, "diversity_alpha_per_sample.csv")) %>% mutate(sample_id = as.character(sample_id))
fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment") %>%
  mutate(sample_id = as.character(sample_id), mare = sub("-.*$", "", sample_id),
         group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"),
         age = as.numeric(meta$age[match(sample_id, meta$sample_id)]))
fc <- setdiff(names(fam), c("sample_id", "topology", "mare", "group2", "age"))
fam$shannon <- al$shannon[match(fam$sample_id, al$sample_id)]
fam$n_fam <- rowSums(fam[, fc] > 0)

rho_ci <- function(x, a) {
  r <- cor(x, a, method = "spearman")
  b <- replicate(2000, { i <- sample(seq_along(a), replace = TRUE)
    if (length(unique(a[i])) < 3) NA else suppressWarnings(cor(x[i], a[i], method = "spearman")) })
  c(rho = r, lo = unname(quantile(b, .025, na.rm = TRUE)), hi = unname(quantile(b, .975, na.rm = TRUE)),
    p = suppressWarnings(cor.test(x, a, method = "spearman", exact = FALSE)$p.value))
}
mare_tab <- function(sub) fam %>% filter(sub) %>% group_by(mare) %>%
  summarise(age = first(age), shannon = mean(shannon), n_fam = mean(n_fam), .groups = "drop")
rows <- list()
for (g in c("all swabs", "GCtS swabs", "EtS swabs")) {
  sub <- if (g == "all swabs") rep(TRUE, nrow(fam)) else fam$group2 == sub(" swabs", "", g)
  m <- mare_tab(sub)
  for (v in c("shannon", "n_fam")) { r <- rho_ci(m[[v]], m$age)
    rows[[length(rows) + 1]] <- tibble(analysis = sprintf("Spearman age vs mean %s (%s; 12 mares)",
                                                          ifelse(v == "shannon", "Shannon index", "number of abundant families"), g),
                                       estimate = r[["rho"]], ci_lo = r[["lo"]], ci_hi = r[["hi"]], p = r[["p"]]) }
}
lm_int <- lmer(shannon ~ group2 * scale(age) + (1 | mare), data = fam)
co <- summary(lm_int)$coefficients
rows[[length(rows) + 1]] <- tibble(analysis = "LMM Shannon ~ site group * age(z) + (1|mare): interaction term",
                                   estimate = co["group2GCtS:scale(age)", "Estimate"],
                                   ci_lo = confint(lm_int, parm = "group2GCtS:scale(age)", method = "Wald")[1],
                                   ci_hi = confint(lm_int, parm = "group2GCtS:scale(age)", method = "Wald")[2],
                                   p = co["group2GCtS:scale(age)", "Pr(>|t|)"])
z <- (qnorm(.975) + qnorm(.80)) / sqrt(12 - 3)
rows[[length(rows) + 1]] <- tibble(analysis = "Smallest |rho| detectable with 12 mares (alpha 0.05, power 0.80)",
                                   estimate = tanh(z), ci_lo = NA, ci_hi = NA, p = NA)
assoc <- bind_rows(rows)
# family level
famcor <- map_dfr(c("all swabs", "GCtS swabs", "EtS swabs"), function(g) {
  sub <- if (g == "all swabs") rep(TRUE, nrow(fam)) else fam$group2 == sub(" swabs", "", g)
  mm <- fam[sub, ] %>% group_by(mare) %>% summarise(age = first(age), across(all_of(fc), mean), .groups = "drop")
  map_dfr(fc, function(f) tibble(swabs = g, family = f,
    rho = suppressWarnings(cor(mm[[f]], mm$age, method = "spearman")),
    p = suppressWarnings(cor.test(mm[[f]], mm$age, method = "spearman", exact = FALSE)$p.value))) %>%
    mutate(p_adj = p.adjust(p, "BH"))
})
assoc <- bind_rows(assoc, famcor %>% group_by(swabs) %>%
  summarise(analysis = sprintf("Families correlated with age (%s): BH-adjusted P < 0.05 (of %d)", first(swabs), n()),
            estimate = sum(p_adj < 0.05, na.rm = TRUE), ci_lo = NA, ci_hi = NA, p = min(p_adj, na.rm = TRUE),
            .groups = "drop") %>% select(-swabs))
write.csv(assoc, file.path(TAB, "age_associations.csv"), row.names = FALSE)
write.csv(famcor %>% arrange(swabs, p), file.path(TAB, "age_family_correlations.csv"), row.names = FALSE)
print(as.data.frame(assoc))
