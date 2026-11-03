#!/usr/bin/env Rscript
# 04e — Age categories (>=15 y, >10 y, median split) predicted per mare (random forest, best single family).
# Out: results/tables/age_group_classification.csv (null: ages permuted among mares)
suppressPackageStartupMessages({library(tidyverse); library(randomForest)})
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"; set.seed(42)
meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws))
fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment") %>%
  mutate(sample_id = as.character(sample_id), mare = sub("-.*$", "", sample_id),
         age = as.numeric(meta$age[match(sample_id, meta$sample_id)]))
fc <- setdiff(names(fam), c("sample_id", "topology", "mare", "age"))
X <- as.matrix(fam[, fc]); colnames(X) <- make.names(colnames(X))
mares <- unique(fam$mare); mare_age <- tapply(fam$age, fam$mare, first)[mares]

rf_mare <- function(lab, ntree = 1000) {          # lab: per-mare logical (TRUE = older group)
  y <- factor(lab[fam$mare], levels = c(FALSE, TRUE)); pred <- setNames(logical(length(mares)), mares)
  for (m in mares) { te <- fam$mare == m
    f <- randomForest(X[!te, ], droplevels(y[!te]), ntree = ntree)
    pred[m] <- mean(predict(f, X[te, ], type = "prob")[, "TRUE"]) > mean(lab[names(lab) != m]) }  # threshold = prior
  sum(pred == lab)
}
single_mare <- function(lab) {                    # best single family, chosen on training mares (mare means)
  mm <- apply(X, 2, function(x) tapply(x, fam$mare, mean))[mares, ]
  pred <- setNames(logical(length(mares)), mares)
  for (m in mares) { tr <- names(lab) != m; best <- c(acc = -1)
    for (j in seq_len(ncol(mm))) { x <- mm[tr, j]; cand <- sort(unique(x)); if (length(cand) < 2) next
      for (c in (head(cand, -1) + tail(cand, -1)) / 2) for (d in c(1, -1)) {
        a <- mean(((d * x) > (d * c)) == lab[tr]); if (a > best["acc"]) best <- c(acc = a, j = j, c = c, d = d) } }
    pred[m] <- (best["d"] * mm[m, best["j"]]) > (best["d"] * best["c"]) }
  sum(pred == lab)
}
splits <- list(`(a) >= 15 years` = mare_age >= 15, `(b) > 10 years` = mare_age > 10, `(c) median split, >= 10 years` = mare_age >= 10)
out <- imap_dfr(splits, function(lab, nm) {
  rf_ok <- rf_mare(lab); sg_ok <- single_mare(lab)
  null <- replicate(100, { pl <- setNames(sample(lab), mares); c(rf = rf_mare(pl, 300), sg = single_mare(pl)) })
  tibble(split = nm, older_mares = sum(lab), younger_mares = sum(!lab),
         majority_class_correct = max(sum(lab), sum(!lab)),
         rf_correct_mares = rf_ok, rf_permutation_p = (1 + sum(null["rf", ] >= rf_ok)) / 101,
         single_family_correct_mares = sg_ok, single_family_permutation_p = (1 + sum(null["sg", ] >= sg_ok)) / 101,
         null_rf_median = median(null["rf", ]), null_single_median = median(null["sg", ]))
})
write.csv(out, file.path(TAB, "age_group_classification.csv"), row.names = FALSE)
print(as.data.frame(out))
