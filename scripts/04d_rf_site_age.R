#!/usr/bin/env Rscript
# 04d — Random forest prediction of the exact body site (8 classes) and of mare age (regression), leave-one-horse-out.
# Out: results/tables/rf_site_age_summary.csv, rf_site_confusion.csv (null distributions by permutation)
suppressPackageStartupMessages({library(tidyverse); library(randomForest)})
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"; set.seed(42)
meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws))
fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment") %>%
  mutate(sample_id = as.character(sample_id), mare = sub("-.*$", "", sample_id),
         site = factor(topology), age = as.numeric(meta$age[match(sample_id, meta$sample_id)]))
fc <- setdiff(names(fam), c("sample_id", "topology", "mare", "site", "age"))
X <- as.matrix(fam[, fc]); colnames(X) <- make.names(colnames(X)); mares <- unique(fam$mare)

loho_cls <- function(y, ntree = 1000) { p <- factor(rep(NA, nrow(X)), levels = levels(y))
  for (m in mares) { te <- fam$mare == m; f <- randomForest(X[!te, ], y[!te], ntree = ntree); p[te] <- predict(f, X[te, ]) }; p }
loho_age <- function(a, ntree = 1000) { p <- numeric(length(mares)); names(p) <- mares; base <- p
  for (m in mares) { te <- fam$mare == m; f <- randomForest(X[!te, ], a[!te], ntree = ntree)
    p[m] <- mean(predict(f, X[te, ])); base[m] <- mean(tapply(a[!te], fam$mare[!te], first)) }
  list(pred = p, base = base) }

# (1) body site
ps <- loho_cls(fam$site); acc <- mean(ps == fam$site)
conf <- as.data.frame.matrix(table(true = fam$site, predicted = ps))
write.csv(conf %>% rownames_to_column("true_site"), file.path(TAB, "rf_site_confusion.csv"), row.names = FALSE)
recall <- diag(as.matrix(conf)) / rowSums(conf)
# uncertainty: exact (Clopper-Pearson) 95 % CI per site (12 swabs each) and cluster bootstrap over mares overall
rci <- sapply(seq_along(recall), function(i) binom.test(diag(as.matrix(conf))[i], rowSums(conf)[i])$conf.int)
acc_boot <- replicate(2000, { s <- sample(mares, replace = TRUE); idx <- unlist(lapply(s, function(m) which(fam$mare == m)))
  mean(ps[idx] == fam$site[idx]) })
perm_site <- replicate(100, { y <- fam$site; for (m in mares) { k <- which(fam$mare == m); y[k] <- sample(y[k]) }
  mean(loho_cls(y, 500) == y) })
# (2) age
true_age <- tapply(fam$age, fam$mare, first)[mares]
ra <- loho_age(fam$age)
rho <- cor(ra$pred, true_age, method = "spearman"); mae <- mean(abs(ra$pred - true_age)); mae0 <- mean(abs(ra$base - true_age))
perm_age <- replicate(100, { pa <- sample(true_age); names(pa) <- mares; a <- pa[fam$mare]
  r <- loho_age(a, 500); c(rho = cor(r$pred, pa, method = "spearman"), mae = mean(abs(r$pred - pa))) })
summ <- tribble(~analysis, ~estimate, ~comparison,
  "Body site (8 classes): LOHO accuracy", acc,
    sprintf("95%% CI %.3f–%.3f (cluster bootstrap over mares); chance 0.125; labels permuted within mare: median %.3f, 95th percentile %.3f, P = %.3f (smallest possible with 100 permutations: 0.010)",
            quantile(acc_boot, .025), quantile(acc_boot, .975), median(perm_site), quantile(perm_site, .95), (1 + sum(perm_site >= acc)) / 101),
  "Body site: recall per site (12 swabs each; exact 95% CI)", NA_real_,
    paste(sprintf("%s %d/12 = %.2f (%.2f–%.2f)", names(recall), diag(as.matrix(conf)), recall, rci[1, ], rci[2, ]), collapse = "; "),
  "Age (years): Spearman rho, predicted vs true (12 mares, LOHO)", rho,
    sprintf("ages permuted among mares: median rho %.2f, 95th percentile %.2f, P = %.3f", median(perm_age["rho", ]),
            quantile(perm_age["rho", ], .95), (1 + sum(perm_age["rho", ] >= rho)) / 101),
  "Age (years): mean absolute error, LOHO", mae,
    sprintf("predicting the mean age of the training mares: %.2f years; permuted ages: median %.2f", mae0, median(perm_age["mae", ])))
write.csv(summ, file.path(TAB, "rf_site_age_summary.csv"), row.names = FALSE)
print(as.data.frame(summ)); print(conf)
