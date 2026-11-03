#!/usr/bin/env Rscript
# 04b — Random forest checks: bootstrap CIs over mares, ROC/Youden, seeds, noise, label permutation, site left out.
# Out: results/tables/rf_stability_*.csv (internal checks only; no independent cohort)
suppressPackageStartupMessages({library(tidyverse); library(randomForest); library(pROC)})
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"; set.seed(42)

fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment") %>%
  mutate(sample_id = as.character(sample_id),
         group2 = factor(ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"),
                         levels = c("GCtS", "EtS")),
         mare = sub("-.*$", "", sample_id))
fam_cols <- setdiff(names(fam), c("sample_id", "topology", "group2", "mare"))
Xm <- as.matrix(fam[, fam_cols]); colnames(Xm) <- make.names(colnames(Xm)); y <- fam$group2

loho <- function(X, y, mare, ntree = 1000) {
  p <- numeric(nrow(X))
  for (h in unique(mare)) { te <- mare == h
    m <- randomForest(X[!te, ], droplevels(y[!te]), ntree = ntree); p[te] <- predict(m, X[te, ], type = "prob")[, "EtS"] }
  p
}
metr <- function(p, y) c(accuracy = mean(ifelse(p > 0.5, "EtS", "GCtS") == y),
                         auc = as.numeric(auc(roc(y, p, levels = c("GCtS", "EtS"), direction = "<", quiet = TRUE))))

# (1)-(2) on the LOHO probabilities of script 04
pr <- read.csv(file.path(TAB, "rf_loho_predictions.csv")) %>% mutate(sample_id = as.character(sample_id))
pr <- pr[match(fam$sample_id, pr$sample_id), ]; p0 <- pr$prob_EtS_loho
r0 <- roc(y, p0, levels = c("GCtS", "EtS"), direction = "<", quiet = TRUE)
yd <- coords(r0, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)[1, ]
ci_delong <- as.numeric(ci.auc(r0, method = "delong"))
mares <- unique(fam$mare)
boot <- replicate(2000, {
  s <- sample(mares, replace = TRUE); idx <- unlist(lapply(s, function(m) which(fam$mare == m)))
  pp <- p0[idx]; yy <- y[idx]; pred <- ifelse(pp > 0.5, "EtS", "GCtS")
  c(acc = mean(pred == yy),
    auc = if (length(unique(yy)) == 2) as.numeric(auc(roc(yy, pp, levels = c("GCtS", "EtS"), direction = "<", quiet = TRUE))) else NA,
    sens = mean(pred[yy == "EtS"] == "EtS"), spec = mean(pred[yy == "GCtS"] == "GCtS"))
})
ci <- apply(boot, 1, quantile, c(.025, .975), na.rm = TRUE)
pred0 <- ifelse(p0 > 0.5, "EtS", "GCtS")
roc_tab <- tibble(threshold = r0$thresholds, sensitivity = r0$sensitivities, specificity = r0$specificities)
write.csv(roc_tab, file.path(TAB, "rf_stability_roc.csv"), row.names = FALSE)

# (3) seeds
seeds <- sapply(1:20, function(s) { set.seed(1000 + s); metr(loho(Xm, y, fam$mare), y) })
# (4) noise injection on ASV counts
set.seed(42)
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S[0-9]+$", "", colnames(asv)); asv <- as.matrix(asv[, fam$sample_id])
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE)
tx <- tax$Taxon[match(rownames(asv), tax$`Feature ID`)]
fn <- str_match(tx, "f__([^;]+)")[, 2] %>% str_trim()
lab5 <- sapply(strsplit(tx, ";"), function(x) { x <- trimws(x)[1:5]; x[is.na(x)] <- "__"; paste(x, collapse = ";") })
fk <- ifelse(is.na(fn), lab5, fn)
noise <- map_dfr(c(0.01, 0.02, 0.05, 0.10), function(s) map_dfr(1:10, function(r) {
  nz <- round(asv * exp(matrix(rnorm(length(asv), 0, s), nrow(asv))))
  fc <- rowsum(nz, fk); rel <- sweep(fc, 2, colSums(fc), "/")
  Xn <- t(rel[fam_cols, ]); colnames(Xn) <- make.names(colnames(Xn))
  m <- metr(loho(Xn, y, fam$mare), y); tibble(level_pct = 100 * s, rep = r, accuracy = m[1], auc = m[2])
}))
# (5) label permutation within mare
perm <- t(sapply(1:200, function(i) {
  yp <- y
  for (m in mares) { k <- which(fam$mare == m); yp[k] <- sample(y[k]) }
  metr(loho(Xm, yp, fam$mare, ntree = 500), yp)
}))
obs <- metr(p0, y)
perm_p_acc <- (1 + sum(perm[, "accuracy"] >= obs["accuracy"])) / (1 + nrow(perm))
perm_p_auc <- (1 + sum(perm[, "auc"] >= obs["auc"])) / (1 + nrow(perm))
# (6) leave-one-body-site-out
loso <- map_dfr(sort(unique(fam$topology)), function(st) {
  te <- fam$topology == st
  m <- randomForest(Xm[!te, ], droplevels(y[!te]), ntree = 1000)
  pp <- predict(m, Xm[te, ], type = "prob")[, "EtS"]
  tibble(held_out_site = st, true_group = as.character(y[te][1]), n = sum(te),
         correctly_assigned = sum(ifelse(pp > 0.5, "EtS", "GCtS") == y[te]), mean_prob_EtS = mean(pp))
})
write.csv(loso, file.path(TAB, "rf_stability_leave_one_site_out.csv"), row.names = FALSE)
# (7) dorsum excluded
nd <- fam$topology != "Dorsum"
set.seed(42); m_nd <- metr(loho(Xm[nd, ], droplevels(y[nd]), fam$mare[nd]), droplevels(y[nd]))

summ <- tribble(~check, ~estimate, ~ci_or_range,
  "LOHO accuracy (95% CI, cluster bootstrap over mares)", obs[["accuracy"]], sprintf("%.3f–%.3f", ci[1, "acc"], ci[2, "acc"]),
  "LOHO AUC (95% CI, cluster bootstrap over mares)", obs[["auc"]], sprintf("%.3f–%.3f", ci[1, "auc"], ci[2, "auc"]),
  "LOHO AUC (95% CI, DeLong; ignores clustering)", ci_delong[2], sprintf("%.3f–%.3f", ci_delong[1], ci_delong[3]),
  "Sensitivity for EtS at threshold 0.5 (95% CI)", mean(pred0[y == "EtS"] == "EtS"), sprintf("%.3f–%.3f", ci[1, "sens"], ci[2, "sens"]),
  "Specificity at threshold 0.5 (95% CI)", mean(pred0[y == "GCtS"] == "GCtS"), sprintf("%.3f–%.3f", ci[1, "spec"], ci[2, "spec"]),
  "Youden-optimal threshold (probability of EtS)", yd$threshold, sprintf("sensitivity %.3f, specificity %.3f", yd$sensitivity, yd$specificity),
  "LOHO accuracy over 20 seeds (median, range)", median(seeds["accuracy", ]), sprintf("%.3f–%.3f", min(seeds["accuracy", ]), max(seeds["accuracy", ])),
  "LOHO AUC over 20 seeds (median, range)", median(seeds["auc", ]), sprintf("%.3f–%.3f", min(seeds["auc", ]), max(seeds["auc", ])),
  "Permutation within mare: null accuracy (median, 95th percentile)", median(perm[, "accuracy"]), sprintf("%.3f; permutation P = %.4f", quantile(perm[, "accuracy"], .95), perm_p_acc),
  "Permutation within mare: null AUC (median, 95th percentile)", median(perm[, "auc"]), sprintf("%.3f; permutation P = %.4f", quantile(perm[, "auc"], .95), perm_p_auc),
  "Leave-one-body-site-out: swabs assigned to the correct site group", sum(loso$correctly_assigned) / sum(loso$n),
    paste(sprintf("%s %d/%d", loso$held_out_site, loso$correctly_assigned, loso$n), collapse = "; "),
  "LOHO without the dorsum: accuracy", m_nd[["accuracy"]], sprintf("AUC %.3f", m_nd[["auc"]])) %>%
  bind_rows(noise %>% group_by(level_pct) %>%
              summarise(check = sprintf("Noise %g%% on ASV counts: LOHO accuracy (median, range; 10 tables)", first(level_pct)),
                        estimate = median(accuracy), ci_or_range = sprintf("%.3f–%.3f; AUC %.3f–%.3f", min(accuracy), max(accuracy), min(auc), max(auc)),
                        .groups = "drop") %>% select(-level_pct))
write.csv(summ, file.path(TAB, "rf_stability_summary.csv"), row.names = FALSE)
# raw values of the repeated runs
runs <- bind_rows(
  tibble(check = "observed (script 04)", rep = 1, accuracy = obs[["accuracy"]], auc = obs[["auc"]]),
  tibble(check = "random seeds", rep = 1:20, accuracy = seeds["accuracy", ], auc = seeds["auc", ]),
  noise %>% transmute(check = sprintf("noise %g%%", level_pct), rep, accuracy, auc),
  tibble(check = "labels permuted within mare", rep = seq_len(nrow(perm)), accuracy = perm[, "accuracy"], auc = perm[, "auc"]))
write.csv(runs, file.path(TAB, "rf_stability_runs.csv"), row.names = FALSE)
print(as.data.frame(summ)); print(loso)
