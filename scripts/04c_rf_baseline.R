#!/usr/bin/env Rscript
# 04c — Single-family threshold classifiers (same leave-one-horse-out scheme) as a baseline for the random forest.
# Out: results/tables/rf_baseline_single_variable.csv, rf_baseline_best_family_by_site.csv
suppressPackageStartupMessages({library(tidyverse); library(pROC)})
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"
fam <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE) %>% filter(topology != "Environment") %>%
  mutate(sample_id = as.character(sample_id), mare = sub("-.*$", "", sample_id),
         y = ifelse(topology %in% c("Left front pastern","Muzzle","Ventral abdomen","Udder"), "GCtS", "EtS"))
fc <- setdiff(names(fam), c("sample_id","topology","mare","y"))
al <- read.csv("results/tables/diversity_alpha_per_sample.csv") %>% mutate(sample_id = as.character(sample_id))
fam$shannon <- al$shannon[match(fam$sample_id, al$sample_id)]
# single-variable rule with leave-one-mare-out: threshold + direction chosen on training mares (max accuracy)
loho_rule <- function(x) {
  pred <- character(nrow(fam))
  for (m in unique(fam$mare)) { tr <- fam$mare != m
    cand <- sort(unique(x[tr])); cut <- (head(cand, -1) + tail(cand, -1)) / 2
    acc_hi <- sapply(cut, function(c) mean(ifelse(x[tr] > c, "EtS", "GCtS") == fam$y[tr]))
    acc_lo <- sapply(cut, function(c) mean(ifelse(x[tr] > c, "GCtS", "EtS") == fam$y[tr]))
    if (max(acc_hi) >= max(acc_lo)) { c <- cut[which.max(acc_hi)]; pred[!tr] <- ifelse(x[!tr] > c, "EtS", "GCtS") }
    else { c <- cut[which.max(acc_lo)]; pred[!tr] <- ifelse(x[!tr] > c, "GCtS", "EtS") } }
  mean(pred == fam$y)
}
res <- map_dfr(c(fc, "shannon"), function(f) {
  x <- fam[[f]]
  tibble(feature = f, loho_accuracy = loho_rule(x),
         auc = as.numeric(auc(roc(fam$y, x, quiet = TRUE))))
}) %>% arrange(desc(loho_accuracy))
res_nd <- NULL
# without the dorsum
fam0 <- fam; nd <- fam0$topology != "Dorsum"; fam <- fam0[nd, ]
res <- res %>% mutate(loho_accuracy_without_dorsum = map_dbl(feature, ~ loho_rule(fam[[.x]])),
                      auc_without_dorsum = map_dbl(feature, ~ as.numeric(auc(roc(fam$y, fam[[.x]], quiet = TRUE)))))
fam <- fam0
rf <- read.csv(file.path(TAB, "rf_oob_vs_loho.csv"))
res <- bind_rows(tibble(feature = "random forest (all abundant families; script 04)",
                        loho_accuracy = rf$value[rf$metric == "LOHO accuracy"], auc = rf$value[rf$metric == "LOHO AUC"]),
                 res)
write.csv(res, file.path(TAB, "rf_baseline_single_variable.csv"), row.names = FALSE)
best <- res$feature[2]
site <- fam %>% group_by(topology, site_group = y) %>%
  summarise(best_family = best, median_pct = 100 * median(.data[[best]]), min_pct = 100 * min(.data[[best]]),
            max_pct = 100 * max(.data[[best]]), .groups = "drop") %>% arrange(site_group, topology)
write.csv(site, file.path(TAB, "rf_baseline_best_family_by_site.csv"), row.names = FALSE)
print(head(res, 6) %>% as.data.frame()); print(as.data.frame(site))
