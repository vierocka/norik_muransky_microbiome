# 02 — Family relative abundances; keep abundant families (>0.5 % in more than four skin swabs).
# In: data/family_table.tsv, data/metadata.csv | Out: data/family_relabund_abundant.csv
suppressPackageStartupMessages(library(tidyverse))
if (basename(getwd()) == "scripts") setwd("..")

fam_raw <- read.delim("data/family_table.tsv", check.names = FALSE, comment.char = "", row.names = 1)
colnames(fam_raw) <- sub("_S\\d+$", "", colnames(fam_raw))
mat <- as.matrix(fam_raw); mode(mat) <- "numeric"
mat <- rowsum(mat, sub("^.*f__", "", rownames(mat)))          # families x samples, duplicates summed
mat <- t(mat)                                                 # samples x families

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws))
mat <- mat[meta$sample_id, ]
rel <- mat / rowSums(mat)
animal <- meta$sample_id[meta$topology != "Environment"]
keep <- colSums(rel[animal, ] > 0.005) > 4
cat("Families passing filter (>0.5% in >4 horse samples):", sum(keep), "\n")

out <- data.frame(sample_id = rownames(rel), topology = meta$topology[match(rownames(rel), meta$sample_id)],
                  rel[, keep], check.names = FALSE)
write.csv(out, "data/family_relabund_abundant.csv", row.names = FALSE)
cat("Saved data/family_relabund_abundant.csv\n")
