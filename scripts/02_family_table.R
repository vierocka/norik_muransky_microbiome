# 02 — Family relative abundances; keep abundant families (>0.5 % in more than four skin swabs).
# In: data/family_table.tsv, data/metadata.csv | Out: data/family_relabund_abundant.csv
suppressPackageStartupMessages(library(tidyverse))
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")   # fam_label(), fam_key()

fam_raw <- read.delim("data/family_table.tsv", check.names = FALSE, comment.char = "", row.names = 1)
colnames(fam_raw) <- sub("_S\\d+$", "", colnames(fam_raw))
mat <- as.matrix(fam_raw); mode(mat) <- "numeric"
mat <- rowsum(mat, fam_key(rownames(mat)))                    # families x samples (no family name: "<rank> (family unassigned)")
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

# Supplementary sheet: the lineages with SILVA's family placeholder "uncultured", each kept separate (fam_label), with the
# values used by the abundance filter above (relative abundance among the 96 skin swabs).
unc <- grepl("f__uncultured$", rownames(fam_raw))
ur <- 100 * t(mat[animal, fam_label(rownames(fam_raw)[unc]), drop = FALSE] / rowSums(mat[animal, ]))
write.csv(tibble(lineage = gsub("[a-z]__", "", sub("^d__Bacteria;", "", rownames(fam_raw)[unc])) %>% gsub(";", "; ", .),
                 label = rownames(ur), swabs_over_0.5pct = rowSums(ur > 0.5), swabs_present = rowSums(ur > 0),
                 mean_pct = rowMeans(ur), max_pct = apply(ur, 1, max), analysed_separately = rowSums(ur > 0.5) > 4) %>%
            arrange(desc(swabs_over_0.5pct), desc(mean_pct)),
          "results/tables/uncultured_family_lineages.csv", row.names = FALSE)
cat("Saved data/family_relabund_abundant.csv\n")
