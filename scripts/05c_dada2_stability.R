#!/usr/bin/env Rscript
# 05c — Stability of the adopted DADA2 run (U9, truncation 225/220) from the U10 diagnostics: is U10's default arm the
# adopted run, how many read pairs failed to merge and at which sites, and do family results depend on merging?
# Family of a forward-only ASV = family of the adopted ASVs sharing its first 225 nt (by reads), else of the nearest
# prefix (Hamming <= 15). The contaminant genus and organelles are removed as in script 01. The monotone arm of U10
# is not used: its error model lies far below the observed rates at Q37 (cummin carries a trough of averaged Q scores).
# In: dada2_diagnostics/ (U10 output, kept outside the repository), rep-seqs.qza, taxonomy.qza, denoising-stats.qza
# Out: results/tables/dada2_stability_summary.csv, dada2_stability_sites.csv, dada2_stability_families.csv
suppressPackageStartupMessages({ library(tidyverse); library(Biostrings); library(vegan) })
if (basename(getwd()) == "scripts") setwd("..")
source("scripts/da_helpers.R")
D <- "dada2_diagnostics"; TAB <- "results/tables"; tmp <- tempfile(); dir.create(tmp)
qza <- function(f, pat) { unzip(f, exdir = tmp); list.files(tmp, pat, recursive = TRUE, full.names = TRUE)[1] }
rs <- readDNAStringSet(qza("rep-seqs.qza", "dna-sequences.fasta")); q2 <- setNames(names(rs), as.character(rs))
tax <- read.delim(qza("taxonomy.qza", "taxonomy.tsv"), check.names = FALSE); tx <- setNames(tax$Taxon, tax[[1]])
stats <- read.delim(qza("denoising-stats.qza", "stats.tsv"), comment.char = "#", check.names = FALSE)
stats <- stats[stats[[1]] != "#q2:types", ]
trk <- read.csv(file.path(D, "track_default.csv")); md <- read.csv(file.path(D, "merge_diagnostics_default.csv"))
st <- readRDS(file.path(D, "seqtab_default.rds")); sf <- readRDS(file.path(D, "seqtab_forward_only.rds"))

# 1. reproduction: U10 default arm vs the adopted QIIME 2 run
s <- stats[match(trk$sample, stats[[1]]), ]
n_same <- sum(as.numeric(s$input) == trk$input & as.numeric(s$filtered) == trk$filtered & as.numeric(s$denoised) == trk$denoisedF &
              as.numeric(s$merged) == trk$merged & as.numeric(s$`non-chimeric`) == trk$nonchimeric)
at <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
ok <- q2[colnames(st)] %in% rownames(at); x <- t(st[colnames(at), ok]); y <- as.matrix(at[q2[colnames(st)[ok]], colnames(at)])
stopifnot(all(colnames(st) %in% names(q2)), ncol(st) == length(q2), sum(x != y) == 0)

# 2. families as in script 02 (five ranks; missing ranks padded with "__"; organelles and contaminant dropped)
fam_of <- function(t) { p <- strsplit(gsub("; ?", ";", t), ";")[[1]]; p <- c(p, rep("__", 5))[1:5]
  fam_key(paste(p, collapse = ";")) }
ids <- names(q2); fam <- setNames(vapply(tx[q2], fam_of, ""), ids)
fam[grepl("mitochondria|chloroplast", tx[q2], ignore.case = TRUE) | grepl("g__Burkholderia-Caballeronia-Paraburkholderia", tx[q2])] <- NA
wt <- colSums(st)[ids]; pre <- substr(ids, 1, 225)
fp <- sapply(split(seq_along(pre), pre), function(i) { f <- ifelse(is.na(fam[i]), "DROP", fam[i]); x <- tapply(wt[i], f, sum); names(x)[which.max(x)] })
fs <- colnames(sf); tot <- colSums(sf); exact <- fs %in% names(fp); um <- fs[!exact]
PD <- do.call(rbind, strsplit(names(fp), ""))
near <- function(z) { h <- rowSums(sweep(PD, 2, strsplit(z, "")[[1]], "!=")); i <- which.min(h); if (h[i] <= 15) fp[[i]] else "no_close_match" }
ff <- setNames(rep(NA_character_, length(fs)), fs); ff[exact] <- fp[fs[exact]]; ff[um] <- vapply(um, near, ""); ff[ff == "DROP"] <- NA
share <- function(m, f) { k <- !is.na(f); r <- t(rowsum(t(m[, k, drop = FALSE]), f[k])); rownames(r) <- sub("_S\\d+$", "", rownames(r)); r / rowSums(r) }
Fm <- share(st, fam[colnames(st)]); Ff <- share(sf, ff[colnames(sf)])

abund <- read.csv("data/family_relabund_abundant.csv", check.names = FALSE)
meta <- abund %>% filter(topology != "Environment") %>% transmute(sample_id, topology, mare = sub("-.*$", "", sample_id),
  group2 = ifelse(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder"), "GCtS", "EtS"))
cols <- setdiff(names(abund), c("sample_id", "topology"))
stopifnot(max(abs(Fm[abund$sample_id, cols] - as.matrix(abund[, cols]))) < 1e-9)   # same shares as the adopted tables
all_f <- union(colnames(Fm), colnames(Ff)); pad <- function(r) { o <- matrix(0, nrow(r), length(all_f), dimnames = list(rownames(r), all_f)); o[, colnames(r)] <- r; o[meta$sample_id, ] }
Fm <- pad(Fm); Ff <- pad(Ff)

# 3. family results on merged vs forward-only reads (primary mare-level paired test)
pm <- paired_rel(t(Fm[, cols]), meta); pf <- paired_rel(t(Ff[, cols]), meta)
fam_out <- tibble(family = cols, mean_pct_merged = 100 * colMeans(Fm[, cols]), mean_pct_forward = 100 * colMeans(Ff[, cols]),
  ratio_forward_over_merged = mean_pct_forward / mean_pct_merged, median_diff_pctpts_merged = pm$paired_diff_median_pctpts,
  median_diff_pctpts_forward = pf$paired_diff_median_pctpts, mares_GCtS_higher_merged = pm$mares_GCtS_higher,
  mares_GCtS_higher_forward = pf$mares_GCtS_higher, p_adj_merged = pm$paired_p_adj, p_adj_forward = pf$paired_p_adj) %>%
  mutate(primary_merged = p_adj_merged < 0.05, primary_forward = p_adj_forward < 0.05,
         same_direction = sign(median_diff_pctpts_merged) == sign(median_diff_pctpts_forward)) %>% arrange(desc(mean_pct_merged))
write.csv(fam_out, file.path(TAB, "dada2_stability_families.csv"), row.names = FALSE)

set.seed(42); perm <- function(F) { a <- adonis2(vegdist(F) ~ topology + mare, data = meta, by = "margin", permutations = 999); a$R2[1:2] }
rm <- perm(Fm); rf <- perm(Ff)

# 4. failed merging per swab, by site and site group
md$sample_id <- sub("_S\\d+$", "", md$sample); md$total <- md$accepted + md$rejected_overlap_lt12 + md$rejected_mismatch_or_indel
sw <- meta %>% left_join(md, by = "sample_id") %>% mutate(pct_overlap = 100 * rejected_overlap_lt12 / total)
sites <- sw %>% group_by(topology, group2) %>% summarise(median_pct_pairs_not_merged_overlap = median(pct_overlap), .groups = "drop")
write.csv(sites, file.path(TAB, "dada2_stability_sites.csv"), row.names = FALSE)
gm <- sw %>% group_by(mare, group2) %>% summarise(v = mean(pct_overlap), .groups = "drop") %>% pivot_wider(names_from = group2, values_from = v)
keep <- fam_out$same_direction & fam_out$primary_merged & fam_out$primary_forward
sm <- tibble(metric = c("samples_identical_at_every_step", "asvs", "asv_sample_cells_differing", "pct_pairs_merged", "pct_pairs_overlap_lt12",
    "pct_pairs_mismatch", "median_pct_overlap_GCtS", "median_pct_overlap_EtS", "mares_overlap_loss_GCtS_higher", "p_overlap_loss_paired",
    "rho_overlap_loss_Lachnospiraceae", "pct_forward_reads_exact_prefix", "n_families_tested", "n_primary_merged", "n_primary_forward",
    "n_primary_merged_kept_forward", "site_R2_merged", "site_R2_forward", "mare_R2_merged", "mare_R2_forward", "median_family_bray_merged_vs_forward"),
  value = c(n_same, ncol(st), sum(x != y), 100 * sum(md$accepted) / sum(md$total), 100 * sum(md$rejected_overlap_lt12) / sum(md$total),
    100 * sum(md$rejected_mismatch_or_indel) / sum(md$total), median(sw$pct_overlap[sw$group2 == "GCtS"]), median(sw$pct_overlap[sw$group2 == "EtS"]),
    sum(gm$GCtS > gm$EtS), wilcox.test(gm$GCtS, gm$EtS, paired = TRUE, exact = TRUE)$p.value,
    cor(sw$pct_overlap, Fm[sw$sample_id, "Lachnospiraceae"], method = "spearman"), 100 * sum(tot[exact]) / sum(tot), length(cols),
    sum(fam_out$primary_merged), sum(fam_out$primary_forward), sum(keep), rm[1], rf[1], rm[2], rf[2], median(rowSums(abs(Fm - Ff)) / 2)))
write.csv(sm, file.path(TAB, "dada2_stability_summary.csv"), row.names = FALSE); print(as.data.frame(sm))
print(as.data.frame(head(fam_out %>% filter(mean_pct_merged >= 0.1) %>% arrange(desc(abs(log2(ratio_forward_over_merged)))), 6)))
unlink(tmp, recursive = TRUE)
