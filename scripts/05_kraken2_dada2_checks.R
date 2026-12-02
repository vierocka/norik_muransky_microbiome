# 05 — DADA2 merge statistics, Kraken2 cross-check of the family differences, per-sample read key, QC summaries.
# In: denoising-stats.qza, Kraken2 reports | Out: results/tables/dada2_*, kraken2_*, per_sample_key_reads.csv
suppressPackageStartupMessages(library(tidyverse))
if (basename(getwd()) == "scripts") setwd("..")
TAB <- "results/tables"; dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tarball <- if (length(args)) args[1] else "../kraken2_reports.tar.xz"

meta <- read.csv("data/metadata.csv", check.names = FALSE) %>% mutate(across(everything(), trimws)) %>%
  mutate(group2 = case_when(topology %in% c("Left front pastern", "Muzzle", "Ventral abdomen", "Udder") ~ "GCtS",
                            topology %in% c("Dorsum", "Forehead", "Neck", "Pectoral area") ~ "EtS"))

# ---------------------------------------------------------------- DADA2 merging
tmp <- tempfile(); dir.create(tmp); unzip("denoising-stats.qza", exdir = tmp)
L <- readLines(list.files(tmp, "stats.tsv", recursive = TRUE, full.names = TRUE)[1])
d <- read.delim(text = L[!grepl("^#", L)][-1], header = FALSE)
names(d) <- c("sample", "input", "filtered", "pct_filtered", "denoised", "merged", "pct_merged", "nonchim", "pct_nonchim")
d <- d[d$sample != "1_S01", ]                       # horse samples only
mrg <- tibble(median_pct_input_passed_filter = median(d$pct_filtered),
              median_pct_input_merged = median(d$pct_merged),
              iqr_lo = unname(quantile(d$pct_merged, .25)), iqr_hi = unname(quantile(d$pct_merged, .75)),
              median_pct_merged_of_denoised = median(100 * d$merged / d$denoised),
              median_pct_nonchimeric_of_input = median(d$pct_nonchim))
# Merged ASVs cannot exceed 225 + 220 - 12 = 433 nt (DADA2 minimum overlap 12 nt).
tmp2 <- tempfile(); dir.create(tmp2); unzip("rep-seqs.qza", exdir = tmp2)
fa <- readLines(list.files(tmp2, "dna-sequences.fasta", recursive = TRUE, full.names = TRUE)[1])
alen <- nchar(fa[!startsWith(fa, ">")])
mrg <- mrg %>% mutate(asv_length_median = median(alen), asv_length_min = min(alen), asv_length_max = max(alen),
                      max_mergeable_length = 225 + 220 - 12)
write.csv(mrg, file.path(TAB, "dada2_merge_summary.csv"), row.names = FALSE)
print(mrg)

# ---- Kraken2 family table: dominant and differing families (SILVA-only names have no NCBI family)
cons <- read.csv(file.path(TAB, "family_wilcoxon_GCtS_vs_EtS.csv")) %>% filter(consensus_sig) %>% pull(family)
fams <- unique(c("Deinococcaceae", "Micrococcaceae", "Corynebacteriaceae", "Staphylococcaceae", "Moraxellaceae",
                 "Lachnospiraceae", "Oscillospiraceae", "Eggerthellaceae", "Christensenellaceae",
                 "Hungateiclostridiaceae", cons,
                 head(read.csv(file.path(TAB, "rf_importance_mda.csv"))$family, 4)))   # + top random-forest families
kfile <- "data/kraken2_family_pct.csv"
# data/kraken2_family_pct.csv is a cached summary of the Kraken2 reports (an input of this script in the Snakefile).
# It is never deleted: it is rebuilt (overwritten) from the report archive only when it is missing or lacks families.
if (!file.exists(kfile) || !all(fams %in% read.csv(kfile)$family)) {
  if (!file.exists(tarball)) stop(kfile, " is missing or lacks families (", paste(setdiff(fams, if (file.exists(kfile))
    read.csv(kfile)$family), collapse = ", "), "); rebuilding it needs the Kraken2 report archive ", tarball)
  kd <- tempfile(); dir.create(kd)
  untar(tarball, exdir = kd)
  reps <- list.files(kd, "_kraken2\\.report$", recursive = TRUE, full.names = TRUE)
  setting <- c("_notTr01_kraken2.report" = "conf0.1_mhg2", "_notTr033_mhg5_kraken2.report" = "conf0.33_mhg5")
  kr <- map_dfr(names(setting), function(suf) {
    map_dfr(reps[endsWith(reps, suf)], function(f) {
      r <- read.delim(f, header = FALSE, quote = "", col.names = c("pct", "clade", "direct", "rank", "taxid", "name"))
      r <- r %>% filter(rank == "F") %>% mutate(name = trimws(name)) %>% filter(name %in% fams)
      tibble(sample_id = sub("_S[0-9]+$", "", sub(suf, "", basename(f))), setting = setting[[suf]],
             family = fams, pct = r$pct[match(fams, r$name)] %>% replace_na(0),
             reads = r$clade[match(fams, r$name)] %>% replace_na(0))
    })
  })
  write.csv(kr, kfile, row.names = FALSE)
}
kr <- read.csv(kfile) %>% mutate(sample_id = as.character(sample_id)) %>%
  left_join(meta %>% select(sample_id, group2), by = "sample_id") %>% filter(!is.na(group2))

detect <- kr %>% group_by(setting, family) %>%
  summarise(samples_detected = sum(reads > 0), mean_pct = mean(pct), .groups = "drop")
write.csv(detect, file.path(TAB, "kraken2_family_detection.csv"), row.names = FALSE)

# mare-level paired test (mean share of the four GCtS and four EtS swabs per mare; exact signed-rank, 12 mares)
kr <- kr %>% mutate(mare = sub("-.*$", "", sample_id))
pair_p <- function(d) {
  m <- d %>% group_by(mare, group2) %>% summarise(x = mean(pct), .groups = "drop") %>%
    pivot_wider(names_from = group2, values_from = x)
  if (all(m$GCtS == m$EtS)) return(NA_real_)
  suppressWarnings(wilcox.test(m$GCtS, m$EtS, paired = TRUE, exact = TRUE)$p.value)
}
kt <- kr %>% filter(setting == "conf0.1_mhg2") %>% group_by(family) %>%
  summarise(median_GCtS_pct = median(pct[group2 == "GCtS"]), median_EtS_pct = median(pct[group2 == "EtS"]),
            mean_GCtS_pct = mean(pct[group2 == "GCtS"]), mean_EtS_pct = mean(pct[group2 == "EtS"]),
            samples_detected = sum(reads > 0),
            p = if (sum(reads > 0) > 0) pair_p(pick(everything())) else NA_real_,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, "BH"), higher_at = ifelse(mean_GCtS_pct > mean_EtS_pct, "GCtS", "EtS")) %>%
  arrange(p_adj)
write.csv(kt, file.path(TAB, "kraken2_family_GCtS_vs_EtS.csv"), row.names = FALSE)
print(detect, n = Inf); print(kt)

# ---- QC summaries for the figures (FastQC of provider-trimmed reads; Kraken2 parameter sweep)
fq_dir <- if (length(args) > 1) args[2] else "../fastqc"
if (dir.exists(fq_dir) && !file.exists("data/fastqc_summary_long.csv")) {
  fq <- list.files(fq_dir, "fastqc_data.txt", recursive = TRUE, full.names = TRUE)
  get_mod <- function(L, name) {
    i <- grep(paste0("^>>", name), L); j <- grep("^>>END_MODULE", L); j <- j[j > i][1]
    x <- L[(i + 1):(j - 1)]; x <- x[!grepl("^#", x)]
    read.delim(text = x, header = FALSE)
  }
  fqs <- map_dfr(fq, function(f) {
    L <- readLines(f); smp <- sub("_R[12]_001.*", "", basename(dirname(f))); rd <- sub(".*_(R[12])_001.*", "\\1", basename(dirname(f)))
    q <- get_mod(L, "Per base sequence quality"); g <- get_mod(L, "Per sequence GC content")
    l <- get_mod(L, "Sequence Length Distribution"); tot <- as.numeric(sub(".*\t", "", grep("^Total Sequences", L, value = TRUE)))
    bind_rows(tibble(module = "quality_median", x = as.numeric(sub("-.*", "", q$V1)), y = q$V3),
              tibble(module = "gc", x = g$V1, y = g$V2),
              tibble(module = "length", x = as.numeric(sub("-.*", "", l$V1)), y = l$V2),
              tibble(module = "total_reads", x = NA, y = tot)) %>%
      mutate(sample = smp, read = rd)
  })
  write.csv(fqs, "data/fastqc_summary_long.csv", row.names = FALSE)
}
# Kraken2 parameter sweep (percentage of unclassified reads per sample and setting; scripts/upstream/U6)
k2p_src <- if (length(args) > 2) args[3] else "../descriptive_material/kraken2_summary_table.csv"
if (file.exists(k2p_src) && !file.exists("data/kraken2_parameter_summary.csv")) {
  write.csv(read.delim(k2p_src), "data/kraken2_parameter_summary.csv", row.names = FALSE)
}
cat("FastQC and Kraken2 parameter summaries in data/\n")

# ---- Per-sample key: sample, mare, body site, NCBI sample name, read pairs at each step, ASVs
rps <- read.csv(file.path(TAB, "descriptive_reads_per_sample.csv")) %>% mutate(sample_id = as.character(sample_id))
key <- rps %>% transmute(
  sample_id, mare = ifelse(topology == "Environment", "–", paste0("H", as.integer(horse) - 1)),
  ncbi_sample_name = ifelse(topology == "Environment", "ENV-1", paste0("M", sub("-", "-", sample_id))),
  body_site = topology, site_group = group2, raw_read_pairs = raw, trimmed_read_pairs = trimmed,
  reads_after_dada2 = dada2_nonchimeric, reads_final = final, asvs = n_asv,
  biosample_accession = "[after submission]", sra_run_accession = "[after submission]") %>%
  arrange(site_group == "Environment", as.integer(sub("-.*", "", sample_id)), sample_id)
write.csv(key, file.path(TAB, "per_sample_key_reads.csv"), row.names = FALSE)
cat("Per-sample key written:", nrow(key), "samples\n")
