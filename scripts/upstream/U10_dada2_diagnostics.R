# U10 — DADA2 diagnostics for the adopted 225/220 run (called by U10_dada2_diagnostics_hpc.sh).
# Questions: (1) which quality scores occur (NovaSeq binning)? (2) does the default error model fit the observed
# error rates? (3) why do read pairs fail to merge (overlap too short vs mismatches)? (4) do results change with an
# error model forced to be non-increasing with quality score (a common adjustment for binned NovaSeq scores)?
# Settings follow q2-dada2 2024.10 denoise-paired defaults: truncQ 2, maxEE 2/2, maxN 0, rm.phix, minOverlap 12,
# per-sample (no pooling), consensus chimera removal, minFoldParentOverAbundance 1, 1e6 reads for error learning.
# Diagnostic only: the analysis tables stay those of U9 unless these checks show a material difference.
# In (environment): READS (provider-trimmed *_R1_001_trimmed.fastq.gz / *_R2_*), OUT, REPSEQ_FASTA, TAXONOMY_TSV, THREADS
# Out (in OUT): quality_values.csv, error_fit_summary.csv, errors_*.pdf, err_*.rds, track_*.csv,
#   merge_diagnostics_default.csv, seqtab_*.rds, model_comparison_*.csv, sessionInfo.txt

suppressPackageStartupMessages({ library(dada2); library(ShortRead); library(Biostrings) })
reads <- Sys.getenv("READS"); out <- Sys.getenv("OUT"); th <- as.integer(Sys.getenv("THREADS", "24"))
repseq_fa <- Sys.getenv("REPSEQ_FASTA"); tax_tsv <- Sys.getenv("TAXONOMY_TSV")
TRUNC <- c(225, 220); MINOV <- 12
stopifnot(dir.exists(reads), nzchar(out), file.exists(repseq_fa), file.exists(tax_tsv))
dir.create(file.path(out, "filtered"), recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

fnF <- sort(list.files(reads, pattern = "_R1_001_trimmed\\.fastq\\.gz$", full.names = TRUE))
fnR <- sub("_R1_001_trimmed", "_R2_001_trimmed", fnF)
stopifnot(length(fnF) == 97, all(file.exists(fnR)))
smp <- sub("_R1_001_trimmed\\.fastq\\.gz$", "", basename(fnF))

# ---- 1. quality-score values present (20,000 reads from each of 10 files, R1 and R2)
set.seed(1); pick <- sort(sample(seq_along(fnF), 10))
qv <- do.call(rbind, lapply(c(fnF[pick], fnR[pick]), function(f) {
  fq <- yield(FastqSampler(f, 20000)); q <- as(quality(fq), "matrix"); q <- q[!is.na(q)]
  tb <- table(q); data.frame(file = basename(f), Q = as.integer(names(tb)), n = as.numeric(tb))
}))
agg <- aggregate(n ~ Q, qv, sum); agg$share <- agg$n / sum(agg$n)
write.csv(agg, file.path(out, "quality_values.csv"), row.names = FALSE)
cat("Distinct quality scores:", nrow(agg), "->", paste(agg$Q, collapse = " "), "\n")

# ---- 2. filtering (same settings as q2-dada2)
fF <- file.path(out, "filtered", paste0(smp, "_F.fastq.gz")); fR <- file.path(out, "filtered", paste0(smp, "_R.fastq.gz"))
ft <- filterAndTrim(fnF, fF, fnR, fR, truncLen = TRUNC, maxEE = c(2, 2), truncQ = 2, maxN = 0, rm.phix = TRUE,
                    compress = TRUE, multithread = th)
keep <- file.exists(fF) & file.exists(fR); fF <- fF[keep]; fR <- fR[keep]; s_keep <- smp[keep]; names(fF) <- names(fR) <- s_keep

# ---- 3. error models: default loess fit and a fit forced to be non-increasing with quality score
loess_monotone <- function(trans) {
  e <- loessErrfun(trans); nt <- c("A", "C", "G", "T")
  for (a in nt) {
    oth <- paste0(a, "2", setdiff(nt, a))
    for (r in oth) e[r, ] <- cummin(e[r, ])          # error rate may not rise with a higher quality score
    e[paste0(a, "2", a), ] <- 1 - colSums(e[oth, , drop = FALSE])
  }
  e
}
learn <- function(f, len, fun) learnErrors(f, nbases = 1e6 * len, errorEstimationFunction = fun, multithread = th,
                                            randomize = FALSE, verbose = 0)
err <- list(default_F = learn(fF, TRUNC[1], loessErrfun), default_R = learn(fR, TRUNC[2], loessErrfun),
            monotone_F = learn(fF, TRUNC[1], loess_monotone), monotone_R = learn(fR, TRUNC[2], loess_monotone))
for (k in names(err)) {
  saveRDS(err[[k]], file.path(out, paste0("err_", k, ".rds")))
  pdf(file.path(out, paste0("errors_", k, ".pdf")), width = 10, height = 10)
  print(plotErrors(err[[k]], nominalQ = TRUE)); dev.off()
}

# Fit summary per substitution type: observed rate (counts of the last self-consistency step) vs fitted rate,
# only at quality scores that occur; rises of the fitted rate with quality (> 10 % per step) are counted.
fit_summary <- function(e, tag) {
  tr <- e$trans; fit <- getErrors(e)[, colnames(e$trans)]; nt <- c("A", "C", "G", "T")
  do.call(rbind, lapply(nt, function(a) {
    rows <- paste0(a, "2", nt); tot <- colSums(tr[rows, , drop = FALSE]); used <- tot > 0
    do.call(rbind, lapply(setdiff(nt, a), function(b) {
      r <- paste0(a, "2", b); obs <- tr[r, used] / tot[used]; fv <- fit[r, used]; w <- tot[used]
      ok <- obs > 0
      data.frame(model = tag, transition = r, n_quality_scores_observed = sum(used),
                 weighted_mean_log10_obs_over_fit = if (any(ok)) sum(w[ok] * log10(obs[ok] / fv[ok])) / sum(w[ok]) else NA,
                 n_fitted_rises_with_Q = sum(diff(fit[r, used]) > 0.1 * head(fit[r, used], -1)))
    }))
  }))
}
write.csv(do.call(rbind, Map(fit_summary, err, names(err))), file.path(out, "error_fit_summary.csv"), row.names = FALSE)

# ---- 4. denoising, merging (with rejects), chimera removal for each error model
gu <- function(x) sum(getUniques(x))
run_model <- function(tag) {
  dF <- dada(fF, err = err[[paste0(tag, "_F")]], multithread = th, verbose = 0)
  dR <- dada(fR, err = err[[paste0(tag, "_R")]], multithread = th, verbose = 0)
  mg <- mergePairs(dF, fF, dR, fR, minOverlap = MINOV, returnRejects = TRUE)
  acc <- lapply(mg, function(m) m[m$accept, ])
  st <- removeBimeraDenovo(makeSequenceTable(acc), method = "consensus", minFoldParentOverAbundance = 1,
                           multithread = th, verbose = FALSE)
  saveRDS(st, file.path(out, paste0("seqtab_", tag, ".rds")))
  trk <- data.frame(sample = s_keep, input = ft[keep, 1], filtered = ft[keep, 2], denoisedF = sapply(dF, gu),
                    denoisedR = sapply(dR, gu), merged = sapply(acc, function(m) sum(m$abundance)),
                    nonchimeric = rowSums(st)[s_keep])
  trk$pct_merged_of_input <- 100 * trk$merged / trk$input
  trk$pct_merged_of_denoised <- 100 * trk$merged / pmin(trk$denoisedF, trk$denoisedR)
  write.csv(trk, file.path(out, paste0("track_", tag, ".csv")), row.names = FALSE)
  if (tag == "default") {
    md <- do.call(rbind, lapply(names(mg), function(s) {
      m <- mg[[s]]; ov <- m$nmatch + m$nmismatch + m$nindel
      data.frame(sample = s, accepted = sum(m$abundance[m$accept]),
                 rejected_overlap_lt12 = sum(m$abundance[!m$accept & ov < MINOV]),
                 rejected_mismatch_or_indel = sum(m$abundance[!m$accept & ov >= MINOV]))
    }))
    write.csv(md, file.path(out, "merge_diagnostics_default.csv"), row.names = FALSE)
    # forward reads only (225 nt), kept for a conditional forward-only reanalysis
    sf <- removeBimeraDenovo(makeSequenceTable(dF), method = "consensus", multithread = th, verbose = FALSE)
    saveRDS(sf, file.path(out, "seqtab_forward_only.rds"))
  }
  st
}
st <- list(default = run_model("default"), monotone = run_model("monotone"))

# ---- 5. comparison: ASVs between models, and with the adopted QIIME 2 run (exact sequence match);
# families from the adopted SILVA taxonomy; organelles and the removed contaminant genus excluded as in script 01.
rs <- readDNAStringSet(repseq_fa); q2 <- setNames(names(rs), as.character(rs))
tax <- read.delim(tax_tsv, check.names = FALSE); tx <- setNames(tax$Taxon, tax[[1]])
fam_of <- function(seqs) {
  t <- tx[q2[seqs]]; f <- ifelse(is.na(t), "unmatched_to_adopted_run", sub(";.*", "", sub(".*f__", "", t)))
  f[!is.na(t) & !grepl("f__", t)] <- "no_family"
  f[grepl("Mitochondria|Chloroplast", t) | grepl("Burkholderia-Caballeronia-Paraburkholderia", t)] <- NA
  f
}
bc <- function(a, b) sum(abs(a - b)) / sum(a + b)
cmp <- do.call(rbind, lapply(s_keep, function(s) {
  a <- st$default[s, ]; b <- st$monotone[s, ]; a <- a[a > 0]; b <- b[b > 0]
  all_s <- union(names(a), names(b)); va <- a[all_s]; vb <- b[all_s]; va[is.na(va)] <- 0; vb[is.na(vb)] <- 0
  fa <- fam_of(all_s); okf <- !is.na(fa)
  fA <- tapply(va[okf], fa[okf], sum); fB <- tapply(vb[okf], fa[okf], sum)
  data.frame(sample = s, asvs_default = length(a), asvs_monotone = length(b),
             pct_reads_default_in_shared_asvs = 100 * sum(a[names(a) %in% names(b)]) / sum(a),
             pct_reads_monotone_in_shared_asvs = 100 * sum(b[names(b) %in% names(a)]) / sum(b),
             pct_reads_default_matching_adopted_run = 100 * sum(a[names(a) %in% names(q2)]) / sum(a),
             pct_reads_monotone_matching_adopted_run = 100 * sum(b[names(b) %in% names(q2)]) / sum(b),
             bray_curtis_asv = bc(va, vb), bray_curtis_family = bc(fA / sum(fA), fB / sum(fB)))
}))
write.csv(cmp, file.path(out, "model_comparison_per_sample.csv"), row.names = FALSE)

fam_share <- function(m) {
  f <- fam_of(colnames(m)); ok <- !is.na(f); x <- t(rowsum(t(m[, ok, drop = FALSE]), f[ok]))
  x / rowSums(x)
}
fd <- fam_share(st$default); fm <- fam_share(st$monotone); fams <- union(colnames(fd), colnames(fm))
pad <- function(x) { y <- matrix(0, nrow(x), length(fams), dimnames = list(rownames(x), fams)); y[, colnames(x)] <- x; y }
fd <- pad(fd); fm <- pad(fm)
fmeans <- data.frame(family = fams, mean_pct_default = 100 * colMeans(fd, na.rm = TRUE),
                     mean_pct_monotone = 100 * colMeans(fm, na.rm = TRUE))
fmeans$diff_pctpts <- fmeans$mean_pct_monotone - fmeans$mean_pct_default
write.csv(fmeans[order(-fmeans$mean_pct_default), ], file.path(out, "model_comparison_family_means.csv"), row.names = FALSE)

unlink(file.path(out, "filtered"), recursive = TRUE)
cat("U10 done\n")
