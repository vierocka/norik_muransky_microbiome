# Shared differential-abundance tests, GCtS vs EtS with the mare as the unit (sourced by 01b, 03, 03b, 07, 07b).
# meta needs columns mare and group2 ("GCtS"/"EtS") in the column order of the feature matrices.

# Primary: per mare, mean share of the 4 GCtS and 4 EtS swabs; exact Wilcoxon signed-rank over the 12 mares (BH),
# with Hodges-Lehmann estimate and 95 % CI of the GCtS - EtS difference (percentage points).
paired_rel <- function(rel, meta) {
  mares <- sort(unique(meta$mare))
  mg <- sapply(mares, function(m) rowMeans(rel[, meta$mare == m & meta$group2 == "GCtS", drop = FALSE]))
  me <- sapply(mares, function(m) rowMeans(rel[, meta$mare == m & meta$group2 == "EtS", drop = FALSE]))
  d <- 100 * (mg - me)
  w <- lapply(seq_len(nrow(d)), function(i) suppressWarnings(
    tryCatch(wilcox.test(d[i, ], exact = TRUE, conf.int = TRUE), error = function(e) wilcox.test(d[i, ], exact = TRUE))))
  ci <- t(sapply(w, function(x) if (is.null(x$conf.int)) c(NA, NA) else x$conf.int))
  out <- tibble::tibble(feature = rownames(rel), paired_diff_median_pctpts = apply(d, 1, median),
                        paired_diff_IQR_lo = apply(d, 1, quantile, .25), paired_diff_IQR_hi = apply(d, 1, quantile, .75),
                        paired_HL_pctpts = sapply(w, function(x) if (is.null(x$estimate)) NA else unname(x$estimate)),
                        paired_HL_CI_lo = ci[, 1], paired_HL_CI_hi = ci[, 2],
                        mares_GCtS_higher = rowSums(d > 0),
                        paired_p = sapply(w, `[[`, "p.value"))
  out$paired_p_adj <- p.adjust(out$paired_p, "BH"); out
}

# Complementary 1: ALDEx2 on counts summed per mare and site group (12 pairs), paired Wilcoxon, 128 MC instances.
# Effect is oriented so that > 0 = higher at GCtS.
aldex_paired <- function(cnt, meta, mc = 128, seed = 42) {
  key <- paste(meta$mare, meta$group2); ag <- t(rowsum(t(cnt), key))
  mares <- sort(unique(meta$mare)); ag <- ag[, c(paste(mares, "GCtS"), paste(mares, "EtS"))]
  cond <- rep(c("GCtS", "EtS"), each = length(mares))
  set.seed(seed)
  x <- ALDEx2::aldex.clr(round(ag), cond, mc.samples = mc, denom = "all", verbose = FALSE)
  tt <- ALDEx2::aldex.ttest(x, paired.test = TRUE); ef <- ALDEx2::aldex.effect(x, verbose = FALSE, paired.test = TRUE)
  ref <- apply(log2((ag[, seq_along(mares)] + .5) / (ag[, -seq_along(mares)] + .5)), 1, median)
  eff <- ef$effect; if (cor(eff, ref[rownames(ef)], use = "complete.obs") < 0) eff <- -eff
  tibble::tibble(feature = rownames(tt), aldex_wi_p_adj = tt$wi.eBH, aldex_effect = eff[match(rownames(tt), rownames(ef))])
}

# Complementary 2: DESeq2 (~ mare + site group), poscounts size factors, apeglm-shrunk log2 fold changes.
deseq_test <- function(cnt, meta) {
  cd <- data.frame(mare = factor(meta$mare), group2 = factor(meta$group2, levels = c("EtS", "GCtS")))
  dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(round(cnt), colData = cd, design = ~ mare + group2))
  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq2::DESeq(dds, test = "Wald", quiet = TRUE)
  r <- DESeq2::results(dds, name = "group2_GCtS_vs_EtS", cooksCutoff = FALSE, independentFiltering = FALSE)
  sh <- suppressMessages(DESeq2::lfcShrink(dds, coef = "group2_GCtS_vs_EtS", type = "apeglm", quiet = TRUE))
  npar <- ncol(model.matrix(~ mare + group2, cd)); cook_cut <- qf(.99, npar, ncol(dds) - npar)
  tibble::tibble(feature = rownames(r), deseq2_log2FC_apeglm_GCtS_over_EtS = sh$log2FoldChange, deseq2_p = r$pvalue,
                 deseq2_n_cooks_outliers = rowSums(SummarizedExperiment::assays(dds)[["cooks"]] > cook_cut),
                 deseq2_p_adj = p.adjust(r$pvalue, "BH"))
}

# Decision rules: primary = paired test (BH < 0.05); concordant set = paired test, ALDEx2 and DESeq2 all BH < 0.05,
# same direction.
add_rules <- function(d) dplyr::mutate(d,
  higher_at = ifelse(paired_diff_median_pctpts > 0, "GCtS", "EtS"),
  primary_sig = paired_p_adj < 0.05,
  aldex_agrees = aldex_wi_p_adj < 0.05 & sign(aldex_effect) == sign(paired_diff_median_pctpts),
  deseq2_agrees = deseq2_p_adj < 0.05 & sign(deseq2_log2FC_apeglm_GCtS_over_EtS) == sign(paired_diff_median_pctpts),
  consensus_sig = primary_sig & aldex_agrees & deseq2_agrees)
