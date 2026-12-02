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

# Complementary 1: ALDEx2 CLR on counts summed per mare and site group (12 pairs), 128 MC instances; on each instance
# an exact two-sided Wilcoxon signed-rank test of the 12 CLR differences, BH within instance, then the mean over
# instances (expected BH, as in ALDEx2). The test is written out because the paired Wilcoxon of aldex.ttest (ALDEx2
# 1.44.0) drops the observed value from one tail: P depends on the column order and V = 0 gives P = 0, although the
# exact minimum for 12 pairs is 1/2048 * 2 = 0.00049. ALDEx2's paired t-test is kept as a sensitivity result.
# Effect is oriented so that > 0 = higher at GCtS.
aldex_paired <- function(cnt, meta, mc = 128, seed = 42) {
  key <- paste(meta$mare, meta$group2); ag <- t(rowsum(t(cnt), key))
  mares <- sort(unique(meta$mare)); ag <- ag[, c(paste(mares, "GCtS"), paste(mares, "EtS"))]
  cond <- rep(c("GCtS", "EtS"), each = length(mares))
  set.seed(seed)
  x <- ALDEx2::aldex.clr(round(ag), cond, mc.samples = mc, denom = "all", verbose = FALSE)
  tt <- ALDEx2::aldex.ttest(x, paired.test = TRUE); ef <- ALDEx2::aldex.effect(x, verbose = FALSE, paired.test = TRUE)
  mci <- ALDEx2::getMonteCarloInstances(x); n <- length(mares)
  wi_p <- sapply(seq_len(mc), function(k) {
    d <- sapply(mares, function(m) mci[[paste(m, "GCtS")]][, k] - mci[[paste(m, "EtS")]][, k])
    v <- apply(d, 1, function(z) sum(rank(abs(z))[z > 0]))
    p.adjust(pmin(1, 2 * pmin(psignrank(v, n), psignrank(v - 1, n, lower.tail = FALSE))), "BH")
  })
  rownames(wi_p) <- rownames(mci[[1]]); wi_eBH <- rowMeans(wi_p)
  # Direction fixed by ALDEx2's convention (1.44.0): effect = 2nd minus 1st factor level, here GCtS - EtS (verified
  # 2026-11-20). Two guards stop the run if this changes: level order, and agreement with the raw paired log-ratios.
  stopifnot(identical(grep("^rab\\.win\\.", names(ef), value = TRUE), c("rab.win.EtS", "rab.win.GCtS")))
  ref <- apply(log2((ag[, seq_along(mares)] + .5) / (ag[, -seq_along(mares)] + .5)), 1, median)
  eff <- ef$effect; stopifnot(cor(eff, ref[rownames(ef)], use = "complete.obs") > 0)
  tibble::tibble(feature = rownames(tt), aldex_wi_p_adj = unname(wi_eBH[rownames(tt)]), aldex_t_p_adj = tt$we.eBH,
                 aldex_effect = eff[match(rownames(tt), rownames(ef))])
}

# Sensitivity for site weighting: ALDEx2 CLR per swab (pooled counts let deep swabs such as the dorsum dominate a group);
# per Monte Carlo instance the mean CLR of the four GCtS and four EtS swabs of each mare, then the same exact test.
aldex_swab <- function(cnt, meta, mc = 128, seed = 42) {
  set.seed(seed); mares <- sort(unique(meta$mare)); n <- length(mares); id <- colnames(cnt)
  x <- ALDEx2::aldex.clr(round(cnt), meta$group2, mc.samples = mc, denom = "all", verbose = FALSE)
  mci <- ALDEx2::getMonteCarloInstances(x)
  grp <- function(m, g) id[meta$mare == m & meta$group2 == g]
  D <- lapply(seq_len(mc), function(k) sapply(mares, function(m)
    rowMeans(sapply(grp(m, "GCtS"), function(s) mci[[s]][, k])) - rowMeans(sapply(grp(m, "EtS"), function(s) mci[[s]][, k]))))
  P <- sapply(D, function(d) { v <- apply(d, 1, function(z) sum(rank(abs(z))[z > 0]))
    p.adjust(pmin(1, 2 * pmin(psignrank(v, n), psignrank(v - 1, n, lower.tail = FALSE))), "BH") })
  tibble::tibble(feature = rownames(D[[1]]), aldex_swab_p_adj = rowMeans(P),
                 aldex_swab_effect = rowMeans(sapply(D, function(d) apply(d, 1, median))))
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

# Family label from SILVA taxonomy strings. SILVA's family placeholder "uncultured" (a family-level clade without a name)
# occurs in many unrelated lineages; it is labelled with the lowest named higher rank, e.g. "Gaiellales (uncultured family)",
# so that unrelated lineages are not pooled. All other families keep their SILVA name; missing families get `missing`.
fam_label <- function(tx, missing = NA_character_) {
  f <- ifelse(grepl("f__[^;]", tx), trimws(sub("^.*?f__([^;]*).*$", "\\1", tx, perl = TRUE)), NA_character_)
  ph <- !is.na(f) & f == "uncultured"
  f[ph] <- vapply(tx[ph], function(t) {
    r <- sub("^[a-z]__", "", trimws(strsplit(sub(";\\s*f__.*$", "", t, perl = TRUE), ";")[[1]]))
    paste0(tail(r[r != "" & r != "uncultured"], 1), " (uncultured family)") }, "", USE.NAMES = FALSE)
  ifelse(is.na(f), missing, f)
}

# Family key used wherever lineages without a family are kept as separate features (scripts 01b, 02, 03, 03b, 03c, 04b,
# 05c): named families as fam_label(); a lineage without any family name is labelled with its lowest named rank (domain to
# order), e.g. "Bacilli (family unassigned)", parallel to the genus label "Family (genus unassigned)". The 60 such lineages
# in data/family_table.tsv give 60 distinct labels (checked 2026-12-01). Pooled analyses (04, 04h, 08) keep "Unassigned".
fam_key <- function(tx) {
  f <- fam_label(tx)
  miss <- is.na(f)
  f[miss] <- vapply(tx[miss], function(t) {
    r <- sub("^[a-z]?__", "", trimws(strsplit(t, ";")[[1]])[1:4])
    r <- r[!is.na(r) & r != "" & r != "uncultured"]
    paste0(if (length(r)) tail(r, 1) else "Unclassified", " (family unassigned)") }, "", USE.NAMES = FALSE)
  f
}
