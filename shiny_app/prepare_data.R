#!/usr/bin/env Rscript
# NORMA app data: export QIIME 2, PICRUSt2 and statistics results to Parquet (shiny_app/data/).
# Run from the repository root after the analysis scripts: Rscript shiny_app/prepare_data.R
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(arrow); library(vegan)})
if (basename(getwd()) == "shiny_app") setwd("..")
source("scripts/da_helpers.R")   # fam_label(), fam_key()
TAB <- "results/tables"; OUT <- "shiny_app/data"; dir.create(OUT, showWarnings = FALSE)
rd <- function(f) read.csv(file.path(TAB, f), check.names = FALSE, stringsAsFactors = FALSE)
SITES <- c("Muzzle", "Left front pastern", "Ventral abdomen", "Udder", "Forehead", "Neck", "Pectoral area", "Dorsum")

# ---- samples: key, mare characteristics, diversity
key <- rd("per_sample_key_reads.csv")
alpha <- rd("diversity_alpha_per_sample.csv") %>% mutate(sample_id = as.character(sample_id))
mares <- read.csv("data/mare_records.csv", stringsAsFactors = FALSE) %>%
  transmute(mare, birth_year, age = age_at_sampling_years, coat = coat_colour_and_markings, other_disease)
samples <- key %>% filter(body_site %in% SITES) %>%
  transmute(sample_id, mare, site = body_site, group = ifelse(site_group == "GCtS", "Ground contact", "Elevated"),
            reads = reads_final, asvs) %>%
  left_join(alpha %>% transmute(sample_id, shannon, observed_asv = observed_asv_rarefied), by = "sample_id") %>%
  left_join(mares, by = "mare") %>%
  mutate(site = factor(site, SITES), mare = factor(mare, paste0("H", 1:12))) %>% arrange(mare, site)

# ---- family and phylum relative abundance (all families; contaminant and organelles already removed)
ft <- read.delim("data/family_table.tsv", check.names = FALSE, skip = 0)
names(ft)[1] <- "taxon"
lvl <- function(x, p) { m <- regmatches(x, regexpr(paste0(p, "__[^;]+"), x)); out <- rep(NA_character_, length(x))
  out[grepl(paste0(p, "__[^;]+"), x)] <- sub(paste0(p, "__"), "", m); trimws(out) }
long <- ft %>% pivot_longer(-taxon, names_to = "col", values_to = "n") %>%
  mutate(sample_id = sub("_S\\d+$", "", col)) %>% filter(sample_id %in% samples$sample_id) %>%
  group_by(sample_id) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(phylum = coalesce(lvl(taxon, "p"), "Unassigned"), class = coalesce(lvl(taxon, "c"), "Unassigned"),
         family = fam_key(taxon))   # as script 02: "uncultured" and missing families kept per lineage
family <- long %>% group_by(sample_id, phylum, class, family) %>% summarise(pct = sum(pct), .groups = "drop") %>%
  filter(pct > 0)
phylum <- long %>% group_by(sample_id, phylum) %>% summarise(pct = sum(pct), .groups = "drop") %>% filter(pct > 0)

# ---- PCoA (Bray–Curtis on family relative abundances, as in scripts 04 and 08: unassigned families pooled)
m <- family %>% mutate(family = ifelse(grepl(" \\(family unassigned\\)$", family), "Unassigned", family)) %>%
  group_by(sample_id, family) %>% summarise(pct = sum(pct), .groups = "drop") %>% pivot_wider(names_from = family, values_from = pct, values_fill = 0)
mm <- as.matrix(m[, -1]); rownames(mm) <- m$sample_id
pc <- cmdscale(vegdist(mm, "bray"), k = 2, eig = TRUE)
ev <- pc$eig[pc$eig > 0]; expl <- round(100 * pc$eig[1:2] / sum(ev), 1)
samples <- samples %>% left_join(tibble(sample_id = rownames(pc$points), pcoa1 = pc$points[, 1], pcoa2 = pc$points[, 2]),
                                 by = "sample_id")

# ---- predicted pathways (PICRUSt2, unstratified, % of all pathways per sample) for the tested pathways
pw_tests <- rd("picrust2_pathway_GCtS_vs_EtS.csv")
pw <- read.delim(gzfile("picrust2_output/pathways_out_family/path_abun_unstrat.tsv.gz"), check.names = FALSE)
pathway <- pw %>% pivot_longer(-pathway, names_to = "col", values_to = "abun") %>%
  mutate(sample_id = sub("_S\\d+$", "", col)) %>% filter(sample_id %in% samples$sample_id) %>%
  group_by(sample_id) %>% mutate(pct = 100 * abun / sum(abun)) %>% ungroup() %>%
  filter(pathway %in% pw_tests$pathway) %>% select(sample_id, pathway, pct)


# ---- all taxa, phylum to species (search tab): ASV counts (organelles and contaminant removed) summed per rank
tax <- read.delim("data/taxonomy_export/taxonomy.tsv", check.names = FALSE, stringsAsFactors = FALSE)
asv <- read.delim("data/asv_table_no_mito_chloro.tsv", skip = 1, check.names = FALSE, row.names = 1)
colnames(asv) <- sub("_S\\d+$", "", colnames(asv)); asv <- asv[, samples$sample_id]
asv <- asv[rowSums(asv) > 0, ]
writeLines(as.character(nrow(asv)), file.path(OUT, "n_asv.txt"))   # ASVs in the 96 skin swabs (manuscript: 18,729)
relab <- sweep(as.matrix(asv), 2, colSums(asv), "/") * 100
RANKS <- c(p = "phylum", c = "class", o = "order", f = "family", g = "genus", s = "species")
lin <- tax$Taxon[match(rownames(relab), tax$`Feature ID`)]
parts <- lapply(strsplit(lin, ";\\s*"), function(x) setNames(sub("^[a-z]__", "", x), substr(x, 1, 1)))
taxa_long <- list(); index <- list()
for (r in names(RANKS)) {
  k <- which(names(RANKS) == r)
  path <- vapply(parts, function(x) { v <- x[names(RANKS)[1:k]]; if (is.na(v[k]) || v[k] == "") NA_character_ else
    paste(ifelse(is.na(v), "?", v), collapse = "; ") }, "")
  ok <- !is.na(path); if (!any(ok)) next
  agg <- rowsum(relab[ok, , drop = FALSE], path[ok])
  nm <- gsub("_", " ", sub(".*; ", "", rownames(agg)))
  parent <- gsub("_", " ", vapply(strsplit(rownames(agg), "; "), function(x) {
    up <- rev(head(x, -1)); up <- up[!grepl("^(uncultured|unknown|unidentified|\\?)", up, ignore.case = TRUE) & up != tail(x, 1)]
    if (length(up)) up[1] else "" }, ""))
  dup <- nm %in% nm[duplicated(nm)]
  label <- ifelse(r == "f" & nm == "uncultured", paste0(parent, " (uncultured family)"),   # as fam_label()
                  ifelse(dup, paste0(nm, " (", parent, ")"), nm))
  id <- paste0(RANKS[[r]], ":", rownames(agg))
  pos <- which(agg > 0, arr.ind = TRUE)
  taxa_long[[r]] <- tibble(id = id[pos[, 1]], sample_id = colnames(agg)[pos[, 2]], pct = agg[pos])
  index[[r]] <- tibble(id, rank = RANKS[[r]], name = label, lineage = gsub("_", " ", rownames(agg)),
                       n_asv = as.vector(table(path[ok])[rownames(agg)]),
                       n_swabs = rowSums(agg > 0), mean_pct = rowMeans(agg), max_pct = apply(agg, 1, max))
}
taxa_long <- bind_rows(taxa_long); index <- bind_rows(index)
index$n_mares <- vapply(split(samples$mare[match(taxa_long$sample_id, samples$sample_id)], taxa_long$id)[index$id],
                        function(x) length(unique(x)), 1L)
write_parquet(taxa_long, file.path(OUT, "taxa.parquet"))
write_parquet(index, file.path(OUT, "taxa_index.parquet"))

# ---- write
write_parquet(samples, file.path(OUT, "samples.parquet"))
write_parquet(family, file.path(OUT, "family.parquet"))
write_parquet(phylum, file.path(OUT, "phylum.parquet"))
write_parquet(pathway, file.path(OUT, "pathway.parquet"))
write_parquet(rd("family_wilcoxon_GCtS_vs_EtS.csv"), file.path(OUT, "family_tests.parquet"))
write_parquet(rd("genus_tests_GCtS_vs_EtS.csv"), file.path(OUT, "genus_tests.parquet"))
write_parquet(pw_tests, file.path(OUT, "pathway_tests.parquet"))
write_parquet(rd("picrust2_pathway_main_table.csv"), file.path(OUT, "pathway_main.parquet"))
for (f in c("diversity_beta_permanova", "diversity_alpha_tests", "rf_stability_summary", "rf_baseline_single_variable",
            "rf_stability_roc", "rf_importance_mda", "noise_stability_summary", "hopping_stability_summary",
            "age_associations", "rf_site_age_summary", "kraken2_family_GCtS_vs_EtS",
            "diversity_sensitivity_no_dorsum", "site_level_summary"))
  if (file.exists(file.path(TAB, paste0(f, ".csv")))) write_parquet(rd(paste0(f, ".csv")), file.path(OUT, paste0(f, ".parquet")))
writeLines(as.character(expl), file.path(OUT, "pcoa_explained.txt"))
cat("written:", length(list.files(OUT)), "files;", nrow(samples), "samples,", n_distinct(family$family), "families,",
    n_distinct(pathway$pathway), "pathways\n")
