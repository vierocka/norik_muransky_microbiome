# NORMA methods roadmap

Every method used in the analysis: **what** it is, **why** it was used and **where** it is implemented.
Script numbers refer to `scripts/` (upstream steps: `scripts/upstream/`). Run order: [README.md](README.md#reproduce).

Abbreviations: GCtS, ground-contact sites; EtS, elevated sites; ASV, amplicon sequence variant; BH,
Benjamini–Hochberg; LOHO, leave-one-horse-out cross-validation.

---

## 1. Sequence processing

| Method | Why | Script |
|---|---|---|
| FastQC | read quality and length of the provider-trimmed reads; basis for the truncation lengths | U4, U8 |
| QIIME 2 import | standard framework for amplicon data with full provenance | U1 |
| DADA2 (`denoise-paired`, truncation 225/220 nt) | exact sequence variants instead of OTUs; truncation keeps ≥ 12 nt overlap so V3–V4 amplicons up to 433 nt can merge | U9 (U2: first run, superseded) |
| Naïve Bayes classifier, SILVA 138 (confidence 0.7) | taxonomy trained on 16S rRNA gene reference sequences | U2, U9 |
| Organelle filter | mitochondria and chloroplast reads are not bacterial community members | 01 (U3) |
| Contaminant screen: Spearman correlation of each genus with log10 library size, share in the air swab | reagent contaminants make up a larger share of low-DNA samples; no extraction blanks were sequenced | 01 |
| Impact of filtering (contaminant kept / nothing removed) | shows that the conclusions do not depend on the removed reads | 01b, 06b, 07b |
| Family aggregation; abundant families (> 0.5 % in > 4 swabs) | stable units for testing; removes rare, noisy features | 02 |
| Genus aggregation (same filter) | finer resolution where SILVA names exist | 03 |

## 2. Diversity and composition

| Method | Why | Script |
|---|---|---|
| Relative abundance (phylum, family) | description of community composition | 04 |
| Shannon index (unrarefied ASV counts) | richness and evenness in one number; insensitive to rare ASVs | 04 |
| Observed ASVs after repeated rarefaction (5th-lowest depth, mean of 100 subsamples) | richness depends on sequencing depth; repeated draws avoid a single random subsample | 04 |
| Number of abundant families present | richness at the level used for testing | 04 |
| Linear mixed model (metric ~ site group + (1 \| mare)) | 8 swabs per mare are not independent; mare as random effect | 04 |
| Friedman test blocked by mare (complete mares) and mixed model `metric ~ body site + (1 \| mare)` (likelihood-ratio test) | difference between the 8 body sites with repeated measures per mare | 04 |
| Bray–Curtis dissimilarity, principal coordinates analysis (PCoA) | abundance-weighted between-sample differences; ordination for display | 04 |
| PERMANOVA (`adonis2`, 999 permutations restricted within mare) | variation explained by body site and site group with the mare as permutation block | 04 |
| PERMANOVA, marginal mare term (permutations within body site) | contribution of the individual animal after body site | 04 |
| Dispersion test (`betadisper`) | checks that PERMANOVA differences are not only differences in spread | 04 |
| Sensitivity analyses: without dorsum; library size as covariate; low-depth swabs excluded | the dorsum is extreme; sequencing depth could confound diversity | 04 |
| Consistency per mare | whether a site-group difference holds in every animal | 04 |
| Values at the 5 sites shared with a Shetland pony study (composition; PERMANOVA within mare for site pairs) | descriptive cross-study comparison; data not reprocessed together | 04g |

## 3. Differential abundance (GCtS vs EtS)

| Method | Why | Script |
|---|---|---|
| Mare-level paired test: mean of 4 GCtS and 4 EtS swabs per mare, exact Wilcoxon signed-rank test (12 mares), Hodges–Lehmann estimate with 95 % CI | primary test; the horse is the unit of replication; smallest attainable *P* = 1/2048 | 03 |
| Paired ALDEx2 (counts summed per mare × site group, 12 pairs; CLR, 128 Monte-Carlo instances, paired Wilcoxon) | complementary compositional method at the mare level | 03, 07 (`da_helpers.R`) |
| Concordant set: paired test, paired ALDEx2 and DESeq2 all adjusted *P* < 0.05, same direction | conservative screening criterion; agreement of methods is not an independent replication | 03, 07 |
| DESeq2 (~ mare + site group, poscounts, apeglm shrinkage) | complementary count-based method; the mare term makes it a within-mare comparison | 03, 07 |
| Swab-level Wilcoxon rank-sum test | descriptive comparison; ignores pairing, not used for decisions | 03, 07 |
| Benjamini–Hochberg correction | controls the false discovery rate over many families or pathways | all tests |
| Leave-one-mare-out and leave-one-site-out | checks that no single animal or site determines a result | 03 |
| Cook's distance (DESeq2) | detects influential swabs | 03 |
| Closure check (Deinococcaceae or all EtS-higher families removed, shares recalculated) | a dominant family lowers the share of all others; tests whether differences are artefacts of this | 03 |
| Class Clostridia, paired test | summarises the group behind most GCtS-higher families | 03 |
| Noise simulation (log-normal noise, CV 1–10 %, 20 tables per level) | stability of the results to random count errors | 03b |
| Index-swapping simulation (0.2–6 % of reads exchanged between swabs) | stability to cross-sample reads on patterned flow cells | 03b (`PERTURB=hopping`) |
| Primer match and species-pair differences (RefSeq 16S type strains, MAFFT; full length vs V3–V4 insert) | which taxa the 341F/805R primers may under-amplify; which species V3–V4 cannot separate | 05b |
| Kraken2 2.1.2 (standard database; confidence 0.1 / 2 hit groups and 0.33 / 5) | independent classification method and database for the differing families | U4–U8, 05 |

## 4. Classification (internal check within one herd only)

| Method | Why | Script |
|---|---|---|
| Random forest (1 000 trees, 63 families) | how consistently site group can be predicted from composition | 04 |
| Leave-one-horse-out cross-validation; out-of-bag accuracy | no horse in both training and test data | 04 |
| ROC curve, AUC (DeLong CI), Youden threshold | threshold-independent performance; optimal cut-off | 04, 04b |
| Cluster bootstrap over mares (2 000 resamples) | confidence intervals that respect the 8 swabs per mare | 04b |
| Mean decrease in accuracy, partial dependence | which families drive the prediction and how | 04 |
| Repeated seeds, noise injection, label permutation within mares, leave-one-site-out, dorsum excluded | stability and chance level of the classifier | 04b |
| Single-family threshold classifiers (same LOHO scheme) | tests whether a multivariable model is needed at all | 04c |
| Multiclass body-site prediction; age regression (permutation nulls) | can the exact site or the age be predicted | 04d |
| Age categories (≥ 15 y, > 10 y, median split) per mare | age-group prediction at the level of the animal | 04e |

## 5. Age

| Method | Why | Script |
|---|---|---|
| Spearman correlation per site (BH); Poisson GLMM and LMM with mare as random effect; PERMANOVA with ages permuted among mares | association of age with diversity and composition | 04 |
| Mare-level Spearman correlations with bootstrap CI (2 000 resamples); site group × age interaction; family–age correlations | age is constant within a mare, so the mare is the unit | 04f |
| Smallest detectable correlation (Fisher z, α = 0.05, power 0.80) | what 12 mares can and cannot detect | 04f |

## 6. Predicted function (exploratory)

| Method | Why | Script |
|---|---|---|
| PICRUSt2 2.6.3: EPA-ng placement, castor hidden-state prediction, NSTI ≤ 2, MetaCyc pathways | predicts gene content from 16S sequences; no metagenomes available | 06 |
| Prevalence filter (pathway in ≥ 10 % of swabs) | removes sporadic pathways | 07 |
| Primary paired test; concordant set (paired ALDEx2, DESeq2) | same decision rules as for families; exploratory | 07 |
| Main-table filter (concordant set, DESeq2 adjusted *P* < 0.001, \|log2FC\| ≥ 1, mean ≥ 0.01 %) | keeps large differences of abundant pathways | 07 |
| Family contributions to pathways (EC contributions summed per family) | which families drive each pathway; exact and much faster than per-ASV output | 06c |
| ASV-level check on 8 swabs | verifies that the family shortcut gives identical results | 06d |

## 7. Figures, versions and app

| Item | Script |
|---|---|
| Figures (`results/figures/Fig1–4`, `FigS1–S5`) | 08 |
| Software versions (`results/tables/software_versions.csv`) | 00 |
| Interactive atlas data (Parquet) and app | `shiny_app/prepare_data.R`, `shiny_app/app.R` |

Upstream scripts read their paths from environment variables (`READS_DIR`, `SCRATCH_DIR`, `RESULTS_DIR`,
`PROJECT_DIR`, `PICRUST2_ENV`).
