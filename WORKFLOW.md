# NORMA analysis workflow (Snakefile)

What the `Snakefile` runs: for each step its input, the methods and tests, why they were used (with references) and
its output. How to run it: [README.md](README.md#reproduce). Settings: `config.yaml`. Method details and decision
rules: [METHODS.md](METHODS.md).

## Scope

```
raw reads (NCBI SRA, BioProject PRJNA1564450)
   │  scripts/upstream/ U1–U10 on an HPC cluster: QIIME 2, DADA2, SILVA classifier, Kraken2, FastQC   ← NOT in the workflow
   ▼
table.qza, rep-seqs.qza, taxonomy.qza, denoising-stats.qza, data/                                  ← workflow INPUT
   │  Snakefile: scripts 01–08, 00
   ▼
results/tables/ (every number reported), results/figures/ (Fig1–4, FigS1–S6; manuscript numbering in README), shiny_app/data/   ← workflow OUTPUT
```

**Inputs kept in the repository:** the four QIIME 2 artefacts (ASV table, ASV sequences, SILVA 138 taxonomy, DADA2
statistics), `data/taxonomy_export/taxonomy.tsv`, `data/metadata.csv` (sample key), `data/mare_records.csv`,
`data/read_counts_raw_trimmed.csv`, the Kraken2 and FastQC summaries (`data/kraken2_*.csv`, `data/fastqc_summary_long.csv`)
and the RefSeq 16S type-strain sequences (`data/refseq_16S.fasta`).
**Software:** R (packages and versions in `results/tables/software_versions.csv`), Python 3 with pandas, numpy and matplotlib (05b, 05d, 06c) and MAFFT (05b); scipy and biom-format from the PICRUSt2 environment (01),
PICRUSt2 2.6.3 (`envs/picrust2.yaml`), Snakemake ≥ 8.
**Logs:** each job writes its output and messages to `logs/<rule>.log` (not published).

**Shared conventions.** The mare is the unit of replication (12 mares, 8 body sites each; GCtS = ground-contact sites:
muzzle, left front pastern, ventral abdomen, udder; EtS = elevated sites: forehead, neck, pectoral area, dorsum).
Benjamini–Hochberg correction [BH1995] within each set of tests. Fixed random seeds. Family labels: SILVA names; SILVA's
placeholder `uncultured` at family rank (a family-level clade without a name, used for many unrelated lineages) is
labelled with the lowest named higher rank, e.g. "Gaiellales (uncultured family)", so that unrelated lineages are never
pooled (`fam_label()` in `scripts/da_helpers.R`, `scripts/taxlabels.py`).

## Steps

| Rule (script) | Input | Methods and tests | Why (references) | Output |
|---|---|---|---|---|
| `r01_filter_organelles` (01) | `table.qza`, `rep-seqs.qza`, taxonomy | removal of mitochondria, chloroplasts and the reagent contaminant *Burkholderia–Caballeronia–Paraburkholderia*; contaminant screen: Spearman correlation of each genus with log10 library size and its share in the air swab | organelles are not community members; reagent contaminants are relatively more abundant in low-DNA samples [Salter2014; Eisenhofer2019]; screen inspired by the frequency method of decontam [Davis2018], with library size as a proxy for DNA concentration and no extraction blanks, so it is inferential | `data/asv_table_no_mito_chloro.tsv`, `data/family_table.tsv`, `picrust2_input/`, `contaminant_screen_genera.csv` |
| `r01b_removed_reads_impact` (01b) | ASV table, removed ASVs | main family tests repeated with the contaminant kept and with nothing removed | shows that conclusions do not depend on the filter | `removed_reads_impact.csv`, `removed_reads_by_site.csv` |
| `r02_family_table` (02) | family table | relative abundance; abundant families: > 0.5 % in > 4 of 96 swabs | stable units for testing; rare features are noisy | `data/family_relabund_abundant.csv`, `uncultured_family_lineages.csv` (all lineages with an unnamed family and their filter values) |
| `r03_family_tests` (03) | abundant families, ASV table | **primary:** mare-level paired exact Wilcoxon signed-rank test (mean of 4 GCtS and 4 EtS swabs per mare) with Hodges–Lehmann estimate [Wilcoxon1945; Hodges1963]; **complementary:** paired ALDEx2 (CLR, 128 Monte Carlo instances) [Fernandes2014] and DESeq2 (~ mare + site group, apeglm) [Love2014; Zhu2019]; concordant set = all three agree; leave-one-mare-out, leave-one-site-out, closure check; genera and class Clostridia with the same tests | the horse, not the swab, is the replicate; differential-abundance methods disagree, so agreement of several methods is required [Nearing2022] | `family_wilcoxon_GCtS_vs_EtS.csv`, `genus_tests_GCtS_vs_EtS.csv`, `class_clostridia_GCtS_vs_EtS.csv` |
| `r04_descriptive_diversity_age` (04) | ASV table, families, metadata, read counts | composition; Shannon index; observed ASVs after repeated rarefaction; linear mixed models (1 \| mare) [Bates2015; Kuznetsova2017]; Friedman test blocked by mare [Friedman1937]; Bray–Curtis, PCoA, PERMANOVA with permutations within mare [Anderson2001]; dispersion [Anderson2006]; random forest with leave-one-horse-out [Breiman2001; Liaw2002], ROC/AUC [Robin2011; DeLong1988]; age models | description of the sites; variance partitioning with repeated measures per mare; site prediction tested on unseen horses | `descriptive_*`, `diversity_*`, `rf_*`, `age_*`, `Table1_mares.csv`, `Table2_sites.csv` |
| `r03_family_tests` (03c, same job after 03) | family tests, diversity | exact test with the body site as the unit (70 allocations of 8 sites); all 35 splits of the sites; dispersion by site; Shannon vs library size within sites; ALDEx2 variants (paired *t*, per-swab CLR); ALDEx2 across 5 seeds; classifiers with site and mare withheld | site group varies between sites, not within them, so the eight sites are the strictest unit; checks how much the conclusions depend on method variants | `site_level_summary.csv`, `site_means_selected.csv`, `classifier_site_and_mare_out.csv`, `aldex_seed_stability.csv`; adds columns to the family table |
| `r03b_noise_stability` (03b) | families, ASV table | 20 simulated tables per level: log-normal count noise (CV 1–10 %), index swapping (0.2–6 % of reads) | sensitivity of the results to technical noise; index swapping occurs on patterned flow cells [Costello2018] | `noise_stability_*.csv`, `hopping_stability_*.csv` |
| `r04b`–`r04g` (04b–04g) | families, metadata | random forest checks (cluster bootstrap over mares, seeds, noise, permutation, site left out); single-family threshold classifiers; 8-class site and age prediction; age groups; mare-level age correlations with bootstrap CI and detectable effect size; comparison with the five sites of a Shetland pony study | internal checks of the classifier (no independent cohort); age is constant within a mare, so the mare is the unit | `rf_stability_*`, `rf_baseline_*`, `rf_site_*`, `age_*`, `shared_sites_*` |
| `r04h_rarefied_diversity` (04h) | ASV table, taxonomy | Shannon and Bray–Curtis after rarefaction (mean of 100 subsamples at the smallest and 5th-smallest library) vs unrarefied; all Shannon and PERMANOVA tests repeated | rarefaction controls uneven sequencing depth for alpha and beta diversity [Schloss2024] | `diversity_rarefied_sensitivity.csv` |
| `r05_kraken2_dada2_checks` (05) | DADA2 statistics, Kraken2 and FastQC summaries | DADA2 merging statistics; direction of the family differences with a second classifier and database [Wood2019; Lu2020]; read key per swab | classification of short amplicons depends on classifier and database [AbellanSchneyder2021]; a check on the same reads, not independent replication | `dada2_merge_summary.csv`, `kraken2_family_*.csv`, `per_sample_key_reads.csv` |
| `r05b_primer_check` (05b) | ASV table, RefSeq 16S | in-silico match of primers 341F/805R [Klindworth2013] to type strains; species pairs that V3–V4 cannot separate (MAFFT [Katoh2013]) | which taxa may be under-amplified; resolution limits of V3–V4 [Johnson2019] | `primer_mismatch_check.csv`, `species_pair_differences.csv`, `species_label_share.csv` |
| `r05c`, `r05d` (05c, 05d; optional) | U10 diagnostics, first DADA2 run (outside the repository) | DADA2 error model and merging losses; truncation 220/210 vs 225/220 (`FigS3_dada2_truncation`, Fig. S5 in the manuscript) | documents the choice of DADA2 parameters [Callahan2016] | `dada2_stability_*`, `dada2_truncation_*`, `FigS3_dada2_truncation` |
| `r06_picrust2` (06) | `picrust2_input/` | PICRUSt2: EPA-ng placement, castor hidden-state prediction, NSTI ≤ 2, MetaCyc pathways [Douglas2020; Barbera2019; Louca2018; Caspi2020] | predicted function without metagenomes (exploratory) | `picrust2_output/` |
| `r06c_family_pathways` (06c) | stratified EC contributions | EC contributions summed per family, then pathways per family | which families drive each pathway; exact and much faster than per-ASV output | `picrust2_output/pathways_out_family/` |
| `r06b`, `r06d` (06b, 06d) | removed ASVs; contributions | PICRUSt2 for the removed ASVs; ASV-level check of the family shortcut on 8 swabs | impact of the filter on pathways; verifies 06c | `picrust2_removed/`, `picrust2_family_vs_asv_check.csv` |
| `r07_picrust2_analysis`, `r07b` (07, 07b) | pathways, family tests | pathways in ≥ 10 % of swabs tested as families (paired test, ALDEx2, DESeq2); family contributions; impact of removed ASVs | same decision rules as for families; exploratory | `picrust2_*.csv`, `removed_reads_pathway_*.csv`, `picrust2_*` figures |
| `r08_figures` (08) | result tables | `Fig1`–`Fig4`, `FigS1`, `FigS2`, `FigS4`–`FigS6` (PDF, PNG, 600 dpi TIFF; `FigS3` by 05d) | | `results/figures/` |
| `app_data` (`shiny_app/prepare_data.R`) | result tables, family table, taxonomy, family pathways | export to Parquet for the NORMA atlas (body map, comparisons, per-mare view, taxon search) | interactive access to every result | `shiny_app/data/` |
| `r00_software_versions` (00) | QIIME 2 provenance, environments | versions of all software and the DADA2 and classifier parameters | reproducibility | `software_versions.csv` |

## References

- **[AbellanSchneyder2021]** Abellan-Schneyder I, et al. Primer, pipelines, parameters: issues in 16S rRNA gene sequencing. mSphere 6 (2021) e01202-20.
- **[Anderson2001]** Anderson MJ. A new method for non-parametric multivariate analysis of variance. Austral Ecol. 26 (2001) 32–46.
- **[Anderson2006]** Anderson MJ. Distance-based tests for homogeneity of multivariate dispersions. Biometrics 62 (2006) 245–253.
- **[Barbera2019]** Barbera P, et al. EPA-ng: massively parallel evolutionary placement of genetic sequences. Syst. Biol. 68 (2019) 365–369.
- **[Bates2015]** Bates D, et al. Fitting linear mixed-effects models using lme4. J. Stat. Softw. 67 (2015) 1–48.
- **[BH1995]** Benjamini Y, Hochberg Y. Controlling the false discovery rate. J. R. Stat. Soc. B 57 (1995) 289–300.
- **[Breiman2001]** Breiman L. Random forests. Mach. Learn. 45 (2001) 5–32.
- **[Callahan2016]** Callahan BJ, et al. DADA2: high-resolution sample inference from Illumina amplicon data. Nat. Methods 13 (2016) 581–583.
- **[Caspi2020]** Caspi R, et al. The MetaCyc database of metabolic pathways and enzymes – a 2019 update. Nucleic Acids Res. 48 (2020) D445–D453.
- **[Costello2018]** Costello M, et al. Characterization and remediation of sample index swaps by non-redundant dual indexing on massively parallel sequencing platforms. BMC Genomics 19 (2018) 332.
- **[Davis2018]** Davis NM, et al. Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data. Microbiome 6 (2018) 226.
- **[DeLong1988]** DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves. Biometrics 44 (1988) 837–845.
- **[Douglas2020]** Douglas GM, et al. PICRUSt2 for prediction of metagenome functions. Nat. Biotechnol. 38 (2020) 685–688.
- **[Eisenhofer2019]** Eisenhofer R, et al. Contamination in low microbial biomass microbiome studies: issues and recommendations. Trends Microbiol. 27 (2019) 105–117.
- **[Fernandes2014]** Fernandes AD, et al. Unifying the analysis of high-throughput sequencing datasets. Microbiome 2 (2014) 15.
- **[Friedman1937]** Friedman M. The use of ranks to avoid the assumption of normality implicit in the analysis of variance. J. Am. Stat. Assoc. 32 (1937) 675–701.
- **[Hodges1963]** Hodges JL, Lehmann EL. Estimates of location based on rank tests. Ann. Math. Stat. 34 (1963) 598–611.
- **[Johnson2019]** Johnson JS, et al. Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. Nat. Commun. 10 (2019) 5029.
- **[Katoh2013]** Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7. Mol. Biol. Evol. 30 (2013) 772–780.
- **[Klindworth2013]** Klindworth A, et al. Evaluation of general 16S ribosomal RNA gene PCR primers. Nucleic Acids Res. 41 (2013) e1.
- **[Kuznetsova2017]** Kuznetsova A, Brockhoff PB, Christensen RHB. lmerTest package: tests in linear mixed effects models. J. Stat. Softw. 82 (2017) 1–26.
- **[Liaw2002]** Liaw A, Wiener M. Classification and regression by randomForest. R News 2 (2002) 18–22.
- **[Louca2018]** Louca S, Doebeli M. Efficient comparative phylogenetics on large trees. Bioinformatics 34 (2018) 1053–1055.
- **[Love2014]** Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 15 (2014) 550.
- **[Lu2020]** Lu J, Salzberg SL. Ultrafast and accurate 16S rRNA microbial community analysis using Kraken 2. Microbiome 8 (2020) 124.
- **[Nearing2022]** Nearing JT, et al. Microbiome differential abundance methods produce different results across 38 datasets. Nat. Commun. 13 (2022) 342.
- **[Robin2011]** Robin X, et al. pROC: an open-source package for R and S+ to analyze and compare ROC curves. BMC Bioinformatics 12 (2011) 77.
- **[Salter2014]** Salter SJ, et al. Reagent and laboratory contamination can critically impact sequence-based microbiome analyses. BMC Biol. 12 (2014) 87.
- **[Schloss2024]** Schloss PD. Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. mSphere 9 (2024) e00354-23.
- **[Wilcoxon1945]** Wilcoxon F. Individual comparisons by ranking methods. Biometrics Bull. 1 (1945) 80–83.
- **[Wood2019]** Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. Genome Biol. 20 (2019) 257.
- **[Zhu2019]** Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data. Bioinformatics 35 (2019) 2084–2092.
