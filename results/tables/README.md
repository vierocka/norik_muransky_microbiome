# results/tables: data dictionary

Every number reported comes from one of these files. For each file: the script that writes it (`scripts/`),
where it is used in the manuscript (numbering of the current draft, which differs from the repository file names
`Table1_mares`, `Table2_sites`, `FigS1`–`FigS6`; see the main README) and its columns. Column meanings are given
for the supplementary tables; the other column names follow the same conventions.

## Conventions (all tables)

| Term | Meaning |
|---|---|
| `GCtS` | ground-contact sites: muzzle, left front pastern, ventral abdomen, udder (48 swabs) |
| `EtS` | elevated sites: forehead, neck, pectoral area, dorsum (48 swabs) |
| `p / p_adj` | P value / P value adjusted for multiple testing (Benjamini–Hochberg) |
| `*_pct` | relative abundance (%) |
| `family_richness46*` | number of the 63 abundant families present in a swab (historical column name; the filter now gives 63 families) |
| `mare` / `horse` | `mare` (and `Horse` in `Table1_mares.csv`): manuscript label H1–H12; `horse`: sampling number 2–13 (H = number − 1; 1 = air swab); `sample_id` = number-site. The mare is the biological replicate |
| `topology` / `site` | body site (8 skin sites; `Environment` = air swab) |
| direction columns | `GCtS_higher` / `EtS_higher`; sign conventions are stated in the column name (`*_GCtS_over_EtS`, `*_EtS_over_GCtS`) |

## Files

| File | Script | Manuscript | Columns |
|---|---|---|---|
| `age_associations.csv` | 04f | Table S8 | `analysis`, `estimate`, `ci_lo`, `ci_hi`, `p` |
| `age_family_correlations.csv` | 04f | Table S8 | `swabs`, `family`, `rho`, `p`, `p_adj` |
| `age_group_classification.csv` | 04e | Table S7 | `split`, `older_mares`, `younger_mares`, `majority_class_correct`, `rf_correct_mares`, `rf_permutation_p`, `single_family_correct_mares`, `single_family_permutation_p`, `null_rf_median`, `null_single_median` |
| `age_models.csv` | 04 | Table S8 | `term`, `Estimate`, `Std. Error`, `z value`, `Pr(>\|z\|)`, `model`, `df`, `t value`, `Pr(>\|t\|)` |
| `age_spearman_by_site.csv` | 04 | Table S8 | `topology`, `rho_family`, `p_family`, `rho_shannon`, `p_shannon`, `p_family_BH`, `p_shannon_BH` |
| `aldex_seed_stability.csv` | 03c | Table S3 | `seed`, `concordant_wilcoxon`, `concordant_ttest`, `concordant_per_swab`, `stable_all`, `stable_families` |
| `class_clostridia_GCtS_vs_EtS.csv` | 03 | repository only | `class`, `paired_p`, `mares_GCtS_higher`, `median_GCtS_pct`, `median_EtS_pct`, `mean_GCtS_pct`, `mean_EtS_pct`, `W`, `p`, `n_families_concordant_GCtS` (number of all GCtS-higher families of the concordant set, not only Clostridia) |
| `classifier_site_and_mare_out.csv` | 03c | Table S3 | `topology`, `correct`, `n` |
| `consistency_per_mare.csv` | 04 | repository only | `n_mares`, `shannon_GCtS_higher`, `deinococcaceae_EtS_higher` |
| `contaminant_screen_genera.csv` | 01 | Table S2 | `family_genus`, `mean_pct_skin`, `pct_environmental_swab`, `spearman_rho_vs_log10_library_size`, `p`, `p_adj`, `removed` |
| `dada2_merge_summary.csv` | 05 | repository only | `median_pct_input_passed_filter`, `median_pct_input_merged`, `iqr_lo`, `iqr_hi`, `median_pct_merged_of_denoised`, `median_pct_nonchimeric_of_input`, `asv_length_median`, `asv_length_min`, `asv_length_max`, `max_mergeable_length` |
| `dada2_stability_families.csv` | 05c | repository only | `family`, `mean_pct_merged`, `mean_pct_forward`, `ratio_forward_over_merged`, `median_diff_pctpts_merged`, `median_diff_pctpts_forward`, `mares_GCtS_higher_merged`, `mares_GCtS_higher_forward`, `p_adj_merged`, `p_adj_forward`, `primary_merged`, `primary_forward`, `same_direction` |
| `dada2_stability_sites.csv` | 05c | repository only | `topology`, `group2`, `median_pct_pairs_not_merged_overlap` |
| `dada2_stability_summary.csv` | 05c | repository only | `metric`, `value` |
| `dada2_truncation_families.csv` | 05d | repository only | first column (no header) = family, `mean_pct_220_210`, `mean_pct_225_220`, `median_ASV_length_225_220`, `difference_pct_points` |
| `dada2_truncation_lengths.csv` | 05d | Fig. S5 | `length_bin_start_nt`, `220_210`, `225_220` |
| `dada2_truncation_summary.csv` | 05d | Fig. S5 | `run`, `max_merged_length_nt`, `median_pct_passed_filter`, `median_pct_input_merged`, `iqr_pct_input_merged`, `median_pct_merged_of_denoised`, `median_nonchimeric_reads_skin`, `n_asv`, `asv_len_min`, `asv_len_median`, `asv_len_max`, `n_asv_gt_418` |
| `descriptive_family_overall.csv` | 04 | repository only | `family`, `mean_pct_all`, `mean_pct_GCtS`, `mean_pct_EtS`, `prevalence` |
| `descriptive_phylum_by_site.csv` | 04 | Table 1 (phylum columns) | `phylum`, `Dorsum`, `Environment`, `Forehead`, `Left front pastern`, `Muzzle`, `Neck`, `Pectoral area`, `Udder`, `Ventral abdomen`, `overall` |
| `descriptive_reads_per_sample.csv` | 04 | repository only | `sample_id`, `horse`, `topology`, `group2`, `raw`, `trimmed`, `dada2_nonchimeric`, `final`, `n_asv` |
| `diversity_alpha_by_site.csv` | 04 | Table 1 (diversity columns) | `topology`, `observed_asv_rarefied_mean`, `observed_asv_rarefied_sd`, `shannon_mean`, `shannon_sd`, `family_richness46_mean`, `family_richness46_sd` |
| `diversity_alpha_per_sample.csv` | 04 | repository only | `sample_id`, `observed_asv_rarefied`, `shannon`, `topology`, `sex`, `age`, `horse`, `group2`, `family_richness46` |
| `diversity_alpha_tests.csv` | 04 | repository only | `metric`, `n`, `mean_GCtS`, `mean_EtS`, `sd_GCtS`, `sd_EtS`, `lmm_estimate_EtS`, `lmm_p`, `friedman_site_chi2`, `friedman_site_p`, `friedman_n_mares`, `lmm_site_chi2`, `lmm_site_df`, `lmm_site_p`, `rarefaction_depth` |
| `diversity_beta_permanova.csv` | 04 | repository only | `model`, `R2`, `F`, `p`, `note` |
| `diversity_rarefied_sensitivity.csv` | 04h | repository only | `version`, `n_swabs`, `analysis`, `estimate`, `p` |
| `diversity_sensitivity_library_size.csv` | 04 | repository only | `analysis`, `estimate`, `p` |
| `diversity_sensitivity_no_dorsum.csv` | 04 | repository only | `analysis`, `estimate`, `p` |
| `family_wilcoxon_GCtS_vs_EtS.csv` | 03 (columns added by 03c) | Table S3 | `family`, `class`, `median_GCtS_pct`, `median_EtS_pct`, `mean_GCtS_pct`, `mean_EtS_pct`, `log2FC_GCtS_over_EtS`, `swab_wilcoxon_W`, `swab_wilcoxon_p`, `swab_wilcoxon_p_adj`, `higher_at`, `aldex_wi_p_adj`, `aldex_t_p_adj`, `aldex_effect`, `paired_diff_median_pctpts`, `paired_diff_IQR_lo`, `paired_diff_IQR_hi`, `paired_HL_pctpts`, `paired_HL_CI_lo`, `paired_HL_CI_hi`, `mares_GCtS_higher`, `paired_p`, `paired_p_adj`, `deseq2_log2FC_apeglm_GCtS_over_EtS`, `deseq2_p`, `deseq2_n_cooks_outliers`, `deseq2_p_adj`, `primary_sig`, `aldex_agrees`, `deseq2_agrees`, `consensus_sig`, `loo_mare_runs_sig_of12`, `loo_site_runs_sig_of8`, `loo_site_lost_when_removed`, `closure_noDein_p_adj`, `closure_noEtS4_p_adj`, `closure_noDein_same`, `closure_noEtS4_same`, `site_level_p`, `aldex_swab_p_adj`, `aldex_t_agrees`, `aldex_swab_agrees`, `stable_all_variants` |
| `genus_tests_GCtS_vs_EtS.csv` | 03 | Table S5 | `genus`, `family`, `median_GCtS_pct`, `median_EtS_pct`, `mean_GCtS_pct`, `mean_EtS_pct`, `log2FC_GCtS_over_EtS`, `swab_wilcoxon_W`, `swab_wilcoxon_p`, `swab_wilcoxon_p_adj`, `higher_at`, `aldex_wi_p_adj`, `aldex_t_p_adj`, `aldex_effect`, `paired_diff_median_pctpts`, `paired_diff_IQR_lo`, `paired_diff_IQR_hi`, `paired_HL_pctpts`, `paired_HL_CI_lo`, `paired_HL_CI_hi`, `mares_GCtS_higher`, `paired_p`, `paired_p_adj`, `deseq2_log2FC_apeglm_GCtS_over_EtS`, `deseq2_p`, `deseq2_n_cooks_outliers`, `deseq2_p_adj`, `primary_sig`, `aldex_agrees`, `deseq2_agrees`, `consensus_sig` |
| `hopping_stability_families.csv` | 03b | Table S4 | `family`, `pct_differ_noise_0.2`, `pct_differ_noise_0.5`, `pct_differ_noise_1`, `pct_differ_noise_2`, `pct_differ_noise_6`, `original_higher_at`, `original_differs` |
| `hopping_stability_summary.csv` | 03b | Table S4 | `level_pct`, `replicates`, `families_differing_median`, `families_differing_range`, `original_kept_median`, `original_kept_min`, `new_families_max`, `permanova_site_R2_median`, `permanova_site_p_max`, `permanova_group_R2_median`, `permanova_group_p_max`, `shannon_lmm_p_max`, `clostridia_paired_p_max`, `original_families_differing` |
| `kraken2_family_detection.csv` | 05 | Table S6 | `setting`, `family`, `samples_detected`, `mean_pct` |
| `kraken2_family_GCtS_vs_EtS.csv` | 05 | Table S6 | `family`, `median_GCtS_pct`, `median_EtS_pct`, `mean_GCtS_pct`, `mean_EtS_pct`, `samples_detected`, `p`, `p_adj`, `higher_at` |
| `noise_stability_families.csv` | 03b | Table S4 | `family`, `pct_differ_noise_1`, `pct_differ_noise_2`, `pct_differ_noise_5`, `pct_differ_noise_10`, `original_higher_at`, `original_differs` |
| `noise_stability_summary.csv` | 03b | Table S4, Fig. S1 | `level_pct`, `replicates`, `families_differing_median`, `families_differing_range`, `original_kept_median`, `original_kept_min`, `new_families_max`, `permanova_site_R2_median`, `permanova_site_p_max`, `permanova_group_R2_median`, `permanova_group_p_max`, `shannon_lmm_p_max`, `clostridia_paired_p_max`, `original_families_differing` |
| `per_sample_key_reads.csv` | 05 | Table S1 | `sample_id`, `mare`, `ncbi_sample_name`, `body_site`, `site_group`, `raw_read_pairs`, `trimmed_read_pairs`, `reads_after_dada2`, `reads_final`, `asvs`, `biosample_accession`, `sra_run_accession` |
| `picrust2_family_pathway_test.csv` | 07 | repository only | `family`, `feature`, `mean_GCtS`, `mean_EtS`, `W`, `p`, `log2FC`, `p_adj`, `sig`, `direction`, `description` |
| `picrust2_family_vs_asv_check.csv` | 06d | Table S9 | `check`, `value` |
| `picrust2_pathway_GCtS_vs_EtS.csv` | 07 | Table S9 | `pathway`, `description`, `mean_GCtS_pct`, `mean_EtS_pct`, `log2FC_EtS_over_GCtS`, `swab_wilcoxon_p_adj`, `paired_diff_median_pctpts_EtS_minus_GCtS`, `mares_EtS_higher`, `paired_p_adj`, `aldex_wi_p_adj`, `aldex_effect`, `deseq2_log2FC_apeglm_EtS_over_GCtS`, `deseq2_p_adj`, `primary_sig`, `aldex_agrees`, `deseq2_agrees`, `consensus_sig`, `main_table`, `direction` |
| `picrust2_pathway_main_table.csv` | 07 | Table 2 | `pathway`, `description`, `higher_at`, `mean_GCtS_pct`, `mean_EtS_pct`, `log2FC_EtS_over_GCtS`, `paired_p_adj`, `mares_EtS_higher`, `aldex_wi_p_adj`, `aldex_effect`, `deseq2_p_adj`, `main_contributor`, `main_contributor_share_pct` |
| `picrust2_top_pathways_per_family.csv` | 07 | repository only | `family`, `feature`, `mean_GCtS`, `mean_EtS`, `total_mean`, `description` |
| `primer_mismatch_check.csv` | 05b | Methods (primer check) | `taxon`, `accession`, `strain`, `341F_mismatches`, `341F_pos_from_3prime`, `805R_mismatches`, `805R_pos_from_3prime`, `insert_nt` |
| `removed_reads_by_site.csv` | 01b | Table S2 | `topology`, `n`, `organelle_pct_mean`, `organelle_pct_max`, `contaminant_pct_mean`, `contaminant_pct_max` |
| `removed_reads_impact.csv` | 01b | Table S2 | `variant`, `asvs`, `abundant_families`, `families_differing`, `GCtS_higher`, `EtS_higher`, `clostridia_median_GCtS_pct`, `clostridia_median_EtS_pct`, `clostridia_paired_p`, `permanova_site_R2`, `permanova_site_p`, `permanova_group_R2`, `permanova_group_p`, `shannon_GCtS_mean`, `shannon_EtS_mean`, `shannon_lmm_estimate_GCtS`, `shannon_lmm_p`, `families_gained_vs_A`, `families_lost_vs_A` |
| `removed_reads_pathway_impact.csv` | 07b | Table S2 | `variant`, `pathways_tested`, `pathways_differing`, `EtS_higher`, `GCtS_higher`, `shared_with_A`, `lost_vs_A`, `gained_vs_A`, `table2_pathways_still_differing`, `table2_pathways` |
| `removed_reads_pathway_share_by_site.csv` | 07b | Table S2 | `topology`, `added_by_contaminant_pct_mean`, `added_by_contaminant_pct_max`, `added_by_organelles_pct_mean`, `added_by_organelles_pct_max` |
| `rf_baseline_best_family_by_site.csv` | 04c | Table S7 | `topology`, `site_group`, `best_family`, `median_pct`, `min_pct`, `max_pct` |
| `rf_baseline_single_variable.csv` | 04c | Table S7 | `feature`, `loho_accuracy`, `auc`, `loho_accuracy_without_dorsum`, `auc_without_dorsum` |
| `rf_importance_mda.csv` | 04 | repository only | `family`, `MDA` |
| `rf_loho_misclassified.csv` | 04 | repository only | `sample_id`, `topology`, `group2`, `prob_EtS` |
| `rf_loho_predictions.csv` | 04 | repository only | `sample_id`, `horse`, `topology`, `group2`, `prob_EtS_loho`, `predicted` |
| `rf_oob_vs_loho.csv` | 04 | repository only | `metric`, `value` |
| `rf_partial_dependence_top4.csv` | 04 | repository only | `family`, `rel_abund`, `partial_logit_EtS` |
| `rf_site_age_summary.csv` | 04d | Table S7 | `analysis`, `estimate`, `comparison` |
| `rf_site_confusion.csv` | 04d | Table S7 | `true_site`, `Dorsum`, `Forehead`, `Left front pastern`, `Muzzle`, `Neck`, `Pectoral area`, `Udder`, `Ventral abdomen` |
| `rf_stability_leave_one_site_out.csv` | 04b | Table S7 | `held_out_site`, `true_group`, `n`, `correctly_assigned`, `mean_prob_EtS` |
| `rf_stability_roc.csv` | 04b | Table S7, Fig. S2 | `threshold`, `sensitivity`, `specificity` |
| `rf_stability_runs.csv` | 04b | Table S7 | `check`, `rep`, `accuracy`, `auc` |
| `rf_stability_summary.csv` | 04b | Table S7 | `check`, `estimate`, `ci_or_range` |
| `shared_sites_composition.csv` | 04g | repository only | `level`, `taxon`, `Five shared sites`, `Muzzle`, `Left front pastern`, `Ventral abdomen`, `Neck`, `Dorsum` |
| `shared_sites_variation.csv` | 04g | Table S3 | `comparison`, `R2`, `p`, `p_adj_BH`, `level` |
| `site_level_summary.csv` | 03c | Table S3 | `analysis`, `estimate`, `p`, `note` |
| `site_means_selected.csv` | 03c | Table S3 | `taxon`, `Dorsum`, `Forehead`, `Left front pastern`, `Muzzle`, `Neck`, `Pectoral area`, `Udder`, `Ventral abdomen` |
| `software_versions.csv` | 00 | Methods (software versions) | `step`, `software`, `version`, `source` |
| `species_label_share.csv` | 05b | repository only | `reads_total`, `reads_named_species`, `pct_named_species` |
| `species_pair_differences.csv` | 05b | repository only | `genus`, `taxon_1`, `taxon_2`, `diff_full_length`, `aligned_full_length`, `diff_V3V4_insert` |
| `Table1_mares.csv` | 04 | Table 3 | `Horse`, `Code`, `Birth year`, `Age (years)`, `Coat`, `Samples (n)`, `Reads per sample, median (range)`, `ASVs per sample, median` |
| `Table2_sites.csv` | 04 | Table 1 (reads, ASVs per body site) | `Site group`, `Body site`, `Samples (n)`, `Raw read pairs, median`, `Final reads, median (range)`, `ASVs, median (IQR)` |
| `uncultured_family_lineages.csv` | 02 | Table S11 | `lineage`, `label`, `swabs_over_0.5pct`, `swabs_present`, `mean_pct`, `max_pct`, `analysed_separately` |
| `organelle_filter_summary.txt` | 01 | Methods/Results (counts) | plain-text summary |
| `picrust2_summary.txt` | 07 | Methods/Results (counts) | plain-text summary |

## Column meanings of the supplementary tables

### Table S2 (`contaminant_screen_genera.csv`, `removed_reads_by_site.csv`, `removed_reads_impact.csv`, `removed_reads_pathway_impact.csv`, `removed_reads_pathway_share_by_site.csv`)

| Column | Meaning |
|---|---|
| `family_genus` | SILVA family / genus |
| `mean_pct_skin / pct_environmental_swab` | mean share in the 96 skin swabs / share in the environmental swab (%) |
| `spearman_rho_vs_log10_library_size` | Spearman correlation between relative abundance and log10 read number; strongly negative values are expected for reagent contaminants |
| `removed` | TRUE = removed from all analyses as a putative contaminant |

### Table S3 (`family_wilcoxon_GCtS_vs_EtS.csv`, `site_level_summary.csv`, `site_means_selected.csv`, `classifier_site_and_mare_out.csv`, `shared_sites_variation.csv`, `aldex_seed_stability.csv`)

| Column | Meaning |
|---|---|
| `median_*_pct, mean_*_pct` | median / mean share of the family in the swabs of the site group (%) |
| `log2FC_GCtS_over_EtS` | log2 of the ratio of mean shares (GCtS / EtS); 1 = two-fold higher at GCtS |
| `paired_p / paired_p_adj` | mare-level paired test: exact Wilcoxon signed-rank test on the mean share of the four GCtS and four EtS swabs of each mare (12 mares) |
| `paired_diff_median_pctpts, paired_diff_IQR_lo/hi` | median and interquartile range over the 12 mares of the difference GCtS − EtS (percentage points) |
| `mares_GCtS_higher` | number of mares (of 12) with a higher mean share at GCtS |
| `aldex_wi_p_adj / aldex_effect` | ALDEx2 on counts summed per mare and site group (12 pairs; exact two-sided Wilcoxon signed-rank test on each Monte Carlo instance, expected Benjamini-Hochberg-adjusted P) / effect size (> 0 = higher at GCtS) |
| `aldex_t_p_adj` | sensitivity analysis: paired t-test of ALDEx2 on the same 12 pairs, expected Benjamini-Hochberg-adjusted P |
| `swab_wilcoxon_W / _p / _p_adj` | swab-level Wilcoxon rank-sum test (48 vs 48 swabs; ignores the pairing by mare; reported for completeness) |
| `deseq2_log2FC_apeglm_GCtS_over_EtS / deseq2_p_adj` | DESeq2 (~ mare + site group, Wald test): apeglm-shrunk log2 fold change and adjusted P |
| `deseq2_n_cooks_outliers` | number of swabs with Cook's distance above DESeq2's default threshold (influential observations) |
| `paired_HL_pctpts, paired_HL_CI_lo/hi` | Hodges-Lehmann estimate and exact 95% CI of the paired difference GCtS - EtS (percentage points) |
| `primary_sig` | TRUE = mare-level paired test adjusted P < 0.05 (primary test) |
| `aldex_agrees / deseq2_agrees` | TRUE = paired ALDEx2 / DESeq2 adjusted P < 0.05 with the same direction as the paired test |
| `consensus_sig` | TRUE = concordant set: primary test, ALDEx2 and DESeq2 all adjusted P < 0.05, same direction |
| `site_level_p` | Exact test with the body site as the unit (all 70 allocations of the eight sites into 4 + 4), unadjusted |
| `aldex_swab_p_adj` | ALDEx2 CLR per swab, averaged per mare and site group, exact paired test, BH adjusted, mean over Monte Carlo instances |
| `aldex_t_agrees / aldex_swab_agrees` | TRUE = the paired t-test / per-swab ALDEx2 variant has adjusted P < 0.05 in the same direction as the primary test |
| `stable_all_variants` | TRUE = in the concordant set and significant with all three ALDEx2 variants, same direction |
| `closure_noDein_same / closure_noEtS4_same` | TRUE = still differs (paired test, adjusted P < 0.05, same direction) after removing the reads of Deinococcaceae / of all EtS-higher families of the concordant set and recalculating the shares of the remaining families |
| `loo_mare_runs_sig_of12 / loo_site_runs_sig_of8` | paired test repeated leaving out each mare / each body site: number of runs with adjusted P < 0.05 and the same direction |

### Table S4 (`noise_stability_summary.csv`, `noise_stability_families.csv`, `hopping_stability_summary.csv`, `hopping_stability_families.csv`)

| Column | Meaning |
|---|---|
| `pct_differ_noise_*` | percentage of the 20 simulated tables in which the family met the concordant-set rule (paired test, ALDEx2, DESeq2) in the original direction |

### Table S5 (`genus_tests_GCtS_vs_EtS.csv`)

| Column | Meaning |
|---|---|
| `genus` | SILVA genus; unnamed genera (uncultured, numbered groups) shown as 'Family: label', ASVs without genus as 'Family (genus unassigned)' |
| `median_*_pct, log2FC_GCtS_over_EtS` | as in Additional file 1: Table S3, for genera |
| `all test columns` | as in Additional file 1: Table S3, for genera |

### Table S6 (`kraken2_family_GCtS_vs_EtS.csv`, `kraken2_family_detection.csv`)

| Column | Meaning |
|---|---|
| `setting` | Kraken2 setting: conf0.1_mhg2 (permissive) or conf0.33_mhg5 (stringent) |
| `pct / samples_detected` | share of all reads of a swab assigned to the family (%) / swabs with the family |

### Table S9 (`picrust2_pathway_GCtS_vs_EtS.csv`, `picrust2_family_vs_asv_check.csv`)

| Column | Meaning |
|---|---|
| `mean_*_pct` | mean share of the pathway in the summed abundance of all predicted pathways (%) |
| `log2FC_EtS_over_GCtS` | log2 of the ratio of mean shares (EtS / GCtS); 1 = two-fold higher at EtS |
| `paired_p_adj / aldex_wi_p_adj / swab_wilcoxon_p_adj / deseq2_p_adj` | adjusted P values of the mare-level paired test / ALDEx2 / swab-level Wilcoxon test / DESeq2 |
| `aldex_effect` | paired ALDEx2 effect size (> 0 = higher at EtS) |
| `primary_sig / aldex_agrees / deseq2_agrees / consensus_sig` | as in Additional file 1: Table S3 (paired ALDEx2 at mare level); consensus_sig = concordant set |
| `main_table` | TRUE = pathway listed in Table 2 of the article |

### Table S11 (`uncultured_family_lineages.csv`)

| Column | Meaning |
|---|---|
| `lineage` | SILVA taxonomy down to order with the family placeholder 'uncultured' |
| `label` | label used in the analysis: lowest named higher rank + '(uncultured family)' |
| `swabs_over_0.5pct / swabs_present` | number of the 96 skin swabs with a share > 0.5% / with any read |
| `mean_pct / max_pct` | mean / maximum share over the 96 skin swabs (%) |
| `analysed_separately` | TRUE = passed the abundance filter and analysed as a family; FALSE = in 'Other' |
