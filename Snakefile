# =============================================================================
# NORMA — downstream analysis workflow (scripts 01–08 and 00)
#
# Starts from the QIIME 2 / Kraken2 / FastQC results that are already in this repository (produced on the HPC with
# scripts/upstream/, not part of this workflow) and rebuilds every table in results/tables and every figure in
# results/figures.
#
#   snakemake -n                          # dry run: show what would be run
#   snakemake --cores 8                   # run everything that is out of date
#   snakemake --cores 8 --forcerun r01_filter_organelles   # rerun everything from the filter onwards
#   snakemake --cores 8 --config optional_checks=true   # also 05c/05d (need inputs kept outside the repository)
#
# Logs: logs/<rule>.log (stdout and stderr of each job; not published).
# Settings: config.yaml. Software: R (packages in results/tables/software_versions.csv); PICRUSt2 in a conda
# environment (envs/picrust2.yaml), created by script 06 if it does not exist yet.
# =============================================================================

configfile: "config.yaml"

import os

T = "results/tables/"
F = "results/figures/"
PO = "picrust2_output/"

# environment passed to the shell scripts (they activate the PICRUSt2 environment themselves)
ENV = (f'export PICRUST2_ENV="{os.path.expanduser(config["picrust2_env"])}"; '
       + (f'export CONDA_BASE="{os.path.expanduser(config["conda_base"])}"; ' if config.get("conda_base") else ""))

# Rule r03_family_tests runs 03 and then 03c, which adds columns to the family table written by 03.
# FAM_FINAL stands for "family table including the 03c columns".
FAM_FINAL = [T + "family_wilcoxon_GCtS_vs_EtS.csv", T + "site_level_summary.csv"]

# inputs produced on the HPC (scripts/upstream) or kept as cached downloads; never rebuilt here
QZA = ["table.qza", "rep-seqs.qza", "taxonomy.qza", "denoising-stats.qza"]
TAX = "data/taxonomy_export/taxonomy.tsv"
META = "data/metadata.csv"

# shorthands for the files produced by scripts 01 and 02
ASV = "data/asv_table_no_mito_chloro.tsv"
FAMTAB = "data/family_table.tsv"
FAMREL = "data/family_relabund_abundant.csv"
REMOVED = "picrust2_input/removed_asvs_counts.tsv"

FIGS_08 = ["Fig1_families_by_site", "Fig2_alpha_diversity", "Fig3_PCoA_BrayCurtis", "Fig4_significant_families_pathways",
           "FigS1_workflow", "FigS2_read_quality", "FigS4_kraken2_parameters", "FigS5_noise_index_swapping",
           "FigS6_random_forest"]

APP = expand("shiny_app/data/{f}.parquet", f=["samples", "family", "phylum", "pathway", "pathway_tests", "pathway_main",
             "family_tests", "genus_tests", "taxa", "taxa_index", "diversity_beta_permanova", "diversity_alpha_tests",
             "rf_stability_summary", "rf_baseline_single_variable", "rf_importance_mda", "rf_site_age_summary",
             "rf_stability_roc", "noise_stability_summary", "hopping_stability_summary", "kraken2_family_GCtS_vs_EtS",
             "age_associations", "diversity_sensitivity_no_dorsum", "site_level_summary"]) + \
      ["shiny_app/data/pcoa_explained.txt", "shiny_app/data/n_asv.txt"]

OPTIONAL = [T + "dada2_stability_summary.csv", T + "dada2_truncation_summary.csv"]


rule all:
    input:
        T + "removed_reads_impact.csv",
        T + "noise_stability_summary.csv", T + "hopping_stability_summary.csv",
        T + "aldex_seed_stability.csv",
        T + "rf_stability_summary.csv", T + "rf_baseline_single_variable.csv", T + "rf_site_age_summary.csv",
        T + "age_group_classification.csv", T + "age_associations.csv", T + "shared_sites_variation.csv",
        T + "diversity_rarefied_sensitivity.csv",
        T + "kraken2_family_GCtS_vs_EtS.csv", T + "primer_mismatch_check.csv",
        T + "picrust2_family_vs_asv_check.csv", T + "picrust2_pathway_main_table.csv",
        T + "removed_reads_pathway_impact.csv",
        expand(F + "{fig}.{ext}", fig=FIGS_08, ext=["pdf", "png", "tiff"]),
        T + "software_versions.csv",
        APP,
        OPTIONAL if config.get("optional_checks") else [],


# ---------------------------------------------------------------- 01–02: filtering and family table
rule r01_filter_organelles:
    input: QZA[:2], TAX, "scripts/taxlabels.py"
    output:
        ASV, FAMTAB,
        "picrust2_input/feature-table.biom", "picrust2_input/dna-sequences.fasta",
        REMOVED, "picrust2_input/removed_asvs.fasta",
        T + "contaminant_screen_genera.csv", T + "organelle_filter_summary.txt",
    log: "logs/r01_filter_organelles.log"
    shell: "(" + ENV + "bash scripts/01_filter_organelles.sh) > {log} 2>&1"

rule r01b_removed_reads_impact:
    input: ASV, META, TAX, REMOVED, "scripts/da_helpers.R"
    output: T + "removed_reads_by_site.csv", T + "removed_reads_impact.csv"
    log: "logs/r01b_removed_reads_impact.log"
    shell: "(Rscript scripts/01b_removed_reads_impact.R) > {log} 2>&1"

rule r02_family_table:
    input: FAMTAB, META, "scripts/da_helpers.R"
    output: FAMREL, T + "uncultured_family_lineages.csv"
    log: "logs/r02_family_table.log"
    shell: "(Rscript scripts/02_family_table.R) > {log} 2>&1"


# ---------------------------------------------------------------- 03: differences between site groups
rule r03_family_tests:
    # 03 (pooled tests) and 03c (mare-level and site-level tests) run as one job: 03c adds its columns to the family
    # table written by 03, so the table is final only after both; no other rule writes it.
    input: FAMREL, FAMTAB, ASV, TAX, REMOVED, META, T + "diversity_alpha_per_sample.csv", "scripts/da_helpers.R"
    output: T + "family_wilcoxon_GCtS_vs_EtS.csv", T + "genus_tests_GCtS_vs_EtS.csv", T + "class_clostridia_GCtS_vs_EtS.csv",
            T + "site_level_summary.csv", T + "site_means_selected.csv", T + "classifier_site_and_mare_out.csv",
            T + "aldex_seed_stability.csv"
    log: "logs/r03_family_tests.log"
    shell: "(Rscript scripts/03_family_tests.R && Rscript scripts/03c_site_level_tests.R) > {log} 2>&1"

rule r03b_noise_stability:
    input: FAM_FINAL, ASV, FAMREL, TAX, META, "scripts/da_helpers.R"
    output: T + "{mode}_stability_summary.csv", T + "{mode}_stability_families.csv"
    wildcard_constraints: mode="noise|hopping"
    log: "logs/r03b_{mode}.log"
    shell: "(PERTURB={wildcards.mode} Rscript scripts/03b_noise_stability.R) > {log} 2>&1"


# ---------------------------------------------------------------- 04: description, diversity, prediction, age
rule r04_descriptive_diversity_age:
    input: ASV, FAMREL, META, TAX, "data/read_counts_raw_trimmed.csv", "denoising-stats.qza", "scripts/da_helpers.R"
    output:
        expand(T + "{f}.csv", f=["age_models", "age_spearman_by_site", "consistency_per_mare",
               "descriptive_family_overall", "descriptive_phylum_by_site", "descriptive_reads_per_sample",
               "diversity_alpha_by_site", "diversity_alpha_per_sample", "diversity_alpha_tests",
               "diversity_beta_permanova", "diversity_sensitivity_library_size", "diversity_sensitivity_no_dorsum",
               "rf_importance_mda", "rf_loho_misclassified", "rf_loho_predictions", "rf_oob_vs_loho",
               "rf_partial_dependence_top4", "Table1_mares", "Table2_sites"]),
        expand(F + "{f}.{e}", f=["diversity_alpha_by_site", "diversity_pcoa_braycurtis"], e=["pdf", "png"]),
    log: "logs/r04_descriptive_diversity_age.log"
    shell: "(Rscript scripts/04_descriptive_diversity_age.R) > {log} 2>&1"

rule r04b_rf_stability:
    input: ASV, FAMREL, TAX, META, T + "rf_loho_predictions.csv", "scripts/da_helpers.R"
    output: expand(T + "rf_stability_{f}.csv", f=["summary", "runs", "roc", "leave_one_site_out"])
    log: "logs/r04b_rf_stability.log"
    shell: "(Rscript scripts/04b_rf_stability.R) > {log} 2>&1"

rule r04c_rf_baseline:
    input: FAMREL, META, T + "diversity_alpha_per_sample.csv", T + "rf_oob_vs_loho.csv"
    output: T + "rf_baseline_single_variable.csv", T + "rf_baseline_best_family_by_site.csv"
    log: "logs/r04c_rf_baseline.log"
    shell: "(Rscript scripts/04c_rf_baseline.R) > {log} 2>&1"

rule r04d_rf_site_age:
    input: FAMREL, META
    output: T + "rf_site_age_summary.csv", T + "rf_site_confusion.csv"
    log: "logs/r04d_rf_site_age.log"
    shell: "(Rscript scripts/04d_rf_site_age.R) > {log} 2>&1"

rule r04e_age_groups:
    input: FAMREL, META
    output: T + "age_group_classification.csv"
    log: "logs/r04e_age_groups.log"
    shell: "(Rscript scripts/04e_age_groups.R) > {log} 2>&1"

rule r04f_age_associations:
    input: FAMREL, META, T + "diversity_alpha_per_sample.csv"
    output: T + "age_associations.csv", T + "age_family_correlations.csv"
    log: "logs/r04f_age_associations.log"
    shell: "(Rscript scripts/04f_age_associations.R) > {log} 2>&1"

rule r04h_rarefied_diversity:
    # Shannon and Bray–Curtis after rarefaction (2 depths, 100 subsamples) vs unrarefied; Schloss 2024
    input: ASV, TAX, META, "scripts/da_helpers.R"
    output: T + "diversity_rarefied_sensitivity.csv"
    log: "logs/r04h_rarefied_diversity.log"
    shell: "(Rscript scripts/04h_rarefied_diversity.R) > {log} 2>&1"

rule r04g_shared_sites:
    input: ASV, FAMTAB, META, TAX, "scripts/da_helpers.R"
    output: T + "shared_sites_composition.csv", T + "shared_sites_variation.csv"
    log: "logs/r04g_shared_sites.log"
    shell: "(Rscript scripts/04g_shared_sites.R) > {log} 2>&1"


# ---------------------------------------------------------------- 05: technical checks
rule r05_kraken2_dada2_checks:
    # Kraken2 and FastQC results enter as the summaries in data/ (made from the HPC output, scripts/upstream)
    input: FAM_FINAL, META, "denoising-stats.qza", "rep-seqs.qza", T + "rf_importance_mda.csv",
           T + "descriptive_reads_per_sample.csv",
           "data/kraken2_family_pct.csv", "data/fastqc_summary_long.csv", "data/kraken2_parameter_summary.csv"
    output: T + "dada2_merge_summary.csv", T + "kraken2_family_detection.csv", T + "kraken2_family_GCtS_vs_EtS.csv",
            T + "per_sample_key_reads.csv"
    log: "logs/r05_kraken2_dada2_checks.log"
    shell: "(Rscript scripts/05_kraken2_dada2_checks.R) > {log} 2>&1"

rule r05b_primer_check:
    input: ASV, TAX, "data/refseq_16S.fasta"
    output: T + "primer_mismatch_check.csv", T + "species_pair_differences.csv", T + "species_label_share.csv"
    log: "logs/r05b_primer_check.log"
    shell: "(python3 scripts/05b_primer_check.py) > {log} 2>&1"

# optional (config optional_checks: true): inputs are kept outside the repository
rule r05c_dada2_stability:
    input: "dada2_diagnostics/merge_diagnostics_default.csv", "dada2_diagnostics/track_default.csv",
           QZA[1:], ASV, FAMREL, META
    output: T + "dada2_stability_summary.csv", T + "dada2_stability_sites.csv", T + "dada2_stability_families.csv"
    log: "logs/r05c_dada2_stability.log"
    shell: "(Rscript scripts/05c_dada2_stability.R) > {log} 2>&1"

rule r05d_dada2_truncation:
    input: "../dada2_truncation_comparison/dada2_220_210_run.tar.gz", QZA
    output: T + "dada2_truncation_summary.csv", T + "dada2_truncation_families.csv", T + "dada2_truncation_lengths.csv",
            expand(F + "FigS3_dada2_truncation.{e}", e=["pdf", "png", "tiff"])
    log: "logs/r05d_dada2_truncation.log"
    shell: "(python3 scripts/05d_dada2_truncation_comparison.py) > {log} 2>&1"


# ---------------------------------------------------------------- 06–07: PICRUSt2 (predicted function, exploratory)
rule r06_picrust2:
    # PICRUSt2 prediction; several hours with 8 threads, ~1.7 GB output
    input: "picrust2_input/feature-table.biom", "picrust2_input/dna-sequences.fasta", TAX
    output:
        PO + "intermediate/16S_predicted.tsv.gz", PO + "intermediate/EC_predicted.tsv.gz",
        PO + "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", PO + "EC_metagenome_out/pred_metagenome_contrib.tsv.gz",
        PO + "pathways_unstrat/path_abun_unstrat.tsv.gz", PO + "pathways_unstrat/path_abun_unstrat_descrip.tsv.gz",
    threads: workflow.cores
    log: "logs/r06_picrust2.log"
    shell: "(" + ENV + "THREADS={threads} bash scripts/06_picrust2_run.sh) > {log} 2>&1"

rule r06c_family_pathways:
    # EC contributions summed per family, then pathways per family (minutes; reruns when the family labels change);
    # 4 threads: the summing step uses one core, so other jobs can run alongside
    input: PO + "EC_metagenome_out/pred_metagenome_contrib.tsv.gz", TAX, "scripts/taxlabels.py",
           "scripts/06c_family_contrib.py"
    output: PO + "EC_metagenome_out/pred_metagenome_contrib_family.tsv.gz",
            PO + "pathways_out_family/path_abun_contrib.tsv.gz", PO + "pathways_out_family/path_abun_unstrat.tsv.gz"
    threads: min(4, workflow.cores)
    log: "logs/r06c_family_pathways.log"
    shell: "(" + ENV + "THREADS={threads} bash scripts/06c_family_pathways.sh) > {log} 2>&1"

rule r06b_picrust2_removed:
    input: REMOVED, "picrust2_input/removed_asvs.fasta", PO + "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz"
    output: expand("picrust2_removed/pathways_{k}/path_abun_unstrat.tsv.gz", k=["A", "B", "C"])
    threads: workflow.cores
    log: "logs/r06b_picrust2_removed.log"
    shell: "(" + ENV + "THREADS={threads} bash scripts/06b_picrust2_removed_asvs.sh) > {log} 2>&1"

rule r06d_picrust2_asv_subset_check:
    input: PO + "EC_metagenome_out/pred_metagenome_contrib.tsv.gz", PO + "pathways_out_family/path_abun_contrib.tsv.gz",
           PO + "pathways_out_family/path_abun_unstrat.tsv.gz", TAX, "scripts/taxlabels.py"
    output: T + "picrust2_family_vs_asv_check.csv"
    log: "logs/r06d_picrust2_asv_subset_check.log"
    shell: "(" + ENV + "bash scripts/06d_picrust2_asv_subset_check.sh) > {log} 2>&1"

rule r07_picrust2_analysis:
    input: FAM_FINAL, META, TAX, T + "rf_importance_mda.csv",
           PO + "pathways_unstrat/path_abun_unstrat.tsv.gz", PO + "pathways_unstrat/path_abun_unstrat_descrip.tsv.gz",
           PO + "pathways_out_family/path_abun_contrib.tsv.gz", PO + "intermediate/16S_predicted.tsv.gz",
           T + "organelle_filter_summary.txt"
    output:
        expand(T + "picrust2_{f}", f=["pathway_GCtS_vs_EtS.csv", "pathway_main_table.csv", "family_pathway_test.csv",
               "top_pathways_per_family.csv", "summary.txt"]),
        expand(F + "picrust2_{f}.{e}", f=["pathway_heatmap", "EtS_specific_pathways", "gut_families_pathways",
               "RF_top_pathways"], e=["pdf", "png"]),
    log: "logs/r07_picrust2_analysis.log"
    shell: "(Rscript scripts/07_picrust2_analysis.R) > {log} 2>&1"

rule r07b_removed_reads_pathways:
    input: META, PO + "pathways_unstrat/path_abun_unstrat.tsv.gz", T + "picrust2_pathway_main_table.csv",
           expand("picrust2_removed/pathways_{k}/path_abun_unstrat.tsv.gz", k=["A", "B", "C"])
    output: T + "removed_reads_pathway_impact.csv", T + "removed_reads_pathway_share_by_site.csv"
    log: "logs/r07b_removed_reads_pathways.log"
    shell: "(Rscript scripts/07b_removed_reads_pathways.R) > {log} 2>&1"


# ---------------------------------------------------------------- 08: figures; 00: software versions
rule r08_figures:
    input:
        FAM_FINAL, ASV, META, TAX, "data/read_counts_raw_trimmed.csv", "data/fastqc_summary_long.csv",
        "data/kraken2_parameter_summary.csv",
        expand(T + "{f}.csv", f=["diversity_alpha_per_sample", "diversity_alpha_tests", "kraken2_family_GCtS_vs_EtS",
               "noise_stability_summary", "noise_stability_families", "hopping_stability_summary",
               "hopping_stability_families", "picrust2_pathway_GCtS_vs_EtS", "picrust2_pathway_main_table",
               "rf_baseline_single_variable", "rf_importance_mda", "rf_loho_predictions", "rf_oob_vs_loho",
               "rf_partial_dependence_top4", "rf_stability_roc", "rf_stability_runs", "rf_stability_summary"]),
        T + "picrust2_summary.txt", T + "organelle_filter_summary.txt", "scripts/da_helpers.R",
    output: expand(F + "{fig}.{ext}", fig=FIGS_08, ext=["pdf", "png", "tiff"])
    log: "logs/r08_figures.log"
    shell: "(Rscript scripts/08_manuscript_figures.R) > {log} 2>&1"

rule app_data:
    # NORMA atlas data (Parquet) from the result tables; the app itself: shiny_app/app.R
    input: FAM_FINAL, "data/family_table.tsv", "data/mare_records.csv", TAX, ASV, "scripts/da_helpers.R",
           "shiny_app/prepare_data.R", PO + "pathways_out_family/path_abun_unstrat.tsv.gz",
           expand(T + "{f}.csv", f=["per_sample_key_reads", "diversity_alpha_per_sample", "picrust2_pathway_GCtS_vs_EtS",
                  "genus_tests_GCtS_vs_EtS", "picrust2_pathway_main_table", "diversity_beta_permanova", "diversity_alpha_tests",
                  "rf_stability_summary", "rf_baseline_single_variable", "rf_importance_mda", "rf_site_age_summary",
                  "rf_stability_roc", "noise_stability_summary", "hopping_stability_summary", "kraken2_family_GCtS_vs_EtS",
                  "age_associations", "diversity_sensitivity_no_dorsum"])
    output: APP
    log: "logs/app_data.log"
    shell: "(Rscript shiny_app/prepare_data.R) > {log} 2>&1"

rule r00_software_versions:
    # versions are read from the QIIME 2 artefacts' provenance and from the upstream Kraken2 scripts
    input: QZA, "scripts/upstream/U4_kraken2_run1_hpc.sh", "scripts/upstream/U5_kraken2_run2_hpc.sh"
    output: T + "software_versions.csv"
    log: "logs/r00_software_versions.log"
    shell: "(" + ENV + "bash scripts/00_software_versions.sh) > {log} 2>&1"
