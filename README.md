# NORMA — NORik of Muráň Microbiome Atlas

Reference data, code and an [interactive atlas](https://veve-norma.share.connect.posit.cloud) of the **healthy skin microbiome of the Norik of Muráň horse**
(Norik muránsky), a Slovak draught breed. This repository holds the first NORMA dataset: 12 healthy broodmares,
eight body sites each, 16S rRNA gene (V3–V4) sequencing.

| Document | Content |
|---|---|
| [ROADMAP.md](ROADMAP.md) | Project aim, short- and long-term goals, why, what, when and how |
| [METHODS.md](METHODS.md) | Every method used: why it was used and in which script it is found |
| [WORKFLOW.md](WORKFLOW.md) | The Snakemake workflow step by step: input, methods and tests, why (with references), output |
| [NORMA atlas online](https://veve-norma.share.connect.posit.cloud) | Interactive atlas (body map, comparisons, per-mare view, taxon search); code in [shiny_app/](shiny_app/README.md) |

**Interactive atlas: <https://veve-norma.share.connect.posit.cloud>**: search any bacterial taxon and view its
relative abundance per body site, swab and mare, together with the site comparisons and statistics.

A manuscript describing this dataset is in preparation. Raw reads: NCBI Sequence Read Archive,
BioProject **[PRJNA1564450](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1564450)** (released on publication of the article, at the latest on 24 December 2027). Archived release: Zenodo **[DOI to be added]**.

---

## Dataset

| | |
|---|---|
| Animals | 12 clinically healthy broodmares, one stud farm, uniform management; 5–15 years (mean 9.6 ± 3.4) |
| Sampling | one day (October 2024); 8 body sites per mare (*n* = 96 swabs) + 1 environmental air swab |
| Body sites | ground-contact sites (GCtS): muzzle, left front pastern, ventral abdomen, udder; elevated sites (EtS): forehead, neck, pectoral area, dorsum |
| Laboratory | Microsynth AG: mechanical lysis (TissueLyser II) and QIAGEN DNeasy Blood & Tissue Kit; primers 341F/805R (~460 bp amplicon), two-step PCR; 3 PCR no-template controls (no reads) and 3 ZymoBIOMICS mock controls (not in this dataset); no extraction blanks |
| Sequencing | 16S rRNA gene V3–V4, Illumina NovaSeq 6000, 2 × 250 bp; one lane of one flow cell; adapters and primers removed by the provider (cutadapt 4.9) |
| Processing | QIIME 2 2024.10 / DADA2 / SILVA 138 (main analysis); Kraken2 2.1.2, standard database built 3 June 2025 (secondary check on the same reads); PICRUSt2 2.6.3 (predicted function, exploratory) |
| Output | 4 406 410 reads after quality control; 18 745 ASVs after the filter (18 729 detected in the 96 skin swabs); 49 organelle ASVs (0.03 % of reads) and 21 ASVs of the reagent contaminant *Burkholderia–Caballeronia–Paraburkholderia* (1.25 %) removed; 63 abundant bacterial families |

## Key results

| Topic | Result | Script |
|---|---|---|
| Dominant taxa | phyla Actinobacteriota 30.7 %, Firmicutes 26.1 %, Proteobacteria 18.0 %, Deinococcota 15.4 %; families Corynebacteriaceae 20.5 %, Deinococcaceae 15.4 %, Staphylococcaceae 8.5 %, Moraxellaceae 7.6 % | 04 |
| Body site | explains 63 % of the variation in community composition (PERMANOVA, *P* = 0.001); site group 19 %; individual mare 7 % | 04 |
| Diversity | Shannon index higher at GCtS than at EtS (5.09 ± 0.70 vs 3.77 ± 1.35, *P* < 0.001) in all 12 mares; without the dorsum in 11 of 12 mares (mare-level paired exact test, *P* < 0.001) | 04, 03c |
| Dorsum | Deinococcota 82 % of reads (lowest diversity of all sites) | 04 |
| Families | primary mare-level paired test: 48 of 63 differ (44 higher at GCtS, 4 at EtS); concordant set (paired test, paired ALDEx2 and DESeq2 agree): 14, 10 higher at GCtS (4 Clostridia), 4 higher at EtS (Deinococcaceae, Staphylococcaceae, Gemellaceae, Micrococcaceae); Prevotellaceae is borderline (ALDEx2 adjusted *P* 0.048); lineages without a SILVA family name are kept separate (e.g. Gaiellales (uncultured family): primary set only; all 39 in `uncultured_family_lineages.csv`) | 02, 03 |
| Genera | 70 of 96 abundant genera differ in the paired test; 21 in the concordant set (15 higher at GCtS, 6 at EtS); Sphingopyxis borderline (ALDEx2 adjusted *P* 0.050); genera of lineages without a family name kept per lineage, e.g. "Bacilli (family unassigned)" | 03 |
| Simulated technical noise | count noise 1–10 % and index swapping 0.2–2 %: all 14 concordant families retained except Prevotellaceae at some levels (borderline, ALDEx2 adjusted *P* 0.048; met the rule at some levels and not at others, without a trend with the amount of noise); index swapping 6 %: 12 (Nitrosomonadaceae and Prevotellaceae lost); at 10 % count noise "Bacilli (family unassigned)" (ALDEx2 adjusted *P* 0.056) also met the rule (technical checks only, not biological replication) | 03b |
| DADA2 stability | U10 reproduces the adopted run exactly; 5.9 % of denoised pairs do not merge (overlap < 12 nt), more at GCtS; forward reads only: all 48 paired-test families keep their direction, Lachnospiraceae, Christensenellaceae, Hungateiclostridiaceae 1.5–1.8 × higher than in merged reads | 05c, U10 |
| Body site as the unit | exact test over 70 allocations of the 8 sites (smallest *P* 0.029): Shannon 0.029 (0.057 without dorsum), Deinococcaceae, Hungateiclostridiaceae, Christensenellaceae 0.029, Micrococcaceae 0.057, Staphylococcaceae, Gemellaceae 0.143, class Clostridia 0.171; all 35 splits of the sites give Shannon *P* < 0.05, the ground-contact split has the highest R² (0.19) | 03c |
| Stable families | 6 of 14 concordant families meet the rule with all ALDEx2 variants (summed counts Wilcoxon and *t*-test, per-swab CLR): Hungateiclostridiaceae, Christensenellaceae (GCtS); Deinococcaceae, Staphylococcaceae, Gemellaceae, Micrococcaceae (EtS) | 03c |
| Dispersion and depth | no dispersion difference detected between site groups (*P* 0.902); dispersion differs between body sites (*P* 0.001; dorsum 0.09, ventral abdomen 0.31); body site 38 % without dorsum; Shannon rises with library size within sites (0.88 per log10 reads) although not over all swabs; after rarefaction (mean of 100 subsamples, 1 727 or 4 223 reads) all Shannon and PERMANOVA results are unchanged (GCtS 4.88 vs EtS 3.66, 12 of 12 mares; site group R² 0.19, body site 0.61–0.63), and the within-site depth slope remains (0.70–0.76) | 03c, 04h |
| Second classifier | Kraken2 gives the same direction for 5 of the 14 concordant families; 6 are rarely or not detected by Kraken2 | 05 |
| Shared sites with Shetland ponies | at the 5 sites also sampled in ponies (same V3–V4 primers), the dorsum differs from muzzle, abdomen and pastern as in the ponies (ASV-level PERMANOVA R² 0.59–0.71), but all ten site pairs differ here, including neck vs dorsum; body site 54 % and mare 11 % (ASV), 67 % and 7 % (family); descriptive comparison, data not reprocessed together | 04g |
| Site prediction | Deinococcaceae alone assigns 97.9 % of swabs to the correct site group (leave-one-horse-out); random forest with 63 families 99.0 %; with each body site held out in turn 84.4 % (81 of 96 swabs) (internal checks within one herd only) | 04, 04b, 04c |
| Age | no association with diversity or composition detected (12 mares; only strong associations, ρ ≥ 0.73 in absolute value, detectable; moderate effects cannot be excluded) | 04, 04f |
| Predicted function | 403 of 539 MetaCyc pathways differ in the paired test, 207 in the concordant set (74 higher at GCtS, 133 at EtS), 16 in the main table; exploratory | 07 |

**Limitations.** One herd, breed, sex and sampling day; no independent cohort; one environmental swab and no
extraction blanks (PCR no-template controls gave no reads; contaminant screening is inferential); family-level resolution of short amplicons (related species, e.g.
*Streptococcus equi* subspecies, are identical in V3–V4); classifier trained on full-length SILVA sequences, not the V3–V4 region; primer mismatches with archaea, *Cutibacterium* and
*Chlamydia* (one type-strain sequence per taxon; these taxa may be under-detected; script 05b); fungi not analysed; predicted, not measured, function.
The comparison of site groups cannot separate ground contact from other site properties (hair coat, moisture,
glands).

## Repository structure

```
.
├── README.md, ROADMAP.md, METHODS.md, LICENSE, LICENSE-DATA, CITATION.cff, .zenodo.json
├── Snakefile, config.yaml, envs/, WORKFLOW.md   # workflow for scripts 00–08 (see Reproduce, WORKFLOW.md)
├── table.qza, rep-seqs.qza, taxonomy.qza, denoising-stats.qza   # QIIME 2 output (scripts/upstream/U9)
├── data/            # metadata, mare records, ASV/family tables, taxonomy, read counts, Kraken2/FastQC summaries,
│                    # RefSeq 16S type-strain sequences (primer check); described in data/README.md
├── scripts/
│   ├── upstream/    # U1–U10: QIIME 2, DADA2, SILVA, Kraken2, FastQC; U10 = DADA2 diagnostics (run on an HPC cluster)
│   └── 00–08        # filtering, statistics, primer check, PICRUSt2, figures (see METHODS.md)
├── results/
│   ├── tables/      # every number reported; column descriptions in results/tables/README.md
│   └── figures/     # Fig1–4, FigS1–S6 (.png/.pdf; print TIFFs are regenerated by script 08) and overview plots
└── shiny_app/       # NORMA interactive atlas (R Shiny): app.R, prepare_data.R, data/ (Parquet), renv.lock
```

## Files and manuscript items

The manuscript numbers some items differently from the file names in this repository:

| Manuscript | Repository file |
|---|---|
| Table 1 | `results/tables/Table2_sites.csv` (with `diversity_alpha_by_site.csv`, `descriptive_phylum_by_site.csv`) |
| Table 2 | `results/tables/picrust2_pathway_main_table.csv` |
| Table 3 | `results/tables/Table1_mares.csv` (with `data/mare_records.csv`) |
| Fig. 1–4 | `results/figures/Fig1`–`Fig4` |
| Fig. S1 | `results/figures/FigS5_noise_index_swapping` |
| Fig. S2 | `results/figures/FigS6_random_forest` |
| Fig. S3 | `results/figures/FigS1_workflow` |
| Fig. S4 | `results/figures/FigS2_read_quality` |
| Fig. S5 | `results/figures/FigS3_dada2_truncation` |
| Fig. S6 | `results/figures/FigS4_kraken2_parameters` |
| Tables S1–S11 | see `results/tables/README.md` (column *Manuscript*) |

## Reproduce

Requirements: R ≥ 4.3 (tidyverse, vegan, lme4, lmerTest, randomForest, pROC, patchwork, data.table; Bioconductor
ALDEx2, DESeq2, apeglm); Python 3 with pandas, numpy and matplotlib (scripts 05b, 05d, 06c) and MAFFT (05b); conda environment with PICRUSt2 2.6.3
(`envs/picrust2.yaml`; created by script 06 if missing); Snakemake ≥ 8; for the app: shiny, bslib, plotly, DT, arrow
(exact versions: `shiny_app/renv.lock`).

The upstream steps (QIIME 2, DADA2, Kraken2, FastQC; `scripts/upstream/`, run on an HPC cluster from the raw reads)
are not part of the workflow and not needed: their results are in this repository (`*.qza`, `data/`). The `Snakefile`
rebuilds every table in `results/tables/`, every figure in `results/figures/` and the app data in `shiny_app/data/`
from these files (step by step: [WORKFLOW.md](WORKFLOW.md)):

After a fresh `git clone`, run `snakemake --touch` first: git gives every file the checkout time, so without it
Snakemake would try to rerun all steps (including PICRUSt2 and script 05, whose Kraken2/FastQC inputs are not in the repository).

```bash
snakemake --touch                                # FIRST after cloning: mark the shipped results as up to date
snakemake -n                                     # dry run: list the steps that would be run
snakemake --cores 8                              # run all steps that are out of date (PICRUSt2: several hours)
snakemake --cores 8 --forcerun r01_filter_organelles   # rerun everything from the filter onwards
```

Settings (PICRUSt2 environment, optional checks) are in `config.yaml`. Scripts 05c and 05d need inputs kept outside
the repository (U10 diagnostics, the first DADA2 run) and run only with `--config optional_checks=true`; their result
tables are included. The same steps by hand, in order:

```bash
bash    scripts/01_filter_organelles.sh          # organelle and contaminant filter
Rscript scripts/01b_removed_reads_impact.R
Rscript scripts/02_family_table.R
Rscript scripts/03_family_tests.R
Rscript scripts/03b_noise_stability.R            # PERTURB=hopping for index swapping
Rscript scripts/04_descriptive_diversity_age.R
Rscript scripts/03c_site_level_tests.R           # after 04; adds columns to the family table, rerun after every 03
Rscript scripts/04b_rf_stability.R               # also 04c, 04d, 04e, 04f, 04g, 04h
Rscript scripts/05_kraken2_dada2_checks.R
Rscript scripts/05c_dada2_stability.R             # needs U10 output in dada2_diagnostics/ (not in the repository)
python3 scripts/05d_dada2_truncation_comparison.py  # FigS3_dada2_truncation; needs the archived first run (not in the repository)
python3 scripts/05b_primer_check.py              # primer coverage, species resolution (needs MAFFT)
THREADS=8 bash scripts/06_picrust2_run.sh        # PICRUSt2 prediction
bash scripts/06c_family_pathways.sh               # per-family contributions; then 06b, 06d (checks)
Rscript scripts/07_picrust2_analysis.R           # then 07b
Rscript scripts/08_manuscript_figures.R
bash    scripts/00_software_versions.sh
Rscript shiny_app/prepare_data.R                 # app data; run with shiny::runApp("shiny_app")
```

Random seeds are fixed; permutation *P* values can differ in the third decimal between R versions.
All software versions: `results/tables/software_versions.csv`.

## Contact

Viera Kovacova — [GitHub](https://github.com/vierocka) · [ORCID 0000-0003-4581-4254](https://orcid.org/0000-0003-4581-4254) ·
[LinkedIn](https://www.linkedin.com/in/viera-kovacova-35927877)

## License

Code: MIT ([LICENSE](LICENSE)). Data and result tables: CC BY 4.0 ([LICENSE-DATA](LICENSE-DATA)).
How to cite: [CITATION.cff](CITATION.cff) (archived on Zenodo, DOI to be added).
