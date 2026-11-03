# NORMA — NORik of Muráň Microbiome Atlas

Reference data, code and an [interactive atlas](https://veve-norma.share.connect.posit.cloud) of the **healthy skin microbiome of the Norik of Muráň horse**
(Norik muránsky), a Slovak draught breed. This repository holds the first NORMA dataset: 12 healthy broodmares,
eight body sites each, 16S rRNA gene (V3–V4) sequencing.

| Document | Content |
|---|---|
| [ROADMAP.md](ROADMAP.md) | Project aim, short- and long-term goals, why, what, when and how |
| [METHODS.md](METHODS.md) | Every method used: why it was used and in which script it is found |
| [NORMA atlas online](https://veve-norma.share.connect.posit.cloud) | Interactive atlas (body map, comparisons, per-mare view, taxon search); code in [shiny_app/](shiny_app/README.md) |
| [chronological_notes.txt](chronological_notes.txt) | Analysis log, including errors found and corrected |

**Interactive atlas: <https://veve-norma.share.connect.posit.cloud>**: search any bacterial taxon and view its
relative abundance per body site, swab and mare, together with the site comparisons and statistics.

A manuscript describing this dataset is in preparation. Raw reads: NCBI Sequence Read Archive,
BioProject **[accession to be added]**. Archived release: Zenodo **[DOI to be added]**.

---

## Dataset

| | |
|---|---|
| Animals | 12 clinically healthy broodmares, one stud farm, uniform management; 5–15 years (mean 9.6 ± 3.4) |
| Sampling | one day (October 2024); 8 body sites per mare (*n* = 96 swabs) + 1 environmental air swab |
| Body sites | ground-contact sites (GCtS): muzzle, left front pastern, ventral abdomen, udder; elevated sites (EtS): forehead, neck, pectoral area, dorsum |
| Sequencing | 16S rRNA gene V3–V4, Illumina NovaSeq 6000, 2 × 250 bp; one plate, one lane |
| Processing | QIIME 2 2024.10 / DADA2 / SILVA 138 (main analysis); Kraken2 2.1.2 (independent check); PICRUSt2 2.6.3 (predicted function, exploratory) |
| Output | 4 406 410 reads after quality control, 18 745 ASVs, 63 abundant bacterial families |

## Key results

| Topic | Result | Script |
|---|---|---|
| Dominant taxa | phyla Actinobacteriota 30.7 %, Firmicutes 26.1 %, Proteobacteria 18.0 %, Deinococcota 15.4 %; families Corynebacteriaceae 20.5 %, Deinococcaceae 15.4 %, Staphylococcaceae 8.5 %, Moraxellaceae 7.6 % | 04 |
| Body site | explains 63 % of the variation in community composition (PERMANOVA, *P* = 0.001); site group 19 %; individual mare 7 % | 04 |
| Diversity | Shannon index higher at GCtS than at EtS (5.09 ± 0.70 vs 3.77 ± 1.35, *P* < 0.001), in all 12 mares and also without the dorsum | 04 |
| Dorsum | Deinococcota 82 % of reads (lowest diversity of all sites) | 04 |
| Families | primary mare-level paired test: 48 of 63 differ (44 higher at GCtS, 4 at EtS); concordant set (paired test, paired ALDEx2 and DESeq2 agree): 9, 5 higher at GCtS (3 Clostridia), 4 higher at EtS (Deinococcaceae, Staphylococcaceae, Gemellaceae, Micrococcaceae) | 03 |
| Genera | 70 of 96 abundant genera differ in the paired test; 18 in the concordant set | 03 |
| Simulated technical noise | count noise 1–10 %: at least 8 of the 9 concordant families retained; index swapping up to 2 %: at least 8; at 6 %, 4 low-abundance families lost (technical checks only, not biological replication) | 03b |
| Second classifier | Kraken2 gives the same direction for 4 of the 9 concordant families; 3 Clostridia families are rarely detected by Kraken2 | 05 |
| Shared sites with Shetland ponies | at the 5 sites also sampled in ponies (same V3–V4 primers), the dorsum differs from muzzle, abdomen and pastern as in the ponies (PERMANOVA R² 0.59–0.71); descriptive comparison, data not reprocessed together | 04g |
| Site prediction | Deinococcaceae alone assigns 97.9 % of swabs to the correct site group (leave-one-horse-out); random forest with 63 families 99.0 % (internal check within one herd only) | 04, 04b, 04c |
| Age | no association with diversity or composition detected (12 mares; only strong associations, ρ ≥ 0.73 in absolute value, detectable; moderate effects cannot be excluded) | 04, 04f |
| Predicted function | 403 of 539 MetaCyc pathways differ in the paired test, 168 in the concordant set; exploratory | 07 |

**Limitations.** One herd, breed, sex and sampling day; no independent cohort; one environmental swab and no
sequenced extraction or PCR blanks (contaminant screening is inferential); family-level resolution of short amplicons (related species, e.g.
*Streptococcus equi* subspecies, are identical in V3–V4); primer mismatches with archaea, *Cutibacterium* and
*Chlamydia* (under-represented; script 05b); fungi not analysed; predicted, not measured, function.
The comparison of site groups cannot separate ground contact from other site properties (hair coat, moisture,
glands).

## Repository structure

```
.
├── README.md, ROADMAP.md, METHODS.md, chronological_notes.txt, LICENSE
├── table.qza, rep-seqs.qza, taxonomy.qza, denoising-stats.qza   # QIIME 2 output (scripts/upstream/U9)
├── data/            # metadata, mare records, ASV/family tables, taxonomy, read counts, Kraken2/FastQC summaries,
│                    # RefSeq 16S type-strain sequences (primer check)
├── scripts/
│   ├── upstream/    # U1–U9: QIIME 2, DADA2, SILVA, Kraken2, FastQC (run on an HPC cluster)
│   └── 00–08        # filtering, statistics, primer check, PICRUSt2, figures (see METHODS.md)
├── results/
│   ├── tables/      # every number reported
│   └── figures/     # Fig1–4, FigS1–S5 (.png/.pdf; print TIFFs are regenerated by script 08) and overview plots
└── shiny_app/       # NORMA interactive atlas (R Shiny): app.R, prepare_data.R, data/ (Parquet), renv.lock
```

## Reproduce

Requirements: R ≥ 4.3 (tidyverse, vegan, lme4, lmerTest, randomForest, pROC, patchwork, data.table; Bioconductor
ALDEx2, DESeq2, apeglm); Python 3 with pandas and MAFFT (scripts 05b, 06c); conda environment with PICRUSt2 2.6.3
(set `PICRUST2_ENV`); for the app: shiny, bslib, plotly, DT, arrow (exact versions: `shiny_app/renv.lock`). The upstream steps are not needed to reproduce the results from the files in this repository.

```bash
bash    scripts/01_filter_organelles.sh          # organelle and contaminant filter
Rscript scripts/01b_removed_reads_impact.R
Rscript scripts/02_family_table.R
Rscript scripts/03_family_tests.R
Rscript scripts/03b_noise_stability.R            # PERTURB=hopping for index swapping
Rscript scripts/04_descriptive_diversity_age.R
Rscript scripts/04b_rf_stability.R               # also 04c, 04d, 04e, 04f, 04g
Rscript scripts/05_kraken2_dada2_checks.R
python3 scripts/05b_primer_check.py              # primer coverage, species resolution (needs MAFFT)
THREADS=8 bash scripts/06_picrust2_run.sh        # includes 06c; then 06b, 06d (optional checks)
Rscript scripts/07_picrust2_analysis.R           # then 07b
Rscript scripts/08_manuscript_figures.R
bash    scripts/00_software_versions.sh
Rscript shiny_app/prepare_data.R                 # app data; run with shiny::runApp("shiny_app")
```

Random seeds are fixed; permutation *P* values can differ in the third decimal between R versions.
All software versions: `results/tables/software_versions.csv`.

## Contact

Viera Kováčová — [GitHub](https://github.com/vierocka) · [ORCID 0000-0003-4581-4254](https://orcid.org/0000-0003-4581-4254) ·
[LinkedIn](https://www.linkedin.com/in/viera-kovacova-35927877)

## License

Code: MIT. Data: CC BY 4.0 (upon publication).
