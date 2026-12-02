# NORMA roadmap

**NORMA — NORik of Muráň Microbiome Atlas**: a reference resource for the skin microbiome of the Norik of Muráň
horse, built to support equine dermatology, diagnostics and skin-care product development.

---

## Aim

To define the **healthy skin microbiome of the Norik of Muráň horse**: which bacteria are present, how they are
distributed over the body, and how much they vary between individual animals.

## Why

- **No reference exists.** Skin disease in horses — insect bite hypersensitivity (summer eczema), pastern
  dermatitis, bacterial and fungal infections — is common, costly to treat and reduces welfare, performance and
  sale value. Whether a skin community is "abnormal" can only be judged against a healthy reference collected and
  analysed in the same way.
- **Body site matters.** In this dataset body site explains 63 % of the variation in skin bacteria, far more than
  the individual horse (7 %). Diagnostic sampling and product trials therefore need site-matched comparisons.
- **A defined population.** The Norik of Muráň is a regional heritage draught breed kept under uniform
  management, which limits confounding by breed, housing and feeding in a first reference dataset.

## Goals

### Short term — baseline (completed: dataset 1)

| What | How | Status |
|---|---|---|
| Describe the skin microbiome of healthy mares | 16S rRNA gene (V3–V4) sequencing of 96 swabs, QIIME 2 / DADA2 / SILVA | done |
| Compare body sites | ground-contact vs elevated sites; diversity, composition, differential abundance with three methods | done |
| Sensitivity checks | noise and index-swapping simulations, Kraken2 cross-check, leave-one-out analyses | done |
| Make the data usable | public reads (NCBI SRA), code and results (this repository), interactive atlas ([online](https://veve-norma.share.connect.posit.cloud), `shiny_app/`) | in progress |

### Long term — from reference to application

| Phase | What | How | Indicative timing |
|---|---|---|---|
| 2. Extend the sample repository | more herds, seasons, stallions and geldings, repeated sampling of the same horses; species-level data | same sampling protocol; full-length 16S rRNA gene (long-read) on a subset of existing DNA to calibrate V3–V4; ITS for fungi | 2027–2028 |
| 3. Unhealthy skin | insect bite hypersensitivity, pastern dermatitis, other allergic and infectious conditions | lesional vs non-lesional vs healthy skin of matched body sites | 2027–2029 |
| 4. Other breeds | cross-compare with warmbloods, ponies and other draught breeds | shared protocol; breed as a factor in the atlas | 2028+ |
| 5. Translation | candidate microbial markers for diagnostics; data relevant to topical products (e.g. creams supporting a healthy skin community) | testing of markers in independent cohorts; controlled product trials with site-matched microbiome endpoints | after phases 2–4 |

Translational steps depend on replication in independent horses; the current dataset is descriptive and
hypothesis-generating.

## When

| Date | Milestone |
|---|---|
| October 2024 | Sampling of 12 mares (8 body sites each) |
| 2025–2026 | Sequencing, processing and statistical analysis |
| 2026 | Manuscript (in preparation), NORMA atlas, code and processed data on GitHub |
| on publication, at the latest 24 December 2027 | Raw reads public in the NCBI SRA (BioProject PRJNA1564450) |
| 2027 onward | Phases 2–5 (above), subject to funding and partners |

## How — working principles

- **Standardised sampling**: same swab type, technique and body sites in every study, so new data can be added to
  the atlas and compared directly.
- **Reproducible analysis**: every number is produced by a script in this repository ([METHODS.md](METHODS.md)).
- **Conservative statistics**: the horse, not the swab, is the unit of replication; several methods must agree
  before a difference is reported.
- **Open data**: raw reads in NCBI SRA, code and results here, an archived release on Zenodo.

## Value for partners

| Partner | Use |
|---|---|
| Animal health / pharma | reference ranges per body site; site-matched control sites and microbiome endpoints for trials of topical products |
| Equine practitioners | baseline for interpreting skin samples; guidance on where to sample |
| Breeders and stud farms | health monitoring of a heritage breed |
| Research | open, reproducible baseline for comparative and longitudinal studies |

## Navigate the repository

| I want to… | Go to |
|---|---|
| see the main results | [README.md](README.md#key-results), `results/tables/`, `results/figures/` |
| explore the data interactively | [NORMA atlas online](https://veve-norma.share.connect.posit.cloud), or locally `shiny::runApp("shiny_app")` |
| understand a method or find its script | [METHODS.md](METHODS.md) |
| rerun the analysis | [README.md](README.md#reproduce) |
| download raw reads | NCBI SRA, BioProject PRJNA1564450 (released on publication of the article, at the latest on 24 December 2027) |
