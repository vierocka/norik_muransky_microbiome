# data: data dictionary

Inputs of the downstream workflow (`Snakefile`). Raw reads: NCBI SRA BioProject PRJNA1564450. The QIIME 2 artefacts
(`table.qza`, `rep-seqs.qza`, `taxonomy.qza`, `denoising-stats.qza`) are in the repository root.

| File | Content (source) | Columns | Used by |
|---|---|---|---|
| `metadata.csv` | sample key (input) | `sample_id` (mare-site, e.g. 10-1; `1` = air swab), `topology` (body site), `sex`, `age` (years; `0` for the air swab = not applicable) | all scripts |
| `mare_records.csv` | farm records collected at sampling (input) | `mare`, `birth_year`, `age_at_sampling_years`, `breed`, `sex`, `coat_colour_and_markings`, `skin_disease`, `other_disease` | manuscript Table 3, Table S10 |
| `read_counts_raw_trimmed.csv` | read pairs before and after provider trimming (FastQC counts) | `sample` (sequencing ID), `raw_read_pairs`, `trimmed_read_pairs`, `topology` | 04, 08 |
| `taxonomy_export/taxonomy.tsv` | SILVA 138 classification of every ASV (scripts/upstream/U9) | `Feature ID` (ASV hash), `Taxon` (d__…; s__), `Confidence` | 01–07 |
| `asv_table_no_mito_chloro.tsv` | ASV × sample counts after removal of organelles and the reagent contaminant (script 01; BIOM-TSV, first line is a comment) | `#OTU ID` (ASV hash), one column per sample (97: 96 skin swabs + air swab) | 02–07 |
| `family_table.tsv` | family × sample counts after the same filter (script 01) | `#OTU ID` (SILVA lineage to family), one column per sample | 02 |
| `family_relabund_abundant.csv` | relative abundance (%) of the 63 abundant families (> 0.5 % in > 4 swabs) and 'Other' (script 02) | `sample_id`, `topology`, one column per family | 03–05c |
| `kraken2_family_pct.csv` | Kraken2 share of the tested families per swab and setting (script 05, from the Kraken2 reports of U4/U5) | `sample_id`, `setting` (conf0.1_mhg2 / conf0.33_mhg5), `family`, `pct`, `reads` | 05 |
| `kraken2_parameter_summary.csv` | Kraken2 parameter sweep: share unclassified and taxa found (U6 summary, copied by script 05) | `ID`, `confidence`, `MinimumHitGroups`, `Unclassified`, `Phylum`, `Orders`, `Families`, `Genera` | 08 (Fig. S6) |
| `fastqc_summary_long.csv` | FastQC per-base quality and length data of the trimmed reads (script 05, from the FastQC reports of U4) | `module`, `x`, `y`, `sample`, `read` (R1/R2) | 08 (Fig. S4) |
| `refseq_16S.fasta` | RefSeq 16S rRNA sequences of type strains used for the primer check | FASTA | 05b |

Sample IDs: `<mare sampling number (2–13); manuscript label H = number − 1, 2 → H1 … 13 → H12>-<site number>` (`metadata.csv`; `1` = air swab); sequencing IDs add the sample-sheet suffix (`10-1_S02`).
Site numbers: 1 forehead, 2 muzzle, 3 neck, 4 pectoral area, 5 dorsum, 6 ventral abdomen, 7 udder, 8 left front pastern.
