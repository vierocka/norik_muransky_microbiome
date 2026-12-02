#!/bin/bash -l
# U2 — QIIME 2 2024.10: first DADA2 run (220/210, superseded by U9) and naive Bayes classifier on SILVA 138 (99 %).
# Out: taxonomy.qza; the DADA2 tables used in the analysis come from U9
#SBATCH --cpus-per-task=24
#SBATCH --mem=196gb
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err

set -euo pipefail

source ${SCRATCH_DIR}/miniconda3/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2024.10

which qiime
qiime --version

WORKDIR=${READS_DIR}
DBDIR=${SCRATCH_DIR}/qiime2_db

cd "$WORKDIR"

# Optional: import only if demux-paired.qza does not exist
if [ ! -f demux-paired.qza ]; then
  qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-path manifest.tsv \
    --output-path demux-paired.qza \
    --input-format PairedEndFastqManifestPhred33V2
fi

qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux-paired.qza \
  --p-trunc-len-f 220 \
  --p-trunc-len-r 210 \
  --p-n-threads 24 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file manifest.tsv

qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs.qzv

qiime metadata tabulate \
  --m-input-file denoising-stats.qza \
  --o-visualization denoising-stats.qzv

mkdir -p exported_table

qiime tools export \
  --input-path table.qza \
  --output-path exported_table

biom convert \
  -i exported_table/feature-table.biom \
  -o exported_table/asv_table.tsv \
  --to-tsv

# Note: the classifier is trained on full-length SILVA 138 sequences, not on the V3–V4 region (qiime feature-classifier
# extract-reads); region-specific training can improve naive Bayes accuracy (Werner et al. 2012, ISME J 6:94–103;
# Bokulich et al. 2018, Microbiome 6:90), mainly at genus and species level. Kept as a limitation (family-level analysis).
# Train classifier only if missing
if [ ! -f "$DBDIR/silva-138-99-nb-classifier.qza" ]; then
  qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads "$DBDIR/silva-138-99-seqs.qza" \
    --i-reference-taxonomy "$DBDIR/silva-138-99-tax.qza" \
    --o-classifier "$DBDIR/silva-138-99-nb-classifier.qza"
fi

qiime feature-classifier classify-sklearn \
  --i-classifier "$DBDIR/silva-138-99-nb-classifier.qza" \
  --i-reads rep-seqs.qza \
  --p-n-jobs 24 \
  --o-classification taxonomy.qza

qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

qiime taxa barplot \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file manifest.tsv \
  --o-visualization taxa-bar-plots.qzv

exit 0
