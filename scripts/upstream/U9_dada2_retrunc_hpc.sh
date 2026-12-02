#!/bin/bash -l
# U9 — QIIME 2 DADA2 (truncation 225/220; merged reads up to 433 nt) and SILVA 138 classification; used in all analyses.
# Out: table.qza, rep-seqs.qza, denoising-stats.qza, taxonomy.qza
#SBATCH --cpus-per-task=24
#SBATCH --mem=196gb
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err

set -euo pipefail
# Uses the binaries of the qiime2-amplicon-2024.10 environment directly (no conda activate).
module purge 2>/dev/null || true
unset PYTHONPATH PYTHONHOME
QENV=${SCRATCH_DIR}/miniconda3/envs/qiime2-amplicon-2024.10
export PATH=$QENV/bin:$PATH
export LC_ALL=C.UTF-8 LANG=C.UTF-8     # QIIME 2 (click) requires a UTF-8 locale
export TMPDIR=${TMPDIR:-${SCRATCH_DIR}/tmp}; mkdir -p "$TMPDIR"
qiime --version                         # fail early if the env is broken
# Alternative: run qiime/biom inside the official container (quay.io/qiime2/amplicon:2024.10).

WORKDIR=${READS_DIR}      # contains demux-paired.qza from U1/U2
DBDIR=${SCRATCH_DIR}/qiime2_db                           # contains silva-138-99-nb-classifier.qza from U2
OUT=$WORKDIR/dada2_225_220
mkdir -p "$OUT"; cd "$WORKDIR"

qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux-paired.qza \
  --p-trunc-len-f 225 \
  --p-trunc-len-r 220 \
  --p-n-threads 24 \
  --o-table "$OUT/table.qza" \
  --o-representative-sequences "$OUT/rep-seqs.qza" \
  --o-denoising-stats "$OUT/denoising-stats.qza"

qiime metadata tabulate --m-input-file "$OUT/denoising-stats.qza" --o-visualization "$OUT/denoising-stats.qzv"

# Note: the classifier is trained on full-length SILVA 138 sequences, not on the V3–V4 region (qiime feature-classifier
# extract-reads); region-specific training can improve naive Bayes accuracy (Werner et al. 2012, ISME J 6:94–103;
# Bokulich et al. 2018, Microbiome 6:90), mainly at genus and species level. Kept as a limitation (family-level analysis).
qiime feature-classifier classify-sklearn \
  --i-classifier "$DBDIR/silva-138-99-nb-classifier.qza" \
  --i-reads "$OUT/rep-seqs.qza" \
  --p-n-jobs 24 \
  --o-classification "$OUT/taxonomy.qza"

# same organelle filter and family collapse as U3
qiime taxa filter-table --i-table "$OUT/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
  --p-exclude mitochondria,chloroplast --o-filtered-table "$OUT/table_no_mito.qza"
qiime taxa collapse --i-table "$OUT/table_no_mito.qza" --i-taxonomy "$OUT/taxonomy.qza" \
  --p-level 5 --o-collapsed-table "$OUT/family_table.qza"
qiime tools export --input-path "$OUT/family_table.qza" --output-path "$OUT/family_export"
biom convert -i "$OUT/family_export/feature-table.biom" -o "$OUT/family_export/family_table.tsv" --to-tsv
qiime tools export --input-path "$OUT/taxonomy.qza" --output-path "$OUT/taxonomy_export"
exit 0
