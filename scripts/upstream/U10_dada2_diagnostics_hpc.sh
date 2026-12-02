#!/bin/bash -l
# U10 — DADA2 diagnostics for the adopted 225/220 run: quality-score binning, error-model fit, reasons for failed
# merging, and a sensitivity run with an error model that may not rise with quality score. Diagnostic only.
# In: provider-trimmed reads (as U1), U9 outputs (rep-seqs.qza, taxonomy_export/taxonomy.tsv)
# Out: ${READS_DIR}/dada2_diagnostics/ (copy to dada2_diagnostics/ in the project folder, ~MB; read by scripts/05c;
#      not in the repository)
#SBATCH --cpus-per-task=24
#SBATCH --mem=96gb
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err

set -euo pipefail
module purge 2>/dev/null || true
unset PYTHONPATH PYTHONHOME R_LIBS R_LIBS_USER
QENV=${SCRATCH_DIR}/miniconda3/envs/qiime2-amplicon-2024.10   # same env as U9; contains R and DADA2 used by q2-dada2
export PATH=$QENV/bin:$PATH
export LC_ALL=C.UTF-8 LANG=C.UTF-8
export TMPDIR=${TMPDIR:-${SCRATCH_DIR}/tmp}; mkdir -p "$TMPDIR"
Rscript -e 'suppressMessages(library(dada2)); cat("dada2", as.character(packageVersion("dada2")), "\n")'

U9OUT=${READS_DIR}/dada2_225_220
export READS=${READS_DIR}
export OUT=${READS_DIR}/dada2_diagnostics
export THREADS=24
mkdir -p "$OUT"
qiime tools export --input-path "$U9OUT/rep-seqs.qza" --output-path "$OUT/adopted_repseqs"
export REPSEQ_FASTA=$OUT/adopted_repseqs/dna-sequences.fasta
export TAXONOMY_TSV=$U9OUT/taxonomy_export/taxonomy.tsv

Rscript "${SLURM_SUBMIT_DIR:-.}/U10_dada2_diagnostics.R"   # submit from the folder holding both U10 files
rm -rf "$OUT/adopted_repseqs"
exit 0
