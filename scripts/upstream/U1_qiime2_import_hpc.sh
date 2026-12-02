#!/bin/bash
# U1 — QIIME 2: import provider-trimmed paired-end reads (adapters and primers removed by the provider, cutadapt 4.9).
# Out: demux-paired.qza (quality plots used to choose the DADA2 truncation lengths)
cd  ${SCRATCH_DIR}

${SCRATCH_DIR}/miniconda3/bin/conda env create \
  -n qiime2-amplicon-2024.10 \
  --file qiime2-amplicon-2024.10-py310-linux-conda.yml

source ${SCRATCH_DIR}/miniconda3/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2024.10

cd ${READS_DIR} 

echo -e "sample-id\tforward-absolute-filepath\treverse-absolute-filepath" > manifest.tsv

for r1 in *_R1_001_trimmed.fastq.gz
do
  sample=$(basename "$r1" _R1_001_trimmed.fastq.gz)
  r2="${sample}_R2_001_trimmed.fastq.gz"
  echo -e "${sample}\t$(pwd)/${r1}\t$(pwd)/${r2}" >> manifest.tsv
done

qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.tsv \
  --output-path demux-paired.qza \
  --input-format PairedEndFastqManifestPhred33V2

qiime demux summarize \
  --i-data demux-paired.qza \
  --o-visualization demux-paired.qzv

#### check quality on qiime2 web using demux-paired.qzv and set the parameters ####

