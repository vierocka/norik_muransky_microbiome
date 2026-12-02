#!/bin/bash
# U3 — QIIME 2: remove mitochondria/chloroplast, collapse to family and genus, export TSV tables and taxonomy.
# Its outputs are not used downstream: the files used come from U9
# (data/taxonomy_export/taxonomy.tsv) and scripts/01_filter_organelles.sh (data/family_table.tsv, ASV table).
qiime taxa filter-table \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-exclude mitochondria,chloroplast \
  --o-filtered-table table_no_mito.qza
  
qiime taxa filter-seqs \
  --i-sequences rep-seqs.qza \
  --i-taxonomy taxonomy.qza \
  --p-exclude mitochondria,chloroplast \
  --o-filtered-sequences rep-seqs_no_mito.qza
  
qiime taxa barplot \
  --i-table table_no_mito.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file manifest.tsv \
  --o-visualization taxa-bar-plots_no_mito.qzv
  
qiime tools export \
  --input-path table_no_mito.qza \
  --output-path exported_no_mito
  
biom convert \
  -i exported_no_mito/feature-table.biom \
  -o exported_no_mito/asv_table.tsv \
  --to-tsv
  
qiime tools export \
  --input-path taxonomy.qza \
  --output-path taxonomy_export


qiime taxa collapse \
  --i-table table_no_mito.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table genus_table.qza
 
qiime taxa collapse \
  --i-table table_no_mito.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 5 \
  --o-collapsed-table family_table.qza
  
qiime tools export \
  --input-path genus_table.qza \
  --output-path genus_export
  
biom convert \
  -i genus_export/feature-table.biom \
  -o genus_export/genus_table.tsv \
  --to-tsv
