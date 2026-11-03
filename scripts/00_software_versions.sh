#!/usr/bin/env bash
# 00 — Collect versions of all software used (QIIME 2 provenance, PICRUSt2 env, R/Python packages).
# Out: results/tables/software_versions.csv | Usage: bash scripts/00_software_versions.sh [fastqc_dir]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
OUT=results/tables/software_versions.csv
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
mkdir -p results/tables
echo "step,software,version,source" > "$OUT"
add() { echo "\"$1\",\"$2\",\"$3\",\"$4\"" >> "$OUT"; }

# ---- QIIME 2 provenance
unzip -q table.qza -d "$TMP/table"; unzip -q taxonomy.qza -d "$TMP/tax"
pv() { grep -rhoE "$1" "$2" | head -1 | sed -E "s/.*[:|] ?'?([0-9][0-9a-z.+]*).*/\1/"; }
add "sequence processing (HPC)" "QIIME 2 (framework / q2cli)" "$(pv 'framework\|qiime2:[0-9.]+' "$TMP/table")" "table.qza provenance"
add "sequence processing (HPC)" "q2-dada2 (DADA2 denoise-paired)" "$(pv 'plugin\|dada2:[0-9.]+' "$TMP/table")" "table.qza provenance"
add "taxonomy (HPC)" "q2-feature-classifier" "$(grep -rhoE "q2-feature-classifier: [0-9.]+" "$TMP/tax" | sort -u | tail -1 | awk '{print $2}')" "taxonomy.qza provenance"
add "taxonomy (HPC)" "scikit-learn (classifier training/classification)" "$(grep -rhoE "scikit-learn: [0-9.]+" "$TMP/tax" | sort -V | tail -1 | awk '{print $2}')" "taxonomy.qza provenance"
add "taxonomy reference" "SILVA SSURef NR99 (QIIME 2 resource built with RESCRIPt)" "138; RESCRIPt $(grep -rhoE "action\|rescript:[^|]+" "$TMP/tax" | head -1 | cut -d: -f2) (QIIME 2 $(grep -rh -B2 -A60 "action: get_silva_data" "$TMP/tax" --include=action.yaml | grep -m1 -oE "framework\|qiime2:[0-9.]+" | cut -d: -f2))" "taxonomy.qza provenance"
cls=$(grep -rh -A12 "action: classify_sklearn" "$TMP/tax" --include=action.yaml | grep -m1 confidence | awk '{print $NF}')
dpar=$(grep -rh -A30 "action: denoise_paired" "$TMP/table" --include=action.yaml | grep -E "trunc_len_f|trunc_len_r|max_ee_f|max_ee_r|trunc_q|chimera_method|pooling_method" | awk '{print $2 $3}' | tr '\n' ' ')
add "parameters" "DADA2 denoise-paired" "$dpar" "table.qza provenance"
add "parameters" "classify-sklearn confidence" "$cls" "taxonomy.qza provenance"

# ---- HPC environment modules (scripts/upstream)
add "read QC (HPC)" "FastQC" "$(grep -ohE 'FastQC/[0-9.]+' scripts/upstream/U4_kraken2_run1_hpc.sh | head -1 | cut -d/ -f2)" "module in U4"
if [ "${1:-}" != "" ] && [ -d "$1" ]; then
  add "read QC (HPC)" "FastQC (reports)" "$(cat "$1"/*/fastqc_data.txt 2>/dev/null | grep -h '^##FastQC' | sort -u | awk '{print $2}' | tr '\n' ' ')" "fastqc_data.txt"
fi
add "classification check (HPC)" "Kraken2" "$(grep -ohE 'Kraken2/[0-9][^ ]*' scripts/upstream/U5_kraken2_run2_hpc.sh | head -1 | cut -d/ -f2)" "module bio/Kraken2 (U4/U5)"
add "classification check (HPC)" "Kraken2 standard database" "build date not recorded" "kraken2-build --standard (U4/U5)"
add "not used for analysis" "Trimmomatic (called without trimming steps)" "$(grep -ohE 'Trimmomatic/[0-9.]+' scripts/upstream/U4_kraken2_run1_hpc.sh | head -1 | cut -d/ -f2)" "module in U4"

# ---- PICRUSt2 environment
E="${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"
for p in picrust2 epa-ng gappa hmmer r-castor biom-format; do
  v=$(ls "$E/conda-meta" 2>/dev/null | grep -E "^${p}-[0-9]" | head -1 | sed -E "s/^${p}-([0-9][0-9.]*).*/\1/")
  add "functional prediction (local)" "$p" "${v:-not found}" "PICRUSt2 conda env"
done

# ---- local R / Python
add "statistics (local)" "R" "$(Rscript -e 'cat(paste(R.version$major, R.version$minor, sep="."))')" "R"
for p in vegan lme4 lmerTest randomForest pROC ALDEx2 DESeq2 apeglm tidyverse ggplot2 patchwork data.table; do
  add "statistics (local)" "R package $p" "$(Rscript -e "cat(as.character(packageVersion('$p')))")" "R"
done
add "manuscript (local)" "Python" "$(python3 -c 'import platform; print(platform.python_version())')" "python3"
add "manuscript (local)" "python-docx / openpyxl" "$(python3 -c 'import importlib.metadata as m; print(m.version("python-docx"), "/", m.version("openpyxl"))')" "python3"
column -s, -t < "$OUT"
