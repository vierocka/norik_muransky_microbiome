#!/usr/bin/env bash
# 06 — PICRUSt2 2.6.3 step by step (EPA-ng placement in chunks of 500, --max_nsti 2, stratified EC output).
# In: picrust2_input/ (script 01) | Out: picrust2_output/ | Usage: THREADS=8 bash scripts/06_picrust2_run.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
PICRUST2_ENV="${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"
THREADS="${THREADS:-4}"
IN="picrust2_input"
OUT="picrust2_output"

source "$CONDA_BASE/etc/profile.d/conda.sh"
if [ ! -d "$PICRUST2_ENV" ]; then
    echo "[INFO] Creating PICRUSt2 environment at $PICRUST2_ENV (~2 GB download) ..."
    conda install -n base -c conda-forge mamba -y --quiet 2>/dev/null || true
    if command -v mamba &>/dev/null; then SOLVER=mamba; else SOLVER=conda; fi
    $SOLVER create --prefix "$PICRUST2_ENV" -c conda-forge -c bioconda picrust2=2.6.3 -y
fi
conda activate "$PICRUST2_ENV"
echo "[INFO] $(picrust2_pipeline.py --version 2>&1 | head -1)"

[ -s "$IN/feature-table.biom" ] || { echo "Run scripts/01_filter_organelles.sh first"; exit 1; }
if [ -d "$OUT" ]; then
    echo "[WARN] $OUT already exists. Remove or rename it to re-run."; exit 0
fi
mkdir -p "$OUT/intermediate"
{
set -x
place_seqs.py --study_fasta "$IN/dna-sequences.fasta" --out_tree "$OUT/bac.tre" --processes "$THREADS" \
    --intermediate "$OUT/intermediate/place_seqs_bac" --min_align 0.8 --chunk_size 500 --placement_tool epa-ng --verbose
hsp.py -t "$OUT/bac.tre" -i 16S -n -p "$THREADS" -o "$OUT/intermediate/16S_predicted.tsv.gz"
hsp.py -t "$OUT/bac.tre" -i EC    -p "$THREADS" -o "$OUT/intermediate/EC_predicted.tsv.gz"
hsp.py -t "$OUT/bac.tre" -i KO    -p "$THREADS" -o "$OUT/intermediate/KO_predicted.tsv.gz"
# Stratified (per-ASV) output only for EC numbers, which are needed for the pathway contributions.
metagenome_pipeline.py -i "$IN/feature-table.biom" -m "$OUT/intermediate/16S_predicted.tsv.gz" \
    -f "$OUT/intermediate/EC_predicted.tsv.gz" --max_nsti 2 --strat_out -o "$OUT/EC_metagenome_out"
metagenome_pipeline.py -i "$IN/feature-table.biom" -m "$OUT/intermediate/16S_predicted.tsv.gz" \
    -f "$OUT/intermediate/KO_predicted.tsv.gz" --max_nsti 2 -o "$OUT/KO_metagenome_out"
pathway_pipeline.py -i "$OUT/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz" -o "$OUT/pathways_unstrat" -p "$THREADS"
# Per-family contributions: EC contributions summed per family (06c), then pathways (identical to ASV level; 06d).
python scripts/06c_family_contrib.py
pathway_pipeline.py -i "$OUT/EC_metagenome_out/pred_metagenome_contrib_family.tsv.gz" -o "$OUT/pathways_out_family" -p "$THREADS"
set +x
} 2>&1 | grep -v 'PerformanceWarning\|func_abun_subset\[' | tee picrust2_run.log

add_descriptions.py -i "$OUT/pathways_unstrat/path_abun_unstrat.tsv.gz" -m METACYC -o "$OUT/pathways_unstrat/path_abun_unstrat_descrip.tsv.gz"
add_descriptions.py -i "$OUT/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz" -m EC -o "$OUT/EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz"
add_descriptions.py -i "$OUT/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz" -m KO -o "$OUT/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz"
echo "Done. Next: Rscript scripts/07_picrust2_analysis.R"
