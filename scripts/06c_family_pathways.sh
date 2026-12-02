#!/usr/bin/env bash
# 06c — Per-family pathway contributions: EC contributions summed per family (06c_family_contrib.py, family labels as in
# fam_label), then pathway_pipeline.py (identical to ASV level; checked by 06d). Separate from 06 so that a change of the
# family labels does not require rerunning the PICRUSt2 prediction.
# In: picrust2_output/EC_metagenome_out/pred_metagenome_contrib.tsv.gz (06) | Out: picrust2_output/pathways_out_family/
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source "${CONDA_BASE:-$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")}/etc/profile.d/conda.sh"
conda activate "${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"
THREADS="${THREADS:-4}"; OUT=picrust2_output
python scripts/06c_family_contrib.py
rm -rf "$OUT/pathways_out_family"
pathway_pipeline.py -i "$OUT/EC_metagenome_out/pred_metagenome_contrib_family.tsv.gz" -o "$OUT/pathways_out_family" -p "$THREADS"
