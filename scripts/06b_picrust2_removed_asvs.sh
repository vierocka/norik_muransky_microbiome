#!/usr/bin/env bash
# 06b — PICRUSt2 for the removed ASVs (contaminant, organelles) to test their impact on predicted pathways.
# Out: picrust2_removed/ (pathway tables for variants A, B, C; analysed in 07b)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source "${CONDA_BASE:-$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")}/etc/profile.d/conda.sh"
conda activate "${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"
THREADS="${THREADS:-4}"; R=picrust2_removed; mkdir -p "$R"

python - <<'EOF'
import csv
rows = list(csv.reader(open("picrust2_input/removed_asvs_counts.tsv"), delimiter="\t"))
hdr, data = rows[0], rows[1:]
seqs, cur = {}, None
for line in open("picrust2_input/removed_asvs.fasta"):
    if line.startswith(">"): cur = line[1:].split()[0]; seqs[cur] = ""
    else: seqs[cur] += line.strip()
for cat in ("contaminant", "organelle"):
    sel = [r for r in data if r[1] == cat]
    with open(f"picrust2_removed/{cat}_counts.tsv", "w") as fo:
        fo.write("#OTU ID\t" + "\t".join(hdr[2:]) + "\n")
        for r in sel: fo.write(r[0] + "\t" + "\t".join(r[2:]) + "\n")
    with open(f"picrust2_removed/{cat}.fasta", "w") as fo:
        for r in sel: fo.write(f">{r[0]}\n{seqs[r[0]]}\n")
    print(cat, len(sel), "ASVs")
EOF

for C in contaminant organelle; do
  O="$R/$C"; mkdir -p "$O"
  biom convert -i "$R/${C}_counts.tsv" -o "$R/${C}_counts.biom" --table-type="OTU table" --to-hdf5
  place_seqs.py --study_fasta "$R/$C.fasta" --out_tree "$O/bac.tre" --processes "$THREADS" \
      --intermediate "$O/place_seqs" --min_align 0.8 --chunk_size 500 --placement_tool epa-ng
  hsp.py -t "$O/bac.tre" -i 16S -n -p "$THREADS" -o "$O/16S_predicted.tsv.gz"
  hsp.py -t "$O/bac.tre" -i EC    -p "$THREADS" -o "$O/EC_predicted.tsv.gz"
  metagenome_pipeline.py -i "$R/${C}_counts.biom" -m "$O/16S_predicted.tsv.gz" -f "$O/EC_predicted.tsv.gz" \
      --max_nsti 2 -o "$O/EC_metagenome_out" || echo "[WARN] $C: no ASVs passed NSTI <= 2 (no predicted functions)"
done

# combined EC tables (retained + removed) and pathway inference from unstratified EC abundances
python - <<'EOF'
import pandas as pd
rd = lambda f: pd.read_csv(f, sep="\t", index_col=0)
base = rd("picrust2_output/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")
import os
def rd0(f):   # missing output (all ASVs above NSTI 2, or zero counts) -> no predicted functions
    return rd(f) if os.path.exists(f) else pd.DataFrame(0.0, index=base.index[:0], columns=base.columns)
con = rd0("picrust2_removed/contaminant/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")
org = rd0("picrust2_removed/organelle/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")
print("NSTI-filtered removed ASVs with predictions: contaminant %d samples, organelle %d samples" % (con.shape[1], org.shape[1]))
B = base.add(con, fill_value=0); C = B.add(org, fill_value=0)
for k, t in (("A", base), ("B", B), ("C", C)):
    t = t[base.columns].fillna(0); t.index.name = "function"
    t.to_csv(f"picrust2_removed/EC_unstrat_{k}.tsv.gz", sep="\t")
print("EC tables written; contaminant/organelle share of EC abundance: %.2f%% / %.2f%%" %
      (100 * con.values.sum() / C.values.sum(), 100 * org.values.sum() / C.values.sum()))
EOF
for K in A B C; do      # A = retained ASVs only, same (unstratified) route as B and C
  pathway_pipeline.py -i "$R/EC_unstrat_$K.tsv.gz" -o "$R/pathways_$K" -p "$THREADS"
done
echo "Done. Next: Rscript scripts/07b_removed_reads_pathways.R"
