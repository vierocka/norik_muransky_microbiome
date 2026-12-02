#!/usr/bin/env bash
# 01 — Remove mitochondria/chloroplast ASVs and the reagent contaminant (Burkholderia-Caballeronia-Paraburkholderia).
# In: table.qza, rep-seqs.qza, taxonomy | Out: data/asv_table_no_mito_chloro.tsv, data/family_table.tsv, picrust2_input/
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

source "${CONDA_BASE:-$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")}/etc/profile.d/conda.sh"
conda activate "${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"

mkdir -p picrust2_input results/tables
unzip -p table.qza    "*/data/feature-table.biom"  > picrust2_input/feature-table_all.biom
unzip -p rep-seqs.qza "*/data/dna-sequences.fasta" > picrust2_input/dna-sequences_all.fasta

python - data/taxonomy_export/taxonomy.tsv picrust2_input <<'EOF'
import sys, re
from biom import load_table
tax_file, d = sys.argv[1], sys.argv[2]
pat = re.compile(r"mitochondria|chloroplast", re.I)
CONTAM = "g__Burkholderia-Caballeronia-Paraburkholderia"
excl, contam, taxa = set(), set(), {}
with open(tax_file) as fh:
    next(fh)
    for line in fh:
        fid, taxon = line.rstrip("\n").split("\t")[:2]
        taxa[fid] = taxon
        if pat.search(taxon):
            excl.add(fid)
        elif CONTAM in taxon:
            contam.add(fid)
t = load_table(f"{d}/feature-table_all.biom")
tot = t.sum()
ids = t.ids("observation")
removed = sum(t.data(i, axis="observation").sum() for i in ids if i in excl)
removed_c = sum(t.data(i, axis="observation").sum() for i in ids if i in contam)
n_c = sum(i in contam for i in ids)
# Contaminant screen, inspired by the frequency method of decontam (Davis 2018) and by reagent contaminants falling with
# input DNA (Salter 2014): genera whose share falls with library size (Spearman vs log10 reads) and that are high in the
# air swab. Library size is only a proxy for DNA input (decontam uses DNA concentration) and no extraction blanks were
# processed (the PCR no-template controls gave no reads), so the screen is inferential: it flags candidates, it does
# not prove contamination.
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, "scripts"); from taxlabels import fam_label
from collections import defaultdict
def glab(s):
    g = re.search(r"g__([^;]+)", s)
    return f"{fam_label(s, 'unassigned family')} / {g.group(1).strip() if g else 'genus unassigned'}"
smp = list(t.ids()); env_i = [k for k, x in enumerate(smp) if x.split("_")[0] == "1"][0]
skin_i = [k for k in range(len(smp)) if k != env_i]
gen = defaultdict(lambda: np.zeros(len(smp)))
for i in ids:
    if i not in excl:
        gen[glab(taxa[i])] += t.data(i, axis="observation", dense=True)
G = np.array(list(gen.values())); names = list(gen.keys())
lib = G.sum(0); ra = 100 * G / lib
rows_ = []
for k, n in enumerate(names):
    x = ra[k, skin_i]
    if (x > 0.5).sum() > 4:
        r, p = spearmanr(x, np.log10(lib[skin_i]))
        rows_.append((n, x.mean(), ra[k, env_i], r, p))
p_sorted = sorted(range(len(rows_)), key=lambda j: rows_[j][4]); m = len(rows_); padj = [0.0] * m; prev = 1.0
for rank, j in reversed(list(enumerate(p_sorted, 1))):        # Benjamini-Hochberg
    prev = min(prev, rows_[j][4] * m / rank); padj[j] = prev
with open("results/tables/contaminant_screen_genera.csv", "w") as fo:
    fo.write("family_genus,mean_pct_skin,pct_environmental_swab,spearman_rho_vs_log10_library_size,p,p_adj,removed\n")
    for j in sorted(range(m), key=lambda j: rows_[j][3]):
        n, mu, ev, r, p = rows_[j]
        fo.write(f'"{n}",{mu:.4f},{ev:.3f},{r:.4f},{p:.3e},{padj[j]:.3e},{"TRUE" if CONTAM[3:] in n else "FALSE"}\n')
print(f"Contaminant screen: {m} genera -> results/tables/contaminant_screen_genera.csv")
t = t.filter([i for i in ids if i not in excl and i not in contam], axis="observation", inplace=False)
t = t.filter(lambda v, i, md: v.sum() > 0, axis="observation", inplace=False)
with open(f"{d}/feature-table.biom", "w") as fh:
    t.to_json("mitochondria/chloroplast removed", fh)
keep = set(t.ids("observation"))
n_out, write = 0, False
with open(f"{d}/dna-sequences_all.fasta") as fi, open(f"{d}/dna-sequences.fasta", "w") as fo:
    for line in fi:
        if line.startswith(">"):
            write = line[1:].split()[0] in keep
            n_out += write
        if write:
            fo.write(line)
msg = (f"Excluded ASVs (mitochondria/chloroplast in taxonomy): {len(excl)}\n"
       f"Reads removed: {removed:.0f} of {tot:.0f} ({100*removed/tot:.2f}%)\n"
       f"Excluded ASVs (probable reagent contaminant Burkholderia-Caballeronia-Paraburkholderia): {n_c}\n"
       f"Contaminant reads removed: {removed_c:.0f} of {tot:.0f} [{100*removed_c/tot:.2f} pct]\n"
       f"ASVs retained in table: {len(keep)}; sequences written: {n_out}\n"
       f"Samples: {len(t.ids())}\n")
print(msg, end="")
open(f"{d}/filter_summary.txt", "w").write(msg)
open("results/tables/organelle_filter_summary.txt", "w").write(msg)
# removed ASVs (organelles + contaminant): counts and sequences, for the impact evaluation (scripts/01b, 06b)
t_all = load_table(f"{d}/feature-table_all.biom")
rem = [i for i in t_all.ids("observation") if i in excl or i in contam]
with open(f"{d}/removed_asvs_counts.tsv", "w") as fo:
    fo.write("asv\tcategory\t" + "\t".join(t_all.ids()) + "\n")
    for i in rem:
        fo.write(i + "\t" + ("organelle" if i in excl else "contaminant") + "\t" +
                 "\t".join(str(int(v)) for v in t_all.data(i, axis="observation", dense=True)) + "\n")
remset, write = set(rem), False
with open(f"{d}/dna-sequences_all.fasta") as fi, open(f"{d}/removed_asvs.fasta", "w") as fo:
    for line in fi:
        if line.startswith(">"):
            write = line[1:].split()[0] in remset
        if write:
            fo.write(line)
# family-level table (same labels as `qiime taxa collapse --p-level 5`: first five ranks, missing ranks "__")
from collections import defaultdict
import numpy as np
def lab(s):
    L = [x.strip() for x in s.split(";")][:5]
    return ";".join(L + ["__"] * (5 - len(L)))
samples = list(t.ids())
fam = defaultdict(lambda: np.zeros(len(samples)))
for i in t.ids("observation"):
    fam[lab(taxa[i])] += t.data(i, axis="observation", dense=True)
with open("data/family_table.tsv", "w") as fo:
    fo.write("#OTU ID\t" + "\t".join(samples) + "\n")
    for k in sorted(fam):
        fo.write(k + "\t" + "\t".join(str(int(v)) for v in fam[k]) + "\n")
print(f"Family table: {len(fam)} families -> data/family_table.tsv")
EOF
rm -f picrust2_input/feature-table_all.biom picrust2_input/dna-sequences_all.fasta
biom convert -i picrust2_input/feature-table.biom -o data/asv_table_no_mito_chloro.tsv --to-tsv
echo "Done: data/asv_table_no_mito_chloro.tsv"
