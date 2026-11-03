#!/usr/bin/env python3
"""06c — Family-level pathway contributions: EC contributions summed per family, then pathway_pipeline.py.
Exact because contributions are linear in EC abundances (verified by 06d) | Out: EC_metagenome_out/pred_metagenome_contrib_family.tsv.gz"""
import gzip, re, sys, pandas as pd
tax = pd.read_csv("data/taxonomy_export/taxonomy.tsv", sep="\t", index_col=0)["Taxon"]
def fam(t):
    m = re.search(r"f__([^;]+)", t); return m.group(1).strip() if m else "Unassigned"
famof = tax.map(fam).to_dict()
src = "picrust2_output/EC_metagenome_out/pred_metagenome_contrib.tsv.gz"
parts, abun = [], []
for ch in pd.read_csv(src, sep="\t", chunksize=5_000_000,
                      usecols=["sample", "function", "taxon", "taxon_abun", "taxon_rel_abun",
                               "taxon_function_abun", "taxon_rel_function_abun"]):
    ch["family"] = ch["taxon"].map(famof).fillna("Unassigned")
    parts.append(ch.groupby(["sample", "function", "family"], as_index=False)[["taxon_function_abun", "taxon_rel_function_abun"]].sum())
    abun.append(ch[["sample", "taxon", "family", "taxon_abun", "taxon_rel_abun"]].drop_duplicates(["sample", "taxon"]))
    print("chunk", len(parts), flush=True)
f = pd.concat(parts).groupby(["sample", "function", "family"], as_index=False).sum()
a = pd.concat(abun).drop_duplicates(["sample", "taxon"]).groupby(["sample", "family"], as_index=False)[["taxon_abun", "taxon_rel_abun"]].sum()
f = f.merge(a, on=["sample", "family"], how="left")
f["genome_function_count"] = f["taxon_function_abun"] / f["taxon_abun"]
tot = f.groupby(["sample", "function"])["taxon_function_abun"].transform("sum")
f["norm_taxon_function_contrib"] = f["taxon_function_abun"] / tot
f = f.rename(columns={"family": "taxon"})[["sample", "function", "taxon", "taxon_abun", "taxon_rel_abun", "genome_function_count",
                                           "taxon_function_abun", "taxon_rel_function_abun", "norm_taxon_function_contrib"]]
out = "picrust2_output/EC_metagenome_out/pred_metagenome_contrib_family.tsv.gz"
f.to_csv(out, sep="\t", index=False, compression="gzip")
print("written", out, f.shape, "families:", f["taxon"].nunique())
