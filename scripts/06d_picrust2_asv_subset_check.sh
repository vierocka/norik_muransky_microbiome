#!/usr/bin/env bash
# 06d — Check of the family-level contribution shortcut (06c): ASV-level contributions on 8 swabs, summed per family.
# Out: picrust2_output/asv_subset_check/, results/tables/picrust2_family_vs_asv_check.csv
cd "$(dirname "$0")/.."; source "${CONDA_BASE:-$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")}/etc/profile.d/conda.sh"; conda activate "${PICRUST2_ENV:-$HOME/Desktop/SW/picrust2-env}"
O=picrust2_output/asv_subset_check; rm -rf $O; mkdir -p $O
S="2-1_S34 3-2_S43 4-3_S52 5-4_S61 6-5_S70 7-6_S79 8-7_S88 9-8_S97"
echo "START $(date)"
zcat picrust2_output/EC_metagenome_out/pred_metagenome_contrib.tsv.gz | awk -v s="$S" 'BEGIN{n=split(s,a," ");for(i=1;i<=n;i++)k[a[i]]=1} NR==1||($1 in k)' | gzip > $O/contrib_subset.tsv.gz
echo "subset rows: $(zcat $O/contrib_subset.tsv.gz | wc -l)"
pathway_pipeline.py -i $O/contrib_subset.tsv.gz -o $O/pathways -p 1; echo "pathway_pipeline rc=$?"
python3 - <<'PY'
import re, pandas as pd, numpy as np
O="picrust2_output/asv_subset_check"
tax=pd.read_csv("data/taxonomy_export/taxonomy.tsv",sep="\t",index_col=0)["Taxon"]
import sys; sys.path.insert(0, "scripts"); from taxlabels import fam_label
fam=tax.map(fam_label).to_dict()
a=pd.read_csv(f"{O}/pathways/path_abun_contrib.tsv.gz",sep="\t")
a["family"]=a["taxon"].map(fam).fillna("Unassigned")
a=a.groupby(["sample","function","family"],as_index=False)["taxon_function_abun"].sum()
s=set(a["sample"])
b=pd.concat(c[c["sample"].isin(s)] for c in pd.read_csv("picrust2_output/pathways_out_family/path_abun_contrib.tsv.gz",sep="\t",chunksize=2_000_000,usecols=["sample","function","taxon","taxon_function_abun"])).rename(columns={"taxon":"family"})
m=a.merge(b,on=["sample","function","family"],how="outer",suffixes=("_asv","_family")).fillna(0)
d=(m.taxon_function_abun_asv-m.taxon_function_abun_family).abs()
rel=d/np.maximum(m[["taxon_function_abun_asv","taxon_function_abun_family"]].max(axis=1),1e-12)
ua=pd.read_csv(f"{O}/pathways/path_abun_unstrat.tsv.gz",sep="\t",index_col=0); uf=pd.read_csv("picrust2_output/pathways_out_family/path_abun_unstrat.tsv.gz",sep="\t",index_col=0)[ua.columns]
uf=uf.reindex(ua.index.union(uf.index)).fillna(0); ua=ua.reindex(uf.index).fillna(0)
res=pd.DataFrame({"check":["sample-pathway-family rows compared","rows only in ASV run","rows only in family run","max abs difference","max relative difference","rows with relative difference >1e-6","Pearson r (family totals)","unstratified pathways: max abs difference","unstratified pathways: pathways present in only one run"],
 "value":[len(m),int(((m.taxon_function_abun_family==0)&(m.taxon_function_abun_asv>0)).sum()),int(((m.taxon_function_abun_asv==0)&(m.taxon_function_abun_family>0)).sum()),d.max(),rel.max(),int((rel>1e-6).sum()),np.corrcoef(m.taxon_function_abun_asv,m.taxon_function_abun_family)[0,1],(ua-uf).abs().values.max(),int(((ua>0)!=(uf>0)).any(axis=1).sum())]})
res.to_csv(f"{O}/family_vs_asv_comparison.csv",index=False); res.to_csv("results/tables/picrust2_family_vs_asv_check.csv",index=False); print(res.to_string(index=False))
PY
echo "END rc=$? $(date)"
