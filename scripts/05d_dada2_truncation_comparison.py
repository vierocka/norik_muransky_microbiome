#!/usr/bin/env python3
"""05d - FigS3_dada2_truncation (Fig. S5 in the manuscript) and summary table: DADA2 truncation settings. Compare the two DADA2 runs of the Norik skin 16S data (V3-V4, 341F/805R, NovaSeq 2x250, provider-trimmed reads).
run A: --p-trunc-len-f 220 --p-trunc-len-r 210 (U2; merged length limited to 220+210-12 = 418 nt)
run B: --p-trunc-len-f 225 --p-trunc-len-r 220 (U9; limit 433 nt) - adopted 2026-11-03
Inputs: A = ../dada2_truncation_comparison/dada2_220_210_run.tar.gz (first run, archived outside the repository; unpacked
        to a temporary folder); B = table/rep-seqs/denoising-stats/taxonomy .qza of this repository.
Outputs: results/tables/dada2_truncation_summary.csv, dada2_truncation_families.csv, dada2_truncation_lengths.csv,
         results/figures/FigS3_dada2_truncation.(tiff|png|pdf)
Notes: family abundances are computed from the raw DADA2 tables with only mitochondria/chloroplast removed (no
contaminant filter), so that the two runs are compared under identical rules."""
import io, os, re, sys, zipfile, tarfile, tempfile
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
HERE = os.path.join(REPO, "results", "tables"); FIG = os.path.join(REPO, "results", "figures")
_tmp = tempfile.TemporaryDirectory()
with tarfile.open(os.path.join(REPO, "..", "dada2_truncation_comparison", "dada2_220_210_run.tar.gz")) as tf:
    tf.extractall(_tmp.name, members=[m for m in tf.getmembers() if re.search(r"/(table|rep-seqs|denoising-stats|taxonomy)\.qza$", m.name)])
A = os.path.dirname(next(os.path.join(d, f) for d, _, fs in os.walk(_tmp.name) for f in fs if f == "denoising-stats.qza"))
B = REPO

def qza_file(qza, pattern):
    z = zipfile.ZipFile(qza); n = [x for x in z.namelist() if re.search(pattern, x)][0]; return z.read(n)

def stats(d):
    t = qza_file(os.path.join(d, "denoising-stats.qza"), r"data/stats\.tsv$").decode()
    df = pd.read_csv(io.StringIO(t), sep="\t", comment=None, skiprows=[1], index_col=0)
    return df

def lengths(d):
    fa = qza_file(os.path.join(d, "rep-seqs.qza"), r"dna-sequences\.fasta$").decode().split(">")[1:]
    return pd.Series({x.split("\n", 1)[0].split()[0]: len(x.split("\n", 1)[1].replace("\n", "")) for x in fa})

def table(d):
    import h5py
    raw = qza_file(os.path.join(d, "table.qza"), r"feature-table\.biom$")
    f = h5py.File(io.BytesIO(raw), "r")
    obs = [x.decode() for x in f["observation/ids"][:]]; smp = [x.decode() for x in f["sample/ids"][:]]
    from scipy.sparse import csr_matrix
    m = csr_matrix((f["observation/matrix/data"][:], f["observation/matrix/indices"][:], f["observation/matrix/indptr"][:]),
                   shape=(len(obs), len(smp)))
    return pd.DataFrame(m.toarray(), index=obs, columns=smp)

def taxonomy(d):
    t = qza_file(os.path.join(d, "taxonomy.qza"), r"data/taxonomy\.tsv$").decode()
    return pd.read_csv(io.StringIO(t), sep="\t", index_col=0)["Taxon"]

res = {}
for tag, d in (("220_210", A), ("225_220", B)):
    st, L, tb, tx = stats(d), lengths(d), table(d), taxonomy(d)
    keep = ~tx.reindex(tb.index).str.contains("mitochondria|chloroplast", case=False, na=False)
    tb = tb[keep.values]
    res[tag] = dict(st=st, L=L, tb=tb, tx=tx)

# per-sample merge statistics
rows = []
for tag, r in res.items():
    st = r["st"].copy(); st["run"] = tag
    st["pct_merged_of_denoised"] = 100 * st["merged"] / st["denoised"]
    rows.append(st.reset_index())
ms = pd.concat(rows)
skin = lambda df: df[~df["sample-id"].str.startswith("1_")]
summ = []
for tag, r in res.items():
    s = skin(ms[ms.run == tag]); L = r["L"]; ra = r["tb"]
    summ.append(dict(run=tag, max_merged_length_nt=int(tag.split("_")[0]) + int(tag.split("_")[1]) - 12,
                     median_pct_passed_filter=s["percentage of input passed filter"].median(),
                     median_pct_input_merged=s["percentage of input merged"].median(),
                     iqr_pct_input_merged=f'{s["percentage of input merged"].quantile(.25):.1f}-{s["percentage of input merged"].quantile(.75):.1f}',
                     median_pct_merged_of_denoised=s["pct_merged_of_denoised"].median(),
                     median_nonchimeric_reads_skin=s["non-chimeric"].median(), n_asv=len(L),
                     asv_len_min=L.min(), asv_len_median=L.median(), asv_len_max=L.max(), n_asv_gt_418=(L > 418).sum()))
pd.DataFrame(summ).to_csv(os.path.join(HERE, "dada2_truncation_summary.csv"), index=False)

# ASV length distribution weighted by reads
bins = list(range(380, 440, 2))
ld = []
for tag, r in res.items():
    w = r["tb"].sum(1); L = r["L"].reindex(w.index)
    h, _ = np.histogram(L, bins=bins, weights=w); ld.append(pd.Series(100 * h / w.sum(), index=bins[:-1], name=tag))
ld = pd.concat(ld, axis=1); ld.index.name = "length_bin_start_nt"; ld.to_csv(os.path.join(HERE, "dada2_truncation_lengths.csv"))

# family / genus shifts (mean relative abundance over the 96 skin swabs)
def level(r, lv):
    lab = r["tx"].reindex(r["tb"].index).str.extract(rf"{lv}__([^;]+)")[0].str.strip().fillna("unassigned")
    tb = r["tb"][[c for c in r["tb"].columns if not c.startswith("1_")]]
    ra = 100 * tb / tb.sum(); g = ra.groupby(lab.values).sum()
    return g.mean(1), r["L"].reindex(r["tb"].index).groupby(lab.values).median()
for lv, fn, n in (("f", "dada2_truncation_families.csv", None),):
    a, la = level(res["220_210"], lv); b, lb = level(res["225_220"], lv)
    df = pd.DataFrame({"mean_pct_220_210": a, "mean_pct_225_220": b, "median_ASV_length_225_220": lb}).fillna(0)
    df["difference_pct_points"] = df.mean_pct_225_220 - df.mean_pct_220_210
    df = df.sort_values("mean_pct_225_220", ascending=False)
    (df.head(n) if n else df).round(4).to_csv(os.path.join(HERE, fn))

# figure
LAB = {"220_210": "220/210 nt (first run)", "225_220": "225/220 nt (adopted)"}; COL = {"220_210": "#b2182b", "225_220": "#2166ac"}
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))   # >= 1200 px high at 300 dpi (BMC minimum 1500 x 1200)
for tag, c in COL.items():
    s = skin(ms[ms.run == tag]); ax[0].hist(s["percentage of input merged"], bins=range(0, 101, 5), alpha=.6, color=c, label=LAB[tag])
    ax[1].bar(ld.index + (0 if tag == "220_210" else 1), ld[tag], width=1, color=c, alpha=.8, label=LAB[tag])
ax[0].set(xlabel="% of input read pairs merged (per skin swab)", ylabel="swabs"); ax[0].legend(title="truncation, forward/reverse", fontsize=8, title_fontsize=8)
for x, c in ((418, COL["220_210"]), (433, COL["225_220"])): ax[1].axvline(x, color=c, ls="--", lw=1)
ax[1].set(xlabel="ASV length (nt); dashed: maximum mergeable length", ylabel="% of reads"); ax[1].legend(fontsize=8, loc="upper left")
fs = pd.read_csv(os.path.join(HERE, "dada2_truncation_families.csv"), index_col=0).head(12)
y = np.arange(len(fs)); ax[2].barh(y - .2, fs.mean_pct_220_210, .4, color=COL["220_210"], label=LAB["220_210"])
ax[2].barh(y + .2, fs.mean_pct_225_220, .4, color=COL["225_220"], label=LAB["225_220"]); ax[2].set_yticks(y, fs.index, fontsize=8)
ax[2].invert_yaxis(); ax[2].set(xlabel="mean relative abundance (%)"); ax[2].legend(fontsize=8)
for a, l in zip(ax, "ABC"): a.set_title(l, loc="left", fontweight="bold")
plt.tight_layout()
for ext, kw in (("png", dict(dpi=300)), ("pdf", {}), ("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"}))):
    plt.savefig(os.path.join(FIG, f"FigS3_dada2_truncation.{ext}"), **kw)
print(pd.DataFrame(summ).T)
