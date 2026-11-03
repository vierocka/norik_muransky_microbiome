#!/usr/bin/env python3
# In-silico check of the 341F/805R primers and V3–V4 vs full-length species resolution on RefSeq 16S type sequences.
# In: NCBI RefSeq (cached in data/refseq_16S.fasta); Out: results/tables/primer_mismatch_check.csv, species_pair_differences.csv
import csv, itertools, os, subprocess, tempfile, time, urllib.request

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
FWD, REV = "CCTACGGGNGGCWGCAG", "GACTACHVGGGTATCTAATCC"          # 341F / 805R (Klindworth 2013)
ACC = {  # RefSeq 16S rRNA records of type strains (NCBI "sequence from type material"); checked against headers below
    "Corynebacterium glutamicum": "NR_074663.1", "Corynebacterium pseudotuberculosis": "NR_115562.1",
    "Corynebacterium ulcerans": "NR_029292.1", "Corynebacterium diphtheriae": "NR_037079.1",
    "Staphylococcus aureus": "NR_118997.2", "Staphylococcus epidermidis": "NR_113957.1",
    "Staphylococcus pseudintermedius": "NR_042284.1", "Staphylococcus equorum": "NR_027520.1",
    "Staphylococcus xylosus": "NR_036907.1", "Mammaliicoccus sciuri": "NR_025520.1",
    "Macrococcoides caseolyticum": "NR_119262.1", "Deinococcus radiodurans": "NR_026401.1",
    "Streptococcus equi": "NR_116010.1", "Streptococcus equi subsp. zooepidemicus": "NR_116011.1",
    "Pseudomonas aeruginosa": "NR_117678.1", "Moraxella bovis": "NR_028668.1", "Micrococcus luteus": "NR_075062.2",
    "Rhodococcus (subgen. Prescottella) equi": "NR_041910.1", "Dermatophilus congolensis": "NR_041990.1",
    "Escherichia coli": "NR_114042.1", "Bifidobacterium longum": "NR_044691.2", "Paracoccus denitrificans": "NR_119264.1",
    "Pirellula staleyi": "NR_074521.1", "Gemmata obscuriglobus": "NR_118911.1",
    "Cutibacterium acnes": "NR_040847.1", "Chlamydia psittaci": "NR_036864.2",
    "Methanobrevibacter smithii": "NR_074235.1", "Methanosarcina mazei": "NR_118787.1",
}
LABEL = {"Streptococcus equi": "Streptococcus equi subsp. equi"}   # ATCC 33398 = type strain of the species and of subsp. equi
GROUPS = {"Staphylococcus": [k for k in ACC if k.startswith(("Staphylococcus", "Mammaliicoccus"))],
          "Streptococcus": [k for k in ACC if k.startswith("Streptococcus")],
          "Corynebacterium": [k for k in ACC if k.startswith("Corynebacterium")]}
IUP = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC", B="CGT", D="AGT", H="ACT",
           V="ACG", N="ACGT")
rc = lambda p: p[::-1].translate(str.maketrans("ACGTRYSWKMBVDHN", "TGCAYRSWMKVBHDN"))

# download once, then reuse the cached FASTA
CACHE = "data/refseq_16S.fasta"
if not os.path.exists(CACHE):
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
           + ",".join(ACC.values()))
    open(CACHE, "w").write(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "primer-check"})).read().decode())
seq, head, cur = {}, {}, None
for line in open(CACHE):
    if line.startswith(">"):
        cur = line[1:].split()[0]; seq[cur] = ""; head[cur] = line[1:].strip()
    elif cur:
        seq[cur] += line.strip().upper()
for name, a in ACC.items():   # identity check: exact name in header, no other subspecies
    h = head[a]
    sub = h.split("subsp. ")[1].split()[0] if "subsp. " in h else None
    if not h.split(" ", 1)[1].startswith(name) or (sub and "subsp. " + sub not in name):
        raise SystemExit(f"record does not match taxon: {name} -> {h}")
STRAIN = {LABEL.get(n, n): head[a].split(" 16S")[0].split(n, 1)[-1].strip() for n, a in ACC.items()}
S = {LABEL.get(n, n): seq[a] for n, a in ACC.items()}
ACC = {LABEL.get(n, n): a for n, a in ACC.items()}
GROUPS = {g: [LABEL.get(n, n) for n in v] for g, v in GROUPS.items()}

def best(s, p):  # best binding position and mismatch positions (counted from the primer's 3' end)
    hits = []
    for i in range(len(s) - len(p) + 1):
        mm = [j for j, (c, q) in enumerate(zip(s[i:i + len(p)], p)) if c not in IUP[q]]
        hits.append((len(mm), i, mm))
    return min(hits)

rows, ins = [], {}
for name, s in S.items():
    nf, i_f, mf = best(s, FWD); nr, i_r, mr = best(s, rc(REV))
    ins[name] = (i_f + len(FWD), i_r)                       # insert between primers (sequence coordinates)
    rows.append({"taxon": name, "accession": ACC[name], "strain": STRAIN.get(name, ""),
                 "341F_mismatches": nf, "341F_pos_from_3prime": ";".join(str(len(FWD) - j) for j in mf),
                 "805R_mismatches": nr, "805R_pos_from_3prime": ";".join(str(j + 1) for j in mr),
                 "insert_nt": i_r - i_f - len(FWD)})
os.makedirs("results/tables", exist_ok=True)
with open("results/tables/primer_mismatch_check.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

out = []
for g, names in GROUPS.items():   # align each genus with MAFFT; count differences over shared columns
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as t:
        t.write("".join(f">{n.replace(' ', '_')}\n{S[n]}\n" for n in names))
    aln, k = {}, None
    for line in subprocess.run(["mafft", "--quiet", "--auto", t.name], capture_output=True, text=True).stdout.split("\n"):
        if line.startswith(">"):
            k = line[1:].replace("_", " "); aln[k] = ""
        elif k:
            aln[k] += line.upper()
    os.unlink(t.name)
    col = {n: [c for c, x in enumerate(aln[n]) if x != "-"] for n in names}
    lo = max(col[n][ins[n][0]] for n in names); hi = min(col[n][ins[n][1] - 1] for n in names)
    for a, b in itertools.combinations(names, 2):
        both = [c for c in range(len(aln[a])) if aln[a][c] != "-" and aln[b][c] != "-"]
        out.append({"genus": g, "taxon_1": a, "taxon_2": b,
                    "diff_full_length": sum(aln[a][c] != aln[b][c] for c in both), "aligned_full_length": len(both),
                    "diff_V3V4_insert": sum(aln[a][c] != aln[b][c] for c in range(lo, hi + 1)
                                            if aln[a][c] != "-" or aln[b][c] != "-")})
with open("results/tables/species_pair_differences.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=out[0].keys()); w.writeheader(); w.writerows(out)

# share of reads (96 mare swabs) with a named SILVA species label
tax = {r["Feature ID"]: r["Taxon"] for r in csv.DictReader(open("data/taxonomy_export/taxonomy.tsv"), delimiter="\t")}
named = lambda t: "s__" in t and not any(x in t.split("s__")[-1].lower() for x in ("uncultured", "metagenome", "unidentified", "sp."))
lines = [l.rstrip("\n").split("\t") for l in open("data/asv_table_no_mito_chloro.tsv") if not l.startswith("# C")]
keep = [i for i, h in enumerate(lines[0]) if i > 0 and "-" in h]          # mare swabs are named mare-site
tot = sp = 0.0
for r in lines[1:]:
    n = sum(float(r[i]) for i in keep); tot += n; sp += n * named(tax.get(r[0], ""))
with open("results/tables/species_label_share.csv", "w") as f:
    f.write(f"reads_total,reads_named_species,pct_named_species\n{tot:.0f},{sp:.0f},{100 * sp / tot:.1f}\n")
print(f"named species label: {100 * sp / tot:.1f} % of reads")
print("written: results/tables/primer_mismatch_check.csv, species_pair_differences.csv, species_label_share.csv")
