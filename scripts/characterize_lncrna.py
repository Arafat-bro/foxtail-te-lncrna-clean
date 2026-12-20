#!/usr/bin/env python3
"""Characterize Stage A broader/TE/non-TE lncRNAs + cis-proximity. Local only."""
import re, bisect, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

BASE = os.path.expanduser(".")
OUT = os.path.join(BASE, "runs/final-merge/prep")
FIG = os.path.join(OUT, "figures"); os.makedirs(FIG, exist_ok=True)
# Arial not installed locally; Liberation Sans is metric-compatible substitute.
avail = {f.name for f in font_manager.fontManager.ttflist}
FONT = "Arial" if "Arial" in avail else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 9, "axes.linewidth": 0.8})
print("font used:", FONT)

CHR = {f"NC_02845{i}.1": r for i, r in enumerate(
    ["I","II","III","IV","V","VI","VII","VIII","IX"])}
def chrom(c): return CHR.get(c, "Unplaced")

def parse_gtf(path):
    tx = {}
    for line in open(path):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        m = dict(re.findall(r'(\w+) "([^"]+)"', f[8]))
        tid, gid = m.get("transcript_id"), m.get("gene_id")
        if not tid: continue
        d = tx.setdefault(tid, dict(transcript_id=tid, gene_id=gid, chrom=f[0],
            strand=f[6], start=int(f[3]), end=int(f[4]), exon_len=0, n_exons=0))
        d["start"] = min(d["start"], int(f[3])); d["end"] = max(d["end"], int(f[4]))
        if f[2] == "exon":
            d["exon_len"] += int(f[4]) - int(f[3]) + 1; d["n_exons"] += 1
    return pd.DataFrame(tx.values())

broader = parse_gtf(f"{BASE}/runs/final-merge/stageA_output/lncrna/lncrna_cpc2_feelnc.gtf")
te = parse_gtf(f"{BASE}/runs/final-merge/stageA_output/te/te_lncrna_cpc2feelnc.gtf")
telist = pd.read_csv(f"{BASE}/runs/final-merge/stageA_output/te/te_lncrna_list_cpc2feelnc.tsv", sep="\t")
broader = broader.merge(telist[["transcript_id","te_overlap_bp","te_fraction"]],
                        on="transcript_id", how="left")
broader["set"] = np.where(broader.transcript_id.isin(set(te.transcript_id)), "TE-lncRNA", "non-TE lncRNA")
broader["chromosome"] = broader.chrom.map(chrom)
broader["span_bp"] = broader.end - broader.start + 1
assert len(broader) == 2090 and (broader.set == "TE-lncRNA").sum() == 334, (len(broader), broader.set.value_counts())
broader.to_csv(f"{OUT}/lncrna_characterization.tsv", sep="\t", index=False)

rows = []
for name, d in [("broader", broader), ("TE-lncRNA", broader[broader.set=="TE-lncRNA"]),
                ("non-TE lncRNA", broader[broader.set=="non-TE lncRNA"])]:
    rows.append(dict(set=name, transcripts=len(d), genes=d.gene_id.nunique(),
        exon_len_median=d.exon_len.median(), exon_len_mean=round(d.exon_len.mean(),1),
        exon_len_q1=d.exon_len.quantile(.25), exon_len_q3=d.exon_len.quantile(.75),
        exon_len_min=d.exon_len.min(), exon_len_max=d.exon_len.max(),
        exons_median=d.n_exons.median(), exons_mean=round(d.n_exons.mean(),2),
        monoexonic=int((d.n_exons==1).sum()), span_median=d.span_bp.median(),
        te_frac_median=round(d.te_fraction.median(),3)))
summary = pd.DataFrame(rows); summary.to_csv(f"{OUT}/lncrna_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))

order = ["I","II","III","IV","V","VI","VII","VIII","IX","Unplaced"]
chr_tab = pd.crosstab(broader.chromosome, broader.set).reindex(order).fillna(0).astype(int)
chr_tab["broader_total"] = chr_tab.sum(axis=1)
chr_tab["TE_pct_of_chr"] = (100*chr_tab.get("TE-lncRNA",0)/chr_tab.broader_total).round(1)
chr_tab.to_csv(f"{OUT}/chromosome_distribution.tsv", sep="\t")
print(chr_tab.to_string())

# TE fraction distribution
bins = [-0.001,0,0.1,0.25,0.5,0.75,0.9,0.9999,1.0]
labels = ["0","(0,0.1]","(0.1,0.25]","(0.25,0.5]","(0.5,0.75]","(0.75,0.9]","(0.9,1)","1.0"]
frac = pd.cut(broader.te_fraction, bins=bins, labels=labels).value_counts().reindex(labels)
frac.rename_axis("te_fraction_bin").reset_index(name="transcripts").to_csv(
    f"{OUT}/te_fraction_distribution.tsv", sep="\t", index=False)
print(frac.to_string())

def save(fig, name):
    for ext in ("png","tiff"):
        fig.savefig(f"{FIG}/{name}.{ext}", dpi=600, bbox_inches="tight")
    plt.close(fig)

# Fig1 length + exons
fig, ax = plt.subplots(1, 2, figsize=(7, 3))
for s, c in [("TE-lncRNA","#c0392b"), ("non-TE lncRNA","#2471a3")]:
    d = broader[broader.set==s]
    ax[0].hist(np.log10(d.exon_len), bins=30, alpha=.65, label=f"{s} (n={len(d)})", color=c)
ax[0].set_xlabel("log10 spliced transcript length (bp)"); ax[0].set_ylabel("Transcripts"); ax[0].legend(frameon=False)
ex = pd.crosstab(broader.n_exons.clip(upper=8), broader.set, normalize="columns")*100
ex = ex[["TE-lncRNA","non-TE lncRNA"]]
ex.plot(kind="bar", ax=ax[1], color=["#c0392b","#2471a3"], width=.8)
ax[1].set_xlabel("Exons per transcript (8 = 8+)"); ax[1].set_ylabel("% of set"); ax[1].legend(frameon=False)
for a in ax: a.spines[["top","right"]].set_visible(False)
save(fig, "fig1_length_exons")

# Fig2 chromosome
fig, ax = plt.subplots(figsize=(7, 3.2))
x = np.arange(len(order))
ax.bar(x, chr_tab["non-TE lncRNA"], label="non-TE lncRNA", color="#2471a3")
ax.bar(x, chr_tab["TE-lncRNA"], bottom=chr_tab["non-TE lncRNA"], label="TE-lncRNA", color="#c0392b")
ax.set_xticks(x, order); ax.set_xlabel("Chromosome"); ax.set_ylabel("Transcripts"); ax.legend(frameon=False)
ax.spines[["top","right"]].set_visible(False); save(fig, "fig2_chromosome_distribution")

# Fig3 TE fraction
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.bar(labels, frac.values, color=["#2471a3"]*4 + ["#c0392b"]*4)
ax.axvline(3.5, color="k", ls="--", lw=0.8)
ax.set_xlabel("TE fraction of spliced length"); ax.set_ylabel("Transcripts")
ax.spines[["top","right"]].set_visible(False); save(fig, "fig3_te_fraction")
print("figures done")

# ---- Cis-proximity: TE-lncRNA loci vs nearest NCBI protein-coding gene ----
REF = f"{BASE}/runs/chunk2/outputs/refs/Setaria_italica.v2.2.clean.gff"
genes = {}
for line in open(REF):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "gene" or "gene_biotype=protein_coding" not in f[8]: continue
    attrs = dict(p.split("=",1) for p in f[8].split(";") if "=" in p)
    genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], attrs.get("Name","")))
for c in genes: genes[c].sort()
print("protein-coding genes:", sum(len(v) for v in genes.values()))

def nearest(chrom_, start, end, strand):
    """Nearest protein-coding gene; distance 0 if overlapping. Strand-aware fields."""
    gl = genes.get(chrom_, [])
    if not gl: return None
    starts = [g[0] for g in gl]
    i = bisect.bisect_right(starts, end)
    cand = gl[max(0,i-6):i+6]
    best = None
    for gs, ge, gstrand, name in cand:
        if ge < start: dist, pos = start - ge - 1, "upstream_of_lncRNA" if strand=="+" else "downstream_of_lncRNA"
        elif gs > end: dist, pos = gs - end - 1, "downstream_of_lncRNA" if strand=="+" else "upstream_of_lncRNA"
        else: dist, pos = 0, "overlapping"
        if best is None or dist < best[0]:
            best = (dist, name, gs, ge, gstrand, pos)
    return best

cis = []
for _, r in broader[broader.set=="TE-lncRNA"].iterrows():
    b = nearest(r.chrom, r.start, r.end, r.strand) or (np.nan, "", np.nan, np.nan, "", "no_pc_gene_on_scaffold")
    cis.append(dict(transcript_id=r.transcript_id, gene_id=r.gene_id, chromosome=r.chromosome,
        chrom_accession=r.chrom, start=r.start, end=r.end, strand=r.strand,
        te_fraction=r.te_fraction, nearest_pc_gene=b[1], nearest_pc_start=b[2],
        nearest_pc_end=b[3], nearest_pc_strand=b[4], distance_bp=b[0],
        relative_position=b[5], same_strand=(b[4]==r.strand),
        within_10kb=b[0]<=10000, within_50kb=b[0]<=50000, within_100kb=b[0]<=100000))
cis = pd.DataFrame(cis).sort_values("distance_bp")
cis.to_csv(f"{OUT}/cis_proximity_te_lncrna.tsv", sep="\t", index=False)
print(cis[["within_10kb","within_50kb","within_100kb","same_strand"]].sum().to_string())
print("median distance bp:", cis.distance_bp.median(), "overlapping:", int((cis.distance_bp==0).sum()))
print(cis.head(10).to_string(index=False))
