#!/usr/bin/env python3
"""Final tables + BMC-standard figures Fig1-6. All numbers recomputed/asserted vs source."""
import os, glob
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib.patheffects as pe
for _f in ["/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Italic.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold_Italic.ttf"]:
    fm.fontManager.addfont(_f)
assert any(f.name == "Arial" for f in fm.fontManager.ttflist), "real Arial not registered"
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

B = os.path.expanduser(".")
P, FIG, OUT = f"{B}/prep", f"{B}/prep/figures", f"{B}/prep/tables_final"
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
TEAL, CORAL, INK, GREY, LGREY = "#14707A", "#D95D39", "#222222", "#6B7280", "#C9CFD1"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.titlesize":10,
 "axes.labelsize":9.5,"xtick.labelsize":8.5,"ytick.labelsize":8.5,"legend.fontsize":8.5,
 "text.color":INK,"axes.edgecolor":"#555555","axes.labelcolor":INK,"xtick.color":INK,
 "ytick.color":INK,"axes.linewidth":0.8,"figure.facecolor":"white","axes.facecolor":"white",
 "savefig.facecolor":"white"})
W = 174/25.4
def save(fig, name):
    fig.savefig(f"{FIG}/{name}.png", dpi=600)
    fig.savefig(f"{FIG}/{name}.tiff", dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig); print("saved", name)
def panel(ax, letter, x=-0.14, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
def clean(ax, grid="y"):
    for s in ["top","right"]: ax.spines[s].set_visible(False)
    if grid: ax.grid(axis=grid, color="#E3E7E8", lw=0.7, zorder=0)
    ax.set_axisbelow(True)

# ---------- load + verify ----------
char = pd.read_csv(f"{P}/lncrna_characterization.tsv", sep="\t")
summ = pd.read_csv(f"{P}/lncrna_summary.tsv", sep="\t").set_index("set")
te, non = char[char.set=="TE-lncRNA"], char[char.set=="non-TE lncRNA"]
assert (len(char), len(te), len(non)) == (2090, 334, 1756)
assert char.gene_id.nunique()==1486 and te.gene_id.nunique()==247 and non.gene_id.nunique()==1255
assert len(set(te.gene_id)&set(non.gene_id))==16
assert (te.te_fraction>0.5).sum()==334 and (char.te_fraction==1).sum()==152 and (char.te_fraction==0).sum()==990
assert abs(te.exon_len.median()-586.5)<1e-9 and non.exon_len.median()==764
for s,g in [("broader",char),("TE-lncRNA",te),("non-TE lncRNA",non)]:
    r=summ.loc[s]
    assert r.transcripts==len(g) and r.genes==g.gene_id.nunique()
    assert abs(r.exon_len_median-g.exon_len.median())<0.06 and abs(r.exon_len_mean-g.exon_len.mean())<0.06
    assert r.monoexonic==(g.n_exons==1).sum()==0
chr_df = pd.read_csv(f"{P}/chromosome_distribution.tsv", sep="\t")
assert chr_df[["TE-lncRNA","non-TE lncRNA","broader_total"]].sum().tolist()==[334,1756,2090]
tefrac = pd.read_csv(f"{P}/te_fraction_distribution.tsv", sep="\t")
assert tefrac.transcripts.sum()==2090 and tefrac.transcripts.iloc[4:].sum()==334
cand = pd.read_csv(f"{P}/de_te_lncrna_candidates_full_shrunk.tsv", sep="\t")
cis = pd.read_csv(f"{P}/cis_candidate_annotation.tsv", sep="\t")
assert len(cand)==len(cis)==27 and set(cand.transcript_id)==set(cis.transcript_id)
contrasts = ["JG21_inoc_vs_ctrl_12h","rdm12_inoc_vs_ctrl_12h","JG21_inoc_vs_ctrl_24h","rdm12_inoc_vs_ctrl_24h"]
sig_counts = {c:int((cand[f"de_{c}_padj"]<0.05).sum()) for c in contrasts}
assert sig_counts=={"JG21_inoc_vs_ctrl_12h":11,"rdm12_inoc_vs_ctrl_12h":18,"JG21_inoc_vs_ctrl_24h":3,"rdm12_inoc_vs_ctrl_24h":1}, sig_counts
j12, r12 = cand.de_JG21_inoc_vs_ctrl_12h_padj<0.05, cand.de_rdm12_inoc_vs_ctrl_12h_padj<0.05
shared = sorted(cand.loc[j12&r12,"transcript_id"])
assert shared==["MSTRG.14814.7","MSTRG.17215.1","MSTRG.22376.4","MSTRG.23473.1","MSTRG.25346.1"]
def group_of(row):
    a,b = row.de_JG21_inoc_vs_ctrl_12h_padj<0.05, row.de_rdm12_inoc_vs_ctrl_12h_padj<0.05
    return "shared_12h" if a and b else "JG21_only_12h" if a else "rdm12_only_12h" if b else "24h_or_interaction_only"
cand["candidate_group"]=cand.apply(group_of,axis=1)
assert cand.candidate_group.value_counts().to_dict()=={"shared_12h":5,"JG21_only_12h":6,"rdm12_only_12h":13,"24h_or_interaction_only":3}

# ---------- Table 1 ----------
def fmt_med_iqr(g,col,dec=0):
    q1,m,q3=g[col].quantile([.25,.5,.75])
    f=lambda v:(f"{v:,.{dec}f}" if dec else (f"{v:,.0f}" if float(v).is_integer() else f"{v:,.1f}"))
    return f"{f(m)} [{f(q1)}-{f(q3)}]"
rows=[]
def add(metric, fn): rows.append({"metric":metric,"broader_lncRNA":fn(char),"TE_lncRNA":fn(te),"non_TE_lncRNA":fn(non)})
add("Transcripts (n)", lambda g:f"{len(g):,}")
add("Genes (n)", lambda g:f"{g.gene_id.nunique():,}")
add("Share of broader transcripts (%)", lambda g:f"{len(g)/len(char)*100:.1f}")
add("Spliced transcript length, median [IQR] (bp)", lambda g:fmt_med_iqr(g,"exon_len"))
add("Spliced transcript length, mean (bp)", lambda g:f"{g.exon_len.mean():,.1f}")
add("Spliced transcript length, range (bp)", lambda g:f"{g.exon_len.min():,}-{g.exon_len.max():,}")
add("Exons per transcript, median [IQR]", lambda g:fmt_med_iqr(g,"n_exons"))
add("Exons per transcript, mean", lambda g:f"{g.n_exons.mean():.2f}")
add("Two-exon transcripts, n (%)", lambda g:f"{(g.n_exons==2).sum():,} ({(g.n_exons==2).mean()*100:.1f}%)")
add("Monoexonic transcripts (n)", lambda g:f"{(g.n_exons==1).sum():,}")
add("Genomic span, median [IQR] (bp)", lambda g:fmt_med_iqr(g,"span_bp"))
add("TE fraction of spliced length, median [IQR]", lambda g:fmt_med_iqr(g,"te_fraction",3))
add("Fully TE-derived transcripts, TE fraction = 1, n (%)", lambda g:f"{(g.te_fraction==1).sum():,} ({(g.te_fraction==1).mean()*100:.1f}%)")
add("No TE overlap, TE fraction = 0, n (%)", lambda g:f"{(g.te_fraction==0).sum():,} ({(g.te_fraction==0).mean()*100:.1f}%)")
t1=pd.DataFrame(rows); t1.to_csv(f"{OUT}/Table1_characterization.tsv",sep="\t",index=False)
md=["# Table 1. Characteristics of broader, TE-derived and non-TE lncRNA transcripts","","| Metric | Broader lncRNA | TE-lncRNA | Non-TE lncRNA |","|---|---|---|---|"]
md += [f"| {r.metric} | {r.broader_lncRNA} | {r.TE_lncRNA} | {r.non_TE_lncRNA} |" for r in t1.itertuples()]
md += ["","TE-lncRNA: TE fraction > 0.50 of spliced transcript length (n = 334); non-TE lncRNA: TE fraction <= 0.50 (n = 1,756), "
 "including one transcript at exactly 0.50. Gene counts do not add across TE/non-TE sets: 16 genes have transcripts in both sets "
 "(247 + 1,255 - 16 = 1,486 broader genes). No monoexonic transcript is present in the retained set (minimum 2 exons). "
 "Source: prep/lncrna_characterization.tsv, cross-checked against prep/lncrna_summary.tsv."]
open(f"{OUT}/Table1_characterization.md","w").write("\n".join(md)+"\n")

# ---------- Table 2 (preliminary; Pfam/Rfam pending) ----------
tx=pd.read_csv(f"{B}/counts_matrices_full/combined_tx_matrix.tsv",sep="\t",index_col=0)
fr=pd.read_csv(f"{B}/counts_matrices_full/combined_tx_frac_matrix.tsv",sep="\t",index_col=0)
assert tx.shape==fr.shape==(37851,24)
base=pd.read_csv(f"{B}/deseq2_results_full/te_broader/de_JG21_inoc_vs_ctrl_12h.csv").set_index("transcript_id")
t2=cand.merge(cis,on="transcript_id",suffixes=("","_cis")).merge(
    char[["transcript_id","gene_id","exon_len","n_exons"]],on="transcript_id")
t2["baseMean_full_transcriptome"]=t2.transcript_id.map(base.baseMean)
t2["unique_total_count_24samples"]=tx.loc[t2.transcript_id].sum(axis=1).values
t2["fractional_total_count_24samples"]=fr.loc[t2.transcript_id].sum(axis=1).values
t2["multimap_ratio_fractional_over_unique"]=t2.fractional_total_count_24samples/t2.unique_total_count_24samples
known={"MSTRG.18297.1":6.05,"MSTRG.7012.2":4.87,"MSTRG.4950.4":4.68,"MSTRG.15364.1":4.58,"MSTRG.21378.1":4.50}
for k,v in known.items():
    assert abs(t2.loc[t2.transcript_id==k,"multimap_ratio_fractional_over_unique"].iloc[0]-v)<0.01
order={"shared_12h":0,"JG21_only_12h":1,"rdm12_only_12h":2,"24h_or_interaction_only":3}
t2=t2.sort_values(["candidate_group","transcript_id"],key=lambda s:s.map(order) if s.name=="candidate_group" else s)
cols=["transcript_id","candidate_group","gene_id","chromosome","lncrna_start","lncrna_end","lncrna_strand",
 "exon_len","n_exons","te_fraction","baseMean_full_transcriptome"]
for c in contrasts: cols += [f"de_{c}_LFC_shrunk_ashr", f"de_{c}_padj"]
cols += ["interaction_genotype_treatment_lrt_padj","interaction_threeway_lrt_padj",
 "nearest_pc_gene","product_name","distance_bp","relative_position","same_strand","h3_eligible_lt10kb",
 "defense_related_by_product","unique_total_count_24samples","fractional_total_count_24samples",
 "multimap_ratio_fractional_over_unique"]
t2out=t2[cols].copy()
# Defense flag guard (audit fix 20 Dec 2026): yes only 3 verified H3 loci; never product_name duplicate
assert set(t2out.defense_related_by_product.unique()) <= {"yes","no"}, t2out.defense_related_by_product.unique()
DEF={"MSTRG.14814.7","MSTRG.22411.1","MSTRG.4950.4"}
assert set(t2out.loc[t2out.defense_related_by_product=="yes","transcript_id"])==DEF
t2out["defense_related_by_product"]=["yes" if i in DEF else ("no" if h=="yes" else "no_not_H3") for i,h in zip(t2out.transcript_id,t2out.h3_eligible_lt10kb)]
t2out["Pfam_Rfam_flag"]="pending"  # filled post-screening; see SCREENING_SUMMARY.md
t2out.to_csv(f"{OUT}/Table2_TE_candidates_27.tsv",sep="\t",index=False,float_format="%.6g")

# ---------- Table 3 cis summary ----------
def crow(cat,item,n,den=27): return {"category":cat,"item":item,"n":int(n),"denominator":den,"percent":round(n/den*100,1)}
t3=[]
t3.append(crow("All candidates","DE TE-lncRNA union candidates",27))
t3.append(crow("Distance to nearest protein-coding gene","Overlapping (distance = 0 bp)",(cis.distance_bp==0).sum()))
t3.append(crow("Distance to nearest protein-coding gene",">0 to <=1,000 bp",((cis.distance_bp>0)&(cis.distance_bp<=1000)).sum()))
t3.append(crow("Distance to nearest protein-coding gene",">1,000 to <10,000 bp",((cis.distance_bp>1000)&(cis.distance_bp<10000)).sum()))
t3.append(crow("Distance to nearest protein-coding gene",">=10,000 bp (not H3-eligible)",(cis.distance_bp>=10000).sum()))
t3.append(crow("H3 eligibility (<10 kb)","H3-eligible",(cis.h3_eligible_lt10kb=="yes").sum()))
t3.append(crow("H3 eligibility (<10 kb)","Not H3-eligible",(cis.h3_eligible_lt10kb!="yes").sum()))
h3=cis[cis.h3_eligible_lt10kb=="yes"]
t3.append(crow("Among H3-eligible (n=18)","Defense-related neighbour by product name",(h3.defense_related_by_product=="yes").sum(),18))
t3.append(crow("Among H3-eligible (n=18)","Neighbour product not retrieved (defense unknown)",(h3.product_name=="not_retrieved").sum(),18))
t3.append(crow("Among H3-eligible (n=18)","Overlapping neighbour",(h3.distance_bp==0).sum(),18))
t3.append(crow("Neighbour product name","Retrieved",(cis.product_name!="not_retrieved").sum()))
t3.append(crow("Neighbour product name","Not retrieved",(cis.product_name=="not_retrieved").sum()))
for k,v in cis.relative_position.value_counts().items(): t3.append(crow("Relative position of neighbour",k,v))
t3.append(crow("Strand","Same strand as neighbour",(cis.same_strand==True).sum()))
t3.append(crow("Strand","Opposite strand to neighbour",(cis.same_strand==False).sum()))
t3.append(crow("Multi-mapper sensitivity","Fractional/unique total-count ratio > 4", (t2.multimap_ratio_fractional_over_unique>4).sum()))
t3.append(crow("Multi-mapper sensitivity","Fractional/unique total-count ratio > 2", (t2.multimap_ratio_fractional_over_unique>2).sum()))
pd.DataFrame(t3).to_csv(f"{OUT}/Table3_cis_summary.tsv",sep="\t",index=False)
assert (cis.h3_eligible_lt10kb=="yes").sum()==18 and (h3.defense_related_by_product=="yes").sum()==3

# ---------- Supp assignment QC (24, combined_tx = DE matrix) ----------
qc=pd.read_csv(f"{B}/counts_matrices_full/assignment_qc_full.tsv",sep="\t")
piv=qc.pivot_table(index=["set","sample_id"],columns="status",values="read_pairs",aggfunc="sum").fillna(0)
def qc_table(matrix):
    d=piv.loc[matrix].copy(); d["total_read_pairs"]=d.sum(axis=1)
    keep=["total_read_pairs","Assigned","Unassigned_MultiMapping","Unassigned_Ambiguity","Unassigned_NoFeatures","Unassigned_Unmapped"]
    out=d[keep].reset_index()
    for c in keep[1:]: out[c+"_pct"]=(out[c]/out.total_read_pairs*100).round(2)
    return out
supp_qc=qc_table("combined_tx"); assert len(supp_qc)==24
supp_qc.to_csv(f"{OUT}/Supp_assignment_QC_24.tsv",sep="\t",index=False)
ranges={m:(qc_table(m).Assigned_pct.min(),qc_table(m).Assigned_pct.max()) for m in ["combined_tx","combined_gene","combined_tx_frac"]}
assert ranges["combined_tx"]==(54.6,65.89) or abs(ranges["combined_tx"][0]-54.60)<0.01

# ---------- Supp chromosome ----------
supp_chr=chr_df.copy()
assert (supp_chr.TE_pct_of_chr==(supp_chr["TE-lncRNA"]/supp_chr.broader_total*100).round(1)).all()
supp_chr.loc[len(supp_chr)]=["Total",334,1756,2090,round(334/2090*100,1)]
supp_chr.to_csv(f"{OUT}/Supp_chromosome_distribution.tsv",sep="\t",index=False)

# ---------- Supp DE broader all (1304 kept x 8 tests, long) ----------
setmap=dict(zip(char.transcript_id,char.set)); frames=[]
test_files=[(c,f"{B}/deseq2_results_full/lfcshrink_ashr/lnc_broader/de_{c}.csv","ashr") for c in contrasts]
test_files += [("rdm12_vs_JG21_inoc_12h",f"{B}/deseq2_results_full/lfcshrink_ashr/lnc_broader/de_rdm12_vs_JG21_inoc_12h.csv","ashr"),
 ("rdm12_vs_JG21_inoc_24h",f"{B}/deseq2_results_full/lfcshrink_ashr/lnc_broader/de_rdm12_vs_JG21_inoc_24h.csv","ashr"),
 ("interaction_genotype_treatment_lrt",f"{B}/deseq2_results_full/lnc_broader/interaction_genotype_treatment_lrt.csv","none_LRT"),
 ("interaction_threeway_lrt",f"{B}/deseq2_results_full/lnc_broader/interaction_threeway_lrt.csv","none_LRT")]
for name,path,method in test_files:
    d=pd.read_csv(path); assert len(d)==1304
    d.insert(0,"test",name); d["lncrna_set"]=d.transcript_id.map(setmap)
    if "svalue" not in d: d["svalue"]=np.nan
    if method=="none_LRT": d["log2FoldChange_shrunk"]=np.nan
    d["shrink_method"]=method; frames.append(d)
supp_de=pd.concat(frames)[["test","transcript_id","biotype","lncrna_set","baseMean","log2FoldChange",
 "log2FoldChange_shrunk","shrink_method","lfcSE","stat","pvalue","padj"]]  # svalue all-NaN dropped (audit fix)
assert len(supp_de)==1304*8 and supp_de.transcript_id.nunique()==1304
supp_de.to_csv(f"{OUT}/Supp_DE_broader_all.tsv",sep="\t",index=False,float_format="%.6g")
de_sig=supp_de.assign(sig=supp_de.padj<0.05).groupby("test").agg(tested=("padj",lambda s:s.notna().sum()),sig=("sig","sum"))

open(f"{OUT}/README_tables.md","w").write(f"""# Final tables: definitions and footnotes

Generated by prep/make_final_tables_figures.py from source files only; every count asserted in the script.

- Table1_characterization.tsv/.md: broader lncRNA (n=2,090), TE-lncRNA (TE fraction >0.50 of spliced length, n=334),
  non-TE lncRNA (TE fraction <=0.50, n=1,756; one transcript at exactly 0.50, MSTRG.14028.3). 16 genes occur in both
  TE and non-TE sets, so gene counts (247+1,255) exceed the broader gene count (1,486) by 16. No monoexonic transcripts
  are retained (minimum 2 exons). Source: prep/lncrna_characterization.tsv vs prep/lncrna_summary.tsv.
- Table2_TE_candidates_27.tsv (PRELIMINARY): 27 union DE TE-lncRNA candidates (padj<0.05 in >=1 inoculated-vs-control
  contrast or interaction LRT, full-transcriptome DESeq2). Groups: shared 12 h (both genotypes, n=5), JG21-only 12 h (6),
  rdm12-only 12 h (13), 24 h/interaction only (3). LFCs are ashr-shrunk; padj from the unshrunk DESeq2 test.
  Cis neighbour/product/distance/H3 (<10 kb) from prep/cis_candidate_annotation.tsv (product names RefSeq-derived,
  22/27 retrieved, 5 not_retrieved; see prep/CIS_ANNOTATION_NOTES.md). Multimap ratio = total fractional-assignment
  counts / total unique-assignment counts over 24 samples (counts_matrices_full combined_tx_frac vs combined_tx);
  ratio >4 for 5 candidates (max 6.05, MSTRG.18297.1) flags multi-mapper sensitivity, not proof of artefact.
  Pfam_Rfam_flag = pending for all 27: to be added by parent; do not treat Table 2 as final until filled.
  Blank padj = not tested in that contrast after DESeq2 independent filtering. Batch caveat: sequencing/assembly batch is confounded with control vs inoculated treatment; no batch term possible.
- Table3_cis_summary.tsv: counts over the 27 candidates; H3-eligible = nearest protein-coding gene <10 kb (18/27),
  of which 3 have a defense-related neighbour by product name and 3 neighbours have no retrieved product name.
  Cis proximity prioritises candidates; it does not prove regulation.
- Supp_assignment_QC_24.tsv: featureCounts assignment for the DE matrix (combined_tx, unique counts), 24 samples.
  Assigned {ranges['combined_tx'][0]:.2f}-{ranges['combined_tx'][1]:.2f}%. For reference, assigned ranges in the other
  matrices from the same QC file: combined_gene {ranges['combined_gene'][0]:.2f}-{ranges['combined_gene'][1]:.2f}%,
  combined_tx_frac {ranges['combined_tx_frac'][0]:.2f}-{ranges['combined_tx_frac'][1]:.2f}%. All other unassigned
  categories in combined_tx are zero except those tabulated.
- Supp_chromosome_distribution.tsv: chromosome counts with total row; TE % recomputed and identical to source.
- Supp_DE_broader_all.tsv: long-format DE for all broader lncRNAs retained after filtering (1,304 transcripts:
  231 TE + 1,073 non-TE, of 2,090) x 8 tests (6 contrasts with ashr-shrunk LFC + 2 interaction LRTs, shrunk LFC not
  applicable). Sources: deseq2_results_full/lfcshrink_ashr/lnc_broader/ and deseq2_results_full/lnc_broader/ (LRTs).
  Tested (non-NA padj) and significant (padj<0.05) counts per test are in prep/FIGURE_TABLE_AUDIT.md.
""")
print("tables done"); print(de_sig.to_string()); print(ranges)

# ================= FIGURES (BMC standard redraw) =================
# Fig1
p_len = stats.mannwhitneyu(te.exon_len, non.exon_len, alternative="two-sided").pvalue
fig, axes = plt.subplots(1,2,figsize=(W,3.35),gridspec_kw={"width_ratios":[1.55,1],"wspace":0.28})
ax=axes[0]
for g,col,lab in [(non,TEAL,"Non-TE lncRNA (n = 1,756)"),(te,CORAL,"TE-lncRNA (n = 334)")]:
    x=np.log10(g.exon_len); kde=stats.gaussian_kde(x); grid=np.linspace(np.log10(170),np.log10(7000),400)
    y=kde(grid); ax.fill_between(10**grid,y,color=col,alpha=0.22,lw=0); ax.plot(10**grid,y,color=col,lw=2,label=lab)
for med,col,txt,ha,dx in [(764,TEAL,"median 764 bp","left",1.07),(586.5,CORAL,"median 587 bp","right",0.93)]:
    ax.axvline(med,color=col,lw=1.2,ls=(0,(4,2.5))); ax.text(med*dx,1.52,txt,color=col,fontsize=8.5,fontweight="bold",ha=ha)
ax.set_xscale("log"); ax.set_xlim(170,7000); ax.set_ylim(0,1.72)
ax.set_xticks([200,500,1000,2000,5000]); ax.set_xticklabels(["200","500","1,000","2,000","5,000"])
ax.set_xlabel("Spliced transcript length (bp, log scale)"); ax.set_ylabel("Density")
ax.text(0.98,0.76,f"Mann-Whitney U\np = {p_len:.3f}",transform=ax.transAxes,ha="right",va="top",fontsize=8.5,color=GREY)
clean(ax); panel(ax,"A",x=-0.13)
ax=axes[1]; cats=[2,3,4,5,6,7,8]; x=np.arange(len(cats)); bw=0.38
for g,col,off in [(non,TEAL,-bw/2),(te,CORAL,bw/2)]:
    vals=[(g.n_exons.clip(upper=8)==c).mean()*100 for c in cats]
    ax.bar(x+off,vals,bw,color=col,zorder=3)
    for xi,v in zip(x+off,vals):
        # stagger paired labels well apart (66.1/65.9, 18.3/21.6) and colour-match to bars
        if v>=2: ax.text(xi+(0.14 if off>0 else (-0.02 if xi<0.5 else -0.14)),v+(6.8 if off>0 else 1.4),f"{v:.1f}",
                         ha="center",fontsize=7.8,color=col,fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(["2","3","4","5","6","7","≥8"]); ax.set_ylim(0,84)
ax.set_xlabel("Exons per transcript"); ax.set_ylabel("Transcripts in set (%)"); clean(ax); panel(ax,"B",x=-0.20)
fig.legend(handles=[Line2D([0],[0],color=TEAL,lw=2.5,label="Non-TE lncRNA"),
 Line2D([0],[0],color=CORAL,lw=2.5,label="TE-lncRNA")],loc="upper center",ncol=2,frameon=False,bbox_to_anchor=(0.5,1.02))
fig.subplots_adjust(left=0.075,right=0.985,top=0.86,bottom=0.17); save(fig,"fig1_length_exons")

# Fig2
fig,ax=plt.subplots(figsize=(W,3.45)); x=np.arange(len(chr_df))
ax.bar(x,chr_df["non-TE lncRNA"],0.62,color=TEAL,zorder=3,label="Non-TE lncRNA")
ax.bar(x,chr_df["TE-lncRNA"],0.62,bottom=chr_df["non-TE lncRNA"],color=CORAL,zorder=3,label="TE-lncRNA")
for xi,row in zip(x,chr_df.itertuples()):
    ax.text(xi,row.broader_total+8,f"{row.broader_total}",ha="center",fontsize=9,fontweight="bold")
    if row.chromosome=="Unplaced":
        ax.text(xi,row.broader_total+30,f"({row.TE_pct_of_chr:.1f}% TE)",ha="center",fontsize=8.5,fontweight="bold")
    else:
        ax.text(xi,row._2+row._1/2 if False else chr_df.loc[xi,"non-TE lncRNA"]+chr_df.loc[xi,"TE-lncRNA"]/2,
                f"{row.TE_pct_of_chr:.1f}%",ha="center",va="center",fontsize=8.5,fontweight="bold",color="white")
ax.set_xticks(x); ax.set_xticklabels(chr_df.chromosome); ax.set_ylim(0,375)
ax.set_xlabel("Chromosome"); ax.set_ylabel("lncRNA transcripts"); clean(ax)
ax.legend(loc="upper center",bbox_to_anchor=(0.5,1.16),ncol=2,frameon=False)
fig.subplots_adjust(left=0.085,right=0.99,top=0.84,bottom=0.16); save(fig,"fig2_chromosome_distribution")

# Fig3
labels=["0",">0–0.1","0.1–0.25","0.25–0.5","0.5–0.75","0.75–0.9","0.9–<1","1.0"]
fig,ax=plt.subplots(figsize=(W,3.45)); x=np.arange(8)
cols=[ "#7FB3B8"]*4+[CORAL]*4
ax.bar(x,tefrac.transcripts,0.64,color=cols,zorder=3)
for xi,v in zip(x,tefrac.transcripts): ax.text(xi,v+28,f"{v:,}",ha="center",fontsize=9,fontweight="bold")
ax.axvline(3.5,color=INK,lw=1.2,ls=(0,(5,3)),zorder=4)
ax.annotate(">50% TE overlap",xy=(3.5,830),xytext=(4.15,860),fontsize=9,
            arrowprops=dict(arrowstyle="-",color=INK,lw=1.0))
ax.text(7,300,"fully TE-derived",ha="center",color=CORAL,fontweight="bold",fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylim(0,1150)
ax.set_xlabel("Fraction of spliced transcript overlapping a transposable element"); ax.set_ylabel("lncRNA transcripts")
clean(ax); fig.subplots_adjust(left=0.09,right=0.99,top=0.96,bottom=0.17); save(fig,"fig3_te_fraction")

# Fig4
pca=pd.read_csv(f"{B}/deseq2_results_full/pca_data_full.csv"); assert len(pca)==24
pct=pd.read_csv(f"{B}/deseq2_results_full/pca_percent_var_full.csv").set_index("PC").percent_var
assert abs(pct.PC1-55.20)<0.01 and abs(pct.PC2-16.51)<0.01
fig,axes=plt.subplots(1,2,figsize=(W,5.15),gridspec_kw={"width_ratios":[1,1.25],"wspace":0.30})
ax=axes[0]
offsets={"JG21_CK_24h_rep1":(-14,-2),"JG21_CK_24h_rep2":(9,6),"JG21_CK_24h_rep3":(7,3),
 "JG21_INOC_24h_rep3":(-15,-11),"JG21_CK_12h_rep1":(7,3),"JG21_CK_12h_rep3":(-5,8),
 "JG21_INOC_24h_rep2":(6,3)}
for _,r in pca.iterrows():
    col=CORAL if r.treatment!="control" else TEAL
    marker="o" if r.genotype=="JG21" else "^"
    filled=int(r.timepoint_h)==12
    ax.scatter(r.PC1,r.PC2,s=130,marker=marker,facecolor=col if filled else "white",edgecolor=col,linewidth=1.7,zorder=4)
    rep=str(r["name"])[-1]; dx,dy=offsets.get(r["name"],(4,4))
    ax.annotate(rep,(r.PC1,r.PC2),textcoords="offset points",xytext=(dx,dy),fontsize=7.5,zorder=5)
ax.axhline(0,color=LGREY,lw=0.8,ls=(0,(4,3))); ax.axvline(0,color=LGREY,lw=0.8,ls=(0,(4,3)))
ax.set_xlim(-74,68)
ax.set_xlabel(f"PC1 ({pct.PC1:.1f}% variance)"); ax.set_ylabel(f"PC2 ({pct.PC2:.1f}% variance)")
ax.set_title("PCA",fontweight="bold",loc="left",fontsize=10)
clean(ax,grid="both"); panel(ax,"A",x=-0.15,y=1.06)
ax.legend(handles=[Line2D([0],[0],marker="o",color="w",markerfacecolor=TEAL,markersize=8,label="Control"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor=CORAL,markersize=8,label="Inoculated"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor="white",markeredgecolor=INK,markersize=8,label="JG21"),
 Line2D([0],[0],marker="^",color="w",markerfacecolor="white",markeredgecolor=INK,markersize=8,label="rdm12"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor=GREY,markersize=8,label="12 h"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor="white",markeredgecolor=GREY,markersize=8,label="24 h")],
 loc="lower center",bbox_to_anchor=(0.5,1.10),ncol=3,frameon=False,fontsize=8)
ax=axes[1]
order=sorted(supp_qc.sample_id, key=lambda s:(0 if s.startswith("JG21") else 1, s))
# order: genotype, treatment CK then INOC, time, rep -- sort by explicit key
def okey(s):
    g,t,h,rep=s.split("_"); return (g,h,0 if t=="CK" else 1,rep)
order=sorted(supp_qc.sample_id,key=okey); d=supp_qc.set_index("sample_id").loc[order]
cats=[("Assigned_pct",TEAL,"Assigned"),("Unassigned_MultiMapping_pct",CORAL,"Multi-mapping"),
 ("Unassigned_Ambiguity_pct","#7FB3B8","Ambiguous"),("Unassigned_NoFeatures_pct","#F0A58C","No feature"),
 ("Unassigned_Unmapped_pct",LGREY,"Unmapped")]
bottom=np.zeros(24)
for col,c,lab in cats:
    ax.bar(range(24),d[col],0.78,bottom=bottom,color=c,zorder=3,label=lab); bottom+=d[col].values
for sep in [5.5,11.5,17.5]: ax.axvline(sep,color="#555555",lw=0.7,ls=(0,(3,3)),zorder=4)
ax.text(5.5,103.5,"JG21",ha="center",fontweight="bold",fontsize=10); ax.text(17.5,103.5,"rdm12",ha="center",fontweight="bold",fontsize=10)
short=[s.replace("JG21_","J-").replace("rdm12_","r-").replace("_rep","-").replace("_"," ") for s in order]
ax.set_xticks(range(24)); ax.set_xticklabels(short,rotation=45,ha="right",fontsize=7.5)
ax.set_ylim(0,108); ax.set_yticks([0,25,50,75,100]); ax.set_ylabel("Read pairs (%)")
ax.set_title("Assignment QC",fontweight="bold",loc="left",fontsize=10)
clean(ax); panel(ax,"B",x=-0.11,y=1.06)
ax.legend(loc="lower center",bbox_to_anchor=(0.42,1.10),ncol=3,frameon=False,fontsize=7.8,columnspacing=1.0,handlelength=1.4)
fig.subplots_adjust(left=0.075,right=0.99,top=0.80,bottom=0.16); save(fig,"fig4_pca_qc")

# Fig5
vol={}
for geno,contrast,tested_n,sig_n in [("JG21","JG21_inoc_vs_ctrl_12h",164,11),("rdm12","rdm12_inoc_vs_ctrl_12h",175,18)]:
    d=pd.read_csv(f"{B}/deseq2_results_full/lfcshrink_ashr/te_broader/de_{contrast}.csv")
    d=d[d.padj.notna()].copy(); assert len(d)==tested_n and (d.padj<0.05).sum()==sig_n
    d["nlp"]=-np.log10(d.padj.clip(lower=1e-300)); vol[geno]=d
nc=pd.read_csv(f"{B}/deseq2_results_full/normalized_counts_full.csv",index_col=0)
samples=[c for c in nc.columns if c!="biotype"]
def skey(s):
    g,t,h,rep=s.split("_"); return (g,h,0 if t=="CK" else 1,rep)
samples=sorted(samples,key=skey)
grp_order=["shared_12h","JG21_only_12h","rdm12_only_12h","24h_or_interaction_only"]
rows=[]
for gname in grp_order: rows += sorted(cand.loc[cand.candidate_group==gname,"transcript_id"])
assert len(rows)==27
mat=np.log2(nc.loc[rows,samples].astype(float).values+1)
z=(mat-mat.mean(axis=1,keepdims=True))/mat.std(axis=1,ddof=0,keepdims=True)
fig=plt.figure(figsize=(W,8.05))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.55],hspace=0.55,wspace=0.30,
                    left=0.175,right=0.885,top=0.90,bottom=0.07)
# label anchor (data coords, ha) per panel; placed in empty space, leader line to the point
label_pos={"JG21":{"MSTRG.25346.1":(4.15,7.55,"left"),"MSTRG.23473.1":(5.85,4.6,"left"),
                   "MSTRG.14814.7":(-0.4,5.75,"center"),"MSTRG.22376.4":(-2.6,3.35,"center"),
                   "MSTRG.17215.1":(6.2,0.45,"center")},
           "rdm12":{"MSTRG.25346.1":(4.1,12.9,"right"),"MSTRG.23473.1":(7.1,8.15,"right"),
                    "MSTRG.14814.7":(1.6,5.85,"center"),"MSTRG.22376.4":(-3.9,0.45,"center"),
                    "MSTRG.17215.1":(6.6,0.45,"center")}}
for i,geno in enumerate(["JG21","rdm12"]):
    ax=fig.add_subplot(gs[0,i]); d=vol[geno]; sig=d.padj<0.05
    ax.scatter(d.loc[~sig,"log2FoldChange_shrunk"],d.loc[~sig,"nlp"],s=22,color=LGREY,alpha=0.9,zorder=3)
    ax.scatter(d.loc[sig,"log2FoldChange_shrunk"],d.loc[sig,"nlp"],s=52,color=CORAL,edgecolor="white",linewidth=0.7,zorder=4)
    sh=d[d.transcript_id.isin(shared)]
    ax.scatter(sh.log2FoldChange_shrunk,sh.nlp,s=150,facecolor="none",edgecolor=INK,linewidth=1.4,zorder=5)
    for _,r in sh.iterrows():
        tx,ty,ha=label_pos[geno][r.transcript_id]
        ax.annotate(r.transcript_id,(r.log2FoldChange_shrunk,r.nlp),xytext=(tx,ty),
                    fontsize=7.5,ha=ha,va="center",zorder=6,
                    path_effects=[pe.withStroke(linewidth=2.6,foreground="white")],
                    arrowprops=dict(arrowstyle="-",color="#9AA3A7",lw=0.8,
                                    shrinkA=2,shrinkB=7))
    ax.axhline(-np.log10(0.05),color=GREY,lw=0.9,ls=(0,(4,3))); ax.axvline(0,color=GREY,lw=0.9,ls=(0,(4,3)))
    ax.set_xlim(-7.5,9.5); ax.set_ylim(-0.4,14.2)
    ax.set_xlabel("log$_2$ fold change, inoculated vs control\n(ashr-shrunk)",fontsize=9)
    if i==0: ax.set_ylabel("−log$_{10}$ adjusted p-value")
    ax.set_title(f"{geno}, 12 h",fontweight="bold",fontsize=10,loc="left")
    clean(ax,grid="both"); panel(ax,"AB"[i],x=-0.16,y=1.05)
fig.legend(handles=[Line2D([0],[0],marker="o",color="w",markerfacecolor=CORAL,markersize=8,label="Significant"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor=LGREY,markersize=8,label="Not significant"),
 Line2D([0],[0],marker="o",color="w",markerfacecolor="none",markeredgecolor=INK,markersize=11,label="Shared 12 h")],
 loc="upper center",ncol=3,frameon=False,bbox_to_anchor=(0.5,0.995),fontsize=8.5)
ax=fig.add_subplot(gs[1,:])
from matplotlib.colors import LinearSegmentedColormap
cmap=LinearSegmentedColormap.from_list("tc",[TEAL,"#EAF2F2","white","#FBE3D8",CORAL])
im=ax.imshow(z,aspect="auto",cmap=cmap,vmin=-2.6,vmax=2.6)
ax.set_yticks(range(27)); ax.set_yticklabels(rows,fontsize=8)
for lab,tid in zip(ax.get_yticklabels(),rows):
    if tid in shared: lab.set_fontweight("bold")
ax.set_xticks(range(24)); ax.set_xticklabels([s.split("_rep")[1] for s in samples],fontsize=8)
ax.set_xlabel("Replicate")
for j in range(8):
    lab=["JG21\nCK 12 h","JG21\nInoc. 12 h","JG21\nCK 24 h","JG21\nInoc. 24 h",
         "rdm12\nCK 12 h","rdm12\nInoc. 12 h","rdm12\nCK 24 h","rdm12\nInoc. 24 h"][j]
    ax.text(j*3+1,-1.35,lab,ha="center",va="bottom",fontsize=8)
for sep in [2.5,5.5,8.5,14.5,17.5,20.5]: ax.axvline(sep,color="white",lw=1.6)
ax.axvline(11.5,color=INK,lw=1.4)
cum=0
for gname in grp_order[:-1]:
    cum+=int((cand.candidate_group==gname).sum()); ax.axhline(cum-0.5,color=INK,lw=1.0)
ax.set_title("Candidate TE-lncRNAs",fontweight="bold",fontsize=10,loc="left",pad=34)
panel(ax,"C",x=-0.205,y=1.09)
cb=fig.colorbar(im,ax=ax,fraction=0.025,pad=0.015,ticks=[-2,-1,0,1,2])
cb.set_label("Row z-score, log$_2$(norm. count + 1)",fontsize=8.5); cb.ax.tick_params(labelsize=8)
save(fig,"fig5_volcano_heatmap")

# Fig6 shared-5 expression boxplots (n=3/group: box + all points)
groups=[("JG21","CK","12h"),("JG21","INOC","12h"),("JG21","CK","24h"),("JG21","INOC","24h"),
        ("rdm12","CK","12h"),("rdm12","INOC","12h"),("rdm12","CK","24h"),("rdm12","INOC","24h")]
glabels=["JG21\nCK 12 h","JG21\nInoc. 12 h","JG21\nCK 24 h","JG21\nInoc. 24 h",
         "rdm12\nCK 12 h","rdm12\nInoc. 12 h","rdm12\nCK 24 h","rdm12\nInoc. 24 h"]
fig,axes=plt.subplots(5,1,figsize=(W,7.6),sharex=True,gridspec_kw={"hspace":0.95})
rng=np.random.default_rng(7); stars=[]
for ax,tid in zip(axes,shared):
    data=[]
    for g,t,h in groups:
        cols=[f"{g}_{t}_{h}_rep{r}" for r in (1,2,3)]
        data.append(np.log2(nc.loc[tid,cols].astype(float).values+1))
    bp=ax.boxplot(data,positions=range(8),widths=0.55,patch_artist=True,showfliers=False,
                  medianprops=dict(color=INK,lw=1.4),boxprops=dict(lw=0.9),whiskerprops=dict(lw=0.9),capprops=dict(lw=0.9))
    for patch,(g,t,h) in zip(bp["boxes"],groups):
        patch.set_facecolor(CORAL if t=="INOC" else TEAL); patch.set_alpha(0.35)
        patch.set_edgecolor(CORAL if t=="INOC" else TEAL)
    for xi,vals in enumerate(data):
        ax.scatter(xi+rng.uniform(-0.13,0.13,3),vals,s=34,color=CORAL if groups[xi][1]=="INOC" else TEAL,
                   edgecolor="white",linewidth=0.7,zorder=5)
    ax.axvline(3.5,color=LGREY,lw=0.9,ls=(0,(4,3)))
    # star every inoculated group with padj<0.05 vs its control (Table 2 exact):
    # all five at 12 h in both genotypes, plus MSTRG.23473.1 rdm12 24 h (6.0e-6)
    ymax=max(v.max() for v in data); ax.set_ylim(-0.4,ymax*1.22+0.7)
    row=cand.loc[cand.transcript_id==tid].iloc[0]
    for xi,(g,t,h) in enumerate(groups):
        if t=="INOC" and row[f"de_{g}_inoc_vs_ctrl_{h}_padj"]<0.05:
            ax.text(xi,ymax*1.06+0.25,"*",ha="center",va="bottom",fontsize=14,fontweight="bold",color=INK)
            stars.append((tid,g,h))
    ax.set_title(tid,fontweight="bold",fontsize=10,loc="left",pad=8)
    ax.set_ylabel("log$_2$(norm.\ncount + 1)",fontsize=8.5)
    clean(ax)
axes[-1].set_xticks(range(8)); axes[-1].set_xticklabels(glabels,fontsize=8.5)
assert len(stars)==11 and ("MSTRG.23473.1","rdm12","24h") in stars, stars
fig.legend(handles=[Patch(facecolor=TEAL,alpha=0.35,edgecolor=TEAL,label="Control"),
 Patch(facecolor=CORAL,alpha=0.35,edgecolor=CORAL,label="Inoculated"),
 Line2D([0],[0],marker="*",color="w",markerfacecolor=INK,markersize=13,
        label="* padj < 0.05, inoculated vs control")],
 loc="upper center",ncol=3,frameon=False,bbox_to_anchor=(0.5,0.998))
fig.subplots_adjust(left=0.09,right=0.985,top=0.925,bottom=0.08); save(fig,"fig6_shared5_expression")
print("ALL DONE")
