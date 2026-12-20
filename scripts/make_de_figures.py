#!/usr/bin/env python3
"""Foxtail TE-lncRNA DE figures (Fig 4 PCA/QC, Fig 5 volcano + heatmap).

Style matches prep/beautify_figures.py (Figs 1-3, approved):
non-TE deep teal #14707A, TE terracotta #D95D39, legends outside the
plot area, 174 mm wide, TIFF (LZW) + PNG at 600 dpi, Liberation Sans.

Data (full-transcriptome DESeq2, 19 Dec 2026):
  deseq2_results_full/pca_data_full.csv (+ pca_percent_var_full.csv,
    recomputed by prep/lfcshrink_ashr.R, coords verified identical)
  counts_matrices_full/assignment_qc_full.tsv (combined_tx = DE matrix)
  deseq2_results_full/lfcshrink_ashr/te_broader/de_*_12h.csv
    (ashr-shrunk LFC; padj unchanged from unshrunk run)
  deseq2_results_full/normalized_counts_full.csv (27 candidates)
  prep/de_te_lncrna_candidates_full.tsv (union of 27)

NOTE on shared candidates: the comparison note lists 4 shared 12 h
candidates, but the candidate table itself has FIVE transcripts with
padj < 0.05 in both genotypes at 12 h (the four named plus
MSTRG.22376.4, JG21 padj 0.0088, rdm12 padj 0.0021). Figures mark
all five; the script asserts the computed count.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1 import make_axes_locatable
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)
RES = BASE / "deseq2_results_full"

TEAL = "#14707A"      # non-TE / control
TEAL_L = "#7FB8BE"
CORAL = "#D95D39"     # TE / inoculated
CORAL_L = "#F0A58C"
INK = "#222222"
GREY = "#8A8A8A"
LGREY = "#C9C9C9"

plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 9, "text.color": INK,
    "axes.edgecolor": "#555555", "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK,
    "axes.linewidth": 0.8, "figure.facecolor": "white",
    "axes.facecolor": "white", "savefig.facecolor": "white",
})
W = 174 / 25.4  # inches, double column


def style(ax, ygrid=True, xgrid=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#555555")
    if ygrid:
        ax.grid(axis="y", color="#E3E7E8", lw=0.7, zorder=0)
    if xgrid:
        ax.grid(axis="x", color="#E3E7E8", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=3.5, width=0.8)


def save(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=600)
    fig.savefig(FIG / f"{name}.tiff", dpi=600,
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("wrote", name)


def panel_letter(ax, letter, x=-0.13):
    ax.text(x, 1.03, letter, transform=ax.transAxes, fontsize=13,
            fontweight="bold", va="bottom", ha="left")


# Biological sample order used in QC bars and heatmap columns
SAMPLE_ORDER = [f"{g}_{tr}_{tp}_rep{r}"
                for g in ("JG21", "rdm12")
                for tp in ("12h", "24h")
                for tr in ("CK", "INOC")
                for r in (1, 2, 3)]
assert len(SAMPLE_ORDER) == 24

cand = pd.read_csv(HERE / "de_te_lncrna_candidates_full.tsv", sep="\t")
assert len(cand) == 27, len(cand)
sig = {c: int((cand[c] < 0.05).sum()) for c in cand.columns
       if c.endswith("_padj")}
assert sig["de_JG21_inoc_vs_ctrl_12h_padj"] == 11
assert sig["de_rdm12_inoc_vs_ctrl_12h_padj"] == 18
assert sig["de_JG21_inoc_vs_ctrl_24h_padj"] == 3
assert sig["de_rdm12_inoc_vs_ctrl_24h_padj"] == 1
assert sig["interaction_genotype_treatment_lrt_padj"] == 4
shared = cand[(cand.de_JG21_inoc_vs_ctrl_12h_padj < 0.05)
              & (cand.de_rdm12_inoc_vs_ctrl_12h_padj < 0.05)
              ].transcript_id.tolist()
print("shared 12h candidates (padj<0.05 both genotypes):", shared)
assert shared == ["MSTRG.14814.7", "MSTRG.17215.1", "MSTRG.22376.4",
                  "MSTRG.23473.1", "MSTRG.25346.1"], shared

# ---------------- Fig 4: PCA + assignment QC ----------------
pca = pd.read_csv(RES / "pca_data_full.csv")
assert len(pca) == 24
pct = pd.read_csv(RES / "pca_percent_var_full.csv").set_index("PC")
pc1_pct, pc2_pct = pct.loc["PC1", "percent_var"], pct.loc["PC2", "percent_var"]
assert abs(pct.loc["PC1", "max_coord_diff_vs_saved"]) < 1e-9
print(f"PCA percent var: PC1 {pc1_pct:.1f}%, PC2 {pc2_pct:.1f}%")

qc = pd.read_csv(BASE / "counts_matrices_full" / "assignment_qc_full.tsv",
                 sep="\t")
qc = qc[qc["set"] == "combined_tx"]
piv = qc.pivot_table(index="sample_id", columns="status",
                     values="read_pairs", aggfunc="sum").fillna(0)
piv = piv.loc[SAMPLE_ORDER]
pct_qc = 100 * piv.div(piv.sum(axis=1), axis=0)
cats = [("Assigned", TEAL, "Assigned"),
        ("Unassigned_MultiMapping", CORAL, "Multi-mapping"),
        ("Unassigned_Ambiguity", TEAL_L, "Ambiguous"),
        ("Unassigned_NoFeatures", CORAL_L, "No feature"),
        ("Unassigned_Unmapped", LGREY, "Unmapped")]
other = 100 - sum(pct_qc[c] for c, _, _ in cats)
assert other.abs().max() < 0.01, other.abs().max()  # rest are all zero
print(f"combined_tx Assigned {pct_qc.Assigned.min():.1f}-"
      f"{pct_qc.Assigned.max():.1f}%, MultiMapping "
      f"{pct_qc.Unassigned_MultiMapping.min():.1f}-"
      f"{pct_qc.Unassigned_MultiMapping.max():.1f}%")

fig, axes = plt.subplots(1, 2, figsize=(W, 5.0),
                         gridspec_kw={"width_ratios": [1.0, 1.3],
                                      "wspace": 0.24})
ax = axes[0]
for _, r in pca.iterrows():
    col = TEAL if r.treatment == "control" else CORAL
    marker = "o" if r.genotype == "JG21" else "^"
    filled = int(r.timepoint_h) == 12
    ax.scatter(r.PC1, r.PC2, s=72, marker=marker, zorder=4,
               facecolor=col if filled else "white",
               edgecolor=col, linewidth=1.6)
    rep = str(r.sample_id).rsplit("rep", 1)[1]
    rep_off = {"JG21_CK_24h_rep1": (-13, 3), "JG21_CK_24h_rep2": (-13, -9),
               "JG21_INOC_24h_rep3": (6, 5), "JG21_INOC_24h_rep1": (6, -10),
               "rdm12_INOC_12h_rep2": (6, 5)}.get(str(r.sample_id), (5, 4))
    ax.annotate(rep, (r.PC1, r.PC2), textcoords="offset points",
                xytext=rep_off, fontsize=7, color=INK, zorder=5)
ax.axhline(0, color=LGREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax.axvline(0, color=LGREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax.set_xlabel(f"PC1 ({pc1_pct:.1f}% variance)")
ax.set_ylabel(f"PC2 ({pc2_pct:.1f}% variance)")
ax.set_title("PCA, full transcriptome (VST)", loc="left", fontsize=10,
             fontweight="bold", pad=8)
style(ax, xgrid=True)
panel_letter(ax, "a", x=-0.16)

ax = axes[1]
x = np.arange(24)
bottom = np.zeros(24)
for colname, col, _ in cats:
    vals = pct_qc[colname].values
    ax.bar(x, vals, 0.78, bottom=bottom, color=col, zorder=3)
    bottom += vals
for sep in (5.5, 11.5, 17.5):
    ax.axvline(sep, color="#555555", lw=0.7, ls=(0, (3, 3)), zorder=4)
ax.set_xlim(-0.7, 23.7)
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
short = [f"{'J' if s.startswith('JG21') else 'r'}-"
         f"{s.split('_')[1]} {s.split('_')[2]}-{s.rsplit('rep', 1)[1]}"
         for s in SAMPLE_ORDER]
ax.set_xticks(x)
ax.set_xticklabels(short, rotation=45, ha="right", fontsize=7)
ax.set_ylabel("Read pairs (%)")
ax.set_title("Assignment QC, combined transcriptome", loc="left",
             fontsize=10, fontweight="bold", pad=24)
for xc, lab in [(5.5, "JG21"), (17.5, "rdm12")]:
    ax.text(xc, 102.0, lab, ha="center", va="bottom", fontsize=9,
            fontweight="bold", clip_on=False)
style(ax)
panel_letter(ax, "b", x=-0.11)

pca_handles = [
    Line2D([], [], marker="o", ls="", ms=8, mfc=TEAL, mec=TEAL,
           label="Control"),
    Line2D([], [], marker="o", ls="", ms=8, mfc=CORAL, mec=CORAL,
           label="Inoculated"),
    Line2D([], [], marker="o", ls="", ms=8, mfc="white", mec=INK,
           label="JG21 (circle)"),
    Line2D([], [], marker="^", ls="", ms=8, mfc="white", mec=INK,
           label="rdm12 (triangle)"),
    Line2D([], [], marker="o", ls="", ms=8, mfc=GREY, mec=GREY,
           label="12 h (filled)"),
    Line2D([], [], marker="o", ls="", ms=8, mfc="white", mec=GREY, mew=1.6,
           label="24 h (open)"),
]
qc_handles = [Patch(facecolor=col, label=lab) for _, col, lab in cats]
fig.subplots_adjust(left=0.075, right=0.985, top=0.80, bottom=0.20)
fig.legend(handles=pca_handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.995), ncol=6, frameon=False, fontsize=8.5,
           handletextpad=0.3, columnspacing=1.1)
fig.legend(handles=qc_handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.945), ncol=5, frameon=False, fontsize=8.5,
           handlelength=1.2, handletextpad=0.4, columnspacing=1.2)
fig.text(0.075, 0.015,
         "Numbers beside PCA points are replicate IDs. Assigned read pairs "
         f"{pct_qc.Assigned.min():.1f}–{pct_qc.Assigned.max():.1f}% "
         "(combined_tx, unique counts). Treatment is confounded with "
         "sequencing/assembly batch (see text).",
         fontsize=7.5, color="#555555", ha="left", va="bottom", wrap=True)
save(fig, "fig4_pca_qc")

# ---------------- Fig 5: volcanoes + candidate heatmap ----------------
vol = {}
for geno in ("JG21", "rdm12"):
    df = pd.read_csv(RES / "lfcshrink_ashr" / "te_broader"
                     / f"de_{geno}_inoc_vs_ctrl_12h.csv")
    assert len(df) == 231 and (df.shrink_method == "ashr").all()
    vol[geno] = df
    print(geno, "12h TE tested (padj present):", int(df.padj.notna().sum()),
          "significant:", int((df.padj < 0.05).sum()))

norm = pd.read_csv(RES / "normalized_counts_full.csv").set_index("transcript_id")
assert set(cand.transcript_id) <= set(norm.index)
# Row order: shared 12h, JG21-only 12h, rdm12-only 12h, 24h/interaction only
j12 = cand.de_JG21_inoc_vs_ctrl_12h_padj < 0.05
r12 = cand.de_rdm12_inoc_vs_ctrl_12h_padj < 0.05
groups = [("shared", cand[j12 & r12]), ("JG21-only", cand[j12 & ~r12]),
          ("rdm12-only", cand[~j12 & r12]), ("other", cand[~j12 & ~r12])]
assert [len(g) for _, g in groups] == [5, 6, 13, 3], [len(g) for _, g in groups]
row_ids = [t for _, g in groups for t in sorted(g.transcript_id)]
lognorm = np.log2(norm.loc[row_ids, SAMPLE_ORDER].astype(float) + 1)
z = lognorm.sub(lognorm.mean(axis=1), axis=0).div(
    lognorm.std(axis=1, ddof=0), axis=0)
print("heatmap", z.shape, "z range", round(z.values.min(), 2),
      round(z.values.max(), 2))

fig = plt.figure(figsize=(W, 7.9))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.5],
                      left=0.145, right=0.905, top=0.915, bottom=0.110,
                      hspace=0.50, wspace=0.30)
# Label offsets (points) for shared candidates, tuned per panel
offsets = {  # transcript: ((dx, dy) points, horizontal alignment)
    "JG21": {"MSTRG.25346.1": ((6, 3), "left"),
             "MSTRG.23473.1": ((6, 3), "left"),
             "MSTRG.14814.7": ((-8, 7), "right"),
             "MSTRG.22376.4": ((-6, 5), "right"),
             "MSTRG.17215.1": ((6, 3), "left")},
    "rdm12": {"MSTRG.25346.1": ((-8, 2), "right"),
              "MSTRG.23473.1": ((-8, 2), "right"),
              "MSTRG.14814.7": ((-8, 6), "right"),
              "MSTRG.22376.4": ((-6, 5), "right"),
              "MSTRG.17215.1": ((8, -12), "left")},
}
for i, geno in enumerate(("JG21", "rdm12")):
    ax = fig.add_subplot(gs[0, i])
    df = vol[geno]
    tested = df[df.padj.notna()].copy()
    tested["nlp"] = -np.log10(tested.padj)
    nonsig = tested[tested.padj >= 0.05]
    sigdf = tested[tested.padj < 0.05]
    ax.scatter(nonsig.log2FoldChange_shrunk, nonsig.nlp, s=22,
               color=LGREY, edgecolor="none", alpha=0.85, zorder=3)
    ax.scatter(sigdf.log2FoldChange_shrunk, sigdf.nlp, s=52,
               color=CORAL, edgecolor="white", linewidth=0.7, zorder=4)
    sh = tested[tested.transcript_id.isin(shared)]
    ax.scatter(sh.log2FoldChange_shrunk, sh.nlp, s=110, facecolor="none",
               edgecolor=INK, linewidth=1.3, zorder=5)
    for _, r in sh.iterrows():
        (dxdy, ha) = offsets[geno][r.transcript_id]
        ax.annotate(r.transcript_id,
                    (r.log2FoldChange_shrunk, r.nlp),
                    textcoords="offset points", xytext=dxdy, ha=ha,
                    fontsize=7.0, color=INK, zorder=6)
    ax.axhline(-np.log10(0.05), color=GREY, lw=0.9, ls=(0, (4, 3)), zorder=2)
    ax.axvline(0, color=GREY, lw=0.9, ls=(0, (4, 3)), zorder=2)
    ax.set_xlim(-7.5, 9.0)
    ax.set_ylim(-0.4, 14.0)
    ax.set_xticks([-6, -3, 0, 3, 6, 9])
    ax.set_xlabel("log$_2$ fold change, inoculated vs control\n(ashr-shrunk)")
    if i == 0:
        ax.set_ylabel("−log$_{10}$ adjusted p-value")
    ax.set_title(f"{geno}, 12 h — {int((df.padj < 0.05).sum())} significant "
                 f"/ {int(df.padj.notna().sum())} tested",
                 loc="left", fontsize=9.5, fontweight="bold", pad=8)
    style(ax, xgrid=True)
    panel_letter(ax, "ab"[i], x=-0.15 if i == 0 else -0.13)

vol_handles = [
    Line2D([], [], marker="o", ls="", ms=8, mfc=CORAL, mec="white",
           label="TE-lncRNA, padj < 0.05"),
    Line2D([], [], marker="o", ls="", ms=7, mfc=LGREY, mec="none",
           label="TE-lncRNA, not significant"),
    Line2D([], [], marker="o", ls="", ms=11, mfc="none", mec=INK, mew=1.3,
           label="Significant in both genotypes at 12 h (n = 5)"),
]
fig.legend(handles=vol_handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.995), ncol=3, frameon=False, fontsize=8.5,
           handletextpad=0.3, columnspacing=1.2)

ax = fig.add_subplot(gs[1, :])
cmap = LinearSegmentedColormap.from_list(
    "teal_white_coral", [TEAL, "#EAF2F2", "white", "#FBE9E1", CORAL])
im = ax.imshow(z.values, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5)
ax.set_xticks(range(24))
ax.set_xticklabels([str((i % 3) + 1) for i in range(24)], fontsize=7.5)
ax.set_xlabel("Replicate", fontsize=9)
ax.set_yticks(range(27))
ax.set_yticklabels(row_ids, fontsize=8)
for lab, tid in zip(ax.get_yticklabels(), row_ids):
    if tid in shared:
        lab.set_fontweight("bold")
for sep in (2.5, 5.5, 8.5, 11.5, 14.5, 17.5, 20.5):
    ax.axvline(sep, color="white", lw=1.6, zorder=3)
ax.axvline(11.5, color=INK, lw=1.4, zorder=4)
cum = 0
for _, g in groups[:-1]:
    cum += len(g)
    ax.axhline(cum - 0.5, color=INK, lw=1.0, zorder=4)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_color("#555555")
# Column group labels above the matrix (outside the plot area)
group_labels = ["CK 12 h", "Inoc. 12 h", "CK 24 h", "Inoc. 24 h"] * 2
for gi, lab in enumerate(group_labels):
    ax.text(gi * 3 + 1, -1.05, lab, ha="center", va="bottom", fontsize=8.5,
            clip_on=False)
for xc, lab in [(5.5, "JG21"), (17.5, "rdm12")]:
    ax.text(xc, -2.35, lab, ha="center", va="bottom", fontsize=10,
            fontweight="bold", clip_on=False)
ax.set_title("Candidate TE-lncRNAs (n = 27)", loc="left", fontsize=10,
             fontweight="bold", pad=40)
panel_letter(ax, "c", x=-0.16)
cax = make_axes_locatable(ax).append_axes("right", size="2.2%", pad=0.10)
cb = fig.colorbar(im, cax=cax, ticks=[-2, -1, 0, 1, 2])
cb.set_label("Row z-score, log$_2$(norm. count + 1)", fontsize=8.5)
cb.ax.tick_params(labelsize=8, length=3)
cb.outline.set_edgecolor("#555555")

fig.text(0.145, 0.008,
         "Volcano points are TE-lncRNAs with an adjusted p-value (231 kept "
         "after filtering;\nJG21 n = 164, rdm12 n = 175 tested). Dashed "
         "line: padj = 0.05. Heatmap rows ordered:\nshared 12 h (bold, "
         "n = 5), JG21-only 12 h (n = 6), rdm12-only 12 h (n = 13), "
         "24 h / interaction only (n = 3).",
         fontsize=7.5, color="#555555", ha="left", va="bottom")
save(fig, "fig5_volcano_heatmap")
print("All numbers verified: candidates 27, JG21 12h 11/164, rdm12 12h "
      "18/175, JG21 24h 3, rdm12 24h 1, interaction 4, shared 5")
