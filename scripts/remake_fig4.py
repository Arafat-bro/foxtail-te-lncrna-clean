#!/usr/bin/env python3
"""Fig4 remake: panel B full width below A so 24 sample labels have space.
Springer/BMC: 174 mm, Arial, TIFF+PNG 600 dpi, short legends only."""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.gridspec as gs
import matplotlib.patheffects as pe
from matplotlib import font_manager
for _f in ["/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Italic.ttf",
           "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold_Italic.ttf"]:
    font_manager.fontManager.addfont(_f)
assert any(f.name == "Arial" for f in font_manager.fontManager.ttflist)

B = os.path.expanduser(".")
FIG = f"{B}/prep/figures"
TEAL, CORAL, INK, GREY, LGREY = "#14707A", "#D95D39", "#222222", "#6B7280", "#C9CFD1"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.titlesize": 10,
 "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8.5,
 "text.color": INK, "axes.edgecolor": "#555555", "axes.labelcolor": INK, "xtick.color": INK,
 "ytick.color": INK, "axes.linewidth": 0.8, "figure.facecolor": "white",
 "axes.facecolor": "white", "savefig.facecolor": "white"})
W = 174 / 25.4

def clean(ax, grid="y"):
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    if grid:
        ax.grid(axis=grid, color="#E3E7E8", lw=0.7, zorder=0)
    ax.set_axisbelow(True)

pca = pd.read_csv(f"{B}/deseq2_results_full/pca_data_full.csv"); assert len(pca) == 24
pct = pd.read_csv(f"{B}/deseq2_results_full/pca_percent_var_full.csv").set_index("PC").percent_var
supp_qc = pd.read_csv(f"{B}/prep/tables_final/Supp_assignment_QC_24.tsv", sep="\t")
assert len(supp_qc) == 24

# A on top (centred, narrower), B full width below
fig = plt.figure(figsize=(W, 6.9))
grid = gs.GridSpec(2, 3, width_ratios=[0.16, 0.68, 0.16], height_ratios=[1.12, 1.0],
                   hspace=0.75, wspace=0.0)
ax = fig.add_subplot(grid[0, 1])
# per-sample replicate-number offsets (points, label centred there) so no number
# sits on its own or a neighbouring marker
offsets = {
 "JG21_CK_12h_rep1": (12, -1), "JG21_CK_12h_rep2": (12, 4), "JG21_CK_12h_rep3": (-3, 13),
 "JG21_CK_24h_rep1": (-13, 1), "JG21_CK_24h_rep2": (4, 14), "JG21_CK_24h_rep3": (13, 1),
 "rdm12_CK_12h_rep1": (-13, 4), "rdm12_CK_12h_rep2": (12, -6), "rdm12_CK_12h_rep3": (13, 6),
 "rdm12_CK_24h_rep1": (13, 4), "rdm12_CK_24h_rep2": (13, 1), "rdm12_CK_24h_rep3": (13, 0),
 "JG21_INOC_12h_rep1": (13, 3), "JG21_INOC_12h_rep2": (12, 6), "JG21_INOC_12h_rep3": (13, -2),
 "JG21_INOC_24h_rep1": (3, -14), "JG21_INOC_24h_rep2": (13, 0), "JG21_INOC_24h_rep3": (-3, -15),
 "rdm12_INOC_12h_rep1": (13, 3), "rdm12_INOC_12h_rep2": (-5, 15), "rdm12_INOC_12h_rep3": (13, 3),
 "rdm12_INOC_24h_rep1": (13, 3), "rdm12_INOC_24h_rep2": (-13, 1), "rdm12_INOC_24h_rep3": (13, 4)}
assert set(offsets) == set(pca["name"])
for _, r in pca.iterrows():
    col = CORAL if r.treatment != "control" else TEAL
    marker = "o" if r.genotype == "JG21" else "^"
    filled = int(r.timepoint_h) == 12
    ax.scatter(r.PC1, r.PC2, s=85, marker=marker, facecolor=col if filled else "white",
               edgecolor=col, linewidth=1.7, zorder=4)
    dx, dy = offsets[r["name"]]
    ax.annotate(str(r["name"])[-1], (r.PC1, r.PC2), textcoords="offset points",
                xytext=(dx, dy), fontsize=7.5, ha="center", va="center", zorder=5,
                path_effects=[pe.withStroke(linewidth=2.6, foreground="white")])
ax.axhline(0, color=LGREY, lw=0.8, ls=(0, (4, 3))); ax.axvline(0, color=LGREY, lw=0.8, ls=(0, (4, 3)))
ax.set_xlim(-74, 68)
ax.set_xlabel(f"PC1 ({pct.PC1:.1f}% variance)"); ax.set_ylabel(f"PC2 ({pct.PC2:.1f}% variance)")
ax.set_title("PCA", fontweight="bold", loc="left", fontsize=10)
clean(ax, grid="both")
ax.text(-0.13, 1.05, "A", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
ax.legend(handles=[
 Line2D([0], [0], marker="o", color="w", markerfacecolor=TEAL, markersize=8, label="Control"),
 Line2D([0], [0], marker="o", color="w", markerfacecolor=CORAL, markersize=8, label="Inoculated"),
 Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor=INK, markersize=8, label="JG21"),
 Line2D([0], [0], marker="^", color="w", markerfacecolor="white", markeredgecolor=INK, markersize=8, label="rdm12"),
 Line2D([0], [0], marker="o", color="w", markerfacecolor=GREY, markersize=8, label="12 h"),
 Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor=GREY, markersize=8, label="24 h")],
 loc="lower center", bbox_to_anchor=(0.5, 1.10), ncol=3, frameon=False, fontsize=8.5,
 columnspacing=1.8, handletextpad=0.35, labelspacing=0.35)

# Panel B: full 174 mm width
ax = fig.add_subplot(grid[1, :])
def okey(s):
    g, t, h, rep = s.split("_"); return (g, h, 0 if t == "CK" else 1, rep)
order = sorted(supp_qc.sample_id, key=okey)
d = supp_qc.set_index("sample_id").loc[order]
cats = [("Assigned_pct", TEAL, "Assigned"), ("Unassigned_MultiMapping_pct", CORAL, "Multi-mapping"),
 ("Unassigned_Ambiguity_pct", "#7FB3B8", "Ambiguous"), ("Unassigned_NoFeatures_pct", "#F0A58C", "No feature"),
 ("Unassigned_Unmapped_pct", LGREY, "Unmapped")]
x = np.arange(24) * 1.0
bottom = np.zeros(24)
for col, c, lab in cats:
    ax.bar(x, d[col], 0.72, bottom=bottom, color=c, zorder=3, label=lab)
    bottom += d[col].values
for sep in [5.5, 11.5, 17.5]:
    ax.axvline(sep, color="#555555", lw=0.7, ls=(0, (3, 3)), zorder=4)
ax.text(5.5, 103.5, "JG21", ha="center", fontweight="bold", fontsize=10)
ax.text(17.5, 103.5, "rdm12", ha="center", fontweight="bold", fontsize=10)
# short labels only; genotype is in the group header above the bars
short = []
for s in order:
    g, t, h, rep = s.split("_")
    short.append(f"{t} {h}-{rep.replace('rep', '')}")
ax.set_xticks(x)
ax.set_xticklabels(short, rotation=40, ha="right", fontsize=8.5)
ax.set_xlim(-0.7, 23.7)
ax.set_ylim(0, 108); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("Read pairs (%)")
ax.set_title("Assignment QC", fontweight="bold", loc="left", fontsize=10)
clean(ax)
ax.text(-0.045, 1.05, "B", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.10), ncol=5, frameon=False,
          fontsize=8.5, columnspacing=1.7, handlelength=1.4, handletextpad=0.4)

fig.subplots_adjust(left=0.07, right=0.99, top=0.90, bottom=0.09)
fig.savefig(f"{FIG}/fig4_pca_qc.png", dpi=600)
fig.savefig(f"{FIG}/fig4_pca_qc.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print("saved fig4", fig.get_size_inches())
