#!/usr/bin/env python3
"""Beautified Foxtail TE-lncRNA figures (BMC Plant Biology, double column).
Font: Arial if available, else Liberation Sans (Arial-metric-compatible).
Output: TIFF + PNG, 600 dpi, 174 mm wide.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

fonts = {f.name for f in font_manager.fontManager.ttflist}
FONT = "Arial" if "Arial" in fonts else "Liberation Sans"
print("Font used:", FONT)

TEAL = "#14707A"      # non-TE
TEAL_L = "#7FB8BE"
CORAL = "#D95D39"     # TE
CORAL_L = "#F0A58C"
INK = "#222222"
GREY = "#8A8A8A"

plt.rcParams.update({
    "font.family": FONT, "font.size": 9, "text.color": INK,
    "axes.edgecolor": "#555555", "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK,
    "axes.linewidth": 0.8, "figure.facecolor": "white",
    "axes.facecolor": "white", "savefig.facecolor": "white",
})

W = 174 / 25.4  # inches

def style(ax, ygrid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#555555")
    if ygrid:
        ax.grid(axis="y", color="#E3E7E8", lw=0.7, zorder=0)
        ax.set_axisbelow(True)
    ax.tick_params(length=3.5, width=0.8)

def save(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=600)
    fig.savefig(FIG / f"{name}.tiff", dpi=600,
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("wrote", name)

df = pd.read_csv(HERE / "lncrna_characterization.tsv", sep="\t")
te = df[df["set"] == "TE-lncRNA"]
non = df[df["set"] == "non-TE lncRNA"]
assert len(df) == 2090 and len(te) == 334 and len(non) == 1756, (len(df), len(te), len(non))
med_te, med_non = te["exon_len"].median(), non["exon_len"].median()
assert med_te == 586.5 and med_non == 764.0, (med_te, med_non)

# ---------------- Fig 1 ----------------
fig, axes = plt.subplots(1, 2, figsize=(W, 3.15),
                         gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.28})
ax = axes[0]
# KDE on log10(length)
grid = np.linspace(np.log10(180), np.log10(7000), 600)
def kde(vals):
    x = np.log10(vals.values.astype(float))
    bw = 0.09
    d = np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(axis=1)
    return d / (len(x) * bw * np.sqrt(2 * np.pi))
for data, col, lab in [(non, TEAL, f"Non-TE lncRNA (n = {len(non):,})"),
                       (te, CORAL, f"TE-lncRNA (n = {len(te):,})")]:
    y = kde(data["exon_len"])
    ax.fill_between(10**grid, y, color=col, alpha=0.28, lw=0, zorder=2)
    ax.plot(10**grid, y, color=col, lw=2.0, label=lab, zorder=3)
ymax = ax.get_ylim()[1]
for med, col, txt, ha, dx in [(med_non, TEAL, "median 764 bp", "left", 1.08),
                              (med_te, CORAL, "median 587 bp", "right", 0.92)]:
    ax.axvline(med, color=col, lw=1.2, ls=(0, (4, 2.5)), zorder=4)
    ax.text(med * dx, ymax * 1.16, txt, color=col, fontsize=8, fontweight="bold",
            ha=ha, va="bottom")
ax.set_xscale("log")
ax.set_xlim(180, 7000)
ax.set_xticks([200, 500, 1000, 2000, 5000])
ax.set_xticklabels(["200", "500", "1,000", "2,000", "5,000"])
ax.set_xlabel("Spliced transcript length (bp)")
ax.set_ylabel("Density")
ax.set_ylim(0, ymax * 1.34)
style(ax)
ax.text(-0.14, 1.04, "a", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom")

ax = axes[1]
cats = [2, 3, 4, 5, 6, 7, 8]
labels = ["2", "3", "4", "5", "6", "7", "≥8"]
def exon_pct(data):
    c = data["n_exons"].clip(upper=8).value_counts()
    return [100 * c.get(k, 0) / len(data) for k in cats]
p_non, p_te = exon_pct(non), exon_pct(te)
x = np.arange(len(cats)); bw = 0.38
b1 = ax.bar(x - bw/2, p_non, bw, color=TEAL, zorder=3, label="Non-TE")
b2 = ax.bar(x + bw/2, p_te, bw, color=CORAL, zorder=3, label="TE")
for bars, dx in [(b1, -0.10), (b2, 0.10)]:
    for j, r in enumerate(bars):
        h = r.get_height()
        if h >= 1.0:
            lift = 4.2 if (bars is b1 and j == 0) else 0.9
            ax.text(r.get_x() + r.get_width()/2 + dx, h + lift, f"{h:.1f}",
                    ha="center", va="bottom", fontsize=7.2, color=INK)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_xlabel("Exons per transcript")
ax.set_ylabel("Transcripts in set (%)")
ax.set_ylim(0, max(max(p_non), max(p_te)) * 1.24)
style(ax)
ax.text(-0.14, 1.04, "b", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom")

handles, labs = axes[0].get_legend_handles_labels()
fig.subplots_adjust(left=0.09, right=0.985, top=0.83, bottom=0.18)
fig.legend(handles, labs, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=2,
           frameon=False, fontsize=9, handlelength=1.6, columnspacing=1.6)
save(fig, "fig1_length_exons")

# ---------------- Fig 2 ----------------
chr_df = pd.read_csv(HERE / "chromosome_distribution.tsv", sep="\t")
assert chr_df["broader_total"].sum() == 2090 and chr_df["TE-lncRNA"].sum() == 334
fig, ax = plt.subplots(figsize=(W, 3.3))
x = np.arange(len(chr_df))
ax.bar(x, chr_df["non-TE lncRNA"], 0.62, color=TEAL, zorder=3,
       label=f"Non-TE lncRNA (n = 1,756)")
ax.bar(x, chr_df["TE-lncRNA"], 0.62, bottom=chr_df["non-TE lncRNA"], color=CORAL,
       zorder=3, label=f"TE-lncRNA (n = 334)")
for i, r in chr_df.iterrows():
    if r["TE-lncRNA"] < 10:  # Unplaced: segment too small for inside label
        ax.text(i, r["broader_total"] + 7, f"{int(r['broader_total'])}\n({r['TE_pct_of_chr']:.1f}% TE)",
                ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    else:
        ax.text(i, r["broader_total"] + 7, f"{int(r['broader_total'])}",
                ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        ax.text(i, r["non-TE lncRNA"] + r["TE-lncRNA"]/2, f"{r['TE_pct_of_chr']:.1f}%",
                ha="center", va="center", fontsize=8, fontweight="bold", color="white")
ax.set_xticks(x); ax.set_xticklabels(chr_df["chromosome"])
ax.set_xlabel("Chromosome")
ax.set_ylabel("lncRNA transcripts")
ax.set_ylim(0, chr_df["broader_total"].max() * 1.16)
style(ax)
fig.subplots_adjust(left=0.075, right=0.985, top=0.85, bottom=0.18)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False,
          fontsize=9, handlelength=1.4, columnspacing=1.6)
save(fig, "fig2_chromosome_distribution")

# ---------------- Fig 3 ----------------
te_df = pd.read_csv(HERE / "te_fraction_distribution.tsv", sep="\t")
assert te_df["transcripts"].sum() == 2090
labels = ["0", ">0–0.1", "0.1–0.25", "0.25–0.5", "0.5–0.75", "0.75–0.9", "0.9–<1", "1.0"]
counts = te_df["transcripts"].tolist()
assert counts == [990, 326, 236, 204, 95, 54, 33, 152], counts
cols = [TEAL_L if i < 4 else CORAL for i in range(8)]
fig, ax = plt.subplots(figsize=(W, 3.3))
x = np.arange(8)
bars = ax.bar(x, counts, 0.64, color=cols, zorder=3)
for r, c in zip(bars, counts):
    ax.text(r.get_x() + r.get_width()/2, c + 22, f"{c:,}", ha="center",
            va="bottom", fontsize=9, fontweight="bold")
ax.axvline(3.5, color=INK, lw=1.2, ls=(0, (5, 3)), zorder=4)
ax.annotate(">50% TE overlap\n= TE-lncRNA (n = 334)", xy=(3.5, 830),
            xytext=(4.15, 830), fontsize=9, va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=1.0))
ax.text(7, 285, "fully TE-derived\n(n = 152)", fontsize=9, ha="center",
        va="bottom", color=CORAL, fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_xlabel("Fraction of transcript overlapping a transposable element")
ax.set_ylabel("lncRNA transcripts")
ax.set_ylim(0, 1120)
style(ax)
fig.subplots_adjust(left=0.09, right=0.985, top=0.96, bottom=0.19)
save(fig, "fig3_te_fraction")
print("All numbers verified: broader 2090, TE 334, non-TE 1756, medians 586.5/764")
