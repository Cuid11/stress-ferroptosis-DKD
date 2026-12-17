# -*- coding: utf-8 -*-
"""48_graphical_abstract.py — Graphical Abstract（两队列 + 肾终点版，v1.4.2 起）
输出 submission_figures/Graphical_Abstract_v2.png（300 dpi 白底）。
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "submission_figures")

plt.rcParams["font.family"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

fig, ax = plt.subplots(figsize=(12.4, 7.4))
ax.set_xlim(0, 12.4); ax.set_ylim(0, 7.4); ax.axis("off")
ax.text(6.2, 7.14, "Allostatic load, longitudinal kidney decline and ferroptosis",
        ha="center", fontsize=15.5, fontweight="bold")
ax.text(6.2, 6.78, "susceptibility in diabetes", ha="center", fontsize=15.5,
        fontweight="bold")
ax.text(6.2, 6.44, "Two national cohorts integrated with kidney multi-omics",
        ha="center", fontsize=10.5, style="italic", color="#555555")


def box(x, yy, w, h, title, body, fc, title_fs=11.5, body_fs=8.6, dashed=False):
    ax.add_patch(FancyBboxPatch((x, yy), w, h, boxstyle="round,pad=0.06",
                                fc=fc, ec="#999999" if dashed else "#666666",
                                lw=1.3, ls="--" if dashed else "-"))
    ax.text(x + 0.18, yy + h - 0.32, title, fontsize=title_fs, fontweight="bold", va="center")
    ax.text(x + w / 2, yy + (h - 0.55) / 2, body, fontsize=body_fs, va="center",
            ha="center", linespacing=1.5)


box(0.25, 3.95, 3.6, 2.35, "1  Population layer",
    "NHANES 1999\u20132010, n = 2,011\n"
    "AL \u2265 3: mortality HR 2.41 (1.81\u20133.20)\n"
    "CHARLS 2011\u20132023, n = 1,620\n"
    "mortality not replicated (HR 0.91)\n"
    "4-yr eGFR decline \u2265 30%: OR 3.01\n"
    "(1.37\u20136.59); adjusted 4-yr risk\n"
    "10.1% vs 3.7% (RD 6.4 pp)",
    "#dbe7f5", body_fs=8.0)
box(4.35, 3.95, 3.6, 2.35, "2  Mechanism layer",
    "DKD glomeruli (GEO)\n"
    "ferroptosis-susceptibility footprint:\n"
    "GPX4 / FTH1 / FTL \u2193, SLC7A11 \u2191\n"
    "iron/oxidative mediators carry\n"
    "16.7% of AL\u2013mortality association;\n"
    "uric acid partially mediates\n"
    "eGFR decline (CHARLS)",
    "#fdefd8", body_fs=8.0)
box(8.45, 3.95, 3.6, 2.35, "3  Signature + cells",
    "6-gene consensus signature\n"
    "HMOX1 NFE2L2 ATF4\n"
    "PER1 IGFBP6 AMFR\n"
    "AUC 0.68\u20130.88; third cohort 0.913\n"
    "podocyte-localised; donor-level\n"
    "positive in biopsy-confirmed DKD",
    "#e2f0da", body_fs=8.0)
box(8.45, 0.45, 3.6, 2.35, "4  Genetics + translation",
    "cis-MR: no robust support\n"
    "iron/urate MR: null \u2192 acquired,\n"
    "not germline-encoded\n"
    "depression MR: null\n"
    "LINCS: mTOR / CDK / BET\n"
    "reversal candidates",
    "#fbe2e2", body_fs=8.0)
box(0.25, 0.45, 7.7, 2.35, "Robustness & honesty framework",
    "Dual-environment cross-validation: Python lifelines vs R survey Cox (concordant)\n"
    "Python vs limma logFC r = 1.0 | pool-matched null control reported\n"
    "Candid reporting: platform-dependent signature stability | stage-dependent single-cell signal\n"
    "HPA protein corroboration (5 of 6 genes)",
    "#f2f2f2", dashed=True, body_fs=8.0)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=20, color="#555555", lw=1.6))


arrow(3.92, 5.12, 4.28, 5.12)
arrow(8.02, 5.12, 8.38, 5.12)
arrow(10.25, 3.88, 10.25, 2.88)

gap = os.path.join(OUT, "Graphical_Abstract_v2.png")
fig.savefig(gap, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("saved", gap)
print("DONE")
