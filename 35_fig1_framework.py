# -*- coding: utf-8 -*-
"""Fig1 合成：左=队列筛选流程图（已有），右=四层分析框架图（新建，英文）
输出 figures/fig1_composite.png（投稿 Fig1）"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

BASE = r"D:\投稿\双热点基因\双热点基因"
FIG = os.path.join(BASE, "figures")

fig_r, ax = plt.subplots(figsize=(6.2, 7.0))
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
layers = [
    ("Population layer", "NHANES 1999-2010 diabetes cohort (n=2,011)\nModified 7-component allostatic load score\nSurvey-weighted Cox, RCS, sensitivity analyses\nAll-cause and cardiovascular mortality (20 yr)", "#fde0dd"),
    ("Tissue layer", "GEO glomerular / tubulointerstitial transcriptomes\nGSE96804 (discovery) and GSE30122 (bidirectional)\nFerroptosis footprint + 6-gene signature\n(AUC 0.68-0.88 across cohorts)", "#fee8c8"),
    ("Cell layer", "CZ CELLxGENE human kidney reference\n15 kidney cell types x normal / T2DM / CKD\nPodocyte / proximal-tubule localisation\nof signature genes", "#e5f5e0"),
    ("Genetic & drug layer", "cis-MR (eQTL Catalogue + FinnGen R11)\nHuman Protein Atlas protein corroboration\nLINCS L1000 drug repositioning", "#e0ecf4"),
]
y = 9.2
for title, body, color in layers:
    ax.add_patch(FancyBboxPatch((0.6, y - 2.55), 8.8, 2.3, boxstyle="round,pad=0.08",
                                fc=color, ec="#888888", lw=1.2))
    ax.text(1.0, y - 0.75, title, fontsize=12, fontweight="bold", va="center")
    ax.text(1.0, y - 1.72, body, fontsize=8.8, va="center", linespacing=1.45)
    if y < 9:
        ax.add_patch(FancyArrowPatch((5, y - 0.15 + 2.1), (5, y - 0.3),
                                     arrowstyle="-|>", mutation_scale=18, color="#555555"))
    y -= 2.5
ax.set_title("B  Integrative four-layer analysis framework", fontsize=12, pad=12)
fig_r.savefig(os.path.join(FIG, "_fig1_right.png"), dpi=200, bbox_inches="tight")
plt.close(fig_r)

im_l = Image.open(os.path.join(FIG, "fig1_flowchart.png")).convert("RGB")
im_r = Image.open(os.path.join(FIG, "_fig1_right.png")).convert("RGB")
H = max(im_l.size[1], im_r.size[1]) + 80
W = im_l.size[0] + im_r.size[0] + 60
canvas = Image.new("RGB", (W, H), "white")
canvas.paste(im_l, (0, 60))
canvas.paste(im_r, (im_l.size[0] + 60, (H - im_r.size[1]) // 2))
canvas.save(os.path.join(FIG, "fig1_composite.png"))
os.remove(os.path.join(FIG, "_fig1_right.png"))
print("saved fig1_composite.png", canvas.size)
print("DONE")