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

fig_r, ax = plt.subplots(figsize=(6.2, 7.6))
ax.set_xlim(0, 10); ax.set_ylim(-2.05, 10.9); ax.axis("off")  # 下限放开，第 4 框不被裁切
layers = [
    ("Population layer", "NHANES 1999\u20132010 diabetes cohort (n = 2,011)\nCHARLS 2011\u20132023 diabetes cohort (n = 1,620)\nModified 7-component allostatic load score\nMortality (20 yr / 12 yr) + 4-yr eGFR decline (CHARLS)", "#fde0dd"),
    ("Tissue layer", "GEO glomerular / tubulointerstitial transcriptomes\nGSE96804 (discovery), GSE30122 and GSE104948\nFerroptosis footprint + 6-gene signature\n(AUC 0.68\u20130.88; third-cohort projection 0.913)", "#fee8c8"),
    ("Cell layer", "CZ CELLxGENE human kidney reference\n15 kidney cell types \u00d7 normal / T2DM / CKD\nPodocyte localisation; donor-level tests in two\nsnRNA-seq cohorts incl. biopsy-confirmed DKD (KPMP)", "#e5f5e0"),
    ("Genetic & drug layer", "cis-MR + two-sample MR of iron status and urate\n(null; acquired not germline) | depression MR (null)\nHuman Protein Atlas protein corroboration\nLINCS L1000 drug repositioning (mTOR/CDK/BET)", "#e0ecf4"),
]
y = 10.2
for i, (title, body, color) in enumerate(layers):
    ax.add_patch(FancyBboxPatch((0.6, y - 2.75), 8.8, 2.55, boxstyle="round,pad=0.08",
                                fc=color, ec="#888888", lw=1.2))
    ax.text(1.0, y - 0.62, title, fontsize=12, fontweight="bold", va="center")
    ax.text(1.0, y - 1.72, body, fontsize=8.8, va="center", linespacing=1.5)
    if i > 0:
        ax.add_patch(FancyArrowPatch((5, y + 0.28), (5, y - 0.12),
                                     arrowstyle="-|>", mutation_scale=18, color="#555555"))
    y -= 3.05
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
