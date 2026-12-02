# -*- coding: utf-8 -*-
"""用 limma DEG 结果重绘 Fig4 三联火山图（替换 Welch 旧图）
布局与 12/15 号脚本一致；拼装方式同 30_figures_package.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw, ImageFont

BASE = r"D:\投稿\双热点基因\双热点基因"
RES = os.path.join(BASE, "data", "results")
SRC = os.path.join(BASE, "submission_figures")
SIG6 = ["AMFR", "ATF4", "HMOX1", "IGFBP6", "NFE2L2", "PER1"]
MARK = ["GPX4", "FTH1", "FTL", "SLC7A11"]

def load(name):
    df = pd.read_csv(os.path.join(RES, name))
    return df.rename(columns={"P.Value": "p", "adj.P.Val": "FDR"})

def panel(ax, r, title):
    x = r.logFC
    y = -np.log10(r.p.clip(lower=1e-300))
    sig = (r.FDR < 0.05) & (r.logFC.abs() > 0.585)
    ax.scatter(x[~sig], y[~sig], s=3, c="#bbbbbb", alpha=0.5, lw=0)
    ax.scatter(x[sig & (r.logFC > 0)], y[sig & (r.logFC > 0)], s=4, c="#d62728", alpha=0.7, lw=0)
    ax.scatter(x[sig & (r.logFC < 0)], y[sig & (r.logFC < 0)], s=4, c="#1f77b4", alpha=0.7, lw=0)
    top = r[r.gene.isin(SIG6 + MARK)]
    texts = []
    for _, row in top.iterrows():
        texts.append(ax.text(row.logFC, -np.log10(max(row.p, 1e-300)), row.gene, fontsize=8))
    if texts:
        from adjustText import adjust_text
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="#777777", lw=0.4),
                    expand=(1.4, 1.8), force_text=(0.5, 0.8), force_static=(0.2, 0.4))
    ax.set_title(title, fontsize=12)
    ax.set_xlabel("log2 FC")
    ax.set_ylabel("-log10 P")
    return int(sig.sum())

plt.rcParams["font.family"] = ["DejaVu Sans"]

# A: GSE96804
g96804 = load("limma_gse96804_deg.csv")
fig, ax = plt.subplots(figsize=(7, 5.5))
n_a = panel(ax, g96804, "GSE96804 glomeruli: DKD vs control")
fig.tight_layout()
fig.savefig(os.path.join(SRC, "fig_geo_volcano_gse96804.png"), dpi=200)
plt.close(fig)

# B+C: GSE30122
g_glom = load("limma_gse30122_glomerulus_deg.csv")
g_tub = load("limma_gse30122_tubulointerstitium_deg.csv")
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
n_b = panel(axes[0], g_glom, "GSE30122 Glomerulus: DKD vs control")
n_c = panel(axes[1], g_tub, "GSE30122 Tubulointerstitium: DKD vs control")
fig.tight_layout()
fig.savefig(os.path.join(SRC, "fig_geo_volcano_gse30122.png"), dpi=200)
plt.close(fig)
print(f"limma DEGs: GSE96804={n_a}, GSE30122 glom={n_b}, GSE30122 TI={n_c}")

# 拼装 Fig4（同 30 号脚本）
font_big = ImageFont.truetype("arial.ttf", 64)
def save300(im, name):
    im.save(os.path.join(SRC, name), dpi=(300, 300))

im_a = Image.open(os.path.join(SRC, "fig_geo_volcano_gse96804.png"))
im_bc = Image.open(os.path.join(SRC, "fig_geo_volcano_gse30122.png"))
half = im_bc.size[0] // 2
im_b = im_bc.crop((0, 0, half, im_bc.size[1]))
im_c = im_bc.crop((half, 0, im_bc.size[0], im_bc.size[1]))
H = max(im_a.size[1], im_b.size[1], im_c.size[1]) + 100
W = im_a.size[0] + im_b.size[0] + im_c.size[0]
canvas = Image.new("RGB", (W, H), "white")
x = 0
for letter, im in [("A", im_a), ("B", im_b), ("C", im_c)]:
    canvas.paste(im, (x, 100))
    d = ImageDraw.Draw(canvas)
    d.text((x + 20, 10), letter, font=font_big, fill="black")
    x += im.size[0]
save300(canvas, "Fig4_volcano_three_cohorts.png")
print("Fig4 saved")
