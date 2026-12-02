# -*- coding: utf-8 -*-
"""单细胞定位点图：6 签名基因 × 肾细胞类型（normal vs T2DM/CKD）"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = r"D:\投稿\双热点基因\双热点基因"
df = pd.read_csv(os.path.join(BASE, "data", "results", "wmg_kidney_signature_expr.csv"))

CELLS = ["podocyte", "glomerular mesangial cell", "glomerular endothelial cell",
         "glomerular capillary endothelial cell", "parietal epithelial cell",
         "kidney proximal convoluted tubule epithelial cell",
         "epithelial cell of proximal tubule",
         "kidney loop of Henle thick ascending limb epithelial cell",
         "kidney distal convoluted tubule epithelial cell",
         "kidney connecting tubule epithelial cell",
         "kidney collecting duct principal cell",
         "kidney collecting duct intercalated cell",
         "kidney interstitial fibroblast", "pericyte", "kidney resident macrophage"]
GENES = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]
GROUPS = [("normal", "Normal"), ("type 2 diabetes mellitus", "T2DM"), ("chronic kidney disease", "CKD")]

fig, axes = plt.subplots(1, 3, figsize=(16, 6.5), sharey=True)
for ax, (dis, label) in zip(axes, GROUPS):
    sub = df[(df.disease == dis) & (df.cell_type.isin(CELLS))]
    for i, ct in enumerate(CELLS):
        for j, g in enumerate(GENES):
            r = sub[(sub.cell_type == ct) & (sub.gene == g)]
            if len(r) == 0 or pd.isna(r.mean_expr.iloc[0]):
                continue
            me, pc = r.mean_expr.iloc[0], (r.pct_expr.iloc[0] or 0)
            ax.scatter(j, i, s=max(pc, 0.01) * 900, c=me, cmap="RdYlBu_r",
                       vmin=1.4, vmax=2.8, edgecolors="#666666", linewidths=0.4)
    ax.set_xticks(range(len(GENES))); ax.set_xticklabels(GENES, rotation=30, ha="right", fontsize=10)
    ax.set_title(f"{label}", fontsize=12)
    ax.set_xlim(-0.6, len(GENES) - 0.4); ax.set_ylim(-0.6, len(CELLS) - 0.4)
    ax.invert_yaxis()
axes[0].set_yticks(range(len(CELLS)))
axes[0].set_yticklabels(CELLS, fontsize=10)
sm = plt.cm.ScalarMappable(cmap="RdYlBu_r", norm=plt.Normalize(1.4, 2.8))
fig.colorbar(sm, ax=axes, label="Standardised mean expression", shrink=0.6, pad=0.12)
fig.suptitle("Signature gene expression across human kidney cell types (CZ CELLxGENE expression-summary API)", fontsize=12)
fig.tight_layout(rect=[0, 0, 0.9, 0.95])
fig.savefig(os.path.join(BASE, "figures", "fig_sc_signature_celltypes.png"), dpi=200)
print("saved fig_sc_signature_celltypes.png")

# 打印 normal vs T2DM 关键细胞类型数值
for g in GENES:
    print(f"\n== {g} ==")
    for ct in ["podocyte", "glomerular mesangial cell", "epithelial cell of proximal tubule",
               "kidney proximal convoluted tubule epithelial cell"]:
        line = [f"  {ct[:45]:45s}"]
        for dis, _ in GROUPS:
            r = df[(df.disease == dis) & (df.cell_type == ct) & (df.gene == g)]
            line.append(f"{r.mean_expr.iloc[0]:.2f}" if len(r) and pd.notna(r.mean_expr.iloc[0]) else "--")
        print(" | ".join(line))
print("DONE")
