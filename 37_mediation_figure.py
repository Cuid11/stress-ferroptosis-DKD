# -*- coding: utf-8 -*-
"""A2 图：AL -> 中介 -> 全因死亡 路径图（Fig3 新 panel 素材 / 独立 Fig）
读取 data/results/mediation_al_mortality.csv，绘制路径图。
"""
import pandas as pd, numpy as np, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

BASE = r"D:\投稿\双热点基因\双热点基因"
df = pd.read_csv(os.path.join(BASE, "data", "results", "mediation_al_mortality.csv"))
FIG = os.path.join(BASE, "submission_figures")

names = {"logGGT": "log(GGT)", "UA": "Uric acid", "logLDH": "log(LDH)",
         "IRON": "Serum iron", "logFER": "log(Ferritin)",
         "ferro_z": "Ferroptosis-prone z-score (4 markers)",
         "ferro_z5": "Ferroptosis-prone z-score (5 markers, n=289)"}
df = df[df["mediator"] != "ferro_z5"].copy()
df["label"] = df["mediator"].map(names)
df["sig"] = (df["ind_lo"] > 0) | (df["ind_hi"] < 0)

fig, ax = plt.subplots(figsize=(8.6, 6.8), dpi=300)
ax.set_xlim(0, 10); ax.set_ylim(-0.6, len(df) + 0.6); ax.axis("off")

# 节点
al = FancyBboxPatch((0.3, len(df)/2 - 0.45), 1.9, 0.9, boxstyle="round,pad=0.1",
                    fc="#D55E00", ec="none")
ax.add_patch(al)
ax.text(1.25, len(df)/2, "Allostatic load\n(per 1 point)", ha="center", va="center",
        color="white", fontsize=10, fontweight="bold")
mort = FancyBboxPatch((7.8, len(df)/2 - 0.45), 1.9, 0.9, boxstyle="round,pad=0.1",
                      fc="#333333", ec="none")
ax.add_patch(mort)
ax.text(8.75, len(df)/2, "All-cause\nmortality", ha="center", va="center",
        color="white", fontsize=10, fontweight="bold")

# 直接路径（归因到具体模型：复合物模型 vs GGT 单介质模型）
ggt = df[df["mediator"] == "logGGT"].iloc[0]
comp = df[df["mediator"] == "ferro_z"].iloc[0]
ax.add_patch(FancyArrowPatch((1.9, len(df)/2 + 0.55), (8.1, len(df)/2 + 0.55),
             connectionstyle="arc3,rad=-0.38", arrowstyle="-|>", mutation_scale=16,
             color="#666666", lw=1.4, ls="--"))
ax.text(5.0, len(df) + 0.28,
        f"direct effect  β′ = {comp['direct_cp']:.3f} (composite model) / "
        f"{ggt['direct_cp']:.3f} (GGT-only model)   (total effect β = {comp['total_c']:.3f})",
        ha="center", fontsize=8.2, color="#666666")

# 各中介路径（统计量收进框内第二行，不再外挂标签、不压箭头）
ys = np.linspace(len(df) - 0.6, 0.4, len(df))
for (_, r), y in zip(df.iterrows(), ys):
    color = "#0072B2" if r["sig"] else "#999999"
    lw = 2.4 if r["sig"] else 1.2
    box = FancyBboxPatch((3.55, y - 0.4), 2.9, 0.8, boxstyle="round,pad=0.08",
                         fc="white", ec=color, lw=lw)
    ax.add_patch(box)
    ax.text(5.0, y + 0.19, r["label"], ha="center", va="center", fontsize=7.8, color=color)
    star = "*" if r["sig"] else ""
    ax.text(5.0, y - 0.19,
            f"indirect {r['indirect']:.3f} ({r['ind_lo']:.3f}, {r['ind_hi']:.3f}){star}  "
            f"prop. {r['prop_med']*100:.1f}%",
            ha="center", va="center", fontsize=6.6, color=color)
    ax.add_patch(FancyArrowPatch((2.25, len(df)/2 - 0.2), (3.5, y),
                 connectionstyle="arc3,rad=0.12", arrowstyle="-|>", mutation_scale=11,
                 color=color, lw=lw * 0.7))
    ax.add_patch(FancyArrowPatch((6.5, y), (7.75, len(df)/2 - 0.2),
                 connectionstyle="arc3,rad=0.12", arrowstyle="-|>", mutation_scale=11,
                 color=color, lw=lw * 0.7))

ax.text(0.3, -0.45,
        "Survey-weighted product-of-coefficients; bootstrap 1,000 replicates; M3 covariate set.  *95% CI excludes 0.",
        fontsize=7.5, color="#666666")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "Fig_mediation_path.png"))
print("saved Fig_mediation_path.png")
print(df[["mediator", "n", "indirect", "ind_lo", "ind_hi", "prop_med", "sig"]].to_string())
