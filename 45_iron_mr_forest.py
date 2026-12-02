# -*- coding: utf-8 -*-
"""Fig 13: 铁状态双样本MR森林图 (4暴露 x 3估计器)"""
import pandas as pd, numpy as np, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

BASE = r"D:\投稿\双热点基因\双热点基因"
res = pd.read_csv(os.path.join(BASE, "data", "results", "iron_mr_dm_nephropathy.csv"))
ua = pd.read_csv(os.path.join(BASE, "data", "results", "urate_mr_dm_nephropathy.csv"))
res = pd.concat([res, ua], ignore_index=True)
res["trait"] = pd.Categorical(res["trait"], ["Iron", "Ferritin", "TSAT", "TIBC", "Serum urate"])
res = res.sort_values("trait")

ests = [("IVW", "IVW_OR", "IVW_lo", "IVW_hi", "#d62728", "IVW_p"),
        ("Weighted median", "WM_OR", "WM_lo", "WM_hi", "#1f77b4", "WM_p"),
        ("MR-Egger", "Egger_OR", None, None, "#2ca02c", "Egger_p")]

fig, ax = plt.subplots(figsize=(9.4, 5.8))
yticks, ylabels = [], []
y = 0
for _, r in res.iterrows():
    center = y - 1.0
    for j, (name, oc, lo, hi, color, pc) in enumerate(ests):
        y -= 1
        orv, p = r[oc], r[pc]
        ax.scatter(orv, y, c=color, s=48, zorder=3)
        if lo and not pd.isna(r[lo]):
            ax.plot([r[lo], r[hi]], [y, y], c=color, lw=1.8, zorder=2)
        lab = f"{name}: OR {orv:.2f}"
        if lo and not pd.isna(r[lo]):
            lab += f" ({r[lo]:.2f}\u2013{r[hi]:.2f})"
        lab += f", P = {p}"
        ax.text(2.42, y, lab, va="center", fontsize=8.4, color=color, clip_on=False)
    yticks.append(center); ylabels.append(f"{r['trait']}\nn = {r['n_snp']} SNPs, min F = {r['min_F']:.0f}")
    y -= 1.6

ax.axvline(1.0, color="grey", ls="--", lw=1)
ax.set_xscale("log")
ax.set_xlim(0.45, 2.4)
ax.set_xticks([0.5, 0.67, 1.0, 1.5, 2.0])
ax.set_xticklabels(["0.50", "0.67", "1.00", "1.50", "2.00"])
ax.xaxis.set_minor_formatter(NullFormatter())
ax.minorticks_off()
ax.set_ylim(y - 0.5, 0.2)
ax.set_yticks(yticks)
ax.set_yticklabels(ylabels, fontsize=9, fontweight="bold")
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Odds ratio for diabetic nephropathy per 1-SD higher genetically proxied biomarker (log scale)", fontsize=9.5)
ax.set_title("Two-sample Mendelian randomisation: iron status and serum urate \u2192 diabetic nephropathy\n"
             "(Bell et al. 2021 / Cho et al. 2024 instruments vs FinnGen R11 DM_NEPHROPATHY; all estimates null)", fontsize=10)
for s in ["top", "right", "left"]:
    ax.spines[s].set_visible(False)
fig.subplots_adjust(left=0.16, right=0.60, top=0.86, bottom=0.13)
fig.savefig(os.path.join(BASE, "submission_figures", "Fig11_iron_MR_forest.png"), dpi=200)
print("saved Fig11_iron_MR_forest.png")
