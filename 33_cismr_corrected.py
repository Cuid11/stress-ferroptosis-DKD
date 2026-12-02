# -*- coding: utf-8 -*-
"""cis-MR 修正版：Wald ratio SE 加入暴露测量误差项（delta 法）+ F>10 过滤 + BH-FDR
输入：data/results/cismr_signature6.csv（由 25_cismr.py 生成）
输出：data/results/cismr_signature6_corrected.csv + figures/fig_cismr_forest.png
Var(WR) ≈ se_o²/be² + bo²·se_e²/be⁴（暴露与结局独立）"""
import os, math
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "figures")

df = pd.read_csv(os.path.join(OUT, "cismr_signature6.csv"))
be, se_e = df["beta_e"].values, df["se_e"].values
bo, se_o = df["beta_out"].values, df["se_out"].values

df["F_stat"] = (be / se_e) ** 2
df["wald_beta"] = bo / be
df["wald_se_old"] = se_o / np.abs(be)  # 旧公式：忽略暴露误差
df["wald_se"] = np.sqrt(se_o ** 2 / be ** 2 + bo ** 2 * se_e ** 2 / be ** 4)  # delta 法完整式
df["wald_p"] = 2 * stats.norm.sf(np.abs(df["wald_beta"] / df["wald_se"]))
df["wald_lo"] = df["wald_beta"] - 1.96 * df["wald_se"]
df["wald_hi"] = df["wald_beta"] + 1.96 * df["wald_se"]
df["wald_fdr"] = stats.false_discovery_control(df["wald_p"])
df["instrument_valid"] = (df["p_perm"] < 0.05) & (df["F_stat"] > 10)

cols = ["gene", "tissue", "variant", "rsid", "beta_e", "se_e", "F_stat", "p_perm",
        "beta_out", "se_out", "wald_beta", "wald_se_old", "wald_se", "wald_p", "wald_fdr", "instrument_valid"]
df[cols].to_csv(os.path.join(OUT, "cismr_signature6_corrected.csv"), index=False)

print(df[["gene", "tissue", "F_stat", "p_perm", "wald_beta", "wald_se_old", "wald_se",
          "wald_p", "wald_fdr", "instrument_valid"]].round(4).to_string(index=False))

valid = df[df["instrument_valid"]]
print(f"\n通过 p_perm<0.05 且 F>10 的工具: {len(valid)}/{len(df)}")
print(valid[["gene", "tissue", "wald_beta", "wald_se", "wald_p"]].round(4).to_string(index=False))

# ---- 森林图（按 wald_beta 排序，有效工具加粗标色）----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

d = df.sort_values("wald_beta").reset_index(drop=True)
d["label"] = d.gene + " (" + d.tissue.map({"blood": "whole blood", "kidney": "kidney cortex"}) + ")"
fig, ax = plt.subplots(figsize=(8.5, 6))
y = np.arange(len(d))
colors = ["#d62728" if v else "#7f7f7f" for v in d["instrument_valid"]]
ax.errorbar(d.wald_beta, y, xerr=1.96 * d.wald_se, fmt="o", c="#2c7fb8", capsize=3)
for i, (b, yy, c) in enumerate(zip(d.wald_beta, y, colors)):
    ax.plot(b, yy, "o", c=c, ms=7)
ax.axvline(0, c="k", lw=0.8, ls="--")
ax.set_yticks(y); ax.set_yticklabels(d.label, fontsize=10)
ax.set_xlabel("Wald ratio beta (DKD logOR per expression unit; delta-method SE)")
ax.set_title("cis-MR: signature gene expression to DKD\n(red = instruments passing permutation p<0.05 and F>10; grey = exploratory)", fontsize=9.5)
xmax = (d.wald_beta + 1.96 * d.wald_se).max()
for i, r in d.iterrows():
    ax.text(xmax * 1.05, i, f"p={r.wald_p:.3f} q={r.wald_fdr:.3f}", va="center",
            ha="left", fontsize=8, color="#555555")
ax.set_xlim(right=xmax * 1.7)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_cismr_forest.png"), dpi=200)
print("saved fig_cismr_forest.png")
print("DONE")
