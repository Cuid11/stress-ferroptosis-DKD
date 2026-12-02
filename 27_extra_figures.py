# -*- coding: utf-8 -*-
"""补图：cis-MR 森林图 + LINCS 候选药物条形图"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "figures")

# ---- cis-MR 森林图 ----
df = pd.read_csv(os.path.join(OUT, "cismr_signature6.csv"))
df["label"] = df.gene + " (" + df.tissue.map({"blood": "whole blood", "kidney": "kidney cortex"}) + ")"
df = df.sort_values("wald_beta")
fig, ax = plt.subplots(figsize=(8, 5.5))
y = range(len(df))
ax.errorbar(df.wald_beta, y, xerr=[df.wald_beta - (df.wald_beta - 1.96 * df.wald_se),
                                   (df.wald_beta + 1.96 * df.wald_se) - df.wald_beta],
            fmt="o", c="#2c7fb8", capsize=3)
ax.axvline(0, c="k", lw=0.8, ls="--")
ax.set_yticks(list(y)); ax.set_yticklabels(df.label, fontsize=10)
ax.set_xlabel("Wald ratio beta (DKD logOR per expression unit)")
ax.set_title("cis-MR: signature gene expression to DKD (Wald ratio; points = estimate, bars = 95% CI)", fontsize=9.5)
for i, (_, r) in enumerate(df.iterrows()):
    ax.text(ax.get_xlim()[1] * 0.99, i, f"p={r.wald_p}", va="center", ha="right", fontsize=8, color="#555555")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_cismr_forest.png"), dpi=200)
print("saved fig_cismr_forest.png")

# ---- LINCS 条形图 ----
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for ax, (f, title) in zip(axes, [("lincs_local_lincs_chem_down.csv", "Drugs reversing the DKD up-regulated signature"),
                                 ("lincs_local_lincs_chem_up.csv", "Drugs reversing the DKD down-regulated signature")]):
    d = pd.read_csv(os.path.join(OUT, f), index_col=0).reset_index().rename(columns={'index': 'term'}).head(10)
    d = d.sort_values("p", ascending=False)
    names = [t.split("-", 1)[-1].replace("-", " ")[:22] for t in d.term]
    ax.barh(names, -d.p.map(lambda x: __import__("math").log10(x)), color="#d62728" if "down" in f else "#1f77b4")
    ax.set_xlabel("-log10 P")
    ax.set_title(title, fontsize=11)
    ax.axvline(-__import__("math").log10(0.05), ls="--", c="k", lw=0.8)
fig.suptitle("LINCS L1000 drug repositioning (reverse match to DKD glomerular signature)", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIG, "fig_lincs_drugs.png"), dpi=200)
print("saved fig_lincs_drugs.png")
print("DONE")
