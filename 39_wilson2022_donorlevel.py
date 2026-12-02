# -*- coding: utf-8 -*-
"""A3: Wilson 2022 (Nat Commun) 人肾皮质 snRNA-seq donor-level 复验
11 donors: 6 normal vs 5 T2DM; 细胞类型注释齐全 (podocyte / PT)
分析: 每 donor×细胞类型 伪 bulk (log1p(CPM/1e4) 细胞级归一后取均值)
  1) 6 基因逐基因 donor-level Wilcoxon (DKD vs CTRL)
  2) 方向校正签名分数 (GSE30122 肾小球 logFC 方向) donor-level Wilcoxon
输出: data/results/wilson2022_donorlevel.csv / wilson2022_signature_score.csv
      submission_figures/Supplementary_Fig_S2_wilson2022_donor.png (Supplementary Figure S2)
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os

BASE = r"D:\投稿\双热点基因\双热点基因"
H5 = os.path.join(BASE, "data", "singlecell", "wilson2022_dkd.h5ad")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "submission_figures")
SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]

t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")
SIGN = {g: float(np.sign(t4.loc[g, "logFC"])) for g in SIG6}
print("direction signs (GSE30122 glom):", SIGN)

a = ad.read_h5ad(H5, backed="r")
obs = a.obs
var = a.var
sym2idx = {s: i for i, s in enumerate(var["feature_name"])}
genes = [g for g in SIG6 if g in sym2idx]
print("genes found:", genes)
gidx = [sym2idx[g] for g in genes]

# 只取 podocyte / PT 细胞
mask = obs["cell_type"].isin(["podocyte", "epithelial cell of proximal tubule"]).values
sub_obs = obs.loc[mask, ["donor_id", "disease", "cell_type"]].copy()
sub_obs["grp"] = np.where(sub_obs.disease == "normal", "CTRL", "DKD")
sub_obs["ct"] = np.where(sub_obs.cell_type == "podocyte", "Podocyte", "PT")
print(sub_obs.groupby(["ct", "grp"])["donor_id"].nunique())

X = a.X[mask, :][:, gidx]          # cells x 6 (sparse, raw counts)
if sp.issparse(X):
    X = X.tocsr()
tot = a.X[mask, :].sum(axis=1)
tot = np.asarray(tot).ravel()
tot[tot == 0] = 1

# log1p(CPM/1e4)
if sp.issparse(X):
    Xn = X.multiply(1e4 / tot[:, None])
    Xn = Xn.log1p().toarray()
else:
    Xn = np.log1p(X * 1e4 / tot[:, None])
dfx = pd.DataFrame(Xn, columns=genes, index=sub_obs.index)
dfx[["donor_id", "grp", "ct"]] = sub_obs[["donor_id", "grp", "ct"]].values

# donor x celltype pseudobulk
pb = dfx.groupby(["ct", "donor_id", "grp"])[genes].mean().reset_index()
cells_per = dfx.groupby(["ct", "donor_id"]).size().rename("n_cells").reset_index()
pb = pb.merge(cells_per, on=["ct", "donor_id"])
pb.to_csv(os.path.join(OUT, "wilson2022_donorlevel.csv"), index=False)

rows = []
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for k, ct in enumerate(["Podocyte", "PT"]):
    d = pb[pb.ct == ct].copy()
    # z-score across donors per gene
    Z = (d[genes] - d[genes].mean()) / d[genes].std(ddof=0)
    d["sig_score"] = sum(Z[g] * SIGN[g] for g in genes) / len(genes)
    for g in genes + ["sig_score"]:
        x1 = d.loc[d.grp == "DKD", g]
        x0 = d.loc[d.grp == "CTRL", g]
        u, p = stats.mannwhitneyu(x1, x0, alternative="two-sided")
        rows.append({"cell_type": ct, "gene": g,
                     "DKD_median": round(x1.median(), 3), "CTRL_median": round(x0.median(), 3),
                     "DKD_mean": round(x1.mean(), 3), "CTRL_mean": round(x0.mean(), 3),
                     "direction_discovery": SIGN.get(g, ""), "wilcoxon_P": round(p, 4),
                     "n_DKD": len(x1), "n_CTRL": len(x0)})
    ax = axes[k]
    for grp, color, off in [("CTRL", "#1f77b4", -0.12), ("DKD", "#d62728", 0.12)]:
        dd = d[d.grp == grp]
        for g_i, g in enumerate(genes + ["sig_score"]):
            ax.scatter(np.full(len(dd), g_i + off), dd[g], c=color, s=22, alpha=0.85,
                       label=grp if g_i == 0 else None, edgecolors="white", linewidths=0.4)
            ax.hlines(dd[g].median(), g_i + off - 0.09, g_i + off + 0.09, color=color, lw=1.6)
    ax.set_xticks(range(len(genes) + 1))
    ax.set_xticklabels(genes + ["signature\nscore"], fontsize=8.5, rotation=30)
    p_sig = [r for r in rows if r["cell_type"] == ct and r["gene"] == "sig_score"][0]["wilcoxon_P"]
    ax.set_title(f"{'A' if k == 0 else 'B'}  {ct} — donor-level expression (Wilson 2022)\n"
                 f"signature score Wilcoxon P = {p_sig:.4f}", fontsize=10)
    ax.set_ylabel("mean log1p(CP10k) / z-score")
    ax.legend(fontsize=9)
    ax.axvline(len(genes) - 0.5, color="grey", ls=":", lw=0.8)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "wilson2022_signature_score.csv"), index=False)
fig.suptitle("Donor-level replication of the six-gene stress-ferroptosis signature "
             "(Wilson et al. 2022, kidney cortex snRNA-seq; 5 T2DM vs 6 control donors)", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIG, "Supplementary_Fig_S2_wilson2022_donor.png"), dpi=200)
print(res.to_string(index=False))
print("DONE")
