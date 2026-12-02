# -*- coding: utf-8 -*-
"""拔高项20: KPMP/CELLxGENE 人肾 snRNA-seq 图谱 donor-level 复验
与 scripts/39_wilson2022_donorlevel.py 完全同管线:
  podocyte / PT 细胞, log1p(CP10k) 细胞级归一, donor×细胞类型 pseudobulk
  6基因逐基因 + 方向校正签名分数(GSE30122肾小球logFC方向) donor-level Wilcoxon
分组依据 obs['Conditions.Subtype'] (obs['disease'] 仅 normal/CKD/AKI, 无法区分DKD):
  DKD  = 'Diabetic Kidney Disease'
  CTRL = 'Healthy Reference Tissue' + 'Living Donor Healthy Reference Tissue (KPMP)'
PT 纳入全部 4 个 proximal tubule 标签 (主标签 + segment 1/2/3)
139万细胞分块读取, 避免整矩阵进内存
输出: data/results/kpmp_donorlevel.csv / kpmp_signature_score.csv
      submission_figures/Supplementary_Fig_S4_kpmp_donor.png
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
H5 = os.path.join(BASE, "data", "singlecell", "human_kidney_snrna_kpmp.h5ad")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "submission_figures")
SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]
CHUNK = 50000

t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")
SIGN = {g: float(np.sign(t4.loc[g, "logFC"])) for g in SIG6}
print("direction signs (GSE30122 glom):", SIGN)

a = ad.read_h5ad(H5, backed="r")
obs = a.obs
n = obs.shape[0]
print("cells:", n)

# ---- 分组: Conditions.Subtype ----
subtype = obs["Conditions.Subtype"].astype(str)
DKD_LABELS = {"Diabetic Kidney Disease"}
CTRL_LABELS = {"Healthy Reference Tissue", "Living Donor Healthy Reference Tissue (KPMP)"}
grp = pd.Series(np.where(subtype.isin(DKD_LABELS), "DKD",
                         np.where(subtype.isin(CTRL_LABELS), "CTRL", "DROP")), index=obs.index)
print(grp.value_counts())

# ---- 细胞类型: podocyte + 全部 proximal tubule 标签 ----
ct_raw = obs["cell_type"].astype(str).str.lower()
is_pod = ct_raw.str.contains("podocyte")
is_pt = ct_raw.str.contains("proximal tubule") & ~is_pod
ct = pd.Series(np.where(is_pod, "Podocyte", np.where(is_pt, "PT", "DROP")), index=obs.index)
print(ct.value_counts())

mask = ((grp != "DROP") & (ct != "DROP")).values
print("cells kept:", mask.sum())
sub_obs = pd.DataFrame({"donor_id": obs["donor_id"].astype(str).values[mask],
                        "grp": grp.values[mask], "ct": ct.values[mask]})
print(sub_obs.groupby(["ct", "grp"])["donor_id"].nunique())

var = a.var
name_col = "feature_name" if "feature_name" in var.columns else var.columns[0]
sym2idx = {s: i for i, s in enumerate(var[name_col])}
genes = [g for g in SIG6 if g in sym2idx]
print("genes found:", genes)
gidx = np.array([sym2idx[g] for g in genes])

# ---- 分块读取: 行总和 + 6基因列 ----
keep_idx = np.where(mask)[0]
tot = np.zeros(len(keep_idx), dtype=np.float64)
gx = np.zeros((len(keep_idx), len(genes)), dtype=np.float64)
pos = 0
for i0 in range(0, n, CHUNK):
    i1 = min(i0 + CHUNK, n)
    Xc = a.X[i0:i1, :]
    if sp.issparse(Xc):
        Xc = Xc.tocsr()
        sums = np.asarray(Xc.sum(axis=1)).ravel()
        sub = Xc[:, gidx].toarray()
    else:
        sums = Xc.sum(axis=1)
        sub = np.asarray(Xc[:, gidx])
    m = mask[i0:i1]
    k = m.sum()
    tot[pos:pos + k] = sums[m]
    gx[pos:pos + k, :] = sub[m]
    pos += k
    print(f"chunk {i0}-{i1}: kept {k}")
assert pos == len(keep_idx)

tot[tot == 0] = 1
Xn = np.log1p(gx * 1e4 / tot[:, None])
dfx = pd.DataFrame(Xn, columns=genes)
dfx[["donor_id", "grp", "ct"]] = sub_obs[["donor_id", "grp", "ct"]].values

pb = dfx.groupby(["ct", "donor_id", "grp"])[genes].mean().reset_index()
cells_per = dfx.groupby(["ct", "donor_id"]).size().rename("n_cells").reset_index()
pb = pb.merge(cells_per, on=["ct", "donor_id"])
pb.to_csv(os.path.join(OUT, "kpmp_donorlevel.csv"), index=False)

rows = []
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for k, ctname in enumerate(["Podocyte", "PT"]):
    d = pb[pb.ct == ctname].copy()
    Z = (d[genes] - d[genes].mean()) / d[genes].std(ddof=0)
    d["sig_score"] = sum(Z[g] * SIGN[g] for g in genes) / len(genes)
    for g in genes + ["sig_score"]:
        x1 = d.loc[d.grp == "DKD", g]
        x0 = d.loc[d.grp == "CTRL", g]
        u, p = stats.mannwhitneyu(x1, x0, alternative="two-sided")
        rows.append({"cell_type": ctname, "gene": g,
                     "DKD_median": round(x1.median(), 3), "CTRL_median": round(x0.median(), 3),
                     "DKD_mean": round(x1.mean(), 3), "CTRL_mean": round(x0.mean(), 3),
                     "direction_discovery": SIGN.get(g, ""), "wilcoxon_P": round(p, 4),
                     "n_DKD": len(x1), "n_CTRL": len(x0)})
    ax = axes[k]
    for grpname, color, off in [("CTRL", "#1f77b4", -0.12), ("DKD", "#d62728", 0.12)]:
        dd = d[d.grp == grpname]
        for g_i, g in enumerate(genes + ["sig_score"]):
            ax.scatter(np.full(len(dd), g_i + off), dd[g], c=color, s=22, alpha=0.85,
                       label=grpname if g_i == 0 else None, edgecolors="white", linewidths=0.4)
            ax.hlines(dd[g].median(), g_i + off - 0.09, g_i + off + 0.09, color=color, lw=1.6)
    ax.set_xticks(range(len(genes) + 1))
    ax.set_xticklabels(genes + ["signature\nscore"], fontsize=8.5, rotation=30)
    p_sig = [r for r in rows if r["cell_type"] == ctname and r["gene"] == "sig_score"][0]["wilcoxon_P"]
    p_txt = "P < 0.0001" if p_sig < 0.0001 else f"P = {p_sig:.4f}"
    ax.set_title(f"{'A' if k == 0 else 'B'}  {ctname} — donor-level expression (KPMP)\n"
                 f"signature score Wilcoxon {p_txt}", fontsize=10)
    ax.set_ylabel("mean log1p(CP10k) / z-score")
    ax.legend(fontsize=9)
    ax.axvline(len(genes) - 0.5, color="grey", ls=":", lw=0.8)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "kpmp_signature_score.csv"), index=False)
n_dkd = sub_obs[sub_obs.grp == "DKD"]["donor_id"].nunique()
n_ctl = sub_obs[sub_obs.grp == "CTRL"]["donor_id"].nunique()
fig.suptitle(f"Donor-level replication of the six-gene stress-ferroptosis signature\n"
             f"(KPMP/CELLxGENE human kidney snRNA-seq; {n_dkd} DKD vs {n_ctl} reference donors)", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIG, "Supplementary_Fig_S4_kpmp_donor.png"), dpi=200)
print(res.to_string(index=False))
print("donors: DKD =", n_dkd, " CTRL =", n_ctl)
print("DONE")
