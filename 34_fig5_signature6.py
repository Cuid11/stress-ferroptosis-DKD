# -*- coding: utf-8 -*-
"""Fig5：6 基因签名（GSE30122肾小球三算法共识）双向验证 ROC
A: train 96804glom -> 30122glom / 30122tub
B: reverse train 30122glom -> 96804glom
C: GSE104948 独立投影（不再训练）
输出 figures/fig_geo_external_validation.png"""
import gzip, io, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score, roc_curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
FIG = os.path.join(BASE, "figures")
SIG6 = ["AMFR", "ATF4", "HMOX1", "IGFBP6", "NFE2L2", "PER1"]

expr9 = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
grp9 = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
grp9 = grp9[grp9.group.isin(["DN", "CTRL"])]
X9 = expr9[grp9.gsm].T
y9 = (grp9.group == "DN").astype(int).values

path = os.path.join(GEO, "GSE30122_series_matrix.txt.gz")
meta_lines, table_lines, in_table = [], [], False
with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"): in_table = True; continue
        if line.startswith("!series_matrix_table_end"): in_table = False; continue
        if in_table: table_lines.append(line)
        elif line.startswith("!Sample_source_name_ch1") or line.startswith("!Sample_geo_accession"):
            meta_lines.append(line.strip())
src = [x.strip('"') for x in [l for l in meta_lines if "source_name" in l][0].split("\t")[1:]]
gsm = [x.strip('"') for x in [l for l in meta_lines if "geo_accession" in l][0].split("\t")[1:]]
df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
ann = pd.read_csv(os.path.join(GEO, "gpl571_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m3 = df.loc[df.index.intersection(ann.probe_id)].copy()
m3["__sym"] = ann.set_index("probe_id").loc[m3.index, "gene_symbol"]
m3["__mean"] = m3.drop(columns="__sym").mean(axis=1)
m3 = m3.sort_values("__mean", ascending=False).drop_duplicates("__sym").drop(columns="__mean").set_index("__sym")
grp3 = pd.Series({g: ("glom_DKD" if "glomerul" in s.lower() and "dkd" in s.lower()
                      else "glom_CTRL" if "glomerul" in s.lower()
                      else "tub_DKD" if ("tubul" in s.lower() or "tubule" in s.lower()) and "dkd" in s.lower()
                      else "tub_CTRL" if ("tubul" in s.lower() or "tubule" in s.lower()) else "other")
                  for g, s in zip(gsm, src)})
g3 = grp3[grp3.isin(["glom_DKD", "glom_CTRL"])].index
t3 = grp3[grp3.isin(["tub_DKD", "tub_CTRL"])].index
X3g = m3[g3].T; y3g = grp3[g3].str.endswith("DKD").astype(int).values
X3t = m3[t3].T; y3t = grp3[t3].str.endswith("DKD").astype(int).values

def z(X): return (X - X.mean()) / X.std().replace(0, 1)

def fit_roc(Xtr, ytr, Xte, yte):
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
    clf.fit(z(Xtr[SIG6]).values, ytr)
    pv = clf.predict_proba(z(Xte[SIG6]).values)[:, 1]
    return roc_curve(yte, pv), roc_auc_score(yte, pv)

(fpr_g, tpr_g, _), auc_g = fit_roc(X9, y9, X3g, y3g)
(fpr_t, tpr_t, _), auc_t = fit_roc(X9, y9, X3t, y3t)
(fpr_r, tpr_r, _), auc_r = fit_roc(X3g, y3g, X9, y9)
print(f"96804glom->30122glom AUC={auc_g:.3f}; ->30122tub AUC={auc_t:.3f}; 30122glom->96804glom AUC={auc_r:.3f}")

plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
fig, axes = plt.subplots(1, 3, figsize=(15.5, 5))
ax = axes[0]
ax.plot(fpr_g, tpr_g, c="#d62728", lw=2, label=f"GSE30122 glomeruli AUC={auc_g:.2f}")
ax.plot(fpr_t, tpr_t, c="#1f77b4", lw=2, label=f"GSE30122 tubulointerstitium AUC={auc_t:.2f}")
ax.plot([0, 1], [0, 1], "k--", lw=0.8)
ax.set_title("A  External validation (trained in GSE96804 glomeruli)", fontsize=10.5)
ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity"); ax.legend(loc="lower right", fontsize=9)
ax = axes[1]
ax.plot(fpr_r, tpr_r, c="#2ca02c", lw=2, label=f"GSE96804 glomeruli AUC={auc_r:.2f}")
ax.plot([0, 1], [0, 1], "k--", lw=0.8)
ax.set_title("B  Reverse validation (trained in GSE30122 glomeruli)", fontsize=10.5)
ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity"); ax.legend(loc="lower right", fontsize=9)
ax = axes[2]
roc10 = pd.read_csv(os.path.join(BASE, "data", "results", "gse104948_roc.csv"))
ax.plot(roc10.fpr, roc10.tpr, c="#9467bd", lw=2, label="GSE104948 glomeruli AUC=0.91\n(95% CI 0.76–1.00)")
ax.plot([0, 1], [0, 1], "k--", lw=0.8)
ax.set_title("C  Independent projection (no retraining,\n7 DKD vs 18 living donors)", fontsize=10.5)
ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity"); ax.legend(loc="lower right", fontsize=9)
fig.suptitle("Six-gene stress-ferroptosis signature (HMOX1, NFE2L2, ATF4, PER1, IGFBP6, AMFR): cross-cohort validation", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIG, "fig_geo_external_validation.png"), dpi=200)
print("saved fig_geo_external_validation.png")
print("DONE")
