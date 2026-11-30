# -*- coding: utf-8 -*-
"""外部验证：GSE96804 训练的签名 → GSE30122 肾小球/肾小管间质 AUC"""
import gzip, io, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score, roc_curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "figures")

# ---- 发现队列 ----
expr = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
grp = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
grp = grp[grp.group.isin(["DN", "CTRL"])]
Xd = expr[grp.gsm].T
yd = (grp.group == "DN").astype(int).values

STRICT = ["JUN", "PDE4B", "ZFP36"]
CONSENSUS = ["CTNNB1", "EGFR", "HMGB1", "HSF1", "JUN", "PDE4B", "ZFP36"]

# ---- 解析 GSE30122 ----
path = os.path.join(GEO, "GSE30122_series_matrix.txt.gz")
meta_lines, table_lines, in_table = [], [], False
with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_table = True; continue
        if line.startswith("!series_matrix_table_end"):
            in_table = False; continue
        if in_table: table_lines.append(line)
        elif line.startswith("!Sample_source_name_ch1") or line.startswith("!Sample_geo_accession"):
            meta_lines.append(line.strip())
_src = [l for l in meta_lines if l.startswith("!Sample_source_name_ch1")][0]
_gsm = [l for l in meta_lines if l.startswith("!Sample_geo_accession")][0]
src = [x.strip('"') for x in _src.split("\t")[1:]]
gsm = [x.strip('"') for x in _gsm.split("\t")[1:]]
df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
ann = pd.read_csv(os.path.join(GEO, "gpl571_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
m["__sym"] = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym").drop(columns="__mean").set_index("__sym")
grp3 = pd.Series(index=gsm, dtype=object)
for g, s in zip(gsm, src):
    sl = s.lower()
    part = "glom" if "glomerul" in sl else ("tub" if "tubul" in sl else "other")
    dis = "DKD" if "dkd" in sl else ("CTRL" if "control" in sl else "other")
    grp3[g] = f"{part}_{dis}"

def validate(genes, tag):
    genes = [g for g in genes if g in m.index]
    mu, sd = Xd[genes].mean(), Xd[genes].std().replace(0, 1)
    Xtr = ((Xd[genes] - mu) / sd).values
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
    clf.fit(Xtr, yd)
    res = {}
    for part, label in [("glom", "肾小球"), ("tub", "肾小管间质")]:
        sel = grp3[grp3.isin([f"{part}_DKD", f"{part}_CTRL"])].index
        Xraw = m[sel].T[genes]
        Xv = ((Xraw - Xraw.mean()) / Xraw.std().replace(0, 1)).values  # 队列内 z-score（跨平台惯例）
        yv = grp3[sel].str.endswith("DKD").astype(int).values
        pv = clf.predict_proba(Xv)[:, 1]
        auc = roc_auc_score(yv, pv)
        res[part] = (yv, pv, auc)
        print(f"[{tag}] GSE30122 {label}: n={len(yv)} (DKD {yv.sum()}), AUC={auc:.3f}")
    return res

print("== strict (JUN, PDE4B, ZFP36) ==")
r_strict = validate(STRICT, "strict")
print("== consensus (7 genes) ==")
r_cons = validate(CONSENSUS, "consensus")

# ---- ROC 图 ----
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei"]
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
for ax, (tag, res) in zip(axes, [("strict 3基因", r_strict), ("consensus 7基因", r_cons)]):
    for part, label, c in [("glom", "肾小球", "#d62728"), ("tub", "肾小管间质", "#1f77b4")]:
        yv, pv, auc = res[part]
        fpr, tpr, _ = roc_curve(yv, pv)
        ax = axes[0] if tag.startswith("strict") else axes[1]
        ax.plot(fpr, tpr, c=c, label=f"GSE30122 {label} AUC={auc:.2f}")
    ax.plot([0, 1], [0, 1], "k--", lw=0.8)
    ax.set_title(f"外部验证 ({tag})"); ax.set_xlabel("1-特异度"); ax.set_ylabel("敏感度"); ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_geo_external_validation.png"), dpi=200)
pd.DataFrame({"gene": CONSENSUS, "in_strict": [g in STRICT for g in CONSENSUS]}).to_csv(
    os.path.join(OUT, "signature_genes.csv"), index=False)
print("saved fig_geo_external_validation.png")
print("DONE")
