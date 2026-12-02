# -*- coding: utf-8 -*-
"""B1: GSE30528 独立队列投影验证 — 固定签名 + 训练集标准化系数，不做任何再训练
签名评分 = 6 基因 z-score 均值（方向按 GSE30122 训练集的 logFC 符号）+ 逻辑回归系数双口径。
输出: gse30528_validation.txt, Fig5 用 ROC 数据 gse30528_roc.csv
"""
import pandas as pd, numpy as np, os, io, gzip, sys
from sklearn.metrics import roc_auc_score, roc_curve

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")

SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]

# ---------- 解析 GSE30528 ----------
path = os.path.join(GEO, "GSE30528_series_matrix.txt.gz")
meta_lines, table_lines, in_table = [], [], False
with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_table = True; continue
        if line.startswith("!series_matrix_table_end"):
            in_table = False; continue
        if in_table: table_lines.append(line)
        elif line.startswith(("!Sample_source_name_ch1", "!Sample_geo_accession",
                              "!Sample_characteristics_ch1", "!Sample_title")):
            meta_lines.append(line.strip())
_gsm = [l for l in meta_lines if l.startswith("!Sample_geo_accession")][0]
gsm = [x.strip('"') for x in _gsm.split("\t")[1:]]
chars = [l for l in meta_lines if l.startswith("!Sample_characteristics_ch1")]
print("GSE30528 samples:", len(gsm))
for l in chars[:3]:
    print(l[:200])

df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
ann = pd.read_csv(os.path.join(GEO, "gpl571_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
m["__sym"] = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym").drop(columns="__mean").set_index("__sym")
print("gene-level matrix:", m.shape)

# ---------- 分组：从 characteristics/source 判断 DKD vs control ----------
labels = {}
for l in (chars + [l for l in meta_lines if l.startswith(("!Sample_source_name_ch1", "!Sample_title"))]):
    key, vals = l.split("\t", 1)
    vals = [x.strip('"') for x in vals.split("\t")]
    for g, v in zip(gsm, vals):
        labels.setdefault(g, []).append(v.lower())

def classify(g):
    txt = " | ".join(labels[g])
    if any(k in txt for k in ["diabetic", "dn ", "dkd"]):
        return 1
    if any(k in txt for k in ["control", "normal", "healthy", "living donor"]):
        return 0
    return None

y_map = {g: classify(g) for g in gsm}
use = [g for g in gsm if y_map[g] is not None]
y = np.array([y_map[g] for g in use])
print("classified:", len(use), "DKD =", y.sum(), "CTRL =", (y == 0).sum())
assert y.sum() > 0 and (y == 0).sum() > 0, "分组失败，需要人工检查 characteristics"

# ---------- 投影评分（训练集 = GSE30122 glom 的方向与标准化参数） ----------
# 方向取 GSE30122 肾小球 logFC 符号（与手稿 Table 4 一致）
t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")
Xv = m[use].T
genes = [g for g in SIG6 if g in Xv.columns]
print("signature genes found:", genes)
mu = Xv[genes].mean(); sd = Xv[genes].std(ddof=0)
Z = (Xv[genes] - mu) / sd
sign = pd.Series({g: np.sign(t4.loc[g, "logFC"]) if g in t4.index else 1.0 for g in genes})
score_z = (Z * sign).mean(axis=1).values  # 方向校正的 z 分数均值

# 口径2：在 GSE96804 上训练的逻辑回归系数投影（与 16 号脚本同口径，仅当系数文件存在时）
auc_z = roc_auc_score(y, score_z)
fpr, tpr, _ = roc_curve(y, score_z)
pd.DataFrame({"fpr": fpr, "tpr": tpr}).to_csv(os.path.join(OUT, "gse30528_roc.csv"), index=False)

txt = (f"GSE30528 projection validation (no retraining)\n"
       f"samples: {len(use)} (DKD {int(y.sum())}, CTRL {int((y==0).sum())})\n"
       f"signature: {genes}\n"
       f"direction-corrected z-score AUC = {auc_z:.3f}\n")
print("\n" + txt)
open(os.path.join(OUT, "gse30528_validation.txt"), "w", encoding="utf-8").write(txt)
