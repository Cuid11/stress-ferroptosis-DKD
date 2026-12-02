# -*- coding: utf-8 -*-
"""36b: GSE30528 逐基因统计（供补充材料 Table S10）
复用 36 号脚本的加载与分组逻辑，输出每基因: GSE30122 logFC / 组间均差 / 方向一致性 / 单基因 AUC / Wilcoxon P
"""
import pandas as pd, numpy as np, os, io, gzip
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]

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

df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
ann = pd.read_csv(os.path.join(GEO, "gpl571_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
m["__sym"] = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym").drop(columns="__mean").set_index("__sym")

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

Xv = m[use].T
t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")

rows = []
for g in SIG6:
    if g not in Xv.columns:
        rows.append([g, "—", "—", "not projectable", "—", "—"]); continue
    v = Xv[g].values
    md = v[y == 1].mean() - v[y == 0].mean()
    lfc = t4.loc[g, "logFC"] if g in t4.index else np.nan
    direction = "concordant" if np.sign(md) == np.sign(lfc) else "discordant"
    auc = roc_auc_score(y, v)
    p = mannwhitneyu(v[y == 1], v[y == 0], alternative="two-sided").pvalue
    rows.append([g, "%+.3f" % lfc, "%+.3f" % md, direction, "%.3f" % auc,
                 "%.1e" % p if p >= 1e-4 else "< 1e-4"])
    print(rows[-1])

res = pd.DataFrame(rows, columns=["Gene", "log2FC GSE30122 glom", "Mean difference GSE30528 (DKD - CTRL)",
                                  "Direction", "Single-gene AUC", "Wilcoxon P"])
res.to_csv(os.path.join(OUT, "gse30528_per_gene.csv"), index=False)
print("saved gse30528_per_gene.csv")
