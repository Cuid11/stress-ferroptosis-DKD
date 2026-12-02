# -*- coding: utf-8 -*-
"""GSE96804 (GPL17586) 差异表达分析: DN 肾小球 vs 对照肾小球"""
import pandas as pd, numpy as np, gzip, os, io
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)

# ---- 1. 解析系列矩阵 ----
with gzip.open(os.path.join(GEO, "GSE96804_series_matrix.txt.gz"), "rt", errors="ignore") as f:
    lines = f.read().splitlines()
tbl_start = lines.index("!series_matrix_table_begin")
hdr = lines[tbl_start + 1].replace('"', "").split("\t")
samples = hdr[1:]
meta = {}
for ln in lines[:tbl_start]:
    if ln.startswith("!Sample_title"):
        meta["title"] = [x.replace('"', "") for x in ln.split("\t")[1:]]
    if ln.startswith("!Sample_geo_accession"):
        meta["gsm"] = [x.replace('"', "") for x in ln.split("\t")[1:]]
    if ln.startswith("!Sample_source_name_ch1"):
        meta["src"] = [x.replace('"', "") for x in ln.split("\t")[1:]]

df = pd.read_csv(io.StringIO("\n".join(lines[tbl_start + 1:])), sep="\t", index_col=0,
                 na_values=["null", ""]).iloc[:-0 or None]
df = df[~df.index.str.startswith("!")].astype(float)
df.index = df.index.str.strip('"')
print("matrix:", df.shape)
print("value range: %.2f ~ %.2f" % (np.nanmin(df.values), np.nanmax(df.values)))

# ---- 2. 分组 ----
group = {}
for i, gsm in enumerate(meta["gsm"]):
    t = (meta["title"][i] + " " + meta.get("src", [""])[i]).lower()
    if "control" in t:
        group[gsm] = "CTRL"
    elif "dn" in t or "diabetic" in t:
        group[gsm] = "DN"
    else:
        group[gsm] = "?"
from collections import Counter
print(Counter(group.values()))
assert set(group.values()) <= {"DN", "CTRL"}, "存在未识别分组"

# ---- 3. 探针 -> 基因（Bioconductor 注释表）----
ann = pd.read_csv(os.path.join(GEO, "gpl17586_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
print("probes matched to annotation:", m.shape[0], "/", df.shape[0])
m["__sym"] = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym")
m = m.drop(columns="__mean").set_index("__sym")
print("gene-level matrix:", m.shape)
m.to_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"))
pd.DataFrame({"gsm": samples, "group": [group[g] for g in samples]}).to_csv(
    os.path.join(GEO, "GSE96804_groups.csv"), index=False)

# ---- 4. Welch t + BH ----
dn = [g for g in samples if group[g] == "DN"]
ct = [g for g in samples if group[g] == "CTRL"]
print(f"DN={len(dn)}, CTRL={len(ct)}")
A, B = m[dn].values, m[ct].values
t, p = stats.ttest_ind(A, B, axis=1, equal_var=False, nan_policy="omit")
logfc = np.nanmean(A, 1) - np.nanmean(B, 1)
deg = pd.DataFrame({"gene": m.index, "logFC": logfc, "t": t, "p": p}).dropna()
deg["FDR"] = stats.false_discovery_control(deg["p"])
deg = deg.sort_values("p")
deg.to_csv(os.path.join(OUT, "deg_gse96804_glomerulus.csv"), index=False)
sig = deg[(deg.FDR < 0.05) & (deg.logFC.abs() > 0.585)]
print(f"DEGs (FDR<0.05 & |logFC|>0.585): {len(sig)} (up {(sig.logFC>0).sum()}, down {(sig.logFC<0).sum()})")
print("top10:\n", deg.head(10).to_string(index=False))

# ---- 5. 交集基因 ----
inter = [l.strip() for l in open(os.path.join(GEO, "intersection_genes.csv"), encoding="utf-8")
         if l.strip() and not l.lower().startswith("gene")]
sub = deg[deg.gene.isin(inter)].copy()
sub.to_csv(os.path.join(OUT, "intersection60_gse96804_glomerulus.csv"), index=False)
print(f"\n交集基因覆盖 {len(sub)}/60, FDR<0.05: {(sub.FDR<0.05).sum()}, FDR<0.1: {(sub.FDR<0.1).sum()}")
print(sub.head(20).to_string(index=False))

# ---- 6. 火山图 ----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei"]
fig, ax = plt.subplots(figsize=(7, 5.5))
x, y = deg.logFC, -np.log10(deg.p.clip(lower=1e-300))
s = (deg.FDR < 0.05) & (deg.logFC.abs() > 0.585)
ax.scatter(x[~s], y[~s], s=3, c="#bbbbbb", alpha=0.5, lw=0)
ax.scatter(x[s & (deg.logFC > 0)], y[s & (deg.logFC > 0)], s=4, c="#d62728", alpha=0.7, lw=0)
ax.scatter(x[s & (deg.logFC < 0)], y[s & (deg.logFC < 0)], s=4, c="#1f77b4", alpha=0.7, lw=0)
SIG6 = ["AMFR", "ATF4", "HMOX1", "IGFBP6", "NFE2L2", "PER1"]
MARK = ["GPX4", "FTH1", "FTL", "SLC7A11"]
lab = deg[deg.gene.isin(SIG6 + MARK)]
for _, row in lab.iterrows():
    ax.annotate(row.gene, (row.logFC, -np.log10(max(row.p, 1e-300))), fontsize=8,
                xytext=(4, 4), textcoords="offset points")
ax.set_title("GSE96804 glomeruli: DKD vs control", fontsize=12)
ax.set_xlabel("log2 FC"); ax.set_ylabel("-log10 P")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_geo_volcano_gse96804.png"), dpi=200)
print("saved volcano")
print("DONE")
