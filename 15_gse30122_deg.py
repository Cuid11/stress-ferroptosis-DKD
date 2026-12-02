# -*- coding: utf-8 -*-
"""GSE30122 (GPL571) 差异表达分析: DKD vs 对照, 分肾小球/肾小管间质"""
import gzip, io, os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)

# ---------- 1. 解析 series matrix ----------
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
src = pd.Series([x.strip('"') for x in _src.split("\t")[1:]])
gsm = pd.Series([x.strip('"') for x in _gsm.split("\t")[1:]])
df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
df.index = df.index.str.strip('"')
df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
assert list(df.columns) == list(gsm), "样本顺序不一致"
print("matrix:", df.shape)

grp = pd.Series(index=gsm.values, dtype=object)
for g, s in zip(gsm, src):
    sl = s.lower()
    part = "glom" if "glomerul" in sl else ("tub" if "tubul" in sl or "tubule" in sl else "other")
    dis = "DKD" if "dkd" in sl else ("CTRL" if "control" in sl else "other")
    grp[g] = f"{part}_{dis}"
print(grp.value_counts())

# ---------- 2. 数值范围检查 ----------
mx, mn = np.nanmax(df.values), np.nanmin(df.values)
print(f"value range: {mn:.2f} ~ {mx:.2f}")
if mx > 100:  # 非 log 尺度
    df = np.log2(df.clip(lower=1))
    print("applied log2 transform")

# ---------- 3. 探针 -> 基因 ----------
ann = pd.read_csv(os.path.join(GEO, "gpl571_probe2gene.csv"))
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
sym = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__sym"] = sym
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym")  # 每基因取均值最高探针
m = m.drop(columns="__mean").set_index("__sym")
print("gene-level matrix:", m.shape)

# ---------- 4. Welch t + BH ----------
def deg(g1, g0, tag):
    A = m[grp.index[grp == g1]].values
    B = m[grp.index[grp == g0]].values
    t, p = stats.ttest_ind(A, B, axis=1, equal_var=False, nan_policy="omit")
    logfc = np.nanmean(A, 1) - np.nanmean(B, 1)
    q = stats.false_discovery_control(np.nan_to_num(p, nan=1.0))
    r = pd.DataFrame({"gene": m.index, "logFC": logfc, "t": t, "p": p, "FDR": q})
    r = r.sort_values("p")
    r.to_csv(os.path.join(OUT, f"deg_gse30122_{tag}.csv"), index=False)
    sig = r[(r.FDR < 0.05) & (r.logFC.abs() > 0.585)]
    print(f"[{tag}] {g1}(n={A.shape[1]}) vs {g0}(n={B.shape[1]}): FDR<0.05 & |logFC|>0.585 -> {len(sig)} DEGs "
          f"(up {(sig.logFC>0).sum()}, down {(sig.logFC<0).sum()})")
    # 交集基因
    inter = [l.strip() for l in open(os.path.join(GEO, "intersection_genes.csv"), encoding="utf-8")
             if l.strip() and not l.lower().startswith("gene")]
    sub = r[r.gene.isin(inter)].copy()
    sub.to_csv(os.path.join(OUT, f"intersection60_gse30122_{tag}.csv"), index=False)
    print(f"  交集基因覆盖 {len(sub)}/60, 其中 FDR<0.1: {(sub.FDR<0.1).sum()}")
    print(sub.head(15).to_string(index=False))
    return r, sig

r_glom, sig_glom = deg("glom_DKD", "glom_CTRL", "glomerulus")
r_tub, sig_tub = deg("tub_DKD", "tub_CTRL", "tubulointerstitium")

# ---------- 5. 火山图 ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei"]
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for ax, (r, title) in zip(axes, [(r_glom, "Glomerulus"), (r_tub, "Tubulointerstitium")]):
    x, y = r.logFC, -np.log10(r.p.clip(lower=1e-300))
    sig = (r.FDR < 0.05) & (r.logFC.abs() > 0.585)
    ax.scatter(x[~sig], y[~sig], s=3, c="#bbbbbb", alpha=0.5, lw=0)
    ax.scatter(x[sig & (r.logFC > 0)], y[sig & (r.logFC > 0)], s=4, c="#d62728", alpha=0.7, lw=0)
    ax.scatter(x[sig & (r.logFC < 0)], y[sig & (r.logFC < 0)], s=4, c="#1f77b4", alpha=0.7, lw=0)
    SIG6 = ["AMFR", "ATF4", "HMOX1", "IGFBP6", "NFE2L2", "PER1"]
    MARK = ["GPX4", "FTH1", "FTL", "SLC7A11"]
    top = r[r.gene.isin(SIG6 + MARK)]
    for _, row in top.iterrows():
        ax.annotate(row.gene, (row.logFC, -np.log10(max(row.p, 1e-300))), fontsize=8,
                    xytext=(4, 4), textcoords="offset points")
    ax.set_title(f"GSE30122 {title}: DKD vs control", fontsize=12)
    ax.set_xlabel("log2 FC"); ax.set_ylabel("-log10 P")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_geo_volcano_gse30122.png"), dpi=200)
print("saved volcano:", os.path.join(FIG, "fig_geo_volcano_gse30122.png"))
print("DONE")
