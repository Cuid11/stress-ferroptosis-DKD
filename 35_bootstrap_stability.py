# -*- coding: utf-8 -*-
"""A1: bootstrap 稳定性选择 — 双队列各 1000 次重采样，统计基因入选频率
复用 13_ml_signature.py 的三算法共识管线（LASSO + SVM-RFE + RF，≥2/3 共识）。
输出: stability_freq.csv, stability_summary.txt, Supplementary_Fig_S1_stability.png
"""
import pandas as pd, numpy as np, os, io, gzip, time
from sklearn.linear_model import LogisticRegressionCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.feature_selection import RFE
from sklearn.model_selection import StratifiedKFold

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "submission_figures")
B = 1000
SEED = 20261201
rng = np.random.default_rng(SEED)

genes60 = pd.read_csv(os.path.join(GEO, "intersection_genes.csv"))["gene"].tolist()

# ---------- GSE96804 glom ----------
expr = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
grp = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
grp = grp[grp["group"].isin(["DN", "CTRL"])]
X1 = expr[grp["gsm"]].T
y1 = (grp["group"] == "DN").astype(int).values

# ---------- GSE30122 glom（复用 16 号脚本解析） ----------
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
sel = [g for g, s in zip(gsm, src) if "glomerul" in s.lower()]
lab = [1 if "dkd" in s.lower() else 0 for s in src if "glomerul" in s.lower()]
X2 = m[sel].T
y2 = np.array(lab)

def select_once(X, y, genes, seed):
    """单次 bootstrap：三算法共识，返回入选基因集合"""
    idx1 = rng.choice(np.where(y == 1)[0], size=y.sum(), replace=True)
    idx0 = rng.choice(np.where(y == 0)[0], size=(y == 0).sum(), replace=True)
    idx = np.concatenate([idx1, idx0])
    Xb, yb = X.iloc[idx], y[idx]
    Xb = (Xb - Xb.mean()) / Xb.std(ddof=0)
    Xv = Xb.values
    lasso = LogisticRegressionCV(Cs=10, penalty="l1", solver="liblinear",
                                 cv=StratifiedKFold(3), max_iter=5000,
                                 random_state=seed, n_jobs=1)
    lasso.fit(Xv, yb)
    g_l = {g for g, c in zip(genes, lasso.coef_[0]) if abs(c) > 1e-6}
    rfe = RFE(SVC(kernel="linear"), n_features_to_select=6, step=2)
    rfe.fit(Xv, yb)
    g_s = {g for g, s in zip(genes, rfe.support_) if s}
    rf = RandomForestClassifier(n_estimators=400, random_state=seed, n_jobs=1)
    rf.fit(Xv, yb)
    g_r = set(pd.Series(rf.feature_importances_, index=genes).nlargest(6).index)
    return (g_l & g_s) | (g_l & g_r) | (g_s & g_r)

def run_cohort(X, y, label):
    genes = [g for g in genes60 if g in X.columns]
    X = X[genes]
    cnt = pd.Series(0, index=genes, dtype=float)
    t0 = time.time()
    for b in range(B):
        cnt[list(select_once(X, y, genes, SEED + b))] += 1
        if (b + 1) % 100 == 0:
            print(f"[{label}] {b+1}/{B} done, {time.time()-t0:.0f}s", flush=True)
    return (cnt / B).rename(label)

f1 = run_cohort(X1, y1, "GSE96804_glom")
f2 = run_cohort(X2, y2, "GSE30122_glom")
freq = pd.concat([f1, f2], axis=1).fillna(0)
freq.to_csv(os.path.join(OUT, "stability_freq.csv"))

lines = []
for thr in (0.5, 0.6, 0.7):
    core = freq[(freq >= thr).all(axis=1)].index.tolist()
    lines.append(f"threshold {thr:.0%} both cohorts: n={len(core)} -> {core}")
core60 = freq[(freq >= 0.6).all(axis=1)].index.tolist()
lines.append(f"\nTop by min-freq:\n{freq.min(axis=1).sort_values(ascending=False).head(12).to_string()}")
sig6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]
lines.append(f"\nOriginal SIG6 frequencies:\n{freq.loc[[g for g in sig6 if g in freq.index]].to_string()}")
txt = "\n".join(lines)
print("\n" + txt, flush=True)
open(os.path.join(OUT, "stability_summary.txt"), "w", encoding="utf-8").write(txt)

# ---------- 图：双队列频率散点 + 边际条形 ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7.5, 6.5), dpi=300)
ax.axvline(0.6, color="grey", ls="--", lw=1); ax.axhline(0.6, color="grey", ls="--", lw=1)
ax.scatter(freq.iloc[:, 0], freq.iloc[:, 1], s=28, c="#999999", alpha=0.7, zorder=2)
for g in freq.index:
    if freq.loc[g].min() >= 0.25:
        ax.annotate(g, (freq.loc[g, freq.columns[0]], freq.loc[g, freq.columns[1]]),
                    textcoords="offset points", xytext=(5, 4), fontsize=8,
                    fontweight="bold" if g in core60 else "normal",
                    color="#D55E00" if g in core60 else "#333333")
ax.set_xlabel(f"Selection frequency in {freq.columns[0]} (1000 bootstraps)")
ax.set_ylabel(f"Selection frequency in {freq.columns[1]} (1000 bootstraps)")
ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03)
ax.set_title(f"Stability selection: {len(core60)} genes >=60% in both cohorts", fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "Supplementary_Fig_S1_stability.png"))
print("figure saved")
