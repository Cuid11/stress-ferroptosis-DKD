# -*- coding: utf-8 -*-
"""60基因集 null 对照：随机抽样 200 次 × 相同三算法共识管线
问题：任意 60 个 GO stress/FerrDb 基因是否也能得到 AUC 0.8+ 的签名？
设计：从 GO stress(484) ∪ FerrDb(969) 全集中随机抽 60 个基因，
     在与真实签名完全相同的管线（GSE30122 训练：LASSO+SVM-RFE+RF ≥2/3 共识）
     下计算 OOF AUC 与跨队列迁移 AUC（GSE30122→GSE96804）。
输出：data/results/null_control_60genes.csv / null_control_summary.txt / Supplementary_Fig_S3_null_control.png
"""
import pandas as pd, numpy as np, os, io, gzip, time
from sklearn.linear_model import LogisticRegressionCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.feature_selection import RFE
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
FIG = os.path.join(BASE, "submission_figures")
N_ITER = 200
SEED = 20261202
rng = np.random.default_rng(SEED)

genes60 = pd.read_csv(os.path.join(GEO, "intersection_genes.csv"))["gene"].tolist()
go = pd.read_csv(os.path.join(GEO, "stress_genes_go.csv"))["gene"].tolist()
fe = pd.read_csv(os.path.join(GEO, "ferrdb_human_genes.csv"))["gene"].tolist()
pool_all = sorted(set(go) | set(fe))
print("背景池: GO %d + FerrDb %d -> 并集 %d, 真实交集 %d" % (len(go), len(fe), len(pool_all), len(genes60)), flush=True)

# ---------- GSE30122 glom（训练队列，同 35 号脚本解析） ----------
def load_gse30122():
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
    return m[sel].T, np.array(lab)

# ---------- GSE96804 glom（迁移测试队列） ----------
def load_gse96804():
    expr = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
    grp = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
    grp = grp[grp["group"].isin(["DN", "CTRL"])]
    X = expr[grp["gsm"]].T
    y = (grp["group"] == "DN").astype(int).values
    return X, y

X2, y2 = load_gse30122()   # 训练
X1, y1 = load_gse96804()   # 迁移测试
print("GSE30122:", X2.shape, "DKD=%d" % y2.sum(), "| GSE96804:", X1.shape, "DKD=%d" % y1.sum(), flush=True)

# 背景池限制为两个队列都检测到的基因
pool = [g for g in pool_all if g in X2.columns and g in X1.columns]
print("可投影背景池: %d 基因" % len(pool), flush=True)

def stdz(Xtr, Xte):
    mu, sd = Xtr.mean(), Xtr.std()
    sd[sd == 0] = 1.0
    return (Xtr - mu) / sd, (Xte - mu) / sd

def consensus_select(Xv, y, genes, seed):
    """与 13/35 号脚本一致的三算法共识（≥2/3）"""
    lasso = LogisticRegressionCV(Cs=20, penalty="l1", solver="liblinear",
                                 cv=StratifiedKFold(5, shuffle=True, random_state=seed),
                                 max_iter=5000, random_state=seed)
    lasso.fit(Xv, y)
    lg = set(g for g, c in zip(genes, lasso.coef_[0]) if abs(c) > 1e-6)
    rfe = RFE(SVC(kernel="linear", random_state=seed), n_features_to_select=6, step=1)
    rfe.fit(Xv, y)
    sg = set(g for g, s in zip(genes, rfe.support_) if s)
    rf = RandomForestClassifier(n_estimators=800, random_state=seed)
    rf.fit(Xv, y)
    rg = set(pd.Series(rf.feature_importances_, index=genes).sort_values(ascending=False).head(6).index)
    return sorted((lg & sg) | (lg & rg) | (sg & rg))

def run_pipeline(gset):
    """真实管线：GSE30122 共识选择 -> OOF AUC + 迁移 GSE96804 AUC"""
    gset = [g for g in gset if g in X2.columns and g in X1.columns]
    Xs2, _ = stdz(X2[gset], X2[gset])
    sel = consensus_select(Xs2.values, y2, gset, SEED)
    if len(sel) < 2:
        return None, None, sel
    # OOF（训练队列内 5 折）
    Xs_sel = Xs2[sel].values
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=SEED)
    oof = cross_val_predict(clf, Xs_sel, y2, cv=StratifiedKFold(5, shuffle=True, random_state=SEED),
                            method="predict_proba")[:, 1]
    oof_auc = roc_auc_score(y2, oof)
    # 迁移：GSE30122 训练 -> GSE96804 测试（与手稿 17 号脚本一致：各队列内独立 z-score）
    Xs2t, _ = stdz(X2[sel], X2[sel])
    Xs1t, _ = stdz(X1[sel], X1[sel])
    clf2 = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=SEED)
    clf2.fit(Xs2t.values, y2)
    p1 = clf2.predict_proba(Xs1t.values)[:, 1]
    tr_auc = roc_auc_score(y1, p1)
    # 正向迁移：同一签名在 GSE96804 重拟合 -> GSE30122 测试（手稿主方向 0.829）
    clf3 = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=SEED)
    clf3.fit(Xs1t.values, y1)
    p2 = clf3.predict_proba(Xs2t.values)[:, 1]
    fwd_auc = roc_auc_score(y2, p2)
    return oof_auc, tr_auc, fwd_auc, sel

# ---------- 真实 60 基因集 ----------
t0 = time.time()
real_oof, real_tr, real_fwd, real_sel = run_pipeline(genes60)
print("真实集: 共识基因 %s" % real_sel, flush=True)
print("真实集: OOF AUC = %.3f | 反向迁移 AUC = %.3f | 正向迁移 AUC = %.3f | 耗时 %.1fs"
      % (real_oof, real_tr, real_fwd, time.time() - t0), flush=True)

# ---------- 200 次 null ----------
rows = []
for i in range(N_ITER):
    gs = list(rng.choice(pool, size=60, replace=False))
    try:
        oof, tr, fwd, sel = run_pipeline(gs)
    except Exception as e:
        oof, tr, fwd, sel = None, None, None, []
    rows.append({"iter": i, "oof_auc": oof, "transfer_auc": tr, "forward_auc": fwd, "n_consensus": len(sel)})
    if (i + 1) % 20 == 0:
        el = time.time() - t0
        print("null %d/%d | 已耗时 %.0fs | 预计总 %.0fs" % (i + 1, N_ITER, el, el / (i + 1) * N_ITER), flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, "null_control_60genes.csv"), index=False)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "null_control_60genes.csv"), index=False)

p_oof = (1 + (res.oof_auc >= real_oof).sum()) / (1 + res.oof_auc.notna().sum())
p_tr = (1 + (res.transfer_auc >= real_tr).sum()) / (1 + res.transfer_auc.notna().sum())
p_fwd = (1 + (res.forward_auc >= real_fwd).sum()) / (1 + res.forward_auc.notna().sum())
summary = f"""60-gene null control (random resampling from GO-stress ∪ FerrDb union, n={len(pool)} background genes)
iterations: {N_ITER} | pipeline: identical 3-algorithm consensus (LASSO+SVM-RFE+RF), signature selection in GSE30122
REAL 60-gene set: OOF AUC = {real_oof:.3f} | reverse transfer (GSE30122->GSE96804) = {real_tr:.3f} | forward transfer (refit GSE96804->GSE30122) = {real_fwd:.3f}
NULL distribution: OOF AUC median {res.oof_auc.median():.3f} (95% range {res.oof_auc.quantile(0.025):.3f}-{res.oof_auc.quantile(0.975):.3f})
                   reverse transfer median {res.transfer_auc.median():.3f} (95% range {res.transfer_auc.quantile(0.025):.3f}-{res.transfer_auc.quantile(0.975):.3f})
                   forward transfer median {res.forward_auc.median():.3f} (95% range {res.forward_auc.quantile(0.025):.3f}-{res.forward_auc.quantile(0.975):.3f})
empirical P (OOF >= real):     {p_oof:.4f}
empirical P (reverse >= real): {p_tr:.4f}
empirical P (forward >= real): {p_fwd:.4f}
null OOF>=0.90: {(res.oof_auc>=0.90).sum()}/{N_ITER} | null reverse>=0.80: {(res.transfer_auc>=0.80).sum()}/{N_ITER} | null forward>=0.80: {(res.forward_auc>=0.80).sum()}/{N_ITER}
"""
io.open(os.path.join(OUT, "null_control_summary.txt"), "w", encoding="utf-8").write(summary)
print(summary, flush=True)

# ---------- 图 ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
for ax, col, real, lab in [(axes[0], "oof_auc", real_oof, "OOF AUC (GSE30122)"),
                           (axes[1], "transfer_auc", real_tr, "Reverse transfer AUC (train 30122 → 96804)"),
                           (axes[2], "forward_auc", real_fwd, "Forward transfer AUC (refit 96804 → 30122)")]:
    ax.hist(res[col].dropna(), bins=25, color="#9ecae1", edgecolor="white")
    ax.axvline(real, color="#d62728", lw=2, label="Real 60-gene set (%.3f)" % real)
    ax.set_xlabel(lab); ax.set_ylabel("null iterations")
    ax.legend(frameon=False, fontsize=9)
axes[0].set_title("Null control: random 60-gene sets (n=%d)" % N_ITER)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "Supplementary_Fig_S3_null_control.png"), dpi=200)
print("DONE", flush=True)
