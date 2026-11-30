# -*- coding: utf-8 -*-
"""反向验证：GSE30122肾小球训练签名 → GSE96804肾小球验证 + 合并队列CV"""
import gzip, io, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegressionCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.feature_selection import RFE
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
inter = [l.strip() for l in open(os.path.join(GEO, "intersection_genes.csv"), encoding="utf-8")
         if l.strip() and not l.lower().startswith("gene")]

# ---- GSE30122 肾小球基因级矩阵（重建，与15号脚本一致）----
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
                      else "glom_CTRL" if "glomerul" in s.lower() else "other")
                  for g, s in zip(gsm, src)})
sel3 = grp3[grp3 != "other"].index
X3 = m3[sel3].T; y3 = grp3[sel3].str.endswith("DKD").astype(int).values
print("GSE30122 glom:", X3.shape, "DKD:", y3.sum())

# ---- GSE96804 肾小球 ----
expr9 = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
grp9 = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
grp9 = grp9[grp9.group.isin(["DN", "CTRL"])]
X9 = expr9[grp9.gsm].T
y9 = (grp9.group == "DN").astype(int).values

genes = [g for g in inter if g in X3.columns and g in X9.columns]
print("共同交集基因:", len(genes))

def zscore(X): return (X - X.mean()) / X.std().replace(0, 1)
X3z = zscore(X3[genes]); X9z = zscore(X9[genes])

# ---- 在 30122 肾小球上三算法筛选 ----
Xv, yv = X3z.values, y3
lasso = LogisticRegressionCV(Cs=20, penalty="l1", solver="liblinear",
                             cv=StratifiedKFold(5, shuffle=True, random_state=42), max_iter=5000, random_state=42)
lasso.fit(Xv, yv)
lasso_g = [g for g, c in zip(genes, lasso.coef_[0]) if abs(c) > 1e-6]
rfe = RFE(SVC(kernel="linear", random_state=42), n_features_to_select=6, step=1).fit(Xv, yv)
svm_g = [g for g, s in zip(genes, rfe.support_) if s]
rf = RandomForestClassifier(n_estimators=800, random_state=42).fit(Xv, yv)
rf_g = pd.Series(rf.feature_importances_, index=genes).nlargest(6).index.tolist()
print("LASSO:", lasso_g)
print("SVM-RFE:", svm_g)
print("RF top6:", rf_g)
cons = sorted(set(lasso_g) & set(svm_g) | set(lasso_g) & set(rf_g) | set(svm_g) & set(rf_g))
print("consensus(>=2/3):", cons)

# ---- 反向验证：30122 训练 → 96804 肾小球 ----
if cons:
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
    clf.fit(X3z[cons].values, y3)
    auc9 = roc_auc_score(y9, clf.predict_proba(X9z[cons].values)[:, 1])
    # 训练集 OOF
    oof = cross_val_predict(LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42),
                            X3z[cons].values, y3, cv=StratifiedKFold(5, shuffle=True, random_state=42), method="predict_proba")[:, 1]
    print(f"训练集 30122glom OOF AUC = {roc_auc_score(y3, oof):.3f}")
    print(f"反向验证 96804glom AUC = {auc9:.3f}")

# ---- 合并队列（各自 z-score 后合并）5折CV ----
Xall = pd.concat([X9z[genes], X3z[genes]])
yall = np.concatenate([y9, y3])
clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
oof = cross_val_predict(clf, Xall.values, yall, cv=StratifiedKFold(5, shuffle=True, random_state=42), method="predict_proba")[:, 1]
print(f"合并队列(60基因) 5-fold OOF AUC = {roc_auc_score(yall, oof):.3f}, n={len(yall)}")
print("DONE")
