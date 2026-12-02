# -*- coding: utf-8 -*-
"""签名评估汇总：6基因(30122glom共识) vs 7基因(96804共识) vs strict3
所有 train/test 组合 + 嵌套CV OOF，为投稿统一签名提供真实数字"""
import gzip, io, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegressionCV, LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.feature_selection import RFE
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")

SIG6 = ["AMFR", "ATF4", "HMOX1", "IGFBP6", "NFE2L2", "PER1"]
SIG7 = ["CTNNB1", "EGFR", "HMGB1", "HSF1", "JUN", "PDE4B", "ZFP36"]
SIG3 = ["JUN", "PDE4B", "ZFP36"]

# ---- GSE96804 肾小球 ----
expr9 = pd.read_csv(os.path.join(GEO, "GSE96804_expr_genelevel.csv"), index_col=0)
grp9 = pd.read_csv(os.path.join(GEO, "GSE96804_groups.csv"))
grp9 = grp9[grp9.group.isin(["DN", "CTRL"])]
X9 = expr9[grp9.gsm].T
y9 = (grp9.group == "DN").astype(int).values

# ---- GSE30122（重建基因级矩阵，与17号一致）----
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
def z_by(X, ref): return (X - ref.mean()) / ref.std().replace(0, 1)

print(f"96804glom n={len(y9)} (DKD {y9.sum()}); 30122glom n={len(y3g)} (DKD {y3g.sum()}); 30122tub n={len(y3t)} (DKD {y3t.sum()})\n")

def ev(tag, sig, Xtr, ytr, Xte, yte):
    sig = [g for g in sig if g in Xtr.columns and g in Xte.columns]
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
    clf.fit(z(Xtr[sig]).values, ytr)
    auc = roc_auc_score(yte, clf.predict_proba(z(Xte[sig]).values)[:, 1])
    print(f"{tag:44s} AUC={auc:.3f}  ({len(sig)} genes)")
    return auc

rows = {}
for name, sig in [("SIG6", SIG6), ("SIG7", SIG7), ("SIG3", SIG3)]:
    print(f"===== {name}: {sig} =====")
    rows[(name, "96804->30122glom")] = ev("train 96804glom -> test 30122glom", sig, X9, y9, X3g, y3g)
    rows[(name, "96804->30122tub")]  = ev("train 96804glom -> test 30122tub ", sig, X9, y9, X3t, y3t)
    rows[(name, "30122glom->96804")]  = ev("train 30122glom -> test 96804glom", sig, X3g, y3g, X9, y9)
    print()

# ---- 嵌套CV：外层5折，内层做三算法共识选择（无泄漏 OOF）----
def select_consensus(Xtr, ytr, genes):
    Xs = z(Xtr[genes]).values
    lasso = LogisticRegressionCV(Cs=20, penalty="l1", solver="liblinear",
                                 cv=StratifiedKFold(5, shuffle=True, random_state=42),
                                 max_iter=5000, random_state=42)
    lasso.fit(Xs, ytr)
    l_g = [g for g, c in zip(genes, lasso.coef_[0]) if abs(c) > 1e-6]
    rfe = RFE(SVC(kernel="linear", random_state=42), n_features_to_select=6, step=1).fit(Xs, ytr)
    s_g = [g for g, s in zip(genes, rfe.support_) if s]
    rf = RandomForestClassifier(n_estimators=800, random_state=42).fit(Xs, ytr)
    r_g = pd.Series(rf.feature_importances_, index=genes).nlargest(6).index.tolist()
    return sorted(set(l_g) & set(s_g) | set(l_g) & set(r_g) | set(s_g) & set(r_g))

inter = pd.read_csv(os.path.join(GEO, "intersection_genes.csv"))["gene"].tolist()

def nested_cv(tag, X, y):
    genes = [g for g in inter if g in X.columns]
    skf = StratifiedKFold(5, shuffle=True, random_state=42)
    oof = np.full(len(y), np.nan)
    sel_log = []
    for tr, te in skf.split(X, y):
        Xtr, Xte = X.iloc[tr], X.iloc[te]
        cons = select_consensus(Xtr, y[tr], genes)
        sel_log.append(cons)
        if not cons:
            continue
        clf = LogisticRegression(C=1.0, max_iter=3000, random_state=42)
        clf.fit(z(Xtr[cons]).values, y[tr])
        oof[te] = clf.predict_proba(z(Xte[cons]).values)[:, 1]
    ok = ~np.isnan(oof)
    auc = roc_auc_score(y[ok], oof[ok])
    print(f"[{tag}] nested-CV OOF AUC={auc:.3f}; 各折选择: {sel_log}")
    return auc

print("\n===== 嵌套CV（选择过程也在折内，无泄漏） =====")
rows[("NEST", "30122glom")] = nested_cv("30122 glom", X3g, y3g)
rows[("NEST", "96804glom")] = nested_cv("96804 glom", X9, y9)

pd.DataFrame([(k[0], k[1], v) for k, v in rows.items()],
             columns=["signature", "eval", "AUC"]).to_csv(
    os.path.join(OUT, "signature_evaluation.csv"), index=False)
print("\nsaved signature_evaluation.csv")
print("DONE")
