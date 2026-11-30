# -*- coding: utf-8 -*-
"""GEO模块步骤3：60交集基因 → 共识机器学习签名（LASSO + SVM-RFE + RF，取交集）"""
import pandas as pd, numpy as np, os
from sklearn.linear_model import LogisticRegressionCV
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.feature_selection import RFE
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

BASE = r"D:\投稿\双热点基因\双热点基因\data\geo"
expr = pd.read_csv(os.path.join(BASE, "GSE96804_expr_genelevel.csv"), index_col=0)
grp = pd.read_csv(os.path.join(BASE, "GSE96804_groups.csv"))
grp = grp[grp["group"].isin(["DN", "CTRL"])]
X = expr[grp["gsm"]].T
y = (grp["group"] == "DN").astype(int).values
genes = pd.read_csv(os.path.join(BASE, "intersection_genes.csv"))["gene"].tolist()
genes = [g for g in genes if g in X.columns]
print(f"ML input: {X.shape[0]} samples x {len(genes)} intersection genes")
X = X[genes]
Xs = (X - X.mean()) / X.std()
Xv = Xs.values

# ---- LASSO（L1 logistic）----
lasso = LogisticRegressionCV(Cs=20, penalty="l1", solver="liblinear",
                             cv=StratifiedKFold(5, shuffle=True, random_state=42),
                             max_iter=5000, random_state=42)
lasso.fit(Xv, y)
lasso_genes = [g for g, c in zip(genes, lasso.coef_[0]) if abs(c) > 1e-6]
print("LASSO selected:", lasso_genes)

# ---- SVM-RFE ----
rfe = RFE(SVC(kernel="linear", random_state=42), n_features_to_select=6, step=1)
rfe.fit(Xv, y)
svm_genes = [g for g, s in zip(genes, rfe.support_) if s]
print("SVM-RFE selected:", svm_genes)

# ---- RF 重要性 top ----
rf = RandomForestClassifier(n_estimators=800, random_state=42)
rf.fit(Xv, y)
imp = pd.Series(rf.feature_importances_, index=genes).sort_values(ascending=False)
rf_genes = imp.head(6).index.tolist()
print("RF top6:", rf_genes)
print("\nRF importance:\n", imp.head(15))

# ---- 共识 ----
consensus = sorted(set(lasso_genes) & set(svm_genes) | set(lasso_genes) & set(rf_genes) | set(svm_genes) & set(rf_genes))
strict = sorted(set(lasso_genes) & set(svm_genes) & set(rf_genes))
print("\nconsensus (>=2/3):", consensus)
print("strict (3/3):", strict)

# ---- 共识签名 AUC（5折交叉验证的 out-of-fold 预测）----
for name, gs in [("strict", strict), ("consensus", consensus)]:
    if not gs:
        continue
    Xs2 = Xs[gs].values
    clf = LogisticRegressionCV(Cs=10, penalty="l2", solver="liblinear", max_iter=3000, random_state=42)
    oof = cross_val_predict(clf, Xs2, y, cv=StratifiedKFold(5, shuffle=True, random_state=42), method="predict_proba")[:, 1]
    print(f"{name} signature 5-fold OOF AUC = {roc_auc_score(y, oof):.3f}  (genes: {gs})")

pd.DataFrame({"lasso": pd.Series(lasso_genes), "svm_rfe": pd.Series(svm_genes),
              "rf_top6": pd.Series(rf_genes)}).to_csv(os.path.join(BASE, "ml_selected_genes.csv"), index=False)
