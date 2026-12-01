# -*- coding: utf-8 -*-
"""B1 v2: GSE104948 (ERCB 肾小球, Brainarray ENTREZG CDF) 独立队列投影验证
修正点:
1) 分组用 Sample_title 前缀: DN=DKD, LD=living donor 对照 (FSGS/MCD/RPGN/TN 不用)
2) 探针 ID = <Entrez>_at, 6 个签名基因直接按 Entrez 取行, 不需要 mygene
签名方向取 GSE30122 肾小球 logFC 符号 (与 Fig5 一致), 不再训练。
"""
import pandas as pd, numpy as np, os, io, gzip
from sklearn.metrics import roc_auc_score, roc_curve

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")

# Entrez IDs (Brainarray HGU133Plus2_Hs_ENTREZG v19 probe names)
ENTREZ = {"HMOX1": "3162_at", "NFE2L2": "4780_at", "ATF4": "468_at",
          "PER1": "5187_at", "IGFBP6": "3489_at", "AMFR": "267_at"}

path = os.path.join(GEO, "GSE104948-GPL22945_series_matrix.txt.gz")
titles, tbl, in_t = None, [], False
with gzip.open(path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_t = True; continue
        if line.startswith("!series_matrix_table_end"):
            in_t = False; continue
        if in_t:
            tbl.append(line)
        elif line.startswith("!Sample_title"):
            titles = [x.strip('"') for x in line.strip().split("\t")[1:]]

df = pd.read_csv(io.StringIO("".join(tbl)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
print("matrix:", df.shape)

# 分组
def grp(t):
    tt = t.upper()
    if "-GLOM-DN" in tt: return 1
    if "-GLOM-LD" in tt: return 0
    return None
y_map = {g: grp(t) for g, t in zip(df.columns, titles)}
use = [g for g, v in y_map.items() if v is not None]
y = np.array([y_map[g] for g in use])
print(f"DKD={int(y.sum())}  LD={int((y==0).sum())}  other={len(df.columns)-len(use)}")

# 取签名基因行
found = {g: p for g, p in ENTREZ.items() if p in df.index}
missing = [g for g in ENTREZ if g not in found]
print("found:", found, "| missing:", missing)
X = pd.DataFrame({g: df.loc[p, use] for g, p in found.items()})  # samples x genes

# 方向校正 z-score
t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")
Z = (X - X.mean()) / X.std(ddof=0)
sign = pd.Series({g: np.sign(t4.loc[g, "logFC"]) if g in t4.index else 1.0 for g in X.columns})
print("signs:", dict(sign))
score = (Z * sign).mean(axis=1).values
auc = roc_auc_score(y, score)
fpr, tpr, _ = roc_curve(y, score)
pd.DataFrame({"fpr": fpr, "tpr": tpr}).to_csv(os.path.join(OUT, "gse104948_roc.csv"), index=False)

conc = []
for g in X.columns:
    fc = X.loc[y == 1, g].mean() - X.loc[y == 0, g].mean()
    ref = t4.loc[g, "logFC"] if g in t4.index else np.nan
    conc.append(f"{g}: GSE30122 logFC {ref:+.3f} -> GSE104948 mean-diff {fc:+.3f} "
                f"({'concordant' if np.sign(fc) == np.sign(ref) else 'DISCORDANT'})")

txt = (f"GSE104948 (ERCB glomeruli, Brainarray ENTREZG CDF) independent projection validation (no retraining)\n"
       f"samples: {len(use)} (DKD {int(y.sum())}, living-donor controls {int((y==0).sum())})\n"
       f"genes projected: {len(found)}/6 {sorted(found)}\n"
       f"direction-corrected z-score AUC = {auc:.3f}\n" + "\n".join(conc) + "\n")
print("\n" + txt)
open(os.path.join(OUT, "gse104948_validation.txt"), "w", encoding="utf-8").write(txt)
