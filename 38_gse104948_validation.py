# -*- coding: utf-8 -*-
"""B1: GSE104948 (NEPTUNE 肾小球) 独立队列投影验证
固定 6 基因签名 + 方向校正 z-score，不做任何再训练。
探针注释走 mygene.info（transcript cluster ID -> gene symbol），缓存本地。
输出: gse104948_validation.txt, gse104948_roc.csv
"""
import pandas as pd, numpy as np, os, io, gzip, json, time
import urllib.request
from sklearn.metrics import roc_auc_score, roc_curve

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]

# ---------- 解析矩阵 ----------
path = os.path.join(GEO, "GSE104948-GPL22945_series_matrix.txt.gz")
meta, tbl, in_t = [], [], False
with gzip.open(path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            in_t = True; continue
        if line.startswith("!series_matrix_table_end"):
            in_t = False; continue
        if in_t: tbl.append(line)
        elif line.startswith(("!Sample_geo_accession", "!Sample_characteristics_ch1",
                              "!Sample_source_name_ch1", "!Sample_title")):
            meta.append(line.strip())
gsm = [x.strip('"') for x in [l for l in meta if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
print("samples:", len(gsm))
chars = [l for l in meta if l.startswith("!Sample_characteristics_ch1")]
for l in chars[:6]:
    print(l[:150])

df = pd.read_csv(io.StringIO("".join(tbl)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
print("probe matrix:", df.shape)

# ---------- 探针 -> 基因（mygene.info 批量，带缓存） ----------
cache = os.path.join(GEO, "gpl22945_probe2gene.csv")
if os.path.exists(cache):
    ann = pd.read_csv(cache)
else:
    ids = df.index.tolist()
    rows = []
    for i in range(0, len(ids), 1000):
        batch = ids[i:i + 1000]
        req = urllib.request.Request(
            "https://mygene.info/v3/query",
            data=("q=" + ",".join(batch) + "&scopes=affy_huex_2_st_v2,reporter,ensembl.transcript,probeset"
                  "&fields=symbol&species=human").encode(),
            headers={"Content-Type": "application/x-www-form-urlencoded", "User-Agent": "Mozilla/5.0"})
        for attempt in range(8):
            try:
                resp = json.loads(urllib.request.urlopen(req, timeout=120).read())
                break
            except Exception as e:
                print("mygene retry", attempt + 1, e, flush=True); time.sleep(10)
        else:
            raise RuntimeError("mygene failed")
        for r in resp:
            rows.append({"probe_id": str(r.get("query")), "gene_symbol": r.get("symbol")})
        print(f"annotated {i + len(batch)}/{len(ids)}", flush=True)
        time.sleep(0.5)
    ann = pd.DataFrame(rows)
    ann.to_csv(cache, index=False)
ann = ann[ann.gene_symbol.notna() & (ann.gene_symbol != "")].drop_duplicates("probe_id")
m = df.loc[df.index.intersection(ann.probe_id)].copy()
m["__sym"] = ann.set_index("probe_id").loc[m.index, "gene_symbol"]
m["__mean"] = m.drop(columns="__sym").mean(axis=1)
m = m.sort_values("__mean", ascending=False).drop_duplicates("__sym").drop(columns="__mean").set_index("__sym")
print("gene-level:", m.shape)

# ---------- 分组 ----------
labels = {}
for l in chars + [l for l in meta if l.startswith(("!Sample_source_name_ch1", "!Sample_title"))]:
    vals = [x.strip('"') for x in l.split("\t")[1:]]
    for g, v in zip(gsm, vals):
        labels.setdefault(g, []).append(v.lower())

def classify(g):
    txt = " | ".join(labels[g])
    if "living donor" in txt or "healthy" in txt or "control" in txt:
        return 0
    if "diabetic nephropathy" in txt or ("diabetes" in txt and "kidney" in txt) or " dkd" in txt:
        return 1
    return None

ymap = {g: classify(g) for g in gsm}
uncl = [g for g in gsm if ymap[g] is None]
use = [g for g in gsm if ymap[g] is not None]
y = np.array([ymap[g] for g in use])
print("DKD:", int(y.sum()), "CTRL:", int((y == 0).sum()), "unclassified:", len(uncl))
if uncl:
    for g in uncl[:10]:
        print("  ?", g, " | ".join(labels[g])[:120])

# ---------- 投影 ----------
t4 = pd.read_csv(os.path.join(OUT, "intersection60_gse30122_glomerulus.csv")).set_index("gene")
X = m[use].T
genes = [g for g in SIG6 if g in X.columns]
print("genes found:", genes)
Z = (X[genes] - X[genes].mean()) / X[genes].std(ddof=0)
sign = pd.Series({g: np.sign(t4.loc[g, "logFC"]) if g in t4.index else 1.0 for g in genes})
score = (Z * sign).mean(axis=1).values
auc = roc_auc_score(y, score)
fpr, tpr, _ = roc_curve(y, score)
pd.DataFrame({"fpr": fpr, "tpr": tpr}).to_csv(os.path.join(OUT, "gse104948_roc.csv"), index=False)
# 单基因方向一致性
conc = []
for g in genes:
    fc = X.loc[y == 1, g].mean() - X.loc[y == 0, g].mean()
    conc.append(f"{g}: 30122 {t4.loc[g,'logFC']:+.3f} -> 104948 {fc:+.3f} ({'concordant' if np.sign(fc)==np.sign(t4.loc[g,'logFC']) else 'discordant'})")
txt = (f"GSE104948 (NEPTUNE glomeruli) independent projection validation (no retraining)\n"
       f"samples: {len(use)} (DKD {int(y.sum())}, CTRL {int((y==0).sum())})\n"
       f"direction-corrected z-score AUC = {auc:.3f}\n" + "\n".join(conc) + "\n")
print("\n" + txt)
open(os.path.join(OUT, "gse104948_validation.txt"), "w", encoding="utf-8").write(txt)
