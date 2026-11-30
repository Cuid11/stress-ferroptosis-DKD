# -*- coding: utf-8 -*-
"""GEO模块步骤1：FerrDb 人类铁死亡基因 + GO应激基因集 → 交集"""
import pandas as pd, numpy as np, os, urllib.request, gzip, io, re

BASE = r"D:\投稿\双热点基因\双热点基因\data"
FDB = os.path.join(BASE, "ferrdb", "ferroptosis_early_preview_upto20231231")
OUT = os.path.join(BASE, "geo")
os.makedirs(OUT, exist_ok=True)

# ---- 1. FerrDb 人类铁死亡基因（driver+suppressor+marker，验证级/筛选级都收）----
ferr = set()
for f in ["driver.csv", "suppressor.csv", "marker.csv"]:
    df = pd.read_csv(os.path.join(FDB, f))
    symcol = "Symbol" if "Symbol" in df.columns else "Symbol_or_reported_abbr"
    human = df[df["Exp_organism"].astype(str).str.contains("Human", case=False, na=False)]
    genes = set(human[symcol].dropna().astype(str))
    print(f, "human gene entries:", len(genes))
    ferr |= genes
print("FerrDb human union:", len(ferr))

# ---- 2. 应激基因集：GO BP 中皮质醇/糖皮质激素/应激反应条目 ----
u = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=GO_Biological_Process_2023"
req = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"})
raw = urllib.request.urlopen(req, timeout=300).read()
try:
    txt = gzip.decompress(raw).decode("utf-8", "ignore")
except Exception:
    txt = raw.decode("utf-8", "ignore")
stress_terms = {}
for line in txt.splitlines():
    parts = line.split("\t")
    if len(parts) < 3:
        continue
    name = parts[0].lower()
    if any(k in name for k in ["cortisol", "glucocorticoid", "corticosteroid",
                               "psychosocial", "stress response", "stress-activated",
                               "response to stress", "catecholamine", "epinephrine",
                               "norepinephrine", "sympathetic", "hypothalamic"]):
        genes = [g for g in parts[2:] if g]
        stress_terms[parts[0]] = genes
srg = set()
for k, v in stress_terms.items():
    print(f"{k}: {len(v)} genes")
    srg |= set(v)
print("SRG union:", len(srg))

inter = sorted(ferr & srg)
print("\nINTERSECTION (stress ∩ ferroptosis):", len(inter))
print(inter)

pd.DataFrame({"gene": sorted(ferr)}).to_csv(os.path.join(OUT, "ferrdb_human_genes.csv"), index=False)
pd.DataFrame({"gene": sorted(srg)}).to_csv(os.path.join(OUT, "stress_genes_go.csv"), index=False)
pd.DataFrame({"gene": inter}).to_csv(os.path.join(OUT, "intersection_genes.csv"), index=False)
print("saved to", OUT)
