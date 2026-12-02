# -*- coding: utf-8 -*-
"""检查 KPMP/CELLxGENE 人肾 snRNA 图谱的 obs 结构（donor/disease/cell_type）"""
import anndata as ad
import pandas as pd, os

BASE = r"D:\投稿\双热点基因\双热点基因"
a = ad.read_h5ad(os.path.join(BASE, "data", "singlecell", "human_kidney_snrna_kpmp.h5ad"), backed="r")
obs = a.obs
print("shape:", a.shape)
print("obs cols:", obs.columns.tolist())
print("\nvar cols:", a.var.columns.tolist()[:10])
for c in obs.columns:
    if obs[c].dtype.name in ("category", "object", "str", "bool"):
        nun = obs[c].nunique()
        if nun <= 60:
            print(f"\n== {c} ({nun}) ==")
            print(obs[c].value_counts().to_string())
        else:
            print(f"\n== {c} ({nun} unique, sample) ==")
            print(obs[c].value_counts().head(8).to_string())
