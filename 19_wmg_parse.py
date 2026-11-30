# -*- coding: utf-8 -*-
"""解析 WMG 嵌套结构：签名基因 × 肾细胞类型 × 疾病状态"""
import json, os
import pandas as pd

BASE = r"D:\投稿\双热点基因\双热点基因"
d = json.load(open(os.path.join(BASE, "data", "wmg_kidney_disease.json")))
labels = d["term_id_labels"]["cell_types"]
exp = d["expression_summary"]
ens2sym = {'ENSG00000100292':'HMOX1','ENSG00000116044':'NFE2L2','ENSG00000128272':'ATF4',
           'ENSG00000179094':'PER1','ENSG00000167779':'IGFBP6','ENSG00000159461':'AMFR'}

rows = []
for ens, tis_d in exp.items():
    sym = ens2sym.get(ens, ens)
    for tis, ct_d in tis_d.items():
        for ct, dis_d in ct_d.items():
            ct_name = labels.get(tis, {}).get(ct, {}).get("aggregated", {}).get("name", ct)
            for dis, v in dis_d.items():
                dis_name = labels.get(tis, {}).get(ct, {}).get(dis, {}).get("name", dis)
                if not isinstance(v, dict) or "me" not in v:
                    continue
                rows.append({"gene": sym, "tissue_id": tis, "cell_type": ct_name,
                             "disease": dis_name, "mean_expr": v.get("me"),
                             "pct_expr": v.get("pc"), "n_cells": v.get("n")})
df = pd.DataFrame(rows)
print("total rows:", len(df))

kid = df[df.tissue_id == "UBERON:0002113"].copy()
kid = kid[kid.disease != "aggregated"]
print("kidney rows:", len(kid))
print("diseases:", sorted(kid.disease.unique()))
print("n cell types:", kid.cell_type.nunique())
kid.to_csv(os.path.join(BASE, "data", "results", "wmg_kidney_signature_expr.csv"), index=False)

# 找 DKD 相关疾病标签
dkd_like = [x for x in kid.disease.unique() if any(w in x.lower() for w in ["diabet", "nephro", "chronic kidney"])]
print("DKD-like labels:", dkd_like)

# normal 组的细胞类型表达全景（供点图）
norm = kid[kid.disease == "normal"]
piv = norm.pivot_table(index="cell_type", columns="gene", values="mean_expr")
print("\nnormal 组：", piv.shape)
print(piv.round(2).to_string())
print("DONE")
