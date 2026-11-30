# -*- coding: utf-8 -*-
"""药物重定位：GSE96804 DKD 差异基因签名 vs LINCS L1000 扰动签名（Enrichr）"""
import json, os, urllib.request, urllib.parse
import pandas as pd

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "data", "results")
deg = pd.read_csv(os.path.join(OUT, "deg_gse96804_glomerulus.csv"))
sig = deg[(deg.FDR < 0.05) & (deg.logFC.abs() > 0.585)]
up = sig[sig.logFC > 0].nsmallest(200, "FDR").gene.tolist()
dn = sig[sig.logFC < 0].nsmallest(200, "FDR").gene.tolist()
print(f"签名: up {len(up)}, down {len(dn)}")

def enrich(genes, library):
    req = urllib.request.Request(
        "https://maayanlab.cloud/Enrichr/addList",
        data=urllib.parse.urlencode({"list": "\n".join(genes), "description": "dkd"}).encode())
    uid = json.loads(urllib.request.urlopen(req, timeout=120).read())["userListId"]
    url = f"https://maayanlab.cloud/Enrichr/enrich?userListId={uid}&backgroundType={library}"
    return json.loads(urllib.request.urlopen(url, timeout=300).read())[library]

results = {}
for direction, genes, lib in [("down_sig_vs_up_perturb", dn, "LINCS_L1000_Chem_Pert_up"),
                              ("up_sig_vs_down_perturb", up, "LINCS_L1000_Chem_Pert_down")]:
    print("querying", lib, flush=True)
    r = enrich(genes, lib)
    df = pd.DataFrame([x[:7] for x in r], columns=["rank", "term", "p", "z", "combined", "genes", "q"])
    df.to_csv(os.path.join(OUT, f"lincs_{direction}.csv"), index=False)
    top = df[df.q < 0.05].head(12)
    print(f"[{direction}] q<0.05 命中 {(df.q<0.05).sum()} 个扰动物, top:")
    print(top[["term", "p", "q"]].to_string(index=False))
    results[direction] = df
print("DONE")
