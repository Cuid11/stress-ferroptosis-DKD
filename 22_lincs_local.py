# -*- coding: utf-8 -*-
"""本地 LINCS 富集：DKD 签名 vs 扰动签名（Fisher 精确检验 + BH）"""
import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "data", "results")
deg = pd.read_csv(os.path.join(OUT, "deg_gse96804_glomerulus.csv"))

def load_gmt(path):
    lib = {}
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                lib[p[0]] = set(x for x in p[2:] if x)
    return lib

# 先加载库确定 L1000 可测基因空间，再在其中取显著性 top150
_lib_tmp = load_gmt(os.path.join(BASE, "data", "lincs_chem_up.gmt"))
L1000 = set().union(*_lib_tmp.values())
sig = deg[deg.FDR < 0.05]
sig_up = sig[(sig.logFC > 0) & sig.gene.isin(L1000)].sort_values("t", ascending=False)
sig_dn = sig[(sig.logFC < 0) & sig.gene.isin(L1000)].sort_values("t")
UP = set(sig_up.head(150).gene); DN = set(sig_dn.head(150).gene)
print(f"签名(L1000空间内): up {len(UP)}, down {len(DN)}")

def load_gmt(path):
    lib = {}
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                lib[p[0]] = set(x for x in p[2:] if x)
    return lib


def fisher_enrich(query, lib, universe):
    res = []
    N, n = len(universe), len(query & universe)
    terms, out = [], []
    for term, genes in lib.items():
        g = genes & universe
        if len(g) < 5:
            continue
        k = len(query & g)
        if k == 0:
            continue
        odds, p = stats.fisher_exact([[k, n - k], [len(g) - k, N - n - len(g) + k]],
                                     alternative="greater")
        terms.append(term); out.append((odds, k, len(g), p, ",".join(sorted(query & g))))
    df = pd.DataFrame(out, columns=["odds", "k", "gsize", "p", "genes"], index=terms)
    df["FDR"] = stats.false_discovery_control(df.p)
    return df.sort_values("p")

results = {}
for libname, query, tag in [("lincs_chem_down.gmt", UP, "上调签名→找使其下调的药(反向)"),
                            ("lincs_chem_up.gmt", DN, "下调签名→找使其上调的药(反向)")]:
    lib = load_gmt(os.path.join(BASE, "data", libname))
    universe = set().union(*lib.values()) | UP | DN
    print(f"{libname}: {len(lib)} terms, universe {len(universe)}")
    df = fisher_enrich(query, lib, universe)
    df.to_csv(os.path.join(OUT, f"lincs_local_{libname.replace('.gmt','')}.csv"))
    hits = df[df.FDR < 0.05]
    print(f"[{tag}] FDR<0.05: {len(hits)}")
    print(hits.head(12)[["odds", "k", "gsize", "p", "FDR"]].to_string())
    results[tag] = df
print("DONE")
