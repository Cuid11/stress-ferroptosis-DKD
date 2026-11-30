# -*- coding: utf-8 -*-
"""MR 步骤1：下载 MDD 暴露数据，提取工具变量（p<5e-8），距离法剪枝"""
import urllib.request, gzip, io, os
import pandas as pd, numpy as np

OUT = r"D:\投稿\双热点基因\双热点基因\data\mr"
os.makedirs(OUT, exist_ok=True)
URL = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90726001-GCST90727000/GCST90726344/harmonised/GCST90726344.h.tsv.gz"
dest = os.path.join(OUT, "MDD_GCST90726344.h.tsv.gz")

if not os.path.exists(dest):
    print("downloading 243MB ...")
    urllib.request.urlretrieve(URL, dest)
print("size MB:", os.path.getsize(dest) // 2**20)

df = pd.read_csv(dest, sep="\t", compression="gzip")
print(df.shape, df.columns.tolist())

# 列名（harmonised 标准格式）：hm_rsid, hm_chrom, hm_pos, hm_effect_allele, hm_other_allele,
# hm_effect_allele_frequency, hm_beta, hm_odds_ratio, standard_error, p_value ...
cols = df.columns
ren = {}
for c in cols:
    lc = c.lower()
    if lc in ("hm_rsid", "rsid", "variant_id"): ren[c] = "rsid"
    elif lc in ("hm_chrom", "chromosome"): ren[c] = "chr"
    elif lc in ("hm_pos", "base_pair_location", "hm_base_pair_location"): ren[c] = "pos"
    elif lc == "hm_effect_allele" or lc == "effect_allele": ren[c] = "ea"
    elif lc == "hm_other_allele" or lc == "other_allele": ren[c] = "oa"
    elif lc == "hm_beta" or lc == "beta": ren[c] = "beta"
    elif lc == "hm_odds_ratio" or lc == "odds_ratio": ren[c] = "or"
    elif lc in ("standard_error", "hm_standard_error"): ren[c] = "se"
    elif lc in ("p_value", "hm_p_value", "pval"): ren[c] = "p"
    elif lc in ("hm_effect_allele_frequency", "effect_allele_frequency"): ren[c] = "eaf"
df = df.rename(columns=ren)
print("renamed:", [c for c in ["rsid","chr","pos","ea","oa","beta","or","se","p","eaf"] if c in df.columns])

if "beta" not in df.columns and "or" in df.columns:
    df["beta"] = np.log(df["or"])
if "se" not in df.columns:
    z = np.abs(df["beta"]) / np.sqrt(-np.log10(df["p"]) * np.log(10) * 2)  # 粗糙回推，仅兜底
    df["se"] = np.abs(df["beta"]) / np.abs(df["beta"].div(z))

sig = df[df["p"] < 5e-8].dropna(subset=["beta", "se", "ea", "oa"]).copy()
print("genome-wide significant:", len(sig))

# 距离法剪枝：500kb 窗口内保留最小 p（终稿用 TwoSampleMR + 1000G EUR LD 复核）
sig = sig.sort_values("p")
sig["chr"] = sig["chr"].astype(int)
sig["pos"] = sig["pos"].astype(int)
keep_idx = []
occupied = {}
for i, r in sig.iterrows():
    lst = occupied.setdefault(r["chr"], [])
    if all(abs(r["pos"] - p0) > 500_000 for p0 in lst):
        keep_idx.append(i)
        lst.append(r["pos"])
iv = sig.loc[keep_idx].sort_values(["chr", "pos"])
print("after distance pruning (500kb):", len(iv))
iv[["rsid", "chr", "pos", "ea", "oa", "beta", "se", "p", "eaf"]].to_csv(
    os.path.join(OUT, "instruments_mdd.csv"), index=False)
print(iv.head(10).to_string())
