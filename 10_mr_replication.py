# -*- coding: utf-8 -*-
"""MR 复证：Wray 2018 MDD (GCST005839, ex23andMe) 作为第二暴露"""
import urllib.request, gzip, io, os, math
import pandas as pd, numpy as np
from scipy import stats

OUT = r"D:\投稿\双热点基因\双热点基因\data\mr"
URL = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005839/MDD2018_ex23andMe.gz"
dest = os.path.join(OUT, "MDD2018_ex23andMe.gz")
if not os.path.exists(dest):
    print("downloading...")
    urllib.request.urlretrieve(URL, dest)
print("size MB:", os.path.getsize(dest) // 2**20)

df = pd.read_csv(dest, sep=r"\s+", compression="gzip")
print(df.shape, df.columns.tolist())
# PGC 标准列: MarkerName A1 A2 Freq OR SE P
df = df.rename(columns={"MarkerName": "rsid", "SNP": "rsid", "A1": "ea", "A2": "oa",
                        "Freq": "eaf", "OR": "or", "SE": "se", "P": "p",
                        "CHR": "chr", "BP": "pos"})
df["beta"] = np.log(df["or"])
sig = df[df["p"] < 5e-8].dropna(subset=["beta", "se"]).copy()
print("sig SNPs:", len(sig))

# 距离法剪枝（500kb）
sig = sig.sort_values("p")
keep_idx, occupied = [], {}
for i, r in sig.iterrows():
    lst = occupied.setdefault(int(r["chr"]), [])
    if all(abs(int(r["pos"]) - p0) > 500_000 for p0 in lst):
        keep_idx.append(i)
        lst.append(int(r["pos"]))
sig = sig.loc[keep_idx]
print("after pruning:", len(sig))

# 用复证暴露的 SNP 列表重新流式扫描 FinnGen
rsids = set(sig["rsid"].astype(str))
FG_URL = "https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_DM_NEPHROPATHY.gz"
req = urllib.request.Request(FG_URL, headers={"User-Agent": "Mozilla/5.0"})
resp = urllib.request.urlopen(req, timeout=120)
stream = io.TextIOWrapper(gzip.GzipFile(fileobj=resp), encoding="utf-8", errors="ignore")
header = stream.readline().strip().split("\t")
i_rsid = header.index("rsids")
hits = []
for line in stream:
    parts = line.rstrip("\n").split("\t")
    if len(parts) > i_rsid and parts[i_rsid] in rsids:
        hits.append(parts)
oc = pd.DataFrame(hits, columns=header)
print("FinnGen hits:", len(oc))
oc = oc.rename(columns={"rsids": "rsid"})
for c in ("beta", "sebeta", "af_alt", "pval"):
    oc[c] = pd.to_numeric(oc[c], errors="coerce")
m = sig.merge(oc[["rsid", "ref", "alt", "beta", "sebeta", "af_alt", "pval"]],
              on="rsid", how="inner", suffixes=("_x", "_out"))
print("matched:", len(m))

def flip(r):
    ea, oa, ref, alt = r["ea"].upper(), r["oa"].upper(), r["ref"].upper(), r["alt"].upper()
    if ea == alt and oa == ref: return 1
    if ea == ref and oa == alt: return -1
    return 0
m["sign"] = m.apply(flip, axis=1)
m = m[m["sign"] != 0]
m["by"] = m["beta_out"] * m["sign"]
bx, bxe = m["beta_x"].values, m["se"].values
by, bye = m["by"].values, m["sebeta"].values

w = 1 / bye ** 2
theta = np.sum(w * by * bx) / np.sum(w * bx ** 2)
se_ivw = math.sqrt(1 / np.sum(w * bx ** 2))
q = np.sum(w * (by - theta * bx) ** 2)
phi = max(1.0, q / (len(by) - 1))
se_re = se_ivw * math.sqrt(phi)
p = 2 * (1 - stats.norm.cdf(abs(theta / se_re)))
print(f"\nReplication exposure (Wray2018 MDD ex23andMe), {len(m)} SNPs:")
print(f"IVW-RE: OR={math.exp(theta):.3f} ({math.exp(theta-1.96*se_re):.3f}-{math.exp(theta+1.96*se_re):.3f}) p={p:.3g}")
print(f"Q={q:.1f}, p_het={1-stats.chi2.cdf(q, len(by)-1):.3g}")
