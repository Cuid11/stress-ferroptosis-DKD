# -*- coding: utf-8 -*-
"""MR 步骤2：流式扫描 FinnGen R11 DM_NEPHROPATHY 全基因组数据，只保留工具变量 SNP"""
import urllib.request, gzip, os
import pandas as pd

OUT = r"D:\投稿\双热点基因\双热点基因\data\mr"
URL = "https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_DM_NEPHROPATHY.gz"
iv = pd.read_csv(os.path.join(OUT, "instruments_mdd.csv"))
rsids = set(iv["rsid"].astype(str))
print("instruments:", len(rsids))

req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
resp = urllib.request.urlopen(req, timeout=120)
import io as _io
stream = _io.TextIOWrapper(gzip.GzipFile(fileobj=resp), encoding="utf-8", errors="ignore")
header = stream.readline().strip().split("\t")
print("FinnGen cols:", header)
i_rsid = None
for cand in ("rsids", "rsid", "SNP"):
    if cand in header:
        i_rsid = header.index(cand)
        break
hits = []
n = 0
for line in stream:
    n += 1
    if n % 2_000_000 == 0:
        print(f"scanned {n//1_000_000}M lines, hits={len(hits)}")
    parts = line.rstrip("\n").split("\t")
    if len(parts) > i_rsid and parts[i_rsid] in rsids:
        hits.append(parts)
rows = hits
out = pd.DataFrame(rows, columns=header)
out.to_csv(os.path.join(OUT, "outcome_dkd_finngen_r11.csv"), index=False)
print("saved hits:", len(out))
print(out.head())
