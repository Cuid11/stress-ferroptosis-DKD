# -*- coding: utf-8 -*-
"""B1: GSE104948 (NEPTUNE 肾小球) 独立队列投影验证 — v1（mygene 注释路线，已被 38b 取代）
保留用于记录探索过程；正式结果以 38b_gse104948_validation_v2.py 为准。
"""
import pandas as pd, numpy as np, os, io, gzip, json, time
import urllib.request
from sklearn.metrics import roc_auc_score, roc_curve

BASE = r"D:\投稿\双热点基因\双热点基因"
GEO = os.path.join(BASE, "data", "geo")
OUT = os.path.join(BASE, "data", "results")
SIG6 = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]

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

df = pd.read_csv(io.StringIO("".join(tbl)), sep="\t", index_col=0)
df.index = df.index.str.strip('"'); df.columns = [c.strip('"') for c in df.columns]
df = df.astype(float)
print("probe matrix:", df.shape)
print("NOTE: 该版本使用 mygene.info 注释，仅映射出 1409 个基因（错误 scope），已被 38b 取代。")
