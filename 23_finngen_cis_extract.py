# -*- coding: utf-8 -*-
"""校验 FinnGen R11 DM_NEPHROPATHY 并预提取 6 签名基因 ±1Mb cis 窗口"""
import gzip, os, csv

BASE = r"D:\投稿\双热点基因\双热点基因"
FG = os.path.join(BASE, "data", "mr", "finngen_R11_DM_NEPHROPATHY.gz")
OUT = os.path.join(BASE, "data", "mr", "finngen_cis_signature6.csv")

# GTEx v8 坐标（昨天已查得，GRCh38）
WINDOWS = {
    "HMOX1":  ("22", 35380361, 35394214),
    "NFE2L2": ("2", 177227595, 177392697),
    "ATF4":   ("22", 39519695, 39522685),
    "PER1":   ("17", 8140472, 8156506),
    "IGFBP6": ("12", 53097436, 53102345),
    "AMFR":   ("16", 56361452, 56425538),
}
REGIONS = {g: (c, max(0, s - 1_000_000), e + 1_000_000) for g, (c, s, e) in WINDOWS.items()}

n_total, kept = 0, []
with gzip.open(FG, "rt", errors="ignore") as f:
    header = f.readline().rstrip("\n").split("\t")
    print("header:", header, flush=True)
    ci = {h: i for i, h in enumerate(header)}
    # FinnGen 列: #chrom, pos, ref, alt, rsids, nearest_genes, beta, sebeta, mlogp, ...
    for line in f:
        n_total += 1
        p = line.rstrip("\n").split("\t")
        if len(p) < 5:
            continue
        chrom = p[ci.get("#chrom", 0)].replace("chr", "")
        try:
            pos = int(p[ci.get("pos", 1)])
        except ValueError:
            continue
        for g, (c, s, e) in REGIONS.items():
            if chrom == c and s <= pos <= e:
                kept.append((g, line.rstrip("\n")))
                break
        if n_total % 5_000_000 == 0:
            print(f"scanned {n_total/1e6:.0f}M, kept {len(kept)}", flush=True)

print(f"total variants: {n_total}, kept in cis windows: {len(kept)}", flush=True)
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["gene"] + header)
    for g, line in kept:
        w.writerow([g] + line.split("\t"))
print("saved ->", OUT, flush=True)
print("DONE", flush=True)
