# -*- coding: utf-8 -*-
"""cis-MR: 12 个 lead eQTL 取 SE → 配 FinnGen 结局 → Wald ratio"""
import csv, os, sys, time
sys.path.insert(0, os.path.dirname(__file__))
from tabix_http import read_tbi, fetch_range, query_region

BASE = r"D:\投稿\双热点基因\双热点基因"
MR = os.path.join(BASE, "data", "mr")
OUT = os.path.join(BASE, "data", "results")
os.makedirs(OUT, exist_ok=True)

DATASETS = {
    "blood":  "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000356/QTD000356.all.tsv.gz",
    "kidney": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000261/QTD000261.all.tsv.gz",
}

# ---- 1. 读 lead 变异 ----
leads = list(csv.DictReader(open(os.path.join(MR, "lead_eqtl_signature6.csv"), encoding="utf-8")))

# ---- 2. tabix 取 SE ----
tbis = {}
for tis, url in DATASETS.items():
    print("loading tbi:", tis, flush=True)
    tbis[tis] = read_tbi(fetch_range(url + ".tbi", 0, 4_000_000))

HDR = None
enriched = []
for r in leads:
    url = DATASETS[r["tissue"]]
    tbi = tbis[r["tissue"]]
    pos = int(r["position"])
    lines = query_region(url, tbi, r["chromosome"], pos - 15000, pos + 15000, throttle=2.0)
    rows = [l.split("\t") for l in lines]
    if HDR is None:
        print("sample row:", rows[0][:8] if rows else "none", flush=True)
    hit = None
    for p in rows:
        if len(p) > 10 and p[5] == r["variant"] and p[0] == r["molecular_trait_id"]:
            hit = p; break
    if hit is None:
        print(f"  ! variant not found: {r['gene']} {r['tissue']} {r['variant']}", flush=True)
        continue
    d = dict(zip(["mt_id","chrom","pos","ref","alt","variant","ma_samples","maf","pvalue","beta","se","type","ac","an","r2","mt_obj","gene_id","tpm","rsid"], hit))
    r.update({"se_e": d["se"], "rsid": d["rsid"], "maf_e": d["maf"], "beta_e": d["beta"]})
    enriched.append(r)
    print(f"  {r['gene']} {r['tissue']}: se={d['se']} rsid={d['rsid']} F={(float(d['beta'])/float(d['se']))**2:.1f}", flush=True)

# ---- 3. FinnGen 结局匹配 ----
fg = {}
with open(os.path.join(MR, "finngen_cis_signature6.csv"), encoding="utf-8") as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        key = (row["gene"], row["#chrom"], int(row["pos"]))
        fg[key] = row

results = []
for r in enriched:
    key = (r["gene"], r["chromosome"], int(r["position"]))
    o = fg.get(key)
    if o is None:
        print(f"  ! no outcome match: {key}", flush=True)
        continue
    be = float(r["beta_e"]); se_e = float(r["se_e"])
    bo = float(o["beta"]); se_o = float(o["sebeta"])
    # 等位基因对齐：eQTL 的 (ref,alt) 与 FinnGen 的 (ref,alt)
    flipped = ""
    if (o["ref"], o["alt"]) == (r["variant"].split("_")[2], r["variant"].split("_")[3]):
        pass
    elif (o["ref"], o["alt"]) == (r["variant"].split("_")[3], r["variant"].split("_")[2]):
        bo = -bo; flipped = "flipped"
    else:
        print(f"  ! allele mismatch: {r['gene']} {r['variant']} vs {o['ref']}/{o['alt']}", flush=True)
        continue
    wr = bo / be
    se_wr = se_o / abs(be)
    import math
    from scipy import stats as st
    p = 2 * st.norm.sf(abs(wr / se_wr))
    results.append({**r, "beta_out": bo, "se_out": se_o, "pval_out": o["pval"],
                    "wald_beta": round(wr, 4), "wald_se": round(se_wr, 4),
                    "wald_p": f"{p:.3e}", "flip": flipped})
    print(f"  MR {r['gene']}({r['tissue']}): b_exp={be:.3f} b_out={bo:.3f} -> WR={wr:.3f}±{se_wr:.3f} p={p:.2e}", flush=True)

keys = ["gene","tissue","variant","rsid","beta_e","se_e","beta_out","se_out","wald_beta","wald_se","wald_p","flip","p_perm"]
with open(os.path.join(OUT, "cismr_signature6.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
    w.writeheader(); w.writerows(results)
print("saved ->", os.path.join(OUT, "cismr_signature6.csv"), flush=True)
print("DONE", flush=True)
