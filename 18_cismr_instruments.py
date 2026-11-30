# -*- coding: utf-8 -*-
"""cis-MR 工具变量：GTEx v8 位置窗口法，6 签名基因 ±1Mb，肾皮质 + 全血"""
import urllib.request, json, time, os, csv

OUT = r"D:\投稿\双热点基因\双热点基因\data\mr"
os.makedirs(OUT, exist_ok=True)
GENES = ["HMOX1", "NFE2L2", "ATF4", "PER1", "IGFBP6", "AMFR"]
TISSUES = ["Kidney_Cortex", "Whole_Blood"]

def get(url, tries=4, timeout=180):
    for a in range(tries):
        try:
            return json.loads(urllib.request.urlopen(url, timeout=timeout).read())
        except Exception as e:
            print(f"  retry {a}: {e}", flush=True)
            time.sleep(15)
    return None

# 1) 基因坐标（GRCh38）
coords = {}
for g in GENES:
    d = get(f"https://gtexportal.org/api/v2/reference/gene?geneId={g}")
    if d and d["data"]:
        r = d["data"][0]
        coords[g] = (r["chromosome"], r["start"], r["end"], r["gencodeId"])
        print(g, r["chromosome"], r["start"], r["end"], r["gencodeId"], flush=True)
    time.sleep(1)

# 2) 位置窗口查显著 eQTL
rows = []
for g, (chrom, start, end, gencode) in coords.items():
    s, e = max(0, start - 1_000_000), end + 1_000_000
    for tissue in TISSUES:
        page = 0; kept = 0; total = None
        while True:
            url = (f"https://gtexportal.org/api/v2/association/singleTissueEqtlByLocation"
                   f"?datasetId=gtex_v8&tissueSiteDetailId={tissue}&chromosome={chrom}"
                   f"&start={s}&end={e}&page={page}&itemsPerPage=250")
            d = get(url)
            if d is None: break
            if total is None:
                total = d.get("paging_info", {}).get("totalNumberOfItems", 0)
            data = d.get("data", [])
            if not data: break
            for r in data:
                if r.get("gencodeId", "").split(".")[0] == gencode.split(".")[0]:
                    r["__gene"] = g; r["__tissue"] = tissue
                    rows.append(r); kept += 1
            page += 1
            if page >= d.get("paging_info", {}).get("numberOfPages", 1):
                break
            time.sleep(1)
        print(f"{g} {tissue}: window hits total={total}, kept(该基因)={kept}", flush=True)
        time.sleep(1)

if rows:
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(OUT, "instruments_cis_gtex.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print("saved", len(rows), "-> instruments_cis_gtex.csv", flush=True)
print("DONE", flush=True)
