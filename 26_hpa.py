# -*- coding: utf-8 -*-
"""HPA 肾脏组织免疫组化：6 签名基因取图像 + 描述"""
import os, re, time, urllib.request

BASE = r"D:\投稿\双热点基因\双热点基因"
OUT = os.path.join(BASE, "figures", "hpa")
os.makedirs(OUT, exist_ok=True)

GENES = {"HMOX1": "ENSG00000100292", "NFE2L2": "ENSG00000116044", "ATF4": "ENSG00000128272",
         "PER1": "ENSG00000179094", "IGFBP6": "ENSG00000167779", "AMFR": "ENSG00000159461"}

def fetch(url, tries=3):
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=120).read()
        except Exception as e:
            print(f"  retry {a}: {e}", flush=True)
            time.sleep(10)
    return None

report = []
for gene, ens in GENES.items():
    url = f"https://www.proteinatlas.org/{ens}-{gene}/tissue/kidney"
    print("fetching", gene, flush=True)
    html = fetch(url)
    if html is None:
        report.append({"gene": gene, "status": "fetch failed"}); continue
    txt = html.decode("utf-8", "ignore")
    open(os.path.join(BASE, "data", f"hpa_kidney_{gene}.html"), "w", encoding="utf-8").write(txt)

    # 图像链接（medium 版）
    imgs = sorted(set(re.findall(r'//images\.proteinatlas\.org/[^"\']+?medium\.jpg', txt)))
    imgs = ["https:" + i for i in imgs]
    # 页面文本里的关键描述（ staining / intensity / localization ）
    plain = re.sub(r"<[^>]+>", " ", txt)
    plain = re.sub(r"\s+", " ", plain)
    desc = ""
    for kw in ["glomeruli", "tubules", "glomerular"]:
        m = re.search(r"[^.]{0,120}" + kw + r"[^.]{0,120}\.", plain, re.I)
        if m:
            desc += m.group(0).strip() + " "
    print(f"  {gene}: {len(imgs)} images; desc: {desc[:150]}", flush=True)

    got = []
    for i, u in enumerate(imgs[:2]):
        img = fetch(u)
        if img:
            path = os.path.join(OUT, f"{gene}_{i+1}.jpg")
            open(path, "wb").write(img)
            got.append(path)
            time.sleep(2)
    report.append({"gene": gene, "n_images": len(imgs), "saved": got, "desc": desc.strip()[:400]})

import json
with open(os.path.join(OUT, "hpa_report.json"), "w", encoding="utf-8") as f:
    json.dump(report, f, ensure_ascii=False, indent=1)
print("DONE", flush=True)
