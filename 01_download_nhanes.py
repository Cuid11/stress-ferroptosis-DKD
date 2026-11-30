# -*- coding: utf-8 -*-
"""下载 NHANES 1999-2010 六个周期所需数据文件（带文件名回退探测）"""
import urllib.request, io, os, json
import pandas as pd

BASE = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{yr}/DataFiles/{fn}.xpt"
CYCLES = {1999: "", 2001: "_B", 2003: "_C", 2005: "_D", 2007: "_E", 2009: "_F"}
OUT = r"D:\投稿\双热点基因\双热点基因\data\nhanes_raw"
os.makedirs(OUT, exist_ok=True)

# 每个组件：按周期给出候选文件名列表（第一个命中的用）
COMPONENTS = {
    "DEMO":   ["DEMO"],
    "BPX":    ["BPX"],
    "BMX":    ["BMX"],
    "GHB":    ["GHB", "L10", "LAB10"],
    "GLU":    ["GLU", "L10AM", "LAB10AM"],
    "TRIGLY": ["TRIGLY", "L13AM", "LAB13AM"],
    "TCHOL":  ["TCHOL", "L13", "LAB13"],
    "CRP":    ["CRP", "L11", "LAB11"],
    "BIOPRO": ["BIOPRO", "L40", "LAB18"],
    "FERTIN": ["FERTIN", "FERITIN", "L06", "LAB06"],
    "ALB_CR": ["ALB_CR", "L16", "LAB16"],
    "DIQ":    ["DIQ"],
    "SMQ":    ["SMQ"],
    "ALQ":    ["ALQ"],
    "DPQ":    ["DPQ"],
}

def try_download(year, fname):
    url = BASE.format(yr=year, fn=fname)
    try:
        data = urllib.request.urlopen(url, timeout=60).read()
        if data[:80].find(b"HEADER") >= 0:
            return data, url
    except Exception:
        pass
    return None, None

manifest = {}
for year, suf in CYCLES.items():
    manifest[year] = {}
    for comp, cands in COMPONENTS.items():
        got = False
        for c in cands:
            fn = c + suf
            data, url = try_download(year, fn)
            if data:
                path = os.path.join(OUT, f"{year}_{comp}_{fn}.xpt")
                with open(path, "wb") as f:
                    f.write(data)
                df = pd.read_sas(io.BytesIO(data), format="xport")
                manifest[year][comp] = {"file": fn, "path": path, "shape": list(df.shape)}
                print(f"OK   {year} {comp:8s} {fn:14s} {df.shape}")
                got = True
                break
        if not got:
            manifest[year][comp] = None
            print(f"MISS {year} {comp}")

with open(os.path.join(OUT, "manifest.json"), "w", encoding="utf-8") as f:
    json.dump(manifest, f, ensure_ascii=False, indent=1)
print("done")
