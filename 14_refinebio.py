# -*- coding: utf-8 -*-
"""通过 refine.bio API 获取 GSE96804 + GSE30122 的标准化处理数据（绕开 NCBI 限速）"""
import json, time, sys, urllib.request, zipfile, os

BASE = "https://api.refine.bio/v1"
OUT = r"D:\投稿\双热点基因\双热点基因\data\geo"

def post(url, payload, headers=None):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json", **(headers or {})})
    try:
        return json.loads(urllib.request.urlopen(req, timeout=120).read())
    except urllib.error.HTTPError as e:
        print("HTTP", e.code, "body:", e.read().decode("utf-8", "ignore")[:2000], flush=True)
        raise

def get(url, headers=None):
    req = urllib.request.Request(url, headers=headers or {})
    return json.loads(urllib.request.urlopen(req, timeout=120).read())

# 1) token
tok = post(f"{BASE}/token/", {"is_activated": True})
token_id = tok["id"]
print("token:", token_id, tok.get("is_activated"), flush=True)
H = {"API-KEY": token_id}

# 2) 创建数据集（两个实验合并，按实验聚合）
payload = {
    "data": {"GSE96804": ["ALL"], "GSE30122": ["ALL"]},
    "aggregate_by": "EXPERIMENT",
    "scale_by": "STANDARD",
    "quantile_normalize": True,
    "start": True,
    "email_address": "researcher@example.org",
}
ds = post(f"{BASE}/dataset/", payload, H)
dsid = ds["id"]
print("dataset:", ds["id"], "is_processing:", ds.get("is_processing"), flush=True)

# 3) 轮询
for i in range(60):
    time.sleep(20)
    d = get(f"{BASE}/dataset/{dsid}/", H)
    print(f"[{i}] processing={d.get('is_processing')} processed={d.get('is_processed')} success={d.get('success')}", flush=True)
    if d.get("is_processed"):
        break
else:
    sys.exit("超时：处理未完成")

if not d.get("success"):
    print(json.dumps(d, indent=2)[:2000]); sys.exit("数据集处理失败")

url = d["download_url"]
print("download_url:", url[:120], flush=True)

# 4) 下载 zip
zpath = os.path.join(OUT, "refinebio_dkd.zip")
urllib.request.urlretrieve(url, zpath)
print("zip size:", os.path.getsize(zpath), flush=True)

# 5) 解压并预览
zdir = os.path.join(OUT, "refinebio")
os.makedirs(zdir, exist_ok=True)
with zipfile.ZipFile(zpath) as z:
    print("files:", z.namelist(), flush=True)
    z.extractall(zdir)

for root, _, files in os.walk(zdir):
    for f in files:
        p = os.path.join(root, f)
        print(f, os.path.getsize(p), flush=True)
        if f.endswith(".tsv"):
            with open(p, encoding="utf-8", errors="ignore") as fh:
                head = [next(fh).rstrip("\n") for _ in range(3)]
            for h in head:
                print("   ", h[:300], flush=True)
print("DONE", flush=True)
