# -*- coding: utf-8 -*-
"""构建 NHANES 1999-2010 糖尿病队列：合并、变量统一、改良AL、DKD定义、死亡随访"""
import urllib.request, os, io
import pandas as pd, numpy as np

RAW = r"D:\投稿\双热点基因\双热点基因\data\nhanes_raw"
OUT = r"D:\投稿\双热点基因\双热点基因\data"
CYCLES = [1999, 2001, 2003, 2005, 2007, 2009]
SUF = {1999: "", 2001: "_B", 2003: "_C", 2005: "_D", 2007: "_E", 2009: "_F"}
MORT_URL = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{y1}_{y2}_MORT_2019_PUBLIC.dat"

# ---------- 1. 下载并解析死亡随访（定宽格式） ----------
def load_mortality():
    frames = []
    for y in CYCLES:
        y2 = y + 1
        url = MORT_URL.format(y1=y, y2=y2)
        data = urllib.request.urlopen(url, timeout=60).read().decode("ascii", "ignore")
        recs = []
        for line in data.splitlines():
            line = line.ljust(48)  # 右补齐截断行（permth_exm 缺失时回退 permth_int）
            def _int(s):
                s = s.strip().replace(".", "")
                return int(s) if s.isdigit() else None
            seqn = _int(line[0:6])
            if seqn is None:
                continue
            recs.append({
                "SEQN": seqn,
                "eligstat": _int(line[14:15]),
                "mortstat": _int(line[15:16]),
                "ucod_leading": line[16:19].strip(),
                "permth_int": _int(line[42:45]),
                "permth_exm": _int(line[45:48]),
            })
        m = pd.DataFrame(recs)
        n_missing_before = int(m["permth_exm"].isna().sum())
        m["permth_exm"] = m["permth_exm"].fillna(m["permth_int"])
        m["cycle"] = y
        frames.append(m)
        print(f"mortality {y}-{y2}: n={len(m)}, dead={m.mortstat.sum()}, "
              f"permth_exm backfilled={n_missing_before - int(m['permth_exm'].isna().sum())}/{n_missing_before}")
    return pd.concat(frames, ignore_index=True)

# ---------- 2. 按周期读取并统一变量名 ----------
def load_cycle(y):
    suf = SUF[y]
    def rd(comp):
        hits = [f for f in os.listdir(RAW) if f.startswith(f"{y}_{comp}_")]
        assert hits, f"{y} {comp} missing"
        return pd.read_sas(os.path.join(RAW, hits[0]), format="xport")
    demo = rd("DEMO")[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR",
                       "DMDEDUC2", "WTMEC2YR", "SDMVPSU", "SDMVSTRA",
                       "RIDEXPRAG"]].copy() if "RIDEXPRAG" in rd("DEMO").columns else \
           rd("DEMO")[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR",
                       "DMDEDUC2", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"]].copy()
    bpx = rd("BPX")
    bpx["SBP"] = bpx[["BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4"]].mean(axis=1, skipna=True)
    bpx["DBP"] = bpx[["BPXDI1", "BPXDI2", "BPXDI3", "BPXDI4"]].mean(axis=1, skipna=True)
    bpx = bpx[["SEQN", "SBP", "DBP"]]
    bmx = rd("BMX")[["SEQN", "BMXBMI"]]
    ghb = rd("GHB")[["SEQN", "LBXGH"]].rename(columns={"LBXGH": "HBA1C"})
    glu = rd("GLU")[["SEQN", "LBXGLU", "WTSAF2YR"]].rename(columns={"LBXGLU": "FPG"})
    tg = rd("TRIGLY")[["SEQN", "LBXTR"]].rename(columns={"LBXTR": "TG"})
    tc = rd("TCHOL")[["SEQN", "LBXTC"]].rename(columns={"LBXTC": "TC"})
    crp = rd("CRP")[["SEQN", "LBXCRP"]].rename(columns={"LBXCRP": "CRP"})
    bio = rd("BIOPRO")
    bio = bio[["SEQN"] + [c for c in bio.columns if c in
               ("LBXSCR", "LBDSCR", "LBXSAL", "LBXSGTSI", "LBXSUA", "LBXSIR",
                "LBXSLDSI", "LBDSLDSI")]].copy()
    bio["CREA"] = bio.get("LBXSCR", bio.get("LBDSCR"))
    bio["LDH"] = bio.get("LBXSLDSI", bio.get("LBDSLDSI"))
    bio = bio.rename(columns={"LBXSAL": "ALB", "LBXSGTSI": "GGT",
                              "LBXSUA": "UA", "LBXSIR": "IRON"})
    bio = bio[["SEQN", "CREA", "ALB", "GGT", "UA", "IRON", "LDH"]]
    fer = rd("FERTIN")
    fer["FERRITIN"] = fer.get("LBXFER", fer.get("LBDFER"))
    fer = fer[["SEQN", "FERRITIN"]]
    alb = rd("ALB_CR")[["SEQN", "URXUMA", "URXUCR"]]
    diq = rd("DIQ")[["SEQN"] + [c for c in rd("DIQ").columns
                     if c in ("DIQ010", "DIQ050", "DIQ070")]]
    smq = rd("SMQ")[["SEQN", "SMQ020", "SMQ040"]]
    alq = rd("ALQ")[["SEQN"] + [c for c in rd("ALQ").columns
                     if c in ("ALQ100", "ALQ101", "ALQ110", "ALQ120Q", "ALQ130")]]
    df = demo
    for d in (bpx, bmx, ghb, glu, tg, tc, crp, bio, fer, alb, diq, smq, alq):
        df = df.merge(d, on="SEQN", how="left")
    df["cycle"] = y
    return df

# ---------- 3. 主流程 ----------
mort = load_mortality()
frames = []
for y in CYCLES:
    d = load_cycle(y)
    frames.append(d)
    print(f"cycle {y}: n={len(d)}")
df = pd.concat(frames, ignore_index=True)
df = df.merge(mort, on=["SEQN", "cycle"], how="left")

# 派生变量
df["UACR"] = df["URXUMA"] / df["URXUCR"] * 100          # mg/g
df["wtmec6"] = df["WTMEC2YR"] / 6.0
df["wtsaf6"] = df["WTSAF2YR"] / 6.0

# eGFR (CKD-EPI 2021, race-free); CREA 统一为 mg/dL
def egfr(scr, age, female):
    k = 0.7 if female else 0.9
    a = -0.241 if female else -0.302
    r = scr / k
    return 142 * (min(r, 1) ** a) * (max(r, 1) ** -1.200) * (0.9938 ** age) * (1.012 if female else 1.0)
df["eGFR"] = [egfr(s, a, g == 2) if pd.notna(s) and pd.notna(a) else np.nan
              for s, a, g in zip(df["CREA"], df["RIDAGEYR"], df["RIAGENDR"])]

# 糖尿病定义：自报/用药/胰岛素/HbA1c>=6.5/FPG>=126
df["diabetes"] = ((df["DIQ010"] == 1) | (df["DIQ050"] == 1) | (df.get("DIQ070") == 1) |
                  (df["HBA1C"] >= 6.5) | (df["FPG"] >= 126)).astype(int)

# DKD: 主定义 UACR>=30，次要 eGFR<60
df["dkd_uacr"] = (df["UACR"] >= 30).astype("float")
df["dkd_egfr"] = (df["eGFR"] < 60).astype("float")
df["dkd_any"] = ((df["UACR"] >= 30) | (df["eGFR"] < 60)).astype("float")

# CVD 死亡（UCOD_LEADING 001 心脏病 / 005 脑血管病）
df["cvd_death"] = ((df["mortstat"] == 1) & df["ucod_leading"].isin(["001", "005"])).astype(int)

# 队列筛选流程
flow = {}
flow["total"] = len(df)
d = df[df["RIDAGEYR"] >= 20]
flow["age>=20"] = len(d)
if "RIDEXPRAG" in d.columns:
    d = d[(d["RIDEXPRAG"] != 1) | (d["RIDEXPRAG"].isna())]
flow["non-pregnant"] = len(d)
d = d[d["diabetes"] == 1]
flow["diabetes"] = len(d)
al_vars = ["SBP", "DBP", "TC", "TG", "BMXBMI", "CRP", "ALB"]
d = d.dropna(subset=al_vars)
flow["AL complete (7 comp)"] = len(d)
d = d[(d["eligstat"] == 1)]
flow["mortality eligible"] = len(d)
d = d[d["wtsaf6"] > 0]
flow["fasting subsample"] = len(d)
print("\n--- FLOW ---")
for k, v in flow.items():
    print(f"{k:24s} {v}")

# 改良 AL（7 组分，剔除 HbA1c 和肌酐）：性别特异 >75th / 白蛋白 <25th
hi = ["SBP", "DBP", "TC", "TG", "BMXBMI", "CRP"]
score = pd.DataFrame(index=d.index)
for v in hi:
    thr = d.groupby("RIAGENDR")[v].transform(lambda s: s.quantile(0.75))
    score[v] = (d[v] > thr).astype(int)
thr_alb = d.groupby("RIAGENDR")["ALB"].transform(lambda s: s.quantile(0.25))
score["ALB"] = (d["ALB"] < thr_alb).astype(int)
d["AL7"] = score.sum(axis=1)
d["AL7_q"] = pd.qcut(d["AL7"], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")

# 完整 9 组分 AL（敏感性分析用：+ HbA1c、肌酐）
d_full = df[(df["RIDAGEYR"] >= 20) & (df["diabetes"] == 1)].copy()
print("\nAL7 distribution:\n", d["AL7"].value_counts().sort_index())

d.to_csv(os.path.join(OUT, "cohort_diabetes_al7.csv"), index=False)
df.to_csv(os.path.join(OUT, "nhanes_1999_2010_merged.csv"), index=False)
print("\nsaved:", os.path.join(OUT, "cohort_diabetes_al7.csv"))
