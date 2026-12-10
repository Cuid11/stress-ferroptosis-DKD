# 47_mets_prep.py — 2026-12-10 DRCP review strengthening
# Build metabolic-syndrome (MetS) variables for the MetS sensitivity analysis:
#   merge waist circumference (BMXWAIST, BMX files) and HDL cholesterol
#   (TCHOL/HDL files) onto the diabetes cohort, then apply ATP III criteria.
# In this all-diabetes cohort the glucose criterion is universally met, so
# MetS = >=2 of the remaining 4 criteria (equivalent to >=3 of the ATP III 5).
import pandas as pd
import numpy as np
import glob
import re

DATA = "data"

# ---- 0) 2003-2010 HDL lives in separate files; download from CDC if missing ----
import os, urllib.request
_HDL_DL = {
    "2005_HDL_HDL_D": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2005/DataFiles/HDL_D.xpt",
    "2007_HDL_HDL_E": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2007/DataFiles/HDL_E.xpt",
    "2009_HDL_HDL_F": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/HDL_F.xpt",
}
for stem, url in _HDL_DL.items():
    fp = f"{DATA}/nhanes_raw/{stem}.xpt"
    if not os.path.exists(fp):
        print("downloading", url)
        urllib.request.urlretrieve(url, fp)

# ---- 1) Waist circumference: BMXWAIST from each cycle's BMX file ----
waist = []
for f in sorted(glob.glob(f"{DATA}/nhanes_raw/*_BMX_*.xpt")):
    yr = int(re.match(r".*?(\d{4})_", f).group(1))
    d = pd.read_sas(f)
    if "BMXWAIST" not in d.columns:
        continue
    d = d[["SEQN", "BMXWAIST"]].copy()
    d["cycle"] = yr
    waist.append(d)
waist = pd.concat(waist, ignore_index=True)

# ---- 2) HDL cholesterol: three naming eras across cycles ----
hdl_map = {
    "1999_TCHOL_LAB13": "LBDHDL",
    "2001_TCHOL_L13_B": "LBDHDL",
    "2003_TCHOL_L13_C": "LBXHDD",
    "2005_HDL_HDL_D": "LBDHDD",
    "2007_HDL_HDL_E": "LBDHDD",
    "2009_HDL_HDL_F": "LBDHDD",
}
hdl = []
for stem, col in hdl_map.items():
    yr = int(stem[:4])
    d = pd.read_sas(f"{DATA}/nhanes_raw/{stem}.xpt")
    d = d[["SEQN", col]].rename(columns={col: "HDL"})
    d["cycle"] = yr
    hdl.append(d)
hdl = pd.concat(hdl, ignore_index=True)

# ---- 3) Merge onto the cohort ----
df = pd.read_csv(f"{DATA}/cohort_diabetes_al7.csv")
print("cohort cycles:", sorted(df["cycle"].unique()))
n0 = len(df)

df = df.merge(waist, on=["SEQN", "cycle"], how="left")
df = df.merge(hdl, on=["SEQN", "cycle"], how="left")
assert len(df) == n0, "merge changed row count"
print("waist non-missing:", df["BMXWAIST"].notna().sum())
print("HDL   non-missing:", df["HDL"].notna().sum())

# ---- 4) ATP III components (all-diabetes cohort: glucose criterion met by all) ----
male = df["RIAGENDR"] == 1
c_waist = np.where(male, df["BMXWAIST"] >= 102, df["BMXWAIST"] >= 88)
c_tg = df["TG"] >= 150                       # mg/dL (cohort file already in mg/dL)
c_hdl = np.where(male, df["HDL"] < 40, df["HDL"] < 50)
c_bp = (df["SBP"] >= 130) | (df["DBP"] >= 85)  # measured values only; no medication data

# component missing -> NaN; mets_n defined only when all 4 components present
crit = pd.DataFrame({"waist": c_waist, "tg": c_tg, "hdl": c_hdl, "bp": c_bp}).astype(float)
for c in crit.columns:
    src = {"waist": "BMXWAIST", "tg": "TG", "hdl": "HDL", "bp": "SBP"}[c]
    crit.loc[df[src].isna(), c] = np.nan
df["mets_n"] = crit.sum(axis=1, min_count=4)   # count requires all 4 components
df["mets"] = np.where(df["mets_n"].isna(), np.nan, (df["mets_n"] >= 2).astype(float))

print("\nMetS component prevalence (unweighted, diabetes cohort):")
print(crit.mean().round(3))
print("\nmets distribution:", df["mets"].value_counts(dropna=False).to_dict())
print("mets_n distribution:", df["mets_n"].value_counts(dropna=False).sort_index().to_dict())

df.to_csv(f"{DATA}/cohort_diabetes_al7_mets.csv", index=False)
print("\nsaved cohort_diabetes_al7_mets.csv", df.shape)
