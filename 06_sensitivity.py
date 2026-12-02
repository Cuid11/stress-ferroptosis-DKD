# -*- coding: utf-8 -*-
"""敏感性分析：完整9组分AL / 剔除前2年死亡 / Fine-Gray竞争风险(CVD死亡) / PHQ-9交叉验证"""
import pandas as pd, numpy as np, os, math
from lifelines import CoxPHFitter, KaplanMeierFitter, CoxTimeVaryingFitter

DATA = r"D:\投稿\双热点基因\双热点基因\data"
RAW = r"D:\投稿\双热点基因\双热点基因\data\nhanes_raw"

d = pd.read_csv(os.path.join(DATA, "cohort_diabetes_al7.csv"))
d["dead"] = d["mortstat"].fillna(0).astype(int)
d["time"] = d["permth_exm"].astype(float)
d = d[(d["time"] > 0) & d["wtsaf6"].notna() & (d["wtsaf6"] > 0)].copy()
d["female"] = (d["RIAGENDR"] == 2).astype(float)
d["smoker"] = np.where(d["SMQ020"] == 2, 0, np.where(d["SMQ020"] == 1, 1, np.nan))
d["edu"] = d["DMDEDUC2"].where(d["DMDEDUC2"].isin([1, 2, 3, 4, 5]))
d["drinker"] = np.where(d["ALQ100"].isin([1, 2]), (d["ALQ100"] == 1).astype(float),
                        np.where(d["ALQ101"].isin([1, 2]), (d["ALQ101"] == 1).astype(float), np.nan))
d["AL_high"] = (d["AL7"] >= 3).astype(float)
# 与主分析 M3 同一套协变量（终稿统一口径）
COVS = ["RIDAGEYR", "female", "edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR"]

def cox(sub, event_col, xcols, label):
    cols = ["time", event_col, "wtsaf6"] + xcols
    dd = sub[cols].dropna()
    cph = CoxPHFitter()
    cph.fit(dd, duration_col="time", event_col=event_col, weights_col="wtsaf6", robust=True)
    r = cph.summary.loc[xcols[0]]
    print(f'{label:34s} n={len(dd):5d} ev={int(dd[event_col].sum()):4d} '
          f'HR={r["exp(coef)"]:.2f} ({r["exp(coef) lower 95%"]:.2f}-{r["exp(coef) upper 95%"]:.2f}) p={r["p"]:.3g}')
    return r["exp(coef)"], r["exp(coef) lower 95%"], r["exp(coef) upper 95%"], r["p"]

print("== 基准（主分析） ==")
cox(d, "dead", ["AL_high"] + COVS, "AL>=3, Model-adj, all-cause")

# ---- S1: 完整 9 组分 AL（加 HbA1c、肌酐两个组分）----
d9 = d.dropna(subset=["CREA"]).copy()
hi = ["SBP", "DBP", "TC", "TG", "BMXBMI", "CRP", "HBA1C", "CREA"]
sc = pd.DataFrame(index=d9.index)
for v in hi:
    thr = d9.groupby("RIAGENDR")[v].transform(lambda s: s.quantile(0.75))
    sc[v] = (d9[v] > thr).astype(int)
sc["ALB"] = (d9["ALB"] < d9.groupby("RIAGENDR")["ALB"].transform(lambda s: s.quantile(0.25))).astype(int)
d9["AL9"] = sc.sum(axis=1)
d9["AL9_high"] = (d9["AL9"] >= 4).astype(float)
cox(d9, "dead", ["AL9_high"] + COVS, "S1: full 9-comp AL>=4")

# ---- S2: 剔除随访前 2 年内死亡 ----
d2 = d[~((d["dead"] == 1) & (d["time"] < 24))].copy()
cox(d2, "dead", ["AL_high"] + COVS, "S2: exclude deaths <2y")

# ---- S3: Fine-Gray 竞争风险（CVD 死亡，非CVD死亡为竞争事件）----
print("\nS3: Fine-Gray for CVD death (survey-weight x FG-weight)")
dd = d.dropna(subset=["AL_high", "time"] + COVS).copy()
dd["status"] = 0
dd.loc[(dd["dead"] == 1) & (dd["cvd_death"] == 1), "status"] = 1   # CVD
dd.loc[(dd["dead"] == 1) & (dd["cvd_death"] == 0), "status"] = 2   # competing
# 手写加权 KM 估计删失分布 G(t)（lifelines 对非整数权重+NaN 有兼容问题）
cens = dd[dd["status"] == 0]
S, surv_t, surv_s = 1.0, [0.0], [1.0]
for t in np.sort(cens["time"].unique()):
    dj = cens.loc[cens["time"] == t, "wtsaf6"].sum()
    nj = dd.loc[dd["time"] >= t, "wtsaf6"].sum()
    S *= (1 - dj / nj)
    surv_t.append(t); surv_s.append(S)
surv_t = np.array(surv_t); surv_s = np.array(surv_s)
def G(t):
    i = np.searchsorted(surv_t, t, side="right") - 1
    return max(float(surv_s[max(i, 0)]), 1e-6)
tmax = dd["time"].max()
grid = np.arange(12, tmax + 12, 12)
rows = []
for _, r in dd.iterrows():
    base = {"time": r["time"], "w": r["wtsaf6"]}
    if r["status"] == 1:
        rows.append((0, r["time"], 1, r["wtsaf6"], r))
    elif r["status"] == 0:
        rows.append((0, r["time"], 0, r["wtsaf6"], r))
    else:
        rows.append((0, r["time"], 0, r["wtsaf6"], r))
        for g in grid[grid > r["time"]]:
            rows.append((r["time"], g, 0, r["wtsaf6"] * G(g) / G(r["time"]), r))
exp = []
for start, stop, ev, wgt, r in rows:
    exp.append({"id": r.name, "start": start, "stop": stop, "event": ev, "w": wgt,
                "AL_high": r["AL_high"], "RIDAGEYR": r["RIDAGEYR"],
                "female": r["female"], "smoker": r["smoker"], "HBA1C": r["HBA1C"]})
# 手写 Fine-Gray 加权部分似然（Breslow  ties，Newton-Raphson；SE 为模型法近似，终稿用 R cmprsk 复核）
fg = pd.DataFrame(exp)
Xall = fg[["AL_high", "RIDAGEYR", "female", "smoker", "HBA1C"]].values.astype(float)
Xall = (Xall - Xall.mean(0)) / Xall.std(0)  # 标准化助收敛
starts = fg["start"].values; stops = fg["stop"].values
events = fg["event"].values; wts = fg["w"].values
wts = wts / wts.mean()  # 权重归一化，避免抽样权重量级虚增信息量
ev_times = np.sort(fg.loc[fg["event"] == 1, "stop"].unique())
beta = np.zeros(Xall.shape[1])
for it in range(50):
    xb = Xall @ beta
    exb = np.exp(np.clip(xb, -30, 30))
    g = np.zeros_like(beta); H = np.zeros((len(beta), len(beta)))
    for t in ev_times:
        risk = (starts < t) & (stops >= t)
        d_ev = (stops == t) & (events == 1)
        wj = wts[risk] * exb[risk]
        S0 = wj.sum()
        Xr = Xall[risk]
        S1 = (wj[:, None] * Xall[risk]).sum(0)
        S2 = (Xall[risk] * wj[:, None]).T @ Xall[risk]
        we = wts[d_ev]
        Xe = Xall[d_ev]
        g += (we[:, None] * (Xe - S1 / S0)).sum(0)
        H += we.sum() * (S2 / S0 - np.outer(S1, S1) / S0 ** 2)
    step = np.linalg.solve(H + 1e-8 * np.eye(len(beta)), g)
    beta += step
    if np.max(np.abs(step)) < 1e-8:
        break
cov_fg = np.linalg.inv(H + 1e-8 * np.eye(len(beta)))
se_fg = math.sqrt(cov_fg[0, 0]) / fg["AL_high"].std()   # 与 b_al 同尺度
b_al = beta[0] / fg["AL_high"].std()  # 还原到原始尺度（0/1 变量不受影响）
shr, lo3, hi3 = math.exp(b_al), math.exp(b_al - 1.96 * se_fg), math.exp(b_al + 1.96 * se_fg)
z3 = abs(b_al / se_fg); p3 = 2 * (1 - 0.5 * (1 + math.erf(z3 / math.sqrt(2))))
print(f"S3 Fine-Gray CVD death:      sHR={shr:.2f} ({lo3:.2f}-{hi3:.2f}) p={p3:.3g}  [model-based SE]")

# ---- S4: PHQ-9（2005-2010 周期）----
frames = []
for y, suf in [(2005, "_D"), (2007, "_E"), (2009, "_F")]:
    f = [x for x in os.listdir(RAW) if x.startswith(f"{y}_DPQ_")][0]
    dpq = pd.read_sas(os.path.join(RAW, f), format="xport")
    items = [c for c in dpq.columns if c.startswith("DPQ0") and c != "DPQ100"]
    dpq["PHQ9"] = dpq[items].apply(pd.to_numeric, errors="coerce").where(lambda x: x < 9).sum(axis=1, min_count=9)
    frames.append(dpq[["SEQN", "PHQ9"]])
phq = pd.concat(frames)
d4 = d.merge(phq, on="SEQN", how="inner")
d4["depression"] = (d4["PHQ9"] >= 10).astype(float)
print(f"\nS4: PHQ-9 subsample 2005-2010, n={len(d4)}")
def _phi(z): return 0.5 * (1 + math.erf(z / math.sqrt(2)))
dd = d4.dropna(subset=["PHQ9", "AL7", "RIDAGEYR", "female"])
y = dd["PHQ9"].values.astype(float)
X = np.column_stack([np.ones(len(dd)), dd["AL7"].values, dd["RIDAGEYR"].values, dd["female"].values])
W = dd["wtsaf6"].values
b = np.linalg.solve(X.T @ (W[:, None] * X), X.T @ (W * y))
u = y - X @ b
cov = np.linalg.inv(X.T @ (W[:, None] * X)) @ (X.T @ ((W ** 2 * u ** 2)[:, None] * X)) @ np.linalg.inv(X.T @ (W[:, None] * X))
se = math.sqrt(cov[1, 1]); z = b[1] / se
print(f"AL7 -> PHQ9 (adj age,sex): beta={b[1]:+.3f} p={2*(1-_phi(abs(z))):.3g}")
cox(d4.dropna(subset=["depression"]), "dead", ["depression"] + COVS, "depression(PHQ9>=10) -> death")
dd = d4.dropna(subset=["depression"])
cox(dd, "dead", ["AL_high"] + COVS + ["depression"], "AL>=3 -> death, adj PHQ9")

print("\nall sensitivity analyses done")
