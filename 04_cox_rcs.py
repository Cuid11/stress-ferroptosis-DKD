# -*- coding: utf-8 -*-
"""主结果：改良AL(7组分) → 全因死亡 加权Cox三模型 + RCS剂量反应 + KM曲线（Figure 2, Table 2）"""
import pandas as pd, numpy as np, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter, KaplanMeierFitter

DATA = r"D:\投稿\双热点基因\双热点基因\data"
FIG = r"D:\投稿\双热点基因\双热点基因\figures"

d = pd.read_csv(os.path.join(DATA, "cohort_diabetes_al7.csv"))
d["dead"] = d["mortstat"].fillna(0).astype(int)
d["time"] = d["permth_exm"].astype(float)
d = d[(d["time"] > 0) & d["wtsaf6"].notna() & (d["wtsaf6"] > 0)].copy()

# 分组：0 / 1 / 2 / >=3
d["AL_grp"] = pd.cut(d["AL7"], [-0.1, 0.9, 1.9, 2.9, 10], labels=["0", "1", "2", ">=3"])

# 协变量统一
d["female"] = (d["RIAGENDR"] == 2).astype(float)
d["smoker"] = np.where(d["SMQ020"] == 2, 0, np.where(d["SMQ020"] == 1, 1, np.nan))
drink = np.full(len(d), np.nan)
for c in ("ALQ100", "ALQ101"):
    if c in d.columns:
        drink = np.where(d[c].isin([1, 2]), (d[c] == 1).astype(float), drink)
d["drinker"] = drink
d["edu"] = d["DMDEDUC2"].where(d["DMDEDUC2"].isin([1, 2, 3, 4, 5]))
race_map = {1: "MexAm", 2: "OtherHisp", 3: "NHWhite", 4: "NHBlack", 5: "Other"}
d["race"] = d["RIDRETH1"].map(race_map)

cov_m2 = ["RIDAGEYR", "female"]
cov_m3 = cov_m2 + ["edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR"]

def run_cox(df, covs, label):
    cols = ["time", "dead", "wtsaf6"] + covs + ["AL_grp"]
    dd = df[cols].dropna().copy()
    dd = pd.get_dummies(dd, columns=["AL_grp"], drop_first=False)
    grp_cols = [c for c in dd.columns if c.startswith("AL_grp_")]
    keep = [c for c in grp_cols if c != "AL_grp_0"]  # 参照组 AL=0
    # race dummies
    if "race" in covs:
        dd = dd.drop(columns=["race"])
    covs2 = [c for c in covs if c != "race"]
    X = dd[["time", "dead", "wtsaf6"] + keep + covs2].copy()
    cph = CoxPHFitter()
    cph.fit(X, duration_col="time", event_col="dead", weights_col="wtsaf6", robust=True)
    s = cph.summary
    print(f"\n== {label} (n={len(dd)}, events={int(dd.dead.sum())}) ==")
    res = {}
    for c in keep:
        r = s.loc[c]
        res[c] = (r["exp(coef)"], r["exp(coef) lower 95%"], r["exp(coef) upper 95%"], r["p"])
        print(f'{c:12s} HR={r["exp(coef)"]:.2f} ({r["exp(coef) lower 95%"]:.2f}-{r["exp(coef) upper 95%"]:.2f}) p={r["p"]:.4f}')
    return res, len(dd), int(dd.dead.sum())

models = {}
models["Model 1 (unadj)"] = run_cox(d, [], "Model 1 (unadj)")
models["Model 2 (+age,sex)"] = run_cox(d, cov_m2, "Model 2 (+age,sex)")
models["Model 3 (full)"] = run_cox(d, cov_m3, "Model 3 (full)")

# 连续 AL（每升高1分）
for lab, covs in [("M1", []), ("M2", cov_m2), ("M3", cov_m3)]:
    cols = ["time", "dead", "wtsaf6", "AL7"] + covs
    dd = d[cols].dropna()
    cph = CoxPHFitter()
    cph.fit(dd, duration_col="time", event_col="dead", weights_col="wtsaf6", robust=True)
    r = cph.summary.loc["AL7"]
    print(f'continuous AL7 {lab}: HR={r["exp(coef)"]:.3f} ({r["exp(coef) lower 95%"]:.3f}-{r["exp(coef) upper 95%"]:.3f}) p={r["p"]:.4g}')

# 保存 Table 2
t2 = []
for mn, (res, n, ev) in models.items():
    for g, (hr, lo, hi, p) in res.items():
        t2.append([mn, g.replace("AL_grp_", ""), n, ev, f"{hr:.2f} ({lo:.2f}-{hi:.2f})", f"{p:.4f}"])
pd.DataFrame(t2, columns=["Model", "AL group", "N", "Events", "HR (95%CI)", "P"]).to_csv(
    os.path.join(DATA, "table2_cox.csv"), index=False)

# ---------- RCS（4 节点限制性立方样条，手写基函数） ----------
def rcs_basis(x, knots):
    x = np.asarray(x, float)
    out = [x]
    k = knots
    for j in range(len(k) - 2):
        tj, tk1, tk = k[j], k[-2], k[-1]
        t_j1 = k[len(k) - 2]
        v = (np.maximum(x - tj, 0) ** 3
             - (np.maximum(x - tk1, 0) ** 3) * (tk - tj) / (tk - tk1)
             + (np.maximum(x - tk, 0) ** 3) * (tk1 - tj) / (tk - tk1))
        out.append(v)
    return np.column_stack(out)

knots = np.quantile(d["AL7"], [0.05, 0.35, 0.65, 0.95])
knots = np.unique(knots)
if len(knots) < 4:
    knots = np.array([0.0, 1.0, 2.0, 4.0])
print("\nRCS knots:", knots)
B = rcs_basis(d["AL7"].values, knots)
dd = d[["time", "dead", "wtsaf6"] + cov_m3].dropna().copy()
idx = dd.index
Bm = rcs_basis(d.loc[idx, "AL7"].values, knots)
for j in range(Bm.shape[1]):
    dd[f"rcs{j}"] = Bm[:, j]
cph = CoxPHFitter()
cph.fit(dd, duration_col="time", event_col="dead", weights_col="wtsaf6", robust=True)

ref = 1.0  # AL=1 为参照
xs = np.linspace(0, 6, 121)
Bx = rcs_basis(xs, knots)
Bref = rcs_basis(np.array([ref]), knots)
beta = cph.params_[[f"rcs{j}" for j in range(Bm.shape[1])]].values
cov = cph.variance_matrix_.loc[[f"rcs{j}" for j in range(Bm.shape[1])],
                               [f"rcs{j}" for j in range(Bm.shape[1])]].values
diff = Bx - Bref
loghr = diff @ beta
se = np.sqrt(np.einsum("ij,jk,ik->i", diff, cov, diff))
lo, hi = np.exp(loghr - 1.96 * se), np.exp(loghr + 1.96 * se)
hr = np.exp(loghr)

# ---------- KM ----------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
ax = axes[0]
colors = {"0": "#4a90d9", "1": "#67b26f", "2": "#f0ad4e", ">=3": "#d9534f"}
for g in ["0", "1", "2", ">=3"]:
    sub = d[d["AL_grp"] == g]
    km = KaplanMeierFitter()
    lab = {"0": "AL = 0", "1": "AL = 1", "2": "AL = 2", ">=3": "AL ≥ 3"}[g]
    km.fit(sub["time"] / 12, sub["dead"], weights=sub["wtsaf6"], label=f"{lab} (n={len(sub)})")
    km.plot_survival_function(ax=ax, color=colors[g], ci_show=False)
ax.set_xlabel("Follow-up (years)"); ax.set_ylabel("Survival probability")
ax.set_title("A. Weighted Kaplan-Meier by modified AL")
ax.legend(frameon=False); ax.set_ylim(0.4, 1.0)

ax = axes[1]
ax.plot(xs, hr, color="#b03a48", lw=2)
ax.fill_between(xs, lo, hi, color="#b03a48", alpha=0.18)
ax.axhline(1, color="grey", ls="--", lw=1)
ax.set_xlabel("Modified AL score (0-7)"); ax.set_ylabel("HR for all-cause mortality")
ax.set_title(f"B. RCS dose-response (ref: AL=1, knots {[int(k) for k in knots]})")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig2_km_rcs.png"), dpi=300, bbox_inches="tight")
print("\nsaved fig2_km_rcs.png")
