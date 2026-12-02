# -*- coding: utf-8 -*-
"""Figure 3 + 亚组：AL→铁稳态介质（加权线性回归，三明治SE）+ DKD亚组Cox与交互检验"""
import pandas as pd, numpy as np, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter

DATA = r"D:\投稿\双热点基因\双热点基因\data"
FIG = r"D:\投稿\双热点基因\双热点基因\figures"

d = pd.read_csv(os.path.join(DATA, "cohort_diabetes_al7.csv"))
d["dead"] = d["mortstat"].fillna(0).astype(int)
d["time"] = d["permth_exm"].astype(float)
d = d[(d["time"] > 0) & d["wtsaf6"].notna() & (d["wtsaf6"] > 0)].copy()
d["female"] = (d["RIAGENDR"] == 2).astype(float)
d["smoker"] = np.where(d["SMQ020"] == 2, 0, np.where(d["SMQ020"] == 1, 1, np.nan))
drink = np.full(len(d), np.nan)
for c in ("ALQ100", "ALQ101"):
    if c in d.columns:
        drink = np.where(d[c].isin([1, 2]), (d[c] == 1).astype(float), drink)
d["drinker"] = drink
d["edu"] = d["DMDEDUC2"].where(d["DMDEDUC2"].isin([1, 2, 3, 4, 5]))
d["AL_grp"] = pd.cut(d["AL7"], [-0.1, 0.9, 1.9, 2.9, 10], labels=["0", "1", "2", ">=3"])
d["AL_high"] = (d["AL7"] >= 3).astype(float)

def _phi(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))

def wls_robust(y, Xdf, wt):
    """加权最小二乘 + HC0 三明治SE"""
    m = np.isfinite(y) & np.isfinite(wt) & (wt > 0)
    Xdf = Xdf.loc[m]
    y, wt = y[m], wt[m]
    X = np.column_stack([np.ones(len(y))] + [Xdf[c].values.astype(float) for c in Xdf.columns])
    names = ["const"] + list(Xdf.columns)
    W = wt
    XtWX = X.T @ (W[:, None] * X)
    XtWXi = np.linalg.inv(XtWX)
    beta = XtWXi @ (X.T @ (W * y))
    u = y - X @ beta
    meat = X.T @ ((W ** 2 * u ** 2)[:, None] * X)
    cov = XtWXi @ meat @ XtWXi
    out = {}
    for i, n in enumerate(names):
        b, se = beta[i], math.sqrt(cov[i, i])
        z = b / se
        out[n] = (b, b - 1.96 * se, b + 1.96 * se, 2 * (1 - _phi(abs(z))))
    return out

# ---------- 1. AL → 介质 ----------
meds = [("Ferritin", "FERRITIN", True), ("Serum iron", "IRON", False),
        ("GGT", "GGT", True), ("Uric acid", "UA", False), ("LDH", "LDH", True)]
covs = ["RIDAGEYR", "female", "smoker", "HBA1C", "eGFR"]
rows = []
for lab, col, logt in meds:
    dd = d.dropna(subset=[col] + covs)
    y = dd[col].astype(float).values
    if logt:
        y = np.log(y)
    # 加权标准化，β 可跨介质比较（per SD, per AL point）
    wv = dd["wtsaf6"].values
    mu = np.average(y, weights=wv)
    sd = math.sqrt(np.average((y - mu) ** 2, weights=wv))
    yz = (y - mu) / sd
    X = dd[["AL7"] + covs]
    r = wls_robust(yz, X, dd["wtsaf6"].values)["AL7"]
    rows.append([lab + (" (log)" if logt else ""), len(dd), *r])
    print(f"{lab:16s} n={len(dd)} beta/AL point={r[0]:+.4f} SD ({r[1]:+.4f}~{r[2]:+.4f}) p={r[3]:.2e}")
t3 = pd.DataFrame(rows, columns=["Mediator", "N", "Beta_perSD", "CI_lo", "CI_hi", "P"])
t3.to_csv(os.path.join(DATA, "table3_mediators.csv"), index=False)

# ---------- 2. DKD 亚组 + 交互 ----------
def cox_hr(sub, label):
    cols = ["time", "dead", "wtsaf6", "AL_high", "RIDAGEYR", "female", "smoker", "HBA1C"]
    dd = sub[cols].dropna()
    cph = CoxPHFitter()
    cph.fit(dd, duration_col="time", event_col="dead", weights_col="wtsaf6", robust=True)
    r = cph.summary.loc["AL_high"]
    print(f"{label:22s} n={len(dd):5d} events={int(dd.dead.sum()):4d} "
          f'HR(AL>=3)={r["exp(coef)"]:.2f} ({r["exp(coef) lower 95%"]:.2f}-{r["exp(coef) upper 95%"]:.2f}) p={r["p"]:.3g}')
    return r["exp(coef)"], r["exp(coef) lower 95%"], r["exp(coef) upper 95%"], r["p"]

print("\n--- DKD subgroup (UACR>=30) ---")
hr_dkd = cox_hr(d[d["dkd_uacr"] == 1], "DKD")
hr_non = cox_hr(d[d["dkd_uacr"] == 0], "non-DKD")

# 交互项
dd = d[["time", "dead", "wtsaf6", "AL_high", "dkd_uacr",
        "RIDAGEYR", "female", "smoker", "HBA1C"]].dropna().copy()
dd["ALxDKD"] = dd["AL_high"] * dd["dkd_uacr"]
cph = CoxPHFitter()
cph.fit(dd, duration_col="time", event_col="dead", weights_col="wtsaf6", robust=True)
ri = cph.summary.loc["ALxDKD"]
print(f'interaction ALxDKD: HR={ri["exp(coef)"]:.2f} p={ri["p"]:.3g}')

# CVD 死亡（次要终点）
dd2 = d[["time", "cvd_death", "wtsaf6", "AL_high", "RIDAGEYR", "female", "smoker", "HBA1C"]].dropna()
cph2 = CoxPHFitter()
cph2.fit(dd2, duration_col="time", event_col="cvd_death", weights_col="wtsaf6", robust=True)
r2 = cph2.summary.loc["AL_high"]
print(f'\nCVD mortality: HR(AL>=3)={r2["exp(coef)"]:.2f} ({r2["exp(coef) lower 95%"]:.2f}-{r2["exp(coef) upper 95%"]:.2f}) p={r2["p"]:.3g}')

# ---------- 3. Figure 3 ----------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), gridspec_kw={"width_ratios": [1, 1.35]})
ax = axes[0]
labs = [r[0] for r in rows][::-1]
betas = np.array([r[2] for r in rows])[::-1]
lo = np.array([r[3] for r in rows])[::-1]
hi = np.array([r[4] for r in rows])[::-1]
yp = np.arange(len(labs))
ax.errorbar(betas, yp, xerr=[betas - lo, hi - betas], fmt="o", color="#b03a48",
            ecolor="#b03a48", elinewidth=1.6, capsize=3)
ax.axvline(0, color="grey", ls="--", lw=1)
ax.set_yticks(yp); ax.set_yticklabels(labs)
ax.set_xlabel("Adjusted beta per 1-point AL (SD units)")
ax.set_title("A. AL vs iron/oxidative-stress mediators")

ax = axes[1]
plot_meds = [("Ferritin (ng/mL)", "FERRITIN", True), ("GGT (U/L)", "GGT", True),
             ("Uric acid (mg/dL)", "UA", False), ("LDH (U/L)", "LDH", True)]
groups = ["0", "1", "2", ">=3"]
ncol = len(plot_meds)
for k, (lab, col, logt) in enumerate(plot_meds):
    axx = ax.inset_axes([0.02 + k * 0.245, 0.12, 0.21, 0.82])
    data_g = []
    for g in groups:
        v = d.loc[d["AL_grp"] == g, col].astype(float).dropna()
        v = v[np.isfinite(v)]
        if logt:
            v = np.log10(v)
        data_g.append(v)
    bp = axx.boxplot(data_g, showfliers=False, widths=0.6, patch_artist=True)
    for patch in bp["boxes"]:
        patch.set_facecolor("#eaf2fb"); patch.set_edgecolor("#4a6fa5")
    for med in bp["medians"]:
        med.set_color("#b03a48")
    axx.set_xticklabels(["0", "1", "2", "≥3"], fontsize=8)
    axx.set_title(lab + ("\n(log scale)" if logt else ""), fontsize=9)
    axx.tick_params(labelsize=8)
ax.axis("off")
ax.set_title("B. Mediator distribution across AL groups", fontsize=11)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig3_mediators.png"), dpi=300, bbox_inches="tight")
print("\nsaved fig3_mediators.png")
