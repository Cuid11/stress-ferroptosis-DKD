# -*- coding: utf-8 -*-
"""生成 Table 1（按死亡结局分层的加权基线特征）和 Figure 1（样本流程图）"""
import pandas as pd, numpy as np, os
import math

def _norm_cdf(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))

def wpval_cont(x, g, wt):
    """加权回归近似 p 值（终稿建议用 R survey 包复核）"""
    m = np.isfinite(x) & np.isfinite(wt) & (wt > 0)
    x, g, wt = x[m].astype(float), g[m].astype(float), wt[m].astype(float)
    X = np.column_stack([np.ones_like(g), g])
    W = wt
    XtWX = X.T @ (W[:, None] * X)
    try:
        beta = np.linalg.solve(XtWX, X.T @ (W * x))
        resid = x - X @ beta
        dof = max(len(x) - 2, 1)
        s2 = (W * resid ** 2).sum() / dof
        se = math.sqrt(s2 * np.linalg.inv(XtWX)[1, 1])
        z = abs(beta[1] / se)
        return 2 * (1 - _norm_cdf(z))
    except Exception:
        return np.nan
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

DATA = r"D:\投稿\双热点基因\双热点基因\data"
FIG = r"D:\投稿\双热点基因\双热点基因\figures"
os.makedirs(FIG, exist_ok=True)

d = pd.read_csv(os.path.join(DATA, "cohort_diabetes_al7.csv"))
w = d["wtsaf6"].clip(lower=0)
d["dead"] = d["mortstat"].fillna(0).astype(int)
d["followup_y"] = d["permth_exm"] / 12.0
d["smoker"] = np.where(d["SMQ020"] == 2, 0, np.where(d["SMQ020"] == 1, 1, np.nan))
d["female"] = (d["RIAGENDR"] == 2).astype(float)

print(f"N={len(d)}, deaths={int(d.dead.sum())}, "
      f"median follow-up={d.followup_y.median():.1f} y, "
      f"CVD deaths={int(d.cvd_death.sum())}, DKD(UACR>=30)={int(d.dkd_uacr.sum())}")

def wmean(x, wt):
    m = np.isfinite(x) & np.isfinite(wt) & (wt > 0)
    x, wt = x[m], wt[m]
    mu = np.average(x, weights=wt)
    var = np.average((x - mu) ** 2, weights=wt)
    return mu, np.sqrt(var), m.sum()

def wpct(x, wt):
    m = np.isfinite(x) & np.isfinite(wt) & (wt > 0)
    return np.average(x[m], weights=wt[m]) * 100, m.sum()

def wpval_cont_dup_removed():
    pass

rows = []
cont = [("Age, years", "RIDAGEYR"), ("BMI, kg/m2", "BMXBMI"), ("HbA1c, %", "HBA1C"),
        ("FPG, mg/dL", "FPG"), ("eGFR, mL/min/1.73m2", "eGFR"), ("UACR, mg/g", "UACR"),
        ("Modified AL score (0-7)", "AL7"), ("Ferritin, ng/mL", "FERRITIN"),
        ("Serum iron, ug/dL", "IRON"), ("GGT, U/L", "GGT"), ("Uric acid, mg/dL", "UA"),
        ("LDH, U/L", "LDH"), ("Follow-up, years", "followup_y")]
cat = [("Female, %", "female"), ("Smoker, %", "smoker"), ("DKD (UACR>=30), %", "dkd_uacr")]

for lab, v in cont:
    mu_a, sd_a, na = wmean(d.loc[d.dead == 0, v].values.astype(float), w[d.dead == 0].values)
    mu_d, sd_d, nd = wmean(d.loc[d.dead == 1, v].values.astype(float), w[d.dead == 1].values)
    p = wpval_cont(d[v].values.astype(float), d["dead"].values.astype(float), w.values)
    rows.append([lab, f"{mu_a:.1f} ({sd_a:.1f})", f"{mu_d:.1f} ({sd_d:.1f})", f"{p:.4f}"])
for lab, v in cat:
    p_a, _ = wpct(d.loc[d.dead == 0, v].values.astype(float), w[d.dead == 0].values)
    p_d, _ = wpct(d.loc[d.dead == 1, v].values.astype(float), w[d.dead == 1].values)
    p = wpval_cont(d[v].values.astype(float), d["dead"].values.astype(float), w.values)
    rows.append([lab, f"{p_a:.1f}%", f"{p_d:.1f}%", f"{p:.4f}"])

t1 = pd.DataFrame(rows, columns=["Variable", "Alive", "Dead", "P"])
t1.to_csv(os.path.join(DATA, "table1_baseline.csv"), index=False)
print(t1.to_string(index=False))

# ---- Figure 1: 样本流程图 ----
steps = [
    "NHANES 1999-2010\nall participants\nN = 62,160",
    "Adults aged ≥ 20 y\nN = 32,464",
    "Diabetes\n(self-report / medication /\nHbA1c ≥ 6.5% / FPG ≥ 126)\nN = 4,694",
    "Complete 7-component\nmodified AL data\nN = 2,012",
    "Mortality linkage eligible\n(NDI through 2019)\nN = 2,011",
]
fig, ax = plt.subplots(figsize=(5.2, 8.6))
ax.axis("off")
y = 1.0
BOX_H, STEP = 0.15, 0.185  # 框高 < 步距，框间留缝，框必然闭合且文字不外溢
for i, s in enumerate(steps):
    box = FancyBboxPatch((0.08, y - BOX_H / 2), 0.84, BOX_H,
                         boxstyle="round,pad=0.012",
                         fc="#eaf2fb" if i < len(steps) - 1 else "#fdeecb",
                         ec="#4a6fa5", lw=1.4)
    ax.add_patch(box)
    ax.text(0.5, y, s, ha="center", va="center", fontsize=10)
    if i < len(steps) - 1:
        ax.add_patch(FancyArrowPatch((0.5, y - BOX_H / 2 - 0.004), (0.5, y - STEP + BOX_H / 2 + 0.004),
                                     arrowstyle="-|>", mutation_scale=16,
                                     color="#4a6fa5", lw=1.4))
    y -= STEP
ax.set_xlim(0, 1); ax.set_ylim(y + STEP - BOX_H / 2 - 0.06, 1.12)
ax.set_title("A  Study sample flowchart", fontsize=12, pad=12, loc="left")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "fig1_flowchart.png"), dpi=300, bbox_inches="tight")
print("saved fig1_flowchart.png")
