# -*- coding: utf-8 -*-
"""拔高项19: 铁状态 -> 糖尿病肾病 双样本MR
暴露: Bell et al. 2021 Commun Biol 62个独立变异/87关联 (P<3e-8, r2<0.1, 文献自带独立变异集)
结局: FinnGen R11 DM_NEPHROPATHY (本地全量summary stats)
方法: IVW(随机效应) + MR-Egger + 加权中位数(bootstrap SE) + Cochran Q + Egger截距 + Steiger
输出: data/results/iron_mr_dm_nephropathy.csv + iron_mr_harmonised_<trait>.csv
"""
import pandas as pd, numpy as np, gzip, math, os
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
IV = os.path.join(BASE, "data", "mr", "bell2021_instruments.csv")
FG = os.path.join(BASE, "data", "mr", "finngen_R11_DM_NEPHROPATHY.gz")
RES = os.path.join(BASE, "data", "results")
os.makedirs(RES, exist_ok=True)

iv = pd.read_csv(IV)
iv["ea"] = iv["ea"].str.upper()
iv["nea"] = iv["nea"].str.upper()
need = set(iv["rsid"].dropna())

# ---- 提取 FinnGen 中匹配 rsid 的行 ----
rows = []
with gzip.open(FG, "rt") as f:
    hdr = f.readline().strip().split("\t")
    i_rs, i_ref, i_alt = hdr.index("rsids"), hdr.index("ref"), hdr.index("alt")
    i_b, i_se, i_af, i_p = hdr.index("beta"), hdr.index("sebeta"), hdr.index("af_alt"), hdr.index("pval")
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[i_rs] in need:
            rows.append((c[i_rs], c[i_ref], c[i_alt], float(c[i_b]), float(c[i_se]), float(c[i_af]), float(c[i_p])))
oc = pd.DataFrame(rows, columns=["rsid", "ref", "alt", "beta_out", "se_out", "eaf_out", "p_out"])
print(f"FinnGen matched rows: {len(oc)} / {len(need)} needed")

iv2 = iv.rename(columns={"beta": "beta_x", "se": "se_x", "pval": "p_x"})
m = iv2.merge(oc, on="rsid", how="inner")
m["eaf_x"] = m["maf_pct"] / 100.0  # 效应等位基因为minor allele

PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
def align(r):
    ea, nea, ref, alt = r["ea"], r["nea"], r["ref"], r["alt"]
    if {ea, nea} != {ref, alt}:
        return 0  # 等位基因不匹配, 剔除
    if (ea, nea) in PAL:
        # 回文: ea即minor allele(MAF<50%); 用FinnGen alt频率定向
        if abs(r["eaf_out"] - 0.5) < 0.08:
            return 0  # 频率近0.5无法定向, 剔除
        return 1 if r["eaf_out"] < 0.5 else -1  # alt为minor则alt=ea
    return 1 if ea == alt else -1

m["sign"] = m.apply(align, axis=1)
drop = m["sign"] == 0
print(f"dropped (allele/palindrome-ambiguous): {drop.sum()}")
m = m[~drop].copy()
m["beta_y"] = m["beta_out"] * m["sign"]
m["eaf_y"] = np.where(m["sign"] == -1, 1 - m["eaf_out"], m["eaf_out"])
m["F"] = (m["beta_x"] / m["se_x"]) ** 2
m = m[m["F"] > 10]
print(f"kept after F>10: {len(m)}; min F = {m['F'].min():.1f}")

def ivw(by, bx, bye):
    w = 1 / bye ** 2
    theta = np.sum(w * by * bx) / np.sum(w * bx ** 2)
    se = math.sqrt(1 / np.sum(w * bx ** 2))
    q = np.sum(w * (by - theta * bx) ** 2)
    df = len(by) - 1
    p_het = 1 - stats.chi2.cdf(q, df)
    phi = max(1.0, q / df)
    se_re = se * math.sqrt(phi)
    return theta, se_re, 2 * (1 - stats.norm.cdf(abs(theta / se_re))), q, p_het

def mr_egger(by, bx, bye):
    s = np.sign(bx)
    by_s, bx_s = by * s, bx * s
    w = 1 / bye ** 2
    X = np.column_stack([np.ones_like(bx_s), bx_s])
    W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ by_s)
    q = np.sum(w * (by_s - X @ beta) ** 2)
    df = len(by_s) - 2
    phi = max(1.0, q / df)
    cov = np.linalg.inv(X.T @ W @ X) * phi
    p_int = 2 * (1 - stats.norm.cdf(abs(beta[0] / math.sqrt(cov[0, 0]))))
    return beta[0], math.sqrt(cov[0, 0]), p_int, beta[1], math.sqrt(cov[1, 1]), q, 1 - stats.chi2.cdf(q, df)

def weighted_median(by, bx, bxe, bye, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    def wm(bx_, by_, bye_):
        t = by_ / bx_
        w = bx_ ** 2 / bye_ ** 2
        o = np.argsort(t)
        cw = np.cumsum(w[o]) / w.sum()
        return t[o][min(np.searchsorted(cw, 0.5), len(t) - 1)]
    theta = wm(bx, by, bye)
    boots = []
    for _ in range(n_boot):
        bx_b = rng.normal(bx, bxe)
        by_b = rng.normal(by, bye)
        boots.append(wm(bx_b, by_b, bye))
    return theta, float(np.std(boots))

res = []
for trait in ["Iron", "Ferritin", "TSAT", "TIBC"]:
    d = m[m["trait"] == trait].copy()
    if len(d) < 3:
        print(f"{trait}: too few SNPs ({len(d)}), skipped"); continue
    bx, by = d["beta_x"].values, d["beta_y"].values
    bxe, bye = d["se_x"].values, d["se_out"].values
    t, se, p, q, pq = ivw(by, bx, bye)
    b0, se0, p_int, b1, se1, qe, pqe = mr_egger(by, bx, bye)
    wm, wm_se = weighted_median(by, bx, bxe, bye)
    p_wm = 2 * (1 - stats.norm.cdf(abs(wm / wm_se)))
    # Steiger
    r2x = 2 * d["eaf_x"].values * (1 - d["eaf_x"].values) * bx ** 2
    r2y = 2 * d["eaf_y"].values * (1 - d["eaf_y"].values) * by ** 2
    steiger_ok = r2x.sum() > r2y.sum()
    res.append(dict(trait=trait, n_snp=len(d), min_F=round(d["F"].min(), 1),
                    IVW_beta=round(t, 4), IVW_se=round(se, 4), IVW_OR=round(math.exp(t), 3),
                    IVW_lo=round(math.exp(t - 1.96 * se), 3), IVW_hi=round(math.exp(t + 1.96 * se), 3),
                    IVW_p=f"{p:.3g}", Q=round(q, 1), Q_p=f"{pq:.3g}",
                    Egger_OR=round(math.exp(b1), 3), Egger_p=f"{2*(1-stats.norm.cdf(abs(b1/se1))):.3g}",
                    Egger_int=round(b0, 4), Egger_int_p=f"{p_int:.3g}",
                    WM_OR=round(math.exp(wm), 3), WM_lo=round(math.exp(wm - 1.96 * wm_se), 3),
                    WM_hi=round(math.exp(wm + 1.96 * wm_se), 3), WM_p=f"{p_wm:.3g}",
                    Steiger_dir_ok=bool(steiger_ok),
                    mean_R2x=round(float(r2x.mean()), 5), mean_R2y=round(float(r2y.mean()), 6)))
    d.to_csv(os.path.join(RES, f"iron_mr_harmonised_{trait.lower()}.csv"), index=False)
    print(f"\n== {trait} (n={len(d)}, minF={d['F'].min():.0f}) ==")
    print(f"IVW: OR={math.exp(t):.3f} ({math.exp(t-1.96*se):.3f}-{math.exp(t+1.96*se):.3f}) p={p:.3g}; Q p={pq:.3g}")
    print(f"Egger: OR={math.exp(b1):.3f} p={2*(1-stats.norm.cdf(abs(b1/se1))):.3g}; intercept={b0:+.4f} p={p_int:.3g}")
    print(f"WM: OR={math.exp(wm):.3f} ({math.exp(wm-1.96*wm_se):.3f}-{math.exp(wm+1.96*wm_se):.3f}) p={p_wm:.3g}; Steiger ok={steiger_ok}")

pd.DataFrame(res).to_csv(os.path.join(RES, "iron_mr_dm_nephropathy.csv"), index=False)
print("\nsaved data/results/iron_mr_dm_nephropathy.csv")
