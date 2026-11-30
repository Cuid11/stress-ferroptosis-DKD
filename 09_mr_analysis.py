# -*- coding: utf-8 -*-
"""MR 步骤3：等位基因对齐 + IVW / 加权中位数 / MR-Egger / Cochran's Q / Steiger 方向检验"""
import pandas as pd, numpy as np, os, math
from scipy import stats

OUT = r"D:\投稿\双热点基因\双热点基因\data\mr"
iv = pd.read_csv(os.path.join(OUT, "instruments_mdd.csv"))
oc = pd.read_csv(os.path.join(OUT, "outcome_dkd_finngen_r11.csv"))
print("FinnGen cols:", oc.columns.tolist())

# FinnGen R11 列: #chrom, pos, ref, alt, rsids, nearest_genes, pval, mlogp, beta, sebeta, af_alt, af_alt_cases, af_alt_controls
oc = oc.rename(columns={"#chrom": "chr", "rsids": "rsid", "pval": "p_out",
                        "beta": "beta_out", "sebeta": "se_out", "af_alt": "eaf_out"})
m = iv.merge(oc[["rsid", "ref", "alt", "beta_out", "se_out", "eaf_out", "p_out"]], on="rsid", how="inner")
print("matched SNPs:", len(m))

def flip_needed(row):
    ea, oa = row["ea"].upper(), row["oa"].upper()
    ref, alt = row["ref"].upper(), row["alt"].upper()
    if ea == alt and oa == ref:
        return 1
    if ea == ref and oa == alt:
        return -1
    return 0  # 链不匹配（含互补链问题），剔除

m["sign"] = m.apply(flip_needed, axis=1)
amb = m["sign"] == 0
print(f"allele-mismatched/palindromic dropped: {amb.sum()}")
m = m[~amb].copy()
m["beta_out_aligned"] = m["beta_out"] * m["sign"]

bx, bxe = m["beta"].values, m["se"].values
by, bye = m["beta_out_aligned"].values, m["se_out"].values

def ivw(by, bx, bye):
    w = 1 / bye ** 2
    theta = np.sum(w * by * bx) / np.sum(w * bx ** 2)
    se = math.sqrt(1 / np.sum(w * bx ** 2))
    q = np.sum(w * (by - theta * bx) ** 2)
    df = len(by) - 1
    p_het = 1 - stats.chi2.cdf(q, df)
    # 随机效应校正
    phi = max(1.0, q / df)
    se_re = se * math.sqrt(phi)
    return theta, se_re, 2 * (1 - stats.norm.cdf(abs(theta / se_re))), q, p_het

def mr_egger(by, bx, bxe, bye):
    # 符号定向：使 bx>0
    s = np.sign(bx)
    by_s, bx_s = by * s, bx * s
    w = 1 / bye ** 2
    X = np.column_stack([np.ones_like(bx_s), bx_s])
    W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ by_s)
    yhat = X @ beta
    q = np.sum(w * (by_s - yhat) ** 2)
    df = len(by_s) - 2
    phi = max(1.0, q / df)
    cov = np.linalg.inv(X.T @ W @ X) * phi
    return beta[0], math.sqrt(cov[0, 0]), beta[1], math.sqrt(cov[1, 1]), q, 1 - stats.chi2.cdf(q, df)

def weighted_median(by, bx, bye):
    theta_j = by / bx
    w = bx ** 2 / bye ** 2
    order = np.argsort(theta_j)
    theta_j, w = theta_j[order], w[order]
    cw = np.cumsum(w) / w.sum()
    k = np.searchsorted(cw, 0.5)
    return theta_j[min(k, len(theta_j) - 1)]

t, se, p, q, pq = ivw(by, bx, bye)
print(f"\nIVW (random-effects): OR={math.exp(t):.3f} ({math.exp(t-1.96*se):.3f}-{math.exp(t+1.96*se):.3f}) p={p:.3g}")
print(f"Cochran's Q={q:.1f}, p_het={pq:.3g}")
b0, se0, b1, se1, qe, pqe = mr_egger(by, bx, bxe, bye)
print(f"MR-Egger: slope OR={math.exp(b1):.3f} (se {se1:.3f}), intercept={b0:+.4f} (p={2*(1-stats.norm.cdf(abs(b0/se0))):.3g})")
wm = weighted_median(by, bx, bye)
print(f"Weighted median: OR={math.exp(wm):.3f}")

# Steiger 方向检验：比较暴露/结局的解释方差
r2x = 2 * m["eaf"].values * (1 - m["eaf"].values) * bx ** 2
eaf_out = m["eaf_out"].values
eaf_out = np.where(m["sign"] == -1, 1 - eaf_out, eaf_out)
r2y = 2 * eaf_out * (1 - eaf_out) * by ** 2
print(f"Steiger: mean R2 exposure={r2x.mean():.4f}, outcome={r2y.mean():.4f}, "
      f"direction correct: {r2x.sum() > r2y.sum()}")

m[["rsid", "ea", "oa", "beta", "se", "beta_out_aligned", "se_out", "p", "p_out"]].to_csv(
    os.path.join(OUT, "mr_harmonised.csv"), index=False)
print("\nsaved mr_harmonised.csv")
