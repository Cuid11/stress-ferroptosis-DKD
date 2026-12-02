# -*- coding: utf-8 -*-
"""拔高项19附带: 血清尿酸 -> 糖尿病肾病 双样本MR
暴露: Cho et al. 2024 (GCST90319906, N=677,373 European, harmonised)
工具选择: P<5e-8 + 10Mb距离聚类(无本地LD面板, 每窗保留P最小者; Methods如实注明)
结局: FinnGen R11 DM_NEPHROPATHY; 方法同 44_iron_mr.py
"""
import pandas as pd, numpy as np, gzip, math, os
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因"
UA = os.path.join(BASE, "data", "mr", "GCST90319906_urate.h.tsv.gz")
FG = os.path.join(BASE, "data", "mr", "finngen_R11_DM_NEPHROPATHY.gz")
RES = os.path.join(BASE, "data", "results")

# ---- 读表头确定列名 ----
with gzip.open(UA, "rt") as f:
    hdr = f.readline().strip().split("\t")
print("columns:", hdr[:20])
cols = {c.lower(): i for i, c in enumerate(hdr)}
def pick(*names):
    for n in names:
        if n in cols: return cols[n]
    raise KeyError(names)
i_rs = pick("rsid", "variant_id", "snp")
i_b = pick("beta")
i_se = pick("standard_error", "se")
i_p = pick("p_value", "pval", "p")
i_ea = pick("effect_allele")
i_oa = pick("other_allele")
i_eaf = pick("effect_allele_frequency") if "effect_allele_frequency" in cols else None
i_chr = pick("chromosome", "chr", "hm_chrom") if any(k in cols for k in ["chromosome","chr","hm_chrom"]) else None
i_pos = pick("base_pair_location", "pos", "hm_pos") if any(k in cols for k in ["base_pair_location","pos","hm_pos"]) else None

# ---- 筛 P<5e-8 ----
hits = []
with gzip.open(UA, "rt") as f:
    f.readline()
    for line in f:
        c = line.rstrip("\n").split("\t")
        try:
            p = float(c[i_p])
        except ValueError:
            continue
        if p < 5e-8:
            hits.append((c[i_rs], c[i_ea].upper(), c[i_oa].upper(), float(c[i_b]), float(c[i_se]), p,
                         float(c[i_eaf]) if i_eaf is not None and c[i_eaf] not in ("", "NA") else np.nan,
                         c[i_chr] if i_chr is not None else "", int(c[i_pos]) if i_pos is not None and c[i_pos].isdigit() else 0))
iv = pd.DataFrame(hits, columns=["rsid", "ea", "nea", "beta_x", "se_x", "p_x", "eaf_x", "chr", "pos"])
print("P<5e-8 hits:", len(iv))

# ---- 10Mb 距离聚类: 每(染色体,10Mb窗口)取P最小 ----
iv = iv.sort_values("p_x")
kept = []
windows = set()
for _, r in iv.iterrows():
    key = (r["chr"], r["pos"] // 10_000_000)
    if key not in windows:
        windows.add(key)
        kept.append(r)
iv = pd.DataFrame(kept)
print("after 10Mb distance clumping:", len(iv))

# ---- 与 FinnGen 调和 ----
need = set(iv.rsid)
rows = []
with gzip.open(FG, "rt") as f:
    fh = f.readline().strip().split("\t")
    j_rs, j_ref, j_alt = fh.index("rsids"), fh.index("ref"), fh.index("alt")
    j_b, j_se, j_af, j_p = fh.index("beta"), fh.index("sebeta"), fh.index("af_alt"), fh.index("pval")
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[j_rs] in need:
            rows.append((c[j_rs], c[j_ref], c[j_alt], float(c[j_b]), float(c[j_se]), float(c[j_af]), float(c[j_p])))
oc = pd.DataFrame(rows, columns=["rsid", "ref", "alt", "beta_out", "se_out", "eaf_out", "p_out"])
m = iv.merge(oc, on="rsid", how="inner")
print("harmonised:", len(m))

PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
def align(r):
    ea, nea, ref, alt = r["ea"], r["nea"], r["ref"], r["alt"]
    if {ea, nea} != {ref, alt}:
        return 0
    if (ea, nea) in PAL:
        if abs(r["eaf_out"] - 0.5) < 0.08:
            return 0
        if not np.isnan(r["eaf_x"]):
            ea_is_alt_freq = abs(r["eaf_out"] - r["eaf_x"]) < 0.15
            return 1 if ea_is_alt_freq else -1
        return 0  # 无暴露频率, 回文剔除
    return 1 if ea == alt else -1

m["sign"] = m.apply(align, axis=1)
m = m[m["sign"] != 0].copy()
m["beta_y"] = m["beta_out"] * m["sign"]
m["eaf_y"] = np.where(m["sign"] == -1, 1 - m["eaf_out"], m["eaf_out"])
m["F"] = (m["beta_x"] / m["se_x"]) ** 2
m = m[m["F"] > 10]
print(f"kept: {len(m)}; min F = {m['F'].min():.1f}")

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
    return beta[0], math.sqrt(cov[0, 0]), p_int, beta[1], math.sqrt(cov[1, 1])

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
        boots.append(wm(rng.normal(bx, bxe), rng.normal(by, bye), bye))
    return theta, float(np.std(boots))

bx, by = m["beta_x"].values, m["beta_y"].values
bxe, bye = m["se_x"].values, m["se_out"].values
t, se, p, q, pq = ivw(by, bx, bye)
b0, se0, p_int, b1, se1 = mr_egger(by, bx, bye)
wm, wm_se = weighted_median(by, bx, bxe, bye)
p_wm = 2 * (1 - stats.norm.cdf(abs(wm / wm_se)))
eaf_x = np.where(np.isnan(m["eaf_x"].values), 0.5, m["eaf_x"].values)
r2x = 2 * eaf_x * (1 - eaf_x) * bx ** 2
r2y = 2 * m["eaf_y"].values * (1 - m["eaf_y"].values) * by ** 2
print(f"\n== Serum urate (n={len(m)}, minF={m['F'].min():.0f}) ==")
print(f"IVW: OR={math.exp(t):.3f} ({math.exp(t-1.96*se):.3f}-{math.exp(t+1.96*se):.3f}) p={p:.3g}; Q p={pq:.3g}")
print(f"Egger: OR={math.exp(b1):.3f} p={2*(1-stats.norm.cdf(abs(b1/se1))):.3g}; intercept={b0:+.4f} p={p_int:.3g}")
print(f"WM: OR={math.exp(wm):.3f} ({math.exp(wm-1.96*wm_se):.3f}-{math.exp(wm+1.96*wm_se):.3f}) p={p_wm:.3g}")
print(f"Steiger: R2x mean={r2x.mean():.5f} > R2y mean={r2y.mean():.6f}: {r2x.sum()>r2y.sum()}")

out = pd.DataFrame([dict(trait="Serum urate", n_snp=len(m), min_F=round(m["F"].min(), 1),
    IVW_beta=round(t, 4), IVW_se=round(se, 4), IVW_OR=round(math.exp(t), 3),
    IVW_lo=round(math.exp(t - 1.96 * se), 3), IVW_hi=round(math.exp(t + 1.96 * se), 3),
    IVW_p=f"{p:.3g}", Q=round(q, 1), Q_p=f"{pq:.3g}",
    Egger_OR=round(math.exp(b1), 3), Egger_p=f"{2*(1-stats.norm.cdf(abs(b1/se1))):.3g}",
    Egger_int=round(b0, 4), Egger_int_p=f"{p_int:.3g}",
    WM_OR=round(math.exp(wm), 3), WM_lo=round(math.exp(wm - 1.96 * wm_se), 3),
    WM_hi=round(math.exp(wm + 1.96 * wm_se), 3), WM_p=f"{p_wm:.3g}",
    Steiger_dir_ok=bool(r2x.sum() > r2y.sum()))])
out.to_csv(os.path.join(RES, "urate_mr_dm_nephropathy.csv"), index=False)
m.to_csv(os.path.join(RES, "urate_mr_harmonised.csv"), index=False)
print("\nsaved data/results/urate_mr_dm_nephropathy.csv")
