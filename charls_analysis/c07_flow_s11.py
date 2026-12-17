# -*- coding: utf-8 -*-
"""c07: Supplementary Figure S11 — CHARLS 分析流程图 + S18 基线表数据"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

# ---------- 流程图 ----------
# 显式几何：FancyBboxPatch 画框，箭头严格从边框到边框，不穿框
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(7.2, 6.4))
ax.axis('off')
plt.rcParams['font.family'] = ['DejaVu Sans']

# (cx, cy, w, h, text, fontsize, fc, ec)
boxes = [
    (0.40, 0.940, 0.56, 0.095, "CHARLS wave 1 (2011) respondents\nn = 17,708", 10, '#eef3fa', '#2166ac'),
    (0.40, 0.795, 0.34, 0.095, "Aged \u2265 45 years\nn = 16,931", 10, '#eef3fa', '#2166ac'),
    (0.40, 0.650, 0.62, 0.095, "Diabetes mellitus (4 ascertainment paths)\nn = 2,318", 10, '#eef3fa', '#2166ac'),
    (0.40, 0.505, 0.36, 0.095, "Wave-1 blood sample\nn = 1,973", 10, '#eef3fa', '#2166ac'),
    (0.40, 0.330, 0.46, 0.125, "Complete AL biomarkers\nn = 1,620\n(analysis cohort)", 10, '#eef3fa', '#2166ac'),
    (0.92, 0.330, 0.34, 0.125, "Mortality follow-up\n2011\u20132023\n321 deaths", 9, '#fdeeee', '#b2182b'),
    (0.92, 0.125, 0.40, 0.125, "Repeat creatinine 2015\nn = 920\n(kidney-endpoint subset)", 9, '#fdeeee', '#b2182b'),
]
for cx, cy, w, h, t, fs, fc, ec in boxes:
    ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h,
                                boxstyle='round,pad=0.008', fc=fc, ec=ec, lw=1.4))
    ax.text(cx, cy, t, ha='center', va='center', fontsize=fs)

# 主链竖箭头：上框底边 -> 下框顶边
for i in range(4):
    x1, y1 = boxes[i][0], boxes[i][1] - boxes[i][3] / 2 - 0.004
    x2, y2 = boxes[i + 1][0], boxes[i + 1][1] + boxes[i + 1][3] / 2 + 0.004
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                 mutation_scale=16, color='black', lw=1.3))
# AL 框右边 -> 死亡框左边
ax.add_patch(FancyArrowPatch((0.40 + 0.23 + 0.004, 0.330), (0.92 - 0.17 - 0.004, 0.330),
                             arrowstyle='-|>', mutation_scale=16, color='black', lw=1.3))
# AL 框底边 -> 竖线 -> 肾终点框左边（直角 elbow）
ax.plot([0.40, 0.40], [0.330 - 0.0625 - 0.004, 0.125], color='black', lw=1.3)
ax.add_patch(FancyArrowPatch((0.40, 0.125), (0.92 - 0.20 - 0.004, 0.125),
                             arrowstyle='-|>', mutation_scale=16, color='black', lw=1.3))
ax.set_xlim(0, 1.15)
ax.set_ylim(0.05, 1.02)
for _p in ['clean_submission_drcp/figures/Supplementary_Fig_S11_CHARLS_flow.png',
           'clean_submission_dom/supplementary_figures/Supplementary_Fig_S11_CHARLS_flow.png']:
    fig.savefig(_p, dpi=300, facecolor='white', bbox_inches='tight')
plt.close(fig)
for _p in ['clean_submission_drcp/figures/Supplementary_Fig_S11_CHARLS_flow.png',
           'clean_submission_dom/supplementary_figures/Supplementary_Fig_S11_CHARLS_flow.png']:
    im = Image.open(_p)
    if im.mode == 'RGBA':
        bg = Image.new('RGB', im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[3])
        bg.save(_p, dpi=(300, 300))
print('S11 saved (both packages)')

# ---------- S18 基线表 ----------
d = pd.read_csv('charls_analysis/cohort_al.csv')

def wmean(x, w):
    m = x.notna() & w.notna()
    return np.average(x[m], weights=w[m]) if m.sum() else np.nan

def wsd(x, w):
    m = x.notna() & w.notna()
    if m.sum() < 2:
        return np.nan
    mu = np.average(x[m], weights=w[m])
    return np.sqrt(np.average((x[m] - mu) ** 2, weights=w[m]))

rows = []
specs = [
    ('Age, years', 'r1agey', 'cont'),
    ('Female, %', 'female', 'pct'),
    ('Education (1\u20133 scale)', 'raeducl', 'cont'),
    ('Rural residence, %', 'r1rural2', 'pct'),
    ('Current smoker, %', 'r1smoken', 'pct'),
    ('Drinks alcohol, %', 'r1drinkl', 'pct'),
    ('HbA1c, %', 'newhba1c', 'cont'),
    ('Baseline eGFR, mL/min/1.73 m\u00b2', 'egfr_w1', 'cont'),
    ('BMI, kg/m\u00b2', 'bmi', 'cont'),
    ('Waist circumference, cm', 'waist', 'cont'),
    ('Systolic BP, mmHg', 'sbp', 'cont'),
    ('Diastolic BP, mmHg', 'dbp', 'cont'),
    ('Total cholesterol, mg/dL', 'newcho', 'cont'),
    ('Triglycerides, mg/dL', 'newtg', 'cont'),
    ('HDL cholesterol, mg/dL', 'newhdl', 'cont'),
    ('C-reactive protein, mg/L', 'newcrp', 'cont'),
    ('Uric acid, mg/dL', 'newua', 'cont'),
    ('AL score (0\u20137)', 'al7', 'cont'),
    ('Metabolic syndrome, %', 'mets', 'pct'),
]
# mets 列在 cohort_al 里没有, 重算
d['mets_waist'] = np.where(d['female'] == 1, d['waist'] >= 80, d['waist'] >= 90)
d['mets_tg'] = d['newtg'] >= 150
d['mets_hdl'] = np.where(d['female'] == 1, d['newhdl'] < 50, d['newhdl'] < 40)
d['mets_bp'] = (d['sbp'] >= 130) | (d['dbp'] >= 85)
d['mets'] = (d[['mets_waist', 'mets_tg', 'mets_hdl', 'mets_bp']].sum(axis=1) >= 2).astype(int)

out = []
for lab, col, kind in specs:
    rec = {'Characteristic': lab}
    for g, glab in [(0, 'AL < 3'), (1, 'AL \u2265 3')]:
        s = d[d['al7_ge3'] == g]
        if kind == 'cont':
            rec[glab] = f"{wmean(s[col], s['bloodweight']):.1f} ({wsd(s[col], s['bloodweight']):.1f})"
        else:
            rec[glab] = f"{wmean(s[col], s['bloodweight']) * 100:.1f}"
    out.append(rec)
for lab, col in [('Died during follow-up, %', 'event'), ('Lost to follow-up, %', 'lost')]:
    rec = {'Characteristic': lab}
    for g, glab in [(0, 'AL < 3'), (1, 'AL \u2265 3')]:
        s = d[d['al7_ge3'] == g]
        rec[glab] = f"{wmean(s[col], s['bloodweight']) * 100:.1f}"
    out.append(rec)
n0, n1 = (d['al7_ge3'] == 0).sum(), (d['al7_ge3'] == 1).sum()
tab = pd.DataFrame(out)
tab.to_csv('charls_analysis/table_s18_baseline.csv', index=False, encoding='utf-8-sig')
print(f'S18 saved; n AL<3={n0}, AL>=3={n1}')
print(tab.to_string(index=False))
