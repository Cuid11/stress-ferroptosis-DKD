# -*- coding: utf-8 -*-
"""c07: Supplementary Figure S11 - CHARLS flow diagram + Table S18 baseline data"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

fig, ax = plt.subplots(figsize=(7.2, 6.4))
ax.axis('off')

boxes = [
    (0.42, 0.95, "CHARLS wave 1 (2011) respondents\nn = 17,708"),
    (0.42, 0.79, "Aged \u2265 45 years\nn = 16,931"),
    (0.42, 0.63, "Diabetes mellitus (4 ascertainment paths)\nn = 2,318"),
    (0.42, 0.47, "Wave-1 blood sample\nn = 1,973"),
    (0.42, 0.31, "Complete AL biomarkers\nn = 1,620\n(analysis cohort)"),
]
side = [
    (0.88, 0.31, "Mortality follow-up\n2011\u20132023\n321 deaths"),
    (0.88, 0.13, "Repeat creatinine 2015\nn = 920\n(kidney-endpoint subset)"),
]
for x, y, t in boxes:
    ax.text(x, y, t, ha='center', va='center', fontsize=10,
            bbox=dict(boxstyle='round,pad=0.45', fc='#eef3fa', ec='#2166ac'))
for x, y, t in side:
    ax.text(x, y, t, ha='center', va='center', fontsize=9,
            bbox=dict(boxstyle='round,pad=0.4', fc='#fdeeee', ec='#b2182b'))
for i in range(len(boxes) - 1):
    ax.annotate('', xy=(boxes[i + 1][0], boxes[i + 1][1] + 0.055),
                xytext=(boxes[i][0], boxes[i][1] - 0.055),
                arrowprops=dict(arrowstyle='-|>', color='black'))
ax.annotate('', xy=(0.76, 0.31), xytext=(0.56, 0.31),
            arrowprops=dict(arrowstyle='-|>', color='black'))
ax.annotate('', xy=(0.76, 0.13), xytext=(0.42, 0.13),
            arrowprops=dict(arrowstyle='-|>', color='black',
                            connectionstyle='angle,angleA=0,angleB=90'))
ax.plot([0.42, 0.42], [0.255, 0.13], color='black', lw=1.0)
ax.set_xlim(0, 1.15)
ax.set_ylim(0.05, 1.02)
fig.savefig('clean_submission_drcp/figures/Supplementary_Fig_S11_CHARLS_flow.png',
            dpi=300, facecolor='white', bbox_inches='tight')
im = Image.open('clean_submission_drcp/figures/Supplementary_Fig_S11_CHARLS_flow.png')
if im.mode == 'RGBA':
    bg = Image.new('RGB', im.size, (255, 255, 255))
    bg.paste(im, mask=im.split()[3])
    bg.save('clean_submission_drcp/figures/Supplementary_Fig_S11_CHARLS_flow.png',
            dpi=(300, 300))
print('S11 saved', im.size)

# ---------- Table S18 baseline ----------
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
