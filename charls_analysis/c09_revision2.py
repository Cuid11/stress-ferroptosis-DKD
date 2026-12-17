# -*- coding: utf-8 -*-
"""c09: revision-2 analyses (DOM resubmission)
1) Component-level analysis: mutually adjusted weighted logistic models of
   each of the 7 AL components vs 4-year eGFR decline >= 30%, with
   Benjamini-Hochberg FDR control -> component_analysis_s22.csv (Table S22)
2) Dose-response: restricted cubic spline of continuous AL (0-7) vs
   decline30, weighted logistic -> Supplementary_Fig_S13_CHARLS_dose_response.png
Model specification mirrors c05 exactly: Model 3 covariates +
freq_weights = w + community-clustered robust variance.
"""
import pandas as pd
import numpy as np
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from patsy import dmatrix, build_design_matrices

d = pd.read_csv('charls_analysis/cohort_egfr.csv', dtype={'ID': str})
thr = pd.read_csv('charls_analysis/al_thresholds.csv')
print(f'analytic sample: {len(d)}; decline30 events: {int(d["decline30"].sum())}')

# ---- rebuild the 7 binary component flags (same thresholds as c03) ----
comp_high = {'SBP': 'sbp', 'DBP': 'dbp', 'TC': 'newcho', 'TG': 'newtg',
             'BMI': 'bmi', 'CRP': 'newcrp'}
comp_low = {'HDL-C (low)': 'newhdl'}
for sex in [0, 1]:
    t = thr[thr['female'] == sex].iloc[0]
    m = d['female'] == sex
    for k, v in comp_high.items():
        d.loc[m, 'c_' + k] = (d.loc[m, v] > t[k.lower() + '_p75']).astype(float)
    for k, v in comp_low.items():
        d.loc[m, 'c_' + k] = (d.loc[m, v] < t['hdl_p25']).astype(float)

flags = ['c_' + k for k in list(comp_high) + list(comp_low)]
labels = ['SBP high', 'DBP high', 'Total cholesterol high', 'Triglycerides high',
          'BMI high', 'CRP high', 'HDL-C low']
COV_M3 = ['r1agey', 'female', 'raeducl', 'r1rural2', 'r1smoken', 'r1drinkl',
          'newhba1c', 'egfr_w1']

# ---- 1) component-level mutually adjusted logistic ----
cols = flags + COV_M3 + ['decline30', 'w', 'communityID']
dd = d[cols].dropna().copy()
print(f'component-level sample: {len(dd)}; events: {int(dd["decline30"].sum())}')
X = sm.add_constant(dd[flags + COV_M3])
m = sm.GLM(dd['decline30'], X, family=sm.families.Binomial(),
           freq_weights=dd['w']).fit(
               cov_type='cluster', cov_kwds={'groups': dd['communityID']})

rows = []
for f, lab in zip(flags, labels):
    b = m.params[f]
    ci = m.conf_int().loc[f]
    rows.append({'component': lab,
                 'prevalence_pct': round(dd[f].mean() * 100, 1),
                 'n': len(dd), 'events': int(dd['decline30'].sum()),
                 'OR': round(np.exp(b), 2),
                 'lo': round(np.exp(ci[0]), 2),
                 'hi': round(np.exp(ci[1]), 2),
                 'p': round(m.pvalues[f], 4)})
res = pd.DataFrame(rows)

# BH-FDR
p = res['p'].values
order = np.argsort(p)
q = np.empty_like(p, dtype=float)
prev = 1.0
for rank, idx in enumerate(order[::-1]):
    r = len(p) - rank
    prev = min(prev, p[idx] * len(p) / r)
    q[idx] = prev
res['q_BH'] = np.round(q, 4)
res.to_csv('charls_analysis/component_analysis_s22.csv', index=False,
           encoding='utf-8-sig')
print(res.to_string(index=False))

# ---- 2) RCS dose-response for continuous AL ----
dd2 = d[['al7'] + COV_M3 + ['decline30', 'w', 'communityID']].dropna().copy()
trans = "cr(al7, df=3, constraints='center')"
Xs = dmatrix(trans, dd2, return_type='dataframe')
Xr = sm.add_constant(pd.concat([Xs.reset_index(drop=True),
                                dd2[COV_M3].reset_index(drop=True)], axis=1))
mr = sm.GLM(dd2['decline30'].values, Xr, family=sm.families.Binomial(),
            freq_weights=dd2['w'].values).fit(
                cov_type='cluster',
                cov_kwds={'groups': dd2['communityID'].values})

grid = np.linspace(0, 7, 71)
Xg_base = build_design_matrices([Xs.design_info], {'al7': grid})[0]
Xg_base = pd.DataFrame(np.asarray(Xg_base), columns=Xs.columns)
# covariates fixed at means
cov_fix = {}
for c in COV_M3:
    cov_fix[c] = dd2[c].mean()
Xg = sm.add_constant(pd.concat(
    [Xg_base.reset_index(drop=True),
     pd.DataFrame([cov_fix] * len(grid))], axis=1), has_constant='add')
Xg = Xg[Xr.columns]
pred = mr.get_prediction(Xg)
pm = pred.predicted_mean
ci = pred.conf_int()

fig, ax = plt.subplots(figsize=(7.0, 4.2))
fig.subplots_adjust(left=0.11, right=0.97, top=0.90, bottom=0.22)
ax.fill_between(grid, ci[:, 0] * 100, ci[:, 1] * 100,
                color='#b2182b', alpha=0.15, lw=0)
ax.plot(grid, pm * 100, color='#b2182b', lw=2)
ax.set_xlabel('Allostatic load score (0-7)', fontsize=10)
ax.set_ylabel('Predicted probability of eGFR\ndecline >=30% at 4 years (%)',
              fontsize=10)
ax.set_title('Dose-response between allostatic load and 4-year kidney\n'
             'function decline in CHARLS (restricted cubic spline, Model 3)',
             fontsize=10.5)
ax.set_xlim(0, 7)
ax.set_ylim(bottom=0)
# distribution bars at the bottom
cnt = dd2['al7'].value_counts().sort_index()
ymax = ax.get_ylim()[1]
for v, c in cnt.items():
    ax.plot([v, v], [0, c / cnt.max() * ymax * 0.12], color='grey', lw=3,
            solid_capstyle='butt')
ax.text(0.03, 0.95, 'Grey bars: distribution of AL scores',
        transform=ax.transAxes, ha='left', va='top', fontsize=8,
        color='grey')
for s in ['top', 'right']:
    ax.spines[s].set_visible(False)
fig.savefig('charls_analysis/Supplementary_Fig_S13_CHARLS_dose_response.png',
            dpi=300)
plt.close(fig)
print('saved component_analysis_s22.csv + Supplementary_Fig_S13...')
