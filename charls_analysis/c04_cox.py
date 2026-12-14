# -*- coding: utf-8 -*-
"""c04: CHARLS AL -> all-cause mortality Cox models
Primary: weighted (bloodweight) + communityID cluster-robust SE, time_mid
Models: M1=age+sex; M2=+education+residence+smoking+alcohol; M3=+HbA1c+baseline eGFR
Sensitivity: unweighted / MetS-adjusted / death-time bounds / precise-date subset /
             2-year landmark / lost-as-event / exclude baseline eGFR<60 /
             three alternative AL scorings / high-dose AL>=4 / sex-stratified
Output: cox_results.csv
"""
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter

d = pd.read_csv('charls_analysis/cohort_al.csv')

# MetS (modified ATP III: glucose criterion universally met -> >=2 of remaining 4)
d['mets_waist'] = np.where(d['female'] == 1, d['waist'] >= 80, d['waist'] >= 90)
d['mets_tg'] = d['newtg'] >= 150
d['mets_hdl'] = np.where(d['female'] == 1, d['newhdl'] < 50, d['newhdl'] < 40)
d['mets_bp'] = (d['sbp'] >= 130) | (d['dbp'] >= 85)
d['mets_n'] = d[['mets_waist', 'mets_tg', 'mets_hdl', 'mets_bp']].sum(axis=1)
d['mets'] = (d['mets_n'] >= 2).astype(int)
print('MetS prevalence:', round(d['mets'].mean() * 100, 1), '%')

d['w'] = d['bloodweight'] / d['bloodweight'].mean()

COV_M1 = ['r1agey', 'female']
COV_M2 = COV_M1 + ['raeducl', 'r1rural2', 'r1smoken', 'r1drinkl']
COV_M3 = COV_M2 + ['newhba1c', 'egfr_w1']

results = []

def run_cox(df, al_var, covs, time_col, label, weighted=True, cluster=True,
            event_col='event'):
    cols = [al_var] + covs + [time_col, event_col, 'w', 'communityID']
    dd = df[cols].dropna().copy()
    if len(dd) < 100 or dd[event_col].sum() < 10:
        print(f'  !! {label}: insufficient (n={len(dd)}, ev={dd[event_col].sum()})')
        return
    kw = {}
    if weighted:
        kw['weights_col'] = 'w'
    if cluster:
        kw['cluster_col'] = 'communityID'
        kw['robust'] = True
    cph = CoxPHFitter(penalizer=0.0001)
    try:
        cph.fit(dd, duration_col=time_col, event_col=event_col, **kw)
        s = cph.summary.loc[al_var]
        results.append({
            'analysis': label, 'al_var': al_var, 'n': len(dd),
            'events': int(dd[event_col].sum()),
            'weighted': weighted, 'cluster': cluster,
            'HR': np.exp(s['coef']), 'lo': np.exp(s['coef lower 95%']),
            'hi': np.exp(s['coef upper 95%']), 'p': s['p'],
        })
    except Exception as e:
        print(f'  !! {label} failed: {e}')

MODELS = {'M1': COV_M1, 'M2': COV_M2, 'M3': COV_M3}

for mv, covs in MODELS.items():
    run_cox(d, 'al7_ge3', covs, 'time_mid', f'primary_{mv}_ALge3')
    run_cox(d, 'al7', covs, 'time_mid', f'primary_{mv}_ALcont')

for mv, covs in MODELS.items():
    run_cox(d, 'al7_ge3', covs, 'time_mid', f'unweighted_{mv}_ALge3', weighted=False)
    run_cox(d, 'al7', covs, 'time_mid', f'unweighted_{mv}_ALcont', weighted=False)

run_cox(d, 'al7_ge3', COV_M3 + ['mets'], 'time_mid', 'MetS_M3_ALge3')
run_cox(d, 'al7', COV_M3 + ['mets'], 'time_mid', 'MetS_M3_ALcont')

run_cox(d, 'al7_ge3', COV_M3, 'time_lo', 'time_lower_M3_ALge3')
run_cox(d, 'al7_ge3', COV_M3, 'time_hi', 'time_upper_M3_ALge3')

dp = d[(d['event'] == 0) | (d['t_death_precise'].notna())].copy()
dp['time_p'] = np.where(dp['event'] == 1, dp['t_death_precise'], dp['t_censor'])
dp['time_p'] = dp['time_p'].clip(lower=0.01)
run_cox(dp, 'al7_ge3', COV_M3, 'time_p', 'precise_only_M3_ALge3')

dl = d[d['time_mid'] >= 2].copy()
dl['time_lm'] = dl['time_mid'] - 2
run_cox(dl, 'al7_ge3', COV_M3, 'time_lm', 'landmark2y_M3_ALge3')
run_cox(dl, 'al7', COV_M3, 'time_lm', 'landmark2y_M3_ALcont')

dx = d.copy()
dx['event_x'] = ((dx['event'] == 1) | (dx['lost'] == 1)).astype(int)
run_cox(dx, 'al7_ge3', COV_M3, 'time_mid', 'lost_as_event_M3_ALge3', event_col='event_x')

d['al7_ge4'] = (d['al7'] >= 4).astype(int)
run_cox(d, 'al7_ge4', COV_M3, 'time_mid', 'highdose_M3_ALge4')
run_cox(d, 'al7_ge4', COV_M1, 'time_mid', 'highdose_M1_ALge4')

for sex, lab in [(0, 'men'), (1, 'women')]:
    ds = d[d['female'] == sex]
    run_cox(ds, 'al7_ge3', [c for c in COV_M3 if c != 'female'], 'time_mid',
            f'sex_{lab}_M3_ALge3')
    run_cox(ds, 'al7', [c for c in COV_M3 if c != 'female'], 'time_mid',
            f'sex_{lab}_M3_ALcont')

dk = d[d['egfr_w1'] >= 60]
run_cox(dk, 'al7_ge3', COV_M3, 'time_mid', 'excl_egfr60_M3_ALge3')
run_cox(dk, 'al7', COV_M3, 'time_mid', 'excl_egfr60_M3_ALcont')

run_cox(d, 'al6_ge3', COV_M3, 'time_mid', 'AL6_M3_ALge3')
run_cox(d, 'al6', COV_M3, 'time_mid', 'AL6_M3_ALcont')
run_cox(d.dropna(subset=['al7_ua']), 'al7_ua_ge3', COV_M3, 'time_mid', 'ALua_M3_ALge3')
run_cox(d.dropna(subset=['al7_ua']), 'al7_ua', COV_M3, 'time_mid', 'ALua_M3_ALcont')
run_cox(d.dropna(subset=['al8_waist']), 'al8_waist_ge3', COV_M3, 'time_mid', 'ALwaist_M3_ALge3')
run_cox(d.dropna(subset=['al8_waist']), 'al8_waist', COV_M3, 'time_mid', 'ALwaist_M3_ALcont')

res = pd.DataFrame(results)
res['HR'] = res['HR'].round(3)
res['lo'] = res['lo'].round(3)
res['hi'] = res['hi'].round(3)
res['p'] = res['p'].round(4)
res.to_csv('charls_analysis/cox_results.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 200)
print(res.to_string(index=False))
