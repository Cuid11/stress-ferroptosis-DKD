# -*- coding: utf-8 -*-
"""c03: CHARLS AL score construction (primary 7-component + 3 sensitivity versions)
Primary (mirrors the NHANES 7-component framework, HDL in the albumin slot):
  high: SBP, DBP, TC, TG, BMI, CRP  (>sex-specific 75th percentile)
  low:  HDL                        (<sex-specific 25th percentile)
Sensitivity:
  v6    : 6 components (no HDL slot)
  vua   : uric acid substitutes for the HDL slot
  vwaist: primary + high waist (8 components)
Thresholds computed within the AL-complete sample, by sex.
Outputs: cohort_al.csv, al_summary.csv, al_thresholds.csv
"""
import pandas as pd
import numpy as np

base = pd.read_csv('charls_analysis/baseline_dm_candidates.csv')
mort = pd.read_csv('charls_analysis/cohort_with_mortality.csv')

comp_high = {'sbp': 'sbp', 'dbp': 'dbp', 'tc': 'newcho', 'tg': 'newtg',
             'bmi': 'bmi', 'crp': 'newcrp'}
comp_low = {'hdl': 'newhdl'}

need = list(comp_high.values()) + list(comp_low.values())
d = base.dropna(subset=need + ['female']).copy()
print(f'AL primary complete: {len(d)} / {len(base)}')

thr_rows = []
for sex in [0, 1]:
    sub = d[d['female'] == sex]
    row = {'female': sex, 'n': len(sub)}
    for k, v in comp_high.items():
        row[k + '_p75'] = sub[v].quantile(0.75)
    for k, v in comp_low.items():
        row[k + '_p25'] = sub[v].quantile(0.25)
    row['ua_p75'] = base.loc[base['female'] == sex, 'newua'].quantile(0.75)
    row['waist_p75'] = sub['waist'].quantile(0.75)
    thr_rows.append(row)
thr = pd.DataFrame(thr_rows)
print(thr.to_string(index=False))

def score(df, high_map, low_map, thr_df, extra_high=None):
    s = pd.DataFrame(index=df.index)
    for sex in [0, 1]:
        t = thr_df[thr_df['female'] == sex].iloc[0]
        m = df['female'] == sex
        for k, v in high_map.items():
            s.loc[m, k] = (df.loc[m, v] > t[k + '_p75']).astype(float)
        for k, v in low_map.items():
            s.loc[m, k] = (df.loc[m, v] < t[k + '_p25']).astype(float)
        if extra_high:
            for k, v, q in extra_high:
                s.loc[m, k] = (df.loc[m, v] > t[k + '_' + q]).astype(float)
    return s

sc_main = score(d, comp_high, comp_low, thr)
d['al7'] = sc_main.sum(axis=1)
d['al7_ge3'] = (d['al7'] >= 3).astype(int)

sc6 = score(d, comp_high, {}, thr)
d['al6'] = sc6.sum(axis=1)
d['al6_ge3'] = (d['al6'] >= 3).astype(int)

dua = d.dropna(subset=['newua']).copy()
scua = score(dua, comp_high, {}, thr, extra_high=[('ua', 'newua', 'p75')])
dua['al7_ua'] = scua.sum(axis=1)
dua['al7_ua_ge3'] = (dua['al7_ua'] >= 3).astype(int)

dwa = d.dropna(subset=['waist']).copy()
scw = score(dwa, comp_high, comp_low, thr, extra_high=[('waist', 'waist', 'p75')])
dwa['al8_waist'] = scw.sum(axis=1)
dwa['al8_waist_ge3'] = (dwa['al8_waist'] >= 3).astype(int)

print(f'UA version complete: {len(dua)}; waist version complete: {len(dwa)}')

d = d.merge(dua[['ID', 'al7_ua', 'al7_ua_ge3']], on='ID', how='left')
d = d.merge(dwa[['ID', 'al8_waist', 'al8_waist_ge3']], on='ID', how='left')

mort_cols = [c for c in mort.columns if c not in d.columns or c == 'ID']
d = d.merge(mort[mort_cols], on='ID', how='left')

rows = []
for col, lab in [('al7', 'primary_7'), ('al6', 'six_component'),
                 ('al7_ua', 'ua_substituted'), ('al8_waist', 'waist_extended')]:
    x = d[col].dropna()
    rows.append({'version': lab, 'n': len(x), 'mean': x.mean(), 'sd': x.std(),
                 'ge3_pct': (x >= 3).mean() * 100,
                 'dist': '|'.join(f'{int(k)}:{int(v)}' for k, v in
                                  x.value_counts().sort_index().items())})
for k in list(comp_high) + list(comp_low):
    for sex in [0, 1]:
        t = thr[thr['female'] == sex].iloc[0]
        sub = d[d['female'] == sex]
        if k in comp_high:
            prev = (sub[comp_high[k]] > t[k + '_p75']).mean() * 100
        else:
            prev = (sub[comp_low[k]] < t[k + '_p25']).mean() * 100
        rows.append({'version': f'component_{k}_{"female" if sex else "male"}',
                     'n': len(sub), 'mean': np.nan, 'sd': np.nan,
                     'ge3_pct': prev, 'dist': ''})
summ = pd.DataFrame(rows)
print(summ[['version', 'n', 'mean', 'ge3_pct']].to_string(index=False))

d.to_csv('charls_analysis/cohort_al.csv', index=False, encoding='utf-8-sig')
summ.to_csv('charls_analysis/al_summary.csv', index=False, encoding='utf-8-sig')
thr.to_csv('charls_analysis/al_thresholds.csv', index=False, encoding='utf-8-sig')
print('saved cohort_al.csv / al_summary.csv / al_thresholds.csv')
