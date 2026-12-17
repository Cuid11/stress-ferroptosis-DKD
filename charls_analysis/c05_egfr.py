# -*- coding: utf-8 -*-
"""c05: CHARLS longitudinal kidney endpoints W1(2011)->W3(2015) eGFR
Primary binary endpoints (baseline-eGFR-adjusted):
  1) eGFR decline >=30%
  2) eGFR decline >=40%
  3) incident eGFR<60 (baseline >=60)
Secondary: continuous annualised slope, weighted linear regression
Optional: AL -> uric acid -> eGFR slope exploratory mediation
Output: egfr_results.csv
"""
import pandas as pd
import numpy as np
import statsmodels.api as sm

d = pd.read_csv('charls_analysis/cohort_al.csv', dtype={'ID': str})
d['ID'] = d['ID'].str.zfill(12)

w3 = pd.read_stata('CHARLS_raw/extracted/W3_2088_Blood/Blood.dta',
                   columns=['ID', 'bl_crea', 'bl_ua', 'bl_fasting'])
print('W3 blood:', len(w3))

d = d.merge(w3, on='ID', how='left')
print('with W3 creatinine:', d['bl_crea'].notna().sum())

def egfr(scr, age, female):
    scr = pd.to_numeric(scr, errors='coerce')
    k = np.where(female == 1, 0.7, 0.9)
    a = np.where(female == 1, -0.241, -0.302)
    e = 142 * (np.minimum(scr / k, 1) ** a) * (np.maximum(scr / k, 1) ** -1.2) \
        * (0.9938 ** age) * np.where(female == 1, 1.012, 1.0)
    return pd.Series(e, index=scr.index)

d['age_w3'] = d['r1agey'] + 4
d['egfr_w3'] = egfr(d['bl_crea'], d['age_w3'], d['female'])

an = d.dropna(subset=['egfr_w1', 'egfr_w3']).copy()
an = an[an['event'] == 0]
an['pct_decline'] = (an['egfr_w1'] - an['egfr_w3']) / an['egfr_w1'] * 100
an['slope'] = (an['egfr_w3'] - an['egfr_w1']) / 4.0
an['decline30'] = (an['pct_decline'] >= 30).astype(int)
an['decline40'] = (an['pct_decline'] >= 40).astype(int)
an['new_ckd'] = ((an['egfr_w1'] >= 60) & (an['egfr_w3'] < 60)).astype(int)
an['w'] = an['bloodweight'] / an['bloodweight'].mean()
print(f'kidney-endpoint sample: {len(an)}; decline>=30%: {an["decline30"].sum()} '
      f'({an["decline30"].mean()*100:.1f}%); >=40%: {an["decline40"].sum()}; '
      f'incident CKD: {an["new_ckd"].sum()}')
print('baseline vs 4y eGFR:', round(an['egfr_w1'].mean(), 1), '->',
      round(an['egfr_w3'].mean(), 1))

COV_M1 = ['r1agey', 'female']
COV_M2 = COV_M1 + ['raeducl', 'r1rural2', 'r1smoken', 'r1drinkl']
COV_M3 = COV_M2 + ['newhba1c', 'egfr_w1']

results = []

def run_logit(df, al_var, covs, outcome, label, weighted=True):
    cols = [al_var] + covs + [outcome, 'w', 'communityID']
    dd = df[cols].dropna()
    if dd[outcome].sum() < 10:
        print(f'  !! {label}: insufficient events ({dd[outcome].sum()})')
        return
    X = sm.add_constant(dd[[al_var] + covs])
    try:
        if weighted:
            m = sm.GLM(dd[outcome], X, family=sm.families.Binomial(),
                       freq_weights=dd['w']).fit(
                           cov_type='cluster',
                           cov_kwds={'groups': dd['communityID']})
        else:
            m = sm.GLM(dd[outcome], X, family=sm.families.Binomial()).fit(
                           cov_type='cluster',
                           cov_kwds={'groups': dd['communityID']})
        b = m.params[al_var]
        ci = m.conf_int().loc[al_var]
        results.append({'analysis': label, 'outcome': outcome,
                        'al_var': al_var, 'n': len(dd),
                        'events': int(dd[outcome].sum()),
                        'weighted': weighted,
                        'OR/HR': np.exp(b), 'lo': np.exp(ci[0]),
                        'hi': np.exp(ci[1]), 'p': m.pvalues[al_var]})
    except Exception as e:
        print(f'  !! {label} failed: {e}')

def run_ols(df, al_var, covs, outcome, label, weighted=True):
    cols = [al_var] + covs + [outcome, 'w', 'communityID']
    dd = df[cols].dropna()
    X = sm.add_constant(dd[[al_var] + covs])
    try:
        if weighted:
            m = sm.WLS(dd[outcome], X, weights=dd['w']).fit(
                cov_type='cluster', cov_kwds={'groups': dd['communityID']})
        else:
            m = sm.OLS(dd[outcome], X).fit(
                cov_type='cluster', cov_kwds={'groups': dd['communityID']})
        ci = m.conf_int().loc[al_var]
        results.append({'analysis': label, 'outcome': outcome,
                        'al_var': al_var, 'n': len(dd), 'events': np.nan,
                        'weighted': weighted,
                        'OR/HR': m.params[al_var], 'lo': ci[0],
                        'hi': ci[1], 'p': m.pvalues[al_var]})
    except Exception as e:
        print(f'  !! {label} failed: {e}')

for out, lab in [('decline30', 'decline30'), ('decline40', 'decline40'),
                 ('new_ckd', 'newCKD')]:
    sub = an if out != 'new_ckd' else an[an['egfr_w1'] >= 60]
    for mv, covs in [('M1', COV_M1), ('M2', COV_M2), ('M3', COV_M3)]:
        run_logit(sub, 'al7_ge3', covs, out, f'{lab}_{mv}_ALge3')
        run_logit(sub, 'al7', covs, out, f'{lab}_{mv}_ALcont')

for mv, covs in [('M1', COV_M1), ('M2', COV_M2), ('M3', COV_M3)]:
    run_ols(an, 'al7_ge3', covs, 'slope', f'slope_{mv}_ALge3')
    run_ols(an, 'al7', covs, 'slope', f'slope_{mv}_ALcont')

run_logit(an, 'al7_ge3', COV_M3, 'decline30', 'decline30_unweighted_M3_ALge3', weighted=False)
run_logit(an, 'al6', COV_M3, 'decline30', 'decline30_AL6_M3_cont')
run_logit(an.dropna(subset=['al7_ua']), 'al7_ua', COV_M3, 'decline30', 'decline30_ALua_M3_cont')
run_logit(an.dropna(subset=['al8_waist']), 'al8_waist', COV_M3, 'decline30', 'decline30_ALwaist_M3_cont')
an['al7_ge4'] = (an['al7'] >= 4).astype(int)
run_logit(an, 'al7_ge4', COV_M3, 'decline30', 'decline30_M3_ALge4')

res = pd.DataFrame(results)
res[['OR/HR', 'lo', 'hi']] = res[['OR/HR', 'lo', 'hi']].round(3)
res['p'] = res['p'].round(4)
res.to_csv('charls_analysis/egfr_results.csv', index=False, encoding='utf-8-sig')
an.to_csv('charls_analysis/cohort_egfr.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 200)
print(res.to_string(index=False))

try:
    med = an.dropna(subset=['newua', 'slope'] + COV_M3).copy()
    X1 = sm.add_constant(med[['al7'] + COV_M3])
    m_a = sm.WLS(med['newua'], X1, weights=med['w']).fit(
        cov_type='cluster', cov_kwds={'groups': med['communityID']})
    X2 = sm.add_constant(med[['al7', 'newua'] + COV_M3])
    m_b = sm.WLS(med['slope'], X2, weights=med['w']).fit(
        cov_type='cluster', cov_kwds={'groups': med['communityID']})
    print(f'mediation: AL->UA beta={m_a.params["al7"]:.3f} (p={m_a.pvalues["al7"]:.4f}); '
          f'UA->slope beta={m_b.params["newua"]:.3f} (p={m_b.pvalues["newua"]:.4f}); '
          f'AL direct beta={m_b.params["al7"]:.3f} (p={m_b.pvalues["al7"]:.4f})')
except Exception as e:
    print('mediation failed:', e)
