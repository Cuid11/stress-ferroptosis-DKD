# -*- coding: utf-8 -*-
"""c08: revision add-on analyses for the DOM resubmission (2026-12-17)
1) AL x sex interaction test (survey-weighted Cox, M3, community clustering)
2) Kidney endpoints with metabolic-syndrome adjustment (weighted logistic / WLS)
3) AL -> uric acid -> eGFR-slope mediation exploration written to disk
4) Attrition composition of the longitudinal kidney subsample
Outputs: revision_analyses.csv, attrition_composition.csv
"""
import pandas as pd
import numpy as np
import statsmodels.api as sm
from lifelines import CoxPHFitter

d = pd.read_csv('charls_analysis/cohort_al.csv')

# MetS (modified ATP III, as in c04)
d['mets_waist'] = np.where(d['female'] == 1, d['waist'] >= 80, d['waist'] >= 90)
d['mets_tg'] = d['newtg'] >= 150
d['mets_hdl'] = np.where(d['female'] == 1, d['newhdl'] < 50, d['newhdl'] < 40)
d['mets_bp'] = (d['sbp'] >= 130) | (d['dbp'] >= 85)
d['mets'] = (d[['mets_waist', 'mets_tg', 'mets_hdl', 'mets_bp']].sum(axis=1) >= 2).astype(int)
d['w'] = d['bloodweight'] / d['bloodweight'].mean()

COV_M3 = ['r1agey', 'female', 'raeducl', 'r1rural2', 'r1smoken', 'r1drinkl',
          'newhba1c', 'egfr_w1']

rows = []

# ---- 1) AL x sex interaction (Cox, M3, weighted + clustered) ----
for al_var, lab in [('al7_ge3', 'AL>=3'), ('al7', 'AL per point')]:
    dd = d[[al_var] + COV_M3 + ['time_mid', 'event', 'w', 'communityID']].dropna().copy()
    dd['alXsex'] = dd[al_var] * dd['female']
    cph = CoxPHFitter(penalizer=0.0001)
    cph.fit(dd[['time_mid', 'event', al_var, 'alXsex'] + COV_M3 + ['w', 'communityID']],
            duration_col='time_mid', event_col='event',
            weights_col='w', cluster_col='communityID', robust=True)
    s = cph.summary.loc['alXsex']
    rows.append({'block': 'interaction', 'analysis': f'AL x sex interaction, Model 3, {lab}',
                 'term': 'AL x female', 'n': len(dd), 'events': int(dd['event'].sum()),
                 'estimate': np.exp(s['coef']), 'lo': np.exp(s['coef lower 95%']),
                 'hi': np.exp(s['coef upper 95%']), 'p': s['p']})
    print(f"interaction {lab}: HR={np.exp(s['coef']):.3f} p={s['p']:.4f}")

# ---- 2) Kidney endpoints + MetS ----
eg = pd.read_csv('charls_analysis/cohort_egfr.csv')
eg = eg.merge(d[['ID', 'mets']], on='ID', how='left')

def run_logit(df, al_var, covs, outcome, label):
    dd = df[[al_var] + covs + [outcome, 'w', 'communityID']].dropna()
    X = sm.add_constant(dd[[al_var] + covs])
    m = sm.GLM(dd[outcome], X, family=sm.families.Binomial(),
               freq_weights=dd['w']).fit(
                   cov_type='cluster', cov_kwds={'groups': dd['communityID']})
    b = m.params[al_var]; ci = m.conf_int().loc[al_var]
    rows.append({'block': 'kidney_mets', 'analysis': label, 'term': al_var,
                 'n': len(dd), 'events': int(dd[outcome].sum()),
                 'estimate': np.exp(b), 'lo': np.exp(ci[0]),
                 'hi': np.exp(ci[1]), 'p': m.pvalues[al_var]})
    print(f'{label}: OR={np.exp(b):.3f} ({np.exp(ci[0]):.3f}-{np.exp(ci[1]):.3f}) p={m.pvalues[al_var]:.4f}')

def run_ols(df, al_var, covs, outcome, label):
    dd = df[[al_var] + covs + [outcome, 'w', 'communityID']].dropna()
    X = sm.add_constant(dd[[al_var] + covs])
    m = sm.WLS(dd[outcome], X, weights=dd['w']).fit(
        cov_type='cluster', cov_kwds={'groups': dd['communityID']})
    ci = m.conf_int().loc[al_var]
    rows.append({'block': 'kidney_mets', 'analysis': label, 'term': al_var,
                 'n': len(dd), 'events': np.nan,
                 'estimate': m.params[al_var], 'lo': ci[0],
                 'hi': ci[1], 'p': m.pvalues[al_var]})
    print(f'{label}: beta={m.params[al_var]:.3f} ({ci[0]:.3f},{ci[1]:.3f}) p={m.pvalues[al_var]:.4f}')

run_logit(eg, 'al7_ge3', COV_M3 + ['mets'], 'decline30', 'eGFR decline >=30%, M3+MetS, AL >=3')
run_logit(eg, 'al7_ge3', COV_M3 + ['mets'], 'decline40', 'eGFR decline >=40%, M3+MetS, AL >=3')
run_logit(eg[eg['egfr_w1'] >= 60], 'al7_ge3', COV_M3 + ['mets'], 'new_ckd', 'Incident eGFR <60, M3+MetS, AL >=3')
run_ols(eg, 'al7_ge3', COV_M3 + ['mets'], 'slope', 'eGFR slope, M3+MetS, AL >=3')

# ---- 3) Uric-acid mediation exploration (persisted) ----
med = eg.dropna(subset=['newua', 'slope'] + COV_M3).copy()
X1 = sm.add_constant(med[['al7'] + COV_M3])
m_a = sm.WLS(med['newua'], X1, weights=med['w']).fit(
    cov_type='cluster', cov_kwds={'groups': med['communityID']})
X2 = sm.add_constant(med[['al7', 'newua'] + COV_M3])
m_b = sm.WLS(med['slope'], X2, weights=med['w']).fit(
    cov_type='cluster', cov_kwds={'groups': med['communityID']})
for lab, mod, term in [('a-path: AL per point -> uric acid', m_a, 'al7'),
                       ('b-path: uric acid -> eGFR slope (AL-adjusted)', m_b, 'newua'),
                       ('direct: AL per point -> eGFR slope (urate-adjusted)', m_b, 'al7')]:
    ci = mod.conf_int().loc[term]
    rows.append({'block': 'ua_mediation', 'analysis': lab, 'term': term,
                 'n': len(med), 'events': np.nan,
                 'estimate': mod.params[term], 'lo': ci[0],
                 'hi': ci[1], 'p': mod.pvalues[term]})
    print(f'{lab}: beta={mod.params[term]:.3f} ({ci[0]:.3f},{ci[1]:.3f}) p={mod.pvalues[term]:.4f}')
print(f'indirect (a*b) = {m_a.params["al7"] * m_b.params["newua"]:.4f}')

# ---- 4) Attrition composition ----
died_lost_15 = (d['dead_w2'] == True) | (d['dead_w3'] == True) | (d['r3iwstat'].fillna(0) != 1)
in_eg = d['ID'].isin(eg['ID'])
comp = {
    'n_total': len(d),
    'died_or_lost_before_2015_n': int(died_lost_15.sum()),
    'died_or_lost_before_2015_pct': round(100 * died_lost_15.mean(), 1),
    'attended2015_no_blood_n': int(((~in_eg) & (~died_lost_15)).sum()),
    'attended2015_no_blood_pct': round(100 * ((~in_eg) & (~died_lost_15)).mean(), 1),
    'no_repeat_creatinine_n': int((~in_eg).sum()),
    'no_repeat_creatinine_pct': round(100 * (~in_eg).mean(), 1),
    'al_ge3_share_with_repeat_pct': round(100 * d.loc[in_eg, 'al7_ge3'].mean(), 1),
    'al_ge3_share_without_repeat_pct': round(100 * d.loc[~in_eg, 'al7_ge3'].mean(), 1),
    'al_ge3_share_died_lost_pct': round(100 * d.loc[died_lost_15, 'al7_ge3'].mean(), 1),
    'al_ge3_share_attended_no_blood_pct': round(100 * d.loc[(~in_eg) & (~died_lost_15), 'al7_ge3'].mean(), 1),
}
w = d['w']
comp['no_repeat_creatinine_pct_weighted'] = round(100 * w[~in_eg].sum() / w.sum(), 1)
comp['died_or_lost_before_2015_pct_weighted'] = round(100 * w[died_lost_15].sum() / w.sum(), 1)
pd.DataFrame([comp]).to_csv('charls_analysis/attrition_composition.csv', index=False)
print(comp)

res = pd.DataFrame(rows)
res[['estimate', 'lo', 'hi']] = res[['estimate', 'lo', 'hi']].round(3)
res['p'] = res['p'].round(4)
res.to_csv('charls_analysis/revision_analyses.csv', index=False)
print('saved revision_analyses.csv + attrition_composition.csv')
