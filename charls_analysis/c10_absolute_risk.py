# -*- coding: utf-8 -*-
"""c10: g-computation adjusted absolute risks (M3 spec, identical to c05)
Output: absolute_risk_s23.csv
First re-fits the M3 logistic model to verify the OR matches the manuscript
(3.01), then computes marginally standardised risks with community-cluster
bootstrap CIs (1,000 replicates).
"""
import pandas as pd
import numpy as np
import statsmodels.api as sm

an = pd.read_csv('charls_analysis/cohort_egfr.csv', dtype={'ID': str})
COV_M3 = ['r1agey', 'female', 'raeducl', 'r1rural2', 'r1smoken', 'r1drinkl',
          'newhba1c', 'egfr_w1']

def fit_m3(df, outcome, al_var='al7_ge3'):
    cols = [al_var] + COV_M3 + [outcome, 'w', 'communityID']
    dd = df[cols].dropna()
    X = sm.add_constant(dd[[al_var] + COV_M3])
    m = sm.GLM(dd[outcome], X, family=sm.families.Binomial(),
               freq_weights=dd['w']).fit(
                   cov_type='cluster', cov_kwds={'groups': dd['communityID']})
    return m, dd

def gcomp_risks(m, dd, al_var='al7_ge3'):
    """Marginal standardisation: set AL=1 / AL=0 for everyone, average the
    predicted probabilities."""
    X0 = dd[[al_var] + COV_M3].copy(); X0[al_var] = 0
    X1 = dd[[al_var] + COV_M3].copy(); X1[al_var] = 1
    X0 = sm.add_constant(X0, has_constant='add')
    X1 = sm.add_constant(X1, has_constant='add')
    p0 = m.predict(X0).mean()
    p1 = m.predict(X1).mean()
    return p1, p0

def cluster_boot(df, outcome, B=1000, seed=20261217):
    rng = np.random.default_rng(seed)
    cols = ['al7_ge3'] + COV_M3 + [outcome, 'w', 'communityID']
    dd = df[cols].dropna()
    comms = dd['communityID'].unique()
    rds, r1s, r0s = [], [], []
    b = 0
    while b < B:
        pick = rng.choice(comms, size=len(comms), replace=True)
        parts = [dd[dd['communityID'] == c] for c in pick]
        bd = pd.concat(parts, ignore_index=True)
        try:
            m2, bd2 = fit_m3(bd, outcome)
            p1, p0 = gcomp_risks(m2, bd2)
            r1s.append(p1); r0s.append(p0); rds.append(p1 - p0)
            b += 1
        except Exception:
            continue
    return (np.array(r1s), np.array(r0s), np.array(rds))

rows = []
for out, lab in [('decline30', 'eGFR decline >=30%'),
                 ('decline40', 'eGFR decline >=40%'),
                 ('new_ckd', 'incident eGFR<60')]:
    sub = an if out != 'new_ckd' else an[an['egfr_w1'] >= 60]
    m, dd = fit_m3(sub, out)
    OR = np.exp(m.params['al7_ge3'])
    p1, p0 = gcomp_risks(m, dd)
    rd = p1 - p0
    r1b, r0b, rdb = cluster_boot(sub, out)
    row = {'outcome': lab, 'n': len(dd), 'events': int(dd[out].sum()),
           'OR_check': round(OR, 3),
           'risk_ALge3_pct': round(p1 * 100, 2),
           'risk_ALlt3_pct': round(p0 * 100, 2),
           'RD_pp': round(rd * 100, 2),
           'RD_lo': round(np.percentile(rdb, 2.5) * 100, 2),
           'RD_hi': round(np.percentile(rdb, 97.5) * 100, 2),
           'risk1_lo': round(np.percentile(r1b, 2.5) * 100, 2),
           'risk1_hi': round(np.percentile(r1b, 97.5) * 100, 2),
           'risk0_lo': round(np.percentile(r0b, 2.5) * 100, 2),
           'risk0_hi': round(np.percentile(r0b, 97.5) * 100, 2),
           'NNS': round(1 / rd, 1) if rd > 0 else np.nan}
    rows.append(row)
    print(row)

pd.DataFrame(rows).to_csv('charls_analysis/absolute_risk_s23.csv',
                          index=False, encoding='utf-8-sig')
print('saved charls_analysis/absolute_risk_s23.csv')
