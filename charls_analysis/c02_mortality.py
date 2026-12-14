# -*- coding: utf-8 -*-
"""CHARLS 升级分析 02：死亡五源拼接 + 删失时间构建（中点/上下界/精确年三套）"""
import pyreadstat, os, pandas as pd, numpy as np

EX = r'D:\投稿\双热点基因\双热点基因\CHARLS_raw\extracted'
OUT = r'D:\投稿\双热点基因\双热点基因\charls_analysis'

df = pd.read_csv(os.path.join(OUT, 'baseline_dm_candidates.csv'), low_memory=False)
print('analytic candidates:', len(df))

# ---------- W5 退出模块（2018-2020 死亡）----------
w5, _ = pyreadstat.read_dta(os.path.join(EX, r'W5_2208_Exit_Interview\Exit_Module.dta'),
                            usecols=['ID', 'exb001_1', 'exb001_2'])
w5 = w5.rename(columns={'exb001_1': 'w5_dyear', 'exb001_2': 'w5_dmonth'})
w5['ID'] = w5['ID'].astype(str)
print('W5 exit:', len(w5))

# ---------- W5 健康状况（2020 存活证据）----------
w5h, _ = pyreadstat.read_dta(os.path.join(EX, r'W5_2203_Health_Status\Health_Status_and_Functioning.dta'),
                             usecols=['ID'])
w5h['ID'] = w5h['ID'].astype(str)
alive2020 = set(w5h['ID'])
print('W5 health respondents (alive 2020):', len(alive2020))

# ---------- W6（2021-2023 死亡 + 存活）----------
w6, _ = pyreadstat.read_dta(os.path.join(EX, r'W6_2229_Year2023\CHARLS-W6-2023\Sample_Infor.dta'),
                            usecols=['ID', 'died', 'res_wave'])
w6['ID'] = w6['ID'].astype(str)
w6died = set(w6.loc[w6['died'] == 1, 'ID'])
print('W6 died:', len(w6died))

alive_w6 = {}
for yr, code in [(2021, '2227'), (2022, '2228'), (2023, '2229')]:
    d, _ = pyreadstat.read_dta(os.path.join(EX, rf'W6_{code}_Year{yr}\CHARLS-W6-{yr}\Demographics.dta'),
                               usecols=['ID'])
    alive_w6[yr] = set(d['ID'].astype(str))
    print(f'W6 {yr} demographics respondents: {len(alive_w6[yr])}')

# ---------- 拼接死亡 ----------
df['ID'] = df['ID'].astype(str)
df['dead_w2'] = df['r2iwstat'] == 5
df['dead_w3'] = df['r3iwstat'] == 5
df['dead_w4'] = df['r4iwstat'] == 5
df['dead_w5'] = df['ID'].isin(set(w5['ID']))
df['dead_w6'] = df['ID'].isin(w6died)
df['dead'] = df[['dead_w2', 'dead_w3', 'dead_w4', 'dead_w5', 'dead_w6']].any(axis=1)

# 精确死亡时间（部分）
precise = {}
m = df['radyear'].notna()
precise.update({i: y + (mo if pd.notna(mo) else 6.5) / 12
                for i, y, mo in zip(df.loc[m, 'ID'], df.loc[m, 'radyear'], df.loc[m, 'radmonth'])})
m5 = w5['w5_dyear'].notna()
precise.update({i: y + (mo if pd.notna(mo) else 6.5) / 12
                for i, y, mo in zip(w5.loc[m5, 'ID'], w5.loc[m5, 'w5_dyear'], w5.loc[m5, 'w5_dmonth'])})

intervals = {
    'dead_w2': (2011.5, 2013.5),
    'dead_w3': (2013.5, 2015.5),
    'dead_w4': (2015.5, 2018.5),
    'dead_w5': (2018.5, 2020.5),
    'dead_w6': (2020.5, 2023.5),
}
BASE = 2011.5

def death_times(row):
    pid = row['ID']
    src = next((s for s in ['dead_w2', 'dead_w3', 'dead_w4', 'dead_w5', 'dead_w6'] if row[s]), None)
    if src is None:
        return pd.Series([np.nan] * 4)
    lo, hi = intervals[src]
    tp = precise.get(pid, np.nan)
    return pd.Series([(lo + hi) / 2 - BASE, lo - BASE, hi - BASE, (tp - BASE) if pd.notna(tp) else np.nan])

df[['t_death_mid', 't_death_lo', 't_death_hi', 't_death_precise']] = df.apply(death_times, axis=1)

def last_alive(row):
    pid = row['ID']
    t = 0.0
    if pid in alive_w6[2023]:
        t = max(t, 2023.5 - BASE)
    elif pid in alive_w6[2022]:
        t = max(t, 2022.5 - BASE)
    elif pid in alive_w6[2021]:
        t = max(t, 2021.5 - BASE)
    elif pid in alive2020:
        t = max(t, 2020.5 - BASE)
    elif row['r4iwstat'] == 1:
        t = max(t, 2018.5 - BASE)
    elif row['r3iwstat'] == 1:
        t = max(t, 2015.5 - BASE)
    elif row['r2iwstat'] == 1:
        t = max(t, 2013.5 - BASE)
    else:
        t = 0.0
    return t

df['t_censor'] = df.apply(last_alive, axis=1)

df['time_mid'] = np.where(df['dead'], df['t_death_mid'], df['t_censor'])
df['time_lo'] = np.where(df['dead'], df['t_death_lo'], df['t_censor'])
df['time_hi'] = np.where(df['dead'], df['t_death_hi'], df['t_censor'])
df['time_precise'] = np.where(df['dead'], df['t_death_precise'], df['t_censor'])
df['event'] = df['dead'].astype(int)

df['lost'] = ((~df['dead']) & (df['t_censor'] < 2020.5 - BASE)).astype(int)

flow = pd.DataFrame({
    'source': ['2011-13 (W2 exit)', '2013-15 (W3)', '2015-18 (W4)', '2018-20 (W5 exit)', '2020-23 (W6)', 'total'],
    'deaths_full_cohort': [441, 633, 992, 770, 877, 3713],
    'deaths_diabetes_candidates': [
        int(df['dead_w2'].sum()), int(df['dead_w3'].sum()), int(df['dead_w4'].sum()),
        int(df['dead_w5'].sum()), int(df['dead_w6'].sum()), int(df['dead'].sum())]
})
print(flow.to_string(index=False))
print('\nprecise death time available:', int(df.loc[df['dead'], 't_death_precise'].notna().sum()), '/', int(df['dead'].sum()))
print('lost to follow-up:', int(df['lost'].sum()), '/', len(df))
print('time_mid describe:'); print(df['time_mid'].describe())

flow.to_csv(os.path.join(OUT, 'mortality_flow.csv'), index=False, encoding='utf-8-sig')
df.to_csv(os.path.join(OUT, 'cohort_with_mortality.csv'), index=False)
print('saved cohort_with_mortality.csv')
