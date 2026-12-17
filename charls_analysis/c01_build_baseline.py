# -*- coding: utf-8 -*-
"""CHARLS 升级分析 01：构建 2011 基线分析队列（糖尿病 45+，AL 组件齐备）"""
import pyreadstat, os, pandas as pd, numpy as np

EX = r'D:\投稿\双热点基因\双热点基因\CHARLS_raw\extracted'
OUT = r'D:\投稿\双热点基因\双热点基因\charls_analysis'
os.makedirs(OUT, exist_ok=True)

def id11to12(s):
    """W1 原始文件 11 位 ID -> Harmonized 12 位（第 10 位插 0）"""
    s = s.astype(str).str.strip()
    out = s.copy()
    m = s.str.len() == 11
    out[m] = s[m].str.slice(0, 9) + '0' + s[m].str.slice(9)
    return out

# ---------- 1. Harmonized 主框架 ----------
hcols = ['ID', 'householdID', 'communityID', 'r1agey', 'ragender', 'rabyear',
         'raeducl', 'r1mstat', 'r1hukou', 'r1rural2', 'h1rural',
         'r1smokev', 'r1smoken', 'r1drinkev', 'r1drinkl', 'r1cesd10',
         'r1diabe', 'r1rxdiab', 'r1kidneye',
         'r1mbmi', 'r1mwaist', 'r1mheight', 'r1mweight',
         'r1wtresp', 'r1wthh', 'hh1itot',
         'r1iwstat', 'r2iwstat', 'r3iwstat', 'r4iwstat', 'radyear', 'radmonth']
rdr = pd.read_stata(os.path.join(EX, r'Harmonized_CHARLS_D\H_CHARLS_D_Data.dta'),
                    columns=hcols, chunksize=100000, convert_categoricals=False)
h = next(iter(rdr))
print('harmonized:', h.shape)

# ---------- 2. W1 血检 ----------
b1, _ = pyreadstat.read_dta(os.path.join(EX, r'W1_Blood_20140429\Blood_20140429.dta'))
b1['ID'] = id11to12(b1['ID'])
b1 = b1[['ID', 'bloodweight', 'newbun', 'newglu', 'newcrea', 'newcho', 'newtg',
         'newhdl', 'newldl', 'newcrp', 'newhba1c', 'newua', 'cystatinc']]
print('W1 blood:', b1.shape)

# ---------- 3. W1 体检（血压三次、腰围、身高、体重）----------
ph, _ = pyreadstat.read_dta(os.path.join(EX, r'W1_116_Biomarkers_PhysicalExam\biomarkers.dta'),
                            usecols=['ID', 'qa003', 'qa004', 'qa007', 'qa008', 'qa011', 'qa012',
                                     'qm002', 'qi002', 'ql002'])
ph['ID'] = id11to12(ph['ID'])
for c in ['qa003', 'qa004', 'qa007', 'qa008', 'qa011', 'qa012', 'qm002', 'qi002', 'ql002']:
    ph[c] = pd.to_numeric(ph[c], errors='coerce')
ph['sbp'] = ph[['qa003', 'qa007', 'qa011']].mean(axis=1)
ph['dbp'] = ph[['qa004', 'qa008', 'qa012']].mean(axis=1)
ph['waist_raw'] = ph['qm002']
ph['height_raw'] = ph['qi002']
ph['weight_raw'] = ph['ql002']
ph = ph[['ID', 'sbp', 'dbp', 'waist_raw', 'height_raw', 'weight_raw']]
print('W1 physical:', ph.shape)

# ---------- 4. W1 权重 ----------
w1, _ = pyreadstat.read_dta(os.path.join(EX, r'W1_118_Weights\weight.dta'))
w1['ID'] = id11to12(w1['ID'])
w1 = w1[['ID', 'ind_weight', 'ind_weight_ad1', 'ind_weight_ad2', 'bio_weight1', 'bio_weight2']]
print('W1 weights:', w1.shape)

# ---------- 5. PSU（社区层面）----------
psu, _ = pyreadstat.read_dta(os.path.join(EX, r'W1_117_PSU\PSU.dta'))
print('PSU cols:', list(psu.columns), psu.shape)
print(psu.head(3).to_string())

# ---------- 6. 合并 ----------
df = h.merge(b1, on='ID', how='left').merge(ph, on='ID', how='left').merge(w1, on='ID', how='left')
print('merged:', df.shape)

# ---------- 7. 派生变量 ----------
# 糖尿病（四途径）
df['dm'] = ((df['r1diabe'] == 1) | (df['r1rxdiab'] == 1) |
            (df['newhba1c'] >= 6.5) | (df['newglu'] >= 126)).astype(int)
# eGFR CKD-EPI 2021 race-free（肌酐 mg/dL）
def egfr_2021(scr, age, female):
    k = np.where(female, 0.7, 0.9)
    a = np.where(female, -0.241, -0.302)
    ratio = scr / k
    e = 142 * np.power(np.minimum(ratio, 1), a) * np.power(np.maximum(ratio, 1), -1.200) \
        * np.power(0.9938, age)
    return np.where(female, e * 1.012, e)
female = df['ragender'] == 2  # 1=male, 2=female
df['female'] = female.astype(float)
df['egfr_w1'] = egfr_2021(df['newcrea'], df['r1agey'], female)

# BMI 优先用实测身高体重，缺则用 harmonized
bmi_calc = df['weight_raw'] / (df['height_raw'] / 100) ** 2
df['bmi'] = df['r1mbmi'].where(df['r1mbmi'].notna(), bmi_calc)
df['waist'] = df['r1mwaist'].where(df['r1mwaist'].notna(), df['waist_raw'])

# 样本流
flow = {}
flow['w1_respondents'] = int((df['r1iwstat'] == 1).sum())
flow['age45plus'] = int(((df['r1iwstat'] == 1) & (df['r1agey'] >= 45)).sum())
flow['diabetes'] = int(((df['r1iwstat'] == 1) & (df['r1agey'] >= 45) & (df['dm'] == 1)).sum())
al_cols = {'sbp': 'sbp', 'dbp': 'dbp', 'tc': 'newcho', 'tg': 'newtg', 'bmi': 'bmi', 'crp': 'newcrp', 'hdl': 'newhdl'}
ana = df[(df['r1iwstat'] == 1) & (df['r1agey'] >= 45) & (df['dm'] == 1)].copy()
flow['dm_with_blood'] = int(ana['newcrp'].notna().sum())
complete = ana.dropna(subset=list(al_cols.values()))
flow['dm_complete_AL'] = int(len(complete))
print('FLOW:', flow)

ana.to_csv(os.path.join(OUT, 'baseline_dm_candidates.csv'), index=False)
df[['ID', 'r1iwstat', 'r1agey', 'dm', 'r2iwstat', 'r3iwstat', 'r4iwstat', 'radyear', 'radmonth']].to_csv(
    os.path.join(OUT, 'vital_base.csv'), index=False)
print('saved baseline_dm_candidates.csv (n=%d) & vital_base.csv' % len(ana))
print('gender coding check:', df['ragender'].value_counts(dropna=False).to_dict())
print('female mean waist check:', ana.loc[ana['female'] == 1, 'waist'].mean(),
      '| male:', ana.loc[ana['female'] == 0, 'waist'].mean())
