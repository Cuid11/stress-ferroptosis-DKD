# -*- coding: utf-8 -*-
"""c06: Figure 4 - CHARLS replication figure
Panel A: AL>=3 -> all-cause mortality HR (M1-M3, weighted+clustered), NHANES M3 reference
Panel B: AL>=3 -> 4-year eGFR endpoints OR (M3) + slope annotation
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cox = pd.read_csv('charls_analysis/cox_results.csv')
egfr = pd.read_csv('charls_analysis/egfr_results.csv')

a_rows = cox.set_index('analysis').loc[
    ['primary_M1_ALge3', 'primary_M2_ALge3', 'primary_M3_ALge3']].reset_index()
labels_a = ['Model 1\n(age, sex)', 'Model 2\n(+ education, residence,\n smoking, alcohol)',
            'Model 3\n(+ HbA1c, baseline eGFR)']
b_rows = egfr.set_index('analysis').loc[
    ['decline30_M3_ALge3', 'decline40_M3_ALge3', 'newCKD_M3_ALge3']].reset_index()
labels_b = ['eGFR decline \u226530%', 'eGFR decline \u226540%', 'Incident eGFR <60']
slope_row = egfr[egfr['analysis'] == 'slope_M3_ALge3'].iloc[0]

fig, axes = plt.subplots(1, 2, figsize=(11.0, 3.2))
fig.subplots_adjust(left=0.16, right=0.74, wspace=0.9, top=0.82, bottom=0.15)

for ax, rows, labels, est_col, title, xl, color in [
        (axes[0], a_rows, labels_a, 'HR',
         'A  All-cause mortality, CHARLS 2011\u20132023\n(AL \u22653 vs <3, weighted Cox)',
         'Hazard ratio (95% CI)', '#2166ac'),
        (axes[1], b_rows, labels_b, 'OR/HR',
         'B  4-year kidney outcomes, CHARLS 2011\u20132015\n(AL \u22653 vs <3, weighted logistic, Model 3)',
         'Odds ratio (95% CI)', '#b2182b')]:
    y = np.arange(len(rows))[::-1]
    ax.set_ylim(-0.6, 2.6)
    ax.axvline(1.0, color='grey', lw=0.8, ls='--')
    ax.errorbar(rows[est_col], y,
                xerr=[rows[est_col] - rows['lo'], rows['hi'] - rows[est_col]],
                fmt='s', color=color, ecolor='black', elinewidth=1.2,
                capsize=3, ms=7)
    for yi, (_, r) in zip(y, rows.iterrows()):
        if ax is axes[0]:
            ax.text(7.8, yi, f"{r[est_col]:.2f} ({r['lo']:.2f}\u2013{r['hi']:.2f})\nP = {r['p']:.3f}",
                    va='center', ha='right', fontsize=8)
        else:
            ax.text(8.6, yi, f"{r[est_col]:.2f} ({r['lo']:.2f}\u2013{r['hi']:.2f}); P = {r['p']:.3f}",
                    va='center', ha='left', fontsize=8.5, clip_on=False)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xscale('log')
    ax.set_xlim(0.4, 8)
    ax.set_xticks([0.5, 1, 2, 3, 5])
    ax.set_xticklabels(['0.5', '1', '2', '3', '5'])
    ax.set_xlabel(xl, fontsize=9)
    ax.set_title(title, fontsize=10, loc='left')

axes[0].axvline(2.41, color='#2166ac', lw=1.0, ls=':')
axes[0].text(2.55, 2.35, 'NHANES M3: HR 2.41 (1.81\u20133.20)', fontsize=8,
             color='#2166ac', ha='left', va='center')

axes[1].text(0.44, -0.5,
             f"Slope: {slope_row['OR/HR']:.2f} ({slope_row['lo']:.2f} to {slope_row['hi']:.2f}) mL/min/1.73 m\u00b2/yr; P = {slope_row['p']:.3f}",
             fontsize=7.5, color='#b2182b', ha='left', va='center', clip_on=False)

fig.savefig('clean_submission_drcp/figures/Fig4_CHARLS_replication.png',
            dpi=300, facecolor='white')
print('saved')
