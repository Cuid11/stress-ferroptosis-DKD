# Allostatic load × ferroptosis × diabetic kidney disease

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24706455.svg)](https://doi.org/10.5281/zenodo.24706455)

Analysis code for the manuscript:

> **Allostatic load, longitudinal kidney decline and ferroptosis
> susceptibility in diabetes: two-cohort evidence integrated with kidney
> multi-omics**

All results are derived exclusively from publicly available, de-identified datasets.

> **v1.1.0 (2026-12-01):** added the strengthening analyses requested during
> internal review — formal survey-weighted mediation analysis (A2), clinical
> utility evaluation with decision-curve analysis and nomogram (B3), bootstrap
> stability selection of the signature (A1), independent projection validation
> in a third glomerular cohort GSE104948 (B1), and a donor-level single-cell
> test in Wilson et al. 2022 snRNA-seq (A3). Key result tables are mirrored
> under `results/`.

> **v1.3.0 (2026-12-02):** added the genetic and single-cell extensions —
> two-sample MR of systemic iron status (Bell et al. 2021 instruments vs
> FinnGen R11 diabetic nephropathy; null across serum iron, ferritin, TSAT and
> TIBC) and of serum urate (Cho et al. 2024, GCST90319906; null), and a
> donor-level replication in the KPMP/CELLxGENE biopsy-confirmed DKD kidney
> snRNA-seq atlas (53 DKD vs 65 reference donors; direction-corrected
> signature score significantly higher in DKD in both podocytes,
> P = 0.0006, and proximal-tubule cells, P < 0.0001 — stage-dependent
> complement to the null Wilson et al. early-stage T2DM test).

> **v1.3.3 (2026-12-10):** added the metabolic-syndrome sensitivity analysis
> (`47_mets_prep.py`, `47_r_mets_cox.R`): the AL–mortality association in
> NHANES is essentially unchanged after adjustment for ATP-III metabolic
> syndrome, supporting an AL-specific signal beyond MetS overlap.

> **v1.4.0 (2026-12-17):** added the CHARLS replication layer
> (`charls_analysis/`) — an independent Chinese cohort (CHARLS 2011–2023,
> 1,620 adults with diabetes and complete AL components). The AL–mortality
> association did not replicate (weighted M3 HR 0.91, 95% CI 0.67–1.24;
> concordantly null across all sensitivity analyses, plausibly reflecting
> survivorship bias and the albumin→HDL component substitution), but the
> longitudinal kidney endpoint was strongly positive: AL ≥ 3 predicted 4-year
> eGFR decline ≥ 30% (OR 3.01, 95% CI 1.37–6.59, P = 0.006), ≥ 40% decline
> (OR 2.75, 1.11–6.82), incident eGFR < 60 (OR 2.34, 1.04–5.25) and a faster
> eGFR slope (−0.83 mL/min/1.73 m² per year, P = 0.013), with uric acid
> partially mediating the slope association. Revision add-ons (c08): the
> mortality null masked an AL × sex interaction (P = 0.022; nominally
> protective in women, HR 0.61), kidney endpoints survived MetS adjustment
> (decline ≥ 30% OR 3.49, 1.53–7.95), uric-acid mediation estimates are
> persisted, and attrition composition is documented (43.2% without repeat
> creatinine, balanced by AL group). Revision-2 add-ons (c09):
> component-level analysis of the seven AL components against 4-year eGFR
> decline ≥ 30% (mutually adjusted weighted logistic; triglycerides the
> leading nominal contributor, OR 2.65, 95% CI 1.18–5.98, BH q = 0.13;
> Suppl. Table S22) and a restricted-cubic-spline dose–response curve for
> continuous AL (Suppl. Fig. S13).

> **v1.4.1 (2026-12-17):** added g-computation adjusted absolute risks for
> the CHARLS kidney endpoints (`charls_analysis/c10_absolute_risk.py`,
> `absolute_risk_s23.csv`): the adjusted 4-year risk of eGFR decline ≥ 30%
> was 10.1% with AL ≥ 3 versus 3.7% below the threshold (risk difference
> 6.4 percentage points, 95% CI 1.4–11.5 from 1,000 community-cluster
> bootstrap replicates; number needed to screen ≈ 16; Suppl. Table S23).

> **v1.4.2 (2026-12-17):** figure-layer corrections from visual review —
> `33_cismr_corrected.py` (Suppl. Fig. S8A): error bars are now drawn per
> instrument in the instrument-class colour (red = passing permutation
> P < 0.05 and F > 10; grey = exploratory), fixing a mismatch between the
> plotted error bars and the panel legend; `30b_fig4_volcano_limma.py`
> (Suppl. Fig. S6): volcano panel titles standardised
> (glomeruli / tubulointerstitium); `37_mediation_figure.py` (Fig. 2C): the
> direct-effect label is now attributed explicitly to the composite model
> versus the GGT-only model; `35_fig1_framework.py` (Suppl. Fig. S5B): the
> population layer now lists both cohorts (NHANES n = 2,011; CHARLS
> n = 1,620) and the CHARLS longitudinal kidney endpoint;
> `48_graphical_abstract.py` (new): graphical abstract redrawn for the
> two-cohort design.

> **v1.4.3 (2026-12-17):** figure readability fixes —
> `charls_analysis/c07_flow_s11.py` (Suppl. Fig. S11): explicit box
> geometry so every arrow runs border-to-border (previously the mortality
> arrow started inside the analysis-cohort box); `37_mediation_figure.py`
> (Fig. 2C): grey labels darkened for print legibility. No analytical change.

## Data sources

| Dataset | Access | Content |
|---|---|---|
| NHANES 1999–2010 + Linked Mortality File (through 2019) | [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) | 2,011 adults with diabetes, modified 7-component allostatic load (AL) score, up to 20-yr mortality follow-up |
| CHARLS 2011–2023 (waves 1–5 + 2015 blood) | [charls.pku.edu.cn](https://charls.pku.edu.cn/) | 1,620 adults with diabetes and complete AL components; 321 deaths (five-source vital-status linkage through 2023); 920 with 4-year eGFR follow-up (2011→2015) |
| GSE96804 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96804) | Glomerular microarray, 41 DKD vs 20 controls (discovery) |
| GSE30122 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30122) | Glomeruli (9 DKD / 26 controls) and tubulointerstitium (10 / 24), validation |
| GSE104948 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104948) | ERCB glomeruli (Brainarray ENTREZG CDF), 7 DKD vs 18 living donors — third, unseen projection cohort |
| Wilson et al. 2022 snRNA-seq | [CZ CELLxGENE](https://cellxgene.cziscience.com/) | Kidney-cortex snRNA-seq, 5 T2DM vs 6 control donors (donor-level test) |
| KPMP/HuBMAP kidney snRNA-seq atlas | [CZ CELLxGENE](https://cellxgene.cziscience.com/) | Biopsy-confirmed DKD, 53 DKD vs 65 reference donors (donor-level replication) |
| Bell et al. 2021 iron-homeostasis GWAS | [GWAS Catalog GCST011366–011369](https://www.ebi.ac.uk/gwas/) | Two-sample MR instruments: serum iron, ferritin, TSAT, TIBC |
| Cho et al. 2024 serum-urate GWAS | [GWAS Catalog GCST90319906](https://www.ebi.ac.uk/gwas/) | Two-sample MR instruments (European-ancestry arm, n = 677,373) |
| FerrDb | [FerrDb](http://www.zhounan.org/ferrdb/) | Human ferroptosis driver/suppressor/marker catalogue (n = 969) |
| GO:BP stress-response annotations | [AmiGO/Gene Ontology](https://amigo.geneontology.org/) | Stress-related genes (n = 484) |
| CZ CELLxGENE | [cellxgene.cziscience.com](https://cellxgene.cziscience.com/) | Kidney single-cell reference (normal / T2DM / CKD) |
| eQTL Catalogue + FinnGen R11 | [ebi.ac.uk/eqtl](https://www.ebi.ac.uk/eqtl/) / [finngen.fi](https://www.finngen.fi/) | cis-MR instruments; diabetic-nephropathy outcome |
| LINCS L1000 (via Enrichr/maayanlab) | [maayanlab.cloud](https://maayanlab.cloud/) | Connectivity-mapping drug repositioning |
| Human Protein Atlas | [proteinatlas.org](https://www.proteinatlas.org/) | Protein-level (nTPM / IHC) corroboration |

## Pipeline layout

```
01_download_nhanes.py      NHANES XPT download (1999–2010 + mortality linkage)
02_build_cohort.py         Cohort construction + modified 7-component AL score
                           (permth_exm backfilled with permth_int where missing)
03_table1_fig1.py          Baseline table + study-design figure
04_cox_rcs.py              Survey-weighted Cox models + restricted cubic splines
05_mediator_subgroup.py    Biomarker mediation profiling + subgroup analyses
06_sensitivity.py          S1–S4 sensitivity analyses (9-component AL, landmark,
                           Fine–Gray, PHQ-9 adjustment) with M3 covariates
07–10_mr_*.py              Genome-wide MR of major depressive disorder (exposure/
                           outcome/analysis/replication)
11_gene_intersection.py    Stress-response × FerrDb intersection (n = 60)
12_geo_deg.py              GSE96804 differential expression (discovery)
13_ml_signature.py         LASSO / SVM-RFE / random-forest consensus signature
14_refinebio.py            GSE30122 download via refine.bio
15_gse30122_deg.py         Validation-cohort differential expression
16_external_validation.py  External validation (both compartments, AUC)
17_reverse_validation.py   Reverse-direction training (GSE30122 → GSE96804)
18–20_cismr/wmg_*.py       cis-MR instruments, weighted-median parsing, forest plot
21–22_drug_*/lincs_*.py    LINCS L1000 connectivity mapping (Torin-1 etc.)
23_finngen_cis_extract.py  FinnGen R11 cis-region extraction
25_cismr.py                cis-MR (lead cis-eQTLs → diabetic nephropathy)
26_hpa.py                  Human Protein Atlas nTPM / IHC corroboration
27_extra_figures.py        Additional publication figures
28_r_survey_cox.R          R replication: survey-weighted Cox (survey::svycoxph)
29_r_limma.R               R replication: limma differential expression
30_figures_package.py      300-DPI submission figure package assembly
31_signature_evaluation.py Signature evaluation: 6-gene (GSE30122 consensus) vs
                           alternative 7-gene (GSE96804 consensus); bidirectional
                           transfer + leakage-free nested CV
32_r_sensitivity_cmprsk.R  R sensitivity replication incl. cmprsk::crr Fine–Gray
33_cismr_corrected.py      cis-MR delta-method SE (exposure uncertainty),
                           instrument filtering (perm P<0.05, F>10), BH-FDR
33_r_mediation.R           A2: survey-weighted product-of-coefficients mediation
                           (1,000 bootstrap replicate weights); ferroptosis-prone
                           composite mediated 16.7% of AL–mortality
34_fig5_signature6.py      Fig 5: bidirectional ROC + GSE104948 projection (3-panel)
34_r_dca_nomo.R            B3: survey-weighted decision-curve analysis, nomogram
                           and calibration for 10-year mortality (Fig 10)
35_bootstrap_stability.py  A1: bootstrap stability selection (1,000 resamples per
                           cohort); per-gene selection frequencies (Suppl. Fig S1)
35_fig1_framework.py       Fig 1 composite (flowchart + four-layer framework)
37_mediation_figure.py     Mediation path diagram (Fig 3C)
38_gse104948_validation.py B1 v1 (superseded; kept for provenance)
38b_gse104948_validation_v2.py  B1 final: GSE104948 projection, direction-corrected
                           z-score, AUC 0.913 (95% CI 0.762–1.000)
39_wilson2022_donorlevel.py A3: donor-level single-cell test (Wilson 2022,
                           5 T2DM vs 6 controls; Suppl. Fig S2 / Table S9)
40_null_control_60genes.py Pool-matched null control: 200 random 60-gene sets
                           through the identical consensus pipeline
41–42_r_*.R                R replications: Table 1 survey tests, limma GSE30122
43_kpmp_donorlevel.py      Donor-level replication in the KPMP/CELLxGENE
                           biopsy-confirmed DKD atlas (53 vs 65 donors;
                           Suppl. Fig S4 / Table S13)
44_iron_mr.py              Two-sample MR: Bell 2021 iron-status instruments
                           vs FinnGen R11 diabetic nephropathy (all null)
45_iron_mr_forest.py       Fig 11: MR forest plot (iron biomarkers + urate)
46_urate_mr.py             Two-sample MR: Cho 2024 serum urate (GCST90319906,
                           149 instruments; null)
48_graphical_abstract.py   Graphical abstract (two-cohort version; v1.4.2)
charls_analysis/           CHARLS replication layer (v1.4.0):
  c01_build_baseline.py      Wave-1 (2011) baseline: diabetes definition,
                             covariates, blood-weighted sample
  c02_mortality.py           Five-source vital-status linkage (w1–w5 exit/
                             status/covars + 2013 life-history) through 2023
  c03_al_score.py            Modified AL score adapted to CHARLS biomarkers
                             (albumin unavailable → HDL substitution;
                             CRP → CRP>3 mg/L threshold component)
  c04_cox.py                 Blood-weighted Cox models (community clustering)
                             for all-cause mortality + sensitivity variants
  c05_egfr.py                Longitudinal kidney outcomes 2011→2015: eGFR
                             decline ≥30%/≥40%, incident eGFR<60, annual slope;
                             uric-acid mediation exploration
  c06_fig_charls.py          Main Fig 4 (mortality forest + kidney endpoints)
  c07_flow_s11.py            CHARLS cohort flow diagram (Suppl. Fig S11)
  c08_revision_analyses.py   Revision add-ons: AL × sex interaction,
                             MetS-adjusted kidney endpoints, uric-acid
                             mediation table, attrition composition
  c09_revision2.py           Revision-2 add-ons: component-level analysis of
                             the seven AL components (Suppl. Table S22) and
                             RCS dose–response for continuous AL
                             (Suppl. Fig. S13)
  c10_absolute_risk.py       Revision-3 add-on: g-computation adjusted
                             absolute risks for the kidney endpoints with
                             community-cluster bootstrap CIs (Suppl. Table S23)
results/                   Key result tables (mediation, stability, GSE104948,
                           Wilson 2022 donor-level, DCA model C-indices,
                           iron/urate MR, KPMP donor-level)
dl.py, tabix_http.py       Download / tabix-over-HTTP helpers
```

## Key design notes

- The 6-gene stress × ferroptosis signature (HMOX1, NFE2L2, ATF4, PER1, IGFBP6,
  AMFR) was derived by three-algorithm consensus (LASSO, SVM-RFE, random forest)
  in GSE30122 glomeruli. The identical pipeline run independently in GSE96804
  yields a non-overlapping 7-gene set (CTNNB1, EGFR, HMGB1, HSF1, JUN, PDE4B,
  ZFP36) with poorer cross-cohort discrimination — a platform-dependent
  feature-selection instability that is reported transparently in the
  manuscript (see `31_signature_evaluation.py`, `35_bootstrap_stability.py`).
- cis-MR is reported with delta-method standard errors propagating exposure
  uncertainty, instrument filtering (permutation P < 0.05 and F > 10) and
  Benjamini–Hochberg FDR across 12 tests (`33_cismr_corrected.py`). After
  filtering, no robust genetically proxied effect survives.
- The donor-level single-cell test in Wilson et al. 2022 (early-stage T2DM
  nephrectomy cortex) was null for disease-state discrimination and is
  reported as such; the identical pipeline in the KPMP/CELLxGENE
  biopsy-confirmed DKD atlas (53 vs 65 donors) was positive in both podocytes
  and proximal-tubule cells — read together, the single-cell discrimination
  is stage- and cohort-dependent (`39_wilson2022_donorlevel.py`,
  `43_kpmp_donorlevel.py`).
- Two-sample MR of systemic iron status (four biomarkers; Bell et al. 2021
  instruments) and of serum urate (Cho et al. 2024) against FinnGen R11
  diabetic nephropathy were both null, concordant with the cis-MR null:
  the iron/oxidative signal is exposure-associated, not germline-encoded
  (`44_iron_mr.py`, `46_urate_mr.py`).
- CHARLS replication (v1.4.0): the AL score was adapted to the CHARLS
  biomarker panel (HDL substituting for albumin; CRP > 3 mg/L as the
  inflammatory component). The mortality association did not replicate and is
  reported as null with plausible structural explanations (survivorship bias
  from blood-draw selection; weakened inflammatory arm); the longitudinal
  kidney endpoints replicated robustly across weighting and scoring variants
  (`charls_analysis/c03–c05`). Organ-level endpoints converge across the two
  national cohorts; the mortality endpoint does not — both are reported. An
  AL × sex interaction for mortality (P = 0.022) and MetS-adjusted kidney
  estimates are documented in `charls_analysis/c08_revision_analyses.py`.

## Environment

- Python ≥ 3.10: `pandas numpy scipy scikit-learn statsmodels lifelines matplotlib pyreadstat requests anndata h5py`
- R ≥ 4.4: `survey`, `survival`, `cmprsk`, `data.table`, `rms`, `limma` (Bioconductor)

```bash
pip install -r requirements.txt
```

## Reproducing

1. Download the source datasets from the links above into a local `data/` directory.
2. Run scripts in numeric order; each writes intermediate tables to `data/` and
   figures to `figures/`. The CHARLS layer lives under `charls_analysis/`
   (run `c01`–`c10` in order after placing CHARLS wave files in its `data/`).
3. `28_r_survey_cox.R`, `29_r_limma.R` and `32_r_sensitivity_cmprsk.R` are the
   independent R replications: point estimates match the Python pipeline
   (survey-Cox concordant; limma logFC correlation r = 1.0 vs the Python Welch
   implementation).

**Note:** scripts contain absolute paths from the authors' analysis environment;
adjust the path constants at the top of each script before running.

## Citation

If you use this code, please cite the archived release:

> Cui, D. et al. Analysis code for "Allostatic load, longitudinal kidney
> decline and ferroptosis susceptibility in diabetes: two-cohort evidence
> integrated with kidney multi-omics". Zenodo.
> https://doi.org/10.5281/zenodo.24706455

Repository: https://github.com/Cuid11/stress-ferroptosis-DKD

## License

MIT (code). Source data remain subject to their original terms of use.
