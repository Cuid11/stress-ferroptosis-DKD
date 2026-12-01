# Allostatic load × ferroptosis × diabetic kidney disease

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24706456.svg)](https://doi.org/10.5281/zenodo.24706456)

Analysis code for the manuscript:

> **Allostatic load is associated with mortality in diabetes and with a
> ferroptosis-susceptibility transcriptomic state in diabetic kidney disease:
> a multi-database integrative study**

All results are derived exclusively from publicly available, de-identified datasets.

## Data sources

| Dataset | Access | Content |
|---|---|---|
| NHANES 1999–2010 + Linked Mortality File (through 2019) | [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) | 2,011 adults with diabetes, modified 7-component allostatic load (AL) score, up to 20-yr mortality follow-up |
| GSE96804 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96804) | Glomerular microarray, 41 DKD vs 20 controls (discovery) |
| GSE30122 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30122) | Glomeruli (9 DKD / 26 controls) and tubulointerstitium (10 / 24), validation |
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
34_fig5_signature6.py      Fig 5: bidirectional ROC of the 6-gene signature
35_fig1_framework.py       Fig 1 composite (flowchart + four-layer framework)
dl.py, tabix_http.py       Download / tabix-over-HTTP helpers
```

## Key design notes

- The 6-gene stress × ferroptosis signature (HMOX1, NFE2L2, ATF4, PER1, IGFBP6,
  AMFR) was derived by three-algorithm consensus (LASSO, SVM-RFE, random forest)
  in GSE30122 glomeruli. The identical pipeline run independently in GSE96804
  yields a non-overlapping 7-gene set (CTNNB1, EGFR, HMGB1, HSF1, JUN, PDE4B,
  ZFP36) with poorer cross-cohort discrimination — a platform-dependent
  feature-selection instability that is reported transparently in the
  manuscript (see `31_signature_evaluation.py`).
- cis-MR is reported with delta-method standard errors propagating exposure
  uncertainty, instrument filtering (permutation P < 0.05 and F > 10) and
  Benjamini–Hochberg FDR across 12 tests (`33_cismr_corrected.py`). After
  filtering, no robust genetically proxied effect survives.

## Environment

- Python ≥ 3.10: `pandas numpy scipy scikit-learn statsmodels lifelines matplotlib pyreadstat requests`
- R ≥ 4.4: `survey`, `survival`, `cmprsk`, `data.table`, `limma` (Bioconductor)

```bash
pip install -r requirements.txt
```

## Reproducing

1. Download the source datasets from the links above into a local `data/` directory.
2. Run scripts in numeric order; each writes intermediate tables to `data/` and
   figures to `figures/`.
3. `28_r_survey_cox.R`, `29_r_limma.R` and `32_r_sensitivity_cmprsk.R` are the
   independent R replications: point estimates match the Python pipeline
   (survey-Cox concordant; limma logFC correlation r = 1.0 vs the Python Welch
   implementation).

**Note:** scripts contain absolute paths from the authors' analysis environment;
adjust the path constants at the top of each script before running.

## Citation

If you use this code, please cite the archived release:

> Cui, D. et al. Analysis code for "Allostatic load is associated with
> mortality in diabetes and with a ferroptosis-susceptibility transcriptomic
> state in diabetic kidney disease" (v1.0.2). Zenodo.
> https://doi.org/10.5281/zenodo.24706456

Repository: https://github.com/Cuid11/stress-ferroptosis-DKD

## License

MIT (code). Source data remain subject to their original terms of use.
