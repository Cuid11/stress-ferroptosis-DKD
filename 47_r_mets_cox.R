# 47_r_mets_cox.R — 2026-12-10 DRCP review strengthening
# MetS sensitivity analysis: is the AL–mortality association independent of
# metabolic syndrome? Contrasts match the manuscript M3 exactly: AL groups
# 0/1/2/>=3 (reference = 0), same covariates, same fasting-subsample weights.
#   M3          : AL_grp + covariates (re-fitted inside the MetS-complete subsample)
#   M3 + MetS   : + MetS binary (ATP III; diabetes cohort = >=2 of 4 non-glucose criteria)
#   M3 + mets_n : + MetS component count (0-4, continuous)
# Also reports the binary AL_high contrast, the weighted AL x MetS cross-tabulation,
# and writes all estimates to data/results/mets_sensitivity.csv (source of Supp Table S17).
options(survey.lonely.psu = "adjust")
library(survey); library(survival); library(data.table)

DATA <- "data"
d <- fread(file.path(DATA, "cohort_diabetes_al7_mets.csv"))
d[, dead := fifelse(is.na(mortstat), 0L, as.integer(mortstat))]
d[, time := as.numeric(permth_exm)]
d <- d[time > 0 & !is.na(wtsaf6) & wtsaf6 > 0]
d[, AL_grp := cut(AL7, c(-0.1, 0.9, 1.9, 2.9, 10), labels = c("0","1","2",">=3"))]
d[, AL_grp := relevel(AL_grp, ref = "0")]
d[, female := fifelse(RIAGENDR == 2, 1, 0)]
d[, smoker := fifelse(SMQ020 == 2, 0, fifelse(SMQ020 == 1, 1, NA_real_))]
d[, drinker := NA_real_]
d[ALQ100 %in% c(1,2), drinker := fifelse(ALQ100 == 1, 1, 0)]
d[ALQ101 %in% c(1,2), drinker := fifelse(ALQ101 == 1, 1, 0)]
d[, edu := fifelse(DMDEDUC2 %in% 1:5, DMDEDUC2, NA_real_)]
d[, AL_high := as.integer(AL7 >= 3)]

covs <- c("RIDAGEYR","female","edu","INDFMPIR","smoker","drinker","HBA1C","eGFR")
m3vars <- c("time","dead","wtsaf6","SDMVPSU","SDMVSTRA","AL_grp","AL_high","mets","mets_n",covs)
dm <- d[complete.cases(d[, ..m3vars])]
cat("MetS-complete subsample:", nrow(dm), " events:", sum(dm$dead), "\n")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dm, nest = TRUE)

show_hr <- function(fit, term) {
  co <- summary(fit)$coefficients
  sprintf("%-12s HR=%.2f (%.2f-%.2f)  P=%.3g", term,
          exp(co[term,"coef"]),
          exp(co[term,"coef"]-1.96*co[term,"robust se"]),
          exp(co[term,"coef"]+1.96*co[term,"robust se"]),
          co[term,"Pr(>|z|)"])
}

# ---- M3 (AL groups, inside the MetS-complete subsample) ----
f0 <- as.formula(paste("Surv(time, dead) ~ AL_grp +", paste(covs, collapse = "+")))
fit0 <- svycoxph(f0, design = des)
cat("\n[M3 | MetS-complete subsample]\n")
for (g in c("AL_grp1","AL_grp2","AL_grp>=3")) cat("  ", show_hr(fit0, g), "\n")

# ---- M3 + MetS binary ----
f1 <- as.formula(paste("Surv(time, dead) ~ AL_grp + mets +", paste(covs, collapse = "+")))
fit1 <- svycoxph(f1, design = des)
cat("\n[M3 + MetS binary]\n")
for (g in c("AL_grp1","AL_grp2","AL_grp>=3")) cat("  ", show_hr(fit1, g), "\n")
cat("  ", show_hr(fit1, "mets"), "\n")

# ---- M3 + MetS component count ----
f2 <- as.formula(paste("Surv(time, dead) ~ AL_grp + mets_n +", paste(covs, collapse = "+")))
fit2 <- svycoxph(f2, design = des)
cat("\n[M3 + MetS component count]\n")
for (g in c("AL_grp1","AL_grp2","AL_grp>=3")) cat("  ", show_hr(fit2, g), "\n")
cat("  ", show_hr(fit2, "mets_n"), "\n")

# ---- Binary contrast AL_high (>=3 vs 0-2), with and without MetS ----
fA <- as.formula(paste("Surv(time, dead) ~ AL_high +", paste(covs, collapse = "+")))
fB <- as.formula(paste("Surv(time, dead) ~ AL_high + mets +", paste(covs, collapse = "+")))
fitA <- svycoxph(fA, design = des); fitB <- svycoxph(fB, design = des)
cat("\n[binary contrast]\n  M3        ", show_hr(fitA, "AL_high"), "\n")
cat("  M3+MetS   ", show_hr(fitB, "AL_high"), "\n")
b0 <- coef(fitA)["AL_high"]; b1 <- coef(fitB)["AL_high"]
cat(sprintf("  log-HR attenuation after MetS adjustment: %.1f%%\n", 100*(b0-b1)/b0))

# ---- Interaction: AL_high x MetS ----
f3 <- as.formula(paste("Surv(time, dead) ~ AL_high*mets +", paste(covs, collapse = "+")))
fit3 <- svycoxph(f3, design = des)
co3 <- summary(fit3)$coefficients
cat(sprintf("\n[interaction] AL_high:mets HR=%.2f P=%.3g\n",
            exp(co3["AL_high:mets","coef"]), co3["AL_high:mets","Pr(>|z|)"]))

# ---- Weighted cross-tabulation: AL x MetS overlap ----
tab <- svytable(~AL_high + mets, des)
ptab <- prop.table(tab)
cat("\nweighted proportions (AL_high rows, mets cols):\n"); print(round(ptab, 3))
cat("weighted MetS prevalence:", round(sum(ptab[, "1"]), 3), "\n")
cat("P(MetS|AL>=3):", round(ptab["1","1"]/sum(ptab["1",]), 3),
    " P(MetS|AL<3):", round(ptab["0","1"]/sum(ptab["0",]), 3), "\n")
chi <- svychisq(~AL_high + mets, des)
cat("svychisq P:", format.pval(chi$p.value, digits = 3), "\n")

# ---- Persist results: data/results/mets_sensitivity.csv (source of Supp Table S17) ----
grab <- function(fit, term, model) {
  co <- summary(fit)$coefficients
  data.table(model = model, term = term,
             HR = exp(co[term,"coef"]),
             lo = exp(co[term,"coef"]-1.96*co[term,"robust se"]),
             hi = exp(co[term,"coef"]+1.96*co[term,"robust se"]),
             P = co[term,"Pr(>|z|)"])
}
out <- rbindlist(list(
  grab(fit0, "AL_grp1", "M3"), grab(fit0, "AL_grp2", "M3"), grab(fit0, "AL_grp>=3", "M3"),
  grab(fit1, "AL_grp1", "M3+MetS_binary"), grab(fit1, "AL_grp2", "M3+MetS_binary"),
  grab(fit1, "AL_grp>=3", "M3+MetS_binary"), grab(fit1, "mets", "M3+MetS_binary"),
  grab(fit2, "AL_grp1", "M3+MetS_count"), grab(fit2, "AL_grp2", "M3+MetS_count"),
  grab(fit2, "AL_grp>=3", "M3+MetS_count"), grab(fit2, "mets_n", "M3+MetS_count"),
  grab(fitA, "AL_high", "M3_binary"), grab(fitB, "AL_high", "M3+MetS_binary_b"),
  grab(fitB, "mets", "M3+MetS_binary_b")
))
extra <- data.table(
  model = c("subsample", "interaction", "overlap", "overlap", "prevalence"),
  term  = c("n_events", "AL_high_x_mets_P", "P(MetS|AL>=3)", "P(MetS|AL<3)", "MetS_prevalence"),
  HR    = c(NA, NA, ptab["1","1"]/sum(ptab["1",]), ptab["0","1"]/sum(ptab["0",]), sum(ptab[,"1"])),
  lo    = c(nrow(dm), NA, NA, NA, NA),
  hi    = c(sum(dm$dead), NA, NA, NA, NA),
  P     = c(NA, co3["AL_high:mets","Pr(>|z|)"], NA, NA, NA))
out <- rbind(out, extra, fill = TRUE)
dir.create(file.path(DATA, "results"), showWarnings = FALSE)
fwrite(out, file.path(DATA, "results", "mets_sensitivity.csv"))
cat("\nwrote", file.path(DATA, "results", "mets_sensitivity.csv"), "\n")
