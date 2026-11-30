# R 复核：NHANES 改良AL(7组分) → 死亡，survey 加权 Cox（与 Python lifelines 结果对照）
# 修正：conf.int 列本身已是 exp 尺度，直接读取不再 exp()；孤独 PSU 用 adjust
options(survey.lonely.psu = "adjust")
library(survey)
library(survival)
library(data.table)

DATA <- "D:/投稿/双热点基因/双热点基因/data"

d <- fread(file.path(DATA, "cohort_diabetes_al7.csv"))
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
d[, cvd_dead := fifelse(is.na(cvd_death), 0L, as.integer(cvd_death))]
d[, dkd := fifelse(is.na(dkd_any), 0L, as.integer(dkd_any))]

cov_m2 <- c("RIDAGEYR", "female")
cov_m3 <- c(cov_m2, "edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR")

run <- function(dd, covs, label, outvar = "dead") {
  vars <- c("time", outvar, "wtsaf6", "SDMVPSU", "SDMVSTRA", "AL7", "AL_grp", covs)
  cc <- dd[complete.cases(dd[, ..vars])]
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6,
                   data = cc, nest = TRUE)
  f1 <- reformulate(c("AL7", covs), response = sprintf("Surv(time, %s)", outvar))
  m1 <- svycoxph(f1, design = des)
  ci <- summary(m1)$conf.int["AL7", ]
  pv <- summary(m1)$coefficients["AL7", "Pr(>|z|)"]
  cat(sprintf("[%s] continuous AL7: HR=%.3f (%.3f-%.3f) p=%.4g  n=%d, events=%d\n",
              label, ci[1], ci[3], ci[4], pv, nrow(cc), sum(cc[[outvar]])))
  f2 <- reformulate(c("AL_grp", covs), response = sprintf("Surv(time, %s)", outvar))
  m2 <- svycoxph(f2, design = des)
  sm <- summary(m2)
  for (g in c("AL_grp1","AL_grp2","AL_grp>=3")) {
    if (g %in% rownames(sm$conf.int)) {
      ci <- sm$conf.int[g, ]; pv <- sm$coefficients[g, "Pr(>|z|)"]
      cat(sprintf("[%s] AL=%s vs 0: HR=%.3f (%.3f-%.3f) p=%.4g\n",
                  label, g, ci[1], ci[3], ci[4], pv))
    }
  }
}

cat("===== 全因死亡 =====\n")
run(d, character(0), "M1 crude")
run(d, cov_m2, "M2 age+sex")
run(d, cov_m3, "M3 fully adjusted")

cat("\n===== CVD 死亡（M3） =====\n")
run(d, cov_m3, "CVD M3", outvar = "cvd_dead")

cat("\n===== DKD 亚组全因死亡（M3） =====\n")
run(d[dkd == 1], cov_m3, "DKD M3")

cat("\n===== 非 DKD 亚组（对照） =====\n")
run(d[dkd == 0], cov_m3, "nonDKD M3")
