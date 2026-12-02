# R 敏感性分析（终稿口径）：S1 完整9组分AL / S2 landmark剔除前2年死亡 / S3 cmprsk复核Fine-Gray
# 协变量统一为主分析 M3：age, sex, edu, PIR, smoker, drinker, HbA1c, eGFR
options(survey.lonely.psu = "adjust")
library(survey)
library(survival)
library(cmprsk)
library(data.table)

DATA <- "D:/投稿/双热点基因/双热点基因/data"
d <- fread(file.path(DATA, "cohort_diabetes_al7.csv"))
d[, dead := fifelse(is.na(mortstat), 0L, as.integer(mortstat))]
d[, time := as.numeric(permth_exm)]
d <- d[time > 0 & !is.na(wtsaf6) & wtsaf6 > 0]
d[, female := fifelse(RIAGENDR == 2, 1, 0)]
d[, smoker := fifelse(SMQ020 == 2, 0, fifelse(SMQ020 == 1, 1, NA_real_))]
d[, drinker := NA_real_]
d[ALQ100 %in% c(1,2), drinker := fifelse(ALQ100 == 1, 1, 0)]
d[ALQ101 %in% c(1,2), drinker := fifelse(ALQ101 == 1, 1, 0)]
d[, edu := fifelse(DMDEDUC2 %in% 1:5, DMDEDUC2, NA_real_)]
d[, cvd_dead := fifelse(is.na(cvd_death), 0L, as.integer(cvd_death))]
COV_M3 <- c("RIDAGEYR", "female", "edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR")

run_al <- function(dd, alvar, label, outvar = "dead", cutoff = 3) {
  vars <- c("time", outvar, "wtsaf6", "SDMVPSU", "SDMVSTRA", alvar, COV_M3)
  cc <- dd[complete.cases(dd[, ..vars])]
  setnames(cc, alvar, "ALx")
  cc[, AL_high := as.numeric(ALx >= cutoff)]
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6,
                   data = cc, nest = TRUE)
  f <- reformulate(c("AL_high", COV_M3), response = sprintf("Surv(time, %s)", outvar))
  m <- svycoxph(f, design = des)
  ci <- summary(m)$conf.int["AL_high", ]
  pv <- summary(m)$coefficients["AL_high", "Pr(>|z|)"]
  cat(sprintf("[%s] AL>=%s vs <%s: HR=%.3f (%.3f-%.3f) p=%.4g  n=%d, events=%d\n",
              label, cutoff, cutoff, ci[1], ci[3], ci[4], pv, nrow(cc), sum(cc[[outvar]])))
}

# ---- S1: 完整 9 组分 AL ----
d9 <- d[!is.na(CREA)]
hi_cols <- c("SBP", "DBP", "TC", "TG", "BMXBMI", "CRP", "HBA1C", "CREA")
sc <- data.table(SEQN = d9$SEQN, RIAGENDR = d9$RIAGENDR)
for (v in hi_cols) {
  thr <- d9[, .(q = quantile(get(v), 0.75, na.rm = TRUE)), by = RIAGENDR]
  sc[[v]] <- d9[[v]] > thr$q[match(d9$RIAGENDR, thr$RIAGENDR)]
}
alb_thr <- d9[, .(q = quantile(ALB, 0.25, na.rm = TRUE)), by = RIAGENDR]
sc[["ALB"]] <- d9[["ALB"]] < alb_thr$q[match(d9$RIAGENDR, alb_thr$RIAGENDR)]
d9[, AL9 := rowSums(sc[, -c("SEQN", "RIAGENDR")], na.rm = FALSE)]
cat("===== S1: full 9-component AL =====\n")
cat("AL9 dist:", table(d9$AL9), "\n")
run_al(d9, "AL9", "S1 9-comp M3", cutoff = 4)

# ---- S2: landmark，剔除随访前 24 个月死亡 ----
cat("\n===== S2: exclude deaths <24 months =====\n")
d2 <- d[!(dead == 1 & time < 24)]
run_al(d2, "AL7", "S2 landmark M3")

# ---- S3: cmprsk 复核 Fine-Gray（CVD 死亡，竞争事件=非CVD死亡）----
cat("\n===== S3: Fine-Gray via cmprsk::crr (CVD death) =====\n")
vars <- c("time", "dead", "cvd_dead", "AL7", COV_M3)
cc <- d[complete.cases(d[, ..vars])]
cc[, status := fifelse(dead == 1 & cvd_dead == 1, 1,
                       fifelse(dead == 1, 2, 0))]
cc[, AL_high := as.numeric(AL7 >= 3)]
X <- as.matrix(cc[, c("AL_high", COV_M3), with = FALSE])
fg <- crr(cc$time, cc$status, X, failcode = 1, cencode = 0)
b <- fg$coef["AL_high"]
se <- sqrt(diag(fg$var))[1]
names(se) <- NULL
p_fg <- 2 * pnorm(-abs(b / se))
cat(sprintf("[S3 unweighted crr] AL>=3: sHR=%.3f (%.3f-%.3f) p=%.4g  n=%d, CVD events=%d\n",
            exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p_fg,
            nrow(cc), sum(cc$status == 1)))
# 权重归一化的加权版本（权重作为频率权的近似，SE 偏保守方向供参考）
wn <- cc$wtsaf6 / mean(cc$wtsaf6)
idx <- rep(seq_len(nrow(cc)), times = pmax(1, round(wn)))
cc2 <- cc[idx]
X2 <- as.matrix(cc2[, c("AL_high", COV_M3), with = FALSE])
fg2 <- crr(cc2$time, cc2$status, X2, failcode = 1, cencode = 0, variance = FALSE)
cat(sprintf("[S3 weight-expanded crr] AL>=3: sHR=%.3f (point est, SE not computed)\n",
            exp(fg2$coef["AL_high"])))

cat("\nDONE\n")
