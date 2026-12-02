# A2: NHANES 内部中介分析  AL -> 铁/氧化标志物 -> 全因死亡
# 方法: survey 加权 product-of-coefficients + bootstrap 复制权重 (B=1000)
# 暴露 AL7 连续 (每 1 分), 结局全因死亡, 协变量 = M3
options(survey.lonely.psu = "adjust")
library(survey); library(survival); library(data.table)

DATA <- "D:/投稿/双热点基因/双热点基因/data"
OUT  <- "D:/投稿/双热点基因/双热点基因/data/results"
set.seed(20261201)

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

# 中介变量变换(与 table3 口径一致)
d[, logGGT := log(GGT)]; d[, logLDH := log(LDH)]; d[, logFER := log(FERRITIN)]
covs <- c("RIDAGEYR", "female", "edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR")

# 预设方向的铁死亡易感 z 分数: 低血清铁 + 高铁蛋白 + 高GGT/尿酸/LDH
z <- function(x) as.numeric(scale(x))
d[, ferro_z := rowMeans(cbind(-z(IRON), z(logGGT), z(UA), z(logLDH)), na.rm = FALSE)]  # 4-marker 复合(n≈1462)
d[, ferro_z5 := rowMeans(cbind(-z(IRON), z(logFER), z(logGGT), z(UA), z(logLDH)), na.rm = FALSE)]  # 含铁蛋白(n=289)

meds <- c("logGGT", "UA", "logLDH", "IRON", "logFER", "ferro_z", "ferro_z5")

# 逐中介在各自完整病例子集上分析(铁蛋白仅 n=649, 单独报告)
res_all <- list()
for (m in meds) {
  vars <- c("time", "dead", "wtsaf6", "SDMVPSU", "SDMVSTRA", "AL7", m, covs)
  dd <- d[complete.cases(d[, ..vars])]
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6,
                   data = dd, nest = TRUE)

  # 点估计: a 路径 (svyglm), b/c' 路径 (svycoxph), 总效应 c
  f_a <- reformulate(c("AL7", covs), response = m)
  f_b <- reformulate(c("AL7", m, covs), response = "Surv(time, dead)")
  f_c <- reformulate(c("AL7", covs), response = "Surv(time, dead)")
  fit_a <- svyglm(f_a, design = des)
  fit_b <- svycoxph(f_b, design = des)
  fit_c <- svycoxph(f_c, design = des)
  a <- coef(fit_a)["AL7"]; b <- coef(fit_b)[m]; cp <- coef(fit_b)["AL7"]; ctot <- coef(fit_c)["AL7"]
  ind <- a * b

  # bootstrap 复制权重
  rep_des <- as.svrepdesign(des, type = "bootstrap", replicates = 1000)
  theta <- function(pw, data) {
    desr <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = pw, data = data, nest = TRUE)
    ra <- coef(svyglm(f_a, design = desr))["AL7"]
    rb <- coef(svycoxph(f_b, design = desr))[m]
    rc <- coef(svycoxph(f_c, design = desr))["AL7"]
    c(indirect = ra * rb, prop = (ra * rb) / rc)
  }
  bt <- withReplicates(rep_des, theta, return.replicates = TRUE)
  ind_ci <- SE(bt)[1] * c(-1, 1) * 1.96 + ind
  prop_ci <- SE(bt)[2] * c(-1, 1) * 1.96 + (ind / ctot)
  reps <- attr(bt, "replicates")
  ind_p  <- 2 * min(mean(reps[, 1] <= 0), mean(reps[, 1] >= 0))
  prop_p <- 2 * min(mean(reps[, 2] <= 0), mean(reps[, 2] >= 0))

  res_all[[m]] <- data.table(
    mediator = m, n = nrow(dd), events = sum(dd$dead),
    a = a, a_p = summary(fit_a)$coefficients["AL7", 4],
    b = b, b_p = summary(fit_b)$coefficients[m, "Pr(>|z|)"],
    indirect = ind, ind_lo = ind_ci[1], ind_hi = ind_ci[2], ind_p = ind_p,
    prop_med = ind / ctot, prop_lo = prop_ci[1], prop_hi = prop_ci[2], prop_p = prop_p,
    total_c = ctot, direct_cp = cp)
  cat(sprintf("[%s] n=%d ev=%d  a=%.4f b=%.4f  indirect=%.4f (%.4f, %.4f) p=%.3g  prop=%.3f (%.3f, %.3f)\n",
              m, nrow(dd), sum(dd$dead), a, b, ind, ind_ci[1], ind_ci[2], ind_p,
              ind / ctot, prop_ci[1], prop_ci[2]))
}

out <- rbindlist(res_all)
fwrite(out, file.path(OUT, "mediation_al_mortality.csv"))
cat("saved:", file.path(OUT, "mediation_al_mortality.csv"), "\n")
