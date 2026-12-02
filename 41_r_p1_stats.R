# P1 补充统计（2026-12-02 终稿复核）：
# 1) AL×DKD 交互 P（survey 加权 Cox，M3 协变量）
# 2) RCS 非线性检验（overall P / nonlinear P）
# 3) Table 1 检验方法升级：svychisq（分类）/ svyglm（连续）+ UACR 加权 median(IQR)
# 4) AL 分组(0/1/2/>=3)趋势检验
options(survey.lonely.psu = "adjust")
library(survey); library(survival); library(data.table); library(splines)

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
d[, AL_high := as.integer(AL7 >= 3)]
d[, dkd := fifelse(is.na(dkd_any), 0L, as.integer(dkd_any))]

covs <- c("RIDAGEYR","female","edu","INDFMPIR","smoker","drinker","HBA1C","eGFR")
m3vars <- c("time","dead","wtsaf6","SDMVPSU","SDMVSTRA","AL7","AL_high","dkd",covs)
dm <- d[complete.cases(d[, ..m3vars])]
cat("M3 complete cases:", nrow(dm), "events:", sum(dm$dead), "\n")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dm, nest = TRUE)

# ---- 1) AL×DKD 交互 ----
f_int <- as.formula(paste("Surv(time, dead) ~ AL_high*dkd +", paste(covs, collapse = "+")))
fit_int <- svycoxph(f_int, design = des)
ci <- summary(fit_int)$coefficients
cat(sprintf("interaction AL_high:dkd  HR=%.2f  P=%.3g\n",
            exp(ci["AL_high:dkd","coef"]), ci["AL_high:dkd","Pr(>|z|)"]))

# ---- 2) RCS 非线性（AL 连续，df=3，显式基列避免项名解析问题） ----
nsb <- ns(dm$AL7, df = 3)
dm$ns1 <- nsb[,1]; dm$ns2 <- nsb[,2]; dm$ns3 <- nsb[,3]
des_ns <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dm, nest = TRUE)
f_rcs <- as.formula(paste("Surv(time, dead) ~ ns1 + ns2 + ns3 +", paste(covs, collapse = "+")))
fit_rcs <- svycoxph(f_rcs, design = des_ns)
p_all <- regTermTest(fit_rcs, ~ns1 + ns2 + ns3)$p
p_nl  <- regTermTest(fit_rcs, ~ns2 + ns3)$p
cat(sprintf("RCS overall P=%.3g | nonlinear P=%.3g\n", p_all, p_nl))

# ---- 3) AL 分组趋势检验 ----
dm[, AL_grp := cut(AL7, c(-0.1,0.9,1.9,2.9,10), labels = c("0","1","2",">=3"))]
des2 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dm, nest = TRUE)
f_tr <- as.formula(paste("Surv(time, dead) ~ as.numeric(AL_grp) +", paste(covs, collapse = "+")))
fit_tr <- svycoxph(f_tr, design = des2)
ct <- summary(fit_tr)$coefficients
cat(sprintf("trend per AL group (0/1/2/>=3): HR=%.2f (%.2f-%.2f) P=%.3g\n",
            exp(ct[1,"coef"]), exp(ct[1,"coef"]-1.96*ct[1,"robust se"]),
            exp(ct[1,"coef"]+1.96*ct[1,"robust se"]), ct[1,"Pr(>|z|)"]))

# ---- 4) Table 1：survey 检验 + UACR median(IQR) ----
dt1 <- d  # 全分析队列（存活 vs 死亡）
dt1[, vital := factor(fifelse(dead == 1, "Decedent", "Survivor"), levels = c("Survivor","Decedent"))]
desT <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dt1, nest = TRUE)

cont <- c(Age="RIDAGEYR", BMI="BMXBMI", HbA1c="HBA1C", FPG="FPG", eGFR="eGFR",
          UACR="UACR", AL="AL7", Ferritin="FERRITIN", Iron="IRON", GGT="GGT",
          UA="UA", LDH="LDH", FollowUp="time")
cat("\n--- Table 1 continuous (svyglm P) ---\n")
for (nm in names(cont)) {
  v <- cont[[nm]]
  dd <- dt1[!is.na(get(v))]
  dd$yy <- dd[[v]]
  ds <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dd, nest = TRUE)
  p <- summary(svyglm(yy ~ vital, design = ds))$coefficients[2, 4]
  m_s <- coef(svyglm(as.formula(paste(v, "~ 1")), design = subset(ds, vital == "Survivor")))
  m_d <- coef(svyglm(as.formula(paste(v, "~ 1")), design = subset(ds, vital == "Decedent")))
  cat(sprintf("%-9s surv=%.2f dec=%.2f  P=%.3g\n", nm, m_s, m_d, p))
}
cat("\n--- UACR weighted median (IQR) ---\n")
for (lv in c("Survivor","Decedent")) {
  q <- svyquantile(~UACR, subset(desT, vital == lv), quantiles = c(0.25,0.5,0.75), ci = FALSE)
  cat(lv, sprintf("median=%.1f IQR=%.1f-%.1f\n", q$UACR[2], q$UACR[1], q$UACR[3]), "\n")
}
cat("\n--- Table 1 categorical (svychisq P) ---\n")
for (v in c("female","smoker","dkd")) {
  dd <- dt1[!is.na(get(v))]
  dd$cc <- factor(dd[[v]])
  ds <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dd, nest = TRUE)
  p <- svychisq(~cc + vital, design = ds, statistic = "Wald")$p.value
  pct <- svyby(~cc, ~vital, ds, svymean)
  cat(sprintf("%-7s P=%.3g | surv%%=%.1f dec%%=%.1f\n", v, p,
              100*pct[pct$vital=="Survivor","cc1"], 100*pct[pct$vital=="Decedent","cc1"]))
}
cat("\nDONE\n")
