# B3: 临床效用 — survey 加权 DCA (10年全因死亡) + 列线图 + 校准曲线
# 输出: Fig10_DCA, Fig11_nomogram, Fig12_calibration + dca_net_benefit.csv + model_auc.csv
options(survey.lonely.psu = "adjust")
library(survey); library(survival); library(data.table); library(rms)

DATA <- "D:/投稿/双热点基因/双热点基因/data"
OUTD <- "D:/投稿/双热点基因/双热点基因/data/results"
FIGD <- "D:/投稿/双热点基因/双热点基因/submission_figures"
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
d[, AL_hi := as.integer(AL7 >= 3)]
d[, logUACR := log1p(UACR)]

cov_m2 <- c("RIDAGEYR", "female")
cov_m3 <- c(cov_m2, "edu", "INDFMPIR", "smoker", "drinker", "HBA1C", "eGFR")

# ---------- 10 年二分类结局 ----------
d[, died10 := as.integer(dead == 1 & time <= 120)]
d10 <- d[died10 == 1 | time >= 120]
vars <- c("died10", "wtsaf6", "SDMVPSU", "SDMVSTRA", "AL7", "AL_hi", cov_m3)
d10 <- d10[complete.cases(d10[, ..vars])]
cat("10-year analysis set: n =", nrow(d10), " events =", sum(d10$died10), "\n")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = d10, nest = TRUE)

fits <- list(
  "AL ≥ 3 alone"      = svyglm(reformulate("AL_hi", "died10"), design = des, family = quasibinomial),
  "Age + sex"        = svyglm(reformulate(cov_m2, "died10"), design = des, family = quasibinomial),
  "M3 (no AL)"       = svyglm(reformulate(cov_m3, "died10"), design = des, family = quasibinomial),
  "M3 + AL (full)"   = svyglm(reformulate(c(cov_m3, "AL7"), "died10"), design = des, family = quasibinomial)
)
phat <- sapply(fits, function(f) as.numeric(predict(f, type = "response")))
w <- weights(des, type = "sampling"); w <- w / sum(w)
y <- d10$died10

# ---------- 加权净获益 ----------
thr <- seq(0.005, 0.30, by = 0.005)
nb <- function(p) sapply(thr, function(pt) {
  flag <- p > pt
  tp <- sum(w * y * flag); fp <- sum(w * (1 - y) * flag)
  tp - fp * pt / (1 - pt)
})
nb_all <- sum(w * y) - sum(w * (1 - y)) * thr / (1 - thr)
nb_mat <- cbind(threshold = thr, treat_all = nb_all, treat_none = 0, sapply(colnames(phat), function(nm) nb(phat[, nm])))
colnames(nb_mat)[4:7] <- colnames(phat)
fwrite(as.data.table(nb_mat), file.path(OUTD, "dca_net_benefit.csv"))

png(file.path(FIGD, "Fig10_DCA_net_benefit.png"), width = 2400, height = 2000, res = 300)
par(mar = c(4.2, 4.5, 1.5, 1))
matplot(nb_mat[, 1] * 100, nb_mat[, 4:7] * 100, type = "l", lty = 1, lwd = 2,
        col = c("#E69F00", "#56B4E9", "#009E73", "#D55E00"),
        xlab = "Threshold probability of 10-year mortality (%)",
        ylab = "Net benefit (per 100 patients)", ylim = c(-2, max(nb_mat[, 4:7] * 100) * 1.15))
lines(nb_mat[, 1] * 100, nb_mat[, 2] * 100, col = "grey50", lty = 2, lwd = 1.5)
abline(h = 0, col = "black", lty = 3)
legend("topright", c(colnames(phat), "Treat all", "Treat none"),
       col = c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "grey50", "black"),
       lty = c(1, 1, 1, 1, 2, 3), lwd = 2, cex = 0.8, bty = "n")
dev.off()

# ---------- 加权 C 指数 ----------
wc <- function(p, y, w) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  o <- order(p[i0]); i0 <- i0[o]
  num <- 0; den <- 0
  for (i in i1) {
    lt <- sum(w[i0][p[i0] < p[i]]); eq <- sum(w[i0][p[i0] == p[i]])
    num <- num + w[i] * (lt + 0.5 * eq); den <- den + w[i] * sum(w[i0])
  }
  num / den
}
aucs <- data.table(model = colnames(phat), weighted_C = sapply(seq_len(ncol(phat)), function(j) wc(phat[, j], y, w)))
print(aucs)
fwrite(aucs, file.path(OUTD, "dca_model_auc.csv"))

# ---------- 列线图: Cox 预测 5/10 年死亡 ----------
dn <- d[complete.cases(d[, c("time", "dead", "RIDAGEYR", "female", "AL7", "eGFR", "logUACR", "wtsaf6")])]
dn[, w_norm := wtsaf6 / mean(wtsaf6)]
label(dn$RIDAGEYR) <- "Age (years)"
label(dn$female) <- "Female (1 = yes)"
label(dn$AL7) <- "AL score (0-7)"
label(dn$eGFR) <- "eGFR (mL/min/1.73 m2)"
label(dn$logUACR) <- "log(UACR + 1)"
dd <- datadist(dn); options(datadist = "dd")
f_cph <- cph(Surv(time, dead) ~ RIDAGEYR + female + AL7 + eGFR + logUACR,
             data = dn, weights = w_norm, x = TRUE, y = TRUE, surv = TRUE)
s60 <- survest(f_cph, times = 60)$surv[1]
s120 <- survest(f_cph, times = 120)$surv[1]
nom <- nomogram(f_cph, fun = list(function(x) 1 - s60^exp(x), function(x) 1 - s120^exp(x)),
                funlabel = c("5-year mortality risk", "10-year mortality risk"),
                fun.at = list(c(0.01, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50),
                              c(0.02, 0.05, 0.10, 0.20, 0.40, 0.60, 0.80)),
                lp = FALSE, maxscale = 100)
png(file.path(FIGD, "Fig11_nomogram.png"), width = 3000, height = 2400, res = 300)
plot(nom, xfrac = 0.3, cex.axis = 0.75, cex.var = 0.9)
dev.off()

# ---------- 校准曲线 (10 年, 十分位, 加权观测) ----------
dn[, p10 := 1 - survest(f_cph, newdata = dn, times = 120)$surv]
dn[, dec := cut(p10, quantile(p10, probs = 0:10 / 10, na.rm = TRUE), include.lowest = TRUE)]
cal <- dn[, .(pred = weighted.mean(p10, w_norm),
              obs = weighted.mean(fifelse(dead == 1 & time <= 120, 1, fifelse(time >= 120, 0, NA_real_)), w_norm, na.rm = TRUE),
              n = .N), by = dec]
fwrite(cal, file.path(OUTD, "calibration_10yr.csv"))
png(file.path(FIGD, "Fig12_calibration_10yr.png"), width = 2200, height = 2200, res = 300)
par(mar = c(4.2, 4.5, 1.5, 1))
plot(cal$pred * 100, cal$obs * 100, pch = 19, col = "#D55E00", cex = 1.2,
     xlab = "Predicted 10-year mortality (%)", ylab = "Observed 10-year mortality (%)",
     xlim = c(0, max(cal$pred, cal$obs, na.rm = TRUE) * 110),
     ylim = c(0, max(cal$pred, cal$obs, na.rm = TRUE) * 110))
abline(0, 1, col = "grey50", lty = 2)
lo <- loess(obs ~ pred, data = cal, weights = n, span = 1.2)
xs <- seq(min(cal$pred), max(cal$pred), length.out = 100)
lines(xs * 100, predict(lo, newdata = data.frame(pred = xs)) * 100, col = "#D55E00", lwd = 2)
text(cal$pred * 100, cal$obs * 100, labels = cal$n, pos = 3, cex = 0.6, col = "grey40")
dev.off()

cat("B3 done. Figures: Fig10_DCA_net_benefit.png, Fig11_nomogram.png, Fig12_calibration_10yr.png\n")
