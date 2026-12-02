options(survey.lonely.psu = "adjust")
library(survey); library(data.table)
d <- fread("D:/投稿/双热点基因/双热点基因/data/cohort_diabetes_al7.csv")
d[, dead := fifelse(is.na(mortstat), 0L, as.integer(mortstat))]
d[, time := as.numeric(permth_exm)]
d <- d[time > 0 & !is.na(wtsaf6) & wtsaf6 > 0]
d[, vital := factor(fifelse(dead == 1, "Decedent", "Survivor"), levels = c("Survivor","Decedent"))]
dd <- d[!is.na(dkd_uacr)]
dd$cc <- factor(dd$dkd_uacr)
ds <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wtsaf6, data = dd, nest = TRUE)
p <- svychisq(~cc + vital, design = ds, statistic = "Wald")$p.value
pct <- svyby(~cc, ~vital, ds, svymean)
cat(sprintf("dkd_uacr P=%.3g | surv%%=%.1f dec%%=%.1f | n_surv=%d n_dec=%d\n", p,
            100*pct[pct$vital=="Survivor","cc1"], 100*pct[pct$vital=="Decedent","cc1"],
            sum(dd$dead==0), sum(dd$dead==1)))
cat("dkd_uacr n total:", sum(dd$dkd_uacr==1), "\n")
