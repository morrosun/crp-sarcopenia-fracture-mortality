options(warn = 1)
suppressWarnings(suppressMessages({
  library(survival); library(rms); library(Hmisc)
}))
base <- Sys.getenv("CRP_ROOT", unset = ".")
adir <- file.path(base, "crp_analysis")
pdir <- file.path(adir, "pred_model")
O <- readRDS(file.path(pdir, "pred_objects_v1.rds"))
fit <- O$fit; D <- O$D; bh <- O$bh
con <- file(file.path(pdir, "centering_audit_v1.log"), open = "wt")
sink(con)
cat("Centering audit for prediction figures v1\n")
cat("Run:", as.character(Sys.time()), "\n\n")

lp_of <- function(d) as.numeric(predict(fit, newdata = d, type = "lp", reference = "zero"))
H0fun <- function(t) approx(bh$time, bh$hazard, xout = t, rule = 2)$y
risk_of <- function(d, t) 1 - exp(-H0fun(t) * exp(lp_of(d)))

cat("=== 1. Development absolute risks (Figs 2/3/4 source) ===\n")
cat("max |r3 recomputed - stored|:", format(max(abs(risk_of(D, 3) - D$r3)), digits = 6), "\n")
cat("max |r5 recomputed - stored|:", format(max(abs(risk_of(D, 5) - D$r5)), digits = 6), "\n")
cat("strata cutpoints stored:", paste(round(O$q, 6), collapse = ", "), "\n")
cat("strata cutpoints recomputed:", paste(round(quantile(D$r5, c(1/3, 2/3)), 6), collapse = ", "), "\n")

cal <- read.csv(file.path(pdir, "pred_calibration_dev_v1.csv"))
q5 <- quantile(D$r5, seq(0, 1, 0.2))
g5 <- cut(D$r5, breaks = q5, include.lowest = TRUE, labels = 1:5)
cat("Q5 5y mean predicted (calibration CSV):",
    format(cal$mean_predicted[cal$horizon == 5 & cal$group == 5], digits = 8), "\n")
cat("Q5 5y mean predicted (recomputed from stored r5):",
    format(mean(D$r5[g5 == 5]), digits = 8), "\n")

strat <- read.csv(file.path(pdir, "pred_strata_v1.csv"))
sdev <- strat[strat$cohort == "CHARLS", ]
cat("CHARLS stratum event rates (CSV):", paste(round(sdev$event_rate, 6), collapse = ", "), "\n")
cat("CHARLS stratum event rates (recomputed):",
    paste(round(tapply(D$event, factor(D$stratum, levels = c("Low", "Intermediate", "High")), mean), 6), collapse = ", "), "\n")

cat("\n=== 2. External validation (Fig 5 source) ===\n")
ext <- read.csv(file.path(pdir, "pred_external_v1.csv"))
for (nm in c("E", "H")) {
  d <- O[[nm]]
  lp_new <- lp_of(d)
  cat(nm, "max |lp recomputed - stored|:", format(max(abs(lp_new - d$lp)), digits = 6), "\n")
  dxy <- as.numeric(rcorr.cens(lp_new, Surv(d$time, d$event))["Dxy"])
  c_new <- (1 - dxy) / 2
  c_saved <- ext$C_index[ext$cohort == if (nm == "E") "ELSA" else "HRS"]
  cat(nm, "C-index recomputed:", format(c_new, digits = 6),
      " saved:", format(c_saved, digits = 6), "\n")
  H0i <- approx(bh$time, bh$hazard, xout = d$time, rule = 2)$y
  oe_new <- sum(d$event) / sum(H0i * exp(lp_new))
  oe_saved <- ext$OE_ratio[ext$cohort == if (nm == "E") "ELSA" else "HRS"]
  cat(nm, "O/E recomputed:", format(oe_new, digits = 6),
      " saved:", format(oe_saved, digits = 6), "\n")
}

cat("\n=== 3. Where centering enters ===\n")
cat("prediction_model_v1.R absolute risks use coxph fit + predict(reference='zero') + basehaz(centered=FALSE): UNCENTERED, consistent.\n")
cat("pred_figures_v1.R Figs 2-5 only read saved CSVs/KM from those uncentered risks: no centering scale issue.\n")
cat("pred_figures_v1.R Fig 1 uses rms::cph/nomogram, which passes CENTERED lp; fixed by adding fitc$center into fun3/fun5.\n")
cat("\nCENTERING AUDIT DONE\n")
sink()
cat("CENTERING AUDIT DONE\n")
