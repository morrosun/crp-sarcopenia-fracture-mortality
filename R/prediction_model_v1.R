options(warn=1)
suppressWarnings(suppressMessages({
  library(survival); library(rms); library(Hmisc); library(ggplot2); library(patchwork)
}))
base <- Sys.getenv("CRP_ROOT", unset = ".")
adir <- file.path(base,"crp_analysis")
pdir <- file.path(adir,"pred_model"); dir.create(pdir,recursive=TRUE,showWarnings=FALSE)
logcon <- file(file.path(pdir,"prediction_model_v1_log.txt"),open="wt"); sink(logcon)
cat("Prediction model v1 - composite endpoint (hip fracture or death)\n")
cat("Run:",as.character(Sys.time()),"\n")
cat("Model: compact 5-predictor (age, male, baseline logCRP, delta logCRP, sarcopenia)\n")
cat("Development: CHARLS (v9 analytic); External: ELSA, HRS (v9 analytic).\n")
cat("Horizons: 3y and 5y absolute risk (CHARLS); cross-cohort validation via C-index/calibration slope (time-point independent).\n\n")

readc <- function(p) read.csv(file.path(adir,p),stringsAsFactors=FALSE,check.names=FALSE)
dev <- readc("out_v9/analytic_data_v9.csv")
els <- readc("out_elsa_v9/elsa_analytic_v9.csv")
hrs <- readc("out_hrs_v9/hrs_analytic_v9.csv")
cat("Rows loaded: CHARLS",nrow(dev)," ELSA",nrow(els)," HRS",nrow(hrs),"\n")

# harmonize baseline logCRP and delta across cohorts
dev$logc0 <- dev$log_crp11;      dev$dl <- dev$delta_log_crp
els$logc0 <- log(els$crp2);      els$dl <- els$delta
hrs$logc0 <- log(hrs$crp2006);   hrs$dl <- hrs$delta

mk <- function(d,agecol,timecol,evcol){
  z <- data.frame(age=as.numeric(d[[agecol]]), male=as.integer(d$male),
                  logc0=as.numeric(d$logc0), dl=as.numeric(d$dl),
                  sarc=as.integer(d$sarc), time=as.numeric(d[[timecol]]),
                  event=as.integer(d[[evcol]]))
  z[complete.cases(z),]
}
D <- mk(dev,"age15","time_comp","event_comp")
E <- mk(els,"age08","event_t","event")
H <- mk(hrs,"age10","event_t","event")
cat("Harmonized analytic sets: CHARLS",nrow(D),"events",sum(D$event),
    "| ELSA",nrow(E),"events",sum(E$event),
    "| HRS",nrow(H),"events",sum(H$event),"\n\n")

## ---------- 1. Development model (CHARLS) -----------------------------
dd <- datadist(D); options(datadist="dd")
fml <- Surv(time,event) ~ age + male + logc0 + dl + sarc
fit  <- coxph(fml, data=D, ties="efron")
fitc <- cph(fml, data=D, x=TRUE, y=TRUE, surv=TRUE, time.inc=1)  # for validate + nomogram

co <- summary(fit)$coefficients
ci <- confint(fit)
tab_coef <- data.frame(term=rownames(co), beta=co[,1], HR=exp(co[,1]),
                       lower=exp(ci[,1]), upper=exp(ci[,2]), p=co[,5],
                       row.names=NULL)
write.csv(tab_coef,file.path(pdir,"pred_coefficients_v1.csv"),row.names=FALSE)
cat("=== Development coefficients ===\n"); print(tab_coef)

# baseline cumulative hazard (centered=FALSE -> covariates=0)
bh <- basehaz(fit, centered=FALSE)
H0fun <- function(t) approx(bh$time,bh$hazard,xout=t,rule=2)$y
cat("Baseline cumulative hazard H0(3)=",round(H0fun(3),4),
    " H0(5)=",round(H0fun(5),4),"\n")

lp_of <- function(d) as.numeric(predict(fit,newdata=d,type="lp",reference="zero"))
risk_of <- function(d,t) 1 - exp(-H0fun(t)*exp(lp_of(d)))
D$lp <- lp_of(D); D$r3 <- risk_of(D,3); D$r5 <- risk_of(D,5)

cdev <- as.numeric(concordance(fit)$concordance)
cat("Development C-index (apparent):",round(cdev,4),"\n")

## ---------- 2. Bootstrap internal validation (rms) --------------------
cat("\n=== Bootstrap internal validation (B=300) ===\n")
v <- validate(fitc, B=300, dxy=TRUE)
print(v)
dxy_i <- v["Dxy","index.orig"]; dxy_o <- v["Dxy","optimism"]
sl_i <- v["Slope","index.orig"]; sl_o <- v["Slope","optimism"]
cat("Absolute risk range: 3y",round(range(D$r3),4)," 5y",round(range(D$r5),4),
    "; median 5y=",round(median(D$r5),4),"\n")
perf_dev <- data.frame(
  metric=c("C-index apparent","C-index optimism-corrected",
           "Calibration slope apparent","Calibration slope optimism-corrected",
           "Dxy apparent","Dxy optimism"),
  value=c((dxy_i+1)/2, (dxy_i-dxy_o+1)/2, sl_i, sl_i-sl_o, dxy_i, dxy_o))
write.csv(perf_dev,file.path(pdir,"pred_perf_dev_v1.csv"),row.names=FALSE)

## ---------- 3. Discrimination ------------------------------------------
# Event times are discrete (3y/5y waves), so time-dependent ROC is unstable;
# Harrell C-index (apparent + bootstrap-corrected) is the primary discrimination measure.
auc_dev <- data.frame(cohort="CHARLS",metric="C-index",
                      apparent=(dxy_i+1)/2,
                      optimism_corrected=(dxy_i-dxy_o+1)/2)
cat("\n=== Discrimination (C-index; discrete event times preclude stable time-ROC) ===\n")
print(auc_dev)

## ---------- 4. Calibration curves (dev, 3y and 5y) ---------------------
cal_fun <- function(d,riskcol,tm){
  rq <- quantile(d[[riskcol]],seq(0,1,0.2))
  g <- cut(d[[riskcol]],breaks=rq,include.lowest=TRUE,labels=1:5)
  do.call(rbind,lapply(1:5,function(i){
    s <- d[g==i,]
    km <- survfit(Surv(time,event)~1,data=s)
    ss <- summary(km,times=tm)
    act <- if(!is.null(ss$surv) && length(ss$surv)>=1) 1-ss$surv[length(ss$surv)] else NA
    data.frame(group=i,n=nrow(s),events=sum(s$event),
               mean_predicted=mean(s[[riskcol]]),observed=act)
  }))
}
cal3 <- cal_fun(D,"r3",3); cal5 <- cal_fun(D,"r5",5)
cal3$horizon<-3; cal5$horizon<-5
cal_dev <- rbind(cal3,cal5)
write.csv(cal_dev,file.path(pdir,"pred_calibration_dev_v1.csv"),row.names=FALSE)
cat("\n=== Calibration (development) ===\n"); print(cal_dev)

## ---------- 5. Decision curve analysis (dev, 3y and 5y) ---------------
dca_fun <- function(d,riskcol,tm){
  thr <- seq(0.01,0.50,0.01)
  ev <- as.integer(d$event==1 & d$time<=tm)  # binary event within horizon (simplified for censoring)
  prev <- mean(ev); n <- nrow(d)
  do.call(rbind,lapply(thr,function(pt){
    pr <- as.integer(d[[riskcol]]>=pt)
    TP <- sum(pr==1 & ev==1); FP <- sum(pr==1 & ev==0)
    nb <- TP/n - FP/n*(pt/(1-pt))
    nb_all <- prev - (1-prev)*(pt/(1-pt))
    data.frame(threshold=pt,nb_model=nb,nb_all=nb_all,nb_none=0)
  }))
}
dca3 <- dca_fun(D,"r3",3); dca3$horizon<-3
dca5 <- dca_fun(D,"r5",5); dca5$horizon<-5
dca <- rbind(dca3,dca5)
write.csv(dca,file.path(pdir,"pred_dca_v1.csv"),row.names=FALSE)
cat("\n=== DCA saved (thresholds 0.01-0.50) ===\n")

## ---------- 6. External validation (ELSA, HRS) ------------------------
ext_fun <- function(d,name){
  d$lp <- lp_of(d)
  d$r3 <- risk_of(d,3); d$r5 <- risk_of(d,5)
  # C-index with FIXED CHARLS coefficients (do not refit) via Somers' Dxy.
  # rcorr.cens(x,Surv) is oriented to survival (higher x = longer life);
  # for risk scores the Cox C-index = (1 - Dxy)/2.
  dxy <- as.numeric(rcorr.cens(d$lp,Surv(d$time,d$event))["Dxy"])
  cx <- (1-dxy)/2
  # calibration slope: refit lp as sole covariate (slope ~1 = good)
  ms <- coxph(Surv(time,event)~lp,data=d)
  slope <- unname(coef(ms))
  # calibration-in-large: observed vs expected events (log ratio)
  H0i <- approx(bh$time,bh$hazard,xout=d$time,rule=2)$y
  exp_ev <- sum(H0i*exp(d$lp)); obs_ev <- sum(d$event)
  cil_ratio <- obs_ev/exp_ev; cil_log <- log(cil_ratio)
  cat(sprintf("  %s: observed=%d expected=%.1f O/E=%.3f\n",name,obs_ev,exp_ev,cil_ratio))
  list(summary=data.frame(cohort=name,n=nrow(d),events=obs_ev,
                          C_index=cx,calibration_slope=slope,
                          OE_ratio=cil_ratio,calibration_in_large_log=cil_log),data=d)
}
Ev <- ext_fun(E,"ELSA"); Hv <- ext_fun(H,"HRS")
ext_tab <- rbind(Ev$summary,Hv$summary)
write.csv(ext_tab,file.path(pdir,"pred_external_v1.csv"),row.names=FALSE)
cat("\n=== External validation ===\n"); print(ext_tab)
cat("Note: ELSA/HRS followed to 4y; 5y absolute risk not estimable.\n")
cat("calibration_in_large>0 => observed events exceed model expectation.\n")

## ---------- 7. Risk stratification (tertiles of 5y risk) --------------
q <- quantile(D$r5,c(1/3,2/3))
stratfun <- function(d) cut(d$r5,breaks=c(-Inf,q,Inf),
                            labels=c("Low","Intermediate","High"),include.lowest=TRUE)
D$stratum <- stratfun(D); Ev$data$stratum <- stratfun(Ev$data); Hv$data$stratum <- stratfun(Hv$data)

strat_row <- function(d,name){
  do.call(rbind,lapply(c("Low","Intermediate","High"),function(s){
    z <- d[d$stratum==s,]
    data.frame(cohort=name,stratum=s,n=nrow(z),events=sum(z$event),
               event_rate=sum(z$event)/nrow(z))
  }))
}
strat_tab <- rbind(strat_row(D,"CHARLS"),strat_row(Ev$data,"ELSA"),strat_row(Hv$data,"HRS"))
write.csv(strat_tab,file.path(pdir,"pred_strata_v1.csv"),row.names=FALSE)
cat("\n=== Risk strata (tertiles of CHARLS 5y risk) ===\n"); print(strat_tab)

km <- survfit(Surv(time,event)~stratum,data=D)
sd <- survdiff(Surv(time,event)~stratum,data=D)
lr_p <- 1-pchisq(sd$chisq,df=length(sd$n)-1)
cat("Development strata log-rank p=",format(lr_p,digits=3),"\n")

## ---------- 8. Compact vs extended model (dev only) -------------------
Fe <- data.frame(age=dev$age15,male=dev$male,logc0=dev$log_crp11,dl=dev$delta_log_crp,
                 sarc=dev$sarc,bmi=dev$bmi15,smoke=dev$smoke15,drink=dev$drink15,
                 srh=dev$srh15,hibp=dev$hibp15,diab=dev$diab15,
                 time=dev$time_comp,event=dev$event_comp)
Fe <- Fe[complete.cases(Fe),]
f_comp <- coxph(Surv(time,event)~age+male+logc0+dl+sarc,data=Fe,ties="efron")
f_ext  <- coxph(Surv(time,event)~.,data=Fe,ties="efron")
cmp <- data.frame(model=c("compact 5-predictor","extended 11-predictor"),
                  n=c(nrow(Fe),nrow(Fe)),events=c(sum(Fe$event),sum(Fe$event)),
                  C_index=c(as.numeric(concordance(f_comp)$concordance),
                            as.numeric(concordance(f_ext)$concordance)))
write.csv(cmp,file.path(pdir,"pred_compact_vs_extended_v1.csv"),row.names=FALSE)
cat("\n=== Compact vs extended model (development) ===\n"); print(cmp)

## ---------- save objects for plotting ---------------------------------
saveRDS(list(fit=fit,fitc=fitc,D=D,E=Ev$data,H=Hv$data,bh=bh,q=q,lr_p=lr_p),
        file.path(pdir,"pred_objects_v1.rds"))
cat("\nObjects saved for plotting.\n")
cat("PREDICTION MODEL V1 DONE\n")
sink()
