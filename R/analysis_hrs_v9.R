options(warn=1)
suppressWarnings(suppressMessages({library(survival);library(ggplot2);library(haven)}))
base <- Sys.getenv("CRP_ROOT", unset = ".")  # portable: override with CRP_ROOT
pdir <- file.path(base,"_probe_data")
outdir <- file.path(base,"crp_analysis","out_hrs_v9"); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
logcon <- file(file.path(outdir,"hrs_v9_log.txt"),open="wt"); sink(logcon)
cat("HRS external validation (v9, new-definition re-run):",as.character(Sys.time()),"\n")
cat("N1 fix: missing grip or self-reported mobility results are treated as unknown, not as normal.\n")
cat("Design: CRP change 2006->2010 (KCRP_ADJ/MCRP_ADJ); sarcopenia at 2010;",
    "composite = hip fracture or death, followed to 2014.\n\n")

## biomarker CRP (HHID + PN -> hhidpn)
getcrp <- function(y,var){
  x <- read_dta(file.path(pdir,sprintf("hrs_bio%d.dta",y)),col_select=c(HHID,PN,all_of(var)))
  x$HHID<-as.character(x$HHID); x$PN<-as.character(x$PN)
  x$hhidpn <- as.integer(paste0(x$HHID,x$PN))
  d <- data.frame(hhidpn=x$hhidpn, crp=as.numeric(x[[var]]))
  names(d)[2]<-paste0("crp",y)
  d
}
b06 <- getcrp(2006,"KCRP_ADJ"); b10 <- getcrp(2010,"MCRP_ADJ")
cat("CRP2006 n=",sum(!is.na(b06$crp2006))," CRP2010 n=",sum(!is.na(b10$crp2010)),
    " both=",nrow(merge(b06,b10,by="hhidpn")),"\n")

## main RData
e<-new.env();load(file.path(pdir,"hrs.RData"),envir=e);hr<-as.data.frame(e$hrs)
for(nm in names(hr)){if(inherits(hr[[nm]],"haven_labelled")){x<-hr[[nm]];attributes(x)<-NULL;hr[[nm]]<-x}}
hr$hhidpn<-as.integer(hr$hhidpn)
cat("HRS dim:",paste(dim(hr),collapse="x")," waves:",paste(range(hr$wave),collapse=".."),"\n")
# map wave->year: wave5=2000 ... wave15=2020 => year = 2*wave+1990
hr$year <- 2*hr$wave+1990
cat("year range:",paste(range(hr$year),collapse=".."),"\n")

gw <- function(yr,cols,nn){x<-hr[hr$year==yr,cols];names(x)<-nn;x}
# 2006 baseline (wave8)
w06 <- gw(2006,c("hhidpn","ragey_e","ragender","raedyrs","bmi","mweight","height","smokev","drink","shlt","hibpe","diabe","arthre","stroke","adl6a","cogtot","fall","hipe"),
          c("ID","age06","female06","edu06","bmi06","wt06","ht06","smoke06","drink06","srh06","hibp06","diab06","arth06","stroke06","adl06","cog06","fall06","hip06"))
# 2010 (wave10): sarcopenia components (HRS has lgrip/rgrip, no timed chair stand)
w10 <- gw(2010,c("hhidpn","ragey_e","ragender","raedyrs","bmi","mweight","height","lgrip","rgrip","chaira","walkcomp","walkra",
                 "smokev","drink","shlt","hibpe","diabe","arthre","stroke","adl6a","cogtot","fall","hipe"),
          c("ID","age10","female10","edu10","bmi10","wt10","ht10","lgrip10","rgrip10","chairdiff10","walkcomp10","walkdiff10",
            "smoke10","drink10","srh10","hibp10","diab10","arth10","stroke10","adl10","cog10","fall10","hip10"))
# 2014 (wave12): outcome
w14 <- gw(2014,c("hhidpn","hipe","fall"),c("ID","hip14","fall14"))
cat("wave rows 2006/2010/2014:",nrow(w06),nrow(w10),nrow(w14),"\n")

## death dates from RAND
dd <- read.csv(file.path(pdir,"hrs_death.csv"),stringsAsFactors=FALSE)
names(dd)[1]<-"ID"; dd$ID<-as.integer(dd$ID)
dcols <- grep("dtimtdth",names(dd),value=TRUE)
cat("death cols:",paste(dcols,collapse=", "),"\n")
# dtimtdth is SAS date: year-month-day compressed; here numeric like 20101231? inspect
for(v in head(dcols,3)){
  x<-dd[[v]]; cat(v,": n nonNA=",sum(!is.na(x)&x>0,na.rm=TRUE)," example=",paste(head(unique(x[x>0]),5),collapse=","),"\n")
}
# dtimtdth = month of death; dage_y = age at death. Death year = birth year + age at death
dag <- read.csv(file.path(pdir,"hrs_dage.csv"),stringsAsFactors=FALSE)
names(dag)[1]<-"ID"; dag$ID<-as.integer(dag$ID)
# birth year from RData (person-level)
byr <- tapply(hr$rabyear,hr$hhidpn,function(x){x<-x[!is.na(x)];if(length(x))x[1] else NA})
dag$byr <- as.integer(byr[match(dag$ID,names(byr))])
acols <- grep("dage_y",names(dag),value=TRUE)
dage <- rep(NA_integer_,nrow(dag))
for(v in acols){x<-as.numeric(dag[[v]]);ok<-!is.na(x)&x>0&x<120;yy<-dag$byr+x;yy[yy<1900|yy>2030]<-NA;dage<-ifelse(ok&!is.na(yy)&is.na(dage),yy,dage)}
dag$dyear <- dage
cat("deaths with derived year:",sum(!is.na(dag$dyear))," range=",paste(range(dag$dyear,na.rm=TRUE),collapse=".."),"\n")
dd <- dag[,c("ID","dyear")]; dd$death<-1

## merge
d <- merge(b06,b10,by="hhidpn",all=TRUE); names(d)[1]<-"ID"
d <- merge(d,w06,by="ID",all.x=TRUE); d<-merge(d,w10,by="ID",all.x=TRUE); d<-merge(d,w14,by="ID",all.x=TRUE)
d <- merge(d,dd,by="ID",all.x=TRUE); d$death[is.na(d$death)]<-0
cat("Merged:",nrow(d),"\n")
d <- d[!is.na(d$crp2006)&!is.na(d$crp2010),]
d$crp2006[d$crp2006<=0]<-NA; d$crp2010[d$crp2010<=0]<-NA
d<-d[!is.na(d$crp2006)&!is.na(d$crp2010),]
cat("Both CRP valid:",nrow(d),"\n")
# exclude prior hip fracture: HRS codebook hipe = "ever had a hip fracture" (1=yes, 0=no);
# 2006->2010 shows no 1->0 reversal, confirming an "ever" variable (codebook audit 2026-12-11).
d<-d[is.na(d$hip06)|d$hip06==0,]; d<-d[is.na(d$hip10)|d$hip10==0,]
cat("After excluding prior hip:",nrow(d),"\n")

# gender coding (use max of both hands)
d$grip10 <- pmax(d$lgrip10, d$rgrip10, na.rm=TRUE)
d$grip10[!is.finite(d$grip10)] <- NA
# Issue 3 fix: HRS ragender-derived field (named female10) is 1=MALE, 0=FEMALE.
# Verified by grip median: code1=40 (higher, male) vs code0=24.5 (lower, female).
stopifnot(all(unique(d$female10) %in% c(0, 1, NA)))
d$male<-as.integer(d$female10==1);d$female<-1-d$male

# height: HRS height in meters (per handbook). wt may be mweight
d$wt10[d$wt10<30|d$wt10>180]<-NA; d$ht10[d$ht10<1.2|d$ht10>2.1]<-NA
d$asm<-0.193*d$wt10 + 0.107*(d$ht10*100) - 4.157*ifelse(d$male==1,1,2) - 0.037*d$age10 - 2.631
d$asmi<-d$asm/(d$ht10^2)
cutm<-quantile(d$asmi[d$male==1],0.2,na.rm=TRUE);cutf<-quantile(d$asmi[d$male==0],0.2,na.rm=TRUE)
cat("ASMI cutoffs male=",round(cutm,2)," female=",round(cutf,2),"\n")
cutmass<-ifelse(d$male==1,cutm,cutf)
d$low_mass<-!is.na(d$asmi)&d$asmi<cutmass
cutg<-ifelse(d$male==1,27,16)
d$low_grip<-ifelse(!is.na(d$grip10),d$grip10<cutg,NA)
# HRS uses self-reported difficulty (chaira/walkra=1 indicates difficulty) as performance proxy
# N1 fix: low performance only if difficulty is present; absent if both proxies are explicitly 0; otherwise unknown
perf_pos<-(!is.na(d$chairdiff10)&d$chairdiff10==1)|(!is.na(d$walkdiff10)&d$walkdiff10==1)
perf_neg<-!is.na(d$chairdiff10)&d$chairdiff10==0&!is.na(d$walkdiff10)&d$walkdiff10==0
d$low_perf<-NA; d$low_perf[perf_pos]<-TRUE; d$low_perf[perf_neg]<-FALSE
d$low_sp<-ifelse(d$low_grip %in% TRUE|d$low_perf %in% TRUE,TRUE,
                 ifelse(!is.na(d$low_grip)&!is.na(d$low_perf)&d$low_grip==FALSE&d$low_perf==FALSE,FALSE,NA))
ok<-!is.na(d$asmi)&!is.na(d$low_sp)
d$sarc<-NA_integer_;d$sarc[ok]<-as.integer(d$low_mass[ok]&d$low_sp[ok])
cat("Low mass:",sum(d$low_mass,na.rm=TRUE)," sarcopenia:",sum(d$sarc==1,na.rm=TRUE),"\n")

# CRP change
d$log06<-log(d$crp2006);d$log10<-log(d$crp2010);d$delta<-d$log10-d$log06
lo6<-d$crp2006<3;lo10<-d$crp2010<3
d$pattern<-factor(ifelse(lo6&lo10,"Low-low",ifelse(lo6&!lo10,"Low-high",ifelse(!lo6&lo10,"High-low","High-high"))),
                  levels=c("Low-low","Low-high","High-low","High-high"))
cat("CRP pattern:\n");print(table(d$pattern,useNA="ifany"))

# composite outcome: hip incident 2010->2014 OR death 2010-2014
d$hip_ev<-as.integer(!is.na(d$hip14)&d$hip14==1)
d$death_fu<-as.integer(!is.na(d$dyear)&d$dyear>2010&d$dyear<=2014)
d$event<-as.integer(d$hip_ev==1|d$death_fu==1)
d$time<-4
dt<-ifelse(d$death_fu==1,2,NA)
d$event_t<-suppressWarnings(pmin(d$time,dt,na.rm=TRUE));d$event_t[is.infinite(d$event_t)]<-NA
d$event_t[is.na(d$event_t)]<-4
cat("Follow-up n=",sum(!is.na(d$event_t))," events=",sum(d$event,na.rm=TRUE),
    " hip=",sum(d$hip_ev,na.rm=TRUE)," death=",sum(d$death_fu,na.rm=TRUE),"\n")

need<-c("event_t","event","log06","delta","log10","age10","male","edu10","wt10","smoke10","drink10","srh10",
        "hibp10","diab10","arth10","stroke10","adl10","cog10","fall10","sarc","pattern")
dc<-d[complete.cases(d[,need]),]
cat("Complete cases:",nrow(dc)," events:",sum(dc$event),"\n")
if(nrow(dc)>50&&sum(dc$event)>10){
  cf<-"age10 + male + edu10 + wt10 + smoke10 + drink10 + srh10 + hibp10 + diab10 + arth10 + stroke10 + adl10 + cog10 + fall10"
  xhr<-function(m,label){co<-tryCatch(summary(m)$coefficients,error=function(e)NULL)
    if(is.null(co)||is.null(dim(co))||nrow(co)<1)return(data.frame(model=label,term="none",HR=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_))
    data.frame(model=label,term=rownames(co),HR=exp(co[,"coef"]),lower=exp(co[,"coef"]-1.96*co[,"se(coef)"]),
               upper=exp(co[,"coef"]+1.96*co[,"se(coef)"]),p=co[,"Pr(>|z|)"])}
  f1<-paste0("Surv(event_t,event)~log06+delta+sarc+",cf)
  m1<-coxph(as.formula(f1),dc,ties="efron");cat("\nM1:\n");print(summary(m1))
  f2<-paste0("Surv(event_t,event)~pattern+sarc+",cf)
  m2<-coxph(as.formula(f2),dc,ties="efron");cat("\nM2:\n");print(summary(m2))
  f3<-paste0("Surv(event_t,event)~pattern*sarc+",cf)
  m3<-coxph(as.formula(f3),dc,ties="efron");cat("\nM3 interaction:\n");print(summary(m3))
  rt<-rbind(xhr(m1,"M1"),xhr(m2,"M2"),xhr(m3,"M3"))
  write.csv(rt,file.path(outdir,"hrs_cox_v9.csv"),row.names=FALSE)

## ---- N2: 3-df likelihood-ratio test for the interaction ----
cat("\n=== N2 LRT M2 vs M3 (3 df) ===\n")
lrt23 <- anova(m2, m3); print(lrt23)
lr23 <- as.data.frame(lrt23)
if(nrow(lr23) > 1){
  rr <- lr23[nrow(lr23), ]; dn <- names(lr23)
  dfn <- dn[grepl("^Df$|^df$", dn)]; cfn <- dn[grepl("Chisq", dn)]; pfn <- dn[grepl("^Pr", dn)]
  if(length(cfn) && length(pfn)){
    write.csv(data.frame(comparison="M3 vs M2",
              df=if(length(dfn)) rr[[dfn[1]]] else NA,
              chisq=rr[[cfn[1]]], p=rr[[pfn[1]]]),
              file.path(outdir,"hrs_lrt_interaction_v9.csv"), row.names=FALSE)
  }
}

## ---- N5: proportional-hazards diagnostics ----
zph_fun <- function(m,label){
  z <- tryCatch(cox.zph(m, transform="rank"), error=function(e) NULL)
  if(is.null(z)){ cat("\nN5 cox.zph failed for ",label,"\n",sep=""); return(invisible(NULL)) }
  cat("\n=== N5 cox.zph ",label," ===\n",sep=""); print(z)
  tb <- z$table; cn <- colnames(tb)
  cat("zph columns:",paste(cn,collapse=","),"\n")
  rho <- if("rho" %in% cn) tb[,"rho"] else tb[,1]
  chi <- if("chisq" %in% cn) tb[,"chisq"] else tb[,2]
  pv  <- if("p" %in% cn) tb[,"p"] else tb[,3]
  write.csv(data.frame(model=label, term=rownames(tb), rho=rho,
                       chisq=chi, p=pv, stringsAsFactors=FALSE),
            file.path(outdir,paste0("table_zph_",label,"_v9.csv")), row.names=FALSE)
}
zph_fun(m1,"M1"); zph_fun(m3,"M3")

  ## ---- N7: death-window lower bound sensitivity (>=2010 instead of >2010) ----
  death_alt <- as.integer(!is.na(d$dyear)&d$dyear>=2010&d$dyear<=2014)
  ev_alt <- as.integer(d$hip_ev==1|death_alt==1)
  dt_alt <- ifelse(death_alt==1,2,NA)
  et_alt <- suppressWarnings(pmin(d$time,dt_alt,na.rm=TRUE)); et_alt[is.infinite(et_alt)]<-NA
  et_alt[is.na(et_alt)] <- d$time[is.na(et_alt)]
  d$ev_alt <- ev_alt; d$et_alt <- et_alt
  cat("\n=== N7 death-window sensitivity ===\n")
  cat("deaths >2010:",sum(d$death_fu,na.rm=TRUE)," deaths >=2010:",sum(death_alt,na.rm=TRUE),
      " composite events main:",sum(d$event,na.rm=TRUE)," alt:",sum(ev_alt,na.rm=TRUE),"\n",sep="")
  need_alt <- c("et_alt","ev_alt","log06","delta","log10","age10","male","edu10","wt10",
                "smoke10","drink10","srh10","hibp10","diab10","arth10","stroke10","adl10","cog10","fall10","sarc","pattern")
  dca <- d[complete.cases(d[,need_alt]),]
  cat("N7 complete cases: main=",nrow(dc)," events=",sum(dc$event),
      " alt=",nrow(dca)," events=",sum(dca$event),"\n",sep="")
  f1alt <- paste0("Surv(et_alt,ev_alt)~log06+delta+sarc+",cf)
  f3alt <- paste0("Surv(et_alt,ev_alt)~pattern*sarc+",cf)
  m1alt <- coxph(as.formula(f1alt),dca,ties="efron")
  m3alt <- coxph(as.formula(f3alt),dca,ties="efron")
  cat("\n=== N7 death-window M1 (dyear>=2010) ===\n"); print(summary(m1alt))
  cat("\n=== N7 death-window M3 (dyear>=2010) ===\n"); print(summary(m3alt))
  write.csv(rbind(xhr(m1alt,"N7 dyear>=2010 M1"),xhr(m3alt,"N7 dyear>=2010 M3")),
            file.path(outdir,"hrs_cox_death_window_v9.csv"),row.names=FALSE)
  # --- Issue 5 sensitivity: AWGS fixed ASMI cutoffs (men 7.05, women 5.63) ---
  dc$low_mass_awgs<-!is.na(dc$asmi)&dc$asmi<ifelse(dc$male==1,7.05,5.63)
  dc$sarc_awgs<-as.integer(dc$low_mass_awgs&dc$low_sp)
  cat("\nSens AWGS fixed cutoffs: low mass=",sum(dc$low_mass_awgs,na.rm=TRUE),
      " sarc=",sum(dc$sarc_awgs==1,na.rm=TRUE),"\n")
  f1a<-paste0("Surv(event_t,event)~log06+delta+sarc_awgs+",cf)
  m1a<-coxph(as.formula(f1a),dc,ties="efron");cat("\nAWGS-sens M1:\n");print(summary(m1a))
  f3a<-paste0("Surv(event_t,event)~pattern*sarc_awgs+",cf)
  m3a<-coxph(as.formula(f3a),dc,ties="efron");cat("\nAWGS-sens M3 interaction:\n");print(summary(m3a))
  rta<-rbind(xhr(m1a,"Sens AWGS M1"),xhr(m3a,"Sens AWGS M3"))
  write.csv(rta,file.path(outdir,"hrs_cox_awgs_sens_v9.csv"),row.names=FALSE)
  write.csv(dc[,intersect(c("ID","crp2006","crp2010","delta","pattern","asmi","sarc","event_t","event","hip_ev","death_fu","age10","male"),names(dc))],
            file.path(outdir,"hrs_analytic_v9.csv"),row.names=FALSE)
} else cat("Insufficient sample/events.\n")
cat("\n=== sessionInfo ===\n"); print(sessionInfo())
cat("\nDone.\n");cat("\n=== accumulated warnings (code hygiene) ===\n"); print(warnings())
sink();close(logcon)
cat("HRS v9 done\n")
