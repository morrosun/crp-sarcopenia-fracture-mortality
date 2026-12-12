options(warn=1)
suppressWarnings(suppressMessages({library(survival);library(ggplot2);library(haven)}))
base <- Sys.getenv("CRP_ROOT", unset = ".")  # portable: override with CRP_ROOT
pdir <- file.path(base,"_probe_data")
outdir <- file.path(base,"crp_analysis","out_elsa_v9"); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
logcon <- file(file.path(outdir,"elsa_v9_log.txt"),open="wt"); sink(logcon)
cat("ELSA external validation (v9, time-window aligned to wave6/2012):",as.character(Sys.time()),"\n")
cat("N1 fix: missing grip or chair results are treated as unknown, not as normal performance.\n")
cat("Design: CRP change wave2(2004)->wave4(2008); sarcopenia at wave4;",
    "composite = hip fracture or death, followed to wave6(2012).\n\n")

## main RData
e <- new.env(); load(file.path(pdir,"elsa.RData"),envir=e); el <- as.data.frame(e$elsa)
for(nm in names(el)){if(inherits(el[[nm]],"haven_labelled")){x<-el[[nm]];attributes(x)<-NULL;el[[nm]]<-x}}
cat("ELSA dim:",paste(dim(el),collapse="x"),"\n")

gw <- function(w,cols,nn){x<-el[el$wave==w,cols];names(x)<-nn;x}
# wave2 (2004) exposure baseline CRP
w2 <- gw(2,c("idauniqc","agey","ragender","raeducl","smokev","drink","shlt","hibpe","diabe","arthre","stroke","adltot6","cogimp","fall","hip"),
         c("ID","age02","female02","edu02","smoke02","drink02","srh02","hibp02","diab02","arth02","stroke02","adl02","cog02","fall02","hip02"))
# wave4 (2008) second CRP + sarcopenia components
w4 <- gw(4,c("idauniqc","agey","ragender","raeducl","mweight","mbmi","mheight","gripsum","chr5sec","walkcomp","wspeed",
             "smokev","drink","shlt","hibpe","diabe","arthre","stroke","adltot6","cogimp","fall","hip"),
         c("ID","age08","female08","edu08","wt08","bmi08","htmeas08","grip08","chairsec08","walkcomp08","wspeed08",
           "smoke08","drink08","srh08","hibp08","diab08","arth08","stroke08","adl08","cog08","fall08","hip08"))
# wave6 (2012) outcome
w6 <- gw(6,c("idauniqc","hip","fall"),c("ID","hip12","fall12"))

# nurse CRP
crp <- NULL
for(w in c(2,4)){
  x <- read_dta(file.path(pdir,sprintf("elsa_nurse_w%d.dta",w)),col_select=c(idauniq,hscrp))
  names(x) <- c("ID",paste0("crp",w))
  x$ID <- as.character(x$ID)
  if(is.null(crp)) crp <- x else crp <- merge(crp,x,by="ID",all=TRUE)
}
cat("CRP nurse w2 n=",sum(!is.na(crp$crp2))," w4 n=",sum(!is.na(crp$crp4)),
    " both=",sum(!is.na(crp$crp2)&!is.na(crp$crp4)),"\n")

# deaths from EOL (raxyear death year)
eol <- read_dta(file.path(pdir,"elsa_eol.dta"))
eol$ID <- as.character(eol$idauniqc)
dd <- data.frame(ID=eol$ID, death=1, dyear=eol$raxyear)
dd <- dd[!is.na(dd$dyear),]
cat("EOL deaths with year:",nrow(dd)," range=",paste(range(dd$dyear),collapse=".."),"\n")

# merge
d <- merge(w2,w4,by="ID",all.x=TRUE); d <- merge(d,w6,by="ID",all.x=TRUE)
d <- merge(d,crp,by="ID",all.x=TRUE)
d <- merge(d,dd,by="ID",all.x=TRUE); d$death[is.na(d$death)] <- 0
cat("Merged:",nrow(d),"\n")
d <- d[!is.na(d$crp2)&!is.na(d$crp4),]
d$crp2[d$crp2<=0]<-NA; d$crp4[d$crp4<=0]<-NA
d <- d[!is.na(d$crp2)&!is.na(d$crp4),]
cat("Both CRP valid:",nrow(d),"\n")
# exclude prior hip
d <- d[is.na(d$hip02)|d$hip02==0,]; d <- d[is.na(d$hip08)|d$hip08==0,]
cat("After excluding prior hip:",nrow(d),"\n")

# Issue 3 fix: ELSA ragender-derived field (named female08) is 1=MALE, 0=FEMALE.
# Verified by grip median: code1=40 (higher, male) vs code0=23 (lower, female).
stopifnot(all(unique(d$female08) %in% c(0, 1, NA)))
d$male <- as.integer(d$female08==1); d$female <- 1-d$male

# derive height (m) from weight/BMI, then estimated ASM (same harmonized equation)
d$wt08[d$wt08<30|d$wt08>180]<-NA; d$bmi08[d$bmi08<12|d$bmi08>60]<-NA
d$ht08 <- sqrt(d$wt08/d$bmi08)
d$ht08[d$ht08<1.2|d$ht08>2.1]<-NA
d$sexasm <- ifelse(d$male==1,1,2)
d$asm <- 0.193*d$wt08 + 0.107*(d$ht08*100) - 4.157*d$sexasm - 0.037*d$age08 - 2.631
d$asmi <- d$asm/(d$ht08^2)
# sex-specific lowest 20% cutoffs (harmonized)
cutm <- quantile(d$asmi[d$male==1],0.2,na.rm=TRUE); cutf <- quantile(d$asmi[d$male==0],0.2,na.rm=TRUE)
cat("ASMI low-mass cutoffs male=",round(cutm,2)," female=",round(cutf,2),"\n")
cutmass <- ifelse(d$male==1,cutm,cutf)
d$low_mass <- !is.na(d$asmi)&d$asmi<cutmass
# EWGSOP2 low grip: <27 men, <16 women; low perf chair>=12s (N1 fix: missing is unknown)
cutg <- ifelse(d$male==1,27,16)
d$low_grip <- ifelse(!is.na(d$grip08), d$grip08<cutg, NA)
d$low_perf <- ifelse(!is.na(d$chairsec08), d$chairsec08>=12, NA)
d$low_sp <- ifelse(d$low_grip %in% TRUE | d$low_perf %in% TRUE, TRUE,
                   ifelse(!is.na(d$low_grip)&!is.na(d$low_perf)&d$low_grip==FALSE&d$low_perf==FALSE,FALSE,NA))
ok <- !is.na(d$asmi)&!is.na(d$low_sp)
d$sarc <- NA_integer_; d$sarc[ok] <- as.integer(d$low_mass[ok]&d$low_sp[ok])
cat("Low mass:",sum(d$low_mass,na.rm=TRUE)," low grip:",sum(d$low_grip,na.rm=TRUE),
    " low perf:",sum(d$low_perf,na.rm=TRUE)," sarcopenia:",sum(d$sarc==1,na.rm=TRUE),"\n")

# CRP change
d$log_crp2<-log(d$crp2); d$log_crp4<-log(d$crp4); d$delta<-d$log_crp4-d$log_crp2
lo2<-d$crp2<3; lo4<-d$crp4<3
d$pattern<-factor(ifelse(lo2&lo4,"Low-low",ifelse(lo2&!lo4,"Low-high",ifelse(!lo2&lo4,"High-low","High-high"))),
                  levels=c("Low-low","Low-high","High-low","High-high"))
cat("CRP pattern:\n");print(table(d$pattern,useNA="ifany"))

# composite outcome: hip fracture incident after 2008 OR death 2008-2012,
# both ascertained through wave6 (2012)
hip_ev <- as.integer(!is.na(d$hip12)&d$hip12==1)
d$hip_ev <- hip_ev
# death within follow-up window (2008-2012)
d$death_fu <- as.integer(!is.na(d$dyear)&d$dyear>2008&d$dyear<=2012)
d$event <- as.integer(d$hip_ev==1|d$death_fu==1)
# time: wave6=4y (2012); death mid interval = 2 or 4
d$time <- ifelse(!is.na(d$hip12),4,NA)
dt <- ifelse(d$death_fu==1, ifelse(d$dyear<=2010,2,4), NA)
d$event_t <- suppressWarnings(pmin(d$time,dt,na.rm=TRUE)); d$event_t[is.infinite(d$event_t)]<-NA
d$event_t[is.na(d$event_t)]<-d$time[is.na(d$event_t)]
cat("Follow-up:",sum(!is.na(d$event_t))," events:",sum(d$event,na.rm=TRUE),
    " hip:",sum(d$hip_ev==1,na.rm=TRUE)," death:",sum(d$death_fu==1,na.rm=TRUE),"\n")

# covariates
d$age_c<-d$age08-65; d$smk<-d$smoke08; d$drk<-d$drink08; d$srh_c<-d$srh08
need<-c("event_t","event","log_crp2","delta","log_crp4","age08","male","edu08","wt08","smoke08","drink08","srh08",
        "hibp08","diab08","arth08","stroke08","adl08","cog08","fall02","sarc","pattern")
dc<-d[complete.cases(d[,need]),]
cat("Complete cases:",nrow(dc)," events:",sum(dc$event),"\n")
if(nrow(dc)>50 && sum(dc$event)>10){
  cf<-"age08 + male + edu08 + wt08 + smoke08 + drink08 + srh08 + hibp08 + diab08 + arth08 + adl08 + cog08 + fall02"
  xhr <- function(m,label){
    co <- tryCatch(summary(m)$coefficients, error=function(e) NULL)
    if(is.null(co) || is.null(dim(co)) || nrow(co)<1)
      return(data.frame(model=label,term="none",HR=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_))
    data.frame(model=label,term=rownames(co),HR=exp(co[,"coef"]),
      lower=exp(co[,"coef"]-1.96*co[,"se(coef)"]),upper=exp(co[,"coef"]+1.96*co[,"se(coef)"]),p=co[,"Pr(>|z|)"])}
  f1<-paste0("Surv(event_t,event)~log_crp2+delta+sarc+",cf)
  m1<-coxph(as.formula(f1),dc,ties="efron");cat("\nM1:\n");print(summary(m1))
  f2<-paste0("Surv(event_t,event)~pattern+sarc+",cf)
  m2<-coxph(as.formula(f2),dc,ties="efron");cat("\nM2:\n");print(summary(m2))
  f3<-paste0("Surv(event_t,event)~pattern*sarc+",cf)
  m3<-coxph(as.formula(f3),dc,ties="efron");cat("\nM3 interaction:\n");print(summary(m3))
  rt<-rbind(xhr(m1,"M1"),xhr(m2,"M2"),xhr(m3,"M3"))
  write.csv(rt,file.path(outdir,"elsa_cox_v9.csv"),row.names=FALSE)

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
              file.path(outdir,"elsa_lrt_interaction_v9.csv"), row.names=FALSE)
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

  ## ---- N3: event-per-variable check + reduced-covariate model ----
  np_full <- length(coef(m3)); ev <- sum(dc$event)
  cat("\n=== N3 ELSA overfit check: events=",ev," full M3 parameters=",np_full,
      " EPV=",round(ev/np_full,2)," ===\n",sep="")
  cf_red <- "age08 + male + bmi08 + smoke08 + srh08"
  f3red <- paste0("Surv(event_t,event)~pattern*sarc+",cf_red)
  m3red <- coxph(as.formula(f3red),dc,ties="efron")
  cat("\n=== N3 reduced-covariate M3 ===\n"); print(summary(m3red))
  np_red <- length(coef(m3red))
  cat("N3 reduced M3 parameters=",np_red," EPV=",round(ev/np_red,2),"\n",sep="")
  write.csv(rbind(xhr(m3,"N3 full M3"),xhr(m3red,"N3 reduced M3")),
            file.path(outdir,"elsa_cox_reduced_v9.csv"),row.names=FALSE)
  f1red <- paste0("Surv(event_t,event)~log_crp2+delta+sarc+",cf_red)
  m1red <- coxph(as.formula(f1red),dc,ties="efron")
  write.csv(rbind(xhr(m1,"N3 full M1"),xhr(m1red,"N3 reduced M1")),
            file.path(outdir,"elsa_cox_reduced_m1_v9.csv"),row.names=FALSE)

  ## ---- N8: measured height (mheight) instead of BMI-derived height ----
  hm <- dc$htmeas08; hm[is.na(hm)|hm<1.2|hm>2.1] <- NA
  cat("\n=== N8 measured-height sensitivity: valid height=",sum(!is.na(hm)),
      " of ",nrow(dc)," ===\n",sep="")
  asm_h <- 0.193*dc$wt08 + 0.107*(hm*100) - 4.157*dc$sexasm - 0.037*dc$age08 - 2.631
  asmi_h <- asm_h/(hm^2)
  cutmass_h <- ifelse(dc$male==1,cutm,cutf)
  lowmass_h <- !is.na(asmi_h)&asmi_h<cutmass_h
  sarc_h <- NA_integer_; okh <- !is.na(asmi_h)&!is.na(dc$low_sp)
  sarc_h[okh] <- as.integer(lowmass_h[okh] & dc$low_sp[okh])
  cat("N8 sarcopenia: measured-height=",sum(sarc_h==1,na.rm=TRUE),
      " vs derived-height=",sum(dc$sarc==1,na.rm=TRUE),"\n",sep="")
  needh <- c("event_t","event","log_crp2","delta","log_crp4","age08","male","wt08",
             "smoke08","drink08","srh08","hibp08","diab08","arth08","adl08","cog08","fall02","pattern")
  dch <- dc[complete.cases(cbind(dc[,needh],asmi_h,sarc_h)),]
  cat("N8 analytic n=",nrow(dch)," events=",sum(dch$event),"\n",sep="")
  f1mh <- paste0("Surv(event_t,event)~log_crp2+delta+sarc_h+",cf)
  m1mh <- coxph(as.formula(f1mh),dch,ties="efron")
  f3mh <- paste0("Surv(event_t,event)~pattern*sarc_h+",cf)
  m3mh <- coxph(as.formula(f3mh),dch,ties="efron")
  cat("\n=== N8 measured-height M1 ===\n"); print(summary(m1mh))
  cat("\n=== N8 measured-height M3 ===\n"); print(summary(m3mh))
  write.csv(rbind(xhr(m1mh,"N8 measured-height M1"),xhr(m3mh,"N8 measured-height M3")),
            file.path(outdir,"elsa_cox_measured_height_v9.csv"),row.names=FALSE)
  # --- Issue 5 sensitivity: AWGS fixed ASMI cutoffs (men 7.05, women 5.63) ---
  dc$low_mass_awgs <- !is.na(dc$asmi) & dc$asmi < ifelse(dc$male==1, 7.05, 5.63)
  dc$sarc_awgs <- as.integer(dc$low_mass_awgs & dc$low_sp)
  cat("\nSens AWGS fixed cutoffs: low mass=",sum(dc$low_mass_awgs,na.rm=TRUE),
      " sarc=",sum(dc$sarc_awgs==1,na.rm=TRUE),"\n")
  f1a<-paste0("Surv(event_t,event)~log_crp2+delta+sarc_awgs+",cf)
  m1a<-coxph(as.formula(f1a),dc,ties="efron");cat("\nAWGS-sens M1:\n");print(summary(m1a))
  f3a<-paste0("Surv(event_t,event)~pattern*sarc_awgs+",cf)
  m3a<-coxph(as.formula(f3a),dc,ties="efron");cat("\nAWGS-sens M3 interaction:\n");print(summary(m3a))
  rta<-rbind(xhr(m1a,"Sens AWGS M1"),xhr(m3a,"Sens AWGS M3"))
  write.csv(rta,file.path(outdir,"elsa_cox_awgs_sens_v9.csv"),row.names=FALSE)
  write.csv(dc[,intersect(c("ID","crp2","crp4","delta","pattern","asmi","sarc","event_t","event","hip_ev","death_fu","age08","male"),names(dc))],
            file.path(outdir,"elsa_analytic_v9.csv"),row.names=FALSE)
} else cat("Insufficient sample/events for modeling.\n")
cat("\n=== sessionInfo ===\n"); print(sessionInfo())
cat("\nDone.\n");cat("\n=== accumulated warnings (code hygiene) ===\n"); print(warnings())
sink();close(logcon)
cat("ELSA v9 done\n")
