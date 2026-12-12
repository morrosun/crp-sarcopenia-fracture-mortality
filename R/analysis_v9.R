options(warn = 1)
suppressWarnings(suppressMessages({
  library(survival)
  library(ggplot2)
  library(haven)
}))

base   <- Sys.getenv("CRP_ROOT", unset = ".")  # portable: override with CRP_ROOT
pdir   <- file.path(base, "_probe_data")
outdir <- file.path(base, "crp_analysis", "out_v9")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

logcon <- file(file.path(outdir, "analysis_v9_log.txt"), open = "wt")
sink(logcon)
cat("Analysis v9 date:", as.character(Sys.time()), "\n")
cat("N1 fix: missing grip/chair results are treated as unknown; CHARLS chaircomp15==0 is counted as unable to complete chair stands.\n")
cat("R:", R.version.string, "\n")
cat("Issue 3 fix: gender hard-coded from CHARLS codebook (ragender 1=male) with assertion; issue 1 fix (lastw removed from complete-case need) retained. Original design: (1) sarcopenia = estimated ASMI + low grip/performance (AWGS 2019 confirmed);",
    "(2) outcome = hip fracture OR death composite.\n\n")

## ---------- load -------------------------------------------------------
e <- new.env()
load(file.path(pdir, "charls.RData"), envir = e)
ch <- as.data.frame(e$charls)
for (nm in names(ch)) {
  if (inherits(ch[[nm]], "haven_labelled")) { x <- ch[[nm]]; attributes(x) <- NULL; ch[[nm]] <- x }
}
cat("Loaded charls:", paste(dim(ch), collapse=" x "), "\n")

# death flags from Sample_Infor (post-2015 waves)
s18 <- read_dta(file.path(pdir, "charls_sinfo2018.dta"))
s20 <- read_dta(file.path(pdir, "charls_sinfo2020.dta"))
s18$ID <- as.character(s18$ID); s20$ID <- as.character(s20$ID)
deaths <- data.frame(
  ID  = c(s18$ID[s18$died == 1], s20$ID[s20$died == 1]),
  dy  = c(rep(2018, sum(s18$died == 1)), rep(2020, sum(s20$died == 1)))
)
cat("Death records: 2018 =", sum(s18$died==1), " 2020 =", sum(s20$died==1), "\n")

## ---------- build wide -------------------------------------------------
getw <- function(w, cols, newnames) {
  x <- ch[ch$wave == w, cols]
  names(x) <- newnames
  x
}
w1 <- getw(1, c("ID","bl_crp","hip","ragender","age","raeducl","hrural","bmi","mheight","mweight",
                "smokev","drinkl","srh","hibpe","diabe","arthre","stroke","kidneye","fall_down",
                "total_cognition","adlab_c"),
           c("ID","crp11","hip11","gender11","age11","edu11","rural11","bmi11","ht11","wt11",
             "smoke11","drink11","srh11","hibp11","diab11","arth11","stroke11","kidney11","fall11",
             "cog11","adl11"))
w3 <- getw(3, c("ID","bl_crp","hip","ragender","age","raeducl","hrural","bmi","mheight","mweight",
                "smokev","drinkl","srh","hibpe","diabe","arthre","stroke","kidneye","fall_down",
                "total_cognition","adlab_c","gripsum","chr5sec","chr5comp","walkcomp"),
           c("ID","crp15","hip15","gender15","age15","edu15","rural15","bmi15","ht15","wt15",
             "smoke15","drink15","srh15","hibp15","diab15","arth15","stroke15","kidney15","fall15",
             "cog15","adl15","grip15","chairsec15","chaircomp15","walkcomp15"))
w4 <- getw(4, c("ID","hip"), c("ID","hip18"))
w5 <- getw(5, c("ID","hip"), c("ID","hip20"))

d <- merge(w1, w3, by="ID", all.x=TRUE)
d <- merge(d, w4, by="ID", all.x=TRUE)
d <- merge(d, w5, by="ID", all.x=TRUE)
# add death
d$death <- as.integer(d$ID %in% deaths$ID)
d$deathdy <- deaths$dy[match(d$ID, deaths$ID)]

cat("Merged rows:", nrow(d), "\n")
cat("Both CRP nonmissing:", sum(!is.na(d$crp11) & !is.na(d$crp15)), "\n")

## ---------- cleaning ---------------------------------------------------
d <- d[!is.na(d$crp11) & !is.na(d$crp15), ]
d$crp11[d$crp11 <= 0] <- NA; d$crp15[d$crp15 <= 0] <- NA
d$bmi15[d$bmi15 < 10 | d$bmi15 > 60] <- NA
d$age15[d$age15 < 45 | d$age15 > 110] <- NA
# height in meters -> cm; weight kg; plausibility
d$ht15[d$ht15 < 1.2 | d$ht15 > 2.1] <- NA
d$wt15[d$wt15 < 30 | d$wt15 > 180] <- NA
d$grip15[d$grip15 <= 0] <- NA
d$chairsec15[d$chairsec15 < 1 | d$chairsec15 > 120] <- NA
d <- d[!is.na(d$crp11) & !is.na(d$crp15), ]
cat("After CRP/clean:", nrow(d), "\n")

# exclude prior hip fracture: CHARLS codebook hip = "hip fracture" (1=yes, 0=no);
# wave1->wave3 shows no 1->0 reversal, confirming an "ever" variable (codebook audit 2026-12-11).
d <- d[is.na(d$hip11) | d$hip11 == 0, ]
d <- d[is.na(d$hip15) | d$hip15 == 0, ]
cat("At risk after excluding prior hip fracture:", nrow(d), "\n")

# Issue 3 fix: CHARLS ragender codebook = 1 male, 0 female (verified 0/1/NA only)
stopifnot(all(unique(d$gender15) %in% c(0, 1, NA)))
d$male <- as.integer(d$gender15 == 1)
cat("Male (ragender=1):", sum(d$male, na.rm=TRUE), " female:", sum(d$male==0, na.rm=TRUE), "\n")

## ---------- ASMI & confirmed sarcopenia --------------------------------
# Validated Chinese anthropometric equation (Wen et al. / used in CHARLS):
# ASM(kg) = 0.193*weight(kg) + 0.107*height(cm) - 4.157*sex - 0.037*age - 2.631 ; sex=1 male, 2 female
d$sexasm <- ifelse(d$male == 1, 1, 2)
d$asm <- 0.193*d$wt15 + 0.107*(d$ht15*100) - 4.157*d$sexasm - 0.037*d$age15 - 2.631
d$asmi <- d$asm / (d$ht15^2)
cat("ASM summary: median=", round(median(d$asm,na.rm=TRUE),2),
    " ASMI median=", round(median(d$asmi,na.rm=TRUE),2), "\n")
print(summary(d$asmi))

# AWGS 2019 low muscle mass cutoffs (estimated ASMI)
cut_mass <- ifelse(d$male == 1, 7.05, 5.63)
d$low_mass <- !is.na(d$asmi) & d$asmi < cut_mass
cat("Low muscle mass (AWGS 2019 est. ASMI):", sum(d$low_mass, na.rm=TRUE), "\n")

# low strength / performance (N1 fix: missing is unknown, not normal)
cut_grip <- ifelse(d$male == 1, 28, 18)
d$low_grip <- ifelse(!is.na(d$grip15), d$grip15 < cut_grip, NA)
# chr5comp==0 explicitly means the participant could not complete five chair stands
perf_hi <- (!is.na(d$chaircomp15) & d$chaircomp15 == 0) | (!is.na(d$chairsec15) & d$chairsec15 >= 12)
perf_lo <- !is.na(d$chairsec15) & d$chairsec15 < 12
d$low_perf <- NA
d$low_perf[perf_hi] <- TRUE
d$low_perf[perf_lo] <- FALSE
d$low_sp <- ifelse(d$low_grip %in% TRUE | d$low_perf %in% TRUE, TRUE,
                   ifelse(!is.na(d$low_grip) & !is.na(d$low_perf) &
                          d$low_grip == FALSE & d$low_perf == FALSE, FALSE, NA))
cat("Low grip:", sum(d$low_grip,na.rm=TRUE), " low chair>=12s/unable:", sum(d$low_perf,na.rm=TRUE),
    " low strength/performance:", sum(d$low_sp,na.rm=TRUE),
    " indeterminate:", sum(is.na(d$low_sp)), "\n")

# CONFIRMED sarcopenia = low mass AND (low strength OR low performance)
d$sarc <- NA_integer_
ok <- !is.na(d$asmi) & !is.na(d$low_sp)
d$sarc[ok] <- as.integer(d$low_mass[ok] & d$low_sp[ok])
cat("Confirmed sarcopenia (low ASMI + low strength/perf):", sum(d$sarc==1,na.rm=TRUE),
    " of", sum(!is.na(d$sarc)), "evaluable; prevalence=",
    round(100*mean(d$sarc==1,na.rm=TRUE),1), "%\n")

# possible sarcopenia (for comparison)
d$sarc_poss <- as.integer(d$low_grip | d$low_perf)
d$sarc_poss[is.na(d$low_sp)] <- NA

## ---------- CRP change -------------------------------------------------
d$log_crp11 <- log(d$crp11); d$log_crp15 <- log(d$crp15)
d$delta_log_crp <- d$log_crp15 - d$log_crp11
low11 <- d$crp11 < 3; low15 <- d$crp15 < 3
d$pattern <- factor(ifelse(low11 & low15,"Low-low",
                    ifelse(low11 & !low15,"Low-high",
                    ifelse(!low11 & low15,"High-low","High-high"))),
                    levels=c("Low-low","Low-high","High-low","High-high"))
d$unfav_crp <- as.integer(d$pattern %in% c("Low-high","High-high"))
cat("CRP pattern:\n"); print(table(d$pattern,useNA="ifany"))

## ---------- outcomes ---------------------------------------------------
# hip fracture incident after 2015
d$hip_ev <- ifelse(!is.na(d$hip18) & d$hip18 == 1, 1,
            ifelse(!is.na(d$hip20) & d$hip20 == 1, 1, 0))
# follow-up time (years since 2015)
d$lastw <- ifelse(!is.na(d$hip20), 5, ifelse(!is.na(d$hip18), 3, NA))
cat("No follow-up hip status:", sum(is.na(d$lastw)), "\n")

# COMPOSITE endpoint: hip fracture OR death
# Death timing approximated by interval end: 2018 wave -> t=3, 2020 wave -> t=5
d$death_time <- ifelse(d$death == 1, ifelse(!is.na(d$deathdy) & d$deathdy <= 2018, 3, 5), NA)
# composite event time = min of hip event time and death time (whichever observed first)
hip_time <- ifelse(d$hip_ev == 1, ifelse(!is.na(d$hip18) & d$hip18 == 1, 3, 5), NA)
d$event_comp <- as.integer(!is.na(hip_time) | !is.na(d$death_time))
d$time_comp <- pmin(hip_time, d$death_time, na.rm=TRUE)
d$time_comp[is.infinite(d$time_comp)] <- NA
# censored: last observed wave
d$time_comp[is.na(d$time_comp)] <- d$lastw[is.na(d$time_comp)]
d$d_hip <- d$hip_ev; d$d_death <- d$death

cat("Composite cohort with follow-up:", sum(!is.na(d$time_comp)), "\n")
cat("Composite events:", sum(d$event_comp==1,na.rm=TRUE),
    " (hip =",sum(d$d_hip==1,na.rm=TRUE)," death =",sum(d$d_death==1,na.rm=TRUE),
    " both =",sum(d$d_hip==1 & d$d_death==1,na.rm=TRUE),")\n")
print(table(hip=d$d_hip, death=d$d_death, event=d$event_comp, useNA="ifany"))

## ---------- complete case ---------------------------------------------
covars <- c("age15","male","edu15","rural15","bmi15","smoke15","drink15","srh15",
            "hibp15","diab15","arth15","stroke15","kidney15","fall15","cog15","adl15",
            "sarc","pattern","unfav_crp")
need <- c("time_comp","event_comp","d_hip","d_death","log_crp11","delta_log_crp","log_crp15", covars)
dcc <- d[complete.cases(d[,need]), ]
cat("\nComplete-case analytic sample:", nrow(dcc),
    " composite events:", sum(dcc$event_comp==1),
    " hip events:", sum(dcc$d_hip==1),
    " deaths:", sum(dcc$d_death==1), "\n")
cat("Median follow-up:", median(dcc$time_comp), "years\n")

# joint groups: CRP pattern x confirmed sarcopenia
dcc$joint8 <- factor(paste(as.character(dcc$pattern),"Sarc",dcc$sarc,sep="_"))
levels8 <- c("Low-low_Sarc_0","Low-high_Sarc_0","High-low_Sarc_0","High-high_Sarc_0",
             "Low-low_Sarc_1","Low-high_Sarc_1","High-low_Sarc_1","High-high_Sarc_1")
dcc$joint8 <- factor(dcc$joint8, levels=levels8)
dcc$joint4 <- factor(
  ifelse(dcc$crp15 < 3 & dcc$sarc == 0,"Ref: low CRP, no sarc",
  ifelse(dcc$crp15 >= 3 & dcc$sarc == 0,"High CRP only",
  ifelse(dcc$crp15 < 3 & dcc$sarc == 1,"Sarcopenia only","Both"))),
  levels=c("Ref: low CRP, no sarc","High CRP only","Sarcopenia only","Both"))

## ---------- Table 1 ----------------------------------------------------
tab1_vars <- c("age15","male","bmi15","crp11","crp15","log_crp11","delta_log_crp","asmi",
               "low_mass","low_grip","low_perf","sarc","smoke15","drink15","hibp15","diab15",
               "arth15","stroke15","kidney15","fall15","cog15","adl15")
make_tab1 <- function(var){
  x <- dcc[[var]]
  out <- t(sapply(levels(droplevels(dcc$joint4)), function(g){
    z <- x[dcc$joint4==g]; z <- z[!is.na(z)]
    if(is.numeric(z)) c(n=length(z), mean=round(mean(z),2), sd=round(sd(z),2))
    else c(n=length(z), mean=round(mean(as.integer(z),na.rm=TRUE),3), sd=NA)
  }))
  data.frame(variable=var, group=rownames(out), n=out[,"n"],
             value=out[,"mean"], sd=out[,"sd"], stringsAsFactors=FALSE)
}
tab1 <- do.call(rbind, lapply(tab1_vars, make_tab1))
write.csv(tab1, file.path(outdir,"table1_baseline_v9.csv"), row.names=FALSE)

## ---------- models -----------------------------------------------------
cov_formula <- "age15 + male + edu15 + rural15 + bmi15 + smoke15 + drink15 + srh15 + hibp15 + diab15 + arth15 + stroke15 + kidney15 + fall15 + cog15 + adl15"
fit <- function(f, dat=dcc) coxph(as.formula(f), data=dat, ties="efron")
cat("v9 audit increments: N2 3-df LRT; N5 cox.zph (N3/N7/N8 do not apply to CHARLS).\n")

extract_hr <- function(model, label){
  s <- summary(model); co <- s$coefficients
  out <- data.frame(model=label, term=rownames(co),
                    HR=exp(co[,"coef"]),
                    lower=exp(co[,"coef"]-1.96*co[,"se(coef)"]),
                    upper=exp(co[,"coef"]+1.96*co[,"se(coef)"]),
                    p=co[,"Pr(>|z|)"], stringsAsFactors=FALSE)
  out[order(out$p),]
}

f1 <- paste0("Surv(time_comp, event_comp) ~ log_crp11 + delta_log_crp + sarc + ",cov_formula)
f2 <- paste0("Surv(time_comp, event_comp) ~ pattern + sarc + ",cov_formula)
f3 <- paste0("Surv(time_comp, event_comp) ~ pattern * sarc + ",cov_formula)
f4 <- paste0("Surv(time_comp, event_comp) ~ joint4 + ",cov_formula)
f5 <- paste0("Surv(time_comp, event_comp) ~ joint8 + ",cov_formula)

cat("\n=== M1 continuous CRP + confirmed sarcopenia (composite) ===\n"); m1<-fit(f1); print(summary(m1))
cat("\n=== M2 CRP pattern + sarcopenia ===\n"); m2<-fit(f2); print(summary(m2))
cat("\n=== M3 interaction ===\n"); m3<-fit(f3); print(summary(m3))
cat("\n=== M4 joint4 ===\n"); m4<-fit(f4); print(summary(m4))
cat("\n=== M5 joint8 ===\n"); m5<-fit(f5); print(summary(m5))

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
              file.path(outdir,"table6_lrt_interaction_v9.csv"), row.names=FALSE)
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
zph_fun(m1,"M1"); zph_fun(m3,"M3"); zph_fun(m5,"M5")

hr_tab <- rbind(extract_hr(m1,"M1 continuous"), extract_hr(m2,"M2 pattern+sarc"),
                extract_hr(m3,"M3 interaction"), extract_hr(m4,"M4 joint4"))
write.csv(hr_tab, file.path(outdir,"table2_cox_composite_v9.csv"), row.names=FALSE)

hr_j8 <- extract_hr(m5,"M5 joint8"); hr_j8 <- hr_j8[grepl("^joint8",hr_j8$term),]
hr_j8$term <- gsub("^joint8","",hr_j8$term)
write.csv(hr_j8, file.path(outdir,"table3_joint8_v9.csv"), row.names=FALSE)

## secondary: hip fracture ONLY (compare to v1)
f1h <- paste0("Surv(lastw, d_hip) ~ log_crp11 + delta_log_crp + sarc + ",cov_formula)
cat("\n=== S-hip M1 (hip fracture only, for comparison) ===\n"); mh<-fit(f1h); print(summary(mh))
sens <- extract_hr(mh,"Hip-only M1")
write.csv(sens, file.path(outdir,"table4_hip_only_v9.csv"), row.names=FALSE)

## sensitivity: CRP<=10
dc <- dcc[dcc$crp11<=10 & dcc$crp15<=10,]
cat("\nSens CRP<=10: n=",nrow(dc)," events=",sum(dc$event_comp),"\n")
s1 <- fit(f1, dc)
sc <- summary(s1)$coefficients["delta_log_crp",]
s1hr <- data.frame(model="Sens CRP<=10", term="delta_log_crp",
                   HR=exp(sc["coef"]), lower=exp(sc["coef"]-1.96*sc["se(coef)"]),
                   upper=exp(sc["coef"]+1.96*sc["se(coef)"]), p=sc["Pr(>|z|)"])
write.csv(s1hr, file.path(outdir,"table5_sensitivity_v9.csv"), row.names=FALSE)

## sensitivity: possible sarcopenia instead of confirmed
f1p <- paste0("Surv(time_comp, event_comp) ~ log_crp11 + delta_log_crp + sarc_poss + ",cov_formula)
dp <- dcc[!is.na(dcc$sarc_poss),]
mp <- fit(f1p, dp)
cat("\n=== Sens: possible sarcopenia (composite) ===\n"); print(summary(mp))

## ---------- figures ----------------------------------------------------
hp <- hr_j8; hp$group <- factor(hp$term, levels=rev(hp$term))
p <- ggplot(hp, aes(x=group,y=HR,ymin=lower,ymax=upper)) +
  geom_pointrange(size=0.7,linewidth=0.7,color="#2C3E50") +
  geom_hline(yintercept=1,linetype="dashed",color="grey40") +
  coord_flip()+scale_y_log10()+
  labs(x="CRP change pattern x confirmed sarcopenia",y="Hazard ratio (log scale)",
       title="Joint effects on hip fracture or death (CHARLS v9)")+theme_bw(base_size=11)
ggsave(file.path(outdir,"fig_forest_joint8_v9.png"),p,width=8.5,height=5.8,dpi=300)

fitkm <- survfit(Surv(time_comp,event_comp)~joint4,data=dcc)
png(file.path(outdir,"fig_km_joint4_v9.png"),width=1600,height=1100,res=200)
plot(fitkm,col=1:4,lwd=2,xlab="Years since 2015",ylab="Event-free probability",
     main="Hip fracture or death by CRP/sarcopenia group")
legend("bottomleft",legend=levels(dcc$joint4),col=1:4,lwd=2,bty="n",cex=0.8)
dev.off()

## ---------- analytic data ---------------------------------------------
keep <- c("ID","crp11","crp15","log_crp11","log_crp15","delta_log_crp","pattern","asmi","asm",
          "low_mass","low_grip","low_perf","sarc","sarc_poss","joint4","joint8","time_comp","event_comp",
          "d_hip","d_death","deathdy","lastw","age15","male","bmi15","smoke15","drink15","srh15",
          "hibp15","diab15","arth15","stroke15","kidney15","fall15","cog15","adl15")
write.csv(dcc[,intersect(keep,names(dcc))], file.path(outdir,"analytic_data_v9.csv"), row.names=FALSE)

cat("\nDone. Outputs:",outdir,"\n")
cat("\n=== sessionInfo ===\n"); print(sessionInfo())
cat("\n=== accumulated warnings (code hygiene) ===\n"); print(warnings())
sink(); close(logcon)
cat("v9 analysis complete.\n")
