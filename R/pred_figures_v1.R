options(warn=1)
suppressWarnings(suppressMessages({
  library(survival); library(rms); library(Hmisc); library(ggplot2); library(patchwork)
}))
base <- Sys.getenv("CRP_ROOT", unset = ".")
adir <- file.path(base,"crp_analysis"); pdir <- file.path(adir,"pred_model")
fdir <- file.path(pdir,"figures"); dir.create(fdir,recursive=TRUE,showWarnings=FALSE)
logcon <- file(file.path(pdir,"pred_figures_v1_log.txt"),open="wt"); sink(logcon)
cat("Prediction model figures v1:",as.character(Sys.time()),"\n")

O <- readRDS(file.path(pdir,"pred_objects_v1.rds"))
fit <- O$fit; fitc <- O$fitc; D <- O$D; E <- O$E; H <- O$H; bh <- O$bh; q <- O$q; lr_p <- O$lr_p
coef <- read.csv(file.path(pdir,"pred_coefficients_v1.csv"),stringsAsFactors=FALSE)
cal  <- read.csv(file.path(pdir,"pred_calibration_dev_v1.csv"),stringsAsFactors=FALSE)
dca  <- read.csv(file.path(pdir,"pred_dca_v1.csv"),stringsAsFactors=FALSE)
ext  <- read.csv(file.path(pdir,"pred_external_v1.csv"),stringsAsFactors=FALSE)
strat<- read.csv(file.path(pdir,"pred_strata_v1.csv"),stringsAsFactors=FALSE)

H0fun <- function(t) approx(bh$time,bh$hazard,xout=t,rule=2)$y
savefig <- function(p,name,w=8,h=6){
  ggsave(file.path(fdir,paste0(name,".png")),p,width=w,height=h,dpi=300,bg="white")
  ggsave(file.path(fdir,paste0(name,".pdf")),p,width=w,height=h)
  ggsave(file.path(fdir,paste0(name,".svg")),p,width=w,height=h)
  ggsave(file.path(fdir,paste0(name,".tiff")),p,width=w,height=h,dpi=300,compression="lzw")
}
theme_p <- theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",hjust=0.5),legend.position="bottom")

## ---------- FIG 1: Nomogram -------------------------------------------
cat("Building nomogram...\n")
vlab <- c(age="Age (years)", male="Male (vs female)",
          logc0="Baseline log CRP (mg/L)", dl="Delta log CRP (2011-2015)",
          sarc="Sarcopenia (vs none)")
label(D$age)   <- vlab[["age"]]
label(D$male)  <- vlab[["male"]]
label(D$logc0) <- vlab[["logc0"]]
label(D$dl)    <- vlab[["dl"]]
label(D$sarc)  <- vlab[["sarc"]]
dd <- datadist(D); options(datadist="dd")
fitc <- cph(Surv(time,event)~age+male+logc0+dl+sarc,data=D,x=TRUE,y=TRUE,surv=TRUE,time.inc=1)
H03 <- H0fun(3); H05 <- H0fun(5)
# rms::nomogram passes the CENTERED lp, whereas basehaz(fit, centered=FALSE)
# is the hazard at covariates=0. Add back fitc$center so the risk axes use
# the same (uncentered) lp scale as the absolute-risk calculation.
ctr <- unname(fitc$center)
fun3 <- function(lp) 1-exp(-H03*exp(lp + ctr))
fun5 <- function(lp) 1-exp(-H05*exp(lp + ctr))
nom <- nomogram(fitc,
  fun=list(fun3,fun5), funlabel=c("3-year risk","5-year risk"),
  lp=FALSE, maxscale=100, vnames="labels",
  fun.at=list(c(0.005,0.01,0.02,0.05,0.10,0.20,0.40),
              c(0.01,0.02,0.05,0.10,0.20,0.40)))
pnom <- function(){par(mar=c(4,7,3,2)); plot(nom,cex.axis=0.72,
  main="Nomogram for 3- and 5-year risk of hip fracture or death")}
png(file.path(fdir,"pred_fig1_nomogram.png"),width=4000,height=2200,res=300,bg="white")
pnom(); dev.off()
pdf(file.path(fdir,"pred_fig1_nomogram.pdf"),width=13.3,height=7.3)
pnom(); dev.off()
svg(file.path(fdir,"pred_fig1_nomogram.svg"),width=13.3,height=7.3)
pnom(); dev.off()
tiff(file.path(fdir,"pred_fig1_nomogram.tiff"),width=4000,height=2200,res=300,bg="white",compression="lzw")
pnom(); dev.off()
write.csv(data.frame(variable=coef$term,label=unname(vlab[coef$term]),
                     points_range="see nomogram",
                     HR=coef$HR,lower=coef$lower,upper=coef$upper,p=coef$p),
          file.path(fdir,"source_pred_fig1_nomogram.csv"),row.names=FALSE)

## ---------- FIG 2: Calibration curves --------------------------------
cat("Building calibration curves...\n")
cal$hor <- factor(paste0(cal$horizon,"-year"),levels=c("3-year","5-year"))
pcal <- ggplot(cal,aes(x=mean_predicted,y=observed))+
  geom_abline(slope=1,intercept=0,lty=2,color="grey50")+
  geom_line(aes(group=hor,color=hor),linewidth=1)+
  geom_point(aes(color=hor),size=3.5)+
  geom_errorbar(aes(ymin=observed-1.96*sqrt(observed*(1-observed)/n),
                    ymax=observed+1.96*sqrt(observed*(1-observed)/n),color=hor),width=0.006,alpha=0.6)+
  scale_color_manual(values=c("3-year"="#2b6cb0","5-year"="#c53030"))+
  labs(x="Mean predicted risk",y="Observed event rate (KM)",
       title="Calibration of the prediction model",color="Horizon")+
  coord_equal(xlim=c(0,0.26),ylim=c(0,0.26))+theme_p
savefig(pcal,"pred_fig2_calibration",7.5,6)
write.csv(cal,file.path(fdir,"source_pred_fig2_calibration.csv"),row.names=FALSE)

## ---------- FIG 3: Decision curve analysis ---------------------------
cat("Building DCA...\n")
dca$hor <- factor(paste0(dca$horizon,"-year"),levels=c("3-year","5-year"))
pdca <- ggplot(dca,aes(x=threshold))+
  geom_line(aes(y=nb_none),color="grey40",lty=2,linewidth=1)+
  geom_line(aes(y=nb_all),color="orange",lty=3,linewidth=1)+
  geom_line(aes(y=nb_model,color=hor),linewidth=1.3)+
  scale_color_manual(values=c("3-year"="#2b6cb0","5-year"="#c53030"))+
  labs(x="Threshold probability",y="Net benefit",
       title="Decision curve analysis",color="Horizon")+
  xlim(0,0.5)+ylim(-0.05,0.2)+theme_p+
  annotate("text",x=0.30,y=0.13,label="Treat all",color="orange",size=3.5)+
  annotate("text",x=0.30,y=-0.02,label="Treat none",color="grey40",size=3.5)
savefig(pdca,"pred_fig3_dca",7.5,6)
write.csv(dca,file.path(fdir,"source_pred_fig3_dca.csv"),row.names=FALSE)

## ---------- FIG 4: Risk stratification KM ----------------------------
cat("Building risk stratification KM...\n")
D$stratum <- factor(D$stratum,levels=c("Low","Intermediate","High"))
km <- survfit(Surv(time,event)~stratum,data=D)
kmdf <- data.frame(time=rep(km$time,3),surv=as.vector(km$surv),
                   strata=rep(c("Low","Intermediate","High"),km$strata))
cols <- c("Low"="#2f855a","Intermediate"="#d69e2e","High"="#c53030")
pkm <- ggplot(kmdf,aes(x=time,y=surv,color=strata))+
  geom_step(linewidth=1.3)+ylim(0.6,1)+
  scale_color_manual(values=cols)+labs(x="Years since 2015",y="Event-free survival",
   title=paste0("Risk stratification in CHARLS (log-rank P ",
                if(lr_p<0.001) "<0.001" else format(lr_p,digits=2),")"),color="Risk group")+theme_p
# companion: stratum event rates across cohorts
strat$stratum <- factor(strat$stratum,levels=c("Low","Intermediate","High"))
pstrat <- ggplot(strat,aes(x=stratum,y=event_rate,fill=stratum))+
  geom_col(width=0.7)+facet_wrap(~cohort,scales="free_y")+
  scale_fill_manual(values=cols)+
  labs(x="Risk group",y="Event rate",title="Event rate by risk group across cohorts")+
  theme_p+theme(legend.position="none")
p4 <- pkm/pstrat+plot_layout(heights=c(1,1))
savefig(p4,"pred_fig4_risk_strata",8,10)
write.csv(strat,file.path(fdir,"source_pred_fig4_strata.csv"),row.names=FALSE)
write.csv(kmdf,file.path(fdir,"source_pred_fig4_km.csv"),row.names=FALSE)

## ---------- FIG 5: External validation --------------------------------
cat("Building external validation figure...\n")
ext$cohort <- factor(ext$cohort,levels=c("ELSA","HRS"))
pext <- ggplot(ext,aes(x=cohort,y=C_index))+
  geom_col(fill="#2b6cb0",width=0.55)+
  geom_hline(yintercept=0.5,lty=2,color="grey40")+
  geom_text(aes(label=sprintf("C=%.2f (O/E=%.2f)",C_index,OE_ratio)),vjust=-0.4,size=3.5)+
  ylim(0,1)+labs(x="",y="C-index (fixed CHARLS coefficients)",
   title="External validation: discrimination",subtitle="O/E = observed/expected events")+theme_p
savefig(pext,"pred_fig5_external",6.5,5)
write.csv(ext,file.path(fdir,"source_pred_fig5_external.csv"),row.names=FALSE)

cat("PREDICTION FIGURES V1 DONE\n")
sink()
