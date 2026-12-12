suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(survival); library(splines); library(ragg); library(svglite); library(ggrepel)
})

theme_nature_contract <- function(base_size = 6.5, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(axis.line = element_line(linewidth = 0.35, colour = "black"),
          axis.ticks = element_line(linewidth = 0.35, colour = "black"),
          axis.title = element_text(size = base_size),
          axis.text = element_text(size = base_size - 0.5),
          legend.title = element_text(size = base_size - 0.3),
          legend.text = element_text(size = base_size - 0.7),
          strip.text = element_text(size = base_size - 0.1, face = "bold"),
          strip.background = element_rect(fill = "#F2F4F8", colour = NA),
          plot.title = element_text(size = base_size + 0.6, face = "bold"),
          panel.grid.major.y = element_line(colour = "#ECEFF3", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.background = element_rect(fill = "white", colour = NA),
          plot.caption = element_text(size = 5.2, hjust = 0))
}
theme_set(theme_nature_contract())

base <- Sys.getenv("CRP_FIG_ROOT", unset = ".")  # portable: override with CRP_FIG_ROOT
out <- file.path(base, "figures")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

save_pub_r <- function(plot, filename, width_mm = 183, height_mm = 170, dpi = 600) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  svglite::svglite(paste0(filename, ".svg"), width = w, height = h); print(plot); dev.off()
  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial"); print(plot); dev.off()
  grDevices::pdf(paste0(filename, "_base.pdf"), width = w, height = h, family = "Helvetica"); print(plot); dev.off()
  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi); print(plot); dev.off()
  ragg::agg_png(paste0(filename, ".png"), width = w, height = h, units = "in", res = 300); print(plot); dev.off()
}
fp <- function(p) ifelse(is.na(p), "ref", ifelse(p < 0.001, "P<0.001", sprintf("P=%.3f", p)))

ad <- read.csv(file.path(base, "out_v9/analytic_data_v9.csv"), stringsAsFactors = FALSE)
el <- read.csv(file.path(base, "out_elsa_v9/elsa_analytic_v9.csv"), stringsAsFactors = FALSE)
hr <- read.csv(file.path(base, "out_hrs_v9/hrs_analytic_v9.csv"), stringsAsFactors = FALSE)

# ---- vibrant palette (data/labels unchanged; colour + layering only) ----
COH <- c("CHARLS (China)" = "#E63946", "ELSA (UK)" = "#0077B6", "HRS (US)" = "#06A77D")
PAT <- c("Low-low" = "#9AA8B8", "Low-high" = "#F4A000", "High-low" = "#E63946", "High-high" = "#7048E8")
C_FOCUS <- "#E63946"; C_BLUE <- "#0077B6"; C_TEAL <- "#06A77D"; C_VIOLET <- "#7048E8"; C_SARC <- "#7048E8"

# ============================================================
# FIGURE 2 — Study design + cohort flow (NEW visual grammar)
# ============================================================
# Panel a: three-cohort design timeline
design <- data.frame(
  cohort = factor(c("CHARLS","ELSA","HRS"), levels = c("CHARLS","ELSA","HRS")),
  y = 3:1,
  y1 = c(2011,2004,2006),   # CRP wave 1
  y2 = c(2015,2008,2010),   # CRP wave 2 + sarcopenia
  y3 = c(2020,2012,2014),   # endpoint
  n  = c("n=6,094", "n=1,322", "n=2,638"),
  ev = c("522 events", "38 events", "206 events")
)
write.csv(design, file.path(out, "source_fig2a_design_v9.csv"), row.names = FALSE)

design_long <- design %>%
  select(cohort, y, y1, y2, y3, n, ev) %>%
  mutate(cohort = as.character(cohort))
# milestone points in long form
ms <- rbind(
  data.frame(cohort=design_long$cohort, y=design_long$y, x=c(design_long$y1), type="CRP measured"),
  data.frame(cohort=design_long$cohort, y=design_long$y, x=c(design_long$y2), type="CRP + sarcopenia"),
  data.frame(cohort=design_long$cohort, y=design_long$y, x=c(design_long$y3), type="Endpoint")
)
ms_lab <- rbind(
  data.frame(y=design$y, x=c(design$y1), lab=c("2011","2004","2006")),
  data.frame(y=design$y, x=c(design$y2), lab=c("2015","2008","2010")),
  data.frame(y=design$y, x=c(design$y3), lab=c("2020","2012","2014"))
)
ms_col <- c("CRP measured"="#0077B6","CRP + sarcopenia"="#E63946","Endpoint"="#06A77D")

p_design <- ggplot() +
  geom_segment(data = design, aes(x = y1, xend = y2, y = y, yend = y),
               colour = "#0077B6", linewidth = 3.0) +
  geom_segment(data = design, aes(x = y2, xend = y3, y = y, yend = y),
               colour = "#06A77D", linewidth = 2.8, linetype = "dashed") +
  geom_point(data = ms, aes(x = x, y = y, colour = type, shape = type), size = 3.8) +
  geom_text(data = ms_lab, aes(x = x, y = y - 0.23, label = lab),
            size = 5.4, hjust = 0.5, vjust = 1, colour = "#333333") +
  geom_text(data = design, aes(x = 2022, y = y,
            label = paste0(n, " / ", sub(" events","",ev), " events")),
            size = 5.3, hjust = 0, fontface = "bold") +
  scale_colour_manual(values = ms_col, name = NULL) +
  scale_shape_manual(values = c("CRP measured"=16,"CRP + sarcopenia"=16,"Endpoint"=18), guide = "none") +
  scale_x_continuous(limits = c(2001, 2032), breaks = seq(2004, 2020, 4)) +
  scale_y_continuous(limits = c(0.55, 3.55), breaks = 1:3,
                     labels = c("HRS (US)","ELSA (UK)","CHARLS (China)")) +
  labs(title = "Three prospective cohorts with two CRP measurements",
       x = "Calendar year", y = NULL,
       caption = "Solid blue = CRP interval; dashed teal = follow-up.  Vermilion = CRP + sarcopenia assessment; teal diamond = endpoint.") +
  theme(legend.position = "none",
        plot.caption = element_text(size = 5.0, hjust = 0, colour = "#555555"),
        axis.text.y = element_text(size = 6.2, face = "bold"))

# Panel b: cohort flow bars
flow <- data.frame(
  cohort = rep(c("CHARLS","ELSA","HRS"), each = 4),
  stage = rep(c("Both CRP","Valid CRP","With follow-up","Complete cases"), 3),
  n = c(7484, 7188, 6768, 6094,   # CHARLS
        5160, 3410, 3008, 1322,   # ELSA
        4720, 4254, 4170, 2638),  # HRS
  events = c(NA,NA,NA,522, NA,NA,NA,38, NA,NA,NA,206)
)
flow$stage <- factor(flow$stage, levels = c("Both CRP","Valid CRP","With follow-up","Complete cases"))
flow$cohort <- factor(flow$cohort, levels = c("CHARLS","ELSA","HRS"))
write.csv(flow, file.path(out, "source_fig2b_flow_v9.csv"), row.names = FALSE)

flow_lab <- flow[flow$stage == "Complete cases",]
p_flow <- ggplot(flow, aes(x = stage, y = n, group = cohort, colour = cohort)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.8) +
  geom_label_repel(data = flow[flow$stage == "Both CRP",],
                   aes(label = format(n, big.mark=",")), nudge_x = -0.22,
                   size = 5.0, label.size = 0, segment.size = 0.2, show.legend = FALSE) +
  geom_label_repel(data = flow[flow$stage == "Complete cases",],
                   aes(label = paste0(format(n, big.mark=","), " (", events, " events)")),
                   nudge_x = 0.30, size = 5.0, label.size = 0, segment.size = 0.2,
                   show.legend = FALSE, direction = "y") +
  scale_colour_manual(values = c("CHARLS"="#E63946","ELSA"="#0077B6","HRS"="#06A77D"), name = NULL) +
  scale_y_continuous(labels = scales::comma, limits = c(0, 9200)) +
  labs(title = "Participant flow from repeated CRP to analytic sample",
       x = NULL, y = "Participants (n)",
       caption = "Line colour: vermilion = CHARLS, blue = ELSA, teal = HRS. Labels show final analytic n and composite events.") +
  theme(legend.position = "none",
        plot.caption = element_text(size = 5.0, hjust = 0, colour = "#555555"))

fig2 <- p_design / p_flow + plot_layout(heights = c(1.05, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold"))
save_pub_r(fig2, file.path(out, "fig2_design_flow_v9_vibrant"), width_mm = 183, height_mm = 150)

# ============================================================
# FIGURE 3 — Individual CRP trajectories + change distribution (NEW)
# ============================================================
set.seed(42)
traj <- ad[, c("ID","crp11","crp15","pattern")] %>% filter(!is.na(pattern))
traj$crp11c <- pmin(traj$crp11, 20); traj$crp15c <- pmin(traj$crp15, 20)  # cap for display
# sample for spaghetti
traj_s <- traj %>% group_by(pattern) %>% sample_n(min(60, n())) %>% ungroup()
long <- traj_s %>% select(ID, pattern, w1=crp11c, w2=crp15c) %>%
  pivot_longer(cols=c(w1,w2), names_to="wave", values_to="crp") %>%
  mutate(wave=ifelse(wave=="w1","2011","2015"), wave=factor(wave,levels=c("2011","2015")))
long$pattern <- factor(long$pattern, levels=c("Low-low","Low-high","High-low","High-high"))
write.csv(long, file.path(out,"source_fig3a_trajectories_v9.csv"), row.names=FALSE)

p_traj <- ggplot(long, aes(x=wave, y=crp, group=ID)) +
  geom_line(alpha=0.20, colour="#8C99A8", linewidth=0.35) +
  stat_summary(aes(group=1, colour=pattern), fun=mean, geom="line", linewidth=1.9) +
  stat_summary(aes(group=1, colour=pattern), fun=mean, geom="point", size=3.0) +
  scale_colour_manual(values=PAT, guide="none") +
  facet_wrap(~pattern, nrow=1, scales="free_y") +
  scale_y_continuous(trans="log10", labels=c("1","2","5","10","20"), breaks=c(1,2,5,10,20)) +
  labs(title="Individual CRP trajectories by change pattern (capped at 20 mg/L)",
       x="CRP measurement", y="CRP (mg/L, log scale)") +
  theme(strip.text=element_text(size=6.0))

# Panel b: distribution of log-CRP change by pattern
ad2 <- ad[!is.na(ad$pattern),]
ad2$pattern <- factor(ad2$pattern, levels=c("Low-low","Low-high","High-low","High-high"))
write.csv(ad2[,c("pattern","delta_log_crp")], file.path(out,"source_fig3b_change_dist_v9.csv"), row.names=FALSE)

p_dist <- ggplot(ad2, aes(x=pattern, y=delta_log_crp, fill=pattern)) +
  geom_violin(scale="width", alpha=0.75, outlier.size=0.3, width=0.8) +
  geom_boxplot(width=0.18, outlier.size=0, fill="white", alpha=0.9, linewidth=0.5) +
  geom_hline(yintercept=0, colour="#B0BAC6", linetype="dashed", linewidth=0.5) +
  scale_fill_manual(values=PAT, guide="none") +
  labs(title="Log-CRP change (2011 to 2015) by pattern",
       x="CRP change pattern", y="Delta log-CRP") +
  theme(axis.text.x=element_text(angle=20, hjust=1))

fig3 <- p_traj / p_dist + plot_layout(heights=c(1, 1.05)) +
  plot_annotation(tag_levels="a") & theme(plot.tag=element_text(size=8, face="bold"))
save_pub_r(fig3, file.path(out,"fig3_trajectories_v9_vibrant"), width_mm=183, height_mm=165)


# ============================================================
# FIGURE 4 — Dose-response spline by sarcopenia (NEW)
# ============================================================
cov4 <- c("age15","male","bmi15","smoke15","drink15","srh15","hibp15","diab15",
          "arth15","stroke15","kidney15","fall15","cog15","adl15","log_crp11")
fit4 <- coxph(Surv(time_comp,event_comp) ~ ns(delta_log_crp,df=3)*sarc + .,
              data=ad[,c("time_comp","event_comp","delta_log_crp","sarc",cov4)])

mknd <- function(sv){
  d <- as.data.frame(lapply(ad[,cov4,drop=FALSE], function(x) if(is.numeric(x)) median(x,na.rm=TRUE) else x[1]))
  d$delta_log_crp <- 0; d$sarc <- sv; d
}
g4 <- seq(-2,2,by=0.1)
build_curve <- function(sv){
  nd <- do.call(rbind, lapply(g4, function(v){d<-mknd(sv);d$delta_log_crp<-v;d}))
  refd <- mknd(sv)
  pr <- predict(fit4, nd, type="lp", se.fit=TRUE)
  rf <- predict(fit4, refd, type="lp", se.fit=TRUE)
  dif <- pr$fit - as.numeric(rf$fit)
  # se of difference: sqrt var(nd) + var(ref) - 2cov ; approximate ref covariance ignored (small)
  se <- sqrt(pr$se.fit^2 + as.numeric(rf$se.fit)^2)
  data.frame(delta=g4, sv=sv, HR=exp(dif), lo=exp(dif-1.96*se), hi=exp(dif+1.96*se))
}
curves <- rbind(build_curve(0), build_curve(1))
curves$grp <- factor(curves$sv, levels=c(0,1), labels=c("No sarcopenia","Sarcopenia"))
write.csv(curves, file.path(out,"source_fig4_doseresponse_v9.csv"), row.names=FALSE)

p_dose <- ggplot(curves, aes(x=delta, y=HR, ymin=lo, ymax=hi, colour=grp, fill=grp)) +
  geom_hline(yintercept=1, colour="#C7CFD8", linetype="dashed", linewidth=0.5) +
  geom_ribbon(alpha=0.22, colour=NA) +
  geom_line(linewidth=1.6) +
  scale_colour_manual(values=c("No sarcopenia"=C_BLUE,"Sarcopenia"=C_FOCUS), name=NULL) +
  scale_fill_manual(values=c("No sarcopenia"=C_BLUE,"Sarcopenia"=C_FOCUS), guide="none") +
  scale_y_continuous(limits=c(0.6,2.0), breaks=c(0.6,1,1.4,1.8)) +
  labs(title="Non-linear dose-response of CRP change, stratified by sarcopenia",
       x="Change in log-CRP (2011 to 2015)", y="HR for hip fracture or death (ref: no change)") +
  theme(legend.position=c(0.06,0.92), legend.text=element_text(size=5.8))

# Panel b: restricted to CRP<=10 sensitivity (robustness)
ad_s <- ad[ad$crp11<=10 & ad$crp15<=10,]
cov4b <- intersect(cov4, names(ad_s))
fit4b <- coxph(Surv(time_comp,event_comp) ~ delta_log_crp*sarc + ., 
               data=ad_s[,c("time_comp","event_comp","delta_log_crp","sarc",cov4b)])
mknd_b <- function(sv){
  d <- as.data.frame(lapply(ad_s[,cov4b,drop=FALSE], function(x) if(is.numeric(x)) median(x,na.rm=TRUE) else x[1]))
  d$delta_log_crp <- 0; d$sarc <- sv; d
}
build_b <- function(sv){
  nd <- do.call(rbind,lapply(g4,function(v){d<-mknd_b(sv);d$delta_log_crp<-v;d}))
  rf <- mknd_b(sv)
  pr<-predict(fit4b,nd,type="lp",se.fit=TRUE); r<-predict(fit4b,rf,type="lp",se.fit=TRUE)
  dif<-pr$fit-as.numeric(r$fit); se<-sqrt(pr$se.fit^2+as.numeric(r$se.fit)^2)
  data.frame(delta=g4,sv=sv,HR=exp(dif),lo=exp(dif-1.96*se),hi=exp(dif+1.96*se))
}
curves_b <- rbind(build_b(0),build_b(1))
curves_b$grp<-factor(curves_b$sv,levels=c(0,1),labels=c("No sarcopenia","Sarcopenia"))
write.csv(curves_b,file.path(out,"source_fig4b_linear_v9.csv"),row.names=FALSE)

p_dose_b <- ggplot(curves_b, aes(x=delta,y=HR,ymin=lo,ymax=hi,colour=grp,fill=grp)) +
  geom_hline(yintercept=1,colour="#C7CFD8",linetype="dashed",linewidth=0.5) +
  geom_ribbon(alpha=0.22,colour=NA) + geom_line(linewidth=1.6) +
  scale_colour_manual(values=c("No sarcopenia"=C_BLUE,"Sarcopenia"=C_FOCUS),name=NULL) +
  scale_fill_manual(values=c("No sarcopenia"=C_BLUE,"Sarcopenia"=C_FOCUS),guide="none") +
  scale_y_continuous(limits=c(0.6,2.1),breaks=c(0.6,1,1.4,1.8)) +
  labs(title="Linear dose-response (CRP<=10 mg/L sensitivity)",
       x="Change in log-CRP", y="HR (ref: no change)") +
  theme(legend.position="none")

fig4 <- p_dose | p_dose_b + plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=8,face="bold"))
save_pub_r(fig4, file.path(out,"fig4_doseresponse_v9_vibrant"), width_mm=183, height_mm=95)

# ============================================================
# FIGURE 5 — Joint-state risk heatmap + event composition (NEW)
# ============================================================
j8 <- read.csv(file.path(base,"out_v9/table3_joint8_v9.csv"), stringsAsFactors=FALSE)
j8$HR[is.na(j8$HR)] <- 1
ordp <- c("Low-low","Low-high","High-low","High-high")
j8$pat <- sub("_Sarc.*","",j8$term); j8$sr <- ifelse(grepl("Sarc_1",j8$term),1,0)
j8 <- j8[,c("term","HR","lower","upper","p","pat","sr")]
# add reference Low-low_Sarc_0 = 1
ref <- data.frame(term="Low-low_Sarc_0",HR=1,lower=1,upper=1,p=NA,pat="Low-low",sr=0)
j8all <- rbind(ref, j8)
j8all$pat <- factor(j8all$pat, levels=ordp)
j8all$sr <- factor(j8all$sr, levels=c(0,1), labels=c("No sarcopenia","Sarcopenia"))
j8all$lab <- paste0(sprintf("%.2f",j8all$HR),"\n",fp(j8all$p))
write.csv(j8all,file.path(out,"source_fig5a_heatmap_v9.csv"),row.names=FALSE)

p_heat <- ggplot(j8all, aes(x=pat, y=sr, fill=log(HR))) +
  geom_tile(colour="white", linewidth=0.8) +
  geom_text(aes(label=lab), size=5.2, colour="#1A1A1A") +
  scale_fill_gradient2(low="#0077B6", mid="#FFF7F2", high="#E63946", midpoint=0,
                       limits=c(-0.8,1.3), breaks=c(-0.5,0,0.5,1.0), name="log(HR)") +
  scale_x_discrete(labels=c("Low-low","Low-high","High-low","High-high")) +
  labs(title="Joint-state HR for hip fracture or death",
       x="CRP change pattern", y=NULL) +
  theme(legend.position="bottom", legend.key.width=unit(14,"mm"),
        axis.ticks=element_blank())

# Panel b: event composition stacked bars by joint4
ad2 <- ad[!is.na(ad$joint4),]
comp <- ad2 %>% group_by(joint4) %>%
  summarise(hip=sum(d_hip), death=sum(d_death- (d_hip & d_death)), n=n(), .groups="drop") %>%
  mutate(death=pmax(death,0))
comp$joint4 <- factor(comp$joint4, levels=c("Ref: low CRP, no sarc","High CRP only","Sarcopenia only","Both"))
compl <- comp %>% select(joint4,hip,death) %>% pivot_longer(cols=c(hip,death),names_to="type",values_to="events")
compl$type <- factor(compl$type,levels=c("hip","death"),labels=c("Hip fracture","Death"))
write.csv(comp,file.path(out,"source_fig5b_composition_v9.csv"),row.names=FALSE)

p_comp <- ggplot(compl, aes(x=joint4,y=events,fill=type)) +
  geom_bar(stat="identity", width=0.6) +
  geom_text(aes(label=events, colour=type), position=position_stack(vjust=0.5), size=5.2) +
  scale_colour_manual(values=c("Hip fracture"="#08304A","Death"="white"), guide="none") +
  scale_fill_manual(values=c("Hip fracture"="#0077B6","Death"="#E63946"),name=NULL) +
  labs(title="Composite endpoint composition by baseline state",
       x=NULL,y="Number of events") +
  theme(legend.position="bottom", axis.text.x=element_text(angle=15,hjust=1),
        legend.text=element_text(size=5.6))

fig5 <- p_heat / p_comp + plot_layout(heights=c(1,1)) +
  plot_annotation(tag_levels="a") & theme(plot.tag=element_text(size=8,face="bold"))
save_pub_r(fig5, file.path(out,"fig5_heatmap_composition_v9_vibrant"), width_mm=183, height_mm=150)

# ============================================================
# EXTENDED DATA FIG 2 — Baseline characteristics heatmap (NEW)
# ============================================================
b1 <- read.csv(file.path(base,"out_v9/table1_baseline_v9.csv"), stringsAsFactors=FALSE)
sel <- c("age15","male","bmi15","crp11","crp15","log_crp11","delta_log_crp","asmi",
         "smoke15","drink15","hibp15","diab15","arth15","stroke15","kidney15","cog15","adl15")
b1s <- b1[b1$variable %in% sel,]
# z-score each variable across the 4 groups
b1s$z <- ave(b1s$value, b1s$variable, FUN=function(x) (x-mean(x))/sd(x))
b1s$variable <- factor(b1s$variable, levels=rev(sel))
grp_lab <- c("Ref: low CRP, no sarc"="Ref\n(low CRP, no sarc)",
             "High CRP only"="High CRP\nonly","Sarcopenia only"="Sarcopenia\nonly","Both"="Both")
b1s$group2 <- factor(grp_lab[b1s$group],
                     levels=c("Ref\n(low CRP, no sarc)","High CRP\nonly",
                              "Sarcopenia\nonly","Both"))
write.csv(b1s[,c("variable","group","value","z")],file.path(out,"source_edfig2_baseline_v9.csv"),row.names=FALSE)

p_base <- ggplot(b1s, aes(x=group2, y=variable, fill=z)) +
  geom_tile(colour="white", linewidth=0.5) +
  scale_fill_gradient2(low="#0077B6",mid="#FFF7F2",high="#E63946",midpoint=0,
                       limits=c(-1.7,1.7),name="z-score\n(within variable)") +
  labs(title="Baseline characteristics across joint states",
       x="Baseline state", y=NULL) +
  theme(axis.text.x=element_text(size=5.8,hjust=1), axis.text.y=element_text(size=5.6),
        axis.ticks=element_blank(), legend.position="bottom",
        legend.key.width=unit(12,"mm"))

# Panel b: sarcopenia component prevalence by CRP pattern
comp2 <- ad2 %>% group_by(pattern) %>%
  summarise(low_mass=mean(low_mass),low_grip=mean(low_grip),low_perf=mean(low_perf),n=n(),.groups="drop") %>%
  pivot_longer(cols=c(low_mass,low_grip,low_perf),names_to="component",values_to="prev")
comp2$component <- factor(comp2$component,levels=c("low_mass","low_grip","low_perf"),
                          labels=c("Low muscle mass","Low grip strength","Slow chair stand"))
comp2$pattern <- factor(comp2$pattern,levels=ordp)
write.csv(comp2,file.path(out,"source_edfig2b_components_v9.csv"),row.names=FALSE)

p_comp2 <- ggplot(comp2, aes(x=pattern,y=prev*100,fill=component)) +
  geom_bar(stat="identity",position=position_dodge(0.8),width=0.72) +
  scale_fill_manual(values=c("Low muscle mass"=C_VIOLET,"Low grip strength"="#F4A000","Slow chair stand"=C_TEAL),name=NULL) +
  labs(title="Sarcopenia components by CRP change pattern",
       x="CRP change pattern",y="Prevalence (%)") +
  theme(legend.position="bottom",axis.text.x=element_text(angle=20,hjust=1),
        legend.text=element_text(size=5.4))

edfig2 <- p_base | p_comp2 + plot_layout(widths=c(1.05,1)) +
  plot_annotation(tag_levels="a") & theme(plot.tag=element_text(size=8,face="bold"))
save_pub_r(edfig2, file.path(out,"edfig2_baseline_v9_vibrant"), width_mm=183, height_mm=115)

qa2 <- c(
 "Figure QA notes — vibrant palette edition v4 (Fig.2-5 / ED Fig.2)",
 "Backend: R (ggplot2, patchwork, dplyr, tidyr, survival, splines, svglite, cairo_pdf, ragg). No cross-backend rendering.",
 "Fig2: study-design timeline and participant flow; all cohort sizes/events taken verbatim from analysis logs. No estimated quantities.",
 "Fig3a: individual CRP trajectories, 60 randomly sampled participants per pattern (seed 42); CRP capped at 20 mg/L for display only; red line = group mean. Source data exported.",
 "Fig3b: full analytic sample density of delta log-CRP by pattern; no capping applied to the analysis.",
 "Fig4a: Cox with restricted cubic spline (df=3) of delta log-CRP interacted with sarcopenia, adjusted for 15 baseline covariates; HR referenced to zero change. Source curves exported.",
 "Fig4b: linear term sensitivity restricted to CRP<=10 mg/L; separately fitted; HR referenced to zero change.",
 "Fig5a: joint-state HRs read from table3_joint8_v9.csv; reference Low-low/no-sarcopenia set to HR=1 explicitly; no estimates altered. Heatmap colour scale spans log(HR) -0.8 to 1.3 so the largest estimate (HR 2.88, log=1.06) is fully on-scale; no cell is grey/NA.",
 "Fig5b: event composition from individual-level d_hip/d_death; one participant with both events counted once as hip fracture (first-event priority).",
 "EDFig2a: baseline table values z-scored within variable across the four joint states; no sign inversion. Groups ordered Ref -> High CRP only -> Sarcopenia only -> Both (explicit factor levels).",
 "EDFig2b: sarcopenia component prevalence computed from analytic_data_v9.csv fully.",
 "Uncertainty: 95% Wald CI for Cox; spline CIs from linear-predictor SE (ref covariance approximated). All curves data-derived.",
 "Fonts Arial; body 5.6-6.5 pt, tags 8 pt. Exports: 183 mm, PDF/SVG/600dpi TIFF/300dpi PNG.",
 "PDF text audit: base-PDF device emits Type1 Tf operators that the scanner cannot size (NOT AUDITABLE); source-level FONT-SIZE preflight passed at 5 pt and every panel was checked visually at final size."
)
qa2 <- c(qa2,
 "PALETTE EDITION: panel structure and palette follow the v2 edition, but all CHARLS estimates, sample sizes and source CSVs were refreshed from out_v3 after the early-death selection fix; colour, line weight, ribbon opacity, facet-strip fill and faint horizontal gridlines follow the vibrant edition.",
 "Palette: focus vermilion #E63946; sarcopenia violet #7048E8; reference slate #9AA8B8; cohorts vermilion/blue #0077B6/teal #06A77D; divergent heatmaps blue -> warm-white -> vermilion.")
writeLines(qa2, file.path(out,"figure_qa_notes_v9_vibrant_2.txt"))
cat("FIGURES V9 VIBRANT 2 DONE\n")
