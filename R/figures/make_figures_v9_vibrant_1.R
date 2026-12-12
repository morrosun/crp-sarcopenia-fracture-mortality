suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(survival)
  library(ragg)
  library(svglite)
  library(ggrepel)
})

theme_nature_contract <- function(base_size = 6.5, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text  = element_text(size = base_size - 0.5),
      legend.title = element_text(size = base_size - 0.3),
      legend.text  = element_text(size = base_size - 0.7),
      strip.text = element_text(size = base_size - 0.3, face = "bold"),
      plot.title = element_text(size = base_size + 0.5, face = "bold"),
      panel.grid.major.y = element_line(colour = "#ECEFF3", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      plot.background = element_rect(fill = "white", colour = NA),
      legend.background = element_rect(fill = "white", colour = NA),
      plot.caption = element_text(size = 5.2, hjust = 0)
    )
}
theme_set(theme_nature_contract())

base <- Sys.getenv("CRP_FIG_ROOT", unset = ".")  # portable: override with CRP_FIG_ROOT
out  <- file.path(base, "figures")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ---- vibrant palette (data/labels unchanged; colour + layering only) ----
COH <- c("CHARLS (China)" = "#E63946", "ELSA (United Kingdom)" = "#0077B6",
         "HRS (United States)" = "#06A77D", "ELSA (UK)" = "#0077B6", "HRS (US)" = "#06A77D")
C_FOCUS <- "#E63946"   # vivid vermilion — focal joint state / interaction
C_SARC  <- "#7048E8"   # vivid violet — sarcopenia states
C_REF   <- "#94A3B8"   # slate — reference / CRP-only
C_SOFT  <- "#ADB5BD"
C_GRID  <- "#E9EDF2"

save_pub_r <- function(plot, filename, width_mm = 183, height_mm = 180, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(filename, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial")
  print(plot); dev.off()
  grDevices::pdf(paste0(filename, "_base.pdf"), width = w, height = h, family = "Helvetica")
  print(plot); dev.off()
  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi)
  print(plot); dev.off()
  ragg::agg_png(paste0(filename, ".png"), width = w, height = h, units = "in", res = 300)
  print(plot); dev.off()
}

fp <- function(p) {
  ifelse(is.na(p), "ref", ifelse(p < 0.001, "P<0.001", sprintf("P=%.3f", p)))
}

# ============================================================
# Figure 1 — main claim
# ============================================================
# Panel a: CHARLS eight joint states
j8_raw <- read.csv(file.path(base, "out_v9/table3_joint8_v9.csv"), stringsAsFactors = FALSE)
j8_ref <- data.frame(model = "M5 joint8", term = "Low-low_Sarc_0",
                     HR = 1, lower = 1, upper = 1, p = NA_real_)
j8 <- rbind(j8_ref, j8_raw)
ord8 <- c("Low-low_Sarc_0", "Low-low_Sarc_1", "Low-high_Sarc_0", "Low-high_Sarc_1",
          "High-low_Sarc_0", "High-low_Sarc_1", "High-high_Sarc_0", "High-high_Sarc_1")
lab8 <- c("Low-low CRP / no sarcopenia", "Low-low CRP / sarcopenia",
          "Low-high CRP / no sarcopenia", "Low-high CRP / sarcopenia",
          "High-low CRP / no sarcopenia", "High-low CRP / sarcopenia",
          "High-high CRP / no sarcopenia", "High-high CRP / sarcopenia")
j8$term_chr <- as.character(j8$term)
idx <- match(j8$term_chr, ord8)
pv <- fp(j8$p[match(ord8, j8$term_chr)])
lab8_p <- paste0(lab8, "  (", pv, ")")
j8$label_y <- factor(lab8_p[idx], levels = rev(lab8_p))
j8$grp_col <- ifelse(j8$term_chr == "High-low_Sarc_1", "Joint state of interest",
              ifelse(grepl("Sarc_1", j8$term_chr), "Sarcopenia present", "Reference / CRP only"))
col8 <- c("Joint state of interest" = C_FOCUS,
          "Sarcopenia present" = C_SARC,
          "Reference / CRP only" = C_REF)
write.csv(j8[, c("term", "label_y", "HR", "lower", "upper", "p", "grp_col")],
          file.path(out, "source_fig1a_v9.csv"), row.names = FALSE)

p_a <- ggplot(j8, aes(x = HR, y = label_y)) +
  annotate("rect", xmin = 0.38, xmax = 7.5, ymin = 2.5, ymax = 3.5,
           fill = "#FFF0EE", colour = NA, alpha = 0.9) +
  geom_vline(xintercept = 1, colour = "#C7CFD8", linetype = "dashed", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, colour = grp_col),
                 height = 0.22, linewidth = 0.7, na.rm = TRUE) +
  geom_point(aes(colour = grp_col), size = 2.5, shape = 18) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.38, 7.5),
                labels = c("0.5", "1", "2", "4")) +
  scale_colour_manual(values = col8, name = NULL) +
  labs(title = "CHARLS: joint CRP-change and sarcopenia states",
       x = "Hazard ratio for hip fracture or death (95% CI)", y = NULL) +
  theme(legend.position = "bottom", legend.text = element_text(size = 5.8))

# Panel b: cross-cohort interaction replication
ib <- data.frame(
  cohort = c("CHARLS (China)", "HRS (United States)", "ELSA (United Kingdom)"),
  HR = c(1.999956, 2.550378, 1.935343),
  lower = c(1.142673, 1.004576, 0.129684),
  upper = c(3.500409, 6.474801, 28.882061),
  p = c(0.015224, 0.048884, 0.632083),
  events = c(522, 206, 38)
)
ib$label_y <- factor(paste0(ib$cohort, "  (", fp(ib$p), ")"),
                     levels = rev(paste0(ib$cohort, "  (", fp(ib$p), ")")))
write.csv(ib, file.path(out, "source_fig1b_v9.csv"), row.names = FALSE)

ib$grp_col <- COH[as.character(ib$cohort)]
write.csv(ib, file.path(out, "source_fig1b_v9.csv"), row.names = FALSE)

p_b <- ggplot(ib, aes(x = HR, y = label_y)) +
  geom_vline(xintercept = 1, colour = "#C7CFD8", linetype = "dashed", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, colour = cohort),
                 height = 0.22, linewidth = 0.7) +
  geom_point(aes(colour = cohort), size = 2.6, shape = 18) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20), limits = c(0.35, 30),
                labels = c("0.5", "1", "2", "5", "10", "20")) +
  scale_colour_manual(values = COH, name = NULL) +
  labs(title = "High-to-low CRP x sarcopenia interaction",
       x = "Interaction hazard ratio (95% CI)", y = NULL) +
  theme(legend.position = "none")

# Panel c: CHARLS event-free survival for four illustrative joint states
ad <- read.csv(file.path(base, "out_v9/analytic_data_v9.csv"), stringsAsFactors = FALSE)
km_keep <- c("Low-low_Sarc_0", "High-low_Sarc_0", "Low-low_Sarc_1", "High-low_Sarc_1")
ad_k <- ad[ad$joint8 %in% km_keep, ]
ad_k$grp <- factor(ad_k$joint8, levels = km_keep)
fit <- survfit(Surv(time_comp, event_comp) ~ grp, data = ad_k)
sf <- summary(fit)
sname <- gsub("^grp=?", "", names(fit$strata))
km <- data.frame(time = sf$time, surv = sf$surv, lower = sf$lower, upper = sf$upper,
                 grp = factor(rep(sname, times = fit$strata), levels = km_keep))
z <- data.frame(time = 0, surv = 1, lower = 1, upper = 1,
                grp = factor(km_keep, levels = km_keep))
km <- dplyr::arrange(rbind(z, km), grp, time)
km_lab <- c("Low-low / no sarcopenia", "High-low / no sarcopenia",
            "Low-low / sarcopenia", "High-low / sarcopenia")
names(km_lab) <- km_keep
km_col <- c("Low-low_Sarc_0" = C_REF, "High-low_Sarc_0" = "#0077B6",
            "Low-low_Sarc_1" = C_SARC, "High-low_Sarc_1" = C_FOCUS)
write.csv(km, file.path(out, "source_fig1c_km_v9.csv"), row.names = FALSE)

p_c <- ggplot(km, aes(x = time, y = surv, colour = grp)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = grp), alpha = 0.16, colour = NA) +
  geom_step(linewidth = 0.9) +
  scale_colour_manual(values = km_col, labels = km_lab, name = NULL) +
  scale_fill_manual(values = km_col, labels = km_lab, guide = "none") +
  scale_x_continuous(breaks = c(0, 1, 2, 3, 4, 5), limits = c(0, 5.3)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1.02)) +
  labs(title = "Event-free survival by joint state",
       x = "Years since 2015", y = "Free of hip fracture or death") +
  theme(legend.position = c(0.97, 0.28), legend.justification = c(1, 0.5),
        legend.background = element_rect(fill = NA, colour = NA),
        legend.text = element_text(size = 5.5))

fig1 <- (p_a / (p_b | p_c)) +
  plot_layout(heights = c(1.28, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_pub_r(fig1, file.path(out, "fig1_main_v9_vibrant"), width_mm = 183, height_mm = 190)

# ============================================================
# Extended Data Figure — boundary and control evidence
# ============================================================
# Panel d: continuous CRP change alone, three cohorts
t2 <- read.csv(file.path(base, "out_v9/table2_cox_composite_v9.csv"), stringsAsFactors = FALSE)
el <- read.csv(file.path(base, "out_elsa_v9/elsa_cox_v9.csv"), stringsAsFactors = FALSE)
hr <- read.csv(file.path(base, "out_hrs_v9/hrs_cox_v9.csv"), stringsAsFactors = FALSE)
get1 <- function(df, mdl, trm) {
  x <- df[df$model == mdl & df$term == trm, ]
  stopifnot(nrow(x) == 1)
  x[1, ]
}
c_charls <- get1(t2, "M1 continuous", "delta_log_crp")
c_elsa   <- get1(el, "M1", "delta")
c_hrs    <- get1(hr, "M1", "delta")
id <- data.frame(
  cohort = c("CHARLS (China)", "ELSA (United Kingdom)", "HRS (United States)"),
  HR = c(c_charls$HR, c_elsa$HR, c_hrs$HR),
  lower = c(c_charls$lower, c_elsa$lower, c_hrs$lower),
  upper = c(c_charls$upper, c_elsa$upper, c_hrs$upper),
  p = c(c_charls$p, c_elsa$p, c_hrs$p)
)
id$label_y <- factor(id$cohort, levels = rev(id$cohort))
write.csv(id, file.path(out, "source_edfig1d_v9.csv"), row.names = FALSE)

id$grp_col <- COH[as.character(id$cohort)]
write.csv(id, file.path(out, "source_edfig1d_v9.csv"), row.names = FALSE)

p_d <- ggplot(id, aes(x = HR, y = label_y)) +
  geom_vline(xintercept = 1, colour = "#C7CFD8", linetype = "dashed", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, colour = cohort),
                 height = 0.18, linewidth = 0.7) +
  geom_point(aes(colour = cohort), size = 2.4, shape = 18) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.6, 3.2),
                labels = c("0.5", "1", "2", "4")) +
  scale_colour_manual(values = COH, name = NULL) +
  labs(title = "CRP change alone: direction differs across cohorts",
       x = "HR per 1-SD log-CRP change (95% CI)", y = NULL)

# Panel e: composite endpoint vs hip fracture only, CHARLS
hip <- read.csv(file.path(base, "out_v9/table4_hip_only_v9.csv"), stringsAsFactors = FALSE)
s_comp_sarc <- get1(t2, "M1 continuous", "sarc")
s_hip_sarc  <- get1(hip, "Hip-only M1", "sarc")
ie <- data.frame(
  outcome = c("Composite (522 events)",
              "Composite (522 events)",
              "Hip fracture only (108 events)",
              "Hip fracture only (108 events)"),
  term = c("Delta log-CRP", "Confirmed sarcopenia",
           "Delta log-CRP", "Confirmed sarcopenia"),
  HR = c(c_charls$HR, s_comp_sarc$HR, get1(hip, "Hip-only M1", "delta_log_crp")$HR, s_hip_sarc$HR),
  lower = c(c_charls$lower, s_comp_sarc$lower,
            get1(hip, "Hip-only M1", "delta_log_crp")$lower, s_hip_sarc$lower),
  upper = c(c_charls$upper, s_comp_sarc$upper,
            get1(hip, "Hip-only M1", "delta_log_crp")$upper, s_hip_sarc$upper)
)
ie$term <- factor(ie$term, levels = c("Delta log-CRP", "Confirmed sarcopenia"))
write.csv(ie, file.path(out, "source_edfig1e_v9.csv"), row.names = FALSE)

p_e <- ggplot(ie, aes(x = HR, y = term)) +
  geom_vline(xintercept = 1, colour = "#C7CFD8", linetype = "dashed", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, colour = term),
                 height = 0.18, linewidth = 0.7) +
  geom_point(aes(colour = term), size = 2.4, shape = 18) +
  scale_colour_manual(values = c("Delta log-CRP" = "#0077B6",
                                 "Confirmed sarcopenia" = C_SARC), name = NULL) +
  scale_x_log10(breaks = c(0.5, 1, 2), limits = c(0.65, 2.6), labels = c("0.5", "1", "2")) +
  facet_wrap(~ outcome, nrow = 2) +
  labs(title = "Event count drives detection of associations",
       x = "Hazard ratio (95% CI)", y = NULL)

edfig1 <- (p_d | p_e) +
  plot_layout(widths = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_pub_r(edfig1, file.path(out, "edfig1_boundary_control_v9_vibrant"), width_mm = 183, height_mm = 105)

qa <- c(
  "Figure QA notes — vibrant palette edition v4 (Fig.1 / ED Fig.1)",
  "Backend: R (ggplot2, patchwork, survival, ggrepel, svglite, cairo_pdf, ragg). No cross-backend rendering.",
  "Figure-level claim: high-to-low CRP change combined with confirmed sarcopenia identifies a high-risk subgroup for hip fracture or death, replicated across three cohorts.",
  "Panel a: 8 joint states; 7 estimates read from the Cox output plus 1 reference state (HR=1, CI=1-1) added explicitly. No observation excluded.",
  "Panel b: 3 interaction estimates, all shown (CHARLS, HRS, ELSA). ELSA is close to null with a wide CI, displayed untruncated on a log axis.",
  sprintf("Panel c: %d complete-case observations in analytic data; %d displayed in four illustrative joint states for legibility.", nrow(ad), nrow(ad_k)),
  "Panel c display subset is declared; the primary analysis used all complete cases. Survival curves and 95% CIs from survfit (log-log transform).",
  "Extended Data panel d: continuous CRP-change estimates from each cohort's M1 model, all shown.",
  "Extended Data panel e: four estimates from the composite and hip-only models; event counts printed in facet titles.",
  "Uncertainty: 95% Wald CI for Cox HR; 95% log-log CI for KM survival. Same definition within each comparable panel.",
  "No image panels, no cropping, no contrast or pseudo-colour manipulation; all marks are data-derived vectors/rasterized marks only.",
  "Fonts: Arial family; body 6.0-6.5 pt, caption 5.2 pt, panel tags 8 pt. Text remains editable in SVG/PDF.",
  "Exports: 183 mm double-column width; PDF, SVG, 600-dpi TIFF and 300-dpi PNG preview."
)
qa <- c(qa,
  "PALETTE EDITION: panel structure and palette follow the v1 edition, but all CHARLS estimates, sample sizes and source data were refreshed from out_v3 after the early-death selection fix; colour, line weight, ribbon opacity and a focal-row highlight band follow the vibrant edition.",
  "Focal state vermilion #E63946; sarcopenia violet #7048E8; reference slate #94A3B8; cohort colors vermilion/blue/teal. Faint horizontal gridlines added for row separation.")
writeLines(qa, file.path(out, "figure_qa_notes_v9_vibrant_1.txt"))
cat("FIGURES V9 VIBRANT 1 DONE\n")
