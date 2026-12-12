# CRP trajectories, sarcopenia, and hip fracture or death

Analysis code and research-use web calculator for a multi-cohort study of repeated
C-reactive protein (CRP), estimated muscle mass, and the composite outcome of hip
fracture or death in community-dwelling older adults.

**Design.** CHARLS (2011-2015 Chinese cohort) was the derivation cohort; ELSA and HRS
were external validation cohorts. Exposure: baseline log-CRP and change in log-CRP
(delta) between two waves, categorised as low-low / low-high / high-low / high-high
using 3 mg/L. Sarcopenia: AWGS 2019 confirmed definition (low estimated ASMI plus low
grip strength or low physical performance). Outcome: first hip fracture or death.

**What is here**

- `R/` - final analysis scripts (v9 chain) for CHARLS, ELSA, HRS and the five-predictor
  prognostic model, plus figure-generating scripts in `R/figures/`.
- `sql/` - HRS death-extraction queries (PostgreSQL `\copy`).
- `data_prep/` - data-inspection helpers.
- `results/` - aggregate result tables only (no individual participant records).
- `calculator/` - standalone copy of the web calculator (the deployed version is at
  repository root as `index.html` / `index_zh.html`).

**What is deliberately NOT here**

- No patient-level data. CHARLS/ELSA/HRS microdata are restricted by their data-use
  agreements; `*_analytic_v9.csv`, `*_obj*.rds` and raw `.dta/.RData` files are excluded.
- No manuscript or manuscript-building scripts. Unpublished text is not distributed.
- No session artefacts (logs, audit notes, temporary probes).

**Reproducibility / environment**

R 4.6.2; packages `survival`, `rms`, `Hmisc`, `ggplot2`, `patchwork`, `haven`, `dplyr`,
`tidyr`, `splines`, `ragg`, `svglite`, `ggrepel`. Data are expected under a directory
given by `CRP_ROOT` (containing `_probe_data/` and `crp_analysis/out_*`) and figures
under `CRP_FIG_ROOT`. These are read from environment variables; no absolute local
paths remain in the code. Analyse in the order:

```
Rscript R/analysis_v9.R
Rscript R/analysis_elsa_v9.R
Rscript R/analysis_hrs_v9.R
Rscript R/prediction_model_v1.R
Rscript R/pred_figures_v1.R
Rscript R/figures/make_figures_v9_vibrant_1.R
Rscript R/figures/make_figures_v9_vibrant_2.R
```

**Web calculator.** Research use only. Predictors: age, sex, baseline CRP, follow-up
CRP, and sarcopenia. Outputs 3- and 5-year absolute risks of the **composite endpoint**
from frozen CHARLS coefficients; discrimination Harrell C-index 0.747 (bootstrap
0.745), calibration slope 0.99. In external cohorts discrimination was preserved
(C-index ELSA 0.78, HRS 0.63) but absolute risk was not transportable (observed /
expected 0.21 and 0.48). Most composite events were deaths. The calculator must not
be used for clinical decisions or as a hip-fracture-specific predictor.

**License.** MIT for code; data remain under their originating licences / DUAs.
