#===============================================================================
#  Unmanaged plastic waste and dengue burden in Sri Lanka
#  PUBLIC REPLICATION SCRIPT: exposure–response pooling and backward attribution
#
#  HOW TO RUN
#    1. Download the repository (green "Code" button -> "Download ZIP") and unzip.
#    2. In R/RStudio, set the working directory to the repository root, e.g.
#         setwd("~/Downloads/dengue-plastic-attributable-burden-main")
#    3. source("1.0_NM_DLNM_attribution.R", echo = TRUE)
#    Results are written to ./output
#
#  DATA AVAILABILITY
#  Weekly notified dengue cases and entomological (BI_waste) surveillance
#  records are held by the National Dengue Control Unit, Sri Lanka, and cannot
#  be shared. Stage 1 models and the week-level attribution were therefore run
#  privately. This repository shares only derived, non-identifiable objects in
#  data/coi_derived_objects.rds:
#    - model_intermediates    Stage 1 district coefficients and covariances
#                             (3-parameter overall curve; 9-parameter full
#                             cross-basis)
#    - beta_pool, V_pool      pooled 9-parameter coefficients (REML)
#    - draws, n_sim           5,000 Monte Carlo draws of beta (seed 2026)
#    - an_point               district x year x reference attributable numbers
#    - an_draws               district x year x reference x draw attributable
#                             numbers
#    - population_by_district 2024 census population
#    - pilot_survey, pilot_plastic_counts  published pilot survey (used by 2.0)
#    - ref_diag, settings     reference diagnostics and analysis settings
#  Annual district case totals in an_point/an_draws match the level of NDCU's
#  published district statistics.
#
#  Sections
#    0. Settings and loading the derived objects
#    1. Stage 1 inputs (district DLNM coefficients, fitted privately)
#    2. Stage 2: multivariate random-effects meta-analysis (REML), refitted
#    3. Pooled exposure–response curve (figure)
#    4. Backward attribution (main analysis and reference-percentile sensitivity)
#    5. Outputs and reproducibility checks
#
#  Downstream: 2.0_NM_attribution_COI.R is run in the SAME R session after this
#  script and requires:
#    beta_pool, V_pool, draws, n_sim, make_ref_row, run_attribution, cen_main,
#    cen_sens, res_main, sens_all, outcome_from, an_point, an_draws,
#    population_by_district, pilot_survey, pilot_plastic_counts
#
#  ---------------------------------------------------------------------------
#  METHODS SUMMARY (full analysis, including the private steps)
#  ---------------------------------------------------------------------------
#  Data. Weekly notified dengue cases, district population (2024 census, held
#  constant) and the waste-specific Breteau Index (BI_waste) for each district,
#  2023–2025. Outcomes are modelled for 2024–2025 (104 weeks). 2023 is used only
#  as a lag buffer, so that every outcome week has a complete 12-week exposure
#  history.
#
#  Exposure scaling. Exposure is a rescaled within-district percentile based on
#  the empirical cumulative distribution function (ECDF) of each district's
#  weekly series (2023–2025):
#      E_dt = 100 * (F_d(x_dt) - F_d(min x_d)) / (1 - F_d(min x_d))
#  This maps the district minimum to 0 and the maximum to 100. A reference of
#  10 is a fixed point on this rescaled axis. It is not the value below which
#  10% of weeks fall.
#
#  Stage 1 (private). For each district, a quasi-Poisson GLM on 2024–2025:
#      log E[Y_dt] = log(Pop_d) + cb(E_dt, lag 0–12) + ns(t, df = 8)
#    - Exposure dimension: natural cubic spline, knots at 25 and 75, boundary
#      knots at 0 and 100 (3 df).
#    - Lag dimension: natural cubic spline, one internal knot at lag 4, with
#      intercept (3 df). Total: 9 cross-basis parameters.
#  Extracted per district: the full 9-parameter coefficients and covariance
#  (for attribution), and the overall cumulative association over lags 0–12
#  reduced to 3 parameters with reference 0 (for the figure).
#
#  Stage 2 (this script). District coefficients are pooled with multivariate
#  random-effects meta-analysis (mixmeta, REML).
#
#  Backward attribution (week level computed privately; aggregated here).
#      AN_dt = n_dt * (1 - exp(-(w_dt - w_0)' beta))
#  w_dt is the cross-basis row (exposure history over lags 0–12) and w_0 the
#  row with exposure held at the reference at all lags. The pooled beta is
#  applied to every district. Weekly contributions are summed without
#  truncation, so weeks below the reference contribute negative AN.
#  AF = 100 * AN / observed cases. 95% uncertainty intervals come from 5,000
#  draws of beta ~ MVN(beta, V) (seed 2026), shared by all districts and
#  references. National intervals are percentiles of draw-wise national sums.
#  References: main P10; sensitivity P0, P25, P50.
#===============================================================================


#===============================================================================
# 0. Settings and loading the derived objects
#===============================================================================
suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tidyr, purrr, readr, ggplot2
  library(dlnm)
  library(splines)
  library(mixmeta)
})
# MASS is not attached (it masks dplyr::select); it is called as MASS::mvrnorm
select <- dplyr::select

# Paths: relative to the repository root
data_dir     <- "data"
derived_file <- file.path(data_dir, "coi_derived_objects.rds")
out_dir      <- "output"

if (!file.exists(derived_file))
  stop("Cannot find ", derived_file, ".\nSet the working directory to the ",
       "repository root (the folder containing 'data/'). Current: ", getwd())
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Analysis settings (identical to the private analysis)
outcome_from <- 2024             # first outcome year; 2023 = lag buffer only
lag_limit    <- c(0, 12)         # weeks
argvar_cb    <- list(fun = "ns", knots = c(25, 75), Boundary.knots = c(0, 100))
arglag_cb    <- list(fun = "ns", knots = 4)
cen_main     <- 10               # main reference: P10
cen_sens     <- c(0, 10, 25, 50) # sensitivity references
seed_mc      <- 2026

dx <- readRDS(derived_file)
stopifnot(isFALSE(dx$settings$weekly_records_exported))

n_sim                  <- dx$n_sim
an_point               <- as_tibble(dx$an_point)
an_draws               <- as_tibble(dx$an_draws)
population_by_district <- as_tibble(dx$population_by_district)
pilot_survey           <- as_tibble(dx$pilot_survey)
pilot_plastic_counts   <- as_tibble(dx$pilot_plastic_counts)
ref_diag               <- as_tibble(dx$ref_diag)

stopifnot(n_sim == 5000,
          setequal(unique(an_point$cen), cen_sens),
          setequal(unique(an_draws$cen), cen_sens),
          all(an_point$Year >= outcome_from))


#===============================================================================
# 1. Stage 1 inputs: district DLNM coefficients (fitted privately)
#===============================================================================
mi <- dx$model_intermediates
print(names(mi))
stopifnot(all(c("coef_overall", "vcov_overall", "coef_full", "vcov_full") %in% names(mi)))

# Covariances may be stored as a list of matrices or a 3-D array
as_vcov_list <- function(v) {
  if (is.array(v) && length(dim(v)) == 3) return(lapply(seq_len(dim(v)[3]), function(k) v[, , k]))
  lapply(v, as.matrix)
}

coef_overall <- as.matrix(mi$coef_overall)
coef_full    <- as.matrix(mi$coef_full)
vcov_overall <- as_vcov_list(mi$vcov_overall)
vcov_full    <- as_vcov_list(mi$vcov_full)
n_par        <- ncol(coef_full)

keep <- !is.na(coef_overall[, 1])
stopifnot(n_par == 9, ncol(coef_overall) == 3,
          length(vcov_overall) == nrow(coef_overall),
          length(vcov_full) == nrow(coef_full))
cat("Districts with Stage 1 estimates:", sum(keep), "\n")


#===============================================================================
# 2. Stage 2: multivariate random-effects meta-analysis (REML), refitted
#===============================================================================
meta_overall <- mixmeta(coef_overall[keep, ] ~ 1, S = vcov_overall[keep], method = "reml")
meta_full    <- mixmeta(coef_full[keep, ]    ~ 1, S = vcov_full[keep],    method = "reml")
summary(meta_overall)
summary(meta_full)

# Check: refitted pooled coefficients reproduce the exported ones
beta_pool <- coef(meta_full)
V_pool    <- vcov(meta_full)
if (!isTRUE(all.equal(unname(beta_pool), unname(dx$beta_pool), tolerance = 1e-6)) ||
    !isTRUE(all.equal(unname(V_pool),    unname(dx$V_pool),    tolerance = 1e-6))) {
  warning("Refitted pooled coefficients differ from the exported ones; ",
          "the exported beta_pool/V_pool are used for attribution.")
  beta_pool <- dx$beta_pool
  V_pool    <- dx$V_pool
}


#===============================================================================
# 3. Pooled overall exposure–response curve (lag 0–12), log-scale RR axis
#===============================================================================
b_pred  <- onebasis(0:100, fun = "ns", knots = argvar_cb$knots,
                    Boundary.knots = argvar_cb$Boundary.knots)
pred_ov <- crosspred(b_pred, coef = coef(meta_overall), vcov = vcov(meta_overall),
                     model.link = "log", cen = 0, by = 1)

regall <- apply(coef_overall[keep, ], 1, function(b) exp(b_pred %*% b))

show_districts <- FALSE                           # TRUE to overlay district curves
y_lim  <- c(0.5, 10)
y_tick <- c(0.5, 1, 2, 5, 10)

plot_overall <- function() {
  par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
  plot(pred_ov$predvar, pred_ov$allRRfit, type = "n", log = "y",
       ylim = y_lim, yaxt = "n", las = 1, bty = "l",
       xlab = expression(BI[waste] ~ "(district-specific rescaled percentile)"),
       ylab = "Relative risk (log scale)",
       main = "Pooled overall cumulative association, lag 0\u201312 weeks")
  axis(2, at = y_tick, labels = y_tick, las = 1)
  if (show_districts)
    matplot(0:100, regall, type = "l", col = grey(0.6), lty = 2, lwd = 0.8, add = TRUE)
  polygon(c(pred_ov$predvar, rev(pred_ov$predvar)),
          c(pred_ov$allRRlow, rev(pred_ov$allRRhigh)),
          col = rgb(0.1, 0.1, 0.8, 0.2), border = NA)
  abline(h = 1, lty = 2, col = "grey40")
  lines(pred_ov$predvar, pred_ov$allRRfit, col = "darkblue", lwd = 3)
  leg <- c("Pooled estimate", "95% CI", if (show_districts) "District-specific")
  legend("topleft", legend = leg,
         col  = c("darkblue", NA, grey(0.6))[seq_along(leg)],
         lwd  = c(3, NA, 0.8)[seq_along(leg)],
         lty  = c(1, NA, 2)[seq_along(leg)],
         fill = c(NA, rgb(0.1, 0.1, 0.8, 0.2), NA)[seq_along(leg)],
         border = NA, bty = "n", cex = 0.9)
}

plot_overall()
pdf(file.path(out_dir, "Overall_RR_lag0_12.pdf"), 7, 6); plot_overall(); dev.off()

if (any(pred_ov$allRRlow < y_lim[1] | pred_ov$allRRhigh > y_lim[2]))
  message("Pooled CI extends beyond y_lim; consider widening y_lim.")


#===============================================================================
# 4. Backward attribution
#===============================================================================

# 4.1 Monte Carlo draws: regenerated with the original seed, checked ----------
set.seed(seed_mc)
draws <- MASS::mvrnorm(n_sim, mu = beta_pool, Sigma = V_pool)
if (!isTRUE(all.equal(unname(draws), unname(dx$draws), tolerance = 1e-8))) {
  message("Regenerated draws differ from the exported draws (e.g. a different ",
          "MASS/R version); the exported draws are used.")
  draws <- dx$draws
}

# 4.2 Reference cross-basis row: exposure held at `cen` over all lags (w_0) ---
make_ref_row <- function(cen) {
  cb_ref <- crossbasis(rep(cen, diff(lag_limit) + 1), lag = lag_limit,
                       argvar = argvar_cb, arglag = arglag_cb)
  as.numeric(cb_ref[nrow(cb_ref), ])
}

# 4.3 Attribution engine for one reference percentile --------------------------
#  Week-level AN_dt were computed privately and summed to district-year.
#  Here they are summed over 2024–2025 (point estimate) and draw-wise
#  (uncertainty), exactly as in the original attribution.
run_attribution <- function(cen) {
  if (!cen %in% unique(an_point$cen))
    stop("Reference P", cen, " not available in the shared data (available: ",
         paste(sort(unique(an_point$cen)), collapse = ", "), ").")
  
  pt <- an_point %>%
    filter(cen == !!cen) %>%
    group_by(District) %>%
    summarise(n_weeks = sum(n_weeks), cases = sum(Cases), AN = sum(AN_hat),
              .groups = "drop")
  
  sim_dist <- an_draws %>%
    filter(cen == !!cen) %>%
    group_by(District, sim) %>%
    summarise(AN = sum(AN), .groups = "drop")
  
  ui_dist <- sim_dist %>%
    group_by(District) %>%
    summarise(AN_low  = unname(quantile(AN, 0.025)),
              AN_high = unname(quantile(AN, 0.975)), .groups = "drop")
  
  nat_sim <- sim_dist %>%                                     # draw-wise national sum
    group_by(sim) %>% summarise(AN = sum(AN), .groups = "drop") %>%
    arrange(sim) %>% pull(AN)
  
  tab_dist <- left_join(pt, ui_dist, by = "District")
  tab_nat  <- tibble(
    District = "National", n_weeks = NA_integer_,
    cases = sum(tab_dist$cases), AN = sum(tab_dist$AN),
    AN_low  = unname(quantile(nat_sim, 0.025)),
    AN_high = unname(quantile(nat_sim, 0.975)))
  
  table <- bind_rows(tab_dist, tab_nat) %>%
    mutate(AF      = 100 * AN      / cases,
           AF_low  = 100 * AN_low  / cases,
           AF_high = 100 * AN_high / cases,
           cen     = cen)
  
  district_sim <- split(sim_dist, sim_dist$District) %>%
    map(~ arrange(.x, sim)$AN)
  
  list(table = table, nat_sim = nat_sim, district_sim = district_sim)
}

# 4.4 Main analysis (P10) ------------------------------------------------------
res_main <- run_attribution(cen_main)

attr_table <- res_main$table %>%
  mutate(across(c(AN, AN_low, AN_high), round),
         across(c(AF, AF_low, AF_high), ~ round(.x, 1)))
print(attr_table, n = Inf)

# 4.5 Checks -------------------------------------------------------------------
# (a) every district uses all 104 outcome weeks
stopifnot(all(attr_table$n_weeks[attr_table$District != "National"] == 104))
# (b) districts with negative AF (exposure mostly below reference)
print(filter(attr_table, District != "National", AF < 0))
# (c) full pooled coefficients reproduce the reduced overall curve
cb_chk  <- crossbasis(rep(cen_main, diff(lag_limit) + 1), lag = lag_limit,
                      argvar = argvar_cb, arglag = arglag_cb)
cp_full <- crosspred(cb_chk, coef = beta_pool, vcov = V_pool,
                     model.link = "log", at = 0:100, cen = cen_main)
ref_ov  <- approx(pred_ov$predvar, pred_ov$allRRfit, xout = cen_main)$y
plot(cp_full, "overall", log = "y",
     xlab = "Exposure (rescaled percentile)", ylab = "RR (log scale)",
     main = paste0("Check: full vs reduced pooled curve, reference P", cen_main))
lines(pred_ov$predvar, pred_ov$allRRfit / ref_ov, col = "red", lty = 2)
legend("topleft", c("Full model", "Reduced overall (re-centred)"),
       col = c("black", "red"), lty = c(1, 2), bty = "n")

# 4.6 Sensitivity: alternative reference percentiles ---------------------------
sens_all <- map(cen_sens, run_attribution)
names(sens_all) <- paste0("p", cen_sens)

sens_nat <- map_dfr(sens_all, ~ filter(.x$table, District == "National")) %>%
  transmute(Reference = paste0("P", cen),
            Main      = cen == cen_main,
            AN = round(AN), AN_low = round(AN_low), AN_high = round(AN_high),
            AF = round(AF, 1), AF_low = round(AF_low, 1), AF_high = round(AF_high, 1),
            Reported  = sprintf("%.1f%% (95%% UI: %.1f\u2013%.1f); %s cases",
                                AF, AF_low, AF_high, format(AN, big.mark = ",")))
print(sens_nat)

sens_dist <- map_dfr(sens_all, "table") %>%
  mutate(est = sprintf("%.1f (%.1f to %.1f)", AF, AF_low, AF_high),
         Reference = paste0("P", cen)) %>%
  select(District, Reference, est) %>%
  pivot_wider(names_from = Reference, values_from = est)
print(sens_dist, n = Inf)


#===============================================================================
# 5. Outputs and reproducibility
#===============================================================================
write_csv(attr_table, file.path(out_dir, "attribution_P10_district_national.csv"))
write_csv(sens_nat,   file.path(out_dir, "attribution_sensitivity_national.csv"))
write_csv(sens_dist,  file.path(out_dir, "attribution_sensitivity_district.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

required_downstream <- c("beta_pool", "V_pool", "draws", "n_sim", "make_ref_row",
                         "run_attribution", "cen_main", "cen_sens", "res_main",
                         "sens_all", "outcome_from", "an_point", "an_draws",
                         "population_by_district", "pilot_survey",
                         "pilot_plastic_counts")
stopifnot(all(vapply(required_downstream, exists, logical(1))),
          nrow(draws) == n_sim, ncol(draws) == length(beta_pool),
          length(res_main$nat_sim) == n_sim)
message("Public replication complete. Results in: ", normalizePath(out_dir))
