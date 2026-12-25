# -*- coding: utf-8 -*-
# National leave-one-survey-out (LOSO) analysis for CCI, CPI, CTI and LCCI.
# Fits the direct Beta regression on the observed national composite series,
# leaving out one survey round at a time. Uses the same outcome transformation,
# linear time coding, priors and sampling settings as the revision pipeline.

suppressPackageStartupMessages({
  library(brms)
  library(posterior)
  library(dplyr)
  library(readr)
  library(tibble)
})

options(mc.cores = 4)
# Run from the repository root after the main and 2022-23 LCCI/CCI pipelines.
REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
BASE <- OUTPUT_ROOT
OUT <- file.path(OUTPUT_ROOT, "national_loso")
if (!dir.exists(OUT)) dir.create(OUT, recursive = TRUE)
MODDIR <- file.path(OUT, "models")
if (!dir.exists(MODDIR)) dir.create(MODDIR)

t_of <- function(y) (y - 1997) / 10
sv_transform <- function(p, n = 100) (p * (n - 1) + 0.5) / n

cci <- read.csv(file.path(BASE, "CCI_projection/tables/cci_observed.csv"), stringsAsFactors = FALSE) %>%
  filter(Dimension == "National", !is.na(CCI)) %>%
  transmute(year = as.integer(year), observed = as.numeric(CCI))
lcci <- read.csv(file.path(BASE, "LCCI_projection/tables/lcci_observed.csv"), stringsAsFactors = FALSE) %>%
  filter(Dimension == "National", !is.na(LCCI))

series <- list(
  CCI = cci,
  CPI = lcci %>% transmute(year = as.integer(year), observed = as.numeric(CPI)),
  CTI = lcci %>% transmute(year = as.integer(year), observed = as.numeric(CTI)),
  LCCI = lcci %>% transmute(year = as.integer(year), observed = as.numeric(LCCI))
)
for (nm in names(series)) {
  series[[nm]] <- series[[nm]] %>% arrange(year) %>% filter(year %in% c(1997L, 2003L, 2011L, 2015L))
  stopifnot(nrow(series[[nm]]) == 4L, identical(series[[nm]]$year, c(1997L, 2003L, 2011L, 2015L)))
  cat("\nSERIES", nm, "\n"); print(series[[nm]])
}

priors_fixed <- c(
  prior(normal(0, 10), class = "Intercept"),
  prior(normal(0, 5),  class = "b"),
  prior(gamma(0.1, 0.1), class = "phi")
)

summ_draws <- function(x, probs = c(0.025, 0.5, 0.975)) {
  q <- unname(quantile(x, probs = probs))
  c(lo95 = q[1], median = q[2], hi95 = q[3], mean = mean(x))
}

diag_fit <- function(fit) {
  s <- posterior::summarise_draws(fit, "rhat", "ess_bulk", "ess_tail")
  np <- brms::nuts_params(fit)
  tot_div <- sum(np$Value[np$Parameter == "divergent__"], na.rm = TRUE)
  td <- np$Value[np$Parameter == "treedepth__"]
  data.frame(max_rhat = max(s$rhat, na.rm = TRUE),
             min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
             min_ess_tail = min(s$ess_tail, na.rm = TRUE),
             divergences = tot_div,
             max_treedepth_observed = max(td, na.rm = TRUE),
             n_treedepth_at_limit = sum(td >= 12, na.rm = TRUE),
             n_draws = ndraws(fit))
}

fit_one <- function(index_name, dat, tag, chains, iter, warmup, thin, adapt_delta, seed) {
  cat(sprintf("\n[%s] fitting %s | chains=%d iter=%d warmup=%d thin=%d adapt=%.2f seed=%d\n",
              format(Sys.time(), "%H:%M:%S"), tag, chains, iter, warmup, thin, adapt_delta, seed))
  t0 <- Sys.time()
  fit <- brms::brm(
    brms::bf(y ~ t), data = dat,
    family = brms::Beta(link = "logit", link_phi = "log"),
    prior = priors_fixed,
    chains = chains, iter = iter, warmup = warmup, thin = thin,
    cores = min(4L, parallel::detectCores()),
    control = list(adapt_delta = adapt_delta, max_treedepth = 12L),
    seed = seed, refresh = 0, silent = 2
  )
  cat(sprintf("[%s] done %s in %.1f min\n", format(Sys.time(), "%H:%M:%S"), tag,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(fit, file.path(MODDIR, paste0("loso_", tag, ".rds")))
  fit
}

summarise_fit <- function(fit, index_name, heldout = NA_integer_) {
  nd <- data.frame(year = c(1997L, 2003L, 2011L, 2015L, 2030L))
  nd$t <- t_of(nd$year)
  ep <- posterior::as_draws_matrix(brms::posterior_epred(fit, newdata = nd, summary = FALSE))
  pp <- posterior::as_draws_matrix(brms::posterior_predict(fit, newdata = nd, summary = FALSE))
  # posterior_epred / posterior_predict matrices are draws x observations
  stopifnot(ncol(ep) == nrow(nd), ncol(pp) == nrow(nd))
  rows <- lapply(seq_len(nrow(nd)), function(i) {
    se <- summ_draws(ep[, i] * 100)
    sp <- summ_draws(pp[, i] * 100)
    data.frame(index = index_name, heldout = heldout, target_year = nd$year[i],
               epred_lo95 = se["lo95"], epred_median = se["median"], epred_mean = se["mean"],
               epred_hi95 = se["hi95"],
               pp_lo95 = sp["lo95"], pp_median = sp["median"], pp_mean = sp["mean"],
               pp_hi95 = sp["hi95"], target_prob_ge80 = mean(ep[, i] >= 0.80))
  })
  out <- bind_rows(rows)
  # attached fit diagnostics on the target-year rows
  dg <- diag_fit(fit)
  for (nm in names(dg)) out[[nm]] <- dg[[nm]]
  out
}

all_target <- list()
all_diag <- list()
all_fit <- list()
for (nm in names(series)) {
  dat0 <- series[[nm]] %>% mutate(t = t_of(year), y = sv_transform(observed / 100))
  is_cci <- nm == "CCI"
  chains <- if (is_cci) 2L else 4L
  adapt <- if (is_cci) 0.95 else 0.99
  seed0 <- if (is_cci) 20261220L else 20260101L
  # full-data reference
  full <- fit_one(nm, dat0, paste0(nm, "_full"), chains, 6000L, 2000L, 2L, adapt, seed0)
  sf <- summarise_fit(full, nm, NA_integer_)
  all_fit[[length(all_fit) + 1L]] <- sf
  # leave one survey round out
  for (yr in sort(unique(dat0$year))) {
    train <- dat0 %>% filter(year != yr)
    tag <- paste0(nm, "_drop", yr)
    fit <- fit_one(nm, train, tag, chains, 6000L, 2000L, 2L, adapt, seed0 + as.integer(yr - 1990L))
    s <- summarise_fit(fit, nm, as.integer(yr))
    all_fit[[length(all_fit) + 1L]] <- s
  }
}

fits <- bind_rows(all_fit)
write.csv(fits, file.path(OUT, "loso_all_predictions_and_diagnostics.csv"), row.names = FALSE)

# Performance summaries
perf <- list()
for (nm in names(series)) {
  obs <- series[[nm]]
  for (yr in sort(unique(obs$year))) {
    s <- fits %>% filter(index == nm, heldout == yr, target_year == yr)
    o <- obs$observed[obs$year == yr]
    perf[[length(perf) + 1L]] <- data.frame(
      index = nm, heldout_year = yr, observed = o,
      epred_median = s$epred_median, epred_lo95 = s$epred_lo95, epred_hi95 = s$epred_hi95,
      pp_median = s$pp_median, pp_lo95 = s$pp_lo95, pp_hi95 = s$pp_hi95,
      error_median_pp = s$epred_median - o,
      abs_error_pp = abs(s$epred_median - o),
      in_epred95 = o >= s$epred_lo95 & o <= s$epred_hi95,
      in_pp95 = o >= s$pp_lo95 & o <= s$pp_hi95,
      max_rhat = s$max_rhat, min_ess_bulk = s$min_ess_bulk, min_ess_tail = s$min_ess_tail,
      divergences = s$divergences
    )
  }
}
perf <- bind_rows(perf)
write.csv(perf, file.path(OUT, "loso_heldout_performance.csv"), row.names = FALSE)

# Summarise held-out performance and 2030 projections
perf_summary <- perf %>% group_by(index) %>% summarise(
  n_folds = n(), n_in_epred95 = sum(in_epred95), n_in_pp95 = sum(in_pp95),
  MAE_pp = mean(abs_error_pp), RMSE_pp = sqrt(mean(error_median_pp^2)),
  mean_error_pp = mean(error_median_pp), max_abs_error_pp = max(abs_error_pp),
  .groups = "drop"
)
write.csv(perf_summary, file.path(OUT, "loso_performance_summary.csv"), row.names = FALSE)

ref2030 <- fits %>% filter(is.na(heldout), target_year == 2030) %>%
  transmute(index, full_2030_median = epred_median, full_2030_lo95 = epred_lo95, full_2030_hi95 = epred_hi95)
proj <- fits %>% filter(!is.na(heldout), target_year == 2030) %>%
  left_join(ref2030, by = "index") %>%
  transmute(index, heldout, loso_2030_median = epred_median,
            loso_2030_lo95 = epred_lo95, loso_2030_hi95 = epred_hi95,
            full_2030_median, delta_from_full_pp = loso_2030_median - full_2030_median,
            prob_ge80_loso = target_prob_ge80)
write.csv(proj, file.path(OUT, "loso_2030_changes.csv"), row.names = FALSE)

diags <- fits %>% filter(!is.na(heldout), target_year == 2030) %>%
  transmute(index, heldout = as.character(heldout), max_rhat, min_ess_bulk, min_ess_tail,
            divergences, max_treedepth_observed, n_treedepth_at_limit, n_draws) %>%
  bind_rows(
    fits %>% filter(is.na(heldout), target_year == 2030) %>%
      transmute(index, heldout = "full", max_rhat, min_ess_bulk, min_ess_tail, divergences,
                max_treedepth_observed, n_treedepth_at_limit, n_draws)
  )
write.csv(diags, file.path(OUT, "loso_diagnostics_summary.csv"), row.names = FALSE)

cat("\n\n===== PERFORMANCE =====\n"); print(as.data.frame(perf))
cat("\n===== SUMMARY =====\n"); print(as.data.frame(perf_summary))
cat("\n===== 2030 PROJECTION SHIFTS =====\n"); print(as.data.frame(proj))
cat("\n===== DIAGNOSTICS =====\n"); print(as.data.frame(diags))
cat("\nDONE\n")
