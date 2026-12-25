# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 03_model_cci.R —— 对合成后的 CCI 观测序列做 β 回归外推（五层）
#
# 只建模 CCI 本身；八个组分不重新拟合（它们的数值来自 LCCI）。
# 模型设定、先验、MCMC 与 LCCI 的 03_composite_lcci.R 完全一致：
#   family = Beta(link = "logit", link_phi = "log")
#   全国     : y ~ t
#   亚组(≥3组): y ~ t + (1 + t | grp)
#   亚组(2组) : y ~ t * grp
#   y = sv_transform(CCI/100)，t = (year - 1997)/10
# 输出：tables/cci_projection_model.csv（含观测年拟合值与 2030 外推 + 95% CrI + prob≥80）
#       tables/cci_diagnostics.csv（逐模型收敛诊断）
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("03_model")
obs <- readr::read_csv(file.path(CACHE, "cci_observed.csv"), show_col_types = FALSE) %>%
  dplyr::filter(!is.na(CCI))

# ---------------------------------------------------------------------------
# 0. 模型辅助（与 LCCI 03 一致）
# ---------------------------------------------------------------------------
T0_YEAR <- 1997
T_SCALE <- 10
t_of <- function(y) (y - T0_YEAR) / T_SCALE
SV_N <- 100
sv_transform <- function(p, n = SV_N) (p * (n - 1) + 0.5) / n

MCMC <- list(chains = CHAINS, iter = ITER, warmup = WARMUP, thin = THIN,
             adapt_delta = ADAPT_DELTA, max_treedepth = MAX_TREEDEPTH, seed = SEED)

PRIORS <- c(
  brms::prior(normal(0, 10),        class = "Intercept"),
  brms::prior(normal(0, 5),         class = "b"),
  brms::prior(student_t(3, 0, 2.5), class = "sd"),
  brms::prior(lkj(2),               class = "cor"),
  brms::prior(gamma(0.1, 0.1),      class = "phi")
)
PRIORS_FIXED <- PRIORS[!(PRIORS$class %in% c("sd", "cor")), , drop = FALSE]
class(PRIORS_FIXED) <- class(PRIORS)
priors_for <- function(formula) if (grepl("\\|", paste(deparse(formula), collapse = " "))) PRIORS else PRIORS_FIXED

summ_draws <- function(x, target = TARGET) {
  c(median = unname(quantile(x, 0.5)),
    lo95   = unname(quantile(x, 0.025)),
    hi95   = unname(quantile(x, 0.975)),
    prob_ge = mean(x >= target))
}

# ---------------------------------------------------------------------------
# 1. 逐层拟合
# ---------------------------------------------------------------------------
fits  <- list()
diags <- list()

for (lvl in DIMENSIONS) {
  d0 <- obs %>% dplyr::filter(Dimension == lvl)
  if (!nrow(d0)) { log_msg(LOG, "跳过 ", lvl, "（无观测）"); next }

  if (lvl == "National") {
    if (nrow(d0) < MIN_N_MODEL) { log_msg(LOG, "跳过 National（观测点 <", MIN_N_MODEL, "）"); next }
    dat <- d0 %>% dplyr::transmute(year, t = t_of(year), y = sv_transform(CCI / 100))
    t0 <- Sys.time()
    log_msg(LOG, ">>> 拟合 CCI_National | N =", nrow(dat))
    m <- brms::brm(brms::bf(y ~ t), data = dat,
                   family = brms::Beta(link = "logit", link_phi = "log"),
                   prior = PRIORS_FIXED, chains = MCMC$chains, iter = MCMC$iter,
                   warmup = MCMC$warmup, thin = MCMC$thin,
                   cores = min(CORES, parallel::detectCores()),
                   control = list(adapt_delta = MCMC$adapt_delta,
                                  max_treedepth = MCMC$max_treedepth),
                   seed = MCMC$seed, refresh = 0, silent = 2,
                   file = file.path(OUT_MOD, "fit_CCI_National"),
                   file_refit = "on_change")
    nd <- data.frame(group = "National", year = min(dat$year):PROJ_END,
                     stringsAsFactors = FALSE) %>% dplyr::mutate(t = t_of(year))
  } else {
    if (nrow(d0) < 6) { log_msg(LOG, "跳过 ", lvl, "（观测行数 < 6）"); next }
    dat <- d0 %>% dplyr::transmute(group = factor(group), year,
                                   t = t_of(year), y = sv_transform(CCI / 100))
    n_grp <- nlevels(droplevels(dat$group))
    fml <- if (n_grp >= 3) brms::bf(y ~ t + (1 + t | group)) else brms::bf(y ~ t * group)
    t0 <- Sys.time()
    log_msg(LOG, ">>> 拟合 CCI_", lvl, " | N =", nrow(dat), " | 组数 =", n_grp)
    m <- brms::brm(fml, data = dat,
                   family = brms::Beta(link = "logit", link_phi = "log"),
                   prior = priors_for(fml), chains = MCMC$chains, iter = MCMC$iter,
                   warmup = MCMC$warmup, thin = MCMC$thin,
                   cores = min(CORES, parallel::detectCores()),
                   control = list(adapt_delta = MCMC$adapt_delta,
                                  max_treedepth = MCMC$max_treedepth),
                   seed = MCMC$seed, refresh = 0, silent = 2,
                   file = file.path(OUT_MOD, paste0("fit_CCI_", lvl)),
                   file_refit = "on_change")
    nd <- expand.grid(group = levels(droplevels(dat$group)),
                      year = min(dat$year):PROJ_END, stringsAsFactors = FALSE) %>%
      dplyr::mutate(t = t_of(year))
  }

  ep <- posterior::as_draws_matrix(brms::posterior_epred(m, newdata = nd, summary = FALSE))
  s <- dplyr::bind_rows(lapply(seq_len(nrow(nd)), function(i) {
    v <- summ_draws(ep[, i]); data.frame(median = v[1], lo95 = v[2], hi95 = v[3], prob_ge = v[4])
  }))
  fits[[lvl]] <- dplyr::bind_cols(dplyr::select(nd, group, year), s) %>%
    dplyr::transmute(Dimension = lvl, group, year, median = median * 100,
                     lo95 = lo95 * 100, hi95 = hi95 * 100, prob_ge)

  sm <- posterior::summarise_draws(m)
  diags[[lvl]] <- tibble::tibble(
    Dimension = lvl, N_obs = nrow(dat),
    Max_Rhat = max(sm$rhat, na.rm = TRUE),
    Min_ESS_bulk = min(sm$ess_bulk, na.rm = TRUE),
    Divergent = sum(brms::nuts_params(m)$Value[brms::nuts_params(m)$Parameter == "divergent__"]),
    Elapsed_min = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
  log_msg(LOG, "<<< 完成 CCI_", lvl, " | 用时 ", diags[[lvl]]$Elapsed_min,
          " 分钟 | maxRhat=", round(diags[[lvl]]$Max_Rhat, 4),
          " | minESS=", round(diags[[lvl]]$Min_ESS_bulk),
          " | divergent=", diags[[lvl]]$Divergent)
}

if (!length(fits)) stop("没有任何层级拟合成功")

proj <- dplyr::bind_rows(fits)
dg   <- dplyr::bind_rows(diags)
readr::write_csv(proj, file.path(OUT_TAB, "cci_projection_model.csv"))
readr::write_csv(dg,   file.path(OUT_TAB, "cci_diagnostics.csv"))

n30 <- proj %>% dplyr::filter(Dimension == "National", year == PROJ_END)
cat("\n== 2030 年全国 CCI（模型）==\n")
print(as.data.frame(n30 %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))))
cat("\n== 诊断 ==\n"); print(as.data.frame(dg %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))))

log_msg(LOG, "全国 2030 CCI = ", round(n30$median, 2), " [", round(n30$lo95, 2), ", ",
        round(n30$hi95, 2), "] | prob>=80 = ", round(n30$prob_ge, 3))
log_msg(LOG, "==== done 03 ====")
message("03_model_cci.R done | 全国 2030 CCI = ", round(n30$median, 2),
        " [", round(n30$lo95, 2), ", ", round(n30$hi95, 2), "]")
