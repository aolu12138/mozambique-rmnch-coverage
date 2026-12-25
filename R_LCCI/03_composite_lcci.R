# Public-release version for the Mozambique RMNCH coverage/mortality reproducibility package.
# Composite projection method aligned with the final manuscript: the observed composite
# series is calculated first (domain indicators -> CPI/CTI -> LCCI), and each observed
# series is then fitted directly with its own Bayesian Beta regression.
# =============================================================================
# 03_composite_lcci.R  —— 域得分 → CPI / CTI → LCCI
#
# 口径（2026-12 确定，见 00_config.R §9）：
#   CPI 只用 8 项预防指标，覆盖 4 个域：
#       D1 Family planning        FP1549                         （1 项）
#       D2 Antenatal care         ANC4                            （1 项）
#       D5 Immunisation           BCG / POLIO3 / DPT3 / MEAS       （4 项）
#       D6 Nutrition & WASH       WATER / SANIT                   （2 项）
#       D3（IPTP/ITN/PMTCT）与 D4（TT）因缺年份，不进入 CPI
#   CTI 用 3 项治疗指标：T1 SBA、T2 ORS/CARE（DELIV 只报观测与单独图）
#   合成规则：域内指标等权 → 4 个预防域等权得 CPI、2 个治疗域等权得 CTI
#             LCCI = 0.5 × CPI + 0.5 × CTI
#   2018 年不参与任何复合指标（该年只有 6 个预防指标、1 个治疗指标）
#
# 观测年只保留 COMPOSITE_YEARS = 1997/2003/2011/2015；
# 先在观测年计算 CPI、CTI 和 LCCI，再对每个指数的每个亚组序列分别直接拟合
# Beta 回归并外推到 2030。不再用指标投影中位数滚动加权来产生复合指标预测。
#
# 产物：
#   tables/lcci_observed.csv            观测年 D1/D2/D5/D6、T1/T2、CPI、CTI、LCCI
#   tables/lcci_projection_components.csv  1997–2030 CPI/CTI/LCCI 各自直接拟合的轨迹
#   tables/lcci_projection_model.csv        LCCI 直接拟合轨迹（兼容原下游格式）
#   tables/composite_projection_2030_main.csv 2030 各指数、各亚组的直接拟合汇总
#   tables/lcci_domain_weights.csv      每个指标在 CPI/CTI 与 LCCI 中的实际权重
#   tables/lcci_components_observed.csv 参与合成的 11 个指标的观测值（便于核对）
# =============================================================================

source("R_LCCI/00_config.R")
LOG <- "03_composite.log"

FIT_LCCI_DIRECT <- TRUE

obs  <- readr::read_csv(file.path(CACHE, "indicator_observed_long.csv"),
                        show_col_types = FALSE)
proj <- readr::read_csv(file.path(OUT_TAB, "projection_all_indicators.csv"),
                        show_col_types = FALSE)
if ("model" %in% names(proj)) proj <- dplyr::filter(proj, model == "primary")

USE_CODES <- c(CPI_CODES, CTI_CODES)

# ---------------------------------------------------------------------------
# 1. 合成函数
# ---------------------------------------------------------------------------
compose <- function(wide) {
  cols <- names(wide)
  dom_score <- function(dn, codes) {
    cc <- intersect(codes_in(dn, codes), cols)
    if (!length(cc)) return(rep(NA_real_, nrow(wide)))
    safe_rowmean(as.matrix(wide[, cc, drop = FALSE]))
  }
  out <- data.frame(row.names = seq_len(nrow(wide)))
  for (dn in CPI_DOMAINS) out[[dn]] <- dom_score(dn, CPI_CODES)
  for (dn in CTI_DOMAINS) out[[dn]] <- dom_score(dn, CTI_CODES)

  out$CPI <- safe_rowmean(as.matrix(out[, CPI_DOMAINS, drop = FALSE]))
  out$CTI <- safe_rowmean(as.matrix(out[, CTI_DOMAINS, drop = FALSE]))
  out$LCCI <- ifelse(!is.na(out$CPI) & !is.na(out$CTI),
                     0.5 * out$CPI + 0.5 * out$CTI, NA_real_)

  out$n_domains_CPI <- rowSums(!is.na(out[, CPI_DOMAINS, drop = FALSE]))
  out$n_domains_CTI <- rowSums(!is.na(out[, CTI_DOMAINS, drop = FALSE]))
  cc_p <- intersect(CPI_CODES, cols); cc_t <- intersect(CTI_CODES, cols)
  out$n_ind_CPI <- if (length(cc_p))
    rowSums(!is.na(as.matrix(wide[, cc_p, drop = FALSE]))) else 0L
  out$n_ind_CTI <- if (length(cc_t))
    rowSums(!is.na(as.matrix(wide[, cc_t, drop = FALSE]))) else 0L
  out
}

# ---------------------------------------------------------------------------
# 2. 观测年（只用 97/03/11/15）
# ---------------------------------------------------------------------------
wide_obs <- obs %>%
  dplyr::filter(code %in% USE_CODES, year %in% COMPOSITE_YEARS) %>%
  dplyr::select(Dimension, group, year, code, est) %>%
  tidyr::pivot_wider(names_from = code, values_from = est)

lcci_obs <- wide_obs %>%
  dplyr::group_by(Dimension, group, year) %>%
  dplyr::group_modify(~ compose(as.data.frame(.x))) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Dimension, group, year)
readr::write_csv(lcci_obs, file.path(OUT_TAB, "lcci_observed.csv"))

# 参与合成的 12 个指标的观测值（核对用）
readr::write_csv(
  obs %>% dplyr::filter(code %in% USE_CODES, year %in% COMPOSITE_YEARS) %>%
    dplyr::mutate(code = factor(code, levels = USE_CODES)) %>%
    dplyr::arrange(Dimension, group, year, code),
  file.path(OUT_TAB, "lcci_components_observed.csv"))

# ---------------------------------------------------------------------------
# 3. Domain-score trajectories for descriptive domain figures
# ---------------------------------------------------------------------------
# Domain scores are arithmetic summaries of the indicator projections and are
# used only for the descriptive domain figure. They are NOT used to construct
# projected CPI, CTI or LCCI; those composite indices are modelled directly
# from their observed composite series in section 4.
wide_proj <- proj %>%
  dplyr::filter(code %in% USE_CODES, Year >= ROLL_START) %>%
  dplyr::transmute(Dimension, group = Group, year = Year, code, est = median * 100) %>%
  tidyr::pivot_wider(names_from = code, values_from = est)

lcci_domain_roll <- wide_proj %>%
  dplyr::group_by(Dimension, group, year) %>%
  dplyr::group_modify(~ compose(as.data.frame(.x))) %>%
  dplyr::ungroup() %>%
  dplyr::select(Dimension, group, year, dplyr::all_of(c(CPI_DOMAINS, CTI_DOMAINS))) %>%
  dplyr::mutate(type = ifelse(year <= LAST_YEAR, "fitted", "projected")) %>%
  dplyr::arrange(Dimension, group, year)
readr::write_csv(lcci_domain_roll, file.path(OUT_TAB, "lcci_domain_rollup.csv"))

# ---------------------------------------------------------------------------
# 4. 先算后拟合：对观测复合序列逐指数、逐亚组直接建模
# ---------------------------------------------------------------------------
lcci_fit <- NULL
if (FIT_LCCI_DIRECT) {
  fits <- list()
  n_cores <- min(4L, max(1L, parallel::detectCores() - 1L))
  # LCCI is the authors' existing composite-first analysis: observed LCCI is
  # computed from the observed domains and then fitted directly, using the
  # hierarchical specification already reported for the manuscript LCCI
  # subgroup results. This is NOT a component-projection roll-up.
  V <- "LCCI"
  for (lvl in unique(lcci_obs$Dimension)) {
    d0 <- lcci_obs %>% dplyr::filter(Dimension == lvl, !is.na(.data[[V]]))
    if (!nrow(d0)) next
    if (lvl == "National") {
      dat <- d0 %>% dplyr::transmute(grp = "National", year,
                                     t = t_of(year), y = sv_transform(.data[[V]] / 100))
      if (nrow(dat) < 3) next
      f <- brms::brm(brms::bf(y ~ t), data = dat,
                     family = brms::Beta(link = "logit", link_phi = "log"),
                     prior = PRIORS_FIXED, chains = MCMC$chains, iter = MCMC$iter,
                     warmup = MCMC$warmup, thin = MCMC$thin, cores = n_cores,
                     control = list(adapt_delta = MCMC$adapt_delta,
                                    max_treedepth = MCMC$max_treedepth),
                     seed = MCMC$seed, refresh = 0, silent = 2,
                     file = file.path(OUT_MOD, paste0("fit_", V, "_National")),
                     file_refit = "on_change")
      nd <- data.frame(grp = "National", year = min(dat$year):PROJ_END) %>%
        dplyr::mutate(t = t_of(year))
    } else {
      dat <- d0 %>% dplyr::transmute(grp = factor(group), year,
                                     t = t_of(year), y = sv_transform(.data[[V]] / 100))
      n_grp <- nlevels(droplevels(dat$grp))
      if (nrow(dat) < 6) next
      fml <- if (n_grp >= 3) brms::bf(y ~ t + (1 + t | grp)) else brms::bf(y ~ t * grp)
      f <- brms::brm(fml, data = dat,
                     family = brms::Beta(link = "logit", link_phi = "log"),
                     prior = priors_for(fml), chains = MCMC$chains, iter = MCMC$iter,
                     warmup = MCMC$warmup, thin = MCMC$thin, cores = n_cores,
                     control = list(adapt_delta = MCMC$adapt_delta,
                                    max_treedepth = MCMC$max_treedepth),
                     seed = MCMC$seed, refresh = 0, silent = 2,
                     file = file.path(OUT_MOD, paste0("fit_", V, "_", lvl)),
                     file_refit = "on_change")
      nd <- expand.grid(grp = levels(droplevels(dat$grp)), year = min(dat$year):PROJ_END,
                        stringsAsFactors = FALSE) %>% dplyr::mutate(t = t_of(year))
    }
    ep <- posterior::as_draws_matrix(brms::posterior_epred(f, newdata = nd, summary = FALSE))
    s <- dplyr::bind_rows(lapply(seq_len(nrow(nd)), function(i) {
      v <- summ_draws(ep[, i])
      data.frame(median = v["median"], lo95 = v["lo95"], hi95 = v["hi95"],
                 prob_ge = v["prob_ge"])
    }))
    key <- paste("LCCI", lvl, sep = "__")
    fits[[key]] <- dplyr::bind_cols(dplyr::select(nd, grp, year), s) %>%
      dplyr::transmute(Dimension = lvl, group = as.character(grp), year, variable = V,
                       value = median * 100, lo95 = lo95 * 100, hi95 = hi95 * 100,
                       prob_ge = prob_ge)
  }
  # CPI and CTI are the revised manuscript composites: the observed composite
  # series is computed first and each index-by-subgroup series is then fitted
  # directly with its own Beta regression (the specification that reproduces
  # the final reported subgroup CPI/CTI values).
  for (V in c("CPI", "CTI")) {
    for (lvl in unique(lcci_obs$Dimension)) {
      d_lvl <- lcci_obs %>% dplyr::filter(Dimension == lvl)
      for (grp in unique(d_lvl$group)) {
        d0 <- d_lvl %>% dplyr::filter(group == grp, !is.na(.data[[V]]))
        # In the primary analysis the Higher-education CTI series contains a
        # ceiling value of 100% at baseline and only four observations; as in
        # the manuscript it is reported as not estimable. With the 2022-23
        # observation the same series becomes estimable in the sensitivity arm.
        if (identical(V, "CTI") && identical(lvl, "Education") &&
            identical(grp, "Higher&above") && nrow(d0) == 4L) next
        if (nrow(d0) < 3L) next
        key <- gsub("[^A-Za-z0-9]+", "_", paste(V, lvl, grp))
        dat <- d0 %>% dplyr::transmute(year, t = t_of(year),
                                       y = sv_transform(.data[[V]] / 100))
        f <- brms::brm(brms::bf(y ~ t), data = dat,
                       family = brms::Beta(link = "logit", link_phi = "log"),
                       prior = PRIORS_FIXED, chains = MCMC$chains, iter = MCMC$iter,
                       warmup = MCMC$warmup, thin = MCMC$thin,
                       cores = n_cores,
                       control = list(adapt_delta = MCMC$adapt_delta,
                                      max_treedepth = MCMC$max_treedepth),
                       seed = MCMC$seed, refresh = 0, silent = 2,
                       file = file.path(OUT_MOD, paste0("fit_comp_", key)),
                       file_refit = "on_change")
        nd <- data.frame(year = T0_YEAR:PROJ_END) %>% dplyr::mutate(t = t_of(year))
        ep <- posterior::as_draws_matrix(
          brms::posterior_epred(f, newdata = nd, summary = FALSE))
        s <- dplyr::bind_rows(lapply(seq_len(nrow(nd)), function(i) {
          v <- summ_draws(ep[, i])
          data.frame(median = v["median"], lo95 = v["lo95"], hi95 = v["hi95"],
                     prob_ge = v["prob_ge"])
        }))
        fits[[key]] <- dplyr::bind_cols(nd, s) %>%
          dplyr::transmute(Dimension = lvl, group = grp, year, variable = V,
                           value = median * 100, lo95 = lo95 * 100,
                           hi95 = hi95 * 100, prob_ge = prob_ge)
        log_msg(LOG, "composite-then-fit completed: ", V, " | ", lvl, " | ", grp)
      }
    }
  }
  if (!length(fits)) stop("No composite-then-fit model was estimated")
  lcci_fit <- dplyr::bind_rows(fits) %>%
    dplyr::arrange(match(variable, c("LCCI", "CPI", "CTI")), Dimension, group, year)
  readr::write_csv(lcci_fit, file.path(OUT_TAB, "lcci_projection_components.csv"))
  readr::write_csv(
    lcci_fit %>% dplyr::filter(variable == "LCCI") %>%
      dplyr::transmute(Dimension, group, year, LCCI = value, lo95, hi95, prob_ge),
    file.path(OUT_TAB, "lcci_projection_model.csv"))
  readr::write_csv(
    lcci_fit %>% dplyr::filter(year == PROJ_END) %>%
      dplyr::select(Dimension, group, variable, value, lo95, hi95, prob_ge),
    file.path(OUT_TAB, "composite_projection_2030_main.csv"))
}

# ---------------------------------------------------------------------------
# 5. 权重表（域等权 → 指标上的实际权重）
# ---------------------------------------------------------------------------
w <- tibble::tibble(code = USE_CODES) %>%
  dplyr::left_join(INDICATORS %>% dplyr::select(code, label, domain), by = "code") %>%
  dplyr::group_by(domain) %>%
  dplyr::mutate(n_in_domain = dplyr::n()) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    composite = ifelse(domain %in% CPI_DOMAINS, "CPI", "CTI"),
    n_domains = ifelse(composite == "CPI", length(CPI_DOMAINS), length(CTI_DOMAINS)),
    weight_in_composite = 1 / n_domains / n_in_domain,   # 占 CPI 或 CTI 的比例
    weight_in_LCCI       = 0.5 * weight_in_composite)    # 占 LCCI 的比例
readr::write_csv(w, file.path(OUT_TAB, "lcci_domain_weights.csv"))

# ---------------------------------------------------------------------------
# 6. 日志 + 回写 02 的 RData
# ---------------------------------------------------------------------------
for (lvl in unique(lcci_obs$Dimension)) {
  x <- lcci_obs %>% dplyr::filter(Dimension == lvl)
  log_msg(LOG, sprintf("%s | CPI年份=%s | CTI年份=%s | LCCI年份=%s", lvl,
                       paste(sort(unique(x$year[!is.na(x$CPI)])), collapse = "/"),
                       paste(sort(unique(x$year[!is.na(x$CTI)])), collapse = "/"),
                       paste(sort(unique(x$year[!is.na(x$LCCI)])), collapse = "/")))
}
log_msg(LOG, sprintf("CPI 指标=%s | CTI 指标=%s | 合成年份=%s",
                     paste(CPI_CODES, collapse = ","), paste(CTI_CODES, collapse = ","),
                     paste(COMPOSITE_YEARS, collapse = "/")))

rdata <- file.path(OUT, "LCCI_projection.RData")
if (file.exists(rdata)) {
  e <- new.env()
  load(rdata, envir = e)
  if (exists("lcci_projection", envir = e)) {
    obj <- get("lcci_projection", envir = e)
    obj$lcci_observed   <- lcci_obs
    obj$lcci_rollup     <- NULL
    obj$lcci_domain_rollup <- lcci_domain_roll
    obj$lcci_model      <- lcci_fit
    obj$lcci_weights    <- w
    obj$meta$composite  <- list(years = COMPOSITE_YEARS, CPI_codes = CPI_CODES,
                                CPI_domains = CPI_DOMAINS, CTI_codes = CTI_CODES,
                                CTI_domains = CTI_DOMAINS,
                                formula = "CPI=mean(域)，域内等权；LCCI=0.5CPI+0.5CTI",
                                estimation = "Composite observations calculated first; each CPI/CTI/LCCI series fitted directly with a separate Bayesian Beta regression")
    lcci_projection <- obj
    save(lcci_projection, file = rdata)
    message("已把复合指标追加到 RData：", rdata)
  }
}

message("03_composite_lcci.R done.")
