# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 02_project.R  —— 2022–23 口径：20 个指标 1997–2023 → 2024–2030 的投影
#
# 与主分析 02_project.R 完全同一套模型、先验与 MCMC，只多一轮观测、投影起点顺延：
#   全国：        y ~ t                                   （不含 GDP：各轮共用一个常数，与截距共线）
#   省级 primary： y ~ t + gdp_lvl_c + (1 + t | grp)       （GDP 为时不变省间协变量）
#   省级 year_only：y ~ t + (1 + t | grp)                   （对照，不纳入 GDP）
#   分层：        y ~ t + (1 + t | grp)（组数≥3）
#                y ~ t * grp            （组数=2，居住地）
#   y = (p*(n-1)+0.5)/n，n = 100；t = (year - 1997)/10
#
# 产物：
#   tables/projection_{code}_{level}.csv            各层级 primary（含 1997–2030）
#   tables/projection_{code}_Province_yearonly.csv  省级 year-only 对照
#   tables/projection_all_indicators.csv            合并长表（含 model 列）
#   tables/Table1_indicator_2030.csv                全国 2030 汇总
#   tables/Table2_indicator_2030_by_level.csv       分维度 2030 汇总
#   tables/model_equiv_Province.csv                 省级 GDP 变体 vs year-only 的 2030 差异
#   tables/diagnostics.csv                          收敛诊断
#   models/fit_{code}_{level}.rds                   brms 拟合对象（缓存）
#   LCCI_projection.RData                           结果打包
# =============================================================================

source("R_LCCI_2023/00_config_2023.R")
LOG <- sprintf("02_project_2023_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S"))

# 本轮默认口径（2026-12-19 确认，与 Revision1 保持一致）：
#   1) ITN 保留全部观测点（2011/2015/2018/2023 四点），不裁到 2011/2015/2023 三点；
#   2) 组内样本量 < 30 不做抑制（MIN_N_CELL 只用于整层过滤，不做组内剔除）；
#   3) Education 层的 WATER/SANIT 无观测（HR 取不到 HV106/V106）→ 按现有逻辑跳过。
log_msg(LOG, paste("口径选择：ITN 保留全部观测点；组内 n<30 不抑制；",
                   "Education 层 WATER/SANIT 无观测 → 跳过"))

# LAST_YEAR = 2023 / PROJ_START = 2024 由 00_config_2023.R §6 给出
observed <- readr::read_csv(file.path(CACHE, "indicator_observed_long.csv"),
                            show_col_types = FALSE) %>%
  dplyr::filter(year <= LAST_YEAR, !is.na(est))

# ---------------------------------------------------------------------------
# 1. GDP 协变量（时不变，省间中心化的对数人均 GDP）
# ---------------------------------------------------------------------------
cov_prov <- GDP_PROV %>%
  dplyr::mutate(gdp_lvl   = log(GDPpc_2020_2023),
                gdp_lvl_c = gdp_lvl - mean(gdp_lvl)) %>%
  dplyr::select(Province, gdp_lvl, gdp_lvl_c, GDPpc_2020_2023)
readr::write_csv(cov_prov, file.path(OUT_TAB, "covariate_GDP_province_level.csv"))

gdp_of <- function(x) cov_prov$gdp_lvl_c[match(as.character(x), cov_prov$Province)]

# ---------------------------------------------------------------------------
# 2. 建模工具
# ---------------------------------------------------------------------------
fit_beta <- function(formula, dat, tag) {
  t0 <- Sys.time()
  log_msg(LOG, sprintf(">>> 开始拟合 %s | N=%d", tag, nrow(dat)))
  f <- tryCatch(
    brms::brm(formula = formula, data = dat,
              family = brms::Beta(link = "logit", link_phi = "log"),
              prior = priors_for(formula), chains = MCMC$chains, iter = MCMC$iter,
              warmup = MCMC$warmup, thin = MCMC$thin,
              cores = 2,   # 与主分析链并行：本机 16 逻辑核 / 13.9 GB 内存，压到 2 核避免爆内存
              control = list(adapt_delta = MCMC$adapt_delta,
                             max_treedepth = MCMC$max_treedepth),
              seed = MCMC$seed, refresh = 0, silent = 2,
              save_pars = brms::save_pars(all = TRUE),
              file = file.path(OUT_MOD, paste0("fit_", tag)),
              file_refit = "on_change"),
    error = function(e) {
      log_msg(LOG, sprintf("!!! 拟合失败 %s：%s", tag, conditionMessage(e)))
      stop(e)
    })
  sm <- posterior::summarise_draws(f, "rhat", "ess_bulk")
  np <- brms::nuts_params(f)
  dv <- sum(np$Value[np$Parameter == "divergent__"], na.rm = TRUE)
  log_msg(LOG, sprintf("<<< 完成 %s | 用时 %.1f 分钟 | maxRhat=%.3f | minESS=%.0f | divergent=%d",
                       tag, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                       max(sm$rhat, na.rm = TRUE), min(sm$ess_bulk, na.rm = TRUE), dv))
  f
}

summarise_epred <- function(fit, nd, group_var) {
  ep <- posterior::as_draws_matrix(brms::posterior_epred(fit, newdata = nd, summary = FALSE))
  s <- dplyr::bind_rows(lapply(seq_len(nrow(nd)), function(i) {
    v <- summ_draws(ep[, i])
    data.frame(median = v["median"], lo95 = v["lo95"], hi95 = v["hi95"], prob_ge = v["prob_ge"])
  }))
  out <- dplyr::bind_cols(dplyr::select(nd, dplyr::all_of(group_var), year), s)
  dplyr::rename(out, Group = !!group_var, Year = year)
}

diag_one <- function(fit, code, level, model = "primary") {
  s <- posterior::summarise_draws(fit)
  np <- brms::nuts_params(fit)
  tibble::tibble(Code = code, Level = level, Model = model, N_obs = stats::nobs(fit),
                 Max_Rhat = max(s$rhat, na.rm = TRUE),
                 Min_ESS_bulk = min(s$ess_bulk, na.rm = TRUE),
                 Divergent = sum(np$Value[np$Parameter == "divergent__"]),
                 Max_MCSE_SD = max(s$mcse_sd, na.rm = TRUE))
}

pack <- function(pr, code, lvl, model) {
  pr %>% dplyr::mutate(code = code, Dimension = lvl, model = model) %>%
    dplyr::select(code, Dimension, model, Group, Year, median, lo95, hi95, prob_ge)
}

# ---------------------------------------------------------------------------
# 3. 主循环
# ---------------------------------------------------------------------------
diag_list <- list(); proj_list <- list(); eq_list <- list()

for (lvl in LEVELS_TO_RUN) {
  for (code in IND_CODES) {
    d0 <- observed %>% dplyr::filter(Dimension == lvl, code == .env$code)
    if (!nrow(d0)) { log_msg(LOG, sprintf("%s/%s：无观测，跳过", code, lvl)); next }

    # ---- 3.1 全国：y ~ t（无 GDP）----
    if (lvl == "National") {
      dat <- d0 %>% dplyr::transmute(grp = "National", year, t = t_of(year),
                                     y = sv_transform(est / 100))
      # 2 个观测点也拟合（如 IPTP 主分析只有 2011/2015）：斜率仅由两点+先验决定，
      # 区间宽、由先验主导，在 Table1 的 Note 列标注，便于读者判断是否引用。
      if (nrow(dat) < 2) { log_msg(LOG, sprintf("%s/National：观测 %d <2，跳过",
                                                code, nrow(dat))); next }
      if (nrow(dat) == 2)
        log_msg(LOG, sprintf("%s/National：仅 %d 个观测点，区间由先验主导，Note 列已标注",
                             code, nrow(dat)))
      f  <- fit_beta(brms::bf(y ~ t), dat, paste0(code, "_National"))
      nd <- data.frame(grp = "National", year = min(dat$year):PROJ_END) %>%
        dplyr::mutate(t = t_of(year))
      pr <- pack(summarise_epred(f, nd, "grp"), code, lvl, "primary")
      diag_list[[paste(code, lvl)]] <- diag_one(f, code, lvl, "primary")

      # ---- 3.2 省级：primary（含 GDP）+ year_only（对照）----
    } else if (lvl == "Province") {
      dat <- d0 %>% dplyr::transmute(grp = factor(group), year, t = t_of(year),
                                     y = sv_transform(est / 100))
      if (nrow(dat) < 6 || nlevels(droplevels(dat$grp)) < 2) {
        log_msg(LOG, sprintf("%s/Province：观测不足，跳过", code)); next
      }
      dat$gdp_lvl_c <- gdp_of(dat$grp)
      if (any(is.na(dat$gdp_lvl_c))) {
        log_msg(LOG, sprintf("%s/Province：有省份未匹配到 GDP，跳过 GDP 变体", code))
      }
      nd <- expand.grid(grp = levels(droplevels(dat$grp)),
                        year = min(dat$year):PROJ_END, stringsAsFactors = FALSE) %>%
        dplyr::mutate(t = t_of(year))
      nd$gdp_lvl_c <- gdp_of(nd$grp)

      ok_gdp <- !any(is.na(dat$gdp_lvl_c))
      if (ok_gdp) {
        f_p <- try(fit_beta(brms::bf(y ~ t + gdp_lvl_c + (1 + t | grp)), dat,
                            paste0(code, "_Province_primary")), silent = TRUE)
        if (inherits(f_p, "try-error")) {
          log_msg(LOG, sprintf("%s/Province：随机斜率失败，退回固定交互 + GDP", code))
          f_p <- fit_beta(brms::bf(y ~ t + gdp_lvl_c + t:grp + grp), dat,
                          paste0(code, "_Province_primary_fixed"))
        }
        pr_p <- pack(summarise_epred(f_p, nd, "grp"), code, lvl, "primary")
        diag_list[[paste(code, lvl, "primary")]] <- diag_one(f_p, code, lvl, "primary")
      } else {
        pr_p <- NULL
      }

      f_y <- try(fit_beta(brms::bf(y ~ t + (1 + t | grp)), dat,
                          paste0(code, "_Province_yearonly")), silent = TRUE)
      if (inherits(f_y, "try-error")) {
        log_msg(LOG, sprintf("%s/Province：year-only 随机斜率失败，退回固定交互", code))
        f_y <- fit_beta(brms::bf(y ~ t * grp), dat, paste0(code, "_Province_yearonly_fixed"))
      }
      pr_y <- pack(summarise_epred(f_y, nd, "grp"), code, lvl, "year_only")
      diag_list[[paste(code, lvl, "year_only")]] <- diag_one(f_y, code, lvl, "year_only")

      if (is.null(pr_p)) pr_p <- pr_y %>% dplyr::mutate(model = "primary")

      readr::write_csv(pr_p, file.path(OUT_TAB, paste0("projection_", code, "_Province.csv")))
      readr::write_csv(pr_y, file.path(OUT_TAB, paste0("projection_", code,
                                                       "_Province_yearonly.csv")))
      # 2030 两个变体的差异（GDP 是否改变结论）
      if (ok_gdp) {
        b_gdp <- as.numeric(posterior::as_draws_matrix(f_p)[, "b_gdp_lvl_c"])
        d30   <- pr_p$median[pr_p$Year == 2030] - pr_y$median[pr_y$Year == 2030]
        eq_list[[code]] <- tibble::tibble(
          Code = code,
          gdp_coef_median   = stats::median(b_gdp),
          gdp_coef_lo95     = unname(stats::quantile(b_gdp, 0.025)),
          gdp_coef_hi95     = unname(stats::quantile(b_gdp, 0.975)),
          gdp_coef_prob_pos = mean(b_gdp > 0),
          max_abs_diff_2030  = max(abs(d30), na.rm = TRUE),
          mean_abs_diff_2030 = mean(abs(d30), na.rm = TRUE))
      }

      proj_list[[paste(code, lvl, "primary")]]  <- pr_p
      proj_list[[paste(code, lvl, "year_only")]] <- pr_y
      next

      # ---- 3.3 其余分层 ----
    } else {
      dat <- d0 %>% dplyr::transmute(grp = factor(group), year, t = t_of(year),
                                     y = sv_transform(est / 100))
      n_grp <- nlevels(droplevels(dat$grp))
      if (nrow(dat) < 6 || n_grp < 2) {
        log_msg(LOG, sprintf("%s/%s：观测 %d/组数 %d，跳过", code, lvl, nrow(dat), n_grp)); next
      }
      if (n_grp >= 3) {
        f <- try(fit_beta(brms::bf(y ~ t + (1 + t | grp)), dat,
                          paste0(code, "_", lvl)), silent = TRUE)
        if (inherits(f, "try-error")) {
          log_msg(LOG, sprintf("%s/%s：随机斜率失败，退回固定交互", code, lvl))
          f <- fit_beta(brms::bf(y ~ t * grp), dat, paste0(code, "_", lvl, "_fixed"))
        }
      } else {
        f <- fit_beta(brms::bf(y ~ t * grp), dat, paste0(code, "_", lvl, "_fixed"))
      }
      nd <- expand.grid(grp = levels(droplevels(dat$grp)),
                        year = min(dat$year):PROJ_END, stringsAsFactors = FALSE) %>%
        dplyr::mutate(t = t_of(year))
      pr <- pack(summarise_epred(f, nd, "grp"), code, lvl, "primary")
      diag_list[[paste(code, lvl)]] <- diag_one(f, code, lvl, "primary")
    }

    readr::write_csv(pr, file.path(OUT_TAB, paste0("projection_", code, "_", lvl, ".csv")))
    proj_list[[paste(code, lvl)]] <- pr
  }
}

proj <- dplyr::bind_rows(proj_list)
readr::write_csv(proj, file.path(OUT_TAB, "projection_all_indicators.csv"))
readr::write_csv(dplyr::bind_rows(diag_list), file.path(OUT_TAB, "diagnostics.csv"))
if (length(eq_list))
  readr::write_csv(dplyr::bind_rows(eq_list), file.path(OUT_TAB, "model_equiv_Province.csv"))

# ---------------------------------------------------------------------------
# 4. 2030 汇总表
# ---------------------------------------------------------------------------
lab <- setNames(INDICATORS$label, INDICATORS$code)
dom <- setNames(INDICATORS$domain, INDICATORS$code)

# 观测点数（仅全国层，非缺失年份数）：用于标注"仅 2 点"的指标
nobs_nat <- observed %>%
  dplyr::filter(as.character(Dimension) == "National") %>%
  dplyr::count(code = as.character(code), name = "N_obs_observed")

tab1 <- proj %>%
  dplyr::filter(Year == 2030, Dimension == "National", model == "primary") %>%
  dplyr::transmute(Code = code, Indicator = lab[code], Domain = dom[code],
                   Coverage_2030 = round(median * 100, 2),
                   lo95 = round(lo95 * 100, 2), hi95 = round(hi95 * 100, 2),
                   Prob_ge_80 = round(prob_ge * 100, 1)) %>%
  dplyr::left_join(nobs_nat, by = c("Code" = "code")) %>%
  dplyr::mutate(
    N_obs_observed = as.integer(N_obs_observed),
    Note = dplyr::case_when(
      is.na(N_obs_observed) ~ "外部报告值，无微数据观测点",
      N_obs_observed < 3    ~ sprintf("仅 %d 个观测点，趋势区间由先验主导",
                                      N_obs_observed),
      TRUE                  ~ "")) %>%
  dplyr::arrange(Domain, Code)
readr::write_csv(tab1, file.path(OUT_TAB, "Table1_indicator_2030.csv"))

readr::write_csv(proj %>%
  dplyr::filter(Year == 2030, model == "primary") %>%
  dplyr::transmute(Code = code, Dimension, Group,
                   Coverage_2030 = round(median * 100, 2),
                   lo95 = round(lo95 * 100, 2), hi95 = round(hi95 * 100, 2)),
  file.path(OUT_TAB, "Table2_indicator_2030_by_level.csv"))

# ---------------------------------------------------------------------------
# 5. 打包为 RData（以后要复用结果时直接 load，不必重跑模型）
# ---------------------------------------------------------------------------
lcci_projection <- list(
  meta = list(
    created      = Sys.time(),
    script       = "R_LCCI_2023/02_project.R",
    data_years   = sort(unique(observed$year[observed$year <= LAST_YEAR])),
    last_year    = LAST_YEAR,
    proj_years   = PROJ_START:PROJ_END,
    levels       = LEVELS_TO_RUN,
    indicators   = IND_CODES,
    primary      = IND_PRIMARY,
    deleted      = DELETED,
    pmtct_source = PMTCT_EXTERNAL,
    model        = list(family = "Beta(logit, log_phi)",
                        national      = "y ~ t",
                        province_gdp  = "y ~ t + gdp_lvl_c + (1 + t | grp)",
                        province_year = "y ~ t + (1 + t | grp)",
                        subgroup_ge3  = "y ~ t + (1 + t | grp)",
                        subgroup_2    = "y ~ t * grp",
                        gdp           = "log(2020-2023 geo-mean GDP pc), centred across provinces, time-invariant",
                        mcmc = MCMC),
    transform    = "y = (p*(n-1)+0.5)/n, n=100; t = (year-1997)/10"
  ),
  observed     = observed,
  projection   = proj,
  diagnostics  = dplyr::bind_rows(diag_list),
  model_equiv  = if (length(eq_list)) dplyr::bind_rows(eq_list) else NULL,
  covariate    = cov_prov,
  table_2030   = tab1,
  availability = readr::read_csv(file.path(OUT_TAB, "availability_matrix.csv"),
                                 show_col_types = FALSE),
  fit_files    = list.files(OUT_MOD, pattern = "^fit_.*\\.rds$", full.names = FALSE)
)

save(lcci_projection, file = file.path(OUT, "LCCI_projection.RData"))
# 需要时：load(file.path(OUT, "LCCI_projection.RData"))

message("02_project.R done | fits = ", length(diag_list),
        " | RData = ", file.path(OUT, "LCCI_projection.RData"))
