# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 06_export_check.R —— CCI 结果汇总、与旧 Revision1 值对账、敏感性、图件清单
#   对账拆解：
#     old_rollup = Σ w_old · 旧八项 2030 值      （旧口径，来自 bayes_output）
#     new_rollup = Σ w_new · 新八项 2030 值      （本轮，八项来自 LCCI）
#     权重效应   = Σ (w_new − w_old) · 旧值
#     数值效应   = Σ w_new · (新值 − 旧值)
#   另附：旧模型 CCI 2030 vs 新模型 CCI 2030（两者都是直接建模，不是 rollup）
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("06_export")
rd <- function(n) {
  p <- file.path(OUT_TAB, n)
  if (file.exists(p)) readr::read_csv(p, show_col_types = FALSE) else NULL
}
obs_c  <- rd("cci_observed.csv")
roll   <- rd("cci_rollup_2030.csv")
mod    <- rd("cci_projection_model.csv")
dg     <- rd("cci_diagnostics.csv")
pp     <- rd("cci_ppcheck.csv")
mani   <- rd("figure_manifest.csv")
sens_d <- rd("cci_sens_drop_one_component.csv")

# ---------------------------------------------------------------------------
# 1. 旧口径（bayes_output）
# ---------------------------------------------------------------------------
old_map <- c(FP1549 = "FP", ANC4 = "ANC", SBA = "Delivery", BCG = "BCG",
             DPT3 = "DPT3", MEAS = "Measles", ORS = "ORS", CARE = "CAREP")
old_comp <- NULL; old_cci30 <- NA_real_
if (file.exists(OLD_CCI$all)) {
  b <- readr::read_csv(OLD_CCI$all, show_col_types = FALSE)
  z <- b %>% dplyr::filter(Year == 2030, Level == "National",
                           Indicator %in% unname(old_map)) %>%
    dplyr::select(Indicator, median) %>%
    dplyr::mutate(median = median * 100)
  old_comp <- tibble::tibble(code = names(old_map)[match(z$Indicator, old_map)],
                             old = z$median)
}
if (file.exists(OLD_CCI$national)) {
  a <- readr::read_csv(OLD_CCI$national, show_col_types = FALSE)
  z <- a %>% dplyr::filter(Year == 2030)
  if (nrow(z)) old_cci30 <- z$median[1] * 100
}

new_comp <- roll %>% dplyr::filter(Dimension == "National") %>%
  dplyr::select(dplyr::all_of(COMP_CODES)) %>%
  tidyr::pivot_longer(dplyr::everything(), names_to = "code", values_to = "new")
new_roll <- roll$CCI_rollup[roll$Dimension == "National"][1]

recon <- NULL
if (!is.null(old_comp)) {
  cmp <- dplyr::left_join(old_comp, new_comp, by = "code") %>%
    dplyr::left_join(COMPONENTS %>% dplyr::select(code, w), by = "code") %>%
    dplyr::mutate(w_old = w, 差值 = new - old, 加权差 = w * 差值)
  old_roll <- sum(cmp$w_old * cmp$old)
  recon <- list(
    tab = cmp %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3))),
    old_rollup = old_roll, new_rollup = new_roll,
    weight_effect = sum((cmp$w - cmp$w_old) * cmp$old),
    value_effect  = sum(cmp$w * cmp$差值),
    total         = new_roll - old_roll)
  cat("\n== 对账分解 ==\n")
  cat(sprintf("旧 rollup %.2f → 新 rollup %.2f（总差 %+.2f）\n", old_roll, new_roll, recon$total))
  cat(sprintf("  权重效应 %+.2f | 八项数值效应 %+.2f\n", recon$weight_effect, recon$value_effect))
  print(as.data.frame(recon$tab))
}

# ---------------------------------------------------------------------------
# 2. 阈值敏感性（全国模型）
# ---------------------------------------------------------------------------
thr <- NULL
mo <- file.path(OUT_MOD, "fit_CCI_National.rds")
if (file.exists(mo) && file.exists(file.path(OUT_TAB, "cci_projection_model.csv"))) {
  m <- readRDS(mo)
  nd <- data.frame(year = PROJ_END, t = (PROJ_END - 1997) / 10)
  ep <- as.numeric(posterior::as_draws_matrix(brms::posterior_epred(m, newdata = nd, summary = FALSE)))
  thr <- tibble::tibble(阈值 = THRESHOLDS * 100,
                        达到概率 = round(vapply(THRESHOLDS, function(t) mean(ep >= t), 1), 3),
                        中位数 = round(median(ep) * 100, 2),
                        下界95 = round(quantile(ep, 0.025) * 100, 2),
                        上界95 = round(quantile(ep, 0.975) * 100, 2))
  cat("\n== 阈值敏感性（2030 全国）==\n"); print(as.data.frame(thr))
}

# ---------------------------------------------------------------------------
# 3. 导出 Excel
# ---------------------------------------------------------------------------
wb <- openxlsx::createWorkbook()
add <- function(name, df, note = NULL) {
  if (is.null(df) || !nrow(df)) return(invisible())
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, df)
  openxlsx::addStyle(wb, name, openxlsx::createStyle(
    textDecoration = "bold", fgFill = "#DDEBF7"), rows = 1, cols = 1:ncol(df), gridExpand = TRUE)
  openxlsx::freezePane(wb, name, firstActiveRow = 2)
  invisible()
}
add("观测CCI", obs_c)
add("2030合成", roll)
if (!is.null(recon)) add("与旧值对账", recon$tab)
add("分层投影", mod %>% dplyr::filter(year >= min(OBS_YEARS)))
add("诊断", dg)
add("后验检查", pp)
add("敏感性_剔除组分", sens_d)
if (!is.null(thr)) add("敏感性_阈值", thr)
add("图件清单", mani)

openxlsx::addWorksheet(wb, "说明")
openxlsx::writeData(wb, "说明", data.frame(项目 = c(
  "口径", "权重", "数据来源", "建模", "两套", "对账口径"),
  内容 = c(
    "CCI = 1/4[DFPSm + (ANC4+SBA)/2 + (BCG+2·DPT3+MSL)/4 + (ORS+CAREP)/2]，与 Boerma et al. 2008 一致",
    "逐项：FP1549 .25、ANC4 .125、SBA .125、BCG .0625、DPT3 .125、MEAS .0625、ORS .125、CARE .125（合计 1）",
    paste0("八项全部读取 LCCI 结果：", LCCI_OUT, "；八项模型未重新拟合"),
    "对合成后的 CCI 序列做 Beta 回归（y ~ t 或 y ~ t + (1+t|组)），family = Beta(logit)，与 LCCI 03 同设定同先验",
    paste0("本文件为 ", CCI_SET, " 一套；另一套在同级目录 ", ifelse(CCI_SET == "main", "CCI_projection_with2023", "CCI_projection")),
    "旧值来自 Revision1/bayes_output/tables（projection_all_indicators_2019_2030.csv 与 projection_CCI_National.csv），权重效应按 Σ(w_new−w_old)·旧值计算")),
  colNames = TRUE)
openxlsx::setColWidths(wb, "说明", cols = 1:2, widths = c(14, 120))

out <- file.path(OUT_TAB, "CCI_results.xlsx")
openxlsx::saveWorkbook(wb, out, overwrite = TRUE)
log_msg(LOG, "导出 ", out)
log_msg(LOG, "==== done 06 ====")
message("06_export_check.R done | ", out)
