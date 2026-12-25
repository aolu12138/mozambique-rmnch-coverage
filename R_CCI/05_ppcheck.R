# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 05_ppcheck.R —— CCI 模型的后验预测检查与收敛诊断汇总
#   对每层模型：观测年份的观测值是否落在 95% 预测区间内、区间宽度、覆盖率
#   全国层另出 pp_check 图（观测 vs 后验预测密度）
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("05_ppcheck")
obs <- readr::read_csv(file.path(CACHE, "cci_observed.csv"), show_col_types = FALSE) %>%
  dplyr::filter(!is.na(CCI))
prj <- readr::read_csv(file.path(OUT_TAB, "cci_projection_model.csv"), show_col_types = FALSE)

rows <- list()
for (lvl in unique(prj$Dimension)) {
  mo <- file.path(OUT_MOD, paste0("fit_CCI_", lvl, ".rds"))
  if (!file.exists(mo)) mo <- file.path(OUT_MOD, paste0("fit_CCI_", lvl, ".rds"))
  if (!file.exists(mo)) { log_msg(LOG, "缺模型文件：", lvl); next }
  m  <- readRDS(mo)
  pp <- dplyr::filter(prj, Dimension == lvl, year %in% OBS_YEARS)
  oo <- dplyr::filter(obs, Dimension == lvl) %>%
    dplyr::rename(obs_val = CCI) %>%
    dplyr::left_join(dplyr::select(pp, group, year, median, lo95, hi95), by = c("group", "year"))
  oo <- oo %>% dplyr::filter(!is.na(median))
  rows[[lvl]] <- tibble::tibble(
    Dimension = lvl,
    观测年数 = nrow(oo),
    区间覆盖数 = sum(oo$obs_val >= oo$lo95 & oo$obs_val <= oo$hi95, na.rm = TRUE),
    覆盖率 = round(mean(oo$obs_val >= oo$lo95 & oo$obs_val <= oo$hi95, na.rm = TRUE), 3),
    平均区间宽 = round(mean(oo$hi95 - oo$lo95, na.rm = TRUE), 2),
    平均绝对偏差 = round(mean(abs(oo$obs_val - oo$median), na.rm = TRUE), 2))
  if (lvl == "National") {
    p <- brms::pp_check(m, ndraws = 200, type = "dens_overlay") +
      ggplot2::labs(title = "CCI 全国层：后验预测检查") +
      ggplot2::theme_minimal(base_size = 10)
    ggplot2::ggsave(file.path(OUT_FIG, "fig_CCI_ppcheck_national.png"), p,
                    width = 7, height = 5, dpi = 300)
    log_msg(LOG, "pp_check 图已输出")
  }
}
pp_tab <- dplyr::bind_rows(rows)
readr::write_csv(pp_tab, file.path(OUT_TAB, "cci_ppcheck.csv"))
cat("\n== 后验预测检查 ==\n"); print(as.data.frame(pp_tab))

dg <- readr::read_csv(file.path(OUT_TAB, "cci_diagnostics.csv"), show_col_types = FALSE)
cat("\n== 收敛诊断 ==\n")
print(as.data.frame(dg %>% dplyr::summarise(
  模型数 = dplyr::n(), maxRhat = round(max(Max_Rhat, na.rm = TRUE), 4),
  minESS = round(min(Min_ESS_bulk, na.rm = TRUE)), divergent = sum(Divergent, na.rm = TRUE))))

log_msg(LOG, "覆盖率：", paste(pp_tab$Dimension, pp_tab$覆盖率, sep = "=", collapse = ", "))
log_msg(LOG, "==== done 05 ====")
message("05_ppcheck.R done")
