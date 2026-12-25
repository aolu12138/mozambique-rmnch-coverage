# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 01_read_lcci.R —— 读取 LCCI 结果中的八个 CCI 组分（不重拟合、不改 LCCI）
#
# 输入（只读）：
#   <LCCI_OUT>/cache/indicator_observed_long.csv   Dimension, group, year, code, est, se, num1, n
#   <LCCI_OUT>/tables/projection_all_indicators.csv code, Dimension, model, Group, Year, median, lo95, hi95, prob_ge
# 输出：
#   cache/component_observed.csv    八项观测值（长表，仅本套口径的观测年）
#   cache/component_projection.csv  八项投影（model = primary，全层级 1997–2030）
#   tables/component_availability.csv  八项 × 五层的可得性核对表
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("01_read_lcci")

log_msg(LOG, "读取观测值：", LCCI_OBS)
obs_raw <- readr::read_csv(LCCI_OBS, show_col_types = FALSE)
log_msg(LOG, "观测值行数：", nrow(obs_raw), " 列：", paste(names(obs_raw), collapse = ","))

log_msg(LOG, "读取投影：", LCCI_PROJ)
prj_raw <- readr::read_csv(LCCI_PROJ, show_col_types = FALSE)
log_msg(LOG, "投影行数：", nrow(prj_raw), " model 取值：",
        paste(unique(prj_raw$model), collapse = "/"))

# ---------------------------------------------------------------------------
# 1. 八项观测值
# ---------------------------------------------------------------------------
obs <- obs_raw %>%
  dplyr::filter(code %in% COMP_CODES, Dimension %in% DIMENSIONS,
                year %in% OBS_YEARS) %>%
  dplyr::select(Dimension, group, year, code, est, se, num1, n) %>%
  dplyr::mutate(code = factor(code, levels = COMP_CODES),
                Dimension = factor(Dimension, levels = DIMENSIONS)) %>%
  dplyr::arrange(Dimension, group, year, code)

# ---------------------------------------------------------------------------
# 2. 八项投影（只用 primary 口径，与 LCCI 主表一致）
# ---------------------------------------------------------------------------
prj <- prj_raw %>%
  dplyr::filter(model == "primary", code %in% COMP_CODES, Dimension %in% DIMENSIONS) %>%
  dplyr::select(code, Dimension, group = Group, year = Year,
                median, lo95, hi95, prob_ge) %>%
  dplyr::mutate(code = factor(code, levels = COMP_CODES),
                Dimension = factor(Dimension, levels = DIMENSIONS)) %>%
  dplyr::arrange(Dimension, group, year, code)

# ---------------------------------------------------------------------------
# 3. 可得性核对
# ---------------------------------------------------------------------------
avail <- tidyr::expand_grid(code = COMP_CODES, Dimension = DIMENSIONS) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    n_obs_years = paste(OBS_YEARS[OBS_YEARS %in%
                                    obs$year[obs$code == code & obs$Dimension == Dimension]],
                        collapse = "/"),
    n_obs       = sum(obs$code == code & obs$Dimension == Dimension & !is.na(obs$est)),
    n_group_year= dplyr::n_distinct(obs$group[obs$code == code & obs$Dimension == Dimension]),
    p2030       = if (any(prj$code == code & prj$Dimension == Dimension & prj$year == PROJ_END))
                     round(prj$median[prj$code == code & prj$Dimension == Dimension &
                                        prj$year == PROJ_END][1], 2) else NA_real_
  ) %>%
  dplyr::ungroup()

cat("\n== 八项 × 五层 可得性 ==\n")
print(as.data.frame(avail %>% dplyr::select(code, Dimension, n_obs_years, n_obs, n_group_year, p2030)),
      row.names = FALSE)

# 硬校验：每项在 National 必须有观测和 2030 投影；五项齐全性逐层报告
miss_obs <- avail %>% dplyr::filter(Dimension == "National", n_obs == 0)
miss_prj <- avail %>% dplyr::filter(Dimension == "National", is.na(p2030))
if (nrow(miss_obs)) log_msg(LOG, "!! 全国层缺观测：", paste(miss_obs$code, collapse = ","))
if (nrow(miss_prj)) log_msg(LOG, "!! 全国层缺 2030 投影：", paste(miss_prj$code, collapse = ","))
stopifnot(nrow(miss_obs) == 0, nrow(miss_prj) == 0)

# 每个观测年、每层是否有完整的八项（complete 口径）
wide_chk <- obs %>%
  dplyr::filter(Dimension == "National") %>%
  dplyr::transmute(year, code = as.character(code), est) %>%
  tidyr::pivot_wider(names_from = code, values_from = est)
cat("\n== 全国层各观测年八项（NA = 该年该项不可构造）==\n")
print(as.data.frame(wide_chk %>% dplyr::select(year, dplyr::all_of(COMP_CODES)) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

readr::write_csv(obs, file.path(CACHE, "component_observed.csv"))
readr::write_csv(prj, file.path(CACHE, "component_projection.csv"))
readr::write_csv(avail, file.path(OUT_TAB, "component_availability.csv"))

log_msg(LOG, "写出 component_observed.csv（", nrow(obs), " 行）、component_projection.csv（",
        nrow(prj), " 行）、component_availability.csv（", nrow(avail), " 行）")
log_msg(LOG, "==== done 01 ====")
message("01_read_lcci.R done | obs = ", nrow(obs), " | proj = ", nrow(prj))
