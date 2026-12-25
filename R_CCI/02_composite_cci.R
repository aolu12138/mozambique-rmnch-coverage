# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 02_composite_cci.R —— 用固定权重合成 CCI（观测值 + 2030 rollup）
#
# 不拟合任何模型；八项数值全部来自 LCCI。
#   观测 CCI ：各观测年、各层级，CCI = Σ w_k · 组分_k（八项齐全才算，主口径）
#   2030 rollup：各组分 2030 投影中位数按同一权重加权
# 另出一份"可用组分权重重归一"的敏感性口径（MISSING_POLICY = available）
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("02_composite")
obs <- readr::read_csv(file.path(CACHE, "component_observed.csv"), show_col_types = FALSE)
prj <- readr::read_csv(file.path(CACHE, "component_projection.csv"), show_col_types = FALSE) %>%
  # LCCI 的投影文件存的是 0–1 比例（其图件里再乘 100），观测值 est 是 0–100；
  # 这里统一换成百分数，否则合成出的 CCI 会是 0.77 这种比例值。
  dplyr::mutate(dplyr::across(c(median, lo95, hi95), ~ .x * 100))

# ---------------------------------------------------------------------------
# 1. 观测 CCI
# ---------------------------------------------------------------------------
wide <- obs %>%
  dplyr::select(Dimension, group, year, code, est) %>%
  tidyr::pivot_wider(names_from = code, values_from = est)

wide$n_comp <- rowSums(!is.na(wide[, COMP_CODES]))

calc <- function(df, policy) {
  m <- as.matrix(df[, COMP_CODES])
  w <- matrix(rep(W_VEC[COMP_CODES], each = nrow(df)), nrow = nrow(df))
  if (policy == "complete") {
    ok <- df$n_comp == length(COMP_CODES)
    val <- ifelse(ok, rowSums(m * w, na.rm = FALSE), NA_real_)
  } else {
    ww <- w * !is.na(m)
    val <- rowSums(m * ww, na.rm = TRUE) / rowSums(ww, na.rm = TRUE)
    val[df$n_comp == 0] <- NA_real_
  }
  val
}
wide$CCI_complete  <- calc(wide, "complete")
wide$CCI_available <- calc(wide, "available")

cci_obs <- wide %>%
  dplyr::transmute(Dimension, group, year, CCI = CCI_complete,
                   CCI_available, n_comp) %>%
  dplyr::arrange(Dimension, group, year)

cat("\n== 观测 CCI（全国）==\n")
print(as.data.frame(cci_obs %>% dplyr::filter(Dimension == "National") %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)

cat("\n== 各层观测 CCI 的年份覆盖 ==\n")
print(as.data.frame(cci_obs %>% dplyr::group_by(Dimension) %>%
  dplyr::summarise(组数 = dplyr::n_distinct(group),
                   行数 = dplyr::n(),
                   可用格 = sum(!is.na(CCI)),
                   年份 = paste(sort(unique(year[!is.na(CCI)])), collapse = "/"),
                   .groups = "drop")))

# ---------------------------------------------------------------------------
# 2. 2030 rollup（由八项 2030 中位数加权）
# ---------------------------------------------------------------------------
p30 <- prj %>%
  dplyr::filter(year == PROJ_END) %>%
  dplyr::select(Dimension, group, code, median) %>%
  tidyr::pivot_wider(names_from = code, values_from = median)
p30$n_comp <- rowSums(!is.na(p30[, COMP_CODES]))
p30$CCI_rollup <- calc(p30, "complete")
p30$CCI_rollup_available <- calc(p30, "available")

cat("\n== 2030 年 CCI（rollup，全国）==\n")
print(as.data.frame(p30 %>% dplyr::filter(Dimension == "National") %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 2)))))

cat("\n== 2030 年 CCI（rollup，各层摘要）==\n")
print(as.data.frame(p30 %>% dplyr::group_by(Dimension) %>%
  dplyr::summarise(最低 = round(min(CCI_rollup, na.rm = TRUE), 1),
                   最高 = round(max(CCI_rollup, na.rm = TRUE), 1),
                   中位 = round(median(CCI_rollup, na.rm = TRUE), 1),
                   缺数格 = sum(is.na(CCI_rollup)), .groups = "drop")))

# 敏感性：去掉任一组分后 2030 全国 CCI
base_nat <- p30 %>% dplyr::filter(Dimension == "National")
drop_one <- purrr::map_dfr(COMP_CODES, function(cd) {
  keep <- setdiff(COMP_CODES, cd)
  w <- W_VEC[keep]; w <- w / sum(w)
  tibble::tibble(剔除 = cd,
                 CCI_2030 = round(sum(as.numeric(base_nat[1, keep]) * w), 2),
                 与全口径差 = round(sum(as.numeric(base_nat[1, keep]) * w) -
                                      base_nat$CCI_rollup[1], 2))
})
cat("\n== 敏感性：剔除单个组分后的 2030 全国 CCI ==\n")
print(as.data.frame(drop_one))

readr::write_csv(cci_obs, file.path(OUT_TAB, "cci_observed.csv"))
readr::write_csv(cci_obs, file.path(CACHE, "cci_observed.csv"))
readr::write_csv(p30 %>% dplyr::select(Dimension, group, dplyr::all_of(COMP_CODES),
                                       n_comp, CCI_rollup, CCI_rollup_available),
                 file.path(OUT_TAB, "cci_rollup_2030.csv"))
readr::write_csv(drop_one, file.path(OUT_TAB, "cci_sens_drop_one_component.csv"))

log_msg(LOG, "观测 CCI 行数 =", nrow(cci_obs), "；2030 rollup 行数 =", nrow(p30))
log_msg(LOG, "全国观测 CCI =",
        paste(sprintf("%d:%.1f", cci_obs$year[cci_obs$Dimension == "National"],
                      cci_obs$CCI[cci_obs$Dimension == "National"]), collapse = ", "))
log_msg(LOG, "全国 2030 rollup =", round(base_nat$CCI_rollup[1], 2))
log_msg(LOG, "==== done 02 ====")
message("02_composite_cci.R done | 全国 2030 rollup CCI = ",
        round(base_nat$CCI_rollup[1], 2))
