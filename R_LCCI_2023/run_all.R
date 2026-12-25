# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# run_all.R  —— LCCI 敏感性分析（1997–2023 六轮 → 2024–2030）一键运行
#
# 顺序：01 构造指标 → 02 投影 → 03 合成 → 04 出图 → 05 后验预测检验 → 06 核对表
# 与主分析 R_LCCI/run_all.R 一一对应，只是多一轮 2022–23、投影起点为 2024。
#
# 用法（RStudio 或命令行）：
#   Rscript R_LCCI_2023/run_all.R    # run from repository root
#
# 产物目录：<output>/LCCI_projection_with2023
# 运行前可确认 00_config_2023.R（经主分析 00_config.R）里的 LEVELS_TO_RUN。
# =============================================================================

t0 <- Sys.time()
BASE <- "R_LCCI_2023"

steps <- c("01_build_2023.R", "02_project.R", "03_composite_lcci.R",
           "04_figures.R", "05_ppcheck.R", "06_export_check.R")

for (s in steps) {
  message("\n=============== ", s, " ===============")
  ok <- try(source(file.path(BASE, s)), silent = FALSE)
  if (inherits(ok, "try-error")) stop("失败于 ", s)
}

message("\n全部完成，用时 ", round(difftime(Sys.time(), t0, units = "mins"), 1), " 分钟")
message("Output directory: ", file.path(Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(getwd(), "output")), "LCCI_projection_with2023"))
