# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 05_ppcheck.R —— 2022–23 口径：各指标的后验预测检验（posterior predictive check）
#
# 读取 02/03 缓存的 brms 拟合（models/fit_*.rds），为每个模型画 dens_overlay：
#   粗蓝线 = 观测数据的密度；细线 = 若干次后验模拟的密度。
#   两者贴合说明 Beta 似然能复现观测分布；系统性偏离说明模型设定有问题。
#
# 产出：figures/ppcheck/ppcheck_{tag}.png（每个拟合一张）
# =============================================================================

source("R_LCCI_2023/00_config_2023.R")
source("R_LCCI_2023/plot_style.R")
LOG <- "05_ppcheck_2023.log"

OUT_PPC <- file.path(OUT_FIG, "ppcheck")
dir.create(OUT_PPC, recursive = TRUE, showWarnings = FALSE)

fits <- list.files(OUT_MOD, pattern = "^fit_.*\\.rds$", full.names = TRUE)
log_msg(LOG, sprintf("找到 %d 个拟合文件", length(fits)))

ndraws_pp <- 60
done <- 0
for (f in fits) {
  tag <- sub("\\.rds$", "", sub("^fit_", "", basename(f)))
  fit <- try(readRDS(f), silent = TRUE)
  if (inherits(fit, "try-error")) {
    log_msg(LOG, sprintf("跳过 %s：读取失败", tag)); next
  }
  p <- try(
    brms::pp_check(fit, type = "dens_overlay", ndraws = ndraws_pp) +
      ggplot2::labs(
        title    = sprintf("Posterior predictive check: %s", tag),
        subtitle = sprintf("thick blue = observed; thin lines = %d posterior replicates", ndraws_pp),
        x = "Coverage (proportion)", y = "Density") +
      theme_lcci(10),
    silent = TRUE)
  if (inherits(p, "try-error")) {
    log_msg(LOG, sprintf("跳过 %s：pp_check 失败", tag)); next
  }
  ok <- !inherits(try(
    ggplot2::ggsave(file.path(OUT_PPC, paste0("ppcheck_", tag, ".png")), p,
                    width = 7, height = 4.6, dpi = 300), silent = TRUE), "try-error")
  if (ok) done <- done + 1 else log_msg(LOG, sprintf("跳过 %s：保存失败", tag))
}

log_msg(LOG, sprintf("完成：%d / %d 张 pp-check 图 -> %s", done, length(fits), OUT_PPC))
message("05_ppcheck.R done -> ", OUT_PPC)
