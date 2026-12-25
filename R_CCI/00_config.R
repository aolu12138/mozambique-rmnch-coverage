# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 00_config.R —— CCI（8 组分固定权重）重建总配置
#
# 定位：
#   本轮不改 CCI 的八个组分，也不重新拟合它们的模型；八项一律直接读取 LCCI 的
#   结果（观测值 + 2030 投影），只在"合成"这一层重建 CCI。
#
# 权重（Boerma et al. 2008，固定权重，不再用域内等权）：
#   CCI = 1/4 * [ DFPSm + (ANC4 + SBA)/2 + (BCG + 2*DPT3 + MSL)/4 + (ORS + CAREP)/2 ]
#   逐项权重：FP1549 .25 | ANC4 .125 | SBA .125 | BCG .0625 | DPT3 .125
#             | MEAS .0625 | ORS .125 | CARE .125        （合计 = 1）
#
# 两套口径（环境变量 CCI_SET 选择，默认 main）：
#   main     ：1997/2003/2011/2015 四点 → 2030，读 Revision1/LCCI_projection
#   with2023 ：再加 2023 共五点        → 2030，读 Revision1/LCCI_projection_with2023
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(tibble)
  library(brms); library(posterior); library(loo); library(ggplot2)
  library(patchwork); library(cowplot)
})

REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
CCI_SET <- Sys.getenv("CCI_SET", "main")
if (!CCI_SET %in% c("main", "with2023"))
  stop("CCI_SET 只能是 main 或 with2023，当前为：", CCI_SET)

SETS <- list(
  main = list(
    tag      = "main",
    lcci_out = file.path(OUTPUT_ROOT, "LCCI_projection"),
    out      = file.path(OUTPUT_ROOT, "CCI_projection"),
    years    = c(1997, 2003, 2011, 2015)
  ),
  with2023 = list(
    tag      = "with2023",
    lcci_out = file.path(OUTPUT_ROOT, "LCCI_projection_with2023"),
    out      = file.path(OUTPUT_ROOT, "CCI_projection_with2023"),
    years    = c(1997, 2003, 2011, 2015, 2023)
  )
)
CFG <- SETS[[CCI_SET]]

LCCI_OUT <- CFG$lcci_out
OUT      <- CFG$out
OUT_TAB  <- file.path(OUT, "tables")
OUT_FIG  <- file.path(OUT, "figures")
OUT_MOD  <- file.path(OUT, "models")
OUT_DRAW <- file.path(OUT, "draws")
OUT_LOG  <- file.path(OUT, "logs")
CACHE    <- file.path(OUT, "cache")
for (d in c(OUT, OUT_TAB, OUT_FIG, OUT_MOD, OUT_DRAW, OUT_LOG, CACHE))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# LCCI 侧文件名（只读）
LCCI_OBS  <- file.path(LCCI_OUT, "cache", "indicator_observed_long.csv")
LCCI_PROJ <- file.path(LCCI_OUT, "tables", "projection_all_indicators.csv")
LCCI_FIG  <- file.path(LCCI_OUT, "figures")

# 旧 Revision1 的 CCI 值（仅用于对账，只读）
OLD_CCI <- list(
  national = file.path(OUTPUT_ROOT, "legacy_validation", "projection_CCI_National.csv"),
  all      = file.path(OUTPUT_ROOT, "legacy_validation", "projection_all_indicators_2019_2030.csv"),
  excel    = NULL
)

# ---------------------------------------------------------------------------
# 1. 八个组分与固定权重
# ---------------------------------------------------------------------------
COMPONENTS <- tibble::tribble(
  ~code,    ~cci_name, ~domain, ~w_domain, ~w_within, ~lcci_label,
  "FP1549", "DFPSm",   "D1",    0.25,      1,         "现用现代避孕方法需求满足率 15–49",
  "ANC4",   "ANC4",    "D2",    0.25,      0.5,       "≥4 次产前检查",
  "SBA",    "SBA",     "D2",    0.25,      0.5,       "熟练接生",
  "BCG",    "BCG",     "D5",    0.25,      0.25,      "BCG 接种",
  "DPT3",   "DPT3",    "D5",    0.25,      0.5,       "DPT3 接种",
  "MEAS",   "MSL",     "D5",    0.25,      0.25,      "麻疹接种",
  "ORS",    "ORS",     "T2",    0.25,      0.5,       "腹泻患儿口服补液盐",
  "CARE",   "CAREP",   "T2",    0.25,      0.5,       "发热或咳嗽就诊"
) %>%
  dplyr::mutate(w = w_domain * w_within)

stopifnot(abs(sum(COMPONENTS$w) - 1) < 1e-12)
COMP_CODES <- COMPONENTS$code
W_VEC      <- stats::setNames(COMPONENTS$w, COMPONENTS$code)

# 与 Boerma 公式的等价性自检
w_formula <- c(FP1549 = 0.25, ANC4 = 0.125, SBA = 0.125, BCG = 0.0625,
               DPT3 = 0.125, MEAS = 0.0625, ORS = 0.125, CARE = 0.125)
stopifnot(isTRUE(all.equal(W_VEC[names(w_formula)], w_formula)))

# ---------------------------------------------------------------------------
# 2. 层级、年份与阈值
# ---------------------------------------------------------------------------
DIMENSIONS  <- c("National", "Province", "Residence", "Education", "Wealth")
OBS_YEARS   <- CFG$years
PROJ_END    <- 2030L
PROJ_START  <- max(OBS_YEARS) + 1L
PROJ_YEARS  <- PROJ_START:PROJ_END
TARGET      <- 0.80
THRESHOLDS  <- c(0.70, 0.80, 0.90)

# 缺失策略：complete = 八项齐全才计算（主口径）；available = 用可用组分权重重归一（敏感性）
MISSING_POLICY <- "complete"

# ---------------------------------------------------------------------------
# 3. 模型与 MCMC（与 LCCI 的合成指数模型一致）
# ---------------------------------------------------------------------------
SEED        <- 20261220L
CHAINS      <- 2L
CORES       <- 8L
ITER        <- 6000L
WARMUP      <- 2000L
THIN        <- 2L
ADAPT_DELTA <- 0.95
MAX_TREEDEPTH <- 12L

MIN_N_MODEL <- 2L      # 少于 2 个观测点的层级不建模
CI_LEVEL    <- 0.95

# ---------------------------------------------------------------------------
# 4. 工具
# ---------------------------------------------------------------------------
log_msg <- function(file, ...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n",
      file = file, append = TRUE, sep = " ")
}
new_log <- function(step) {
  f <- file.path(OUT_LOG, sprintf("%s_%s_%s.log", step, CCI_SET,
                                  format(Sys.time(), "%Y%m%d_%H%M%S")))
  file.create(f)
  log_msg(f, "==== start", step, "| set =", CCI_SET, "| out =", OUT, "====")
  f
}

message("00_config.R loaded | set = ", CCI_SET,
        " | 观测年 = ", paste(OBS_YEARS, collapse = "/"),
        " | 投影 = ", PROJ_START, "-", PROJ_END,
        " | LCCI = ", LCCI_OUT)
message("CCI 输出 = ", OUT)
