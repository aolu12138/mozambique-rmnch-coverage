# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 00_config_2023.R —— LCCI 敏感性分析配置（1997–2023 六轮 → 2024–2030）
#
# 结构：先 source 主分析 00_config.R 拿到指标注册表、先验、工具函数与合成口径，
#       再把"轮次、数据路径、输出目录、按轮次码表、时间结构"覆盖成含 2023 的版本。
#       模型、先验、MCMC、CPI/CTI 合成规则、绘图风格与主分析完全一致。
#
# 与主分析（R_LCCI，1997–2018）的差异只有"多一轮 2022–23"及其必需的数据处理：
#   1) 轮次码 82：MZIR82FL / MZBR82FL / MZKR82FL / MZHR82FL（IR 为 .sav）
#   2) 疫苗分子 H2/H7/H8/H9 取 1/2/3 均算已接种（与主分析同一规则）
#   3) 2023 的 HV201/HV205 码表另成体系：51–54 计入改善，并剔除 HV225=1（共用）
#   4) 产科模块只覆盖最近 36 个月：ANC/IPTP/TT/DELIV/SBA 分母取 B19 ≤ 35
#   5) KR 的 HW1 只覆盖测量过的儿童：儿童年龄用 B19
#   6) PMTCT 用 DHS 2022–23 报告值 62%，且只有全国层
#
# 产物目录：<output>/LCCI_projection_with2023
#   figures/ tables/ models/ draws/ logs/ cache/
# =============================================================================

source("R_LCCI/00_config.R")

# ---------------------------------------------------------------------------
# 1. 路径（本口径专用，不覆盖主分析）
#    原始文件分两处：1997–2018 在主分析数据目录，2022–23 在本目录 raw_2023
# ---------------------------------------------------------------------------
RAW_2023_DIR <- Sys.getenv("MOZ_RMNH_RAW2023_DIR", unset = file.path(DATA_ROOT, "raw_2023"))
DIR_DHS <- c(DIR_DHS, RAW_2023_DIR)

# 依次搜索两个目录（主分析版本只搜单一目录，这里重写以覆盖六轮）
find_recode_files <- function(year, type) {
  ph  <- if (as.character(year) %in% names(PHASE_OVERRIDE))
    PHASE_OVERRIDE[[as.character(year)]] else SURVEYS$phase[SURVEYS$year == year]
  pat <- sprintf("MZ%s%s", type, ph)
  hits <- unlist(lapply(DIR_DHS, function(d) {
    if (!dir.exists(d)) return(character(0))
    list.files(d, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  }), use.names = FALSE)
  if (!length(hits)) return(character(0))
  hits <- hits[stringr::str_detect(hits, stringr::regex("\\.(dta|sav|sas7bdat|zip)$",
                                                       ignore_case = TRUE))]
  if (length(hits) > 1)
    hits <- hits[order(match(tools::file_ext(tolower(hits)), RECODE_EXT), na.last = TRUE)]
  hits
}

OUT      <- file.path(OUTPUT_ROOT, "LCCI_projection_with2023")
OUT_TAB  <- file.path(OUT, "tables")
OUT_FIG  <- file.path(OUT, "figures")
OUT_MOD  <- file.path(OUT, "models")
OUT_DRAW <- file.path(OUT, "draws")
OUT_LOG  <- file.path(OUT, "logs")
CACHE    <- file.path(OUT, "cache")
for (d in c(OUT, OUT_TAB, OUT_FIG, OUT_MOD, OUT_DRAW, OUT_LOG, CACHE))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. 轮次：主分析五轮 + 2022–23（phase 82）
# ---------------------------------------------------------------------------
SURVEYS <- dplyr::bind_rows(
  SURVEYS,
  tibble::tribble(
    ~year, ~phase, ~round_type, ~has_br, ~note,
    2023,  "82",   "DHS-VIII",  TRUE,
    paste("2022–23 DHS；KR 无 HW1 实测月龄（仅 4028 人有），儿童年龄改用 B19；",
          "疫苗仅对 0–35 月龄采集；产科模块仅覆盖最近 36 个月（B19≤35）；HR 无 HV106；",
          "HV201/HV205 码值另成体系；PMTCT 用报告值 62%")
  )
)
YEAR_LIST      <- SURVEYS$year
PHASE_OVERRIDE <- c(PHASE_OVERRIDE, "2023" = "82")

# ---------------------------------------------------------------------------
# 3. 2023 年 WASH 码表（依据 MZHR82FL 的 HV201/HV205 值标签逐码归类）
#    HV201：11 入户自来水 12 院内 13 邻居 14 公共水栓 21 机井/钻孔 31 保护井
#           32 未保护井 41 保护泉 42 未保护泉 43 地表水 51 雨水 61 运水车
#           71 瓶装水 96 其他
#    → 改善型 = 11,12,13,14,21,31,41,51,61,71（与 2011/2015 同口径）
#    HV205：11/12/14/15 冲水；21 VIP 22 带板坑厕 23 无板坑厕 31 无设施
#           51–54 "不冲水"分别接入下水道/化粪池/其他/去向不明（人工冲洗式）
#           96 其他；本轮无 13（冲水入坑厕）与 41（堆肥）
#    → 改善型 = 11,12,13,14,15,21,22,51,52,53,54，且 HV225≠1（非共用）
#       敏感性：若把 51–54 视为未改善，2023 全国值由约 30% 降到约 23%
# ---------------------------------------------------------------------------
WATER_IMPROVED_BY_YEAR <- c(WATER_IMPROVED_BY_YEAR,
                            list(`2023` = c(11, 12, 13, 14, 21, 31, 41, 51, 61, 71)))
SANIT_IMPROVED_BY_YEAR <- c(SANIT_IMPROVED_BY_YEAR,
                            list(`2023` = c(11, 12, 13, 14, 15, 21, 22, 51, 52, 53, 54)))
SHARED_AVAILABLE <- c(SHARED_AVAILABLE, `2023` = TRUE)

# ---------------------------------------------------------------------------
# 4. 2023 专用参数：产科窗口 35 个月；儿童年龄用 B19
# ---------------------------------------------------------------------------
WIN_BIRTH_2023 <- 35
AGE_VAR_2023   <- "B19"

birth_window <- function(year) {
  if (identical(as.integer(year), 2023L)) WIN_BIRTH_2023 else BIRTH_WINDOW_MONTHS
}

# ---------------------------------------------------------------------------
# 5. PMTCT：追加 DHS 2022–23 报告值（孕期 HIV 检测并获知结果），仅全国层
# ---------------------------------------------------------------------------
PMTCT_EXTERNAL <- dplyr::bind_rows(
  PMTCT_EXTERNAL,
  tibble::tibble(year = 2023, est = 62,
                 source = "DHS 2022–23, Figure 13.4 (HIV testing during pregnancy)")
)

# ---------------------------------------------------------------------------
# 6. 时间结构：观测末年 2023 → 投影 2024–2030
# ---------------------------------------------------------------------------
DATA_YEARS <- sort(unique(SURVEYS$year))
LAST_YEAR  <- max(DATA_YEARS)          # 2023
PROJ_START <- LAST_YEAR + 1            # 2024
PROJ_YEARS <- PROJ_START:PROJ_END

# ---------------------------------------------------------------------------
# 7. 复合指标：2023 年 8 项预防指标齐全，纳入合成（2018 仍不合成）
#    合成规则、指标集合与主分析完全相同，只多一个观测年
# ---------------------------------------------------------------------------
COMPOSITE_YEARS <- c(1997, 2003, 2011, 2015, 2023)
ROLL_START      <- 2016

message("00_config_2023.R loaded | years = ", paste(DATA_YEARS, collapse = "/"),
        " | 合成年 = ", paste(COMPOSITE_YEARS, collapse = "/"),
        " | proj = ", PROJ_START, "-", PROJ_END,
        " | OUT = ", OUT)
