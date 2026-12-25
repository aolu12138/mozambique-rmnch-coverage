# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 00_config.R  —— LCCI 指标投影总配置（主分析：1997–2018 → 2019–2030）
#
# 口径（按 2026-12 讨论确定）：
#   1) 只用 1997–2018 的五个调查轮次，**不使用 2022–23 DHS**；
#      2022–23 轮及其敏感性分析由仓库中的 R_LCCI_2023/ 单独运行，
#      产物写到 output/LCCI_projection_with2023，与本目录互不影响。
#   2) 24 个候选指标中，标"直接删除"的 4 项不进入本流程：
#      FP_IUD / ANC_COUNSEL / PNC48H / SSC（DHS 无条件构造，见 DELETED）；
#      另有"早开奶"（出生后 1 小时内开始母乳喂养）1 项因各轮缺少口径一致的变量，
#      同样不进入本流程；
#   3) 其余 19 项（24 − 4 项删除 − 早开奶 1 项）全部做 1997–2018 → 2030 的投影并出图；
#      其中 FP_DFPSM1519 与 ANC8 为"仅单独指标"：出图、不出合成；
#   4) PMTCT 不再用 DHS 微数据（1997–2018 无 ARV 变量），改用 DHS 报告
#      Figure 13.4「孕期 HIV 检测并获知结果」的 2003/2011/2015 三点，
#      作为预防域 D3 的指标（口径变化见 PMTCT_EXTERNAL 注释）。
#
# 产物目录：<output>/LCCI_projection
#   figures/  tables/  models/  draws/  logs/  cache/
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(stringr); library(haven); library(survey)
  library(brms); library(posterior); library(loo); library(ggplot2)
  library(patchwork); library(tibble)
})

# 复杂抽样：1997/2003 的部分层只有 1 个 PSU（lonely PSU），survey 默认会报错。
# "adjust" 把孤独 PSU 的中心化到总体均值，是 DHS 分析的通行做法。
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

# ---------------------------------------------------------------------------
# 1. 路径
# ---------------------------------------------------------------------------
# Run scripts from the repository root, or set MOZ_RMNH_REPO_ROOT.
REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
DATA_ROOT <- Sys.getenv("MOZ_RMNH_DATA_ROOT", unset = file.path(REPO_ROOT, "data"))
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
ROOT     <- DATA_ROOT
DIR_DHS  <- file.path(ROOT, "Mozambique__1997-2018DHS")
OUT      <- file.path(OUTPUT_ROOT, "LCCI_projection")
OUT_TAB  <- file.path(OUT, "tables")
OUT_FIG  <- file.path(OUT, "figures")
OUT_MOD  <- file.path(OUT, "models")
OUT_DRAW <- file.path(OUT, "draws")
OUT_LOG  <- file.path(OUT, "logs")
CACHE    <- file.path(OUT, "cache")
for (d in c(OUT, OUT_TAB, OUT_FIG, OUT_MOD, OUT_DRAW, OUT_LOG, CACHE))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. 调查轮次（不使用 2023）
# ---------------------------------------------------------------------------
SURVEYS <- tibble::tribble(
  ~year, ~phase, ~round_type, ~has_br, ~note,
  1997,  "31",   "DHS-III",   TRUE,  "无财富指数（V190/HV270 缺失）；HR 变量名为小写 hv201/hv205",
  2003,  "41",   "DHS-IV",    TRUE,  "全模块；IPTp 模块未实施（ML1 全空）",
  2011,  "62",   "DHS-V",     TRUE,  "全模块（文件名 MZxx62）",
  2015,  "71",   "AIS",       TRUE,  "无 M13（ANC 首检月龄）与 M1（破伤风）、M34 全空",
  2018,  "7A",   "IMASIDA",   FALSE, "无 BR 文件；IR 内有 M13/M14，无 M15/M3A-C/M1/M34/M14>=8 免疫与腹泻模块"
)
YEAR_LIST      <- SURVEYS$year
PHASE_OVERRIDE <- c("2011" = "62")   # 2011 实际文件编号是 62 而不是 51

RECODE_EXT <- c("dta", "sav", "sas7bdat", "zip")

find_recode_files <- function(year, type) {
  ph  <- if (as.character(year) %in% names(PHASE_OVERRIDE))
    PHASE_OVERRIDE[[as.character(year)]] else SURVEYS$phase[SURVEYS$year == year]
  pat <- sprintf("MZ%s%s", type, ph)
  hits <- list.files(DIR_DHS, pattern = pat, recursive = TRUE,
                     full.names = TRUE, ignore.case = TRUE)
  hits <- hits[str_detect(hits, regex("\\.(dta|sav|sas7bdat|zip)$", ignore_case = TRUE))]
  if (length(hits) > 1)
    hits <- hits[order(match(tools::file_ext(tolower(hits)), RECODE_EXT), na.last = TRUE)]
  hits
}

read_recode <- function(path) {
  if (length(path) == 0 || is.na(path[1]) || !file.exists(path[1])) return(NULL)
  ext <- tolower(tools::file_ext(path[1]))
  if (ext == "dta")      return(haven::read_dta(path[1]))
  if (ext == "sav")      return(haven::read_sav(path[1]))
  if (ext == "sas7bdat") return(haven::read_sas(path[1]))
  if (ext == "zip") {
    tmp <- file.path(tempdir(), paste0("unz_", basename(path[1])))
    utils::unzip(path[1], exdir = tmp)
    inner <- list.files(tmp, pattern = "\\.(dta|sav|sas7bdat)$",
                        recursive = TRUE, full.names = TRUE)
    if (!length(inner)) return(NULL)
    return(read_recode(inner[1]))
  }
  NULL
}

# ---------------------------------------------------------------------------
# 3. 分组层级
# ---------------------------------------------------------------------------
LEVELS_ALL <- c("National", "Province", "Residence", "Education", "Wealth")
# 五个层级全部投影（全国 + 省 + 居住地 + 教育 + 财富）。
# 只想要全国时改成 c("National")，拟合次数可从约 100 次降到 20 次。
LEVELS_TO_RUN <- LEVELS_ALL

PROVINCES  <- c("Niassa", "Cabo Delgado", "Nampula", "Zambézia", "Tete",
                "Manica", "Sofala", "Inhambane", "Gaza",
                "Maputo Province", "Maputo City")
EDU_LEVELS <- c("Illiterate", "Primary", "Secondary", "Higher&above")
WQ_LEVELS  <- c("Poorest", "Poorer", "Middle", "Richer", "Richest")
RES_LEVELS <- c("Rural", "Urban")

prov_name <- function(x) {
  s <- toupper(iconv(as.character(x), to = "ASCII//TRANSLIT"))
  s <- gsub("[^A-Z ]", " ", s); s <- gsub("\\s+", " ", trimws(s))
  dplyr::case_when(
    grepl("NIASSA", s)                            ~ "Niassa",
    grepl("CABO DELGADO", s)                      ~ "Cabo Delgado",
    grepl("NAMPULA", s)                           ~ "Nampula",
    grepl("ZAMBEZIA", s)                          ~ "Zambézia",
    # 1997 年 IR/KR/HR 的值标签是乱码（"Zamb‚zia" / "Zamb倆ia"），转 ASCII 后
    # 变成 "ZAMB ZIA" / "ZAMB IA"，匹配不到 ZAMBEZIA，故只认 ZAMB 前缀兜底。
    grepl("^ZAMB", s)                             ~ "Zambézia",
    grepl("TETE", s)                              ~ "Tete",
    grepl("MANICA", s)                            ~ "Manica",
    grepl("SOFALA", s)                            ~ "Sofala",
    grepl("INHAMBANE", s)                         ~ "Inhambane",
    grepl("GAZA", s)                              ~ "Gaza",
    grepl("CIDADE|CITY", s) & grepl("MAPUTO", s)  ~ "Maputo City",
    grepl("MAPUTO", s)                            ~ "Maputo Province",
    TRUE                                          ~ NA_character_)
}

edu_label <- function(x) factor(dplyr::case_when(
  x == 0 ~ "Illiterate", x == 1 ~ "Primary",
  x == 2 ~ "Secondary",  x == 3 ~ "Higher&above",
  TRUE   ~ NA_character_), levels = EDU_LEVELS)

wq_label <- function(x) factor(dplyr::case_when(
  x == 1 ~ "Poorest", x == 2 ~ "Poorer", x == 3 ~ "Middle",
  x == 4 ~ "Richer",  x == 5 ~ "Richest"), levels = WQ_LEVELS)

res_label <- function(x) factor(dplyr::case_when(
  x == 1 ~ "Urban", x == 2 ~ "Rural"), levels = RES_LEVELS)

# ---------------------------------------------------------------------------
# 4. 指标注册表（19 项 = 24 项 − 4 项删除 − 早开奶 1 项）
#    role: primary 进入 CPI/CTI；sensitivity 只出单独图
#    domain: D1–D6 预防域，T1–T2 治疗域
# ---------------------------------------------------------------------------
INDICATORS <- tibble::tribble(
  ~code,     ~label,                                                        ~domain, ~role,        ~src,    ~vars,
  "FP1549",  "Demand for family planning satisfied by modern methods (15–49 y)", "D1", "primary",     "IR", "V626, V605, V502, V012",
  "FP1519",  "Demand for family planning satisfied by modern methods (15–19 y)", "D1", "sensitivity", "IR", "V626, V605, V502, V012",
  "ANC16",   "First antenatal care visit before 16 weeks",                   "D2", "primary",     "BR",   "M13",
  "ANC4",    "At least four antenatal care visits",                          "D2", "primary",     "BR",   "M14",
  "ANC8",    "At least eight antenatal care visits",                         "D2", "sensitivity", "BR",   "M14",
  "IPTP",    "Intermittent preventive treatment in pregnancy (≥1 dose SP)",  "D3", "primary",     "BR",   "ML1",
  "ITN",     "Insecticide-treated net use (proxy: net type last night)",     "D3", "primary",     "IR",   "ML101",
  "PMTCT",   "HIV testing during ANC and receipt of results",                "D3", "primary",     "external", "—",
  "TT",      "Neonatal tetanus protection (≥2 doses)",                       "D4", "primary",     "BR",   "M1",
  "BCG",     "BCG immunisation",                                             "D5", "primary",     "KR",   "H2, HW1",
  "POLIO3",  "Polio3 immunisation",                                          "D5", "primary",     "KR",   "H8, HW1",
  "DPT3",    "DPT3 immunisation",                                            "D5", "primary",     "KR",   "H7, HW1",
  "MEAS",    "Measles immunisation",                                         "D5", "primary",     "KR",   "H9, HW1",
  "WATER",   "Population using at least basic drinking water",               "D6", "primary",     "HR",   "HV201",
  "SANIT",   "Population using at least basic sanitation",                   "D6", "primary",     "HR",   "HV205, HV225",
  "DELIV",   "Institutional delivery",                                       "T1", "primary",     "BR",   "M15",
  "SBA",     "Skilled birth attendance",                                     "T1", "primary",     "BR",   "M3A, M3B, M3C",
  "ORS",     "Oral rehydration salts for diarrhoea",                         "T2", "primary",     "KR",   "H11, H13",
  "CARE",    "Care seeking for fever or cough",                              "T2", "primary",     "KR",   "H22, H31, H32Z"
)

IND_CODES   <- INDICATORS$code
IND_PRIMARY <- INDICATORS$code[INDICATORS$role == "primary"]

# 域定义与顺序（附录 Table S3 的顺序）
DOMAINS <- tibble::tribble(
  ~domain, ~composite, ~label,
  "D1", "CPI", "Family planning",
  "D2", "CPI", "Antenatal care",
  "D3", "CPI", "Prevention of infection in pregnancy",
  "D4", "CPI", "Newborn care",
  "D5", "CPI", "Immunisation",
  "D6", "CPI", "Nutrition, water and sanitation",
  "T1", "CTI", "Delivery care",
  "T2", "CTI", "Child case management"
)

# 被删除的 4 项（保留记录，便于在稿件/日志中说明为什么没有它们）
DELETED <- tibble::tribble(
  ~code,       ~label,                                          ~reason,
  "FP_IUD",    "Provision of IUD insertion services",           "机构层面（SPA/HMIS）指标，DHS 无对应变量",
  "ANC_COUNSEL","At least four ANC counselling sessions",       "DHS 无对应变量，原值来自 HMIS",
  "PNC48H",    "Postnatal care within 48 hours",                "仅 1 个观测；HMIS 口径，DHS 的 M62 只是出院前检查",
  "SSC",       "Immediate skin-to-skin contact after birth",    "DHS 无对应变量，原值来自 HMIS"
)

# ---------------------------------------------------------------------------
# 5. PMTCT 外部数据（DHS 报告 Figure 13.4）
#    "Percentage of women age 15–49 who gave birth in the 2 years prior to the
#     survey who were tested during ANC and received the results"
#    2003=3, 2011=58, 2015=67（2022–23 的 62 不进本口径）
#    注意：这是"孕期 HIV 检测且获知结果"，不是 ART 覆盖率；
#    1997 无 HIV 模块 → 该年无值。仅全国层面可得，分省/分层无此数据。
# ---------------------------------------------------------------------------
PMTCT_EXTERNAL <- tibble::tribble(
  ~year, ~est, ~source,
  2003,   3,   "DHS 2003, Figure 13.4 (HIV testing during pregnancy)",
  2011,  58,   "DHS 2011, Figure 13.4 (HIV testing during pregnancy)",
  2015,  67,   "AIS 2015, Figure 13.4 (HIV testing during pregnancy)"
)
PMTCT_LEVELS <- "National"   # 只有全国层面

# ---------------------------------------------------------------------------
# 6. 变量口径常量
# ---------------------------------------------------------------------------
# 省级 GDP（时不变协变量，与 R_CCI 完全一致）：
# 取 2020–2023 省级人均 GDP 的几何均值 → 自然对数 → 11 省间中心化。
# 只有省级模型使用；全国模型因五年观测共用一个常数、与截距共线，不纳入。
GDP_PROV <- tibble::tribble(
  ~Province,          ~GDPpc_2020_2023,
  "Cabo Delgado",      32732.3050050435,
  "Gaza",              43166.6334444051,
  "Inhambane",         52694.2209939777,
  "Manica",            42088.2346478477,
  "Maputo City",      129511.387999183,
  "Maputo Province",   63028.9663885208,
  "Nampula",           22275.6899569798,
  "Niassa",            24984.2158961676,
  "Sofala",            45286.592142887,
  "Tete",              36742.9322453474,
  "Zambézia",          16206.3043587003
)
GDP_T0 <- 2020

# 出生窗口（月）：BR/IR 取最近一次活产，5 年内
BIRTH_WINDOW_MONTHS <- 60

AGE_WINDOW <- list(BCG = c(12, 23), POLIO3 = c(12, 23),
                   DPT3 = c(12, 23), MEAS = c(12, 23),   # 与 R_CCI 保持一致
                   ORS = c(0, 59), CARE = c(0, 59))

# 疫苗分子：H2/H7/H8/H9 取 1（卡上有日期）、2（母亲回忆）、3（卡上标记）均算已接种；
# 8（不知道）与缺失不计入分子，分母保持年龄窗口内全部儿童。
VACC_DONE_CODES <- c(1, 2, 3)

ORS_TRIG_H11   <- 2
ORS_VAL_H13    <- 2
CARE_TRIG_H22  <- 1
CARE_TRIG_H31  <- 2
CARE_VAL_H32Z  <- 1

# ITN：DHS 没有"孕期使用蚊帐"变量，这里用 IR 的 ML101（受访者昨晚所用蚊帐类型）
# 作代理。ML101 值标签（各轮一致）：0=无蚊帐，1=仅药浸帐，2=药浸与普通帐混用，
# 3=仅普通帐 → 使用者取 1 与 2；3（仅未处理蚊帐）不算
ITN_PROXY_VAR   <- "ML101"
ITN_PROXY_CODES <- c(1, 2)

# JMP 口径（按轮次分别定义，依据各轮 HR 文件的值标签逐码核对，2026-12）
# 各轮码表不同，不能用同一套码：
#   1997：WELL WATER（未区分保护/未保护）→ 21/22 私人井计入，23 公共井不计；
#         Spring(31) 未标注保护状态 → 不计；Rainwater(41)/Tanker(51)/Bottled(61) 计入
#   2003：OPEN WELL WATER 家族 → 21/22/23 全部不计；31 为"Protected public well"计入
#   2011/2015：DUG WELL 家族 → 31 保护井、33 带泵钻孔计入，32 未保护井不计；
#         41 保护泉计入，42/43 不计；61/62/71（水车/水箱/瓶装）计入
#   2018：无 33 码，其余同 2011
WATER_IMPROVED_BY_YEAR <- list(
  `1997` = c(11, 12, 13, 21, 22, 31, 41, 51, 61),
  `2003` = c(11, 12, 13, 21, 22, 31, 51),
  `2011` = c(11, 12, 13, 14, 21, 31, 33, 41, 51, 61, 62, 71),
  `2015` = c(11, 12, 13, 14, 21, 31, 33, 41, 51, 61, 62, 71),
  `2018` = c(11, 12, 13, 14, 21, 31, 41, 51, 61, 62, 71)
)
# HV205 改善型厕所：
#   1997：11 自家冲水、21 传统坑厕、22 厕所；12 共用冲水不计，31 无设施不计
#   2003：11 冲水、21 坑厕；22"无冲水厕所"不计
#   2011：11–14 冲水、15/16"不知道排向"、21 VIP、22 带板坑厕、41 堆肥；
#         23 无板坑厕、31 无设施、42 桶、43 悬挂均不计
#   2015：该轮标签另成体系 → 11 冲水、12 无冲水厕所、21 改良坑厕、22 传统改良坑厕；23 未改良不计
#   2018：11–15 冲水、21 VIP、22 带板坑厕、41 堆肥
SANIT_IMPROVED_BY_YEAR <- list(
  `1997` = c(11, 21, 22),
  `2003` = c(11, 21),
  `2011` = c(11, 12, 13, 14, 15, 16, 21, 22, 41),
  `2015` = c(11, 12, 21, 22),
  `2018` = c(11, 12, 13, 14, 15, 21, 22, 41)
)
# 哪些轮次有 HV225（是否与他人共用）：1997 的 HR 没有该变量，
# 无法剔除共用设施 → 该轮卫生设施率偏高，需在结果表与正文中注明
SHARED_AVAILABLE <- c(`1997` = FALSE, `2003` = TRUE, `2011` = TRUE,
                      `2015` = TRUE, `2018` = TRUE)
shared_available <- function(year) {
  key <- as.character(year)
  if (key %in% names(SHARED_AVAILABLE)) isTRUE(unname(SHARED_AVAILABLE[[key]])) else FALSE
}

# 1997 的 HR 变量为小写 hv201/hv205/hv225，读取时统一转大写映射
LOWER_HR_MAP <- c(hv201 = "HV201", hv205 = "HV205", hv225 = "HV225",
                  hv024 = "HV024", hv025 = "HV025", hv106 = "HV106",
                  hv270 = "HV270", hv021 = "HV021", hv022 = "HV022", hv005 = "HV005")

MIN_N_CELL <- 30
CHECK_TRIGGERS <- TRUE

# 哪些分层维度需要额外输出"每个类别一张"的独立图（文件量大：省 220、教育 80、财富 100、城乡 40）
SINGLE_CATEGORY_DIMS <- c("Province", "Residence", "Education", "Wealth")

# ---------------------------------------------------------------------------
# 7. 建模与绘图常量（与 R_CCI 完全一致）
# ---------------------------------------------------------------------------
TARGET   <- 0.80
PROJ_END <- 2030
T0_YEAR  <- 1997; T_SCALE <- 10
t_of <- function(y) (y - T0_YEAR) / T_SCALE

SV_N <- 100
sv_transform <- function(p, n = SV_N) (p * (n - 1) + 0.5) / n

MCMC <- list(chains = 4, iter = 6000, warmup = 2000, thin = 2,
             adapt_delta = 0.99, max_treedepth = 12, seed = 20260101)

PRIORS <- c(
  prior(normal(0, 10),        class = "Intercept"),
  prior(normal(0, 5),         class = "b"),
  prior(student_t(3, 0, 2.5), class = "sd"),
  prior(lkj(2),               class = "cor"),
  prior(gamma(0.1, 0.1),      class = "phi")
)

# 无随机效应的模型（全国 y ~ t、居住地 y ~ t*grp）不能带 sd/cor 先验，否则 brms 报
# "priors do not correspond to any model parameter"
PRIORS_FIXED <- PRIORS[!(PRIORS$class %in% c("sd", "cor")), , drop = FALSE]
class(PRIORS_FIXED) <- class(PRIORS)
priors_for <- function(formula) {
  txt <- paste(deparse(formula), collapse = " ")
  if (grepl("\\|", txt)) PRIORS else PRIORS_FIXED
}

# ---------------------------------------------------------------------------
# 8. 时间结构
# ---------------------------------------------------------------------------
DATA_YEARS <- sort(unique(SURVEYS$year))
LAST_YEAR  <- max(DATA_YEARS)          # 2018
PROJ_START <- LAST_YEAR + 1            # 2019
PROJ_YEARS <- PROJ_START:PROJ_END

# ---------------------------------------------------------------------------
# 9. 复合指标口径（2026-12 确定）
#    CPI 只用 1997/2003/2011/2015 四年都齐全的 8 项预防指标，覆盖 4 个域
#    （D1 计划生育、D2 产前保健、D5 免疫、D6 营养与饮水卫生）；
#    D3（感染预防：IPTP/ITN/PMTCT）与 D4（新生儿保健：TT）因缺年份不进入 CPI。
#    CTI 用 3 项治疗指标（T1 熟练接生；T2 ORS/求医），四年齐全；
#    机构分娩（DELIV）只报观测与单独图，不进 CTI 域平均（与 SBA 近乎重复）。
#    2018 年指标过少，不计算任何复合指标。
# ---------------------------------------------------------------------------
COMPOSITE_YEARS <- c(1997, 2003, 2011, 2015)
CPI_CODES   <- c("FP1549", "ANC4", "BCG", "POLIO3", "DPT3", "MEAS",
                 "WATER", "SANIT")
CPI_DOMAINS <- c("D1", "D2", "D5", "D6")
# T1 只用熟练接生：机构分娩与 SBA 在分母一致时仅差 0.2–1.1 pp（非机构但有熟练接生者仅 0.8–2.5%），
# 两者同时进域平均等于把"机构分娩"计两次。DELIV 保留观测与单独图表，但不参与 CTI 域平均。
CTI_CODES   <- c("SBA", "ORS", "CARE")
CTI_DOMAINS <- c("T1", "T2")

# 滚动合成的起始年：第一个四年段（…–2015）之后，使合成线从 2015 观测点连续延伸。
# 2016–2018 为模型拟合段（type = "fitted"），2019–2030 为外推段（type = "projected"）。
ROLL_START <- 2016

# 某域内、属于指定指标集合的指标代码
codes_in <- function(domain, codes) {
  INDICATORS$code[INDICATORS$domain == domain & INDICATORS$code %in% codes]
}

# 行方向安全平均（全 NA 返回 NA 而不是 NaN）
safe_rowmean <- function(m) {
  if (is.null(m) || !ncol(m)) return(rep(NA_real_, nrow(m)))
  n <- rowSums(!is.na(m))
  out <- rowMeans(m, na.rm = TRUE)
  out[n == 0] <- NA_real_
  out
}

# ---------------------------------------------------------------------------
# 10. 工具
# ---------------------------------------------------------------------------
log_msg <- function(file, ...) {
  cat(format(Sys.time(), "%F %T"), "|", paste0(...), "\n",
      file = file.path(OUT_LOG, file), append = TRUE)
}

summ_draws <- function(x, target = TARGET) {
  c(median = unname(quantile(x, 0.5)),
    lo95   = unname(quantile(x, 0.025)),
    hi95   = unname(quantile(x, 0.975)),
    prob_ge = mean(x >= target))
}

num <- function(df, v) if (v %in% names(df)) as.numeric(df[[v]]) else rep(NA_real_, nrow(df))

# ---------------------------------------------------------------------------
# 11. 01 的观测结果 → Excel（每层级一张表，便于逐格核对）
#     区块：率（%）/ 标准误（pp）/ 分子（0-1 计数和）/ 分母（有效样本 n）
#     另附"空白格清单"（全国）与"年份衔接"（末年 vs 前一年，对比此前趋势）
# ---------------------------------------------------------------------------
export_observed_xlsx <- function(observed, path) {
  yrs <- sort(unique(observed$year)); ych <- as.character(yrs)
  dims <- c("National", "Province", "Residence", "Education", "Wealth")
  lev_of <- function(dim) switch(dim,
    National = "National", Province = PROVINCES, Residence = RES_LEVELS,
    Education = EDU_LEVELS, Wealth = WQ_LEVELS, NULL)

  prep <- function(dim) {
    d <- observed[as.character(observed$Dimension) == dim, , drop = FALSE]
    if (!nrow(d)) return(NULL)
    d$code <- as.character(d$code); d$grp <- as.character(d$group)
    d$key  <- if (dim == "National") d$code else paste0(d$code, " | ", d$grp)
    d[order(match(d$code, IND_CODES), match(d$grp, lev_of(dim)), na.last = TRUE), ,
      drop = FALSE]
  }
  mat_of <- function(d, keys, v) {
    m <- matrix(NA_real_, length(keys), length(yrs), dimnames = list(NULL, ych))
    k <- match(d$key, keys); j <- match(as.character(d$year), ych)
    ok <- !is.na(k) & !is.na(j)
    m[cbind(k[ok], j[ok])] <- d[[v]][ok]
    m
  }

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "说明")
  openxlsx::writeData(wb, "说明", data.frame(`说明` = c(
    "01 观测结果：DHS 复杂抽样加权覆盖率（%）",
    "每个层级一张工作表；行 = 指标（分层维度再拆组别），列 = 调查年份",
    "每张表 4 个区块：率（%）、标准误（pp）、分子（0/1 计数和）、分母（有效样本 n）",
    "空白 = 该轮该指标不可构造，或有效样本 < 30（MIN_N_CELL），按设计不出数",
    "PMTCT 为 DHS 报告外部值（Figure 13.4），仅全国层，无分子分母",
    paste0("生成时间：", format(Sys.time(), "%F %T"), " | 指标数：", length(IND_CODES))),
    check.names = FALSE, stringsAsFactors = FALSE), colNames = FALSE)
  openxlsx::setColWidths(wb, "说明", cols = 1, widths = 110)

  for (dim in dims) {
    d <- prep(dim); if (is.null(d)) next
    keys <- unique(d$key)
    blocks <- list(`率（%）` = "est", `标准误（pp）` = "se",
                   `分子` = "num1", `分母（n）` = "n")
    tab <- NULL
    for (bn in names(blocks)) {
      df <- data.frame(区块 = bn,
                       指标 = sub(" \\| .*$", "", keys),
                       组   = if (dim == "National") "" else sub("^.* \\| ", "", keys),
                       stringsAsFactors = FALSE, check.names = FALSE)
      df <- cbind(df, as.data.frame(mat_of(d, keys, blocks[[bn]]), check.names = FALSE))
      tab <- rbind(tab, df)
    }
    openxlsx::addWorksheet(wb, dim)
    openxlsx::writeData(wb, dim, tab)
    openxlsx::addStyle(wb, dim, openxlsx::createStyle(
      textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom"),
      rows = 1, cols = 1:ncol(tab), gridExpand = TRUE)
    openxlsx::freezePane(wb, dim, firstActiveRow = 2, firstActiveCol = 4)
    openxlsx::setColWidths(wb, dim, cols = 1:ncol(tab),
                           widths = c(9, 9, 20, rep(9, length(yrs))))
    for (b in c("率（%）", "标准误（pp）")) {
      r <- which(tab$区块 == b)
      if (length(r)) openxlsx::addStyle(wb, dim, openxlsx::createStyle(numFmt = "0.0"),
                                        rows = 1 + r, cols = 4:ncol(tab),
                                        gridExpand = TRUE, stack = TRUE)
    }
  }

  # 空白格清单（全国层：指标 × 年份）
  d <- prep("National")
  gaps <- NULL
  if (!is.null(d)) {
    keys <- unique(d$key)
    m <- mat_of(d, keys, "est")
    idx <- which(is.na(m), arr.ind = TRUE)
    if (nrow(idx)) gaps <- data.frame(
      指标 = keys[idx[, 1]], 年份 = yrs[idx[, 2]],
      说明 = ifelse(keys[idx[, 1]] == "PMTCT",
                    "外部数据：该年无报告值", "该轮不可构造或有效样本 < 30"),
      stringsAsFactors = FALSE)
  }
  if (!is.null(gaps)) {
    openxlsx::addWorksheet(wb, "空白格清单")
    openxlsx::writeData(wb, "空白格清单", gaps)
    openxlsx::addStyle(wb, "空白格清单", openxlsx::createStyle(textDecoration = "bold"),
                       rows = 1, cols = 1:ncol(gaps), gridExpand = TRUE)
    openxlsx::freezePane(wb, "空白格清单", firstActiveRow = 2)
    openxlsx::setColWidths(wb, "空白格清单", cols = 1:ncol(gaps), widths = c(10, 8, 32))
  }

  # 年份衔接：末年 vs 前一年，并与此前序列的平均年增量比较
  link <- do.call(rbind, lapply(dims, function(dim) {
    d <- prep(dim); if (is.null(d) || ncol(mat_of(d, unique(d$key), "est")) < 3) return(NULL)
    keys <- unique(d$key); m <- mat_of(d, keys, "est")
    last <- m[, ncol(m)]; prev <- m[, ncol(m) - 1]
    g <- apply(m[, seq_len(ncol(m) - 2), drop = FALSE], 1, function(z) {
      ok <- which(!is.na(z))
      if (length(ok) < 2) return(NA_real_)
      unname(stats::coef(stats::lm(z[ok] ~ yrs[ok]))[2]) })
    delta <- last - prev
    tol <- pmax(3, 1.5 * abs(g))
    data.frame(层级 = dim,
               指标 = sub(" \\| .*$", "", keys),
               组   = ifelse(dim == "National", "", sub("^.* \\| ", "", keys)),
               前一年 = prev, 末年 = last, 增量 = delta, 此前年均增量 = g,
               判断 = ifelse(is.na(delta), "末年无值",
                       ifelse(is.na(g), "此前观测点不足",
                       ifelse(abs(delta - g) <= tol, "延续趋势",
                       ifelse(sign(delta) != sign(g) & abs(delta) > 3,
                              "反向跳变（需核对）", "增幅偏离（需核对）")))),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
  if (!is.null(link) && nrow(link)) {
    openxlsx::addWorksheet(wb, "年份衔接")
    openxlsx::writeData(wb, "年份衔接", link)
    openxlsx::addStyle(wb, "年份衔接", openxlsx::createStyle(textDecoration = "bold"),
                       rows = 1, cols = 1:ncol(link), gridExpand = TRUE)
    openxlsx::addStyle(wb, "年份衔接", openxlsx::createStyle(numFmt = "0.0"),
                       rows = 2:(nrow(link) + 1), cols = 4:7,
                       gridExpand = TRUE, stack = TRUE)
    openxlsx::freezePane(wb, "年份衔接", firstActiveRow = 2, firstActiveCol = 2)
    openxlsx::setColWidths(wb, "年份衔接", cols = 1:ncol(link),
                           widths = c(10, 10, 22, 9, 9, 9, 14, 18))
  }

  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

# ---------------------------------------------------------------------------
# 12. 指标计算口径表 → Excel
#     一行一个指标：数据文件、变量、分子、分母、窗口、缺失处理、可得轮次、代码位置
#     src_file / ln：01 脚本文件名与该脚本中各 build_* 函数的起始行（便于逐行核对）
# ---------------------------------------------------------------------------
write_indicator_definitions <- function(path, src_file, ln,
                                        win_note = paste("窗口内最近一次活产：",
                                                         "B19 ≤ 60 且 BIDX == 1；",
                                                         "1997 BR 无 B19 时用 V008−B3；",
                                                         "2018 无 BR 改用 IR 的 V008−B3"),
                                        extra_notes = NULL) {
  av <- NULL
  af <- file.path(OUT_TAB, "availability_matrix.csv")
  if (file.exists(af)) av <- readr::read_csv(af, show_col_types = FALSE)
  avail_txt <- function(cc) {
    if (is.null(av)) return("—")
    yy <- av$year[as.character(av$code) == cc & av$available]
    if (!length(yy)) "无" else paste(sort(yy), collapse = "/")
  }
  loc <- function(fn) {
    if (fn == "PMTCT_EXTERNAL")
      return("00_config.R 第 199 行 PMTCT_EXTERNAL（DHS 报告外部值）")
    sprintf("%s 第 %d 行 %s()", src_file, ln[[fn]], fn)
  }

  spec <- list(
    FP1549 = list(src = "IR", var = "V313（现代方法）、V626（需求）、V012（年龄）",
      num = "V313 == 3（正在使用现代方法）",
      den = "V012 在 15–49、V626 ∈ {1,2,3,4}（未满足需求或正在使用）、V313 非缺失",
      win = "年龄 15–49", miss = "V626 缺失或不在 1–4 → 不进分母；V313 缺失 → 不进分母",
      fn = "build_fp",
      note = "分母是「有避孕需求者」（未满足＋正在使用），未满足需求者留在分母内计 0；不要求已婚"),
    FP1519 = list(src = "IR", var = "V313、V626、V012",
      num = "V313 == 3", den = "同上，再加 V012 在 15–19",
      win = "年龄 15–19", miss = "同 FP1549", fn = "build_fp",
      note = "只出图不进合成；部分省 × 年 n<30"),
    ANC16 = list(src = "BR（2018 用 IR）", var = "M13（首次产检月龄，月）",
      num = "M13 ∈ 0:3（首次产检在 <16 周）",
      den = "窗口内最近一次活产的全体（分母不随产检覆盖变化）",
      win = win_note, miss = "M13 缺失视为未覆盖（计 0），仍留在分母；整列缺失（2015）→ 该年不出数",
      fn = "build_anc",
      note = "未做产检者跳答 M13，若剔除会使分母随产检覆盖波动、制造虚假趋势"),
    ANC4 = list(src = "BR（2018 用 IR）", var = "M14（产检次数）",
      num = "M14 ∈ 4:20（20 = 20 次及以上）", den = "同 ANC16",
      win = win_note, miss = "M14 缺失或 98（不知道）→ 计 0，仍留在分母",
      fn = "build_anc", note = "98 曾误算为 ≥4 次，2026-12 已修正"),
    ANC8 = list(src = "BR（2018 用 IR）", var = "M14", num = "M14 ∈ 8:20",
      den = "同 ANC16", win = win_note,
      miss = "M14 缺失或 98 → 计 0，仍留在分母", fn = "build_anc",
      note = "只出图不进合成；2011 年仅 2.8%，取值为数据本身而非编码上限"),
    IPTP = list(src = "BR（2018 用 IR）", var = "ML1（孕期 SP 剂次）",
      num = "ML1 ∈ 1:20（≥1 剂）", den = "窗口内最近一次活产的全体",
      win = win_note, miss = "ML1 缺失视为 0 剂（跳答变量），仍留在分母；整列缺失 → 该年不出数",
      fn = "build_iptp_tt",
      note = "1997/2003 未施测、2018 无 BR → 主分析仅 2011/2015 两点，拟合靠先验"),
    ITN = list(src = "IR", var = "ML101（昨晚所用蚊帐类型，孕期使用代理）",
      num = "ML101 ∈ {1,2}（仅药浸帐，或药浸与普通帐混用）",
      den = "V012 在 15–49 且 ML101 非缺失的女性",
      win = "年龄 15–49（不限于孕期，DHS 无孕期蚊帐变量）",
      miss = "ML101 缺失 → 剔出分母（与 ANC 的缺失计 0 规则不同）",
      fn = "build_itn",
      note = "1997/2003 无 ML101；2018 的 IMASIDA 只含已婚女性，与其余轮不可比"),
    PMTCT = list(src = "DHS 报告（非微数据）", var = "—（Figure 13.4）",
      num = "无（外部报告值）", den = "无（外部报告值）",
      win = "孕期 HIV 检测并获知结果，仅全国层",
      miss = "该年无报告值 → 空白", fn = "PMTCT_EXTERNAL",
      note = "取自 DHS 各轮报告 Figure 13.4：2003=3、2011=58、2015=67；无标准误，拟合视为等权点"),
    TT = list(src = "BR（2018 用 IR）", var = "M1（破伤风针次）",
      num = "M1 ∈ 2:7（7 = 7 剂及以上）", den = "窗口内最近一次活产的全体",
      win = win_note, miss = "M1 缺失或 8（不知道）→ 计 0，仍留在分母；整列缺失（2015/2018）→ 不出数",
      fn = "build_iptp_tt", note = "8 曾误算为 ≥2 剂，2026-12 已修正"),
    BCG = list(src = "KR", var = "H2（是否接种 BCG）",
      num = "H2 ∈ {1,2,3}（卡上日期 / 母亲回忆 / 卡上标记）",
      den = "年龄 12–23 月的儿童（HW1；整列缺失则用 B19）",
      win = "月龄 12–23", miss = "H2 缺失或 8（不知道）→ 计 0，仍留在分母",
      fn = "build_vacc", note = "旧代码只认 1，会低估 4–25 pp；2018 无 KR"),
    POLIO3 = list(src = "KR", var = "H8（Polio3）", num = "H8 ∈ {1,2,3}",
      den = "月龄 12–23", win = "月龄 12–23", miss = "缺失或 8 → 计 0",
      fn = "build_vacc", note = "同 BCG"),
    DPT3 = list(src = "KR", var = "H7（DPT3）", num = "H7 ∈ {1,2,3}",
      den = "月龄 12–23", win = "月龄 12–23", miss = "缺失或 8 → 计 0",
      fn = "build_vacc", note = "同 BCG"),
    MEAS = list(src = "KR", var = "H9（Measles 1）", num = "H9 ∈ {1,2,3}",
      den = "月龄 12–23", win = "月龄 12–23", miss = "缺失或 8 → 计 0",
      fn = "build_vacc", note = "同 BCG"),
    WATER = list(src = "HR", var = "HV201（饮用水源）",
      num = "HV201 属于该轮改善型码表（按轮次分别定义，见「常量与码表」）",
      den = "HV201 非缺失的住户（全部住户，非仅女性）",
      win = "住户层，无年龄限制", miss = "HV201 缺失 → 不进分母",
      fn = "build_wash",
      note = "码表逐轮核对：1997 含 31、2003 含 21/22、2011–2018 含 33 与 15/16；Education 层取不到 HV106 故缺"),
    SANIT = list(src = "HR", var = "HV205（厕所类型）、HV225（是否共用）",
      num = "HV205 属改善型码表，且 HV225 ≠ 1（非共用）",
      den = "HV205 非缺失的住户",
      win = "住户层", miss = "HV205 缺失 → 不进分母；HV225 缺失按「非共用」（无设施户跳答）",
      fn = "build_wash",
      note = "1997 无 HV225；2003 只有 Latrine 一码，与 2011 起的 22/23 不可比"),
    DELIV = list(src = "BR（2018 用 IR）", var = "M15（分娩地点）",
      num = "M15 ∈ 21:36（公立/私立机构）", den = "窗口内最近一次活产的全体",
      win = win_note, miss = "M15 缺失 → 计 0；2015 有 1190 人整块缺 M15（31%）仍在分母",
      fn = "build_delivery", note = "只出图不进 CTI（与 SBA 重复计数）"),
    SBA = list(src = "BR（2018 用 IR）", var = "M3A/M3B/M3C（接生人员）",
      num = "M3A、M3B、M3C 任一 == 1（熟练接生人员）",
      den = "窗口内最近一次活产、且 M3A–C 至少一列有信息的样本",
      win = win_note,
      miss = "三列全缺 → 既不进分子也不进分母（与 ANC 的缺失计 0 规则不同）",
      fn = "build_delivery", note = "CTI 的 T1 只含 SBA"),
    ORS = list(src = "KR", var = "H11（近两周腹泻）、H13（是否给 ORS）",
      num = "H13 == 2（给了 ORS）",
      den = "月龄 ≤ 59 且 H11 == 2（近两周有腹泻）的儿童",
      win = "月龄 0–59", miss = "H11/H13 缺失 → 不进分母（条件型分母）",
      fn = "build_childcare", note = "分母是「腹泻患儿」，不是全部儿童"),
    CARE = list(src = "KR", var = "H22、H31（发热/咳嗽）、H32Z（是否就医）",
      num = "H32Z == 1（寻求治疗）",
      den = "月龄 ≤ 59 且（H22 == 1 或 H31 == 2）的儿童",
      win = "月龄 0–59", miss = "触发变量缺失 → 不进分母",
      fn = "build_childcare", note = "分母是「发热或咳嗽患儿」")
  )

  d <- do.call(rbind, lapply(INDICATORS$code, function(cc) {
    s <- spec[[cc]]
    data.frame(
      指标 = cc,
      标签 = INDICATORS$label[INDICATORS$code == cc],
      域 = INDICATORS$domain[INDICATORS$code == cc],
      角色 = ifelse(INDICATORS$role[INDICATORS$code == cc] == "primary", "主指标", "仅单独出图"),
      进合成 = dplyr::case_when(cc %in% CPI_CODES ~ "CPI",
                              cc %in% CTI_CODES ~ "CTI",
                              TRUE ~ "否"),
      数据文件 = s$src, 变量 = s$var,
      分子 = s$num, 分母 = s$den,
      窗口与年龄 = s$win, 缺失处理 = s$miss,
      可得轮次 = avail_txt(cc), 代码位置 = loc(s$fn), 备注 = s$note,
      stringsAsFactors = FALSE, check.names = FALSE)
  }))

  grp <- data.frame(
    项目 = c("Province 省", "Residence 城乡", "Education 教育", "Wealth 财富",
             "权重", "PSU", "分层（strata）", "方差估计",
             "单格最小样本", "合成年份（CPI/CTI/LCCI）", "合成规则", "分层抑制"),
    取值 = c("V024 / HV024，映射到 11 省",
             "V025 / HV025（1=Urban, 2=Rural）",
             "V106 / HV106（0=Illiterate, 1=Primary, 2=Secondary, 3=Higher）",
             "V190 / HV270（1=Poorest … 5=Richest）；1997 无财富指数，改由 HR 的 HV270 合并",
             "V005 / HV005 ÷ 1e6", "V021 / HV021", "V022 / HV022",
             "survey::svydesign(nest = TRUE) + svymean / svyby",
             sprintf("n < %d 的整层不出数", MIN_N_CELL),
             paste(COMPOSITE_YEARS, collapse = "/"),
             "CPI = 域内指标等权后再按域等权；CTI 同理；LCCI = 0.5·CPI + 0.5·CTI",
             "组内 n < 30 不做抑制（与 Revision1 一致）"),
    stringsAsFactors = FALSE, check.names = FALSE)

  const <- data.frame(
    常量 = c("BIRTH_WINDOW_MONTHS", "AGE_WINDOW（疫苗）", "AGE_WINDOW（ORS/CARE）",
             "VACC_DONE_CODES", "ITN_PROXY_VAR / CODES",
             "ORS_TRIG_H11 / ORS_VAL_H13", "CARE_TRIG_H22 / H31 / VAL_H32Z",
             "WATER_IMPROVED_BY_YEAR", "SANIT_IMPROVED_BY_YEAR", "SHARED_AVAILABLE",
             "CPI_CODES", "CTI_CODES"),
    取值 = c(as.character(BIRTH_WINDOW_MONTHS),
              paste(names(AGE_WINDOW)[1:4], sapply(AGE_WINDOW[1:4], function(z)
                paste(z, collapse = "–")), sep = " ", collapse = "; "),
              "ORS/CARE 0–59",
              paste(VACC_DONE_CODES, collapse = "/"),
              paste0(ITN_PROXY_VAR, " ∈ {", paste(ITN_PROXY_CODES, collapse = ","), "}"),
              sprintf("H11==%d / H13==%d", ORS_TRIG_H11, ORS_VAL_H13),
              sprintf("H22==%d 或 H31==%d / H32Z==%d", CARE_TRIG_H22, CARE_TRIG_H31,
                      CARE_VAL_H32Z),
              paste(names(WATER_IMPROVED_BY_YEAR), sapply(WATER_IMPROVED_BY_YEAR,
                    function(z) paste(z, collapse = ",")), sep = "=", collapse = " | "),
              paste(names(SANIT_IMPROVED_BY_YEAR), sapply(SANIT_IMPROVED_BY_YEAR,
                    function(z) paste(z, collapse = ",")), sep = "=", collapse = " | "),
              paste(names(SHARED_AVAILABLE), unlist(SHARED_AVAILABLE),
                    sep = "=", collapse = " | "),
              paste(CPI_CODES, collapse = ","),
              paste(CTI_CODES, collapse = ",")),
    stringsAsFactors = FALSE, check.names = FALSE)

  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DCE6F1",
                              border = "bottom", halign = "center")
  add <- function(nm, df, widths = NULL, wrap_cols = NULL) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, df, headerStyle = hs)
    openxlsx::freezePane(wb, nm, firstActiveRow = 2,
                         firstActiveCol = if (ncol(df) > 8) 2 else 1)
    if (!is.null(widths)) openxlsx::setColWidths(wb, nm, cols = seq_along(widths), widths = widths)
    if (!is.null(wrap_cols)) openxlsx::addStyle(wb, nm,
      openxlsx::createStyle(wrapText = TRUE, valign = "top"),
      rows = 2:(nrow(df) + 1), cols = wrap_cols, gridExpand = TRUE, stack = TRUE)
  }

  add("指标口径", d,
      widths = c(9, 40, 5, 10, 7, 16, 26, 40, 40, 30, 34, 16, 26, 40),
      wrap_cols = c(2, 7, 8, 9, 10, 11, 13, 14))
  add("分组与加权", grp, widths = c(20, 100), wrap_cols = 2)
  add("常量与码表", const, widths = c(26, 120), wrap_cols = 2)

  if (!is.null(av)) {
    av$code <- as.character(av$code)
    avw <- av %>%
      dplyr::group_by(code) %>%
      dplyr::summarise(观测点数 = sum(available),
                       可得轮次 = paste(year[available], collapse = "/"),
                       .groups = "drop") %>%
      dplyr::rename(指标 = code)
    piv <- av %>%
      dplyr::mutate(v = ifelse(available, "√", ""),
                    year = as.character(year)) %>%
      dplyr::select(code, year, v) %>%
      tidyr::pivot_wider(names_from = year, values_from = v) %>%
      dplyr::rename(指标 = code) %>%
      dplyr::left_join(avw, by = "指标")
    add("轮次可得", piv, widths = c(10, rep(7, ncol(piv) - 3), 10, 30))
  }

  t1 <- file.path(OUT_TAB, "Table1_indicator_2030.csv")
  if (file.exists(t1)) {
    tab1 <- readr::read_csv(t1, show_col_types = FALSE)
    add("2030汇总", tab1, widths = c(9, 46, 6, 12, 9, 9, 11, 14, 40),
        wrap_cols = c(2, 9))
  }

  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}


message("00_config.R loaded | OUT = ", OUT, " | years = ",
        paste(DATA_YEARS, collapse = "/"), " | proj = ", PROJ_START, "-", PROJ_END,
        " | levels = ", paste(LEVELS_TO_RUN, collapse = ","))
