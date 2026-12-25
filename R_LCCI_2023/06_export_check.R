# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 06_export_check.R  —— 2022–23 口径：导出逐指标 × 年份 × 维度的核对用 Excel
#
# 输入：cache/indicator_observed_long.csv        本次（含 2023 轮）结果
#       cache/_before_fix_observed_long.csv     可选：若有，则并排显示修正前率与分母变化
# 输出：tables/LCCI_indicator_check.xlsx
#
# 表页：
#   1 口径说明   每处修正的说明与影响范围（含 2022–23 轮的专用口径）
#   2 长表       一行一格：指标/年份/维度/组 + 率 + 分子 + 分母 + 有效样本 + 是否变化
#   3 分母变化   仅列出分母与率发生变化的格子
#   4 全国       行=指标，列=年份，值=率（分子/分母）
#   5 可得性     指标 × 年份 是否可得
# =============================================================================

source("R_LCCI_2023/00_config_2023.R")
suppressPackageStartupMessages(library(openxlsx))

new_f <- file.path(CACHE, "indicator_observed_long.csv")
old_f <- file.path(CACHE, "_before_fix_observed_long.csv")
if (!file.exists(new_f)) stop("缺少本次结果：", new_f)

new <- readr::read_csv(new_f, show_col_types = FALSE)
old <- if (file.exists(old_f)) readr::read_csv(old_f, show_col_types = FALSE) else NULL

key <- c("code", "Dimension", "group", "year")
cmp <- new
if (!is.null(old)) {
  o <- old %>% dplyr::select(dplyr::all_of(key), est_old = est, n_old = n)
  cmp <- dplyr::left_join(cmp, o, by = key) %>%
    dplyr::mutate(
      d_est = round(est - est_old, 2),
      d_den = n - n_old,
      status = dplyr::case_when(
        is.na(est_old)                     ~ "新增",
        abs(d_den) > 0                      ~ "分母变化",
        abs(d_est) > 0.05                   ~ "仅率变化",
        TRUE                               ~ "未变")
    )
} else {
  cmp <- cmp %>% dplyr::mutate(est_old = NA_real_, n_old = NA_integer_,
                               d_est = NA_real_, d_den = NA_integer_,
                               status = "无旧结果")
}

# 1) 长表
long <- cmp %>%
  dplyr::transmute(指标 = as.character(code), 维度 = as.character(Dimension),
                   组 = as.character(group), 年份 = year,
                   率_百分比 = round(est, 2), 分子 = num1, 分母 = n,
                   标准误 = round(se, 2),
                   修正前率 = round(est_old, 2), 率变化 = d_est,
                   分母变化 = d_den, 状态 = status) %>%
  dplyr::arrange(指标, 维度, 组, 年份)

# 2) 分母变化
chg <- long %>% dplyr::filter(状态 %in% c("分母变化", "新增", "仅率变化"))

# 3) 全国透视（率 + 分子/分母）
nat <- cmp %>% dplyr::filter(Dimension == "National")
piv <- function(col) {
  nat %>% dplyr::transmute(指标 = as.character(code), 年份 = as.character(year),
                           v = .data[[col]]) %>%
    tidyr::pivot_wider(names_from = 年份, values_from = v)
}
p_rate <- piv("est"); p_num <- piv("num1"); p_den <- piv("n")
names(p_rate)[-1] <- paste0(names(p_rate)[-1], "_率")
names(p_num)[-1]  <- paste0(names(p_num)[-1], "_分子")
names(p_den)[-1]  <- paste0(names(p_den)[-1], "_分母")
nat_wide <- p_rate %>%
  dplyr::left_join(p_num, by = "指标") %>% dplyr::left_join(p_den, by = "指标")
num_cols <- names(nat_wide)[-1]
nat_wide[num_cols] <- lapply(nat_wide[num_cols], function(x) round(x, 2))

# 4) 可得性
av <- cmp %>% dplyr::filter(Dimension == "National") %>%
  dplyr::group_by(code, year) %>% dplyr::summarise(ok = any(!is.na(est)), .groups = "drop") %>%
  dplyr::mutate(v = ifelse(ok, "√", "")) %>%
  dplyr::transmute(指标 = as.character(code), 年份 = as.character(year), v) %>%
  tidyr::pivot_wider(names_from = 年份, values_from = v)

# 5) 口径说明
notes <- tibble::tribble(
  ~项目, ~说明,
  "导出范围", paste0("观测轮次 ", paste(DATA_YEARS, collapse = "/"),
                  "；合成观测年 ", paste(COMPOSITE_YEARS, collapse = "/"),
                  "；投影 ", PROJ_START, "–", PROJ_END),
  "来源数据", "MZBR82FL / MZKR82FL / MZHR82FL（Stata）+ MZIR82FL（SPSS），轮次码 82",
  "疫苗分子", "H2/H7/H8/H9 取值 1（卡上有日期）、2（母亲回忆）、3（卡上标记）均算已接种；8（不知道）与缺失不计入分子，分母保持年龄窗口内全部儿童",
  "2022–23 轮｜产科窗口", "产科与免疫模块只覆盖最近 36 个月 → ANC/IPTP/TT/DELIV/SBA 分母取 B19 ≤ 35 的活产；36–60 月龄的 M 变量全缺，若按 60 个月取分母会把这批人错记为未覆盖",
  "2022–23 轮｜儿童年龄", "KR 的 HW1 只覆盖做过人体测量的 4028 名儿童 → 儿童年龄改用 B19（0–59 月龄全员可得）",
  "2022–23 轮｜WATER", "HV201 ∈ {11,12,13,14,21,31,41,51,61,71}（与 2011/2015 同口径；32/42/43/96 为未改善）",
  "2022–23 轮｜SANIT", "HV205 ∈ {11,12,13,14,15,21,22,51,52,53,54} 且 HV225≠1；51–54 为人工冲洗式，按 JMP 计入改善（若视为未改善，全国值约由 30% 降至 23%）",
  "2022–23 轮｜PMTCT", "DHS 2022–23 报告 Figure 13.4 全国值 62%，仅全国层，用于与旧轮外部序列衔接",
  "本轮改动 1｜供水码表", "1997 增补 31（Spring，多为保护泉）、2003 增补 21/22（自家/邻家井）；2011–2018 增补 33（带泵钻孔）与 15/16（卫生）",
  "本轮改动 2｜ANC 分母", "ANC16/ANC4/ANC8 分母固定为窗口内全部活产，M13/M14 缺失视为未覆盖（0）",
  "本轮改动 3｜TT 分母", "TT 同 ANC：M1 缺失视为未接种（0），分母为窗口内全部活产",
  "本轮改动 4｜2015 分娩分母", "2015 BR 中 1190 名产妇（31%）整块缺 M15 与 M3A–C，保留现有分母（仅 2648），算得 70.5%，与 2015 国家卫生调查的 69.9% 吻合",
  "ANC8 2011 说明", "2011 年 M14≥8 仅 216 例（2.8%），M14 取值上限达 20、无截尾，判定为数据本身，非编码上限；正文需加注",
  "早开奶 EIBF（已移除）", "已从指标表与 D6 域移除，D6 现为 WATER + SANIT（各轮液体模块口径不一致，2015/2018 更缺 M34）",
  "T1 域改为只用 SBA", "机构分娩（DELIV）与熟练接生（SBA）在分母一致时仅差 0.2–1.1 pp，同时进域平均等于把机构分娩计两次；现 T1 仅用 SBA，DELIV 保留观测与单独图",
  "卫生 SANIT 口径断裂", "2003 仅有 Latrine 一码（50.2%），不区分有无水泥板；2011 起拆为 22/23，故 2003 与 2011 不可比，需在正文注明",
  "共用厕所", "1997 轮 HR 无 HV225，无法剔除共用设施，该轮卫生设施率偏高；2003 起按 HV225=0 剔除",
  "ITN", "ML101 值标签：1=仅药浸帐、2=药浸与普通帐混用、3=仅普通帐 → 使用者取 1 与 2",
  "加权", "各轮一致：V005/HV005 ÷ 1e6 为权重，PSU=V021/HV021，层=V022/HV022，nest=TRUE",
  "最小格样本", paste0("n < ", MIN_N_CELL, " 不出数")
)

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1",
                  border = "bottom", halign = "center")
addWorksheet(wb, "口径说明"); writeData(wb, "口径说明", notes, headerStyle = hs)
setColWidths(wb, "口径说明", c(1, 2), c(18, 110))
addStyle(wb, "口径说明", createStyle(wrapText = TRUE, valign = "top"),
         rows = 2:(nrow(notes) + 1), cols = 2)

addWorksheet(wb, "长表"); writeData(wb, "长表", long, headerStyle = hs)
freezePane(wb, "长表", firstRow = TRUE); setColWidths(wb, "长表", 1:12, c(10, 12, 16, 8, 12, 8, 8, 10, 12, 10, 10, 12))
addFilter(wb, "长表", row = 1, cols = 1:ncol(long))

addWorksheet(wb, "分母变化"); writeData(wb, "分母变化", chg, headerStyle = hs)
freezePane(wb, "分母变化", firstRow = TRUE)
setColWidths(wb, "分母变化", 1:12, c(10, 12, 16, 8, 12, 8, 8, 10, 12, 10, 10, 12))

addWorksheet(wb, "全国"); writeData(wb, "全国", nat_wide, headerStyle = hs)
freezePane(wb, "全国", firstCol = TRUE); setColWidths(wb, "全国", 1:ncol(nat_wide), 11)

addWorksheet(wb, "可得性"); writeData(wb, "可得性", av, headerStyle = hs)
freezePane(wb, "可得性", firstCol = TRUE); setColWidths(wb, "可得性", 1:ncol(av), 9)

# ---------------------------------------------------------------------------
# 6) 指标计算口径表（19 项）：变量 / 分子 / 分母 / 窗口 / 可得轮次 / 代码位置
#    2023 口径的两个差异：产科窗口 35 月、疫苗年龄用 B19
# ---------------------------------------------------------------------------
def_path <- file.path(OUT_TAB, "indicator_definitions.xlsx")
write_indicator_definitions(
  def_path,
  src_file = "01_build_2023.R",
  ln = c(build_fp = 96, build_anc = 106, build_iptp_tt = 127, build_itn = 140,
         build_vacc = 149, build_wash = 166, build_delivery = 188,
         build_childcare = 200),
  win_note = paste("窗口内最近一次活产：2023 轮 B19 ≤ 35（产科模块只覆盖 36 个月）；",
                   "1997–2018 轮 B19 ≤ 60 且 BIDX == 1；",
                   "1997 BR 无 B19 时用 V008−B3；2018 无 BR 改用 IR 的 V008−B3"))
message("指标口径表 -> ", def_path)

out <- file.path(OUT_TAB, "LCCI_indicator_check.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)
message("06_export_check.R done -> ", out)
