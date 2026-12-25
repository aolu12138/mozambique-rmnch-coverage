# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# R_RII/02_rii_export.R —— RII/SII 投稿用产出（表 + 图 + 方法说明）
#
# 上下文由环境变量 RII_CONTEXT 决定，与 01_rii_sii.R 一致：
#   main      读 tables/             写 figures/
#   with2023  读 tables_with2023/    写 figures_with2023/
#
# 主表只放粗算结果；调整模型（Rate Ratio adjusted）单列附表页；图一律用粗算。
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(openxlsx)
})
source("R_LCCI/00_config.R")

RII_CONTEXT <- Sys.getenv("RII_CONTEXT", unset = "main")
RII_OUT <- file.path(OUTPUT_ROOT, "RII_output")
if (identical(RII_CONTEXT, "with2023")) {
  OUT_TAB2 <- file.path(RII_OUT, "tables_with2023")
  OUT_FIG2 <- file.path(RII_OUT, "figures_with2023")
} else {
  OUT_TAB2 <- file.path(RII_OUT, "tables")
  OUT_FIG2 <- file.path(RII_OUT, "figures")
}
dir.create(OUT_FIG2, recursive = TRUE, showWarnings = FALSE)

RES <- fread(file.path(OUT_TAB2, "rii_sii_results.csv"))
RES[flag == "", flag := NA_character_]; RES[note == "", note := NA_character_]
QT  <- fread(file.path(OUT_TAB2, "rii_coverage_by_wealth.csv"))
VAL <- if (file.exists(file.path(OUT_TAB2, "rii_coverage_validation.csv")))
  fread(file.path(OUT_TAB2, "rii_coverage_validation.csv")) else NULL

LBL <- c(FP1549 = "FP satisfied (15-49)", FP1519 = "FP satisfied (15-19)",
         ANC16 = "ANC before 16 wk", ANC4 = "ANC 4+ visits", ANC8 = "ANC 8+ visits",
         IPTP = "IPTp 1+ dose", ITN = "ITN use", PMTCT = "HIV test in ANC",
         TT = "Tetanus 2+ doses", BCG = "BCG", POLIO3 = "Polio 3", DPT3 = "DPT3",
         MEAS = "Measles", WATER = "Basic water", SANIT = "Basic sanitation",
         DELIV = "Institutional delivery", SBA = "Skilled birth attendance",
         ORS = "ORS for diarrhoea", CARE = "Care seeking")
RES[, ind_lab := factor(LBL[indicator], levels = LBL[IND_CODES])]
QT[,  ind_lab := factor(LBL[indicator], levels = LBL[IND_CODES])]

has2023 <- any(!is.na(RES$RII) & RES$year >= 2023)
cap1 <- paste0(
  if (has2023) "Triangles denote the 2022-23 survey round. " else "",
  "RII is not estimable for 1997 (no wealth index in the DHS-III recode) or for PMTCT (external report value). ",
  "2018 covers ITN, basic water and basic sanitation only. ",
  "Dashed line = equality (RII = 1); logarithmic y-axis.")
cap2 <- paste0(
  "Wealth quintiles from V190 (HV270 in household recodes). ",
  "2018 covers ITN, basic water and basic sanitation only; 1997 has no wealth index, so no quintile series is shown for that round. ",
  if (has2023) "The 2022-23 round is appended." else "")

# ---------------------------------------------------------------------------
# 图 1：RII（率比，粗算）随年份，带 95% CI
# ---------------------------------------------------------------------------
d1 <- RES[!is.na(RII)]
p1 <- ggplot(d1, aes(x = factor(year), y = RII)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_errorbar(aes(ymin = RII_lo, ymax = RII_hi), width = 0.16,
                colour = "#2c7fb8", linewidth = 0.5) +
  geom_point(size = 1.7, colour = "#08519c") +
  { if (has2023) geom_point(data = d1[year >= 2023], shape = 17, size = 2.1,
                            colour = "#b2182b") } +
  facet_wrap(~ ind_lab, ncol = 5, scales = "free_y") +
  scale_y_log10() +
  labs(x = "Survey year", y = "Relative index of inequality (rate ratio, 95% CI)",
       caption = strwrap(cap1, 150) |> paste(collapse = "\n")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey60"),
        strip.text = element_text(size = 8),
        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
ggsave(file.path(OUT_FIG2, "fig1_RII_by_year.png"), p1, width = 12, height = 8.6, dpi = 300)

# ---------------------------------------------------------------------------
# 图 2：财富五分位覆盖率随年份
# ---------------------------------------------------------------------------
q <- melt(QT[, .(indicator, year, ind_lab, Q1, Q2, Q3, Q4, Q5)],
          id.vars = c("indicator", "year", "ind_lab"),
          variable.name = "Quintile", value.name = "Coverage")
lv <- c("Q1 (poorest)", "Q2", "Q3", "Q4", "Q5 (richest)")
q[, Quintile := factor(lv[as.integer(sub("Q", "", Quintile))], levels = lv)]
p2 <- ggplot(q, aes(x = year, y = Coverage, colour = Quintile, group = Quintile)) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.2) +
  facet_wrap(~ ind_lab, ncol = 5) +
  scale_colour_manual(values = c("#a50026", "#f46d43", "#fee08b", "#74add1", "#313695")) +
  scale_x_continuous(breaks = sort(unique(q$year))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Survey year", y = "Weighted coverage (%)", colour = "Wealth quintile",
       caption = strwrap(cap2, 150) |> paste(collapse = "\n")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey60"),
        strip.text = element_text(size = 8),
        legend.position = "bottom",
        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
ggsave(file.path(OUT_FIG2, "fig2_wealth_quintile_coverage.png"), p2,
       width = 12, height = 9, dpi = 300)

# ---------------------------------------------------------------------------
# Excel：主表（粗算）/ 附表（调整）/ 五分位 / 脚注 / 方法 / 对账
# ---------------------------------------------------------------------------
crude <- RES[, .(Indicator = indicator, Indicator_label = as.character(ind_lab),
                 Year = year, Coverage_pct = coverage_pct,
                 SII_pp = SII_pp, SII_L95 = SII_lo, SII_U95 = SII_hi,
                 RII = RII, RII_L95 = RII_lo, RII_U95 = RII_hi,
                 RII_logbinomial = RII_logbin, RII_logbin_L95 = RII_logbin_lo,
                 RII_logbin_U95 = RII_logbin_hi,
                 Observed_Q5_minus_Q1_pp = gap_Q5Q1_pp,
                 n = n, n_ranked = n_rank, Design_df = design_df,
                 Ridit_scale = rank_scale, Flag = flag, Note = note)]

adjt <- RES[, .(Indicator = indicator, Indicator_label = as.character(ind_lab),
                Year = year, Coverage_pct = coverage_pct,
                Rate_Ratio_adjusted = RII_adj, RR_adj_L95 = RII_adj_lo,
                RR_adj_U95 = RII_adj_hi,
                RII_crude = RII, RII_crude_L95 = RII_lo, RII_crude_U95 = RII_hi,
                RII_oddsratio_sensitivity = RII_OR, OR_L95 = RII_OR_lo, OR_U95 = RII_OR_hi,
                n = n, n_ranked = n_rank, Flag = flag, Note = note)]

qtab <- QT[, .(Indicator = indicator, Indicator_label = as.character(ind_lab), Year = year,
               Q1_poorest = Q1, Q2 = Q2, Q3 = Q3, Q4 = Q4, Q5_richest = Q5,
               n_Q1 = N1, n_Q2 = N2, n_Q3 = N3, n_Q4 = N4, n_Q5 = N5)]

# 脚注
fn_cells <- merge(RES[!is.na(flag), .(Indicator = indicator, Year = year, Flag = flag)],
                  QT[, .(indicator, year, Q1, Q5)],
                  by.x = c("Indicator", "Year"), by.y = c("indicator", "year"))
fn_cells[, Explanation := sprintf(
  "Poorest-quintile coverage %.1f%%, richest-quintile coverage %.1f%% (%s). The log-link slope is driven by near-separation, so the rate ratio is imprecise and the odds-ratio variant is not interpretable. For this cell report SII, or use an indicator with better-behaved coverage.",
  Q1, Q5, Flag)]
foot <- data.frame(
  Ref = c(paste0("a", seq_len(nrow(fn_cells))), "b", "c", "d", "e"),
  Indicator = c(fn_cells$Indicator, "All", "All", "All", "All"),
  Year = c(as.character(fn_cells$Year), "", "", "", ""),
  Text = c(fn_cells$Explanation,
    "Only the crude RII is shown in the main table and figures; the model adjusted for residence and education is reported in the appendix sheet",
    "2018 covers ITN, basic water and basic sanitation only; the remaining indicators were not collected in that round",
    "1997 has no wealth index in the DHS-III recode, so only national coverage is reported and no RII is computed",
    "PMTCT is a DHS report value (Figure 13.4, national only) with no microdata; coverage is tabulated but no RII is computed"),
  stringsAsFactors = FALSE, check.names = FALSE)

ver <- c(R = sub("^R ", "", R.version.string),
         survey = as.character(packageVersion("survey")),
         data.table = as.character(packageVersion("data.table")),
         ggplot2 = as.character(packageVersion("ggplot2")))
rii_years <- sort(unique(RES$year[!is.na(RES$RII)]))

methods <- data.frame(
  Item = c("Estimand", "Socioeconomic rank", "Ridit construction", "SII",
           "RII (primary)", "RII (log-binomial)", "RII (odds-ratio approximation)",
           "Adjusted RII (appendix)", "Variance estimation", "Confidence intervals",
           "Analytic sample", "Cell rules", "Rounds with RII", "1997 round",
           "PMTCT", "Indicator definitions", "Software"),
  Detail = c(
    "Relative index of inequality (RII) and slope index of inequality (SII) of each RMNCH indicator across the wealth distribution, for Mozambique DHS.",
    "Household wealth quintile (V190 in IR/BR/KR; HV270 in HR; 1 = poorest, 5 = richest). Wealth is the only ranking dimension; province, residence and education are not used for ranking.",
    "Weighted cumulative mid-point rank (ridit): r_k = sum_{j<k} w_j + 0.5 * w_k, where w_k is the survey-weighted share of quintile k in the analytic sample. Because weighted quintile shares are not exactly 20%, the ridit values are not fixed at 0.1/0.3/0.5/0.7/0.9 but are computed for each cell (see Ridit_scale).",
    "Linear probability model of the binary indicator on the ridit (svyglm, gaussian). SII = 100 * beta, i.e. the absolute difference in percentage points across the full ridit range (0 to 1), not the raw Q5-Q1 difference; the latter is reported separately as Observed_Q5_minus_Q1_pp.",
    "Modified Poisson model with log link (svyglm, quasipoisson). RII = exp(beta) is the ratio of predicted coverage at the top versus the bottom of the socioeconomic scale. This crude estimate is used in the main table and in all figures.",
    "Log-binomial model (svyglm, binomial with log link) gives the exact maximum-likelihood rate ratio; reported where the model converged. For high-coverage indicators (vaccines, water, institutional delivery) it did not converge and is left blank; the Poisson estimate is used instead.",
    "Logistic model (svyglm, quasibinomial) yields an odds ratio, reported in the appendix sheet for transparency only: when coverage is common the odds ratio exceeds the rate ratio (BCG 2003: OR 29.8 vs rate ratio 1.44), so it must not be read as an RII on the rate scale.",
    "Poisson log-link model additionally adjusted for residence (V025) and education (V106). Education is not collected in the household (HR) recode, so water and sanitation are adjusted for residence only. Reported in the appendix sheet only.",
    "Taylor-linearised design-based variance: svydesign(ids = ~PSU, strata = ~STRATA, weights = ~W, nest = TRUE) with W = V005/HV005 divided by 1e6; lonely PSUs centred at the population mean.",
    "Wald intervals from confint.svyglm with a t critical value and degrees of freedom equal to the design degrees of freedom (degf), reported per cell in Design_df.",
    "Indicator numerators and denominators are identical to the LCCI indicator definitions (tables/indicator_definitions.xlsx); the same builder functions are reused, so coverage reproduces the LCCI observed values exactly (see Validation sheet).",
    "Cells with fewer than 30 observations are not estimated. Quintile cells with n < 30, or quintile coverage below 1% or above 99%, are retained but flagged (see Footnotes); their RII should not be reported as a stable estimate.",
    paste(rii_years, collapse = ", "),
    "DHS-III 1997 provides no wealth quintile (V190 and HV270 both missing); no RII can be computed.",
    "HIV testing in ANC is taken from DHS report Figure 13.4 (national only, no microdata); coverage is tabulated but no RII is computed.",
    "Identical to the LCCI analysis (R_LCCI/01_build_indicators.R), including the corrected handling of missing values in ANC/TT/delivery denominators and of 'do not know' codes.",
    paste(names(ver), ver, sep = " ", collapse = "; ")))

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", border = "bottom",
                  halign = "center", valign = "center", wrapText = TRUE)
add_sheet <- function(nm, df, widths, wrap = NULL, filter = FALSE) {
  addWorksheet(wb, nm); writeData(wb, nm, df, headerStyle = hs)
  freezePane(wb, nm, firstRow = TRUE, firstCol = ncol(df) > 10)
  setColWidths(wb, nm, cols = seq_along(widths), widths = widths)
  if (!is.null(wrap)) addStyle(wb, nm, createStyle(wrapText = TRUE, valign = "top"),
                               rows = 2:(nrow(df) + 1), cols = wrap, gridExpand = TRUE, stack = TRUE)
  if (filter) addFilter(wb, nm, row = 1, cols = 1:ncol(df))
}
add_sheet("RII_SII_main", as.data.frame(crude),
          c(9, 22, 7, 10, 8, 8, 8, 8, 8, 8, 12, 11, 11, 15, 8, 8, 9, 26, 34, 40),
          wrap = c(17, 18, 19, 20), filter = TRUE)
add_sheet("RII_adjusted_appendix", as.data.frame(adjt),
          c(9, 22, 7, 10, 13, 10, 10, 11, 10, 10, 13, 9, 9, 8, 8, 26, 34),
          wrap = c(16, 17))
add_sheet("Wealth_quintile_coverage", as.data.frame(qtab),
          c(9, 22, 7, 10, 9, 9, 9, 10, 7, 7, 7, 7, 7))
add_sheet("Footnotes", foot, c(5, 10, 7, 135), wrap = 4)
add_sheet("Methods", methods, c(28, 130), wrap = 2)
if (!is.null(VAL)) add_sheet("Validation_against_LCCI", as.data.frame(VAL),
                              c(9, 7, 8, 12, 12, 8, 9, 8, 14))
saveWorkbook(wb, file.path(OUT_TAB2, "RII_SII_main_results.xlsx"), overwrite = TRUE)

# ---------------------------------------------------------------------------
# 一页方法说明（PDF）
# ---------------------------------------------------------------------------
txt <- c(
"Relative and slope indices of inequality (RII, SII) for RMNCH indicators",
"Mozambique Demographic and Health Surveys",
"",
"1. Indicators and data",
"Indicators, numerators and denominators are identical to the LCCI indicator",
"definitions (tables/indicator_definitions.xlsx); the same construction code is",
"reused, so weighted national coverage reproduces the published LCCI values",
"exactly (69 of 69 microdata cells agree to 0.05 pp and to the same denominator).",
"Source: DHS recode files IR, BR, KR and HR. PMTCT is an external DHS report",
"value (Figure 13.4, national only).",
"",
"2. Socioeconomic rank (ridit)",
"Households are grouped by wealth quintile (V190 in IR/BR/KR, HV270 in HR;",
"1 = poorest). The rank variable is the weighted cumulative mid-point:",
"    r_k = sum_{j<k} w_j + 0.5 * w_k ,",
"where w_k is the survey-weighted share of quintile k in the analytic sample.",
"Because weighted quintile shares are not exactly 20 per cent, the resulting",
"ridit values deviate from 0.1/0.3/0.5/0.7/0.9; the values actually used are",
"reported for every cell (Ridit_scale).",
"",
"3. SII",
"    indicator_i = alpha + beta * r_i + e_i        (linear probability, gaussian)",
"    SII = 100 * beta   (percentage points across the full ridit range 0 to 1)",
"The raw difference between the richest and the poorest quintile is reported",
"separately (Observed_Q5_minus_Q1_pp) because SII refers to the full scale.",
"",
"4. RII",
"    log P(indicator_i = 1) = alpha + beta * r_i",
"    RII = exp(beta) = P(top) / P(bottom)",
"Primary estimator: modified Poisson with log link (quasipoisson), which is",
"robust to the misspecification of the variance function and always converges.",
"Log-binomial (binomial, log link) is the exact maximum-likelihood rate ratio and",
"is reported wherever it converged; for high-coverage indicators (vaccines,",
"water, institutional delivery) it did not converge and is left blank.",
"A logistic model is reported in the appendix only: it estimates an odds ratio",
"and overstates the rate ratio when coverage is common.",
"The adjusted model adds residence (V025) and education (V106); education is",
"absent from the HR recode, so water and sanitation are adjusted for residence",
"only. Adjusted estimates are confined to the appendix; the main table and all",
"figures use the crude rate ratio.",
"",
"5. Variance, intervals and rounding",
"Design-based Taylor linearisation: svydesign(ids = ~PSU, strata = ~STRATA,",
"weights = ~W, nest = TRUE), W = V005 (HV005) / 1e6, lonely PSUs centred at the",
"population mean. 95% intervals are Wald intervals from confint.svyglm with a t",
"critical value and df equal to the design degrees of freedom (degf, reported",
"per cell). Coverage is rounded to 0.1, SII to 0.01 pp and ratios to 0.001.",
"",
"6. Reporting rules",
"Cells with n < 30 are not estimated. Quintile cells with n < 30, or quintile",
"coverage below 1% or above 99%, are retained but flagged (see Footnotes sheet):",
"the log-link slope is then driven by near-separation, so the rate ratio is",
"imprecise and the odds-ratio variant is uninterpretable; SII should be used for",
"those cells instead. The 1997 round has no wealth index, so only national",
"coverage is reported.",
"",
"7. Key references",
"Wagstaff A, Paci P, van Doorslaer E. On the measurement of inequalities in",
"health. Soc Sci Med 1991;33:545-57.",
"Mackenbach JP, Kunst AE. Measuring the magnitude of socio-economic inequalities",
"in health. Soc Sci Med 1997;44:757-71.",
"Barros AJ, Victora CG. Measuring coverage in MNCH: determining and interpreting",
"inequalities in coverage. PLoS Med 2013;10:e1001390.",
"WHO Health Equity Assessment Toolkit (HEAT): RII and SII definitions.",
"",
paste0("Software: ", paste(names(ver), ver, sep = " ", collapse = "; "), "."))

pdf(file.path(RII_OUT, if (has2023) "RII_methods_note_with2023.pdf" else "RII_methods_note.pdf"),
    width = 8.27, height = 11.69)
par(mar = c(2.2, 2.2, 2.2, 2.2))
plot.new()
y <- 0.985
for (i in seq_along(txt)) {
  bold <- grepl("^[0-9]\\. ", txt[i]) || i <= 2
  text(0.02, y, txt[i], adj = c(0, 1), cex = if (i == 1) 1.05 else 0.72,
       font = if (bold) 2 else 1, family = "sans")
  y <- y - if (i <= 2) 0.022 else 0.0155
}
dev.off()

# ---------------------------------------------------------------------------
# 一页方法说明（Word）：与上面同一份 txt，A4 单页、Times New Roman 10 磅、
# 标题加粗、公式居中斜体、参考文献悬挂缩进、页脚页码
# ---------------------------------------------------------------------------
NS_W <- 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'
NS_R <- 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
esc_xml <- function(s) {
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;",  s, fixed = TRUE)
  s <- gsub(">", "&gt;",  s, fixed = TRUE)
  s
}
run_xml <- function(s, sz = 20, bold = FALSE, italic = FALSE) {
  rpr <- paste0('<w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"',
                ' w:cs="Times New Roman"/>',
                if (bold) '<w:b/><w:bCs/>' else "",
                if (italic) '<w:i/><w:iCs/>' else "",
                sprintf('<w:sz w:val="%d"/><w:szCs w:val="%d"/></w:rPr>', sz, sz))
  sprintf('<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>', rpr, esc_xml(s))
}
par_xml <- function(runs, align = "both", before = 0, after = 0, ind = "") {
  sprintf(paste0('<w:p><w:pPr><w:spacing w:before="%d" w:after="%d" w:line="240"',
                 ' w:lineRule="auto"/>%s<w:jc w:val="%s"/></w:pPr>%s</w:p>'),
          before, after, ind, align, runs)
}
HANG <- '<w:ind w:left="567" w:hanging="567"/>'

ref_i <- grep("^7\\. ", txt)
paras <- character(0); buf <- character(0); ref_buf <- character(0)
flush_buf <- function() {
  if (length(buf)) {
    paras <<- c(paras, par_xml(run_xml(paste(buf, collapse = " ")), after = 60))
    buf <<- character(0)
  }
}
flush_ref <- function() {
  if (length(ref_buf)) {
    paras <<- c(paras, par_xml(run_xml(paste(ref_buf, collapse = " ")), after = 60, ind = HANG))
    ref_buf <<- character(0)
  }
}
for (i in seq_along(txt)) {
  s <- txt[i]
  if (i == 1) { flush_buf()
    paras <- c(paras, par_xml(run_xml(s, sz = 24, bold = TRUE), "center", after = 60)); next }
  if (i == 2) { flush_buf()
    paras <- c(paras, par_xml(run_xml(s, italic = TRUE), "center", after = 200)); next }
  if (!nzchar(trimws(s))) { flush_buf(); next }
  if (grepl("^[0-9]\\. ", s)) { flush_buf(); flush_ref()
    paras <- c(paras, par_xml(run_xml(s, bold = TRUE), "left", before = 160, after = 40)); next }
  if (grepl("^    ", s)) { flush_buf(); flush_ref()
    paras <- c(paras, par_xml(run_xml(trimws(s), italic = TRUE), "center", after = 40)); next }
  if (length(ref_i) && i > ref_i) {          # 参考文献：行首小写视为上一条的续行
    if (grepl("^[a-z]", s) && length(ref_buf)) ref_buf <- c(ref_buf, s)
    else { flush_ref(); ref_buf <- s }
    next
  }
  buf <- c(buf, s)
}
flush_buf(); flush_ref()

doc_xml <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<w:document ', NS_W, ' xmlns:r="', NS_R, '"><w:body>',
  paste(paras, collapse = ""),
  '<w:sectPr><w:footerReference w:type="default" r:id="rId2"/>',
  '<w:pgSz w:w="11906" w:h="16838"/>',
  '<w:pgMar w:top="1080" w:right="1296" w:bottom="1080" w:left="1296"',
  ' w:header="567" w:footer="567" w:gutter="0"/></w:sectPr></w:body></w:document>')

styles_xml <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<w:styles ', NS_W, '>',
  '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Times New Roman"',
  ' w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>',
  '<w:sz w:val="20"/><w:szCs w:val="20"/></w:rPr></w:rPrDefault>',
  '<w:pPrDefault><w:pPr><w:spacing w:after="0" w:line="240" w:lineRule="auto"/>',
  '</w:pPr></w:pPrDefault></w:docDefaults>',
  '<w:style w:type="paragraph" w:default="1" w:styleId="Normal">',
  '<w:name w:val="Normal"/><w:qFormat/></w:style></w:styles>')

footer_xml <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<w:ftr ', NS_W, '>',
  '<w:p><w:pPr><w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/>',
  '<w:jc w:val="center"/></w:pPr>',
  '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>',
  '<w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="begin"/></w:r>',
  '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>',
  '<w:sz w:val="18"/></w:rPr><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>',
  '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>',
  '<w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="separate"/></w:r>',
  '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>',
  '<w:sz w:val="18"/></w:rPr><w:t>1</w:t></w:r>',
  '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/>',
  '<w:sz w:val="18"/></w:rPr><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>')

write_x <- function(path, x) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeBin(charToRaw(enc2utf8(x)), path)
}
tmp_doc <- file.path(tempdir(), "rii_docx")
unlink(tmp_doc, recursive = TRUE); dir.create(tmp_doc, recursive = TRUE, showWarnings = FALSE)
write_x(file.path(tmp_doc, "[Content_Types].xml"), paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
  '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
  '<Default Extension="xml" ContentType="application/xml"/>',
  '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>',
  '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>',
  '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>',
  '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>',
  '</Types>'))
write_x(file.path(tmp_doc, "_rels", ".rels"), paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
  '<Relationship Id="rId1" Type="', NS_R, '/officeDocument" Target="word/document.xml"/>',
  '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>',
  '</Relationships>'))
write_x(file.path(tmp_doc, "docProps", "core.xml"), paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties"',
  ' xmlns:dc="http://purl.org/dc/elements/1.1/">',
  '<dc:title>RII and SII methods note</dc:title><dc:creator>LCCI analysis</dc:creator>',
  '</cp:coreProperties>'))
write_x(file.path(tmp_doc, "word", "_rels", "document.xml.rels"), paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
  '<Relationship Id="rId1" Type="', NS_R, '/styles" Target="styles.xml"/>',
  '<Relationship Id="rId2" Type="', NS_R, '/footer" Target="footer1.xml"/>',
  '</Relationships>'))
write_x(file.path(tmp_doc, "word", "document.xml"), doc_xml)
write_x(file.path(tmp_doc, "word", "styles.xml"), styles_xml)
write_x(file.path(tmp_doc, "word", "footer1.xml"), footer_xml)

docx_f <- file.path(RII_OUT, if (has2023) "RII_methods_note_with2023.docx" else "RII_methods_note.docx")
docx_f <- normalizePath(docx_f, mustWork = FALSE)
unlink(docx_f)
old_wd <- setwd(tmp_doc)
utils::zip(zipfile = docx_f,
           files = c("[Content_Types].xml", "_rels/.rels", "docProps/core.xml",
                     "word/document.xml", "word/_rels/document.xml.rels",
                     "word/styles.xml", "word/footer1.xml"),
           flags = "-r9X")
setwd(old_wd)
if (!file.exists(docx_f)) stop("docx 打包失败：", docx_f)

cat("\n输出（", RII_CONTEXT, "）：\n  ",
    file.path(OUT_TAB2, "RII_SII_main_results.xlsx"), "\n  ",
    file.path(OUT_FIG2, "fig1_RII_by_year.png"), "\n  ",
    file.path(OUT_FIG2, "fig2_wealth_quintile_coverage.png"), "\n  ",
    docx_f, "\n", sep = "")
message("R_RII/02_rii_export.R done")
