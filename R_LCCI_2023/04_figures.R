# Public-release version for the Mozambique RMNCH coverage/mortality reproducibility package.
# Figure block aligned with the final manuscript: lines and credible intervals for
# CPI/CTI/LCCI come from direct fits to the observed composite series (composite-then-fit).
# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 04_figures.R  —— 2022–23 口径：LCCI 全部指标与合成指数的出图脚本
#
# 与主分析 04_figures.R 同一套版式与配色（R_LCCI_2023/plot_style.R），
# 差异只是观测末年变为 2023、投影段为 2024–2030。
#
# 产物（OUT_FIG）：
#   fig_all_indicators_national.png       19 个指标合并面板图
#   fig_{code}_national.png               单指标全国图（蓝=观测、橙=投影、95% 带）
#   fig_{code}_{Dimension}.png            单指标 × 单维度分面图（每类一色）
#   by_category/{Dimension}/{code}_{组}.png  单类别独立图
#   fig_LCCI_composite.png                LCCI / CPI / CTI 三联
#   fig_LCCI_subgroup_4panel.png          (A)地区 (B)居住地 (C)财富 (D)教育 的合成指数
#   fig_domains_national.png              6 个域的得分
# =============================================================================

source("R_LCCI_2023/00_config_2023.R")
LOG <- "04_figures_2023.log"
source("R_LCCI_2023/plot_style.R")

obs  <- readr::read_csv(file.path(CACHE, "indicator_observed_long.csv"), show_col_types = FALSE)
proj <- readr::read_csv(file.path(OUT_TAB, "projection_all_indicators.csv"), show_col_types = FALSE)
# 省级有 GDP(primary) 与 year-only 两个版本，出图默认用 primary
if ("model" %in% names(proj)) proj <- dplyr::filter(proj, model == "primary")

lab  <- setNames(INDICATORS$label, INDICATORS$code)
dom  <- setNames(INDICATORS$domain, INDICATORS$code)
role <- setNames(INDICATORS$role, INDICATORS$code)

DIR_CAT <- file.path(OUT_FIG, "by_category")
dir.create(DIR_CAT, recursive = TRUE, showWarnings = FALSE)

safe_name <- function(x) {
  x <- iconv(as.character(x), to = "ASCII//TRANSLIT")
  gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", x))
}
sub_label <- function(code) {
  tag <- if (identical(role[[code]], "sensitivity")) " (single-indicator only)" else ""
  sprintf("%s (%s)%s", code, dom[[code]], tag)
}

# 各维度的画布尺寸（Residence 只有 2 个面板，压扁拉宽）
CANVAS <- list(Province = c(13, 8.5), Residence = c(11, 4.2),
               Education = c(10, 7), Wealth = c(12.5, 7))

# ---------------------------------------------------------------------------
# 1. 全国：单指标 + 合并面板
# ---------------------------------------------------------------------------
# 只重出指定指标（环境变量 ONLY_CODE=ORS），用于单张修补，避免全量重绘
ONLY_CODE <- Sys.getenv("ONLY_CODE", "")

for (cc in IND_CODES) {
  if (nzchar(ONLY_CODE) && !identical(cc, ONLY_CODE)) next
  po <- dplyr::filter(proj, code == cc, Dimension == "National")
  oo <- dplyr::filter(obs, code == cc, Dimension == "National", !is.na(est))
  if (!nrow(po) || !nrow(oo)) next
  # 标题过长会超出 8 in 画布被裁切：超过 78 字符时退回"代码 + 固定说明"的单行标题，
  # 保证文字完整且与其余单图等高（不换行，避免拼接时九格错位）
  ttl <- sprintf("%s: national coverage, observed and projected to 2030", lab[[cc]])
  if (nchar(ttl) > 78) ttl <- sprintf("%s: national coverage, observed and projected to 2030", cc)
  g <- plot_indicator_national(oo, po, title = ttl)
  ggplot2::ggsave(file.path(OUT_FIG, paste0("fig_", cc, "_national.png")), g,
                  width = 8, height = 5.6, dpi = 300)
}
if (nzchar(ONLY_CODE)) {
  message("ONLY_CODE=", ONLY_CODE, "：仅重出该指标全国图，脚本结束")
  quit(save = "no")
}

# 合并面板图：函数在 plot_style.R 里，这里只负责画布尺寸
# 旧写法 height = 4.4 * ceiling(length(unique(g_all$data$panel)) / 4) + 1.6 会得到
# 1.6 英寸：ggplot 的数据都在图层里，g$data 为 NULL → 面板数恒为 0，画布被压成一条。
g_all <- plot_national_grid(obs, proj)
if (!is.null(g_all)) {
  n_pan <- attr(g_all, "n_panel"); n_col <- attr(g_all, "n_col")
  w <- 4.2 * n_col
  h <- 3.2 * ceiling(n_pan / n_col) + 1.4
  ggplot2::ggsave(file.path(OUT_FIG, "fig_all_indicators_national.png"), g_all,
                  width = w, height = h, dpi = 300, limitsize = FALSE)
  log_msg(LOG, sprintf("合并面板图：%d 个面板 × %d 列，画布 %.1f × %.1f 英寸", n_pan, n_col, w, h))
}

# ---------------------------------------------------------------------------
# 2. 分层：单指标 × 单维度分面图 + 单类别图
# ---------------------------------------------------------------------------
LEVELS_SUB <- intersect(setdiff(LEVELS_TO_RUN, "National"),
                        c("Province", "Residence", "Education", "Wealth"))

for (lvl in LEVELS_SUB) {
  dir.create(file.path(DIR_CAT, lvl), recursive = TRUE, showWarnings = FALSE)
  ncol_f <- facet_ncol(lvl)
  sz <- CANVAS[[lvl]]

  for (cc in IND_CODES) {
    po <- dplyr::filter(proj, code == cc, Dimension == lvl)
    oo <- dplyr::filter(obs, code == cc, Dimension == lvl, !is.na(est))
    if (!nrow(po) || !nrow(oo)) next
    oo <- dplyr::rename(oo, Group = group)

    g <- plot_indicator_facet(
      oo, po, lvl,
      title = sprintf("%s: coverage by %s, observed and projected to 2030",
                      lab[[cc]], tolower(lvl)))
    h <- if (lvl == "Residence") sz[2] else
      2.6 * ceiling(length(unique(as.character(oo$Group))) / ncol_f) + 1.6
    ggplot2::ggsave(file.path(OUT_FIG, paste0("fig_", cc, "_", lvl, ".png")), g,
                    width = sz[1], height = h, dpi = 300)

    if (!lvl %in% SINGLE_CATEGORY_DIMS) next
    for (g1 in sort(unique(as.character(oo$Group)))) {
      gi <- plot_indicator_national(
        dplyr::filter(oo, Group == g1), dplyr::filter(po, Group == g1),
        title = sprintf("%s — %s (%s)", lab[[cc]], g1, lvl))
      ggplot2::ggsave(file.path(DIR_CAT, lvl, paste0(cc, "_", safe_name(g1), ".png")), gi,
                      width = 6.4, height = 4.6, dpi = 300)
    }
  }
  log_msg(LOG, sprintf("%s：分面图与单类别图已输出（%d 个指标）", lvl, length(IND_CODES)))
}

# ---------------------------------------------------------------------------
# 3. 合成指数：LCCI / CPI / CTI 三联 + 4 维度 2×2
# ---------------------------------------------------------------------------
# Composite trajectories are the direct fits to the observed composite series
# (composite-then-fit); projected component medians are not used to synthesise them.
f_obs  <- file.path(OUT_TAB, "lcci_observed.csv")
f_comp <- file.path(OUT_TAB, "lcci_projection_components.csv")
f_dom  <- file.path(OUT_TAB, "lcci_domain_rollup.csv")

# 合成指数用 0–100 尺度，单独一套画法（不乘 100）
plot_index <- function(obs_d, pr_d, var, title, base = 11, ribbon = NULL) {
  last <- max(obs_d$year, na.rm = TRUE)
  fit <- pr_d[pr_d$year <= last, , drop = FALSE]
  prj <- pr_d[pr_d$year >= last, , drop = FALSE]
  g <- ggplot2::ggplot()
  if (!is.null(ribbon)) {
    g <- g +
      ggplot2::geom_ribbon(data = ribbon[ribbon$year <= last, , drop = FALSE],
                           ggplot2::aes(year, ymin = lo95, ymax = hi95),
                           fill = COL_OBS, alpha = 0.18) +
      ggplot2::geom_ribbon(data = ribbon[ribbon$year >= last, , drop = FALSE],
                           ggplot2::aes(year, ymin = lo95, ymax = hi95),
                           fill = COL_PRJ, alpha = 0.25)
  }
  g +
    ggplot2::geom_line(data = fit, ggplot2::aes(year, .data[[var]]),
                       colour = COL_OBS, linewidth = 0.9) +
    ggplot2::geom_line(data = prj, ggplot2::aes(year, .data[[var]]),
                       colour = COL_PRJ, linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_point(data = obs_d, ggplot2::aes(year, .data[[var]]),
                        colour = COL_OBS, size = 2.1) +
    ggplot2::geom_vline(xintercept = last, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    ggplot2::labs(x = "Year", y = "Index (%)", title = title) +
    theme_lcci(base)
}

if (file.exists(f_obs) && file.exists(f_comp)) {
  lo_all <- readr::read_csv(f_obs, show_col_types = FALSE)
  comp_all <- readr::read_csv(f_comp, show_col_types = FALSE)
  dom_all <- readr::read_csv(f_dom, show_col_types = FALSE)
  lo <- dplyr::filter(lo_all, Dimension == "National")
  cp_nat <- dplyr::filter(comp_all, Dimension == "National")

  # The line, credible ribbon and 80% probability all come from the direct
  # fit of the observed composite series for each index.
  direct_line <- function(V)
    dplyr::filter(comp_all, Dimension == "National", variable == V) %>%
      dplyr::transmute(year, value = value)
  rib_of <- function(V)
    dplyr::filter(cp_nat, variable == V) %>%
      dplyr::transmute(year, lo95, hi95, Group = group)

  p_comp <- cowplot::plot_grid(
    plot_index(lo, direct_line("LCCI"), "value", "(A) LCCI", ribbon = rib_of("LCCI")),
    plot_index(lo, direct_line("CPI"), "value", "(B) CPI (preventive)", ribbon = rib_of("CPI")),
    plot_index(lo, direct_line("CTI"), "value", "(C) CTI (treatment)", ribbon = rib_of("CTI")),
    nrow = 1, align = "hv")
  okc <- !inherits(try(ggplot2::ggsave(file.path(OUT_FIG, "fig_LCCI_composite.png"), p_comp,
                                       width = 15, height = 4.8, dpi = 300), silent = TRUE),
                   "try-error")
  if (!okc) log_msg(LOG, "合成指数三联图保存失败")

  # 4 维度 2×2（对应 CCI 的 subgroup_cci_4panel）
  PAN <- c(Province = "(A) Regional levels", Residence = "(B) Living areas",
           Wealth = "(C) Wealth quintiles", Education = "(D) Education levels")
  sub <- list()
  for (dv in names(PAN)) {
    lo_d <- dplyr::filter(lo_all, Dimension == dv)
    lr_d <- dplyr::filter(comp_all, Dimension == dv, variable == "LCCI") %>%
      dplyr::transmute(year, Group = group, median = value)
    if (!nrow(lo_d) || !nrow(lr_d)) next
    lo_d <- dplyr::rename(lo_d, Group = group, year = year, est = LCCI)
    lv <- lev_for(dv)
    lr_d$Group <- factor(as.character(lr_d$Group), levels = lv)
    lo_d$Group <- factor(as.character(lo_d$Group), levels = lv)
    last_all <- max(lo_d$year, na.rm = TRUE)
    sub[[dv]] <- ggplot2::ggplot() +
      ggplot2::geom_line(data = lr_d, ggplot2::aes(year, median, colour = Group, group = Group),
                         linewidth = 0.75) +
      ggplot2::geom_point(data = lo_d, ggplot2::aes(year, est, colour = Group), size = 1.5) +
      ggplot2::geom_vline(xintercept = last_all, linetype = "dotted", colour = "grey50",
                          linewidth = 0.4) +
      ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                          linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
      ggplot2::scale_colour_manual(values = pal_for(dv), breaks = lv) +
      ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
      ggplot2::labs(x = "Year", y = "LCCI (%)", title = PAN[[dv]]) +
      theme_lcci(10) +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE))
  }
  if (length(sub) == 4) {
    ok <- save_4panel(sub, file.path(OUT_FIG, "fig_LCCI_subgroup_4panel.png"),
                      width = 14, height = 11)
    if (!ok) log_msg(LOG, "LCCI 4 维度拼图保存失败")
  }

  # 6 个域
  dcols <- intersect(c(CPI_DOMAINS, CTI_DOMAINS), names(lo))
  dps <- lapply(seq_along(dcols), function(i) {
    dn <- dcols[i]
    dlab <- DOMAINS$label[match(dn, DOMAINS$domain)]
    plot_domain_panel(lo, dplyr::filter(dom_all, Dimension == "National"),
                      dn, sprintf("(%s) %s – %s", LETTERS[i], dn, dlab), base = 11)
  })
  p_dom <- cowplot::plot_grid(plotlist = dps, ncol = 3, align = "hv")
  okd <- !inherits(try(ggplot2::ggsave(file.path(OUT_FIG, "fig_domains_national.png"), p_dom,
                                       width = 14.5, height = 7.2, dpi = 300), silent = TRUE),
                   "try-error")
  if (!okd) log_msg(LOG, "域得分图保存失败")
}

# ---------------------------------------------------------------------------
# 4. CPI / CTI 联合图（全国双联 + 亚组 8 面板，对应 CCI 的 fig3 / fig4）
#    All point estimates and CrI come from the direct fits of observed CPI/CTI.
# ---------------------------------------------------------------------------
if (file.exists(f_obs) && file.exists(f_comp)) {
  lo_all <- readr::read_csv(f_obs, show_col_types = FALSE)
  cp_all <- comp_all
  ylab_of <- function(V) if (V == "CPI") "Composite prevention index (%)" else
    if (V == "CTI") "Composite treatment index (%)" else "Composite coverage index (%)"

  # 4.1 全国：CPI 与 CTI 并排
  nat_panel <- function(V, ttl) {
    o <- dplyr::filter(lo_all, Dimension == "National") %>%
      dplyr::transmute(year, value = .data[[V]])
    p <- dplyr::filter(cp_all, Dimension == "National", variable == V)
    if (!nrow(o) || !nrow(p)) return(NULL)
    plot_index_national(o, p, "value", ttl, ylab = ylab_of(V))
  }
  p_cpi <- nat_panel("CPI", "(A) CPI: national coverage")
  p_cti <- nat_panel("CTI", "(B) CTI: national coverage")
  if (!is.null(p_cpi) && !is.null(p_cti)) {
    p2 <- cowplot::plot_grid(p_cpi, p_cti, nrow = 1, align = "hv")
    if (inherits(try(ggplot2::ggsave(file.path(OUT_FIG, "fig_CPI_CTI_national.png"), p2,
                                     width = 12, height = 5.2, dpi = 300), silent = TRUE),
                 "try-error"))
      log_msg(LOG, "CPI/CTI 全国双联图保存失败")
  }

  # 4.2 亚组：(A)-(D) CPI 四维度，(E)-(H) CTI 四维度
  PAN <- c(Province = "Regional levels", Residence = "Living areas",
           Wealth = "Wealth Quintiles", Education = "Education levels")
  subs <- list(); k <- 0
  for (V in c("CPI", "CTI")) {
    for (dv in names(PAN)) {
      k <- k + 1
      o <- dplyr::filter(lo_all, Dimension == dv)
      p <- dplyr::filter(cp_all, Dimension == dv, variable == V)
      if (!nrow(o) || !nrow(p)) next
      o <- dplyr::transmute(o, year, Group = group, value = .data[[V]])
      p <- dplyr::transmute(p, year, Group = group, value, lo95, hi95)
      subs[[length(subs) + 1]] <- plot_index_overview(
        o, p, dv, "value",
        title = sprintf("(%s) %s", LETTERS[k], PAN[[dv]]),
        ylab = ylab_of(V))
    }
  }
  if (length(subs) >= 4) {
    p8 <- cowplot::plot_grid(plotlist = subs, nrow = 2, align = "hv")
    if (inherits(try(ggplot2::ggsave(file.path(OUT_FIG, "fig_CPI_CTI_subgroups.png"), p8,
                                     width = 18, height = 9, dpi = 300), silent = TRUE),
                 "try-error"))
      log_msg(LOG, "CPI/CTI 亚组 8 面板图保存失败")
  }
}

message("04_figures.R done -> ", OUT_FIG)
