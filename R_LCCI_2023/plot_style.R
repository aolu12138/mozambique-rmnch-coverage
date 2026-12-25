# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# plot_style.R —— LCCI 统一出图风格（2022–23 口径使用同一份风格）
#
# 设计参照：CCI 的 BCG 全国趋势图（蓝=观测、橙=投影、95% 带）
#           与 subgroup_cci_4panel / subgroup_education_cri_combined（亚组面板）
#
# 数据契约：
#   obs : data.frame，含 year, est(0-100), se；分亚组时含 group
#   pr  : data.frame，含 Year, Group, median, lo95, hi95（0-1 比例）
#
# 需先 source("00_config_2023.R") 以获得 PROVINCES / RES_LEVELS / EDU_LEVELS /
#   WQ_LEVELS / TARGET
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

COL_OBS    <- "#2E86C1"   # 观测期：蓝
COL_PRJ    <- "#E67E22"   # 投影期：橙
COL_TARGET <- "grey55"

PAL_PROVINCE <- c(
  Niassa = "#C0392B", `Cabo Delgado` = "#E67E22", Nampula = "#D4AC0D",
  `Zambézia` = "#7D9E3B", Tete = "#27AE60", Manica = "#16A085",
  Sofala = "#48C9B0", Inhambane = "#5DADE2", Gaza = "#2E86C1",
  `Maputo Province` = "#34495E", `Maputo City` = "#8E44AD")
PAL_RES <- c(Rural = "#C0392B", Urban = "#2E86C1")
PAL_EDU <- c(Illiterate = "#C0392B", Primary = "#E67E22",
             Secondary = "#7D9E3B", `Higher&above` = "#2E86C1")
PAL_WQ  <- c(Poorest = "#C0392B", Poorer = "#E67E22", Middle = "#D4AC0D",
             Richer = "#7D9E3B", Richest = "#2E86C1")

pal_for <- function(lvl) switch(lvl,
  Province  = PAL_PROVINCE,
  Residence = PAL_RES,
  Education = PAL_EDU,
  Wealth    = PAL_WQ,
  c(National = COL_OBS))

# 分面列数：教育 2×2、财富 2×2+1（3 列）、省 4 列、城乡 2 列（与例图版式一致）
FACET_NCOL <- c(Province = 4, Residence = 2, Education = 2, Wealth = 3)
facet_ncol <- function(lvl) {
  n <- FACET_NCOL[[lvl]]
  if (is.null(n) || is.na(n)) 3 else as.integer(n)
}

lev_for <- function(lvl) switch(lvl,
  Province  = get0("PROVINCES", ifnotfound = names(PAL_PROVINCE)),
  Residence = get0("RES_LEVELS", ifnotfound = names(PAL_RES)),
  Education = get0("EDU_LEVELS", ifnotfound = names(PAL_EDU)),
  Wealth    = get0("WQ_LEVELS",  ifnotfound = names(PAL_WQ)),
  "National")

theme_lcci <- function(base = 11) {
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(
      panel.grid.minor  = ggplot2::element_blank(),
      panel.grid.major  = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      panel.border      = ggplot2::element_blank(),
      axis.line         = ggplot2::element_line(colour = "grey45", linewidth = 0.3),
      axis.ticks        = ggplot2::element_line(colour = "grey45", linewidth = 0.3),
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(face = "plain", size = base - 1),
      plot.title        = ggplot2::element_text(size = base + 2, hjust = 0),
      plot.subtitle     = ggplot2::element_text(size = base - 1, colour = "grey25"),
      legend.position   = "bottom",
      legend.title      = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.85, "lines"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0)
    )
}

prep_obs <- function(obs) {
  obs$lo <- obs$est - 1.96 * obs$se
  obs$hi <- obs$est + 1.96 * obs$se
  obs
}

# 把投影数据按"最后观测年"切成拟合段与投影段（分段画实线/虚线）
split_proj <- function(pr, last_year) {
  list(fit = pr[pr$Year <= last_year, , drop = FALSE],
       prj = pr[pr$Year >= last_year, , drop = FALSE])
}

# --- 单指标 · 全国 -----------------------------------------------------------
plot_indicator_national <- function(obs, pr, title, subtitle = NULL, base = 12) {
  obs <- prep_obs(obs)
  last <- max(obs$year, na.rm = TRUE)
  sp <- split_proj(pr, last)
  if (is.null(subtitle)) {
    subtitle <- sprintf("blue = observed period (%d-%d); orange = projected (%d-2030); bands = 95%% credible intervals",
                        min(obs$year), last, last + 1)
  }
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = sp$fit, ggplot2::aes(Year, ymin = lo95 * 100, ymax = hi95 * 100),
                         fill = COL_OBS, alpha = 0.18) +
    ggplot2::geom_ribbon(data = sp$prj, ggplot2::aes(Year, ymin = lo95 * 100, ymax = hi95 * 100),
                         fill = COL_PRJ, alpha = 0.25) +
    ggplot2::geom_line(data = sp$fit, ggplot2::aes(Year, median * 100),
                       colour = COL_OBS, linewidth = 0.9) +
    ggplot2::geom_line(data = sp$prj, ggplot2::aes(Year, median * 100),
                       colour = COL_PRJ, linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_errorbar(data = obs, ggplot2::aes(year, ymin = lo, ymax = hi),
                           colour = COL_OBS, width = 1.1, linewidth = 0.45) +
    ggplot2::geom_point(data = obs, ggplot2::aes(year, est), colour = COL_OBS, size = 2.2) +
    ggplot2::geom_vline(xintercept = c(last, 2030), linetype = "dashed",
                        colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Year", y = "Coverage (%)") +
    theme_lcci(base)
}

# --- 单指标 · 亚组（分面，每格一个类别，各用自身颜色） ----------------------
plot_indicator_facet <- function(obs, pr, lvl, title, subtitle = NULL, base = 11) {
  obs <- prep_obs(obs)
  levs <- lev_for(lvl); pal <- pal_for(lvl)
  pr$Group  <- factor(as.character(pr$Group),  levels = levs)
  obs$Group <- factor(as.character(obs$Group), levels = levs)
  walls <- dplyr::summarise(dplyr::group_by(obs, Group),
                            last = max(year, na.rm = TRUE), .groups = "drop")
  pr <- dplyr::left_join(pr, walls, by = "Group")
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = pr, ggplot2::aes(Year, ymin = lo95 * 100, ymax = hi95 * 100,
                                                 fill = Group), alpha = 0.20) +
    ggplot2::geom_line(data = pr, ggplot2::aes(Year, median * 100, colour = Group,
                                               linetype = Year > last), linewidth = 0.8) +
    ggplot2::geom_errorbar(data = obs, ggplot2::aes(year, ymin = lo, ymax = hi, colour = Group),
                           width = 1.0, linewidth = 0.4) +
    ggplot2::geom_point(data = obs, ggplot2::aes(year, est, colour = Group), size = 1.9) +
    ggplot2::geom_vline(data = walls, ggplot2::aes(xintercept = last),
                        linetype = "dotted", colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::facet_wrap(~ Group, ncol = facet_ncol(lvl)) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Year", y = "Coverage (%)") +
    theme_lcci(base) +
    ggplot2::theme(legend.position = "none")
}

# --- 2×2 拼图（cowplot 优先，失败则逐张保留） -------------------------------
save_4panel <- function(plots, path, width = 14, height = 10, dpi = 300) {
  ok <- FALSE
  p <- tryCatch(cowplot::plot_grid(plotlist = plots, ncol = 2, align = "hv"),
                error = function(e) NULL)
  if (!is.null(p)) {
    ok <- !inherits(try(ggplot2::ggsave(path, p, width = width, height = height, dpi = dpi),
                        silent = TRUE), "try-error")
  }
  ok
}

# --- 合成指数：全国双联（黑线 + 蓝/橙 95% 带，对应 CCI 的 fig3） -------------
plot_index_national <- function(obs, pr, var, title,
                                ylab = "Composite index (%)", base = 11) {
  last <- max(obs$year, na.rm = TRUE)
  fit  <- pr[pr$year <= last, , drop = FALSE]
  prj  <- pr[pr$year >= last, , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = fit, ggplot2::aes(year, ymin = lo95, ymax = hi95),
                         fill = COL_OBS, alpha = 0.28) +
    ggplot2::geom_ribbon(data = prj, ggplot2::aes(year, ymin = lo95, ymax = hi95),
                         fill = COL_PRJ, alpha = 0.32) +
    ggplot2::geom_line(data = fit, ggplot2::aes(year, .data[[var]]),
                       colour = "black", linewidth = 0.9) +
    ggplot2::geom_line(data = prj, ggplot2::aes(year, .data[[var]]),
                       colour = "black", linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_point(data = obs, ggplot2::aes(year, .data[[var]]),
                        colour = COL_OBS, size = 2.2) +
    ggplot2::geom_vline(xintercept = c(last, 2030), linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = "Year", y = ylab, title = title) +
    theme_lcci(base)
}

# --- 合成指数：亚组总览（一色一线，图例置于面板内，对应 CCI 的 fig4） -------
plot_index_overview <- function(obs, pr, lvl, var, title,
                                ylab = "Composite index (%)", base = 10) {
  levs <- lev_for(lvl); pal <- pal_for(lvl)
  pr$Group  <- factor(as.character(pr$Group),  levels = levs)
  obs$Group <- factor(as.character(obs$Group), levels = levs)
  last <- max(obs$year, na.rm = TRUE)
  fit  <- pr[pr$year <= last, , drop = FALSE]
  prj  <- pr[pr$year >= last, , drop = FALSE]
  # 版式对齐 Revision1 旧版 fig4_cpi_cti_subgroups：无区间带、观测期实线 + 投影期虚线、
  # 观测点为实心圆、x 轴只标 2000/2010/2020/2030、图例在面板内右下角。
  ggplot2::ggplot() +
    ggplot2::geom_line(data = fit, ggplot2::aes(year, .data[[var]], colour = Group, group = Group),
                       linewidth = 0.8) +
    ggplot2::geom_line(data = prj, ggplot2::aes(year, .data[[var]], colour = Group, group = Group),
                       linewidth = 0.8, linetype = "22") +
    ggplot2::geom_point(data = obs, ggplot2::aes(year, .data[[var]], colour = Group), size = 1.5) +
    ggplot2::geom_vline(xintercept = c(last, 2030), linetype = "dashed",
                        colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_colour_manual(values = pal, breaks = levs) +
    ggplot2::scale_x_continuous(breaks = c(2000, 2010, 2020, 2030),
                                limits = c(1994, 2032), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = "Year", y = ylab, title = title) +
    theme_lcci(base) +
    ggplot2::theme(
      legend.position = "inside",
      legend.position.inside = c(0.99, 0.02),
      legend.justification = c(1, 0),
      legend.text = ggplot2::element_text(size = base - 3),
      legend.key.height = grid::unit(0.6, "lines"),
      legend.background = ggplot2::element_blank(),
      legend.spacing.y = grid::unit(0.01, "lines")) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      ncol = 1, byrow = TRUE, override.aes = list(linewidth = 0.7)))
}

# --- 域得分（全国）：与 plot_index_national 同一套视觉语言，无带（域得分无区间） --
plot_domain_panel <- function(obs, pr, var, title, base = 11) {
  last <- max(obs$year, na.rm = TRUE)
  fit  <- pr[pr$year <= last, , drop = FALSE]
  prj  <- pr[pr$year >= last, , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_line(data = fit, ggplot2::aes(year, .data[[var]]),
                       colour = COL_OBS, linewidth = 0.9) +
    ggplot2::geom_line(data = prj, ggplot2::aes(year, .data[[var]]),
                       colour = COL_PRJ, linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_point(data = obs, ggplot2::aes(year, .data[[var]]),
                        colour = COL_OBS, size = 2.1) +
    ggplot2::geom_vline(xintercept = c(last, 2030), linetype = "dashed",
                        colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = "Year", y = "Domain score (%)", title = title) +
    theme_lcci(base)
}
# ---------------------------------------------------------------------------
# 19 个指标的全国合并面板图（面板编号 A、B、C…）
#   返回值附带 n_panel / n_col 两个属性，供调用方算画布高度：
#   ggplot 的 g$data 为空（数据都在图层里），不能从 g$data$panel 取面板数。
# ---------------------------------------------------------------------------
plot_national_grid <- function(obs, proj, base = 10, ncol = 4) {
  oo <- dplyr::filter(obs, Dimension == "National", !is.na(est))
  pp <- dplyr::filter(proj, Dimension == "National")
  keep <- intersect(IND_CODES, intersect(unique(oo$code), unique(pp$code)))
  if (!length(keep)) return(NULL)
  last_by <- tapply(oo$year[oo$code %in% keep], oo$code[oo$code %in% keep], max)
  oo <- oo[oo$code %in% keep, ]; oo$seg <- "observed"
  pp <- pp[pp$code %in% keep, ]; pp$last <- as.numeric(last_by[pp$code])
  pp$seg <- ifelse(pp$Year <= pp$last, "observed", "projected")
  oo$panel <- factor(sprintf("%s  %s", LETTERS[match(oo$code, keep)], oo$code),
                     levels = sprintf("%s  %s", LETTERS[seq_along(keep)], keep))
  pp$panel <- factor(sprintf("%s  %s", LETTERS[match(pp$code, keep)], pp$code),
                     levels = levels(oo$panel))
  g <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = pp, ggplot2::aes(Year, ymin = lo95 * 100, ymax = hi95 * 100,
                                                 fill = seg), alpha = 0.20) +
    ggplot2::geom_line(data = pp, ggplot2::aes(Year, median * 100, colour = seg, linetype = seg),
                       linewidth = 0.65) +
    ggplot2::geom_point(data = oo, ggplot2::aes(year, est), colour = COL_OBS, size = 1.2) +
    ggplot2::geom_hline(yintercept = get0("TARGET", ifnotfound = 0.8) * 100,
                        linetype = "dashed", colour = COL_TARGET, linewidth = 0.3) +
    ggplot2::facet_wrap(~ panel, ncol = ncol) +
    ggplot2::scale_fill_manual(values = c(observed = COL_OBS, projected = COL_PRJ),
                               labels = c("observed", "projected")) +
    ggplot2::scale_colour_manual(values = c(observed = COL_OBS, projected = COL_PRJ),
                                 labels = c("observed", "projected")) +
    ggplot2::scale_linetype_manual(values = c(observed = "solid", projected = "dashed"),
                                   guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    ggplot2::labs(x = "Year", y = "Coverage (%)", fill = NULL, colour = NULL,
                  title = "LCCI component indicators: observed and projected to 2030") +
    theme_lcci(base)
  attr(g, "n_panel") <- length(keep)
  attr(g, "n_col")   <- ncol
  g
}
