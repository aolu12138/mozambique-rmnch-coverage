# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 04_figures.R —— CCI 图件
#   (1) 从 LCCI 目录复制八项指标的图，并生成 figure_manifest.csv（源路径/时间/校验值）
#   (2) 3×3 拼图：八项组分 + CCI（全国，观测点 + 投影）
#   (3) 分层图：CCI 五层（观测点 + 模型中位数与 95% 区间）
# 不重画八项指标本身（它们由 LCCI 出图）。
# =============================================================================

ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()
source(file.path(HERE, "00_config.R"))

LOG <- new_log("04_figures")

theme_cci <- function(base = 10) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
                   strip.text = ggplot2::element_text(face = "bold", size = base - 1),
                   plot.title = ggplot2::element_text(face = "bold", size = base + 1),
                   legend.position = "bottom")
}

# ---------------------------------------------------------------------------
# 1. 复制八项指标的图 + 清单
#    全国层放 figures/ 根目录；Province/Residence/Education/Wealth 放 figures/subgroups/
# ---------------------------------------------------------------------------
FIG_SUB <- file.path(OUT_FIG, "subgroups")
dir.create(FIG_SUB, recursive = TRUE, showWarnings = FALSE)

mani <- list()
for (cd in COMP_CODES) {
  fs <- list.files(LCCI_FIG, pattern = paste0("^fig_", cd, "_.*\\.png$"), full.names = TRUE)
  for (s in fs) {
    lay <- sub("^fig_[A-Za-z0-9]+_", "", sub("\\.png$", "", basename(s)))
    rel <- if (tolower(lay) == "national") "." else "subgroups"
    d   <- file.path(OUT_FIG, rel, basename(s))
    ok  <- file.copy(s, d, overwrite = TRUE)
    mani[[length(mani) + 1]] <- data.frame(
      code = cd, layer = lay, file = basename(d), rel_dir = rel, source = s, dest = d,
      copied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      size_bytes = file.size(d), md5 = unname(tools::md5sum(d)),
      copy_ok = ok, stringsAsFactors = FALSE)
  }
}
manifest <- dplyr::bind_rows(mani)
readr::write_csv(manifest, file.path(OUT_TAB, "figure_manifest.csv"))
log_msg(LOG, "复制图件 ", nrow(manifest), " 张；来源 ", LCCI_FIG,
        "；其中 subgroups ", sum(manifest$rel_dir == "subgroups"), " 张")
if (nrow(manifest) == 0) log_msg(LOG, "!! 未找到任何 fig_<CODE>_*.png，请核对 LCCI 图件命名")

# ---------------------------------------------------------------------------
# 2. 3×3 汇总图：直接拼接 8 张全国单图，再用同一套主题画 CCI 全国面板
#    单图由 LCCI 的 plot_indicator_national(base = 12) 生成、尺寸 8×5.6 in @300dpi；
#    这里的 CCI 面板逐项复刻该函数（同一 theme、同一配色、同一线型与尺寸），
#    因此拼接后字号、边距、线宽与单图不可区分。
# ---------------------------------------------------------------------------
cci_obs <- readr::read_csv(file.path(OUT_TAB, "cci_observed.csv"), show_col_types = FALSE) %>%
  dplyr::filter(Dimension == "National")

has_cci_model <- file.exists(file.path(OUT_TAB, "cci_projection_model.csv"))

COL_OBS <- "#2E86C1"; COL_PRJ <- "#E67E22"; COL_TARGET <- "grey55"

theme_lcci_like <- function(base = 12) {
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      panel.border     = ggplot2::element_blank(),
      axis.line        = ggplot2::element_line(colour = "grey45", linewidth = 0.3),
      axis.ticks       = ggplot2::element_line(colour = "grey45", linewidth = 0.3),
      strip.background = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(face = "plain", size = base - 1),
      plot.title       = ggplot2::element_text(size = base + 2, hjust = 0),
      plot.subtitle    = ggplot2::element_text(size = base - 1, colour = "grey25"),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.85, "lines"),
      legend.margin    = ggplot2::margin(0, 0, 0, 0))
}

panel_cci_national <- function() {
  o    <- dplyr::filter(cci_obs, !is.na(CCI))
  m    <- readr::read_csv(file.path(OUT_TAB, "cci_projection_model.csv"),
                          show_col_types = FALSE) %>%
    dplyr::filter(Dimension == "National")
  last <- max(o$year, na.rm = TRUE)
  fit  <- dplyr::filter(m, year <= last)
  prj  <- dplyr::filter(m, year >= last)
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = fit, ggplot2::aes(year, ymin = lo95, ymax = hi95),
                         fill = COL_OBS, alpha = 0.18) +
    ggplot2::geom_ribbon(data = prj, ggplot2::aes(year, ymin = lo95, ymax = hi95),
                         fill = COL_PRJ, alpha = 0.25) +
    ggplot2::geom_line(data = fit, ggplot2::aes(year, median),
                       colour = COL_OBS, linewidth = 0.9) +
    ggplot2::geom_line(data = prj, ggplot2::aes(year, median),
                       colour = COL_PRJ, linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_point(data = o, ggplot2::aes(year, CCI), colour = COL_OBS, size = 2.2) +
    ggplot2::geom_vline(xintercept = c(last, 2030), linetype = "dashed",
                        colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = TARGET * 100, linetype = "dashed",
                        colour = COL_TARGET, linewidth = 0.4) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(
      title = "CCI: national coverage, observed and projected to 2030",
      subtitle = sprintf("blue = observed period (%d-%d); orange = projected (%d-2030); bands = 95%% credible intervals",
                         min(o$year), last, last + 1),
      x = "Year", y = "Coverage (%)") +
    theme_lcci_like(12)
}

if (has_cci_model) {
  tmp_cci <- file.path(tempdir(), "cci_panel_national.png")
  ggplot2::ggsave(tmp_cci, panel_cci_national(), width = 8, height = 5.6, dpi = 300)

  as_img <- function(p) cowplot::ggdraw() + cowplot::draw_image(p, x = 0, y = 0, width = 1, height = 1)
  order9 <- c(COMP_CODES, "CCI")
  plots  <- lapply(order9, function(cd) {
    p <- if (cd == "CCI") tmp_cci else file.path(OUT_FIG, paste0("fig_", cd, "_national.png"))
    if (!file.exists(p)) {
      log_msg(LOG, "!! 缺单图 ", basename(p), "，跳过")
      return(NULL)
    }
    as_img(p)
  })
  plots <- Filter(Negate(is.null), plots)
  p9 <- cowplot::plot_grid(plotlist = plots, ncol = 3)
  ggplot2::ggsave(file.path(OUT_FIG, "fig_CCI_components_national.png"), p9,
                  width = 24, height = 16.8, dpi = 300, limitsize = FALSE)
  log_msg(LOG, "3×3 汇总图已输出（拼接 ", length(plots), " 张单图风格面板）：fig_CCI_components_national.png")
} else {
  log_msg(LOG, "!! 无 cci_projection_model.csv，跳过 3×3 汇总图")
}

# ---------------------------------------------------------------------------
# 3. 亚组并排图（Province / Residence / Education / Wealth）
#    版式对齐 LCCI 的 fig_CPI_CTI_subgroups：观测点为实心圆、观测期实线、
#    投影期短虚线、不画区间带、目标线 80、x 轴 2000/2010/2020/2030。
# ---------------------------------------------------------------------------
if (has_cci_model) {
  cma <- readr::read_csv(file.path(OUT_TAB, "cci_projection_model.csv"), show_col_types = FALSE)
  oba <- readr::read_csv(file.path(OUT_TAB, "cci_observed.csv"), show_col_types = FALSE)
  ly  <- max(OBS_YEARS)

  panel_sub <- function(dim, ttl, nc = 1, ylab = NULL) {
    m  <- dplyr::filter(cma, Dimension == dim)
    o  <- dplyr::filter(oba, Dimension == dim, !is.na(CCI))
    mf <- dplyr::filter(m, year <= ly)
    mp <- dplyr::filter(m, year >= ly)
    ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = TARGET * 100, linetype = "dashed",
                          colour = "grey60", linewidth = 0.3) +
      ggplot2::geom_line(data = mf, ggplot2::aes(year, median, colour = group), linewidth = 0.6) +
      ggplot2::geom_line(data = mp, ggplot2::aes(year, median, colour = group),
                         linewidth = 0.6, linetype = "22") +
      ggplot2::geom_point(data = o, ggplot2::aes(year, CCI, colour = group), size = 1.3) +
      ggplot2::geom_vline(xintercept = ly, linetype = "dashed", colour = "grey55", linewidth = 0.28) +
      ggplot2::scale_x_continuous(limits = c(1994, 2032), breaks = c(2000, 2010, 2020, 2030)) +
      ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
      ggplot2::guides(colour = ggplot2::guide_legend(ncol = nc)) +
      ggplot2::labs(x = NULL, y = ylab, title = ttl, colour = NULL) +
      theme_cci(8.5) +
      ggplot2::theme(legend.position = c(0.98, 0.03),
                     legend.justification = c(1, 0),
                     legend.key.size = ggplot2::unit(0.26, "cm"),
                     legend.text = ggplot2::element_text(size = 4.8),
                     legend.title = ggplot2::element_blank(),
                     legend.background = ggplot2::element_rect(
                       fill = grDevices::adjustcolor("white", 0.65), colour = NA),
                     legend.spacing.y = ggplot2::unit(0.01, "cm"),
                     plot.title = ggplot2::element_text(face = "bold", size = 8.5))
  }

  pa <- panel_sub("Province", "(A) Province", nc = 2, ylab = "CCI (%)")
  pb <- panel_sub("Residence", "(B) Residence")
  pc <- panel_sub("Education", "(C) Education")
  pd <- panel_sub("Wealth", "(D) Wealth")
  ps <- cowplot::plot_grid(pa, pb, pc, pd, nrow = 1,
                           rel_widths = c(1.5, 0.75, 0.8, 0.85))
  ggplot2::ggsave(file.path(FIG_SUB, "fig_CCI_subgroups.png"), ps,
                  width = 20, height = 5.6, dpi = 300)
  log_msg(LOG, "亚组并排图已输出：fig_CCI_subgroups.png")
}

# ---------------------------------------------------------------------------
# 4. 自绘图登记进 figure_manifest.csv（复制表只登记复制件，这里补自绘件）
# ---------------------------------------------------------------------------
self <- c(list.files(OUT_FIG, pattern = "^fig_CCI_.*\\.png$", full.names = TRUE),
          list.files(FIG_SUB, pattern = "^fig_CCI_.*\\.png$", full.names = TRUE))
if (length(self)) {
  rel <- ifelse(dirname(self) == FIG_SUB, "subgroups", ".")
  supp <- data.frame(code = "CCI", layer = ifelse(rel == "subgroups", "subgroup-combined", "national"),
                     file = basename(self), rel_dir = rel,
                     source = "self-drawn (04_figures.R / 05_ppcheck.R)", dest = self,
                     copied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                     size_bytes = file.size(self), md5 = unname(tools::md5sum(self)),
                     copy_ok = NA, stringsAsFactors = FALSE)
  manifest <- dplyr::bind_rows(dplyr::filter(manifest, !file %in% supp$file), supp)
  readr::write_csv(manifest, file.path(OUT_TAB, "figure_manifest.csv"))
  log_msg(LOG, "自绘图登记 ", nrow(supp), " 张；manifest 共 ", nrow(manifest), " 行")
}

log_msg(LOG, "==== done 04 ====")
message("04_figures.R done | 复制 ", sum(!is.na(manifest$copy_ok)), " 张；自绘 ",
        sum(is.na(manifest$copy_ok)), " 张")
