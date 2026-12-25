# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# R_RII/01_rii_sii.R —— RII / SII（财富五分位），口径与 LCCI indicator definitions 完全一致
#
# 估计量（按 RII/SII 标准定义，2026-12 方法学复核后定稿）：
#   ridit      各五分位「加权累积人口份额」的中点：
#                r_k = (sum_{j<k} w_j) + 0.5 * w_k，w_k 为第 k 分位的加权份额
#              （排序依据 V190/HV270 数值码 1–5，1 = Poorest）
#   SII_pp     100 × β（svyglm, gaussian，线性概率模型）；pp 差
#   RII        exp(β)（svyglm, quasipoisson log-link）——率比，主结果
#   RII_logbin exp(β)（svyglm, binomial(log)）——log-binomial，精确率比；
#              不收敛时留空（由 Poisson 近似替代）
#   RII_OR     exp(β)（svyglm, quasibinomial logit）——优势比近似，仅作敏感性
#   RII_adj    exp(β)（quasipoisson log-link + Residence + Education）——调整率比
#   CI         confint.svyglm（Wald，t 临界值，df = 设计自由度 degf）
#
# 指标分子 / 分母：直接复用 LCCI 的构造函数（01_build_indicators.R 第 1–2 节），
#   与 tables/indicator_definitions.xlsx 逐格一致。
#
# 输出：<output>/RII_output/tables/
#   rii_sii_results.csv           主结果（英文列名）
#   rii_coverage_by_wealth.csv    五分位覆盖率 + 各分位 n
#   rii_coverage_validation.csv   与 LCCI 官方观测值逐格对账
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(survey)
})

REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
BASE_MAIN <- file.path(REPO_ROOT, "R_LCCI")
BASE_2023 <- file.path(REPO_ROOT, "R_LCCI_2023")
RII_CONTEXT <- Sys.getenv("RII_CONTEXT", unset = "main")

RII_OUT <- file.path(OUTPUT_ROOT, "RII_output")
if (identical(RII_CONTEXT, "with2023")) {
  source(file.path(BASE_2023, "00_config_2023.R"))
  BUILD <- file.path(BASE_2023, "01_build_2023.R")
  OUT_TAB2 <- file.path(RII_OUT, "tables_with2023")
  OUT_LOG2 <- file.path(RII_OUT, "logs")
  LOG <- "01_rii_sii_2023.log"
} else {
  source(file.path(BASE_MAIN, "00_config.R"))
  BUILD <- file.path(BASE_MAIN, "01_build_indicators.R")
  OUT_TAB2 <- file.path(RII_OUT, "tables")
  OUT_LOG2 <- file.path(RII_OUT, "logs")
  LOG <- "01_rii_sii.log"
}
for (d in c(RII_OUT, OUT_TAB2, OUT_LOG2)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# 只加载 01 的"读取 + 分组 + 构造函数"（第 1–2 节），跳过其主循环；
# 顶层的 source(00_config*.R) 要剔除（配置已在本脚本开头加载过）。
src <- readLines(BUILD, warn = FALSE, encoding = "UTF-8")
i3  <- grep("^# 3\\. ", src)
if (!length(i3)) stop("找不到第 3 节标题，无法只加载构造函数")
cut <- src[seq_len(i3[1] - 1)]
cut <- cut[!grepl("^\\s*source\\(", cut)]
eval(parse(text = cut, encoding = "UTF-8"), envir = globalenv())
for (fn in c("make_groups", "mk", "bin", "build_fp", "build_anc", "build_iptp_tt",
             "build_itn", "build_vacc", "build_wash", "build_delivery", "build_childcare"))
  if (!exists(fn, mode = "function")) stop("构造函数缺失：", fn)

add_wealth_from_hr <- function(df, hr) {
  if (is.null(df) || is.null(hr) || !"HV270" %in% names(hr)) return(df)
  if ("V190" %in% names(df) && any(!is.na(num(df, "V190")))) return(df)
  if (!all(c("V001", "V002") %in% names(df)) || !all(c("HV001", "HV002") %in% names(hr)))
    return(df)
  m <- hr[, c("HV001", "HV002", "HV270")]; names(m) <- c("V001", "V002", "HV270")
  dplyr::left_join(df, m, by = c("V001", "V002"))
}

cat(sprintf("\n[RII] years = %s | OUT = %s\n", paste(DATA_YEARS, collapse = "/"), RII_OUT))

# ---------------------------------------------------------------------------
# 1. 工具：加权率、加权累积中点秩
# ---------------------------------------------------------------------------
wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (!sum(ok)) return(NA_real_)
  100 * sum(w[ok] * x[ok]) / sum(w[ok])
}

# ridit：r_k = 之前所有分位的份额之和 + 本分位份额的一半
make_ridit <- function(grp, w) {
  ok <- !is.na(grp) & !is.na(w); out <- rep(NA_real_, length(grp))
  if (!sum(ok)) return(out)
  g <- grp[ok]; ww <- w[ok]
  sh <- tapply(ww, g, sum) / sum(ww); sh <- sh[order(as.numeric(names(sh)))]
  before <- c(0, cumsum(sh))[seq_along(sh)]
  out[ok] <- (before + 0.5 * sh)[match(as.character(g), names(sh))]
  as.numeric(out)
}

# ---------------------------------------------------------------------------
# 2. 单轮读取 + 构造（与 01 主循环等价）
# ---------------------------------------------------------------------------
prep_year <- function(yr) {
  f_ir <- find_recode_files(yr, "IR"); f_br <- find_recode_files(yr, "BR")
  f_kr <- find_recode_files(yr, "KR"); f_hr <- find_recode_files(yr, "HR")
  ir <- norm_names(read_recode(f_ir)); br <- norm_names(read_recode(f_br))
  kr <- norm_names(read_recode(f_kr)); hr <- norm_names(read_recode(f_hr))
  ir <- add_wealth_from_hr(ir, hr); br <- add_wealth_from_hr(br, hr)
  kr <- add_wealth_from_hr(kr, hr)
  bs <- if (!is.null(br)) list(dat = br, is_br = TRUE) else list(dat = ir, is_br = FALSE)
  idx <- list()
  idx <- c(idx, build_fp(ir, yr))
  idx <- c(idx, build_anc(bs$dat, bs$is_br, yr))
  idx <- c(idx, build_iptp_tt(bs$dat, bs$is_br, yr))
  idx <- c(idx, build_itn(ir, yr))
  idx <- c(idx, build_vacc(kr, yr))
  idx <- c(idx, build_wash(hr, yr))
  idx <- c(idx, build_delivery(bs$dat, bs$is_br, yr))
  idx <- c(idx, build_childcare(kr, yr))
  idx
}

# ---------------------------------------------------------------------------
# 3. 单格：覆盖率 + SII + RII（率比 / log-binomial / OR）+ 调整 RII
# ---------------------------------------------------------------------------
ALL <- list(); QTB <- list()

empty_row <- function(label, yr, n, cov, note = NA_character_) {
  data.table(indicator = label, year = yr, n = n, n_rank = NA_integer_,
             coverage_pct = cov,
             SII_pp = NA_real_, SII_lo = NA_real_, SII_hi = NA_real_,
             RII = NA_real_, RII_lo = NA_real_, RII_hi = NA_real_,
             RII_logbin = NA_real_, RII_logbin_lo = NA_real_, RII_logbin_hi = NA_real_,
             RII_OR = NA_real_, RII_OR_lo = NA_real_, RII_OR_hi = NA_real_,
             RII_adj = NA_real_, RII_adj_lo = NA_real_, RII_adj_hi = NA_real_,
             gap_Q5Q1_pp = NA_real_, design_df = NA_real_,
             rank_scale = NA_character_, flag = NA_character_, note = note)
}

fit_one <- function(d, label, yr) {
  n  <- nrow(d)
  cv <- round(wmean(d$ind, d$W), 1)
  if (n < MIN_N_CELL)
    return(empty_row(label, yr, n, cv, sprintf("n < %d: not estimated", MIN_N_CELL)))
  if (all(is.na(d$Wealth)))
    return(empty_row(label, yr, n, cv, "no wealth index in this round: coverage only"))

  dr <- d[!is.na(rank)]
  nr <- nrow(dr)
  if (nr < MIN_N_CELL) return(empty_row(label, yr, n, cv, "ranked n < 30: not estimated"))
  if (length(unique(dr$ind)) < 2) return(empty_row(label, yr, n, cv, "no variation"))

  des <- tryCatch(svydesign(ids = ~PSU, strata = ~STRATA, weights = ~W,
                            nest = TRUE, data = dr), error = function(e) NULL)
  if (is.null(des)) return(empty_row(label, yr, n, cv, "svydesign failed"))

  g <- function(expr) tryCatch(expr, error = function(e) rep(NA_real_, 3))
  est3 <- function(fam) g({
    m <- suppressWarnings(svyglm(ind ~ rank, design = des, family = fam))
    b <- coef(m)[["rank"]]; ci <- suppressMessages(confint(m, "rank"))
    exp(c(b, ci[1], ci[2]))
  })

  v_sii <- g({
    m <- svyglm(ind ~ rank, design = des, family = gaussian())
    b <- coef(m)[["rank"]]; ci <- suppressMessages(confint(m, "rank"))
    100 * c(b, ci[1], ci[2])
  })
  v_rr  <- est3(quasipoisson("log"))              # 主结果：率比
  v_lb  <- g({                                    # log-binomial：精确率比
    m <- suppressWarnings(svyglm(ind ~ rank, design = des, family = binomial("log")))
    if (!isTRUE(m$converged)) stop("not converged")
    b <- coef(m)[["rank"]]; ci <- suppressMessages(confint(m, "rank"))
    exp(c(b, ci[1], ci[2]))
  })
  v_or  <- est3(quasibinomial("logit"))           # 优势比近似，仅作敏感性

  # 调整模型：Residence + Education（HR 类指标无 HV106，只调 Residence）
  adj <- character(0)
  if (length(unique(stats::na.omit(as.character(dr$Residence)))) >= 2) adj <- c(adj, "Residence")
  if (length(unique(stats::na.omit(as.character(dr$Education)))) >= 2 &&
      mean(is.na(dr$Education)) < 0.05) adj <- c(adj, "Education")
  v_adj <- c(NA_real_, NA_real_, NA_real_)
  if (length(adj)) {
    f <- stats::as.formula(paste("ind ~ rank +", paste(adj, collapse = " + ")))
    v_adj <- g({
      m <- suppressWarnings(svyglm(f, design = des, family = quasipoisson("log")))
      b <- coef(m)[["rank"]]; ci <- suppressMessages(confint(m, "rank"))
      exp(c(b, ci[1], ci[2]))
    })
  }

  # 实测 Q5−Q1 差（模型无关），用于核对 SII 的尺度
  wq <- as.integer(dr$Wealth)
  q1 <- wmean(dr$ind[wq == 1], dr$W[wq == 1])
  q5 <- wmean(dr$ind[wq == 5], dr$W[wq == 5])

  rk <- sort(unique(stats::na.omit(round(dr$rank, 4))))
  out <- empty_row(label, yr, n, cv)
  out[, `:=`(n_rank = nr,
             SII_pp = round(v_sii[1], 2), SII_lo = round(v_sii[2], 2), SII_hi = round(v_sii[3], 2),
             RII = round(v_rr[1], 3), RII_lo = round(v_rr[2], 3), RII_hi = round(v_rr[3], 3),
             RII_logbin = round(v_lb[1], 3), RII_logbin_lo = round(v_lb[2], 3),
             RII_logbin_hi = round(v_lb[3], 3),
             RII_OR = round(v_or[1], 3), RII_OR_lo = round(v_or[2], 3), RII_OR_hi = round(v_or[3], 3),
             RII_adj = round(v_adj[1], 3), RII_adj_lo = round(v_adj[2], 3),
             RII_adj_hi = round(v_adj[3], 3),
             gap_Q5Q1_pp = round(q5 - q1, 1), design_df = as.numeric(survey::degf(des)),
             rank_scale = if (length(rk) == 5) paste(sprintf("%.3f", rk), collapse = "/") else NA_character_,
             note = if (is.na(v_rr[1])) "Poisson model not estimable" else NA_character_)]
  out
}

add_ind <- function(dat, label, yr) {
  if (is.null(dat) || !nrow(dat)) return(invisible(NULL))
  d <- as.data.table(dat)
  d <- d[!is.na(ind) & !is.na(W) & W > 0]
  if (!nrow(d)) return(invisible(NULL))
  d[, rank := make_ridit(as.integer(Wealth), W)]

  ALL[[length(ALL) + 1]] <<- fit_one(d, label, yr)
  i <- length(ALL)

  if (any(!is.na(d$Wealth))) {
    wq <- as.integer(d$Wealth)
    qs <- vapply(1:5, function(k) {
      j <- which(wq == k); if (length(j)) round(wmean(d$ind[j], d$W[j]), 1) else NA_real_
    }, numeric(1))
    qn <- vapply(1:5, function(k) sum(wq == k, na.rm = TRUE), integer(1))
    QTB[[length(QTB) + 1]] <<- data.table(indicator = label, year = yr,
      Q1 = qs[1], Q2 = qs[2], Q3 = qs[3], Q4 = qs[4], Q5 = qs[5],
      N1 = qn[1], N2 = qn[2], N3 = qn[3], N4 = qn[4], N5 = qn[5])

    # 标记规则（不排除，只标记）：任一分位 n < 30，或任一分位率 <1% / >99%
    fl <- character(0)
    if (any(qn < 30)) fl <- c(fl, "small quintile cell (n<30)")
    if (any(qs < 1 | qs > 99, na.rm = TRUE)) fl <- c(fl, "extreme quintile rate (<1% or >99%)")
    if (length(fl)) set(ALL[[i]], 1L, "flag", paste(fl, collapse = "; "))
  }
  cat(sprintf("  %-8s %d  n=%-6d cov=%5.1f%%  RII=%s\n", label, yr, nrow(d),
              wmean(d$ind, d$W),
              if (is.na(ALL[[i]]$RII)) "   —" else formatC(ALL[[i]]$RII, format = "f", digits = 3)))
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# 4. 主循环
# ---------------------------------------------------------------------------
for (yr in DATA_YEARS) {
  cat("\n==================== ", yr, " ====================\n", sep = "")
  idx <- tryCatch(prep_year(yr), error = function(e) {
    cat("  read failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(idx)) next
  for (code in names(idx)) add_ind(idx[[code]], code, yr)
}

# PMTCT：DHS 报告外部值，无微数据 → 只登记覆盖率
for (i in seq_len(nrow(PMTCT_EXTERNAL))) {
  yr <- PMTCT_EXTERNAL$year[i]
  if (!yr %in% DATA_YEARS) next
  ALL[[length(ALL) + 1]] <- empty_row("PMTCT", yr, NA_integer_,
    as.numeric(PMTCT_EXTERNAL$est[i]), "DHS report value (Fig 13.4); no microdata, RII not computed")
}

RES <- rbindlist(ALL, fill = TRUE)
RES[, indicator := factor(indicator, levels = IND_CODES)]
setorder(RES, indicator, year)
RES[, indicator := as.character(indicator)]

QT <- rbindlist(QTB, fill = TRUE)
QT[, indicator := factor(indicator, levels = IND_CODES)]
setorder(QT, indicator, year)
QT[, indicator := as.character(indicator)]

fwrite(RES, file.path(OUT_TAB2, "rii_sii_results.csv"))
fwrite(QT,  file.path(OUT_TAB2, "rii_coverage_by_wealth.csv"))

# ---------------------------------------------------------------------------
# 5. 与 01 缓存（LCCI 官方观测值）对账
# ---------------------------------------------------------------------------
ref_f <- file.path(CACHE, "indicator_observed_long.csv")
if (file.exists(ref_f)) {
  ref <- fread(ref_f)[Dimension == "National",
                      .(indicator = as.character(code), year, ref_est = est, ref_n = n)]
  val <- merge(RES[, .(indicator, year, n, coverage_pct)], ref,
               by = c("indicator", "year"), all.x = TRUE)
  val[, `:=`(diff_pp = round(coverage_pct - ref_est, 2), diff_n = n - ref_n)]
  val[, status := ifelse(indicator == "PMTCT", "external",
                 ifelse(is.na(ref_est), "no reference",
                 ifelse(!is.na(diff_pp) & abs(diff_pp) <= 0.05 &
                          !is.na(diff_n) & diff_n == 0, "pass", "CHECK")))]
  setorder(val, indicator, year)
  fwrite(val, file.path(OUT_TAB2, "rii_coverage_validation.csv"))
  cat("\n[validation] ", paste(capture.output(print(val[, .N, by = status])), collapse = "\n"), "\n")
}

cat("\n================ RII / SII ================\n")
print(RES[, .(indicator, year, n, coverage_pct, SII_pp, gap_Q5Q1_pp,
              RII, RII_lo, RII_hi, RII_logbin, RII_OR, RII_adj, design_df, flag)],
      nrows = 200)
message("R_RII/01_rii_sii.R done -> ", OUT_TAB2)
