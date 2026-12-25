# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# 01_build_2023.R  —— 微数据 → 19 个 LCCI 指标的观测覆盖率（含 2022–23 轮）
#
# 口径：1997/2003/2011/2015/2018 + 2022–23（phase 82），与主分析 01 逐行对齐，
#       差异仅在按轮次切换的参数（见 00_config_2023.R §3–§4）：
#         * 2023 的 HV201/HV205 码表（51–54 计入改善，剔除 HV225=1）
#         * 产科模块窗口 2023 = B19 ≤ 35；儿童年龄 2023 用 B19
#         * PMTCT 追加 2023 = 62%（仅全国）
#
# 产出（写入 OUT/cache 与 OUT/tables）：
#   cache/indicator_observed_long.csv   指标 × 层级 × 组 × 年份 的加权覆盖率（含 se / n）
#   tables/availability_matrix.csv      指标 × 年份 的可得性矩阵（全国，含原因）
#   tables/trigger_check.csv            触发码/变量取值的核对表
#
# 规则：某轮该指标不可构造 → 该年不出数，不插补；单一格有效样本 < MIN_N_CELL 不出数。
# =============================================================================

source("R_LCCI_2023/00_config_2023.R")
LOG <- "01_build_2023.log"

# ---------------------------------------------------------------------------
# 1. 通用读取与分组（与主分析一致）
# ---------------------------------------------------------------------------
norm_names <- function(df) {
  if (is.null(df)) return(NULL)
  nm  <- toupper(names(df))
  low <- tolower(nm)
  hit <- low %in% names(LOWER_HR_MAP)
  nm[hit] <- unname(LOWER_HR_MAP[low[hit]])
  names(df) <- nm
  df
}

get_var <- function(df, cands) {
  for (v in cands) if (v %in% names(df)) return(df[[v]])
  rep(NA, nrow(df))
}

make_groups <- function(df) {
  prov_raw <- get_var(df, c("V024", "HV024"))
  prov_lab <- if (inherits(prov_raw, "haven_labelled")) haven::as_factor(prov_raw) else prov_raw
  data.frame(
    Province  = factor(prov_name(prov_lab), levels = PROVINCES),
    Residence = res_label(as.numeric(get_var(df, c("V025", "HV025")))),
    Education = edu_label(as.numeric(get_var(df, c("V106", "HV106")))),
    Wealth    = wq_label(as.numeric(get_var(df, c("V190", "HV270")))),
    PSU       = as.numeric(get_var(df, c("V021", "HV021"))),
    STRATA    = as.numeric(get_var(df, c("V022", "HV022"))),
    W         = as.numeric(get_var(df, c("V005", "HV005"))) / 1e6,
    stringsAsFactors = FALSE)
}

# 儿童年龄：2023 用 B19（HW1 只覆盖测量过的 4028 名儿童）；其余轮次用 HW1，
# 若 HW1 整列缺失再回退 B19。
child_age <- function(df, year) {
  if (identical(as.integer(year), 2023L) && "B19" %in% names(df)) return(num(df, "B19"))
  a <- num(df, "HW1")
  if (all(is.na(a))) a <- num(df, "B19")
  a
}

# 最近一次活产的样本索引：BR 用 BIDX/B19；IR（2018）用 V008-B3 反推月龄。
# 出生窗口按轮次取：2023 = 35 个月，其余 60 个月。
last_birth_index <- function(df, is_br, year) {
  max_months <- birth_window(year)
  if (is_br) {
    b19 <- num(df, "B19")
    if (all(is.na(b19))) b19 <- num(df, "V008") - num(df, "B3")
    bidx <- if ("BIDX" %in% names(df)) num(df, "BIDX") else rep(1, nrow(df))
    keep <- !is.na(b19) & b19 <= max_months & (is.na(bidx) | bidx == 1)
  } else {
    b19  <- num(df, "V008") - num(df, "B3")
    keep <- !is.na(b19) & b19 >= 0 & b19 <= max_months
  }
  list(keep = keep, b19 = b19)
}

# ---------------------------------------------------------------------------
# 2. 指标构造函数
# ---------------------------------------------------------------------------
mk <- function(g, keep, ind) {
  if (!any(keep, na.rm = TRUE)) return(NULL)
  k <- which(keep)
  out <- g[k, , drop = FALSE]
  out$ind <- as.integer(ind[k])
  out$ind[is.na(out$ind)] <- NA_integer_
  out
}

bin <- function(x, cond) {
  out <- as.integer(cond)
  out[is.na(x)] <- NA_integer_
  out
}

build_fp <- function(ir, year) {
  # 口径（2026-12 定稿，方案 2）：分母 = 有避孕需求的 15–49 岁女性 V626 ∈ {1,2,3,4}，
  # 分子 = 现代方法 V313 == 3；不额外加 V502/V605 条件（那会变成在婚可孕现用率）。
  if (is.null(ir) || !all(c("V313", "V626", "V012") %in% names(ir))) return(list())
  g    <- make_groups(ir)
  age  <- num(ir, "V012")
  base <- !is.na(age) & age >= 15 & age <= 49 & num(ir, "V626") %in% c(1, 2, 3, 4)
  modern <- bin(num(ir, "V313"), num(ir, "V313") == 3)
  list(FP1549 = mk(g, base, modern),
       FP1519 = mk(g, base & age <= 19, modern))
}

build_anc <- function(dat, is_br, year) {
  if (is.null(dat)) return(list())
  lb <- last_birth_index(dat, is_br, year)
  g  <- make_groups(dat)
  m13 <- num(dat, "M13"); m14 <- num(dat, "M14")
  # 分母固定为窗口内全部活产：没做产检者 M13/M14 跳答缺失，缺失视为"未覆盖"；
  # 2023 的窗口是 B19 ≤ 35（36–60 月龄根本没有该模块）
  anc16 <- if (all(is.na(m13))) NULL else {
    z <- as.integer(m13 %in% 0:3); z[is.na(m13)] <- 0L; mk(g, lb$keep, z)
  }
  # M14 的 98 = "不知道"，不能算作 ≥4/≥8 次；20 = "20 次及以上"仍算。
  # 98 留在分母里按未覆盖处理（与缺失同规则），否则 2023 会虚高约 3–4 pp。
  anc4 <- if (all(is.na(m14))) NULL else {
    z <- as.integer(m14 >= 4 & m14 <= 20); z[is.na(m14)] <- 0L; mk(g, lb$keep, z)
  }
  anc8 <- if (all(is.na(m14))) NULL else {
    z <- as.integer(m14 >= 8 & m14 <= 20); z[is.na(m14)] <- 0L; mk(g, lb$keep, z)
  }
  list(ANC16 = anc16, ANC4 = anc4, ANC8 = anc8)
}

build_iptp_tt <- function(dat, is_br, year) {
  if (is.null(dat)) return(list())
  lb <- last_birth_index(dat, is_br, year)
  g  <- make_groups(dat)
  ml1 <- num(dat, "ML1"); m1 <- num(dat, "M1")
  iptp <- if (all(is.na(ml1))) NULL else mk(g, lb$keep, as.integer(ml1 %in% 1:20))
  tt <- if (all(is.na(m1))) NULL else {
    # M1 的 8 = "不知道剂次"，不能算作 ≥2 剂（7 = 7 剂及以上，仍算）
    z <- as.integer(m1 >= 2 & m1 <= 7); z[is.na(m1)] <- 0L; mk(g, lb$keep, z)
  }
  list(IPTP = iptp, TT = tt)
}

build_itn <- function(ir, year) {
  if (is.null(ir) || !ITN_PROXY_VAR %in% names(ir)) return(list())
  g  <- make_groups(ir)
  v  <- num(ir, ITN_PROXY_VAR)
  age <- num(ir, "V012")
  keep <- !is.na(v) & !is.na(age) & age >= 15 & age <= 49
  list(ITN = mk(g, keep, as.integer(v %in% ITN_PROXY_CODES)))
}

build_vacc <- function(kr, year) {
  if (is.null(kr)) return(list())
  g    <- make_groups(kr)
  age  <- child_age(kr, year)
  out  <- list()
  spec <- list(BCG = "H2", POLIO3 = "H8", DPT3 = "H7", MEAS = "H9")
  for (nm in names(spec)) {
    v <- spec[[nm]]
    if (!v %in% names(kr)) next
    w <- AGE_WINDOW[[nm]]
    keep <- !is.na(age) & age >= w[1] & age <= w[2]
    # 已接种 = 1（卡上有接种日期）、2（母亲回忆）、3（卡上标记）；8（不知道）与缺失不计
    out[[nm]] <- mk(g, keep, bin(num(kr, v), num(kr, v) %in% VACC_DONE_CODES))
  }
  out
}

build_wash <- function(hr, year) {
  if (is.null(hr)) return(list())
  key <- as.character(year)
  g <- make_groups(hr)
  out <- list()
  wt <- if (key %in% names(WATER_IMPROVED_BY_YEAR)) WATER_IMPROVED_BY_YEAR[[key]] else numeric(0)
  st <- if (key %in% names(SANIT_IMPROVED_BY_YEAR)) SANIT_IMPROVED_BY_YEAR[[key]] else numeric(0)
  if ("HV201" %in% names(hr) && length(wt)) {
    w <- num(hr, "HV201")
    out$WATER <- mk(g, !is.na(w), as.integer(w %in% wt))
  }
  if ("HV205" %in% names(hr) && length(st)) {
    s <- num(hr, "HV205")
    # HV225 只对"有设施"的户提问 → 缺失按"非共用"处理，避免把无设施户整批排除
    shared <- if (shared_available(year) && "HV225" %in% names(hr))
      num(hr, "HV225") else rep(0, nrow(hr))
    ok <- s %in% st & (is.na(shared) | shared == 0)
    out$SANIT <- mk(g, !is.na(s), as.integer(ok))
  }
  out
}

build_delivery <- function(dat, is_br, year) {
  if (is.null(dat)) return(list())
  lb <- last_birth_index(dat, is_br, year)
  g  <- make_groups(dat)
  m15  <- num(dat, "M15")
  m3a  <- num(dat, "M3A"); m3b <- num(dat, "M3B"); m3c <- num(dat, "M3C")
  know <- !is.na(m3a) | !is.na(m3b) | !is.na(m3c)
  sba  <- ifelse(know, as.integer((m3a %in% 1) | (m3b %in% 1) | (m3c %in% 1)), NA_integer_)
  list(DELIV = mk(g, lb$keep, bin(m15, m15 %in% 21:36)),
       SBA   = mk(g, lb$keep, sba))
}

build_childcare <- function(kr, year) {
  if (is.null(kr)) return(list())
  g   <- make_groups(kr)
  age <- child_age(kr, year)
  out <- list()
  if (all(c("H11", "H13") %in% names(kr))) {
    keep <- !is.na(age) & age <= 59 & num(kr, "H11") %in% ORS_TRIG_H11
    out$ORS <- mk(g, keep, bin(num(kr, "H13"), num(kr, "H13") == ORS_VAL_H13))
  }
  if (all(c("H22", "H31", "H32Z") %in% names(kr))) {
    trig <- (!is.na(num(kr, "H22")) & num(kr, "H22") == CARE_TRIG_H22) |
            (!is.na(num(kr, "H31")) & num(kr, "H31") == CARE_TRIG_H31)
    keep <- !is.na(age) & age <= 59 & trig
    out$CARE <- mk(g, keep, bin(num(kr, "H32Z"), num(kr, "H32Z") == CARE_VAL_H32Z))
  }
  out
}

# ---------------------------------------------------------------------------
# 3. 单轮 × 单指标 → 各层级加权覆盖率
# ---------------------------------------------------------------------------
agg_one <- function(dat, year, code) {
  if (is.null(dat) || !nrow(dat)) return(NULL)
  n_in <- nrow(dat)
  dat <- dat[!is.na(dat$W) & dat$W > 0 & !is.na(dat$ind), , drop = FALSE]
  log_msg(LOG, sprintf("    agg %s %d：输入 %d → 有效 %d", code, year, n_in, nrow(dat)))
  if (nrow(dat) < MIN_N_CELL) return(NULL)

  des <- try(survey::svydesign(ids = ~PSU, strata = ~STRATA, weights = ~W,
                               nest = TRUE, data = dat), silent = TRUE)
  if (inherits(des, "try-error")) {
    log_msg(LOG, sprintf("    agg %s %d：svydesign 失败 %s", code, year,
                         as.character(des))); return(NULL)
  }

  res <- list()
  est <- try(survey::svymean(~ind, des, na.rm = TRUE), silent = TRUE)
  if (!inherits(est, "try-error"))
    res$National <- data.frame(Dimension = "National", group = "National", year = year,
                               code = code, est = as.numeric(coef(est)) * 100,
                               se = as.numeric(survey::SE(est)) * 100,
                               num1 = sum(dat$ind == 1, na.rm = TRUE),
                               n = nrow(dat))
  else
    log_msg(LOG, sprintf("    agg %s %d：National svymean 失败 %s", code, year,
                         as.character(est)))

  for (dn in setdiff(LEVELS_ALL, "National")) {
    dd <- dat[!is.na(dat[[dn]]), , drop = FALSE]
    if (nrow(dd) < MIN_N_CELL) next
    des2 <- try(survey::svydesign(ids = ~PSU, strata = ~STRATA, weights = ~W,
                                  nest = TRUE, data = dd), silent = TRUE)
    if (inherits(des2, "try-error")) next
    by <- try(survey::svyby(~ind, stats::as.formula(paste0("~", dn)), des2,
                            survey::svymean, na.rm = TRUE, keep.var = TRUE), silent = TRUE)
    if (inherits(by, "try-error")) next
    ns <- as.data.frame(table(dd[[dn]]))
    n1 <- tapply(dd$ind, dd[[dn]], function(z) sum(z == 1, na.rm = TRUE))
    res[[dn]] <- data.frame(Dimension = dn, group = as.character(by[[dn]]), year = year,
                            code = code, est = as.numeric(by[["ind"]]) * 100,
                            se = as.numeric(survey::SE(by)) * 100,
                            num1 = as.integer(n1[as.character(by[[dn]])]),
                            n = ns$Freq[match(as.character(by[[dn]]), ns$Var1)])
  }
  out <- dplyr::bind_rows(res)
  if (!nrow(out)) log_msg(LOG, sprintf("    agg %s %d：结果为空（各层均未产出）", code, year))
  out
}

# ---------------------------------------------------------------------------
# 4. 主循环（六轮）
# ---------------------------------------------------------------------------
add_wealth_from_hr <- function(df, hr) {
  if (is.null(df) || is.null(hr) || !"HV270" %in% names(hr)) return(df)
  if ("V190" %in% names(df) && any(!is.na(num(df, "V190")))) return(df)
  if (!all(c("V001", "V002") %in% names(df)) || !all(c("HV001", "HV002") %in% names(hr)))
    return(df)
  m <- hr[, c("HV001", "HV002", "HV270")]; names(m) <- c("V001", "V002", "HV270")
  dplyr::left_join(df, m, by = c("V001", "V002"))
}

trig_rows <- list()
all_long  <- list()

for (i in seq_len(nrow(SURVEYS))) {
  yr <- SURVEYS$year[i]; rt <- SURVEYS$round_type[i]
  f_ir <- find_recode_files(yr, "IR"); f_br <- find_recode_files(yr, "BR")
  f_kr <- find_recode_files(yr, "KR"); f_hr <- find_recode_files(yr, "HR")
  log_msg(LOG, sprintf("=== %d (%s) IR=%s BR=%s KR=%s HR=%s | 出生窗口=%d 月 | 儿童年龄=%s",
                       yr, rt,
                       ifelse(length(f_ir), basename(f_ir[1]), "-"),
                       ifelse(length(f_br), basename(f_br[1]), "-"),
                       ifelse(length(f_kr), basename(f_kr[1]), "-"),
                       ifelse(length(f_hr), basename(f_hr[1]), "-"),
                       birth_window(yr),
                       ifelse(identical(as.integer(yr), 2023L), AGE_VAR_2023,
                              "HW1(缺则B19)")))

  ir <- norm_names(read_recode(f_ir)); br <- norm_names(read_recode(f_br))
  kr <- norm_names(read_recode(f_kr)); hr <- norm_names(read_recode(f_hr))
  ir <- add_wealth_from_hr(ir, hr); br <- add_wealth_from_hr(br, hr)
  kr <- add_wealth_from_hr(kr, hr)

  # 2023 与 2018 以外的轮次都有 BR；2018 无 BR → 退回 IR
  birth_src <- if (!is.null(br)) list(dat = br, is_br = TRUE) else list(dat = ir, is_br = FALSE)

  idx <- list()
  idx <- c(idx, build_fp(ir, yr))
  idx <- c(idx, build_anc(birth_src$dat, birth_src$is_br, yr))
  idx <- c(idx, build_iptp_tt(birth_src$dat, birth_src$is_br, yr))
  idx <- c(idx, build_itn(ir, yr))
  idx <- c(idx, build_vacc(kr, yr))
  idx <- c(idx, build_wash(hr, yr))
  idx <- c(idx, build_delivery(birth_src$dat, birth_src$is_br, yr))
  idx <- c(idx, build_childcare(kr, yr))

  if (CHECK_TRIGGERS) {
    tb <- function(df, v) {
      if (is.null(df) || !v %in% names(df)) return(NA_character_)
      x <- table(num(df, v), useNA = "no")
      paste0(v, "=", paste(names(x), x, sep = ":", collapse = ";"))
    }
    trig_rows[[as.character(yr)]] <- tibble(
      year = yr,
      H11 = tb(kr, "H11"), H13 = tb(kr, "H13"),
      ML101 = tb(ir, "ML101"),
      HV201 = tb(hr, "HV201"), HV205 = tb(hr, "HV205"), HV225 = tb(hr, "HV225"),
      M34 = tb(birth_src$dat, "M34"), M1 = tb(birth_src$dat, "M1"),
      M13 = tb(birth_src$dat, "M13"), M14 = tb(birth_src$dat, "M14"),
      M15 = tb(birth_src$dat, "M15"))
  }

  for (code in names(idx)) {
    d0 <- idx[[code]]
    if (is.null(d0)) {
      log_msg(LOG, sprintf("  [%s %d] builder=NULL（变量缺失或 keep 全 FALSE）", code, yr)); next
    }
    log_msg(LOG, sprintf("  [%s %d] 构造 %d 行；ind 非缺失 %d 行；W 有效 %d 行",
                         code, yr, nrow(d0), sum(!is.na(d0$ind)),
                         sum(!is.na(d0$W) & d0$W > 0)))
    a <- agg_one(idx[[code]], yr, code)
    if (is.null(a)) { log_msg(LOG, sprintf("skip %s %d：不可构造或样本不足", code, yr)); next }
    all_long[[length(all_long) + 1]] <- a
  }
}

observed <- dplyr::bind_rows(all_long)

# PMTCT：外部来源，只有全国；只保留本次口径内的年份（含 2023 = 62）
pm <- PMTCT_EXTERNAL %>%
  dplyr::filter(year %in% DATA_YEARS) %>%
  dplyr::transmute(Dimension = "National", group = "National", year,
                   code = "PMTCT", est = as.numeric(est), se = NA_real_,
                   num1 = NA_integer_, n = NA_integer_)
observed <- dplyr::bind_rows(observed, pm) %>%
  dplyr::mutate(code = factor(code, levels = IND_CODES),
                Dimension = factor(Dimension, levels = LEVELS_ALL)) %>%
  dplyr::arrange(code, Dimension, group, year)

readr::write_csv(observed, file.path(CACHE, "indicator_observed_long.csv"))
if (length(trig_rows)) readr::write_csv(dplyr::bind_rows(trig_rows),
                                        file.path(OUT_TAB, "trigger_check.csv"))

# ---------------------------------------------------------------------------
# 5. 可得性矩阵（全国）
# ---------------------------------------------------------------------------
avail <- tidyr::expand_grid(code = IND_CODES, year = DATA_YEARS) %>%
  dplyr::left_join(
    observed %>% dplyr::filter(Dimension == "National") %>%
      dplyr::group_by(code, year) %>%
      dplyr::summarise(est = max(est, na.rm = TRUE), n = max(n, na.rm = TRUE), .groups = "drop"),
    by = c("code", "year")) %>%
  dplyr::mutate(available = !is.na(est) & ((!is.na(n) & n >= MIN_N_CELL) | code == "PMTCT"),
                available = tidyr::replace_na(available, FALSE),
                reason = dplyr::case_when(
                  available ~ "纳入",
                  code == "PMTCT" & year == 1997 ~ "1997 无 HIV 模块",
                  TRUE ~ "该轮未采集/变量不存在"))
readr::write_csv(avail, file.path(OUT_TAB, "availability_matrix.csv"))

for (cc in IND_CODES) {
  ys <- avail$year[avail$code == cc & avail$available]
  log_msg(LOG, sprintf("%-7s 可得年份: %s", cc,
                       ifelse(length(ys), paste(ys, collapse = "/"), "无")))
}
if (nrow(dplyr::filter(avail, available)) == 0)
  warning("所有指标都不可得，请检查数据路径与变量名")

# 逐格核对用的 Excel（率/标准误/分子/分母，各层级一张表 + 年份衔接核对）
xlsx_path <- file.path(OUT_TAB, "indicator_observed.xlsx")
export_observed_xlsx(observed, xlsx_path)
log_msg(LOG, "导出 Excel:", xlsx_path)

log_msg(LOG, sprintf("轮次=%s | 合成观测年=%s | 投影年=%d-%d",
                     paste(DATA_YEARS, collapse = "/"),
                     paste(COMPOSITE_YEARS, collapse = "/"), PROJ_START, PROJ_END))
message("01_build_2023.R done -> ", CACHE)
