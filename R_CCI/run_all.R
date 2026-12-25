# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
# =============================================================================
# run_all.R —— 一条命令跑完一套 CCI（01→06）
#   用法：$env:CCI_SET='main'; Rscript run_all.R
#         $env:CCI_SET='with2023'; Rscript run_all.R
#   只读 LCCI 结果，不重新拟合八项组分。
# =============================================================================
ARGS <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", ARGS[grep("^--file=", ARGS)])
HERE <- if (length(f)) dirname(normalizePath(f)) else getwd()

steps <- c("01_read_lcci.R", "02_composite_cci.R", "03_model_cci.R",
           "04_figures.R", "05_ppcheck.R", "06_export_check.R")
for (s in steps) {
  t0 <- Sys.time()
  message("\n===== ", s, " | set = ", Sys.getenv("CCI_SET", "main"), " =====")
  source(file.path(HERE, s), local = new.env())
  message("----- ", s, " 用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")
}
message("\nALL DONE | set = ", Sys.getenv("CCI_SET", "main"))
