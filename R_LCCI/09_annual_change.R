# Public-release copy for the Mozambique RMNCH coverage/mortality reproducibility package.
# Portable-path edits only; scientific logic is unchanged from the authors' analysis scripts.
## 年变化率（1997 拟合值 -> 2030 投影，33 年几何年均）及 95% CrI
## 只读 models 里现成的 fit_*_National.rds，不重拟合、不改先验
suppressPackageStartupMessages({
  library(brms); library(posterior); library(dplyr); library(readr)
})

REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
BASE <- file.path(OUTPUT_ROOT, "LCCI_projection")
MOD  <- file.path(BASE, "models"); TAB <- file.path(BASE, "tables")

codes <- c("FP1549","FP1519","ANC16","ANC4","ANC8","IPTP","ITN","PMTCT","TT",
           "BCG","POLIO3","DPT3","MEAS","WATER","SANIT","DELIV","SBA","ORS","CARE")
t_of <- function(y) (y - 1997) / 10

res <- lapply(codes, function(k) {
  f  <- readRDS(file.path(MOD, paste0("fit_", k, "_National.rds")))
  nd <- data.frame(grp = "National", year = c(1997, 2030), t = t_of(c(1997, 2030)))
  m  <- posterior_epred(f, newdata = nd, summary = FALSE)   # draws x 2
  g  <- (m[, 2] / m[, 1])^(1/33) - 1
  data.frame(code = k,
             fitted_1997    = 100 * median(m[, 1]),
             projected_2030 = 100 * median(m[, 2]),
             annual         = 100 * median(g),
             lo             = 100 * quantile(g, .025),
             hi             = 100 * quantile(g, .975),
             p_annual_pos   = mean(g > 0))
})

out <- bind_rows(res)
write_csv(out, file.path(TAB, "table1_annual_change_cri.csv"))
print(as.data.frame(out), digits = 2)
cat("\nwritten:", file.path(TAB, "table1_annual_change_cri.csv"), "\n")
