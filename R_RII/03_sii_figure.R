# Public-release reconstruction of the SII-by-survey-round figure from the
# final RII/SII result table produced by R_RII/01_rii_sii.R.
# Run from repository root after 01_rii_sii.R and 02_rii_export.R.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

REPO_ROOT <- normalizePath(Sys.getenv("MOZ_RMNH_REPO_ROOT", unset = getwd()), mustWork = FALSE)
OUTPUT_ROOT <- Sys.getenv("MOZ_RMNH_OUTPUT_ROOT", unset = file.path(REPO_ROOT, "output"))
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

res <- fread(file.path(OUT_TAB2, "rii_sii_results.csv"))
ind_codes <- c("FP1549", "FP1519", "ANC16", "ANC4", "ANC8", "IPTP", "ITN", "PMTCT",
               "TT", "BCG", "POLIO3", "DPT3", "MEAS", "WATER", "SANIT", "DELIV",
               "SBA", "ORS", "CARE")
labels <- c(FP1549 = "FP satisfied (15-49)", FP1519 = "FP satisfied (15-19)",
            ANC16 = "ANC before 16 wk", ANC4 = "ANC 4+ visits", ANC8 = "ANC 8+ visits",
            IPTP = "IPTp 1+ dose", ITN = "ITN use", PMTCT = "HIV test in ANC",
            TT = "Tetanus 2+ doses", BCG = "BCG", POLIO3 = "Polio 3", DPT3 = "DPT3",
            MEAS = "Measles", WATER = "Basic water", SANIT = "Basic sanitation",
            DELIV = "Institutional delivery", SBA = "Skilled birth attendance",
            ORS = "ORS for diarrhoea", CARE = "Care seeking")
res[, ind_lab := factor(labels[indicator], levels = labels[ind_codes])]

has2023 <- any(!is.na(res$SII_pp) & res$year >= 2023)
d <- res[!is.na(SII_pp)]
caption <- paste0(
  if (has2023) "Triangles denote the 2022-23 survey round. " else "",
  "SII is expressed in percentage points. ",
  "It is not estimable for 1997 (no wealth index in the DHS-III recode) or for PMTCT ",
  "(external report value). 2018 covers ITN, basic water and basic sanitation only. ",
  "Dashed line = equality (SII = 0)."
)

p <- ggplot(d, aes(x = factor(year), y = SII_pp)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_errorbar(aes(ymin = SII_lo, ymax = SII_hi), width = 0.16,
                colour = "#2c7fb8", linewidth = 0.5) +
  geom_point(size = 1.7, colour = "#08519c") +
  { if (has2023) geom_point(data = d[year >= 2023], shape = 17, size = 2.1,
                            colour = "#b2182b") } +
  facet_wrap(~ ind_lab, ncol = 5, scales = "free_y") +
  labs(x = "Survey year", y = "Slope index of inequality (percentage points, 95% CI)",
       caption = strwrap(caption, 150) |> paste(collapse = "\n")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey60"),
        strip.text = element_text(size = 8),
        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

outfile <- file.path(OUT_FIG2, "fig3_SII_by_year.png")
ggsave(outfile, p, width = 12, height = 8.6, dpi = 300)
message("SII figure written to ", outfile)
