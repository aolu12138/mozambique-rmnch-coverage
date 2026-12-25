# R_RII: wealth-related inequality in RMNCH coverage

This module estimates the Relative Index of Inequality (RII) and Slope Index of Inequality (SII) directly from individual-level DHS records. It was separated from `R_LCCI/` for clarity in the public release; its estimation and export logic are unchanged from the authors' revision scripts.

## Files

- `01_rii_sii.R`: constructs individual binary coverage outcomes using the same indicator definitions as the LCCI module, computes survey-weighted household-wealth quintile ridits, estimates RII/SII and writes result and validation CSVs.
- `02_rii_export.R`: reads the estimates and writes manuscript-facing main/adjusted appendix workbooks, figures and methods documentation.
- `03_sii_figure.R`: public-release plotting helper that regenerates the SII-by-survey-round panel from `rii_sii_results.csv`. The original source of the SII figure was not retained in the authors' working folders; this file is a faithful reconstruction from the final estimates.

## Models

| Column family | Specification | Status |
|---|---|---|
| `RII`, `RII_lo`, `RII_hi` | Survey-weighted modified Poisson (quasipoisson, log link), outcome on wealth ridit only | Primary unadjusted RII |
| `SII_pp`, `SII_lo`, `SII_hi` | Gaussian linear-probability model on wealth ridit; percentage points | Primary unadjusted SII |
| `RII_adj`, `RII_adj_lo`, `RII_adj_hi` | Log-link quasi-Poisson adding place of residence and, where available, maternal education | Adjusted RII sensitivity only |
| `RII_OR`, `RII_OR_lo`, `RII_OR_hi` | Quasibinomial logit on wealth ridit | Auxiliary odds ratio; not interpreted as RII |
| `RII_logbin`, `RII_logbin_lo`, `RII_logbin_hi` | Binomial log link on wealth ridit | Exact log-binomial estimate where it converged |

No adjusted SII is estimated. The main estimates are unadjusted for residence or education. Adjustment is used only to examine robustness of the RII. Survey weights, primary sampling units, strata and design-based degrees of freedom are handled as described in the manuscript and Supplementary Appendix.

## Run

From the repository root, after setting the data/output environment variables in the top-level README:

```powershell
$env:RII_CONTEXT = "main"       # or "with2023"
Rscript R_RII/01_rii_sii.R
Rscript R_RII/02_rii_export.R
Rscript R_RII/03_sii_figure.R
```

The `with2023` context reads the DHS-8 recodes via `MOZ_RMNH_RAW2023_DIR` and uses `R_LCCI_2023/00_config_2023.R`. The main estimates are written under `output/RII_output/tables/`; the with-2023 estimates under `output/RII_output/tables_with2023/`.
