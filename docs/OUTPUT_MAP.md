# Output map

All paths below are relative to `MOZ_RMNH_OUTPUT_ROOT` (default: `output/`).

## LCCI main analysis

| Output | Produced by | Description |
|---|---|---|
| `LCCI_projection/cache/indicator_observed_long.csv` | `R_LCCI/01_build_indicators.R` | Survey-weighted observed coverage, SE and sample sizes by indicator, level, group and round |
| `LCCI_projection/tables/availability_matrix.csv` | `R_LCCI/01_build_indicators.R` | Indicator-by-round availability and reasons for missing cells |
| `LCCI_projection/models/fit_*.rds` | `R_LCCI/02_project.R` | Fitted brms Beta-regression objects |
| `LCCI_projection/tables/projection_*.csv` | `R_LCCI/02_project.R` | Posterior medians, 95% credible intervals and probability of reaching 80% by 2030 |
| `LCCI_projection/tables/Table1_indicator_2030.csv` | `R_LCCI/02_project.R` | National 2030 indicator summary |
| `LCCI_projection/tables/lcci_observed.csv` | `R_LCCI/03_composite_lcci.R` | Observed domain scores, CPI, CTI and LCCI by group and round |
| `LCCI_projection/tables/lcci_projection_components.csv` | `R_LCCI/03_composite_lcci.R` | Long table of directly fitted CPI, CTI and LCCI trajectories for each index, group and year, with posterior median, 95% credible interval and P(coverage ≥80%) |
| `LCCI_projection/tables/lcci_projection_model.csv` | `R_LCCI/03_composite_lcci.R` | Wide LCCI-only direct-fit trajectory for compatibility with downstream scripts |
| `LCCI_projection/tables/composite_projection_2030_main.csv` | `R_LCCI/03_composite_lcci.R` | 2030 direct-fit summary (long format) for CPI, CTI and LCCI by dimension and subgroup |
| `LCCI_projection/tables/lcci_domain_rollup.csv` | `R_LCCI/03_composite_lcci.R` | Descriptive arithmetic domain scores D1–D6/T1–T2 for the domain figure only; **not** used to predict CPI/CTI/LCCI |
| `LCCI_projection/tables/diagnostics.csv` | `R_LCCI/02_project.R` | Per-fit maximum R-hat, minimum bulk ESS and divergent-transition count |
| `LCCI_projection/tables/table1_annual_change_cri.csv` | `R_LCCI/09_annual_change.R` | Posterior-median annual percentage change, 1997–2030, with 95% credible interval |
| `LCCI_projection/figures/ppcheck/` | `R_LCCI/05_ppcheck.R` | Graphical posterior predictive checks |
| `LCCI_projection/figures/` | `R_LCCI/04_figures.R` | Coverage trajectory and composite figures |

## 2022–23 sensitivity analysis

`R_LCCI_2023/` mirrors the main pipeline under `LCCI_projection_with2023/`, using the additional 2022–23 DHS round. It writes `composite_projection_2030_sens.csv` with the same schema as the main 2030 summary. The sensitivity round is not included in the primary composite series.

## Standard CCI

| Output | Produced by | Description |
|---|---|---|
| `CCI_projection/tables/cci_observed.csv` | `R_CCI/01–02_*.R` | Observed eight-component CCI by group and round |
| `CCI_projection/tables/cci_projection_model.csv` | `R_CCI/03_model_cci.R` | Direct Beta-regression fitted and projected CCI |
| `CCI_projection/tables/cci_diagnostics.csv` | `R_CCI/03_model_cci.R` | Per-model convergence diagnostics |
| `CCI_projection/tables/cci_ppcheck.csv` | `R_CCI/05_ppcheck.R` | Posterior predictive coverage checks |
| `CCI_projection/figures/` | `R_CCI/04_figures.R` | CCI figures |

`CCI_SET=with2023` writes the corresponding files under `CCI_projection_with2023/`.

The standard CCI is also modelled directly after its observed weighted composite is calculated. `cci_rollup_2030.csv` is retained only as an arithmetic validation table; it is not the inferential projection used in the manuscript.

## RII and SII

`R_RII/01_rii_sii.R` writes to `RII_output/tables/` for `RII_CONTEXT=main` and to `RII_output/tables_with2023/` for `RII_CONTEXT=with2023`.

`R_RII/02_rii_export.R` produces `fig1_RII_by_year.png` and `fig2_wealth_quintile_coverage.png` in addition to the workbooks and methods notes. `R_RII/03_sii_figure.R`, added for this public release, plots the SII estimates and confidence intervals from `rii_sii_results.csv` as `fig3_SII_by_year.png`. The original SII plotting script was not retained; the replacement reproduces the figure from exact final estimates and is not claimed to be pixel-identical.

| File / column | Description |
|---|---|
| `rii_sii_results.csv` → `RII`, `RII_lo`, `RII_hi` | Primary unadjusted RII: survey-weighted modified Poisson regression with a log link on the household-wealth ridit. This is the estimate shown in manuscript Table 2 |
| `rii_sii_results.csv` → `SII_pp`, `SII_lo`, `SII_hi` | Unadjusted SII in percentage points from a Gaussian linear-probability model on the same ridit |
| `rii_sii_results.csv` → `RII_adj`, `RII_adj_lo`, `RII_adj_hi` | Adjusted-RII sensitivity estimates from a log-link quasi-Poisson model adding residence and, where available, maternal education; water and sanitation adjust for residence only |
| `rii_sii_results.csv` → `RII_OR`, `RII_OR_lo`, `RII_OR_hi` | Auxiliary odds-ratio specification on the logit scale; not interpreted as the RII |
| `rii_sii_results.csv` → `RII_logbin`, `RII_logbin_lo`, `RII_logbin_hi` | Alternative exact log-binomial estimate where it converged; missing otherwise |
| `rii_sii_results.csv` → `flag`, `note` | Extreme quintile-cell flags and estimability notes |
| `rii_coverage_by_wealth.csv` | Weighted quintile coverage and sample sizes used for validation |
| `rii_coverage_validation.csv` | Internal consistency check against the project's observed-coverage cache |
| `R_RII/02_rii_export.R` outputs | Main-results workbook, adjusted-RII appendix sheet, wealth-quintile workbook, RII/SII figures and methods note |

RII is not estimated for 1997 (no household wealth index) or for PMTCT (external national coverage value only). In 2018 only ITN use, basic water and basic sanitation are estimable. No adjusted SII is computed.

## National LOSO validation

`national_loso/run_national_loso.R` writes to `national_loso/`:

| File | Description |
|---|---|
| `models/loso_*.rds` | Full-data and leave-one-round-out fitted models for CCI, CPI, CTI and LCCI |
| `loso_all_predictions_and_diagnostics.csv` | Predictive summaries for every target year and fit, with diagnostics |
| `loso_heldout_performance.csv` | Held-out-year observed value, predicted median, 95% credible interval, 95% posterior predictive interval and errors |
| `loso_performance_summary.csv` | MAE, RMSE, mean error and maximum absolute error by composite index |
| `loso_2030_changes.csv` | Change in the 2030 posterior median after omission of each round relative to the full-data model |
| `loso_diagnostics_summary.csv` | Maximum R-hat, minimum bulk/tail ESS and divergence counts |

The `results/national_loso/` folder in the repository contains the small derived CSV outputs from the analysis reported in the manuscript; `docs/` contains the formatted tables.
