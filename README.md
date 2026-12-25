# Mozambique RMNCH coverage, inequality and projection code

This repository contains the analysis code for the manuscript **“From global targets to local inequalities: a subnational analysis of reproductive, maternal, newborn and child health coverage and mortality in Mozambique.”**

It covers the authors' statistical analyses of Demographic and Health Survey (DHS) microdata:

1. construction of 19 RMNCH coverage indicators and the 11-indicator weighted Localised Composite Coverage Index (LCCI);
2. Bayesian Beta-regression projections to 2030 at national, provincial and subgroup levels, including the 2022–23 DHS sensitivity analysis;
3. the standard eight-component WHO Composite Coverage Index (CCI) and its projected trends;
4. individual-level wealth-related inequality estimation using the Relative Index of Inequality (RII) and Slope Index of Inequality (SII), including adjusted-RII sensitivity models;
5. annual percentage change calculations; and
6. national leave-one-survey-out (LOSO) validation of the composite projections.

> **Data and licence notice.** Raw DHS data are not included. DHS datasets are available from [The DHS Program](https://dhsprogram.com/) under its registration and data-use terms. This repository contains code only; derived aggregate results are provided solely for the LOSO validation described below. The Lives Saved Tool (LiST)/Spectrum mortality modelling is a separate modelling component and is not implemented in this repository.

## Repository layout

```text
.
├── R_LCCI/                 Main LCCI analysis (primary survey rounds)
│   ├── 00_config.R         Indicator registry, survey metadata, priors, helper functions
│   ├── 01_build_indicators.R
│   ├── 02_project.R        Bayesian Beta projection models
│   ├── 03_composite_lcci.R Observed CPI/CTI/LCCI construction; composite-then-fit projections
│   ├── 04_figures.R
│   ├── 05_ppcheck.R        Posterior predictive checks
│   ├── 06_export_check.R
│   └── 09_annual_change.R  Annual percentage change from fitted and projected coverage
├── R_LCCI_2023/            Sensitivity analysis adding the 2022–23 DHS
├── R_CCI/                  Standard CCI construction and projection using the eight components
├── R_RII/                  Individual-level RII/SII estimation and export
│   ├── 01_rii_sii.R        RII, SII, adjusted-RII and auxiliary specifications
│   ├── 02_rii_export.R     RII/SII tables, figures and supporting workbook
│   └── 03_sii_figure.R     SII-by-survey-round figure reconstructed from final results
├── national_loso/          National leave-one-survey-out validation of CCI, CPI, CTI, LCCI
├── data/                   Place downloaded DHS recode files here (ignored by Git)
├── docs/                   Output map, methods notes and LOSO result tables
└── results/national_loso/  Small derived LOSO reference outputs
```

The R scripts retain the authors' original comments, which are mainly in Chinese. Paths to local data and outputs have been made portable; the statistical logic is unchanged.

## Software requirements

The code was run with **R 4.3.0**, **RStan 2.32.6 / Stan 2.32.2**, and **brms 2.22.0**. A C++ toolchain is required for RStan. On Windows, install the matching Rtools version before `rstan`; on other platforms follow the [RStan installation guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started).

Required R packages (CRAN unless stated):

```r
install.packages(c(
  "brms", "rstan", "posterior", "loo",
  "dplyr", "tidyr", "purrr", "tibble", "stringr", "readr",
  "haven", "survey", "data.table",
  "ggplot2", "patchwork", "cowplot", "openxlsx"
))
```

RStan may require `StanHeaders` and configuration of the C++ compiler; see the RStan guide for current details. Tested package versions are listed in [`docs/software_environment.md`](docs/software_environment.md).

## Input data

Download the required Mozambique DHS recode files from the DHS Program. The scripts search recursively for standard recode files by survey phase and type (`IR`, `BR`, `KR`, `HR`) and accept `.dta`, `.sav`, `.sas7bdat` or `.zip` archives.

Recommended local layout:

```text
data/
├── Mozambique__1997-2018DHS/   # 1997, 2003, 2011, 2015, 2018 recodes in any subfolder
└── raw_2023/                   # 2022–23 recodes for the sensitivity analysis
```

The main analysis reads the first directory. The 2022–23 sensitivity reads both and uses `raw_2023` for the DHS-8 files. See [`data/README.md`](data/README.md) for details. No DHS recode file, extract, or individual-level record is redistributed in this repository.

## Configuration

Run commands **from the repository root**. Four environment variables control all paths:

| Variable | Default | Purpose |
|---|---|---|
| `MOZ_RMNH_REPO_ROOT` | current working directory | Root containing `R_LCCI/`, `R_LCCI_2023/`, `R_CCI/` |
| `MOZ_RMNH_DATA_ROOT` | `<repo root>/data` | Directory containing the DHS recode folders |
| `MOZ_RMNH_OUTPUT_ROOT` | `<repo root>/output` | Directory where all generated outputs and fitted models are written |
| `MOZ_RMNH_RAW2023_DIR` | `<data root>/raw_2023` | Optional override for the DHS 2022–23 recode directory |

Example in PowerShell:

```powershell
cd path\to\mozambique-rmnch-coverage
$env:MOZ_RMNH_DATA_ROOT = "D:\DHS\mozambique"
$env:MOZ_RMNH_OUTPUT_ROOT = "D:\RMNCH\output"
```

Example in bash:

```bash
cd /path/to/mozambique-rmnch-coverage
export MOZ_RMNH_DATA_ROOT=/data/dhs/mozambique
export MOZ_RMNH_OUTPUT_ROOT=/data/output/rmnch
```

No fitted models or generated intermediate tables are shipped, so the workflows below start from raw recodes and create `output/` on demand.

## Running the analyses

The full pipeline is computationally intensive. `R_LCCI/02_project.R` fits the national, provincial and subgroup Beta models; `R_LCCI/run_all.R` and `R_LCCI_2023/run_all.R` run the main and sensitivity workflows sequentially.

**Composite-index projection method.** CPI, CTI and LCCI are all handled with a composite-then-fit approach, but their existing subgroup model structures differ. First, the observed domain scores and composite values are calculated for each round from the observed domain indicators. Then the observed composite series itself is fitted directly with a Bayesian Beta regression: CPI and CTI each use separate `y ~ t` models for each index-by-subgroup series, whereas LCCI uses the authors' already-defined hierarchical direct model for LCCI subgroups (the specification that produced the LCCI column in the manuscript tables). This hierarchical pooling applies to observed LCCI, not to projected component indicators. In all cases the fitted composite model is extrapolated to 2030, and its posterior draws supply the median, 95% credible interval and probability of reaching 80%. Composite predictions are not obtained by averaging separately projected component indicators. Domain-score roll-ups are retained only for the descriptive domain figure and are not used to construct projected CPI, CTI or LCCI.

### 1. Main LCCI and indicator projections

```powershell
Rscript R_LCCI/run_all.R
```

This runs, in order:

```text
01_build_indicators.R -> 02_project.R -> 03_composite_lcci.R
-> 04_figures.R -> 05_ppcheck.R -> 06_export_check.R
```

For a lighter national-only run, set `LEVELS_TO_RUN` in `R_LCCI/00_config.R` as described in the script comments.

After that, calculate annual changes from the national fitted trajectories:

```powershell
Rscript R_LCCI/09_annual_change.R
```

### 2. RII and SII (`R_RII/`)

These steps use individual-level recodes and can be run with either the primary rounds or the 2022–23 sensitivity context.

```powershell
# Primary context: output/RII_output/tables and figures
$env:RII_CONTEXT = "main"
Rscript R_RII/01_rii_sii.R
Rscript R_RII/02_rii_export.R
Rscript R_RII/03_sii_figure.R

# Sensitivity context: output/RII_output/tables_with2023 and figures_with2023
$env:RII_CONTEXT = "with2023"
Rscript R_RII/01_rii_sii.R
Rscript R_RII/02_rii_export.R
Rscript R_RII/03_sii_figure.R
```

`R_RII/01_rii_sii.R` estimates the survey-weighted modified-Poisson RII (quasipoisson, log link), the Gaussian linear-probability SII, the adjusted RII sensitivity model, and auxiliary odds-ratio and log-binomial specifications. `R_RII/02_rii_export.R` writes the main and adjusted-appendix tables, RII and wealth-quintile figures. `R_RII/03_sii_figure.R` reconstructs the SII-by-survey-round figure directly from the final `rii_sii_results.csv` output; it was written for this public release because the original plotting script for that figure was not retained. The primary reported estimates are unadjusted; adjusted RII results are sensitivity analyses. No adjusted SII model is fitted. The scripts are self-contained within the repository: they reuse only the DHS grouping and indicator constructors from `R_LCCI/` and `R_LCCI_2023/`.

### 3. Standard CCI

The CCI module reads the eight relevant component projections produced by the LCCI module and models the weighted CCI series directly. `cci_rollup_2030.csv` is an arithmetic validation table only and is not the inferential CCI projection.

```powershell
$env:CCI_SET = "main"
Rscript R_CCI/run_all.R

$env:CCI_SET = "with2023"
Rscript R_CCI/run_all.R
```

`R_CCI/run_all.R` resolves its own directory, while its configuration reads the LCCI outputs from `MOZ_RMNH_OUTPUT_ROOT`.

### 4. National leave-one-survey-out validation

Run after the main and 2022–23 LCCI/CCI workflows have created their observed composite tables. The script fits the four national composite Beta models on all four observed rounds and on each three-round subset, predicts the held-out round and 2030, and writes predictive performance and MCMC diagnostics.

```powershell
Rscript national_loso/run_national_loso.R
```

Outputs are written to `<output>/national_loso/`. Reference outputs from the run reported in the manuscript are in [`results/national_loso/`](results/national_loso/), and the formatted supplementary tables are in [`docs/LOSO_national_results_tables.docx`](docs/LOSO_national_results_tables.docx) (with a [PDF preview](docs/LOSO_national_results_tables_preview.pdf)).

## Main outputs

All generated files go under `MOZ_RMNH_OUTPUT_ROOT`; original inputs are never modified.

| Output folder | Produced by | Principal contents |
|---|---|---|
| `LCCI_projection/` | `R_LCCI/` | Observed indicator coverage cache; fitted model objects; projections for 19 indicators across levels; composite-then-fit CPI/CTI/LCCI trajectories and 2030 summaries; diagnostics; posterior predictive checks; figures |
| `LCCI_projection_with2023/` | `R_LCCI_2023/` | Corresponding outputs from the sensitivity refit with the 2022–23 DHS |
| `CCI_projection/`, `CCI_projection_with2023/` | `R_CCI/` | Standard eight-component CCI observations, projections, diagnostics, figures and checks |
| `RII_output/` | `R_RII/01_rii_sii.R`, `R_RII/02_rii_export.R` | RII/SII results by indicator and round; wealth-quintile coverage; adjusted-RII appendix workbook; figures |
| `national_loso/` | `national_loso/` | Full-data and LOSO predictions, held-out performance, 2030 stability and diagnostics |

See [`docs/OUTPUT_MAP.md`](docs/OUTPUT_MAP.md) for the mapping from outputs to manuscript tables/figures and [`docs/METHODS_NOTES.md`](docs/METHODS_NOTES.md) for concise analysis definitions.

## Code–output coverage and known gaps

The scripts reproduce the core estimation outputs. The following presentation-level items were prepared outside the retained R scripts and are not generated end-to-end by this release:

- **Composite-then-fit implementation.** The public-release `R_LCCI/03_composite_lcci.R` and `R_LCCI_2023/03_composite_lcci.R` implement the final manuscript's composite-then-fit approach for CPI, CTI and LCCI at all levels, replacing the earlier component-rollup projections. The LCCI subgroup branch retains the authors' original hierarchical direct model, while CPI and CTI use the per-series direct specification that reproduces the final reported subgroup values; the figures read these direct-fit trajectories. Because the original ad hoc scripts that produced the 23 December CPI/CTI subgroup snapshots were not retained, the CPI/CTI branch is a clean reimplementation in the release rather than a verbatim recovery. Full-pipeline MCMC outputs should be regenerated and checked against the manuscript tables before archiving the final code release.
- **Supplementary SII trajectory figure.** `R_RII/01_rii_sii.R` produces all SII estimates, confidence limits and flags. The original plotting script for `fig3_SII_by_year.png` was not retained, so `R_RII/03_sii_figure.R` was added in this public release to regenerate the SII-by-year figure from the final result table. Its values are exact outputs of the estimation script; the reconstructed figure is visually consistent with the RII panels but was not recovered from the original source and is not claimed to be pixel-identical to the manuscript file.
- **LiST/Spectrum mortality scenarios.** The mortality modelling, Scenario A/B input tables and related figures are outside this repository. LiST/Spectrum software and its default inputs must be obtained separately.
- **Manual tables and conceptual figures.** The theoretical-framework figure, policy overview/policy-status table and formatted manuscript tables were compiled separately from the statistical outputs.

## Reproducibility notes

- **DHS data are versioned and access-controlled.** Obtain the official recode files from the DHS Program and verify the filenames/phases expected by `R_LCCI/00_config.R` and `R_LCCI_2023/00_config_2023.R`. The repository cannot supply those files.
- **MCMC results are stochastic.** Seeds are fixed in the scripts; small differences may still arise from R, RStan, brms or hardware versions. Posterior medians, credible intervals and tail probabilities should be expected to vary only within Monte Carlo error if the same inputs and settings are used.
- **One Monte Carlo run changes the last reported digits.** The composite-then-fit models use the existing manuscript priors and MCMC settings. With four observations per series and diffuse priors, posterior intervals are wide and Monte Carlo variability is non-negligible. Refit outputs should not be expected to match previously saved snapshots digit for digit unless the identical posterior draw set is reused.
- **Primary composites use the four comparable rounds (1997, 2003, 2011, 2015).** Individually reported indicators use the rounds in which their items were available; the 2018 IMASIDA survey contributes only to the individual ITN, water and sanitation models. The 2022–23 round is a sensitivity analysis.
- **Model objects are not included.** Full models, draws and logs can be large; they are regenerated locally under `output/`.
- **Scope.** The repository reproduces the authors' coverage, composite-index, wealth-inequality and LOSO analyses. LiST/Spectrum mortality scenarios and any subsequent manuscript formatting are outside this code package.

## Citation and licence

Citation metadata are in [`CITATION.cff`](CITATION.cff); Zenodo deposit metadata are in [`.zenodo.json`](.zenodo.json). Release version: **1.0.0**.

Code is released under the [MIT License](LICENSE). DHS data remain subject to the DHS Program's terms and are not covered by this licence.
