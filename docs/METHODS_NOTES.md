# Concise methods notes for the code

These notes describe what the scripts implement. They are not a substitute for the manuscript or Supplementary Appendix.

## Indicator set and LCCI

- 19 RMNCH indicators are retained: 15 preventive and four treatment indicators.
- 11 indicators carry weight in the LCCI: eight preventive and three treatment indicators.
- Preventive domains: D1 family planning (one weighted indicator), D2 antenatal care (one weighted indicator), D5 immunisation (four), D6 water and sanitation (two). Domains D3 (infection prevention in pregnancy) and D4 (newborn care) do not contribute weight because their indicators lack complete four-round series.
- Treatment domains: T1 delivery care (skilled birth attendance only; institutional delivery is reported separately to avoid double counting) and T2 child case management (two indicators).
- Indicators are averaged within domain and domains equally within composite:

  `CPI = mean(D1, D2, D5, D6)`; `CTI = mean(T1, T2)`; `LCCI = 0.5 × CPI + 0.5 × CTI`.

- The observed composites are calculated for 1997, 2003, 2011 and 2015. Each observed composite series is then modelled directly as an outcome. For CPI and CTI, each dimension and each subgroup has its own `y ~ t` model with a Beta likelihood, logit mean link and log precision link, with no pooling across subgroups. The LCCI subgroup analysis instead uses the original hierarchical direct model for observed LCCI (`y ~ t + (1 + t | group)` for three or more groups, `y ~ t * group` for two groups, and `y ~ t` nationally); random effects borrow strength across LCCI subgroup trends. Both approaches are composite-then-fit. Consequently, a posterior median of a directly fitted LCCI need not equal the arithmetic mean of separately fitted posterior medians for CPI and CTI.
- The reported composite projections are composite-then-fit. Domain scores are arithmetic summaries of projected indicators only for the descriptive domain figure; they are not used to construct projected CPI, CTI or LCCI.
- The primary-analysis Higher-education CTI series is reported as not estimable because its baseline observed value is 100% and only four observations are available. With the 2022–23 observation, five data points are available and the sensitivity series is fitted.

## Bayesian Beta regression

- Coverage proportions are transformed using `y = (99p + 0.5) / 100` where `p` is coverage on the 0–1 scale.
- `t = (year − 1997) / 10`.
- Likelihood: Beta with logit link for the mean and log link for the precision φ.
- Priors in hierarchical models: intercept Normal(0,10); slopes Normal(0,5); random-effect standard deviations Half-Student-t(3,0,2.5); correlations LKJ(2); φ ~ Gamma(0.1,0.1). Models without random effects omit the sd/cor priors.
- National indicator models use a fixed linear trend `y ~ t`.
- Provincial primary models use `y ~ t + centred_log_GDP + (1 + t | province)`. GDP is the natural log of the provincial geometric-mean GDP per capita for 2020–2023, centred across the 11 provinces and held time-invariant.
- For the individual indicator models, wealth and education subgroup models use hierarchical group-specific random intercepts and slopes. The two-category residence variable is modelled separately without pooling. Subgroup models omit GDP. For composite outcomes, the hierarchical specification applies to LCCI; the CPI/CTI direct fits are separate by index and subgroup.
- Main LCCI indicator models: four chains, 6,000 iterations, 2,000 warm-up, thin 2, adapt_delta 0.99, maximum treedepth 12. The standard CCI reconstruction runs separately; see its configuration and scripts for model-specific settings.
- Posterior medians and 95% credible intervals are quantiles of posterior draws. Probability of reaching 80% is the empirical proportion of draws of expected 2030 coverage at or above 0.80. It is not a probability threshold for classifying indicators; a descriptive count uses >50% as “more likely than not.”

## Annual percentage change

`R_LCCI/09_annual_change.R` evaluates posterior expected national coverage in 1997 and 2030 from the fitted model. For each posterior draw it computes the geometric annual rate `g = (θ_2030 / θ_1997)^(1/33) − 1`. The table reports `100 × median(g)` and the 2.5th–97.5th percentiles. For indicators unobserved in 1997, the 1997 value is a model-based back-extrapolation, not an observed estimate.

## RII and SII

- Unit: individual DHS records, each indicator and round estimated separately.
- Rank: household wealth quintile ridit, the survey-weighted cumulative midpoint `r_k = Σ_{j<k} w_j + 0.5 w_k`.
- SII: Gaussian linear-probability model `ind ~ rank`, multiplied by 100 for percentage points.
- RII: survey-weighted quasi-Poisson model with log link `ind ~ rank`; `RII = exp(β₁)`.
- Survey design: primary sampling units as clusters, strata declared, sampling weights applied, Taylor-series linearisation, t-distribution confidence intervals using survey design degrees of freedom; lonely PSUs centred at the population mean.
- Adjusted sensitivity: log-link quasi-Poisson model adding residence and maternal education where available. Water and sanitation use household recodes without maternal education and therefore adjust for residence only. All 53 main cells and 71 with-2023 cells have adjusted-RII estimates.
- Odds-ratio logit and exact log-binomial models are auxiliary specifications only and are never reported as the primary RII.
- No adjusted SII, concentration index or province-specific multilevel RII trend model is fitted.

## National LOSO validation

- Four national composite series are evaluated: CCI (eight components, fixed WHO weights), CPI, CTI and LCCI.
- Each has four observed rounds: 1997, 2003, 2011 and 2015.
- Each round is withheld in turn; a direct `y ~ t` Bayesian Beta model is fitted to the remaining three rounds; expected coverage and posterior predictive coverage are summarised for the withheld year and for 2030.
- A full-data four-round model is fitted as reference.
- Metrics: error = posterior median expected coverage minus observed coverage (percentage points); MAE/RMSE across the four folds; whether held-out observed coverage fell inside the 95% credible interval for expected coverage and inside the 95% posterior predictive interval; change in the 2030 posterior median relative to the full-data model.
