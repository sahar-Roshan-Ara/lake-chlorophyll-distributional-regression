# Advancing Environmental Risk Prediction through Distributional Regression

Sahar Roshan Ara · Independent research project · December 2026

This study compares two Gaussian generalized additive models for the predictive distribution of lake chlorophyll-a conditional on concurrent nutrient measurements. Model 0 has a smooth mean and constant log-scale standard deviation. Model 1 estimates smooth mean and logb-linked scale predictors from natural-log total phosphorus and total nitrogen using `mgcv::gaulss()`. The scale smooths have basis dimension `k = 4`. The original fitting criteria were retained (GCV for Model 0, REML for Model 1). A separate REML baseline checks sensitivity to that difference.

## Source and analytical sample

The package contains the supplied EPA NLA 2007 Trophic Condition Estimate CSV in `../ORIGINAL_FILES/`. Its uploaded filename ends in ` (2).csv`. The file has 1,252 rows and 48 columns. The 95 second visits each match a first visit. Visit 1 is the chemistry and chlorophyll-a index visit. Five first visits lacked chlorophyll-a, leaving 1,152 lakes (1,028 probability and 124 reference lakes). All retained TP, TN and chlorophyll-a values are positive and measured in µg/L according to EPA's dictionary. No unit conversion, imputation or predictor standardization was used. The unweighted models use natural logarithms.

- [EPA NARS data index](https://www.epa.gov/national-aquatic-resource-surveys/data-national-aquatic-resource-surveys)
- [Trophic Condition Estimate variable dictionary](https://www.epa.gov/sites/default/files/2014-10/nla2007_trophic_conditionestimate_info_20091123.txt)

## Reproduced findings

Seed 1 assigned 806 training and 346 test lakes. Log score is negative log predictive density. It and CRPS evaluate the distribution of natural-log chlorophyll-a. Brier scores compare upper-tail probabilities with observed exceedance of the indicated original-scale concentration. Lower losses are better. Coverage targets 0.90.

| Model | Log score | CRPS | 90% coverage | Brier > 10 µg/L | Brier > 50 µg/L |
|---|---:|---:|---:|---:|---:|
| Model 0 | 1.395901 | 0.522150 | 0.887283 | 0.131788 | 0.074032 |
| Model 1 | 1.303896 | 0.516057 | 0.890173 | 0.127734 | 0.075876 |

The test set contained 151 exceedances of 10 µg/L (43.6%) and 44 of 50 µg/L (12.7%). The table below summarizes the 50 additional paired splits (seeds 101–150). Both primary models converged in every split.

| Loss | Mean reduction (Model 0 minus Model 1) | Splits favoring Model 1 |
|---|---:|---:|
| Log score | 0.057119 | 50/50 |
| CRPS | 0.007677 | 46/50 |
| Brier > 10 µg/L | 0.003518 | 48/50 |
| Brier > 50 µg/L | 0.000036 | 24/50 |

The lower threshold gained modestly. At 50 µg/L, the differences were mixed across splits and the mean reduction was near zero. With the REML baseline, Model 1 had lower log score in 50/50 splits and lower CRPS in 45/50. Split results are descriptive because the same lakes recur across splits.

On the seed-1 holdout, standardized residual skewness was -1.075 and -0.790 for Models 0 and 1, respectively. Q–Q plots and skewness describe departures from the assumed Gaussian shape. This is not a formal test of conditional residual normality. The default-basis reconstruction scored 1.297805 after the optimizer reported step failure. The selected `k = 4` fit converged and scored 1.303896.

## Reproduce the analysis

Extract the ZIP with its folder structure intact. From the extracted project directory, run these commands. R 4.3.3 and mgcv 1.9-1 were used for the archived results. For close numerical agreement, use those versions and a single-threaded BLAS where available. An existing R installation may already provide mgcv. Otherwise install it once in R with `install.packages("mgcv")`; CRAN's archive provides the tested version if needed.

```sh
cd FINAL_FILES
Rscript --vanilla clean_real_FINAL.R
Rscript --vanilla analysis_final_FINAL.R
```

The scripts regenerate `lakes_real_FINAL.csv`, `results_FINAL.txt`, R figures and supplementary tables in place. No internet connection is needed once R and mgcv are available. The original random number generator settings are made explicit in the script. The supplied results are retained in `../ORIGINAL_FILES/`; `supplement/original_replay_results_FINAL.txt` records a replay of the original scripts. `supplement/session_info_FINAL.txt` records the package versions, platform and numerical libraries. Metric precision and convergence can vary across R and BLAS versions.

To recheck the metrics independently and regenerate the PDF and this README, run these optional steps from `FINAL_FILES/`. Use a Python environment containing NumPy, SciPy and ReportLab (versions are in `requirements_FINAL.txt`).

```sh
python verify_scores_FINAL.py
python regenerate_report_FINAL.py
```

## Outputs

- [Research report](lake_chlorophyll_distributional_regression_report_FINAL.pdf) and [full numerical results](results_FINAL.txt).
- `figures/` contains eight plots, including the held-out PIT and Q–Q diagnostics, predicted dispersion, exceedance curves and a prediction band at median training TN.
- `supplement/` contains data exclusions and counts, per-split scores and convergence, the REML sensitivity results, held-out forecasts, inputs to the plotted slices and independent verification.
- [Technical audit](../AUDIT_REPORT/technical_audit_FINAL.md) records changes, verification and remaining limitations.

## Scope

Random within-survey splits measure predictive performance on held-out sites drawn from this dataset. The results concern one survey year and one concurrent sample per lake. Survey weights, spatial effects and repeated measurements were outside the fitted models. Conditional spread can reflect omitted predictors, heterogeneity and measurement error. It does not establish a nutrient effect on within-lake variability. Prediction intervals are plug-in intervals and omit parameter uncertainty. Nutrient slices inside the training hull can still have sparse joint support.
