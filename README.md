# Lake chlorophyll-a risk with distributional regression

Mini-project in R: modelling both the **mean** and the **spread** of lake chlorophyll-a from total phosphorus (TP) and total nitrogen (TN), and estimating the probability that chlorophyll exceeds a threshold.

**Author:** Sahar Roshan Ara (sahar.roshanara@gmail.com)

## Question
Chlorophyll-a indicates algal biomass. Managers care about the probability of high values, not only the average. Does the variability of chlorophyll-a depend on nutrients, and does modelling it improve probabilistic forecasts compared with a mean-only model?

## Data
US EPA National Lakes Assessment 2007, "Trophic Condition Estimate" file
(`nla2007_trophic_conditionestimate_20091123.csv`).
Download: https://archive.epa.gov/water/archive/web/html/nla_data.html

The raw data are **not** included in this repository. After removing 95 revisit records and 5 lakes without chlorophyll, **n = 1,152 lakes**. The data are analysed unweighted (survey design weights are ignored).

## Methods
- Variables log-transformed; random 70/30 train/test split (806 / 346 lakes, seed 1).
- **Model 0:** Gaussian GAM, `log(chl) ~ s(log TP) + s(log TN)`, constant spread.
- **Model 1:** location-scale GAM (`mgcv::gaulss`): the mean as in Model 0, and the standard deviation as a smooth function of log TP and log TN (`k = 4`).
- Evaluation on test lakes: log score, CRPS, 90% interval coverage, PIT histograms; exceedance of 10 and 50 ug/L scored with the Brier score.
- Robustness: comparison repeated on 50 random splits.

## Main results (test set, 346 lakes)
| Model | Log score | CRPS | 90% coverage | Brier > 10 ug/L | Brier > 50 ug/L |
|---|---|---|---|---|---|
| 0: mean only | 1.396 | 0.522 | 0.887 | 0.1318 | 0.0740 |
| 1: mean + spread | 1.304 | 0.516 | 0.890 | 0.1277 | 0.0759 |

- The spread of log chlorophyll depends on both TP (p = 0.002) and TN (p = 0.005). It is about 0.8 for most lakes and rises sharply in the most nutrient-rich lakes (up to 3.0).
- Model 1 has the better log score in 50 of 50 random splits (mean improvement 0.057) and the better CRPS in 46 of 50 (mean improvement 0.008).
- Exceedance of 10 ug/L is predicted slightly better by Model 1; for the rarer 50 ug/L event there is no gain.

The full numbers are in `results.txt`; the 2-page write-up is `lake_chlorophyll_distributional_regression_report.pdf`; the figures are in `figures/`.

## How to run
1. Download the EPA csv file (link above) and put it in the same folder as the scripts.
2. Run `clean_real.R` (creates `lakes_real.csv`). Check that the median of `tn` is a few hundred (ug/L); if it is below about 20, multiply by 1000 as noted in the script.
3. Run `analysis_final.R` (creates `results.txt` and the `figures/` folder).

Tested with R 4.3 and mgcv 1.9.

## Limitations
- US lakes from one survey year, one sample per lake; the survey includes reference lakes and design weights are not used, so results do not describe all US lakes.
- No spatial, ecoregion, depth or light effects; Gaussian-on-log assumption not compared with skewed distributions.
- Only ten lakes have TN above 10,000 ug/L, so the largest spread values are uncertain.
- With the default basis size the spread model reported an optimiser "step failure"; the `k = 4` version converged fully (maximum gradient 0.0013) and gave similar scores (log score 1.298 vs 1.304 for the unconverged fit).

## Possible next steps
Other response distributions (gamma, skewed), spatial effects, boosting or forest-based distributional models, more survey years (2012-2022), and thresholds for cyanobacteria and microcystin.

## Acknowledgement
Data: US EPA, National Lakes Assessment 2007 (National Aquatic Resource Surveys).
