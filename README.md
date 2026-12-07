## Hip-fracture-mortality-prediction
Code accompanying the manuscript "A Multicenter Explainable Machine Learning Study for One-Year Mortality Following Hip Fracture," including model development, evaluation, SHAP analysis, exploratory simulations, and statistical analyses.

## Citation

If you use this code, please cite the accompanying manuscript, "A Multicenter Explainable Machine Learning Study of One-Year Mortality Following Hip Fracture Surgery" (DOI to be added).

## Run the workflow

Open a fresh R session in this folder. The workflow was tested with R 4.4.2, XGBoost 1.7.8.1, caret 7.0.1, pROC 1.18.5, tableone 0.13.2, shapviz 0.9.6, ggplot2 4.0.4, patchwork 1.3.0, MatchIt 4.7.2, sandwich 3.1.1, dplyr 1.1.4, and readr 2.1.5. Use the tested versions for matching numeric results.

```r
install.packages(c("readr", "dplyr", "caret", "pROC", "xgboost", "ggplot2",
                   "tableone", "shapviz", "patchwork", "MatchIt", "sandwich"))

source("01_classification.R")
source("02_table1.R")
source("03_shap.R")
source("04_simulations.R")
source("05_statistics.R")
```

The scripts share objects in memory. Results and figures are written to `outputs/` and `figures/`.

| Script | Analyses |
|---|---|
| 01 | Patient-level train, validation, and test partitioning. XGBoost grid search, validation-based stopping and threshold selection, performance with patient-cluster bootstrap CIs, and calibration. |
| 02 | TableOne summaries overall and by split, stratified by mortality, including percentage missing and unadjusted comparisons. |
| 03 | Test-set SHAP beeswarm and dependence plots. Subgroup dot plots show the top four features across all eligible episodes (`figures/shap_subgroups_test.png`) and the top six among predicted positives (`figures/shap_subgroups_high_risk_test.png`), ranked by signed mean SHAP. Each row reports observed one-year mortality for the episodes shown. |
| 04 | Primary lab and delay simulations and the laboratory training-median sensitivity analysis, using all eligible episodes. |
| 05 | Propensity-score matching, weighted logistic regression with matched-set clustered standard errors, and the reported full-cohort delay and subgroup interaction models. |


