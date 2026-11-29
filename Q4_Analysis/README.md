# Q4. Maternal age group and infant birth weight

## Reproduce the analysis

From this folder, run `Rscript question4.R ../01_data/ncbirths.csv .` to regenerate the two tables, diagnostic plots and model summary from the group's checked-in data. Only base R is required. For a standalone copy, `Rscript question4.R` writes the results to `q4-results/` and uses the [public OpenIntro data](https://www.openintro.org/book/statdata/index.php?data=nc) when the repository CSV is absent. All five columns used in Q4 were identical in the two sources.

## Methods

We compared birth weight in pounds between mothers aged 35 or older and mothers under 35 using the dataset's existing maternal age groups. We checked this classification against age in years. A two-sided Welch comparison estimated the unadjusted mean difference for births with observed age group and birth weight. An ordinary least squares model then estimated the age-group difference conditional on smoking status and gestational age in weeks, with a common linear slope for gestation. We used complete cases for the adjusted analysis and reported a two-sided 95% confidence interval. A sensitivity model allowed a quadratic association with gestational age.

## Results

Mean birth weight was 7.13 lb among the 133 births to mothers aged 35 or older and 7.10 lb among the 867 births to mothers under 35. The unadjusted mean difference was 0.03 lb (95% CI −0.27 to 0.33). Two births lacked gestational age, one of which also lacked smoking status. Among the 998 complete cases, the crude difference was 0.05 lb and the adjusted difference was 0.16 lb (95% CI −0.04 to 0.37, two-sided p = 0.120). Allowing curvature in gestational age gave a similar estimate of 0.16 lb (95% CI −0.04 to 0.36).

The adjusted estimate compares births at the same gestational week and maternal smoking status. The interval is compatible with a small decrease or a modest increase in mean birth weight for the older group. The older group was smaller, and the two-category comparison cannot describe changes in birth weight across the full maternal age range. The model estimates an observational association.
