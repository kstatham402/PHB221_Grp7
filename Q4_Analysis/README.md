# Q4: Birth weight by maternal age group

Final-report version, synchronized on December 11, 2026 with the Q4 methods, results, tables, figures, conclusion, and discussion in the [shared report](https://docs.google.com/document/d/14i8cV5UZT-5Mfew7hO8DZxrvj5A1q6IMELU58cLUJgU/edit).

## Question and models

Does mean birth weight differ between mothers aged 35 or older and younger mothers, before and after adjustment for smoking and gestational age?

- Outcome: birth weight in pounds.
- `A = 1` for maternal age >=35; `A = 0` otherwise.
- `S = 1` for smoker; `S = 0` for nonsmoker.
- `x = gestational weeks - 39` in **both** models.
- Main model M_L: `weight = b0 + bA*A + bS*S + bx*x + error`.
- Exploratory sensitivity model M_Q: `weight = g0 + gA*A + gS*S + gx*x + gxx*x^2 + error`.

Both adjusted models use the same 998 complete cases (132 older and 866 younger mothers). Both unadjusted comparisons use two-sided Welch tests and intervals: one uses all 1,000 births and one uses the same 998 complete cases. Pregnancy weight gain is not an adjustment variable in Q4. The original data are never modified.

## Reproduce

From the repository root, with R installed:

```sh
Rscript Q4_Analysis/question4.R
```

Only base R is needed. The default input is `02_data/ncbirths.csv`; results are written beside the script. Optional arguments override the input and output locations:

```sh
Rscript Q4_Analysis/question4.R 02_data/ncbirths.csv Q4_Analysis
```

The three report-ready figures were generated with Python. To reproduce their layout and independently reproduce the numerical results:

```sh
python -m pip install -r Q4_Analysis/requirements.txt
python Q4_Analysis/reproduce_q4.py
```

The Python script also accepts input and output paths in that order. Its default paths match the R script. Running either script may refresh generated files. R and Python row diagnostics are numerically equivalent up to floating-point precision. The scripts include checks against the report's reference dataset; they are not generic analyses for arbitrary replacement data.

## Main results

Older-minus-younger differences in mean birth weight:

| Analysis | n | Difference (lb) | 95% CI | p |
|---|---:|---:|---|---:|
| All births, unadjusted Welch | 1,000 | 0.028 | -0.273 to 0.329 | 0.853 |
| Complete cases, unadjusted Welch | 998 | 0.055 | -0.244 to 0.353 | 0.717 |
| M_L: linear gestational weeks | 998 | 0.162 | -0.042 to 0.366 | 0.120 |
| M_Q: quadratic gestational weeks | 998 | 0.160 | -0.040 to 0.359 | 0.116 |

The nested-model comparison gives F(1,993) = 49.78, p = 3.22e-12. R-squared increases from 0.4566 to 0.4826, and residual standard error falls from 1.112 to 1.086 lb. This measures in-sample improvement under conventional test assumptions, not predictive validation.

## Diagnostics and sensitivity

Both models have residual-versus-fitted, normal Q-Q, scale-location, and Cook's-distance checks. VIFs are approximately 1.00 for M_L and at most 2.09 for M_Q. HC3 age-group intervals use residual degrees of freedom for the t reference: -0.043 to 0.366 lb (M_L) and -0.047 to 0.367 lb (M_Q).

The maximum Cook's distance is 0.027 at original data row 971 in M_L and 0.362 at row 969 in M_Q. Row 969 has gestational age 20 weeks and observed birth weight 1.38 lb; its M_Q fitted weight is -1.66 lb. Temporarily omitting this record gives an age contrast of 0.135 lb (95% CI -0.064 to 0.334; n = 997). Both reported full models retain the observation. Row numbers exclude the CSV header.

Residual curvature, tail departures, and variance changes remain. The quadratic specification is a sensitivity analysis, not an adequate validated prediction model. HC3 does not correct mean-function misspecification, dependence, or unmeasured confounding. All age-group intervals include zero; this does not establish equivalence or absence of a causal effect. The estimates describe observational associations conditional on smoking and gestational age.

## Files and report mapping

| File | Purpose |
|---|---|
| `question4.R` | Complete base-R analysis, diagnostics, and sensitivity checks |
| `analysis-summary.txt` | Full R output and session information |
| `age-group-means.csv` | Descriptive group sizes, means, and SDs |
| `age-group-differences.csv` | Table Q4.1: both Welch and both adjusted comparisons |
| `coefficients.csv` | Table Q4.2: full coefficients and conventional 95% CIs |
| `model-comparison.csv`, `quadratic-F-test.csv` | Fit statistics and nested-model comparison |
| `robustness.csv`, `vif.csv` | HC3, influential-case sensitivity, and collinearity checks |
| `M_L_diagnostics.csv`, `M_Q_diagnostics.csv` | Row-level fitted values, residuals, leverage, and influence |
| `Q4_age_differences.png` | Figure Q4.1: age-group estimates and intervals |
| `Q4_shape.png` | Figure Q4.2: residual and Q-Q plots |
| `Q4_variance_influence.png` | Figure Q4.3: scale-location and Cook's-distance plots |
| `model-diagnostics.png` | Additional base-R overview of all eight diagnostic panels |
| `reproduce_q4.py`, `requirements.txt` | Reproduce exact report-figure layouts and numerical verification |
| `Q4_results.json` | Machine-readable Python numerical results and package versions |
| `report-consistency.json` | Source-data hash, report revision, figure hashes, and verification record |

![Figure Q4.1: Age-group comparisons](Q4_age_differences.png)

![Figure Q4.2: Residual and Q-Q diagnostics](Q4_shape.png)

![Figure Q4.3: Variance and influence diagnostics](Q4_variance_influence.png)
