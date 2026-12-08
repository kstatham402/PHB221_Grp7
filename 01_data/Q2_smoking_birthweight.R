# PHB 221 - Connor Dam
# Is maternal smoking associated with lower birth weight?
# Run from the repository root with ncbirths.csv in 01_data/.
# Uses base R only. Figures are saved in figures/Q2/.

nc <- read.csv("01_data/ncbirths.csv")
nc$smoker <- factor(nc$habit, levels = c("nonsmoker", "smoker"))

# Group counts and mean birth weights
cat("\nGROUP SUMMARY\n")
with(nc, print(table(smoker)))
with(nc, print(tapply(weight, smoker, mean, na.rm = TRUE)))

# One-sided Welch t-test: mean_smoker < mean_nonsmoker
cat("\nWELCH T-TEST\n")
with(nc, print(t.test(weight[smoker == "smoker"],
                      weight[smoker == "nonsmoker"],
                      alternative = "less")))

# Adjust for gestational age, maternal age, and pregnancy weight gain
fit <- lm(weight ~ smoker + weeks + mage + gained, data = nc)
cat("\nADJUSTED REGRESSION\n")
print(summary(fit))
cat("\nTWO-SIDED 95% CONFIDENCE INTERVALS\n")
print(confint(fit))

# One-sided test of beta_smoker < 0
t_smoke <- coef(summary(fit))["smokersmoker", "t value"]
cat("\nONE-SIDED SMOKING P-VALUE\n")
print(pt(t_smoke, df.residual(fit)))

# VIFs: each predictor occupies one design-matrix column
X <- model.matrix(fit)[, -1, drop = FALSE]
cat("\nVARIANCE INFLATION FACTORS\n")
print(diag(solve(cor(X))))
cat("\nTHREE LARGEST COOK'S DISTANCES (ORIGINAL ROW LABELS)\n")
print(head(sort(cooks.distance(fit), decreasing = TRUE), 3))

# Save separate diagnostic plots at 300 DPI
figure_dir <- file.path("figures", "Q2")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot_number, filename) {
  png(file.path(figure_dir, filename),
      width = 2700, height = 2100, res = 300, bg = "white")
  on.exit(dev.off())
  par(mar = c(5, 5, 4, 2), cex.lab = 1.2, cex.axis = 1.1)
  plot(fit, which = plot_number)
}

save_plot(1, "residuals_vs_fitted.png")
save_plot(2, "normal_qq_plot.png")
save_plot(4, "cooks_distance.png")
cat("\nFigures saved in", normalizePath(figure_dir), "\n")
