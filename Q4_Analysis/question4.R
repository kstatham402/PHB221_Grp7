# Q4: maternal age group and birth weight. Base R only.
# From the repository root: Rscript Q4_Analysis/question4.R
# Optional: Rscript question4.R path/to/ncbirths.csv path/to/output
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep('^--file=', commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub('^--file=', '', script_arg[1])))
source_path <- if (length(args) >= 1) args[1] else file.path(script_dir, '..', '02_data', 'ncbirths.csv')
out <- if (length(args) >= 2) args[2] else script_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(source_path, na.strings = c('NA', ''))
stopifnot(all(c('weight', 'mage', 'mature', 'habit', 'weeks') %in% names(d)))
stopifnot(all(na.omit(d$habit) %in% c('smoker', 'nonsmoker')))
stopifnot(all((d$mage >= 35) == (d$mature == 'mature mom'), na.rm = TRUE))
d$row <- seq_len(nrow(d)) # Original CSV data row, excluding the header.
d$A <- as.integer(d$mage >= 35)
d$S <- ifelse(is.na(d$habit), NA_integer_, as.integer(d$habit == 'smoker'))
d$x <- d$weeks - 39
d$x2 <- d$x^2
observed <- d[complete.cases(d[, c('weight', 'A')]), ]
cc <- d[complete.cases(d[, c('weight', 'A', 'S', 'x')]), ]
M_L <- lm(weight ~ A + S + x, data = cc)
M_Q <- lm(weight ~ A + S + x + x2, data = cc)
models <- list(M_L = M_L, M_Q = M_Q)
save_csv <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
welch <- function(dat, label) {
  older <- dat$weight[dat$A == 1]; younger <- dat$weight[dat$A == 0]
  z <- t.test(older, younger, var.equal = FALSE)
  data.frame(analysis = label, n = nrow(dat), estimate = mean(older) - mean(younger),
             lower = z$conf.int[1], upper = z$conf.int[2], p = z$p.value)
}
contrast <- function(m, label) {
  ci <- confint(m, 'A')
  data.frame(analysis = label, n = nobs(m), estimate = unname(coef(m)['A']),
             lower = ci[1], upper = ci[2], p = coef(summary(m))['A', 'Pr(>|t|)'])
}
differences <- rbind(welch(observed, 'Unadjusted: all births (Welch)'),
                     welch(cc, 'Unadjusted: complete cases (Welch)'),
                     contrast(M_L, 'Adjusted: linear weeks'), contrast(M_Q, 'Adjusted: quadratic weeks'))
save_csv(differences, 'age-group-differences.csv')
group_means <- do.call(rbind, lapply(c(0, 1), function(a) {
  y <- observed$weight[observed$A == a]
  data.frame(age_group = if (a == 0) 'Under 35' else '35 or older', n = length(y), mean_lb = mean(y), sd_lb = sd(y))
}))
save_csv(group_means, 'age-group-means.csv')
coefficients <- do.call(rbind, lapply(names(models), function(label) {
  m <- models[[label]]; z <- coef(summary(m)); ci <- confint(m)
  data.frame(model = label, term = rownames(z), estimate = z[, 1], se = z[, 2],
             t = z[, 3], p = z[, 4], lower = ci[, 1], upper = ci[, 2], row.names = NULL)
}))
save_csv(coefficients, 'coefficients.csv')
metrics <- do.call(rbind, lapply(names(models), function(label) {
  m <- models[[label]]; s <- summary(m); cook <- cooks.distance(m)
  data.frame(model = label, n = nobs(m), residual_df = df.residual(m), rss = sum(resid(m)^2),
             r_squared = s$r.squared, adjusted_r_squared = s$adj.r.squared, residual_se = s$sigma,
             max_cook = max(cook), max_cook_row = cc$row[which.max(cook)], max_leverage = max(hatvalues(m)))
}))
save_csv(metrics, 'model-comparison.csv')
nested <- anova(M_L, M_Q)
f_test <- data.frame(df_num = nested$Df[2], df_den = df.residual(M_Q), F = nested$F[2], p = nested$`Pr(>F)`[2])
save_csv(f_test, 'quadratic-F-test.csv')
hc3 <- function(m, label) {
  X <- model.matrix(m); bread <- solve(crossprod(X))
  v <- (resid(m) / (1 - hatvalues(m)))^2
  V <- bread %*% crossprod(X, sweep(X, 1, v, '*')) %*% bread
  se <- sqrt(V['A', 'A']); b <- unname(coef(m)['A']); margin <- qt(.975, df.residual(m)) * se
  data.frame(analysis = label, n = nobs(m), estimate = b, lower = b - margin, upper = b + margin,
             p = 2 * pt(-abs(b / se), df.residual(m)))
}
influential_row <- cc$row[which.max(cooks.distance(M_Q))]
M_Q_delete <- lm(weight ~ A + S + x + x2, data = cc[cc$row != influential_row, ])
robustness <- rbind(hc3(M_L, 'M_L: HC3, residual-df t reference'),
                    hc3(M_Q, 'M_Q: HC3, residual-df t reference'),
                    contrast(M_Q_delete, paste('M_Q: temporarily exclude original row', influential_row)))
save_csv(robustness, 'robustness.csv')
vifs <- do.call(rbind, lapply(names(models), function(label) {
  X <- model.matrix(models[[label]])[, -1, drop = FALSE]
  data.frame(model = label, term = colnames(X), vif = sapply(seq_len(ncol(X)), function(j)
    1 / (1 - summary(lm(X[, j] ~ X[, -j, drop = FALSE]))$r.squared)))
}))
save_csv(vifs, 'vif.csv')
for (label in names(models)) {
  m <- models[[label]]
  save_csv(data.frame(row = cc$row, fitted = fitted(m), residual = resid(m),
                     standardized_residual = rstandard(m), leverage = hatvalues(m), cooks_distance = cooks.distance(m)),
           paste0(label, '_diagnostics.csv'))
}
png(file.path(out, 'model-diagnostics.png'), width = 1800, height = 2200, res = 180)
par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))
for (which_plot in c(1, 2, 3, 4)) for (label in names(models))
  plot(models[[label]], which = which_plot, main = label, sub.caption = '', id.n = 0)
dev.off()
capture.output({
  cat('Q4 FINAL REPORT ANALYSIS\nSource: 02_data/ncbirths.csv\n')
  cat('A = 1 for maternal age >=35; S = 1 for smoker; x = weeks - 39. Weight in lb.\n')
  cat('All births:', nrow(d), '; complete cases:', nrow(cc), '\n')
  cat('Complete-case age counts (0 = under 35, 1 = 35+):\n'); print(table(cc$A))
  print(group_means); print(differences)
  cat('\nM_L: weight = intercept + A + S + x + error\n'); print(summary(M_L))
  cat('\nM_Q sensitivity: weight = intercept + A + S + x + x2 + error\n'); print(summary(M_Q))
  print(coefficients); print(metrics); print(nested); print(robustness); print(vifs)
  cat('\nMost influential quadratic-model observation (original data row):\n')
  print(cc[cc$row == influential_row, c('row', 'mage', 'weeks', 'habit', 'weight')])
  cat('Fitted birth weight at this observation:', predict(M_Q, cc[cc$row == influential_row, ]), 'lb\n')
  cat('\nInterpretation: all maternal-age confidence intervals include zero. This is not evidence of equivalence or of no causal effect.\n')
  cat('Quadratic weeks improves in-sample fit but gives a negative fitted weight at the 20-week observation.\n')
  cat('Residual curvature/tail departures and mild variance changes remain. Treat M_Q as sensitivity, not a validated prediction model.\n')
  cat('Row deletion is a sensitivity check only: both full models retain all complete cases. Independence is a study-design assumption.\n')
  cat('HC3 addresses heteroscedasticity, not incorrect mean structure or unmeasured confounding.\n\n')
  print(sessionInfo())
}, file = file.path(out, 'analysis-summary.txt'))
stopifnot(nrow(cc) == 998, abs(coef(M_L)['A'] - .1618454375309) < 1e-10,
          abs(f_test$F - 49.7824578476) < 1e-8)
cat('Q4 analysis completed and report reference checks passed.\n')
