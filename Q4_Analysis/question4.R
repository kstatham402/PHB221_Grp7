# PHB221 Group 7 | Q4: maternal age group and infant birth weight
# Run with base R: Rscript question4.R [path/to/ncbirths.csv] [output-directory]
# Run from Q4_Analysis to use the group's checked-in CSV.
# Data dictionary: https://www.openintro.org/book/statdata/index.php?data=nc
args <- commandArgs(trailingOnly = TRUE)
repo_data <- file.path("..", "01_data", "ncbirths.csv")
source_path <- if (length(args)) {
  args[1]
} else if (file.exists(repo_data)) {
  repo_data
} else {
  "https://www.openintro.org/book/statdata/nc.csv"
}
out <- if (length(args) >= 2) args[2] else "q4-results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
births <- read.csv(source_path, na.strings = c("NA", ""), strip.white = TRUE)
required <- c("mage", "mature", "weight", "habit", "weeks")
stopifnot(all(required %in% names(births)))

# The reference group is mothers under 35. Verify the existing group against age.
age_labels <- c("younger mom", "mature mom")
smoking_labels <- c("nonsmoker", "smoker")
stopifnot(all(na.omit(births$mature) %in% age_labels),
          all(na.omit(births$habit) %in% smoking_labels))
known_age <- complete.cases(births[c("mage", "mature")])
stopifnot(all((births$mature[known_age] == "mature mom") == (births$mage[known_age] >= 35)))
births$age_group <- factor(births$mature, levels = age_labels, labels = c("under35", "35plus"))
births$habit <- factor(births$habit, levels = smoking_labels)
group_summary <- do.call(rbind, lapply(split(births$weight, births$age_group), function(x) {
  x <- x[!is.na(x)]
  c(n = length(x), mean_lb = mean(x), sd_lb = sd(x))
}))
write.csv(group_summary, file.path(out, "age-group-means.csv"))

# All observed weights are eligible for the crude comparison, older minus younger.
observed <- subset(births, !is.na(age_group) & !is.na(weight))
welch <- with(observed, t.test(weight[age_group == "35plus"], weight[age_group == "under35"]))
model_variables <- c("weight", "age_group", "habit", "weeks")
cc <- births[complete.cases(births[model_variables]), ]
model <- lm(weight ~ age_group + habit + weeks, data = cc)
age_term <- "age_group35plus"
lm_contrast <- function(fit) {
  c(estimate = unname(coef(fit)[age_term]), unname(confint(fit, age_term)),
    p = unname(coef(summary(fit))[age_term, "Pr(>|t|)"]))
}
contrasts <- rbind(
  "Unadjusted, all available" = c(unname(welch$estimate[1] - welch$estimate[2]),
                                   welch$conf.int[1:2], welch$p.value),
  "Unadjusted, common sample" = lm_contrast(lm(weight ~ age_group, data = cc)),
  "Adjusted for smoking and weeks" = lm_contrast(model)
)
colnames(contrasts) <- c("difference_lb", "ci_low", "ci_high", "two_sided_p")
write.csv(data.frame(n = c(nrow(observed), nrow(cc), nrow(cc)), contrasts),
          file.path(out, "age-group-differences.csv"))

# Check whether allowing curvature in gestational age changes the age comparison.
curved <- update(model, . ~ . + I((weeks - 39)^2))
png(file.path(out, "model-diagnostics.png"), width = 1400, height = 1000, res = 140)
par(mfrow = c(2, 2))
plot(model)
invisible(dev.off())
log_text <- capture.output({
  cat("Births:", nrow(births), "| Complete cases:", nobs(model), "\n")
  print(colSums(is.na(births[model_variables])))
  print(table(cc$age_group))
  print(group_summary)
  print(contrasts)
  print(summary(model))
  print(confint(model))
  cat("\nSensitivity model with a quadratic term for gestational weeks:\n")
  print(lm_contrast(curved))
  cat("Largest Cook's distance:", max(cooks.distance(model)), "\n")
  print(sessionInfo())
})
writeLines(log_text, file.path(out, "analysis-summary.txt"))
cat(paste(log_text, collapse = "\n"), "\n")
