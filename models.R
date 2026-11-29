# models.R -- survival models for the final paper (Sections 3 and 4).
#
# Three models (linear Cox, Cox with splines, random survival forest) are fitted
# with three nested predictor sets (A: age, sex; B: A + BMI; C: B + recorded
# diabetes, hypertension and dyslipidaemia), i.e. nine combinations.
# All nine combinations use the SAME cross-validation splits, which are created
# once before any model is fitted. All tuning (spline degrees of freedom, forest
# node size) is done inside the training folds only.
#
# Run from the repository folder:  Rscript models.R
# Run time: about 20 minutes on a laptop. All results are written to output/.

library(survival)
library(splines)
library(randomForestSRC)
data(nafld, package = "survival")
dir.create("output", showWarnings = FALSE)

# settings
HORIZON   <- 5          # prediction horizon, years
REPEATS   <- 10         # repeats of 5-fold cross-validation
K         <- 5          # folds
SPLINE_DF <- 1:4        # candidate degrees of freedom for age and BMI (1 = linear)
NODESIZES <- c(15, 30, 60)  # candidate minimum node sizes for the forest
NTREE     <- 300        # trees per forest
SEED      <- 2026


# data (same steps as eda.R) ----

cases <- subset(nafld1, id == case.id)
cases$years <- cases$futime / 365.25
for (condition in c("diabetes", "htn", "dyslipidemia")) {
  history <- subset(nafld3, event == condition & days <= 0)
  cases[[condition]] <- as.integer(cases$id %in% history$id)
}
patients <- subset(cases, !is.na(bmi))

predictor_sets <- list(
  A = c("age", "male"),
  B = c("age", "male", "bmi"),
  C = c("age", "male", "bmi", "diabetes", "htn", "dyslipidemia")
)
model_names <- c(linear_cox = "Linear Cox", spline_cox = "Spline Cox",
                 rsf = "Random survival forest")


# cross-validation splits, created once before any model is fitted ----

# folds are stratified by vital status; column r holds the folds of repeat r
make_folds <- function(data, seed) {
  set.seed(seed)
  sapply(seq_len(REPEATS), function(r) {
    fold <- integer(nrow(data))
    for (s in 0:1) {
      idx <- which(data$status == s)
      fold[idx] <- sample(rep_len(1:K, length(idx)))
    }
    fold
  })
}
folds_main <- make_folds(patients, SEED)
folds_all  <- make_folds(cases, SEED + 1)   # for the sensitivity analysis
write.csv(data.frame(id = patients$id, folds_main), "output/folds_main.csv", row.names = FALSE)


# models: each fit function returns a function that predicts S(5 | x) ----

survival_formula <- function(terms) {
  as.formula(paste("Surv(years, status) ~", paste(terms, collapse = " + ")))
}

cox_predictor <- function(fit) {
  function(newdata) {
    sf <- survfit(fit, newdata = newdata)
    as.numeric(summary(sf, times = HORIZON, extend = TRUE)$surv)
  }
}

fit_linear_cox <- function(train, vars, seed) {
  fit <- coxph(survival_formula(vars), data = train, model = TRUE)
  list(predict = cox_predictor(fit), choice = "")
}

# degrees of freedom of the splines for age and BMI chosen by AIC in the
# training fold; knots are placed at quantiles of the training fold
fit_spline_cox <- function(train, vars, seed) {
  continuous <- intersect(vars, c("age", "bmi"))
  grid <- expand.grid(rep(list(SPLINE_DF), length(continuous)))
  names(grid) <- continuous
  best <- NULL
  for (g in seq_len(nrow(grid))) {
    terms <- vars
    for (v in continuous) {
      if (grid[g, v] > 1) terms[terms == v] <- sprintf("ns(%s, df = %d)", v, grid[g, v])
    }
    fit <- coxph(survival_formula(terms), data = train, model = TRUE)
    if (is.null(best) || AIC(fit) < best$aic) {
      best <- list(fit = fit, aic = AIC(fit),
                   choice = paste(continuous, unlist(grid[g, ]), sep = "=", collapse = " "))
    }
  }
  list(predict = cox_predictor(best$fit), choice = best$choice)
}

# node size chosen by the out-of-bag error in the training fold
fit_rsf <- function(train, vars, seed) {
  dat <- train[, c("years", "status", vars)]
  best <- NULL
  for (size in NODESIZES) {
    fit <- rfsrc(survival_formula(vars), data = dat, ntree = NTREE,
                 nodesize = size, importance = "none", seed = -seed)
    err <- tail(na.omit(fit$err.rate), 1)
    if (is.null(best) || err < best$err) best <- list(fit = fit, err = err, size = size)
  }
  forest <- best$fit
  predict_fun <- function(newdata) {
    p <- predict(forest, newdata = newdata[, vars, drop = FALSE])
    column <- findInterval(HORIZON, p$time.interest)
    if (column == 0) return(rep(1, nrow(newdata)))
    as.numeric(p$survival[, column])
  }
  list(predict = predict_fun, choice = paste0("nodesize=", best$size))
}

fitters <- list(linear_cox = fit_linear_cox, spline_cox = fit_spline_cox, rsf = fit_rsf)


# evaluation at five years ----

# concordance of pairs whose earlier time is within five years
c_index_5y <- function(surv5, test) {
  concordance(Surv(years, status) ~ surv5,
              data = data.frame(test, surv5 = surv5), ymax = HORIZON)$concordance
}

# Brier score at five years with inverse probability of censoring weights;
# censoring distribution estimated by Kaplan-Meier in the test fold
brier_5y <- function(surv5, test) {
  cens <- survfit(Surv(years, 1 - status) ~ 1, data = test)
  G <- stepfun(cens$time, c(1, cens$surv))
  died <- test$years <= HORIZON & test$status == 1
  alive <- test$years > HORIZON
  w <- numeric(nrow(test))
  w[died]  <- 1 / G(test$years[died] - 1e-8)
  w[alive] <- 1 / G(HORIZON)
  mean(w * (as.numeric(died) - (1 - surv5))^2)
}

# 95% interval for a mean over repeated k-fold cross-validation with the
# correction of Nadeau and Bengio (2003): Var = (1/J + n_test/n_train) * s^2
cv_interval <- function(x) {
  J <- length(x)
  se <- sqrt((1 / J + 1 / (K - 1)) * var(x))
  m <- mean(x)
  q <- qt(0.975, df = J - 1)
  c(mean = m, lower = m - q * se, upper = m + q * se)
}


# repeated cross-validation ----

run_cv <- function(data, folds, sets, label) {
  rows <- list()
  for (r in seq_len(REPEATS)) {
    for (k in 1:K) {
      train <- data[folds[, r] != k, ]
      test  <- data[folds[, r] == k, ]
      for (set in names(sets)) {
        for (m in names(fitters)) {
          start <- proc.time()[["elapsed"]]
          model <- fitters[[m]](train, sets[[set]], seed = SEED + 100 * r + k)
          seconds <- proc.time()[["elapsed"]] - start
          surv5 <- model$predict(test)
          rows[[length(rows) + 1]] <- data.frame(
            sample = label, repeat_id = r, fold = k, set = set, model = m,
            c_index = c_index_5y(surv5, test), brier = brier_5y(surv5, test),
            seconds = seconds, choice = model$choice)
        }
      }
      # reference model: the same Kaplan-Meier risk for everyone
      km <- summary(survfit(Surv(years, status) ~ 1, data = train),
                    times = HORIZON, extend = TRUE)$surv
      rows[[length(rows) + 1]] <- data.frame(
        sample = label, repeat_id = r, fold = k, set = "none", model = "null_km",
        c_index = NA, brier = brier_5y(rep(km, nrow(test)), test),
        seconds = NA, choice = "")
      cat(sprintf("[%s] repeat %d/%d, fold %d/%d done\n", label, r, REPEATS, k, K))
    }
  }
  do.call(rbind, rows)
}

cv_main <- run_cv(patients, folds_main, predictor_sets, "main")
# sensitivity analysis: set A needs no BMI, so it can use all 3,545 NAFLD cases
cv_all <- run_cv(cases, folds_all, predictor_sets["A"], "all_cases")
write.csv(rbind(cv_main, cv_all), "output/cv_metrics.csv", row.names = FALSE)


# summaries ----

sink("output/results_summary.txt", split = TRUE)
f3 <- function(x) sprintf("%.3f", x)

values <- function(cv, set, model, metric) {
  x <- cv[cv$set == set & cv$model == model, ]
  x <- x[order(x$repeat_id, x$fold), ]
  x[[metric]]
}

cat("Patients:", nrow(patients), " deaths:", sum(patients$status),
    " splits:", REPEATS, "x", K, "\n\n")
cat("Null (Kaplan-Meier) Brier score:",
    f3(cv_interval(cv_main$brier[cv_main$model == "null_km"])), "\n\n")

# performance of each combination
perf <- do.call(rbind, lapply(names(predictor_sets), function(s) {
  do.call(rbind, lapply(names(model_names), function(m) {
    ci_c <- cv_interval(values(cv_main, s, m, "c_index"))
    ci_b <- cv_interval(values(cv_main, s, m, "brier"))
    x <- cv_main[cv_main$set == s & cv_main$model == m, ]
    data.frame(set = s, model = m,
               c = ci_c[["mean"]], c_low = ci_c[["lower"]], c_up = ci_c[["upper"]],
               brier = ci_b[["mean"]], brier_low = ci_b[["lower"]], brier_up = ci_b[["upper"]],
               seconds = mean(x$seconds))
  }))
}))
cat("Five-year concordance and Brier score (mean and corrected 95% interval):\n")
print(perf, digits = 3, row.names = FALSE)
write.csv(perf, "output/table_performance.csv", row.names = FALSE)

# tuning choices made inside the training folds
cat("\nTuning choices in the training folds (number of folds):\n")
for (s in names(predictor_sets)) for (m in c("spline_cox", "rsf")) {
  tab <- table(cv_main$choice[cv_main$set == s & cv_main$model == m])
  cat(sprintf("  set %s, %s: %s\n", s, m, paste(names(tab), tab, sep = " -> ", collapse = "; ")))
}

# paired differences from linear Cox on the same test patients
diffs <- do.call(rbind, lapply(c("c_index", "brier"), function(metric) {
  do.call(rbind, lapply(names(predictor_sets), function(s) {
    do.call(rbind, lapply(c("spline_cox", "rsf"), function(m) {
      d <- values(cv_main, s, m, metric) - values(cv_main, s, "linear_cox", metric)
      ci <- cv_interval(d)
      data.frame(metric = metric, set = s, comparison = paste(m, "- linear_cox"),
                 mean = ci[["mean"]], lower = ci[["lower"]], upper = ci[["upper"]])
    }))
  }))
}))
cat("\nPaired differences from linear Cox:\n")
print(diffs, digits = 3, row.names = FALSE)

# main question: does the advantage over linear Cox grow as predictors are added?
cat("\nChange in the advantage over linear Cox (difference-in-differences):\n")
for (metric in c("c_index", "brier")) for (to in c("B", "C")) for (m in c("spline_cox", "rsf")) {
  adv <- function(s) values(cv_main, s, m, metric) - values(cv_main, s, "linear_cox", metric)
  ci <- cv_interval(adv(to) - adv("A"))
  cat(sprintf("  %-7s %s minus A, %-10s %s (%s to %s)\n", metric, to, m,
              f3(ci[1]), f3(ci[2]), f3(ci[3])))
}
for (m in c("spline_cox", "rsf")) {
  adv <- function(s) values(cv_main, s, m, "c_index") - values(cv_main, s, "linear_cox", "c_index")
  ci <- cv_interval(adv("C") - adv("B"))
  cat(sprintf("  c_index C minus B, %-10s %s (%s to %s)\n", m, f3(ci[1]), f3(ci[2]), f3(ci[3])))
}

# gain of each model from adding predictors
cat("\nGain in concordance within each model:\n")
for (pair in list(c("A", "B"), c("B", "C"), c("A", "C"))) for (m in names(model_names)) {
  ci <- cv_interval(values(cv_main, pair[2], m, "c_index") - values(cv_main, pair[1], m, "c_index"))
  cat(sprintf("  %s -> %s, %-10s %s (%s to %s)\n", pair[1], pair[2], m,
              f3(ci[1]), f3(ci[2]), f3(ci[3])))
}

# sensitivity analysis
cat("\nSensitivity analysis, set A on all", nrow(cases), "NAFLD cases:\n")
for (m in names(model_names)) {
  ci <- cv_interval(values(cv_all, "A", m, "c_index"))
  cat(sprintf("  %-10s C = %s (%s to %s)\n", m, f3(ci[1]), f3(ci[2]), f3(ci[3])))
}
ci <- cv_interval(values(cv_all, "A", "rsf", "c_index") - values(cv_all, "A", "linear_cox", "c_index"))
cat(sprintf("  rsf - linear_cox: %s (%s to %s)\n", f3(ci[1]), f3(ci[2]), f3(ci[3])))


# predictor effects in the whole analysis sample ----

cox_c <- coxph(Surv(years, status) ~ I(age / 10) + male + I(bmi / 5) + diabetes +
                 htn + dyslipidemia, data = patients)
cat("\nHazard ratios, linear Cox with set C (age per 10 years, BMI per 5 kg/m2):\n")
print(round(exp(cbind(HR = coef(cox_c), confint(cox_c))), 2))
cat("Proportional hazards test, global p =",
    signif(cox.zph(cox_c)$table["GLOBAL", "p"], 2), "\n")

# is the effect of BMI or age non-linear?
cox_bmi <- update(cox_c, . ~ . - I(bmi / 5) + ns(bmi, df = 3))
cox_age <- update(cox_c, . ~ . - I(age / 10) + ns(age, df = 3))
cat("Likelihood-ratio test of a non-linear BMI effect: p =",
    signif(anova(cox_c, cox_bmi)[2, "Pr(>|Chi|)"], 2), "\n")
cat("Likelihood-ratio test of a non-linear age effect: p =",
    signif(anova(cox_c, cox_age)[2, "Pr(>|Chi|)"], 2), "\n")
bmi_grid <- c(20, 25, 30, 35, 40, 45, 50)
new <- data.frame(age = 52, male = 0, bmi = bmi_grid, diabetes = 0, htn = 0, dyslipidemia = 1)
lp <- predict(cox_bmi, newdata = new, type = "lp")
cat("Hazard ratio by BMI, relative to BMI 30 (spline Cox, set C):\n")
print(data.frame(bmi = bmi_grid, hr = round(exp(lp - lp[bmi_grid == 30]), 2)), row.names = FALSE)
bmi_group <- cut(patients$bmi, c(-Inf, 25, 30, 35, Inf), right = FALSE)
cat("Median age by BMI group:\n")
print(tapply(patients$age, bmi_group, median))

# forest permutation importance
forest <- rfsrc(Surv(years, status) ~ age + male + bmi + diabetes + htn + dyslipidemia,
                data = patients, ntree = NTREE, nodesize = 30, importance = "permute",
                seed = -SEED)
cat("\nRandom survival forest permutation importance (set C):\n")
print(round(sort(forest$importance, decreasing = TRUE), 4))
sink()


# table rows for the paper ----

tex_number <- function(x) {
  ifelse(x < 0, paste0("$-$", sprintf("%.3f", abs(x))), sprintf("%.3f", abs(x)))
}
tex_ci <- function(m, lo, hi) sprintf("%s [%s, %s]", tex_number(m), tex_number(lo), tex_number(hi))
short_names <- c(linear_cox = "Linear Cox", spline_cox = "Spline Cox", rsf = "RSF")
rows <- character()
for (s in names(predictor_sets)) {
  for (m in names(model_names)) {
    p <- perf[perf$set == s & perf$model == m, ]
    d <- diffs[diffs$metric == "c_index" & diffs$set == s & diffs$comparison == paste(m, "- linear_cox"), ]
    rows <- c(rows, sprintf("%s & %s & %s & %s & %s & %.2f \\\\",
      if (m == "linear_cox") s else "", short_names[[m]],
      tex_ci(p$c, p$c_low, p$c_up),
      if (nrow(d)) tex_ci(d$mean, d$lower, d$upper) else "reference",
      tex_ci(p$brier, p$brier_low, p$brier_up), p$seconds))
  }
  if (s != "C") rows <- c(rows, "\\addlinespace")
}
writeLines(rows, "output/table_performance.tex")


# figure for the paper ----

colours <- c(linear_cox = "#1b6ca8", spline_cox = "#2e9e5b", rsf = "#d1495b")
symbols <- c(linear_cox = 16, spline_cox = 17, rsf = 15)
pdf("output/fig_performance.pdf", width = 6.5, height = 2.8, pointsize = 10)
par(mfrow = c(1, 2), mar = c(4, 4.2, 1.8, 0.6), mgp = c(2.5, 0.7, 0))

# (a) concordance of each model
# extra space at the bottom for the legend
y_range <- range(perf$c_low, perf$c_up)
plot(NA, xlim = c(0.7, 3.3), ylim = y_range - c(0.45 * diff(y_range), 0), xaxt = "n",
     xlab = "Predictor set", ylab = "Five-year concordance")
axis(1, at = 1:3, labels = c("A", "B", "C"))
title("(a) Concordance", adj = 0, line = 0.5, font.main = 1, cex.main = 1)
for (j in seq_along(model_names)) {
  m <- names(model_names)[j]
  p <- perf[perf$model == m, ]
  x <- 1:3 + (j - 2) * 0.12
  lines(x, p$c, col = colours[m], lwd = 1.5)
  arrows(x, p$c_low, x, p$c_up, angle = 90, code = 3, length = 0.03, col = colours[m])
  points(x, p$c, col = colours[m], pch = symbols[m])
}
legend("bottom", model_names, col = colours, pch = symbols, lwd = 1.5,
       bty = "n", cex = 0.9)

# (b) paired difference from linear Cox
d <- diffs[diffs$metric == "c_index", ]
plot(NA, xlim = c(0.7, 3.3), ylim = range(d$lower, d$upper, 0), xaxt = "n",
     xlab = "Predictor set", ylab = "Difference in concordance")
axis(1, at = 1:3, labels = c("A", "B", "C"))
abline(h = 0, lty = 2, col = "grey40")
title("(b) Difference from linear Cox", adj = 0, line = 0.5, font.main = 1, cex.main = 1)
for (m in c("spline_cox", "rsf")) {
  p <- d[d$comparison == paste(m, "- linear_cox"), ]
  x <- 1:3 + if (m == "rsf") 0.08 else -0.08
  lines(x, p$mean, col = colours[m], lwd = 1.5)
  arrows(x, p$lower, x, p$upper, angle = 90, code = 3, length = 0.03, col = colours[m])
  points(x, p$mean, col = colours[m], pch = symbols[m])
}
invisible(dev.off())

writeLines(capture.output(sessionInfo()), "output/session_info.txt")
cat("Done. Results are in the output/ folder.\n")
