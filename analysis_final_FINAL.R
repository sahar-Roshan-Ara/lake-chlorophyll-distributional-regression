# Advancing Environmental Risk Prediction through Distributional Regression
# Sahar Roshan Ara | US EPA NLA 2007 chlorophyll-a
# Run from FINAL_FILES after clean_real_FINAL.R with Rscript --vanilla.
suppressPackageStartupMessages(library(mgcv))
options(digits = 12, width = 110)
dir.create("figures", showWarnings = FALSE)
dir.create("supplement", showWarnings = FALSE)
lakes <- read.csv("lakes_real_FINAL.csv", colClasses = c("character", rep("numeric", 3)))
stopifnot(!anyNA(lakes), !anyDuplicated(lakes$lake_id),
          all(vapply(lakes[c("tp", "tn", "chl")], function(x) all(is.finite(x) & x > 0), TRUE)))
lakes <- transform(lakes, logchl = log(chl), logtp = log(tp), logtn = log(tn))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
repeated_seeds <- 101:150
seeds <- c(1L, repeated_seeds)

mean_formula <- logchl ~ s(logtp) + s(logtn)
# Preserve the original smoothing selectors in the primary reproduction.
# The REML Gaussian baseline is fitted separately as a sensitivity comparison.
model0 <- function(data, method = "GCV.Cp") {
  gam(mean_formula, data = data, family = gaussian(), method = method)
}
model1 <- function(data, default_basis = FALSE) {
  scale_formula <- if (default_basis) ~ s(logtp) + s(logtn) else
    ~ s(logtp, k = 4) + s(logtn, k = 4)
  gam(list(mean_formula, scale_formula), data = data, family = gaulss(), method = "REML")
}

fit_and_record <- function(fit, model, seed) {
  warnings <- character()
  obj <- tryCatch(withCallingHandlers(fit, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = identity)
  failed <- inherits(obj, "error")
  outer <- if (failed) NULL else obj$outer.info
  # The gaulss fit has outer.info but no top-level converged flag in mgcv 1.9-1.
  converged <- if (failed) FALSE else if (is.null(outer$conv)) {
    isTRUE(obj$converged) && isTRUE(obj$mgcv.conv$fully.converged)
  } else identical(outer$conv, "full convergence") && !identical(obj$converged, FALSE)
  status <- if (failed) "fit error" else if (is.null(outer$conv)) {
    if (converged) "magic converged" else "magic did not converge"
  } else outer$conv
  list(fit = if (failed) NULL else obj,
       diagnostics = data.frame(seed = seed, model = model, converged = converged,
                                status = status,
                                max_abs_gradient = if (length(outer$grad)) max(abs(outer$grad)) else NA_real_,
                                warnings = paste(unique(warnings), collapse = " | "),
                                error = if (failed) conditionMessage(obj) else ""))
}

predictions <- function(fit, test, model, variable_scale, seed) {
  if (is.null(fit)) {
    mu <- sd <- rep(NA_real_, nrow(test))
  } else if (variable_scale) {
    p <- predict(fit, newdata = test, type = "response")
    mu <- p[, 1]
    sd <- 1 / p[, 2]  # gaulss response outputs inverse standard deviation in column 2.
  } else {
    mu <- as.numeric(predict(fit, newdata = test, type = "response"))
    sd <- rep(sqrt(fit$sig2), length(mu))
  }
  data.frame(seed = seed, model = model, lake_id = test$lake_id, chl = test$chl,
             log_chl = test$logchl, mu = mu, sd = sd)
}

exceed <- function(threshold, mu, sd) pnorm(log(threshold), mu, sd, lower.tail = FALSE)

score <- function(pred) {
  with(pred, {
    z <- (log_chl - mu) / sd
    valid <- all(is.finite(mu) & is.finite(sd) & sd > 0 & is.finite(z))
    if (!valid) {
      log_score <- crps <- coverage90 <- brier10 <- brier50 <- skewness <- NA_real_
    } else {
      log_score <- -mean(dnorm(log_chl, mu, sd, log = TRUE))
      crps <- mean(sd * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)))
      coverage90 <- mean(log_chl >= qnorm(0.05, mu, sd) & log_chl <= qnorm(0.95, mu, sd))
      brier10 <- mean((exceed(10, mu, sd) - (chl > 10))^2)
      brier50 <- mean((exceed(50, mu, sd) - (chl > 50))^2)
      centered <- z - mean(z)
      skewness <- mean(centered^3) / mean(centered^2)^(3 / 2)
    }
    data.frame(seed = seed[1], model = model[1], n_test = length(chl),
               events10 = sum(chl > 10), events50 = sum(chl > 50), valid = valid,
               log_score = log_score, crps = crps, coverage90 = coverage90,
               brier10 = brier10, brier50 = brier50, skewness = skewness)
  })
}

run_split <- function(seed) {
  set.seed(seed)
  selected <- sample.int(nrow(lakes), size = round(0.7 * nrow(lakes)))
  train <- lakes[selected, ]
  test <- lakes[-selected, ]
  stopifnot(length(intersect(train$lake_id, test$lake_id)) == 0L)
  fits <- list(fit_and_record(model0(train), "Model 0", seed),
               fit_and_record(model1(train), "Model 1", seed),
               fit_and_record(model0(train, "REML"), "Model 0 REML", seed))
  if (seed == 1L) {
    fits[[4]] <- fit_and_record(model1(train, default_basis = TRUE), "Model 1 default k", seed)
  }
  pred <- lapply(fits, function(rec) {
    label <- rec$diagnostics$model
    predictions(rec$fit, test, label, startsWith(label, "Model 1"), seed)
  })
  list(predictions = do.call(rbind, pred),
       scores = do.call(rbind, lapply(pred, score)),
       diagnostics = do.call(rbind, lapply(fits, function(rec) rec$diagnostics)),
       main = if (seed == 1L) list(train = train, test = test, fits = fits) else NULL)
}

outputs <- lapply(seeds, run_split)
combine <- function(name) do.call(rbind, lapply(outputs, `[[`, name))
all_scores <- combine("scores")
all_predictions <- combine("predictions")
diagnostics <- combine("diagnostics")
write_supplement <- function(data, label) {
  write.csv(data, file.path("supplement", paste0(label, "_FINAL.csv")), row.names = FALSE)
}
write_supplement(all_predictions, "held_out_predictions")
write_supplement(all_scores, "split_scores")
write_supplement(diagnostics, "fit_diagnostics")

main <- outputs[[1]]$main
train <- main$train
test <- main$test
primary_models <- c("Model 0", "Model 1")
main_scores <- subset(all_scores, seed == 1L & model %in% primary_models)
stopifnot(nrow(main_scores) == 2L, all(main_scores$valid),
          all(subset(diagnostics, seed == 1L & model %in% primary_models)$converged))

summarize_splits <- function(baseline, only_converged) {
  base <- subset(all_scores, seed %in% repeated_seeds & model == baseline)
  alt <- subset(all_scores, seed %in% repeated_seeds & model == "Model 1")
  stopifnot(identical(base$seed, alt$seed))
  valid <- base$valid & alt$valid
  if (only_converged) {
    good <- function(label) subset(diagnostics, model == label & converged)$seed
    valid <- valid & base$seed %in% good(baseline) & alt$seed %in% good("Model 1")
  }
  metrics <- c("log_score", "crps", "coverage90", "brier10", "brier50")
  do.call(rbind, lapply(metrics, function(metric) {
    a <- base[[metric]][valid]
    b <- alt[[metric]][valid]
    delta <- a - b
    data.frame(baseline = baseline, sample = if (only_converged) "converged" else "finite",
               metric = metric, eligible = sum(valid), mean_model0 = mean(a),
               mean_model1 = mean(b), mean_difference = mean(delta), sd_difference = sd(delta),
               model1_better = if (metric == "coverage90") NA_integer_ else sum(delta > 0))
  }))
}
repeats <- rbind(summarize_splits("Model 0", FALSE), summarize_splits("Model 0", TRUE),
                 summarize_splits("Model 0 REML", FALSE), summarize_splits("Model 0 REML", TRUE))
write_supplement(repeats, "repeated_split_summary")

m0 <- main$fits[[1]]$fit
m1 <- main$fits[[2]]$fit
test_pred <- subset(all_predictions, seed == 1L & model %in% primary_models)
a <- subset(test_pred, model == "Model 0")
b <- subset(test_pred, model == "Model 1")
stopifnot(identical(a$lake_id, test$lake_id), identical(b$lake_id, test$lake_id))
scale_terms <- summary(m1)$s.table[3:4, , drop = FALSE]
study <- c(training_n = nrow(train), test_n = nrow(test), chl_min = min(lakes$chl),
           chl_q1 = unname(quantile(lakes$chl, 0.25)), chl_median = median(lakes$chl),
           chl_q3 = unname(quantile(lakes$chl, 0.75)), chl_max = max(lakes$chl),
           tn_median = median(lakes$tn), model0_sd = sqrt(m0$sig2),
           model0_adj_r2_train = summary(m0)$r.sq,
           model1_sd_min = min(b$sd), model1_sd_q1 = unname(quantile(b$sd, 0.25)),
           model1_sd_median = median(b$sd), model1_sd_q3 = unname(quantile(b$sd, 0.75)),
           model1_sd_max = max(b$sd), scale_tp_p = scale_terms[1, ncol(scale_terms)],
           scale_tn_p = scale_terms[2, ncol(scale_terms)])
write_supplement(data.frame(item = names(study), value = unname(study)), "study_summary")

# Figures. Predictions and figure settings for fixed TN use training predictors only.
# The training convex hull limits the displayed TP/TN slices. Interior areas can still be sparse.
ink <- "#183234"
teal <- "#126D67"
orange <- "#A44926"
pale <- "#9ABBB8"
points_col <- adjustcolor(ink, alpha.f = 0.32)
figure <- function(name, draw, width = 1170, height = 760, panels = c(1, 1)) {
  png(file.path("figures", paste0(name, "_FINAL.png")), width = width, height = height,
      res = 145, bg = "white")
  on.exit(dev.off())
  par(mfrow = panels, mar = c(4.5, 4.6, 3.0, 1.0), las = 1, bty = "l",
      col.axis = ink, col.lab = ink, col.main = ink, family = "sans", tcl = -0.24)
  draw()
}

figure("fig1_hist_raw", function() {
  hist(lakes$chl, breaks = 60, col = pale, border = "white",
       main = "Observed chlorophyll-a", xlab = "Chlorophyll-a (ug/L)")
})
figure("fig2_hist_log", function() {
  hist(lakes$logchl, breaks = 50, col = pale, border = "white",
       main = "Observed log chlorophyll-a", xlab = "Natural log of chlorophyll-a (ug/L)")
})
figure("fig3_scatter", function() {
  plot(lakes$logtp, lakes$logchl, pch = 16, col = points_col, xlab = "log(TP)",
       ylab = "log(chlorophyll-a)", main = "Chlorophyll-a and total phosphorus")
  abline(lm(logchl ~ logtp, data = lakes), col = orange, lwd = 2)
})
figure("fig4_spread", function() {
  plot(test$tp, b$sd, log = "x", pch = 16, col = points_col, xlab = "TP (ug/L)",
       ylab = "Predicted log-scale SD", main = "Spread vs phosphorus", ylim = range(b$sd, a$sd))
  abline(h = a$sd[1], col = orange, lty = 2, lwd = 2)
  plot(test$tn, b$sd, log = "x", pch = 16, col = points_col, xlab = "TN (ug/L)",
       ylab = "Predicted log-scale SD", main = "Spread vs nitrogen", ylim = range(b$sd, a$sd))
  abline(h = a$sd[1], col = orange, lty = 2, lwd = 2)
}, width = 1460, height = 650, panels = c(1, 2))

figure("fig5_pit", function() {
  breaks <- seq(0, 1, by = 0.1)
  pits <- lapply(list(a, b), function(p) hist(pnorm(p$log_chl, p$mu, p$sd),
                                             breaks = breaks, plot = FALSE))
  common_limit <- c(0, max(vapply(pits, function(h) max(h$density), numeric(1))) * 1.10)
  for (i in seq_along(pits)) {
    plot(pits[[i]], freq = FALSE, col = pale, border = "white", ylim = common_limit,
         main = primary_models[i], xlab = "Probability integral transform", ylab = "Density")
    abline(h = 1, col = orange, lty = 2, lwd = 2)
  }
}, width = 1460, height = 650, panels = c(1, 2))

tn_levels <- as.numeric(quantile(train$tn, c(0.25, 0.5, 0.75)))
hull_order <- chull(train$logtp, train$logtn)
hull <- train[c(hull_order, hull_order[1]), c("logtp", "logtn")]
slice <- function(tn) {
  lo <- head(hull, -1L)
  hi <- tail(hull, -1L)
  logtn <- log(tn)
  crosses <- (lo$logtn <= logtn & hi$logtn > logtn) | (hi$logtn <= logtn & lo$logtn > logtn)
  left <- lo[crosses, ]
  right <- hi[crosses, ]
  fraction <- (logtn - left$logtn) / (right$logtn - left$logtn)
  tp_crossings <- left$logtp + fraction * (right$logtp - left$logtp)
  # Retain the original display window within the training hull.
  bounds <- c(max(min(tp_crossings), log(5)), min(max(tp_crossings), log(500)))
  stopifnot(all(is.finite(bounds)), diff(bounds) > 0)
  grid <- data.frame(logtp = seq(bounds[1], bounds[2], length.out = 150), logtn = logtn)
  pred <- predict(m1, newdata = grid, type = "response")
  data.frame(tp = exp(grid$logtp), tn = tn, mu = pred[, 1], sd = 1 / pred[, 2])
}
slices <- lapply(tn_levels, slice)
write_supplement(do.call(rbind, slices), "training_hull_slices")
figure("fig6_exceedance", function() {
  colors <- c(teal, ink, orange)
  plot(NA, xlim = c(5, 500), ylim = c(0, 1), log = "x", xlab = "TP (ug/L)",
       ylab = "Model 1 exceedance probability", main = "Risk curves at three training TN quantiles")
  for (i in seq_along(slices)) {
    g <- slices[[i]]
    lines(g$tp, exceed(10, g$mu, g$sd), col = colors[i], lwd = 2)
    lines(g$tp, exceed(50, g$mu, g$sd), col = colors[i], lwd = 2, lty = 2)
  }
  legend("topleft", legend = sprintf("TN %s = %.1f ug/L", c("Q1", "median", "Q3"), tn_levels),
         col = colors, lwd = 2, bty = "n", cex = 0.8)
  legend("bottomright", legend = c("> 10 ug/L", "> 50 ug/L"), lwd = 2, lty = 1:2,
         col = ink, bty = "n", cex = 0.8)
})
figure("fig7_band", function() {
  g <- slices[[2]]
  q05 <- exp(qnorm(0.05, g$mu, g$sd))
  q95 <- exp(qnorm(0.95, g$mu, g$sd))
  plot(test$tp, test$chl, type = "n", log = "xy", ylim = range(test$chl, q05, q95),
       xlab = "TP (ug/L)", ylab = "Chlorophyll-a (ug/L)",
       main = "Model 1 median and 90% interval at median TN")
  polygon(c(g$tp, rev(g$tp)), c(q05, rev(q95)), col = adjustcolor(teal, alpha.f = 0.22), border = NA)
  points(test$tp, test$chl, pch = 16, col = points_col)
  lines(g$tp, exp(g$mu), col = teal, lwd = 2)
})
figure("fig8_residual_qq", function() {
  residuals <- lapply(list(a, b), function(p) (p$log_chl - p$mu) / p$sd)
  common <- range(unlist(residuals), qnorm(ppoints(nrow(test))))
  for (i in seq_along(residuals)) {
    qqnorm(residuals[[i]], pch = 16, col = points_col, main = primary_models[i],
           xlab = "Standard normal quantiles", ylab = "Held-out standardized residuals",
           xlim = common, ylim = common)
    abline(0, 1, col = orange, lty = 2, lwd = 2)
  }
}, width = 1460, height = 650, panels = c(1, 2))

writeLines(capture.output(sessionInfo()), "supplement/session_info_FINAL.txt")
writeLines(capture.output({
  cat("NLA 2007 | Distributional regression for lake chlorophyll-a\n")
  cat("Prediction target: one first/index visit per lake. TP/TN/chlorophyll-a in ug/L.\n")
  cat("Primary split seed 1. Repeat seeds 101–150. Mersenne-Twister/Inversion/Rejection.\n\n")
  cat("Analytical lakes:", nrow(lakes), " Training:", nrow(train), " Test:", nrow(test), "\n")
  print(summary(lakes[c("tp", "tn", "chl")]))
  cat("\nPrimary fit summaries (training data)\n")
  print(summary(m0))
  print(summary(m1))
  cat("\nSeed-1 convergence (gradient applies to outer optimizer where available)\n")
  print(subset(diagnostics, seed == 1L), row.names = FALSE)
  cat("\nSeed-1 test scores, including sensitivity fits\n")
  cat("Log score and CRPS are on natural-log chlorophyll-a. Brier uses original-scale events.\n")
  cat("Skewness is the third standardized central moment of held-out standardized residuals.\n")
  print(subset(all_scores, seed == 1L), row.names = FALSE)
  cat("\nSeed-1 spread, smooth summaries and sample statistics\n")
  print(study)
  cat("\nRepeats: positive Model 0 minus Model 1 differences favor Model 1 for loss scores.\n")
  cat("Coverage has a 0.90 target. Split SDs describe overlapping resamples.\n")
  print(repeats, row.names = FALSE)
  cat("\nConvergence failures and warnings across all fitted models\n")
  print(subset(diagnostics, !converged | nzchar(warnings) | nzchar(error)), row.names = FALSE)
}), "results_FINAL.txt")
cat("Wrote results_FINAL.txt, figures, and supplementary predictions and diagnostics.\n")
