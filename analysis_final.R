# =====================================================================
# Distributional regression of lake chlorophyll-a (US EPA NLA 2007)
# Author: Sahar Roshan Ara
#
# Input : lakes_real.csv  (created by clean_real.R; columns lake_id, tp, tn, chl)
# Output: figures/*.png and results.txt
#
# Model 0: GAM for the mean of log(chl); constant spread
# Model 1: location-scale GAM (mgcv::gaulss); mean AND spread depend on
#          log(TP) and log(TN)
# =====================================================================
library(mgcv)
dir.create("figures", showWarnings = FALSE)
sink("results.txt", split = TRUE)

# ---- 1. Data ---------------------------------------------------------
lakes <- read.csv("lakes_real.csv")
lakes$logchl <- log(lakes$chl)
lakes$logtp  <- log(lakes$tp)
lakes$logtn  <- log(lakes$tn)
cat("Number of lakes:", nrow(lakes), "\n")
print(summary(lakes[, c("tp", "tn", "chl")]))

# ---- 2. Exploratory figures -----------------------------------------
png("figures/fig1_hist_raw.png", width = 1100, height = 750, res = 150)
hist(lakes$chl, breaks = 60, main = "Chlorophyll-a (raw values)", xlab = "chl (ug/L)")
dev.off()
png("figures/fig2_hist_log.png", width = 1100, height = 750, res = 150)
hist(lakes$logchl, breaks = 50, main = "Chlorophyll-a (after log)", xlab = "log(chl)")
dev.off()
png("figures/fig3_scatter.png", width = 1100, height = 750, res = 150)
plot(lakes$logtp, lakes$logchl, pch = 16, col = rgb(0, 0, 0, 0.25),
     xlab = "log(TP)", ylab = "log(chl)", main = "Chlorophyll vs phosphorus")
abline(lm(logchl ~ logtp, data = lakes), col = "red", lwd = 2)
dev.off()

# ---- 3. Train / test split ------------------------------------------
set.seed(1)
idx   <- sample(nrow(lakes), size = round(0.7 * nrow(lakes)))
train <- lakes[idx, ]
test  <- lakes[-idx, ]
cat("\nTrain:", nrow(train), " Test:", nrow(test), "\n")

# ---- 4. Models -------------------------------------------------------
m0 <- gam(logchl ~ s(logtp) + s(logtn), data = train)
sigma0 <- sqrt(m0$sig2)
cat("\n=== Model 0 (mean only) ===\n"); print(summary(m0))
cat("Constant spread (sd of log chl):", round(sigma0, 4), "\n")

# The spread part uses k = 4 (fewer basis functions). With the default
# basis size the optimiser reported 'step failure' on these data; k = 4
# converges fully (checked below).
m1 <- gam(list(logchl ~ s(logtp) + s(logtn),
                     ~ s(logtp, k = 4) + s(logtn, k = 4)),
          data = train, family = gaulss())
cat("\n=== Model 1 (mean + spread) ===\n"); print(summary(m1))
cat("Convergence status:", m1$outer.info$conv,
    "| max |gradient|:", signif(max(abs(m1$outer.info$grad)), 3), "\n")

# ---- 5. Predictions on test lakes -----------------------------------
p1     <- predict(m1, newdata = test, type = "response")
mu1    <- p1[, 1]
sigma1 <- 1 / p1[, 2]
mu0    <- predict(m0, newdata = test)
y      <- test$logchl
cat("\nPredicted spread (Model 1), test lakes:\n"); print(summary(sigma1))

png("figures/fig4_spread.png", width = 1400, height = 650, res = 150)
par(mfrow = c(1, 2))
plot(test$tp, sigma1, log = "x", pch = 16, col = rgb(0, 0, 0, 0.35),
     xlab = "TP (ug/L, log axis)", ylab = "predicted spread (sd)", main = "Spread vs phosphorus")
plot(test$tn, sigma1, log = "x", pch = 16, col = rgb(0, 0, 0, 0.35),
     xlab = "TN (ug/L, log axis)", ylab = "predicted spread (sd)", main = "Spread vs nitrogen")
dev.off()

# ---- 6. Forecast scores ---------------------------------------------
logscore  <- function(y, mu, sd) -mean(dnorm(y, mu, sd, log = TRUE))
crps_norm <- function(y, mu, sd) {
  z <- (y - mu) / sd
  mean(sd * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)))
}
cover90 <- function(y, mu, sd) mean(y > qnorm(0.05, mu, sd) & y < qnorm(0.95, mu, sd))
scores <- data.frame(
  model    = c("Model 0", "Model 1"),
  logscore = c(logscore(y, mu0, sigma0), logscore(y, mu1, sigma1)),
  CRPS     = c(crps_norm(y, mu0, sigma0), crps_norm(y, mu1, sigma1)),
  coverage90 = c(cover90(y, mu0, sigma0), cover90(y, mu1, sigma1)))
cat("\n=== Test-set scores (lower logscore / CRPS = better; coverage ideal 0.90) ===\n")
print(scores)

# ---- 7. Calibration (PIT) -------------------------------------------
png("figures/fig5_pit.png", width = 1300, height = 650, res = 150)
par(mfrow = c(1, 2))
hist(pnorm(y, mu0, sigma0), breaks = 10, main = "Model 0: PIT", xlab = "PIT")
hist(pnorm(y, mu1, sigma1), breaks = 10, main = "Model 1: PIT", xlab = "PIT")
dev.off()

# ---- 8. Risk: probability of exceeding a threshold -------------------
exceed <- function(thr, mu, sd) 1 - pnorm(log(thr), mu, sd)
brier  <- function(p, obs) mean((p - obs)^2)
cat("\n=== Exceedance probabilities (Brier score, lower = better) ===\n")
for (thr in c(10, 50)) {
  obs <- as.numeric(test$chl > thr)
  cat("Threshold", thr, "ug/L | observed share:", round(mean(obs), 3),
      "| Brier model 0:", round(brier(exceed(thr, mu0, sigma0), obs), 4),
      "| Brier model 1:", round(brier(exceed(thr, mu1, sigma1), obs), 4), "\n")
}

tn_levels <- quantile(lakes$tn, c(0.25, 0.5, 0.75))
tp_grid   <- exp(seq(log(5), log(500), length.out = 100))
pred_grid <- function(tn) {
  g <- data.frame(tp = tp_grid, tn = tn, logtp = log(tp_grid), logtn = log(tn))
  p <- predict(m1, newdata = g, type = "response")
  g$mu <- p[, 1]; g$sd <- 1 / p[, 2]; g
}
png("figures/fig6_exceedance.png", width = 1100, height = 750, res = 150)
plot(NA, xlim = range(tp_grid), ylim = c(0, 1), log = "x",
     xlab = "TP (ug/L, log axis)", ylab = "probability",
     main = "Probability that chlorophyll exceeds a threshold")
cols <- c("blue", "black", "red")
for (i in 1:3) {
  g <- pred_grid(tn_levels[i])
  lines(g$tp, exceed(10, g$mu, g$sd), col = cols[i], lwd = 2, lty = 1)
  lines(g$tp, exceed(50, g$mu, g$sd), col = cols[i], lwd = 2, lty = 2)
}
legend("topleft", bty = "n", lwd = 2, col = c(cols, "gray40", "gray40"), lty = c(1, 1, 1, 1, 2),
       legend = c(paste("TN =", round(tn_levels[1]), "(25th pct)"),
                  paste("TN =", round(tn_levels[2]), "(median)"),
                  paste("TN =", round(tn_levels[3]), "(75th pct)"),
                  "solid: > 10 ug/L", "dashed: > 50 ug/L"))
dev.off()

g <- pred_grid(tn_levels[2])
q05 <- exp(qnorm(0.05, g$mu, g$sd)); q50 <- exp(qnorm(0.5, g$mu, g$sd)); q95 <- exp(qnorm(0.95, g$mu, g$sd))
png("figures/fig7_band.png", width = 1100, height = 750, res = 150)
plot(lakes$tp, lakes$chl, log = "xy", pch = 16, col = rgb(0, 0, 0, 0.2),
     xlab = "TP (ug/L)", ylab = "chlorophyll-a (ug/L)",
     main = "Model 1: median and 90% band (TN at its median)")
polygon(c(g$tp, rev(g$tp)), c(q05, rev(q95)), col = rgb(1, 0, 0, 0.2), border = NA)
lines(g$tp, q50, col = "red", lwd = 2)
dev.off()

# ---- 9. Robustness: repeat with 50 different random splits ----------
cat("\n=== Robustness: 50 random train/test splits ===\n")
res <- NULL
for (s in 1:50) {
  set.seed(100 + s)
  i  <- sample(nrow(lakes), size = round(0.7 * nrow(lakes)))
  tr <- lakes[i, ]; te <- lakes[-i, ]
  a <- gam(logchl ~ s(logtp) + s(logtn), data = tr)
  b <- try(suppressWarnings(gam(list(logchl ~ s(logtp) + s(logtn),
                                           ~ s(logtp, k = 4) + s(logtn, k = 4)),
                                 data = tr, family = gaulss())), silent = TRUE)
  if (inherits(b, "try-error")) next
  pb <- predict(b, newdata = te, type = "response")
  res <- rbind(res, data.frame(
    d_logscore = logscore(te$logchl, predict(a, te), sqrt(a$sig2)) - logscore(te$logchl, pb[, 1], 1 / pb[, 2]),
    d_crps     = crps_norm(te$logchl, predict(a, te), sqrt(a$sig2)) - crps_norm(te$logchl, pb[, 1], 1 / pb[, 2])))
}
cat("Splits used:", nrow(res), "\n")
cat("Mean improvement of Model 1 over Model 0 (positive = Model 1 better)\n")
cat("  log score: mean", round(mean(res$d_logscore), 4), " sd", round(sd(res$d_logscore), 4),
    " | Model 1 better in", sum(res$d_logscore > 0), "of", nrow(res), "splits\n")
cat("  CRPS     : mean", round(mean(res$d_crps), 4), " sd", round(sd(res$d_crps), 4),
    " | Model 1 better in", sum(res$d_crps > 0), "of", nrow(res), "splits\n")
sink()
cat("Done. See results.txt and the figures folder.\n")
