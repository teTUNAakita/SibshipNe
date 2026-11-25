# Main-text multinomial pair model: estimator comparison and Figure 1
# Base R only. Run: source("sim_multinomial_main_figure1_analytic.R")
# Assumptions for the PRIMARY analysis:
#   independent maternal/paternal assignment; equal sharing probabilities.
# Sensitivity analysis with arbitrary r_FS is performed separately in Appendix S4.1.
#
# IMPORTANT: RB bias/RRMSE use ALL replicates; moment bias/RRMSE use
# ONLY replicates with K>0 (where the moment estimate is finite).
# The curves are therefore descriptive, NOT an equal-sample risk comparison.

set.seed(20261116)

n <- 200L
M <- choose(n, 2)
R_REPS <- 100000L
expected_K_grid <- c(0.5, 1, 2, 3, 5, 8, 12, 20)
alpha_CI <- 0.05
out_dir <- "multinomial_main_results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# RB expectation over auxiliary parental-side randomization, evaluated
# once per distinct (H,F) state. For H=F=0 this gives 2(M+1).
rb_estimate <- function(H, F, M) {
  stopifnot(length(H) == length(F), all(H >= 0), all(F >= 0), M > 0)
  states <- unique(data.frame(H = as.integer(H), F = as.integer(F)))
  factors <- vapply(seq_len(nrow(states)), function(i) {
    h <- states$H[i]
    f <- states$F[i]
    z <- 0:h
    sum(dbinom(z, size = h, prob = 0.5) / (f + z + 1))
  }, numeric(1))
  key <- paste(states$H, states$F, sep = ":")
  obs_key <- paste(H, F, sep = ":")
  2 * (M + 1) * factors[match(obs_key, key)]
}

# EXACT conditional moment bias under the multinomial pair model.
# The PGF of K=H+2F is G(z)=(p0+p1*z+p2*z^2)^M, where
# p0=P(unrelated), p1=Q_HS, p2=Q_FS. Coefficient recursion:
# P(K=0)=p0^M and for k>=0,
# P(K=k+1)=[p1*(M-k)*P(K=k)+p2*(2*M-k+1)*P(K=k-1)]
#             / [p0*(k+1)], with P(K=-1)=0.
# The relative bias is E[K]*E[1/K | K>0]-1.
# Sum until the remaining probability mass is negligible; no Monte Carlo
# and no Poisson approximation are used in this theoretical calculation.
moment_bias_conditional_exact <- function(expected_K, M, tail_tol = 1e-12) {
  N_eff <- 4 * M / expected_K
  q <- 2 / N_eff
  p2 <- q^2
  p1 <- 2 * q * (1 - q)
  p0 <- (1 - q)^2
  stopifnot(p0 > 0, p1 >= 0, p2 >= 0, M >= 1)

  pk_minus1 <- 0
  pk <- exp(M * log(p0))           # P(K=0)
  p_zero <- pk
  cum_prob <- pk
  inv_k_sum <- 0
  # In these sparse scenarios K has mean <=20; upper cap is ample.
  k_cap <- min(2 * as.integer(M),
               as.integer(ceiling(max(150, expected_K +
                                      30 * sqrt(expected_K + 1)))))
  for (k in 0:(k_cap - 1L)) {
    pk_next <- (p1 * (M - k) * pk +
                  p2 * (2 * M - k + 1) * pk_minus1) /
      (p0 * (k + 1))
    inv_k_sum <- inv_k_sum + pk_next / (k + 1)
    cum_prob <- cum_prob + pk_next
    pk_minus1 <- pk
    pk <- pk_next
    if (k + 1 > expected_K &&
        (1 - cum_prob) < tail_tol && pk_next < tail_tol) break
  }
  if (abs(1 - cum_prob) > 1e-9) {
    warning(sprintf("Moment theory truncated with remaining mass %.3g",
                    1 - cum_prob))
  }
  # E[K] = M*(Q_HS+2*Q_FS)=expected_K exactly.
  expected_K * inv_k_sum / (-expm1(M * log(p0))) - 1
}

# Approximate scaled-Poisson confidence interval adopted in the manuscript.
# For K=0, delta is unidentified; use delta=2 for the stated lower bound.
scaled_poisson_ci <- function(H, F, M, alpha = 0.05) {
  K <- H + 2 * F
  lower <- numeric(length(K))
  upper <- rep(Inf, length(K))
  positive <- K > 0
  if (any(positive)) {
    delta_hat <- (H[positive] + 4 * F[positive]) / K[positive]
    x_eff <- K[positive] / delta_hat
    lower[positive] <- 8 * M /
      (delta_hat * qchisq(1 - alpha / 2, df = 2 * (x_eff + 1)))
    upper[positive] <- 8 * M /
      (delta_hat * qchisq(alpha / 2, df = 2 * x_eff))
  }
  if (any(!positive)) lower[!positive] <- 2 * M / (-log(alpha / 2))
  list(lower = lower, upper = upper)
}

simulate_scenario <- function(expected_K, seed) {
  set.seed(seed)
  N_eff_true <- 4 * M / expected_K
  q_f <- q_m <- 2 / N_eff_true
  # Independent maternal and paternal assignments, equal sharing rates:
  Q_FS <- q_f * q_m
  Q_HS <- q_f + q_m - 2 * Q_FS  # EXACT half-sibs; excludes full-sibs
  Q_unrelated <- 1 - Q_HS - Q_FS
  r_FS <- 2 * Q_FS / (Q_HS + 2 * Q_FS)
  stopifnot(Q_FS >= 0, Q_HS >= 0, Q_unrelated >= 0,
            abs(Q_HS + Q_FS + Q_unrelated - 1) < 1e-12,
            isTRUE(all.equal(r_FS, 2 / N_eff_true)))

  counts <- rmultinom(R_REPS, size = M,
                      prob = c(Q_HS, Q_FS, Q_unrelated))
  H <- counts[1L, ]
  F <- counts[2L, ]
  K <- H + 2 * F
  finite <- K > 0

  RB <- rb_estimate(H, F, M)
  moment <- rep(Inf, R_REPS)
  moment[finite] <- 4 * M / K[finite]

  rb_error <- RB / N_eff_true - 1
  moment_error <- moment[finite] / N_eff_true - 1
  ci <- scaled_poisson_ci(H, F, M, alpha = alpha_CI)
  covered <- (ci$lower <= N_eff_true) & (N_eff_true <= ci$upper)

  # Under multinomial independence, the exact zero-kin probability is
  # P(H=0,F=0) = (1 - Q_HS - Q_FS)^M.
  p_zero_theory <- Q_unrelated^M
  # Exact finite-M theoretical relative bias of the RB estimator.
  rb_bias_theory <- -(1 - 2 / N_eff_true)^(M + 1)
  coverage <- mean(covered)

  data.frame(
    n = n, M = M, replicates = R_REPS,
    expected_K = expected_K, N_eff_true = N_eff_true,
    r_FS = r_FS,
    Q_HS = Q_HS, Q_FS = Q_FS,
    expected_H = M * Q_HS, expected_F = M * Q_FS,
    mean_H = mean(H), mean_F = mean(F), mean_K = mean(K),
    probability_K_zero = mean(!finite),
    theoretical_probability_K_zero = p_zero_theory,
    RB_relative_bias = mean(rb_error),
    RB_relative_RMSE = sqrt(mean(rb_error^2)),
    theoretical_RB_relative_bias = rb_bias_theory,
    theoretical_moment_conditional_relative_bias =
      moment_bias_conditional_exact(expected_K, M),
    moment_conditional_relative_bias = if (any(finite)) mean(moment_error) else NA_real_,
    moment_conditional_relative_RMSE = if (any(finite)) sqrt(mean(moment_error^2)) else NA_real_,
    moment_finite_replicates = sum(finite),
    moment_infinite_replicates = sum(!finite),
    CI_coverage = coverage,
    CI_coverage_MC_SE = sqrt(coverage * (1 - coverage) / R_REPS),
    CI_infinite_upper_probability = mean(is.infinite(ci$upper)),
    check.names = FALSE
  )
}

results <- do.call(rbind, lapply(seq_along(expected_K_grid), function(i) {
  ek <- expected_K_grid[i]
  message(sprintf("Scenario %d/%d: E[K] = %g", i,
                  length(expected_K_grid), ek))
  simulate_scenario(ek, seed = 20261116L + i)
}))

write.csv(results,
          file.path(out_dir, "Table_main_multinomial_8_scenarios.csv"),
          row.names = FALSE)

# Readable export for Results drafting (performance numbers in percent).
results_pct <- data.frame(
  expected_K = results$expected_K,
  N_eff_true = results$N_eff_true,
  r_FS = results$r_FS,
  RB_bias_percent = 100 * results$RB_relative_bias,
  moment_conditional_bias_percent = 100 * results$moment_conditional_relative_bias,
  moment_conditional_bias_theory_percent =
    100 * results$theoretical_moment_conditional_relative_bias,
  RB_RMSE_percent = 100 * results$RB_relative_RMSE,
  moment_conditional_RMSE_percent = 100 * results$moment_conditional_relative_RMSE,
  P_K_zero_percent = 100 * results$probability_K_zero,
  CI_coverage_percent = 100 * results$CI_coverage
)
write.csv(results_pct,
          file.path(out_dir, "main_figure1_plot_data.csv"),
          row.names = FALSE)

# Figure 1: two vertically stacked panels, log-scaled x axes.
# E[K]=12 replaces E[K]=10, requiring a fresh simulation for that scenario.
# mgp controls axis-title and tick-label distances from the axes.
# Panel A legend is placed in the upper margin, outside the plotting area.
# P(K=0) is shown on the right axis in Panel A only.
plot_figure_1 <- function(file, device = c("pdf", "png")) {
  device <- match.arg(device)
  if (device == "pdf") {
    pdf(file, width = 7.1, height = 7.7, useDingbats = FALSE)
  } else {
    png(file, width = 1420, height = 1540, res = 200)
  }
  oldpar <- par(no.readonly = TRUE)
  on.exit({par(oldpar); dev.off()}, add = FALSE)

  # Additional upper margin in A for the shared legend; no legend in B.
  layout(matrix(c(1, 2), ncol = 1), heights = c(1.10, 1))
  par(oma = c(0.3, 0.2, 0.3, 0.2), las = 1,
      cex.axis = 0.95, cex.lab = 1.05, mgp = c(2.1, 0.55, 0))

  x <- results$expected_K
  x_ticks <- c(0.5, 1, 2, 3, 5, 8, 12, 20)
  xlim <- c(0.45, 22)
  rb_color <- "#156A86"
  moment_color <- "#B64C38"
  zero_color <- "#666666"
  theory_color <- rb_color

  # Continuous theory curves from analytical expressions (not interpolation).
  # q = 2/N_eff = E[K]/(2M), for symmetric maternal/paternal sharing.
  x_smooth <- exp(seq(log(min(x)), log(max(x)), length.out = 600L))
  q_smooth <- x_smooth / (2 * M)
  # Chapman/RB bias: -(1 - 2/N_eff)^(M+1).
  rb_bias_theory_pct <- -100 * exp((M + 1) * log1p(-q_smooth))
  # Exact multinomial conditional moment bias: numerical sum of the PGF
  # coefficients, evaluated on a dense grid to obtain a smooth curve.
  moment_bias_theory_pct <- 100 * vapply(x_smooth,
    moment_bias_conditional_exact, numeric(1), M = M)
  # P(K=0) = (1-Q_HS-Q_FS)^M = (1-q)^(2M).
  p_zero_theory_pct <- 100 * exp(2 * M * log1p(-q_smooth))

  # Panel A: relative bias (left) and probability of K=0 (right).
  par(mar = c(3.5, 4.6, 5.0, 4.6))
  y_rb_bias <- 100 * results$RB_relative_bias
  y_moment_bias <- 100 * results$moment_conditional_relative_bias
  ylim_A <- range(c(y_rb_bias, y_moment_bias, rb_bias_theory_pct,
                    moment_bias_theory_pct, 0),
                  finite = TRUE) + c(-6, 6)
  plot(x, y_rb_bias, type = "n",
       xlim = xlim, ylim = ylim_A,
       log = "x", xlab = "Expected weighted kin count, E[K]",
       ylab = "Relative bias (%)", xaxt = "n")
  axis(1, at = x_ticks, labels = format(x_ticks, trim = TRUE))
  abline(h = 0, lty = 3, col = "gray60")
  # Smooth analytical bias curve; simulated biases are points only.
  lines(x_smooth, rb_bias_theory_pct,
        col = theory_color, lty = 1, lwd = 2)
  lines(x_smooth, moment_bias_theory_pct,
        col = moment_color, lty = 1, lwd = 2)
  points(x, y_rb_bias, pch = 16, cex = 1.15, col = rb_color)
  points(x, y_moment_bias, pch = 17, cex = 1.15, col = moment_color)

  # Same logarithmic x-axis for overlay. Zero-kin probability is an
  # analytical dashed curve with simulated probabilities as open circles.
  par(new = TRUE)
  plot(x, 100 * results$probability_K_zero, type = "n",
       xlim = xlim, ylim = c(0, 100), log = "x",
       axes = FALSE, xlab = "", ylab = "")
  lines(x_smooth, p_zero_theory_pct,
        col = zero_color, lty = 2, lwd = 1.5)
  points(x, 100 * results$probability_K_zero,
         pch = 1, cex = 1.05, col = zero_color)
  axis(4, at = seq(0, 100, 20), col.axis = zero_color,
       col = zero_color)
  mtext("P(K = 0) (%)", side = 4, line = 1.8, las = 0,
        col = zero_color)
  mtext("A", side = 3, adj = 0, line = 0.4, font = 2, cex = 1.3)

  # Legend in the top margin; symbols represent simulation results,
  # lines represent analytical curves.
  legend("bottomright", inset = c(0.025, 0.12),
         legend = c("RB (simulated)",
                    "RB theoretical bias",
                    "Moment (K > 0; simulated)",
                    "Moment theoretical bias (K > 0)",
                    "P(K = 0): theory + simulation"),
         col = c(rb_color, theory_color, moment_color,
                 moment_color, zero_color),
         lty = c(0, 1, 0, 1, 2),
         pch = c(16, NA, 17, NA, 1),
         lwd = c(1, 2, 1, 2, 1.5),
         ncol = 1, bty = "o", bg = "white",
         box.col = "gray65", cex = 0.67,
         x.intersp = 0.85, y.intersp = 1.05)

  # Panel B: relative RMSE. BOTH estimates are displayed as points only.
  par(mar = c(3.5, 4.6, 1.5, 4.6))
  y_rb_rmse <- 100 * results$RB_relative_RMSE
  y_moment_rmse <- 100 * results$moment_conditional_relative_RMSE
  ylim_B <- c(0, max(c(y_rb_rmse, y_moment_rmse), na.rm = TRUE) * 1.10)
  plot(x, y_rb_rmse, type = "n",
       xlim = xlim, ylim = ylim_B,
       log = "x", xlab = "Expected weighted kin count, E[K]",
       ylab = "Relative RMSE (%)", xaxt = "n")
  axis(1, at = x_ticks, labels = format(x_ticks, trim = TRUE))
  points(x, y_rb_rmse, pch = 16, cex = 1.15, col = rb_color)
  points(x, y_moment_rmse, pch = 17, cex = 1.15, col = moment_color)
  mtext("B", side = 3, adj = 0, line = 0.4, font = 2, cex = 1.3)
  invisible(NULL)
}

plot_figure_1(file.path(out_dir, "Figure1_estimator_comparison_analytic.pdf"), "pdf")
plot_figure_1(file.path(out_dir, "Figure1_estimator_comparison_analytic.png"), "png")

message("\nPrimary estimator comparison: bias and RRMSE use different inclusion sets.")
print(round(results_pct, 3), row.names = FALSE)
message("\nResults saved in: ", normalizePath(out_dir))
