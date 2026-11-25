# Appendix S4.1: Multinomial pair model
# Self-contained R script; base R only.
# Outputs: full 48-scenario summary, replicate-level optional output,
# and two figures. All calculations use delta (not phi).

set.seed(20261111)

n <- 200L
M <- choose(n, 2)
R <- 100000L
expected_K_grid <- c(0.5, 1, 2, 3, 5, 8, 12, 20)
r_FS_grid <- c(0, 0.1, 0.25, 0.5, 0.75, 1)
alpha <- 0.05
out_dir <- "multinomial_S4_1_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Rao--Blackwell estimator, vectorized by unique observed (H,F) combinations.
# This calculates exactly the binomial sum; no M+1 approximation.
rb_estimate <- function(H, F, M) {
  stopifnot(length(H) == length(F), all(H >= 0), all(F >= 0))
  states <- unique(data.frame(H = as.integer(H), F = as.integer(F)))
  factor <- vapply(seq_len(nrow(states)), function(i) {
    h <- states$H[i]
    f <- states$F[i]
    z <- 0:h
    sum(dbinom(z, size = h, prob = 0.5) / (f + z + 1))
  }, numeric(1))
  state_key <- paste(states$H, states$F, sep = ":")
  observation_key <- paste(H, F, sep = ":")
  2 * (M + 1) * factor[match(observation_key, state_key)]
}

# Scaled-Poisson 95% CI; delta=2 when K=0.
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
  if (any(!positive)) {
    lower[!positive] <- 2 * M / (-log(alpha / 2))
  }
  list(lower = lower, upper = upper)
}

summarize_one <- function(expected_K, r_FS, scenario_seed = NULL) {
  if (!is.null(scenario_seed)) set.seed(scenario_seed)
  N_eff <- 4 * M / expected_K
  Q_HS <- 4 * (1 - r_FS) / N_eff
  Q_FS <- 2 * r_FS / N_eff
  probabilities <- c(Q_HS, Q_FS, 1 - Q_HS - Q_FS)
  stopifnot(all(probabilities >= 0), abs(sum(probabilities) - 1) < 1e-12)

  draws <- rmultinom(R, size = M, prob = probabilities)
  H <- draws[1L, ]
  F <- draws[2L, ]
  K <- H + 2 * F

  RB <- rb_estimate(H, F, M)
  moment <- rep(Inf, length(K))
  moment[K > 0] <- 4 * M / K[K > 0]
  ci <- scaled_poisson_ci(H, F, M, alpha)
  covered <- ci$lower <= N_eff & N_eff <= ci$upper
  f_zero <- F == 0
  f_zero_h_positive <- f_zero & H > 0
  k_zero <- K == 0
  finite <- K > 0

  RB_error <- RB / N_eff - 1
  moment_error <- moment[finite] / N_eff - 1
  summarize_coverage <- function(selection) {
    if (!any(selection)) return(NA_real_)
    mean(covered[selection])
  }

  data.frame(
    n = n, M = M, N_eff_true = N_eff, r_FS = r_FS,
    expected_K = expected_K,
    mean_H = mean(H), mean_F = mean(F), mean_K = mean(K),
    prob_zero_kin = mean(k_zero),
    RB_relative_bias = mean(RB_error),
    RB_relative_RMSE = sqrt(mean(RB_error^2)),
    RB_median_relative_error = median(RB_error),
    moment_prob_infinite = mean(!finite),
    moment_conditional_relative_bias = if (any(finite)) mean(moment_error) else NA_real_,
    moment_conditional_relative_RMSE = if (any(finite)) sqrt(mean(moment_error^2)) else NA_real_,
    coverage = mean(covered),
    coverage_mc_se = sqrt(mean(covered) * (1 - mean(covered)) / R),
    prob_infinite_upper_CI = mean(is.infinite(ci$upper)),
    prob_F_zero = mean(f_zero),
    n_F_zero = sum(f_zero),
    coverage_conditional_F_zero = summarize_coverage(f_zero),
    n_F_zero_H_positive = sum(f_zero_h_positive),
    coverage_conditional_F_zero_H_positive = summarize_coverage(f_zero_h_positive),
    coverage_conditional_K_zero = summarize_coverage(k_zero),
    coverage_conditional_K_positive = summarize_coverage(finite),
    n_replicates = R,
    check.names = FALSE
  )
}

# Full 8 x 6 simulation grid (48 scenarios).
grid <- expand.grid(expected_K = expected_K_grid, r_FS = r_FS_grid)
summary_rows <- lapply(seq_len(nrow(grid)), function(i) {
  ans <- summarize_one(grid$expected_K[i], grid$r_FS[i])
  message(sprintf("%02d/%02d: E[K]=%g, r_FS=%g", i, nrow(grid),
                  grid$expected_K[i], grid$r_FS[i]))
  ans
})
summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(out_dir, "Table_S1_multinomial_full.csv"), row.names = FALSE)

# Focused summary useful for the Results section.
key_columns <- c("expected_K", "r_FS", "RB_relative_bias", "RB_relative_RMSE",
                 "moment_prob_infinite", "moment_conditional_relative_bias",
                 "moment_conditional_relative_RMSE", "coverage", "prob_F_zero",
                 "coverage_conditional_F_zero", "coverage_conditional_F_zero_H_positive")
write.csv(summary_table[, key_columns],
          file.path(out_dir, "multinomial_key_metrics.csv"), row.names = FALSE)

# Check theoretical Chapman/RB expected relative bias.
summary_table$theoretical_RB_relative_bias <-
  -(1 - 2 / summary_table$N_eff_true)^(M + 1)
summary_table$bias_difference_from_theory <-
  summary_table$RB_relative_bias - summary_table$theoretical_RB_relative_bias
write.csv(summary_table, file.path(out_dir, "Table_S1_multinomial_full.csv"), row.names = FALSE)


# Figures: simulation results and theoretical bias.

plot_metric <- function(metric, ylab, file_name, hline = NULL,
                        show_legend = FALSE, theory_bias = FALSE) {
  
  png(file.path(out_dir, file_name), width = 1200, height = 850, res = 160)
  on.exit(dev.off())
  
  r_values <- sort(unique(summary_table$r_FS))
  cols <- seq_along(r_values)
  
  # Theoretical relative bias (exact binomial expression)
  if (theory_bias) {
    x_theory <- seq(min(expected_K_grid), max(expected_K_grid),
                    length.out = 500)
    y_theory <- -(1 - x_theory / (2 * M))^(M + 1)
  }
  
  y_range <- summary_table[[metric]]
  if (!is.null(hline)) y_range <- c(y_range, hline)
  if (theory_bias) y_range <- c(y_range, y_theory)
  
  plot(NA,
       xlim = range(expected_K_grid),
       ylim = range(y_range, finite = TRUE),
       xlab = "Expected weighted kin count, E[K]",
       ylab = ylab,
       main = "Multinomial pair model",
       las = 1)
  
  if (!is.null(hline)) abline(h = hline, lty = 2)
  
  # Theoretical curve for Panel A
  if (theory_bias) {
    lines(x_theory, y_theory, col = "black", lwd = 2)
  }
  
  # Simulated results
  for (j in seq_along(r_values)) {
    s <- summary_table[summary_table$r_FS == r_values[j], ]
    s <- s[order(s$expected_K), ]
    
    if (theory_bias) {
      # Panel A: points only
      points(s$expected_K, s[[metric]],
             pch = 14 + j, col = cols[j], cex = 1.1)
    } else {
      # Panels B and C: points connected by lines
      lines(s$expected_K, s[[metric]],
            type = "b", pch = 14 + j, col = cols[j])
    }
  }
  
  # Legend only where requested
  if (show_legend) {
    legend("bottomright",
           legend = c(paste("r_FS =", r_values),
                      if (theory_bias) "Theoretical bias"),
           col = c(cols, if (theory_bias) "black"),
           pch = c(14 + seq_along(r_values),
                   if (theory_bias) NA_integer_),
           lty = c(rep(if (theory_bias) 0 else 1, length(r_values)),
                   if (theory_bias) 1),
           lwd = c(rep(1, length(r_values)),
                   if (theory_bias) 2),
           cex = 0.8,
           bty = "n")
  }
}

# Panel A: simulation points + theoretical curve + legend
plot_metric(
  "RB_relative_bias",
  "Relative bias (RB estimator)",
  "RB_relative_bias.png",
  hline = 0,
  show_legend = TRUE,
  theory_bias = TRUE
)

# Panel B: connected simulation results, no legend
plot_metric(
  "RB_relative_RMSE",
  "Relative RMSE (RB estimator)",
  "RB_relative_RMSE.png"
)

# Panel C: connected simulation results, no legend
plot_metric(
  "coverage",
  "Coverage of nominal 95% CI",
  "CI_coverage.png",
  hline = 0.95
)

plot_metric("coverage_conditional_F_zero", "Coverage conditional on F = 0", "CI_coverage_F_zero.png", hline = 0.95)

print(summary_table[, key_columns], row.names = FALSE)
cat("\nSaved results in:", normalizePath(out_dir), "\n")
