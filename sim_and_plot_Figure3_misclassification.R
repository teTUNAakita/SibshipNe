# False-negative correction for the Rao--Blackwellized estimator
# Figure 3: four-panel misclassification sensitivity, with and without FN correction.
# Same nine conditions, seed, and exact underlying multinomial draws as the original Figure 3.
# Panels: A uncorrected bias, B FN-corrected bias,
#         C uncorrected RMSE, D FN-corrected RMSE.
# Requires base R only; no correction of confidence intervals is attempted.
# Outputs PDF (vector), PNG (raster), and CSV (9 conditions).
set.seed(20261118)
n <- 200L
M <- as.integer(choose(n, 2))
R <- 100000L
expected_K <- 5
r_FS <- 0.1
fp_grid <- c(0, 1e-6, 1e-5)
fn_grid <- c(0, 0.1, 0.2)
out_dir <- "misclassification_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

N_eff_true <- 4 * M / expected_K
Q_HS <- expected_K * (1 - r_FS) / M
Q_FS <- expected_K * r_FS / (2 * M)
Q_U <- 1 - Q_HS - Q_FS
stopifnot(Q_U >= 0, abs(Q_HS + Q_FS + Q_U - 1) < 1e-12)

# Exact RB expectation over auxiliary binomial randomization, with arbitrary
# success probability pi.  For pi=.5 this is the original RB estimator.
# Cache unique (H,F) pairs rather than computing 100,000 sums per scenario.
rb_estimate <- function(H, F, M, pi = 0.5) {
  stopifnot(length(H) == length(F), length(pi) == 1L,
            is.finite(pi), pi >= 0, pi <= 1,
            all(H >= 0), all(F >= 0), all(H + F <= M))
  key <- paste(H, F, sep = ":")
  states <- unique(data.frame(key = key, H = as.integer(H), F = as.integer(F)))
  vals <- vapply(seq_len(nrow(states)), function(i) {
    h <- states$H[i]
    f <- states$F[i]
    z <- 0:h
    2 * (M + 1) * sum(dbinom(z, size = h, prob = pi) / (f + z + 1))
  }, numeric(1))
  vals[match(key, states$key)]
}

# Same true data across all nine error scenarios, as in the original code.
true_draws <- rmultinom(R, size = M, prob = c(Q_HS, Q_FS, Q_U))
H_true <- true_draws[1L, ]
F_true <- true_draws[2L, ]
U_true <- true_draws[3L, ]
stopifnot(all(H_true + F_true + U_true == M))

# Exact theoretical RB relative bias given independent pair classifications
# and the specified FN/FP error mechanism. This also validates the code.
# p_aux = Q_FS + Q_HS/2 + Q_U*epsilon_FP/(2*(1-epsilon_FN))
# after FN correction, with pi = 1/[2*(1-epsilon_FN)].
rb_bias_theory <- function(epsilon_FP, epsilon_FN, corrected = FALSE) {
  s <- 1 - epsilon_FN
  pi <- if (corrected) 1 / (2 * s) else 0.5
  p_obs <- Q_FS + Q_HS * s * pi + Q_U * epsilon_FP * pi
  p_true <- Q_FS + Q_HS / 2
  if (p_obs == 0) return(2 * (M + 1) / N_eff_true - 1)
  # E[RB] = 2 * (1-(1-p_obs)^(M+1)) / p_obs
  # Numerical stability uses log1p/expm1.
  normalized_mean <- (p_true / p_obs) *
    (-expm1((M + 1) * log1p(-p_obs)))
  normalized_mean - 1
}

grid <- expand.grid(false_positive_rate = fp_grid,
                    false_negative_rate = fn_grid)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  fp <- grid$false_positive_rate[i]
  fn <- grid$false_negative_rate[i]
  s <- 1 - fn
  stopifnot(s >= 0.5)  # Required for pi=1/(2s) to be a probability
  pi <- 1 / (2 * s)
  message(sprintf("%d/%d: FP=%g FN=%g pi=%.5f", i, nrow(grid), fp, fn, pi))

  B_FN <- if (fn == 0) integer(R) else rbinom(R, H_true, fn)
  B_FP <- if (fp == 0) integer(R) else rbinom(R, U_true, fp)
  H_obs <- H_true - B_FN + B_FP
  F_obs <- F_true

  est_naive <- rb_estimate(H_obs, F_obs, M, 0.5)
  est_corrected <- rb_estimate(H_obs, F_obs, M, pi)
  err_naive <- est_naive / N_eff_true - 1
  err_corr <- est_corrected / N_eff_true - 1
  data.frame(
    n = n, M = M, replicates = R,
    N_eff_true = N_eff_true, expected_K_true = expected_K,
    r_FS_true = r_FS,
    false_positive_rate = fp, false_negative_rate = fn,
    expected_FN_count = M * Q_HS * fn,
    expected_FP_count = M * Q_U * fp,
    mean_observed_H = mean(H_obs), mean_observed_F = mean(F_obs),
    pi_corrected = pi,
    RB_uncorrected_relative_bias = mean(err_naive),
    RB_corrected_relative_bias = mean(err_corr),
    RB_uncorrected_relative_RMSE = sqrt(mean(err_naive^2)),
    RB_corrected_relative_RMSE = sqrt(mean(err_corr^2)),
    RB_uncorrected_bias_MC_SE = sd(err_naive) / sqrt(R),
    RB_corrected_bias_MC_SE = sd(err_corr) / sqrt(R),
    RB_uncorrected_relative_bias_theory = rb_bias_theory(fp, fn, FALSE),
    RB_corrected_relative_bias_theory = rb_bias_theory(fp, fn, TRUE),
    RB_corrected_minus_uncorrected_bias = mean(err_corr - err_naive),
    RB_corrected_minus_uncorrected_RMSE =
      sqrt(mean(err_corr^2)) - sqrt(mean(err_naive^2))
  )
}))

# Important checks: with FN=0 both methods must coincide, regardless of FP.
stopifnot(all(abs(res$RB_corrected_relative_bias[res$false_negative_rate == 0] -
                  res$RB_uncorrected_relative_bias[res$false_negative_rate == 0]) < 1e-12))
# Theory: for FP=0 corrected bias is invariant to FN.
zero_fp <- res$false_positive_rate == 0
stopifnot(diff(range(res$RB_corrected_relative_bias_theory[zero_fp])) < 1e-12)
# All theoretical bias predictions should be within 6 estimated MC standard errors.
stopifnot(all(abs(res$RB_uncorrected_relative_bias -
                  res$RB_uncorrected_relative_bias_theory) <
              6 * res$RB_uncorrected_bias_MC_SE + 1e-10),
          all(abs(res$RB_corrected_relative_bias -
                  res$RB_corrected_relative_bias_theory) <
              6 * res$RB_corrected_bias_MC_SE + 1e-10))

out_csv <- file.path(out_dir, "Figure3_four_panel_results.csv")
write.csv(res, out_csv, row.names = FALSE)

# ----- Figure 3 (two rows x two columns) -----
# Both columns within each row share EXACTLY the same y axis limits.
# The only uncertainty assessed here is that of point estimators (bias/RMSE).
# CI coverage is intentionally omitted; no FN-corrected CI is defined.
colors <- c("#2166AC", "#B2182B", "#1B7837")
symbols <- c(16, 17, 15)
x_positions <- seq_along(fp_grid)

y_limits <- function(x, reference = NULL, min_padding = 0.25) {
  v <- range(c(x, reference), finite = TRUE)
  padding <- max(diff(v) * 0.15, min_padding)
  v + c(-padding, padding)
}

bias_lim <- y_limits(100 * c(res$RB_uncorrected_relative_bias,
                            res$RB_corrected_relative_bias),
                     reference = -100 * (1 - expected_K / (2 * M))^(M + 1))
rmse_lim <- y_limits(100 * c(res$RB_uncorrected_relative_RMSE,
                            res$RB_corrected_relative_RMSE))
reference_bias <- -100 * (1 - expected_K / (2 * M))^(M + 1)

plot_figure3 <- function() {
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))

  # Four panels only; the single legend is inside panel B.
  layout(matrix(1:4, nrow = 2, byrow = TRUE))
  par(mgp = c(1.75, 0.48, 0), tcl = -0.22, las = 1,
      cex.axis = 0.88, cex.lab = 0.96, xaxs = "i", yaxs = "i")

  draw_panel <- function(letter, column, ylimits, y_label,
                         show_y_label, show_x_axis,
                         reference = NULL) {
    # Left panel is uncorrected, right panel is FN-corrected.
    field <- paste0("RB_", column, "_relative_",
                    if (letter %in% c("A", "B")) "bias" else "RMSE")
    par(mar = c(if (show_x_axis) 3.5 else 2.15,
                3.5, 2.15, 0.8))

    plot(NA_real_, NA_real_, xlim = c(0.75, 3.25), ylim = ylimits,
         type = "n", xlab = "", ylab = "", xaxt = "n")
    # Keep tick labels in all four panels; only the axis title is bottom-row only.
    axis(1, at = x_positions, labels = expression(0, 10^{-6}, 10^{-5}))
    if (show_x_axis) {
      mtext("False-positive probability", side = 1, line = 1.5, cex = 0.91)
    }
    if (show_y_label) mtext(y_label, side = 2, line = 2.0, cex = 0.95, las = 0)
    if (!is.null(reference))
      abline(h = reference, col = "gray55", lty = 2, lwd = 1.1)

    for (j in seq_along(fn_grid)) {
      sub <- res[res$false_negative_rate == fn_grid[j], , drop = FALSE]
      sub <- sub[match(fp_grid, sub$false_positive_rate), , drop = FALSE]
      stopifnot(nrow(sub) == length(fp_grid), !anyNA(sub[[field]]))
      y <- 100 * sub[[field]]
      lines(x_positions, y, col = colors[j], lwd = 1.5)
      points(x_positions, y, col = colors[j], pch = symbols[j], cex = 1.04)
    }
    usr <- par("usr")
    text(usr[1] + 0.035 * diff(usr[1:2]),
         usr[4] - 0.055 * diff(usr[3:4]),
         letter, adj = c(0, 1), font = 2, cex = 1.12)
    if (letter == "B") {
      legend("topright", legend = paste0("FN = ", fn_grid),
             col = colors, pch = symbols, lty = 1, lwd = 1.5,
             pt.cex = 0.9, cex = 0.79, bty = "n", inset = c(0.025, 0.045),
             x.intersp = 0.65, y.intersp = 0.85)
    }
    if (letter %in% c("A", "B")) {
      mtext(if (column == "uncorrected") "Without FN correction"
            else "With FN correction",
            side = 3, line = 0.38, font = 2, cex = 0.94)
    }
  }

  draw_panel("A", "uncorrected", bias_lim, "Relative bias (%)",
             show_y_label = TRUE, show_x_axis = FALSE,
             reference = reference_bias)
  draw_panel("B", "corrected", bias_lim, "Relative bias (%)",
             show_y_label = FALSE, show_x_axis = FALSE,
             reference = reference_bias)
  draw_panel("C", "uncorrected", rmse_lim, "Relative RMSE (%)",
             show_y_label = TRUE, show_x_axis = TRUE)
  draw_panel("D", "corrected", rmse_lim, "Relative RMSE (%)",
             show_y_label = FALSE, show_x_axis = TRUE)

}

out_pdf <- file.path(out_dir, "Figure3_misclassification_4panel.pdf")
out_png <- file.path(out_dir, "Figure3_misclassification_4panel.png")
# 7.1 inches is suitable for a two-column-wide figure.
pdf(out_pdf, width = 7.1, height = 5.2, useDingbats = FALSE)
plot_figure3()
dev.off()
png(out_png, width = 2840, height = 2080, res = 400)
plot_figure3()
dev.off()

print(res[, c("false_positive_rate", "false_negative_rate",
              "RB_uncorrected_relative_bias", "RB_corrected_relative_bias",
              "RB_uncorrected_relative_RMSE", "RB_corrected_relative_RMSE")],
      row.names = FALSE)
message("Saved: ", out_csv, "; ", out_pdf, "; ", out_png)
