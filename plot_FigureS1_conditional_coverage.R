# Figure S1: conditional 95% CI coverage given F = 0
# Run from the directory containing multinomial_S4_1_results/.
# Input: multinomial_S4_1_results/Table_S1_multinomial_full.csv
# Outputs are written to the same directory. Base R only.

input_file <- file.path("multinomial_S4_1_results", "Table_S1_multinomial_full.csv")
if (!file.exists(input_file)) {
  stop("Input CSV not found: ", input_file,
       "\nRun this script from the project directory containing multinomial_S4_1_results/.")
}

dat <- read.csv(input_file, check.names = FALSE)
needed <- c("expected_K", "r_FS", "coverage_conditional_F_zero", "n_F_zero")
missing <- setdiff(needed, names(dat))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

r_levels <- c(0, 0.1, 0.25, 0.5, 0.75, 1)
x_levels <- sort(unique(dat$expected_K))
if (length(x_levels) != 8L || !identical(as.numeric(x_levels),
                                         c(0.5, 1, 2, 3, 5, 8, 12, 20))) {
  warning("Expected E[K] levels 0.5, 1, 2, 3, 5, 8, 12, 20; found: ",
          paste(x_levels, collapse = ", "))
}
if (any(duplicated(dat[c("expected_K", "r_FS")]))) {
  stop("Duplicate E[K] x r_FS combinations in CSV")
}

colors <- c("black", "#D64B64", "#40B83A", "#2494F2", "#25CDD8", "#D529C1")
pchs <- c(15, 16, 17, 18, 16, 16)
labels <- c("0", "0.10", "0.25", "0.50", "0.75", "1.00")

plot_figure <- function() {
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  par(mar = c(4.5, 4.9, 1.9, 0.75), mgp = c(2.7, 0.75, 0),
      las = 1, tcl = -0.28, cex.axis = 0.98, cex.lab = 1.03)

  plot(NA_real_, NA_real_, type = "n", xlim = c(0.0, 20.7),
       ylim = c(-0.045, 1.04), xaxs = "i", yaxs = "i",
       xlab = "Expected weighted kin count, E[K]",
       ylab = "Coverage conditional on F = 0",
       xaxt = "n", yaxt = "n")
  axis(1, at = c(0, 5, 10, 15, 20))
  axis(2, at = seq(0, 1, 0.2), labels = sprintf("%.1f", seq(0, 1, 0.2)))
  abline(h = 0.95, col = "gray30", lwd = 1.15, lty = 2)

  for (j in seq_along(r_levels)) {
    ss <- dat[abs(dat$r_FS - r_levels[j]) < 1e-9, , drop = FALSE]
    ss <- ss[order(ss$expected_K), , drop = FALSE]
    if (!nrow(ss)) stop("No rows for r_FS = ", r_levels[j])
    # Avoid connecting missing/undefined coverage values.
    yy <- ss$coverage_conditional_F_zero
    yy[ss$n_F_zero == 0] <- NA_real_
    lines(ss$expected_K, yy, col = colors[j], lwd = 1.3)
    points(ss$expected_K, yy, col = colors[j], pch = pchs[j], cex = 1.13)
  }

  # Place legend inside the unused lower-left area; no overlap with data.
  legend(x = 0.6, y = 0.79,
         title = expression(r[FS]),
         legend = labels, col = colors, pch = pchs,
         lty = 1, lwd = 1.3, pt.cex = 1.08,
         cex = 0.86, x.intersp = 0.65, y.intersp = 0.93,
         bty = "o", bg = "white", box.col = "gray75")
}

out_dir <- dirname(input_file)
pdf(file.path(out_dir, "Figure_S1_conditional_F_zero.pdf"),
    width = 6.7, height = 4.7, useDingbats = FALSE)
plot_figure()
dev.off()

png(file.path(out_dir, "Figure_S1_conditional_F_zero.png"),
    width = 2010, height = 1410, res = 300)
plot_figure()
dev.off()

message("Figure S1 saved to: ", out_dir)
