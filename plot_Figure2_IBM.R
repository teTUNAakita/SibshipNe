# Figure 2: individual-based simulations at E[K] approximately 5.
# Input: summary CSV from sim_individual_S4_2.R (96 parameter combinations).
# Output: one three-panel PDF and PNG. Base R only; no simulations are rerun.
# Usage: source("plot_Figure2_IBM_sparse_rho_v4_panel_legends.R")
# Or:    Rscript plot_Figure2_IBM_sparse_rho_v4_panel_legends.R /path/to/Table_S2_individual_full.csv

# ---- Input / output -------------------------------------------------------
# CSV location relative to this R script:
#   individual_S4_2_full/Table_S2_individual_full.csv
# An optional command-line path can override the default.
args <- commandArgs(trailingOnly = TRUE)
script_file <- NULL
for (frame in rev(sys.frames())) {
  if (!is.null(frame$ofile)) {
    script_file <- frame$ofile
    break
  }
}
if (is.null(script_file)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) script_file <- sub("^--file=", "", file_arg[1L])
}
SCRIPT_DIR <- if (!is.null(script_file)) dirname(normalizePath(script_file)) else getwd()
CSV_FILE <- if (length(args) >= 1L) args[1L] else file.path(
  SCRIPT_DIR, "individual_S4_2_full", "Table_S2_individual_full.csv")
if (!file.exists(CSV_FILE)) {
  stop("Input CSV not found: ", CSV_FILE,
       "\nExpected relative to the R script: individual_S4_2_full/Table_S2_individual_full.csv")
}
OUT_DIR <- dirname(normalizePath(CSV_FILE))
OUT_BASE <- file.path(OUT_DIR, "Figure2_IBM_sparse_rho_vertical")

# ---- Load and validate ----------------------------------------------------
d <- read.csv(CSV_FILE, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("n", "N_eff_target", "rho_input", "expected_K_nominal",
              "RB_relative_bias", "observed_pair_VMR", "coverage", "replicates", "M")
missing <- setdiff(required, names(d))
if (length(missing)) stop("Missing CSV columns: ", paste(missing, collapse = ", "))

# Four design combinations with E[K] ~= 5 (six rho values per combination).
design <- data.frame(n = c(100L, 200L, 400L, 800L),
                     N_eff_target = c(4000, 16000, 64000, 256000))
d$design_id <- match(paste(d$n, d$N_eff_target),
                     paste(design$n, design$N_eff_target))
s <- d[!is.na(d$design_id), , drop = FALSE]
s <- s[order(s$design_id, s$rho_input), , drop = FALSE]
rho_levels <- c(0.005, 0.01, 0.02, 0.05, 0.2, 1)
if (nrow(s) != 24L || anyNA(s[, required]) ||
    any(table(s$design_id) != length(rho_levels)) ||
    any(vapply(split(s$rho_input, s$design_id),
               function(x) !isTRUE(all.equal(sort(x), rho_levels)), logical(1)))) {
  stop("Expected exactly four design combinations x six rho values (24 rows).")
}
if (any(abs(s$expected_K_nominal - 5) > 0.1))
  stop("Selected scenarios do not all have E[K] approximately 5.")

# ---- Display settings -----------------------------------------------------
# Single-column 3-panel layout for a two-column journal.
# Place a single legend in the upper-right corner of panel A.
# No lines connect simulated values: each point represents 10,000 replicates.
# Small horizontal offsets in log(rho) separate overlapping series visually.
colors <- c("#23649A", "#C35E28", "#35856D", "#8B64A3")
pch <- c(16, 17, 15, 18)
x_factors <- c(0.945, 0.981, 1.020, 1.060)
# Plotmath labels: render "eff" as a true subscript (N[eff]), not literal text.
series_labels <- as.expression(lapply(seq_len(nrow(design)), function(i) {
  n_i <- design$n[i]
  ne_i <- design$N_eff_target[i]
  bquote(n == .(n_i) * ", " ~ N[eff] == .(ne_i))
}))

xlim <- c(min(rho_levels) * 0.80, max(rho_levels) * 1.32)
x_ticks <- rho_levels
x_tick_labels <- c("0.005", "0.01", "0.02", "0.05", "0.2", "1")

# Exact pair-independent RB relative bias at each selected scenario.
# As all E[K] and M are nearly aligned, show their mean as one reference line.
rb_theory <- -100 * (1 - s$expected_K_nominal / (2 * s$M))^(s$M + 1)
rb_ref <- mean(rb_theory)

padded <- function(x, extra = 0.14) {
  z <- range(x, finite = TRUE)
  pad <- max(diff(z) * extra, 0.005)
  c(z[1] - pad, z[2] + pad)
}

# ---- Plot -----------------------------------------------------------------
draw_figure <- function() {
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  par(mfrow = c(3, 1), mar = c(2.45, 3.85, 1.05, 0.45),
      oma = c(1.8, 0, 0, 0), mgp = c(2.1, 0.55, 0),
      tcl = -0.25, las = 1, cex.axis = 0.94, cex.lab = 1.04)
  panels <- list(
    list(name = "A", col = "RB_relative_bias", scale = 100,
         ylab = "RB relative bias (%)", ref = rb_ref),
    list(name = "B", col = "observed_pair_VMR", scale = 1,
         ylab = "Var(K) / E[K]", ref = 1),
    list(name = "C", col = "coverage", scale = 100,
         ylab = "95% CI coverage (%)", ref = 95)
  )

  for (a in panels) {
    yy <- s[[a$col]] * a$scale
    limits <- padded(c(yy, a$ref))
    if (a$name == "C") limits <- c(min(94.0, limits[1]), max(100.0, limits[2]))
    plot(NA_real_, NA_real_, log = "x", xlim = xlim, ylim = limits,
         xaxt = "n", xlab = "",
         ylab = a$ylab, bty = "l", xaxs = "i", yaxs = "r")
    axis(1, at = x_ticks, labels = x_tick_labels, cex.axis = 0.94)
    abline(h = a$ref, lty = 2, col = "gray55", lwd = 1.5)
    for (j in seq_len(nrow(design))) {
      z <- s[s$design_id == j, , drop = FALSE]
      points(z$rho_input * x_factors[j], z[[a$col]] * a$scale,
             pch = pch[j], col = colors[j], cex = 1.16)
    }
    # One legend only, in panel A; slightly larger than the previous 0.76.
    if (a$name == "A") {
      legend("topright", legend = series_labels, col = colors, pch = pch,
             pt.cex = 1.02, cex = 0.88, ncol = 1,
             bty = "o", bg = "white", box.col = "gray75", box.lwd = 0.7,
             inset = c(0.008, 0.018), x.intersp = 0.55, y.intersp = 0.98)
    }
    mtext(a$name, side = 3, adj = 0, line = -0.3, font = 2, cex = 1.15)
  }
  mtext(expression(rho == N[eff]/N), side = 1, outer = TRUE,
        line = 0.3, cex = 1.04)
}

pdf(paste0(OUT_BASE, ".pdf"), width = 3.6, height = 7.25,
    useDingbats = FALSE, family = "Helvetica")
draw_figure()
dev.off()

png(paste0(OUT_BASE, ".png"), width = 1080, height = 2175, res = 300)
draw_figure()
dev.off()

# Save the exact 24 rows plotted for reproducibility.
write.csv(s[, setdiff(names(s), "design_id"), drop = FALSE],
          paste0(OUT_BASE, "_data.csv"), row.names = FALSE)
message("Input: ", normalizePath(CSV_FILE))
message("Plotted: ", nrow(s), " rows (4 designs x 6 rho values)")
message("Mean pair-independent RB bias reference: ", sprintf("%.3f%%", rb_ref))
message("Output PDF: ", paste0(OUT_BASE, ".pdf"))
message("Output PNG: ", paste0(OUT_BASE, ".png"))
