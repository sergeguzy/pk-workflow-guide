###############################################################################################
#  QC STEP 16 - Nonparametric step
#
#  Does:      Reads and reports the nonparametric distribution of the random effects.
#  Input:     A fit run with the nonparametric step
#  Output:    NONPAR_SUMMARY.csv, NONPAR_SUPPORT.csv, NONPAR_PLOTS.pdf
#  Check:     The support point probabilities add up to 1
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_has_nonpar, fm_nonpar_density, fm_nonpar_peaks, fm_nonpar_report
###############################################################################################

#>>> QC piece S26: lines 5282-5382 of step3_make_mmdl_from_mdl.R

# ============================================================================
# NONPARAMETRIC STEP of a fit (Phoenix NPEM, run by the engine after the parametric fit when the estimation settings
# have numIterNonParametric > 0; as NONMEM $NONPARAMETRIC). The parametric fit assumes eta ~ Normal(0, omega); the
# nonparametric step drops that assumption: the distribution of the random effects is a set of SUPPORT POINTS (one
# per subject to start) with probabilities. Engine files: nonParSupportResult.csv (points + p), nonParStackedResult.csv
# (distribution of each eta), nonParEtaResult.csv (each subject's etas = mean over the points, weighted by how well
# each point fits that subject), nonParOverallResult.csv (mean and covariance of the nonparametric distribution).
# This report compares the two distributions:
#   - variance: nonparametric vs omega; a large difference = the normal shape does not fit;
#   - shape: the largest distance between the nonparametric cumulative distribution and the normal one (0 - 1);
#     above 1.36 / sqrt(number of subjects) (Kolmogorov, 5 %) it is not normal (skewed, heavy tails, or subgroups: see the plot);
#   - subgroups: two or more peaks in the smoothed distribution, each with at least 10 % of the subjects
# Output in out_dir: NONPAR_SUMMARY.csv, NONPAR_SUPPORT.csv, NONPAR_INDIVIDUAL_ETAS.csv, NONPAR_PLOTS.pdf / .png, nonpar_result.rds
# ============================================================================
fm_has_nonpar <- function(fit_dir) file.exists(file.path(fit_dir, "nonParSupportResult.csv"))

# smoothed nonparametric density of one eta (support points x, probabilities p; Gaussian kernel of width f * SD of the
# parametric fit) and its peaks: data frame at (eta of the peak), mass (share of the subjects between the valleys);
# peaks with less than min_mass are dropped. f = 0.5 found the two clearance groups of example 69 and one peak elsewhere.
fm_nonpar_density <- function(x, p, w, f = 0.5, n = 512) { p <- p / sum(p); bw <- f * sqrt(w)
  g <- seq(min(x) - 3 * bw, max(x) + 3 * bw, length.out = n)
  list(x = g, y = vapply(g, function(z) sum(p * stats::dnorm(z, x, bw)), 0)) }
fm_nonpar_peaks <- function(x, p, w, f = 0.5, min_mass = 0.1) { p <- p / sum(p); D <- fm_nonpar_density(x, p, w, f)
  s <- diff(sign(diff(D$y))); pk <- which(s == -2) + 1; vl <- which(s == 2) + 1
  if (!length(pk)) return(NULL)
  cuts <- c(-Inf, D$x[vl], Inf)
  mass <- vapply(pk, function(i) { k <- findInterval(D$x[i], cuts); sum(p[x > cuts[k] & x <= cuts[k + 1]]) }, 0)
  r <- data.frame(at = D$x[pk], mass = mass); r[r$mass >= min_mass, , drop = FALSE] }

fm_nonpar_report <- function(fit_dir, out_dir) {
  fd <- normalizePath(fit_dir, winslash = "/", mustWork = FALSE)
  if (!fm_has_nonpar(fd)) { cat("   no nonparametric results in", fd, "(set numIterNonParametric > 0 in the estimation settings).\n"); return(invisible(NULL)) }
  hr(sprintf("NONPARAMETRIC DISTRIBUTION OF THE RANDOM EFFECTS - %s", basename(fd)))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(out_dir, winslash = "/")
  rdc <- function(f) tryCatch(utils::read.csv(file.path(fd, f), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  sup <- rdc("nonParSupportResult.csv"); stk <- rdc("nonParStackedResult.csv"); ind <- rdc("nonParEtaResult.csv"); ovl <- rdc("nonParOverallResult.csv")
  om <- rdc("omega.csv")
  if (is.null(sup) || !nrow(sup)) { cat("   the support file is empty.\n"); return(invisible(NULL)) }
  etas <- setdiff(names(sup), c("Scenario", "p"))
  # parametric omega (diagonal) from omega.csv: the rows after "Omega", one per eta
  om_var <- stats::setNames(rep(NA_real_, length(etas)), etas)
  if (!is.null(om) && "Label" %in% names(om)) for (e in etas) { i <- which(om$Label == e)[1]
    if (!is.na(i) && e %in% names(om)) om_var[[e]] <- suppressWarnings(as.numeric(om[[e]][i])) }
  p <- sup$p / sum(sup$p)
  nsub <- if (!is.null(ind)) nrow(ind) else nrow(sup); kcrit <- max(0.08, 1.36 / sqrt(nsub))      # Kolmogorov 5 % limit
  # nonparametric mean / variance of each eta (from the support points), and the distance to the normal cdf
  S <- do.call(rbind, lapply(etas, function(e) { x <- sup[[e]]; m <- sum(p * x); v <- sum(p * (x - m)^2)
    o <- order(x); xs <- x[o]; cp <- cumsum(p[o]); w <- om_var[[e]]
    ks <- if (is.finite(w) && w > 0) max(abs(cp - stats::pnorm(xs, 0, sqrt(w))), abs(c(0, utils::head(cp, -1)) - stats::pnorm(xs, 0, sqrt(w)))) else NA_real_
    # subgroups: the peaks of the smoothed distribution (each peak with at least 10 % of the subjects)
    pk <- if (is.finite(w) && w > 0) fm_nonpar_peaks(x, p, w) else NULL
    sub2 <- !is.null(pk) && nrow(pk) >= 2
    nt <- c(if (is.finite(ks) && ks > kcrit) sprintf("not normal (distance > %.2f)", kcrit),
            if (sub2) sprintf("%d groups: peaks at %s (%s of the subjects); parameter of each group / that of the largest group (exp(eta) form) = %s", nrow(pk), paste(signif(pk$at, 3), collapse = " and "),
                              paste(sprintf("%.0f %%", 100 * pk$mass), collapse = " / "), paste(sprintf("%.2g", exp(pk$at - pk$at[which.max(pk$mass)])), collapse = " / ")),
            if (is.finite(w) && w > 0 && (v / w > 1.5 || v / w < 0.67)) sprintf("variance x %.2f of omega", v / w))
    data.frame(Eta = e, `Omega (parametric variance)` = signif(w, 4), `Nonparametric mean` = signif(m, 3), `Nonparametric variance` = signif(v, 4),
               `Variance ratio` = signif(v / w, 3), `Distance to the normal (0-1)` = round(ks, 3),
               Note = if (length(nt)) paste(nt, collapse = "; ") else sprintf("close to the normal distribution (distance < %.2f)", kcrit), check.names = FALSE) }))
  utils::write.csv(S, file.path(rd, "NONPAR_SUMMARY.csv"), row.names = FALSE, na = "")
  sp <- sup[order(-sup$p), setdiff(names(sup), "Scenario"), drop = FALSE]; utils::write.csv(sp, file.path(rd, "NONPAR_SUPPORT.csv"), row.names = FALSE)
  if (!is.null(ind)) utils::write.csv(ind[, setdiff(names(ind), "Scenario"), drop = FALSE], file.path(rd, "NONPAR_INDIVIDUAL_ETAS.csv"), row.names = FALSE)
  # plots: one panel per eta = nonparametric cumulative distribution (steps) vs the normal one (curve), the support
  # probabilities as spikes; last panel: the smoothed density of the least normal eta vs the normal density (subgroups = 2 peaks)
  worst <- S$Eta[which.max(replace(S[[6]], !is.finite(S[[6]]), -1))]
  pl <- function() { n <- length(etas) + 1L; nc <- min(3L, n)
    graphics::par(mfrow = c(ceiling(n / nc), nc), mar = c(4, 4, 3.2, 1), oma = c(1.6, 0, 0, 0))
    for (e in etas) { x <- sup[[e]]; o <- order(x); xs <- x[o]; cp <- cumsum(p[o]); w <- om_var[[e]]
      r <- range(c(xs, if (is.finite(w) && w > 0) c(-3, 3) * sqrt(w))); g <- seq(r[1], r[2], length.out = 200)
      graphics::plot(c(r[1], xs, r[2]), c(0, cp, 1), type = "s", lwd = 2, col = "#1f5f8b", xlab = e, ylab = "Cumulative probability", main = "", ylim = c(0, 1))
      graphics::title(main = e, line = 1.6)
      if (is.finite(w) && w > 0) graphics::lines(g, stats::pnorm(g, 0, sqrt(w)), col = "#d62728", lwd = 2, lty = 2)
      graphics::segments(xs, 0, xs, p[o] / max(p) * 0.25, col = "grey40", lwd = 2)
      s <- S[S$Eta == e, ]; graphics::mtext(sprintf("distance %.2f (limit %.2f), variance ratio %.2f", s[[6]], kcrit, s[[5]]), side = 3, line = 0.3, cex = 0.7,
                                            col = if (is.finite(s[[6]]) && s[[6]] > kcrit) "#d62728" else "black") }
    w <- om_var[[worst]]
    if (is.finite(w) && w > 0) { D <- fm_nonpar_density(sup[[worst]], p, w); g <- D$x
      graphics::plot(g, D$y, type = "l", lwd = 2, col = "#1f5f8b", xlab = worst, ylab = "Density", main = "", ylim = c(0, max(D$y, stats::dnorm(0, 0, sqrt(w))) * 1.05))
      graphics::title(main = paste("Shape of", worst, "(smoothed)"), line = 1.6)
      graphics::lines(g, stats::dnorm(g, 0, sqrt(w)), col = "#d62728", lwd = 2, lty = 2)
      pk <- fm_nonpar_peaks(sup[[worst]], p, w)
      if (!is.null(pk) && nrow(pk)) graphics::abline(v = pk$at, col = "grey40", lty = 3, lwd = 1.5)
      graphics::mtext(if (!is.null(pk) && nrow(pk) >= 2) sprintf("%d peaks: %s of the subjects", nrow(pk), paste(sprintf("%.0f %%", 100 * pk$mass), collapse = " / ")) else "one peak",
                      side = 3, line = 0.3, cex = 0.7, col = if (!is.null(pk) && nrow(pk) >= 2) "#d62728" else "black") } else graphics::plot.new()
    graphics::mtext("Blue = nonparametric distribution; red dashed = the normal distribution of the parametric fit (omega); grey spikes = probability of each support point",
                    side = 1, line = 0.4, outer = TRUE, cex = 0.75) }
  n <- length(etas) + 1L; hgt <- 3.4 * ceiling(n / min(3L, n)) + 0.6
  try({ grDevices::pdf(file.path(rd, "NONPAR_PLOTS.pdf"), width = 10, height = hgt); pl(); grDevices::dev.off() }, silent = TRUE)
  try({ grDevices::png(file.path(rd, "NONPAR_PLOTS.png"), width = 1000, height = 100 * hgt, res = 100); pl(); grDevices::dev.off() }, silent = TRUE)
  try({ op <- graphics::par(no.readonly = TRUE); pl(); graphics::par(op) }, silent = TRUE)       # Plots pane / Plots tab of the app
  cat(sprintf("%d support points (one per subject to start); the parametric estimates and the -2LL are those of the parametric fit.\n\n", nrow(sup)))
  print(S, row.names = FALSE, right = FALSE)
  cat(sprintf("\nHow to read it: a distance below %.2f (1.36 / sqrt(%d subjects), Kolmogorov 5 %%) and a variance ratio near 1 = the normal assumption is fine.", kcrit, nsub),
      "\nTwo peaks =",
      "two groups (for example slow and fast metabolisers): look for a covariate that separates them, or fit a mixture (tab 8).\n")
  cat("Files:", file.path(rd, "NONPAR_SUMMARY.csv"), "+ NONPAR_SUPPORT.csv, NONPAR_INDIVIDUAL_ETAS.csv, NONPAR_PLOTS.pdf / .png\n")
  res <- list(summary = S, support = sp, fit_dir = fd, t = Sys.time())
  saveRDS(res, file.path(rd, "nonpar_result.rds"))
  invisible(res)
}
#<<< QC piece S26
