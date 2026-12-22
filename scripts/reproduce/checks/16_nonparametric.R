# CHECK 16 - Nonparametric distribution of the random effects (QC step script 16_nonparametric.R)
# Data: the repository has no stored fit with a nonparametric step, so the engine output files are SIMULATED here in the
#       engine's format: nonParSupportResult.csv (one support point per subject: etas + probability), nonParEtaResult.csv
#       and omega.csv for 100 subjects: nV drawn from a normal distribution (variance 0.09), nCl from TWO groups
#       (40 % around -0.5, 60 % around +0.35 = slow / fast metabolisers), omega of nCl 0.04. No fit is run.
# Proves: the nonparametric mean and variance of each eta equal sum(p x) and sum(p (x - mean)^2) by hand; the distance to
#         the normal distribution of the parametric fit equals the Kolmogorov-Smirnov statistic of stats::ks.test
#         (independent code; equal probabilities); the 5 % limit 1.36 / sqrt(100) = 0.136; the two groups of nCl are found
#         with their true masses 40 % / 60 % and peaks near -0.5 / +0.35, while nV has one peak; the files are written;
#         a fit folder without nonparametric results is recognised.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("16_nonparametric", "nonparametric eta summary on simulated engine files: moments, KS distance, two groups found")
qc_step("00_shared_questions_and_files.R")
qc_step("16_nonparametric.R")
grDevices::pdf(NULL)
n <- 100L
nV <- stats::rnorm(n, 0, 0.3)
nCl <- c(stats::runif(40, -0.55, -0.45), stats::runif(60, 0.30, 0.40))
p <- rep(1 / n, n)
fd <- qc_tmp("fit")
utils::write.csv(data.frame(Scenario = "WorkFlow", nV = nV, nCl = nCl, p = p), file.path(fd, "nonParSupportResult.csv"), row.names = FALSE)
utils::write.csv(data.frame(Scenario = "WorkFlow", ID = seq_len(n), nV = nV, nCl = nCl), file.path(fd, "nonParEtaResult.csv"), row.names = FALSE)
writeLines(c("Scenario,Label,nV,nCl", "WorkFlow,Omega", "WorkFlow,nV,0.09,0", "WorkFlow,nCl,0,0.04"), file.path(fd, "omega.csv"))
qc_truth("fit folder with / without nonParSupportResult.csv", as.numeric(c(fm_has_nonpar(fd), fm_has_nonpar(qc_tmp("plain")))), c(1, 0), 0)
od <- file.path(fd, "NONPARAMETRIC")
out <- capture.output(r <- fm_nonpar_report(fd, od))
S <- r$summary
qc_expect("nonparametric summary", S)
qc_expect_text("files written", sort(list.files(od)))
qc_truth("hand: nonparametric means = sum(p x)", S[[3]], signif(c(mean(nV), mean(nCl)), 3), 1e-12)
qc_truth("hand: nonparametric variances = sum(p (x - m)^2)", S[[4]], signif(c(mean((nV - mean(nV))^2), mean((nCl - mean(nCl))^2)), 4), 1e-12)
qc_truth("hand: omega read from omega.csv (0.09, 0.04)", S[[2]], c(0.09, 0.04), 0)
ks <- c(stats::ks.test(nV, "pnorm", 0, 0.3)$statistic, stats::ks.test(nCl, "pnorm", 0, 0.2)$statistic)
qc_truth("independent: distance = Kolmogorov-Smirnov statistic of stats::ks.test", S[[6]], round(unname(ks), 3), 1e-12)
qc_truth("hand: 5 % limit 1.36 / sqrt(100) = 0.136 printed", as.numeric(any(grepl("below 0.14 \\(1.36 / sqrt\\(100 subjects\\)", out))), 1, 0)
qc_truth("nV: no warning; nCl: not normal and 2 groups", as.numeric(c(grepl("^close to the normal", S$Note[1]), grepl("not normal", S$Note[2]), grepl("^.*2 groups", S$Note[2]))), c(1, 1, 1), 0)
pk <- fm_nonpar_peaks(nCl, p, 0.04)
qc_truth("hand: masses of the two nCl groups = 40 % / 60 % (the simulated groups)", pk$mass, c(0.4, 0.6), 1e-12)
qc_truth("peaks near the group centres -0.5 / +0.35 (within 6 %)", pk$at, c(-0.5, 0.35), 0.06)
qc_truth("nV: one peak", nrow(fm_nonpar_peaks(nV, p, 0.09)), 1, 0)
D <- fm_nonpar_density(nCl, p, 0.04)
qc_truth("hand: smoothed density integrates to 1 (trapezoid rule; grid stops 3 kernel SD out: < 0.3 % lost)", sum(diff(D$x) * (utils::head(D$y, -1) + utils::tail(D$y, -1)) / 2), 1, 3e-3)
qc_truth("hand: density at 3 grid points = sum(p dnorm(z, x, 0.5 * sqrt(omega)))", fm_nonpar_density(nCl, p, 0.04, n = 3)$y,
         vapply(fm_nonpar_density(nCl, p, 0.04, n = 3)$x, function(z) sum(p * stats::dnorm(z, nCl, 0.1)), 0), 1e-12)
invisible(grDevices::dev.off())
qc_end()