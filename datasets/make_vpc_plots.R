# make_vpc_plots.R - VPC plots from a Model Executor VPC run folder (predcheck0.csv + predout.csv)
# Writes 4 PNGs into <folder>/vpc_plots: standard VPC (linear, log) and pcVPC (linear, log).
# Usage (PowerShell, from anywhere):
#   & "C:\Program Files\R\R-4.5.2\bin\Rscript.exe" make_vpc_plots.R "C:/path/to/nlme_shiny_vpc_01"
# Usage (RStudio): set vpc_folder below and click Source.
# pcVPC requires "Output PRED" ticked in the Model Executor VPC setup.
suppressPackageStartupMessages({ library(tidyvpc); library(ggplot2); library(magrittr) })
vpc_folder <- ""   # RStudio: put the VPC run folder here
args <- commandArgs(trailingOnly = TRUE)
d <- if (length(args)) args[1] else vpc_folder
if (!nzchar(d) || !file.exists(file.path(d, "predout.csv"))) stop("Give the VPC run folder (with predcheck0.csv and predout.csv)")
out <- file.path(d, "vpc_plots"); dir.create(out, showWarnings = FALSE)
obs <- read.csv(file.path(d, "predcheck0.csv"), check.names = FALSE)
sim <- read.csv(file.path(d, "predout.csv"), check.names = FALSE, na.strings = c(".", ""))
names(sim) <- toupper(names(sim))
nrep <- length(unique(sim$REPLICATE))
stopifnot(nrow(sim) == nrep * nrow(obs))
# PRED per observation (identical in every replicate) -> observed data for pcVPC
p0 <- sim[sim$REPLICATE == min(sim$REPLICATE), ]
stopifnot(all.equal(p0$IVAR, obs$IVAR))
obs$PRED <- suppressWarnings(as.numeric(p0$PRED))
cat("observations:", nrow(obs), " replicates:", nrep, "\n")
has_pred <- any(is.finite(obs$PRED) & obs$PRED > 0)
if (has_pred) {
  # pcVPC divides by PRED: observations with PRED ~ 0 blow the correction up -> drop them (same rows in obs and sim)
  thr  <- 0.01 * median(obs$PRED[is.finite(obs$PRED) & obs$PRED > 0])
  keep <- is.finite(obs$PRED) & obs$PRED > thr
  cat(sprintf("pcVPC: %d of %d observations with PRED <= %.3g removed\n", sum(!keep), nrow(obs), thr))
  obs_pc <- obs[keep, ]; sim_pc <- sim[rep(keep, nrep), ]
} else cat("No PRED in this run ('Output PRED' was off) -> standard VPC only, no pcVPC\n")

mk <- function(pc) {
  o <- if (pc) obs_pc else obs; s <- if (pc) sim_pc else sim
  v <- observed(o, x = IVAR, y = DV) %>% simulated(s, y = DV) %>%
    binning(bin = "jenks", nbins = 9)
  if (pc) v <- v %>% predcorrect(pred = PRED)
  v %>% vpcstats(qpred = c(0.05, 0.5, 0.95))
}
save_plot <- function(v, file, title, logy) {
  p <- plot(v, legend.position = "bottom") +
    labs(title = title, x = "Time (h)", y = if (startsWith(file, "pcvpc")) "Prediction-corrected concentration" else "Concentration") +
    theme_bw()
  if (logy) p <- p + scale_y_log10()
  ggsave(file.path(out, file), p, width = 8, height = 5.5, dpi = 150)
  cat("saved", file, "\n")
}
v <- mk(FALSE)
save_plot(v,  "vpc_standard_linear.png", sprintf("VPC (%d replicates) - 5th/50th/95th percentiles", nrep), FALSE)
save_plot(v,  "vpc_standard_log.png",    "VPC - log scale", TRUE)
if (has_pred) {
  pc <- mk(TRUE)
  save_plot(pc, "pcvpc_linear.png",        "Prediction-corrected VPC", FALSE)
  save_plot(pc, "pcvpc_log.png",           "Prediction-corrected VPC - log scale", TRUE)
}
cat("Plots in:", normalizePath(out, winslash = "/"), "\n")

