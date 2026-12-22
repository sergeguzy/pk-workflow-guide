# CHECK 04 - Non-compartmental analysis (QC step script 04_nca.R)
# Data: data/tutorial_pk.csv (simulated oral PK study of the tutorial, example 00: 3 doses, rich sampling)
# Proves: the NCA of every subject (AUC linear-up / log-down, Cmax, Tmax, lambda_z, AUCINF, CL/F, Vz/F) is reproduced,
#         and one profile with exact numbers is recomputed by hand (independent of the app's code).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("04_nca", "NCA of each subject of a simulated oral study, and one profile recomputed by hand")
qc_step("04_nca.R")

# 1. one profile with exact numbers: C = 10 * exp(-0.2 t) after the peak; hand values
t <- c(0, 1, 2, 4, 8, 12); c <- c(0, 8, 10 * exp(-0.4), 10 * exp(-0.8), 10 * exp(-1.6), 10 * exp(-2.4))
r <- nca_one(t, c, dose = 100, type = "extravascular")
auc_hand <- 0.5 * 1 * 8 + (2 - 1) * (8 - c[3]) / log(8 / c[3]) + sum(sapply(3:5, function(i) (t[i + 1] - t[i]) * (c[i] - c[i + 1]) / log(c[i] / c[i + 1])))
qc_truth("hand: AUClast (linear up / log down)", r[["AUClast"]], auc_hand, 1e-10)
qc_truth("hand: lambda_z = 0.2 (exact log-linear decline)", r[["Lambda_z"]], 0.2, 1e-10)
qc_truth("hand: AUCINF = AUClast + Clast / lambda_z", r[["AUCINF"]], auc_hand + c[6] / 0.2, 1e-10)
qc_truth("hand: CL/F = dose / AUCINF", r[["CL"]], 100 / (auc_hand + c[6] / 0.2), 1e-10)
qc_truth("hand: Cmax and Tmax", c(r[["Cmax"]], r[["Tmax"]]), c(8, 1), 0)

# 2. every subject of the simulated study
d <- qc_data("tutorial_pk.csv")
idc <- intersect(c("ID", "id", "Subject"), names(d))[1]; tc <- intersect(c("TIME", "time", "Time"), names(d))[1]
dvc <- intersect(c("CObs", "DV", "dv", "Conc"), names(d))[1]; amc <- intersect(c("AMT", "Aa", "amt", "Dose"), names(d))[1]
res <- do.call(rbind, lapply(split(d, d[[idc]]), function(s) { dose <- sum(suppressWarnings(as.numeric(s[[amc]])), na.rm = TRUE)
  o <- !is.na(suppressWarnings(as.numeric(s[[dvc]]))) & (is.na(suppressWarnings(as.numeric(s[[amc]]))) | suppressWarnings(as.numeric(s[[amc]])) == 0)
  c(ID = s[[idc]][1], nca_one(as.numeric(s[[tc]][o]), as.numeric(s[[dvc]][o]), dose, "extravascular")) }))
qc_expect("NCA of every subject", as.data.frame(res))
qc_end()