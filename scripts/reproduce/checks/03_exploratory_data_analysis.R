# CHECK 03 - Exploratory data analysis (QC step script 03_exploratory_data_analysis.R; it uses the question helpers of 00)
# Data: data/tutorial_pk.csv (simulated oral 2-compartment study of the tutorial, example 00: 3 dose levels, MDV, WT / AGE /
#       SEX / DOSE / ARM covariates), copied into a temp folder (the EDA writes its results next to the dataset)
# Proves: eda_setup, answered with Enter at every question, finds the columns (ID, TIME, CObs, MDV, dose column Aa), leaves out
#         the MDV = 1 and dose records, and finds the categorical / continuous covariates; eda_descriptive writes the
#         summaries overall, by DOSE and by time; N, mean, SD, CV%, geometric mean, median, min, max are recomputed BY HAND
#         from the raw file for all data and for one time point of one dose level; eda_plots writes the expected plot files.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("03_exploratory_data_analysis", "EDA set-up, descriptive statistics recomputed by hand, plot files")
qc_step("00_shared_questions_and_files.R")
qc_step("03_exploratory_data_analysis.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
options(mmdl.tools_dir = qc_tmp("tools"))                     # saved answers: temp folder
.QA <- character(0)                                            # typed answers (replace the console)
.read_line_raw <- function(prompt) { if (!length(.QA)) stop("no typed answer left for: ", prompt, call. = FALSE)
  x <- .QA[1]; .QA <<- .QA[-1]; x }
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }
grDevices::pdf(file.path(qc_tmp(), "screen_plots.pdf"))      # plots 'shown on screen' go to a temp file

# 1. set-up: the dataset in a temp folder, every question answered with Enter
wd <- qc_tmp("data"); f <- file.path(wd, "tutorial_pk.csv"); invisible(file.copy(qc_data_path("tutorial_pk.csv"), f, overwrite = TRUE))
.QA <- c(f,                       # dataset (typed path: no file window in a script)
         "", "", "",              # ID, time, response (CObs proposed)
         "", "",                  # MDV (proposed), EVID (none)
         "", "", "",              # doses: one column per dose point; A1: none; Aa: Aa
         "")                      # results next to the dataset
S <- quiet(eda_setup())
qc_truthL("every question answered", length(.QA), 0)
qc_truthL("columns found: ID, TIME, CObs, MDV, dose point Aa", c(S$id == "ID", S$time == "TIME", identical(S$resp_cols, "CObs"), S$mdv == "MDV",
          identical(S$dosepoints, "Aa")), c(1, 1, 1, 1, 1))
qc_expect("covariates found", data.frame(kind = c(rep("categorical", nrow(S$cats)), rep("continuous", length(S$conts))),
                                         name = c(S$cats$name, S$conts), levels = c(S$cats$levels, rep("", length(S$conts)))))
raw <- utils::read.csv(f, na.strings = c(".", ""), stringsAsFactors = FALSE)
ok <- raw$MDV == 0 & is.finite(raw$CObs)
qc_truthL("hand: observations kept = MDV 0 with a value", c(nrow(S$obs), sum(S$obs$.y)), c(sum(ok), sum(raw$CObs[ok])), 1e-12)

# 2. descriptive statistics (overall, by DOSE, by time): files in the EDA folder
rdir <- file.path(S$out, "CObs"); dir.create(rdir, showWarnings = FALSE, recursive = TRUE)
ob <- S$obs[S$obs$.resp == "CObs", , drop = FALSE]
tabs <- quiet(eda_descriptive(S, ob, "CObs", rdir, "DOSE"))
qc_expect("summary overall", tabs$All); qc_expect("summary by DOSE", tabs$DOSE)
sd_dir <- file.path(rdir, "descriptive_statistics")
bt <- utils::read.csv(file.path(sd_dir, "CObs_summary_by_TIME_and_DOSE.csv"), check.names = FALSE, stringsAsFactors = FALSE)
qc_expect("summary by TIME and DOSE", bt)
qc_expect_text("overview.txt", readLines(file.path(sd_dir, "overview.txt")))
cc <- utils::read.csv(file.path(sd_dir, "CObs_continuous_covariates_subjects.csv"), check.names = FALSE, stringsAsFactors = FALSE)
qc_expect("continuous covariates (one row per subject)", cc)
wt <- raw$WT[!duplicated(raw$ID)]
qc_truthL("hand: WT one value per subject - N, mean, median", unlist(cc[cc$Covariate == "WT" & cc$Stratum == "All", c("N", "Mean", "Median")]),
          c(length(wt), mean(wt), stats::median(wt)), 5e-4)
qc_expect("files written",data.frame(file = sort(list.files(S$out, recursive = TRUE))))
# hand: all observations (not rounded: eda_stats_vec) and the rounded table (4 significant digits)
y <- raw$CObs[ok]
hand <- c(N = length(y), Mean = mean(y), SD = sqrt(sum((y - mean(y))^2) / (length(y) - 1)), CV_pct = NA, GeoMean = exp(mean(log(y[y > 0]))),
          Median = sort(y)[(length(y) + 1) / 2 + c(0, 0.5)][1], Min = min(y), Max = max(y)); hand["CV_pct"] <- 100 * hand["SD"] / hand["Mean"]
if (length(y) %% 2 == 0) hand["Median"] <- mean(sort(y)[length(y) / 2 + 0:1])
qc_truthL("hand: N, mean, SD, CV%, geo. mean, median, min, max (all data)", eda_stats_vec(y), hand, 1e-12)
qc_truthL("hand: overall table = hand values to 4 significant digits", unlist(tabs$All[1, names(hand)]), hand, 5e-4)
# hand: one time point of one dose level (TIME = 1, DOSE = 50)
w <- ok & raw$TIME == 1 & raw$DOSE == 50; y1 <- raw$CObs[w]
r1 <- bt[bt$Stratum == "1 | 50" | bt$Stratum == "50 | 1", , drop = FALSE]
qc_truthL("hand: TIME 1, DOSE 50 - N, N subjects, mean, SD, min, max", unlist(r1[1, c("N", "N_subjects", "Mean", "SD", "Min", "Max")]),
          c(length(y1), length(unique(raw$ID[w])), mean(y1), stats::sd(y1), min(y1), max(y1)), 5e-4)
qc_truthL("eda_stats_vec: one value (SD missing) and no value", c(eda_stats_vec(5)[c("N", "Mean", "Median")], is.na(eda_stats_vec(5)["SD"]), eda_stats_vec(numeric(0))["N"]),
          c(1, 5, 5, 1, 0))
qc_truthL("missing values: '', '.', NA, -99, -999, 'missing'", eda_is_missing(c("", ".", NA, "-99", "-999", "missing", "0", "12")), c(1, 1, 1, 1, 1, 1, 0, 0))

# 3. plots (linear scale, all subjects and by DOSE): files
if (qc_needs("ggplot2")) {
  quiet(eda_plots(S, ob, "CObs", rdir, FALSE, "DOSE", "Linear"))
  qc_expect("plot files", data.frame(file = sort(list.files(file.path(rdir, "plots")))))
}
invisible(grDevices::dev.off())
qc_end()