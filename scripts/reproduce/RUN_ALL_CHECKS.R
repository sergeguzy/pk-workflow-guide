###############################################################################################
#  RUN_ALL_CHECKS.R - reproduces every step of the workflow on simulated example data and compares the results
#  with the expected ones (the results the app gave when this version was built).
#
#  RStudio: open this file and click Source (or: Rscript RUN_ALL_CHECKS.R). Nothing is installed or changed:
#  each check runs in its own R session, in a temporary folder. It takes a few minutes.
#  Result: results/REPORT.csv and results/REPORT.html (one line per item: PASS / FAIL / SKIP), and a summary here.
#  A FAIL names the item and the first difference; the expected values are in expected/, readable in Excel or a text editor.
#  To run only some steps: ONLY <- c("04_nca", "28_data_tools")
###############################################################################################
ONLY <- character(0)
if (nzchar(Sys.getenv("QC_ONLY"))) ONLY <- strsplit(Sys.getenv("QC_ONLY"), ",")[[1]]      # set by QC_ONE_STEP.R

here <- local({ f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  if ((is.null(f) || is.na(f)) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
  if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd() })
mode <- Sys.getenv("QC_MODE", "verify"); out <- Sys.getenv("QC_OUT", file.path(here, "results"))
checks <- sort(list.files(file.path(here, "checks"), "^[0-9][0-9]_.*[.]R$", full.names = TRUE))
if (nzchar(Sys.getenv("QC_HERE"))) { here <- Sys.getenv("QC_HERE"); checks <- sort(list.files(file.path(here, "checks"), "^[0-9][0-9]_.*[.]R$", full.names = TRUE)) }
if (length(ONLY)) checks <- checks[sub("[.]R$", "", basename(checks)) %in% ONLY | substr(basename(checks), 1, 2) %in% ONLY]
dir.create(out, showWarnings = FALSE, recursive = TRUE); unlink(file.path(out, "*.csv"))
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
cat(sprintf("%s %d checks (R %s) ...\n", if (mode == "record") "Recording" else "Running", length(checks), getRversion()))
one <- function(f, rs, mode, here, out) { nm <- sub("[.]R$", "", basename(f)); t0 <- Sys.time()
  Sys.setenv(QC_MODE = mode, QC_REPRO_DIR = here, QC_OUT = out)       # read by the check (its own R session)
  o <- suppressWarnings(system2(rs, c("--vanilla", shQuote(f)), stdout = TRUE, stderr = TRUE)); st <- attr(o, "status"); rf <- file.path(out, paste0(nm, ".csv"))
  if (!file.exists(rf) || (!is.null(st) && st != 0))
    utils::write.csv(data.frame(check = nm, item = "(the check stopped)", status = "FAIL", max_rel_diff = NA,
      note = paste(utils::tail(o[nzchar(o)], 3), collapse = " | "), stringsAsFactors = FALSE), rf, row.names = FALSE)
  list(nm = nm, log = o, secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }
# the checks are independent: up to 4 at a time (each in its own R session)
nw <- max(1L, min(4L, parallel::detectCores() - 1L, length(checks)))
res <- if (nw > 1L) { cl <- parallel::makeCluster(nw); on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterApplyLB(cl, checks, one, rs = rs, mode = mode, here = here, out = out) } else lapply(checks, one, rs = rs, mode = mode, here = here, out = out)
logs <- list()
for (x in res) { r <- utils::read.csv(file.path(out, paste0(x$nm, ".csv")), stringsAsFactors = FALSE); logs[[x$nm]] <- x$log
  cat(sprintf("  %-46s %3d PASS %3d FAIL %3d SKIP  (%.0f s)\n", x$nm, sum(r$status == "PASS"), sum(r$status == "FAIL"), sum(r$status == "SKIP"), x$secs)) }
writeLines(unlist(lapply(names(logs), function(k) c(paste("=====", k), logs[[k]]))), file.path(out, "LOG.txt"))
R <- do.call(rbind, lapply(file.path(out, paste0(sub("[.]R$", "", basename(checks)), ".csv")), utils::read.csv, stringsAsFactors = FALSE))
utils::write.csv(R, file.path(out, "REPORT.csv"), row.names = FALSE)
col <- c(PASS = "#1b7f3b", FAIL = "#b3261e", SKIP = "#7a6a00", SAVED = "#555")
html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>QC reproduction report</title>",
  "<style>body{font-family:Segoe UI,Arial,sans-serif;margin:24px}td,th{padding:3px 10px;border-bottom:1px solid #ddd;text-align:left;font-size:14px}</style></head><body>",
  sprintf("<h2>QC reproduction report</h2><p>%s, R %s, %s. %d PASS, %d FAIL, %d SKIP.</p>", format(Sys.time(), "%Y-%m-%d %H:%M"), getRversion(), R.version$platform,
          sum(R$status == "PASS"), sum(R$status == "FAIL"), sum(R$status == "SKIP")),
  "<table><tr><th>Step check</th><th>Item</th><th>Result</th><th>Max relative difference</th><th>Note</th></tr>",
  sprintf("<tr><td>%s</td><td>%s</td><td style='color:%s;font-weight:bold'>%s</td><td>%s</td><td>%s</td></tr>", R$check, R$item, col[R$status], R$status,
          ifelse(is.na(R$max_rel_diff), "", formatC(R$max_rel_diff, digits = 2, format = "g")), R$note), "</table></body></html>")
writeLines(html, file.path(out, "REPORT.html"), useBytes = TRUE)
cat(sprintf("\n%d PASS, %d FAIL, %d SKIP. Report: %s\n", sum(R$status == "PASS"), sum(R$status == "FAIL"), sum(R$status == "SKIP"), file.path(out, "REPORT.html")))
if (any(R$status == "FAIL")) { cat("\nFAIL:\n"); print(R[R$status == "FAIL", c("check", "item", "note")], row.names = FALSE) }
invisible(R)