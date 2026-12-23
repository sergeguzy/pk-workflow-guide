###############################################################################################
#  QC_ONE_STEP.R - the quick check of ONE step script: PASS or FAIL in a few seconds
#
#  1. Put the number of the step in STEP (the numbers are the first two characters of the scripts of this folder).
#  2. RStudio: click Source. Nothing is installed or changed, no Certara engine is needed.
#  3. The last line must say 0 FAIL. The table shows every item: what was compared, with which expected result or
#     independent calculation, and the largest relative difference.
#  The code of the check itself, with what it proves, is reproduce/checks/<step>_....R
#
#  The scripts of the model development (optimization):  04 NCA   05 starting values   06 structural models   08 fit
#     09 goodness of fit   10 comparison of the models   11 covariate search   12 VPC   35 automatic route   36 quick NCA
#  To check the results of YOUR OWN run instead: QC_THIS_RUN.R (the app puts it in the folder of every run).
###############################################################################################
STEP <- "05"                       # several steps: c("04", "05", "06")

local({
  f <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  if ((is.null(f) || is.na(f)) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
  here <- if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd()
  a <- commandArgs(TRUE); if (length(a) && all(grepl("^[0-9]{2}$", a))) STEP <- a
  out <- file.path(tempdir(), "qc_one_step"); Sys.setenv(QC_ONLY = paste(sprintf("%02d", as.integer(STEP)), collapse = ","), QC_HERE = file.path(here, "reproduce"), QC_OUT = out)
  on.exit(Sys.unsetenv(c("QC_ONLY", "QC_HERE", "QC_OUT", "QC_MODE", "QC_REPRO_DIR")))
  if (!length(list.files(file.path(here, "reproduce", "checks"), sprintf("^(%s)_", gsub(",", "|", Sys.getenv("QC_ONLY")))))) stop("No check for step ", paste(STEP, collapse = ", "))
  R <- source(file.path(here, "reproduce", "RUN_ALL_CHECKS.R"), local = new.env())$value
  cat("\n"); print(data.frame(Result = R$status, `Max rel. difference` = ifelse(is.na(R$max_rel_diff), "", formatC(R$max_rel_diff, digits = 2, format = "g")),
    Item = substr(R$item, 1, 110), check.names = FALSE), row.names = FALSE, right = FALSE)
  cat(sprintf("\nSTEP %s: %d PASS, %d FAIL, %d SKIP\n", paste(STEP, collapse = ", "), sum(R$status == "PASS"), sum(R$status == "FAIL"), sum(R$status == "SKIP")))
})