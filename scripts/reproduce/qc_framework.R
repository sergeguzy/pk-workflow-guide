###############################################################################################
#  qc_framework.R - the small toolkit used by every check of the folder reproduce/checks/
#
#  A check = one R file NN_<step>.R. It reads the QC step script NN (only its functions), runs them on a simulated
#  example dataset of reproduce/data/, and compares what they give with the expected result in reproduce/expected/,
#  written by the app's build with the same functions. PASS = the same numbers (relative difference below the
#  tolerance, 1e-6 by default: different computers round the last digits differently) and the same text.
#
#  Mode: QC_MODE = "verify" (default: compare) or "record" (the build writes the expected results).
#  Do not edit: written by the PK workflow app at each build (06_shiny_app/qc_checks/).
###############################################################################################
QC <- new.env()
QC$here <- local({ f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd() })
QC$root  <- Sys.getenv("QC_REPRO_DIR", if (basename(QC$here) == "checks") dirname(QC$here) else QC$here)   # reproduce/
QC$steps <- dirname(QC$root)                                                                            # QC_step_scripts/
QC$mode  <- Sys.getenv("QC_MODE", "verify")
QC$tol   <- 1e-6
QC$check <- ""; QC$res <- NULL
QC$out   <- Sys.getenv("QC_OUT", file.path(QC$root, "results"))

# start a check: its name (the file name without .R) and one sentence saying what it proves
qc_begin <- function(name, what) { QC$check <- name; QC$what <- what; QC$res <- data.frame(check = character(0), item = character(0), status = character(0),
  max_rel_diff = numeric(0), note = character(0), stringsAsFactors = FALSE); dir.create(QC$out, showWarnings = FALSE, recursive = TRUE)
  set.seed(20261221); options(step3.no_autorun = TRUE, warn = 1, stringsAsFactors = FALSE); cat(sprintf("== %s: %s\n", name, what)) }
# read the functions of a QC step script (nothing is run: the scripts only define functions); returns its file
qc_step <- function(file) { f <- file.path(QC$steps, file); if (!file.exists(f)) stop("no QC step script ", f, call. = FALSE)
  source(f, local = globalenv(), encoding = "UTF-8"); invisible(f) }
# a simulated example dataset of reproduce/data/
qc_data <- function(file, ...) { f <- file.path(QC$root, "data", file); if (!file.exists(f)) stop("no example dataset ", f, call. = FALSE)
  utils::read.csv(f, na.strings = c(".", "", "NA"), check.names = FALSE, stringsAsFactors = FALSE, ...) }
qc_data_path <- function(file) normalizePath(file.path(QC$root, "data", file), winslash = "/", mustWork = TRUE)
qc_tmp <- function(name = "") { d <- file.path(tempdir(), paste0("qc_", QC$check, if (nzchar(name)) paste0("_", name))); dir.create(d, showWarnings = FALSE, recursive = TRUE); d }

.qc_file <- function(item, ext) file.path(QC$root, "expected", sprintf("%s__%s.%s", QC$check, gsub("[^A-Za-z0-9_.-]", "_", item), ext))
.qc_add <- function(item, status, d, note) { QC$res[nrow(QC$res) + 1L, ] <- list(QC$check, item, status, d, note)
  cat(sprintf("   %-4s %-40s %s\n", status, item, if (is.finite(d)) sprintf("max relative difference %.2g", d) else note)) }
# the table form of a result: data frame as it is, a named vector or list of numbers / text -> 2 columns name, value
.qc_tab <- function(x) { if (is.data.frame(x)) { rownames(x) <- NULL; return(x) }
  if (is.matrix(x)) return(as.data.frame(x, stringsAsFactors = FALSE))
  if (is.list(x)) x <- unlist(x); data.frame(name = if (is.null(names(x))) seq_along(x) else names(x), value = unname(x), stringsAsFactors = FALSE) }
.qc_num <- function(v) if (is.logical(v)) as.numeric(v) else suppressWarnings(as.numeric(as.character(v)))   # TRUE / FALSE -> 1 / 0
# compare a result with the expected one (record mode: write it). x = data frame, vector, list of numbers / text
qc_expect <- function(item, x, tol = QC$tol, note = "") {
  t <- .qc_tab(x); f <- .qc_file(item, "csv")
  if (QC$mode == "record") { dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    t2 <- t; for (k in names(t2)) if (is.numeric(t2[[k]])) t2[[k]] <- ifelse(is.na(t2[[k]]), NA, formatC(t2[[k]], digits = 15, format = "g"))
    utils::write.csv(t2, f, row.names = FALSE, na = "NA"); .qc_add(item, "SAVED", NA, note); return(invisible(TRUE)) }
  if (!file.exists(f)) { .qc_add(item, "FAIL", NA, "no expected result"); return(invisible(FALSE)) }
  e <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")
  if (!identical(dim(e), dim(t)) || !identical(names(e), names(t))) { .qc_add(item, "FAIL", NA, sprintf("size or columns differ: expected %d x %d (%s), got %d x %d (%s)",
      nrow(e), ncol(e), paste(names(e), collapse = ","), nrow(t), ncol(t), paste(names(t), collapse = ","))); return(invisible(FALSE)) }
  dmax <- 0; bad <- character(0)
  for (k in names(e)) { a <- e[[k]]; b <- t[[k]]; an <- .qc_num(a); bn <- .qc_num(b)
    if (all(is.na(an) == is.na(a)) && all(is.na(bn) == is.na(b))) {        # numbers
      if (!identical(is.na(an), is.na(bn))) { bad <- c(bad, k); next }
      w <- !is.na(an) & is.finite(an) & is.finite(bn); inf <- !is.na(an) & !is.finite(an)
      if (any(inf & (an[inf] != bn[inf] | is.na(bn[inf])))) { bad <- c(bad, k); next }
      if (any(w)) { r <- abs(an[w] - bn[w]) / pmax(abs(an[w]), 1e-300); r[abs(an[w] - bn[w]) < 1e-12] <- 0; dmax <- max(dmax, r)
        if (any(r > tol)) bad <- c(bad, k) } }
    else if (!identical(ifelse(is.na(a), "NA", trimws(a)), ifelse(is.na(b), "NA", trimws(as.character(b))))) bad <- c(bad, k) }
  .qc_add(item, if (length(bad)) "FAIL" else "PASS", dmax, if (length(bad)) paste("differs in", paste(bad, collapse = ", ")) else note); invisible(!length(bad)) }
# compare a text (PML, a model file, a report section): exact, line by line, after removing trailing spaces
qc_expect_text <- function(item, txt, note = "") { f <- .qc_file(item, "txt"); txt <- sub("\\s+$", "", unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE)))
  if (QC$mode == "record") { dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); writeLines(txt, f, useBytes = TRUE); .qc_add(item, "SAVED", NA, note); return(invisible(TRUE)) }
  if (!file.exists(f)) { .qc_add(item, "FAIL", NA, "no expected result"); return(invisible(FALSE)) }
  e <- sub("\\s+$", "", readLines(f, warn = FALSE, encoding = "UTF-8")); same <- identical(e, txt)
  .qc_add(item, if (same) "PASS" else "FAIL", NA, if (same) note else { i <- which(e[seq_len(min(length(e), length(txt)))] != txt[seq_len(min(length(e), length(txt)))])[1]
    sprintf("first difference at line %s (expected %d lines, got %d)", if (is.na(i)) min(length(e), length(txt)) + 1 else i, length(e), length(txt)) }); invisible(same) }
# a check against a known truth (hand calculation, true simulation parameter ...): not recorded, always compared
qc_truth <- function(item, got, truth, tol = 1e-6, note = "") { got <- .qc_num(got); truth <- .qc_num(truth); r <- max(abs(got - truth) / pmax(abs(truth), 1e-12))
  .qc_add(item, if (is.finite(r) && r <= tol) "PASS" else "FAIL", r, note); invisible(is.finite(r) && r <= tol) }
# a step that needs something absent (Certara NLME engine, a package): SKIPPED, not FAIL
qc_needs <- function(pkg) { ok <- vapply(pkg, requireNamespace, TRUE, quietly = TRUE); if (all(ok)) return(TRUE)
  .qc_add("(needs)", "SKIP", NA, paste("not installed:", paste(pkg[!ok], collapse = ", "))); FALSE }
# end of a check: its result table in results/<check>.csv
qc_end <- function() { utils::write.csv(QC$res, file.path(QC$out, paste0(QC$check, ".csv")), row.names = FALSE)
  n <- table(factor(QC$res$status, c("PASS", "FAIL", "SKIP", "SAVED"))); cat(sprintf("   -> %d PASS, %d FAIL, %d SKIP%s\n", n[["PASS"]], n[["FAIL"]], n[["SKIP"]], if (n[["SAVED"]]) sprintf(", %d saved", n[["SAVED"]]) else ""))
  invisible(QC$res) }