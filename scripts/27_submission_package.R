###############################################################################################
#  QC STEP 27 - Submission package
#
#  Does:      Copies and describes the dataset, the models and the runs in the submission
#             folder layout. The end of the file is the app screen.
#  Input:     The fits of the report
#  Output:    The submission folder
#  Check:     The files of the package against the files of the project
#
#  Source:    06_shiny_app/pk_submission.R (copied word for word; do not edit here)
#
#  Functions: psub_num, psub_md5, psub_fmt, psub_stem, psub_xpt_names, psub_col_info,
#             psub_map_lines, psub_map_pairs, psub_pml, psub_package_mmdl, psub_records,
#             psub_same_records, psub_run_data, psub_find_data, psub_write_xpt,
#             psub_read_xpt, psub_listing, psub_driver, psub_docx, psub_html, psub_build
###############################################################################################

#>>> QC whole file
###############################################################################
#  pk_submission.R - THE FDA SUBMISSION PACKAGE of a finished analysis
#
#  What a sponsor sends to FDA is not the report: it is a folder of the eCTD,
#  module 5, holding the analysis dataset in SAS XPORT format, the model files
#  that were run, a listing of each run, a program a reviewer can run to repeat
#  the fit, and two documents that describe them (the data definition and the
#  reviewer's guide).
#
#  This file builds that folder from the runs already in the Report tab. It
#  COPIES AND DESCRIBES what was run: no model is fitted again (a real model can
#  run for days), and nothing is changed in the analysis folder.
#
#      psub_build(fits, tab, meta, out_dir)
#        1. data      the dataset of the final model -> <stem>.xpt, read back and
#                     compared value by value with what went in
#        2. programs  one <run>-mmdl.txt per model (only ## DATA, ## MAP and
#                     ## Author rewritten for the package dataset) + the driver
#                     <stem>-run.r a reviewer runs
#        3. listings  <run>-listing.txt: the results of the run, as a NONMEM .lst
#        4. check     does the package hold what was run? same model code, and
#                     the same doses / observations / covariates read through the
#                     column map -> check-report.csv (every row must say PASS)
#        5. documents define.docx (every column: name, label, type, values) and
#                     reviewers-guide.docx (what is in the package and how to run it)
#
#  Needs: haven or foreign (XPORT), officer + flextable (the two documents).
#  Everything else is base R.
###############################################################################

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

# ---- small helpers ---------------------------------------------------------------------------
psub_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
psub_md5 <- function(p) if (length(p) == 1L && nzchar(p %||% "") && file.exists(p)) unname(tools::md5sum(p)) else ""
psub_fmt <- function(x, d = 6) { x <- psub_num(x)
  ifelse(is.finite(x), format(signif(x, d), scientific = FALSE, trim = TRUE, drop0trailing = TRUE), "") }

# the short name of the analysis: from the dataset file, lower case, letters and digits, 8 characters
psub_stem <- function(data_file, fallback = "pkdata") {
  s <- tolower(gsub("[^A-Za-z0-9]", "", sub("\\.[^.]*$", "", basename(data_file %||% ""))))
  if (!nzchar(s)) s <- fallback
  if (!grepl("^[a-z]", s)) s <- paste0("a", s)
  substr(s, 1, 8)
}

# SAS XPORT version 5 column names: upper case, letters digits and _, at most 8, start with a letter, unique
psub_xpt_names <- function(cols) {
  n <- toupper(gsub("[^A-Za-z0-9_]", "", cols))
  n[!nzchar(n)] <- "VAR"
  n <- ifelse(grepl("^[A-Z]", n), n, paste0("V", n))
  n <- substr(n, 1, 8)
  for (i in seq_along(n)) {                       # make unique, still within 8 characters
    k <- 1L
    while (n[i] %in% n[seq_len(i - 1L)]) { k <- k + 1L; sfx <- as.character(k); n[i] <- paste0(substr(n[i], 1, 8 - nchar(sfx)), sfx) }
  }
  stats::setNames(n, cols)
}

# one column -> what the data definition document says about it
psub_col_info <- function(x, name) {
  v <- psub_num(x)
  empty <- is.na(x) | !nzchar(trimws(as.character(x)))
  numeric_ok <- all(empty) || is.numeric(x) || sum(is.na(v)) == sum(empty)   # a column with no value at all is numeric
  u <- unique(trimws(as.character(x[!empty])))
  list(type = if (numeric_ok) "numeric" else "text",
       len = if (numeric_ok) 8L else max(8L, min(200L, max(nchar(u), 1L))),
       values = if (!length(u)) "no value in any record"
                else if (length(u) <= 8) paste(sort(u), collapse = ", ")
                else if (numeric_ok) sprintf("%s to %s", psub_fmt(min(v, na.rm = TRUE), 4), psub_fmt(max(v, na.rm = TRUE), 4))
                else sprintf("%d different values", length(u)),
       missing = sum(is.na(x) | !nzchar(trimws(as.character(x)))))
}

# ---- the model file in the package ------------------------------------------------------------
# the lines of the ## MAP block (the ## MAP line and the indented lines under it)
psub_map_lines <- function(txt) {
  i <- grep("^##\\s*MAP", txt)[1]
  if (is.na(i)) return(integer(0))
  j <- i
  while (j < length(txt) && !grepl("^##", txt[j + 1]) && grepl("^\\s+\\S", txt[j + 1])) j <- j + 1L
  i:j
}
# variable = column of a ## MAP block, the category labels in brackets removed
psub_map_pairs <- function(txt) {
  r <- psub_map_lines(txt); if (!length(r)) return(character(0))
  line <- gsub("\\([^)]*\\)", "", paste(txt[r], collapse = " "))
  p <- regmatches(line, gregexpr("[A-Za-z0-9_.]+\\s*=\\s*[A-Za-z0-9_.]+", line))[[1]]
  p <- gsub("\\s", "", p)
  m <- stats::setNames(sub(".*=", "", p), sub("=.*", "", p))
  m[!duplicated(names(m))]
}
# the model code of a model file (the ## MODEL block), for the comparison in the check
psub_pml <- function(txt) {
  a <- grep("^##\\s*MODEL", txt)[1]; if (is.na(a)) return(character(0))
  h <- grep("^##", txt); nx <- h[h > a][1]
  b <- trimws(txt[(a + 1L):(if (is.na(nx)) length(txt) else nx - 1L)])
  b[nzchar(b)]
}

# the model file as it goes into the package: only ## DATA, ## MAP and ## Author are rewritten
psub_package_mmdl <- function(txt, data_name, xpt_names, author) {
  map <- psub_map_pairs(txt)
  if (!length(map)) stop("the model file has no ## MAP line, so its columns cannot be renamed for the package")
  unknown <- setdiff(unname(map), names(xpt_names))
  if (length(unknown)) stop("the model uses column(s) ", paste(unknown, collapse = ", "), " that are not in the dataset")
  new_map <- paste0("## MAP  ", paste(sprintf("%s=%s", names(map), xpt_names[unname(map)]), collapse = " "))
  if (any(grepl("^##\\s*Author", txt))) txt <- sub("^##\\s*Author.*", paste("## Author:", author), txt)
  if (any(grepl("^##\\s*DATA", txt))) txt <- sub("^##\\s*DATA.*", paste("## DATA", data_name), txt)
  else txt <- c(txt[1], paste("## DATA", data_name), txt[-1])
  r <- psub_map_lines(txt)
  c(txt[seq_len(r[1] - 1L)], new_map, txt[-seq_len(max(r))])
}

# ---- what a model reads from a dataset through its ## MAP -------------------------------------
# dose records, observation records and covariates, by subject and time: the comparison of the check
psub_records <- function(d, txt) {
  map <- psub_map_pairs(txt); if (!length(map)) return(list())
  doses <- unique(sub(".*dosepoint[0-9]*\\(\\s*([A-Za-z0-9_]+).*", "\\1", grep("dosepoint[0-9]*\\(", txt, value = TRUE)))
  obs   <- unique(sub(".*observe\\(\\s*([A-Za-z0-9_]+)\\s*=.*", "\\1", grep("observe\\(", txt, value = TRUE)))
  num <- function(v) { cl <- map[[v]]; if (is.null(cl) || !cl %in% names(d)) return(NULL); psub_num(d[[cl]]) }
  id <- num("id"); tm <- num("time")
  if (is.null(id)) return(list())
  if (is.null(tm)) tm <- rep(0, length(id))
  tab <- function(x, keep) { t <- unique(data.frame(id = id[keep], time = tm[keep], value = x[keep]))
    t <- t[order(t$id, t$time, t$value), ]; rownames(t) <- NULL; t }
  out <- list()
  for (a in intersect(doses, names(map))) { x <- num(a); if (!is.null(x)) out[[paste("dose", a)]] <- tab(x, !is.na(x) & x != 0) }
  for (o in intersect(obs, names(map)))   { x <- num(o); if (!is.null(x)) out[[paste("observation", o)]] <- tab(x, !is.na(x)) }
  for (cv in setdiff(names(map), c("id", "time", doses, obs))) { x <- num(cv); if (!is.null(x)) out[[paste("covariate", cv)]] <- tab(x, !is.na(x)) }
  out[order(names(out))]
}
psub_same_records <- function(a, b) {
  if (!length(a) || !length(b)) return(NA)
  if (!identical(names(a), names(b))) return(FALSE)
  all(vapply(names(a), function(n) nrow(a[[n]]) == nrow(b[[n]]) && isTRUE(all.equal(a[[n]], b[[n]], tolerance = 1e-8)), TRUE))
}
# the data the run itself read: the engine's own copy in the run folder, else the model's ## DATA file
psub_run_data <- function(fit) {
  f <- file.path(fit$dir, "data1.txt")
  if (file.exists(f)) { x <- readLines(f, warn = FALSE); x[1] <- sub("^##", "", x[1])
    return(tryCatch(utils::read.csv(text = x, stringsAsFactors = FALSE, na.strings = c("NA", ".", "")), error = function(e) NULL)) }
  if (nzchar(fit$data %||% "") && file.exists(fit$data))
    return(tryCatch(utils::read.csv(fit$data, stringsAsFactors = FALSE), error = function(e) NULL))
  NULL
}

# the analysis dataset of a fit. The ## DATA line of a model file is often relative ("../data.csv"),
# so it is looked for next to the model file, next to the fit folder, and one and two folders above.
psub_find_data <- function(fit) {
  d <- fit$data %||% ""
  if (nzchar(d) && file.exists(d)) return(normalizePath(d, winslash = "/"))
  nm <- basename(d); if (!nzchar(nm)) return("")
  bases <- unique(c(dirname(fit$mfile %||% ""), fit$dir, dirname(fit$dir), dirname(dirname(fit$dir))))
  bases <- bases[nzchar(bases) & !is.na(bases)]
  cand <- unique(c(file.path(bases, d), file.path(bases, nm)))
  cand <- cand[file.exists(cand) & !dir.exists(cand)]
  if (length(cand)) normalizePath(cand[1], winslash = "/") else ""
}

# ---- XPORT --------------------------------------------------------------------------------------
# haven keeps the column labels, foreign does not: haven is used when it is installed
psub_write_xpt <- function(d, file, name, label, labels) {
  if (requireNamespace("haven", quietly = TRUE)) {
    for (i in seq_along(d)) attr(d[[i]], "label") <- labels[i]
    haven::write_xpt(d, file, version = 5, name = substr(toupper(name), 1, 8), label = substr(label, 1, 40))
    return("haven")
  }
  if (!requireNamespace("foreign", quietly = TRUE)) stop("XPORT needs the package haven or foreign: install.packages(\"haven\")")
  a <- list(d); names(a) <- substr(toupper(name), 1, 8)
  do.call(foreign::write.xport, c(a, list(file = file)))
  "foreign"
}
psub_read_xpt <- function(file) {
  x <- if (requireNamespace("haven", quietly = TRUE)) as.data.frame(haven::read_xpt(file)) else foreign::read.xport(file)
  for (v in names(x)) { if (is.factor(x[[v]])) x[[v]] <- as.character(x[[v]])
                        if (is.character(x[[v]])) x[[v]] <- trimws(x[[v]]); attributes(x[[v]]) <- NULL }
  x
}

# ---- the listing of a run (the RsNLME counterpart of a NONMEM .lst) ------------------------------
psub_listing <- function(f, role, origin) {
  line <- function(...) paste0(...)
  th <- f$theta
  wid <- max(nchar(c("Parameter", th$Parameter)))
  par <- c(sprintf("%-*s %14s %14s %10s", wid, "Parameter", "Estimate", "Std. error", "RSE %"),
           sprintf("%-*s %14s %14s %10s", wid, strrep("-", wid), strrep("-", 14), strrep("-", 14), strrep("-", 10)),
           sprintf("%-*s %14s %14s %10s", wid, th$Parameter, psub_fmt(th$Estimate, 6), psub_fmt(th$SE, 4), psub_fmt(th$RSE, 3)))
  om <- character(0)
  if (!is.null(f$omega)) {
    v <- f$omega$var; s <- f$omega$shr
    om <- c("", "RANDOM EFFECTS (variances; shrinkage %)",
            sprintf("%-14s %14s %10s", "Random effect", "Variance", "Shrinkage"),
            sprintf("%-14s %14s %10s", names(v), psub_fmt(v, 6), psub_fmt(s[names(v)], 3)))
    mm <- f$omega$mat
    if (sum(abs(mm[lower.tri(mm)]) > 0)) {
      ij <- which(lower.tri(mm) & abs(mm) > 0, arr.ind = TRUE)
      om <- c(om, "", "Covariances",
              sprintf("%-14s %14s", paste(rownames(mm)[ij[, 1]], colnames(mm)[ij[, 2]], sep = " - "), psub_fmt(mm[ij], 6)))
    }
  }
  c(sprintf("RUN %s  (%s model)", f$name, role),
    strrep("=", 70), "",
    line("Model file     : ", basename(f$mfile %||% "")),
    line("Fit folder     : ", basename(f$dir)),
    line("Fitted on      : ", format(f$time, "%Y-%m-%d %H:%M")),
    line("Engine settings: ", f$P$estargs %||% ""),
    line("Origin         : ", origin), "",
    "FIT STATISTICS", strrep("-", 70),
    sprintf("%-22s %s", "-2 log likelihood", psub_fmt(f$ofv, 10)),
    sprintf("%-22s %s", "AIC", psub_fmt(f$aic, 10)),
    sprintf("%-22s %s", "BIC", psub_fmt(f$bic, 10)),
    sprintf("%-22s %s", "Parameters", psub_fmt(f$npar, 4)),
    sprintf("%-22s %s", "Observations", psub_fmt(f$nobs, 6)),
    sprintf("%-22s %s", "Subjects", psub_fmt(f$nsub, 4)),
    sprintf("%-22s %s", "Return code", psub_fmt(f$ret, 2)),
    sprintf("%-22s %s", "Condition number", psub_fmt(f$cond, 5)),
    sprintf("%-22s %s", "Epsilon shrinkage %", psub_fmt(100 * f$epsshr, 3)),
    "", "FIXED EFFECTS", strrep("-", 70), par, om,
    "", "MODEL CODE (as it was run)", strrep("-", 70), f$P$model,
    "", "FILES READ TO WRITE THIS LISTING (MD5 checksum)", strrep("-", 70),
    sprintf("%-40s %s", basename(f$mfile %||% ""), psub_md5(f$mfile)),
    sprintf("%-40s %s", "Overall.csv", psub_md5(file.path(f$dir, "Overall.csv"))),
    sprintf("%-40s %s", "theta.csv", psub_md5(file.path(f$dir, "theta.csv"))),
    sprintf("%-40s %s", basename(f$data %||% ""), psub_md5(f$data)),
    "", sprintf("Written %s by the PK workflow app.", format(Sys.time(), "%Y-%m-%d %H:%M")))
}

# ---- the program a reviewer runs ----------------------------------------------------------------
psub_driver <- function(stem, models, xpt_name) {
  c(sprintf("# %s-run.r - rerun the models of this package", stem),
    "#",
    "# A reviewer runs this file to repeat the sponsor's fits from the files in this package.",
    "# It reads the analysis dataset from the XPORT file, writes it as a .csv next to the model",
    "# files (the Certara NLME engine reads .csv), fits every model with Certara.RsNLME, and",
    "# writes a listing of each new fit next to the sponsor's listing, so the two can be compared.",
    "#",
    "# In R:",
    "#     Sys.setenv(RERUN_EXECUTE = \"1\")        # without this line nothing is fitted",
    sprintf("#     source(\"<this folder>/%s-run.r\")", stem),
    "#",
    "# Needs: Certara.RsNLME and a licensed Certara NLME engine (Sys.getenv(\"INSTALLDIR\")).",
    "",
    "here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())",
    "if (is.null(here) || !nzchar(here)) here <- getwd()",
    "datasets <- normalizePath(file.path(here, \"..\", \"datasets\"), winslash = \"/\", mustWork = FALSE)",
    sprintf("models <- c(%s)", paste(sprintf("\"%s\"", models), collapse = ", ")),
    sprintf("xpt <- file.path(datasets, \"%s.xpt\")", xpt_name),
    "",
    "read_xpt_any <- function(f) {",
    "  if (requireNamespace(\"haven\", quietly = TRUE)) as.data.frame(haven::read_xpt(f)) else foreign::read.xport(f)",
    "}",
    "d <- read_xpt_any(xpt)",
    "for (v in names(d)) { if (is.factor(d[[v]])) d[[v]] <- as.character(d[[v]])",
    "                      if (is.character(d[[v]])) d[[v]] <- trimws(d[[v]]); attributes(d[[v]]) <- NULL }",
    "",
    "out <- Sys.getenv(\"RERUN_OUTDIR\", file.path(here, \"..\", \"rerun\", format(Sys.time(), \"%Y%m%d_%H%M%S\")))",
    "dir.create(out, recursive = TRUE, showWarnings = FALSE)",
    sprintf("write.csv(d, file.path(out, \"%s.csv\"), row.names = FALSE, na = \"\")", xpt_name),
    "cat(sprintf(\"dataset: %d records, %d columns -> %s\\n\", nrow(d), ncol(d), out))",
    "",
    "if (!nzchar(Sys.getenv(\"RERUN_EXECUTE\"))) {",
    "  cat(\"RERUN_EXECUTE is not set: the dataset was written, no model was fitted.\\n\")",
    "} else {",
    "  which_models <- Sys.getenv(\"RERUN_MODELS\")",
    "  if (nzchar(which_models)) models <- intersect(models, trimws(strsplit(which_models, \"[ ,;]+\")[[1]]))",
    "  for (m in models) {",
    "    file.copy(file.path(here, paste0(m, \"-mmdl.txt\")), file.path(out, paste0(m, \".mmdl\")), overwrite = TRUE)",
    "    cat(\"\\n--- fitting \", m, \" ---\\n\", sep = \"\")",
    "    fit <- Certara.RsNLME::run_metamodel(file.path(out, paste0(m, \".mmdl\")), directoryToRun = file.path(out, m))",
    "    ov <- read.csv(file.path(out, m, \"Overall.csv\"), check.names = FALSE)",
    "    th <- read.csv(file.path(out, m, \"theta.csv\"), check.names = FALSE)",
    "    txt <- c(sprintf(\"RERUN OF %s  (%s)\", m, format(Sys.time(), \"%Y-%m-%d %H:%M\")), strrep(\"=\", 60), \"\",",
    "             sprintf(\"-2 log likelihood : %s\", format(ov$`-2LL`)), sprintf(\"AIC               : %s\", format(ov$AIC)),",
    "             sprintf(\"Parameters        : %s\", format(ov$nParm)), sprintf(\"Return code       : %s\", format(ov$RetCode)),",
    "             \"\", \"FIXED EFFECTS\", strrep(\"-\", 60),",
    "             sprintf(\"%-20s %14s %14s\", th$Parameter, format(th$Estimate), format(th$Stderr)),",
    "             \"\", sprintf(\"Compare with %s-listing.txt in this folder.\", m))",
    "    writeLines(txt, file.path(out, paste0(m, \"-rerun-listing.txt\")))",
    "    cat(\"-2LL \", format(ov$`-2LL`), \" (the sponsor's value is in \", m, \"-listing.txt)\\n\", sep = \"\")",
    "  }",
    "  cat(\"\\nRerun finished. Output folder: \", out, \"\\n\", sep = \"\")",
    "}")
}

# ---- the two documents --------------------------------------------------------------------------
psub_docx <- function(blocks, file) {
  if (!requireNamespace("officer", quietly = TRUE) || !requireNamespace("flextable", quietly = TRUE))
    return(NA_character_)
  doc <- officer::read_docx()
  mono <- officer::fp_text(font.family = "Consolas", font.size = 8)
  for (b in blocks) {
    if (b$t == "h1") doc <- officer::body_add_par(doc, b$x, style = "heading 1")
    else if (b$t == "h2") doc <- officer::body_add_par(doc, b$x, style = "heading 2")
    else if (b$t == "p") doc <- officer::body_add_par(doc, b$x, style = "Normal")
    else if (b$t == "code") for (l in b$x) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(l, mono)))
    else if (b$t == "tbl") {
      ft <- flextable::flextable(b$x)
      ft <- flextable::fontsize(flextable::autofit(flextable::theme_booktabs(ft)), size = 8, part = "all")
      doc <- flextable::body_add_flextable(doc, ft)
      if (nzchar(b$cap %||% "")) doc <- officer::body_add_par(doc, b$cap, style = "Normal")
      doc <- officer::body_add_par(doc, "", style = "Normal")
    }
  }
  print(doc, target = file)
  file
}
psub_html <- function(blocks, file, title) {
  esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); gsub(">", "&gt;", x) }
  tbl <- function(d) paste0("<table><thead><tr>", paste0("<th>", esc(names(d)), "</th>", collapse = ""), "</tr></thead><tbody>",
                            paste(apply(d, 1, function(r) paste0("<tr>", paste0("<td>", esc(as.character(r)), "</td>", collapse = ""), "</tr>")), collapse = ""),
                            "</tbody></table>")
  body <- vapply(blocks, function(b) switch(b$t,
      h1 = paste0("<h1>", esc(b$x), "</h1>"), h2 = paste0("<h2>", esc(b$x), "</h2>"),
      p = paste0("<p>", esc(b$x), "</p>"), code = paste0("<pre>", paste(esc(b$x), collapse = "\n"), "</pre>"),
      tbl = paste0(tbl(b$x), if (nzchar(b$cap %||% "")) paste0("<p class='cap'>", esc(b$cap), "</p>") else ""), ""), "")
  writeLines(c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>", esc(title), "</title><style>",
               "body{font-family:Segoe UI,Arial,sans-serif;max-width:60em;margin:2em auto;padding:0 1em;color:#222}",
               "h1{border-bottom:2px solid #093B6D;padding-bottom:.2em}h2{color:#093B6D;margin-top:1.6em}",
               "table{border-collapse:collapse;margin:.6em 0;font-size:90%}th,td{border:1px solid #bbb;padding:3px 7px;text-align:left}",
               "th{background:#eef2f7}pre{background:#f6f6f6;padding:.6em;overflow-x:auto;font-size:85%}",
               ".cap{font-size:85%;color:#555;margin-top:.1em}</style></head><body>", body, "</body></html>"), file)
  file
}

# ---- the build ------------------------------------------------------------------------------------
# fits : the list from pkr_scan()      tab : the model development table of the Report tab
# meta : list(drug, study, author, version, sponsor)
# Returns list(dir, analysis, check, models, pass, files, notes)
psub_build <- function(fits, tab, meta = list(), out_dir, progress = NULL) {
  say <- function(x) { if (is.function(progress)) progress(x); message("[submission] ", x) }
  if (is.null(tab) || !nrow(tab)) stop("No model development table: click 'Find the runs' in the Report tab first.")
  inc <- which(tab$Include)
  if (!length(inc)) stop("No run is included in the table: set Include to yes for the models that go in the package.")
  ib <- intersect(which(tab$Role == "Base"), inc); ifn <- intersect(which(tab$Role == "Final"), inc)
  if (!length(ifn)) ifn <- inc[length(inc)]
  if (!length(ib)) ib <- if (inc[1] != ifn[1]) inc[1] else integer(0)
  rows <- unique(c(ib[1], ifn[1])); rows <- rows[is.finite(rows)]
  roles <- ifelse(rows == ifn[1], "final", "base")
  M <- lapply(rows, function(i) fits[[tab$Run[i]]])
  names(M) <- vapply(M, `[[`, "", "name")
  roles <- stats::setNames(roles, names(M))
  if (anyDuplicated(names(M))) stop("The base and the final model are the same run: mark two different runs as Base and Final.")
  say(sprintf("models: %s", paste(sprintf("%s (%s)", names(M), roles), collapse = ", ")))

  fin <- M[[length(M)]]
  author  <- meta$author %||% Sys.getenv("USERNAME", "the sponsor")
  drug    <- meta$drug %||% "Drug X"
  study   <- meta$study %||% "Study XXX-001"
  sponsor <- meta$sponsor %||% "the sponsor"

  # 1. the dataset -----------------------------------------------------------------------------
  say("1 of 5: the analysis dataset -> SAS XPORT")
  data_file <- psub_find_data(fin)
  if (!nzchar(data_file))
    stop("The dataset of the final model was not found (", fin$data %||% "", "): the package cannot be built without it.")
  fin$data <- data_file
  src <- utils::read.csv(data_file, stringsAsFactors = FALSE, check.names = TRUE)
  stem <- psub_stem(data_file)
  xn <- psub_xpt_names(names(src))
  info <- lapply(names(src), function(cn) psub_col_info(src[[cn]], cn)); names(info) <- names(src)

  analysis <- file.path(out_dir, "m5", "datasets", stem, "analysis", "legacy")
  for (s in c("datasets", "programs")) dir.create(file.path(analysis, s), recursive = TRUE, showWarnings = FALSE)

  d <- src
  # SAS XPORT has no missing value for text: a missing text value is written, and read back, as empty
  for (cn in names(d)) if (info[[cn]]$type == "numeric") d[[cn]] <- psub_num(d[[cn]]) else {
    x <- trimws(as.character(d[[cn]])); x[is.na(x)] <- ""; d[[cn]] <- x }
  names(d) <- unname(xn[names(src)])
  labels <- substr(names(src), 1, 40)
  xpt <- file.path(analysis, "datasets", paste0(stem, ".xpt"))
  writer <- psub_write_xpt(d, xpt, name = stem, label = paste(drug, "population PK analysis dataset"), labels = labels)
  back <- psub_read_xpt(xpt)
  d2 <- d; for (v in names(d2)) attributes(d2[[v]]) <- NULL
  round_trip <- isTRUE(all.equal(back, d2, check.attributes = FALSE, tolerance = 1e-10))
  say(sprintf("   %s.xpt written with %s: %d records x %d columns, read back %s",
              stem, writer, nrow(d), ncol(d), if (round_trip) "identical" else "DIFFERENT - see the notes"))

  # 2. the model files and the driver ----------------------------------------------------------
  say("2 of 5: the model files and the program a reviewer runs")
  notes <- character(0)
  pkg_txt <- list()
  for (m in names(M)) {
    f <- M[[m]]
    txt <- if (nzchar(f$mfile %||% "") && file.exists(f$mfile)) readLines(f$mfile, warn = FALSE) else character(0)
    if (!length(txt)) stop("Run ", m, " has no model file (.mmdl): it cannot go in the package.")
    pt <- tryCatch(psub_package_mmdl(txt, paste0(stem, ".csv"), xn, author),
                   error = function(e) stop("Run ", m, ": ", conditionMessage(e), call. = FALSE))
    writeLines(pt, file.path(analysis, "programs", paste0(m, "-mmdl.txt")))
    pkg_txt[[m]] <- pt
  }
  writeLines(psub_driver(stem, names(M), stem), file.path(analysis, "programs", paste0(stem, "-run.r")))

  # 3. the listings ------------------------------------------------------------------------------
  say("3 of 5: a listing of every run")
  for (m in names(M))
    writeLines(psub_listing(M[[m]], roles[[m]],
                            paste0("the analysis run in ", basename(dirname(M[[m]]$dir)), "/", basename(M[[m]]$dir),
                                   " (copied for the package, not fitted again)")),
               file.path(analysis, "programs", paste0(m, "-listing.txt")))

  # 4. the check ----------------------------------------------------------------------------------
  say("4 of 5: does the package hold what was run?")
  pkg_data <- back
  rows_chk <- lapply(names(M), function(m) {
    f <- M[[m]]
    orig <- readLines(f$mfile, warn = FALSE)
    same_pml <- identical(psub_pml(pkg_txt[[m]]), psub_pml(orig))
    rd <- psub_run_data(f)
    same_data <- if (is.null(rd)) NA else psub_same_records(psub_records(pkg_data, pkg_txt[[m]]), psub_records(rd, orig))
    data.frame(model = m, role = roles[[m]],
               model_code_identical = same_pml, data_identical = same_data,
               run_minus2LL = round(f$ofv, 3), return_code = f$ret,
               pass = isTRUE(same_pml) && isTRUE(same_data) && round_trip, stringsAsFactors = FALSE)
  })
  check <- do.call(rbind, rows_chk)
  utils::write.csv(check, file.path(out_dir, "check-report.csv"), row.names = FALSE)
  if (!round_trip) notes <- c(notes, "The XPORT file did not read back identical to the data that went in: look at the columns with text values.")
  if (any(is.na(check$data_identical))) notes <- c(notes, "For one model the data the run read could not be found (no data1.txt in the fit folder), so only the model code was compared.")
  if (!all(check$pass)) notes <- c(notes, "At least one check did not pass: the package does not yet hold exactly what was run. Do not send it.")
  say(sprintf("   %d of %d checks pass", sum(check$pass), nrow(check)))

  # 5. the two documents ---------------------------------------------------------------------------
  say("5 of 5: the data definition and the reviewer's guide")
  def <- data.frame(Variable = unname(xn[names(src)]), Label = names(src),
                    Type = vapply(info, `[[`, "", "type"), Length = vapply(info, function(i) as.character(i$len), ""),
                    `Values / range` = vapply(info, `[[`, "", "values"),
                    `Missing` = vapply(info, function(i) as.character(i$missing), ""),
                    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(def) <- NULL
  def_blocks <- list(
    list(t = "h1", x = paste("Data definition -", drug, "-", study)),
    list(t = "p", x = sprintf("Analysis dataset %s.xpt (SAS XPORT version 5): %d records, %d variables. Prepared by %s on %s.",
                              stem, nrow(d), ncol(d), sponsor, format(Sys.Date(), "%d %B %Y"))),
    list(t = "p", x = sprintf("Source file: %s (MD5 %s). The XPORT file was read back after writing and compared value by value with the source: %s.",
                              basename(fin$data), psub_md5(fin$data), if (round_trip) "identical" else "NOT identical")),
    list(t = "h2", x = "Variables"),
    list(t = "tbl", x = def, cap = "Every variable of the analysis dataset. The label is the column name of the analysis file; the variable name is its SAS XPORT name (8 characters, upper case)."),
    list(t = "h2", x = "How the models use these variables"),
    list(t = "tbl", x = do.call(rbind, lapply(names(M), function(m) {
           mp <- psub_map_pairs(pkg_txt[[m]])
           data.frame(Model = m, `Model variable` = names(mp), `Dataset variable` = unname(mp), check.names = FALSE, stringsAsFactors = FALSE) })),
         cap = "The column map of each model file (## MAP): which dataset variable each model variable reads."))
  guide_blocks <- list(
    list(t = "h1", x = paste("Reviewer's guide -", drug, "-", study)),
    list(t = "p", x = sprintf("This package holds the population pharmacokinetic analysis of %s (%s): the analysis dataset, the model files of the key models, a listing of each run, and a program to run them again. Prepared by %s on %s.",
                              drug, study, sponsor, format(Sys.Date(), "%d %B %Y"))),
    list(t = "h2", x = "The models"),
    list(t = "tbl", x = data.frame(Model = names(M), Role = unname(roles[names(M)]),
                                   Description = vapply(M, function(f) f$P$desc %||% "", ""),
                                   `-2LL` = psub_fmt(vapply(M, `[[`, 0, "ofv"), 10),
                                   AIC = psub_fmt(vapply(M, `[[`, 0, "aic"), 10),
                                   Parameters = psub_fmt(vapply(M, `[[`, 0, "npar"), 3),
                                   `Return code` = psub_fmt(vapply(M, `[[`, 0, "ret"), 2),
                                   check.names = FALSE, stringsAsFactors = FALSE),
         cap = "The models in this package. The full results of each are in programs/<model>-listing.txt."),
    list(t = "h2", x = "What is in the folder"),
    list(t = "tbl", x = data.frame(Folder = c("datasets", "programs", "programs", "programs", "programs"),
                                   File = c(paste0(stem, ".xpt"), "<model>-mmdl.txt", "<model>-listing.txt",
                                            paste0(stem, "-run.r"), "define.docx / reviewers-guide.docx"),
                                   What = c("the analysis dataset, SAS XPORT version 5",
                                            "the model file that was run, with the dataset variable names of this package",
                                            "the results of the sponsor's run of that model",
                                            "the program that repeats the fits from the files in this package",
                                            "this guide and the data definition"),
                                   check.names = FALSE, stringsAsFactors = FALSE), cap = ""),
    list(t = "h2", x = "How to run the models again"),
    list(t = "p", x = "The models were fitted with the Certara NLME engine through the R package Certara.RsNLME. With that engine and a licence installed, in R:"),
    list(t = "code", x = c("Sys.setenv(RERUN_EXECUTE = \"1\")",
                           sprintf("source(\"<this folder>/programs/%s-run.r\")", stem),
                           "",
                           "# one model only:",
                           sprintf("Sys.setenv(RERUN_EXECUTE = \"1\", RERUN_MODELS = \"%s\")", names(M)[length(M)]))),
    list(t = "p", x = sprintf("The program writes a folder rerun/<date_time>/ with the dataset as .csv, the engine output of each model, and <model>-rerun-listing.txt. Compare the -2 log likelihood with the sponsor's value in programs/<model>-listing.txt: the final model %s gives %s.",
                              names(M)[length(M)], psub_fmt(fin$ofv, 10))),
    list(t = "h2", x = "Quality control done by the sponsor"),
    list(t = "p", x = "Before this package was written, every model file in it was compared with the model that was actually run, and the records each model reads from the package dataset were compared with the records the run read. The result is in check-report.csv (not submitted):"),
    list(t = "tbl", x = check, cap = "Every row must say TRUE in the last column."))

  files <- character(0)
  for (nm in list(c("define", "Data definition"), c("reviewers-guide", "Reviewer's guide"))) {
    B <- if (nm[1] == "define") def_blocks else guide_blocks
    h <- psub_html(B, file.path(analysis, "datasets", paste0(nm[1], ".html")), nm[2])
    dx <- tryCatch(psub_docx(B, file.path(analysis, "datasets", paste0(nm[1], ".docx"))), error = function(e) NA_character_)
    files <- c(files, h, if (!is.na(dx)) dx)
  }

  readme <- c(
    paste("SUBMISSION PACKAGE -", drug, "-", study),
    strrep("=", 70), "",
    "What this folder is",
    "-------------------",
    "This is what goes to the agency: the eCTD module 5 analysis folder of the population",
    "pharmacokinetic analysis. It holds the analysis dataset, the models that were run, a",
    "listing of each run and a program that repeats the fits.", "",
    sprintf("  m5/datasets/%s/analysis/legacy/", stem),
    sprintf("    datasets/  %s.xpt            the analysis dataset (SAS XPORT version 5)", stem),
    "               define.docx / .html     what every variable is",
    "               reviewers-guide.docx    what is here and how to run it",
    "    programs/  <model>-mmdl.txt        the model file that was run",
    "               <model>-listing.txt     the results of the sponsor's run",
    sprintf("               %s-run.r%s          the program a reviewer runs", stem, strrep(" ", max(0, 8 - nchar(stem)))),
    "",
    "check-report.csv (in this folder, NOT submitted) is the sponsor's own check that the",
    "package holds exactly what was run. Every row must say TRUE in the last column.",
    "",
    "What was NOT done here",
    "----------------------",
    "No model was fitted again: the listings are the results of the runs in your analysis",
    "folder. Before sending anything, read the two documents, replace the placeholder text",
    "(compound, study, sponsor) with the real wording, and have the package reviewed.",
    "",
    sprintf("Written %s by the PK workflow app.", format(Sys.time(), "%Y-%m-%d %H:%M")))
  writeLines(readme, file.path(out_dir, "README_FIRST.txt"))

  list(dir = normalizePath(out_dir, winslash = "/"), analysis = normalizePath(analysis, winslash = "/"),
       check = check, models = names(M), roles = roles, stem = stem, pass = all(check$pass),
       n_records = nrow(d), n_vars = ncol(d), round_trip = round_trip, writer = writer,
       files = files, notes = notes)
}
#<<< QC whole file
