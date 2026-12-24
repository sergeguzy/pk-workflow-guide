###############################################################################################
#  QC STEP 01 - Dataset: NONMEM layout to RsNLME layout
#
#  Does:      Reads a NONMEM dataset, checks it, and writes one column per dose point and
#             per observation.
#  Input:     NONMEM dataset (.csv)
#  Output:    RsNLME dataset (.csv), its column mapping (.rds) and a QC log (.txt)
#  Check:     Number of subjects, doses and observations before and after the conversion
#
#  Source:    02_nonmem_to_rsnlme/step2_nonmem_to_rsnlme_dataset.R (copied word for word;
#             do not edit here)
#
#  Functions: .ensure_pkgs, .bridge_ask, .nm_project_home, .nm_define_file,
#             .nm_define_read, .nm_define_write, .nm_define_get, .nm_define_codes,
#             .nm_route, .nm_unit_check, .nm_pk_cols, .nm_unit_warn, nm_to_rsnlme
###############################################################################################

#>>> QC whole file
###############################################################################
#  STEP 2 - DATASET PREPARATION
#  Generic, interactive NONMEM -> RsNLME dataset converter
#
#  Workflow reference: NONMEM_to_RsNLME_Workflow_Mapping.docx (stage 2)
#
#  What it does
#    0. Asks which dataset you start from:
#         1) a NONMEM dataset          -> steps 1-6 below (conversion)
#         2) a ready-to-use RsNLME one -> just selects it, no conversion
#       Both return list(data, mapping); mapping$output_file is the RsNLME
#       dataset to use in the next steps (mapping$start_type = nonmem/rsnlme).
#    1. Opens a file browser to select the NONMEM dataset ("." = missing).
#    2. Detects the standard NONMEM columns (ID, TIME, EVID, CMT, AMT, DV,
#       MDV, RATE, DUR, DVID, ...) and lets you confirm / override them.
#    3. DOSING: tabulates dose records (EVID = 1 or 4) by CMT and asks the
#       RsNLME dose-point name for every dosing CMT (e.g. Aa, A1).
#       Infusions (RATE > 0), modelled rate (RATE = -1) and modelled
#       duration (RATE = -2) are detected per CMT.
#    4. RESPONSES: tabulates observation records (EVID = 0) by CMT (or DVID)
#       and asks the RsNLME observation name for every response
#       (e.g. PARENT, MET, EFFECT ...). Works for PK, PK/PD, multi-analyte.
#    5. Builds the RsNLME dataset: one column per dose point, one column per
#       response, MDV kept, every other NONMEM column carried along
#       (columns whose meaning changes are kept with suffix _NM).
#    6. Runs QC checks (record counts, total dose, subjects) and asks where
#       to save the result. A QC log and a mapping file (.rds) for the next
#       steps are written next to the dataset.
#
#  THE DEFINE FILE (<dataset>_define.csv, next to the dataset; optional)
#    One row per column of the dataset, 3 columns: name, description, units (units may be empty).
#    It says what cannot be found in the data: e.g. that CMT 1 is the oral depot and CMT 2 the
#    subcutaneous one. Codes are written in the description:
#      CMT, "Doses: 1 = oral depot; 2 = SC depot; 3 = central (IV). Observations: 3 = plasma concentration"
#    Found by itself when it is next to the dataset; without one, this script ASKS the route of each
#    dose. A define file of the RsNLME dataset is written with it in every case.
#
#  How to run
#    ONE SCRIPT ONLY: open this file in RStudio and EITHER
#      - click "Source" (Ctrl+Shift+S), OR
#      - select ALL the code (Ctrl+A) and click "Run" (Ctrl+Enter).
#    Answer in the Console; Enter = [default].
#
#  Scripted re-run (reproducibility / independent QC):
#    options(nm2rsnlme.no_autorun = TRUE); source("step2_nonmem_to_rsnlme_dataset.R")
#    nm_to_rsnlme(answers = readRDS("<output>_mapping.rds")$answers)
#
#  Base R only (rstudioapi used for the file browser if available).
###############################################################################

# ----------------------------------------------------------------------------
# Missing R packages are installed automatically (CRAN). The Certara NLME
# engine itself comes with the Certara installer (not from CRAN).
# ----------------------------------------------------------------------------
.ensure_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (!length(miss)) return(invisible(TRUE))
  cat("\nInstalling missing R package(s):", paste(miss, collapse = ", "), "(once per laptop) ...\n")
  repos <- getOption("repos"); if (is.null(repos) || any(repos %in% c("", "@CRAN@"))) repos <- c(CRAN = "https://cloud.r-project.org")
  tryCatch(utils::install.packages(miss, repos = repos, quiet = TRUE),
           error = function(e) cat("   installation problem:", conditionMessage(e), "\n"))
  still <- miss[!vapply(miss, requireNamespace, logical(1), quietly = TRUE)]
  if (length(still)) cat("   NOT installed:", paste(still, collapse = ", "),
                         "- install them by hand: install.packages(c(", paste0('"', still, '"', collapse = ", "), "))\n")
  else cat("   done.\n")
  invisible(!length(still))
}

# ---- bridge to the Shiny app (06_shiny_app): only active when the app runs this script
# (option pkwf.bridge_dir). Each question is written to q.json; the app writes the
# answer to a.txt. Outside the app nothing changes.
.bridge_ask <- function(prompt, key = NULL, type = NULL, choices = NULL, title = NULL, default = NULL, labels = NULL) {
  bd <- getOption("pkwf.bridge_dir")
  if (is.null(default)) {
    m <- regmatches(prompt, regexpr("\\[([^][]*)\\][[:space:]]*:?[[:space:]]*$", prompt))
    default <- if (length(m)) sub("^\\[([^][]*)\\].*$", "\\1", m) else ""
  }
  if (is.null(type))
    type <- if (length(choices)) "choice" else if (grepl("\\(y/n\\)", prompt)) "yn" else
      if (grepl("full path", prompt, ignore.case = TRUE) && !grepl("output", prompt, ignore.case = TRUE)) "file" else "text"
  try(grDevices::graphics.off(), silent = TRUE)
  n <- getOption("pkwf.qn", 0L) + 1L; options(pkwf.qn = n)
  q <- list(id = n, prompt = trimws(prompt), type = type, title = title, choices = choices, default = default, labels = labels)
  qf <- file.path(bd, "q.json"); af <- file.path(bd, "a.txt"); tf <- paste0(qf, ".tmp")
  writeLines(jsonlite::toJSON(q, auto_unbox = TRUE, null = "null"), tf); file.rename(tf, qf)
  cat(prompt); flush(stdout())
  repeat {
    if (file.exists(file.path(bd, "STOP"))) { cat("\n[stopped from the app]\n"); quit(save = "no") }
    if (file.exists(af)) {
      x <- readLines(af, warn = FALSE, encoding = "UTF-8"); x <- if (length(x)) x[1] else ""
      unlink(c(af, qf)); cat(x, "\n"); flush(stdout())
      return(x)
    }
    Sys.sleep(0.15)
  }
}

# folder of the app's current project ("" when the script is not started by the app): PKWF_HOME/current_project.txt
.nm_project_home <- function() {
  root <- Sys.getenv("PKWF_HOME"); if (!nzchar(root) || is.null(getOption("pkwf.bridge_dir"))) return("")
  cf <- file.path(root, "current_project.txt"); if (!file.exists(cf)) return("")
  n <- trimws(readLines(cf, warn = FALSE)[1]); if (!length(n) || is.na(n) || !nzchar(n)) return("")
  lf <- file.path(root, "project_locations.txt")
  if (file.exists(lf)) for (x in strsplit(readLines(lf, warn = FALSE, encoding = "UTF-8"), "\t", fixed = TRUE))
    if (length(x) >= 2 && identical(x[1], n) && dir.exists(x[2])) return(x[2])
  h <- file.path(root, "projects", n); if (dir.exists(h)) h else ""
}

# ---- THE DEFINE FILE: name, description, units (one row per column of the dataset)
.nm_define_file <- function(data_file) paste0(sub("\\.[^.\\/]*$", "", data_file), "_define.csv")      # its usual place: next to the dataset
# reads it (csv with comma, semicolon or tab, or Excel) -> data.frame(name, description, units); stops with a clear message
.nm_define_read <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("reading an Excel define file needs the package readxl (or save it as .csv)", call. = FALSE)
    d <- as.data.frame(readxl::read_excel(path, col_types = "text"), check.names = FALSE)
  } else {
    l <- readLines(path, warn = FALSE); l <- sub("^\xef\xbb\xbf", "", l, useBytes = TRUE)
    bad <- !validUTF8(l); l[bad] <- iconv(l[bad], "latin1", "UTF-8"); Encoding(l) <- "UTF-8"      # Excel "CSV" = Windows characters
    l <- l[nzchar(gsub("[,;[:space:]\"]", "", l))]; if (length(l) < 2L) stop("the define file is empty", call. = FALSE)
    nc <- function(s) lengths(regmatches(l[1], gregexpr(s, l[1], fixed = TRUE)))
    sep <- c(",", ";", "\t")[which.max(c(nc(","), nc(";"), nc("\t")))]
    n <- utils::count.fields(textConnection(l), sep = sep, quote = "\"", comment.char = ""); k <- n[1]
    if (anyNA(n)) stop("the define file has a quote that is not closed", call. = FALSE)
    if (any(n > k)) stop(sprintf("line %d of the define file has %d cells instead of %d: put the description between \"double quotes\" (Excel does it by itself)", which(n > k)[1], n[n > k][1], k), call. = FALSE)
    d <- utils::read.table(text = l, header = TRUE, sep = sep, quote = "\"", comment.char = "", fill = TRUE, colClasses = "character",
                           check.names = FALSE, na.strings = character(0), strip.white = TRUE, encoding = "UTF-8")
  }
  h <- tolower(trimws(names(d))); pick <- function(w, j) { i <- which(h %in% w); if (length(i)) i[1] else if (j <= ncol(d)) j else NA }
  a <- pick(c("name", "column", "header", "variable", "column name", "header name"), 1L)
  b <- pick(c("description", "definition", "label", "meaning"), 2L); u <- pick(c("units", "unit"), 3L)
  if (is.na(b)) stop("the define file needs at least 2 columns: name and description (units is the third one)", call. = FALSE)
  g <- function(i) { v <- if (is.na(i)) rep("", nrow(d)) else trimws(as.character(d[[i]])); v[is.na(v) | v == "."] <- ""; v }
  r <- data.frame(name = sub("^#", "", g(a)), description = gsub("[[:space:]]+", " ", g(b)), units = g(u), stringsAsFactors = FALSE)
  r <- r[nzchar(r$name), , drop = FALSE]; dup <- unique(r$name[duplicated(toupper(r$name))])
  if (length(dup)) stop("the define file describes a column twice: ", paste(dup, collapse = ", "), call. = FALSE)
  if (!nrow(r)) stop("the define file describes no column", call. = FALSE)
  rownames(r) <- NULL; r
}
.nm_define_write <- function(def, path) {
  l <- c("name,description,units", apply(def[c("name", "description", "units")], 1, function(v) paste0("\"", gsub("\"", "\"\"", v), "\"", collapse = ",")))
  con <- file(path, "wb"); on.exit(close(con)); writeLines(enc2utf8(l), con, sep = "\r\n", useBytes = TRUE); invisible(path)
}
.nm_define_get <- function(def, col, what = "description") {      # "" when the column is not described
  if (is.null(def) || !length(col) || is.na(col) || !nzchar(col)) return("")
  i <- match(toupper(col), toupper(def$name)); if (is.na(i)) "" else def[[what]][i]
}
# the codes written in a description: "Doses: 1 = oral depot; 2 = SC depot. Observations: 3 = plasma" -> c("1" = "oral depot", ...)
# use = "dose" / "obs": the part after "Doses:" / "Observations:" when the text has these words, else the whole text
.nm_define_codes <- function(txt, use = "") {
  if (!nzchar(txt)) return(character(0))
  pd <- regexpr("\\b(dose|doses|dosing)\\s*:", txt, ignore.case = TRUE, perl = TRUE); po <- regexpr("\\b(obs|observation|observations|response|responses)\\s*:", txt, ignore.case = TRUE, perl = TRUE)
  if (nzchar(use) && (pd > 0 || po > 0)) { me <- if (use == "dose") pd else po; ot <- if (use == "dose") po else pd
    if (me < 0) return(character(0))
    txt <- substr(txt, me + attr(me, "match.length"), if (ot > me) ot - 1L else nchar(txt)) }
  p <- gregexpr("(?<![A-Za-z0-9_.])-?[0-9]+\\s*=\\s*", txt, perl = TRUE)[[1]]; if (p[1] < 0) return(character(0))
  s <- p + attr(p, "match.length"); e <- c(p[-1] - 1L, nchar(txt))
  v <- substring(txt, s, e); v <- sub(";.*$", "", v); v <- sub("\\.\\s.*$", "", v); v <- trimws(sub("[[:space:],;.]+$", "", v))
  k <- sub("\\s*=\\s*$", "", substring(txt, p, s - 1L)); ok <- nzchar(v) & !duplicated(k); stats::setNames(v[ok], k[ok])
}
# the route named in a text: oral, sc, im, iv, or "" (the first one written)
.nm_route <- function(txt) {
  re <- c(oral = "\\boral(ly)?\\b|\\bmouth\\b|\\bpo\\b|per os", sc = "subcut|\\bsc\\b|\\bs\\.c\\.", im = "intramusc|\\bim\\b|\\bi\\.m\\.", iv = "intraven|\\biv\\b|\\bi\\.v\\.")
  t <- gsub("_", " ", tolower(txt)); p <- vapply(re, function(r) as.integer(regexpr(r, t, perl = TRUE)), 1L); p <- p[p > 0]
  if (length(p)) names(p)[which.min(p)] else ""
}
.NM_ROUTES <- c(oral = "oral (by mouth)", sc = "subcutaneous (SC)", im = "intramuscular (IM)", iv = "intravenous (IV), into the central compartment", other = "other, or I do not know")
# dose unit against concentration unit: in which unit does the volume come out? list(ok, text), NULL when a unit is not known
.nm_unit_check <- function(dose, conc) {
  m <- c(kg = 1e3, g = 1, mg = 1e-3, ug = 1e-6, mcg = 1e-6, ng = 1e-9, pg = 1e-12, mol = 1, mmol = 1e-3, umol = 1e-6, nmol = 1e-9, pmol = 1e-12)
  v <- c(l = 1, dl = 0.1, ml = 1e-3, ul = 1e-6); cl <- function(u) gsub("\\s", "", gsub("\u00b5|\u03bc", "u", tolower(u)))
  a <- cl(dose); perkg <- grepl("/kg$", a); a <- sub("/kg$", "", a); b <- strsplit(cl(conc), "/", fixed = TRUE)[[1]]
  if (length(b) == 1L && b %in% c("nm", "um", "mm", "pm")) b <- c(paste0(substr(b, 1, 1), "mol"), "l")
  if (length(b) != 2L || !a %in% names(m) || !b[1] %in% names(m) || !b[2] %in% names(v)) return(NULL)
  if (grepl("mol", a) != grepl("mol", b[1])) return(list(ok = FALSE, text = sprintf("the dose is in %s and the concentration in %s: one is in moles, the other in grams. They can be converted with the molecular weight (Data tools, Properties, Convert).", dose, conc)))
  k <- unname(m[a] / (m[b[1]] / v[b[2]])); kg <- if (perkg) " per kg" else ""
  if (abs(k - 1) < 1e-9) return(list(ok = TRUE, text = sprintf("the units agree: dose in %s and concentration in %s give a volume in L%s.", dose, conc, kg)))
  list(ok = FALSE, text = sprintf("the dose is in %s and the concentration in %s, so the volume would be in units of %s L%s, not in L. To have L, the concentration can be converted to %s/L (Data tools, Properties, Convert).", dose, conc, format(k, scientific = FALSE, big.mark = ""), kg, a))
}

# the dose and the concentration columns of a dataset whose mapping is not known (by their names, or "concentration" in the description)
.nm_pk_cols <- function(n, desc = rep("", length(n))) { x <- grepl("_NM$|_Rate$|_Duration$", n); dose <- grepl("^(AMT|Aa|A1)", n) & !x
  list(dose = n[dose], conc = n[!x & !dose & (toupper(n) %in% c("DV", "COBS", "C1OBS", "CONC", "CP") | grepl("concentration", desc, ignore.case = TRUE))]) }
# the warnings (only when the units do NOT match): every dose unit against every concentration unit
.nm_unit_warn <- function(doses, concs) { z <- list(); for (a in unique(doses[nzchar(doses)])) for (b in unique(concs[nzchar(concs)])) z[[length(z) + 1L]] <- .nm_unit_check(a, b)
  unlist(lapply(z, function(k) if (!is.null(k) && !k$ok) k$text)) }
nm_to_rsnlme <- function(answers = NULL) {
  .ensure_pkgs("rstudioapi")

  ## ---------------------------------------------------------------------
  ## helpers
  ## ---------------------------------------------------------------------
  .ans_env <- new.env()
  .ans_env$queue <- answers          # optional pre-recorded answers
  .ans_env$log   <- character(0)     # every answer given (for replay)
  .ans_env$replay <- length(answers) > 0

  ask <- function(question, default = "") {
    prompt <- if (nzchar(default)) sprintf("%s [%s]: ", question, default)
              else sprintf("%s: ", question)
    qt <- .ans_env$qtype; qch <- .ans_env$choices; qti <- .ans_env$ctitle      # for this question only
    qlb <- .ans_env$labels; key <- .ans_env$key; if (is.null(key)) key <- ""
    .ans_env$qtype <- NULL; .ans_env$choices <- NULL; .ans_env$ctitle <- NULL; .ans_env$labels <- NULL; .ans_env$key <- NULL
    # a question with a key (define file, route, Data tools) is saved under its key. Replay: it takes only the answer with
    # that key, else its default (a list saved by an older version has none); the other questions skip the keyed answers
    kq <- function() { n <- names(.ans_env$queue); if (length(n)) n[1] else "" }
    if (!nzchar(key)) while (length(.ans_env$queue) && nzchar(kq())) .ans_env$queue <- .ans_env$queue[-1]
    if (.ans_env$replay && nzchar(key) && !(length(.ans_env$queue) && identical(kq(), key))) {
      x <- ""; cat(prompt, "(not in the saved answers: default)\n", sep = "")
    } else if (length(.ans_env$queue) > 0) {
      x <- as.character(.ans_env$queue[[1]])
      .ans_env$queue <- .ans_env$queue[-1]
      cat(prompt, x, "\n", sep = "")
    } else if (!is.null(getOption("pkwf.bridge_dir"))) {     # run from the Shiny app
      x <- .bridge_ask(prompt, type = qt, choices = qch, title = qti, default = default, labels = qlb)
    } else if (interactive()) {
      x <- readline(prompt)
    } else {
      x <- ""
      cat(prompt, "(default used)\n", sep = "")
    }
    x <- trimws(x)
    if (!nzchar(x)) x <- default
    .ans_env$log <- c(.ans_env$log, stats::setNames(x, key))
    x
  }

  ask_yn <- function(question, default = "y", key = "") {
    repeat {
      .ans_env$key <- key
      x <- tolower(ask(paste0(question, " (y/n)"), default))
      if (x %in% c("y", "yes")) return(TRUE)
      if (x %in% c("n", "no"))  return(FALSE)
      cat("  Please answer y or n.\n")
    }
  }

  ask_choice <- function(question, choices, default = 1, key = "") {
    .ans_env$choices <- choices; .ans_env$ctitle <- question    # for the Shiny app
    cat(question, "\n", sep = "")
    for (i in seq_along(choices)) cat(sprintf("   %d) %s\n", i, choices[i]))
    repeat {
      .ans_env$key <- key
      x <- suppressWarnings(as.integer(ask("  Choice", as.character(default))))
      if (!is.na(x) && x >= 1 && x <= length(choices)) return(x)
      cat("  Please type a number between 1 and", length(choices), "\n")
    }
  }

  valid_name <- function(x) grepl("^[A-Za-z][A-Za-z0-9_]*$", x)

  ask_name <- function(question, default, taken) {
    repeat {
      x <- ask(question, default)
      if (!valid_name(x)) {
        cat("  Name must start with a letter and contain only letters, digits or _.\n")
      } else if (toupper(x) %in% toupper(taken)) {
        cat("  '", x, "' is already used (or is an existing column). Choose another.\n", sep = "")
      } else return(x)
    }
  }

  section <- function(title) {
    cat("\n", strrep("=", 75), "\n  ", title, "\n", strrep("=", 75), "\n", sep = "")
  }

  find_col <- function(nms, candidates) {
    for (cand in candidates) {          # candidates are in priority order
      hit <- nms[toupper(nms) == toupper(cand)]
      if (length(hit)) return(hit[1])
    }
    ""
  }

  ask_col <- function(label, nms, default, required = FALSE) {
    repeat {
      # in the app: a drop-down list of the dataset columns (+ 'none' when the column is optional)
      .ans_env$qtype <- "select"; .ans_env$choices <- c(nms, if (!required) "none")
      .ans_env$ctitle <- sprintf("Column for %s%s", label, if (required) "" else "  (none = absent)")
      .ans_env$labels <- define_labels(nms, if (!required) "none")
      x <- ask(sprintf("  Column for %-6s (type 'none' if absent)", label),
               if (nzchar(default)) default else "none")
      if (tolower(x) == "none") {
        if (required) { cat("  ", label, " is required.\n", sep = ""); next }
        return("")
      }
      hit <- nms[toupper(nms) == toupper(x)]
      if (length(hit)) return(hit[1])
      cat("  Column '", x, "' not found in the dataset.\n", sep = "")
    }
  }

  # ---- the define file of a dataset: found next to it, or chosen, or a draft to fill in, or none
  def <- NULL; def_path <- ""
  with_units <- function(n, u) ifelse(nzchar(u), sprintf("%s (%s)", n, u), n)
  define_labels <- function(nms, more = NULL) {          # "AMT_SC (mg)  -  Dose given subcutaneously" in the lists of the app
    if (is.null(def)) return(NULL)
    c(vapply(nms, function(k) { t <- .nm_define_get(def, k); u <- .nm_define_get(def, k, "units")
      if (nchar(t) > 90) t <- paste0(substr(t, 1, 87), "...")
      paste0(k, if (nzchar(u)) sprintf(" (%s)", u), if (nzchar(t)) paste0("  -  ", t)) }, "", USE.NAMES = FALSE), more) }
  read_define <- function(p, nms) {
    d <- tryCatch(.nm_define_read(p), error = function(e) { cat("\n  The define file cannot be used:", conditionMessage(e), "\n"); NULL })
    if (is.null(d)) return(FALSE)
    if (!any(toupper(d$name) %in% toupper(nms))) { cat("\n  This define file describes no column of the dataset:", basename(p), "\n"); return(FALSE) }
    def <<- d; def_path <<- normalizePath(p, winslash = "/")
    note(sprintf("Define file: %s (%d columns described).", basename(p), sum(toupper(nms) %in% toupper(d$name))))
    i <- match(toupper(nms), toupper(d$name)); hu <- with_units(nms, ifelse(is.na(i), "", d$units[i])); w <- max(nchar(hu))      # the units with the names, as in Phoenix
    for (j in seq_along(nms)) if (!is.na(i[j])) {
      cat(paste(strwrap(d$description[i[j]], width = 95,
                        initial = sprintf("   %-*s  ", w, hu[j]), prefix = strrep(" ", w + 5L)), collapse = "\n"), "\n", sep = "") }
    if (anyNA(i)) note("Columns not in the define file: ", paste(nms[is.na(i)], collapse = ", "), ".")
    more <- setdiff(toupper(d$name), toupper(nms))
    if (length(more)) note("In the define file but not in the dataset (check the names): ", paste(d$name[toupper(d$name) %in% more], collapse = ", "), ".")
    TRUE }
  get_define <- function(data_file, nms) {
    section("Q1b - DEFINE FILE (what each column is: name, description, units)")
    own <- .nm_define_file(data_file)
    if (file.exists(own) && read_define(own, nms)) return(invisible())
    cat("  The data alone cannot say what a code means: oral and subcutaneous depots, for example, look the same.\n",
        "  A define file says it. It has one row per column of the dataset and 3 columns: name, description, units.\n", sep = "")
    repeat {
      ch <- ask_choice("Do you have a define file for this dataset?",
                       c("No  -> continue, I answer the questions about the doses here",
                         "Yes  -> choose the file",
                         "Make a draft now  -> I fill it in (Excel), then continue"), 1, key = "define")
      if (ch == 1) return(invisible())
      if (ch == 3) {
        if (!file.exists(own)) {
          .nm_define_write(data.frame(name = nms, description = "", units = "", stringsAsFactors = FALSE), own)
          cat("\n  Draft written:\n  ", own, "\n  Open it in Excel, fill description and units, save it and close Excel.\n",
              "  For a column of codes, write them in the description: Doses: 1 = oral; 2 = SC. Observations: 3 = plasma concentration\n", sep = "")
        } else cat("\n  This file already exists, it is not replaced:\n  ", own, "\n", sep = "")
        if (!ask_yn("  Is it filled in and saved? (y = read it, n = continue without it)", "y", key = "define_filled")) return(invisible())
        if (read_define(own, nms)) return(invisible())
        next }
      if (interactive() && !.ans_env$replay) p <- browse_file("Select the define file") else {
        .ans_env$key <- "define_file"; .ans_env$qtype <- "file"; .ans_env$ctitle <- "The define file (.csv or Excel: name, description, units)"
        p <- ask("Full path of the define file", "") }
      p <- gsub("\\\\", "/", gsub("^\"|\"$", "", p))
      if (nzchar(p) && file.exists(p) && read_define(p, nms)) return(invisible())
      if (!nzchar(p) || !file.exists(p)) cat("  File not found.\n")
      if (.ans_env$replay || (!interactive() && is.null(getOption("pkwf.bridge_dir")))) return(invisible()) } }
  # the app shows a snapshot of the dataset at each stage (tab 2, Dataset)
  to_app <- function(name, x) { bd <- getOption("pkwf.bridge_dir"); if (is.null(bd)) return(invisible())
    tf <- file.path(bd, paste0(name, ".tmp")); writeLines(jsonlite::toJSON(x, auto_unbox = TRUE), tf); file.rename(tf, file.path(bd, paste0(name, ".json"))); invisible() }
  snapshot <- function(k, stage, file) to_app(paste0("snap_", k), list(stage = stage, path = normalizePath(file, winslash = "/")))
  # after the RsNLME dataset exists (it is already saved): change it in the Data tools (tab 11 of the app)?
  # warn: units that do not match (a warning only: nothing has to be changed)
  offer_data_tools <- function(file, warn = NULL) {
    bd <- getOption("pkwf.bridge_dir"); if (is.null(bd)) return(invisible())
    section("DATA TOOLS - change the dataset before the model?")
    cat("  Tab 11 Data tools can filter, transform, convert units, join, flag BQL ... (like the data objects of Phoenix).\n",
        "  The original RsNLME dataset is always kept as it is now: the changes make a new dataset, with the list of steps\n",
        "  and an R script that redoes them.\n", sep = "")
    if (length(warn)) cat("\n", paste0("  WARNING - the units do not match: ", warn, "\n"), "  This is only a warning: you can go on without changing the units.\n", sep = "")
    if (ask_yn(paste0(if (length(warn)) "Warning: the units of the dose and of the concentration do not match (optional to change). ", "Do you want to use the Data tools (tab 11) to make changes in the RsNLME dataset?"), "n", key = "data_tools")) {
      writeLines(jsonlite::toJSON(list(path = normalizePath(file, winslash = "/"), define = def_path), auto_unbox = TRUE), file.path(bd, "datatools.tmp"))
      file.rename(file.path(bd, "datatools.tmp"), file.path(bd, "datatools_handoff.json")) }
    else if (ask_yn("Is this the final dataset, to use for fitting or simulating?", "y", key = "final_dataset")) {
      to_app("final_handoff", list(path = normalizePath(file, winslash = "/")))
      cat("  The Model builder, tab 3, the automatic route and the simulations use this dataset from now on.\n") }
    invisible() }

  qc <- character(0)
  note <- function(...) { msg <- paste0(...); qc <<- c(qc, msg); cat(msg, "\n") }

  ## ---------------------------------------------------------------------
  ## Q1 - NONMEM dataset location
  ## ---------------------------------------------------------------------
  if (interactive() && is.null(answers)) cat("\014")   # clear the RStudio console
  cat("\nSTEP 2 - NONMEM -> RsNLME DATASET  (type answers in the Console, Enter = [default])\n")

  browse_file <- function(caption = "Select the NONMEM dataset") {
    # 1) RStudio native dialog (opens in front of RStudio)
    if (requireNamespace("rstudioapi", quietly = TRUE) &&
        isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
      f <- tryCatch(rstudioapi::selectFile(caption = caption,
                                           path = getwd(), existing = TRUE),
                    error = function(e) NULL)
      if (is.null(f)) f <- ""
      return(f)                       # ONE dialog only - no cascade on cancel
    }
    # 2) outside RStudio: Windows explorer dialog / generic R chooser
    if (.Platform$OS.type == "windows") {
      f <- tryCatch(utils::choose.files(caption = caption, multi = FALSE),
                    error = function(e) character(0))
      return(if (length(f)) f[1] else "")
    }
    tryCatch(file.choose(), error = function(e) "")
  }

  ## ---------------------------------------------------------------------
  ## Q0 - which dataset do you start from?
  ## ---------------------------------------------------------------------
  section("Q0 - STARTING DATASET")
  start_type <- NA_integer_
  # interactive RStudio: ask in a POP-UP WINDOW (two buttons)
  if (interactive() && length(.ans_env$queue) == 0 &&
      requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    cat("  A window is opening: which dataset do you have? (check the taskbar if you don't see it)\n")
    flush.console()
    pick <- tryCatch(rstudioapi::showQuestion(
      title   = "Starting dataset",
      message = paste0("Which dataset do you have?\n\n",
                       "NONMEM dataset  ->  it will be converted to an RsNLME dataset\n",
                       "RsNLME dataset  ->  already ready to use, no conversion"),
      ok = "NONMEM dataset (convert)", cancel = "RsNLME dataset (ready)"),
      error = function(e) NA)
    if (isTRUE(pick))  start_type <- 1L
    if (isFALSE(pick)) start_type <- 2L
    if (!is.na(start_type)) {
      cat("  Answer:", c("NONMEM dataset -> convert", "RsNLME dataset -> no conversion")[start_type], "\n")
      .ans_env$log <- c(.ans_env$log, as.character(start_type))
    }
  }
  # otherwise (no RStudio, scripted replay, window failed): ask in the Console
  if (is.na(start_type))
    start_type <- ask_choice("Which dataset do you have?",
                             c("A NONMEM dataset  -> convert it to an RsNLME dataset",
                               "An RsNLME dataset that is ready to use  -> no conversion"), 1)

  if (start_type == 2) {
    section("Q1 - RsNLME DATASET (ready to use)")
    rs_file <- ""
    if (interactive() && length(.ans_env$queue) == 0) {
      cat("  Opening the file browser - select the RsNLME dataset ...\n"); flush.console()
      rs_file <- gsub("\\\\", "/", browse_file("Select the RsNLME dataset"))
      if (requireNamespace("rstudioapi", quietly = TRUE))
        try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
      if (nzchar(rs_file) && file.exists(rs_file)) .ans_env$log <- c(.ans_env$log, rs_file)
    }
    while (!(nzchar(rs_file) && file.exists(rs_file))) {
      rs_file <- ask("Full path of the RsNLME dataset (or press Enter to browse)", "")
      if (!nzchar(rs_file) && interactive()) rs_file <- browse_file("Select the RsNLME dataset")
      rs_file <- gsub("\\\\", "/", gsub("^\"|\"$", "", rs_file))
      if (nzchar(rs_file) && file.exists(rs_file)) break
      cat("  File not found, try again.\n")
      if (!interactive() && is.null(getOption("pkwf.bridge_dir")) && length(.ans_env$queue) == 0) stop("No valid RsNLME dataset.")
    }
    first_line <- readLines(rs_file, n = 1, warn = FALSE)
    sep <- if (grepl(",", first_line)) "," else if (grepl(";", first_line)) ";"
           else if (grepl("\t", first_line)) "\t" else ""
    rs <- read.table(rs_file, header = TRUE, sep = sep, na.strings = c(".", "NA", ""),
                     stringsAsFactors = FALSE, check.names = FALSE,
                     strip.white = TRUE, comment.char = "", quote = "\"")
    names(rs) <- sub("^#", "", names(rs))
    id_c <- find_col(names(rs), c("ID", "USUBJID", "SUBJ"))
    cat(sprintf("\n  Read %d records x %d columns%s from:\n  %s\n", nrow(rs), ncol(rs),
                if (nzchar(id_c)) sprintf(", %d subjects (%s)", length(unique(rs[[id_c]])), id_c) else "",
                rs_file))
    cat("  Columns:", paste(names(rs), collapse = ", "), "\n"); snapshot(2, "RsNLME dataset", rs_file)
    get_define(rs_file, names(rs))
    own <- .nm_define_file(rs_file)                       # chosen elsewhere: a copy next to the dataset (tabs 4 and 11 read it there)
    if (!is.null(def) && !file.exists(own)) { .nm_define_write(def, own); def_path <- own; cat("\n  Define file copied next to the dataset:\n  ", own, "\n", sep = "") }
    cat("\n  No conversion needed - this dataset is used as is in the next steps.\n")
    mapping <- list(
      created     = format(Sys.time()),
      R_version   = R.version.string,
      start_type  = "rsnlme",
      input_file  = normalizePath(rs_file, winslash = "/"),
      output_file = normalizePath(rs_file, winslash = "/"),
      define      = def)
    k <- .nm_pk_cols(names(rs), vapply(names(rs), function(z) .nm_define_get(def, z), "")); gu <- function(z) vapply(z, function(w) .nm_define_get(def, w, "units"), "")
    offer_data_tools(rs_file, .nm_unit_warn(gu(k$dose), gu(k$conc)))
    mapping$answers <- as.list(.ans_env$log)
    return(invisible(list(data = rs, mapping = mapping)))
  }

  section("Q1 - NONMEM DATASET")

  # open the file browser IMMEDIATELY (no typing needed) when run interactively
  in_file <- ""
  if (interactive() && length(.ans_env$queue) == 0) {
    cat("  Opening the file browser - select the NONMEM dataset ...\n")
    flush.console()
    in_file <- gsub("\\\\", "/", browse_file())
    # give keyboard focus back to the Console so Enter answers the questions
    if (requireNamespace("rstudioapi", quietly = TRUE))
      try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
    if (nzchar(in_file) && file.exists(in_file)) {
      cat("  Selected:", in_file, "\n")
      .ans_env$log <- c(.ans_env$log, in_file)
    } else {
      cat("  No file selected in the browser.\n")
      in_file <- ""
    }
  }

  while (!(nzchar(in_file) && file.exists(in_file))) {
    cands <- list.files(getwd(), pattern = "\\.(csv|txt|dat|prn)$", ignore.case = TRUE)
    cat("  Current folder:", getwd(), "\n")
    if (length(cands)) {
      cat("  Data files found here:\n")
      for (i in seq_along(cands)) cat(sprintf("   %d) %s\n", i, cands[i]))
    }
    in_file <- ask("Type a NUMBER from the list, a FULL PATH, or press Enter to browse", "")
    num <- suppressWarnings(as.integer(in_file))
    if (!is.na(num) && num >= 1 && num <= length(cands)) {
      in_file <- file.path(getwd(), cands[num])
    } else if (!nzchar(in_file) && interactive()) {
      in_file <- browse_file()
    }
    in_file <- gsub("\\\\", "/", gsub("^\"|\"$", "", in_file))
    if (nzchar(in_file) && file.exists(in_file)) break
    cat("  File not found, try again.\n")
    if (!interactive() && is.null(getOption("pkwf.bridge_dir")) && length(.ans_env$queue) == 0) stop("No valid input file.")
  }

  first_line <- readLines(in_file, n = 1, warn = FALSE)
  sep <- if (grepl(",", first_line)) "," else if (grepl(";", first_line)) ";"
         else if (grepl("\t", first_line)) "\t" else ""
  nm <- read.table(in_file, header = TRUE, sep = sep, na.strings = c(".", "NA", ""),
                   stringsAsFactors = FALSE, check.names = FALSE,
                   strip.white = TRUE, comment.char = "", quote = "\"")
  # NONMEM-style header "#ID"
  names(nm) <- sub("^#", "", names(nm))
  cat(sprintf("\n  Read %d records x %d columns from:\n  %s\n", nrow(nm), ncol(nm), in_file))
  nms <- names(nm); snapshot(1, "NONMEM dataset", in_file)
  get_define(in_file, nms)

  ## ---------------------------------------------------------------------
  ## Q2 - confirm standard NONMEM columns
  ## ---------------------------------------------------------------------
  section("Q2 - NONMEM COLUMNS (press Enter to accept the detected column)")
  col <- list()
  col$ID   <- ask_col("ID",   nms, find_col(nms, c("ID", "USUBJID", "SUBJ")), TRUE)
  col$TIME <- ask_col("TIME", nms, find_col(nms, c("TIME", "TAFD", "ATFD")), TRUE)
  col$EVID <- ask_col("EVID", nms, find_col(nms, "EVID"))
  col$CMT  <- ask_col("CMT",  nms, find_col(nms, c("CMT", "CMP", "PCMT")))
  # one amount column per route (AMT_ORAL, AMT_SC, AMT_IV ...) instead of AMT + CMT: every column becomes a dose point.
  # (Taking DOSE as the amount here would put all the routes in one dose point.)
  dose_cols <- if (nzchar(find_col(nms, "AMT")) || nzchar(col$CMT)) character(0) else
    nms[grepl("^(AMT|DOSE)[_.]?[A-Za-z0-9]+", nms, ignore.case = TRUE) & vapply(nm, function(v) { v <- suppressWarnings(as.numeric(v)); pos <- !is.na(v) & v > 0
      ob <- if (nzchar(col$EVID)) suppressWarnings(as.numeric(nm[[col$EVID]])) %in% 0 else rep(FALSE, length(v))
      any(pos) && !all(pos) && !any(pos & ob) }, TRUE)]          # amounts on dose rows only (a dose GROUP is on every row)
  if (length(dose_cols) > 1) {
    cat("\n  Several dose amount columns: ", paste(dose_cols, collapse = ", "), "\n", sep = "")
    if (!ask_yn(sprintf("  One dose point for each of these columns: %s?", paste(dose_cols, collapse = ", ")), "y", key = "dose_columns")) dose_cols <- character(0)
  } else dose_cols <- character(0)
  n_file <- nrow(nm); orig_row <- seq_len(n_file)
  if (length(dose_cols)) {
    A <- vapply(dose_cols, function(k) { v <- suppressWarnings(as.numeric(nm[[k]])); !is.na(v) & v > 0 }, logical(nrow(nm)))
    if (is.null(dim(A))) A <- matrix(A, nrow = nrow(nm)); reps <- pmax(rowSums(A), 1L)                  # a row with 2 doses = 2 dose records
    k_of <- unlist(lapply(seq_len(nrow(nm)), function(i) if (any(A[i, ])) which(A[i, ]) else 0L))
    orig_row <- rep(orig_row, reps); nm <- nm[orig_row, , drop = FALSE]; rownames(nm) <- NULL
    nm$AMT <- NA_real_; for (j in seq_along(dose_cols)) nm$AMT[k_of == j] <- as.numeric(nm[[dose_cols[j]]][k_of == j])
    nm$CMT <- ifelse(k_of > 0, k_of, length(dose_cols) + 1L); col$AMT <- "AMT"; col$CMT <- "CMT"      # observations: the next number
    note(sprintf("Dose columns: %s -> one dose point each (numbered %s; observations %d).", paste(dose_cols, collapse = ", "),
                 paste(seq_along(dose_cols), collapse = ", "), length(dose_cols) + 1L))
    if (any(reps > 1)) note(sprintf("%d row(s) with several doses were written as one record per dose.", sum(reps > 1)))
  } else col$AMT  <- ask_col("AMT",  nms, find_col(nms, c("AMT", "DOSE")), TRUE)
  col$DV   <- ask_col("DV",   nms, find_col(nms, c("DV", "CONC", "ODV")), TRUE)
  col$MDV  <- ask_col("MDV",  nms, find_col(nms, "MDV"))
  col$DVID <- ask_col("DVID", nms, find_col(nms, c("DVID", "TYPE", "YTYPE")))

  rate_cands <- nms[grepl("^RATE", toupper(nms))]
  def_rate <- if ("RATE" %in% toupper(nms)) find_col(nms, "RATE")
              else if (length(rate_cands)) rate_cands[1] else ""
  if (length(rate_cands) > 1)
    cat("  Several RATE-like columns found: ", paste(rate_cands, collapse = ", "),
        "\n  -> choose the one used in $INPUT of the NONMEM control stream.\n", sep = "")
  col$RATE <- ask_col("RATE", nms, def_rate)
  col$DUR  <- ask_col("DUR",  nms, find_col(nms, c("DUR", "D1", "TINF")))

  for (k in c("ID", "TIME", "AMT", "DV")) nm[[col[[k]]]] <- suppressWarnings(as.numeric(nm[[col[[k]]]]))

  ## commented-out records (C column, NONMEM IGNORE=@ / IGNORE=C)
  ccol <- find_col(nms, "C")
  if (nzchar(ccol)) {
    flag <- !is.na(nm[[ccol]]) & as.character(nm[[ccol]]) != "" & as.character(nm[[ccol]]) != "0"
    if (any(flag)) {
      cat(sprintf("\n  %d records are flagged in column '%s' (NONMEM IGNORE).\n", sum(flag), ccol))
      if (ask_yn("  Exclude these records?", "y")) {
        nm <- nm[!flag, , drop = FALSE]; orig_row <- orig_row[!flag]
        note(sprintf("Excluded %d records flagged in column %s.", sum(flag), ccol))
      }
    }
  }

  ## derive EVID / MDV / CMT if missing
  if (!nzchar(col$EVID)) {
    nm$EVID <- ifelse(!is.na(nm[[col$AMT]]) & nm[[col$AMT]] > 0, 1, 0)
    col$EVID <- "EVID"; note("EVID absent: derived as 1 when AMT > 0, else 0.")
  }
  if (!nzchar(col$MDV)) {
    nm$MDV <- ifelse(nm[[col$EVID]] != 0 | is.na(nm[[col$DV]]), 1, 0)
    col$MDV <- "MDV"; note("MDV absent: derived as 1 for non-observation or missing DV.")
  }
  if (!nzchar(col$CMT)) {
    nm$CMT <- 1; col$CMT <- "CMT"; note("CMT absent: all records assigned CMT = 1.")
  }
  evid <- as.numeric(nm[[col$EVID]])
  cmt  <- as.numeric(nm[[col$CMT]])

  ## ---------------------------------------------------------------------
  ## Q3 - DOSING
  ## ---------------------------------------------------------------------
  section("Q3 - DOSING (EVID = 1 or 4)")
  is_dose <- evid %in% c(1, 4)
  dose_cmts <- sort(unique(cmt[is_dose]))
  if (!length(dose_cmts)) stop("No dose records (EVID 1 or 4) found.")

  rate_v <- if (nzchar(col$RATE)) suppressWarnings(as.numeric(nm[[col$RATE]])) else rep(NA_real_, nrow(nm))
  dur_v  <- if (nzchar(col$DUR))  suppressWarnings(as.numeric(nm[[col$DUR]]))  else rep(NA_real_, nrow(nm))

  dose_tab <- do.call(rbind, lapply(dose_cmts, function(k) {
    i <- is_dose & cmt == k
    r <- rate_v[i]
    type <- if (all(is.na(r) | r == 0)) "bolus / first-order"
            else if (all(r == -2, na.rm = TRUE)) "RATE=-2 (modelled duration, e.g. zero-order input)"
            else if (all(r == -1, na.rm = TRUE)) "RATE=-1 (modelled rate)"
            else if (all(r > 0, na.rm = TRUE)) "infusion (RATE > 0 in data)"
            else "mixed RATE values"
    data.frame(CMT = k, n_records = sum(i), n_subjects = length(unique(nm[[col$ID]][i])),
               AMT_min = min(nm[[col$AMT]][i], na.rm = TRUE),
               AMT_max = max(nm[[col$AMT]][i], na.rm = TRUE),
               input_type = type, stringsAsFactors = FALSE)
  }))
  print(dose_tab, row.names = FALSE)

  # extra descriptive columns to help the user recognise each CMT
  route_col <- nms[toupper(nms) %in% c("ROUTE", "ADMIN", "ADMINC", "ROUTEC", "FORM", "FORMC")]
  if (length(route_col)) {
    cat("\n  Route-like columns on the dose records:\n")
    for (rc in route_col) {
      cat("   ", rc, ":\n")
      print(table(CMT = cmt[is_dose], nm[[rc]][is_dose]))
    }
  }

  dosing <- list()
  taken <- nms
  # proposed dose-point name (you can always type another one):
  #   dose CMT = a CMT with observations (dose and concentration in the same compartment) -> A1 (IV, central)
  #   dose CMT without observations and not an infusion -> Aa (absorption depot, NONMEM ADVAN2/4: CMT 1 = depot)
  obs_cmts0 <- sort(unique(cmt[evid == 0 & !is.na(cmt)]))
  is_depot <- function(k) { r <- rate_v[is_dose & cmt == k]
    length(obs_cmts0) > 0 && !(k %in% obs_cmts0) && !any(r > 0, na.rm = TRUE) }
  default_dp <- function(j, k) {
    if (is_depot(k)) {                               # extravascular: Aa, then Aa2, Aa3 ...
      nd <- sum(vapply(dose_cmts[seq_len(j)], is_depot, logical(1)))
      return(if (nd == 1) "Aa" else paste0("Aa", nd))
    }
    if (k %in% obs_cmts0 || length(dose_cmts) == 1) return("A1")
    paste0("A", j - 1)
  }
  if (length(obs_cmts0)) for (k in dose_cmts) cat(sprintf("  CMT %s: %s\n", k,
    if (is_depot(k)) "doses with NO observation in this CMT -> proposed as an ABSORPTION depot (Aa, oral / sc / im ...)"
    else "doses into an observed CMT -> proposed as the CENTRAL compartment (A1, IV)"))
  # what each dosing CMT is: from the define file (codes of CMT, or the description of its own dose column); not written
  # there -> ASKED, because an oral and a subcutaneous depot cannot be told apart from the data
  cmt_doses <- .nm_define_codes(.nm_define_get(def, col$CMT), "dose")
  meaning <- vapply(seq_along(dose_cmts), function(j) { k <- dose_cmts[j]
    if (length(dose_cols)) { t <- .nm_define_get(def, dose_cols[k]); if (nzchar(t)) t else dose_cols[k] } else {
      v <- cmt_doses[as.character(k)]; if (!is.na(v)) unname(v) else if (length(dose_cmts) == 1L) .nm_define_get(def, col$AMT) else "" } }, "")
  route <- vapply(meaning, .nm_route, "", USE.NAMES = FALSE)
  for (j in seq_along(dose_cmts)) {
    k <- dose_cmts[j]; lab <- if (length(dose_cols)) dose_cols[k] else paste("CMT", k)
    if (nzchar(route[j])) { cat(sprintf("\n  %s: %s  -> route: %s\n", lab, meaning[j], .NM_ROUTES[[route[j]]])); next }
    if (nzchar(meaning[j])) cat(sprintf("\n  %s: %s\n", lab, meaning[j]))
    guess <- if (is_depot(k)) { if (sum(vapply(dose_cmts, is_depot, logical(1))) > 1L) 5 else 1 } else if (k %in% obs_cmts0) 4 else 5
    r <- names(.NM_ROUTES)[ask_choice(sprintf("What is the route of the doses into %s? (the data cannot say it)", lab), unname(.NM_ROUTES), guess, key = paste0("route_", k))]
    if (r != "other") route[j] <- r }
  n_ev <- sum(route %in% c("oral", "sc", "im"))
  name_dp <- function(j, k) {                             # A1 = IV; Aa = the only extravascular dose, else Aa_oral, Aa_sc ...
    b <- if (!nzchar(route[j])) default_dp(j, k) else if (route[j] == "iv") "A1" else if (n_ev == 1L) "Aa" else paste0("Aa_", route[j])
    n <- b; i <- 1L; while (toupper(n) %in% toupper(taken)) { i <- i + 1L; n <- paste0(b, if (grepl("[0-9]$", b)) "_", i) }; n }
  for (j in seq_along(dose_cmts)) {
    k <- dose_cmts[j]
    cat(sprintf("\n  -- Dosing CMT %s  (%s)%s\n", k, dose_tab$input_type[j], if (nzchar(route[j])) paste0("  route: ", route[j]) else ""))
    if (length(dose_cols)) cat("     column", dose_cols[k], "\n")
    dp <- ask_name(sprintf("  RsNLME dose-point name for CMT %s%s", k, if (length(dose_cols)) sprintf(" (%s)", dose_cols[k]) else if (nzchar(route[j])) sprintf(" (%s)", route[j]) else ""), name_dp(j, k), taken)
    taken <- c(taken, dp)
    i <- is_dose & cmt == k
    r <- rate_v[i]
    inf <- "none"
    if (any(r > 0, na.rm = TRUE)) {
      ch <- ask_choice(sprintf("  Doses into CMT %s have RATE > 0 (infusion). Provide in RsNLME as:", k),
                       c("Duration column (recommended)", "Rate column"), 1)
      inf <- c("duration", "rate")[ch]
    } else if (any(r == -2, na.rm = TRUE)) {
      cat("  RATE = -2: duration is estimated in the model (NONMEM D", k,
          "). No data column is needed;\n  it will be coded as a modelled duration on dose point ",
          dp, " in step 3 (mdl -> mmdl).\n", sep = "")
      inf <- "modelled_duration"
    } else if (any(r == -1, na.rm = TRUE)) {
      cat("  RATE = -1: rate is estimated in the model (NONMEM R", k, ").\n", sep = "")
      inf <- "modelled_rate"
    }
    dosing[[j]] <- list(CMT = k, dosepoint = dp, infusion = inf, route = route[j], meaning = meaning[j],
                        rate_col = if (inf == "rate") paste0(dp, "_Rate") else "",
                        dur_col  = if (inf == "duration") paste0(dp, "_Duration") else "")  # names match the .mmdl generator defaults
    taken <- c(taken, dosing[[j]]$rate_col, dosing[[j]]$dur_col)
  }

  ## ---------------------------------------------------------------------
  ## Q4 - RESPONSES
  ## ---------------------------------------------------------------------
  section("Q4 - RESPONSES / OBSERVATIONS (EVID = 0)")
  is_obs <- evid == 0
  other_evid <- setdiff(unique(evid), c(0, 1, 4))
  if (length(other_evid))
    cat("  Note: records with EVID =", paste(other_evid, collapse = ", "),
        "are present (other events); they are handled at the end.\n")

  resp_key <- "CMT"
  if (nzchar(col$DVID)) {
    dvid <- nm[[col$DVID]]
    cat("  Observation records by CMT and ", col$DVID, ":\n", sep = "")
    print(table(CMT = cmt[is_obs], DVID = dvid[is_obs]))
    tt <- table(cmt[is_obs], dvid[is_obs])
    one_to_one <- all(rowSums(tt > 0) == 1) && all(colSums(tt > 0) == 1)
    if (!one_to_one) {
      ch <- ask_choice("  CMT and DVID are not one-to-one. Which column identifies the response?",
                       c(paste("CMT  (", col$CMT, ")"), paste("DVID (", col$DVID, ")")), 2)
      if (ch == 2) resp_key <- "DVID"
    }
  }
  key_v <- if (resp_key == "CMT") cmt else nm[[col$DVID]]
  key_nm <- if (resp_key == "CMT") col$CMT else col$DVID
  resp_ids <- sort(unique(key_v[is_obs]))

  mdv <- as.numeric(nm[[col$MDV]])
  resp_tab <- do.call(rbind, lapply(resp_ids, function(k) {
    i <- is_obs & key_v == k
    data.frame(key = k, n_records = sum(i), n_MDV0 = sum(mdv[i] == 0, na.rm = TRUE),
               n_MDV1 = sum(mdv[i] == 1, na.rm = TRUE),
               n_subjects = length(unique(nm[[col$ID]][i])),
               DV_min = suppressWarnings(min(nm[[col$DV]][i & mdv == 0], na.rm = TRUE)),
               DV_max = suppressWarnings(max(nm[[col$DV]][i & mdv == 0], na.rm = TRUE)))
  }))
  names(resp_tab)[1] <- key_nm
  print(resp_tab, row.names = FALSE)

  # what each observed CMT / DVID is, when the define file says it
  obs_codes <- .nm_define_codes(.nm_define_get(def, key_nm), "obs")
  responses <- list()
  for (j in seq_along(resp_ids)) {
    k <- resp_ids[j]
    mean_k <- unname(obs_codes[as.character(k)]); if (is.na(mean_k)) mean_k <- if (length(resp_ids) == 1) .nm_define_get(def, col$DV) else ""
    if (nzchar(mean_k)) cat(sprintf("\n  %s = %s: %s\n", key_nm, k, mean_k))
    # neutral suggestion tied to the NONMEM CMT/DVID value (e.g. Obs2, Obs4)
    # one response only: CObs, the name every PK model of the library observes (no renaming later)
    def_nm <- if (length(resp_ids) == 1) "CObs" else paste0("Obs", gsub("[^A-Za-z0-9_]", "_", as.character(k)))
    if (toupper(def_nm) %in% toupper(taken)) def_nm <- paste0(def_nm, "_", j)
    nmj <- ask_name(sprintf("  RsNLME response name for %s = %s (e.g. PARENT, MET, EFFECT)", key_nm, k),
                    def_nm, taken)
    taken <- c(taken, nmj)
    responses[[j]] <- list(key = key_nm, value = k, name = nmj, meaning = mean_k)
  }

  ## ---------------------------------------------------------------------
  ## Q5 - observation-record rules
  ## ---------------------------------------------------------------------
  section("Q5 - OBSERVATION RULES")
  first_dose <- tapply(nm[[col$TIME]][is_dose], nm[[col$ID]][is_dose], min)
  fd <- first_dose[as.character(nm[[col$ID]])]
  # negative times (pre-dose samples, e.g. TAFD = -0.5): the NLME engine starts its clock at the first record, so every time
  # of the subject is shifted by the same amount (TAFD -1 -> 0, the dose at 0 -> 1); the fit is not changed (only time
  # differences count). Pre-dose observations are rarely wanted in the fit: counted with TIME = 0 in the rule below.
  n_neg <- sum(is.finite(nm[[col$TIME]]) & nm[[col$TIME]] < 0)
  if (n_neg) note(sprintf("NOTE: %d record(s) with a negative %s (before the first dose). The NLME engine starts its clock at the first record (all times shifted by the same amount; the fit is not changed). The rule below counts them with TIME = 0 (pre-dose).",
                          n_neg, col$TIME))
  pre_t0  <- is_obs & nm[[col$TIME]] <= 0 & mdv == 0
  pre_dose <- is_obs & !is.na(fd) & nm[[col$TIME]] <= fd & mdv == 0
  cat(sprintf("  Observations with MDV = 0 at TIME <= 0               : %d\n", sum(pre_t0)))
  cat(sprintf("  Observations with MDV = 0 at/before the first dose   : %d\n", sum(pre_dose)))
  rule <- ask_choice("  Set MDV = 1 (exclude from fit) for:",
                     c("observations at TIME = 0 or negative (before the first dose)",
                       "observations at or before each subject's first dose",
                       "nothing - keep MDV as in NONMEM"), 1)
  mdv_new <- mdv
  if (rule == 1) mdv_new[pre_t0] <- 1
  if (rule == 2) mdv_new[pre_dose] <- 1
  note(sprintf("MDV rule '%s': %d observation(s) changed from MDV 0 to 1.",
               c("TIME <= 0", "at/before first dose", "none")[rule], sum(mdv_new != mdv, na.rm = TRUE)))

  drop_mdv1 <- ask_yn("  Remove observation records with MDV = 1 from the dataset (instead of keeping them flagged)?", "n")

  ## ---------------------------------------------------------------------
  ## build RsNLME dataset
  ## ---------------------------------------------------------------------
  section("BUILDING RsNLME DATASET")
  n <- nrow(nm)
  # the time column keeps the name of the NONMEM column chosen (TAFD stays TAFD): a TIME column of the NONMEM
  # dataset is then carried unchanged as TIME (covariate, plots ...), no two columns that both look like the time
  tname <- col$TIME
  out <- data.frame(ID = nm[[col$ID]], TIME = nm[[col$TIME]],
                    RECORD_TYPE = NA_character_, stringsAsFactors = FALSE)
  names(out)[2] <- tname
  if (tname != "TIME") note(sprintf("Time column: %s (its own name kept in the RsNLME dataset; the NONMEM TIME column, if any, is kept as TIME).", tname))

  for (d in dosing) {
    i <- is_dose & cmt == d$CMT
    out[[d$dosepoint]] <- ifelse(i, nm[[col$AMT]], NA_real_)
    out$RECORD_TYPE[i] <- paste0(d$dosepoint, "_DOSE")
    if (d$infusion == "rate") {
      out[[d$rate_col]] <- ifelse(i, rate_v, NA_real_)
    }
    if (d$infusion == "duration") {
      dd <- ifelse(!is.na(dur_v) & dur_v > 0, dur_v, nm[[col$AMT]] / rate_v)
      if (nzchar(col$DUR)) {
        chk <- i & !is.na(dur_v) & dur_v > 0 & !is.na(rate_v) & rate_v > 0
        if (any(chk)) {
          dev <- abs(dur_v[chk] - nm[[col$AMT]][chk] / rate_v[chk])
          if (any(dev > 1e-3))
            note(sprintf("WARNING %s: %d infusion(s) where %s differs from AMT/RATE (max diff %.3g). %s used.",
                         d$dosepoint, sum(dev > 1e-3), col$DUR, max(dev), col$DUR))
        }
      }
      out[[d$dur_col]] <- ifelse(i, dd, NA_real_)
    }
  }
  for (r in responses) {
    i <- is_obs & key_v == r$value
    out[[r$name]] <- ifelse(i, nm[[col$DV]], NA_real_)
    out$RECORD_TYPE[i] <- r$name
  }
  out$MDV <- mdv_new
  out$RECORD_TYPE[is.na(out$RECORD_TYPE)] <- paste0("EVID_", evid[is.na(out$RECORD_TYPE)])

  # every NONMEM column except the ID and the time (always in the dataset): the user picks the ones to keep (all by default).
  # Kept: AMT, DV, EVID, CMT, RATE, MDV as <name>_NM (the dataset has its own dose / response / MDV columns); the others
  # under their own name (covariates, flags, the NONMEM TIME when TAFD is the time ...).
  used <- unique(c(col$ID, col$TIME, col$MDV, dose_cols))      # (separate dose columns became the dose points)
  extra <- setdiff(nms, c(col$ID, col$TIME, dose_cols))
  keep_mdv_nm <- TRUE
  if (length(extra)) {
    section("Q5b - NONMEM COLUMNS TO KEEP")
    cat("  Every column of the NONMEM dataset (the ID column ", col$ID, " and the time column ", col$TIME, " are always kept):\n   ",
        paste(extra, collapse = ", "), "\n", sep = "")
    nm_like <- intersect(extra, unlist(col[c("AMT", "DV", "EVID", "CMT", "RATE", "MDV")]))
    if (length(nm_like)) cat("  Kept as <name>_NM (the RsNLME dataset has its own dose, response and MDV columns): ",
                              paste(nm_like, collapse = ", "), "\n", sep = "")
    if (col$TIME != "TIME" && "TIME" %in% extra)
      cat("  (TIME is not the time of the model - ", col$TIME, " is - but it can be kept, e.g. as the nominal time or a covariate.)\n", sep = "")
    cat("  Keep EVID if some records are resets / other events (EVID 2, 3, 4); keep ADDL / II / SS (repeated doses) and BLQ if present.\n")
    repeat {
      .ans_env$qtype <- "multi"; .ans_env$choices <- extra
      .ans_env$ctitle <- "NONMEM columns: tick the ones to keep in the RsNLME dataset (ID and time are always kept)"
      a <- ask("  Columns to keep (comma-separated, 'all' or 'none')", paste(extra, collapse = ","))
      a <- trimws(a)
      keep_x <- if (tolower(a) == "all") extra else if (tolower(a) == "none") character(0) else {
        w <- trimws(strsplit(a, "[,; ]+")[[1]]); w <- w[nzchar(w)]
        bad <- w[!toupper(w) %in% toupper(extra)]
        if (length(bad)) { cat("  Not in the list:", paste(bad, collapse = ", "), "\n"); next }
        extra[toupper(extra) %in% toupper(w)] }
      break
    }
    dropped <- setdiff(extra, keep_x)
    if (length(dropped)) note(sprintf("NONMEM columns not kept (your choice): %s.", paste(dropped, collapse = ", ")))
    if (length(keep_x)) note(sprintf("NONMEM columns kept: %s.", paste(keep_x, collapse = ", ")))
    if (nzchar(col$EVID) && col$EVID %in% dropped && any(!(evid %in% c(0, 1))))
      note(sprintf("WARNING: %s not kept but some records have EVID 2, 3 or 4: step 3 cannot map resets / other events.", col$EVID))
    keep_mdv_nm <- !(nzchar(col$MDV) && col$MDV %in% dropped)
    used <- c(used, dropped)
  }
  for (v in setdiff(nms, used)) {
    nv <- if (v %in% c(col$AMT, col$DV, col$EVID, col$CMT, col$RATE)) paste0(v, "_NM") else v
    if (nv %in% names(out)) nv <- paste0(v, "_NM")
    out[[nv]] <- nm[[v]]
  }
  if (keep_mdv_nm) out$MDV_NM <- mdv
  out$ORIG_ROW <- orig_row

  keep <- rep(TRUE, n)
  if (length(other_evid)) {
    i_other <- !(evid %in% c(0, 1, 4))
    cat(sprintf("  %d record(s) with EVID = %s.\n", sum(i_other), paste(other_evid, collapse = ", ")))
    if (ask_yn("  Remove these other-event records (EVID 2/3)?", "y")) {
      keep <- keep & !i_other
      note(sprintf("Removed %d other-event records (EVID %s).", sum(i_other), paste(other_evid, collapse = ",")))
    } else note("Other-event records kept; EVID_NM retained for the reset/other-event mapping in step 3 (mdl -> mmdl).")
  }
  if (drop_mdv1) {
    i_drop <- is_obs & mdv_new == 1
    keep <- keep & !i_drop
    note(sprintf("Removed %d observation records with MDV = 1.", sum(i_drop)))
  }
  out <- out[keep, , drop = FALSE]

  # sort: ID, TIME, doses before observations at the same time, original order
  ord <- order(out$ID, out[[tname]], !grepl("_DOSE$", out$RECORD_TYPE), out$ORIG_ROW)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL

  ## ---------------------------------------------------------------------
  ## QC
  ## ---------------------------------------------------------------------
  section("QC CHECKS")
  ok <- TRUE
  chk <- function(label, a, b) {
    pass <- isTRUE(all.equal(a, b))
    ok <<- ok && pass
    note(sprintf("[%s] %-48s NONMEM = %-10s RsNLME = %s",
                 if (pass) "PASS" else "FAIL", label, format(a), format(b)))
  }
  chk("Number of subjects", length(unique(nm[[col$ID]])), length(unique(out$ID)))
  for (d in dosing) {
    i <- is_dose & cmt == d$CMT
    chk(sprintf("Dose records CMT %s -> %s", d$CMT, d$dosepoint), sum(i), sum(!is.na(out[[d$dosepoint]])))
    chk(sprintf("Total amount CMT %s -> %s", d$CMT, d$dosepoint),
        sum(nm[[col$AMT]][i], na.rm = TRUE), sum(out[[d$dosepoint]], na.rm = TRUE))
  }
  for (r in responses) {
    i <- is_obs & key_v == r$value & keep
    chk(sprintf("Obs records %s %s -> %s", r$key, r$value, r$name), sum(i), sum(out$RECORD_TYPE == r$name))
    chk(sprintf("Obs used in fit (MDV=0) -> %s", r$name), sum(i & mdv_new == 0),
        sum(out$RECORD_TYPE == r$name & out$MDV == 0))
  }
  if (any(duplicated(out[grepl("_DOSE$", out$RECORD_TYPE), c("ID", tname, "RECORD_TYPE")])))
    note(sprintf("WARNING: duplicated dose records (same ID, %s, dose point).", tname))
  if (any(is.na(out[[tname]]))) note(sprintf("WARNING: missing %s values.", tname))
  cat("\n  Overall QC:", if (ok) "ALL CHECKS PASSED" else "SOME CHECKS FAILED - review above", "\n")

  dsc <- function(k) .nm_define_get(def, k); un <- function(k) .nm_define_get(def, k, "units")
  # units written per code ("2 = mg/L; 3 = events"): a code that is not in the list has no unit
  by_code <- function(v, k, all) if (!length(v)) all else { u <- v[as.character(k)]; if (is.na(u)) "" else unname(u) }
  dv_units <- .nm_define_codes(un(col$DV)); amt_unit <- function(d) if (length(dose_cols)) un(dose_cols[d$CMT]) else { by_code(.nm_define_codes(un(col$AMT)), d$CMT, un(col$AMT)) }
  obs_unit <- function(r) by_code(dv_units, r$value, un(col$DV))
  cat("\n  Preview:\n")
  show <- unique(c("ID", tname, "RECORD_TYPE", sapply(dosing, `[[`, "dosepoint"),
                   unlist(lapply(dosing, function(d) c(d$rate_col, d$dur_col))),
                   sapply(responses, `[[`, "name"), "MDV"))
  show <- show[nzchar(show)]
  pv <- head(out[, show], 12); hu <- stats::setNames(rep("", length(show)), show); hu[tname] <- un(col$TIME)      # units in the headers, as in Phoenix
  for (d in dosing) hu[d$dosepoint] <- amt_unit(d); for (r in responses) hu[r$name] <- obs_unit(r)
  names(pv) <- with_units(show, hu[show]); print(pv, row.names = FALSE)

  ## ---------------------------------------------------------------------
  ## Q6 - output
  ## ---------------------------------------------------------------------
  section("Q6 - SAVE RsNLME DATASET")
  def_out <- file.path(dirname(in_file), "rsnlme_dataset.csv")
  # started from the app: the current project folder (step 3 then proposes this dataset by itself)
  ph <- tryCatch(.nm_project_home(), error = function(e) "")
  if (nzchar(ph)) def_out <- file.path(ph, "data_rsnlme.csv")
  out_file <- ""
  via_dialog <- FALSE
  if (interactive() && length(.ans_env$queue) == 0) {
    cat("  Opening the 'Save as' window - proposed location:\n  ", def_out,
        "\n  (choose any folder / file name you want)\n", sep = "")
    flush.console()
    if (requireNamespace("rstudioapi", quietly = TRUE) &&
        isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
      f <- tryCatch(rstudioapi::selectFile(caption = "Save the RsNLME dataset as",
                                           label = "Save", path = def_out,
                                           filter = "CSV files (*.csv)", existing = FALSE),
                    error = function(e) NULL)
      try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
      if (!is.null(f) && nzchar(f)) { out_file <- f; via_dialog <- TRUE }
    } else if (.Platform$OS.type == "windows") {
      d <- tryCatch(utils::choose.dir(default = dirname(def_out),
                                      caption = "Select the folder for the RsNLME dataset"),
                    error = function(e) NA)
      if (!is.na(d)) out_file <- file.path(d, basename(def_out))
    }
    if (nzchar(out_file)) {
      cat("  Saving to:", out_file, "\n")
      .ans_env$log <- c(.ans_env$log, out_file)
    } else cat("  No location chosen in the window.\n")
  }
  if (!nzchar(out_file)) {
    .ans_env$qtype <- "savefile"        # in the app: the path proposed + a Browse button for the folder
    out_file <- ask("Full path of the output RsNLME dataset (.csv)", def_out)
  }
  out_file <- gsub("\\\\", "/", gsub("^\"|\"$", "", out_file))
  if (!grepl("\\.csv$", out_file, ignore.case = TRUE)) out_file <- paste0(out_file, ".csv")
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(out_file) && !via_dialog &&
      !ask_yn(sprintf("  '%s' exists. Overwrite?", basename(out_file)), "y"))
    stop("Stopped: output file not overwritten.")

  write.csv(out, out_file, row.names = FALSE, na = "")
  base <- sub("\\.csv$", "", out_file, ignore.case = TRUE)

  # the define file of the RsNLME dataset (every column: name, description, units). Units or descriptions that you wrote in an
  # earlier version of it are kept where this run has none - only when it was made from the SAME NONMEM dataset.
  oneline <- function(...) gsub("[[:space:]]+", " ", trimws(paste0(...)))
  per <- function(a, b) if (nzchar(a) && nzchar(b)) paste0(a, "/", b) else ""
  D <- list(); add <- function(k, d, u = "") D[[length(D) + 1L]] <<- data.frame(name = k, description = d, units = u, stringsAsFactors = FALSE)
  add("ID", if (nzchar(dsc(col$ID))) dsc(col$ID) else "Subject identifier"); add(tname, if (nzchar(dsc(col$TIME))) dsc(col$TIME) else "Time of the record", un(col$TIME))
  add("RECORD_TYPE", "Kind of record: <dose point>_DOSE for a dose, or the name of the response")
  for (d in dosing) { src <- if (length(dose_cols)) paste("column", dose_cols[d$CMT]) else paste("CMT", d$CMT)
    add(d$dosepoint, oneline("Dose amount", if (nzchar(d$route)) paste0(", route: ", .NM_ROUTES[[d$route]]), " (NONMEM ", src, ").", if (nzchar(d$meaning) && !identical(d$meaning, dose_cols[d$CMT])) paste0(" ", d$meaning)), amt_unit(d))
    if (nzchar(d$rate_col)) add(d$rate_col, paste("Infusion rate of", d$dosepoint), per(amt_unit(d), un(col$TIME)))
    if (nzchar(d$dur_col)) add(d$dur_col, paste("Infusion duration of", d$dosepoint), un(col$TIME)) }
  for (r in responses) add(r$name, oneline(if (nzchar(r$meaning)) r$meaning else "Observed response", " (NONMEM ", r$key, " = ", r$value, ")"), obs_unit(r))
  add("MDV", "1 = not used in the fit, 0 = used")
  for (v in setdiff(names(out), vapply(D, function(z) z$name, ""))) { o <- if (v %in% nms) v else sub("_NM$", "", v)
    add(v, if (v == "ORIG_ROW") "Row number in the NONMEM dataset" else if (v == "MDV_NM") "MDV of the NONMEM dataset, before the rule of step 2" else
             if (o != v) oneline("NONMEM column ", o, if (nzchar(dsc(o))) paste0(": ", dsc(o))) else dsc(v), un(o)) }
  D <- do.call(rbind, D); D <- D[match(names(out), D$name), , drop = FALSE]; own <- paste0(base, "_define.csv")
  mf0 <- paste0(base, "_mapping.rds"); src0 <- if (file.exists(mf0)) tryCatch(readRDS(mf0)$input_file, error = function(e) NULL)
  same_src <- length(src0) == 1L && identical(tolower(normalizePath(src0, winslash = "/", mustWork = FALSE)), tolower(normalizePath(in_file, winslash = "/", mustWork = FALSE)))
  old <- if (same_src && file.exists(own)) tryCatch(.nm_define_read(own), error = function(e) NULL)
  if (!is.null(old)) for (w in c("description", "units")) { i <- match(D$name, old$name); k <- !nzchar(D[[w]]) & !is.na(i); D[[w]][k] <- old[[w]][i[k]] }
  .nm_define_write(D, own); def_path <- normalizePath(own, winslash = "/"); snapshot(2, "RsNLME dataset", out_file)
  # units: dose against concentration (the first response, and any other one described as a concentration). A warning only
  # when they do not match; nothing is changed
  cc <- vapply(seq_along(responses), function(i) i == 1L || grepl("concentration", responses[[i]]$meaning, ignore.case = TRUE), logical(1))
  warn <- .nm_unit_warn(vapply(dosing, amt_unit, ""), vapply(responses[cc], obs_unit, ""))
  for (t in warn) note("WARNING - the units do not match: ", t)

  mapping <- list(
    define       = D,
    created      = format(Sys.time()),
    R_version    = R.version.string,
    input_file   = normalizePath(in_file, winslash = "/"),
    output_file  = normalizePath(out_file, winslash = "/"),
    start_type   = "nonmem",
    nonmem_cols  = col,
    dosing       = dosing,
    responses    = responses,
    mdv_rule     = c("TIME = 0", "at/before first dose", "none")[rule],
    drop_mdv1    = drop_mdv1,
    id_col = "ID", time_col = tname, mdv_col = "MDV",
    answers      = as.list(.ans_env$log)
  )
  save_map <- function() { mapping$answers <<- as.list(.ans_env$log); saveRDS(mapping, paste0(base, "_mapping.rds")) }
  save_map()

  log_lines <- c(
    "STEP 2 - NONMEM -> RsNLME DATASET QC LOG",
    paste("Created     :", mapping$created),
    paste("R           :", mapping$R_version),
    paste("Input       :", mapping$input_file),
    paste("Output      :", mapping$output_file),
    sprintf("Records     : NONMEM %d -> RsNLME %d", n_file, nrow(out)),
    paste("Define file :", if (is.null(def)) "none given" else .nm_define_file(in_file), "-> written:", basename(own)), "",
    "DOSE POINTS:",
    sapply(dosing, function(d) sprintf("  CMT %s -> %s  (input: %s%s)", d$CMT, d$dosepoint, d$infusion,
                                       if (nzchar(d$dur_col)) paste0(", column ", d$dur_col)
                                       else if (nzchar(d$rate_col)) paste0(", column ", d$rate_col) else "")),
    "", "RESPONSES:",
    sapply(responses, function(r) sprintf("  %s %s -> %s", r$key, r$value, r$name)),
    "", "NOTES / QC:", paste0("  ", qc), "",
    paste("Overall QC  :", if (ok) "ALL CHECKS PASSED" else "SOME CHECKS FAILED"),
    "", "Answers (replay with nm_to_rsnlme(answers = readRDS('<..>_mapping.rds')$answers)):",
    paste0("  ", seq_along(.ans_env$log), ": ", .ans_env$log))
  writeLines(log_lines, paste0(base, "_QC_log.txt"))

  cat("\n  Written:\n   ", out_file, "\n   ", paste0(base, "_mapping.rds"),
      "  (column mapping, for reference)\n   ", own, "  (define file: name, description, units of every column)\n   ", paste0(base, "_QC_log.txt"), "\n", sep = "")
  offer_data_tools(out_file, warn); save_map()
  cat("\n  STEP 2 complete. Next: STEP 3 - step3_make_mmdl_from_mdl.R (.mdl + this dataset -> .mmdl).\n")
  invisible(list(data = out, mapping = mapping))
}

## run interactively (Source, or select all + Run).
## KEEP THIS AS THE LAST LINES OF THE FILE: with "select all + Run" any code
## after it would be read as answers to the questions.
if (interactive() && !isTRUE(getOption("nm2rsnlme.no_autorun"))) {
  rsnlme_step2 <- nm_to_rsnlme()
}
#<<< QC whole file
