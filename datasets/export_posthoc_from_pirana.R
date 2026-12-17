###############################################################################
#  EXPORT POST HOC ESTIMATES FROM ANY RsNLME / NLME RUN
#
#  Works for runs made from Pirana (.mmdl), from R (Certara.RsNLME fitmodel)
#  or directly with the NLME engine: every NLME run folder contains a
#  posthoc.csv, but tools such as Pirana leave it in a hidden run folder
#  (e.g. nlme_fitmodel_003). This script finds it and exports it.
#
#  How to run:
#    Open this file in RStudio and click "Source" (Ctrl+Shift+S).
#    A folder browser opens: select the folder where the model was run
#    (the model folder or the run folder itself). Sub-folders are searched.
#    If several runs are found they are listed (newest = default).
#
#  It writes, in the selected folder (visible in Pirana's "Files" tab):
#    <model>_posthoc.csv       full post hoc table (one row per record)
#    <model>_posthoc_byID.csv  one row per subject: ID + every column that is
#                              constant within subject (individual parameters
#                              and covariates) -> ready to merge, e.g. for a
#                              sequential parent -> metabolite model
#
#  Then (optional, asked at the end) it MERGES the individual parameters into
#  a dataset (by default the dataset the run used, read from the .mmdl):
#    <dataset>_with_posthoc.csv  original dataset + one column per selected
#                                individual parameter (same value on every
#                                row of a subject) -> input for the next model
#                                (e.g. metabolite model with fcovariate(V) ...)
#
#  Scripted use:
#    export_posthoc(folder = "C:/.../model_folder", choice = 1,
#                   merge = TRUE, dataset = NULL, params = NULL, out_file = NULL)
#  Base R only (rstudioapi used for the browsers if available).
###############################################################################

export_posthoc <- function(folder = NULL, choice = NULL, out_name = NULL,
                           merge = NULL, dataset = NULL, params = NULL, out_file = NULL) {

  cat("\nEXPORT POST HOC ESTIMATES FROM AN RsNLME / NLME RUN\n")
  cat(strrep("=", 75), "\n", sep = "")

  ask <- function(question, default) {
    if (!interactive()) { cat(question, " [", default, "]: (default used)\n", sep = ""); return(default) }
    x <- trimws(readline(sprintf("%s [%s]: ", question, default)))
    if (nzchar(x)) x else default
  }

  ## 1. select the folder -----------------------------------------------------
  if (is.null(folder) || !nzchar(folder)) {
    cat("  Opening the folder browser - select the folder where the model was run ...\n")
    flush.console()
    folder <- ""
    if (requireNamespace("rstudioapi", quietly = TRUE) &&
        isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
      f <- tryCatch(rstudioapi::selectDirectory(caption = "Select the folder where the model was run",
                                                path = getwd()),
                    error = function(e) NULL)
      try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
      if (!is.null(f)) folder <- f
    } else if (.Platform$OS.type == "windows") {
      f <- tryCatch(utils::choose.dir(default = getwd(),
                                      caption = "Select the folder where the model was run"),
                    error = function(e) NA)
      if (!is.na(f)) folder <- f
    }
    if (!nzchar(folder)) folder <- ask("  Folder (full path)", getwd())
  }
  folder <- sub("/+$", "", gsub("\\\\", "/", gsub("^\"|\"$", "", folder)))
  if (!dir.exists(folder)) stop("Folder not found: ", folder, call. = FALSE)
  cat("  Folder :", folder, "\n")

  ## 2. find every post hoc table (folder + 2 levels of sub-folders) ----------
  ph_files <- list.files(folder, pattern = "^posthoc\\.csv$", recursive = TRUE,
                         full.names = TRUE, ignore.case = TRUE)
  depth <- lengths(regmatches(sub(folder, "", ph_files, fixed = TRUE),
                              gregexpr("/", sub(folder, "", ph_files, fixed = TRUE))))
  ph_files <- ph_files[depth <= 3]

  if (!length(ph_files)) {
    # Nothing here: the model was probably RUN from another folder (e.g. Pirana
    # pointed to a copy). Look for runs of the same model name nearby.
    models <- sub("\\.(mmdl|mdl)$", "", list.files(folder, pattern = "\\.(mmdl|mdl)$",
                                                     ignore.case = TRUE), ignore.case = TRUE)
    cat("  No run (posthoc.csv) in this folder.\n")
    if (length(models)) {
      root <- dirname(dirname(folder))                     # search 2 levels up
      cat("  Searching for runs of model(s)", paste(models, collapse = ", "),
          "under:\n  ", root, "\n")
      near <- list.files(root, pattern = "^posthoc\\.csv$", recursive = TRUE,
                         full.names = TRUE, ignore.case = TRUE)
      near <- near[vapply(dirname(near), function(d) {
        any(file.exists(file.path(d, paste0(models, ".mmdl"))) |
            file.exists(file.path(d, paste0(models, ".mdl"))))
      }, logical(1))]
      if (length(near)) {
        cat("  Found", length(near), "run(s) of this model in another folder",
            "(probably the folder Pirana used).\n")
        ph_files <- near
        folder <- dirname(dirname(near[which.max(file.info(near)$mtime)]))  # write next to that model
      }
    }
    if (!length(ph_files))
      stop("No posthoc.csv found.\n",
           "Select the folder where the model was RUN (check Pirana's 'Folder:' box),\n",
           "after the run has finished.", call. = FALSE)
    cat("  Output will be written in:", folder, "\n")
  }

  model_of <- function(run_dir) {
    m <- list.files(run_dir, pattern = "\\.(mmdl|mdl)$", ignore.case = TRUE)
    m <- m[!grepl("^test\\.mdl$", m, ignore.case = TRUE)]     # engine's internal copy
    if (length(m)) sub("\\.(mmdl|mdl)$", "", m[1], ignore.case = TRUE) else basename(run_dir)
  }
  runs <- data.frame(file = ph_files, run = dirname(ph_files),
                     time = file.info(ph_files)$mtime, stringsAsFactors = FALSE)
  runs$model <- vapply(runs$run, model_of, character(1))
  runs <- runs[order(runs$time, decreasing = TRUE), ]
  rownames(runs) <- NULL

  if (nrow(runs) > 1) {
    cat("\n  Runs with a post hoc table (newest first):\n")
    for (i in seq_len(nrow(runs)))
      cat(sprintf("   %d) %-35s %-25s %s\n", i, runs$model[i],
                  sub(paste0(folder, "/?"), "", runs$run[i]), format(runs$time[i], "%Y-%m-%d %H:%M")))
    if (is.null(choice)) choice <- ask("  Which run? (number)", "1")
  } else choice <- 1
  k <- suppressWarnings(as.integer(choice))
  if (is.na(k) || k < 1 || k > nrow(runs)) stop("Invalid choice.", call. = FALSE)
  sel <- runs[k, ]
  cat(sprintf("\n  Using  : %s  (%s, %s)\n", sel$model, sel$run, format(sel$time, "%Y-%m-%d %H:%M")))

  ## 3. read and write --------------------------------------------------------
  ph <- read.csv(sel$file, stringsAsFactors = FALSE, check.names = FALSE)
  id_col <- names(ph)[toupper(names(ph)) == "ID"][1]
  if (is.na(id_col)) stop("posthoc.csv has no ID column.", call. = FALSE)

  if (is.null(out_name)) out_name <- sel$model
  out_full <- file.path(folder, paste0(out_name, "_posthoc.csv"))
  write.csv(ph, out_full, row.names = FALSE)

  # one row per subject: ID + columns constant within every subject
  drop <- c("Scenario", "TableSource", "time", "TIME")
  cand <- setdiff(names(ph), c(id_col, drop))
  const <- vapply(cand, function(v) {
    all(tapply(ph[[v]], ph[[id_col]], function(x) length(unique(x)) <= 1))
  }, logical(1))
  by_id <- ph[!duplicated(ph[[id_col]]), c(id_col, cand[const]), drop = FALSE]
  rownames(by_id) <- NULL
  out_id <- file.path(folder, paste0(out_name, "_posthoc_byID.csv"))
  write.csv(by_id, out_id, row.names = FALSE)

  cat("\n  Written (refresh Pirana's Files tab):\n")
  cat(sprintf("   %s\n     %d rows (one per record)\n", out_full, nrow(ph)))
  cat(sprintf("   %s\n     %d subjects, columns: %s\n", out_id, nrow(by_id),
              paste(names(by_id), collapse = ", ")))
  if (any(!const))
    cat("  Time-varying columns kept only in the full file:",
        paste(cand[!const], collapse = ", "), "\n")

  ## 4. optional: merge the individual parameters into a dataset --------------
  cat("\n", strrep("=", 75), "\n  MERGE POST HOC INTO A DATASET (input for the next model)\n",
      strrep("=", 75), "\n", sep = "")
  if (is.null(merge)) {
    a <- tolower(ask("  Merge the individual parameters into a dataset? (y/n)", "y"))
    merge <- a %in% c("y", "yes")
  }
  merged <- NULL
  if (isTRUE(merge)) {
    # default dataset = the one the run used (##DATA line of the .mmdl)
    def_ds <- ""
    mm <- list.files(sel$run, pattern = "\\.mmdl$", full.names = TRUE, ignore.case = TRUE)
    if (!length(mm)) mm <- list.files(folder, pattern = "\\.mmdl$", full.names = TRUE, ignore.case = TRUE)
    if (length(mm)) {
      dl <- grep("^##DATA", readLines(mm[1], warn = FALSE), value = TRUE)
      if (length(dl)) {
        f <- trimws(sub("^##DATA\\s*", "", dl[1]))
        f <- gsub("^\"|\"$", "", f)
        for (cand_ds in c(f, file.path(folder, f), file.path(dirname(mm[1]), f)))
          if (file.exists(cand_ds)) { def_ds <- normalizePath(cand_ds, winslash = "/"); break }
      }
    }
    if (is.null(dataset)) {
      if (nzchar(def_ds)) cat("  Dataset used by this run:\n   ", def_ds, "\n")
      a <- ask("  Dataset to merge into (Enter = this one, b = browse, or a full path)",
               if (nzchar(def_ds)) def_ds else "b")
      if (tolower(a) == "b") {
        a <- ""
        if (requireNamespace("rstudioapi", quietly = TRUE) &&
            isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
          f <- tryCatch(rstudioapi::selectFile(caption = "Select the dataset to merge the post hoc into",
                                               path = folder, filter = "CSV files (*.csv)",
                                               existing = TRUE), error = function(e) NULL)
          try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
          if (!is.null(f)) a <- f
        } else if (.Platform$OS.type == "windows") {
          f <- tryCatch(utils::choose.files(caption = "Select the dataset", multi = FALSE),
                        error = function(e) character(0))
          if (length(f)) a <- f[1]
        }
      }
      dataset <- a
    }
    dataset <- gsub("\\\\", "/", gsub("^\"|\"$", "", dataset))
    if (!nzchar(dataset) || !file.exists(dataset)) stop("Dataset not found: ", dataset, call. = FALSE)

    ds <- read.csv(dataset, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA", "."))
    ds_id <- names(ds)[toupper(names(ds)) == "ID"][1]
    if (is.na(ds_id)) stop("The dataset has no ID column.", call. = FALSE)

    # default parameters: vary between subjects AND not already in the dataset
    avail <- setdiff(names(by_id), id_col)
    varies <- vapply(avail, function(v) length(unique(by_id[[v]])) > 1, logical(1))
    in_ds  <- toupper(avail) %in% toupper(names(ds))
    def_par <- avail[varies & !in_ds]
    cat("  Per-subject columns in the post hoc table:", paste(avail, collapse = ", "), "\n")
    if (any(in_ds))   cat("   - already in the dataset (not added):", paste(avail[in_ds], collapse = ", "), "\n")
    if (any(!varies & !in_ds))
      cat("   - same value for every subject (not added):", paste(avail[!varies & !in_ds], collapse = ", "), "\n")
    if (is.null(params)) {
      a <- ask("  Parameters to add (Enter = suggested, or names separated by commas)",
               paste(def_par, collapse = ","))
      params <- trimws(strsplit(a, ",")[[1]])
    }
    params <- params[nzchar(params)]
    bad <- params[!params %in% avail]
    if (length(bad)) stop("Not in the post hoc table: ", paste(bad, collapse = ", "), call. = FALSE)
    if (!length(params)) stop("No parameter selected.", call. = FALSE)

    # add columns (same value on every row of a subject); clashing names get _PH
    add <- by_id[, c(id_col, params), drop = FALSE]
    new_names <- ifelse(toupper(params) %in% toupper(names(ds)), paste0(params, "_PH"), params)
    names(add) <- c(".ID_KEY", new_names)
    key <- match(as.character(ds[[ds_id]]), as.character(add$.ID_KEY))
    merged <- ds
    for (j in seq_along(new_names)) merged[[new_names[j]]] <- add[[new_names[j]]][key]

    n_miss <- length(unique(ds[[ds_id]][is.na(key)]))
    n_extra <- length(setdiff(as.character(add$.ID_KEY), as.character(ds[[ds_id]])))
    cat(sprintf("  Subjects in dataset: %d | with post hoc: %d | without post hoc: %d\n",
                length(unique(ds[[ds_id]])), length(unique(ds[[ds_id]][!is.na(key)])), n_miss))
    if (n_miss)  cat("  WARNING: subjects without post hoc get NA in the new columns.\n")
    if (n_extra) cat("  Note:", n_extra, "subject(s) in the post hoc table are not in this dataset.\n")
    chk <- all(vapply(new_names, function(v) {
      all(tapply(merged[[v]], merged[[ds_id]], function(x) length(unique(x)) <= 1))
    }, logical(1)))
    cat("  QC: one value per subject in every new column:", if (chk) "PASS" else "FAIL", "\n")
    cat("  QC: rows unchanged:", nrow(merged) == nrow(ds), sprintf("(%d rows)\n", nrow(merged)))

    # output: Save As window (default next to the dataset)
    def_out <- sub("\\.csv$", "_with_posthoc.csv", dataset, ignore.case = TRUE)
    if (is.null(out_file)) {
      out_file <- ""
      if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
          isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
        cat("  Opening the 'Save as' window - proposed:\n   ", def_out, "\n")
        flush.console()
        f <- tryCatch(rstudioapi::selectFile(caption = "Save the dataset with post hoc as",
                                             label = "Save", path = def_out,
                                             filter = "CSV files (*.csv)", existing = FALSE),
                      error = function(e) NULL)
        try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
        if (!is.null(f) && nzchar(f)) out_file <- f
      }
      if (!nzchar(out_file)) out_file <- ask("  Save merged dataset as", def_out)
    }
    out_file <- gsub("\\\\", "/", gsub("^\"|\"$", "", out_file))
    if (!grepl("\\.csv$", out_file, ignore.case = TRUE)) out_file <- paste0(out_file, ".csv")
    write.csv(merged, out_file, row.names = FALSE, na = "")
    cat("\n  Merged dataset written:\n   ", out_file, "\n")
    cat("   added columns:", paste(new_names, collapse = ", "), "\n")
    cat("  Use it as ##DATA for the next model (e.g. metabolite: fcovariate(V), fcovariate(Cl), ...).\n")
  }

  cat("\n  Done.\n")
  invisible(list(posthoc = ph, by_id = by_id, run_dir = sel$run, merged = merged))
}

## run interactively when sourced
if (interactive() && !isTRUE(getOption("export_posthoc.no_autorun"))) {
  posthoc_export <- export_posthoc()
}
