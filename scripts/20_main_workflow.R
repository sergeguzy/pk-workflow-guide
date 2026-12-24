###############################################################################################
#  QC STEP 20 - The order of the steps
#
#  Does:      Calls the steps above one after the other. Starts nothing by itself here (use
#             RUN_ALL_STEPS.R).
#  Input:     -
#  Output:    -
#  Check:     The order of the steps (functions run_eda and have_mdl_path)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: run_eda, no_mdl_route, .ensure_pkgs, make_mmdl, .make_mmdl_body,
#             have_mdl_path
###############################################################################################

#>>> QC piece S37: lines 8009-8114 of step3_make_mmdl_from_mdl.R

run_eda <- function() {
  hr("EDA - EXPLORATORY DATA ANALYSIS (before building the model)")
  S <- eda_setup()
  # in the app: the whole model can be made in the Model builder (dataset + mapping handed over, guided steps)
  bd <- getOption("pkwf.bridge_dir")
  if (!is.null(bd) && requireNamespace("jsonlite", quietly = TRUE) &&
      ask_yn(paste0("Use the Model builder (graphical interface)? No (default) = EDA first, then the NCA and the models step by step here. ",
                    "Yes = the builder opens with this dataset loaded and mapped, ",
                    "then guides you: structure -> initial estimates (sliders) -> covariates -> fit, GOF, VPC -> covariate search -> final model"), FALSE)) {   # default: EDA first, then the model step by step
    h <- list(path = normalizePath(S$path, winslash = "/"), id = S$id, time = S$time, mdv = S$mdv %||% "",
              doses = as.character(S$dosepoints %||% character(0)), resps = as.character(S$resp_cols %||% character(0)),
              cats = S$cats$name[!S$cats$within], occs = S$cats$name[S$cats$within], conts = as.character(S$conts), base = S$base)
    # NCA right after the dataset, before any model ("Do you want an NCA?"): CL and V (geometric means over all
    # profiles; naive pooled NCA when sampling is sparse) + Ka = 1 -> initial values in the builder
    nca <- tryCatch(run_nca(S, list(), "Both"), error = function(e) { cat("NCA failed:", conditionMessage(e), "\n"); NULL })
    if (!is.null(nca) && length(nca$res)) {
      g <- function(v) { v <- suppressWarnings(as.numeric(v)); v <- v[is.finite(v) & v > 0]; if (length(v)) signif(exp(mean(log(v))), 4) else -1 }
      cv <- t(vapply(names(nca$res), function(r) { N <- nca$res[[r]]; ind <- N$ind; src <- if (isTRUE(N$sparse)) N$pooled else ind
        clc <- if ("CL" %in% names(ind)) "CL" else "CL_F"; vc <- if ("Vz" %in% names(ind)) "Vz" else "Vz_F"
        c(g(src[[clc]]), g(src[[vc]])) }, c(0, 0)))
      # parallel vectors (simple JSON): one entry per response; -1 = not computed
      h$nca_resp <- names(nca$res); h$nca_cl <- unname(cv[, 1]); h$nca_v <- unname(cv[, 2])
      # extravascular: Ka from Tmax and lambda_z. 1-compartment oral: tmax = ln(a/b)/(a - b) with b = lambda_z (slowest rate)
      # -> a = the faster rate (uniroot, per profile, geometric mean). Usual case ka = a, V/F = CL/F / lambda_z;
      # FLIP-FLOP (ka < k, not identifiable without IV data) = the alternative: ka = lambda_z, V/F = CL/F / a
      h$nca_ka <- rep(-1, length(h$nca_resp)); h$nca_ka_ff <- h$nca_ka; h$nca_v_ff <- h$nca_ka
      if (identical(nca$type, "Extravascular")) for (i in seq_along(h$nca_resp)) { N <- nca$res[[h$nca_resp[i]]]; src <- if (isTRUE(N$sparse)) N$pooled else N$ind
        if (!all(c("Tmax", "Lambda_z") %in% names(src))) next
        kk <- nca_ka_tmax(src$Tmax, src$Lambda_z); if (is.null(kk)) next
        ka <- kk[1]; kz <- kk[2]
        if (ka > 0 && kz > 0) { h$nca_ka[i] <- ka; h$nca_ka_ff[i] <- kz; if (h$nca_cl[i] > 0) h$nca_v_ff[i] <- signif(h$nca_cl[i] / ka, 4)
          cat(sprintf("NCA %s: Ka = %s /h from Tmax and lambda_z (absorption faster than elimination). Flip-flop alternative (not identifiable without IV): Ka = %s, V = %s\n",
                      h$nca_resp[i], format(ka), format(kz), format(h$nca_v_ff[i]))) } }
      h$nca_route <- nca$route$label; h$nca_type <- nca$type; h$nca_dir <- normalizePath(file.path(S$out, "NCA"), winslash = "/", mustWork = FALSE)
      for (i in seq_along(h$nca_resp)) cat(sprintf("NCA %s (%s, %s): CL = %s, V = %s -> initial values in the Model builder\n",
                                                   h$nca_resp[i], h$nca_route, h$nca_type, format(h$nca_cl[i]), format(h$nca_v[i])))
    }
    writeLines(jsonlite::toJSON(h, auto_unbox = FALSE), file.path(bd, "builder_handoff.json"))
    hr("MODEL BUILDER")
    cat("The dataset", basename(S$path), "is handed over to the Model builder (tab 4) with its mapping.\n",
        "Follow the guided steps there (Back / Next). Step 3 stops here.\n")
    return(invisible(list(out = S$out, route = "builder")))
  }
  resps <- unique(S$obs$.resp)
  log_txt <- c("EDA (step 3, no .mdl yet)", paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
               paste("Dataset:", S$path), paste("ID / time:", S$id, "/", S$time))
  eda_strata <- list(); yscale <- "Both"
  for (r in resps) {
    hr(sprintf("EDA - response %s%s", r, if (length(resps) > 1) sprintf("  (%d of %d)", match(r, resps), length(resps)) else ""))
    ob <- S$obs[S$obs$.resp == r, , drop = FALSE]
    rdir <- file.path(S$out, r)
    dir.create(rdir, showWarnings = FALSE)
    opts <- c("Descriptive statistics only",
              "Plots only",
              "Both (descriptive statistics, then plots)")
    what <- ask_choice(sprintf("EDA of %s - what do you want?", r), opts, opts[3])
    order_ <- switch(match(what, opts), "stats", "plots", c("stats", "plots"))
    # strata asked ONCE per response; used for the statistics and the plots
    cat("\nStratification of", r, if (length(order_) == 2L) "(used for the statistics AND the plots)" else "", "\n")
    strata <- eda_ask_strata(S$cats, if (length(order_) == 2L) "statistics and plots" else if (order_ == "stats") "descriptive statistics" else "plots")
    eda_strata[[r]] <- strata
    for (w in order_) {
      if (w == "plots") {
        cat("\nPlots of", r, if (length(strata)) paste("- stratified by", paste(strata, collapse = ", ")) else "", "\n")
        yscale <- ask_choice("  Y axis of the plots:", c("Linear", "Log", "Both"), "Both")
        by_id  <- ask_yn(sprintf("  Also individual profiles by %s (one panel per subject)?", S$id), TRUE)
        eda_plots(S, ob, r, rdir, by_id, strata, yscale)
        log_txt <- c(log_txt, sprintf("%s plots: y axis = %s; by ID = %s; strata = %s", r, yscale, by_id, if (length(strata)) paste(strata, collapse = ", ") else "none"))
      } else {
        cat("\nDescriptive statistics of ", r, " (overall", if (length(strata)) paste0(" + by ", paste(strata, collapse = ", ")), ")\n", sep = "")
        eda_descriptive(S, ob, r, rdir, strata)
        log_txt <- c(log_txt, sprintf("%s descriptive statistics: strata = %s", r, if (length(strata)) paste(strata, collapse = ", ") else "none"))
      }
    }
  }
  writeLines(log_txt, file.path(S$out, "eda_log.txt"))
  nca <- run_nca(S, eda_strata, yscale)
  fm <- if (!is.null(nca) && length(nca$res)) run_first_model(S, nca, yscale) else NULL
  if (!is.null(fm$final)) fm$scm <- run_scm(S, fm, yscale)          # covariate analysis (SCM) on the final base model
  if (!is.null(fm$final)) fm$next_resp <- run_next_responses(S, fm, nca, yscale)
  hr("EDA complete")
  cat("EDA results (one folder per response", if (!is.null(nca)) ", NCA in folder NCA", ") in:\n  ", S$out, "\n", sep = "")
  if (!is.null(fm)) cat("Models (.mdl, .mmdl, previews, fits, GOF", if (!is.null(fm$final)) ", VPC, FINAL_MODEL", ") in:\n  ", fm$dir, "\n", sep = "")
  cat("\nAny .mdl can also go through STEP 3 ('Yes, I have a .mdl'), and any fit through STEP 5 (GOF + VPC).\n")
  if (!is.null(fm$final))
    fm_final_box(file.path(fm$dir, "FINAL_MODEL"), fm$final, S,
                 sprintf("%s, %s", fm$ctx$r, fm_lab(fm$final)))
  for (nr in fm$next_resp) if (is.list(nr) && !is.null(nr$box)) do.call(fm_final_box, nr$box)
  if (.Platform$OS.type == "windows" && interactive()) try(shell.exec(if (!is.null(fm)) fm$dir else S$out), silent = TRUE)
  invisible(list(out = S$out, responses = resps, nca = nca, first_model = fm))
}

no_mdl_route <- function() {
  how <- ask_choice(paste0("No model yet. How do you want to build it?\n",
                           "  R      = exploratory data analysis (plots, descriptive statistics) here, then the model\n",
                           "  Pirana = do the EDA and build the model in Pirana (this script stops here)"),
                    c("R", "Pirana"), "R")
  if (how == "Pirana") {
    cat("\nPirana: open the folder of your RsNLME dataset, do the EDA and build the model there.\n",
        "When you have a .mdl: run STEP 3 again (answer Yes) to get the .mmdl, or run it from Pirana.\n",
        "Stopping here.\n", sep = "")
    return(invisible(list(route = "pirana")))
  }
  invisible(c(list(route = "R"), run_eda()))
}
#<<< QC piece S37
#>>> QC piece S39: lines 9437-9730 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# 6. Main
# ----------------------------------------------------------------------------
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

make_mmdl <- function() {
  .ensure_pkgs(c("rstudioapi", "ggplot2", "gridExtra", "tidyvpc", "Certara.RsNLME"))
  .S3$hist <- character(0); .S3$qs <- character(0); .S3$qkey <- NULL
  .S3$dirs <- list(); .S3$nolog <- FALSE; .S3$visible <- FALSE; .S3$t0 <- Sys.time()
  on.exit(.s3_close(), add = TRUE)
  rerun <- getOption("step3.answers")
  if (!is.null(rerun)) {                     # called by a generated step3_rerun_all_answers.R
    options(step3.answers = NULL)
    .S3$hist <- as.character(rerun); .S3$qs <- rep(NA_character_, length(.S3$hist)); .S3$visible <- TRUE
    hr("STEP 3 - RE-RUN with the saved answers (no questions)")
  }
  # saved answers of the last session -> continue where you stopped?
  sv <- if (is.null(rerun)) tryCatch(readRDS(.s3_file()), error = function(e) NULL) else NULL
  if (!is.null(sv) && length(sv$hist)) {
    hr("STEP 3 - answers of your last session found")
    cat(sprintf("Saved %s: %d answers%s.\n", format(sv$time, "%Y-%m-%d %H:%M"), length(sv$hist),
                if (isTRUE(sv$complete)) " (that session went to the end)" else ""))
    cat("  1) Start from scratch   (default)\n",
        "  2) Continue where I stopped - the saved answers are replayed silently and you\n",
        "     get the first question not answered yet", if (isTRUE(sv$complete)) " (= the last question)", "\n", sep = "")
    .S3$cur_key <- paste0("Answers of your last session found (", length(sv$hist), " answers) - what now? || ",
                          "Start from scratch | Continue where I stopped (the saved answers are replayed, you get the first new question)")
    a <- trimws(.read_line_raw("Choice [1]: "))
    if (a == "2") {
      qs <- if (length(sv$qs) == length(sv$hist)) sv$qs else rep(NA_character_, length(sv$hist))
      nk <- if (isTRUE(sv$complete)) length(sv$hist) - 1L else length(sv$hist)
      .S3$hist <- utils::head(sv$hist, nk); .S3$qs <- utils::head(qs, nk)
      .S3$dirs <- if (is.list(sv$dirs)) sv$dirs else list()
      cat("   replaying", length(.S3$hist), "answers ... (finished fits are reused, not re-run)\n")
      .S3$why <- "continuing: here is the first question you did not answer yet"
      nold <- sum(is.na(.S3$qs))
      if (nold) cat("\n   NOTE: ", nold, " of these answers come from an older version of step 3 (their question was not\n",
                    "   stored), so they cannot be checked. If questions changed since then, the replay may answer the\n",
                    "   wrong question. If the result looks wrong: Esc, Source again and choose 1) Start from scratch.\n", sep = "")
    }
  }
  repeat {
    .S3$pos <- 0L
    if (length(.S3$hist) && !isTRUE(.S3$visible)) .s3_mute()   # replay the answers silently
    res <- withCallingHandlers(
      tryCatch(list(ok = TRUE, v = .make_mmdl_body()), s3_back = function(cnd) list(ok = FALSE)),
      warning = function(w) if (isTRUE(.S3$muted)) invokeRestart("muffleWarning"))
    if (isTRUE(res$ok) && isTRUE(.S3$muted)) {          # the whole session was replayed: show how it ended
      left <- length(.S3$hist) - .S3$pos
      .S3$why <- "end of the replayed session"
      .s3_unmute()
      if (left > 0) cat("\n   WARNING: ", left, " saved answer(s) were NOT used - the questions changed since that session.\n",
                        "   Check the result; if in doubt, Source again and choose 1) Start from scratch.\n", sep = "")
    }
    .s3_close()
    if (isTRUE(res$ok)) { .s3_save(complete = TRUE); .s3_write_rerun(); .s3_write_index(); return(invisible(res$v)) }
    .S3$visible <- FALSE                     # after a "b", replays are silent again
    if (!length(.S3$hist)) cat("\n   (this is the first question)\n")
    .s3_cut(max(0L, length(.S3$hist) - 1L))   # drop the last answer -> that question is asked again
    if (!length(.S3$hist)) cat("\n   << back to the previous question >>\n")
  }
}

.make_mmdl_body <- function() {
  hr("STEP 3 - MMDL GENERATOR  -  .mdl + dataset  ->  .mmdl (Pirana / RsNLME metamodel)")

  # --- Q0: is there a model already? ------------------------------------------
  .S3$last_mmdl <- NULL
  if (!ask_yn("Do you already have a model file (.mdl)?", TRUE)) {
    # no .mdl: a NONMEM control stream to translate (model + dataset), else the EDA / Pirana route
    imp <- nm_import_route()
    if (is.null(imp)) res <- no_mdl_route()
    else if (isTRUE(imp$stop)) return(invisible(imp))
    else {
      wf <- c("Full workflow: exploration (EDA, NCA), then THIS model: mapping, initial estimates with sliders, parameter settings, fit, GOF, VPC",
              "Run the translated model as it is: mapping, settings, fit")
      full <- !is.null(imp$data) && identical(ask_choice("What do you want to do with the translated model?", wf, wf[1]), wf[1])
      if (full) {
        # the EDA route with the translated dataset and model already chosen (eda_setup, "How do you want to build
        # the model?" and fm_custom_start read .S3$tr_preset); every .mmdl it writes is the final model for the export
        .S3$tr_preset <- imp; on.exit(.S3$tr_preset <- NULL, add = TRUE)
        res <- invisible(c(list(route = "R"), run_eda()))
      } else res <- have_mdl_path(mdl_path = imp$mdl, data_path = imp$data, est_default = imp$est)
    }
  } else res <- have_mdl_path()

  # --- the end: the final model -> a NONMEM control stream (+ the dataset -> a NONMEM dataset) ---
  if (!is.null(.S3$last_mmdl)) nm_export_route(.S3$last_mmdl)
  invisible(res)
}

# the ".mdl already exists" route: files, run type, cores, mapping, settings -> .mmdl
# run_now = TRUE: the .mmdl is run at once (results + GOF), e.g. for a second response
# mdl_path / data_path / est_default: given by the NONMEM translation (not asked again)
have_mdl_path <- function(run_now = NA, yscale = "Both", mdl_path = NULL, data_path = NULL, est_default = NULL) {
  # --- Q1: files -----------------------------------------------------------
  if (is.null(mdl_path))
    mdl_path  <- ask_file("Select the PML model file (.mdl)", exts = "mdl",
                          start_dir = getwd(), filter_name = "PML model")
  if (is.null(data_path)) { fin <- tryCatch(pkwf_final_dataset(), error = function(e) ""); if (nzchar(fin)) data_path <- fin }
  if (is.null(data_path))
    data_path <- ask_file("Select the dataset (fitting data or simulation template)",
                          exts = c("csv", "txt", "dat"), start_dir = dirname(mdl_path),
                          filter_name = "Dataset")

  model_text <- paste(readLines(mdl_path, warn = FALSE), collapse = "\n")
  model_text <- sub("^﻿", "", model_text)
  pml  <- parse_pml(model_text)
  data <- utils::read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE,
                          na.strings = c("", "NA", "."))
  if (all(grepl("^#", names(data)[1]))) names(data)[1] <- sub("^#\\s*", "", names(data)[1])

  cat("\nModel   :", basename(mdl_path), " (", pml$model_name, ")\n")
  cat("  dosepoints   :", if (nrow(pml$dose_info)) paste0(pml$dose_info$term,
      ifelse(pml$dose_info$n == 2, " (dosepoint2)", ""), collapse = ", ") else "none", "\n")
  cat("  covariates   :", if (length(pml$covariates)) paste0(pml$covariates, ifelse(pml$cov_categorical, "()", ""), collapse = ", ") else "none", "\n")
  cat("  observations :", if (length(pml$observations)) paste(pml$observations, collapse = ", ") else "none", "\n")
  cat("Dataset :", basename(data_path), " (", nrow(data), "rows x", ncol(data), "columns )\n")

  # --- Q2: run type ----------------------------------------------------------
  run_type <- ask_choice(paste0("Run type:\n",
    "  Fitting    = estimate the parameters (data with observations)\n",
    "  Simulation = simulate with the values in the .mdl (the .mmdl gets ##SIMARGS + simulation tables)"),
    c("Fitting", "Simulation"), "Fitting")
  sim <- run_type == "Simulation"

  # --- Q2b: cores --------------------------------------------------------------
  host <- ask_cores()

  # --- Q3: mapping -------------------------------------------------------------
  hr(paste("COLUMN MAPPING  -", run_type))
  cat("Defaults = dataset column with the same name (case-insensitive).\n",
      "Optional items left blank are simply NOT written to the .mmdl.\n", sep = "")
  mf2 <- file.path(dirname(data_path), paste0(tools::file_path_sans_ext(basename(data_path)), "_mapping.rds"))
  mp2 <- if (file.exists(mf2)) tryCatch(readRDS(mf2), error = function(e) NULL)
  map <- build_mapping(pml, data, sim = sim, time_hint = mp2$time_col)
  tcol <- map$column[map$term == "time"]
  map$tmax <- if (length(tcol) == 1) suppressWarnings(max(as.numeric(data[[tcol]]), na.rm = TRUE)) else NA

  map_line <- paste(paste0(map$term, "=", map$column), collapse = " ")

  # --- Q4: settings / tables -------------------------------------------------
  estargs <- character(0); simargs <- character(0); tables <- character(0)
  if (!sim) {
    estargs <- if (is.null(est_default)) ask_estargs() else {
      cat("\nNONMEM $ESTIMATION / $COVARIANCE -> RsNLME defaults: method ", est_default$method %||% "FOCE-ELS",
          ", iterations ", est_default$numIterations %||% 1000, ", standard errors ", est_default$stdErr %||% "None",
          if (isTRUE((est_default$numIterNonParametric %||% 0) > 0)) paste0(", nonparametric step ", est_default$numIterNonParametric, " iterations ($NONPARAMETRIC)") else "",
          "\n", sep = "")
      ask_estargs(ode_default = "DVERK", method_default = est_default$method %||% "FOCE-ELS",
                  niter_default = est_default$numIterations %||% 1000, se_default = est_default$stdErr %||% "None",
                  np_default = est_default$numIterNonParametric %||% 0) }
    hr("OUTPUT TABLES (after fitting)")
    i <- 0L
    while (ask_yn(if (i == 0L) "Add an output table?" else "Add another table?", i == 0L && FALSE)) {
      i <- i + 1L
      tables <- c(tables, ask_table(i, pml, map, sim = FALSE, data_cols = names(data)))
      cat("  ->", tail(tables, 1), "\n")
    }
  } else {
    simargs <- ask_simargs()
    hr("SIMULATION TABLES")
    cat("At least one simulation table is needed to get simulated output.\n")
    i <- 0L
    repeat {
      i <- i + 1L
      tables <- c(tables, ask_table(i, pml, map, sim = TRUE, data_cols = names(data)))
      cat("  ->", tail(tables, 1), "\n")
      if (!ask_yn("Add another simulation table?", FALSE)) break
    }
  }

  # --- Q5: output location ---------------------------------------------------
  hr("OUTPUT")
  cat("Default output folder (same as the .mdl):\n   ", dirname(mdl_path), "\n")
  out_dir <- if (ask_yn("Write the .mmdl in this folder?", TRUE)) dirname(mdl_path) else
    if (interactive()) ask_dir("Select the folder where the .mmdl is written", dirname(mdl_path)) else
      ask("Folder where the .mmdl is written", dirname(mdl_path))
  out_dir <- gsub("^[\"']|[\"']$", "", out_dir)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  out_dir <- normalizePath(out_dir, winslash = "/")
  def_name <- paste0(tools::file_path_sans_ext(basename(mdl_path)), if (sim) "_sim" else "_fit", ".mmdl")
  out_name <- ask("File name of the .mmdl", def_name)
  if (!grepl("\\.mmdl$", out_name, ignore.case = TRUE)) out_name <- paste0(out_name, ".mmdl")
  out_file <- file.path(out_dir, out_name)
  if (file.exists(out_file) && !ask_yn(paste0("'", out_name, "' exists. Overwrite?"), FALSE))
    stop("Stopped: output file not overwritten.", call. = FALSE)

  # dataset path: relative when the data sits in the .mmdl folder (portable for Pirana)
  # dataset path: bare name if next to the .mmdl, RELATIVE path if in a subfolder
  # of the .mmdl folder (e.g. input/data.csv) - both stay valid when the folder
  # is moved/copied; full path only when the dataset is somewhere else
  data_norm <- normalizePath(data_path, winslash = "/")
  prefix    <- paste0(tolower(out_dir), "/")
  data_ref  <- if (startsWith(tolower(data_norm), prefix))
    substring(data_norm, nchar(prefix) + 1L) else data_norm

  # --- write ------------------------------------------------------------------
  mmdl <- c(
    paste0("##Author: ", Sys.getenv("USERNAME", Sys.getenv("USER", ""))),
    sprintf("##Description: %s generated from %s on %s (cores: %d, see %s)", run_type,
            basename(mdl_path), format(Sys.time(), "%Y-%m-%d %H:%M"), host$cores,
            paste0(tools::file_path_sans_ext(out_name), "_nlme_host.json")),
    sprintf("##Based on: %s", basename(mdl_path)),
    "",
    paste("##DATA", data_ref),            # must be on the same line as the key
    "",
    paste("##MAP ", map_line),
    "",
    "##MODEL", model_text,
    ""
  )
  if (sim) {
    # RsNLME/Pirana insert a DEFAULT FIT when a metamodel has ##SIMARGS but no
    # ##ESTARGS. A zero-iteration evaluation keeps the .mdl estimates untouched,
    # so the simulation uses exactly the parameter values written in the model.
    ode_sim <- sub("^.*ODE=([^ ]+).*$", "\\1", simargs[1])
    estargs <- sprintf("sort=FALSE method=FOCE-ELS numIterations=0 stdErr=None ODE=%s", ode_sim)
  }
  for (e in estargs) mmdl <- c(mmdl, "##ESTARGS", e, "")
  for (s in simargs) mmdl <- c(mmdl, "##SIMARGS", s, "")
  if (length(tables)) mmdl <- c(mmdl, "##TABLES", tables, "")

  writeLines(mmdl, out_file, useBytes = TRUE)
  .S3$last_mmdl <- out_file                 # for the NONMEM translation offered at the end
  stem      <- tools::file_path_sans_ext(out_name)
  json_name <- paste0(stem, "_nlme_host.json")
  bat_name  <- paste0("RUN_", stem, ".bat")
  writeLines(host_json_lines(host$cores, host$mode), file.path(out_dir, json_name))
  writeLines(run_bat_lines(out_name, json_name, host$cores, sim), file.path(out_dir, bat_name))
  hr("DONE")
  cat("Written:", out_file, "\n")
  cat("        ", file.path(out_dir, json_name), " (", host$cores, " core(s), ", host$mode, ")\n", sep = "")
  cat("        ", file.path(out_dir, bat_name), " (double-click to run)\n\n", sep = "")
  cat(mmdl, sep = "\n")

  # --- optional validation with RsNLME -----------------------------------------
  if (requireNamespace("Certara.RsNLME", quietly = TRUE)) {
    cat("\nValidating with Certara.RsNLME::read_mmdl() ...\n")
    # read_mmdl() creates an empty folder named after the model (in the .mmdl
    # folder and/or the current working folder) - remove it again afterwards
    stem <- tools::file_path_sans_ext(out_name)
    side_dirs <- unique(normalizePath(c(file.path(out_dir, stem), file.path(getwd(), stem)),
                                      winslash = "/", mustWork = FALSE))
    side_existed <- dir.exists(side_dirs)
    ok <- tryCatch({ suppressMessages(Certara.RsNLME::read_mmdl(out_file)); TRUE },
                   error = function(e) { cat("  VALIDATION ERROR:", conditionMessage(e), "\n"); FALSE })
    for (k in seq_along(side_dirs))
      if (!side_existed[k] && dir.exists(side_dirs[k]) &&
          length(list.files(side_dirs[k], all.files = TRUE, no.. = TRUE)) == 0L)
        unlink(side_dirs[k], recursive = TRUE)
    if (ok) cat("  OK - the metamodel parses and the mapping matches the dataset.\n")
  }
  cat("\nTo run:\n",
      "  a) double-click ", bat_name, "  (uses ", host$cores, " core(s))\n",
      "  b) in Pirana: open the folder ", out_dir, ", select ", out_name,
      " and run it as a metamodel (NLME).\n",
      "     Pirana takes the cores from its NLME host profile (Settings > NLME hosts:\n",
      "     parallel_mode = MPI, cores_number = ", host$cores, "), not from the .mmdl.\n",      "\nNext: STEP 4 - step4_run_mmdl.R (run it with Pirana or with an R script).\n", sep = "")
  if (is.na(run_now)) run_now <- ask_yn("Run it now (results, GOF, parameter estimates with SE, VPC)?", FALSE)
  # several responses: simultaneous, or sequential in stages (asked: which response(s) first, which next ...)
  if (run_now && !sim) {
    O <- tryCatch(fm_seq_obs(model_text), error = function(e) NULL)
    if (!is.null(O) && nrow(O) >= 2L) { st <- fm_seq_ask_stages(O)
      if (length(st) >= 2L) return(invisible(fm_seq_run(out_file, json = file.path(out_dir, json_name), host = host, stages = st,
                                                       data_path = data_path, idcol = map$column[map$term == "id"], tcol = map$column[map$term == "time"],
                                                       yscale = yscale, excl = map$column[grepl("dose|observation", map$role)]))) } }
  if (run_now) return(invisible(fm_run_existing(out_file, json = file.path(out_dir, json_name), host = host, sim = sim,
                                                 data_path = data_path, idcol = map$column[map$term == "id"],
                                                 tcol = map$column[map$term == "time"], yscale = yscale,
                                                 excl = map$column[grepl("dose|observation", map$role)])))
  invisible(out_file)
}

# KEEP THIS AS THE LAST LINE OF THE FILE: with "select all + Run" any code
# after it would be read as answers to the questions.
if (!isTRUE(getOption("step3.no_autorun")) && (sys.nframe() == 0L || interactive())) make_mmdl()
#<<< QC piece S39
