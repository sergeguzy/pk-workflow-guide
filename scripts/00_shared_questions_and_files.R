###############################################################################################
#  QC STEP 00 - Shared tools: questions, answers, files
#
#  Does:      Asks the questions (console or app), records every answer with its question,
#             replays saved answers, picks files and folders, writes the index of the
#             results. No calculation.
#  Input:     The answers of the user
#  Output:    step3_rerun_all_answers.R (all the answers), RESULTS_INDEX.txt
#  Check:     A saved answer is reused only when its question is unchanged (function
#             .read_line)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: .s3_mute, .s3_markpos, .s3_close, .s3_unmute, .s3_back_if, .s3_cut,
#             .read_line, .s3_value, .s3_file, .s3_save, .s3_latest_block, .s3_write_index,
#             .s3_write_rerun, .s3_dir, .bridge_ask, .read_line_raw, ask, ask_yn,
#             ask_choice, ask_number, rstudio_ok, ask_file, .ask_file_live, ask_dir,
#             .ask_dir_live, %||%, hr
###############################################################################################

#>>> QC piece S01: lines 1-570 of step3_make_mmdl_from_mdl.R
###############################################################################
#  step3_make_mmdl_from_mdl.R  -  STEP 3: .mdl + RsNLME dataset -> .mmdl
#
#  Generic, interactive generator of a Certara metamodel (.mmdl) from any
#  PML model file (.mdl) + a dataset (fitting data or simulation template).
#  The resulting .mmdl can be opened in Pirana: point Pirana to the folder of
#  the .mmdl, (re)point to the dataset if asked, and run it as a metamodel.
#
#  Usage (RStudio): click "Source" (Ctrl+Shift+S), OR select ALL the code
#                   (Ctrl+A) and click "Run" (Ctrl+Enter). Answer in the Console.
#  Usage (R console):              source("step3_make_mmdl_from_mdl.R")
#  Usage (terminal):               Rscript step3_make_mmdl_from_mdl.R
#
#  MADE A MISTAKE?  Type  b  and press Enter at ANY question (also in a file
#  window's "type the path" prompt): the PREVIOUS question is asked again.
#  Type b several times to go back several questions. Your other answers
#  are kept.
#
#  Questions asked, in order:
#    0. Do you already have a model file (.mdl)?   (default: Yes)
#       NO  -> "Do you have a NONMEM control stream to translate into RsNLME?"
#              YES: the .ctl/.mod is translated into a .mdl, the NONMEM dataset
#              into an RsNLME dataset (one column per dose point / observation),
#              with a report of codes: E = no such feature in RsNLME, U = to do
#              by hand, W = check, I = information. Then the usual questions.
#       AT THE END (once a .mmdl was written): "Translate the final model into
#              a NONMEM control stream?" (final estimates of the last fit) and
#              "Translate the RsNLME dataset into a NONMEM dataset?" (CMT / EVID
#              / MDV / DVID matching the control stream) -> folder NONMEM/.
#       NCA: after the strata, all the levels are listed (e.g. each dose)
#       and you pick the ones for the NCA (e.g. only one dose).
#       NO  -> build it in Pirana (script stops) or in R: EDA first.
#              EDA = dataset + columns (ID, time, response(s)). No mapping
#              file next to the dataset (step 2 skipped, e.g. an RsNLME
#              dataset used as is)? -> the mapping is asked here, with
#              proposed values: MDV, EVID, how the doses are coded (one
#              column per dosepoint, or AMT + CMT), the A1 (IV) / Aa
#              (absorption) dose columns, bolus or infusion (duration or
#              rate column). Saved as <dataset>_mapping.rds (reused next
#              time, can be changed). Then, SEPARATELY
#              for each response (e.g. parent, metabolite): descriptive
#              statistics only / plots only / both; strata = categorical
#              covariates proposed one by one, asked ONCE and used for both;
#              plots: Y axis linear / log / both, optional individual
#              profiles by ID.
#              Then NCA (optional): strata (EDA strata proposed one by one),
#              first dose only or all doses, route = ONE dosepoint (e.g. A1),
#              administration type. Dose = amount in the dosepoint column.
#              Individual NCA + naive pooled NCA (mean profile per stratum,
#              the one to use for sparse sampling) + mean (SD) plots.
#              Then FIRST MODEL (optional): 1 compartment, CL and V from the
#              NCA of the stratum you pick (e.g. DOSE = 15), Ka = 1, bio = 0.5
#              (logit domain, if IV + extravascular dosepoints), additive +
#              proportional error. Preview: predicted typical profile vs the
#              observed mean (first dose, per route); change the estimates
#              until it looks right (the .mdl is rewritten each time); then
#              .mmdl + fit of the whole dataset + GOF.
#              Number of compartments (1 -> 2 -> 3, LINEAR elimination, LRT).
#              Once the number of compartments is agreed: elimination of the
#              parent central compartment = keep linear / add a nonlinear part
#              (Cl*C + Vmax*C/(Km+C)) / nonlinear only (Vmax*C/(Km+C)).
#              Starting values of the nonlinear part: regression of the NCA
#              CL per dose level on the average concentration per dose level,
#              CL = [CLbase +] Vmax/(Km + Cavg); Km fixed at the overall average
#              concentration or estimated. Then fit + LRT (nested) / AIC.
#              COVARIATE ANALYSIS (SCM) on the final base model: covariates
#              proposed from the dataset; type continuous / categorical;
#              categorical -> levels + reference; continuous -> centre
#              (median / mean / own value / none); parameters per covariate;
#              power (continuous) / exponential (categorical) relations;
#              forward inclusion (p < 0.05) + backward elimination
#              (p < 0.01); FINAL_COVARIATE_MODEL folder + scm_log.csv.
#              Output: folder model_1cmt_<dataset>_NN next to the dataset.
#              Output: folder eda_<dataset>_NN next to the dataset.
#       YES -> questions 1-5 below.
#    1. Location of the .mdl file and of the dataset
#    2. Run type: FITTING or pure SIMULATION
#       (a simulation .mmdl carries the request itself: ##SIMARGS + simtbl)
#    2b. Number of cores (MPI). A .mmdl has NO cores block, so the cores are
#       written next to it in  <name>_nlme_host.json  +  RUN_<name>.bat
#       (double-click the .bat to run with those cores). In Pirana the cores
#       come from the selected NLME host profile (Settings > NLME hosts).
#    3. Column mapping (defaults = dataset column with the same name,
#       case-insensitive). Optional items (MDV, ADDL, II, SS, BQL flag,
#       infusion rate/duration) are written ONLY if you map them; leave them
#       blank to skip.
#    4a. FITTING   : estimation settings (default FOCE-ELS, fast optimization,
#                    1000 iterations, Fisher-Score SE with central difference;
#                    SE can be "None") and optional output tables (Phoenix
#                    style, times accept seq(...)).
#    4b. SIMULATION: number of replicates, seed, ODE solver and simulation
#                    tables with simulation times (seq(...) accepted).
#    5. Output folder / file name of the .mmdl (default = .mdl folder)
#
#  Only base R is required. Certara.RsNLME is used (if installed) to validate
#  the written file.
###############################################################################

# ----------------------------------------------------------------------------
# 0. Small console helpers (work both in interactive R and in Rscript)
# ----------------------------------------------------------------------------
.stdin_con <- NULL

# --- "b" = back to the previous question -----------------------------------
# Every answer is recorded. Typing b restarts the script and replays all the
# answers except the last one silently, so the previous question is asked again.
.S3 <- new.env()
.S3$hist <- character(0); .S3$pos <- 0L; .S3$muted <- FALSE; .S3$nolog <- FALSE; .S3$dirs <- list()
.S3$why <- "back to the previous question"
# replayed output goes to a buffer; when the replay ends, the text printed since
# the last replayed answer (= the question you land on) is shown
.s3_mute <- function() {
  .S3$buf <- tempfile(fileext = ".txt"); .S3$con <- file(.S3$buf, open = "w")
  sink(.S3$con); .S3$muted <- TRUE; .S3$mark <- 0
}
.s3_markpos <- function() if (isTRUE(.S3$muted)) { flush(.S3$con); .S3$mark <- file.size(.S3$buf) }
.s3_close <- function() if (isTRUE(.S3$muted)) {
  sink(); try(close(.S3$con), silent = TRUE); .S3$muted <- FALSE
}
.s3_unmute <- function() if (isTRUE(.S3$muted)) {
  flush(.S3$con); .s3_close()
  sz <- file.size(.S3$buf); txt <- ""
  if (is.finite(sz) && sz > .S3$mark) { cn <- file(.S3$buf, "rb"); seek(cn, .S3$mark); txt <- readChar(cn, sz - .S3$mark, useBytes = TRUE); close(cn) }
  cat("\n   << ", .S3$why, " >>\n", sep = "")
  .S3$why <- "back to the previous question"
  cat(txt)
}
.s3_back_if <- function(x) if (tolower(trimws(x)) %in% c("b", "back"))
  signalCondition(structure(class = c("s3_back", "condition"), list(message = "back", call = NULL)))
# each answer is stored WITH its question: a saved answer is only replayed if the
# question is exactly the same (a changed question / new script version is asked live)
.S3$qs <- character(0); .S3$qkey <- NULL
.s3_cut <- function(n) { .S3$hist <- utils::head(.S3$hist, n); .S3$qs <- utils::head(.S3$qs, n) }
.read_line <- function(prompt) {
  if (isTRUE(getOption("pkwf.auto"))) {          # automatic route (Model builder): every question takes its default answer
    .S3$qkey <- NULL
    if (identical(.S3$auto_last, prompt)) stop("automatic route: this question has no default answer: ", trimws(prompt), call. = FALSE)
    .S3$auto_last <- prompt; cat(prompt, "[automatic: default]\n"); return("")
  }
  .S3$auto_last <- NULL
  key <- if (!is.null(.S3$qkey)) .S3$qkey else prompt; .S3$qkey <- NULL
  if (isTRUE(.S3$nolog)) { .S3$cur_key <- key; x <- .read_line_raw(prompt); .s3_back_if(x); return(x) }
  if (.S3$pos < length(.S3$hist)) {                                                  # replay
    rec <- if (length(.S3$qs) > .S3$pos) .S3$qs[.S3$pos + 1L] else NA_character_
    if (is.na(rec) || identical(rec, key)) { .S3$pos <- .S3$pos + 1L; .s3_markpos(); return(.S3$hist[.S3$pos]) }
    .s3_cut(.S3$pos)                                   # question changed -> stop replaying here
    .S3$why <- "this question changed since your last session - please answer it"
  }
  .s3_unmute()
  .S3$cur_key <- key
  x <- .read_line_raw(prompt)
  .s3_back_if(x)
  .S3$hist <- c(.S3$hist, x); .S3$qs <- c(.S3$qs, key); .S3$pos <- .S3$pos + 1L; .s3_save()
  x
}
# a value chosen in a window (file / folder) is recorded like an answer;
# a replayed file that does not exist any more is asked again
.s3_value <- function(fun) {
  if (.S3$pos < length(.S3$hist)) {
    v <- .S3$hist[.S3$pos + 1L]
    if (file.exists(v) || dir.exists(v)) { .S3$pos <- .S3$pos + 1L; .s3_markpos(); return(v) }
    # file not found (moved / other laptop): ask for it, keep all the other answers
    .s3_unmute()
    cat("\n   saved file not found:", v, "-> please select it again\n")
    .S3$nolog <- TRUE; on.exit(.S3$nolog <- FALSE)
    v <- fun(); .S3$nolog <- FALSE
    .S3$pos <- .S3$pos + 1L; .S3$hist[.S3$pos] <- v; if (length(.S3$qs) >= .S3$pos) .S3$qs[.S3$pos] <- "file"
    if (.S3$pos < length(.S3$hist) && !isTRUE(.S3$visible)) .s3_mute()
    .s3_save()
    return(v)
  }
  .s3_unmute()
  .S3$nolog <- TRUE; on.exit(.S3$nolog <- FALSE)
  v <- fun()
  .S3$nolog <- FALSE
  .S3$hist <- c(.S3$hist, v); .S3$qs <- c(.S3$qs, "file"); .S3$pos <- .S3$pos + 1L; .s3_save()
  v
}
# answers saved between sessions -> "continue where I stopped"
.s3_file <- function() {
  base <- getOption("mmdl.tools_dir", "")
  if (!nzchar(base) || !dir.exists(base)) { b <- Sys.getenv("PKWF_TOOLS_BASE"); if (!nzchar(b)) b <- Sys.getenv("LOCALAPPDATA", path.expand("~"))
    base <- file.path(b, "mmdl_tools") }
  dir.create(base, showWarnings = FALSE, recursive = TRUE)
  file.path(base, "step3_saved_answers.rds")
}
.s3_save <- function(complete = FALSE)
  try(saveRDS(list(hist = .S3$hist, qs = .S3$qs, dirs = .S3$dirs, time = Sys.time(), complete = complete), .s3_file()), silent = TRUE)

# where this script is (to write the re-run script)
.S3$script <- tryCatch({ f <- sys.frame(1)$ofile; if (is.null(f)) "" else normalizePath(f, winslash = "/") }, error = function(e) "")
if (!nzchar(.S3$script)) { fa <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(fa) && file.exists(fa[1])) .S3$script <- normalizePath(fa[1], winslash = "/") }
if (!nzchar(.S3$script) && requireNamespace("rstudioapi", quietly = TRUE) && isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (length(p) && nzchar(p) && grepl("\\.R$", p, ignore.case = TRUE)) .S3$script <- normalizePath(p, winslash = "/")
}

# "LATEST RESULTS PER RESPONSE": for each observed response, the final model (FINAL folder) if any,
# else the most recent fit, with its GOF, VPC and parameter tables
.s3_latest_block <- function(dirs_all, t0) {
  mapof <- function(mm) { if (!length(mm) || !file.exists(mm)) return(character(0))
    ml <- grep("^##MAP", readLines(mm, warn = FALSE), value = TRUE); if (!length(ml)) return(character(0))
    p <- strsplit(trimws(sub("^##MAP", "", ml[1])), "[[:space:]]+")[[1]]; stats::setNames(sub("^[^=]*=", "", p), sub("=.*$", "", p)) }
  fits <- unlist(lapply(dirs_all, function(d) { x <- list.dirs(d, recursive = FALSE); x[grepl("^fitmodel_.*_[0-9]+$", basename(x))] }))
  if (!length(fits)) return(character(0))
  info <- do.call(rbind, lapply(fits, function(fd) {
    stem <- sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(fd)))
    if (!file.exists(file.path(fd, "theta.csv"))) return(NULL)
    r <- tryCatch(utils::read.csv(file.path(fd, "residuals.csv"), check.names = FALSE), error = function(e) NULL)
    obs <- if (!is.null(r) && "ObsName" %in% names(r)) unique(as.character(r$ObsName)) else character(0)
    mp <- mapof(c(file.path(fd, "fitted_model.mmdl"), file.path(dirname(fd), paste0(stem, ".mmdl")))[
            file.exists(c(file.path(fd, "fitted_model.mmdl"), file.path(dirname(fd), paste0(stem, ".mmdl"))))][1])
    resp <- vapply(obs, function(o) if (!is.na(mp[o])) mp[[o]] else o, "")
    if (!length(resp)) return(NULL)
    data.frame(fit = fd, stem = stem, resp = resp, time = file.info(fd)$mtime, stringsAsFactors = FALSE)
  }))
  if (is.null(info)) return(character(0))
  finals <- unlist(lapply(dirs_all, function(d) { x <- list.dirs(d, recursive = FALSE); x[grepl("^FINAL_", basename(x))] }))
  # newest FINAL folder first (e.g. FINAL_COVARIATE_MODEL made after FINAL_MODEL)
  if (length(finals)) finals <- finals[order(vapply(finals, function(f) {
    mm <- list.files(f, "\\.mmdl$", full.names = TRUE); if (length(mm)) max(as.numeric(file.info(mm)$mtime)) else 0 }, 0), decreasing = TRUE)]
  fit_of_final <- function(fdir) {                # README_FINAL.txt names the fit the FINAL folder was made from
    rf <- file.path(fdir, "README_FINAL.txt"); if (!file.exists(rf)) return(NA_character_)
    l <- grep("from the fit folder", readLines(rf, warn = FALSE), value = TRUE)
    if (length(l)) trimws(sub("^.*?:", "", l[1])) else NA_character_
  }
  nfit <- normalizePath(info$fit, winslash = "/", mustWork = FALSE)
  out <- c("", "LATEST RESULTS PER RESPONSE")
  for (rs in unique(info$resp)) {
    ii <- info[info$resp == rs, , drop = FALSE]
    fin <- NULL                                   # FINAL folder whose model observes this response
    for (fdir in finals) {
      mm <- list.files(fdir, "\\.mmdl$", full.names = TRUE); mm <- mm[!grepl("_strata\\.mmdl$", mm)]
      if (length(mm) && rs %in% mapof(mm[1])) {
        ff <- fit_of_final(fdir)
        hit <- which(nfit == normalizePath(ff, winslash = "/", mustWork = FALSE) & info$resp == rs)
        if (!is.na(ff) && length(hit)) { fin <- list(dir = fdir, fit = info$fit[hit[1]]); break }
        st <- tools::file_path_sans_ext(basename(mm[1]))
        if (st %in% ii$stem) { fin <- list(dir = fdir, stem = st); break }
      }
    }
    pick <- if (!is.null(fin$fit)) ii[ii$fit == fin$fit, , drop = FALSE] else
            if (!is.null(fin)) ii[ii$stem == fin$stem, , drop = FALSE] else ii
    pick <- pick[order(pick$time, decreasing = TRUE), , drop = FALSE][1, ]
    fd <- pick$fit; base <- dirname(fd); fn <- basename(fd)
    gof <- file.path(base, paste0("GOF_", fn)); vpc <- list.dirs(base, recursive = FALSE)
    vpc <- vpc[startsWith(basename(vpc), paste0("VPC_", fn)) |
               vapply(vpc, function(v) { f <- file.path(v, "vpc_of.txt"); file.exists(f) && identical(readLines(f, n = 1L, warn = FALSE), normalizePath(fd, winslash = "/")) }, logical(1))]
    par <- if (!is.null(fin)) file.path(fin$dir, "final_parameter_estimates.csv") else file.path(base, "final_parameter_estimates.csv")
    par <- par[file.exists(par) & file.info(par)$mtime >= file.info(fd)$mtime - 60]
    strata_m <- file.path(base, paste0(pick$stem, "_strata.mmdl"))
    out <- c(out, sprintf("  %s   (model %s%s)", rs, pick$stem, if (!is.null(fin)) paste0(", ", basename(fin$dir)) else ", most recent fit"),
             if (!is.null(fin)) sprintf("    FINAL folder (model, csv, GOF, VPC): %s", normalizePath(fin$dir, winslash = "/")),
             sprintf("    fit                  : %s", normalizePath(fd, winslash = "/")),
             if (dir.exists(gof)) sprintf("    GOF                  : %s", normalizePath(gof, winslash = "/")),
             if (length(vpc)) sprintf("    VPC                  : %s", normalizePath(vpc, winslash = "/")),
             if (length(par)) sprintf("    parameter estimates  : %s", normalizePath(par, winslash = "/")),
             if (file.exists(strata_m)) sprintf("    model with strata    : %s", normalizePath(strata_m, winslash = "/")))
  }
  out
}

# at the end: RESULTS_INDEX.txt = where every result of the session is (EDA, NCA, models, fits, GOF, VPC, FINAL)
.s3_write_index <- function(quiet = FALSE) {
  dirs <- .S3$dirs
  main <- if (!is.null(dirs$models)) dirs$models else if (!is.null(dirs$eda)) dirs$eda else if (length(dirs$extra)) dirs$extra[1] else NULL
  if (is.null(main) || !dir.exists(main)) return(invisible(NULL))
  t0 <- if (!is.null(.S3$t0)) .S3$t0 - 60 else Sys.time() - 86400
  desc <- function(nm, isdir) {
    if (isdir && grepl("^FINAL_", nm)) return("FINAL model: .mdl/.mmdl + dataset, final_*.csv, fit_results/, GOF/, VPC/ (open it in Pirana)")
    if (isdir && grepl("^fitmodel_", nm)) return("fit results (theta.csv, omega.csv, residuals.csv, Overall.csv, ...)")
    if (isdir && grepl("^GOF_", nm)) return("GOF plots")
    if (isdir && grepl("^VPC_", nm)) return("VPC plots + statistics")
    if (isdir && nm == "NCA") return("NCA (one folder per response: individual, summary by stratum, naive pooled, mean plots)")
    if (isdir) return("EDA of this response (descriptive statistics + plots)")
    if (grepl("_strata\\.mm?dl$", nm)) return("copy with the VPC strata declared as covariate(X())")
    if (grepl("\\.mmdl$", nm)) return("metamodel (run it with step 4 / Pirana)")
    if (grepl("\\.mdl$", nm)) return("PML model")
    if (grepl("^preview_.*\\.png$", nm)) return("preview of the initial estimates")
    if (grepl("^step3_rerun_all_answers\\.R$", nm)) return("re-runs this whole session without questions")
    if (grepl("posthoc.*\\.csv$", nm)) return("dataset with the post hoc parameters")
    if (grepl("^final_.*\\.csv$", nm)) return("final parameter estimates (SE, RSE%, CI / omegas, shrinkage)")
    if (grepl("_nlme_host\\.json$", nm)) return("cores used for the run")
    if (grepl("^RUN_.*\\.bat$", nm)) return("double-click to run the .mmdl")
    if (nm == "eda_log.txt") return("choices made in the EDA")
    ""
  }
  block <- function(d, title, recent_only = FALSE) {
    if (is.null(d) || !dir.exists(d)) return(character(0))
    it <- list.files(d, full.names = TRUE, no.. = TRUE)
    it <- it[!grepl("\\.(overwritten_backup|Rhistory|RData)$|\\.Rproj$|^step[0-9]_.*\\.R$", basename(it))]
    if (recent_only) it <- it[file.info(it)$mtime >= t0]
    if (!length(it)) return(character(0))
    it <- it[order(!file.info(it)$isdir, basename(it))]
    out <- c("", title, paste0("  ", normalizePath(d, winslash = "/")))
    for (p in it) {
      isd <- isTRUE(file.info(p)$isdir); nm <- basename(p); de <- desc(nm, isd)
      out <- c(out, sprintf("    %-55s %s", paste0(nm, if (isd) "/" else ""), de))
      if (isd && grepl("^FINAL_", nm))
        out <- c(out, paste0("        - ", list.files(p)))
    }
    out
  }
  txt <- c("RESULTS OF THE STEP 3 SESSION", paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M")),
           "Pirana: open a FINAL_MODEL folder, select the .mmdl and run it.",
           tryCatch(.s3_latest_block(unique(c(dirs$models, dirs$extra)), t0), error = function(e) character(0)),
           "", strrep("-", 78), "ALL RESULTS",
           block(dirs$eda, "EDA + NCA"),
           block(dirs$models, "MODELS (model files, previews, fits, GOF, VPC, FINAL folders)"))
  for (x in unique(setdiff(dirs$extra, c(dirs$models, dirs$eda))))
    txt <- c(txt, block(x, "RESULTS OF YOUR OWN .mdl (this session)", recent_only = TRUE))
  f <- file.path(main, "RESULTS_INDEX.txt")
  if (tryCatch({ writeLines(txt, f); TRUE }, error = function(e) FALSE) && !quiet)
    cat("\nWhere every result of this session is (latest results per response at the top):\n   ", f, "\n", sep = "")
  invisible(f)
}

# at the end: an R script with ALL the answers -> re-runs everything without questions
.s3_write_rerun <- function() {
  if (!length(.S3$hist) || isTRUE(.S3$visible)) return(invisible(NULL))
  d <- if (!is.null(.S3$dirs$models)) .S3$dirs$models else if (!is.null(.S3$dirs$eda)) .S3$dirs$eda else getwd()
  f <- file.path(d, "step3_rerun_all_answers.R")
  ans <- vapply(.S3$hist, function(x) deparse(x), "", USE.NAMES = FALSE)
  src <- unique(c(.S3$script, file.path(getOption("mmdl.tools_dir", ""), "make_mmdl_from_mdl.R")))
  src <- src[nzchar(src)]
  txt <- c(
    "###############################################################################",
    "#  step3_rerun_all_answers.R",
    paste0("#  Written by STEP 3 on ", format(Sys.time(), "%Y-%m-%d %H:%M"), "."),
    "#  Re-runs the whole STEP 3 session with ALL the answers below - NO questions.",
    "#  Run it: click Source, or select all (Ctrl+A) and click Run.",
    "#  Change an answer below to change that choice (one answer per question, in",
    "#  the order they were asked; \"\" = Enter / default). A file that does not",
    "#  exist (other laptop) is asked again; all the other answers are kept.",
    "#  Finished fits with the same model are reused, not re-run.",
    "###############################################################################",
    "",
    "answers <- c(",
    paste0("  ", ans, c(rep(",", length(ans) - 1L), "")),
    ")",
    "",
    "# the STEP 3 script (first one found)",
    "step3 <- c(",
    paste0("  ", vapply(src, deparse, "", USE.NAMES = FALSE), ","),
    "  file.path(getOption(\"mmdl.tools_dir\", \"\"), \"make_mmdl_from_mdl.R\"))",
    "step3 <- step3[file.exists(step3)][1]",
    "if (is.na(step3)) stop(\"STEP 3 script not found: open step3_make_mmdl_from_mdl.R or run step1_INSTALL_mmdl_tools.bat\")",
    "options(step3.answers = answers)",
    "source(step3)   # KEEP AS THE LAST LINE")
  ok <- tryCatch({ writeLines(txt, f); TRUE }, error = function(e) FALSE)
  if (ok) cat("\nAll your answers are saved in an R script that re-runs everything without questions:\n   ", f, "\n", sep = "")
  invisible(f)
}
# output folder created once per run (not again when answers are replayed)
.s3_dir <- function(key, make) {
  d <- .S3$dirs[[key]]
  if (is.null(d)) { d <- make(); .S3$dirs[[key]] <- d
    # the same kind of folder made before in ANOTHER place (answer changed with Back): removed if still empty
    pre <- sub("\\|.*$", "", key)
    for (k in setdiff(names(.S3$dirs)[sub("\\|.*$", "", names(.S3$dirs)) == pre], key)) { o <- .S3$dirs[[k]]
      if (dir.exists(o) && !length(list.files(o, recursive = TRUE, all.files = TRUE))) unlink(o, recursive = TRUE)
      .S3$dirs[[k]] <- NULL } }
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

# ---- bridge to the Shiny app (06_shiny_app): only active when the app runs this script
# (option pkwf.bridge_dir). Each question is written to q.json; the app writes the
# answer to a.txt. Outside the app nothing changes.
.bridge_ask <- function(prompt, key = NULL, type = NULL, choices = NULL, title = NULL, default = NULL, extra = NULL) {
  bd <- getOption("pkwf.bridge_dir")
  if (!is.null(key) && grepl(" || ", key, fixed = TRUE)) {
    title   <- sub(" \\|\\| .*$", "", key)
    choices <- strsplit(sub("^.*? \\|\\| ", "", key), " | ", fixed = TRUE)[[1]]
  }
  if (is.null(default)) {
    m <- regmatches(prompt, regexpr("\\[([^][]*)\\][[:space:]]*:?[[:space:]]*$", prompt))
    default <- if (length(m)) sub("^\\[([^][]*)\\].*$", "\\1", m) else ""
  }
  if (is.null(type))
    type <- if (length(choices)) "choice" else if (grepl("[y/N/q]", prompt, fixed = TRUE)) "ynq" else
      if (grepl("\\[Y/n\\]|\\[y/N\\]|\\(y/n\\)", prompt)) "yn" else
        if (grepl("full path", prompt, ignore.case = TRUE) && !grepl("output", prompt, ignore.case = TRUE)) "file" else "text"
  try(grDevices::graphics.off(), silent = TRUE)                 # flush the plots to the app
  n <- getOption("pkwf.qn", 0L) + 1L; options(pkwf.qn = n)
  q <- c(list(id = n, prompt = trimws(prompt), type = type, title = title, choices = choices, default = default), extra)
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

.read_line_raw <- function(prompt) {
  if (!is.null(getOption("pkwf.bridge_dir"))) {
    k <- .S3$cur_key; .S3$cur_key <- NULL
    if (!is.null(.S3$tune)) {                # interactive initial estimates (sliders + live curve in the app)
      tf <- .S3$tune; .S3$tune <- NULL       # used by THIS question only
      return(.bridge_ask(prompt, type = "tune", title = "Play with the initial estimates, then accept them",
                         default = "", extra = list(tune_file = tf)))
    }
    if (!is.null(.S3$params)) {              # parameter settings panel (fixed effects, random effects, omega matrix)
      pf <- .S3$params; .S3$params <- NULL
      return(.bridge_ask(prompt, type = "params", title = "Parameter settings: fixed effects, random effects, omega matrix",
                         default = "cancel", extra = list(params_file = normalizePath(pf, winslash = "/"))))
    }
    if (!is.null(.S3$edit)) {                # edit a model file in the app (text box), then "ok"
      ef <- .S3$edit; .S3$edit <- NULL; gf <- .S3$graph; .S3$graph <- NULL; if (is.null(gf)) gf <- ""
      return(.bridge_ask(prompt, type = "edit", title = "Edit the model code, then fit it",
                         default = "ok", extra = list(edit_file = normalizePath(ef, winslash = "/"), graph_file = gf)))
    }
    return(.bridge_ask(prompt, key = k))
  }
  if (interactive()) {
    readline(prompt)
  } else {
    # Rscript: open stdin ONCE so typed/piped answers are not lost
    if (is.null(.stdin_con)) .stdin_con <<- file("stdin", open = "r")
    cat(prompt)
    x <- readLines(con = .stdin_con, n = 1L, warn = FALSE)
    if (length(x) == 0L) stop("No more input (stdin closed).", call. = FALSE)
    cat(x, "\n")
    x
  }
}

ask <- function(question, default = NULL, allow_blank = FALSE) {
  repeat {
    def_txt <- if (!is.null(default) && nzchar(default)) paste0(" [", default, "]") else ""
    ans <- trimws(.read_line(paste0(question, def_txt, ": ")))
    if (!nzchar(ans)) {
      if (!is.null(default) && nzchar(default)) return(default)
      if (allow_blank) return("")
      cat("  -> a value is required.\n")
      next
    }
    return(ans)
  }
}

ask_yn <- function(question, default = TRUE) {
  repeat {
    ans <- tolower(trimws(.read_line(
      paste0(question, if (default) " [Y/n]: " else " [y/N]: "))))
    if (!nzchar(ans)) return(default)
    if (ans %in% c("y", "yes")) return(TRUE)
    if (ans %in% c("n", "no")) return(FALSE)
    cat("  -> please answer y or n.\n")
  }
}

ask_choice <- function(question, choices, default = choices[1]) {
  cat("\n", question, "\n", sep = "")
  for (i in seq_along(choices)) {
    cat(sprintf("  %d) %s%s\n", i, choices[i],
                if (identical(choices[i], default)) "   (default)" else ""))
  }
  repeat {
    .S3$qkey <- paste(question, paste(choices, collapse = " | "), sep = " || ")   # the question + its options
    ans <- trimws(.read_line(sprintf("Choice [%d]: ", match(default, choices))))
    if (!nzchar(ans)) return(default)
    if (grepl("^[0-9]+$", ans) && as.integer(ans) %in% seq_along(choices))
      return(choices[as.integer(ans)])
    hit <- choices[tolower(choices) == tolower(ans)]
    if (length(hit) == 1L) return(hit)
    cat("  -> invalid choice.\n")
  }
}

ask_number <- function(question, default, integer = FALSE, min = -Inf, max = Inf) {
  repeat {
    ans <- ask(question, as.character(default))
    v <- suppressWarnings(as.numeric(ans))
    if (!is.na(v) && v >= min && v <= max && (!integer || v == round(v))) return(v)
    cat("  -> please enter a", if (integer) "whole" else "", "number",
        if (is.finite(min)) paste(">=", min) else "", if (is.finite(max)) paste("<=", signif(max, 4)) else "", "\n")
  }
}

rstudio_ok <- function()
  requireNamespace("rstudioapi", quietly = TRUE) &&
    isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))

# Opens a file-selection dialog AUTOMATICALLY (RStudio dialog in RStudio,
# Windows Explorer dialog otherwise).
# Falls back to typing a path only if the dialog is cancelled / unavailable.
ask_file <- function(question, exts = NULL, start_dir = NULL, filter_name = "Files")
  .s3_value(function() .ask_file_live(question, exts, start_dir, filter_name))
.ask_file_live <- function(question, exts = NULL, start_dir = NULL, filter_name = "Files") {
  pattern <- if (length(exts)) paste0("*.", exts, collapse = ";") else "*.*"
  open_dialog <- function() {
    if (!interactive()) return("")
    cat("\n>>", question,
        "\n   A file-selection window is opening (if you don't see it, check the taskbar)...\n")
    flush.console()
    res <- tryCatch({
      if (rstudio_ok()) {
        # RStudio's own dialog: always opens IN FRONT of RStudio
        f <- rstudioapi::selectFile(caption = question, path = start_dir %||% getwd(),
                                    filter = sprintf("%s (%s)", filter_name, gsub(";", " ", pattern)),
                                    existing = TRUE)
        try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
        if (is.null(f)) "" else f
      } else if (.Platform$OS.type == "windows") {
        # outside RStudio: native Windows Explorer dialog
        filt <- rbind(c(sprintf("%s (%s)", filter_name, pattern), pattern),
                      c("All files (*.*)", "*.*"))
        def <- if (!is.null(start_dir) && dir.exists(start_dir))
          paste0(normalizePath(start_dir, winslash = "\\"), "\\", pattern) else pattern
        utils::choose.files(default = def, caption = question, multi = FALSE, filters = filt)
      } else {
        file.choose()
      }
    }, error = function(e) { cat("   (dialog not available:", conditionMessage(e), ")\n"); "" })
    if (is.null(res) || length(res) == 0L || is.na(res[1])) "" else res[1]
  }

  ans <- open_dialog()
  repeat {
    ans <- gsub("^[\"']|[\"']$", "", trimws(ans))
    if (nzchar(ans) && file.exists(ans)) {
      if (!is.null(exts) && !tolower(tools::file_ext(ans)) %in% exts)
        cat("  -> warning: extension is not one of:", paste(exts, collapse = ", "), "\n")
      ans <- normalizePath(ans, winslash = "/")
      cat("   selected:", ans, "\n")
      return(ans)
    }
    if (nzchar(ans)) cat("  -> file not found.\n") else cat("  -> no file selected.\n")
    ans <- ask(paste0(question, " - type the full path, or press Enter to open the window again"),
               allow_blank = TRUE)
    if (!nzchar(ans)) ans <- open_dialog()
  }
}

# Folder picker (Windows Explorer folder dialog); returns default if cancelled.
ask_dir <- function(question, default) .s3_value(function() .ask_dir_live(question, default))
.ask_dir_live <- function(question, default) {
  if (!is.null(getOption("pkwf.bridge_dir"))) {
    d <- .bridge_ask(question, type = "dir", default = default)
    return(if (nzchar(d)) d else default)
  }
  cat("\n>>", question, "\n   A folder-selection window is opening...\n"); flush.console()
  res <- tryCatch({
    if (rstudio_ok()) {
      d <- rstudioapi::selectDirectory(caption = question, path = default)
      try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
      if (is.null(d)) NA else d
    } else if (.Platform$OS.type == "windows") {
      utils::choose.dir(default = normalizePath(default, winslash = "\\"), caption = question)
    } else NA
  }, error = function(e) NA)
  if (is.null(res) || length(res) == 0L || is.na(res[1]) || !nzchar(res[1])) {
    cat("   no folder selected - using:", default, "\n"); return(default)
  }
  res[1]
}

`%||%` <- function(a, b) if (is.null(a)) b else a

hr <- function(title) cat("\n", strrep("=", 78), "\n  ", title, "\n",
                          "  (made a mistake? type  b  + Enter at any question to go back one question)\n",
                          strrep("=", 78), "\n", sep = "")
#<<< QC piece S01
