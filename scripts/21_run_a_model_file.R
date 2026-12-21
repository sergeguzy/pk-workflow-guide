###############################################################################################
#  QC STEP 21 - Stand-alone: run an existing .mmdl
#
#  Does:      Writes a short R script that runs one .mmdl, and runs it on request.
#  Input:     A .mmdl file
#  Output:    <name>_run_rsnlme.R and the fit folder
#  Check:     Estimation settings and cores
#
#  Source:    04_run_mmdl/step4_run_mmdl.R (copied word for word; do not edit here)
#
#  Functions: .rm_read, .rm_ask, .rm_yn, .rm_choice, .rm_number, .rm_hr, .rm_rstudio,
#             .rm_pick_file, .rm_mpi, .ensure_pkgs, run_mmdl
###############################################################################################

#>>> QC whole file
###############################################################################
#  step4_run_mmdl.R  -  STEP 4: RUN A METAMODEL (.mmdl)  -  Pirana or R (RsNLME)
#
#  Generic and interactive. Works from any folder on any laptop.
#
#  How to run (RStudio): click "Source" (Ctrl+Shift+S), OR select ALL the
#  code (Ctrl+A) and click "Run" (Ctrl+Enter). Answer in the Console.
#
#  Questions asked, in order:
#    1. Select the .mmdl (made in step 3). Fit or Simulation is detected
#       from the file (##SIMARGS = simulation); cores are read from
#       <name>_nlme_host.json if it is there.
#    2. Run it with PIRANA or with R (RsNLME)?
#         Pirana -> instructions are printed, the script stops here.
#         R      -> 3. number of cores (MPI found the same way as RsNLME)
#                   4. name of the R script to generate
#                   5. run it now?
#  The generated script  <name>_run_rsnlme.R  is written next to the .mmdl.
#  It asks NO questions, so it can be re-run any time (Source or Ctrl+A+Run)
#  and kept as the reproducible record of the run. It runs the .mmdl with
#  Certara.RsNLME::run_metamodel(), puts the results in a new folder
#  fitmodel_<name>_NN next to the .mmdl and prints/saves a short summary.
#
#  Only base R is needed to generate; Certara.RsNLME (+ NLME engine) to run.
###############################################################################

# ----------------------------------------------------------------------------
# 0. Console helpers (interactive R, RStudio Source / Run, Rscript)
# ----------------------------------------------------------------------------
.rm_stdin <- NULL
.rm_read <- function(prompt) {
  if (interactive()) return(readline(prompt))
  if (is.null(.rm_stdin)) .rm_stdin <<- file("stdin", open = "r")
  cat(prompt)
  x <- readLines(.rm_stdin, n = 1L, warn = FALSE)
  if (!length(x)) stop("No more input (stdin closed).", call. = FALSE)
  cat(x, "\n"); x
}
.rm_ask <- function(q, default = "", allow_blank = FALSE) {
  repeat {
    a <- trimws(.rm_read(paste0(q, if (nzchar(default)) paste0(" [", default, "]") else "", ": ")))
    if (nzchar(a)) return(a)
    if (nzchar(default)) return(default)
    if (allow_blank) return("")
    cat("  -> a value is required.\n")
  }
}
.rm_yn <- function(q, default = TRUE) {
  repeat {
    a <- tolower(trimws(.rm_read(paste0(q, if (default) " [Y/n]: " else " [y/N]: "))))
    if (!nzchar(a)) return(default)
    if (a %in% c("y", "yes")) return(TRUE)
    if (a %in% c("n", "no"))  return(FALSE)
    cat("  -> please answer y or n.\n")
  }
}
.rm_choice <- function(q, choices, default = 1L) {
  cat("\n", q, "\n", sep = "")
  for (i in seq_along(choices))
    cat(sprintf("  %d) %s%s\n", i, choices[i], if (i == default) "   (default)" else ""))
  repeat {
    a <- trimws(.rm_read(sprintf("Choice [%d]: ", default)))
    if (!nzchar(a)) return(default)
    if (grepl("^[0-9]+$", a) && as.integer(a) %in% seq_along(choices)) return(as.integer(a))
    cat("  -> invalid choice.\n")
  }
}
.rm_number <- function(q, default, min = 1) {
  repeat {
    v <- suppressWarnings(as.numeric(.rm_ask(q, as.character(default))))
    if (!is.na(v) && v >= min && v == round(v)) return(as.integer(v))
    cat("  -> please enter a whole number >=", min, "\n")
  }
}
.rm_hr <- function(t) cat("\n", strrep("=", 78), "\n  ", t, "\n", strrep("=", 78), "\n", sep = "")
.rm_rstudio <- function()
  requireNamespace("rstudioapi", quietly = TRUE) &&
    isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))

# file picker: RStudio dialog (always in front) > Windows dialog > typed path
.rm_pick_file <- function(caption, ext = "mmdl", start_dir = getwd()) {
  f <- ""
  if (interactive()) {
    cat("\n>>", caption, "\n   A file-selection window is opening (check the taskbar if you don't see it)...\n")
    flush.console()
    f <- tryCatch({
      if (.rm_rstudio()) {
        r <- rstudioapi::selectFile(caption = caption, path = start_dir,
                                    filter = sprintf("Metamodel (*.%s)", ext), existing = TRUE)
        try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
        if (is.null(r)) "" else r
      } else if (.Platform$OS.type == "windows") {
        r <- utils::choose.files(caption = caption, multi = FALSE,
                                 filters = rbind(c(sprintf("Metamodel (*.%s)", ext), sprintf("*.%s", ext)),
                                                 c("All files (*.*)", "*.*")))
        if (length(r)) r[1] else ""
      } else ""
    }, error = function(e) "")
  }
  repeat {
    f <- gsub("^[\"']|[\"']$", "", trimws(f))
    if (nzchar(f) && file.exists(f)) {
      f <- normalizePath(f, winslash = "/"); cat("   selected:", f, "\n"); return(f)
    }
    if (nzchar(f)) cat("  -> file not found.\n") else cat("  -> no file selected.\n")
    f <- .rm_ask(paste(caption, "- type the full path"), allow_blank = TRUE)
  }
}

# MPI: same places the NLME engine / Phoenix use (Certara bundled MPI first)
.rm_mpi <- function() {
  if (.Platform$OS.type != "windows") return(nzchar(Sys.which("mpiexec")))
  cm <- Sys.getenv("PhoenixMSMPIDir"); mb <- Sys.getenv("MSMPI_BIN")
  (nzchar(cm) && file.exists(file.path(cm, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles(x86)", "C:/Program Files (x86)"), "Certara", "MPI", "mpiexec.exe")) ||
    nzchar(Sys.which("mpiexec")) ||
    (nzchar(mb) && file.exists(file.path(mb, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles", "C:/Program Files"), "Microsoft MPI", "Bin", "mpiexec.exe"))
}

# ----------------------------------------------------------------------------
# 1. Template of the generated R script (tokens @@...@@ are filled in)
# ----------------------------------------------------------------------------
.rm_template <- c(
"###############################################################################",
"#  @@SCRIPT@@",
"#  Generated by step4_run_mmdl.R on @@DATE@@",
"#  Runs  @@MMDL@@  (@@TYPE@@)  with Certara.RsNLME on @@CORES@@ core(s).",
"#",
"#  Re-run any time: click Source, or select all (Ctrl+A) and click Run.",
"#  No questions are asked. Results go to a NEW folder  fitmodel_@@STEM@@_NN",
"#  next to the .mmdl; a short summary is printed and saved there",
"#  (run_summary.txt). To change the cores, edit n_cores below.",
"###############################################################################",
"",
"## ---- settings (edit here if needed) -----------------------------------------",
"mmdl_file <- \"@@MMDL@@\"     # the .mmdl, in the same folder as this script",
"n_cores   <- @@CORES@@                # 1 = no parallelization; > 1 uses MPI",
"## ------------------------------------------------------------------------------",
"",
"if (!requireNamespace(\"Certara.RsNLME\", quietly = TRUE))",
"  stop(\"The R package Certara.RsNLME is not installed on this computer.\")",
"",
"# folder of this script: works with Source, select all + Run, and Rscript;",
"# falls back to the folder where the script was generated",
"run_dir <- local({",
"  p <- tryCatch(normalizePath(sys.frame(1)$ofile, winslash = \"/\"), error = function(e) \"\")",
"  if (!nzchar(p)) {",
"    a <- grep(\"^--file=\", commandArgs(FALSE), value = TRUE)",
"    if (length(a)) p <- normalizePath(sub(\"^--file=\", \"\", a[1]), winslash = \"/\")",
"  }",
"  if (!nzchar(p) && requireNamespace(\"rstudioapi\", quietly = TRUE) &&",
"      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE)))",
"    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) \"\")",
"  d <- if (nzchar(p)) dirname(p) else \"\"",
"  for (cand in c(d, getwd(), \"@@DIR@@\"))",
"    if (nzchar(cand) && file.exists(file.path(cand, mmdl_file))) return(normalizePath(cand, winslash = \"/\"))",
"  stop(\"Cannot find \", mmdl_file, \" - keep this script in the same folder as the .mmdl.\")",
"})",
"mmdl_path <- file.path(run_dir, mmdl_file)",
"stem      <- tools::file_path_sans_ext(mmdl_file)",
"",
"# host (cores): same json format Pirana uses; read by run_metamodel()",
"host_file <- file.path(run_dir, paste0(stem, \"_nlme_host.json\"))",
"writeLines(c(\"{\", '  \"profile_name\": \"local\",', '  \"hostname\": \"localhost\",',",
"             sprintf('  \"os\": \"%s\",', if (.Platform$OS.type == \"windows\") \"Windows\" else \"Linux\"),",
"             sprintf('  \"parallel_mode\": \"%s\",', if (n_cores > 1) \"LOCAL_MPI\" else \"None\"),",
"             sprintf('  \"cores_number\": \"%d\"', as.integer(n_cores)), \"}\"), host_file)",
"",
"cat(\"\\nRunning \", mmdl_file, \" (@@TYPE@@) with \", n_cores, \" core(s) ...\\n\", sep = \"\")",
"cat(\"Folder : \", run_dir, \"\\n\\n\", sep = \"\")",
"t0  <- Sys.time()",
"res <- Certara.RsNLME::run_metamodel(mmdlfile = mmdl_path, nlme_hostPath = host_file)",
"elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = \"mins\")), 2)",
"",
"# results folder = most recent fitmodel_<stem>_NN",
"dirs <- list.dirs(run_dir, recursive = FALSE)",
"dirs <- dirs[grepl(paste0(\"^fitmodel_\", stem, \"_[0-9]+$\"), basename(dirs))]",
"out_dir <- if (length(dirs)) dirs[which.max(file.info(dirs)$mtime)] else NA_character_",
"",
"summary_lines <- capture.output({",
"  cat(\"RUN SUMMARY -\", mmdl_file, \"(@@TYPE@@)\\n\")",
"  cat(\"Date    :\", format(Sys.time(), \"%Y-%m-%d %H:%M\"), \"  run time:\", elapsed, \"min\\n\")",
"  cat(\"Cores   :\", n_cores, \"\\n\")",
"  cat(\"Results :\", out_dir, \"\\n\\n\")",
"  if (is.na(out_dir)) {",
"    cat(\"No results folder found - check the messages above.\\n\")",
"  } else if (\"@@TYPE@@\" == \"Fitting\") {",
"    lg <- file.path(out_dir, \"nlme7engine.log\")",
"    if (file.exists(lg)) {",
"      l <- readLines(lg, warn = FALSE)",
"      cat(\"Convergence:\", if (any(grepl(\"Convergence achieved\", l))) \"ACHIEVED\" else \"NOT reported - check out.txt\", \"\\n\")",
"      rc <- grep(\"return code\", l, value = TRUE, ignore.case = TRUE)",
"      if (length(rc)) cat(trimws(tail(rc, 1)), \"\\n\")",
"    }",
"    f <- file.path(out_dir, \"Overall.csv\")",
"    if (file.exists(f)) {",
"      ov <- read.csv(f, check.names = FALSE)",
"      keep <- intersect(c(\"RetCode\", \"-2LL\", \"AIC\", \"BIC\", \"nParm\", \"nObs\", \"nSub\", \"EpsShrinkage\"), names(ov))",
"      cat(\"\\nObjective function:\\n\"); print(ov[, keep, drop = FALSE], row.names = FALSE)",
"    }",
"    f <- file.path(out_dir, \"theta.csv\")",
"    if (file.exists(f)) {",
"      th <- read.csv(f, check.names = FALSE)",
"      keep <- intersect(c(\"Parameter\", \"Estimate\", \"Stderr\", \"CV%\", \"2.5%CI\", \"97.5%CI\"), names(th))",
"      cat(\"\\nFixed effects (theta):\\n\"); print(th[, keep, drop = FALSE], row.names = FALSE)",
"    }",
"    f <- file.path(out_dir, \"omega.csv\")",
"    if (file.exists(f)) {",
"      # omega.csv = blocks 'Omega' (matrix), 'Correlation' (matrix), 'Shrinkage' (one row)",
"      om   <- read.csv(f, check.names = FALSE, colClasses = \"character\")",
"      etas <- setdiff(names(om), c(\"Scenario\", \"Label\"))",
"      i0   <- which(om$Label == \"Omega\")[1]",
"      if (length(etas) && !is.na(i0)) {",
"        blk <- om[seq(i0 + 1, length.out = length(etas)), , drop = FALSE]",
"        blk <- blk[blk$Label %in% etas, , drop = FALSE]",
"        v   <- vapply(seq_len(nrow(blk)), function(i)",
"                 suppressWarnings(as.numeric(blk[i, blk$Label[i]]))[1], numeric(1))",
"        tab <- data.frame(Eta = blk$Label, Variance = signif(v, 4),",
"                          CV_percent_if_exp = signif(100 * sqrt(exp(v) - 1), 3))",
"        sh  <- om[om$Label == \"Shrinkage\", , drop = FALSE]",
"        if (nrow(sh)) tab$Shrinkage_percent <- signif(100 * suppressWarnings(",
"          as.numeric(unlist(sh[1, tab$Eta]))), 3)",
"        cat(\"\\nRandom effects (omega diagonal; CV% assumes exponential IIV):\\n\")",
"        print(tab, row.names = FALSE)",
"      }",
"    }",
"  } else {",
"    st <- list.files(out_dir, pattern = \"^simtable|^simtbl\", ignore.case = TRUE)",
"    tb <- regmatches(readLines(mmdl_path, warn = FALSE), regexpr('file *= *\"[^\"]+\"', readLines(mmdl_path, warn = FALSE)))",
"    st <- unique(c(st, gsub('^file *= *\"|\"$', \"\", tb)))",
"    st <- st[file.exists(file.path(out_dir, st))]",
"    if (!length(st)) cat(\"No simulation table found in the results folder.\\n\")",
"    for (s in st) {",
"      x <- read.csv(file.path(out_dir, s), check.names = FALSE)",
"      cat(\"Simulation table:\", s, \" (\", nrow(x), \" rows x \", ncol(x), \" columns)\\n\", sep = \"\")",
"      print(utils::head(x, 5), row.names = FALSE); cat(\"\\n\")",
"    }",
"  }",
"})",
"cat(\"\\n\", paste(summary_lines, collapse = \"\\n\"), \"\\n\", sep = \"\")",
"if (!is.na(out_dir)) {",
"  writeLines(summary_lines, file.path(out_dir, \"run_summary.txt\"))",
"  cat(\"\\nSummary saved: \", file.path(out_dir, \"run_summary.txt\"), \"\\n\", sep = \"\")",
"}"
)

# ----------------------------------------------------------------------------
# 2. Main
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

run_mmdl <- function() {
  .ensure_pkgs(c("rstudioapi", "Certara.RsNLME"))
  .rm_hr("STEP 4 - RUN A METAMODEL (.mmdl)  -  Pirana or R (RsNLME)")

  # --- Q1: the .mmdl ---------------------------------------------------------
  mmdl_path <- .rm_pick_file("Select the metamodel (.mmdl) to run")
  mm   <- readLines(mmdl_path, warn = FALSE)
  sim  <- any(grepl("^\\s*##\\s*SIMARGS", mm, ignore.case = TRUE))
  type <- if (sim) "Simulation" else "Fitting"
  dir  <- dirname(mmdl_path); name <- basename(mmdl_path)
  stem <- tools::file_path_sans_ext(name)
  data_line <- grep("^\\s*##\\s*DATA", mm, value = TRUE, ignore.case = TRUE)
  json <- file.path(dir, paste0(stem, "_nlme_host.json"))
  cores_def <- 1L
  if (file.exists(json)) {
    cn <- regmatches(paste(readLines(json, warn = FALSE), collapse = " "),
                     regexpr('"cores_number"\\s*:\\s*"?[0-9]+', paste(readLines(json, warn = FALSE), collapse = " ")))
    if (length(cn)) cores_def <- as.integer(sub('.*[^0-9]([0-9]+)$', "\\1", cn))
  }
  cat("\n  Metamodel :", name, "\n  Type      :", type,
      if (sim) "(##SIMARGS found)" else "(no ##SIMARGS -> fit)", "\n",
      " Dataset   :", if (length(data_line)) trimws(sub("^\\s*##\\s*DATA\\s*", "", data_line[1], ignore.case = TRUE)) else "?", "\n",
      " Cores     :", cores_def, if (file.exists(json)) paste0("(from ", basename(json), ")") else "(default)", "\n")

  # --- Q2: Pirana or R ---------------------------------------------------------
  how <- .rm_choice("How do you want to run it?",
                    c("With R (RsNLME): generate an R script and run it",
                      "With Pirana"), 1L)
  if (how == 2L) {
    .rm_hr("RUN WITH PIRANA")
    cat("  1. Open Pirana and go to the folder:\n       ", dir, "\n",
        " 2. Select  ", name, "  and run it as an NLME metamodel.\n",
        " 3. Cores: Pirana uses its own NLME host profile (Settings > NLME hosts),\n",
        "    not the .mmdl. For ", cores_def, " core(s) set: parallel_mode = MPI, cores_number = ",
        cores_def, ".\n",
        " 4. Results appear in a new sub-folder of that folder.\n",
        "\n  Nothing else to do in R for now - stopping here.\n", sep = "")
    return(invisible(list(mode = "pirana", mmdl = mmdl_path)))
  }

  # --- Q3: cores -----------------------------------------------------------------
  .rm_hr("NUMBER OF CORES")
  n_avail <- tryCatch(parallel::detectCores(), error = function(e) NA)
  cat("Cores on this computer:", if (is.na(n_avail)) "unknown" else n_avail,
      "  |  1 = no parallelization, > 1 = MPI\n")
  n <- .rm_number("Number of cores to use", cores_def)
  if (!is.na(n_avail) && n > n_avail) { cat("  -> only", n_avail, "available; using", n_avail, "\n"); n <- n_avail }
  if (n > 1) {
    if (.rm_mpi()) cat("  MPI found - the run will use", n, "cores.\n") else {
      cat("  WARNING: MPI (mpiexec) was not found (neither Certara's bundled MPI -\n",
          "  variable PhoenixMSMPIDir - nor Microsoft MPI).\n", sep = "")
      if (!.rm_yn(paste("  Keep", n, "cores anyway?"), TRUE)) n <- 1L
    }
  }

  # --- Q4: script name -----------------------------------------------------------------
  .rm_hr("GENERATE THE R SCRIPT")
  sname <- .rm_ask("File name of the R script (written next to the .mmdl)", paste0(stem, "_run_rsnlme.R"))
  if (!grepl("\\.R$", sname, ignore.case = TRUE)) sname <- paste0(sname, ".R")
  spath <- file.path(dir, sname)
  if (file.exists(spath) && !.rm_yn(paste0("  '", sname, "' exists. Overwrite?"), TRUE))
    stop("Stopped: script not overwritten.", call. = FALSE)

  txt <- .rm_template
  rep <- c("@@SCRIPT@@" = sname, "@@DATE@@" = format(Sys.time(), "%Y-%m-%d %H:%M"),
           "@@MMDL@@" = name, "@@TYPE@@" = type, "@@CORES@@" = as.character(n),
           "@@STEM@@" = stem, "@@DIR@@" = dir)
  for (k in names(rep)) txt <- gsub(k, rep[[k]], txt, fixed = TRUE)
  writeLines(txt, spath)
  ok <- tryCatch({ parse(spath); TRUE }, error = function(e) { cat("  PARSE ERROR:", conditionMessage(e), "\n"); FALSE })
  cat("  Written:", spath, if (ok) "(checked: valid R)" else "", "\n")
  cat("  Re-run it later with Source (or Ctrl+A + Run) - it asks no questions.\n")
  if (.rm_rstudio()) try(rstudioapi::navigateToFile(spath), silent = TRUE)

  # --- Q5: run now -----------------------------------------------------------------------
  if (!ok || !.rm_yn(paste0("\nRun it now with RsNLME (", n, " core(s))?"), TRUE)) {
    cat("\n  Not run. Open ", sname, " and click Source when you are ready.\n", sep = "")
    return(invisible(list(mode = "r", script = spath, run = FALSE)))
  }
  if (!requireNamespace("Certara.RsNLME", quietly = TRUE))
    stop("Certara.RsNLME is not installed - the script was written but cannot run here.", call. = FALSE)
  .rm_hr(paste("RUNNING", name, "WITH RsNLME"))
  env <- new.env()
  sys.source(spath, envir = env, keep.source = FALSE, chdir = TRUE)
  invisible(list(mode = "r", script = spath, run = TRUE, results_dir = env$out_dir))
}

# KEEP THIS AS THE LAST LINE OF THE FILE: with "select all + Run" any code
# after it would be read as answers to the questions.
if (sys.nframe() == 0L || interactive()) run_mmdl_result <- run_mmdl()
#<<< QC whole file
