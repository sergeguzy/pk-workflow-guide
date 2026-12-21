###############################################################################################
#  QC STEP 22 - Stand-alone: GOF and VPC of an existing fit
#
#  Does:      Goodness-of-fit plots and VPC of any fit folder.
#  Input:     A fit folder
#  Output:    diagnostics_<name>_NN/
#  Check:     Settings at the top of the script: replicates, seed, percentiles
#
#  Source:    05_gof_vpc/step5_gof_vpc.R (copied word for word; do not edit here)
#
#  Functions: .dg_read, .dg_ask, .dg_yn, .dg_choice, .dg_multi, .dg_hr, .dg_rstudio,
#             .dg_is_fit_dir, .dg_open_dir_window, .dg_find_fit_dirs, .dg_pick_fit_dir,
#             .dg_mpi, .dg_safe, .dg_stem, .dg_gof, .dg_load_fit, .dg_cat_covariates,
#             .dg_cores, .dg_vpc_stats, .dg_vpc_one, .dg_vpc, .ensure_pkgs, run_gof_vpc
###############################################################################################

#>>> QC whole file
###############################################################################
#  step5_gof_vpc.R  -  STEP 5: GOODNESS-OF-FIT plots + VPC (regular) of a fit
#
#  Generic and interactive. Works from any folder on any laptop, for any PK
#  model with a continuous response (one or several observe() statements).
#  Runs on its own: it only needs a FIT OUTPUT FOLDER (made by step 4, by
#  run_metamodel(), or by Pirana).
#
#  How to run (RStudio): click "Source" (Ctrl+Shift+S), OR select ALL the
#  code (Ctrl+A) and click "Run" (Ctrl+Enter). Answer in the Console.
#
#  Questions asked, in order:
#    1. Do you want GOF plots?                            (default: Yes)
#    2. Do you want a VPC?                                (default: Yes)
#    3. Select the FIT OUTPUT FOLDER (fitmodel_<name>_NN). Everything is taken
#       from that folder:
#         - GOF: residuals.csv (DV, PRED, IPRED, CWRES, IWRES, time, TAD)
#         - VPC: the fitted model + its dataset (the .rds saved with the fit;
#           if missing, the .mmdl next to the folder) and the FINAL estimates:
#           fixed effects (thetas), random effects (omegas), residual error
#           (sigma) -> written into the model used for the VPC
#    4. (VPC) Do you want to stratify the VPC?            (default: No)
#    5. (VPC) Which covariate(s)? = the CATEGORICAL covariates declared in the
#       model, covariate(X()) in the .mdl / .mmdl (up to 3, e.g. 1 or 1,2)
#
#  Results go to a NEW folder  diagnostics_<name>_NN  next to the fit folder:
#    GOF/  GOF_<obs>_*.png (one per plot), GOF_<obs>_panel.png, GOF_all.pdf
#    VPC/  <name>_final_estimates.mdl  (model with the final estimates)
#          VPC_<obs>.png, VPC_<obs>_log.png, vpc_stats_<obs>.csv,
#          predcheck0.csv / predout.csv (raw observed / simulated tables)
#    diagnostics_summary.txt
#
#  Needs: ggplot2 (GOF);  Certara.RsNLME (+ NLME engine), tidyvpc (VPC).
###############################################################################

# ----------------------------------------------------------------------------
# Settings you may change (defaults are fine for a first look)
# ----------------------------------------------------------------------------
VPC_REPLICATES <- 200     # number of simulated replicates of the study
VPC_SEED       <- 1234    # random seed (same seed = same VPC)
VPC_PI         <- c(0.05, 0.50, 0.95)   # percentiles shown (5th, median, 95th)
VPC_MAX_BINS   <- 10      # maximum number of time bins per VPC panel

# ----------------------------------------------------------------------------
# 0. Console helpers (interactive R, RStudio Source / Run, Rscript)
# ----------------------------------------------------------------------------
.dg_stdin <- NULL
.dg_read <- function(prompt) {
  if (interactive()) return(readline(prompt))
  if (is.null(.dg_stdin)) .dg_stdin <<- file("stdin", open = "r")
  cat(prompt)
  x <- readLines(.dg_stdin, n = 1L, warn = FALSE)
  if (!length(x)) stop("No more input (stdin closed).", call. = FALSE)
  cat(x, "\n"); x
}
.dg_ask <- function(q, default = "", allow_blank = FALSE) {
  repeat {
    a <- trimws(.dg_read(paste0(q, if (nzchar(default)) paste0(" [", default, "]") else "", ": ")))
    if (nzchar(a)) return(a)
    if (nzchar(default)) return(default)
    if (allow_blank) return("")
    cat("  -> a value is required.\n")
  }
}
.dg_yn <- function(q, default = TRUE) {
  repeat {
    a <- tolower(trimws(.dg_read(paste0(q, if (default) " [Y/n]: " else " [y/N]: "))))
    if (!nzchar(a)) return(default)
    if (a %in% c("y", "yes")) return(TRUE)
    if (a %in% c("n", "no"))  return(FALSE)
    cat("  -> please answer y or n.\n")
  }
}
.dg_choice <- function(q, choices, default = 1L) {
  cat("\n", q, "\n", sep = "")
  for (i in seq_along(choices))
    cat(sprintf("  %d) %s%s\n", i, choices[i], if (i == default) "   (default)" else ""))
  repeat {
    a <- trimws(.dg_read(sprintf("Choice [%d]: ", default)))
    if (!nzchar(a)) return(default)
    if (grepl("^[0-9]+$", a) && as.integer(a) %in% seq_along(choices)) return(as.integer(a))
    cat("  -> invalid choice.\n")
  }
}
# several choices, e.g. "1" or "1,3" (max n)
.dg_multi <- function(q, choices, max_n = 3L) {
  cat("\n", q, "\n", sep = "")
  for (i in seq_along(choices)) cat(sprintf("  %d) %s\n", i, choices[i]))
  repeat {
    a <- trimws(.dg_read(sprintf("Number(s), comma-separated (max %d) [1]: ", max_n)))
    if (!nzchar(a)) a <- "1"
    k <- suppressWarnings(as.integer(trimws(strsplit(a, "[,; ]+")[[1]])))
    if (length(k) && !anyNA(k) && all(k %in% seq_along(choices)) && length(unique(k)) <= max_n) return(unique(k))
    cat("  -> invalid choice.\n")
  }
}
.dg_hr <- function(t) cat("\n", strrep("=", 78), "\n  ", t, "\n", strrep("=", 78), "\n", sep = "")
.dg_rstudio <- function()
  requireNamespace("rstudioapi", quietly = TRUE) &&
    isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))

# a folder is a fit output folder if it has the NLME result files
# (a simulation folder has no residuals.csv, so it is not offered)
.dg_is_fit_dir <- function(d)
  dir.exists(d) && file.exists(file.path(d, "residuals.csv"))

# folder picker: RStudio dialog (always in front) > Windows dialog > typed path
.dg_open_dir_window <- function(caption, start_dir) {
  if (!interactive()) return("")
  cat("\n>>", caption, "\n   A folder-selection window is opening (check the taskbar if you don't see it)...\n")
  flush.console()
  tryCatch({
    if (.dg_rstudio()) {
      r <- rstudioapi::selectDirectory(caption = caption, label = "Select", path = start_dir)
      try(rstudioapi::executeCommand("activateConsole", quiet = TRUE), silent = TRUE)
      if (is.null(r)) "" else r
    } else if (.Platform$OS.type == "windows") {
      r <- utils::choose.dir(default = start_dir, caption = caption)
      if (is.na(r)) "" else r
    } else ""
  }, error = function(e) { cat("   (window could not open:", conditionMessage(e), ")\n"); "" })
}

# fit output folders inside d (down to 2 levels), newest first
.dg_find_fit_dirs <- function(d) {
  l1 <- list.dirs(d, recursive = FALSE)
  l2 <- unlist(lapply(l1, list.dirs, recursive = FALSE), use.names = FALSE)
  cand <- c(l1, l2)
  cand <- cand[vapply(cand, .dg_is_fit_dir, logical(1))]
  cand[order(file.info(cand)$mtime, decreasing = TRUE)]
}

.dg_pick_fit_dir <- function(start_dir = getwd()) {
  caption <- "Select the FIT OUTPUT folder (fitmodel_<name>_NN)"
  d <- .dg_open_dir_window(caption, start_dir)
  repeat {
    d <- gsub("^[\"']|[\"']$", "", trimws(d))
    if (nzchar(d) && dir.exists(d)) {
      d <- normalizePath(d, winslash = "/")
      cat("   folder returned:", d, "\n")
      if (.dg_is_fit_dir(d)) return(d)
      # a parent folder was picked: offer the fit folders inside it
      subs <- .dg_find_fit_dirs(d)
      if (length(subs)) {
        lab <- substring(subs, nchar(d) + 2L)
        k <- .dg_choice("Fit output folders found inside it (newest first):", lab, 1L)
        cat("   selected:", subs[k], "\n"); return(subs[k])
      }
      cat("  -> no fit results in this folder or below (residuals.csv).\n")
      start_dir <- d
    } else if (nzchar(d)) cat("  -> folder not found:", d, "\n") else cat("  -> no folder selected.\n")
    k <- .dg_choice("How do you want to give the fit output folder?",
                    c("Open the folder-selection window again", "Type / paste the full path"), 1L)
    d <- if (k == 1L) .dg_open_dir_window(caption, start_dir) else
      .dg_ask(paste(caption, "- full path"), allow_blank = TRUE)
  }
}

# MPI: same places the NLME engine / Phoenix use (Certara bundled MPI first)
.dg_mpi <- function() {
  if (.Platform$OS.type != "windows") return(nzchar(Sys.which("mpiexec")))
  cm <- Sys.getenv("PhoenixMSMPIDir"); mb <- Sys.getenv("MSMPI_BIN")
  (nzchar(cm) && file.exists(file.path(cm, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles(x86)", "C:/Program Files (x86)"), "Certara", "MPI", "mpiexec.exe")) ||
    nzchar(Sys.which("mpiexec")) ||
    (nzchar(mb) && file.exists(file.path(mb, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles", "C:/Program Files"), "Microsoft MPI", "Bin", "mpiexec.exe"))
}
.dg_safe <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
.dg_stem <- function(fit_dir) {
  s <- sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(fit_dir)))
  if (nzchar(s)) s else "model"
}

# ----------------------------------------------------------------------------
# 1. GOF plots from residuals.csv (one set per observed variable)
# ----------------------------------------------------------------------------
.dg_gof <- function(fit_dir, gof_dir) {
  f <- file.path(fit_dir, "residuals.csv")
  if (!file.exists(f)) { cat("   residuals.csv not found in the fit folder -> no GOF.\n"); return(NULL) }
  r <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  num <- function(v) suppressWarnings(as.numeric(v))
  for (cc in intersect(c("IVAR", "TAD", "PRED", "IPRED", "DV", "CWRES", "IWRES"), names(r))) r[[cc]] <- num(r[[cc]])
  if (!"ObsName" %in% names(r)) r$ObsName <- "Obs"
  if (!"IVAR" %in% names(r) && "TIME" %in% names(r)) r$IVAR <- num(r$TIME)
  dir.create(gof_dir, showWarnings = FALSE, recursive = TRUE)
  gg <- ggplot2::ggplot; A <- ggplot2::aes
  th <- ggplot2::theme_bw(base_size = 11)
  pts <- function() ggplot2::geom_point(alpha = 0.35, size = 1.2, colour = "grey25")
  smo <- function() ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.9)
  plots_all <- list(); info <- character(0)
  for (o in unique(r$ObsName)) {
    d <- r[r$ObsName == o & is.finite(r$DV), , drop = FALSE]
    if (!nrow(d)) next
    P <- list()
    has <- function(...) all(c(...) %in% names(d)) && all(vapply(c(...), function(v) any(is.finite(d[[v]])), logical(1)))
    dvp <- function(dd, xv, ttl) gg(dd, A(.data[[xv]], DV)) + pts() +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "blue", linewidth = 0.8) + smo() + th +
      ggplot2::labs(title = paste(o, ":", ttl), x = xv, y = paste("Observed", o))
    if (has("PRED"))  P$DV_vs_PRED  <- dvp(d, "PRED",  "observed vs population prediction")
    if (has("IPRED")) P$DV_vs_IPRED <- dvp(d, "IPRED", "observed vs individual prediction")
    pos <- d$DV > 0 & ((!"PRED" %in% names(d)) | d$PRED > 0) & ((!"IPRED" %in% names(d)) | d$IPRED > 0)
    dl <- d[which(pos), , drop = FALSE]
    if (nrow(dl) > 5 && has("PRED")) P$DV_vs_PRED_log <- dvp(dl, "PRED", "observed vs PRED (log-log)") +
        ggplot2::scale_x_log10() + ggplot2::scale_y_log10()
    if (nrow(dl) > 5 && has("IPRED")) P$DV_vs_IPRED_log <- dvp(dl, "IPRED", "observed vs IPRED (log-log)") +
        ggplot2::scale_x_log10() + ggplot2::scale_y_log10()
    hl <- function() list(ggplot2::geom_hline(yintercept = 0, colour = "blue", linewidth = 0.8),
                          ggplot2::geom_hline(yintercept = c(-2, 2), colour = "blue", linetype = "dashed"))
    if (has("CWRES", "PRED")) P$CWRES_vs_PRED <- gg(d, A(PRED, CWRES)) + pts() + hl() + smo() + th +
        ggplot2::labs(title = paste(o, ": CWRES vs PRED"), x = "PRED", y = "CWRES")
    if (has("CWRES", "IVAR")) P$CWRES_vs_TIME <- gg(d, A(IVAR, CWRES)) + pts() + hl() + smo() + th +
        ggplot2::labs(title = paste(o, ": CWRES vs time"), x = "Time", y = "CWRES")
    if (has("CWRES", "TAD")) P$CWRES_vs_TAD <- gg(d, A(TAD, CWRES)) + pts() + hl() + smo() + th +
        ggplot2::labs(title = paste(o, ": CWRES vs time after dose"), x = "Time after dose", y = "CWRES")
    if (has("IWRES", "IPRED")) P$absIWRES_vs_IPRED <- gg(d, A(IPRED, abs(IWRES))) + pts() + smo() + th +
        ggplot2::labs(title = paste(o, ": |IWRES| vs IPRED"), x = "IPRED", y = "|IWRES|")
    if (has("CWRES")) P$QQ_CWRES <- gg(d, A(sample = CWRES)) + ggplot2::stat_qq(alpha = 0.35, size = 1.2) +
        ggplot2::stat_qq_line(colour = "blue", linewidth = 0.8) + th +
        ggplot2::labs(title = paste(o, ": QQ plot of CWRES"), x = "Theoretical N(0,1)", y = "CWRES")
    so <- .dg_safe(o)
    for (n in names(P))
      suppressWarnings(ggplot2::ggsave(file.path(gof_dir, sprintf("GOF_%s_%s.png", so, n)), P[[n]], width = 7, height = 6, dpi = 150))
    main <- intersect(c("DV_vs_PRED", "DV_vs_IPRED", "CWRES_vs_PRED", "CWRES_vs_TIME", "absIWRES_vs_IPRED", "QQ_CWRES"), names(P))
    if (length(main) && requireNamespace("gridExtra", quietly = TRUE)) {
      g <- suppressWarnings(gridExtra::arrangeGrob(grobs = P[main], ncol = 3))
      ggplot2::ggsave(file.path(gof_dir, sprintf("GOF_%s_panel.png", so)), g, width = 16, height = 10, dpi = 120)
    }
    cw <- if ("CWRES" %in% names(d)) d$CWRES[is.finite(d$CWRES)] else numeric(0)
    info <- c(info, sprintf("   %s: %d observations, %d plots%s", o, nrow(d), length(P),
                            if (length(cw)) sprintf("; CWRES mean %.2f, SD %.2f, |CWRES|>4: %d", mean(cw), stats::sd(cw), sum(abs(cw) > 4)) else ""))
    plots_all <- c(plots_all, stats::setNames(P, paste(o, names(P))))
  }
  if (length(plots_all)) {
    grDevices::pdf(file.path(gof_dir, "GOF_all.pdf"), width = 8, height = 7)
    for (p in plots_all) suppressWarnings(print(p))
    grDevices::dev.off()
  }
  list(plots = plots_all, info = info)
}

# ----------------------------------------------------------------------------
# 2. VPC: fitted model + final estimates from the fit folder
# ----------------------------------------------------------------------------
.dg_load_fit <- function(fit_dir) {
  rds <- list.files(fit_dir, "\\.rds$", full.names = TRUE)
  rds <- rds[order(file.info(rds)$mtime, decreasing = TRUE)]
  for (f in rds) {
    x <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.list(x) && isS4(x$model) && methods::is(x$model, "NlmePmlModel")) {
      cat("   fitted model + dataset read from:", basename(f), "\n")
      return(list(model = x$model, params = if (methods::is(x$params, "NlmeEngineExtraParams")) x$params else NULL))
    }
  }
  # no .rds: rebuild from the .mmdl that made the fit (usually next to the fit folder)
  cat("   no fit .rds in the folder -> using the .mmdl that made the fit.\n")
  cand <- file.path(dirname(fit_dir), paste0(.dg_stem(fit_dir), ".mmdl"))
  mm <- if (file.exists(cand)) cand else {
    m2 <- list.files(dirname(fit_dir), "\\.mmdl$", full.names = TRUE)
    if (length(m2) == 1L) m2 else ""
  }
  if (!nzchar(mm)) {
    cat("   Select the .mmdl used for this fit.\n")
    mm <- if (.dg_rstudio()) tryCatch(rstudioapi::selectFile("Select the .mmdl used for this fit",
                 path = dirname(fit_dir), filter = "Metamodel (*.mmdl)"), error = function(e) NULL) else NULL
    if (is.null(mm) || !nzchar(mm)) mm <- .dg_ask("Full path of the .mmdl")
  }
  mm <- normalizePath(gsub("^[\"']|[\"']$", "", mm), winslash = "/", mustWork = TRUE)
  cat("   .mmdl:", mm, "\n")
  r <- Certara.RsNLME::read_mmdl(mm, directoryToRun = file.path(tempdir(), "vpc_read_mmdl"))
  list(model = r$model, params = r$params)
}

# categorical covariates declared in the model:  covariate(X())
.dg_cat_covariates <- function(model) {
  cl <- model@covariateList
  empty <- data.frame(name = character(0), column = character(0), levels = character(0))
  if (!length(cl)) return(empty)
  is_cat <- vapply(cl, function(cv) isTRUE(as.integer(cv@type) == 2L), logical(1))
  if (!any(is_cat)) return(empty)
  nm <- vapply(cl[is_cat], function(cv) cv@name, character(1))
  mp <- model@columnMapping@mapping
  col <- vapply(nm, function(n) if (!is.null(mp[[n]])) unname(mp[[n]]@columnName)[1] else n, character(1))
  dat <- model@inputData
  lev <- vapply(col, function(cc) {
    if (!cc %in% names(dat)) return("")
    u <- sort(unique(dat[[cc]][!is.na(dat[[cc]])]))
    paste0(length(u), " levels: ", paste(utils::head(u, 8), collapse = ", "), if (length(u) > 8) ", ..." else "")
  }, character(1))
  data.frame(name = nm, column = col, levels = lev, stringsAsFactors = FALSE)
}

# cores: from <name>_nlme_host.json next to the fit folder (made in step 3/4)
.dg_cores <- function(fit_dir) {
  js <- c(file.path(dirname(fit_dir), paste0(.dg_stem(fit_dir), "_nlme_host.json")),
          list.files(dirname(fit_dir), "_nlme_host\\.json$", full.names = TRUE))
  js <- js[file.exists(js)]
  n <- 1L
  if (length(js)) {
    txt <- paste(readLines(js[1], warn = FALSE), collapse = " ")
    m <- regmatches(txt, regexpr("\"cores_number\"\\s*:\\s*\"?[0-9]+", txt))
    if (length(m)) n <- as.integer(sub(".*?([0-9]+)$", "\\1", m))
  }
  n <- max(1L, min(n, parallel::detectCores(logical = TRUE)))
  if (n > 1L && !.dg_mpi()) { cat("   MPI not found -> VPC runs on 1 core.\n"); n <- 1L }
  n
}

# VPC statistics for one subset (one stratum) with tidyvpc
.dg_vpc_stats <- function(obs, sim) {
  ut <- length(unique(obs$IVAR))
  if (ut < 2L) return(NULL)
  nb <- max(2L, min(VPC_MAX_BINS, ut))
  build <- function(bin) {
    v <- tidyvpc::observed(obs, x = IVAR, yobs = DV)
    v <- tidyvpc::simulated(v, sim, ysim = DV)
    v <- suppressWarnings(tidyvpc::binning(v, bin = bin, nbins = nb))
    as.data.frame(tidyvpc::vpcstats(v, qpred = VPC_PI)$stats)
  }
  tryCatch(build("jenks"), error = function(e) tryCatch(build("ntile"), error = function(e2) NULL))
}

# one VPC (per observed variable); strata are handled one by one
.dg_vpc_one <- function(obs, sim, obs_name, strat_names, out_dir) {
  nob <- nrow(obs)
  if (!nob) return(NULL)
  if (nrow(sim) %% nob != 0)
    stop("Simulated rows (", nrow(sim), ") are not a multiple of observed rows (", nob, ") for ", obs_name, call. = FALSE)
  ns <- length(strat_names)
  lab <- function(d, prefix) {
    if (!ns) return(rep("All", nrow(d)))
    parts <- lapply(seq_len(ns), function(j) paste0(strat_names[j], " = ", d[[paste0(prefix, j)]]))
    do.call(paste, c(parts, sep = ", "))
  }
  obs$.strata <- lab(obs, "Strat"); sim$.strata <- lab(sim, "STRAT")
  # keep the natural order of the strata values
  ord <- if (ns) do.call(order, lapply(seq_len(ns), function(j) obs[[paste0("Strat", j)]])) else seq_len(nob)
  lev <- unique(obs$.strata[ord])
  st_all <- list(); skipped <- character(0)
  for (s in lev) {
    st <- .dg_vpc_stats(obs[obs$.strata == s, , drop = FALSE], sim[sim$.strata == s, , drop = FALSE])
    if (is.null(st)) { skipped <- c(skipped, s); next }
    st$.strata <- s; st_all[[s]] <- st
  }
  if (!length(st_all)) { cat("   no VPC possible for", obs_name, "(too few distinct times).\n"); return(NULL) }
  st <- do.call(rbind, st_all); st$.strata <- factor(st$.strata, levels = lev)
  obs$.strata <- factor(obs$.strata, levels = lev)
  qn <- paste0(VPC_PI * 100, "%"); names(qn) <- paste0("q", VPC_PI)
  st$Percentile <- factor(qn[as.character(st$qname)], levels = qn)
  cols <- stats::setNames(rep("red", length(qn)), qn); cols[qn == "50%"] <- "blue"
  ltys <- stats::setNames(rep("dashed", length(qn)), qn); ltys[qn == "50%"] <- "solid"
  ttl <- paste0("VPC  ", obs_name, if (ns) paste0("  -  stratified by ", paste(strat_names, collapse = " + ")) else "",
                "   (", VPC_REPLICATES, " replicates)")
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = obs, ggplot2::aes(IVAR, DV), alpha = 0.25, size = 0.9, colour = "grey30") +
    ggplot2::geom_ribbon(data = st, ggplot2::aes(x = xbin, ymin = lo, ymax = hi, fill = Percentile, group = Percentile), alpha = 0.18) +
    ggplot2::geom_line(data = st, ggplot2::aes(xbin, md, colour = Percentile, group = Percentile), linewidth = 0.7) +
    ggplot2::geom_line(data = st, ggplot2::aes(xbin, y, linetype = Percentile, group = Percentile), colour = "black", linewidth = 0.9) +
    ggplot2::scale_fill_manual(values = cols, name = "Simulated: median (line), 95% CI (band)") +
    ggplot2::scale_colour_manual(values = cols, name = "Simulated: median (line), 95% CI (band)") +
    ggplot2::scale_linetype_manual(values = ltys, name = "Observed percentiles (black)") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "top") +
    ggplot2::labs(title = ttl, x = "Time", y = obs_name)
  if (ns) p <- p + ggplot2::facet_wrap(~.strata, scales = "free")
  nf <- length(st_all); w <- if (nf > 1) min(18, 4 + 3.2 * ceiling(sqrt(nf))) else 10; h <- if (nf > 1) min(14, 3 + 2.8 * ceiling(nf / ceiling(sqrt(nf)))) else 7
  so <- .dg_safe(obs_name)
  ggplot2::ggsave(file.path(out_dir, paste0("VPC_", so, ".png")), p, width = w, height = h, dpi = 130)
  p_log <- NULL
  if (any(obs$DV > 0, na.rm = TRUE)) {
    p_log <- p + ggplot2::scale_y_log10() + ggplot2::ggtitle(paste(ttl, "- log scale"))
    suppressWarnings(ggplot2::ggsave(file.path(out_dir, paste0("VPC_", so, "_log.png")), p_log, width = w, height = h, dpi = 130))
  }
  out <- st; names(out)[names(out) == ".strata"] <- "strata"; out$Percentile <- NULL
  utils::write.csv(out, file.path(out_dir, paste0("vpc_stats_", so, ".csv")), row.names = FALSE)
  inside <- with(st, !is.na(y) & y >= lo & y <= hi)
  chk <- tapply(inside, st$Percentile, function(z) round(100 * mean(z), 0))
  list(p_lin = p, p_log = p_log, check = chk, n_strata = nf, skipped = skipped)
}

.dg_vpc <- function(fit_dir, vpc_dir, stem) {
  .dg_hr("VPC - reading the fit: model, dataset, final estimates")
  fit <- .dg_load_fit(fit_dir)
  model <- fit$model
  model@modelInfo@workingDir <- fit_dir          # final estimates are read from this folder
  # accept ALL final estimates (thetas, omegas, sigma) into a copy of the model
  vmodel <- Certara.RsNLME::copyModel(model, acceptAllEffects = TRUE,
                                      modelName = basename(vpc_dir), workingDir = vpc_dir)
  vpc_dir <- normalizePath(vmodel@modelInfo@workingDir, winslash = "/", mustWork = FALSE)
  dir.create(vpc_dir, showWarnings = FALSE, recursive = TRUE)
  stm <- unlist(vmodel@statements)
  writeLines(stm, file.path(vpc_dir, paste0(stem, "_final_estimates.mdl")))
  key <- trimws(grep("^\\s*(fixef|ranef|error)\\s*\\(", stm, value = TRUE))
  cat("\nFinal estimates now in the model (VPC/", stem, "_final_estimates.mdl):\n", sep = "")
  cat(paste0("   ", key), sep = "\n")

  # ---- stratification -------------------------------------------------------
  cats <- .dg_cat_covariates(vmodel)
  strat <- character(0)
  if (!nrow(cats)) {
    cat("\nNo categorical covariate in the model -> VPC without stratification.\n",
        "  (to stratify, declare it in the .mdl as covariate(X()) and map it in the .mmdl)\n", sep = "")
  } else {
    cat("\nCategorical covariates in the model:", paste(cats$name, collapse = ", "), "\n")
    if (.dg_yn("Do you want to stratify the VPC?", FALSE)) {
      k <- if (nrow(cats) == 1L) { cat("   -> stratified by", cats$name, "\n"); 1L } else
        .dg_multi("Stratify by which covariate(s)?",
                  sprintf("%s   (column %s, %s)", cats$name, cats$column, cats$levels), 3L)
      strat <- cats$name[k]
    }
  }

  # ---- run ------------------------------------------------------------------
  n_cores <- .dg_cores(fit_dir)
  .dg_hr(sprintf("Running the VPC: %d replicates, seed %d, %d core(s)%s", VPC_REPLICATES, VPC_SEED, n_cores,
                 if (length(strat)) paste0(", stratified by ", paste(strat, collapse = " + ")) else ""))
  host <- Certara.RsNLME::hostParams(parallelMethod = if (n_cores > 1L) "LOCAL_MPI" else "None",
                                     hostName = "local", numCores = n_cores, sharedDirectory = vpc_dir)
  vp_args <- list(numReplicates = VPC_REPLICATES, seed = VPC_SEED, outputPRED = TRUE)
  if (length(strat)) vp_args$stratifyColumns <- strat
  vparams <- do.call(Certara.RsNLME::NlmeVpcParams, vp_args)
  job <- if (is.null(fit$params))
    Certara.RsNLME::vpcmodel(vmodel, vpcParams = vparams, hostPlatform = host) else
    Certara.RsNLME::vpcmodel(vmodel, vpcParams = vparams, params = fit$params, hostPlatform = host)
  if (is.null(job$predcheck0) || is.null(job$predout))
    stop("The VPC run produced no predcheck0/predout tables - see the files in ", vpc_dir, call. = FALSE)

  obs_all <- as.data.frame(job$predcheck0); sim_all <- as.data.frame(job$predout)
  res <- list()
  for (o in unique(obs_all$ObsName)) {
    cat("\nVPC plot for", o, "...\n")
    r <- .dg_vpc_one(obs_all[obs_all$ObsName == o, , drop = FALSE],
                     sim_all[sim_all$OBSNAME == o, , drop = FALSE], o, strat, vpc_dir)
    if (!is.null(r)) res[[o]] <- r
  }
  info <- c(paste("   Replicates/seed:", VPC_REPLICATES, "/", VPC_SEED, "  cores:", n_cores),
            paste("   Stratification: ", if (length(strat)) paste(strat, collapse = " + ") else "none"),
            "   Final estimates used:", paste0("      ", key),
            "   Observed percentile inside the simulated 95% CI (% of bins):")
  for (o in names(res)) {
    ck <- res[[o]]$check
    info <- c(info, paste0("      ", o, " (", res[[o]]$n_strata, " panel(s)): ",
                           paste(names(ck), paste0(ck, "%"), sep = " ", collapse = " | ")))
    if (length(res[[o]]$skipped))
      info <- c(info, paste0("      skipped (fewer than 2 distinct times): ", paste(res[[o]]$skipped, collapse = "; ")))
  }
  list(res = res, info = info, dir = vpc_dir, strat = strat, job = job)
}

# ----------------------------------------------------------------------------
# 3. Main: run_gof_vpc()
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

run_gof_vpc <- function() {
  .ensure_pkgs(c("rstudioapi", "ggplot2", "gridExtra", "tidyvpc", "Certara.RsNLME"))
  .dg_hr("STEP 5 - GOODNESS-OF-FIT PLOTS + VPC")
  do_gof <- .dg_yn("Do you want GOF plots?", TRUE)
  do_vpc <- .dg_yn("Do you want a VPC?", TRUE)
  if (!do_gof && !do_vpc) { cat("Nothing to do. Done.\n"); return(invisible(list(gof = FALSE, vpc = FALSE))) }
  need <- c("ggplot2", if (do_vpc) c("Certara.RsNLME", "tidyvpc"))
  for (p in need)
    if (!requireNamespace(p, quietly = TRUE)) stop("Package '", p, "' is needed. install.packages('", p, "')", call. = FALSE)

  start <- getwd()
  if (exists("run_mmdl_result", envir = globalenv())) {
    rr <- get("run_mmdl_result", envir = globalenv())
    if (is.list(rr) && !is.null(rr$results_dir) && dir.exists(rr$results_dir)) start <- dirname(rr$results_dir)
  }
  fit_dir <- .dg_pick_fit_dir(start)
  stem <- .dg_stem(fit_dir)
  i <- 1L
  repeat { out_dir <- file.path(dirname(fit_dir), sprintf("diagnostics_%s_%02d", stem, i)); if (!dir.exists(out_dir)) break; i <- i + 1L }
  dir.create(out_dir, recursive = TRUE)
  out_dir <- normalizePath(out_dir, winslash = "/")

  gof <- NULL; vpc <- NULL
  if (do_gof) {
    .dg_hr("GOF plots (from residuals.csv of the fit)")
    gof <- .dg_gof(fit_dir, file.path(out_dir, "GOF"))
    if (!is.null(gof)) {
      cat(gof$info, sep = "\n")
      main <- grep("DV_vs_PRED$|DV_vs_IPRED$|CWRES_vs_TIME$|QQ_CWRES$", names(gof$plots), value = TRUE)
      for (n in main) suppressWarnings(print(gof$plots[[n]]))
    }
  }
  if (do_vpc) {
    vpc <- .dg_vpc(fit_dir, file.path(out_dir, "VPC"), stem)
    for (o in names(vpc$res)) {
      suppressWarnings(print(vpc$res[[o]]$p_lin))
      if (!is.null(vpc$res[[o]]$p_log)) suppressWarnings(print(vpc$res[[o]]$p_log))
    }
  }

  summ <- c("Diagnostics summary (step5_gof_vpc.R)",
            paste("Date:        ", format(Sys.time(), "%Y-%m-%d %H:%M")),
            paste("Fit folder:  ", fit_dir),
            paste("Output:      ", out_dir), "")
  if (!is.null(gof)) summ <- c(summ, "GOF (folder GOF):", gof$info,
                               "   Look for: points around the identity line, CWRES mostly within -2..2, no trend.", "")
  if (!is.null(vpc)) summ <- c(summ, "VPC (folder VPC):", vpc$info,
                               "   Rule of thumb: most bins inside (>= ~90%) and no trend over time = adequate fit.",
                               "   Look at the plots: black observed lines should stay within the shaded bands.")
  writeLines(summ, file.path(out_dir, "diagnostics_summary.txt"))
  cat("\n"); cat(summ, sep = "\n")
  .dg_hr("STEP 5 complete")
  cat("Plots, tables and summary in:\n  ", out_dir, "\n", sep = "")
  if (.Platform$OS.type == "windows" && interactive()) try(shell.exec(out_dir), silent = TRUE)
  invisible(list(fit_dir = fit_dir, out_dir = out_dir, gof = gof, vpc = vpc))
}

if (sys.nframe() == 0L || interactive()) run_gof_vpc_result <- run_gof_vpc()
#<<< QC whole file
