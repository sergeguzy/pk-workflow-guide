###############################################################################################
#  QC STEP 12 - Visual predictive check (VPC)
#
#  Does:      Simulates the study many times with the final estimates and compares the
#             percentiles with the data: continuous, categorical, count and time-to-event
#             data.
#  Input:     The fitted model, the dataset
#  Output:    VPC_*.png, vpc_stats_*.csv
#  Check:     Number of replicates, seed, strata, percentiles, time bins
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_cats_of, fm_vpc_dir, fm_vpc, fm_vpc_tte, fm_cat_map_of, fm_is_markov,
#             fm_is_multi, fm_count_obs, fm_vpc_rows, fm_vpc_count, fm_vpc_cat,
#             fm_irt_shared, fm_irt_groups, fm_vpc_total, fm_model_catcovs, fm_add_catcovs,
#             fm_vpc_existing
###############################################################################################

#>>> QC piece S30: lines 5961-6519 of step3_make_mmdl_from_mdl.R

# categorical columns of any dataset (2..12 levels, not structural / time-like) -> VPC strata candidates
fm_cats_of <- function(d, idcol, excl = character(0)) {
  cand <- setdiff(names(d), c(idcol, excl))
  cand <- cand[!toupper(cand) %in% EDA_STRUCT & !grepl(EDA_TIMELIKE, toupper(cand)) &
               !grepl("_NM$|^RATE|^DUR|^AMT|^PH_|^MDV|^EVID|^CMT|^DVID|ORIG", toupper(cand))]
  # an outcome derived from the observations (e.g. TOTAL = ITEM1 + ITEM2 + ITEM3 of an IRT model) is not a stratum:
  # the row sum of >= 2 observed columns (excl), or a score / total / sum name that changes within the subjects
  obs_num <- Filter(function(cc) cc %in% names(d) && is.numeric(suppressWarnings(as.numeric(d[[cc]]))), excl)
  derived <- function(cc, v) {
    vn <- suppressWarnings(as.numeric(v)); if (sum(is.finite(vn)) < 5L) return(FALSE)
    if (length(obs_num) >= 2L) {
      S <- sapply(obs_num, function(o) suppressWarnings(as.numeric(d[[o]])))
      k <- is.finite(vn) & rowSums(!is.finite(S)) == 0
      if (sum(k) >= 5L && isTRUE(all(abs(rowSums(S[k, , drop = FALSE]) - vn[k]) < 1e-8))) return(TRUE)
    }
    grepl("TOTAL|SCORE|^SUM|SUM$", toupper(cc)) &&
      mean(tapply(vn, d[[idcol]], function(z) length(unique(z[is.finite(z)])) <= 1L), na.rm = TRUE) < 0.95
  }
  info <- lapply(cand, function(cc) {
    v <- d[[cc]]; u <- sort(unique(v[!is.na(v)]))
    if (length(u) < 2L || length(u) > 12L) return(NULL)
    if (mean(!is.na(v)) < 0.5) return(NULL)        # mostly empty = dose / observation column, not a covariate
    if (derived(cc, v)) return(NULL)
    if (!eda_cov_complete(v, d[[idcol]])) return(NULL)   # every subject needs a (non-missing) value
    per <- tapply(v, d[[idcol]], function(z) length(unique(z[!is.na(z)])) <= 1L)
    data.frame(name = cc, n = length(u), levels = paste0(paste(utils::head(u, 8), collapse = ", "), if (length(u) > 8) ", ..." else ""),
               within = mean(per, na.rm = TRUE) < 0.95, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, info)
  if (is.null(out)) data.frame(name = character(0), n = integer(0), levels = character(0), within = logical(0)) else out
}

# VPC of a fitted model (any dataset, one plot per observed variable);
# strata are taken from the dataset by subject + time (no change of the model needed)
# VPC folder: VPC_<fit folder>[_by_<strata>] when the path stays short; the engine nests
# GEN.../Shared/jobs/01/1/<file> (~60 characters) inside it and Windows stops at 260 characters,
# so a long name becomes VPC_NN (vpc_of.txt in it says which fit and which strata)
fm_vpc_dir <- function(fit_dir, strata) {
  base <- dirname(fit_dir)
  long <- paste0("VPC_", basename(fit_dir), if (length(strata)) paste0("_by_", paste(strata, collapse = "_")) else "")
  if (nchar(normalizePath(base, winslash = "/", mustWork = FALSE)) + nchar(long) + 1L <= 170L) return(file.path(base, long))
  have <- list.dirs(base, recursive = FALSE); have <- have[grepl("^VPC_[0-9]+$", basename(have))]
  for (h in have) {                                       # same fit + strata already has a folder -> reuse it
    f <- file.path(h, "vpc_of.txt")
    if (file.exists(f) && identical(readLines(f, warn = FALSE)[1:2], c(normalizePath(fit_dir, winslash = "/"), paste(strata, collapse = " ")))) return(h)
  }
  i <- 1L; repeat { d <- file.path(base, sprintf("VPC_%02d", i)); if (!dir.exists(d)) break; i <- i + 1L }
  dir.create(d, showWarnings = FALSE)
  writeLines(c(normalizePath(fit_dir, winslash = "/"), paste(strata, collapse = " "),
               "(line 1 = fit, line 2 = VPC strata; short folder name because of the Windows path length limit)"), file.path(d, "vpc_of.txt"))
  d
}

# pc = TRUE: prediction-corrected VPC (pcVPC, tidyvpc::predcorrect): observed and simulated values scaled by the median
# population prediction of their bin / their own prediction (useful when doses or covariates differ within a bin)
fm_vpc <- function(m, sdat, idcol, tcol, strata, host, yscale, label = NULL, nrep = 200L, seed = 1234L, pc = FALSE) {
  if (!requireNamespace("tidyvpc", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE)) {
    cat("tidyvpc / ggplot2 not installed -> no VPC.\n"); return(NULL) }
  rds <- if (!is.null(m$rds)) m$rds else list.files(m$fit_dir, "\\.rds$", full.names = TRUE)
  x <- if (length(rds)) tryCatch(readRDS(rds[1]), error = function(e) NULL) else NULL
  if (is.null(x$model)) { cat("No fitted model (.rds) in", m$fit_dir, "-> no VPC.\n"); return(NULL) }
  vdir <- fm_vpc_dir(m$fit_dir, strata)
  mod <- x$model; mod@modelInfo@workingDir <- m$fit_dir
  vm <- Certara.RsNLME::copyModel(mod, acceptAllEffects = TRUE, modelName = basename(vdir), workingDir = vdir)
  vdir <- normalizePath(vm@modelInfo@workingDir, winslash = "/", mustWork = FALSE)
  # time to event: Kaplan-Meier VPC of every event number (simulated in R); those observations are left out of the engine VPC
  tte_on <- tryCatch(fm_vpc_tte(m, sdat, strata, vdir, label = label, nrep = 100L, seed = seed),
                     error = function(e) { cat("   time-to-event VPC failed:", conditionMessage(e), "\n"); character(0) })
  hp <- Certara.RsNLME::hostParams(parallelMethod = if (host$cores > 1) "LOCAL_MPI" else "None", hostName = "local",
                                   numCores = host$cores, sharedDirectory = vdir)
  vp <- Certara.RsNLME::NlmeVpcParams(numReplicates = nrep, seed = seed, outputPRED = TRUE)
  cat(sprintf("Running the VPC: %d replicates, seed %d, %d core(s)%s\n", nrep, seed, host$cores,
              if (length(strata)) paste0(", stratified by ", paste(strata, collapse = " + ")) else ""))
  job <- if (methods::is(x$params, "NlmeEngineExtraParams"))
    Certara.RsNLME::vpcmodel(vm, vpcParams = vp, params = x$params, hostPlatform = hp) else
    Certara.RsNLME::vpcmodel(vm, vpcParams = vp, hostPlatform = hp)
  obs_all <- as.data.frame(job$predcheck0); sim_all <- as.data.frame(job$predout)
  # DISCRETE responses (predcheck0_cat.csv: categorical, count and time-to-event observations, also next to a PK response):
  # categorical -> fractions per level; count -> mean count and fraction of zeros; time to event -> done above (Kaplan-Meier)
  done_disc <- FALSE
  if (file.exists(file.path(vdir, "predcheck0_cat.csv"))) {
    oc <- utils::read.csv(file.path(vdir, "predcheck0_cat.csv"), stringsAsFactors = FALSE)
    oc <- oc[!oc$ObsName %in% tte_on, , drop = FALSE]
    if (nrow(oc)) {
      if (!nrow(sim_all)) sim_all <- utils::read.csv(file.path(vdir, "predout.csv"), stringsAsFactors = FALSE, na.strings = c(".", "NA"))
      cnt_on <- intersect(unique(oc$ObsName), fm_count_obs(m))
      if (length(cnt_on)) try(fm_vpc_count(oc[oc$ObsName %in% cnt_on, , drop = FALSE], sim_all, sdat, idcol, tcol, strata, vdir, label, nrep))
      occ <- oc[!oc$ObsName %in% cnt_on, , drop = FALSE]
      if (nrow(occ)) try(fm_vpc_cat(occ, sim_all, sdat, idcol, tcol, strata, vdir, label, nrep, fm_cat_map_of(m$fit_dir), m$ncmt))
      # IRT (items sharing a latent variable): the total score, observed vs simulated
      irt_g <- tryCatch(fm_irt_groups(m), error = function(e) list()); irt_it <- unique(occ$ObsName)
      if (length(irt_g) && length(irt_it) >= 2) { cat(sprintf("   IRT model (the items share %s): total-score VPC\n", paste(names(irt_g), collapse = ", ")))
        try(fm_vpc_total(occ, sim_all, sdat, idcol, tcol, strata, vdir, irt_it, label, fm_cat_map_of(m$fit_dir)))
        # several disease progressions (D1, D2 ...): also the subscore of the items of each one
        if (length(irt_g) >= 2) for (g in names(irt_g)) { gi <- intersect(irt_g[[g]], irt_it)
          if (length(gi) >= 2 && length(gi) < length(irt_it)) try(fm_vpc_total(occ, sim_all, sdat, idcol, tcol, strata, vdir, gi, label, fm_cat_map_of(m$fit_dir), tag = g)) } }
      done_disc <- TRUE }
    if (nrow(obs_all) && "ObsName" %in% names(obs_all)) obs_all <- obs_all[!obs_all$ObsName %in% unique(oc$ObsName), , drop = FALSE]
  }
  if (!nrow(obs_all) && (done_disc || length(tte_on))) { cat("   VPC plots:", vdir, "\n"); try(.s3_write_index(quiet = TRUE), silent = TRUE); return(vdir) }
  if (!"ObsName" %in% names(obs_all) && nrow(obs_all)) obs_all$ObsName <- "Obs"
  if (!"OBSNAME" %in% names(sim_all) && nrow(sim_all)) sim_all$OBSNAME <- "Obs"
  if (length(tte_on) && nrow(obs_all)) obs_all <- obs_all[!obs_all$ObsName %in% tte_on, , drop = FALSE]   # done above (Kaplan-Meier)
  if (!nrow(obs_all)) { if (!length(tte_on)) cat("No VPC tables -> no VPC plot.\n") else cat("   VPC plots:", vdir, "\n")
    try(.s3_write_index(quiet = TRUE), silent = TRUE); return(vdir) }
  kd <- paste(sdat[[idcol]], signif(eda_num(sdat[[tcol]]), 8))
  pi <- c(0.05, 0.5, 0.95); qn <- paste0(pi * 100, "%"); names(qn) <- paste0("q", pi)
  cols <- stats::setNames(c("red", "blue", "red"), qn); ltys <- stats::setNames(c("dashed", "solid", "dashed"), qn)
  for (on in unique(obs_all$ObsName)) {                     # one VPC per observed variable
    obs <- obs_all[obs_all$ObsName == on, , drop = FALSE]; sim <- sim_all[sim_all$OBSNAME == on, , drop = FALSE]
    if (!nrow(obs) || nrow(sim) %% nrow(obs) != 0) { cat("   VPC tables of", on, "not usable -> skipped.\n"); next }
    fr <- fm_vpc_rows(obs$ID5, obs$IVAR, sdat, idcol, tcol); mi <- fr$mi; obs$IVAR <- fr$t    # dataset rows and times (engine clock may be shifted)
    lab <- if (length(strata)) do.call(paste, c(lapply(strata, function(s) paste(s, "=", sdat[[s]][mi])), sep = ", ")) else rep("All", nrow(obs))
    ordv <- if (length(strata)) do.call(order, lapply(strata, function(s) sdat[[s]][mi])) else seq_along(lab)
    lev <- unique(lab[ordv])
    sim$.str <- rep(lab, nrow(sim) / nrow(obs)); obs$.str <- lab
    pc_on <- isTRUE(pc) && "PRED" %in% names(sim)
    if (isTRUE(pc) && !pc_on) cat("   no PRED in the simulation output: plain VPC instead of the pcVPC\n")
    if (pc_on) obs$PRED <- suppressWarnings(as.numeric(sim$PRED[seq_len(nrow(obs))]))    # the first replicate holds the population prediction of each record
    pts <- list()
    st <- do.call(rbind, lapply(lev, function(s) {
      o <- obs[obs$.str == s, , drop = FALSE]; si <- sim[sim$.str == s, , drop = FALSE]
      ut <- length(unique(o$IVAR)); if (ut < 2L) return(NULL)
      nb <- max(2L, min(10L, ut))
      bld <- function(bin) {
        v <- tidyvpc::observed(o, x = IVAR, yobs = DV); v <- tidyvpc::simulated(v, si, ysim = DV)
        v <- if (identical(bin, "times")) {          # few distinct (nominal) times: one bin per time, the last one included
          u <- sort(unique(o$IVAR)); br <- c(u[1] - 1, (u[-1] + u[-length(u)]) / 2, u[length(u)] + 1)
          suppressWarnings(tidyvpc::binning(v, bin = "breaks", breaks = br))
        } else suppressWarnings(tidyvpc::binning(v, bin = bin, nbins = nb))
        if (pc_on) v <- suppressWarnings(tidyvpc::predcorrect(v, pred = PRED))
        r <- as.data.frame(tidyvpc::vpcstats(v, qpred = pi)$stats)
        if (pc_on) attr(r, "pts") <- data.frame(IVAR = v$obs$x, DV = v$obs$ypc, .str = s)     # the prediction-corrected observations
        r
      }
      r <- tryCatch(if (ut <= 15L) bld("times") else stop("jenks"), error = function(e)
           tryCatch(bld("jenks"), error = function(e1) tryCatch(bld("ntile"), error = function(e2) NULL)))
      if (!is.null(r)) { if (pc_on) pts[[s]] <<- attr(r, "pts"); r$.str <- s }
      r
    }))
    if (is.null(st)) { cat("   No VPC statistics for", on, "\n"); next }
    if (pc_on && length(pts)) { obs <- do.call(rbind, pts); obs$.str <- as.character(obs$.str) }
    st$.str <- factor(st$.str, levels = lev); obs$.str <- factor(obs$.str, levels = lev)
    st$Percentile <- factor(qn[as.character(st$qname)], levels = qn)
    ttl <- sprintf("%s %s - %s%s (%d replicates)", if (pc_on) "pcVPC (prediction-corrected)" else "VPC", on, if (!is.null(label)) label else sprintf("%d compartment%s", m$ncmt, if (isTRUE(m$ncmt > 1)) "s" else ""),
                   if (length(strata)) paste0(" - by ", paste(strata, collapse = " + ")) else "", nrep)
    nf <- length(lev); w <- if (nf > 1) min(18, 4 + 3.2 * ceiling(sqrt(nf))) else 10; h <- if (nf > 1) min(14, 3 + 2.8 * ceiling(nf / ceiling(sqrt(nf)))) else 7
    so <- gsub("[^A-Za-z0-9_]+", "_", on)
    for (lg in c(FALSE, TRUE)[c(yscale %in% c("Linear", "Both"), yscale %in% c("Log", "Both"))]) {
      p <- ggplot2::ggplot() +
        ggplot2::geom_point(data = if (lg) obs[obs$DV > 0, ] else obs, ggplot2::aes(IVAR, DV), alpha = 0.25, size = 0.9, colour = "grey30") +
        ggplot2::geom_ribbon(data = st, ggplot2::aes(x = xbin, ymin = lo, ymax = hi, fill = Percentile, group = Percentile), alpha = 0.18) +
        ggplot2::geom_line(data = st, ggplot2::aes(xbin, md, colour = Percentile, group = Percentile), linewidth = 0.7) +
        ggplot2::geom_line(data = st, ggplot2::aes(xbin, y, linetype = Percentile, group = Percentile), colour = "black", linewidth = 0.9) +
        ggplot2::scale_fill_manual(values = cols, name = "Simulated: median (line), 95% CI (band)") +
        ggplot2::scale_colour_manual(values = cols, name = "Simulated: median (line), 95% CI (band)") +
        ggplot2::scale_linetype_manual(values = ltys, name = "Observed percentiles (black)") +
        ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "top") +
        ggplot2::labs(title = paste0(ttl, if (lg) " - log" else ""), x = "Time", y = if (pc_on) paste(on, "(prediction-corrected)") else on)
      if (nf > 1) p <- p + ggplot2::facet_wrap(~.str, scales = "free")
      if (lg) p <- p + ggplot2::scale_y_log10()
      f <- file.path(vdir, sprintf("%s_%s%s.png", if (pc_on) "pcVPC" else "VPC", so, if (lg) "_log" else ""))
      suppressMessages(suppressWarnings(ggplot2::ggsave(f, p, width = w, height = h, dpi = 130)))
      suppressMessages(suppressWarnings(print(p)))
      if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(f), silent = TRUE)
    }
    ins <- with(st, !is.na(y) & y >= lo & y <= hi)
    ck <- tapply(ins, st$Percentile, function(z) round(100 * mean(z)))
    cat("   ", on, ": observed percentile inside the simulated 95% CI (% of bins): ", paste(names(ck), paste0(ck, "%"), collapse = " | "), "\n", sep = "")
    utils::write.csv(st, file.path(vdir, sprintf("%s_stats_%s.csv", if (pc_on) "pcvpc" else "vpc", so)), row.names = FALSE)
  }
  cat("   VPC plots:", vdir, "\n")
  try(.s3_write_index(quiet = TRUE), silent = TRUE)      # keep RESULTS_INDEX.txt up to date
  vdir
}

# TIME-TO-EVENT responses of a fitted model: Kaplan-Meier VPC of EVERY event number (event 1, 2, ... while subjects had it),
# simulated in R (fm_fast_sim: the model text of the fit, final estimates of theta.csv / omega.csv, the subjects of the data with
# their own doses and follow-up, new etas per replicate; time grid every dt, uniform random number against the survival since
# the previous event). Event k: subjects with at least k - 1 events, clock restarted at their (k-1)-th event (observed and
# simulated). Writes VPC_<obs>_KM_event<k>.png, VPC_<obs>_events_per_subject.png, vpc_stats_<obs>_KM.csv into vdir.
# Returns the names of the time-to-event observations (to leave them out of the engine VPC), character(0) when none.
fm_vpc_tte <- function(m, sdat, strata, vdir, label = NULL, nrep = 100L, dt = NULL, seed = 1234L) {
  fd <- m$fit_dir; mdl <- file.path(fd, "test.mdl")
  mm <- c(file.path(fd, "fitted_model.mmdl"), m$mmdl, file.path(dirname(fd), paste0(sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(fd))), ".mmdl")))
  mm <- mm[!is.null(mm) & file.exists(mm)]
  txt <- if (file.exists(mdl)) readLines(mdl, warn = FALSE) else if (length(mm)) { l <- readLines(mm[1], warn = FALSE)
    i1 <- which(l == "##MODEL")[1]; j <- grep("^##", l); i2 <- j[j > i1][1]; if (is.na(i1)) character(0) else l[(i1 + 1L):(if (is.na(i2)) length(l) else i2 - 1L)] } else character(0)
  body <- gsub("(#|//).*$", "", txt)
  if (!length(txt) || !any(grepl("\\bevent\\s*\\(|\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*==\\s*1\\s*\\)\\s*\\*\\s*\\(\\s*log\\s*\\(", body))) return(character(0))
  ml <- unlist(lapply(mm, function(f) grep("^##MAP", readLines(f, warn = FALSE), value = TRUE)))
  if (!length(ml)) { cat("   time to event: no ##MAP (mapping) found -> no Kaplan-Meier VPC.\n"); return(character(0)) }
  map <- strsplit(trimws(sub("^##MAP", "", ml[1])), "[[:space:]]+")[[1]]
  # a sequential stage: the fixed parameters are columns of the dataset of the FIT (not of sdat) -> that dataset, strata added
  mc <- sub("^[^=]*=", "", map[grepl("=", map)])
  if (!all(mc %in% names(sdat))) for (f0 in mm) { dl <- grep("^##DATA", readLines(f0, warn = FALSE), value = TRUE)[1]; if (is.na(dl)) next
    dfp <- trimws(sub("^##DATA", "", dl)); dfp <- if (file.exists(dfp)) dfp else file.path(dirname(f0), dfp)
    if (!file.exists(dfp)) dfp <- file.path(dirname(fd), basename(dfp))
    d2 <- tryCatch(utils::read.csv(dfp, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", ".")), error = function(e) NULL)
    if (!is.null(d2) && all(mc %in% names(d2))) { for (s in setdiff(strata, names(d2))) if (s %in% names(sdat) && nrow(sdat) == nrow(d2)) d2[[s]] <- sdat[[s]]
      sdat <- d2; break } }
  f <- tryCatch(fm_fast_sim(txt, map, sdat, max_groups = 40L, strat = if (length(strata)) strata[1] else NULL),
                error = function(e) { cat("   time to event: the model cannot be simulated in R (", conditionMessage(e), ") -> no Kaplan-Meier VPC.\n", sep = ""); NULL })
  if (is.null(f) || !length(f$ttes)) return(character(0))
  th <- tryCatch(utils::read.csv(file.path(fd, "theta.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
  par <- if (!is.null(th)) stats::setNames(as.list(th$Estimate), th$Parameter) else list()
  omd <- NULL; om <- tryCatch(utils::read.csv(file.path(fd, "omega.csv"), stringsAsFactors = FALSE, header = TRUE), error = function(e) NULL)
  if (!is.null(om) && ncol(om) > 2) { lab <- names(om)[-(1:2)]; r <- om[om[[2]] %in% lab, , drop = FALSE]; r <- r[!duplicated(r[[2]]), , drop = FALSE]
    if (nrow(r)) omd <- stats::setNames(as.list(vapply(seq_len(nrow(r)), function(i) suppressWarnings(as.numeric(r[i, r[[2]][i]])), 0)), r[[2]]) }
  dir.create(vdir, showWarnings = FALSE, recursive = TRUE)
  onames <- sub(": survival S\\(t\\)$", "", f$ttes)
  for (j in seq_along(f$ttes)) { o <- f$ttes[j]; on <- onames[j]; so <- gsub("[^A-Za-z0-9_]+", "_", on)
    tn <- f$tte_n(o); tn <- tn[tn$events > 0, , drop = FALSE]
    if (!nrow(tn)) { cat("   ", on, ": no observed event -> no Kaplan-Meier VPC.\n", sep = ""); next }
    t0 <- Sys.time()
    cat(sprintf("   %s (time to event): simulating %d replicates in R with the final estimates (time step %s) ...\n", on, nrep,
                if (is.null(dt)) "1/500 of each follow-up" else dt))
    SIM <- tryCatch(f$tte_simulate(par, o, nrep = nrep, dt = dt, seed = seed, omd = omd), error = function(e) { cat("   simulation failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(SIM)) next
    ttl0 <- if (!is.null(label)) label else "fitted model"
    allst <- list()
    for (k in tn$k) {
      v <- tryCatch(f$tte_vpc(par, o, ev = k, SIM = SIM, omd = omd), error = function(e) NULL)
      if (is.null(v) || is.null(v$band) || !nrow(v$band)) next
      b <- v$band; ob <- v$obs
      # observed KM at the band times -> inside the 90 % interval?
      ins <- unlist(lapply(unique(b$dose), function(g) { bb <- b[b$dose == g, ]; oo <- ob[ob$dose == g, ]; if (!nrow(oo)) return(NULL)
        oo <- oo[order(oo$t, -oo$y), ]; y <- oo$y[findInterval(bb$t, oo$t)]; keep <- !is.na(y) & !is.na(bb$lo) & bb$t <= max(oo$t)
        y[keep] >= bb$lo[keep] - 1e-9 & y[keep] <= bb$hi[keep] + 1e-9 }))
      cat(sprintf("      event %d: %d subjects at risk, %d had it; observed Kaplan-Meier inside the simulated 90%% interval at %d%% of the times\n",
                  k, tn$at_risk[tn$k == k], tn$events[tn$k == k], if (length(ins)) round(100 * mean(ins)) else NA_integer_))
      allst[[length(allst) + 1L]] <- cbind(event = k, b)
      if (!requireNamespace("ggplot2", quietly = TRUE)) next
      gl <- intersect(f$groups, unique(c(b$dose, ob$dose))); b$dose <- factor(b$dose, levels = gl); ob$dose <- factor(ob$dose, levels = gl)   # panels in the order of the strata
      nf <- length(unique(b$dose))
      p <- ggplot2::ggplot() +
        ggplot2::geom_ribbon(data = b, ggplot2::aes(t, ymin = lo, ymax = hi), fill = "#3a7bd5", alpha = 0.25) +
        ggplot2::geom_line(data = b, ggplot2::aes(t, md), colour = "#3a7bd5", linewidth = 0.7) +
        ggplot2::geom_line(data = ob, ggplot2::aes(t, y), colour = "black", linewidth = 0.7) +       # km rows are already steps
        ggplot2::facet_wrap(~dose) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 11) +
        ggplot2::labs(title = sprintf("Kaplan-Meier VPC %s, event %d - %s (%d replicates)", on, k, ttl0, nrep),
                      subtitle = sprintf("black = observed Kaplan-Meier; blue = simulated median and 5-95 %%. %s",
                                         if (k == 1L) "Time since the start of follow-up." else sprintf("Subjects with at least %d event(s); clock restarted at their event %d.", k - 1L, k - 1L)),
                      x = if (k == 1L) "Time" else sprintf("Time since event %d", k - 1L), y = sprintf("Probability of no event %d yet", k))
      fp <- file.path(vdir, sprintf("VPC_%s_KM_event%d.png", so, k))
      suppressMessages(suppressWarnings(ggplot2::ggsave(fp, p, width = if (nf > 1) min(18, 4 + 3.2 * ceiling(sqrt(nf))) else 9,
                                                        height = if (nf > 1) min(14, 3 + 2.8 * ceiling(nf / ceiling(sqrt(nf)))) else 6, dpi = 130)))
      suppressMessages(suppressWarnings(print(p)))
    }
    if (length(allst)) utils::write.csv(do.call(rbind, allst), file.path(vdir, sprintf("vpc_stats_%s_KM.csv", so)), row.names = FALSE)
    v1 <- tryCatch(f$tte_vpc(par, o, ev = 1L, SIM = SIM, omd = omd), error = function(e) NULL)
    if (!is.null(v1$nev)) { ne <- v1$nev
      utils::write.csv(ne, file.path(vdir, sprintf("vpc_stats_%s_events_per_subject.csv", so)), row.names = FALSE)
      if (requireNamespace("ggplot2", quietly = TRUE)) {
        ne$dose <- factor(ne$dose, levels = intersect(f$groups, unique(ne$dose)))
        p <- ggplot2::ggplot(ne, ggplot2::aes(events)) +
          ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), colour = "#3a7bd5", width = 0.3) +
          ggplot2::geom_point(ggplot2::aes(y = md), colour = "#3a7bd5", size = 2) +
          ggplot2::geom_point(ggplot2::aes(y = observed), colour = "black", shape = 4, size = 2.5, stroke = 1) +
          ggplot2::facet_wrap(~dose) + ggplot2::theme_bw(base_size = 11) +
          ggplot2::labs(title = sprintf("Number of events per subject %s - %s (%d replicates)", on, ttl0, nrep),
                        subtitle = "black x = observed fraction of the subjects; blue = simulated median and 5-95 % (the last number = that many or more)",
                        x = "Number of events", y = "Fraction of the subjects")
        suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(vdir, sprintf("VPC_%s_events_per_subject.png", so)), p, width = 10, height = 7, dpi = 130)))
        suppressMessages(suppressWarnings(print(p))) } }
    cat(sprintf("      (%.0f s)\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  onames
}

# the level map of a categorical response (written by the Model builder when the data levels were not 0, 1, 2 ...):
# CATEGORY_MAP.csv (response, column, original, code) in the fit folder or next to it; NULL when there is none
fm_cat_map_of <- function(fit_dir) {
  f <- c(file.path(fit_dir, "CATEGORY_MAP.csv"), file.path(dirname(fit_dir), "CATEGORY_MAP.csv")); f <- f[file.exists(f)]
  if (!length(f)) return(NULL)
  tryCatch(utils::read.csv(f[1], stringsAsFactors = FALSE), error = function(e) NULL)
}
# categorical response: multi(), or the same written out with LL(obs, log((obs == 0) * ... + (obs == 1) * ...)) (the app's LL form)
# CONTINUOUS-TIME MARKOV model (Model builder: states = compartments, LL() + doafter reset of the states to the observed state):
# not a categorical response (its VPC needs the simulation PML: Model builder > Responses > Markov > Simulate: Markov VPC)
fm_is_markov <- function(mmdl_file) { if (length(mmdl_file) != 1L || !file.exists(mmdl_file)) return(FALSE)
  l <- readLines(mmdl_file, warn = FALSE); if (any(grepl("continuous-time MARKOV process", l))) return(TRUE)
  s <- paste(l, collapse = " "); grepl("LL\\s*\\([^;]*doafter\\s*=\\s*\\{\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=\\s*\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*==", s) }
fm_is_multi <- function(mmdl_file) { if (length(mmdl_file) != 1L || !file.exists(mmdl_file)) return(FALSE)
  if (fm_is_markov(mmdl_file)) return(FALSE)
  l <- readLines(mmdl_file, warn = FALSE); if (any(grepl("^\\s*multi\\s*\\(", l))) return(TRUE)
  for (s in grep("^\\s*LL\\s*\\(", l, value = TRUE)) { o <- sub("^\\s*LL\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", s)
    if (grepl(sprintf("\\(\\s*%s\\s*==\\s*0\\s*\\)", o), s) && grepl(sprintf("\\(\\s*%s\\s*==\\s*1\\s*\\)", o), s)) return(TRUE) }
  FALSE }

# COUNT responses of a fitted model: count(OBS, ...) or LL(OBS, ... lpois / lnegbin ...) (not the time-to-event LL form)
fm_count_obs <- function(m) {
  f <- c(file.path(m$fit_dir, "test.mdl"), file.path(m$fit_dir, "fitted_model.mmdl"), m$mmdl); f <- f[!is.null(f) & file.exists(f)]
  if (!length(f)) return(character(0))
  l <- gsub("(#|//).*$", "", readLines(f[1], warn = FALSE))
  a <- sub("^\\s*count\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", grep("^\\s*count\\s*\\(", l, value = TRUE))
  b <- character(0)
  for (s in grep("^\\s*LL\\s*\\(.*\\b(lpois|lnegbin)\\s*\\(", l, value = TRUE)) { o <- sub("^\\s*LL\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", s)
    if (!grepl(sprintf("\\(\\s*%s\\s*==\\s*1\\s*\\)\\s*\\*\\s*\\(\\s*log\\s*\\(", o), s)) b <- c(b, o) }
  unique(c(a, b))
}

# the dataset row of each VPC observation (subject ID5 + engine time IVAR), to read its strata (e.g. DOSE) and its time.
# The engine starts a subject's clock at its first record: with records before the first dose (negative TAFD, e.g. -1)
# every engine time is shifted (TAFD 0.25 -> IVAR 1.25). An exact match is tried first; for a subject it misses, the shift
# is the offset (engine time - dataset time) that matches the most of its observations.
# Returns mi (dataset rows, NA = not found) and t (the DATASET time where found: the time axis of the plots).
fm_vpc_rows <- function(ids, ivar, sdat, idcol, tcol) {
  st <- eda_num(sdat[[tcol]]); sid <- as.character(sdat[[idcol]]); ids <- as.character(ids); ivar <- as.numeric(ivar)
  kd <- paste(sid, signif(st, 8)); mi <- match(paste(ids, signif(ivar, 8)), kd)
  for (id in unique(ids[is.na(mi)])) {
    k <- which(ids == id); tk <- unique(st[sid == id & is.finite(st)]); if (!length(tk) || !any(is.finite(ivar[k]))) next
    best <- mi[k]; nb <- sum(!is.na(best))
    for (off in unique(signif(min(ivar[k], na.rm = TRUE) - tk, 10))) {
      m2 <- match(paste(id, signif(ivar[k] - off, 8)), kd); n2 <- sum(!is.na(m2))
      if (n2 > nb) { best <- m2; nb <- n2 } }
    mi[k] <- best }
  list(mi = mi, t = ifelse(is.na(mi), ivar, st[mi]))
}

# count VPC: for each stratum and time bin, the observed MEAN count and FRACTION OF ZEROS against the 5 %, 50 %, 95 % of the
# same statistics over the simulated replicates (oc = rows of predcheck0_cat.csv, sim = predout.csv)
fm_vpc_count <- function(oc, sim, sdat, idcol, tcol, strata, vdir, label = NULL, nrep = 200L) {
  kd <- paste(sdat[[idcol]], signif(eda_num(sdat[[tcol]]), 8))
  if (!"OBSNAME" %in% names(sim)) sim$OBSNAME <- if ("ObsName" %in% names(sim)) sim$ObsName else oc$ObsName[1]
  for (on in unique(oc$ObsName)) {
    o <- oc[oc$ObsName == on, , drop = FALSE]; s <- sim[sim$OBSNAME == on, , drop = FALSE]
    if (!nrow(o) || nrow(s) %% nrow(o) != 0) { cat("   count VPC tables of", on, "not usable -> skipped.\n"); next }
    R <- nrow(s) %/% nrow(o)
    if ("REPLICATE" %in% names(s)) s <- s[order(s$REPLICATE, seq_len(nrow(s))), , drop = FALSE]
    fr <- fm_vpc_rows(o$ID5, o$IVAR, sdat, idcol, tcol); mi <- fr$mi; o$IVAR <- fr$t
    lab <- if (length(strata)) do.call(paste, c(lapply(strata, function(z) paste(z, "=", sdat[[z]][mi])), sep = ", ")) else rep("All", nrow(o))
    lev <- unique(lab[if (length(strata)) do.call(order, lapply(strata, function(z) sdat[[z]][mi])) else seq_along(lab)])
    bin <- integer(nrow(o))
    for (sname in lev) { k <- which(lab == sname); tt <- o$IVAR[k]; ut <- sort(unique(tt))
      bin[k] <- if (length(ut) <= 12L) match(tt, ut) else {
        br <- unique(stats::quantile(tt, seq(0, 1, length.out = 11), names = FALSE)); as.integer(cut(tt, br, include.lowest = TRUE)) } }
    cell <- factor(paste(lab, bin, sep = "\r")); cells <- levels(cell)
    cells <- cells[order(match(sub("\r.*$", "", cells), lev), as.integer(sub("^.*\r", "", cells)))]; cell <- factor(as.character(cell), levels = cells)
    xcell <- tapply(o$IVAR, cell, stats::median)
    om <- tapply(o$DV, cell, mean, na.rm = TRUE); oz <- tapply(o$DV == 0, cell, mean, na.rm = TRUE)
    sv <- matrix(as.numeric(s$DV), nrow = nrow(o))                                  # rows of o x replicates
    sm <- apply(sv, 2, function(y) tapply(y, cell, mean, na.rm = TRUE)); sz <- apply(sv, 2, function(y) tapply(y == 0, cell, mean, na.rm = TRUE))
    sm <- matrix(sm, nrow = length(cells)); sz <- matrix(sz, nrow = length(cells))
    qf <- function(M) t(apply(M, 1, stats::quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE, names = FALSE))
    Qm <- qf(sm); Qz <- qf(sz); nn <- as.numeric(table(cell))
    st <- rbind(data.frame(stratum = sub("\r.*$", "", cells), time = as.numeric(xcell), statistic = "mean count", observed = as.numeric(om),
                           sim_p05 = Qm[, 1], sim_median = Qm[, 2], sim_p95 = Qm[, 3], n_obs = nn, stringsAsFactors = FALSE),
                data.frame(stratum = sub("\r.*$", "", cells), time = as.numeric(xcell), statistic = "fraction of zeros", observed = as.numeric(oz),
                           sim_p05 = Qz[, 1], sim_median = Qz[, 2], sim_p95 = Qz[, 3], n_obs = nn, stringsAsFactors = FALSE))
    st$stratum <- factor(st$stratum, levels = lev); st$statistic <- factor(st$statistic, levels = c("mean count", "fraction of zeros"))
    so <- gsub("[^A-Za-z0-9_]+", "_", on)
    utils::write.csv(st, file.path(vdir, sprintf("vpc_count_stats_%s.csv", so)), row.names = FALSE)
    ins <- with(st, observed >= sim_p05 - 1e-12 & observed <= sim_p95 + 1e-12)
    cat(sprintf("   %s (count): observed inside the simulated 90%% interval - mean count %d%%, fraction of zeros %d%% of the %d bins\n", on,
                round(100 * mean(ins[st$statistic == "mean count"], na.rm = TRUE)), round(100 * mean(ins[st$statistic == "fraction of zeros"], na.rm = TRUE)), length(cells)))
    if (!requireNamespace("ggplot2", quietly = TRUE)) next
    ttl <- sprintf("Count VPC %s - %s%s (%d replicates)", on, if (!is.null(label)) label else "fitted model",
                   if (length(strata)) paste0(" - by ", paste(strata, collapse = " + ")) else "", R)
    p <- ggplot2::ggplot(st, ggplot2::aes(time)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = sim_p05, ymax = sim_p95), fill = "#3a7bd5", alpha = 0.25) +
      ggplot2::geom_line(ggplot2::aes(y = sim_median), colour = "#3a7bd5", linewidth = 0.7) +
      ggplot2::geom_line(ggplot2::aes(y = observed), colour = "black", linewidth = 0.6) +
      ggplot2::geom_point(ggplot2::aes(y = observed), colour = "black", size = 1.2) +
      ggplot2::facet_grid(statistic ~ stratum, scales = "free_y") + ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(title = ttl, x = "Time", y = NULL, subtitle = "black = observed; blue = simulated median and 5-95 % of the replicates (per time bin)")
    nc <- length(lev)
    f <- file.path(vdir, sprintf("VPC_%s_count.png", so))
    suppressMessages(suppressWarnings(ggplot2::ggsave(f, p, width = min(18, 3 + 3.2 * nc), height = 6.5, dpi = 130)))
    suppressMessages(suppressWarnings(print(p)))
    if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(f), silent = TRUE)
  }
  invisible(vdir)
}

# categorical VPC: for each stratum and time bin, the observed fraction of observations in each level against the
# 5 %, 50 %, 95 % of the same fraction over the simulated replicates (oc = predcheck0_cat.csv, sim = predout.csv: codes 0, 1, 2 ...)
fm_vpc_cat <- function(oc, sim, sdat, idcol, tcol, strata, vdir, label = NULL, nrep = 200L, mp = NULL, ncmt = NA) {
  kd <- paste(sdat[[idcol]], signif(eda_num(sdat[[tcol]]), 8))
  if (!"OBSNAME" %in% names(sim)) sim$OBSNAME <- if ("ObsName" %in% names(sim)) sim$ObsName else oc$ObsName[1]
  for (on in unique(oc$ObsName)) {
    o <- oc[oc$ObsName == on, , drop = FALSE]; s <- sim[sim$OBSNAME == on, , drop = FALSE]
    if (!nrow(o) || nrow(s) %% nrow(o) != 0) { cat("   categorical VPC tables of", on, "not usable -> skipped.\n"); next }
    R <- nrow(s) %/% nrow(o)
    if ("REPLICATE" %in% names(s)) s <- s[order(s$REPLICATE, seq_len(nrow(s))), , drop = FALSE]
    fr <- fm_vpc_rows(o$ID5, o$IVAR, sdat, idcol, tcol); mi <- fr$mi; o$IVAR <- fr$t
    lab <- if (length(strata)) do.call(paste, c(lapply(strata, function(z) paste(z, "=", sdat[[z]][mi])), sep = ", ")) else rep("All", nrow(o))
    lev <- unique(lab[if (length(strata)) do.call(order, lapply(strata, function(z) sdat[[z]][mi])) else seq_along(lab)])
    # time bins per stratum: every time when there are few, else up to 10 groups of equal size
    bin <- integer(nrow(o)); xb <- numeric(0)
    for (sname in lev) { k <- which(lab == sname); tt <- o$IVAR[k]; ut <- sort(unique(tt))
      b <- if (length(ut) <= 12L) match(tt, ut) else {
        br <- unique(stats::quantile(tt, seq(0, 1, length.out = 11), names = FALSE)); as.integer(cut(tt, br, include.lowest = TRUE)) }
      bin[k] <- b }
    cell <- paste(lab, bin, sep = "\r"); cells <- unique(cell[order(match(lab, lev), bin)])
    xcell <- tapply(o$IVAR, factor(cell, levels = cells), stats::median)
    codes <- sort(unique(stats::na.omit(c(o$DV, s$DV))))
    lbl <- vapply(codes, function(cd) {
      r <- if (!is.null(mp)) mp[mp$response == on & mp$code == cd, , drop = FALSE] else NULL
      if (!is.null(r) && nrow(r)) sprintf("%s = %s (code %s)", r$column[1], r$original[1], cd) else sprintf("%s = %s", on, cd) }, "")
    ob <- table(factor(cell, levels = cells), factor(o$DV, levels = codes)); ob <- ob / pmax(rowSums(ob), 1)
    rr <- rep(seq_len(R), each = nrow(o))
    tb <- table(factor(rr), factor(rep(cell, R), levels = cells), factor(s$DV, levels = codes))
    nn <- apply(tb, c(1, 2), sum); fr <- sweep(tb, c(1, 2), pmax(nn, 1), "/")
    qq <- apply(fr, c(2, 3), stats::quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)       # 3 x cells x codes
    st <- do.call(rbind, lapply(seq_along(codes), function(j) data.frame(
      stratum = sub("\r.*$", "", cells), time = as.numeric(xcell[cells]), level = lbl[j], code = codes[j],
      observed = as.numeric(ob[, j]), sim_p05 = qq[1, , j], sim_median = qq[2, , j], sim_p95 = qq[3, , j],
      n_obs = as.numeric(rowSums(table(factor(cell, levels = cells), o$DV))), stringsAsFactors = FALSE)))
    st$stratum <- factor(st$stratum, levels = lev); st$level <- factor(st$level, levels = lbl)
    so <- gsub("[^A-Za-z0-9_]+", "_", on)
    utils::write.csv(st, file.path(vdir, sprintf("vpc_categorical_stats_%s.csv", so)), row.names = FALSE)
    ins <- with(st, observed >= sim_p05 - 1e-12 & observed <= sim_p95 + 1e-12)
    cat(sprintf("   %s (categorical, %d levels): observed fraction inside the simulated 90%% interval in %d%% of the %d bins x levels\n",
                on, length(codes), round(100 * mean(ins)), length(ins)))
    for (j in seq_along(lbl)) cat(sprintf("      %-28s inside: %3d%%\n", lbl[j], round(100 * mean(ins[st$code == codes[j]]))))
    if (!requireNamespace("ggplot2", quietly = TRUE)) next
    ttl <- sprintf("Categorical VPC %s - %s%s (%d replicates)", on, if (!is.null(label)) label else sprintf("%s compartment(s)", ncmt),
                   if (length(strata)) paste0(" - by ", paste(strata, collapse = " + ")) else "", R)
    p <- ggplot2::ggplot(st, ggplot2::aes(time)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = sim_p05, ymax = sim_p95), fill = "#3a7bd5", alpha = 0.25) +
      ggplot2::geom_line(ggplot2::aes(y = sim_median), colour = "#3a7bd5", linewidth = 0.7) +
      ggplot2::geom_line(ggplot2::aes(y = observed), colour = "black", linewidth = 0.6) +
      ggplot2::geom_point(ggplot2::aes(y = observed), colour = "black", size = 1.2) +
      ggplot2::facet_grid(level ~ stratum) + ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(title = ttl, x = "Time", y = "Fraction of the observations in the level",
                    subtitle = "black = observed fraction; blue = simulated median and 5-95 % of the replicates")
    nc <- length(lev); nr <- length(codes)
    f <- file.path(vdir, sprintf("VPC_%s_categorical.png", so))
    suppressMessages(suppressWarnings(ggplot2::ggsave(f, p, width = min(18, 3 + 3.2 * nc), height = min(16, 2 + 2.2 * nr), dpi = 130)))
    suppressMessages(suppressWarnings(print(p)))
    if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(f), silent = TRUE)
  }
  invisible(vdir)
}

# ITEM RESPONSE THEORY: two or more multi() statements that share a variable (the latent disease progression D of the
# Model builder, di of the course deck) -> the names shared (character(0) = not IRT)
fm_irt_shared <- function(m) { g <- fm_irt_groups(m); if (length(g)) names(g) else character(0) }
# the groups of items: for each variable used by two or more multi() (D, or D1, D2 ... when the items follow several disease
# progressions), the names of its items -> list(D1 = c("ITEM1", "ITEM2"), D2 = c("ITEM3", "ITEM4")); list() = not IRT
fm_irt_groups <- function(m) {
  mf <- c(file.path(m$fit_dir, "fitted_model.mmdl"), m$mmdl); mf <- mf[!is.null(mf) & file.exists(mf)]
  if (!length(mf)) return(list())
  s <- paste(sub("#.*$", "", readLines(mf[1], warn = FALSE)), collapse = " ")
  st <- gregexpr("\\bmulti\\s*\\(", s)[[1]]; if (length(st) < 2 || st[1] < 0) return(list())
  tks <- lapply(st, function(p) { d <- 0L; i <- p + attr(regexpr("\\bmulti\\s*\\(", substring(s, p)), "match.length") - 1L
    for (j in i:nchar(s)) { ch <- substr(s, j, j); if (ch == "(") d <- d + 1L else if (ch == ")") { d <- d - 1L; if (d == 0L) break } }
    x <- substr(s, i + 1L, j - 1L); regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*", x))[[1]] })
  obs <- vapply(tks, `[`, "", 1L); vars <- lapply(tks, function(tk) setdiff(unique(tk[-1]), c("ilogit", "iprobit", "ilogit2")))
  cnt <- table(unlist(vars)); sh <- names(cnt)[cnt >= 2]
  g <- lapply(stats::setNames(sh, sh), function(v) unique(obs[vapply(vars, function(z) v %in% z, NA)]))
  g[!duplicated(lapply(g, sort))] }
# IRT total-score VPC: per record (subject x time) the total = sum of the item scores (data values, not the codes), observed
# against the simulated totals of each replicate (the items of one replicate share the subject's simulated etas); for each
# stratum and time bin the observed MEAN total vs the 5 %, 50 %, 95 % of the replicate means; also the 5th / 95th percentile
# of the totals (observed vs the median of the simulated percentiles). oc / sim as fm_vpc_cat; items = the item names
fm_vpc_total <- function(oc, sim, sdat, idcol, tcol, strata, vdir, items, label = NULL, mp = NULL, tag = "") {   # tag: a subscore (the items of one disease progression)
  kd <- paste(sdat[[idcol]], signif(eda_num(sdat[[tcol]]), 8))
  if (!"OBSNAME" %in% names(sim)) sim$OBSNAME <- if ("ObsName" %in% names(sim)) sim$ObsName else oc$ObsName[1]
  val <- function(on, cd) { r <- if (!is.null(mp)) mp[mp$response == on, , drop = FALSE] else NULL
    if (!is.null(r) && nrow(r)) { v <- suppressWarnings(as.numeric(r$original[match(cd, r$code)])); ifelse(is.na(v), cd, v) } else cd }
  O <- NULL; S <- NULL; R <- NA_integer_
  for (on in items) { o <- oc[oc$ObsName == on, , drop = FALSE]; s <- sim[sim$OBSNAME == on, , drop = FALSE]
    if (!nrow(o) || nrow(s) %% nrow(o) != 0) { cat("   total-score VPC: tables of", on, "not usable -> skipped.\n"); return(invisible(NULL)) }
    r <- nrow(s) %/% nrow(o); if (is.na(R)) R <- r else if (r != R) { cat("   total-score VPC: different numbers of replicates -> skipped.\n"); return(invisible(NULL)) }
    if ("REPLICATE" %in% names(s)) s <- s[order(s$REPLICATE, seq_len(nrow(s))), , drop = FALSE]
    k <- paste(o$ID5, signif(o$IVAR, 8))
    O <- rbind(O, data.frame(key = k, id = o$ID5, t = o$IVAR, item = on, y = val(on, o$DV), stringsAsFactors = FALSE))
    S <- rbind(S, data.frame(rep = rep(seq_len(R), each = nrow(o)), key = rep(k, R), item = on, y = val(on, s$DV), stringsAsFactors = FALSE)) }
  # records where every item is observed
  full <- names(which(table(unique(O[, c("key", "item")])$key) == length(items)))
  O <- O[O$key %in% full, , drop = FALSE]; S <- S[S$key %in% full, , drop = FALSE]
  if (!nrow(O)) { cat("   total-score VPC: no record with all the items -> skipped.\n"); return(invisible(NULL)) }
  ot <- tapply(O$y, O$key, sum); rec <- O[!duplicated(O$key), c("key", "id", "t")]; rec$total <- as.numeric(ot[rec$key])
  fr <- fm_vpc_rows(rec$id, rec$t, sdat, idcol, tcol); mi <- fr$mi; rec$t <- fr$t
  rec$lab <- if (length(strata)) do.call(paste, c(lapply(strata, function(z) paste(z, "=", sdat[[z]][mi])), sep = ", ")) else "All"
  lev <- unique(rec$lab[if (length(strata)) do.call(order, lapply(strata, function(z) sdat[[z]][mi])) else seq_len(nrow(rec))])
  rec$bin <- 0L
  for (sname in lev) { k <- which(rec$lab == sname); tt <- rec$t[k]; ut <- sort(unique(tt))
    rec$bin[k] <- if (length(ut) <= 15L) match(tt, ut) else { br <- unique(stats::quantile(tt, seq(0, 1, length.out = 11), names = FALSE)); as.integer(cut(tt, br, include.lowest = TRUE)) } }
  rec$cell <- paste(rec$lab, rec$bin, sep = "\r"); cells <- unique(rec$cell[order(match(rec$lab, lev), rec$bin)])
  st <- tapply(S$y, list(S$key, S$rep), sum)                                  # records x replicates
  st <- st[rec$key, , drop = FALSE]
  q <- c(0.05, 0.5, 0.95)
  res <- do.call(rbind, lapply(cells, function(cl) { w <- which(rec$cell == cl); ob <- rec$total[w]; sm <- st[w, , drop = FALSE]
    mm <- colMeans(sm, na.rm = TRUE); p05 <- apply(sm, 2, stats::quantile, 0.05, na.rm = TRUE, names = FALSE); p95 <- apply(sm, 2, stats::quantile, 0.95, na.rm = TRUE, names = FALSE)
    rbind(data.frame(stratum = rec$lab[w[1]], time = stats::median(rec$t[w]), statistic = "mean total", observed = mean(ob),
                     sim_p05 = stats::quantile(mm, q[1], names = FALSE), sim_median = stats::quantile(mm, q[2], names = FALSE), sim_p95 = stats::quantile(mm, q[3], names = FALSE), n_obs = length(w)),
          data.frame(stratum = rec$lab[w[1]], time = stats::median(rec$t[w]), statistic = "5th percentile", observed = stats::quantile(ob, 0.05, names = FALSE),
                     sim_p05 = stats::quantile(p05, q[1], names = FALSE), sim_median = stats::quantile(p05, q[2], names = FALSE), sim_p95 = stats::quantile(p05, q[3], names = FALSE), n_obs = length(w)),
          data.frame(stratum = rec$lab[w[1]], time = stats::median(rec$t[w]), statistic = "95th percentile", observed = stats::quantile(ob, 0.95, names = FALSE),
                     sim_p05 = stats::quantile(p95, q[1], names = FALSE), sim_median = stats::quantile(p95, q[2], names = FALSE), sim_p95 = stats::quantile(p95, q[3], names = FALSE), n_obs = length(w))) }))
  res$stratum <- factor(res$stratum, levels = lev); res$statistic <- factor(res$statistic, levels = c("95th percentile", "mean total", "5th percentile"))
  utils::write.csv(res, file.path(vdir, if (nzchar(tag)) sprintf("vpc_subscore_%s_stats.csv", tag) else "vpc_total_score_stats.csv"), row.names = FALSE)
  ins <- with(res, observed >= sim_p05 - 1e-12 & observed <= sim_p95 + 1e-12)
  cat(sprintf("   %s (%s, %d items, %d replicates): observed mean total inside the simulated 90%% interval in %d%% of the %d bins\n",
              if (nzchar(tag)) paste("SUBSCORE", tag) else "TOTAL SCORE", paste(items, collapse = " + "), length(items), R, round(100 * mean(ins[res$statistic == "mean total"])), sum(res$statistic == "mean total")))
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(res))
  mx <- sum(vapply(items, function(on) max(c(O$y[O$item == on], S$y[S$item == on]), na.rm = TRUE), 0))
  ttl <- sprintf("%s VPC (%s) - %s%s (%d replicates)", if (nzchar(tag)) paste("Subscore", tag) else "Total score", paste(items, collapse = " + "), if (!is.null(label)) label else "IRT model",
                 if (length(strata)) paste0(" - by ", paste(strata, collapse = " + ")) else "", R)
  p <- ggplot2::ggplot(res, ggplot2::aes(time, group = statistic)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = sim_p05, ymax = sim_p95, fill = statistic), alpha = 0.25) +
    ggplot2::geom_line(ggplot2::aes(y = sim_median, colour = statistic), linewidth = 0.7) +
    ggplot2::geom_line(ggplot2::aes(y = observed), colour = "black", linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(y = observed), colour = "black", size = 1.2) +
    ggplot2::scale_fill_manual(values = c("mean total" = "#3a7bd5", "5th percentile" = "#d55e00", "95th percentile" = "#d55e00"), guide = "none") +
    ggplot2::scale_colour_manual(values = c("mean total" = "#3a7bd5", "5th percentile" = "#d55e00", "95th percentile" = "#d55e00"), guide = "none") +
    ggplot2::facet_wrap(~stratum, ncol = min(5L, length(lev))) + ggplot2::coord_cartesian(ylim = c(0, mx)) + ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(title = ttl, x = "Time", y = "Total score (sum of the items)",
                  subtitle = paste0("black = observed mean, 5th and 95th percentile of the total\n",
                                    "blue = simulated mean, orange = simulated 5th / 95th percentile (median and 5-95 % of the replicates)"))
  f <- file.path(vdir, if (nzchar(tag)) sprintf("VPC_subscore_%s.png", tag) else "VPC_total_score.png")
  suppressMessages(suppressWarnings(ggplot2::ggsave(f, p, width = min(18, 3 + 3.2 * min(5L, length(lev))), height = 3.2 * ceiling(length(lev) / 5) + 1.2, dpi = 130)))
  suppressMessages(suppressWarnings(print(p)))
  if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(f), silent = TRUE)
  invisible(res) }

# categorical covariates declared in a fitted model (covariate(X()) / fcovariate(X())) -> dataset columns
fm_model_catcovs <- function(m) {
  mf <- c(file.path(m$fit_dir, "fitted_model.mmdl"), m$mmdl)
  mf <- mf[!is.null(mf) & file.exists(mf)]
  txt <- if (length(mf)) readLines(mf[1], warn = FALSE) else if (file.exists(file.path(m$fit_dir, "test.mdl"))) readLines(file.path(m$fit_dir, "test.mdl"), warn = FALSE) else character(0)
  if (!length(txt)) return(data.frame(term = character(0), column = character(0)))
  pml <- tryCatch(parse_pml(paste(txt, collapse = "\n")), error = function(e) NULL)
  if (is.null(pml) || !length(pml$covariates)) return(data.frame(term = character(0), column = character(0)))
  cc <- pml$covariates[pml$cov_categorical]
  ml <- grep("^##MAP", txt, value = TRUE)
  pairs <- if (length(ml)) strsplit(trimws(sub("^##MAP", "", ml[1])), "[[:space:]]+")[[1]] else character(0)
  mp <- stats::setNames(sub("^[^=]*=", "", pairs), sub("=.*$", "", pairs))
  data.frame(term = cc, column = vapply(cc, function(x) if (!is.na(mp[x])) mp[[x]] else x, ""), stringsAsFactors = FALSE)
}

# declare VPC strata as categorical covariates (covariate(X()) + ##MAP X=X) so Pirana / RsNLME can
# stratify the VPC too; no effect on the estimates. inplace = FALSE -> copies <name>_strata.mdl/.mmdl
fm_add_catcovs <- function(mmdl, mdl = NULL, cols, inplace = FALSE) {
  cols <- cols[make.names(cols) == cols]
  if (!length(cols) || !file.exists(mmdl)) return(invisible(NULL))
  mm <- readLines(mmdl, warn = FALSE); i <- which(mm == "##MODEL")[1]
  if (is.na(i)) return(invisible(NULL))
  j <- grep("\\{[[:space:]]*$", mm); j <- j[j > i][1]
  if (is.na(j)) return(invisible(NULL))
  mm <- append(mm, sprintf("\tcovariate(%s())                  # categorical, used to stratify the VPC (no effect on the estimates)", cols), after = j)
  mi <- grep("^##MAP", mm)[1]
  if (!is.na(mi)) mm[mi] <- paste(mm[mi], paste0(cols, "=", cols, collapse = " "))
  k <- grep("^##", mm); k2 <- k[k > i][1]
  model_lines <- mm[(i + 1):(if (is.na(k2)) length(mm) else k2 - 1)]
  while (length(model_lines) && !nzchar(trimws(model_lines[length(model_lines)]))) model_lines <- model_lines[-length(model_lines)]
  out_mm  <- if (inplace) mmdl else sub("\\.mmdl$", "_strata.mmdl", mmdl, ignore.case = TRUE)
  out_mdl <- if (inplace && !is.null(mdl)) mdl else sub("\\.mmdl$", "_strata.mdl", mmdl, ignore.case = TRUE)
  if (!inplace) mm <- sub("^##Based on: .*$", paste0("##Based on: ", basename(out_mdl)), mm)
  writeLines(mm, out_mm); writeLines(model_lines, out_mdl)
  cat("   ", paste(cols, collapse = ", "), " declared as categorical covariate(s) for the VPC strata in:\n      ",
      out_mdl, "\n      ", out_mm, "\n", sep = "")
  invisible(c(mdl = out_mdl, mmdl = out_mm))
}
#<<< QC piece S30
#>>> QC piece S34: lines 7206-7261 of step3_make_mmdl_from_mdl.R

# VPC OF A FINISHED FIT, without fitting again: the fitted model of the fit folder (its .rds: model, final estimates, dataset,
# mapping incl. ADDL / II, engine settings) is simulated nrep times; only the strata are asked. Works for any RsNLME fit folder
# with an .rds (the app's runs, run_metamodel / Pirana runs). fit = the fit folder or its .rds file.
fm_vpc_existing <- function(fit, host = list(cores = 1L, mode = "None"), nrep = 200L, yscale = "Both", seed = 1234L) {
  if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) { cat("Certara.RsNLME is not installed -> no VPC.\n"); return(NULL) }
  fit <- normalizePath(fit, winslash = "/", mustWork = FALSE)
  rds <- if (grepl("\\.rds$", fit, ignore.case = TRUE)) fit else list.files(fit, "\\.rds$", full.names = TRUE)
  if (!length(rds) || !file.exists(rds[1])) { cat("No fitted model (.rds) in", fit, "-> no VPC.\n"); return(NULL) }
  rds <- rds[order(file.info(rds)$mtime, decreasing = TRUE)][1]
  fit_dir <- dirname(rds)
  if (!file.exists(file.path(fit_dir, "dmp.txt"))) {   # the final estimates are read from dmp.txt (written only by a finished fit)
    cat("This fit folder has no results (dmp.txt): the fit did not finish (stopped or failed) -> no VPC.\n   ", fit_dir, "\n"); return(NULL) }
  x <- tryCatch(readRDS(rds), error = function(e) NULL)
  if (is.null(x$model)) { cat("Cannot read the fitted model in", basename(rds), "-> no VPC.\n"); return(NULL) }
  .S3$dirs$extra <- unique(c(.S3$dirs$extra, dirname(fit_dir)))   # for RESULTS_INDEX.txt
  mod <- x$model
  label <- sub("_[0-9]{8}_[0-9]{6}$", "", sub("^fitmodel_", "", tools::file_path_sans_ext(basename(rds))))
  hr(paste("VPC OF A FINISHED FIT -", label))
  cat("Fit:", fit_dir, "\n")
  ov <- x$Overall %||% tryCatch(utils::read.csv(file.path(fit_dir, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(ov) && "-2LL" %in% names(ov)) cat(sprintf("   -2LL %s, RetCode %s\n", format(signif(ov[["-2LL"]][1], 8)), ov$RetCode[1] %||% "?"))
  cat("   The model is simulated with its final estimates (no new fit).\n")
  # dataset + mapping of the fit
  sdat <- as.data.frame(mod@inputData, stringsAsFactors = FALSE)
  if (!nrow(sdat)) { cat("The fitted model has no dataset -> no VPC.\n"); return(NULL) }
  cm <- mod@columnMapping@mapping
  map <- stats::setNames(vapply(cm, function(z) as.character(z@columnName)[1], ""), vapply(cm, function(z) as.character(z@variableName)[1], ""))
  idcol <- unname(map["id"]); tcol <- unname(map["time"])
  if (is.na(idcol) || is.na(tcol) || !all(c(idcol, tcol) %in% names(sdat))) { cat("ID / time columns not found in the mapping -> no VPC.\n"); return(NULL) }
  # dose points and observations are never strata (read from the model text)
  txt <- c(tryCatch(mod@statements, error = function(e) character(0)),
           unlist(lapply(file.path(fit_dir, c("test.mdl", "fitted_model.mmdl")), function(f) if (file.exists(f)) readLines(f, warn = FALSE))))
  txt <- gsub("#.*$|//.*$", "", unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE)))
  rx <- "^\\s*(dosepoint2?|observe|multi|count|event|LL|ordinal)\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$"
  io <- unique(sub(rx, "\\2", grep(rx, txt, value = TRUE)))
  excl <- unique(c(unname(map[intersect(names(map), io)]), unname(map[names(map) %in% c("id", "time")]),
                   intersect(names(sdat), c("ADDL", "II", "SS", "RATE", "EVID", "MDV", "CMT"))))
  m <- list(fit_dir = fit_dir, rds = rds, ncmt = NA_integer_)
  dcats <- fm_cats_of(sdat, idcol, excl = excl)
  mc <- tryCatch(fm_model_catcovs(m), error = function(e) data.frame(column = character(0)))
  inm <- dcats$name %in% mc$column
  dcats <- rbind(dcats[inm, , drop = FALSE], dcats[!inm, , drop = FALSE])
  cat(if (any(inm)) "VPC strata: categorical covariates of the model first, then the other dataset columns with a value for every subject:\n"
      else "VPC strata: dataset columns with a value for every subject (not dosepoints / observations):\n")
  vst <- if (nrow(dcats)) eda_ask_strata(dcats, "VPC") else character(0)
  t0 <- Sys.time()
  vdir <- fm_vpc(m, sdat, idcol, tcol, vst, host, yscale, label = label, nrep = as.integer(nrep), seed = seed)
  if (!is.null(vdir)) {
    writeLines(c(sprintf("VPC of the finished fit %s (no new fit; final estimates of %s)", fit_dir, basename(rds)),
                 sprintf("Replicates: %d, seed %d, strata: %s", as.integer(nrep), seed, if (length(vst)) paste(vst, collapse = " + ") else "none"),
                 sprintf("Made %s", format(Sys.time(), "%Y-%m-%d %H:%M"))), file.path(vdir, "READ_ME_VPC.txt"))
    cat(sprintf("\nVPC finished in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), vdir))
  }
  invisible(vdir)
}
#<<< QC piece S34
