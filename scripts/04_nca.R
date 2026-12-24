###############################################################################################
#  QC STEP 04 - Non-compartmental analysis (NCA)
#
#  Does:      AUC, Cmax, Tmax, terminal slope, CL and V for each subject, plus the naive
#             pooled NCA for sparse data.
#  Input:     The observations and doses set up in step 03
#  Output:    NCA_<response>_individual.csv, _summary.csv, _naive_pooled.csv,
#             NCA_settings.txt, mean profiles
#  Check:     One subject recomputed by hand or in Phoenix (functions nca_auc and nca_one):
#             AUC rule, points of the terminal slope
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: nca_auc, nca_one, nca_routes, nca_profiles, run_nca
###############################################################################################

#>>> QC piece S05: lines 1596-1893 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# NCA (non-compartmental analysis) - base R, no extra package needed
#   AUC: linear-up / log-down.  Lambda_z: best fit (adjusted R2) on >= 3
#   points after Cmax.  Extravascular -> CL/F, Vz/F.
# ----------------------------------------------------------------------------
nca_auc <- function(t, c) {
  if (length(t) < 2L) return(0)
  s <- 0
  for (i in seq_len(length(t) - 1L)) {
    dt <- t[i + 1L] - t[i]; c1 <- c[i]; c2 <- c[i + 1L]
    s <- s + if (c2 < c1 && c1 > 0 && c2 > 0) dt * (c1 - c2) / log(c1 / c2) else dt * (c1 + c2) / 2
  }
  s
}
nca_one <- function(t, c, dose, type) {
  o <- order(t); t <- t[o]; c <- c[o]
  k <- is.finite(t) & is.finite(c) & t >= 0; t <- t[k]; c <- c[k]
  na <- c(N_obs = length(t), Cmax = NA, Tmax = NA, C0 = NA, Clast = NA, Tlast = NA, AUClast = NA,
          Lambda_z = NA, Rsq_adj = NA, N_lambda_z = NA, HL_Lambda_z = NA, AUCINF = NA, AUC_pct_extrap = NA,
          CL = NA, Vz = NA, Cmax_D = NA, AUClast_D = NA, AUCINF_D = NA)
  if (length(t) < 2L || !any(c > 0)) return(na)
  c0 <- NA
  if (!any(t == 0)) {                     # concentration at the dose time
    if (type == "IV bolus") {
      p <- which(c > 0)[1:2]
      c0 <- if (!anyNA(p) && c[p[1]] > c[p[2]]) exp(log(c[p[1]]) - (log(c[p[1]]) - log(c[p[2]])) / (t[p[2]] - t[p[1]]) * t[p[1]]) else c[which(c > 0)[1]]
    } else c0 <- 0
    t <- c(0, t); c <- c(c0, c)
  } else if (type == "IV bolus") c0 <- c[t == 0][1]
  obs <- if (type == "IV bolus") seq_along(t)[-1] else seq_along(t)   # Cmax from observations
  im <- obs[which.max(c[obs])]; cmax <- c[im]; tmax <- t[im]
  il <- max(which(c > 0)); tlast <- t[il]; clast <- c[il]
  auc <- nca_auc(t[1:il], c[1:il])
  # lambda_z: points after Tmax (IV bolus: from Tmax), conc > 0
  cand <- which((if (type == "IV bolus") t >= tmax else t > tmax) & c > 0 & seq_along(t) <= il)
  lz <- NA; r2a <- NA; nl <- NA
  if (length(cand) >= 3L) {
    fits <- lapply(3:length(cand), function(n) {
      ix <- utils::tail(cand, n); f <- stats::lm(log(c[ix]) ~ t[ix]); sl <- unname(stats::coef(f)[2])
      r2 <- summary(f)$r.squared; ra <- 1 - (1 - r2) * (n - 1) / (n - 2)
      c(n = n, slope = sl, r2a = ra)
    })
    fits <- do.call(rbind, fits); fits <- fits[fits[, "slope"] < 0, , drop = FALSE]
    if (nrow(fits)) {
      best <- max(fits[, "r2a"]); ok <- fits[fits[, "r2a"] >= best - 1e-4, , drop = FALSE]
      sel <- ok[which.max(ok[, "n"]), ]
      lz <- -sel[["slope"]]; r2a <- sel[["r2a"]]; nl <- sel[["n"]]
    }
  }
  aucinf <- if (is.finite(lz)) auc + clast / lz else NA
  cl <- if (is.finite(aucinf) && aucinf > 0) dose / aucinf else NA
  c(N_obs = length(t) - (!is.na(c0) && !any(t[-1] == 0)), Cmax = cmax, Tmax = tmax, C0 = c0, Clast = clast, Tlast = tlast,
    AUClast = auc, Lambda_z = lz, Rsq_adj = r2a, N_lambda_z = nl, HL_Lambda_z = if (is.finite(lz)) log(2) / lz else NA,
    AUCINF = aucinf, AUC_pct_extrap = if (is.finite(aucinf)) 100 * (aucinf - auc) / aucinf else NA,
    CL = cl, Vz = if (is.finite(cl) && is.finite(lz)) cl / lz else NA,
    Cmax_D = cmax / dose, AUClast_D = auc / dose, AUCINF_D = if (is.finite(aucinf)) aucinf / dose else NA)
}

# dose routes = dosepoints of the step-2 mapping (e.g. Aa, A1), else AMT split by CMT
nca_routes <- function(S) {
  d <- S$data; cols <- names(d); routes <- list()
  dp <- S$dosepoints[S$dosepoints %in% cols]
  durc <- eda_find(cols, c("DUR", "DURATION", "Dur", "TINF")); ratec <- eda_find(cols, c("RATE"))
  dur_of <- function(k, a) {
    du <- if (nzchar(durc)) eda_num(d[[durc]][k]) else rep(NA, length(k))
    if (nzchar(ratec)) { r <- eda_num(d[[ratec]][k]); du <- ifelse(is.na(du) & is.finite(r) & r > 0, a / r, du) }
    du[is.na(du)] <- 0; du
  }
  if (length(dp)) {
    for (p in dp) { a <- eda_num(d[[p]]); k <- which(is.finite(a) & a > 0)
      if (length(k)) routes[[p]] <- list(label = p, rows = k, amt = a[k], dur = dur_of(k, a[k])) }
  } else {
    ac <- eda_find(cols, "AMT")
    if (nzchar(ac)) {
      a <- eda_num(d[[ac]]); k <- which(is.finite(a) & a > 0)
      ev <- eda_find(cols, "EVID"); if (nzchar(ev)) k <- k[eda_num(d[[ev]][k]) %in% c(1, 4)]
      cm <- eda_find(cols, "CMT")
      if (nzchar(cm) && length(unique(d[[cm]][k])) > 1L) {
        for (v in sort(unique(d[[cm]][k]))) { kk <- k[d[[cm]][k] == v]
          routes[[paste0("CMT ", v)]] <- list(label = paste0("CMT ", v), rows = kk, amt = a[kk], dur = dur_of(kk, a[kk]), cmt = v) }
      } else if (length(k)) routes[["AMT"]] <- list(label = "AMT", rows = k, amt = a[k], dur = dur_of(k, a[k]),
                                                    cmt = if (nzchar(cm)) d[[cm]][k[1]] else NA)
    }
  }
  routes
}

# one profile per subject and dose of the chosen route (first dose only, or every dose)
nca_profiles <- function(S, ob, route, all_routes, first_only) {
  d <- S$data; tt <- eda_num(d[[S$time]])
  alld <- do.call(rbind, lapply(all_routes, function(r) data.frame(.id = d[[S$id]][r$rows], .td = tt[r$rows], route = r$label)))
  rd <- data.frame(.id = d[[S$id]][route$rows], .td = tt[route$rows], amt = route$amt, dur = route$dur, .row = route$rows)
  rd <- rd[order(rd$.id, rd$.td), , drop = FALSE]
  n_prior <- 0L
  if (first_only) {
    rd <- rd[!duplicated(rd$.id), , drop = FALSE]
    prior <- vapply(seq_len(nrow(rd)), function(i) any(alld$.id == rd$.id[i] & alld$.td < rd$.td[i]), logical(1))
    n_prior <- sum(prior); rd <- rd[!prior, , drop = FALSE]
  }
  rd$dose_no <- ave(rd$.td, rd$.id, FUN = seq_along)
  prof <- lapply(seq_len(nrow(rd)), function(i) {
    nx <- alld$.td[alld$.id == rd$.id[i] & alld$.td > rd$.td[i]]
    tend <- if (length(nx)) min(nx) else Inf
    o <- ob[ob$.id == rd$.id[i] & ob$.t >= rd$.td[i] & ob$.t < tend, , drop = FALSE]
    if (!nrow(o)) return(NULL)
    o$.tad_nca <- o$.t - rd$.td[i]; o$.dose <- rd$amt[i]; o$.dose_no <- rd$dose_no[i]; o$.dose_row <- rd$.row[i]
    o
  })
  list(obs = do.call(rbind, prof), doses = rd, n_prior = n_prior)
}

run_nca <- function(S, eda_strata, yscale) {
  hr("NCA - NON-COMPARTMENTAL ANALYSIS")
  if (!ask_yn("Do you want an NCA?", TRUE)) return(invisible(NULL))
  resps <- unique(S$obs$.resp)
  # strata: per response, the EDA strata proposed one by one (else all categorical covariates)
  nst <- list()
  for (r in resps) {
    cat("\nNCA strata for ", r, ":\n", sep = "")
    es <- eda_strata[[r]]
    if (length(es)) {
      pick <- character(0)
      for (s in es) if (ask_yn(sprintf("  Use %s (EDA stratum) for the NCA of %s?", s, r), TRUE)) pick <- c(pick, s)
      nst[[r]] <- pick
    } else nst[[r]] <- eda_ask_strata(S$cats, sprintf("NCA of %s", r))
  }
  first_only <- ask_choice("NCA on which doses?\n  First dose = profile after the first dose only (no accumulation; usual choice)\n  All doses  = one profile per dose (dose to next dose)",
                           c("First dose only", "All doses"), "First dose only") == "First dose only"
  routes <- nca_routes(S)
  if (!length(routes)) { cat("No dose records found (dosepoint columns or AMT) -> no NCA.\n"); return(invisible(NULL)) }
  lab <- vapply(routes, function(r) sprintf("%s  (%d dose records, %d subjects, amounts %s%s)", r$label, length(r$rows),
                                            length(unique(S$data[[S$id]][r$rows])),
                                            paste(utils::head(sort(unique(signif(r$amt, 4))), 5), collapse = "/"),
                                            if (any(r$dur > 0)) ", infusion" else ""), "")
  k <- if (length(routes) == 1L) { cat("\nRoute (dosepoint):", lab, "\n"); 1L } else
    match(ask_choice("NCA on which route (dosepoint)? Only one route per NCA (IV proposed when there is one):", lab,
                     lab[{ iv <- which(vapply(routes, function(r) identical(r$label, "A1") || any(r$dur > 0), TRUE)); if (length(iv)) iv[1] else 1L }]), lab)
  route <- routes[[k]]
  obs_cmt <- if (nzchar(eda_find(names(S$obs), "CMT"))) S$obs[[eda_find(names(S$obs), "CMT")]][1] else NA
  type_def <- if (any(route$dur > 0)) "IV infusion" else
    if (grepl("^Aa$|ORAL|PO|SC|IP|IM|EV|DEPOT|GUT", route$label, ignore.case = TRUE) ||
        (!is.null(route$cmt) && !is.na(route$cmt) && !is.na(obs_cmt) && route$cmt != obs_cmt)) "Extravascular" else "IV bolus"
  type <- ask_choice(sprintf("Administration type of %s (for C0, CL vs CL/F):", route$label),
                     c("IV bolus", "IV infusion", "Extravascular"), type_def)
  base_dir <- file.path(S$out, "NCA"); dir.create(base_dir, showWarnings = FALSE)
  pars <- c("Cmax", "Tmax", "AUClast", "AUCINF", "HL_Lambda_z", "Lambda_z", "AUC_pct_extrap", "CL", "Vz",
            "Cmax_D", "AUClast_D", "AUCINF_D")
  rename <- function(x) { if (type == "Extravascular") { x[x == "CL"] <- "CL_F"; x[x == "Vz"] <- "Vz_F" }; x }
  res <- list()
  for (r in resps) {
    hr(sprintf("NCA of %s - %s, %s", r, route$label, if (first_only) "first dose" else "all doses"))
    ob <- S$obs[S$obs$.resp == r, , drop = FALSE]
    blq <- eda_find(names(ob), c("BLQ", "BQL", "CENS")); if (nzchar(blq)) ob <- ob[!(eda_num(ob[[blq]]) %in% 1), , drop = FALSE]
    P <- nca_profiles(S, ob, route, routes, first_only)
    if (P$n_prior) cat("   ", P$n_prior, " subject(s) excluded: another dose was given before the first ", route$label, " dose.\n", sep = "")
    if (is.null(P$obs) || !nrow(P$obs)) { cat("   no observations after", route$label, "doses for", r, "\n"); next }
    rdir <- file.path(base_dir, r); dir.create(rdir, showWarnings = FALSE)
    st <- nst[[r]]
    # which stratum levels (e.g. which doses) the NCA is run on
    if (length(st)) {
      lab <- do.call(paste, c(lapply(st, function(s) paste(s, "=", P$obs[[s]])), sep = ", "))
      ordl <- do.call(order, lapply(st, function(s) P$obs[[s]]))
      lv <- unique(lab[ordl])
      nsub <- vapply(lv, function(x) length(unique(P$obs$.id[lab == x])), integer(1))
      cat(sprintf("\nLevels of %s with %s data (%s):\n", paste(st, collapse = " + "), route$label,
                  if (first_only) "first dose" else "all doses"))
      for (j in seq_along(lv)) {
        am <- sort(unique(signif(P$obs$.dose[lab == lv[j]], 4)))
        cat(sprintf("  %d) %s   (%d subjects; %s amount used for the NCA: %s)\n", j, lv[j], nsub[j], route$label,
                    paste(utils::head(am, 4), collapse = "/")))
      }
      repeat {
        a <- ask(sprintf("NCA of %s on which levels? numbers, comma-separated (Enter = all)", r), "", allow_blank = TRUE)
        if (!nzchar(a)) { keep <- lv; break }
        kk <- suppressWarnings(as.integer(trimws(strsplit(a, "[,; ]+")[[1]])))
        if (length(kk) && !anyNA(kk) && all(kk %in% seq_along(lv))) { keep <- lv[unique(kk)]; break }
        cat("  -> invalid choice.\n")
      }
      P$obs <- P$obs[lab %in% keep, , drop = FALSE]
      cat("   NCA on:", paste(keep, collapse = "; "), "\n")
    }
    key <- unique(P$obs[, c(".id", ".dose_no", ".dose", ".dose_row")])
    ind <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
      o <- P$obs[P$obs$.id == key$.id[i] & P$obs$.dose_no == key$.dose_no[i], , drop = FALSE]
      v <- nca_one(o$.tad_nca, o$.y, key$.dose[i], type)
      row <- data.frame(ID = key$.id[i], Dose_no = key$.dose_no[i], Dose = key$.dose[i], check.names = FALSE)
      if (length(st)) row <- cbind(row, S$data[key$.dose_row[i], st, drop = FALSE])
      cbind(row, as.data.frame(t(v), check.names = FALSE))
    }))
    names(ind) <- rename(names(ind))
    names(ind)[names(ind) == "Dose"] <- paste0("Amount_", gsub("[^A-Za-z0-9]+", "", route$label))
    utils::write.csv(ind, file.path(rdir, sprintf("NCA_%s_individual.csv", r)), row.names = FALSE)
    pp <- rename(pars); pp <- pp[pp %in% names(ind)]
    summ <- do.call(rbind, lapply(c("", st), function(g) {
      grp <- if (nzchar(g)) factor(ind[[g]]) else factor(rep("All", nrow(ind)))
      do.call(rbind, lapply(levels(grp), function(lv) {
        ix <- grp == lv
        do.call(rbind, lapply(pp, function(p) data.frame(Stratum = if (nzchar(g)) paste(g, "=", lv) else "All",
                                                         Parameter = p, t(signif(eda_stats_vec(ind[[p]][ix]), 4)), check.names = FALSE)))
      }))
    }))
    utils::write.csv(summ, file.path(rdir, sprintf("NCA_%s_summary.csv", r)), row.names = FALSE)
    show <- summ[summ$Parameter %in% rename(c("Cmax", "Tmax", "AUClast", "AUCINF", "HL_Lambda_z", "CL", "Vz")),
                 c("Stratum", "Parameter", "N", "Mean", "CV_pct", "GeoMean", "Median", "Min", "Max")]
    cat("   profiles:", nrow(ind), " (subjects:", length(unique(ind$ID)), ")  lambda_z estimated:", sum(is.finite(ind$Lambda_z)), "\n\n")
    show$N <- as.integer(show$N)
    num <- vapply(show, is.double, logical(1))
    show[num] <- lapply(show[num], function(v) formatC(v, digits = 4, format = "fg", flag = "#"))
    print(show, row.names = FALSE, right = TRUE)
    # CL and V (what the model needs), per stratum - dose = amount in the dosepoint column
    clc <- rename("CL"); vc <- rename("Vz")
    labi <- if (length(st)) do.call(paste, c(lapply(st, function(s) paste(s, "=", ind[[s]])), sep = ", ")) else rep("All", nrow(ind))
    oi <- if (length(st)) do.call(order, lapply(st, function(s) ind[[s]])) else seq_len(nrow(ind))
    cv <- do.call(rbind, lapply(unique(c("All", labi[oi])), function(lv) {
      ii <- if (lv == "All") rep(TRUE, nrow(ind)) else labi == lv
      g <- function(v) { v <- v[ii]; v <- v[is.finite(v) & v > 0]; if (length(v)) signif(exp(mean(log(v))), 4) else NA }
      data.frame(Stratum = lv, N = sum(ii & is.finite(ind[[clc]])), CL = g(ind[[clc]]), V = g(ind[[vc]]))
    }))
    names(cv)[3:4] <- c(clc, sub("^Vz", "V", vc))
    cat(sprintf("\n   %s and %s for the model (geometric means; dose = %s amount, CL = amount/AUCINF, V = CL/lambda_z):\n",
                names(cv)[3], names(cv)[4], route$label))
    print(cv, row.names = FALSE)
    # mean profile by stratum (used for the plot and the naive pooled NCA)
    {
      o <- P$obs
      # x for the means: nominal time if it matches the actual time after THIS dose, else binned actual times
      bin_t <- function(x) { u <- sort(unique(x)); g <- cumsum(c(TRUE, diff(u) > pmax(0.15 * u[-1], 1e-6)))
                             stats::ave(x, g[match(x, u)], FUN = stats::median) }
      nt <- if (nzchar(S$ntime)) eda_num(o[[S$ntime]]) else NULL
      use_nt <- !is.null(nt) && mean(abs(nt - o$.tad_nca) <= 0.1 * pmax(o$.tad_nca, 0.05), na.rm = TRUE) > 0.8
      o$.xn <- if (use_nt) nt else bin_t(o$.tad_nca)
      o$.str <- if (length(st)) do.call(paste, c(lapply(st, function(s) paste(s, "=", o[[s]])), sep = ", ")) else "All"
      ordv <- if (length(st)) do.call(order, lapply(st, function(s) { v <- o[[s]]; if (is.numeric(v)) v else as.character(v) })) else seq_len(nrow(o))
      o$.str <- factor(o$.str, levels = unique(o$.str[ordv]))
      o$.grp <- paste(o$.id, o$.dose_no)
      mn <- stats::aggregate(.y ~ .xn + .str, data = o, FUN = function(v) c(m = mean(v), s = stats::sd(v), n = length(v)))
      mn <- data.frame(.xn = mn$.xn, .str = factor(mn$.str, levels = levels(o$.str)), m = mn$.y[, "m"], s = mn$.y[, "s"], n = mn$.y[, "n"])
    }
    # naive pooled NCA = NCA of the mean profile of each stratum (THE result for sparse sampling)
    pooled <- do.call(rbind, lapply(levels(o$.str), function(lv) {
      mm <- mn[mn$.str == lv, , drop = FALSE]; mm <- mm[order(mm$.xn), , drop = FALSE]
      am <- stats::median(o$.dose[o$.str == lv])
      v <- nca_one(mm$.xn, mm$m, am, type)
      data.frame(Stratum = lv, Amount = am, N_profiles = length(unique(o$.grp[o$.str == lv])), t(v), check.names = FALSE)
    }))
    names(pooled) <- rename(names(pooled))
    names(pooled)[names(pooled) == "Amount"] <- paste0("Amount_", gsub("[^A-Za-z0-9]+", "", route$label))
    utils::write.csv(pooled, file.path(rdir, sprintf("NCA_%s_naive_pooled.csv", r)), row.names = FALSE)
    sparse <- stats::median(ind$N_obs, na.rm = TRUE) < 4 || mean(is.finite(ind$Lambda_z)) < 0.5
    if (sparse) {
      cat("\n   SPARSE sampling (median", stats::median(ind$N_obs, na.rm = TRUE), "samples per profile, lambda_z in",
          sum(is.finite(ind$Lambda_z)), "of", nrow(ind), "profiles):\n",
          "   individual NCA is not reliable -> use the NAIVE POOLED NCA (mean profile per stratum):\n")
    } else cat("\n   Naive pooled NCA (mean profile per stratum), for comparison:\n")
    pc <- intersect(c("Stratum", "N_profiles", rename(c("Cmax", "Tmax", "AUClast", "AUCINF", "HL_Lambda_z", "CL", "Vz"))), names(pooled))
    pshow <- pooled[, pc, drop = FALSE]
    nm <- vapply(pshow, is.double, logical(1))
    pshow[nm] <- lapply(pshow[nm], function(v) formatC(v, digits = 4, format = "fg", flag = "#"))
    print(pshow, row.names = FALSE, right = TRUE)
    # plot: mean (SD) + individual profiles faint
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      th <- ggplot2::theme_bw(base_size = 11)
      for (lg in c(FALSE, TRUE)[c(yscale %in% c("Linear", "Both"), yscale %in% c("Log", "Both"))]) {
        oo <- if (lg) o[o$.y > 0, ] else o; mm <- if (lg) mn[mn$m > 0, ] else mn
        p <- ggplot2::ggplot() +
          ggplot2::geom_line(data = oo, ggplot2::aes(.tad_nca, .y, group = .grp), colour = "grey70", alpha = 0.5) +
          ggplot2::geom_errorbar(data = mm, ggplot2::aes(.xn, ymin = pmax(m - s, if (lg) m / 10 else -Inf), ymax = m + s, colour = .str), width = 0) +
          ggplot2::geom_line(data = mm, ggplot2::aes(.xn, m, colour = .str), linewidth = 1) +
          ggplot2::geom_point(data = mm, ggplot2::aes(.xn, m, colour = .str), size = 2) +
          th + ggplot2::theme(legend.position = "top") +
          ggplot2::labs(title = sprintf("%s - mean (SD) after %s %s%s", r, if (first_only) "the first" else "each", route$label, if (lg) " - log" else ""),
                        x = eda_lab("Time after dose", .S3$tcol), y = eda_lab(r), colour = NULL, caption = "grey = individual profiles used in the NCA")
        if (length(st)) p <- p + ggplot2::facet_wrap(~.str, scales = "free")
        if (lg) p <- p + ggplot2::scale_y_log10()
        nf <- length(unique(o$.str)); w <- if (nf > 1) min(18, 4 + 3 * ceiling(sqrt(nf))) else 9; h <- if (nf > 1) min(14, 3 + 2.6 * ceiling(nf / ceiling(sqrt(nf)))) else 6
        suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(rdir, sprintf("NCA_%s_mean_profile%s.png", r, if (lg) "_log" else "")), p, width = w, height = h, dpi = 130)))
        suppressMessages(suppressWarnings(print(p)))
      }
    }
    writeLines(c(sprintf("NCA of %s", r), paste("Route:", route$label, "-", type), paste("Doses:", if (first_only) "first dose only" else "all doses"),
                 paste("Strata:", if (length(st)) paste(st, collapse = ", ") else "none"),
                 if (P$n_prior) paste("Excluded (dose before the first", route$label, "dose):", P$n_prior, "subject(s)"),
                 if (nzchar(blq)) paste("BLQ records (", blq, "= 1) excluded"),
                 paste0("Dose = amount in the dosepoint column ", route$label,
                        " (units of the dosepoint, not the DOSE covariate): CL = Amount/AUCINF, *_D = per unit of that amount."),
                 "AUC: linear-up / log-down. Lambda_z: best fit (adjusted R2, >= 3 points after Cmax).",
                 "Files: NCA_<resp>_individual.csv (one row per subject/dose), NCA_<resp>_summary.csv (statistics by stratum),",
                 "       NCA_<resp>_naive_pooled.csv (NCA of the mean profile per stratum; use it for sparse sampling).",
                 if (sparse) "SPARSE sampling detected: individual NCA not reliable -> use the naive pooled NCA.",
                 if (type == "Extravascular") "CL_F / Vz_F = apparent values (bioavailability unknown).",
                 if (length(resps) > 1L) "Several responses: for a metabolite, CL/Vz are relative to the PARENT dose (they include the fraction metabolised)."),
               file.path(rdir, "NCA_settings.txt"))
    cat("   NCA results in", rdir, "\n")
    res[[r]] <- list(ind = ind, pooled = pooled, obs = o, st = st, sparse = sparse)
  }
  invisible(list(res = res, route = route, routes = routes, type = type, first_only = first_only))
}
#<<< QC piece S05
