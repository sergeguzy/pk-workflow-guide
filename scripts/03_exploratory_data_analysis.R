###############################################################################################
#  QC STEP 03 - Exploratory data analysis (EDA)
#
#  Does:      Dataset set-up, descriptive statistics and concentration-time plots, overall
#             and by stratum.
#  Input:     RsNLME dataset (.csv)
#  Output:    <response>_summary_*.csv, covariate tables, plots (.png, .pdf)
#  Check:     N, mean, SD, median recomputed for one time point; records left out (missing,
#             MDV = 1)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: eda_is_missing, eda_cov_complete, eda_find, eda_ask_col, eda_ask_cols,
#             eda_num, eda_read_units, eda_lab, eda_ask_dosepoints, eda_setup,
#             eda_ask_strata, eda_stats_vec, eda_by, eda_descriptive, eda_plots
###############################################################################################

#>>> QC piece S04: lines 1134-1596 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# 5b. NO .mdl YET  ->  Pirana (stop) or R: EDA (exploratory data analysis)
#     Generic for any PK dataset with continuous response(s). Each response
#     (e.g. parent, metabolite) is explored SEPARATELY with the same questions.
# ----------------------------------------------------------------------------
# columns that are never covariates (NONMEM / RsNLME structure, times, dates)
EDA_STRUCT <- c("ID", "TIME", "MDV", "EVID", "CMT", "AMT", "RATE", "DUR", "ADDL", "II", "SS",
                "DV", "DVID", "BLQ", "BQL", "LLOQ", "ULOQ", "CENS", "LIMIT", "ORIG_ROW", "RECN", "ROW",
                "RECORD_TYPE", "LNDV", "C")
EDA_TIMELIKE <- "^(N?TA?D|N?TIME|NOMTIME|NTPD|NT|TSFD|TSLD|TALD|DAY|ATIME|RTIME|ADATE|DATE|DTC|CLOCK|VISIT)$"

# a covariate is usable (stratum) only if EVERY subject has at least one non-missing value;
# empty, ".", NA, -99, -999 and "missing" count as missing
eda_is_missing <- function(v) is.na(v) | tolower(trimws(as.character(v))) %in% c("", ".", "na", "nan", "missing", "-99", "-999")
eda_cov_complete <- function(v, id) all(tapply(!eda_is_missing(v), id, any))

eda_find <- function(cols, cands) {
  for (cc in cands) { h <- cols[toupper(cols) == toupper(cc)]; if (length(h)) return(h[1]) }
  ""
}
eda_ask_col <- function(q, cols, default = "", allow_blank = FALSE) {
  msg <- ""
  repeat {
    a <- ask(paste0(msg, q), default, allow_blank = allow_blank)
    if (!nzchar(a)) return("")
    h <- cols[toupper(cols) == toupper(a)]
    if (length(h)) return(h[1])
    # the reason goes INTO the next question so it is visible in the app too (not only in the console log)
    msg <- paste0("'", a, "' is not a column of this dataset (columns: ", paste(cols, collapse = ", "), "). ")
    cat("  -> ", msg, "\n", sep = "")
  }
}
eda_ask_cols <- function(q, cols, default = "") {
  msg <- ""
  repeat {
    a <- ask(paste0(msg, q), default)
    v <- trimws(strsplit(a, "[,; ]+")[[1]]); v <- v[nzchar(v)]
    h <- vapply(v, function(x) { m <- cols[toupper(cols) == toupper(x)]; if (length(m)) m[1] else NA_character_ }, "")
    if (length(h) && !anyNA(h)) return(unique(unname(h)))
    msg <- paste0("Not a column of this dataset: ", paste(v[is.na(h)], collapse = ", "),
                  " (columns: ", paste(cols, collapse = ", "), "). ")
    cat("  -> ", msg, "\n", sep = "")
  }
}
eda_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
# units of the dataset columns from its define file (<dataset>_define.csv: name, description, units; written by step 2), for the
# axes of the plots: "CObs (mg/L)". No define file or no unit: the name alone
eda_read_units <- function(data_path) { f <- paste0(tools::file_path_sans_ext(data_path), "_define.csv"); if (!file.exists(f)) return(character(0))
  x <- tryCatch(utils::read.csv(f, colClasses = "character", check.names = FALSE, na.strings = character(0), encoding = "UTF-8"), error = function(e) NULL)
  if (is.null(x) || ncol(x) < 3L) return(character(0)); u <- trimws(x[[3]]); k <- nzchar(u) & validUTF8(u); stats::setNames(u[k], trimws(x[[1]][k])) }
eda_lab <- function(name, col = name) { u <- .S3$units[col]; if (length(u) == 1L && !is.na(u)) sprintf("%s (%s)", name, u) else name }

# MAPPING when there is no step-2 mapping next to the dataset (RsNLME dataset used as is, or NONMEM dataset)
#   (ID, time and response(s) are asked just before, in eda_setup)
#   - MDV column (or none)
#   - how the doses are coded:
#       one column per dosepoint (RsNLME): column of the A1 doses (IV into the central compartment) and/or
#                                          column of the Aa doses (extravascular, first-order absorption)
#       AMT + CMT (NONMEM)               : one route question per dosing CMT (A1 / Aa / not used)
#   - IV infusion of A1: bolus / duration column / rate column (-> DUR = amount / rate)
#   Columns are added only when needed (A1 / Aa named as the model terms, DUR); then the dataset is saved as
#   <name>_dosepoints.csv. A <dataset>_mapping.rds is written next to the dataset used -> found next time.
eda_ask_dosepoints <- function(d, data_path, id, tcol, resp, mdv) {
  cols <- names(d); changed <- FALSE
  hr("MAPPING - dosing (no step-2 mapping found next to the dataset; Enter = default)")
  pos_col <- function(cc) any(eda_num(d[[cc]]) > 0, na.rm = TRUE)
  dpl <- cols[grepl("^A([0-9]+|a)$", cols, ignore.case = TRUE) & vapply(cols, pos_col, logical(1))]
  ac0 <- eda_find(cols, c("AMT", "DOSE"))
  how <- c("One column per dosepoint (RsNLME dataset, e.g. A1 and/or Aa)", "AMT (+ CMT) column (NONMEM dataset)")
  how_ch <- ask_choice("How are the doses coded in the dataset?", how, if (length(dpl) || !nzchar(ac0)) how[1] else how[2])
  used <- character(0); route_txt <- ""
  if (how_ch == how[1]) {
    num_pos <- cols[vapply(cols, pos_col, logical(1)) & !cols %in% c(id, tcol, resp, mdv)]
    cat("Columns with positive values:", paste(num_pos, collapse = ", "), "\n")
    repeat {
      d1 <- eda_find(dpl, c("A1", "Ac", "A0"))
      da <- eda_find(dpl, "Aa"); if (!nzchar(da)) da <- setdiff(dpl, d1)[1]; if (is.na(da)) da <- ""
      c1 <- eda_ask_col("Column with the doses into A1 = IV into the central compartment (blank = no IV dose)", cols, d1, allow_blank = TRUE)
      ca <- eda_ask_col("Column with the doses into Aa = extravascular, first-order absorption (blank = no such dose)", cols, da, allow_blank = TRUE)
      if (!nzchar(c1) && !nzchar(ca)) { cat("  -> at least one dose column is needed.\n"); next }
      if (nzchar(c1) && identical(c1, ca)) { cat("  -> A1 and Aa need two different columns.\n"); next }
      break
    }
    for (pr in list(c("A1", c1), c("Aa", ca))) if (nzchar(pr[2])) {
      if (pr[2] != pr[1]) {                      # the model term is the column name -> copy under the term name
        if (pr[1] %in% cols) cat("   note: column", pr[1], "is replaced by the values of", pr[2], "\n")
        d[[pr[1]]] <- eda_num(d[[pr[2]]]); changed <- TRUE
      }
      used <- c(used, pr[1])
    }
    route_txt <- paste(c(if (nzchar(c1)) paste0("A1 = ", c1), if (nzchar(ca)) paste0("Aa = ", ca)), collapse = "; ")
    k <- integer(0); cm <- ""; a <- NULL; ac <- if (nzchar(c1)) c1 else ca
  } else {
  ac <- eda_ask_col("Dose amount column", cols, ac0)
  a <- eda_num(d[[ac]]); k <- which(is.finite(a) & a > 0)
  ev <- eda_find(cols, "EVID"); if (nzchar(ev)) k <- k[eda_num(d[[ev]][k]) %in% c(1, 4)]
  if (!length(k)) { cat("No dose record (", ac, " > 0) found -> no dosepoints.\n", sep = ""); return(list(d = d, path = data_path, dose = character(0))) }
  cm <- eda_ask_col("Compartment column (CMT; blank = none, all doses go to the same place)", cols, eda_find(cols, c("CMT", "CMP", "PCMT")), allow_blank = TRUE)
  grp <- if (nzchar(cm)) as.character(d[[cm]][k]) else rep("all", length(k))
  lv <- sort(unique(grp))
  # observation compartment (default route: dose CMT = observation CMT -> IV, else absorption)
  obs_cmt <- if (nzchar(cm)) {
    ok <- is.finite(eda_num(d[[resp[1]]])) & (if (nzchar(mdv)) !(eda_num(d[[mdv]]) %in% 1) else TRUE) & !(seq_len(nrow(d)) %in% k)
    u <- unique(as.character(d[[cm]][ok])); if (length(u)) u[1] else NA } else NA
  opts <- c("IV into the central compartment  -> A1",
            "Extravascular, first-order absorption  -> Aa",
            "Not a dose for this model (ignore)")
  cat(sprintf("Dose records: %d (column %s%s).\n", length(k), ac, if (nzchar(cm)) paste0(", by ", cm) else ""))
  repeat {
    route <- character(0)
    for (g in lv) {
      n <- sum(grp == g)
      def <- if (length(lv) == 1L) (if (!is.na(obs_cmt) && g != obs_cmt) opts[2] else opts[1])
             else if (!is.na(obs_cmt)) (if (g == obs_cmt) opts[1] else opts[2])
             else if (g == lv[1]) opts[2] else opts[1]
      q <- if (g == "all") sprintf("Route of the doses (%d records):", n)
           else sprintf("Route of the doses into %s = %s (%d records, amounts %s):", cm, g, n,
                        paste(utils::head(sort(unique(signif(a[k][grp == g], 4))), 6), collapse = ", "))
      route[g] <- c("A1", "Aa", "")[match(ask_choice(q, opts, def), opts)]
    }
    used <- route[nzchar(route)]
    if (!length(used)) { cat("  -> at least one route is needed.\n"); next }
    if (any(duplicated(used))) { cat("  -> each dosepoint (A1, Aa) can be used for one", if (nzchar(cm)) cm else "route", "only. Please answer again.\n"); next }
    break
  }
  for (p in used) { v <- rep(NA_real_, nrow(d)); kk <- k[route[grp] == p]; v[kk] <- a[kk]; d[[p]] <- v }
  changed <- TRUE
  route_txt <- paste(sprintf("%s%s -> %s", if (nzchar(cm)) paste0(cm, " = ") else "", names(used), used), collapse = "; ")
  used <- unname(used)
  }
  # ---- IV infusion of A1: bolus / duration column / rate column ----
  # the first model reads the duration from a column named DUR / Dur / DURATION / TINF
  if ("A1" %in% used) {
    kk <- which(is.finite(eda_num(d$A1)) & eda_num(d$A1) > 0)
    durc <- cols[grepl("dur|tinf", cols, ignore.case = TRUE) & vapply(cols, function(cc) any(eda_num(d[[cc]][kk]) > 0, na.rm = TRUE), logical(1))]
    ratec <- cols[grepl("rate", cols, ignore.case = TRUE) & vapply(cols, function(cc) any(eda_num(d[[cc]][kk]) > 0, na.rm = TRUE), logical(1))]
    io <- c("Bolus (no infusion)", "Infusion - duration column", "Infusion - rate column (duration = amount / rate)")
    inf <- ask_choice("A1 doses (IV): bolus or infusion?", io, if (length(durc)) io[2] else if (length(ratec)) io[3] else io[1])
    if (inf != io[1]) {
      isdur <- inf == io[2]
      cc <- eda_ask_col(if (isdur) "  Infusion duration column" else "  Infusion rate column", cols,
                        if (isdur) (if (length(durc)) durc[1] else "") else (if (length(ratec)) ratec[1] else ""))
      v <- eda_num(d[[cc]][kk])
      du <- if (isdur) v else ifelse(is.finite(v) & v > 0, eda_num(d$A1[kk]) / v, 0)
      known <- eda_find(cols, c("DUR", "Dur", "DURATION", "TINF"))
      if (isdur && nzchar(known) && identical(known, cc)) {
        cat("   infusion duration column:", cc, "\n")
      } else {
        dd <- rep(NA_real_, nrow(d)); dd[kk] <- du
        tgt <- if (nzchar(known)) known else "DUR"
        d[[tgt]] <- dd; changed <- TRUE
        cat(sprintf("   infusion duration of the A1 doses written to column %s%s\n", tgt,
                    if (isdur) paste0(" (from ", cc, ")") else paste0(" (= amount / ", cc, ")")))
      }
    } else {
      known <- eda_find(cols, c("DUR", "Dur", "DURATION", "TINF"))
      if (nzchar(known) && any(eda_num(d[[known]][kk]) > 0, na.rm = TRUE)) {
        d[[known]][kk] <- 0; changed <- TRUE
        cat("   bolus: the", known, "values of the A1 doses are set to 0\n")
      }
    }
  }
  cat("   dosing:", route_txt, "\n")
  if (changed) {
    newp <- file.path(dirname(data_path), paste0(tools::file_path_sans_ext(basename(data_path)), "_dosepoints.csv"))
    utils::write.csv(d, newp, row.names = FALSE, na = ".")
    data_path <- normalizePath(newp, winslash = "/")
    cat("   dataset with the dosing columns for the model (used from now on):\n   ", data_path, "\n")
  }
  saveRDS(list(id_col = id, time_col = tcol, mdv_col = if (nzchar(mdv)) mdv else NULL,
               responses = lapply(resp, function(r) list(name = r)),
               dosing = lapply(used, function(p) list(dosepoint = p)), dosing_text = route_txt,
               written_by = "step 3 (mapping questions)"),
          file.path(dirname(data_path), paste0(tools::file_path_sans_ext(basename(data_path)), "_mapping.rds")))
  list(d = d, path = data_path, dose = used)
}

# dataset + columns (uses the step-2 mapping .rds next to the dataset if present)
eda_setup <- function() {
  # the dataset step 2 wrote into the current project (a .csv with its _mapping.rds), newest first: proposed
  ph <- tryCatch(pkwf_project_home(), error = function(e) "")
  s2 <- if (nzchar(ph) && dir.exists(ph)) list.files(ph, "_mapping\\.rds$", full.names = TRUE) else character(0)
  s2 <- sub("_mapping\\.rds$", ".csv", s2); s2 <- s2[file.exists(s2)]
  s2 <- s2[order(file.info(s2)$mtime, decreasing = TRUE)]
  data_path <- ""
  if (!is.null(.S3$tr_preset$data) && file.exists(.S3$tr_preset$data)) {          # translated from NONMEM: no question
    data_path <- .S3$tr_preset$data; cat("Dataset translated from NONMEM:", normalizePath(data_path, winslash = "/"), "\n")
  } else if (nzchar(fin <- tryCatch(pkwf_final_dataset(), error = function(e) ""))) { data_path <- fin
  } else if (length(s2) && ask_yn(sprintf("Use the dataset of step 2: %s ?", normalizePath(s2[1], winslash = "/")), TRUE)) data_path <- s2[1]
  if (!nzchar(data_path))
    data_path <- ask_file("Select the dataset for the EDA (RsNLME dataset from step 2, or a NONMEM dataset)",
                          exts = c("csv", "txt", "dat"), start_dir = if (nzchar(ph) && dir.exists(ph)) ph else getwd(), filter_name = "Dataset")
  d <- utils::read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  if (grepl("^#", names(d)[1])) names(d)[1] <- sub("^#\\s*", "", names(d)[1])
  cols <- names(d)
  cat("Dataset:", basename(data_path), "(", nrow(d), "rows x", ncol(d), "columns )\n")
  .S3$units <- eda_read_units(data_path); k <- intersect(cols, names(.S3$units))
  if (length(k)) cat("   units (define file):", paste(vapply(k, eda_lab, ""), collapse = ", "), "\n")
  mp <- NULL
  mf <- file.path(dirname(data_path), paste0(tools::file_path_sans_ext(basename(data_path)), "_mapping.rds"))
  if (file.exists(mf)) { mp <- tryCatch(readRDS(mf), error = function(e) NULL); if (!is.null(mp)) cat("   mapping found (step 2 or an earlier step 3):", basename(mf), "\n") }

  id_def   <- if (!is.null(mp$id_col) && mp$id_col %in% cols) mp$id_col else eda_find(cols, c("ID", "SUBJ", "SUBJECT", "USUBJID"))
  time_def <- if (!is.null(mp$time_col) && mp$time_col %in% cols) mp$time_col else eda_find(cols, c("TIME", "TAFD", "TSFD", "ATIME"))
  resp_mp  <- if (!is.null(mp$responses)) unlist(lapply(mp$responses, `[[`, "name")) else character(0)
  resp_mp  <- resp_mp[resp_mp %in% cols]
  resp_def <- if (length(resp_mp)) paste(resp_mp, collapse = ", ") else eda_find(cols, c("DV", "CObs", "CONC", "CP", "Y", "OBS"))
  dose_mp  <- if (!is.null(mp$dosing)) unlist(lapply(mp$dosing, `[[`, "dosepoint")) else character(0)

  hr("EDA - columns of the dataset (Enter = default)")
  id   <- eda_ask_col("Subject ID column", cols, id_def)
  tcol <- eda_ask_col("Time column", cols, time_def); .S3$tcol <- tcol
  resp <- eda_ask_cols("Response column(s) - continuous; several = comma list (e.g. PARENT, MET)", cols, resp_def)
  mdv  <- eda_find(cols, c(if (!is.null(mp$mdv_col)) mp$mdv_col, "MDV"))
  evid <- eda_find(cols, c("EVID"))
  if (is.null(mp)) {        # no mapping -> propose, the user can change it
    mdv  <- eda_ask_col("MDV column (1 = observation not used in the fit; blank = none)", cols, mdv, allow_blank = TRUE)
    evid <- eda_ask_col("EVID column (0 = observation, 1/4 = dose; blank = none)", cols, evid, allow_blank = TRUE)
  }
  split <- ""
  if (length(resp) == 1L) {   # one DV column holding several responses (NONMEM style)?
    sc <- eda_find(cols, c("DVID", "CMT", "YTYPE"))
    if (nzchar(sc)) {
      ob <- d[is.finite(eda_num(d[[resp]])) & (if (nzchar(mdv)) eda_num(d[[mdv]]) %in% 0 else TRUE), , drop = FALSE]
      if (length(unique(ob[[sc]])) > 1L)
        split <- eda_ask_col(sprintf("Response '%s' has several values of %s (%s). Split the response by which column? (blank = no split)",
                                     resp, sc, paste(sort(unique(ob[[sc]])), collapse = ", ")), cols, sc, allow_blank = TRUE)
    }
  }
  # no mapping (or the user wants to change it) -> dosing questions here; adds the columns and saves the dataset
  dose_ok <- dose_mp[dose_mp %in% cols]
  if (length(dose_ok))
    cat(sprintf("\nDosing from the mapping: %s\n", if (!is.null(mp$dosing_text) && nzchar(mp$dosing_text)) mp$dosing_text else paste(dose_ok, collapse = ", ")))
  if (!length(dose_ok) || !ask_yn("Keep this dosing mapping? (n = answer the dosing questions again)", TRUE)) {
    dq <- eda_ask_dosepoints(d, data_path, id, tcol, resp, mdv)
    d <- dq$d; data_path <- dq$path; dose_mp <- dq$dose; cols <- names(d)
  }
  tad  <- eda_find(cols, c("TAD", "TSLD", "TALD"))
  ntim <- eda_find(cols, c("NTAD", "NTIME", "NOMTIME", "NTPD", "NT"))
  dose_cols <- unique(c(dose_mp, eda_find(cols, "AMT")))

  # observations in long format: one row per observation, column .resp = response name
  keep_row <- rep(TRUE, nrow(d))
  if (nzchar(mdv))  keep_row <- keep_row & !(eda_num(d[[mdv]]) %in% 1)
  if (nzchar(evid)) keep_row <- keep_row & (is.na(eda_num(d[[evid]])) | eda_num(d[[evid]]) %in% 0)
  obs <- do.call(rbind, lapply(resp, function(r) {
    y <- eda_num(d[[r]]); k <- keep_row & is.finite(y)
    if (!any(k)) return(NULL)
    o <- d[k, , drop = FALSE]; o$.y <- y[k]
    o$.resp <- if (nzchar(split)) paste0(r, "_", split, o[[split]]) else r
    o
  }))
  if (is.null(obs) || !nrow(obs)) stop("No observation rows found for: ", paste(resp, collapse = ", "), call. = FALSE)
  obs$.id <- obs[[id]]; obs$.t <- eda_num(obs[[tcol]])

  # categorical covariate candidates: 2..12 levels, not structural / time-like / response / dose
  excl <- c(id, tcol, resp, mdv, evid, split, tad, ntim, dose_cols)
  cand <- setdiff(cols, excl)
  cand <- cand[!toupper(cand) %in% EDA_STRUCT & !grepl(EDA_TIMELIKE, toupper(cand)) &
               !grepl("_NM$|^RATE|^DUR|^AMT|^MDV|^EVID|^CMT|^DVID|ORIG", toupper(cand))]
  info <- lapply(cand, function(cc) {
    v <- d[[cc]]; u <- sort(unique(v[!is.na(v)]))
    if (length(u) < 2L || length(u) > 12L) return(NULL)
    if (!eda_cov_complete(v, d[[id]])) return(NULL)   # every subject needs a (non-missing) value
    per_subj <- tapply(v, d[[id]], function(z) length(unique(z[!is.na(z)])) <= 1L)
    data.frame(name = cc, n = length(u),
               levels = paste0(paste(utils::head(u, 8), collapse = ", "), if (length(u) > 8) ", ..." else ""),
               within = mean(per_subj, na.rm = TRUE) < 0.95, stringsAsFactors = FALSE)
  })
  cats <- do.call(rbind, info)
  if (is.null(cats)) cats <- data.frame(name = character(0), n = integer(0), levels = character(0), within = logical(0))
  # continuous covariates (for the descriptive statistics): numeric, > 12 values, constant within subject
  conts <- Filter(function(cc) {
    v <- eda_num(d[[cc]]); if (sum(is.finite(v)) < 2L || length(unique(v[is.finite(v)])) <= 12L) return(FALSE)
    mean(tapply(v, d[[id]], function(z) length(unique(z[is.finite(z)])) <= 1L), na.rm = TRUE) >= 0.95
  }, setdiff(cand, cats$name))

  cat("\nSubjects:", length(unique(d[[id]])), "  responses:", paste(unique(obs$.resp), collapse = ", "), "\n")
  cat("Categorical covariates found:", if (nrow(cats)) paste(cats$name, collapse = ", ") else "none", "\n")
  cat("Continuous covariates found :", if (length(conts)) paste(conts, collapse = ", ") else "none", "\n")
  stem <- tools::file_path_sans_ext(basename(data_path))
  # where ALL the results of this session go (EDA, NCA, models, fits, GOF, VPC, FINAL folders)
  base <- dirname(data_path)
  cat("\nAll results of this session (EDA, NCA, models, fits, GOF, VPC, FINAL) go into one place.\n",
      "Default: next to the dataset:  ", base, "\n", sep = "")
  if (!ask_yn("Save the results next to the dataset?", TRUE)) {
    base <- ask_dir("Folder where the results are saved", base)
    dir.create(base, recursive = TRUE, showWarnings = FALSE)
    base <- normalizePath(base, winslash = "/")
    cat("   results go to:", base, "\n")
  }
  # keyed by the chosen folder: after Back + another folder, the EDA goes to the NEW folder (it stayed in the first one)
  out <- .s3_dir(paste0("eda|", base), function() {
    i <- 1L
    repeat { o <- file.path(base, sprintf("eda_%s_%02d", stem, i)); if (!dir.exists(o)) break; i <- i + 1L }
    o
  })
  list(data = d, path = data_path, obs = obs, id = id, time = tcol, tad = tad, ntime = ntim,
       cats = cats, conts = conts, dosepoints = dose_mp, out = normalizePath(out, winslash = "/"), base = base,
       resp_cols = resp, mdv = mdv)
}

# ask the strata one categorical covariate at a time
eda_ask_strata <- function(cats, what) {
  if (!nrow(cats)) { cat("   (no categorical covariate in the dataset)\n"); return(character(0)) }
  cat("   (Enter = no, y = yes, q = no more strata)\n")
  pick <- character(0)
  for (k in seq_len(nrow(cats))) {
    repeat {
      a <- tolower(trimws(.read_line(sprintf("  Stratify the %s by %s  (%d levels: %s%s)? [y/N/q]: ", what,
                                             cats$name[k], cats$n[k], cats$levels[k],
                                             if (cats$within[k]) "; changes within subject" else ""))))
      if (a %in% c("", "n", "no", "y", "yes", "q")) break
      cat("  -> please answer y, n or q.\n")
    }
    if (a == "q") break
    if (a %in% c("y", "yes")) pick <- c(pick, cats$name[k])
  }
  if (length(pick)) cat("   strata chosen:", paste(pick, collapse = ", "), "\n")
  pick
}

eda_stats_vec <- function(y) {
  y <- y[is.finite(y)]; p <- y[y > 0]
  if (!length(y)) return(c(N = 0, Mean = NA, SD = NA, CV_pct = NA, GeoMean = NA, Median = NA, Min = NA, Max = NA))
  m <- mean(y); s <- if (length(y) > 1) stats::sd(y) else NA
  c(N = length(y), Mean = m, SD = s, CV_pct = if (is.finite(s) && m != 0) 100 * s / m else NA,
    GeoMean = if (length(p)) exp(mean(log(p))) else NA, Median = stats::median(y), Min = min(y), Max = max(y))
}
eda_by <- function(df, y, groups, id) {
  key <- if (length(groups)) interaction(df[groups], drop = TRUE, sep = " | ") else factor(rep("All", nrow(df)))
  res <- lapply(split(seq_len(nrow(df)), key), function(ix)
    c(N_subjects = length(unique(df[[id]][ix])), eda_stats_vec(df[[y]][ix])))
  out <- data.frame(Stratum = names(res), do.call(rbind, res), row.names = NULL, check.names = FALSE)
  num <- vapply(out, is.numeric, logical(1)); out[num] <- lapply(out[num], function(v) signif(v, 4)); out
}

eda_descriptive <- function(S, ob, rname, rdir, strata) {
  sd_dir <- file.path(rdir, "descriptive_statistics"); dir.create(sd_dir, showWarnings = FALSE, recursive = TRUE)
  d <- S$data; id <- S$id
  subj <- d[!duplicated(d[[id]]), , drop = FALSE]
  nps <- table(ob$.id)
  ov <- c(sprintf("Response %s: %d observations in %d subjects (%d-%d per subject, median %g)",
                  rname, nrow(ob), length(nps), min(nps), max(nps), stats::median(as.numeric(nps))),
          sprintf("Time range of observations: %g - %g", min(ob$.t, na.rm = TRUE), max(ob$.t, na.rm = TRUE)),
          sprintf("Values <= 0: %d", sum(ob$.y <= 0)))
  blq <- eda_find(names(ob), c("BLQ", "BQL", "CENS"))
  if (nzchar(blq)) ov <- c(ov, sprintf("BLQ flagged (%s = 1): %d", blq, sum(eda_num(ob[[blq]]) %in% 1)))
  writeLines(ov, file.path(sd_dir, "overview.txt")); cat(paste0("   ", ov), sep = "\n")
  tabs <- list(All = eda_by(ob, ".y", character(0), ".id"))
  for (s in strata) tabs[[s]] <- eda_by(ob, ".y", s, ".id")
  for (n in names(tabs)) {
    f <- file.path(sd_dir, sprintf("%s_summary_%s.csv", rname, if (n == "All") "overall" else paste0("by_", n)))
    utils::write.csv(tabs[[n]], f, row.names = FALSE)
    cat("\n  ", rname, if (n == "All") "- all data" else paste("- by", n), "\n"); print(tabs[[n]], row.names = FALSE)
  }
  # by (nominal) time
  tcol <- if (nzchar(S$ntime)) S$ntime else if (length(unique(ob$.t)) <= 30L) S$time else ""
  if (nzchar(tcol)) {
    for (g in c("", strata)) {
      tb <- eda_by(ob, ".y", c(if (nzchar(g)) g, tcol), ".id")
      utils::write.csv(tb, file.path(sd_dir, sprintf("%s_summary_by_%s%s.csv", rname, tcol, if (nzchar(g)) paste0("_and_", g) else "")), row.names = FALSE)
    }
    cat("   summaries by", tcol, "written (csv).\n")
  } else cat("   no nominal time column and many distinct times -> no summary by time.\n")
  # covariates, one row per subject (subjects with this response)
  sb <- subj[subj[[id]] %in% unique(ob$.id), , drop = FALSE]
  cv <- list()
  for (cc in S$cats$name) {
    t1 <- as.data.frame(table(Level = sb[[cc]], useNA = "ifany")); t1$Pct <- round(100 * t1$Freq / sum(t1$Freq), 1)
    cv[[length(cv) + 1L]] <- data.frame(Covariate = cc, t1, check.names = FALSE)
  }
  if (length(cv)) utils::write.csv(do.call(rbind, cv), file.path(sd_dir, sprintf("%s_categorical_covariates_subjects.csv", rname)), row.names = FALSE)
  if (length(S$conts)) {
    ct <- do.call(rbind, lapply(c("", strata), function(g) do.call(rbind, lapply(S$conts, function(cc) {
      sb$.v <- eda_num(sb[[cc]]); x <- eda_by(sb, ".v", if (nzchar(g)) g else character(0), id)
      data.frame(Covariate = cc, x, check.names = FALSE)
    }))))
    utils::write.csv(ct, file.path(sd_dir, sprintf("%s_continuous_covariates_subjects.csv", rname)), row.names = FALSE)
    cat("   covariate summaries (one row per subject) written (csv).\n")
  }
  invisible(tabs)
}

eda_plots <- function(S, ob, rname, rdir, by_id, strata, yscale = "Both") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) { cat("   ggplot2 is not installed -> no plots. install.packages('ggplot2')\n"); return(invisible(NULL)) }
  pl_dir <- file.path(rdir, "plots"); dir.create(pl_dir, showWarnings = FALSE, recursive = TRUE)
  gg <- ggplot2::ggplot; A <- ggplot2::aes; th <- ggplot2::theme_bw(base_size = 11)
  do_lin <- yscale %in% c("Linear", "Both"); do_log <- yscale %in% c("Log", "Both")
  ob <- ob[order(ob$.id, ob$.t), , drop = FALSE]
  # records flagged below the limit of quantification (BLQ / CENS = 1) are left out of the plots, as in the NCA and the
  # model preview: their value is the LLOQ (or 0), not a measured concentration
  blq <- eda_find(names(ob), c("BLQ", "BQL", "CENS"))
  if (nzchar(blq)) { nb <- sum(eda_num(ob[[blq]]) %in% 1)
    if (nb) { ob <- ob[!(eda_num(ob[[blq]]) %in% 1), , drop = FALSE]; cat(sprintf("   %d record(s) flagged %s = 1 (below the LLOQ) left out of the plots.\n", nb, blq)) } }
  ob$.grp <- ob$.id                       # lines: one per subject (vs time)
  ob$.grp_tad <- ob$.id                   # lines: one per subject AND dose (vs TAD)
  xs <- c(Time = ".t")
  if (nzchar(S$tad)) {
    ob$.tad <- eda_num(ob[[S$tad]]); xs <- c(xs, "Time after dose" = ".tad")
    dn <- ave(ob$.tad, ob$.id, FUN = function(z) cumsum(c(TRUE, diff(z) < 0)))   # new dose when TAD drops
    ob$.grp_tad <- paste(ob$.id, dn)
  }
  if (nzchar(S$ntime)) ob$.nt <- eda_num(ob[[S$ntime]])
  pos <- ob[ob$.y > 0, , drop = FALSE]
  if (do_log && !nrow(pos)) { cat("   no value > 0 -> no log plots.\n"); do_log <- FALSE }
  base <- function(dd, xv, xl, ttl) {
    g <- if (xv == ".tad") ".grp_tad" else ".grp"
    p <- gg(dd, A(.data[[xv]], .y, group = .data[[g]])) +
      ggplot2::geom_line(alpha = 0.35, colour = "grey30") + ggplot2::geom_point(alpha = 0.4, size = 0.9, colour = "grey20") +
      th + ggplot2::labs(title = ttl, x = eda_lab(xl, .S3$tcol), y = eda_lab(rname))
    if (xv == ".tad" && nzchar(S$ntime)) {   # median by nominal time (red)
      p <- p + ggplot2::stat_summary(ggplot2::aes(x = .nt, y = .y, group = 1), fun = stats::median, geom = "line",
                                     colour = "red", linewidth = 1, inherit.aes = FALSE) +
        ggplot2::labs(caption = paste("red line = median by", S$ntime))
    }
    p
  }
  save2 <- function(p, file, w = 9, h = 6)
    suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(pl_dir, file), p, width = w, height = h, dpi = 130)))
  # one plot in the chosen scale(s): returns the plots made
  make <- function(xv, xl, ttl, file, s = NULL) {
    out <- list(); w <- 9; h <- 6
    if (!is.null(s)) { nf <- nlevels(factor(ob[[s]])); w <- min(18, 4 + 3 * ceiling(sqrt(nf))); h <- min(14, 3 + 2.6 * ceiling(nf / ceiling(sqrt(nf)))) }
    fac <- if (!is.null(s)) ggplot2::facet_wrap(stats::as.formula(paste0("~`", s, "`")), scales = "free") else NULL
    if (do_lin) { p <- base(ob, xv, xl, ttl) + fac; save2(p, paste0(file, ".png"), w, h); out$lin <- p }
    if (do_log) { p <- base(pos, xv, xl, paste(ttl, "(log)")) + fac + ggplot2::scale_y_log10(); save2(p, paste0(file, "_log.png"), w, h); out$log <- p }
    out
  }
  shown <- list()
  for (k in seq_along(xs)) {
    xv <- xs[[k]]; xl <- names(xs)[k]; tag <- if (xv == ".t") "time" else "TAD"
    m <- make(xv, xl, sprintf("%s vs %s - all subjects", rname, tolower(xl)), sprintf("%s_vs_%s", rname, tag))
    if (xv == ".t") shown <- c(shown, m)
    for (s in strata) {
      m <- make(xv, xl, sprintf("%s vs %s - by %s", rname, tolower(xl), s), sprintf("%s_vs_%s_by_%s", rname, tag, s), s)
      if (xv == ".t") shown <- c(shown, m)
    }
  }
  if (by_id) {   # individual profiles, 16 subjects per page
    ids <- unique(ob$.id); pages <- split(ids, ceiling(seq_along(ids) / 16))
    for (lg in c(FALSE, TRUE)[c(do_lin, do_log)]) {
      dd <- if (lg) pos else ob
      grDevices::pdf(file.path(pl_dir, sprintf("%s_individual_by_ID%s.pdf", rname, if (lg) "_log" else "")), width = 11, height = 8.5)
      for (pg in seq_along(pages)) {
        sub <- dd[dd$.id %in% pages[[pg]], , drop = FALSE]
        if (!nrow(sub)) next
        p <- gg(sub, A(.t, .y)) + ggplot2::geom_line(colour = "steelblue") + ggplot2::geom_point(size = 1.1) +
          ggplot2::facet_wrap(~.id, ncol = 4, scales = "free") + th +
          ggplot2::labs(title = sprintf("%s - individual profiles by %s (page %d/%d)%s", rname, S$id, pg, length(pages), if (lg) " - log" else ""),
                        x = eda_lab("Time", .S3$tcol), y = eda_lab(rname))
        if (lg) p <- p + ggplot2::scale_y_log10()
        suppressMessages(suppressWarnings(print(p)))
      }
      grDevices::dev.off()
    }
    cat("   individual profiles by", S$id, ":", length(ids), "subjects,", length(pages), "page(s) per PDF.\n")
  }
  for (p in shown) if (!is.null(p)) suppressMessages(suppressWarnings(print(p)))
  cat("   plots written to", pl_dir, "\n")
  invisible(NULL)
}
#<<< QC piece S04
