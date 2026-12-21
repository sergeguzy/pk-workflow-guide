###############################################################################################
#  QC STEP 02 - Column mapping: the dataset columns the model uses
#
#  Does:      Reads the model file, finds its dose points, covariates and observations, and
#             links each one to a dataset column. Also the output tables.
#  Input:     Model file (.mdl), dataset (.csv)
#  Output:    The ##MAP and ##TABLES lines of the .mmdl
#  Check:     ID, time, dose and observation columns; units; covariates
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: strip_pml_comments, extract_list_tokens, extract_first_ident,
#             extract_statements, parse_pml, default_col, edit_mapping, build_mapping,
#             split_top_level, ask_times, ask_names, ask_table
###############################################################################################

#>>> QC piece S02: lines 571-981 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# 1. PML parsing helpers (generic, regex based)
# ----------------------------------------------------------------------------
strip_pml_comments <- function(txt) {
  txt <- gsub("/\\*.*?\\*/", " ", txt, perl = TRUE)          # /* ... */
  txt <- gsub("(#|//)[^\n]*", "", txt, perl = TRUE)          # # ... and // ...
  txt
}

# all names inside   keyword( a, b(), c )   (possibly several statements)
extract_list_tokens <- function(txt, keyword) {
  m <- regmatches(txt, gregexpr(paste0("\\b", keyword, "\\s*\\(((?:[^()]|\\(\\))*)\\)"),
                                txt, perl = TRUE))[[1]]
  if (length(m) == 0L) return(character(0))
  inner <- sub(paste0("^\\s*", keyword, "\\s*\\("), "", m, perl = TRUE)
  inner <- sub("\\)\\s*$", "", inner)
  toks  <- trimws(unlist(strsplit(inner, ",")))
  toks[nzchar(toks)]
}

# first identifier of each   keyword( NAME ...   statement
extract_first_ident <- function(txt, keyword) {
  m <- regmatches(txt, gregexpr(paste0("\\b", keyword, "\\s*\\(\\s*[A-Za-z_][A-Za-z0-9_]*"),
                                txt, perl = TRUE))[[1]]
  unique(sub(paste0("^.*\\(\\s*"), "", m))
}

# full text of each  keyword( ... )  statement, balanced parentheses
extract_statements <- function(txt, keyword) {
  out <- character(0)
  starts <- gregexpr(paste0("\\b", keyword, "\\s*\\("), txt, perl = TRUE)[[1]]
  if (starts[1] == -1) return(out)
  chars <- strsplit(txt, "")[[1]]
  for (s in starts) {
    i <- s + attr(starts, "match.length")[which(starts == s)] - 1L
    depth <- 0L
    for (j in i:length(chars)) {
      if (chars[j] == "(") depth <- depth + 1L
      if (chars[j] == ")") { depth <- depth - 1L; if (depth == 0L) break }
    }
    out <- c(out, paste(chars[s:j], collapse = ""))
  }
  out
}

parse_pml <- function(model_text) {
  txt <- strip_pml_comments(model_text)

  # covariates (categorical ones have "()" in the declaration)
  cov_raw <- c(extract_list_tokens(txt, "covariate"),
               extract_list_tokens(txt, "fcovariate"),
               extract_list_tokens(txt, "interpolate"))
  cov_cat <- grepl("\\(\\s*\\)", cov_raw)
  covs    <- trimws(gsub("\\(\\s*\\)", "", cov_raw))
  keep    <- !duplicated(covs) & nzchar(covs)
  covs <- covs[keep]; cov_cat <- cov_cat[keep]

  # dose points
  dose_stmts  <- extract_statements(txt, "dosepoint")
  dose2_stmts <- extract_statements(txt, "dosepoint2")
  dose_name <- function(s) sub("^\\s*dosepoint2?\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", s)
  doses  <- unique(vapply(dose_stmts,  dose_name, ""))
  doses2 <- unique(vapply(dose2_stmts, dose_name, ""))

  # infusion info per dose statement: does the model define duration= / rate= ?
  # and is it a covariate (-> mapped as covariate) or a structural parameter?
  covs_all <- trimws(gsub("\\(\\s*\\)", "", cov_raw))
  dose_info <- do.call(rbind, lapply(c(dose_stmts, dose2_stmts), function(s) {
    n2   <- grepl("^\\s*dosepoint2", s)
    d    <- dose_name(s)
    term <- if (!n2 && d %in% doses2) paste0(d, "_1") else
            if (n2 && d %in% doses) paste0(d, "_2") else d
    kind <- if (grepl("\\bduration\\s*=", s)) "duration" else
            if (grepl("\\brate\\s*=", s)) "rate" else "none"
    expr <- if (kind == "none") "" else
      trimws(sub(paste0("^.*\\b", kind, "\\s*=\\s*"), "", s, perl = TRUE))
    expr <- sub("\\s*,\\s*[A-Za-z]+\\s*=.*$", "", expr)           # cut next option
    expr <- gsub("^\\(+|\\)+$", "", trimws(expr))
    ids  <- regmatches(expr, gregexpr("[A-Za-z_][A-Za-z0-9_]*", expr))[[1]]
    src  <- if (kind == "none") "data or none" else
            if (length(ids) && all(ids %in% covs_all)) "covariate" else "model parameter"
    data.frame(dose = d, term = term, n = if (n2) 2L else 1L, kind = kind,
               expr = expr, source = src, stringsAsFactors = FALSE)
  }))
  if (is.null(dose_info)) dose_info <- data.frame(dose = character(0), term = character(0),
    n = integer(0), kind = character(0), expr = character(0), source = character(0))
  inf_free <- dose_info$term[dose_info$kind == "none"]

  # observations / responses
  obs_stmts <- extract_statements(txt, "observe")
  obs <- unique(sub("^\\s*observe\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", obs_stmts,
                    perl = TRUE))
  bql_obs <- unique(sub("^\\s*observe\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1",
                        obs_stmts[grepl(",\\s*bql\\b", obs_stmts)], perl = TRUE))
  # prediction used in the observe statement, e.g. CObs = C + ... -> C
  obs_pred <- vapply(obs_stmts, function(s) {
    rhs <- sub("^[^=]*=\\s*", "", s)
    id  <- regmatches(rhs, regexpr("[A-Za-z_][A-Za-z0-9_]*", rhs))
    if (length(id)) id else NA_character_
  }, "")
  for (kw in c("multi", "LL", "count", "ordinal", "event"))
    obs <- c(obs, extract_first_ident(txt, kw))
  obs <- unique(obs[nzchar(obs)])

  # other info
  model_name <- sub("^\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*\\(.*$", "\\1",
                    strsplit(trimws(txt), "\n")[[1]][1])
  has_time <- grepl("\\b(deriv|dosepoint|urinecpt|delay|transit)\\s*\\(", txt) ||
              grepl("\\bt\\b", txt)
  stparms <- unique(unlist(lapply(extract_statements(txt, "stparm"), function(s)
    regmatches(s, gregexpr("\\b[A-Za-z_][A-Za-z0-9_]*(?=\\s*=)", s, perl = TRUE))[[1]])))
  derivs  <- extract_first_ident(txt, "deriv")
  assigned <- unique(sub("\\s*=.*$", "", trimws(grep(
    "^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", strsplit(txt, "\n")[[1]], value = TRUE))))

  list(model_name = model_name, covariates = covs, cov_categorical = cov_cat,
       doses = doses, doses2 = doses2, dose_info = dose_info, inf_free = inf_free,
       observations = obs, bql_obs = bql_obs,
       obs_pred = unique(na.omit(unname(obs_pred))),
       has_time = has_time, stparms = stparms, derivs = derivs,
       assigned = assigned)
}

# ----------------------------------------------------------------------------
# 2. Mapping helpers
# ----------------------------------------------------------------------------
default_col <- function(term, cols, extra = character(0)) {
  for (cand in c(term, extra)) {
    hit <- cols[cols == cand]
    if (length(hit)) return(hit[1])
    hit <- cols[tolower(cols) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  ""
}

# Show the mapping table; let the user accept or edit every row.
# map = data.frame(term, role, column, required)
edit_mapping <- function(map, cols, force_edit = FALSE) {
  show <- function() {
    cat(sprintf("\n  %-3s %-18s %-28s %s\n", "#", "Model term", "Role", "Dataset column"))
    cat("  ", strrep("-", 72), "\n", sep = "")
    for (i in seq_len(nrow(map))) {
      col <- if (nzchar(map$column[i])) map$column[i] else
               if (map$required[i]) "<< NOT MAPPED - required >>" else "(not used)"
      cat(sprintf("  %-3d %-18s %-28s %s\n", i, map$term[i], map$role[i], col))
    }
  }
  cat("\nDataset columns:\n  ", paste(cols, collapse = ", "), "\n", sep = "")
  repeat {
    show()
    missing_req <- map$required & !nzchar(map$column)
    if (!force_edit && !any(missing_req) && ask_yn("\nAccept this mapping?", TRUE)) break
    force_edit <- FALSE
    if (any(missing_req))
      cat("\nRequired terms are not mapped: ",
          paste(map$term[missing_req], collapse = ", "), "\n", sep = "")
    cat("\nEdit each row: press Enter to keep the value shown,",
        "type a column name to change it,",
        "or type '-' to clear an optional item (= not used / not written).\n")
    for (i in seq_len(nrow(map))) {
      repeat {
        ans <- ask(sprintf("  %s (%s)", map$term[i], map$role[i]),
                   default = map$column[i], allow_blank = TRUE)
        if (ans == "-" || !nzchar(ans)) {
          if (map$required[i]) { cat("    -> required, please give a column.\n"); next }
          map$column[i] <- ""; break
        }
        parts <- trimws(strsplit(ans, ",")[[1]])
        bad <- parts[!parts %in% cols]
        if (length(bad)) {
          fix <- vapply(bad, function(b) default_col(b, cols), "")
          if (all(nzchar(fix))) { parts[match(bad, parts)] <- fix; bad <- character(0) }
        }
        if (length(bad)) { cat("    -> not in dataset:", paste(bad, collapse = ", "), "\n"); next }
        if (length(parts) > 1 && map$role[i] != "id (subject)") {
          cat("    -> only one column allowed here.\n"); next
        }
        map$column[i] <- paste(parts, collapse = ","); break
      }
    }
  }
  map
}

build_mapping <- function(pml, data, sim = FALSE, time_hint = NULL) {
  cols <- names(data)
  # the time column chosen in step 2 (e.g. TAFD, with a TIME column also in the data) comes first
  th <- if (length(time_hint) == 1 && !is.na(time_hint) && time_hint %in% cols) time_hint else character(0)
  rows <- list()
  add  <- function(term, role, col, required)
    rows[[length(rows) + 1L]] <<- data.frame(term = term, role = role, column = col,
                                             required = required, stringsAsFactors = FALSE)

  add("id", "id (subject)", default_col("ID", cols, c("SUBJ", "SUBJECT", "USUBJID")), TRUE)
  if (pml$has_time) add("time", "time", if (length(th)) th else default_col("TIME", cols, c("TAFD", "T")), TRUE)

  di <- pml$dose_info
  n_dose_terms <- nrow(di)
  for (k in seq_len(nrow(di))) {
    add(di$term[k], if (di$n[k] == 2) "dose (dosepoint2 amount)" else "dose (amount)",
        default_col(di$term[k], cols, c(di$dose[k], if (n_dose_terms == 1) "AMT")), TRUE)
  }

  # ---- infusion rate / duration -------------------------------------------
  # model defines it:  covariate  -> mapped below as that covariate
  #                    parameter  -> nothing to map
  # model does not define it -> offer Rate OR Duration only if the dataset has
  #                             a rate/duration-like column (else not written)
  inf_cov <- character(0)
  if (nrow(di)) {
    cat("\nInfusion handling per dosepoint (from the .mdl):\n")
    for (k in seq_len(nrow(di))) {
      if (di$kind[k] != "none") {
        cat(sprintf("  %-10s %s = %s  -> %s\n", di$term[k], di$kind[k], di$expr[k],
                    if (di$source[k] == "covariate") "covariate, mapped with the covariates"
                    else "structural/model parameter, nothing to map"))
        if (di$source[k] == "covariate")
          inf_cov[regmatches(di$expr[k], gregexpr("[A-Za-z_][A-Za-z0-9_]*", di$expr[k]))[[1]]] <-
            paste0("covariate (", di$kind[k], " of ", di$term[k], ")")
      } else {
        cat(sprintf("  %-10s no rate/duration in model -> bolus, or Rate/Duration from data\n", di$term[k]))
      }
    }
  }
  rate_like <- cols[grepl("rate", cols, ignore.case = TRUE)]
  dur_like  <- cols[grepl("^(dur|duration|tinf)|_dur(ation)?$|duration", cols, ignore.case = TRUE)]
  for (term in pml$inf_free) {
    # pre-selected only when a column is named for this dosepoint (e.g. A1_Rate)
    r_def <- default_col(paste0(term, "_Rate"), cols)
    d_def <- default_col(paste0(term, "_Duration"), cols)
    if (!length(rate_like) && !length(dur_like)) next          # nothing in data -> skip silently
    cat(sprintf("\nDataset has rate/duration-like columns: %s\n",
                paste(unique(c(rate_like, dur_like)), collapse = ", ")))
    choices <- c("None (bolus)", if (length(rate_like)) "Rate", if (length(dur_like)) "Duration")
    def <- if (nzchar(r_def)) "Rate" else if (nzchar(d_def)) "Duration" else "None (bolus)"
    if (!def %in% choices) def <- "None (bolus)"
    pick <- ask_choice(sprintf("Infusion for dosepoint %s taken from the data? (only one of Rate / Duration)", term),
                       choices, def)
    if (pick == "Rate")
      add(paste0(term, "_Rate"), paste0("infusion rate of ", term),
          if (nzchar(r_def)) r_def else rate_like[1], TRUE)
    if (pick == "Duration")
      add(paste0(term, "_Duration"), paste0("infusion duration of ", term),
          if (nzchar(d_def)) d_def else dur_like[1], TRUE)
  }

  for (k in seq_along(pml$covariates)) {
    cv <- pml$covariates[k]
    role <- if (!is.na(inf_cov[cv])) inf_cov[[cv]] else
            if (pml$cov_categorical[k]) "covariate (categorical)" else "covariate"
    add(cv, role, default_col(cv, cols), TRUE)
  }
  # number of usable observation values in a column (on MDV = 0 rows if an MDV column exists)
  mdv_def <- default_col("MDV", cols)
  obs_row <- if (nzchar(mdv_def)) suppressWarnings(as.numeric(data[[mdv_def]])) %in% 0 else rep(TRUE, nrow(data))
  n_vals <- function(col) sum(!is.na(suppressWarnings(as.numeric(data[[col]]))) & obs_row)
  for (o in pml$observations) {
    cand <- default_col(o, cols, if (length(pml$observations) == 1) "DV")
    if (nzchar(cand) && n_vals(cand) == 0) cand <- ""      # never propose an EMPTY column
    add(o, if (sim) "observation (template)" else "observation", cand, !sim)
  }
  for (o in pml$bql_obs)
    add(paste0(o, "BQL"), "BQL flag (optional)", default_col(paste0(o, "BQL"), cols, "BLQ"), FALSE)

  # optional engine columns: written only when mapped
  add("MDV",  "missing DV flag (optional)",   default_col("MDV",  cols), FALSE)
  add("ADDL", "additional doses (optional)",  default_col("ADDL", cols, c("ADDDOSE", "ADDDOSES", "NADDL", "NADD", "ADD_DOSES")), FALSE)
  add("II",   "dosing interval (optional)",   default_col("II",   cols, c("TAU", "INTERVAL", "DOSINT", "DOSE_INT", "DOSING_INTERVAL")), FALSE)
  add("SS",   "steady state (optional)",      default_col("SS",   cols, c("STEADYSTATE", "STEADY_STATE")), FALSE)

  map <- do.call(rbind, rows)
  problem <- FALSE
  repeat {
    map <- edit_mapping(map, cols, force_edit = problem)
    problem <- TRUE           # any 'next' below = go straight to editing the rows
    get <- function(t) map$column[map$term == t]
    if (nzchar(get("ADDL")) && !nzchar(get("II"))) {
      cat("\n  -> ADDL is mapped but II is not: II is required with ADDL.\n"); next
    }
    if (nzchar(get("SS")) && !nzchar(get("II"))) {
      cat("\n  -> SS is mapped but II is not: II is required with SS.\n"); next
    }
    # ---- data checks: observation columns must contain observations ----------
    mdv_col <- get("MDV")
    use_row <- if (length(mdv_col) == 1 && nzchar(mdv_col))
      suppressWarnings(as.numeric(data[[mdv_col]])) %in% 0 else rep(TRUE, nrow(data))
    bad <- character(0)
    obs_rows <- map[grepl("^observation", map$role) & nzchar(map$column), , drop = FALSE]
    for (i in seq_len(nrow(obs_rows))) {
      v <- suppressWarnings(as.numeric(data[[obs_rows$column[i]]]))
      n <- sum(!is.na(v) & use_row)
      cat(sprintf("  check: %s -> %s : %d observation(s)%s\n", obs_rows$term[i], obs_rows$column[i], n,
                  if (length(mdv_col) == 1 && nzchar(mdv_col)) paste0(" with ", mdv_col, " = 0") else ""))
      if (!sim && n == 0) bad <- c(bad, sprintf("%s -> %s has NO observations (column empty%s)",
        obs_rows$term[i], obs_rows$column[i],
        if (length(mdv_col) == 1 && nzchar(mdv_col)) paste0(" or all ", mdv_col, " = 1") else ""))
    }
    cov_rows <- map[grepl("^covariate", map$role) & nzchar(map$column), , drop = FALSE]
    for (i in seq_len(nrow(cov_rows)))
      if (all(is.na(data[[cov_rows$column[i]]]) | !nzchar(trimws(as.character(data[[cov_rows$column[i]]])))))
        bad <- c(bad, sprintf("%s -> %s is completely EMPTY", cov_rows$term[i], cov_rows$column[i]))
    if (length(bad)) {
      cat("\n  -> PROBLEM:\n     ", paste(bad, collapse = "\n      "),
          "\n     Please choose another column for it in the rows below.\n", sep = "")
      next
    }
    break
  }
  map[nzchar(map$column), , drop = FALSE]
}

# ----------------------------------------------------------------------------
# 3. Times / list helpers (Phoenix style: 0, 0.5, seq(1,24,1))
# ----------------------------------------------------------------------------
split_top_level <- function(x) {
  chars <- strsplit(x, "")[[1]]; depth <- 0L; cur <- ""; out <- character(0)
  for (ch in chars) {
    if (ch == "(") depth <- depth + 1L
    if (ch == ")") depth <- depth - 1L
    if (ch == "," && depth == 0L) { out <- c(out, trimws(cur)); cur <- "" } else cur <- paste0(cur, ch)
  }
  out <- c(out, trimws(cur)); out[nzchar(out)]
}

ask_times <- function(question, default) {
  repeat {
    ans <- ask(question, default, allow_blank = TRUE)
    if (!nzchar(ans)) return("")
    toks <- split_top_level(ans)
    ok <- vapply(toks, function(t) {
      if (grepl("^seq\\s*\\(", t)) {
        v <- tryCatch(eval(parse(text = t), envir = baseenv()), error = function(e) NULL)
        return(is.numeric(v) && length(v) > 0)
      }
      !is.na(suppressWarnings(as.numeric(t)))
    }, logical(1))
    if (all(ok)) return(paste(gsub("\\s+", "", toks), collapse = ", "))
    cat("  -> invalid entries:", paste(toks[!ok], collapse = " | "),
        "\n     use numbers and/or seq(from,to,by), separated by commas.\n")
  }
}

ask_names <- function(question, default, allowed = NULL, allow_blank = TRUE) {
  repeat {
    ans <- ask(question, default, allow_blank = allow_blank)
    if (!nzchar(ans)) return(character(0))
    v <- trimws(strsplit(ans, ",")[[1]]); v <- v[nzchar(v)]
    if (!is.null(allowed)) {
      bad <- v[!v %in% allowed]
      if (length(bad) && !ask_yn(paste0("  '", paste(bad, collapse = ", "),
                                        "' not found in model/data. Keep anyway?"), FALSE)) next
    }
    return(v)
  }
}

# ----------------------------------------------------------------------------
# 4. Table builder (Phoenix "Tables" tab)
# ----------------------------------------------------------------------------
ask_table <- function(index, pml, map, sim, data_cols) {
  kind <- if (sim) "Simulation table" else "Table"
  cat("\n---", kind, index, "---\n")
  fname <- ask("  File name", sprintf(if (sim) "simtable%02d.csv" else "table%02d.csv", index))
  if (!grepl("\\.csv$", fname, ignore.case = TRUE)) fname <- paste0(fname, ".csv")

  model_vars <- unique(c(pml$observations, pml$obs_pred, pml$stparms, pml$derivs,
                         pml$assigned, pml$covariates, pml$doses))
  keep <- FALSE
  if (!sim) keep <- ask_yn("  Keep source structure (one row per input row, Phoenix 'Keep source structure')?", FALSE)

  times <- ""; covr <- character(0); wdose <- character(0); wobs <- character(0)
  if (!keep) {
    t_def <- if (sim) {
      tmax <- suppressWarnings(max(as.numeric(map$tmax), na.rm = TRUE))
      if (is.finite(tmax) && tmax > 0) sprintf("seq(0,%s,%s)", signif(tmax, 4), signif(tmax / 100, 3)) else "seq(0,24,0.5)"
    } else ""
    times <- ask_times("  Times (e.g. 0, 0.5, seq(1,24,1); blank = none)", t_def)
    covr  <- ask_names("  When covariate set (comma list, blank = none)", "", pml$covariates)
    wdose <- ask_names("  When dose (dosepoints, comma list, blank = none)", "", pml$doses)
    wobs  <- ask_names("  When observe (observations, comma list, blank = none)",
                       if (!sim && !nzchar(times) && !length(covr) && !length(wdose))
                         paste(pml$observations, collapse = ",") else "",
                       pml$observations)
    if (!nzchar(times) && !length(covr) && !length(wdose) && !length(wobs)) {
      cat("  -> no trigger given; using 'When observe' on all observations.\n")
      wobs <- pml$observations
    }
  }
  var_def <- paste(unique(c(pml$obs_pred, if (sim) pml$observations)), collapse = ",")
  vars <- ask_names("  Variables to output (model variables / dataset columns, comma list)",
                    var_def, unique(c(model_vars, data_cols)))
  spec <- character(0)
  if (!sim) {
    if (ask_yn("  Add TAD (time after dose)?", FALSE)) spec <- c(spec, "TAD")
    if (ask_yn("  Add IRES?",   FALSE)) spec <- c(spec, "IRES")
    if (ask_yn("  Add Weight?", FALSE)) spec <- c(spec, "Weight")
    if (ask_yn("  Add IWRES?",  FALSE)) spec <- c(spec, "IWRES")
  }

  parts <- sprintf("file=\"%s\"", fname)
  if (nzchar(times))   parts <- c(parts, sprintf("time(%s)", times))
  if (length(covr))    parts <- c(parts, sprintf("covr(%s)", paste(covr, collapse = ", ")))
  if (length(wdose))   parts <- c(parts, sprintf("dose(%s)", paste(wdose, collapse = ", ")))
  if (length(wobs))    parts <- c(parts, sprintf("obs(%s)", paste(wobs, collapse = ", ")))
  if (length(vars))    parts <- c(parts, paste(vars, collapse = ", "))
  if (length(spec))    parts <- c(parts, sprintf("specvar(%s)", paste(spec, collapse = ", ")))
  if (keep)            parts <- c(parts, "mode = keep")
  sprintf("%s(%s)", if (sim) "simtbl" else "table", paste(parts, collapse = ", "))
}
#<<< QC piece S02
