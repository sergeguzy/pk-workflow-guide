###############################################################################################
#  QC STEP 18 - Sequential fit of several responses
#
#  Does:      Fits the responses in stages (for example PK first, then PD with the
#             individual PK parameters).
#  Input:     A model with several responses, the dataset
#  Output:    <model>_stageN files, _SEQUENTIAL_SUMMARY.csv
#  Check:     What each stage estimates and what it takes from the stage before
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: seq_ids, seq_args, .seq_lhs, seq_parse, fm_seq_obs, fm_seq_stage,
#             fm_mmdl_read, fm_mmdl_get, fm_mmdl_write, fm_map_parse, fm_seq_ipp_cols,
#             fm_seq_ask_stages, fm_seq_map, fm_seq_data, fm_seq_apply, fm_seq_label,
#             fm_seq_run
###############################################################################################

#>>> QC piece S35: lines 7204-7540 of step3_make_mmdl_from_mdl.R

# ============================================================================
# SEQUENTIAL FIT OF A MODEL WITH SEVERAL RESPONSES (any kind: continuous, categorical, count, time to event, LL ...)
#   stages = list of response sets, e.g. list("CObs", c("EObs", "AE")): stage 1 = CObs alone; stage 2 = EObs and AE
#   fitted TOGETHER (simultaneously), the parameters of stage 1 fixed per subject at their post hoc values (IPP).
#   One stage with every response = the simultaneous fit; one response per stage = fully sequential.
#   For each stage the model is cut from the full PML (text level, so models edited by hand work too):
#     - the observations of the stage are kept; those of the other stages are dropped (earlier stages: their data are
#       not used again - the post hoc parameters carry them; later stages: not fitted yet)
#     - the parameters estimated in an earlier stage become fcovariate() columns: the post hoc value of each record
#       (carried forward in time, so a parameter that changes with a time-varying covariate keeps its time course)
#     - every statement, fixed effect and random effect the kept observations do not depend on is removed
#       (e.g. the PD and AE parameters in the PK stage); a block of random effects is reduced to the kept etas
# ============================================================================
.seq_rx_id <- "(?<![A-Za-z0-9_.])[A-Za-z_][A-Za-z0-9_]*+(?!\\s*\\()"       # identifiers that are not function names
seq_ids <- function(s) { s <- gsub("\"[^\"]*\"", " ", strip_pml_comments(paste(s, collapse = "\n")))
  unique(regmatches(s, gregexpr(.seq_rx_id, s, perl = TRUE))[[1]]) }
# arguments of  kw( a, b(c, d), e = f )  split at the top-level commas
seq_args <- function(s) { s <- strip_pml_comments(paste(s, collapse = "\n"))
  i <- regexpr("\\(", s); if (i < 0) return(character(0))
  inner <- sub("\\)\\s*;?\\s*$", "", substr(s, i + 1L, nchar(s)))
  ch <- strsplit(inner, "")[[1]]; d <- 0L; cur <- character(0); out <- character(0)
  for (c in ch) { if (c %in% c("(", "{", "[")) d <- d + 1L; if (c %in% c(")", "}", "]")) d <- d - 1L
    if (c == "," && d == 0L) { out <- c(out, paste(cur, collapse = "")); cur <- character(0) } else cur <- c(cur, c) }
  out <- trimws(c(out, paste(cur, collapse = ""))); out[nzchar(out)] }
.seq_lhs <- function(a) sub("^\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", a)
.SEQ_OBS_KW <- c("observe", "multi", "count", "event", "LL", "ordinal")

# the PML as units: one unit per statement (a stparm / fixef with several parameters and each ranef group = one unit each)
seq_parse <- function(lines) {
  lines <- unlist(strsplit(paste(lines, collapse = "\n"), "\n", fixed = TRUE))
  i0 <- grep("\\{", lines)[1]; i1 <- max(grep("^\\s*\\}\\s*$", lines))
  if (is.na(i0) || !is.finite(i1) || i1 <= i0) stop("cannot find the model block  name(){ ... }  in the PML", call. = FALSE)
  body <- lines[seq.int(i0 + 1L, length.out = max(0L, i1 - i0 - 1L))]
  st <- list(); buf <- character(0); dp <- 0L; db <- 0L
  for (ln in body) { code <- strip_pml_comments(ln)
    if (!length(buf) && !nzchar(trimws(code))) { st <- c(st, list(list(txt = ln, kind = "comment"))); next }
    buf <- c(buf, ln)
    dp <- dp + nchar(gsub("[^(]", "", code)) - nchar(gsub("[^)]", "", code))
    db <- db + nchar(gsub("[^{]", "", code)) - nchar(gsub("[^}]", "", code))
    if (dp <= 0L && db <= 0L) { st <- c(st, list(list(txt = buf))); buf <- character(0); dp <- 0L; db <- 0L } }
  if (length(buf)) st <- c(st, list(list(txt = buf)))
  U <- list()
  for (s in st) {
    if (identical(s$kind, "comment")) { U <- c(U, list(s)); next }
    x <- trimws(strip_pml_comments(paste(s$txt, collapse = "\n")))
    kw <- sub("^([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", x); call <- grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*\\(", x)
    ind <- sub("^(\\s*).*$", "\\1", s$txt[1]); com <- if (length(s$txt) == 1L && grepl("#", s$txt)) sub("^[^#]*", "  ", s$txt) else ""
    # names used by a call: in each argument, the part after  keyword =  (dosepoint(Aa, duration = (duration)) uses duration)
    if (call) x_use <- unique(unlist(lapply(seq_args(x), function(a) seq_ids(sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=(?!=)", "", a, perl = TRUE)))))
    mk <- function(kind, defs = character(0), uses = seq_ids(x), ...) list(txt = s$txt, kind = kind, defs = defs,
                                                                          uses = setdiff(uses, c(defs, "t", "pi")), ...)
    if (grepl("^sequence\\s*\\{", x)) {
      d <- unique(regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*(?=\\s*=(?!=))", x, perl = TRUE))[[1]])
      U <- c(U, list(mk("sequence", d, seq_ids(x)))); next }
    if (call && kw %in% c("stparm", "fixef")) {
      for (a in seq_args(x)) { nm <- .seq_lhs(a)
        U <- c(U, list(list(txt = paste0(ind, kw, "(", a, ")", if (length(seq_args(x)) == 1L) com else ""), kind = kw, defs = nm,
                            uses = setdiff(seq_ids(sub("^[^=]*=", "", a)), c("t", "pi")), part = a))) }
      next }
    if (call && kw == "ranef") {
      for (a in seq_args(x)) { g <- sub("^\\s*([A-Za-z]+)\\s*\\(.*$", "\\1", a)
        nms <- trimws(strsplit(sub("^[A-Za-z]+\\s*\\(([^)]*)\\).*$", "\\1", a), ",")[[1]])
        frz <- if (grepl("^[A-Za-z]+\\s*\\([^)]*\\)\\s*\\(\\s*freeze\\s*\\)", a)) "(freeze)" else ""
        val <- if (grepl("=", a)) suppressWarnings(as.numeric(trimws(strsplit(sub("^.*=\\s*c\\s*\\((.*)\\)\\s*$", "\\1", a), ",")[[1]]))) else numeric(0)
        U <- c(U, list(list(txt = paste0(ind, "ranef(", a, ")"), kind = "ranef", defs = nms, uses = character(0), part = a,
                            g = g, nms = nms, val = val, frz = frz, ind = ind))) }
      next }
    if (call && kw %in% .SEQ_OBS_KW) { o <- .seq_lhs(seq_args(x)[1])
      U <- c(U, list(mk("obs", character(0), x_use, obs = o, okind = kw))); next }
    if (call && kw %in% c("dosepoint", "dosepoint2")) { a <- seq_args(x)
      dv <- unlist(lapply(a[grepl("^(idosevar|infdosevar|infratevar)\\s*=", a)], function(z) trimws(sub("^[^=]*=", "", z))))
      U <- c(U, list(mk("dose", dv, x_use, attach = .seq_lhs(a[1])))); next }
    if (call && kw %in% c("covariate", "fcovariate", "interpolate")) {
      d <- trimws(gsub("\\(\\s*\\)", "", seq_args(x)))
      U <- c(U, list(mk("cov", d, character(0)))); next }
    if (call && kw %in% c("double", "real", "int")) { U <- c(U, list(mk("decl", trimws(seq_args(x)), character(0)))); next }
    if (call && kw == "secondary") { a <- seq_args(x); U <- c(U, list(mk("secondary", .seq_lhs(a[1]), seq_ids(sub("^[^=]*=", "", a[1]))))); next }
    if (call && kw == "error") { a <- seq_args(x); U <- c(U, list(mk("error", .seq_lhs(a[1]), character(0)))); next }
    if (call && kw %in% c("deriv", "urinecpt")) { a <- seq_args(x); U <- c(U, list(mk("deriv", .seq_lhs(a[1]), x_use))); next }
    if (grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=(?!=)", x, perl = TRUE)) { U <- c(U, list(mk("assign", kw, seq_ids(sub("^[^=]*=", "", x))))); next }
    if (call) { a <- seq_args(x)                           # cfMicro(A1, ...), delayInfCpt(A, ...), transit ... : the first argument is the state
      d <- unique(c(.seq_lhs(a[1]), unlist(regmatches(x, gregexpr("(?<=\\()\\s*[A-Za-z_][A-Za-z0-9_]*(?=\\s*=(?!=))", x, perl = TRUE)))))
      U <- c(U, list(mk("call", trimws(d), x_use))); next }
    U <- c(U, list(mk("other", character(0), seq_ids(x))))
  }
  list(head = lines[seq_len(i0)], tail = lines[i1:length(lines)], units = U)
}
# the responses of a model: name + kind (observe = continuous; multi, count, event, LL, ordinal)
fm_seq_obs <- function(lines) { P <- seq_parse(lines); u <- Filter(function(z) identical(z$kind, "obs"), P$units)
  data.frame(name = vapply(u, `[[`, "", "obs"), kind = vapply(u, `[[`, "", "okind"), stringsAsFactors = FALSE) }

# the model of one stage. obs = the responses of the stage; ipp = parameters fixed per subject (columns of the data)
fm_seq_stage <- function(lines, obs, ipp = character(0), note = NULL) {
  P <- seq_parse(lines); U <- P$units
  known <- unique(unlist(lapply(U, `[[`, "defs")))
  ipp <- intersect(ipp, unique(unlist(lapply(Filter(function(z) identical(z$kind, "stparm"), U), `[[`, "defs"))))
  if (length(ipp)) {                                        # the IPP parameters: no stparm any more, a covariate of the data
    U <- Filter(function(z) !(identical(z$kind, "stparm") && z$defs %in% ipp), U)
    ins <- which(vapply(U, function(z) identical(z$kind, "stparm"), TRUE))[1]; if (is.na(ins)) ins <- length(U) + 1L
    ind <- if (ins <= length(U)) sub("^(\\s*).*$", "\\1", U[[ins]]$txt[1]) else "\t"
    cu <- lapply(ipp, function(p) list(txt = sprintf("%sfcovariate(%s)                # fixed per subject: post hoc value of an earlier stage", ind, p),
                                       kind = "cov", defs = p, uses = character(0), ipp = TRUE))
    U <- append(U, cu, after = ins - 1L) }
  n <- length(U); keep <- rep(FALSE, n); need <- character(0)
  isk <- function(k) vapply(U, function(z) identical(z$kind, k), TRUE)
  keep[isk("other")] <- TRUE
  for (i in which(keep)) need <- union(need, U[[i]]$uses)
  repeat { ch <- FALSE
    for (i in which(!keep)) { z <- U[[i]]; if (identical(z$kind, "comment") || identical(z$kind, "secondary")) next
      hit <- (identical(z$kind, "obs") && z$obs %in% obs) || any(z$defs %in% need) || (identical(z$kind, "dose") && z$attach %in% need)
      if (hit) { keep[i] <- TRUE; need <- union(need, z$uses); ch <- TRUE } }
    if (!ch) break }
  have <- unique(c(unlist(lapply(U[keep], `[[`, "defs")), unlist(lapply(U[keep & isk("dose")], `[[`, "attach"))))
  for (i in which(isk("secondary"))) if (all(U[[i]]$uses %in% c(have, known[!known %in% unlist(lapply(U[!keep], `[[`, "defs"))]))) keep[i] <- TRUE
  # random effects: each group reduced to the etas still used
  for (i in which(isk("ranef"))) { z <- U[[i]]; k <- which(z$nms %in% need); if (!length(k)) { keep[i] <- FALSE; next }
    keep[i] <- TRUE; if (length(k) == length(z$nms)) next
    if (z$g == "block" && length(z$val) == length(z$nms) * (length(z$nms) + 1) / 2) {
      v <- unlist(lapply(seq_along(k), function(a) vapply(seq_len(a), function(b) { r <- k[a]; c0 <- k[b]; z$val[r * (r - 1) / 2 + c0] }, 0)))
      g <- if (length(k) == 1L) "diag" else "block"
    } else if (z$g == "diag" && length(z$val) == length(z$nms)) { v <- z$val[k]; g <- "diag" } else next   # same(...) etc.: kept whole
    U[[i]]$txt <- sprintf("%sranef(%s(%s)%s = c(%s))", z$ind, g, paste(z$nms[k], collapse = ", "), z$frz, paste(format(v, digits = 10, trim = TRUE), collapse = ", ")) }
  # comments: kept with the statement that follows them (the header comments always)
  first <- which(!isk("comment"))[1]; if (is.na(first)) first <- n + 1L
  for (i in rev(which(isk("comment")))) keep[i] <- i < first || (i < n && keep[i + 1L])
  # ranef statements of one group written together: merge consecutive kept ranef units into one statement
  out <- character(0); rf <- character(0); rind <- "\t"
  flush <- function() { if (length(rf)) out <<- c(out, sprintf("%sranef(%s)", rind, paste(rf, collapse = ", "))); rf <<- character(0) }
  for (i in which(keep)) { z <- U[[i]]
    if (identical(z$kind, "ranef")) { rind <- z$ind; rf <- c(rf, sub("^\\s*ranef\\((.*)\\)\\s*$", "\\1", z$txt)); next }
    flush(); out <- c(out, z$txt) }
  flush()
  kept <- U[keep]
  ok <- function(k) Filter(function(z) identical(z$kind, k), kept)
  st <- unique(unlist(lapply(ok("stparm"), `[[`, "defs"))); etas <- unique(unlist(lapply(ok("ranef"), function(z) z$nms[z$nms %in% need])))
  okinds <- vapply(ok("obs"), `[[`, "", "okind")
  dropped <- setdiff(unique(unlist(lapply(U[!keep], `[[`, "defs"))), have)
  list(lines = c(P$head, if (length(note)) paste0("\t# ", note), out, P$tail), obs = intersect(obs, vapply(ok("obs"), `[[`, "", "obs")),
       stparms = st, ipp = intersect(ipp, have), covs = setdiff(unique(unlist(lapply(ok("cov"), `[[`, "defs"))), ipp),
       doses = unique(vapply(ok("dose"), `[[`, "", "attach")), has_eta = length(etas) > 0, nongauss = any(okinds != "observe"),
       dropped = dropped, ids = unique(c(have, need)))
}

# .mmdl sections: list(KEY = lines) in file order; ##KEY text on the header line is the first line of the section
fm_mmdl_read <- function(file) { l <- readLines(file, warn = FALSE); S <- list(); cur <- NULL
  for (x in l) { if (grepl("^##[A-Za-z]+", x)) { cur <- sub("^##([A-Za-z]+).*$", "\\1", x); r <- trimws(sub("^##[A-Za-z]+:?", "", x))
      S[[length(S) + 1L]] <- list(key = cur, lines = if (nzchar(r)) r else character(0)); next }
    if (!is.null(cur)) S[[length(S)]]$lines <- c(S[[length(S)]]$lines, x) }
  S }
fm_mmdl_get <- function(S, key) { k <- which(vapply(S, `[[`, "", "key") == key); if (length(k)) S[[k[1]]]$lines else character(0) }
fm_mmdl_write <- function(S, file) {
  hdr1 <- c("Author", "Description", "Based"); l <- character(0)
  for (s in S) { x <- s$lines; while (length(x) && !nzchar(trimws(x[length(x)]))) x <- x[-length(x)]
    if (s$key == "MAP") l <- c(l, paste0("##MAP  ", paste(trimws(x[nzchar(trimws(x))]), collapse = " ")), "")     # the mapping on the key line
    else if (s$key %in% c(hdr1, "DATA")) l <- c(l, paste0("##", s$key, if (s$key %in% hdr1) ": " else " ", trimws(x[1] %||% "")), x[-1], "")
    else l <- c(l, paste0("##", s$key), x, "") }
  writeLines(l, file) }
fm_map_parse <- function(x) { tk <- unlist(strsplit(trimws(paste(x, collapse = " ")), "\\s+")); tk <- tk[grepl("=", tk)]
  stats::setNames(sub("^[^=]*=", "", tk), sub("=.*$", "", tk)) }

# per data record, the post hoc value of each parameter (the post hoc row of the same subject at that time or before;
# before the first one, the first one). ph = posthoc.csv of a fit
fm_seq_ipp_cols <- function(d, idcol, tcol, ph, pars) {
  if ("TableSource" %in% names(ph)) ph <- ph[ph$TableSource %in% c("Main", ""), , drop = FALSE]
  idp <- setdiff(names(ph), "Scenario")[1]; tp <- intersect(c("time", tcol), names(ph))[1]
  out <- as.data.frame(stats::setNames(rep(list(rep(NA_real_, nrow(d))), length(pars)), pars), check.names = FALSE)
  did <- as.character(d[[idcol]]); dt <- suppressWarnings(as.numeric(d[[tcol]])); dt[!is.finite(dt)] <- 0
  sp <- split(seq_len(nrow(ph)), as.character(ph[[idp]])); vary <- character(0)
  for (s in intersect(unique(did), names(sp))) { r <- sp[[s]]; if (!is.na(tp)) r <- r[order(suppressWarnings(as.numeric(ph[[tp]][r])))]
    j <- which(did == s)
    k <- if (is.na(tp)) rep(1L, length(j)) else pmax(1L, findInterval(dt[j], suppressWarnings(as.numeric(ph[[tp]][r]))))
    for (p in pars) { v <- suppressWarnings(as.numeric(ph[[p]][r])); out[[p]][j] <- v[k]
      if (length(unique(signif(v, 8))) > 1L) vary <- union(vary, p) } }
  list(cols = out, missing = setdiff(unique(did), names(sp)), vary = vary) }

# the stages asked in tab 3: simultaneous, or sequential = which response(s) first, which next ...
fm_seq_ask_stages <- function(O) {
  if (nrow(O) < 2L) return(list(O$name))
  cat("\nThe model has", nrow(O), "responses:", paste(sprintf("%s (%s)", O$name, ifelse(O$kind == "observe", "continuous", O$kind)), collapse = ", "), "\n")
  a <- ask_choice("Fit the responses simultaneously or sequentially?",
                  c("Simultaneously: all the responses and all the parameters estimated together",
                    "Sequentially: in stages - a stage is fitted, its parameters are fixed per subject at their post hoc values, then the next stage"))
  if (startsWith(a, "Simultaneously")) return(list(O$name))
  cat("Stages: one or several responses per stage (several = fitted TOGETHER in that stage, e.g. PD + AE after the PK).\n")
  left <- O$name; st <- list()
  while (length(left)) {
    if (length(left) == 1L) { st[[length(st) + 1L]] <- left; cat(sprintf("   Stage %d: %s (the last one)\n", length(st), left)); break }
    v <- ask_names(sprintf("Stage %d: which response(s) are fitted %s? (%s; comma-separated)", length(st) + 1L, if (!length(st)) "FIRST" else "NEXT",
                           paste(left, collapse = ", ")), left[1], allowed = left, allow_blank = FALSE)
    v <- intersect(v, left); if (!length(v)) { cat("  -> choose among:", paste(left, collapse = ", "), "\n"); next }
    st[[length(st) + 1L]] <- v; left <- setdiff(left, v) }
  cat("Fitting order:", paste(sprintf("stage %d = %s", seq_along(st), vapply(st, paste, "", collapse = " + ")), collapse = "  ->  "), "\n")
  st }

# the mapping of a stage: responses, dose points and covariates the stage does not have are not mapped; + the fixed
# parameters (ipm: parameter -> its column). map = named vector (model term -> column)
fm_seq_map <- function(map, full_lines, G, ipm = character(0)) {
  full <- seq_parse(full_lines); U <- full$units
  obs_all <- unique(unlist(lapply(Filter(function(z) identical(z$kind, "obs"), U), `[[`, "obs")))
  dose_all <- unique(unlist(lapply(Filter(function(z) identical(z$kind, "dose"), U), `[[`, "attach")))
  cov_all <- unique(unlist(lapply(Filter(function(z) identical(z$kind, "cov"), U), `[[`, "defs")))
  gone_d <- setdiff(dose_all, G$doses)
  mk <- map[!(names(map) %in% c(setdiff(obs_all, G$obs), gone_d, setdiff(cov_all, G$covs)) |
                (length(gone_d) > 0 & sub("_[^_]*$", "", names(map)) %in% gone_d))]
  mk[names(ipm)] <- ipm
  mk }
# the dataset of a stage: + one column per fixed parameter (named like the parameter, or <par>_ipp when the data has that name)
# SRC: parameter -> list(stage, ph = posthoc table). Returns the data, the mapping of the columns, notes
fm_seq_data <- function(d, idcol, tcol, pars, SRC) {
  ipm <- character(0); vary <- character(0); miss <- character(0)
  for (st in unique(vapply(pars, function(p) SRC[[p]]$stage, 1L))) {
    ps <- pars[vapply(pars, function(p) SRC[[p]]$stage == st, TRUE)]
    R <- fm_seq_ipp_cols(d, idcol, tcol, SRC[[ps[1]]]$ph, ps); vary <- c(vary, R$vary)
    if (length(R$missing)) { miss <- union(miss, R$missing)
      keepr <- !as.character(d[[idcol]]) %in% R$missing; d <- d[keepr, , drop = FALSE]; R$cols <- R$cols[keepr, , drop = FALSE] }
    for (p in ps) { cn <- if (p %in% names(d) && !p %in% names(ipm)) paste0(p, "_ipp") else p; d[[cn]] <- R$cols[[p]]; ipm[p] <- cn } }
  list(d = d, ipm = ipm, vary = unique(vary), missing = miss) }
# AUTOMATIC ROUTES, sequential: once the PK stage is fitted, options(pkwf.seq_ipp = SQ) makes every fm2_fit of the route fit the
# RESPONSE stage: the PK observations dropped, the PK parameters fixed per subject at the post hoc values of the PK stage.
# SQ = list(ph, pars, pk_obs, idcol, tcol, fit)
fm_seq_apply <- function(SQ, lines, map, data_file, estargs, mdir, mname = "fit") {
  O <- fm_seq_obs(lines); ob <- setdiff(O$name, SQ$pk_obs)
  if (!length(ob)) return(NULL)
  G <- fm_seq_stage(lines, ob, SQ$pars, note = sprintf("SEQUENTIAL (response stage): %s; the PK fixed per subject at the post hoc values of %s",
                                                      paste(ob, collapse = " + "), basename(SQ$fit)))
  d <- utils::read.csv(data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  SRC <- stats::setNames(lapply(G$ipp, function(p) list(stage = 1L, ph = SQ$ph)), G$ipp)
  D <- fm_seq_data(d, SQ$idcol, SQ$tcol, G$ipp, SRC)
  if (length(D$missing)) cat(sprintf("   sequential: %d subject(s) without PK post hoc values left out\n", length(D$missing)))
  # one dataset per model (a later fit must not overwrite the dataset of an earlier one: its VPC reads it again)
  df2 <- if (length(G$ipp)) file.path(mdir, sprintf("%s_ipp_%s.csv", tools::file_path_sans_ext(basename(data_file)), gsub("[^A-Za-z0-9_]+", "_", mname))) else data_file
  if (length(G$ipp)) utils::write.csv(D$d, df2, row.names = FALSE, na = ".", quote = FALSE)
  mk <- fm_seq_map(fm_map_parse(map), lines, G, D$ipm)
  ea <- estargs; if (!G$has_eta) ea <- sub("method=[^ ]+", "method=Naive-Pooled", ea)
  list(lines = G$lines, map = paste0(names(mk), "=", mk), data_file = df2, estargs = ea, ipp = G$ipp, obs = G$obs) }

# a readable description of the stages: "CObs -> EObs + AE"
fm_seq_label <- function(stages) paste(vapply(stages, paste, "", collapse = " + "), collapse = "  ->  ")

# THE SEQUENTIAL RUN of an .mmdl: one .mmdl + dataset per stage in the same folder (<stem>_stage1, _stage2 ...), each run with
# fm_run_existing (GOF, eta vs covariates, SE / VPC questions). first_fit: a finished fit whose post hoc values replace stage 1.
fm_seq_run <- function(mmdl_file, json, host, stages = NULL, first_fit = NULL, data_path = NULL, idcol = NULL, tcol = NULL,
                       yscale = "Both", excl = character(0)) {
  S <- fm_mmdl_read(mmdl_file); lines <- fm_mmdl_get(S, "MODEL")
  O <- fm_seq_obs(lines)
  if (is.null(stages)) stages <- fm_seq_ask_stages(O)
  stages <- Filter(length, lapply(stages, function(v) intersect(v, O$name)))
  if (length(stages) < 2L) { cat("One stage = the simultaneous fit.\n")
    return(invisible(fm_run_existing(mmdl_file, json, host, data_path = data_path, idcol = idcol, tcol = tcol, yscale = yscale, excl = excl))) }
  miss <- setdiff(O$name, unlist(stages)); if (length(miss)) cat("Not in any stage (not fitted):", paste(miss, collapse = ", "), "\n")
  rd <- dirname(normalizePath(mmdl_file, winslash = "/")); stem <- tools::file_path_sans_ext(basename(mmdl_file))
  map <- fm_map_parse(fm_mmdl_get(S, "MAP"))
  if (is.null(data_path)) { df <- trimws(fm_mmdl_get(S, "DATA")[1]); data_path <- if (file.exists(df)) df else file.path(rd, df) }
  idcol <- idcol %||% unname(map["id"]); tcol <- tcol %||% unname(map["time"])
  d0 <- utils::read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  if (grepl("^#", names(d0)[1])) names(d0)[1] <- sub("^#\\s*", "", names(d0)[1])
  full <- seq_parse(lines); alld <- unique(unlist(lapply(full$units, `[[`, "defs")))
  dose_all <- unique(unlist(lapply(Filter(function(z) identical(z$kind, "dose"), full$units), `[[`, "attach")))
  cov_all <- unique(unlist(lapply(Filter(function(z) identical(z$kind, "cov"), full$units), `[[`, "defs")))
  hr(sprintf("SEQUENTIAL FIT - %s (%d stages)", stem, length(stages)))
  cat("Fitting order:", fm_seq_label(stages), "\n")
  cat("Each stage: its responses only; the parameters of the earlier stages fixed per subject at their post hoc values (IPP);",
      "the -2LL of the stages are NOT comparable with a simultaneous fit.\n")
  IPP <- list(); RES <- NULL; fits <- character(0)
  for (k in seq_along(stages)) {
    ob <- stages[[k]]; ipp <- names(IPP)
    G <- fm_seq_stage(lines, ob, ipp, note = sprintf("STAGE %d of %d (sequential fit %s): responses %s%s", k, length(stages), fm_seq_label(stages),
                                                     paste(ob, collapse = " + "),
                                                     if (length(ipp)) paste0("; fixed per subject (post hoc of the earlier stages): ", paste(intersect(ipp, alld), collapse = ", ")) else ""))
    if (k == 1L && !is.null(first_fit) && nzchar(first_fit)) {
      phf <- file.path(first_fit, "posthoc.csv")
      ph <- tryCatch(utils::read.csv(phf, check.names = FALSE), error = function(e) NULL)
      if (is.null(ph)) { cat("STOPPED: no posthoc.csv in", first_fit, "\n"); return(invisible(NULL)) }
      est <- intersect(G$stparms, names(ph))
      cat(sprintf("\nStage 1 (%s): taken from the finished fit %s - post hoc of %s\n", paste(ob, collapse = " + "), first_fit, paste(est, collapse = ", ")))
      for (p in est) IPP[[p]] <- list(stage = 1L, ph = ph)
      ov <- tryCatch(utils::read.csv(file.path(first_fit, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
      RES <- rbind(RES, data.frame(Stage = 1L, Responses = paste(ob, collapse = " + "), Estimated = paste(est, collapse = ", "), `Fixed (post hoc)` = "",
                                   `-2LL` = if (!is.null(ov)) ov[["-2LL"]][1] else NA, RetCode = if (!is.null(ov)) ov$RetCode[1] else NA,
                                   Fit = normalizePath(first_fit, winslash = "/"), check.names = FALSE))
      fits <- c(fits, first_fit); next }
    # the dataset of the stage: + one column per fixed parameter (post hoc value of each record)
    D <- fm_seq_data(d0, idcol, tcol, G$ipp, IPP); dk <- D$d; ipm <- D$ipm; vary <- D$vary
    if (length(D$missing)) cat(sprintf("   %d subject(s) without post hoc values left out: %s\n", length(D$missing), paste(utils::head(D$missing, 10), collapse = ", ")))
    dfile <- file.path(rd, sprintf("%s_stage%d_data.csv", stem, k))
    utils::write.csv(dk, dfile, row.names = FALSE, na = ".", quote = FALSE)
    mk <- fm_seq_map(map, lines, G, ipm)        # responses / dose points / covariates of other stages not mapped; + the fixed parameters
    # estimation: a stage without random effects -> Naive-Pooled; categorical / count / event / LL -> Laplacian
    ea <- fm_mmdl_get(S, "ESTARGS"); ea <- ea[nzchar(trimws(ea))]; meth0 <- sub("^.*method=([^ ]+).*$", "\\1", ea[1] %||% "")
    meth <- if (!G$has_eta) "Naive-Pooled" else if (G$nongauss && meth0 %in% c("FOCE-ELS", "FOCE-LB", "FO", "")) "Laplacian" else meth0
    if (length(ea)) ea[1] <- if (grepl("method=", ea[1])) sub("method=[^ ]+", paste0("method=", meth), ea[1]) else paste0(ea[1], " method=", meth)
    tb <- fm_mmdl_get(S, "TABLES"); tb <- tb[!nzchar(trimws(tb)) | vapply(tb, function(x) all(setdiff(seq_ids(x), c("file", "table")) %in% c(G$ids, names(mk))), TRUE)]
    Sk <- list()
    for (s in S) { if (s$key == "MODEL") s$lines <- G$lines else if (s$key == "MAP") s$lines <- paste(paste0(names(mk), "=", mk), collapse = " ")
      else if (s$key == "DATA") s$lines <- basename(dfile) else if (s$key == "ESTARGS") s$lines <- ea else if (s$key == "TABLES") s$lines <- tb
      else if (s$key == "Description") s$lines <- paste0(trimws(s$lines[1] %||% stem), sprintf(" - sequential stage %d of %d (%s)", k, length(stages), paste(ob, collapse = " + ")))
      if (s$key == "TABLES" && !length(grep("table", s$lines))) next
      Sk[[length(Sk) + 1L]] <- s }
    if (!any(vapply(Sk, `[[`, "", "key") == "Description")) Sk <- c(list(list(key = "Description", lines = sprintf("sequential stage %d of %d", k, length(stages)))), Sk)
    sstem <- sprintf("%s_stage%d", stem, k); smmdl <- file.path(rd, paste0(sstem, ".mmdl"))
    fm_mmdl_write(Sk, smmdl); writeLines(G$lines, file.path(rd, paste0(sstem, ".mdl")))
    hr(sprintf("SEQUENTIAL FIT - STAGE %d of %d: %s", k, length(stages), paste(ob, collapse = " + ")))
    cat("Responses fitted :", paste(G$obs, collapse = ", "), "\n")
    cat("Estimated        :", if (length(G$stparms)) paste(G$stparms, collapse = ", ") else "(no structural parameter)", "\n")
    if (length(G$ipp)) cat("Fixed per subject:", paste(sprintf("%s (stage %d)", G$ipp, vapply(G$ipp, function(p) IPP[[p]]$stage, 1L)), collapse = ", "),
                           "- post hoc values, columns of", basename(dfile), "\n")
    if (length(vary)) cat("   (", paste(unique(vary), collapse = ", "), "change within a subject - time-varying covariate / occasions: the value of each record is used)\n")
    cat("Method           :", meth, if (meth != meth0 && nzchar(meth0)) sprintf("(%s in the full model: %s)", meth0,
        if (!G$has_eta) "this stage has no random effect" else "categorical / count / event response") else "", "\n")
    cat("Model files      :", basename(smmdl), "+", basename(dfile), "\n")
    m <- fm_run_existing(smmdl, json, host, data_path = dfile, idcol = idcol, tcol = tcol, yscale = yscale, excl = unique(c(excl, unname(ipm))))
    if (is.null(m) || is.null(m$fit_dir) || !file.exists(file.path(m$fit_dir, "theta.csv"))) {
      cat(sprintf("\nSTOPPED at stage %d: the fit failed (see above) - the later stages need its post hoc values.\n", k)); break }
    ph <- tryCatch(utils::read.csv(file.path(m$fit_dir, "posthoc.csv"), check.names = FALSE), error = function(e) NULL)
    if (is.null(ph) && k < length(stages)) { cat("STOPPED: stage", k, "wrote no posthoc.csv\n"); break }
    for (p in intersect(G$stparms, names(ph))) IPP[[p]] <- list(stage = k, ph = ph)
    ov <- tryCatch(utils::read.csv(file.path(m$fit_dir, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
    RES <- rbind(RES, data.frame(Stage = k, Responses = paste(ob, collapse = " + "), Estimated = paste(G$stparms, collapse = ", "),
                                 `Fixed (post hoc)` = paste(G$ipp, collapse = ", "), `-2LL` = if (!is.null(ov)) ov[["-2LL"]][1] else NA,
                                 RetCode = if (!is.null(ov)) ov$RetCode[1] else NA, Fit = normalizePath(m$fit_dir, winslash = "/"), check.names = FALSE))
    fits <- c(fits, m$fit_dir)
  }
  if (!is.null(RES)) {
    hr(sprintf("SEQUENTIAL FIT - SUMMARY (%s)", fm_seq_label(stages)))
    print(RES[, setdiff(names(RES), "Fit")], row.names = FALSE)
    utils::write.csv(RES, file.path(rd, paste0(stem, "_SEQUENTIAL_SUMMARY.csv")), row.names = FALSE)
    writeLines(c(sprintf("SEQUENTIAL FIT of %s - %s", basename(mmdl_file), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
                 sprintf("Fitting order: %s", fm_seq_label(stages)), "",
                 "Each stage fits its responses; the parameters estimated in the earlier stages are fixed per subject at their",
                 "post hoc values (columns of the stage dataset, declared fcovariate() in the stage model).", "",
                 sprintf("  Stage %d: %s  -> %s_stage%d.mmdl / _data.csv, fit %s", RES$Stage, RES$Responses, stem, RES$Stage, basename(RES$Fit)), "",
                 "The -2LL of a stage counts only its own responses: not comparable with a simultaneous fit.",
                 "Summary table: ", paste0("  ", stem, "_SEQUENTIAL_SUMMARY.csv")), file.path(rd, paste0("README_SEQUENTIAL_", stem, ".txt")))
    cat("\nSummary:", file.path(rd, paste0(stem, "_SEQUENTIAL_SUMMARY.csv")), "\n") }
  invisible(list(stages = stages, summary = RES, fits = fits))
}
#<<< QC piece S35
