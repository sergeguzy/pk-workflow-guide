###############################################################################################
#  QC STEP 07 - Parameter settings: fixed effects, random effects, omega matrix
#
#  Does:      Freezes or frees the fixed effects, sets the random effects and the omega
#             matrix before a fit.
#  Input:     Model file (.mdl)
#  Output:    The same model file with the chosen fixef / ranef lines
#  Check:     The fixef() and ranef() lines of the model file against the choices made
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_stparms, fm_ranef_parse, fm_ranef_line, fm_param_etas, fm_eta_eligible,
#             fm_ps_apply, fm_ps_state, fm_ps_from_answer, fm_ps_carry, fm_ps_summary,
#             fm_param_settings, fm_ps_console, fm_ranef_items, fm_ranef_omega,
#             fm_set_omegas
###############################################################################################

#>>> QC piece S19: lines 3531-3733 of step3_make_mmdl_from_mdl.R
# ============================================================================================
# PARAMETER SETTINGS (before a fit): freeze fixed effects, random effects on/off per parameter,
# the whole omega matrix (initial variances AND covariances) as diagonal / full / blocks, each
# variance or block estimated or frozen. Works on the model TEXT, so it is generic: generated
# models, edited code, covariate models. The choices are carried to the next models:
# frozen values, random effects on/off and the omega structure (by eta name).
# PML (engine-checked): fixef(tvKa(freeze) = c(, 1, ));
#   ranef(diag(nKa)(freeze) = c(0.2), block(nV, nCl) = c(0.05, 0.01, 0.05))   (block = lower triangle by row)
# ============================================================================================
.FMPS <- new.env()
.FMPS$ps <- NULL                                   # settings carried to the next fits

# stparm statements: one per line -> data.frame(line, name, expr)
fm_stparms <- function(l) {
  pat <- "^(\\s*)stparm\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=\\s*(.*)\\)\\s*(#.*)?$"
  i <- grep(pat, l, perl = TRUE)
  if (!length(i)) return(data.frame(line = integer(0), name = character(0), expr = character(0), stringsAsFactors = FALSE))
  m <- regmatches(l[i], regexec(pat, l[i], perl = TRUE))
  data.frame(line = i, name = vapply(m, `[`, "", 3), expr = trimws(vapply(m, `[`, "", 4)), stringsAsFactors = FALSE)
}
# ranef statements -> etas, omega matrix (initial values), block number per eta (0 = diagonal), frozen flags
fm_ranef_parse <- function(l) {
  idx <- grep("^\\s*ranef\\s*\\(", l)
  etas <- character(0); vals <- list(); blk <- integer(0); frz <- logical(0); bfrz <- logical(0); nb <- 0L
  gp <- "(diag|block|same)\\s*\\(([^()]*)\\)\\s*(\\(\\s*freeze\\s*\\))?\\s*(=\\s*c\\(([^()]*)\\))?"
  for (i in idx) {
    s <- sub("#.*$", "", l[i]); g <- regmatches(s, gregexpr(gp, s, perl = TRUE))[[1]]
    for (x in g) { m <- regmatches(x, regexec(gp, x, perl = TRUE))[[1]]
      if (m[2] == "same") next
      e <- trimws(strsplit(m[3], ",")[[1]]); v <- suppressWarnings(as.numeric(trimws(strsplit(m[6], ",")[[1]]))); fz <- nzchar(m[4])
      if (m[2] == "diag") { for (j in seq_along(e)) { etas <- c(etas, e[j]); vals[[paste(e[j], e[j], sep = "|")]] <- v[j]; blk[e[j]] <- 0L; frz[e[j]] <- fz } }
      else { nb <- nb + 1L; bfrz[as.character(nb)] <- fz; k <- 0L
        for (r in seq_along(e)) for (cc in seq_len(r)) { k <- k + 1L; vals[[paste(e[r], e[cc], sep = "|")]] <- v[k] }
        etas <- c(etas, e); blk[e] <- nb; frz[e] <- fz } } }
  Om <- matrix(0, length(etas), length(etas), dimnames = list(etas, etas))
  for (nm in names(vals)) { p <- strsplit(nm, "|", fixed = TRUE)[[1]]; Om[p[1], p[2]] <- Om[p[2], p[1]] <- vals[[nm]] }
  list(idx = idx, etas = etas, Om = Om, blk = blk[etas], frz = frz[etas], bfrz = bfrz)
}
# one ranef statement from etas, omega, block numbers (0 = diagonal), frozen variances (diag) and frozen blocks
fm_ranef_line <- function(etas, Om, blk, frz_eta = character(0), frz_blk = character(0)) {
  if (!length(etas)) return(NULL)
  g <- character(0); d0 <- etas[blk[etas] == 0]
  for (fz in c(FALSE, TRUE)) { e <- d0[(d0 %in% frz_eta) == fz]
    if (length(e)) g <- c(g, sprintf("diag(%s)%s = c(%s)", paste(e, collapse = ", "), if (fz) "(freeze)" else "",
                                     paste(fm_fmt(diag(Om)[e]), collapse = ", "))) }
  for (b in sort(unique(blk[blk > 0]))) { e <- etas[blk[etas] == b]
    if (length(e) < 2) { g <- c(g, sprintf("diag(%s)%s = c(%s)", e, if (e %in% frz_eta || as.character(b) %in% frz_blk) "(freeze)" else "", fm_fmt(Om[e, e]))); next }
    v <- unlist(lapply(seq_along(e), function(r) vapply(seq_len(r), function(cc) Om[e[r], e[cc]], 0)))
    g <- c(g, sprintf("block(%s)%s = c(%s)", paste(e, collapse = ", "), if (as.character(b) %in% frz_blk) "(freeze)" else "",
                      paste(fm_fmt(v), collapse = ", "))) }
  paste0("\tranef(", paste(g, collapse = ", "), ")")
}
# the eta of each stparm (first n... token of the expression that is a ranef eta), "" if none
fm_param_etas <- function(st, etas) vapply(st$expr, function(x) {
  tk <- regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*", x))[[1]]; e <- intersect(tk, etas); if (length(e)) e[1] else "" }, "", USE.NAMES = FALSE)
# parameters that can get a random effect (not the residual error ones)
fm_eta_eligible <- function(nm) !grepl("Stdev|Eps|^sigma", nm)

# apply settings S to model lines. S = list(fix = data.frame(name, lower, value, upper, freeze, set),
#   eta = named logical (parameter -> random effect on), struct = "diag" / "full" / "blocks" (NULL = keep),
#   blk = named integer (eta -> block, 0 = diagonal), frz_eta, frz_blk (block numbers as text), om = named numeric "a|b" -> value)
fm_ps_apply <- function(l, S, est = NULL) {
  if (is.null(S)) return(l)
  # ---- fixed effects: values / bounds (set = TRUE) and freeze
  fx <- S$fix
  if (!is.null(fx) && nrow(fx)) for (i in seq_len(nrow(fx))) {
    pat <- sprintf("fixef\\(\\s*%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)", fx$name[i])
    j <- grep(pat, l, perl = TRUE); if (!length(j)) next
    m <- regmatches(l[j[1]], regexec(pat, l[j[1]], perl = TRUE))[[1]]
    # bounds from the panel (setb): a number, or empty = no bound; otherwise the bounds of the code are kept
    bd <- function(x, old) if (isTRUE(fx$setb[i])) { if (is.finite(x)) fm_fmt(x) else "" } else trimws(old)
    new <- sprintf("fixef(%s%s = c(%s, %s, %s))", fx$name[i], if (isTRUE(fx$freeze[i])) "(freeze)" else "",
                   bd(fx$lower[i], m[3]), if (isTRUE(fx$set[i]) && is.finite(fx$value[i])) fm_fmt(fx$value[i]) else trimws(m[4]), bd(fx$upper[i], m[5]))
    l[j[1]] <- sub(pat, new, l[j[1]], perl = TRUE)
  }
  # ---- random effects on / off per parameter
  rp <- fm_ranef_parse(l); st <- fm_stparms(l); pe <- fm_param_etas(st, rp$etas)
  etas <- rp$etas; Om <- rp$Om; blk <- rp$blk; frz <- names(rp$frz)[rp$frz]; bfrz <- names(rp$bfrz)[rp$bfrz]
  frz <- unique(c(frz, unlist(lapply(bfrz, function(b) names(blk)[blk == as.integer(b)]))))
  fxl <- fm_fixefs(l)
  for (k in seq_len(nrow(st))) { p <- st$name[k]; on <- S$eta[p]; if (is.null(S$eta) || is.na(on) || !fm_eta_eligible(p)) next
    e <- pe[k]; x <- st$expr[k]
    if (!on && nzchar(e)) {                                   # remove the eta from the expression
      for (pt in c(sprintf("\\s*\\*\\s*exp\\(\\s*%s\\s*\\)", e), sprintf("exp\\(\\s*%s\\s*\\)\\s*\\*\\s*", e),
                   sprintf("\\s*\\+\\s*%s\\b", e), sprintf("\\b%s\\s*\\+\\s*", e))) x <- sub(pt, "", x, perl = TRUE)
      if (grepl(sprintf("\\b%s\\b", e), x)) { cat(sprintf("   (cannot remove %s from stparm(%s) automatically - kept)\n", e, p)); next }
      etas <- setdiff(etas, e); Om <- Om[etas, etas, drop = FALSE]; blk <- blk[etas]
    } else if (on && !nzchar(e)) {                            # add one: exp() for a positive parameter, + for the others
      e <- paste0("n", p); while (e %in% etas) e <- paste0(e, "x")
      f <- fxl[fxl$name == paste0("tv", p), , drop = FALSE]
      mult <- !grepl("logit", p) && (!nrow(f) || (is.finite(f$value[1]) && f$value[1] > 0 && (!is.finite(f$lower[1]) || f$lower[1] >= 0)))
      x <- if (mult) paste0(x, " * exp(", e, ")") else paste0(x, " + ", e)
      etas <- c(etas, e); O2 <- matrix(0, length(etas), length(etas), dimnames = list(etas, etas))
      if (length(etas) > 1) O2[rownames(Om), colnames(Om)] <- Om; O2[e, e] <- 0.1; Om <- O2; blk[e] <- 0L
    } else next
    l[st$line[k]] <- sprintf("\tstparm(%s = %s)", p, x)
  }
  # ---- initial values: previous fit (whole matrix) then the values set by you
  if (!is.null(est$omfull)) { o <- est$omfull; cm <- intersect(etas, rownames(o)); if (length(cm)) Om[cm, cm] <- o[cm, cm] }
  # ---- structure
  if (!is.null(S$struct)) {
    blk <- stats::setNames(rep(0L, length(etas)), etas)
    if (S$struct == "full" && length(etas) > 1) blk[] <- 1L
    if (S$struct == "blocks" && !is.null(S$blk)) { b <- S$blk[intersect(names(S$blk), etas)]; blk[names(b)] <- as.integer(b)
      for (bb in unique(blk[blk > 0])) if (sum(blk == bb) < 2) blk[blk == bb] <- 0L }
    frz <- intersect(S$frz_eta, etas); bfrz <- as.character(S$frz_blk)
  }
  for (nm in names(S$om)) { p <- strsplit(nm, "|", fixed = TRUE)[[1]]
    if (all(p %in% etas) && is.finite(S$om[[nm]])) Om[p[1], p[2]] <- Om[p[2], p[1]] <- S$om[[nm]] }
  for (i in seq_along(etas)) { if (!is.finite(Om[i, i]) || Om[i, i] <= 0) Om[i, i] <- 0.1 }
  # a covariance with no value yet (a new block): correlation 0.1 to start
  for (i in seq_along(etas)) for (j in seq_along(etas)) if (i != j && blk[etas[i]] > 0 && blk[etas[i]] == blk[etas[j]] && (!is.finite(Om[i, j]) || Om[i, j] == 0))
    Om[i, j] <- 0.1 * sqrt(Om[i, i] * Om[j, j])
  for (i in seq_along(etas)) for (j in seq_along(etas)) if (i != j && (blk[etas[i]] == 0 || blk[etas[i]] != blk[etas[j]])) Om[i, j] <- 0
  # ---- rewrite the ranef statement (where the first one was)
  rl <- fm_ranef_line(etas, Om, blk, frz, bfrz)
  if (length(rp$idx)) { l[rp$idx[1]] <- if (is.null(rl)) "" else rl; if (length(rp$idx) > 1) l <- l[-rp$idx[-1]] }
  else if (!is.null(rl)) { z <- max(which(trimws(l) == "}")); l <- append(l, rl, z - 1L) }
  l
}

# what the parameter question shows: fixefs, parameters with their eta, omega matrix, structure
fm_ps_state <- function(l) {
  fx <- fm_fixefs(l); rp <- fm_ranef_parse(l); st <- fm_stparms(l); pe <- fm_param_etas(st, rp$etas)
  ok <- vapply(st$name, fm_eta_eligible, logical(1))
  b <- rp$blk; struct <- if (!length(b) || all(b == 0)) "diag" else if (length(unique(b)) == 1 && length(b) > 1) "full" else "blocks"
  frz <- unique(c(names(rp$frz)[rp$frz], unlist(lapply(names(rp$bfrz)[rp$bfrz], function(x) names(b)[b == as.integer(x)]))))
  list(fix = fx[, c("name", "lower", "value", "upper", "freeze")], par = data.frame(name = st$name[ok], eta = pe[ok], stringsAsFactors = FALSE),
       etas = rp$etas, Om = rp$Om, blk = b, frz_eta = frz, frz_blk = names(rp$bfrz)[rp$bfrz], struct = struct)
}
# answer (JSON from the app / list from the console) -> settings S
fm_ps_from_answer <- function(a) {
  fx <- a$fix
  fx <- if (length(fx)) data.frame(name = as.character(fx$name), lower = suppressWarnings(as.numeric(fx$lower)), value = suppressWarnings(as.numeric(fx$value)),
                                   upper = suppressWarnings(as.numeric(fx$upper)), freeze = as.logical(fx$freeze), set = TRUE, setb = TRUE,
                                   stringsAsFactors = FALSE) else NULL
  list(fix = fx, eta = if (length(a$eta)) unlist(a$eta) else NULL, struct = a$struct,
       blk = if (length(a$blk)) unlist(a$blk) else NULL, frz_eta = as.character(unlist(a$frz_eta)), frz_blk = as.character(unlist(a$frz_blk)),
       om = if (length(a$om)) unlist(a$om) else NULL)
}
# what is carried to the next models: freeze (with its value), etas on/off, structure, frozen omega values
fm_ps_carry <- function(S) {
  if (is.null(S)) return(NULL)
  # frozen fixefs keep their value (bounds as in the code of the next model); the others start from the last estimates
  # bounds set in the panel (a number or empty = none) are carried too
  fx <- S$fix; if (!is.null(fx) && nrow(fx)) { fx$set <- fx$freeze; if (is.null(fx$setb)) fx$setb <- FALSE }
  frz_names <- S$frz_eta
  om <- S$om; if (length(om)) om <- om[vapply(strsplit(names(om), "|", fixed = TRUE), function(p) all(p %in% frz_names), logical(1))]
  list(fix = fx, eta = S$eta, struct = S$struct, blk = S$blk, frz_eta = S$frz_eta, frz_blk = S$frz_blk, om = om, carried = TRUE)
}
fm_ps_summary <- function(S) {
  if (is.null(S)) return("as generated (no fixed effect frozen, diagonal omega)")
  fz <- if (!is.null(S$fix) && nrow(S$fix)) S$fix$name[S$fix$freeze] else character(0)
  off <- names(S$eta)[!S$eta]
  paste0("frozen fixed effects: ", if (length(fz)) paste(fz, collapse = ", ") else "none",
         "; random effects off: ", if (length(off)) paste(off, collapse = ", ") else "none",
         "; omega: ", if (is.null(S$struct)) "as in the code" else S$struct,
         if (length(S$frz_eta)) paste0(" (frozen: ", paste(S$frz_eta, collapse = ", "), ")") else "")
}

# the question before a fit (app: one panel; console: a few text questions); returns the final lines
fm_param_settings <- function(l, ctx, est, mname) {
  l <- fm_ps_apply(l, .FMPS$ps, est)                        # the settings carried from the previous fits
  if (!ask_yn(sprintf("Parameter settings before fitting %s (freeze fixed effects, random effects, omega matrix: diagonal / full / blocks)?\n   current: %s\n  Change them?",
                      mname, fm_ps_summary(.FMPS$ps)), FALSE)) return(l)
  stt <- fm_ps_state(l); bd <- getOption("pkwf.bridge_dir")
  if (!is.null(bd)) {
    pf <- file.path(bd, sprintf("params_%s.rds", gsub("[^A-Za-z0-9]", "", mname)))
    saveRDS(c(stt, list(title = paste("Parameter settings -", mname), code = l)), pf)
    .S3$params <- pf; on.exit(.S3$params <- NULL, add = TRUE)
    ans <- .read_line("Parameter settings [json]: "); .S3$params <- NULL
    a <- tryCatch(jsonlite::fromJSON(ans, simplifyVector = TRUE), error = function(e) NULL)
    if (is.null(a) || identical(ans, "cancel")) { cat("   (settings unchanged)\n"); return(l) }
    S <- fm_ps_from_answer(a)
  } else S <- fm_ps_console(stt)
  l2 <- tryCatch(fm_ps_apply(l, S, est), error = function(e) { cat("   could not apply the settings:", conditionMessage(e), "\n"); NULL })
  if (is.null(l2)) return(l)
  .FMPS$ps <- fm_ps_carry(S)
  cat("Parameter settings applied:\n"); cat(paste0("   ", grep("fixef\\(|ranef\\(|stparm\\(", l2, value = TRUE)), sep = "\n")
  l2
}
# console version: freeze list, random effects on, structure, blocks, frozen variances / blocks
fm_ps_console <- function(stt) {
  cat("\nFixed effects:\n"); print(stt$fix, row.names = FALSE)
  cat("\nParameters and their random effect:\n"); print(stt$par, row.names = FALSE)
  cat("\nOmega (initial values):\n"); print(signif(stt$Om, 4))
  sp <- function(x) { x <- trimws(strsplit(x, ",")[[1]]); x[nzchar(x)] }
  fz <- sp(ask("Fixed effects to FREEZE (names, comma separated; Enter = none)", paste(stt$fix$name[stt$fix$freeze], collapse = ","), allow_blank = TRUE))
  fx <- stt$fix; fx$freeze <- fx$name %in% fz; fx$set <- FALSE; fx$set[fx$freeze] <- TRUE
  on <- sp(ask("Parameters WITH a random effect (names, comma separated)", paste(stt$par$name[nzchar(stt$par$eta)], collapse = ",")))
  eta <- stats::setNames(stt$par$name %in% on, stt$par$name)
  ch <- ask_choice("Omega structure:", c("Diagonal (variances only)", "Full variance-covariance (one block)", "Blocks (you choose the groups)"),
                   switch(stt$struct, diag = "Diagonal (variances only)", full = "Full variance-covariance (one block)", "Blocks (you choose the groups)"))
  struct <- c("diag", "full", "blocks")[match(substr(ch, 1, 4), c("Diag", "Full", "Bloc"))]
  blk <- NULL
  if (struct == "blocks") { g <- trimws(strsplit(ask("Blocks: etas of each block, blocks separated by ';' (e.g. nV,nCl; nKtr1,nKtr2)", ""), ";")[[1]])
    blk <- unlist(lapply(seq_along(g), function(i) stats::setNames(rep(i, length(sp(g[i]))), sp(g[i])))) }
  fe <- sp(ask(if (struct == "diag") "Variances to FREEZE (eta names; Enter = none)" else "Etas whose variance / block to FREEZE (eta names; Enter = none)", "", allow_blank = TRUE))
  en <- unique(c(as.character(stt$etas), stt$par$eta[nzchar(stt$par$eta)], rownames(stt$Om))); bad <- setdiff(fe, en)        # only real eta names (typing "none" froze the block)
  if (length(bad)) cat("  -> not an eta, ignored:", paste(bad, collapse = ", "), "\n"); fe <- intersect(fe, en)
  fb <- if (struct == "full" && length(fe)) "1" else if (struct == "blocks" && length(fe)) as.character(unique(blk[intersect(fe, names(blk))])) else character(0)
  list(fix = fx, eta = eta, struct = struct, blk = blk, frz_eta = fe, frz_blk = fb, om = NULL)
}
#<<< QC piece S19
#>>> QC piece S21: lines 4623-4664 of step3_make_mmdl_from_mdl.R

# the omega matrix of the between-subject etas from the text inside ranef(...): diag(nA, nB) = c(..), block(nA, nB) =
# c(lower triangle row by row), nA = value; (freeze) kept as a value; same(...) / occasion etas are left out (0 in the curve)
fm_ranef_items <- function(txt) {
  sp <- function(s) { cc <- strsplit(s, "")[[1]]; out <- character(0); cu <- character(0); d <- 0L
    for (c1 in cc) { if (c1 == "(") d <- d + 1L; if (c1 == ")") d <- d - 1L
      if (c1 == "," && d == 0L) { out <- c(out, paste(cu, collapse = "")); cu <- character(0) } else cu <- c(cu, c1) }
    trimws(c(out, paste(cu, collapse = ""))) }
  it <- list(); pcs <- unlist(lapply(txt, sp)); pk <- 0L
  for (q in pcs) { pk <- pk + 1L; if (!nzchar(q)) next
    m <- regexpr("(?<![=<>!])=(?!=)", q, perl = TRUE)[1]; if (m < 0) next
    lhs <- trimws(substr(q, 1L, m - 1L)); rhs <- trimws(substr(q, m + 1L, nchar(q)))
    lhs <- gsub("\\(\\s*freeze\\s*\\)", "", lhs)
    v <- suppressWarnings(as.numeric(trimws(if (grepl("^c\\s*\\(", rhs)) sp(sub("^c\\s*\\((.*)\\)\\s*$", "\\1", rhs)) else rhs)))
    if (grepl("^(diag|block)\\s*\\(", lhs)) { ty <- sub("\\s*\\(.*$", "", lhs); nm <- trimws(sp(sub("^[a-z]+\\s*\\((.*)\\)\\s*$", "\\1", lhs)))
      it[[length(it) + 1L]] <- list(type = ty, names = nm, values = v, k = pk) }
    else if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", lhs)) it[[length(it) + 1L]] <- list(type = "diag", names = lhs, values = v, k = pk) }
  attr(it, "pieces") <- pcs; it }
fm_ranef_omega <- function(txt) {
  it <- fm_ranef_items(txt); nm <- unique(unlist(lapply(it, `[[`, "names")))
  O <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
  for (z in it) { k <- length(z$names)
    if (z$type == "diag") { if (length(z$values) == k) for (i in seq_len(k)) O[z$names[i], z$names[i]] <- z$values[i] }
    else if (length(z$values) == k * (k + 1) / 2) { p <- 0L
      for (i in seq_len(k)) for (j in seq_len(i)) { p <- p + 1L; O[z$names[i], z$names[j]] <- O[z$names[j], z$names[i]] <- z$values[p] } } }
  O[!is.finite(O)] <- 0; O }
# write new omega variances (named by eta) into the ranef(...) of PML lines (block: the correlations are kept)
fm_set_omegas <- function(lines, omd) {
  fmt <- function(x) format(signif(x, 6), scientific = FALSE, trim = TRUE)
  for (i in grep("^\\s*ranef\\s*\\(", lines)) { s <- lines[i]
    body <- sub("^\\s*ranef\\s*\\((.*)\\)\\s*(#.*|//.*)?$", "\\1", s); if (identical(body, s)) next
    O <- fm_ranef_omega(body); it <- fm_ranef_items(body); if (!length(it)) next
    for (k in intersect(names(omd), rownames(O))) { v <- as.numeric(omd[[k]]); if (!is.finite(v) || v < 0) next
      o0 <- O[k, k]; if (o0 > 0) { f <- sqrt(v / o0); O[k, ] <- O[k, ] * f; O[, k] <- O[, k] * f } else O[k, k] <- v }
    parts <- attr(it, "pieces")
    for (z in it) { n <- z$names; if (grepl("freeze", parts[z$k])) next     # a frozen omega is left as written
      if (!any(n %in% names(omd))) next
      v <- if (z$type == "diag") diag(O)[n] else unlist(lapply(seq_along(n), function(a) O[n[a], n[seq_len(a)]]))
      parts[z$k] <- sprintf("%s(%s) = c(%s)", z$type, paste(n, collapse = ", "), paste(vapply(v, fmt, ""), collapse = ", ")) }
    tail <- sub("^.*\\)\\s*((#|//).*)?$", "\\1", s); if (identical(tail, s)) tail <- ""
    lines[i] <- paste0(sub("ranef.*$", "", s), "ranef(", paste(parts, collapse = ", "), ")", if (nzchar(tail)) paste0("   ", tail)) }
  lines }
#<<< QC piece S21
