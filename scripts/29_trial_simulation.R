###############################################################################################
#  QC STEP 29 - Trial simulation, step 1: the covariates of the simulated subjects
#
#  Does:      Joint distribution of the covariates (tab 12): each continuous covariate
#             transformed to normal (log, logit between limits, Box-Cox), means, SDs and
#             correlations per stratum of the categorical covariates, probabilities of the
#             categories (or of their combinations), limits redrawn; estimation from a
#             dataset. Each saved simulation also writes its own R script with these
#             functions. The end of the file is the app screen.
#  Input:     A specification (typed, or estimated from a dataset with one or more rows per
#             subject)
#  Output:    The simulated subjects (csv), the specification (json) and the R script
#  Check:     Run the R script of the simulation and compare its csv with the one of the
#             app
#
#  Source:    06_shiny_app/trial_sim.R (copied word for word; do not edit here)
#
#  Functions: %ts_or%, ts_tr, ts_itr, ts_domain_ok, ts_key, ts_par, ts_cells, ts_check,
#             ts_fix_cor, ts_simulate, ts_boxcox_lambda, ts_estimate, ts_summary,
#             ts_cat_summary, ts_save, ts_load, ts_script, ts_cats_text, ts_parse_cats,
#             ts_strata_keys, ts_example, ts_ui, ts_server
###############################################################################################

#>>> QC whole file
# =============================================================================
# TRIAL SIMULATION (tab 12). Step 1: the COVARIATES of the simulated subjects, drawn from their joint distribution.
#   The picture: every continuous covariate is changed by a transformation into a normal variable (log for a weight,
#   logit between two limits for a value bounded on both sides, Box-Cox with an exponent lambda, or none). Together the
#   transformed covariates are one multivariate normal: means, SDs and correlations. The categorical covariates (SEX,
#   REGION ...) cut the population into STRATA; each stratum has its probability and may have its own means, SDs and
#   correlations (e.g. women lighter and smaller than men, with another weight-height correlation).
#   A subject = draw its categories (stratum), draw the normal values of its stratum, transform them back, redraw if a
#   value is outside its limits, round.
#   A SPEC (list, saved as json) holds it all; ts_estimate makes one from a dataset; ts_simulate draws the subjects;
#   ts_script writes the R script that does the same (QC).
# Functions ts_*: no Shiny needed (ts_ui / ts_server at the end are the app tab).
# =============================================================================
#>>> TS CORE (copied into the R script of every simulation)
TS_TRANS <- c("normal (none)" = "normal", "log (log-normal)" = "log", "logit between two limits" = "logit", "Box-Cox (exponent lambda)" = "boxcox")
`%ts_or%` <- function(a, b) if (is.null(a) || (length(a) == 1L && is.na(a))) b else a
# transformation of a continuous covariate (cv = its settings: trans, lambda, a, b) and back
ts_tr <- function(x, cv) switch(cv$trans, normal = x, log = log(x), logit = { a <- cv$a; b <- cv$b; log((x - a) / (b - x)) },
  boxcox = { l <- cv$lambda %ts_or% 1; if (abs(l) < 1e-8) log(x) else (x^l - 1) / l }, stop("unknown transformation ", cv$trans, call. = FALSE))
ts_itr <- function(z, cv) switch(cv$trans, normal = z, log = exp(z), logit = cv$a + (cv$b - cv$a) * stats::plogis(z),
  boxcox = { l <- cv$lambda %ts_or% 1; if (abs(l) < 1e-8) exp(z) else { u <- l * z + 1; ifelse(u > 0, u^(1 / l), NA_real_) } })
# where the transformation is defined (a value outside cannot be transformed)
ts_domain_ok <- function(x, cv) switch(cv$trans, normal = is.finite(x), log = is.finite(x) & x > 0, logit = is.finite(x) & x > cv$a & x < cv$b,
  boxcox = is.finite(x) & x > 0)
# the strata key of each row: "SEX=F|REGION=EU" (the categorical covariates that define strata, in their order); "(all)" when none
ts_key <- function(d, by) if (!length(by)) rep("(all)", nrow(d)) else do.call(paste, c(lapply(by, function(k) paste0(k, "=", d[[k]])), sep = "|"))
# the parameters of a stratum (its own, else those of "(all)"); cor as a matrix with the names of the continuous covariates
ts_par <- function(spec, key) { P <- spec$params; p <- P[[key]] %ts_or% P[["(all)"]]; if (is.null(p)) stop("no parameters for ", key, " and none for (all)", call. = FALSE)
  nm <- vapply(spec$conts, `[[`, "", "name"); m <- stats::setNames(as.numeric(unlist(p$mean))[seq_along(nm)], nm); s <- stats::setNames(as.numeric(unlist(p$sd))[seq_along(nm)], nm)
  R <- p$cor; R <- if (is.null(R) || !length(R)) diag(length(nm)) else if (is.matrix(R)) R else do.call(rbind, lapply(R, function(r) as.numeric(unlist(r))))
  R <- matrix(as.numeric(R), length(nm), dimnames = list(nm, nm)); list(mean = m, sd = s, cor = R) }
# the probability of every combination of the categorical covariates: the joint table if given, else the product of the margins
ts_cells <- function(spec) { C <- spec$cats; if (!length(C)) return(data.frame(.p = 1))
  if (!is.null(spec$joint) && length(spec$joint)) { J <- as.data.frame(spec$joint, stringsAsFactors = FALSE); J$.p <- as.numeric(J$prob); J$prob <- NULL
    for (k in vapply(C, `[[`, "", "name")) J[[k]] <- as.character(J[[k]]); return(J) }
  G <- expand.grid(lapply(stats::setNames(C, vapply(C, `[[`, "", "name")), function(c) as.character(unlist(c$levels))), stringsAsFactors = FALSE)
  pr <- lapply(C, function(c) stats::setNames(as.numeric(unlist(c$prob)), as.character(unlist(c$levels))))
  G$.p <- Reduce(`*`, lapply(seq_along(C), function(i) pr[[i]][G[[C[[i]]$name]]])); G }
# checks of a spec: probabilities, SDs, correlations (symmetric, between -1 and 1, positive definite), limits, lambda
ts_check <- function(spec) { e <- character(0)
  for (c in spec$cats) { p <- as.numeric(unlist(c$prob)); if (length(p) != length(unlist(c$levels))) e <- c(e, sprintf("%s: one probability per level", c$name))
    else if (any(!is.finite(p) | p < 0) || abs(sum(p) - 1) > 1e-6) e <- c(e, sprintf("%s: the probabilities must be >= 0 and add up to 1 (now %g)", c$name, sum(p))) }
  if (!is.null(spec$joint) && length(spec$joint)) { p <- as.numeric(spec$joint$prob); if (any(!is.finite(p) | p < 0) || abs(sum(p) - 1) > 1e-6) e <- c(e, sprintf("joint table: the probabilities must add up to 1 (now %g)", sum(p))) }
  for (c in spec$conts) { if (c$trans == "logit" && !(is.finite(c$a %ts_or% NA) && is.finite(c$b %ts_or% NA) && c$a < c$b)) e <- c(e, sprintf("%s: logit needs a lower limit below the upper limit", c$name))
    if (c$trans == "boxcox" && !is.finite(c$lambda %ts_or% NA)) e <- c(e, sprintf("%s: Box-Cox needs lambda", c$name))
    if (is.finite(c$min %ts_or% NA) && is.finite(c$max %ts_or% NA) && c$min >= c$max) e <- c(e, sprintf("%s: the minimum must be below the maximum", c$name)) }
  if (length(spec$conts)) for (k in names(spec$params)) { p <- tryCatch(ts_par(spec, k), error = function(x) NULL); if (is.null(p)) { e <- c(e, paste(k, ": parameters missing")); next }
    if (anyNA(p$mean) || any(!is.finite(p$sd) | p$sd <= 0)) e <- c(e, sprintf("%s: every covariate needs a mean and an SD > 0", k))
    R <- p$cor; if (anyNA(R) || max(abs(R - t(R))) > 1e-8 || any(abs(R) > 1 + 1e-8) || any(abs(diag(R) - 1) > 1e-8)) e <- c(e, sprintf("%s: the correlations must be symmetric, between -1 and 1, with 1 on the diagonal", k))
    else { ev <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values); if (ev <= 1e-10) e <- c(e, sprintf("%s: these correlations are impossible together (smallest eigenvalue %.3g); 'Make the correlations possible' fixes them", k, ev)) } }
  e }
# the nearest possible correlation matrix (eigenvalues below eps raised, then back to 1 on the diagonal)
ts_fix_cor <- function(R, eps = 1e-4) { e <- eigen((R + t(R)) / 2, symmetric = TRUE); M <- e$vectors %*% diag(pmax(e$values, eps)) %*% t(e$vectors); d <- sqrt(diag(M)); M <- M / outer(d, d); M <- (M + t(M)) / 2; diag(M) <- 1; dimnames(M) <- dimnames(R); M }
# draw n subjects. Each stratum: Z = mean + chol(Sigma) x N(0, 1); back-transformed; rows outside the limits (min, max) or
# outside the domain of the transformation are drawn again (at most `tries` times)
ts_simulate <- function(spec, n = spec$n %ts_or% 100, seed = spec$seed %ts_or% 1, tries = 200L) {
  e <- ts_check(spec); if (length(e)) stop(paste(e, collapse = "\n"), call. = FALSE)
  set.seed(seed); G <- ts_cells(spec); j <- sample.int(nrow(G), n, replace = TRUE, prob = G$.p)
  out <- data.frame(ID = seq_len(n)); for (k in setdiff(names(G), ".p")) out[[k]] <- G[[k]][j]
  CV <- spec$conts; nm <- vapply(CV, `[[`, "", "name"); if (!length(nm)) return(out)
  by <- unlist(spec$strata_by %ts_or% character(0)); key <- ts_key(out, by); X <- matrix(NA_real_, n, length(nm), dimnames = list(NULL, nm))
  for (s in unique(key)) { w <- which(key == s); p <- ts_par(spec, s); L <- chol(diag(p$sd, length(nm)) %*% p$cor %*% diag(p$sd, length(nm)))
    todo <- w; for (it in seq_len(tries)) { m <- length(todo); Z <- matrix(stats::rnorm(m * length(nm)), m) %*% L + rep(p$mean, each = m)
      Y <- vapply(seq_along(nm), function(i) ts_itr(Z[, i], CV[[i]]), numeric(m)); if (m == 1L) Y <- matrix(Y, 1L)
      ok <- rep(TRUE, m); for (i in seq_along(nm)) { y <- Y[, i]; ok <- ok & is.finite(y) & (y >= (CV[[i]]$min %ts_or% -Inf)) & (y <= (CV[[i]]$max %ts_or% Inf)) }
      X[todo[ok], ] <- Y[ok, , drop = FALSE]; todo <- todo[!ok]; if (!length(todo)) break }
    if (length(todo)) stop(sprintf("stratum %s: %d subject(s) still outside the limits after %d draws - the limits are too narrow for these means and SDs", s, length(todo), tries), call. = FALSE) }
  for (i in seq_along(nm)) { dg <- CV[[i]]$digits %ts_or% NA; out[[nm[i]]] <- if (is.finite(dg)) round(X[, i], dg) else X[, i] }
  out }
# Box-Cox lambda by maximum likelihood (normal on the transformed scale, with the Jacobian), between -3 and 3
ts_boxcox_lambda <- function(x) { x <- x[is.finite(x) & x > 0]; if (length(x) < 3) stop("Box-Cox needs at least 3 positive values", call. = FALSE); lx <- log(x); n <- length(x)
  ll <- function(l) { z <- if (abs(l) < 1e-8) lx else (x^l - 1) / l; -n / 2 * log(mean((z - mean(z))^2)) + (l - 1) * sum(lx) }
  stats::optimize(ll, c(-3, 3), maximum = TRUE, tol = 1e-6)$maximum }
# a spec from a dataset (one row per subject): probabilities of the categories (and of their combinations), transformation
# of each continuous covariate (Box-Cox lambda by maximum likelihood, logit limits given or the range widened by 5 %),
# means, SDs and correlations of the transformed values for every stratum and for all ("(all)")
ts_estimate <- function(d, cats = character(0), conts = character(0), trans = character(0), strata_by = character(0), joint = FALSE,
                        id = "", limits = list(), digits = integer(0), n = 1000L, seed = 1L) {
  miss <- setdiff(c(cats, conts, if (nzchar(id)) id), names(d)); if (length(miss)) stop("no column ", miss[1], call. = FALSE)
  opt <- function(v, k) if (!is.null(names(v)) && k %in% names(v)) v[[k]] else NULL          # the setting of covariate k, if given
  if (nzchar(id)) d <- d[!duplicated(d[[id]]), , drop = FALSE]                       # one row per subject (the first)
  C <- lapply(cats, function(k) { x <- as.character(d[[k]]); x <- x[!is.na(x) & nzchar(trimws(x))]; t <- table(x) / length(x)
    list(name = k, levels = names(t), prob = as.numeric(round(t, 6)) + c(rep(0, length(t) - 1L), 1 - sum(round(t, 6)))) })
  V <- lapply(conts, function(k) { x <- suppressWarnings(as.numeric(d[[k]])); tr <- opt(trans, k) %ts_or% (if (all(x[is.finite(x)] > 0)) "log" else "normal")
    cv <- list(name = k, trans = tr, lambda = NA, a = NA, b = NA, min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE),
               digits = if (!is.null(opt(digits, k))) opt(digits, k) else { v <- x[is.finite(x)]; dg <- 0; while (dg < 4 && any(abs(v * 10^dg - round(v * 10^dg)) > 1e-8)) dg <- dg + 1; dg })
    if (tr == "boxcox") cv$lambda <- signif(ts_boxcox_lambda(x), 4)
    if (tr == "logit") { lm <- opt(limits, k); r <- diff(range(x, na.rm = TRUE)); cv$a <- lm[1] %ts_or% (min(x, na.rm = TRUE) - 0.05 * r); cv$b <- lm[2] %ts_or% (max(x, na.rm = TRUE) + 0.05 * r) }
    cv })
  nm <- conts; Z <- if (length(nm)) vapply(seq_along(nm), function(i) { x <- suppressWarnings(as.numeric(d[[nm[i]]])); z <- rep(NA_real_, length(x)); ok <- ts_domain_ok(x, V[[i]]); z[ok] <- ts_tr(x[ok], V[[i]]); z }, numeric(nrow(d))) else NULL
  if (!is.null(Z)) { Z <- matrix(Z, nrow(d)); colnames(Z) <- nm }
  pars <- function(w) { if (!length(nm)) return(list(mean = list(), sd = list(), cor = list())); z <- Z[w, , drop = FALSE]
    if (nrow(z) < 3) stop("a stratum has fewer than 3 subjects: choose fewer strata", call. = FALSE)
    R <- if (length(nm) > 1) suppressWarnings(stats::cor(z, use = "pairwise.complete.obs")) else matrix(1, 1, 1); R[is.na(R)] <- 0; diag(R) <- 1
    if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) <= 1e-10) R <- ts_fix_cor(R)
    list(mean = unname(signif(colMeans(z, na.rm = TRUE), 6)), sd = unname(signif(apply(z, 2, stats::sd, na.rm = TRUE), 6)), cor = unname(round(R, 4))) }
  P <- list("(all)" = pars(seq_len(nrow(d))))
  if (length(strata_by)) { key <- ts_key(d, strata_by); ok <- !Reduce(`|`, lapply(strata_by, function(k) is.na(d[[k]])))
    for (s in sort(unique(key[ok]))) P[[s]] <- pars(which(key == s)) }
  J <- NULL; if (joint && length(cats)) { k <- !Reduce(`|`, lapply(cats, function(c) is.na(d[[c]]))); t <- as.data.frame(table(d[k, cats, drop = FALSE]), stringsAsFactors = FALSE)
    t <- t[t$Freq > 0, , drop = FALSE]; t$prob <- round(t$Freq / sum(t$Freq), 6); t$prob[nrow(t)] <- 1 - sum(t$prob[-nrow(t)]); t$Freq <- NULL; rownames(t) <- NULL; J <- t }
  list(n = n, seed = seed, cats = C, joint = J, strata_by = strata_by, conts = V, params = P) }
# target vs simulated, per stratum and covariate: mean and SD of the transformed values; median, 5th and 95th percentiles
ts_summary <- function(sim, spec) { by <- unlist(spec$strata_by %ts_or% character(0)); key <- ts_key(sim, by); CV <- spec$conts; out <- list()
  for (s in c("(all)", if (length(by)) sort(unique(key)))) { w <- if (s == "(all)") seq_len(nrow(sim)) else which(key == s); if (!length(w)) next
    p <- if (s == "(all)" && length(by)) NULL else ts_par(spec, s)
    for (i in seq_along(CV)) { x <- sim[[CV[[i]]$name]][w]; dok <- ts_domain_ok(x, CV[[i]]); z <- ts_tr(x[dok], CV[[i]])   # a value rounded onto a logit limit cannot be transformed
      out[[length(out) + 1L]] <- data.frame(Stratum = s, Covariate = CV[[i]]$name, N = length(w), Transformation = CV[[i]]$trans,
        `Target mean (transformed)` = if (is.null(p)) NA else unname(p$mean[i]), `Simulated mean` = mean(z), `Target SD` = if (is.null(p)) NA else unname(p$sd[i]), `Simulated SD` = stats::sd(z),
        Median = stats::median(x), P5 = unname(stats::quantile(x, 0.05)), P95 = unname(stats::quantile(x, 0.95)), Min = min(x), Max = max(x),
        `On a limit after rounding` = sum(!dok), check.names = FALSE, stringsAsFactors = FALSE) } }
  r <- do.call(rbind, out); rownames(r) <- NULL; r }
ts_cat_summary <- function(sim, spec) { G <- ts_cells(spec); k <- setdiff(names(G), ".p"); if (!length(k)) return(NULL)
  got <- table(do.call(paste, c(lapply(k, function(c) sim[[c]]), sep = " | "))) / nrow(sim); lab <- do.call(paste, c(lapply(k, function(c) G[[c]]), sep = " | "))
  data.frame(Combination = lab, Target = G$.p, Simulated = as.numeric(got[lab] %ts_or% 0), check.names = FALSE, stringsAsFactors = FALSE) }
# a spec as json and back (matrices as rows)
ts_save <- function(spec, f) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  for (k in names(spec$params)) spec$params[[k]]$cor <- lapply(seq_len(nrow(as.matrix(spec$params[[k]]$cor))), function(i) as.matrix(spec$params[[k]]$cor)[i, ])
  writeLines(jsonlite::toJSON(spec, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null"), f, useBytes = TRUE); f }
ts_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = FALSE); num <- function(x) as.numeric(unlist(lapply(x, function(v) v %ts_or% NA)))
  s$cats <- lapply(s$cats, function(c) list(name = c$name, levels = as.character(unlist(c$levels)), prob = num(c$prob)))
  s$conts <- lapply(s$conts, function(c) { for (k in c("lambda", "a", "b", "min", "max", "digits")) c[[k]] <- c[[k]] %ts_or% NA; c[c("lambda", "a", "b", "min", "max", "digits")] <- lapply(c[c("lambda", "a", "b", "min", "max", "digits")], as.numeric); c })
  s$strata_by <- as.character(unlist(s$strata_by)); if (!is.null(s$joint) && length(s$joint)) s$joint <- do.call(rbind, lapply(s$joint, as.data.frame, stringsAsFactors = FALSE)) else s$joint <- NULL
  for (k in names(s$params)) { p <- s$params[[k]]; s$params[[k]] <- list(mean = num(p$mean), sd = num(p$sd), cor = if (length(p$cor)) do.call(rbind, lapply(p$cor, num)) else matrix(numeric(0), 0, 0)) }
  s$n <- as.integer(s$n); s$seed <- as.integer(s$seed); s }
#<<< TS CORE

# the R script of a simulation: the functions above word for word, the spec, the simulation, the csv
ts_script <- function(spec, core_file, out_csv) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]
  c("# ============================================================================",
    sprintf("# Simulated covariates: %s, written by the PK workflow app (tab 12 Trial simulation) on %s", spec$name %ts_or% "", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R (Source): it draws the same subjects as the app (same seed) and writes them. The functions are those",
    "# of the app, word for word (trial_sim.R). To check: compare the csv with the one of the app.",
    "# ============================================================================", "", core, "",
    "# ---- the specification (categorical covariates, continuous covariates and their transformation, parameters per stratum)",
    paste0("spec <- ", paste(deparse(spec, width.cutoff = 500L, control = c("keepNA", "niceNames", "showAttributes")), collapse = "\n")), "",
    "sim <- ts_simulate(spec)",
    "print(ts_summary(sim, spec), digits = 4)",
    sprintf("utils::write.csv(sim, %s, row.names = FALSE)", deparse(out_csv)),
    sprintf("cat('Written: %s (', nrow(sim), 'subjects)\\n')", basename(out_csv))) }

# =============================================================================
# THE TAB (12 Trial simulation, step 1: covariates)
# =============================================================================
# categorical covariates as text, one per line: "SEX: M = 0.55, F = 0.45"
ts_cats_text <- function(C) paste(vapply(C, function(c) sprintf("%s: %s", c$name, paste(sprintf("%s = %s", unlist(c$levels), format(as.numeric(unlist(c$prob)), digits = 6, trim = TRUE)), collapse = ", ")), ""), collapse = "\n")
ts_parse_cats <- function(txt) { l <- trimws(strsplit(txt %ts_or% "", "\n")[[1]]); l <- l[nzchar(l)]
  lapply(l, function(x) { if (!grepl(":", x, fixed = TRUE)) stop("a line is: NAME: level = probability, level = probability (", x, ")", call. = FALSE)
    nm <- trimws(sub(":.*$", "", x)); p <- trimws(strsplit(sub("^[^:]*:", "", x), ",")[[1]]); p <- p[nzchar(p)]
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) stop("the name ", nm, ": letters, digits, _ or .", call. = FALSE)
    if (!length(p) || !all(grepl("=", p, fixed = TRUE))) stop(nm, ": each level needs '= probability'", call. = FALSE)
    pr <- suppressWarnings(as.numeric(sub("^[^=]*=", "", p))); if (anyNA(pr)) stop(nm, ": a probability is not a number", call. = FALSE)
    list(name = nm, levels = trimws(sub("=.*$", "", p)), prob = pr) }) }
# every stratum key of the strata_by covariates (all combinations of their levels)
ts_strata_keys <- function(spec) { by <- unlist(spec$strata_by %ts_or% character(0)); if (!length(by)) return(character(0))
  C <- Filter(function(c) c$name %in% by, spec$cats); C <- C[match(by, vapply(C, `[[`, "", "name"))]
  G <- expand.grid(lapply(stats::setNames(C, by), function(c) unlist(c$levels)), stringsAsFactors = FALSE); ts_key(G, by) }
# an example to start from scratch
ts_example <- function() list(n = 500L, seed = 1L, name = "example",
  cats = list(list(name = "SEX", levels = c("M", "F"), prob = c(0.5, 0.5)), list(name = "REGION", levels = c("EU", "US", "ASIA"), prob = c(0.5, 0.3, 0.2))), joint = NULL, strata_by = "SEX",
  conts = list(list(name = "WT", trans = "log", lambda = NA, a = NA, b = NA, min = 40, max = 160, digits = 1), list(name = "AGE", trans = "logit", lambda = NA, a = 18, b = 80, min = NA, max = NA, digits = 0),
               list(name = "CRCL", trans = "log", lambda = NA, a = NA, b = NA, min = 15, max = 250, digits = 0)),
  params = list("(all)" = list(mean = c(log(80), 0, log(100)), sd = c(0.18, 1, 0.3), cor = matrix(c(1, 0, 0.3, 0, 1, -0.5, 0.3, -0.5, 1), 3)),
                "SEX=F" = list(mean = c(log(66), 0, log(88)), sd = c(0.2, 1, 0.3), cor = matrix(c(1, 0, 0.3, 0, 1, -0.5, 0.3, -0.5, 1), 3))))
ts_ui <- function(id) { ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 1 Covariates of the simulated subjects",
      div(class = "small text-muted mb-2", "Each continuous covariate is changed into a normal one (log, logit, Box-Cox ...); together they are one multivariate normal with ",
          "means, SDs and correlations. The categorical covariates cut the population into strata, each with its own probability, and if you wish its own ",
          "means, SDs and correlations. Start from a dataset (everything estimated) or from scratch, change anything, simulate, save (with the R script)."),
      bslib::accordion(id = ns("acc"), open = "1 Start",
        bslib::accordion_panel("1 Start",
          radioButtons(ns("start"), NULL, c("From a dataset: estimate everything from it" = "data", "From scratch (an example to change)" = "scratch"), "data"),
          conditionalPanel("input.start == 'data'", ns = ns,
            div(class = "d-flex gap-2 align-items-end", div(style = "flex: 1", textInput(ns("path"), "Dataset (.csv, .xlsx, .xpt ...): one or more rows per subject", "", width = "100%")),
                actionButton(ns("browse"), "Browse ...", class = "btn-outline-primary btn-sm mb-3", icon = icon("folder-open"))),
            uiOutput(ns("est_ui"))),
          conditionalPanel("input.start == 'scratch'", ns = ns, actionButton(ns("new"), "Start from the example (SEX, REGION, WT, AGE, CRCL)", class = "btn-primary btn-sm", icon = icon("file")))),
        bslib::accordion_panel("2 Categorical covariates",
          textAreaInput(ns("cats"), "One per line:  NAME: level = probability, level = probability", "", rows = 4, width = "100%", placeholder = "SEX: M = 0.5, F = 0.5\nREGION: EU = 0.5, US = 0.3, ASIA = 0.2"),
          checkboxInput(ns("joint_on"), "Give the probability of each combination instead (e.g. region depends on sex)", FALSE),
          conditionalPanel("input.joint_on", ns = ns, DT::DTOutput(ns("joint"))),
          actionButton(ns("cats_go"), "Apply", class = "btn-primary btn-sm", icon = icon("check"))),
        bslib::accordion_panel("3 Continuous covariates",
          div(class = "small text-muted mb-1", "Double-click a cell to change it. Transformation: normal, log, logit, boxcox. Logit: the value is between the lower and upper limit. ",
              "Minimum / maximum: a subject outside is drawn again. Decimals: rounding."),
          DT::DTOutput(ns("conts")),
          div(class = "d-flex gap-2 align-items-end mt-2", textInput(ns("c_new"), "New covariate", "", width = "150px"),
              selectInput(ns("c_tr"), "Transformation", TS_TRANS, "log", width = "190px"), actionButton(ns("c_add"), "Add", class = "btn-outline-primary btn-sm mb-3", icon = icon("plus")),
              actionButton(ns("c_rm"), "Remove the selected", class = "btn-outline-secondary btn-sm mb-3", icon = icon("xmark")))),
        bslib::accordion_panel("4 Strata and parameters",
          uiOutput(ns("by_ui")),
          uiOutput(ns("stratum_ui")),
          div(class = "small text-muted mb-1", "Mean and SD on the transformed scale (log, logit ...). Or type the typical value (natural scale): the mean follows. 90 % of the subjects fall between P5 and P95."),
          DT::DTOutput(ns("pars")),
          div(class = "small fw-bold mt-2", "Correlations (transformed scale)"), DT::DTOutput(ns("cor")),
          div(class = "pk-btns mt-2", actionButton(ns("own"), "Give this stratum its own parameters", class = "btn-outline-primary btn-sm", icon = icon("code-branch")),
              actionButton(ns("same"), "Same as all subjects", class = "btn-outline-secondary btn-sm", icon = icon("equals")),
              actionButton(ns("fixcor"), "Make the correlations possible", class = "btn-outline-secondary btn-sm", icon = icon("wrench")))),
        bslib::accordion_panel("5 Simulate and save",
          div(class = "d-flex gap-2", numericInput(ns("n"), "Subjects", 500, min = 1, step = 100), numericInput(ns("seed"), "Seed", 1, min = 1)),
          actionButton(ns("sim"), "Simulate", class = "btn-success btn-sm", icon = icon("play")), tags$hr(),
          textInput(ns("name"), "Name", "covariates_1"),
          actionButton(ns("save"), "Save: specification, R script and simulated subjects", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("saved")),
          selectInput(ns("open_f"), "Open a saved specification", NULL, width = "100%"),
          actionButton(ns("open"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open"))))),
    div(uiOutput(ns("msg")),
        bslib::navset_card_tab(id = ns("vtab"),
          bslib::nav_panel("Summary", div(class = "small text-muted", "Target (what you asked) against simulated, per stratum. Means and SDs on the transformed scale."),
                           DT::DTOutput(ns("sum_c")), DT::DTOutput(ns("sum_k"))),
          bslib::nav_panel("Plots", selectInput(ns("p_cov"), "Covariate", NULL), plotOutput(ns("p_hist"), height = "320px"), plotOutput(ns("p_pairs"), height = "520px")),
          bslib::nav_panel("Subjects", DT::DTOutput(ns("subj"))),
          bslib::nav_panel("Specification", verbatimTextOutput(ns("spec_txt"))))))
}
ts_server <- function(id, project_dir = function() NULL) moduleServer(id, function(input, output, session) { ns <- session$ns
  rv <- reactiveValues(spec = NULL, sim = NULL, data = NULL, stratum = "(all)", saved_n = 0)
  folder <- reactive({ p <- project_dir(); file.path(if (is.null(p) || !nzchar(p)) file.path(Sys.getenv("PKWF_HOME", tempdir()), "trial_simulation_no_project") else p, "trial_simulation") })
  note <- function(m, type = "error") showNotification(m, type = type, duration = if (type == "error") 10 else 5)
  cnames <- reactive(vapply(rv$spec$conts %ts_or% list(), `[[`, "", "name"))
  set_spec <- function(s) { rv$spec <- s; updateTextAreaInput(session, "cats", value = ts_cats_text(s$cats)); updateCheckboxInput(session, "joint_on", value = !is.null(s$joint) && length(s$joint) > 0)
    updateNumericInput(session, "n", value = s$n %ts_or% 500); updateNumericInput(session, "seed", value = s$seed %ts_or% 1); rv$sim <- NULL
    if (!rv$stratum %in% c("(all)", ts_strata_keys(s))) rv$stratum <- "(all)" }
  # ---- 1 start
  observeEvent(input$browse, { if (!exists("native_pick")) { note("Type or paste the full path.", "message"); return() }
    later::later(function() withReactiveDomain(session, { p <- native_pick("file", isolate(input$path) %ts_or% "", "Select a dataset"); if (!is.na(p) && nzchar(p)) updateTextInput(session, "path", value = p) }), delay = 0.3) })
  observeEvent(input$path, { p <- gsub('^"|"$', "", trimws(input$path %ts_or% "")); rv$data <- NULL; if (!nzchar(p) || !file.exists(p)) return()
    rd <- if (exists("dt_read")) dt_read else function(f) utils::read.csv(f, na.strings = c(".", "", "NA"), stringsAsFactors = FALSE, check.names = FALSE)
    d <- tryCatch(rd(p), error = function(e) conditionMessage(e)); if (is.character(d)) { note(d); return() }; rv$data <- d })
  output$est_ui <- renderUI({ d <- rv$data; if (is.null(d)) return(div(class = "small text-muted", "Choose a dataset."))
    nm <- names(d); nu <- vapply(d, function(v) length(unique(v[!is.na(v)])), 0L); isn <- vapply(d, function(v) is.numeric(v) || !anyNA(suppressWarnings(as.numeric(v[!is.na(v)]))), TRUE)
    idc <- intersect(c("ID", "SUBJ", "USUBJID", "Subject"), nm)[1] %ts_or% ""; skip <- c(idc, "TIME", "DV", "AMT", "EVID", "MDV", "CMT", "TAD", "TAFD", "CObs", "CONC")
    catg <- setdiff(nm[!isn | nu <= 6], skip); cont <- setdiff(nm[isn & nu > 6], skip)
    tagList(div(class = "small", sprintf("%d rows, %d columns.", nrow(d), ncol(d))),
      selectInput(ns("e_id"), "Subject column (one row per subject is kept)", c("(one row = one subject)" = "", nm), idc, width = "100%"),
      selectizeInput(ns("e_cat"), "Categorical covariates", nm, catg, multiple = TRUE, width = "100%"),
      selectizeInput(ns("e_con"), "Continuous covariates", nm, cont, multiple = TRUE, width = "100%"),
      selectizeInput(ns("e_by"), "Strata with their own means, SDs and correlations (categorical)", nm, intersect("SEX", catg), multiple = TRUE, width = "100%"),
      checkboxInput(ns("e_joint"), "Probabilities of the combinations of the categories (keeps how they go together)", TRUE),
      radioButtons(ns("e_tr"), "Transformation of the continuous covariates", c("log when all values are > 0, else none" = "auto", "Box-Cox (lambda estimated for each)" = "boxcox", "none (normal)" = "normal"), "auto"),
      actionButton(ns("est"), "Estimate", class = "btn-primary btn-sm", icon = icon("calculator"))) })
  observeEvent(input$est, { d <- rv$data; req(d); con <- input$e_con %ts_or% character(0); cat <- input$e_cat %ts_or% character(0)
    if (length(intersect(con, cat))) { note(paste("A covariate cannot be both categorical and continuous:", paste(intersect(con, cat), collapse = ", "))); return() }
    tr <- if (input$e_tr == "auto") character(0) else stats::setNames(rep(input$e_tr, length(con)), con)
    s <- tryCatch(ts_estimate(d, cats = cat, conts = con, trans = tr, strata_by = intersect(input$e_by %ts_or% character(0), cat), joint = isTRUE(input$e_joint), id = input$e_id %ts_or% "", n = input$n %ts_or% 500, seed = input$seed %ts_or% 1),
                  error = function(e) conditionMessage(e)); if (is.character(s)) { note(s); return() }
    s$name <- sub("\\.[^.]*$", "", basename(input$path)); set_spec(s); note(sprintf("Estimated from %d subjects: %d categorical, %d continuous, %d strata.", if (nzchar(input$e_id %ts_or% "")) length(unique(d[[input$e_id]])) else nrow(d),
      length(cat), length(con), length(s$params) - 1L), "message"); bslib::accordion_panel_open("acc", "4 Strata and parameters") })
  observeEvent(input$new, { set_spec(ts_example()); bslib::accordion_panel_open("acc", "2 Categorical covariates") })
  # ---- 2 categorical
  joint_df <- reactive({ s <- rv$spec; if (is.null(s)) return(NULL); if (!is.null(s$joint) && length(s$joint)) return(as.data.frame(s$joint, stringsAsFactors = FALSE))
    G <- ts_cells(s); if (!length(s$cats)) return(NULL); names(G)[names(G) == ".p"] <- "prob"; G$prob <- signif(G$prob, 6); G })
  output$joint <- DT::renderDT({ J <- joint_df(); req(J); DT::datatable(J, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100),
    editable = list(target = "cell", disable = list(columns = which(names(J) != "prob") - 1L))) })
  observeEvent(input$joint_cell_edit, { J <- joint_df(); e <- input$joint_cell_edit; J[e$row, e$col + 1L] <- suppressWarnings(as.numeric(e$value)); s <- rv$spec; s$joint <- J; rv$spec <- s })
  observeEvent(input$cats_go, { s <- rv$spec %ts_or% list(n = input$n, seed = input$seed, cats = list(), conts = list(), strata_by = character(0), params = list("(all)" = list(mean = numeric(0), sd = numeric(0), cor = matrix(numeric(0), 0, 0))))
    C <- tryCatch(ts_parse_cats(input$cats), error = function(e) conditionMessage(e)); if (is.character(C)) { note(C); return() }
    old <- vapply(s$cats, function(c) paste(c$name, paste(unlist(c$levels), collapse = ",")), ""); s$cats <- C
    if (!isTRUE(input$joint_on)) s$joint <- NULL else if (is.null(s$joint) || !identical(old, vapply(C, function(c) paste(c$name, paste(unlist(c$levels), collapse = ",")), ""))) { G <- ts_cells(modifyList(s, list(joint = NULL))); names(G)[names(G) == ".p"] <- "prob"; s$joint <- G }
    s$strata_by <- intersect(unlist(s$strata_by), vapply(C, `[[`, "", "name")); keep <- c("(all)", ts_strata_keys(s)); s$params <- s$params[intersect(names(s$params), keep)]
    rv$spec <- s; rv$sim <- NULL; e <- ts_check(s); if (length(e)) note(paste(e, collapse = "\n"), "warning") else note("Categorical covariates applied.", "message") })
  # ---- 3 continuous
  cont_df <- reactive({ C <- rv$spec$conts; if (!length(C)) return(data.frame(Name = character(0)))
    g <- function(k) vapply(C, function(c) as.numeric(c[[k]] %ts_or% NA), 0)
    data.frame(Name = vapply(C, `[[`, "", "name"), Transformation = vapply(C, `[[`, "", "trans"), lambda = g("lambda"), `Lower limit (logit)` = g("a"), `Upper limit (logit)` = g("b"),
               Minimum = g("min"), Maximum = g("max"), Decimals = g("digits"), check.names = FALSE, stringsAsFactors = FALSE) })
  output$conts <- DT::renderDT(DT::datatable(cont_df(), rownames = FALSE, selection = "single", options = list(dom = "t", pageLength = 50, scrollX = TRUE),
    editable = list(target = "cell", disable = list(columns = 0L))))
  observeEvent(input$conts_cell_edit, { e <- input$conts_cell_edit; s <- rv$spec; i <- e$row; k <- c("name", "trans", "lambda", "a", "b", "min", "max", "digits")[e$col + 1L]; v <- trimws(e$value)
    if (k == "trans") { if (!v %in% TS_TRANS) { note("Transformation: normal, log, logit or boxcox."); rv$spec <- s; return() }; s$conts[[i]]$trans <- v
      if (v == "boxcox" && !is.finite(s$conts[[i]]$lambda %ts_or% NA)) s$conts[[i]]$lambda <- 1 }
    else s$conts[[i]][[k]] <- if (nzchar(v)) suppressWarnings(as.numeric(v)) else NA
    rv$spec <- s; rv$sim <- NULL })
  resize <- function(s, keep, add = 0L) { for (k in names(s$params)) { p <- ts_par_raw(s$params[[k]], length(keep) - add)
      m <- c(p$mean[keep[keep > 0]], rep(0, add)); sd <- c(p$sd[keep[keep > 0]], rep(1, add)); R <- diag(length(m)); kk <- keep[keep > 0]; if (length(kk)) R[seq_along(kk), seq_along(kk)] <- p$cor[kk, kk]
      s$params[[k]] <- list(mean = m, sd = sd, cor = R) }; s }
  ts_par_raw <- function(p, k) list(mean = as.numeric(unlist(p$mean))[seq_len(k)], sd = as.numeric(unlist(p$sd))[seq_len(k)],
                                   cor = if (k) matrix(as.numeric(if (is.matrix(p$cor)) p$cor else unlist(p$cor)), k) else matrix(numeric(0), 0, 0))
  observeEvent(input$c_add, { s <- rv$spec %ts_or% list(n = input$n, seed = input$seed, cats = list(), conts = list(), strata_by = character(0), params = list("(all)" = list(mean = numeric(0), sd = numeric(0), cor = matrix(numeric(0), 0, 0))))
    nm <- trimws(input$c_new %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) { note("The name: letters, digits, _ or . (starting with a letter)."); return() }
    if (nm %in% c(cnames(), vapply(s$cats, `[[`, "", "name"))) { note(paste(nm, "is already a covariate.")); return() }
    tr <- input$c_tr; k <- length(s$conts); s$conts[[k + 1L]] <- list(name = nm, trans = tr, lambda = if (tr == "boxcox") 1 else NA, a = if (tr == "logit") 0 else NA, b = if (tr == "logit") 1 else NA, min = NA, max = NA, digits = NA)
    s <- resize(s, seq_len(k), 1L); rv$spec <- s; rv$sim <- NULL; updateTextInput(session, "c_new", value = "")
    note(sprintf("%s added: set its mean and SD (panel 4)%s.", nm, if (tr == "logit") " and its logit limits" else ""), "message") })
  observeEvent(input$c_rm, { i <- input$conts_rows_selected; s <- rv$spec; if (!length(i) || is.null(s)) { note("Select a row first.", "message"); return() }
    k <- length(s$conts); s$conts <- s$conts[-i]; s <- resize(s, setdiff(seq_len(k), i)); rv$spec <- s; rv$sim <- NULL })
  # ---- 4 strata and parameters
  output$by_ui <- renderUI({ s <- rv$spec; ch <- vapply(s$cats %ts_or% list(), `[[`, "", "name")
    selectizeInput(ns("by"), "Strata with their own parameters: the categorical covariates that change the continuous ones", ch, unlist(s$strata_by), multiple = TRUE, width = "100%") })
  observeEvent(input$by, ignoreNULL = FALSE, ignoreInit = TRUE, { s <- rv$spec; req(s); b <- input$by %ts_or% character(0); if (identical(b, unlist(s$strata_by) %ts_or% character(0))) return()
    s$strata_by <- b; keep <- c("(all)", ts_strata_keys(s)); gone <- setdiff(names(s$params), keep); s$params <- s$params[intersect(names(s$params), keep)]
    if (length(gone)) note(paste("Parameters dropped for:", paste(gone, collapse = ", ")), "warning"); rv$spec <- s; rv$sim <- NULL })
  output$stratum_ui <- renderUI({ s <- rv$spec; req(s); k <- ts_strata_keys(s); lab <- ifelse(k %in% names(s$params), paste(k, "(own parameters)"), paste(k, "(same as all)"))
    selectInput(ns("stratum"), "Show the parameters of", c("All subjects (and every stratum without its own)" = "(all)", stats::setNames(k, lab)), rv$stratum, width = "100%") })
  observeEvent(input$stratum, rv$stratum <- input$stratum)
  cur <- reactive({ s <- rv$spec; req(s, length(s$conts)); k <- rv$stratum; list(key = if (k %in% names(s$params)) k else "(all)", own = k %in% names(s$params), p = ts_par(s, if (k %in% names(s$params)) k else "(all)")) })
  output$pars <- DT::renderDT({ x <- cur(); C <- rv$spec$conts
    q <- function(z) vapply(seq_along(C), function(i) ts_itr(z[i], C[[i]]), 0)
    d <- data.frame(Covariate = names(x$p$mean), `Mean (transformed)` = signif(x$p$mean, 6), `SD (transformed)` = signif(x$p$sd, 6), `Typical value` = signif(q(x$p$mean), 4),
                    P5 = signif(q(x$p$mean - 1.6449 * x$p$sd), 4), P95 = signif(q(x$p$mean + 1.6449 * x$p$sd), 4), check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", caption = if (!x$own && rv$stratum != "(all)") "This stratum uses the parameters of all subjects: click 'Give this stratum its own parameters' to change them.",
      options = list(dom = "t", pageLength = 50), editable = if (x$own) list(target = "cell", disable = list(columns = c(0L, 4L, 5L))) else FALSE) })
  observeEvent(input$pars_cell_edit, { e <- input$pars_cell_edit; s <- rv$spec; k <- cur()$key; v <- suppressWarnings(as.numeric(e$value)); i <- e$row
    if (is.na(v)) { note("A number, please."); rv$spec <- s; return() }; p <- ts_par(s, k)
    if (e$col == 1L) p$mean[i] <- v else if (e$col == 2L) { if (v <= 0) { note("The SD must be > 0."); rv$spec <- s; return() }; p$sd[i] <- v }
    else if (e$col == 3L) { cv <- s$conts[[i]]; if (!ts_domain_ok(v, cv)) { note("This value is outside the range of the transformation."); rv$spec <- s; return() }; p$mean[i] <- ts_tr(v, cv) }
    s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; rv$sim <- NULL })
  output$cor <- DT::renderDT({ x <- cur(); R <- round(x$p$cor, 4); d <- data.frame(Covariate = rownames(R), R, check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 50, scrollX = TRUE), editable = if (x$own) list(target = "cell", disable = list(columns = 0L)) else FALSE) })
  observeEvent(input$cor_cell_edit, { e <- input$cor_cell_edit; s <- rv$spec; k <- cur()$key; v <- suppressWarnings(as.numeric(e$value)); i <- e$row; j <- e$col
    if (is.na(v) || abs(v) > 1 || (i == j && v != 1)) { note("A correlation is between -1 and 1 (1 on the diagonal)."); rv$spec <- s; return() }
    p <- ts_par(s, k); p$cor[i, j] <- p$cor[j, i] <- v; s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; rv$sim <- NULL })
  observeEvent(input$own, { s <- rv$spec; k <- rv$stratum; if (is.null(s) || k == "(all)") { note("Choose a stratum first (above).", "message"); return() }
    p <- ts_par(s, "(all)"); s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; note(paste(k, "now has its own parameters (a copy of those of all subjects): change them."), "message") })
  observeEvent(input$same, { s <- rv$spec; k <- rv$stratum; if (is.null(s) || k == "(all)") return(); s$params[[k]] <- NULL; rv$spec <- s; rv$sim <- NULL })
  observeEvent(input$fixcor, { s <- rv$spec; req(s); for (k in names(s$params)) { p <- ts_par(s, k); s$params[[k]]$cor <- unname(round(ts_fix_cor(p$cor), 4)) }; rv$spec <- s
    e <- ts_check(s); note(if (length(e)) paste(e, collapse = "\n") else "The correlations are now possible (the nearest possible ones).", if (length(e)) "warning" else "message") })
  # ---- 5 simulate, save, open
  observeEvent(input$sim, { s <- rv$spec; if (is.null(s)) { note("Start from a dataset or from the example first (panel 1)."); return() }
    s$n <- as.integer(input$n %ts_or% 500); s$seed <- as.integer(input$seed %ts_or% 1); rv$spec <- s
    t0 <- Sys.time(); x <- tryCatch(ts_simulate(s), error = function(e) conditionMessage(e)); if (is.character(x)) { note(x); return() }
    rv$sim <- x; note(sprintf("%d subjects simulated in %.1f s.", nrow(x), as.numeric(difftime(Sys.time(), t0, units = "secs"))), "message"); bslib::nav_select("vtab", "Summary") })
  observe({ f <- list.files(folder(), "\\.json$", full.names = TRUE); rv$saved_n; updateSelectInput(session, "open_f", choices = stats::setNames(f, sub("\\.json$", "", basename(f)))) })
  observeEvent(input$save, { s <- rv$spec; nm <- trimws(input$name %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    if (is.null(s)) { note("Nothing to save yet."); return() }; s$name <- nm; s$n <- as.integer(input$n %ts_or% 500); s$seed <- as.integer(input$seed %ts_or% 1)
    x <- tryCatch(ts_simulate(s), error = function(e) conditionMessage(e)); if (is.character(x)) { note(x); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); jf <- ts_save(s, file.path(fd, paste0(nm, ".json"))); cf <- file.path(fd, paste0(nm, ".csv")); utils::write.csv(x, cf, row.names = FALSE)
    sf <- file.path(fd, paste0(nm, ".R")); writeLines(ts_script(ts_load(jf), TS_FILE, cf), sf, useBytes = TRUE); rv$spec <- s; rv$sim <- x; rv$saved_n <- rv$saved_n + 1
    output$saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(jf), " (the specification)"), tags$li(basename(sf), " (the R script: Source it to draw the same subjects)"),
                                                                                tags$li(basename(cf), sprintf(" (%d simulated subjects)", nrow(x)))))) })
  observeEvent(input$open, { f <- input$open_f; if (!length(f) || !file.exists(f)) return(); s <- tryCatch(ts_load(f), error = function(e) conditionMessage(e)); if (is.character(s)) { note(s); return() }
    set_spec(s); updateTextInput(session, "name", value = s$name %ts_or% sub("\\.json$", "", basename(f))); note(paste("Opened", basename(f)), "message") })
  # ---- the right side
  output$msg <- renderUI({ s <- rv$spec; if (is.null(s)) return(div(class = "alert alert-info small", "Start in panel 1: from a dataset, or from the example."))
    e <- ts_check(s); if (length(e)) div(class = "alert alert-danger small", tags$b("To fix before simulating:"), tags$ul(lapply(e, tags$li)))
    else div(class = "alert alert-success small py-2", sprintf("%d categorical, %d continuous covariates; %d strata with their own parameters. Ready to simulate.", length(s$cats), length(s$conts), length(s$params) - 1L)) })
  output$sum_c <- DT::renderDT({ x <- rv$sim; req(x); r <- ts_summary(x, rv$spec); for (k in names(r)) if (is.numeric(r[[k]])) r[[k]] <- signif(r[[k]], 4)
    DT::datatable(r, rownames = FALSE, options = list(dom = "t", pageLength = 200, scrollX = TRUE)) })
  output$sum_k <- DT::renderDT({ x <- rv$sim; req(x); r <- ts_cat_summary(x, rv$spec); req(r); r$Target <- signif(r$Target, 4); r$Simulated <- signif(r$Simulated, 4)
    DT::datatable(r, rownames = FALSE, caption = "Categories: probability of each combination", options = list(dom = "t", pageLength = 200)) })
  observe(updateSelectInput(session, "p_cov", choices = cnames()))
  output$p_hist <- renderPlot({ x <- rv$sim; k <- input$p_cov; req(x, k %in% names(x)); by <- unlist(rv$spec$strata_by); g <- if (length(by)) ts_key(x, by) else rep("all", nrow(x))
    u <- sort(unique(g)); cl <- grDevices::hcl.colors(max(2, length(u)), "Dark 3")[seq_along(u)]; br <- pretty(range(x[[k]]), 40)
    graphics::par(mar = c(4, 4, 1, 1)); h <- lapply(u, function(v) graphics::hist(x[[k]][g == v], breaks = br, plot = FALSE))
    graphics::plot(NA, xlim = range(br), ylim = c(0, max(vapply(h, function(z) max(z$density), 0))), xlab = k, ylab = "Density")
    for (i in seq_along(u)) graphics::lines(h[[i]]$mids, h[[i]]$density, type = "s", col = cl[i], lwd = 2); graphics::legend("topright", u, col = cl, lwd = 2, bty = "n") })
  output$p_pairs <- renderPlot({ x <- rv$sim; nm <- cnames(); req(x, length(nm) >= 2); w <- if (nrow(x) > 3000) sample(nrow(x), 3000) else seq_len(nrow(x))
    by <- unlist(rv$spec$strata_by); g <- if (length(by)) ts_key(x, by) else rep("all", nrow(x)); u <- sort(unique(g)); cl <- grDevices::hcl.colors(max(2, length(u)), "Dark 3")[seq_along(u)]
    graphics::pairs(x[w, nm], col = grDevices::adjustcolor(cl[match(g[w], u)], 0.5), pch = 16, cex = 0.5, gap = 0.3) })
  output$subj <- DT::renderDT({ x <- rv$sim; req(x); DT::datatable(x, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$spec_txt <- renderText({ s <- rv$spec; req(s); paste(utils::capture.output(utils::str(s, give.attr = FALSE, vec.len = 6)), collapse = "\n") })
})
TS_FILE <- if (exists("APP_DIR")) file.path(APP_DIR, "trial_sim.R") else "trial_sim.R"
#<<< QC whole file
