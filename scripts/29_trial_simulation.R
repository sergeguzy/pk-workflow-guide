###############################################################################################
#  QC STEP 29 - Trial simulation: the covariates of the simulated subjects (step 1) and the model (step 2)
#
#  Does:      Joint distribution of the covariates (tab 12): each continuous covariate
#             transformed to normal (log, logit between limits, Box-Cox), means, SDs and
#             correlations per stratum of the categorical covariates, probabilities of the
#             categories (or of their combinations), limits redrawn; estimation from a
#             dataset. Step 2: the model of the simulation (a fit with its final estimates,
#             a model of the project or of the Library, PML code): fixed effects, omega
#             matrix with IOV, residual SDs read and written in the PML, covariates linked
#             to step 1, a test simulation by the NLME engine. Each saved simulation also
#             writes its own R script with these functions. The end of the file is the app
#             screen.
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
#             ts_cat_summary, ts_save, ts_load, ts_calls, ts_split, ts_nocomment,
#             ts_sub_calls, ts_fmt, ts_model_read, ts_model_set, ts_no_iiv,
#             ts_model_from_fit, ts_engine_sim, ts_codes, ts_test_design, ts_bands,
#             ts_script, ts_cats_text, ts_parse_cats, ts_strata_keys, ts_example,
#             ts_cov_ui, ts_server, ts_ui, ts_model_ui, ts_model_logic, ts_same_block,
#             ts_model_script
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
# ---- STEP 2: the MODEL used for the simulation ------------------------------------------------------------------
# The model is PML (the language of Phoenix NLME / RsNLME): from a finished fit (its final estimates), from a model of the
# project or of the Library (its values), or drawn in the Model builder. ts_model_read finds in it what the simulation
# needs: fixed effects, the omega matrix (between-subject AND inter-occasion etas: same() = one eta per occasion with the
# variance of the first), residual error SDs, covariates, dose points, responses. ts_model_set writes new values into
# it. The NLME engine simulates it (ts_engine_sim): exact for every model the engine fits (ODEs, closed forms, reset,
# procedures, categorical, count, time-to-event, Markov responses).
# the inside of every kw( ... ) of a text (balanced parentheses), with its position
ts_calls <- function(txt, kw) { out <- list(); rx <- sprintf("(?<![A-Za-z0-9_])%s\\s*\\(", kw); m <- gregexpr(rx, txt, perl = TRUE)[[1]]
  if (m[1] < 0) return(out); ch <- strsplit(txt, "")[[1]]
  for (k in seq_along(m)) { a <- m[k] + attr(m, "match.length")[k]; d <- 1L; j <- a
    while (j <= length(ch) && d > 0L) { if (ch[j] == "(") d <- d + 1L else if (ch[j] == ")") d <- d - 1L; j <- j + 1L }
    out[[length(out) + 1L]] <- list(from = a, to = j - 2L, inner = if (j - 2L >= a) paste(ch[a:(j - 2L)], collapse = "") else "") }
  out }
# split on the commas outside parentheses
ts_split <- function(s) { ch <- strsplit(s, "")[[1]]; out <- character(0); cu <- character(0); d <- 0L
  for (c1 in ch) { if (c1 %in% c("(", "{")) d <- d + 1L; if (c1 %in% c(")", "}")) d <- d - 1L
    if (c1 == "," && d == 0L) { out <- c(out, paste(cu, collapse = "")); cu <- character(0) } else cu <- c(cu, c1) }
  trimws(c(out, paste(cu, collapse = ""))) }
ts_nocomment <- function(pml) paste(sub("(#|//).*$", "", pml), collapse = "\n")
# replace the inside of every kw(...) by fun(inside)
ts_sub_calls <- function(txt, kw, fun) { cl <- ts_calls(txt, kw); if (!length(cl)) return(txt)
  for (c0 in rev(cl)) txt <- paste0(substr(txt, 1L, c0$from - 1L), fun(c0$inner), substr(txt, c0$to + 1L, nchar(txt))); txt }
ts_fmt <- function(v) format(signif(v, 7), scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
ts_model_read <- function(pml) { x <- ts_nocomment(pml); num <- function(s) suppressWarnings(as.numeric(trimws(s)))
  # fixed effects: name(freeze) = c(lower, value, upper) or name = value
  fx <- do.call(rbind, lapply(unlist(lapply(ts_calls(x, "fixef"), function(c0) ts_split(c0$inner))), function(q) { if (!grepl("=", q)) return(NULL)
    lhs <- trimws(sub("=.*$", "", q)); rhs <- trimws(sub("^[^=]*=", "", q)); nm <- trimws(sub("\\(.*$", "", lhs))
    v <- if (grepl("^c\\s*\\(", rhs)) { p <- ts_split(sub("^c\\s*\\((.*)\\)\\s*$", "\\1", rhs)); c(num(p[1]), num(if (length(p) >= 2) p[2] else p[1]), num(if (length(p) >= 3) p[3] else NA)) }
         else c(NA, num(rhs), NA)
    data.frame(name = nm, value = v[2], lower = v[1], upper = v[3], freeze = grepl("freeze", lhs), stringsAsFactors = FALSE) }))
  if (is.null(fx)) fx <- data.frame(name = character(0), value = numeric(0), lower = numeric(0), upper = numeric(0), freeze = logical(0))
  # random effects: diag(...) = c(...), block(...) = c(lower triangle by row), same(...) = the variance of the item before
  it <- list(); for (c0 in ts_calls(x, "ranef")) for (q in ts_split(c0$inner)) { lhs <- trimws(sub("=.*$", "", q))
    ty <- sub("\\s*\\(.*$", "", lhs); nm <- trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs)))
    if (ty == "same") { it[[length(it) + 1L]] <- list(type = "same", names = nm, values = numeric(0), freeze = FALSE); next }
    if (!ty %in% c("diag", "block")) { ty <- "diag"; nm <- trimws(sub("\\(.*$", "", lhs)) }
    rhs <- trimws(sub("^[^=]*=", "", q)); v <- num(ts_split(sub("^c\\s*\\((.*)\\)\\s*$", "\\1", rhs)))
    it[[length(it) + 1L]] <- list(type = ty, names = nm, values = v, freeze = grepl("freeze", sub("^[a-z]+\\s*\\([^)]*\\)", "", lhs))) }
  en <- unique(unlist(lapply(it, `[[`, "names"))); O <- matrix(0, length(en), length(en), dimnames = list(en, en)); same_of <- stats::setNames(character(0), character(0)); prev <- NULL
  for (z in it) { k <- length(z$names)
    if (z$type == "diag") for (i in seq_len(k)) O[z$names[i], z$names[i]] <- z$values[i]
    else if (z$type == "block") { p <- 0L; for (i in seq_len(k)) for (j in seq_len(i)) { p <- p + 1L; O[z$names[i], z$names[j]] <- O[z$names[j], z$names[i]] <- z$values[p] } }
    else if (!is.null(prev) && length(prev$names) == k) { for (i in seq_len(k)) for (j in seq_len(k)) O[z$names[i], z$names[j]] <- O[prev$names[i], prev$names[j]]; same_of[z$names] <- prev$names }
    if (z$type != "same") prev <- z }
  # residual error SDs: error(name(freeze) = value)
  sg <- do.call(rbind, lapply(unlist(lapply(ts_calls(x, "error"), function(c0) ts_split(c0$inner))), function(q) { if (!grepl("=", q)) return(NULL)
    lhs <- trimws(sub("=.*$", "", q)); data.frame(name = trimws(sub("\\(.*$", "", lhs)), value = num(sub("^[^=]*=", "", q)), freeze = grepl("freeze", lhs), stringsAsFactors = FALSE) }))
  if (is.null(sg)) sg <- data.frame(name = character(0), value = numeric(0), freeze = logical(0))
  # covariates (categorical: X()), dose points, responses
  cv <- unlist(lapply(c("covariate", "fcovariate", "interpolate"), function(k) unlist(lapply(ts_calls(x, k), function(c0) ts_split(c0$inner)))))
  cv <- cv[nzchar(cv)]; cvn <- trimws(gsub("[()*]", "", cv)); covs <- data.frame(name = cvn, categorical = grepl("\\(\\s*\\)", cv), stringsAsFactors = FALSE)[!duplicated(cvn), , drop = FALSE]
  dp <- unlist(lapply(c("dosepoint", "dosepoint2"), function(k) vapply(ts_calls(x, k), function(c0) trimws(ts_split(c0$inner)[1]), "")))
  dur <- unlist(lapply(c("dosepoint", "dosepoint2"), function(k) vapply(ts_calls(x, k), function(c0) { p <- ts_split(c0$inner); d <- grep("^duration\\s*=", p, value = TRUE)[1]
    if (is.na(d)) "" else gsub("[() ]", "", sub("^duration\\s*=", "", d)) }, "")))
  ob <- do.call(rbind, lapply(ts_calls(x, "observe"), function(c0) { p <- ts_split(c0$inner)[1]; o <- trimws(sub("=.*$", "", p)); e <- trimws(sub("^[^=]*=", "", p))
    pr <- regmatches(e, regexpr("^\\(?\\s*[A-Za-z_][A-Za-z0-9_]*", e)); pr <- gsub("[( ]", "", pr)
    data.frame(name = o, pred = if (length(pr) && !grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*\\(", sub("^\\(\\s*", "", e))) pr else NA_character_, kind = "continuous", stringsAsFactors = FALSE) }))
  for (k in c("multi", "LL", "count", "ordinal", "event")) for (c0 in ts_calls(x, k)) ob <- rbind(ob, data.frame(name = trimws(ts_split(c0$inner)[1]), pred = NA_character_, kind = k, stringsAsFactors = FALSE))
  if (is.null(ob)) ob <- data.frame(name = character(0), pred = character(0), kind = character(0))
  # occasion covariates: (OCC == k) * nXIOVk
  occ <- unique(sub("^\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*==.*$", "\\1", regmatches(x, gregexpr("\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*==\\s*[0-9]+\\s*\\)\\s*\\*\\s*n[A-Za-z0-9_]*", x))[[1]]))
  list(fixef = fx, omega = O, same = same_of, sigma = sg, covs = covs, doses = unique(dp), dur = stats::setNames(dur, dp)[!duplicated(dp)], obs = ob, occ = occ) }
# write values into the PML: fixef = named values, omega = matrix (named etas; same() items untouched: they follow the
# item before), sigma = named residual SDs. Bounds, freeze and comments are kept.
ts_model_set <- function(pml, fixef = NULL, omega = NULL, sigma = NULL) {
  x <- paste(pml, collapse = "\n"); rx <- function(n) gsub("([.])", "\\\\\\1", n)
  if (length(fixef)) x <- ts_sub_calls(x, "fixef", function(s) { for (n in names(fixef)) { v <- ts_fmt(fixef[[n]])
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(\\s*[^,()]*,\\s*)[^,()]*", rx(n)), paste0("\\1", v), s, perl = TRUE)
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*)(-?[0-9.]+([eE][-+]?[0-9]+)?)(?=\\s*(,|$|\\n))", rx(n)), paste0("\\1", v), s, perl = TRUE) }; s })
  if (length(sigma)) x <- ts_sub_calls(x, "error", function(s) { for (n in names(sigma))
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*)(-?[0-9.]+([eE][-+]?[0-9]+)?)", rx(n)), paste0("\\1", ts_fmt(sigma[[n]])), s, perl = TRUE); s })
  if (!is.null(omega) && length(omega)) x <- ts_sub_calls(x, "ranef", function(s) { q <- ts_split(s)
      q <- vapply(q, function(z) { lhs <- trimws(sub("=.*$", "", z)); ty <- sub("\\s*\\(.*$", "", lhs); if (!ty %in% c("diag", "block")) return(z)
        nm <- trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs))); if (!all(nm %in% rownames(omega))) return(z)
        v <- if (ty == "diag") diag(omega)[nm] else unlist(lapply(seq_along(nm), function(i) omega[nm[i], nm[seq_len(i)]]))
        paste0(lhs, " = c(", paste(vapply(v, ts_fmt, ""), collapse = ", "), ")") }, "")
      paste(q, collapse = ", ") })
  strsplit(x, "\n", fixed = TRUE)[[1]] }
# no between-subject variability: every variance x 1e-8 (each simulated subject = the typical subject of its covariates)
ts_no_iiv <- function(pml) { m <- ts_model_read(pml); if (!length(m$omega)) return(pml); ts_model_set(pml, omega = m$omega * 1e-8) }
# the model of a FINISHED FIT with its final estimates (theta.csv: fixed effects and residual SDs; omega.csv: the matrix)
ts_model_from_fit <- function(fit_dir) {
  mf <- file.path(fit_dir, "fitted_model.mmdl"); L <- if (file.exists(mf)) readLines(mf, warn = FALSE) else readLines(file.path(fit_dir, "test.mdl"), warn = FALSE)
  a <- which(trimws(L) == "##MODEL")[1]; if (!is.na(a)) { b <- grep("^##", L); b <- b[b > a][1]; L <- L[(a + 1L):(if (is.na(b)) length(L) else b - 1L)] }
  L <- L[!grepl("^\\s*secondary\\s*\\(", L)]; m <- ts_model_read(L)
  th <- utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE); v <- stats::setNames(suppressWarnings(as.numeric(th$Estimate)), th$Parameter)
  O <- NULL; om <- tryCatch(utils::read.csv(file.path(fit_dir, "omega.csv"), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (!is.null(om)) { et <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    if (!is.na(i0) && length(et)) { B <- om[seq(i0 + 1L, length.out = length(et)), , drop = FALSE]; O <- m$omega
      for (r in seq_len(nrow(B))) if (B$Label[r] %in% rownames(O)) for (c0 in intersect(et, colnames(O))) O[B$Label[r], c0] <- suppressWarnings(as.numeric(B[[c0]][r])) } }
  ts_model_set(L, fixef = v[intersect(names(v), m$fixef$name)], omega = O, sigma = v[intersect(names(v), m$sigma$name)]) }
# simulate a PML model with the NLME engine on a design (data.frame with the columns of `map`, one row per dose / record).
# map: named vector model name -> design column (id, time, dose points, covariates, responses). Every subject needs at
# least one observation record (else the engine draws no random effects). times: output times; vars: the outputs
# (predictions and responses). Returns data.frame(ID, time, <vars>), every subject x every output time.
ts_engine_sim <- function(pml, design, map, times, vars, wd, seed = 1L) {
  dir.create(wd, recursive = TRUE, showWarnings = FALSE); wd <- normalizePath(wd, winslash = "/"); old <- list.files(wd, full.names = TRUE); unlink(old, recursive = TRUE)
  utils::write.csv(design, file.path(wd, "design.csv"), row.names = FALSE, quote = FALSE, na = ".")
  p <- pml; p[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", p[1])
  meth <- if (length(ts_calls(ts_nocomment(p), "ranef"))) "FOCE-ELS" else "Naive-Pooled"
  L <- c("##DATA design.csv", "", paste0("##MAP  ", paste(paste0(names(map), "=", map), collapse = " ")), "", "##MODEL", p, "",
         "##TABLES", sprintf('simtbl(file="sim_out.csv", time(%s), %s)', paste(ts_fmt(sort(unique(times))), collapse = ", "), paste(vars, collapse = ", ")), "",
         "##ESTARGS", sprintf("sort=FALSE method=%s numIterations=0 stdErr=None", meth), "", "##SIMARGS", sprintf("numReplicates=1 seed=%d sort=FALSE", as.integer(seed)), "")
  mf <- file.path(wd, "simulation.mmdl"); writeLines(L, mf); hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
               '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = hj), silent = TRUE))); setwd(owd)
  f <- list.files(wd, "^sim_out\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 50) { ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the engine gave no simulation:", utils::head(msg[nzchar(msg)], 5)), collapse = "\n"), call. = FALSE) }
  S <- utils::read.csv(f, check.names = FALSE); nm <- names(S)
  ic <- rev(grep("^id[0-9]", nm, value = TRUE)); ic <- ic[vapply(ic, function(c0) length(unique(S[[c0]])) > 1, TRUE)][1]; if (is.na(ic)) ic <- grep("^id", nm, value = TRUE)[1]
  out <- data.frame(ID = S[[ic]], time = as.numeric(S$time)); for (v in vars) out[[v]] <- suppressWarnings(as.numeric(S[[v]]))
  out <- out[order(out$ID, out$time), , drop = FALSE]; out <- out[!duplicated(out[, c("ID", "time")], fromLast = TRUE), , drop = FALSE]; rownames(out) <- NULL
  attr(out, "files") <- c(mf, file.path(wd, "design.csv")); out }
# categorical codes: "M = 0, F = 1" -> c(M = "0", F = "1")
ts_codes <- function(txt) { p <- trimws(strsplit(txt %ts_or% "", ",")[[1]]); p <- p[grepl("=", p, fixed = TRUE)]; stats::setNames(trimws(sub("^[^=]*=", "", p)), trimws(sub("=.*$", "", p))) }
# a TEST design: every subject of `subj` (the simulated covariates of step 1) gets one regimen (amt every tau, n doses
# into dose point dose_to, infusion duration dur when the model reads it) and one observation record (tau / 2).
# covmap: model covariate -> list(col = column of subj or "", value = fixed value, codes = "M = 0, F = 1"); occasion
# covariates: the dose number (each dose starts a new occasion) or 1.
ts_test_design <- function(model, subj, amt, tau, n, dose_to, dur = 0, covmap = list(), occ_per_dose = TRUE) {
  m <- if (is.list(model) && !is.null(model$fixef)) model else ts_model_read(model)
  if (!dose_to %in% m$doses) stop("dose point ", dose_to, " is not in the model (", paste(m$doses, collapse = ", "), ")", call. = FALSE)
  N <- nrow(subj); tt <- (seq_len(n) - 1) * tau; nr <- length(tt) + 1L
  D <- data.frame(ID = rep(seq_len(N), each = nr), TIME = rep(c(tt, tau / 2), N), stringsAsFactors = FALSE)
  isobs <- rep(c(rep(FALSE, length(tt)), TRUE), N); D$AMT <- ifelse(isobs, NA, amt)
  ob <- m$obs$name[m$obs$kind == "continuous"][1]; if (is.na(ob)) ob <- m$obs$name[1]
  D$DV <- ifelse(isobs, 1, NA); D$MDV <- as.integer(!isobs)
  map <- c(id = "ID", time = "TIME"); map[dose_to] <- "AMT"; map[ob] <- "DV"; map["MDV"] <- "MDV"
  ds <- m$dur[[dose_to]] %ts_or% ""; if (nzchar(ds) && ds %in% m$covs$name) { D$DUR <- ifelse(isobs, NA, dur); map[ds] <- "DUR" }
  ndose <- rep(c(seq_along(tt), length(tt)), N)
  for (k in setdiff(m$covs$name, c(ds, names(map)))) { cm <- covmap[[k]] %ts_or% list(); col <- cm$col %ts_or% ""
    if (k %in% m$occ) { v <- if (isTRUE(occ_per_dose)) ndose else rep(1L, nrow(D)) }
    else if (nzchar(col)) { if (!col %in% names(subj)) stop("covariate ", k, ": no column ", col, " in the simulated subjects", call. = FALSE); v <- subj[[col]][D$ID]
      cd <- ts_codes(cm$codes %ts_or% ""); if (length(cd)) { u <- setdiff(unique(as.character(v)), names(cd)); if (length(u)) stop("covariate ", k, ": no code for ", paste(u, collapse = ", "), call. = FALSE); v <- unname(cd[as.character(v)]) } }
    else if (!is.null(cm$value) && nzchar(as.character(cm$value))) v <- rep(cm$value, nrow(D))
    else stop("covariate ", k, " of the model: choose a simulated covariate or give a value", call. = FALSE)
    D[[k]] <- v; map[k] <- k }
  for (k in setdiff(m$doses, names(map))) { cn <- paste0("AMT_", k); D[[cn]] <- NA; map[k] <- cn }      # the other dose points: no dose
  o <- order(D$ID, D$TIME, !is.na(D$AMT)); D <- D[o, , drop = FALSE]; rownames(D) <- NULL                # by subject and time (a sample before a dose at the same time)
  list(design = D, map = map, obs = ob) }
# percentiles by time of every output
ts_bands <- function(S, vars, probs = c(0.05, 0.5, 0.95)) do.call(rbind, lapply(vars, function(v) { q <- stats::aggregate(S[[v]], list(time = S$time), function(z) stats::quantile(z, probs, na.rm = TRUE, names = FALSE))
  data.frame(output = v, time = q$time, p05 = q$x[, 1], median = q$x[, 2], p95 = q$x[, 3]) }))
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
ts_cov_ui <- function(ns) {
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
  ts_model_logic(input, output, session, rv, folder, note)                                   # step 2: the model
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

# ---- the tab: 1 Covariates | 2 Model (more steps will come: design, endpoints, adverse events, enrollment, dropout)
ts_ui <- function(id) { ns <- NS(id)
  bslib::navset_underline(id = ns("step"),
    bslib::nav_panel("1  Covariates", ts_cov_ui(ns)),
    bslib::nav_panel("2  Model", ts_model_ui(ns))) }
ts_model_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 2 The model used for the simulation",
    div(class = "small text-muted mb-2", "The model that will generate the responses of the simulated subjects: its structure, fixed effects, random effects ",
        "(between subjects and between occasions) and residual error. Take a finished fit (its final estimates), or a model of your project or of the Library ",
        "(drawn or changed in the Model builder), then set the values. The NLME engine simulates it, exactly as Phoenix would."),
    bslib::accordion(id = ns("macc"), open = "A Model",
      bslib::accordion_panel("A Model",
        radioButtons(ns("m_src"), NULL, c("A finished fit of the project (final estimates)" = "fit", "A model of the project or of the Library" = "file", "PML code (paste)" = "code"), "fit"),
        conditionalPanel("input.m_src == 'fit'", ns = ns, selectInput(ns("m_fit"), "Fit", NULL, width = "100%")),
        conditionalPanel("input.m_src == 'file'", ns = ns, selectInput(ns("m_file"), "Model", NULL, width = "100%"),
          div(class = "small text-muted mb-2", "To draw a new model or change one: the Model builder (tab 4); save it there, then click Refresh.")),
        conditionalPanel("input.m_src == 'code'", ns = ns, textAreaInput(ns("m_code"), NULL, "", rows = 8, width = "100%", placeholder = "test(){ ... }")),
        div(class = "pk-btns", actionButton(ns("m_load"), "Use this model", class = "btn-primary btn-sm", icon = icon("check")),
            actionButton(ns("m_refresh"), "Refresh the lists", class = "btn-outline-secondary btn-sm", icon = icon("rotate")),
            actionButton(ns("m_builder"), "Open the Model builder", class = "btn-outline-secondary btn-sm", icon = icon("diagram-project")))),
      bslib::accordion_panel("B Values for the simulation",
        div(class = "small text-muted mb-1", "Double-click a value to change it."),
        div(class = "small fw-bold", "Fixed effects"), DT::DTOutput(ns("m_fx")),
        div(class = "small fw-bold mt-2", "Random effects: variances and covariances (omega)"),
        div(class = "small text-muted", "IOV = one eta per occasion with the same variance (change the first). On a log scale (exp(eta)), CV % is about 100 x sqrt(variance)."),
        DT::DTOutput(ns("m_om")),
        div(class = "small fw-bold mt-2", "Residual error (SD)"), DT::DTOutput(ns("m_sg"))),
      bslib::accordion_panel("C Covariates of the model",
        div(class = "small text-muted mb-1", "Each covariate of the model takes a covariate simulated in step 1 (or one value for everybody). A categorical covariate of ",
            "the model uses codes: give them (e.g. M = 0, F = 1). An occasion covariate is set by the design."),
        uiOutput(ns("m_cov_ui"))),
      bslib::accordion_panel("D Test the model",
        div(class = "small text-muted mb-1", "A quick simulation with one regimen, to see that the model and the values behave. The trial design (regimens, cohorts, ",
            "sampling times) is the next step."),
        div(class = "d-flex gap-2", numericInput(ns("t_amt"), "Amount", 100, min = 0), numericInput(ns("t_tau"), "Interval", 24, min = 0.001), numericInput(ns("t_n"), "Doses", 1, min = 1, step = 1)),
        div(class = "d-flex gap-2", selectInput(ns("t_dp"), "Dose into", NULL), numericInput(ns("t_dur"), "Infusion duration", 0, min = 0), numericInput(ns("t_end"), "End time (blank = last interval)", NA, min = 0)),
        div(class = "d-flex gap-2", numericInput(ns("t_nsub"), "Subjects", 100, min = 1, step = 50), numericInput(ns("t_seed"), "Seed", 1, min = 1)),
        checkboxInput(ns("t_iiv"), "Between-subject variability (unticked: each subject = the typical subject of its covariates)", TRUE),
        checkboxInput(ns("t_occ"), "A new occasion at each dose (IOV)", TRUE),
        actionButton(ns("t_run"), "Simulate (NLME engine, about 20 s)", class = "btn-success btn-sm", icon = icon("play"))),
      bslib::accordion_panel("E Save",
        textInput(ns("m_name"), "Name", "model_1"),
        actionButton(ns("m_save"), "Save: the model with its values, the settings and the R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("m_saved")),
        selectInput(ns("m_open_f"), "Open a saved model", NULL, width = "100%"), actionButton(ns("m_open"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open"))))),
  div(uiOutput(ns("m_msg")),
    bslib::navset_card_tab(id = ns("mtab"),
      bslib::nav_panel("Test simulation", selectInput(ns("t_out"), "Output", NULL), checkboxInput(ns("t_log"), "Log scale", FALSE), plotOutput(ns("t_plot"), height = "420px"),
                       div(class = "small text-muted", "Line = median, band = 5th - 95th percentile of the simulated subjects."), DT::DTOutput(ns("t_tab"))),
      bslib::nav_panel("Model code (with the values)", verbatimTextOutput(ns("m_pml"))))))

ts_model_logic <- function(input, output, session, rv, folder, note) { ns <- session$ns
  mv <- reactiveValues(pml = NULL, src = "", sim = NULL, files = NULL)
  minfo <- reactive({ req(mv$pml); ts_model_read(mv$pml) })
  # the lists: fits of the project, models of the project and of the Library
  fits <- reactive({ input$m_refresh; p <- dirname(folder()); f <- list.files(p, "^theta\\.csv$", recursive = TRUE, full.names = TRUE)
    d <- dirname(f); d <- d[file.exists(file.path(d, "fitted_model.mmdl")) | file.exists(file.path(d, "test.mdl"))]; d <- d[order(file.mtime(d), decreasing = TRUE)]
    stats::setNames(d, sub(paste0("^", gsub("([.\\\\+*?^$()])", "\\\\\\1", normalizePath(p, winslash = "/")), "/?"), "", normalizePath(d, winslash = "/"))) })
  observe({ updateSelectInput(session, "m_fit", choices = fits())
    mf <- if (exists("mb_model_files")) tryCatch(mb_model_files(), error = function(e) list()) else list(); updateSelectInput(session, "m_file", choices = mf) })
  observeEvent(input$m_builder, bslib::nav_select("main_nav", "4  Model builder", session = session$rootScope()))
  load_pml <- function(p, src) { m <- tryCatch(ts_model_read(p), error = function(e) conditionMessage(e)); if (is.character(m)) { note(m); return() }
    if (!nrow(m$fixef)) { note("No fixed effect found: is this PML code?"); return() }
    mv$pml <- p; mv$src <- src; mv$sim <- NULL; updateSelectInput(session, "t_dp", choices = m$doses, selected = m$doses[1])
    note(sprintf("Model: %d fixed effects, %d etas, %d residual SD(s), %d covariate(s), dose point(s) %s.", nrow(m$fixef), nrow(m$omega), nrow(m$sigma), nrow(m$covs), paste(m$doses, collapse = ", ")), "message")
    bslib::accordion_panel_open("macc", "B Values for the simulation") }
  observeEvent(input$m_load, { s <- input$m_src
    if (s == "fit") { d <- input$m_fit; if (!length(d) || !nzchar(d)) { note("No finished fit in this project."); return() }
      p <- tryCatch(ts_model_from_fit(d), error = function(e) conditionMessage(e)); if (length(p) == 1 && !grepl("\\{", p)) { note(p); return() }; load_pml(p, paste("fit", basename(d))) }
    else if (s == "file") { f <- input$m_file; if (!length(f) || !file.exists(f)) { note("Choose a model."); return() }
      p <- if (exists("mb_model_text")) mb_model_text(f) else readLines(f, warn = FALSE); load_pml(p, paste("model", basename(f))) }
    else { p <- strsplit(input$m_code %ts_or% "", "\n")[[1]]; if (!any(grepl("\\{", p))) { note("Paste the PML code: name(){ ... }"); return() }; load_pml(p, "pasted code") } })
  # ---- values
  output$m_fx <- DT::renderDT({ m <- minfo(); d <- data.frame(`Fixed effect` = m$fixef$name, Value = signif(m$fixef$value, 6), Lower = m$fixef$lower, Upper = m$fixef$upper, check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100), editable = list(target = "cell", disable = list(columns = c(0L, 2L, 3L)))) })
  observeEvent(input$m_fx_cell_edit, { e <- input$m_fx_cell_edit; m <- minfo(); v <- suppressWarnings(as.numeric(e$value)); n <- m$fixef$name[e$row]
    if (!is.finite(v)) { note("A number, please."); mv$pml <- mv$pml; return() }
    if ((is.finite(m$fixef$lower[e$row]) && v <= m$fixef$lower[e$row]) || (is.finite(m$fixef$upper[e$row]) && v >= m$fixef$upper[e$row])) { note(paste(n, "must stay between its bounds.")); mv$pml <- mv$pml; return() }
    mv$pml <- ts_model_set(mv$pml, fixef = stats::setNames(v, n)); mv$sim <- NULL })
  om_df <- reactive({ m <- minfo(); O <- m$omega; if (!length(O)) return(NULL); d <- data.frame(Eta = rownames(O), round(O, 6), check.names = FALSE)
    d$`CV % (log scale)` <- round(100 * sqrt(pmax(diag(O), 0)), 1); d$Note <- ifelse(rownames(O) %in% names(m$same), paste("IOV: same as", m$same[rownames(O)]), ""); d })
  output$m_om <- DT::renderDT({ d <- om_df(); req(d); DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100, scrollX = TRUE),
    editable = list(target = "cell", disable = list(columns = c(0L, ncol(d) - 2L, ncol(d) - 1L)))) })
  observeEvent(input$m_om_cell_edit, { e <- input$m_om_cell_edit; m <- minfo(); O <- m$omega; i <- e$row; j <- e$col; v <- suppressWarnings(as.numeric(e$value))
    en <- rownames(O); if (en[i] %in% names(m$same) || en[j] %in% names(m$same)) { note("An IOV eta of a later occasion follows the first one: change the first."); mv$pml <- mv$pml; return() }
    if (!is.finite(v) || (i == j && v < 0)) { note("A variance >= 0 (or a covariance)."); mv$pml <- mv$pml; return() }
    if (i != j && O[i, j] == 0 && !ts_same_block(mv$pml, en[i], en[j])) { note("These two etas are not in the same block: a covariance needs block(...) in the model (Model builder or code)."); mv$pml <- mv$pml; return() }
    O[i, j] <- O[j, i] <- v; ev <- min(eigen(O, symmetric = TRUE, only.values = TRUE)$values)
    if (ev < -1e-10) { note("This covariance is too large for the two variances (the correlation would be beyond -1 or 1)."); mv$pml <- mv$pml; return() }
    mv$pml <- ts_model_set(mv$pml, omega = O); mv$sim <- NULL })
  output$m_sg <- DT::renderDT({ m <- minfo(); req(nrow(m$sigma)); DT::datatable(data.frame(`Residual error` = m$sigma$name, SD = signif(m$sigma$value, 6), check.names = FALSE), rownames = FALSE, selection = "none",
    options = list(dom = "t"), editable = list(target = "cell", disable = list(columns = 0L))) })
  observeEvent(input$m_sg_cell_edit, { e <- input$m_sg_cell_edit; m <- minfo(); v <- suppressWarnings(as.numeric(e$value))
    if (!is.finite(v) || v < 0) { note("An SD >= 0."); mv$pml <- mv$pml; return() }; mv$pml <- ts_model_set(mv$pml, sigma = stats::setNames(v, m$sigma$name[e$row])); mv$sim <- NULL })
  output$m_pml <- renderText(paste(mv$pml %ts_or% "Choose a model (panel A).", collapse = "\n"))
  # ---- covariates of the model -> simulated covariates of step 1
  sim_cols <- reactive({ s <- rv$spec; c(vapply(s$cats %ts_or% list(), `[[`, "", "name"), vapply(s$conts %ts_or% list(), `[[`, "", "name")) })
  output$m_cov_ui <- renderUI({ m <- minfo(); cv <- m$covs[!m$covs$name %in% c(unname(m$dur), m$occ), , drop = FALSE]
    if (!nrow(cv)) return(div(class = "small", "This model has no covariate."))
    sc <- sim_cols(); if (!length(sc)) return(div(class = "small text-warning", "Simulate the covariates first (step 1), or give a value for each."))
    tagList(lapply(seq_len(nrow(cv)), function(i) { k <- cv$name[i]; hit <- sc[toupper(sc) == toupper(k)][1]
      lv <- NULL; if (!is.na(hit)) { cc <- Filter(function(c) c$name == hit, rv$spec$cats); if (length(cc)) lv <- unlist(cc[[1]]$levels) }
      dc <- if (cv$categorical[i] && length(lv)) { if (all(grepl("^-?[0-9]+$", lv))) "" else paste(sprintf("%s = %d", lv, seq_along(lv) - 1L), collapse = ", ") } else ""
      div(class = "d-flex gap-2 align-items-end", div(style = "width: 90px", tags$code(k), if (cv$categorical[i]) tags$small(" (categorical)")),
        selectInput(ns(paste0("cm_col_", k)), "Simulated covariate", c("(one value)" = "", sc), if (is.na(hit)) "" else hit, width = "170px"),
        if (cv$categorical[i]) textInput(ns(paste0("cm_cod_", k)), "Codes", dc, width = "150px", placeholder = "M = 0, F = 1"),
        textInput(ns(paste0("cm_val_", k)), "or value", "", width = "90px")) })) })
  covmap <- reactive({ m <- minfo(); out <- list(); for (k in m$covs$name) out[[k]] <- list(col = input[[paste0("cm_col_", k)]] %ts_or% "", codes = input[[paste0("cm_cod_", k)]] %ts_or% "",
    value = input[[paste0("cm_val_", k)]] %ts_or% ""); out })
  # ---- test simulation (engine)
  observeEvent(input$t_run, { req(mv$pml); m <- minfo(); n <- as.integer(input$t_nsub %ts_or% 100)
    subj <- if (!is.null(rv$sim)) { s <- rv$sim; if (nrow(s) < n) s[sample.int(nrow(s), n, replace = TRUE), , drop = FALSE] else s[seq_len(n), , drop = FALSE] }
            else if (!is.null(rv$spec)) tryCatch(ts_simulate(modifyList(rv$spec, list(n = n))), error = function(e) NULL) else data.frame(ID = seq_len(n))
    if (is.null(subj)) { note("The covariates of step 1 cannot be simulated: check step 1."); return() }
    td <- tryCatch(ts_test_design(m, subj, input$t_amt, input$t_tau, as.integer(input$t_n), input$t_dp, input$t_dur %ts_or% 0, covmap(), isTRUE(input$t_occ)), error = function(e) conditionMessage(e))
    if (is.character(td)) { note(td); return() }
    te <- if (is.finite(input$t_end %ts_or% NA) && input$t_end > 0) input$t_end else input$t_tau * as.integer(input$t_n)
    tg <- sort(unique(signif(c(seq(0, te, length.out = 121), (seq_len(as.integer(input$t_n)) - 1) * input$t_tau), 8))); tg <- tg[tg <= te]
    vars <- unique(stats::na.omit(c(m$obs$pred[m$obs$kind == "continuous"], m$obs$name[m$obs$kind == "continuous"])))
    if (!length(vars)) { note("The test shows continuous responses (observe); this model has none: its responses will be simulated in the trial."); return() }
    p <- if (isTRUE(input$t_iiv)) mv$pml else ts_no_iiv(mv$pml); wd <- file.path(tempdir(), "ts_engine", session$token)
    r <- withProgress(message = "NLME engine: simulating ...", value = 0.3, tryCatch(ts_engine_sim(p, td$design, td$map, tg, vars, wd, seed = input$t_seed %ts_or% 1), error = function(e) conditionMessage(e)))
    if (is.character(r)) { note(r); return() }; mv$sim <- list(r = r, vars = vars, design = td, times = tg, subj = subj); updateSelectInput(session, "t_out", choices = vars, selected = vars[1])
    note(sprintf("%d subjects simulated.", length(unique(r$ID))), "message"); bslib::nav_select("mtab", "Test simulation") })
  bands <- reactive({ s <- mv$sim; req(s); ts_bands(s$r, s$vars) })
  output$t_plot <- renderPlot({ b <- bands(); v <- input$t_out; req(v %in% b$output); b <- b[b$output == v, ]; lg <- isTRUE(input$t_log)
    if (lg) b <- b[b$p05 > 0, ]; req(nrow(b)); graphics::par(mar = c(4, 4.5, 1, 1))
    graphics::plot(b$time, b$median, type = "n", ylim = range(c(b$p05, b$p95), na.rm = TRUE), log = if (lg) "y" else "", xlab = "Time", ylab = v)
    graphics::polygon(c(b$time, rev(b$time)), c(b$p05, rev(b$p95)), col = "#c6dbef", border = NA); graphics::lines(b$time, b$median, lwd = 2, col = "#08519c") })
  output$t_tab <- DT::renderDT({ b <- bands(); for (k in c("p05", "median", "p95")) b[[k]] <- signif(b[[k]], 4); DT::datatable(b, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE)) })
  output$m_msg <- renderUI({ if (is.null(mv$pml)) return(div(class = "alert alert-info small", "Choose the model in panel A."))
    m <- minfo(); div(class = "alert alert-success small py-2", sprintf("Model (%s): %d fixed effects, %d etas%s, %d residual SD(s); responses %s.", mv$src, nrow(m$fixef), nrow(m$omega),
      if (length(m$same)) sprintf(" (%d for IOV)", length(m$same) + length(unique(m$same))) else "", nrow(m$sigma), paste(m$obs$name, collapse = ", "))) })
  # ---- save / open
  observe({ input$m_save; f <- list.files(folder(), "_model\\.json$", full.names = TRUE); updateSelectInput(session, "m_open_f", choices = stats::setNames(f, sub("_model\\.json$", "", basename(f)))) })
  observeEvent(input$m_save, { req(mv$pml); nm <- trimws(input$m_name %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); pf <- file.path(fd, paste0(nm, "_model.pml")); writeLines(mv$pml, pf)
    st <- list(name = nm, source = mv$src, pml = basename(pf), covmap = covmap(), test = list(amt = input$t_amt, tau = input$t_tau, n = input$t_n, dose_to = input$t_dp, dur = input$t_dur,
      nsub = input$t_nsub, seed = input$t_seed, iiv = isTRUE(input$t_iiv), occ_per_dose = isTRUE(input$t_occ), end = input$t_end))
    jf <- file.path(fd, paste0(nm, "_model.json")); writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), jf)
    sb <- file.path(fd, paste0(nm, "_model_subjects.csv")); if (!is.null(mv$sim$subj)) utils::write.csv(mv$sim$subj, sb, row.names = FALSE) else unlink(sb)
    sf <- file.path(fd, paste0(nm, "_model.R")); writeLines(ts_model_script(st, pf, TS_FILE, if (file.exists(sb)) sb else NULL), sf)
    output$m_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(pf), " (the model with its values)"), tags$li(basename(jf), " (the settings)"),
      if (file.exists(sb)) tags$li(basename(sb), " (the subjects of the test)"), tags$li(basename(sf), " (the R script of the test simulation: Source it)")))) })
  observeEvent(input$m_open, { f <- input$m_open_f; if (!length(f) || !file.exists(f)) return(); st <- jsonlite::fromJSON(f, simplifyVector = FALSE); pf <- file.path(dirname(f), st$pml)
    if (!file.exists(pf)) { note(paste("Missing:", pf)); return() }; load_pml(readLines(pf, warn = FALSE), st$source %ts_or% "saved")
    updateTextInput(session, "m_name", value = st$name); tt <- st$test
    for (k in c("amt", "tau", "n", "dur", "nsub", "seed", "end")) if (!is.null(tt[[k]])) updateNumericInput(session, paste0("t_", k), value = tt[[k]])
    updateCheckboxInput(session, "t_iiv", value = isTRUE(tt$iiv)); updateCheckboxInput(session, "t_occ", value = isTRUE(tt$occ_per_dose))
    later::later(function() withReactiveDomain(session, { updateSelectInput(session, "t_dp", selected = tt$dose_to)
      for (k in names(st$covmap)) { updateSelectInput(session, paste0("cm_col_", k), selected = st$covmap[[k]]$col); updateTextInput(session, paste0("cm_cod_", k), value = st$covmap[[k]]$codes)
        updateTextInput(session, paste0("cm_val_", k), value = st$covmap[[k]]$value) } }), delay = 0.8) })
}
# are two etas in the same block(...) of the model? (a covariance is only possible there)
ts_same_block <- function(pml, a, b) { x <- ts_nocomment(pml); any(vapply(unlist(lapply(ts_calls(x, "ranef"), function(c0) ts_split(c0$inner))), function(q) {
  lhs <- trimws(sub("=.*$", "", q)); grepl("^block", lhs) && all(c(a, b) %in% trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs)))) }, TRUE)) }
# the R script of a saved model: the functions of the app (TS CORE) + the test simulation of the screen (NLME engine)
ts_model_script <- function(st, pml_file, core_file, subj_file = NULL) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; tt <- st$test
  c("# ============================================================================",
    sprintf("# Trial simulation, step 2 - model %s (%s), written by the PK workflow app (tab 12) on %s", st$name, st$source, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# The test simulation of the screen: the model with its values (the .pml next to this script), the regimen, the subjects",
    "# of the test (the csv next to this script). Needs RsNLME (the NLME engine).",
    "# ============================================================================", "", core, "",
    sprintf("pml <- readLines(%s)", deparse(normalizePath(pml_file, winslash = "/"))),
    sprintf("covmap <- %s", paste(deparse(st$covmap, width.cutoff = 500L), collapse = "\n")),
    if (!is.null(subj_file)) sprintf("subj <- utils::read.csv(%s, stringsAsFactors = FALSE)", deparse(normalizePath(subj_file, winslash = "/"))) else sprintf("subj <- data.frame(ID = seq_len(%d))", as.integer(tt$nsub %ts_or% 100)),
    "m <- ts_model_read(pml)",
    sprintf("td <- ts_test_design(m, subj, amt = %s, tau = %s, n = %s, dose_to = %s, dur = %s, covmap = covmap, occ_per_dose = %s)", tt$amt, tt$tau, tt$n, deparse(tt$dose_to), tt$dur %ts_or% 0, isTRUE(tt$occ_per_dose)),
    sprintf("times <- seq(0, %s, length.out = 121)", if (is.finite(as.numeric(tt$end %ts_or% NA))) tt$end else as.numeric(tt$tau) * as.numeric(tt$n)),
    "vars <- unique(stats::na.omit(c(m$obs$pred[m$obs$kind == 'continuous'], m$obs$name[m$obs$kind == 'continuous'])))",
    sprintf("r <- ts_engine_sim(%s, td$design, td$map, times, vars, wd = file.path(tempdir(), 'ts_engine'), seed = %s)", if (isTRUE(tt$iiv)) "pml" else "ts_no_iiv(pml)", tt$seed %ts_or% 1),
    "print(ts_bands(r, vars), digits = 4)") }
TS_FILE <- if (exists("APP_DIR")) file.path(APP_DIR, "trial_sim.R") else "trial_sim.R"
#<<< QC whole file
