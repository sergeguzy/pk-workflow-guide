###############################################################################################
#  QC STEP 28 - Data tools: from raw files to the dataset of the model
#
#  Does:      Filter, transformations, properties and units, append, join, merge, BQL
#             rules, stack, pivot, split, codes, ranks, crossproduct, descriptive
#             statistics, tables, ratios and differences (tab 11). Each saved recipe also
#             writes its own R script with these functions. The end of the file is the app
#             screen.
#  Input:     One or more data files (csv, txt, Excel, SAS)
#  Output:    The prepared datasets (csv) and the R script of the recipe
#  Check:     Run the R script of the recipe and compare its csv with the one of the app
#
#  Source:    06_shiny_app/data_tools.R (copied word for word; do not edit here)
#
#  Functions: dt_num, dt_is_num, dt_units, dt_set_units, dt_grp, dt_keep_units, dt_read,
#             dt_write, dt_eval, dt_match, dt_filter, dt_transform, dt_unit_parse,
#             dt_unit_factor, dt_props, dt_append, dt_keys, dt_join, dt_merge, dt_bql,
#             dt_stack, dt_pivot, dt_split, dt_enumerate, dt_rank, dt_cross, dt_desc1,
#             dt_stats, dt_table, dt_ratios, dt_step_call, dt_run, %||%, dt_script,
#             dt_save, dt_load, dt_row, dt_note, dt_ui, dt_server
###############################################################################################

#>>> QC whole file
# =============================================================================
# DATA TOOLS (tab 11): prepare a dataset step by step, as the data objects of Phoenix, before the model.
#   A RECIPE = the source files + a chain of steps; each step reads one or more datasets and writes a new one:
#     filter      keep / remove rows, or replace values (rules, or your own condition)
#     transform   a new column: arithmetic, function, change / % change / ratio from baseline, your own formula
#     props       rename, type (number / text), units (label or conversion), delete, order and sort the columns
#     append      rows of several datasets one under the other (columns matched by name)
#     join        the columns of a second dataset added on matching keys (inner, left, outer)
#     merge       chosen columns of two datasets on keys; optional carry-along of values within each key
#   The recipe is saved (json), can be run again on new files, and writes an R script that does the same
#   (the functions below, word for word, then one call per step): what QC checks.
# Functions dt_*: no Shiny needed (dt_ui / dt_server at the end are the app tab).
# =============================================================================
#>>> DT CORE (copied into the R script of every recipe)
dt_num <- function(x) if (is.numeric(x)) as.numeric(x) else suppressWarnings(as.numeric(as.character(x)))
dt_is_num <- function(x) { if (is.numeric(x) || is.logical(x) && all(is.na(x))) return(is.numeric(x)); v <- unique(as.character(x)); v <- v[!is.na(v)]; v <- v[nzchar(trimws(v))]; length(v) > 0 && !anyNA(dt_num(v)) }   # Inf, -Inf, NaN count as numbers
dt_units <- function(d) { u <- attr(d, "units"); if (is.null(u)) u <- character(0); u[intersect(names(u), names(d))] }
dt_set_units <- function(d, u) { u <- u[!is.na(u) & nzchar(u)]; attr(d, "units") <- u[intersect(names(u), names(d))]; d }
dt_grp <- function(d, by) { if (!length(by)) return(rep(1L, nrow(d))); x <- if (length(by) == 1L) d[[by]] else do.call(paste, c(unname(as.list(d[by])), sep = "\r")); match(x, unique(x)) }
dt_keep_units <- function(new, old, extra = character(0)) dt_set_units(new, c(dt_units(old), extra))
# read a dataset: csv / txt (comma, semicolon or tab), xlsx (readxl), sas7bdat / xpt (haven); "." and "" = missing
dt_read <- function(path, sheet = 1) {
  if (!file.exists(path)) stop("no file ", path, call. = FALSE); ext <- tolower(tools::file_ext(path))
  d <- if (ext %in% c("xlsx", "xls")) { if (!requireNamespace("readxl", quietly = TRUE)) stop("reading Excel needs the package readxl", call. = FALSE)
         as.data.frame(readxl::read_excel(path, sheet = sheet), check.names = FALSE) }
    else if (ext %in% c("sas7bdat", "xpt")) { if (!requireNamespace("haven", quietly = TRUE)) stop("reading SAS files needs the package haven", call. = FALSE)
         as.data.frame(if (ext == "xpt") haven::read_xpt(path) else haven::read_sas(path), check.names = FALSE) }
    else if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(path, na.strings = c(".", "", "NA"), check.names = FALSE, showProgress = FALSE, colClasses = "character"), check.names = FALSE)   # fast (millions of rows)
    else { l1 <- readLines(path, n = 1L, warn = FALSE); sep <- if (grepl("\t", l1)) "\t" else if (lengths(regmatches(l1, gregexpr(";", l1))) > lengths(regmatches(l1, gregexpr(",", l1)))) ";" else ","
         utils::read.table(path, header = TRUE, sep = sep, quote = "\"", na.strings = c(".", "", "NA"), check.names = FALSE, stringsAsFactors = FALSE,
                           comment.char = "", strip.white = TRUE, fill = TRUE) }
  for (k in names(d)) { x <- d[[k]]; if (inherits(x, c("POSIXt", "Date"))) d[[k]] <- format(x)
    else if (is.character(x) && dt_is_num(x)) d[[k]] <- dt_num(x) else if (is.factor(x)) d[[k]] <- as.character(x) }
  rownames(d) <- NULL; d }
dt_write <- function(d, path) { u <- dt_units(d)
  if (requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(d, path, na = ".", quote = "auto") else utils::write.csv(d, path, row.names = FALSE, na = ".")
  if (length(u)) utils::write.csv(data.frame(column = names(u), unit = unname(u)), sub("\\.csv$", "_units.csv", path), row.names = FALSE); invisible(path) }

# ---- your own condition or formula: an R expression on the columns, with a limited set of functions (no file or system access)
DT_FUNS <- c("+", "-", "*", "/", "^", "%%", "%/%", "(", "==", "!=", "<", "<=", ">", ">=", "&", "|", "!", "&&", "||", "ifelse", "abs", "exp", "log", "log10", "log2",
             "sqrt", "round", "signif", "floor", "ceiling", "trunc", "sign", "min", "max", "pmin", "pmax", "mean", "median", "sum", "sd", "var", "is.na", "nchar",
             "substr", "toupper", "tolower", "trimws", "grepl", "sub", "gsub", "paste", "paste0", "as.numeric", "as.character", "cumsum", "c", "seq_along",
             "first", "last", "lag", "by", "per", "%in%", "any", "all", "length", "rev", "TRUE", "FALSE", "NA", "pi", "Inf", "T", "F")
dt_eval <- function(d, expr, what = "formula") {
  e <- tryCatch(parse(text = expr), error = function(x) stop(sprintf("the %s is not valid: %s", what, conditionMessage(x)), call. = FALSE))
  if (length(e) != 1L) stop(sprintf("the %s must be one expression", what), call. = FALSE)
  bad <- setdiff(all.names(e[[1]]), c(names(d), DT_FUNS)); if (length(bad)) stop(sprintf("unknown in the %s: %s (columns are case sensitive; names with spaces in `back quotes`)", what, paste(bad, collapse = ", ")), call. = FALSE)
  env <- list2env(as.list(d), parent = baseenv()); n <- nrow(d)
  # per-subject helpers: by(x, ID, max) = the max of x in each value of ID (missing values left out), on every row of it;
  # first / last / lag of x in the same group
  env$by <- function(x, g, f) stats::ave(x, g, FUN = function(v) { k <- !is.na(v); r <- if (any(k)) f(v[k]) else NA; if (length(r) == length(v[k])) { o <- v; o[k] <- r; o } else rep(r[1], length(v)) }); env$per <- env$by
  env$first <- function(x, g = rep(1L, length(x))) x[match(g, g)]
  env$last <- function(x, g = rep(1L, length(x))) { n <- length(g); x[n + 1L - match(g, rev(g))] }
  env$lag <- function(x, g = rep(1L, length(x))) { n <- length(x); r <- c(NA, x[-n]); if (n) r[c(TRUE, g[-1] != g[-n])] <- NA; r }
  r <- eval(e[[1]], env); if (length(r) == 1L) r <- rep(r, n)
  if (length(r) != n) stop(sprintf("the %s gives %d values for %d rows", what, length(r), n), call. = FALSE); r }

# ---- FILTER. rules = data.frame(action, col, op, value, repl): applied in order
#   action "exclude" (remove the rows that match), "include" (keep only them), "replace" (the matching cells take repl)
#   col: a column, or "(any)" = any column; op = != < <= > >= contains "is missing" "is not missing"
#   tol: tolerance of = for numbers; case: text compared with the case
DT_OPS <- c("=", "!=", "<", "<=", ">", ">=", "contains", "is missing", "is not missing")
dt_match <- function(x, op, value, tol = 0, case = FALSE) {
  miss <- if (is.character(x)) is.na(x) | !nzchar(trimws(x)) else is.na(x)
  if (op == "is missing") return(miss); if (op == "is not missing") return(!miss)
  vn <- dt_num(value)
  if (is.finite(vn) && dt_is_num(x) && op != "contains") { xn <- dt_num(x)
    r <- switch(op, "=" = abs(xn - vn) <= tol, "!=" = abs(xn - vn) > tol, "<" = xn < vn, "<=" = xn <= vn + tol, ">" = xn > vn, ">=" = xn >= vn - tol)
  } else { xs <- as.character(x); v <- as.character(value); if (!case) { xs <- tolower(xs); v <- tolower(v) }
    r <- switch(op, "=" = xs == v, "!=" = xs != v, contains = grepl(v, xs, fixed = TRUE), "<" = xs < v, "<=" = xs <= v, ">" = xs > v, ">=" = xs >= v) }
  r & !miss | (op == "!=" & miss) }
dt_filter <- function(d, rules = NULL, custom = "", custom_action = "include", tol = 1e-9, case = FALSE) {
  if (is.list(rules) && !is.data.frame(rules)) rules <- as.data.frame(rules, stringsAsFactors = FALSE)
  n0 <- nrow(d); keep <- rep(TRUE, n0); out <- d
  if (nzchar(trimws(custom %||% ""))) { r <- dt_eval(d, custom, "condition"); r <- !is.na(r) & as.logical(r)
    keep <- keep & (if (custom_action == "include") r else !r) }
  if (!is.null(rules) && nrow(rules)) for (i in seq_len(nrow(rules))) { R <- rules[i, ]
    cols <- if (R$col == "(any)") names(d) else R$col; if (!all(cols %in% names(d))) stop("no column ", R$col, call. = FALSE)
    M <- vapply(cols, function(k) dt_match(out[[k]], R$op, R$value, tol, case), logical(n0)); if (n0 == 1L) M <- matrix(M, nrow = 1L)
    if (R$action == "replace") { for (j in seq_along(cols)) { w <- which(M[, j]); if (!length(w)) next; k <- cols[j]
        rv <- R$repl; if (dt_is_num(out[[k]]) && (is.finite(dt_num(rv)) || rv %in% c("", "."))) { out[[k]] <- dt_num(out[[k]]); out[[k]][w] <- if (rv %in% c("", ".")) NA else dt_num(rv) }
        else { out[[k]] <- as.character(out[[k]]); out[[k]][w] <- rv; if (dt_is_num(out[[k]])) out[[k]] <- dt_num(out[[k]]) } } }   # BQL -> 0: the column becomes numbers
    else { hit <- rowSums(M) > 0; keep <- keep & (if (R$action == "include") hit else !hit) } }
  out <- out[keep, , drop = FALSE]; rownames(out) <- NULL; dt_keep_units(out, d) }

# ---- TRANSFORM: one new column
#   type "arith": op one of DT_ARITH on columns x (and y) or the number n; "fun": DT_FUNS1 of x;
#   "baseline": change / pctchange / ratio of x from its baseline in each group (by = columns), the baseline = the value at
#     time == t0 (start "fixed") or at the first time of the group (start "min"); duplicates: the first one
#   "custom": expr = your formula (e.g. ifelse(SEX == "F", 1, 0), by(DV, ID, max), by(AMT, ID, cumsum), DV / first(DV, ID))
DT_ARITH <- c("x + y", "x - y", "x * y", "x / y", "x ^ y", "(x - y) / y", "(x + y) / y * 100", "x + n", "x - n", "x * n", "x / n", "x ^ n", "1 / x")
DT_FUNS1 <- c("ln(x)" = "ln", "log10(x)" = "log10", "e^x" = "exp", "sqrt(x)" = "sqrt", "abs(x)" = "abs", "round(x, n)" = "round", "signif(x, n)" = "signif")
dt_transform <- function(d, type, new, x = "", y = "", n = 0, op = "x - y", fun = "ln", base = "change", by = character(0), time = "", start = "min", t0 = 0,
                         expr = "", where = "end", unit = "") {
  if (!grepl("^[A-Za-z_.][A-Za-z0-9_.]*$", new)) stop("the new column needs a simple name (letters, digits, _ or .), e.g. LNDV", call. = FALSE)
  need <- function(k) if (!k %in% names(d)) stop("no column ", k, call. = FALSE) else dt_num(d[[k]])
  v <- switch(type,
    arith = { X <- need(x); Y <- if (grepl("y", op)) need(y) else NULL; n <- as.numeric(n)
      switch(op, "x + y" = X + Y, "x - y" = X - Y, "x * y" = X * Y, "x / y" = X / Y, "x ^ y" = X^Y, "(x - y) / y" = (X - Y) / Y, "(x + y) / y * 100" = (X + Y) / Y * 100,
             "x + n" = X + n, "x - n" = X - n, "x * n" = X * n, "x / n" = X / n, "x ^ n" = X^n, "1 / x" = 1 / X, stop("unknown operation ", op, call. = FALSE)) },
    fun = { X <- need(x); switch(fun, ln = log(X), log10 = log10(X), exp = exp(X), sqrt = sqrt(X), abs = abs(X), round = round(X, as.numeric(n)), signif = signif(X, as.numeric(n)),
                                 stop("unknown function ", fun, call. = FALSE)) },
    baseline = { X <- need(x); g <- dt_grp(d, by); TT <- need(time)
      ok <- is.finite(X) & (if (start == "fixed") is.finite(TT) & abs(TT - as.numeric(t0)) < 1e-9 else is.finite(TT)); idx <- which(ok)
      if (start != "fixed") idx <- idx[order(g[idx], TT[idx], idx, method = "radix")]
      fi <- idx[!duplicated(g[idx])]; b <- X[fi][match(g, g[fi])]
      switch(base, change = X - b, pctchange = ifelse(b == 0, NA, (X - b) / b * 100), ratio = ifelse(b == 0, NA, X / b), stop("unknown baseline option ", base, call. = FALSE)) },
    custom = dt_eval(d, expr),
    stop("unknown transformation ", type, call. = FALSE))
  out <- d; out[[new]] <- v
  if (where == "after" && x %in% names(d) && new != x) { o <- setdiff(names(out), new); i <- match(x, o); out <- out[, append(o, new, after = i), drop = FALSE] }
  dt_keep_units(out, d, if (nzchar(unit)) stats::setNames(unit, new)) }

# ---- UNITS: g, mol, IU (mass / amount), L (volume), s min h day week month year (time), with the prefixes f p n u m c d k;
#   products with * or ., one or more /, powers ^2. "convert" multiplies the values; mol <-> g needs the molecular weight mw (g/mol)
DT_PFX <- c(f = 1e-15, p = 1e-12, n = 1e-9, u = 1e-6, "\u00b5" = 1e-6, m = 1e-3, c = 1e-2, d = 1e-1, k = 1e3)
DT_BASE <- list(g = c("mass", 1), mol = c("amount", 1), IU = c("IU", 1), L = c("volume", 1), l = c("volume", 1), s = c("time", 1), sec = c("time", 1),
                min = c("time", 60), h = c("time", 3600), hr = c("time", 3600), hour = c("time", 3600), day = c("time", 86400), d = c("time", 86400),
                week = c("time", 604800), wk = c("time", 604800), month = c("time", 2629800), year = c("time", 31557600), yr = c("time", 31557600))
dt_unit_parse <- function(u) {
  u <- gsub("\\s+", "", u); if (!nzchar(u)) return(NULL); parts <- strsplit(u, "/", fixed = TRUE)[[1]]; f <- 1; dims <- c(mass = 0, amount = 0, IU = 0, volume = 0, time = 0)
  for (j in seq_along(parts)) for (t in strsplit(parts[j], "[*.]")[[1]]) { if (!nzchar(t)) next
    pw <- 1; if (grepl("\\^", t)) { pw <- as.numeric(sub(".*\\^", "", t)); t <- sub("\\^.*", "", t) }
    if (!is.null(DT_BASE[[t]])) { b <- DT_BASE[[t]]; p <- 1 } else { p <- DT_PFX[substr(t, 1, 1)]; b <- DT_BASE[[substring(t, 2)]]; if (is.na(p) || is.null(b)) return(NULL) }
    s <- if (j == 1L) pw else -pw; f <- f * unname(p * as.numeric(b[2]))^s; dims[b[1]] <- dims[b[1]] + s }
  list(f = f, dims = dims) }
dt_unit_factor <- function(from, to, mw = NA) {
  a <- dt_unit_parse(from); b <- dt_unit_parse(to); if (is.null(a) || is.null(b)) stop(sprintf("cannot convert %s to %s (unknown unit: use 'label only')", from, to), call. = FALSE)
  if (identical(a$dims, b$dims)) return(a$f / b$f)
  # mol <-> g: x mol = x * mw g
  k <- a$dims[["amount"]] - b$dims[["amount"]]; dd <- a$dims; dd[["amount"]] <- b$dims[["amount"]]; dd[["mass"]] <- dd[["mass"]] + k
  if (k != 0 && identical(dd, b$dims)) { if (!is.finite(mw) || mw <= 0) stop("converting between moles and grams needs the molecular weight", call. = FALSE); return(a$f / b$f * mw^k) }
  stop(sprintf("%s and %s are not the same kind of unit", from, to), call. = FALSE) }

# ---- PROPERTIES. cols = data.frame(col, new, type, unit, action): one row per changed column (blank = unchanged);
#   type "num" / "text"; action "label" (the unit name only) or "convert" (the values are converted); drop, order (the first
#   columns, in this order), sort (columns; desc = descending)
dt_props <- function(d, cols = NULL, drop = character(0), order = character(0), sort = character(0), desc = FALSE, mw = NA) {
  out <- d; u <- dt_units(d); ren <- character(0); if (is.list(cols) && !is.data.frame(cols)) cols <- as.data.frame(cols, stringsAsFactors = FALSE)
  if (!is.null(cols) && nrow(cols)) for (i in seq_len(nrow(cols))) { R <- cols[i, ]; k <- R$col; if (!k %in% names(out)) stop("no column ", k, call. = FALSE)
    if (identical(R$type, "num")) out[[k]] <- dt_num(out[[k]]) else if (identical(R$type, "text")) out[[k]] <- ifelse(is.na(out[[k]]), NA, as.character(out[[k]]))
    if (nzchar(R$unit %||% "")) { if (identical(R$action, "convert")) { if (!nzchar(u[k] %||% "") || is.na(u[k])) stop(k, " has no unit yet: give it one first ('label only')", call. = FALSE)
        out[[k]] <- dt_num(out[[k]]) * dt_unit_factor(u[[k]], R$unit, mw) }
      u[k] <- R$unit }
    if (nzchar(R$new %||% "") && R$new != k) { if (!grepl("^[A-Za-z_.][A-Za-z0-9_.]*$", R$new)) stop("not a simple name: ", R$new, call. = FALSE)
      if (R$new %in% names(out)) stop(R$new, " is already a column", call. = FALSE)
      names(out)[names(out) == k] <- R$new; ren[k] <- R$new; if (k %in% names(u)) names(u)[names(u) == k] <- R$new } }
  nn <- function(x) { x <- as.character(x); i <- x %in% names(ren); x[i] <- ren[x[i]]; x }   # drop / order / sort may use the names before the renaming
  drop <- nn(drop); order <- nn(order); sort <- nn(sort)
  if (length(drop)) out <- out[, setdiff(names(out), drop), drop = FALSE]
  if (length(order)) out <- out[, c(intersect(order, names(out)), setdiff(names(out), order)), drop = FALSE]
  if (length(sort)) { miss <- setdiff(sort, names(out)); if (length(miss)) stop("no column ", miss[1], call. = FALSE)
    key <- lapply(sort, function(k) { x <- out[[k]]; if (dt_is_num(x)) dt_num(x) else as.character(x) })
    o <- do.call(base::order, c(key, list(decreasing = isTRUE(desc), method = "radix"))); out <- out[o, , drop = FALSE] }
  rownames(out) <- NULL; dt_set_units(out, u) }

# ---- APPEND: the rows of several datasets one under the other; columns matched by name (a column missing in one = empty);
#   source = name of a column holding the name of the dataset each row comes from ("" = none)
dt_append <- function(ds, source = "") {
  if (length(ds) < 2L) stop("choose at least 2 datasets", call. = FALSE); nm <- names(ds) %||% paste0("d", seq_along(ds))
  cols <- unique(unlist(lapply(ds, names))); u <- unlist(unname(lapply(ds, dt_units))); u <- u[!duplicated(names(u))]
  parts <- lapply(seq_along(ds), function(i) { x <- ds[[i]]; for (k in setdiff(cols, names(x))) x[[k]] <- rep(NA, nrow(x)); x <- x[, cols, drop = FALSE]
    if (nzchar(source)) x[[source]] <- rep(nm[i], nrow(x)); x })
  for (k in cols) { num <- all(vapply(parts, function(x) all(is.na(x[[k]])) || dt_is_num(x[[k]]), TRUE))
    for (i in seq_along(parts)) parts[[i]][[k]] <- if (num) dt_num(parts[[i]][[k]]) else ifelse(is.na(parts[[i]][[k]]), NA, as.character(parts[[i]][[k]])) }
  out <- do.call(rbind, parts); rownames(out) <- NULL; dt_set_units(out, u) }


# ---- fast keys: the key columns of a and b as one comparable vector each (numbers compared as numbers, else as text)
dt_keys <- function(a, b, key_a, key_b) {
  one <- function(x, y) { if (dt_is_num(x) && dt_is_num(y)) list(dt_num(x), dt_num(y)) else list(as.character(x), as.character(y)) }
  if (length(key_a) == 1L) return(one(a[[key_a]], b[[key_b]]))
  cx <- 0; cy <- 0; nax <- FALSE; nay <- FALSE               # several keys: one whole number per combination (no text, fast)
  for (i in seq_along(key_a)) { z <- one(a[[key_a[i]]], b[[key_b[i]]]); u <- unique(c(z[[1]], z[[2]])); K <- length(u) + 1
    vx <- cx * K + match(z[[1]], u); vy <- cy * K + match(z[[2]], u); w <- unique(c(vx, vy)); cx <- match(vx, w); cy <- match(vy, w); nax <- nax | is.na(z[[1]]); nay <- nay | is.na(z[[2]]) }
  cx[nax] <- NA; cy[nay] <- NA; list(cx, cy) }   # a missing key matches nothing
# ---- JOIN: the columns of b added to a where the keys match. key_a / key_b: the key columns of each (same order);
#   how "inner" (both), "left" (every row of a), "outer" (every row of both). The rows of a keep their order.
#   cols_b: the columns of b to add ("" = all); a name already in a gets the suffix _2.
#   Fast on millions of rows: hashed key lookup (match), whole columns at once, no copy of a when each row matches once.
dt_join <- function(a, b, key_a, key_b = key_a, how = "left", cols_b = character(0)) {
  if (!length(key_a) || length(key_a) != length(key_b)) stop("give the same number of key columns for both datasets", call. = FALSE)
  if (!all(key_a %in% names(a))) stop("no column ", setdiff(key_a, names(a))[1], " in the first dataset", call. = FALSE)
  if (!all(key_b %in% names(b))) stop("no column ", setdiff(key_b, names(b))[1], " in the second dataset", call. = FALSE)
  keep <- if (length(cols_b)) setdiff(cols_b, key_b) else setdiff(names(b), key_b)
  nn <- keep; clash <- nn %in% names(a); nn[clash] <- paste0(nn[clash], "_2")
  ub <- dt_units(b)[keep]; names(ub) <- nn[match(names(ub), keep)]
  K <- dt_keys(a, b, key_a, key_b); ka <- K[[1]]; kb <- K[[2]]
  if (!anyDuplicated(kb[!is.na(kb)])) {                      # usual case: one row of b per key -> one lookup
    jb <- match(ka, kb, incomparables = NA); ia <- if (how == "inner") which(!is.na(jb)) else seq_len(nrow(a)); jb <- jb[ia]
  } else {                                                   # several rows of b per key: every pair
    u <- unique(kb[!is.na(kb)]); Lb <- split(seq_along(kb), factor(match(kb, u), levels = seq_along(u))); hl <- Lb[match(ka, u)]
    if (how != "inner") hl[lengths(hl) == 0L] <- list(NA_integer_)
    ia <- rep(seq_len(nrow(a)), lengths(hl)); jb <- unlist(hl, use.names = FALSE) }
  out <- if (length(ia) == nrow(a) && identical(ia, seq_len(nrow(a)))) a else a[ia, , drop = FALSE]
  for (i in seq_along(keep)) out[[nn[i]]] <- b[[keep[i]]][jb]
  if (how == "outer") { rest <- setdiff(seq_len(nrow(b)), jb); if (length(rest)) {
      x <- as.data.frame(stats::setNames(lapply(names(out), function(k) { if (k %in% nn) b[[keep[match(k, nn)]]][rest] else if (k %in% key_a) b[[key_b[match(k, key_a)]]][rest] else rep(NA, length(rest)) }), names(out)),
                         stringsAsFactors = FALSE, check.names = FALSE)
      for (k in key_a) if (dt_is_num(out[[k]]) != dt_is_num(x[[k]])) { out[[k]] <- as.character(out[[k]]); x[[k]] <- as.character(x[[k]]) }
      out <- if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::rbindlist(list(out, x)), check.names = FALSE) else rbind(out, x) } }
  rownames(out) <- NULL; dt_set_units(out, c(dt_units(a), ub)) }

# ---- MERGE: chosen columns of a and b (keys always kept), outer join on the keys, sorted by the keys; carry = TRUE copies a value to
#   the other rows of the same first key where it is missing (the last value before, else the first one after; e.g. the dose of a
#   subject on all its sampling times). Whole columns at once (fast on millions of rows).
dt_merge <- function(a, b, key_a, key_b = key_a, cols_a = character(0), cols_b = character(0), carry = FALSE) {
  A <- a[, unique(c(key_a, if (length(cols_a)) cols_a else setdiff(names(a), key_a))), drop = FALSE]
  out <- dt_join(dt_keep_units(A, a), b, key_a, key_b, "outer", cols_b)
  ord <- do.call(base::order, c(lapply(key_a, function(k) { v <- out[[k]]; if (dt_is_num(v)) dt_num(v) else as.character(v) }), list(method = "radix")))
  if (!identical(ord, seq_len(nrow(out)))) out <- out[ord, , drop = FALSE]
  if (carry && nrow(out)) { g <- out[[key_a[1]]]; n <- length(g); i <- seq_len(n); start <- c(TRUE, g[-1] != g[-n] | is.na(g[-1]) != is.na(g[-n]))
    gs <- cummax(ifelse(start, i, 0L)); ge <- rev(cummin(rev(ifelse(c(start[-1], TRUE), i, n + 1L))))   # first and last row of each group
    for (k in setdiff(names(out), key_a)) { v <- out[[k]]; ok <- !is.na(v); if (all(ok) || !any(ok)) next
      f <- cummax(ifelse(ok, i, 0L)); f[f < gs] <- 0L                        # last value before, in the group
      bk <- rev(cummin(rev(ifelse(ok, i, n + 1L)))); bk[bk > ge] <- 0L         # first value after, in the group
      src <- ifelse(f > 0L, f, ifelse(bk > 0L, bk, NA_integer_)); out[[k]] <- v[src] } }
  rownames(out) <- NULL; dt_keep_units(out, out) }

# ---- BQL: the values below the limit of quantification (text such as BQL, BLQ, <0.5, or numbers < LLOQ), per subject around Tmax
#   lloq: a number, or lloq_col: a column with the LLOQ of each row; actions before / after Tmax (and at any time if no
#   Tmax: unconditional): "0", "half" (LLOQ / 2), "lloq", "missing", "drop" (remove the row), "keep" (as it is),
#   "first_half" (after Tmax only: the first BQL of a run takes LLOQ / 2, the next ones are removed - Beal M6).
#   flag: a column 1 = BQL row, 0 = not (the BQL flag of RsNLME, e.g. CObsBQL; "" = none). The value of a flagged row is
#   then the LLOQ unless the action changes it, as RsNLME needs for censoring (M3).
DT_BQL_ACT <- c("0", "half", "lloq", "missing", "drop", "keep", "first_half")
dt_bql <- function(d, conc, id = "", time = "", lloq = NA, lloq_col = "", before = "0", after = "missing", flag = "", where = "tmax") {
  if (!conc %in% names(d)) stop("no column ", conc, call. = FALSE); n <- nrow(d)
  x <- d[[conc]]; xn <- dt_num(x); txt <- if (is.numeric(x)) rep(FALSE, n) else !is.na(x) & nzchar(trimws(as.character(x))) & is.na(xn)
  L <- if (nzchar(lloq_col)) { if (!lloq_col %in% names(d)) stop("no column ", lloq_col, call. = FALSE); dt_num(d[[lloq_col]]) } else rep(as.numeric(lloq), n)
  if (any(txt)) { lt <- rep(NA_real_, n); w <- which(txt & grepl("^\\s*<", as.character(x))); lt[w] <- dt_num(sub("^\\s*<\\s*", "", as.character(x)[w])); L <- ifelse(is.finite(L), L, lt) }   # "<0.5": the LLOQ is in the text
  bql <- txt | (is.finite(xn) & is.finite(L) & xn < L)
  g <- if (nzchar(id)) dt_grp(d, id) else rep(1L, n); TT <- if (nzchar(time)) dt_num(d[[time]]) else as.numeric(seq_len(n))
  side <- rep("before", n)
  if (where == "tmax") { v <- ifelse(bql, NA, xn); i <- which(is.finite(v)); i <- i[order(g[i], -v[i], i, method = "radix")]; i <- i[!duplicated(g[i])]   # Tmax: the first time of the highest value
    tm <- TT[i][match(g, g[i])]; side[is.finite(tm) & TT > tm] <- "after" }
  act <- ifelse(side == "before", before, after); act[!bql] <- "none"
  w <- which(act == "first_half"); if (length(w)) { pw <- w - 1L; prev <- pw >= 1L & (pw %in% w); prev[prev] <- g[pw[prev]] == g[w[prev]]
    act[w[prev]] <- "drop"; act[w[!prev]] <- "half" }
  if (any(act %in% c("half", "lloq") & !is.finite(L))) stop("give the LLOQ (a number or a column): some BQL values have none", call. = FALSE)
  v <- xn; v[act == "0"] <- 0; h <- act == "half"; v[h] <- L[h] / 2; k <- act == "lloq"; v[k] <- L[k]; v[act == "missing"] <- NA
  if (nzchar(flag)) { keepl <- act == "keep" & bql & is.finite(L) & !is.finite(v); v[keepl] <- L[keepl] }
  out <- d; out[[conc]] <- v; if (nzchar(flag)) out[[flag]] <- as.integer(bql & !act %in% c("0", "half", "missing"))
  if (any(act == "drop")) { out <- out[act != "drop", , drop = FALSE]; rownames(out) <- NULL }; dt_keep_units(out, d) }
# ---- STACK (wide -> long): the columns cols become rows; name_col holds the column name, value_col the value; the other columns are repeated
dt_stack <- function(d, cols, name_col = "VARIABLE", value_col = "VALUE") {
  if (!length(cols) || !all(cols %in% names(d))) stop("choose the columns to stack", call. = FALSE)
  keep <- setdiff(names(d), cols); num <- all(vapply(cols, function(k) dt_is_num(d[[k]]) || all(is.na(d[[k]])), TRUE))
  ri <- rep(seq_len(nrow(d)), each = length(cols)); out <- d[ri, keep, drop = FALSE]; out[[name_col]] <- rep(cols, nrow(d))
  M <- if (num) vapply(cols, function(k) dt_num(d[[k]]), numeric(nrow(d))) else vapply(cols, function(k) as.character(d[[k]]), character(nrow(d)))   # numbers stay numbers (full precision)
  if (nrow(d) == 1L) M <- matrix(M, nrow = 1L); out[[value_col]] <- as.vector(t(M))
  if (num) out[[value_col]] <- dt_num(out[[value_col]]); rownames(out) <- NULL; dt_keep_units(out, d) }
# ---- PIVOT (long -> wide): one row per value of the id columns, one column per value of names_from, filled with values_from
#   (several rows for one cell: fun = "first", "mean", "sum", "count", "min", "max")
dt_pivot <- function(d, id_cols, names_from, values_from, fun = "first", prefix = "") {
  if (!length(id_cols) || !all(c(id_cols, names_from, values_from) %in% names(d))) stop("choose the row keys, the column of the names and the column of the values", call. = FALSE)
  kid <- dt_grp(d, id_cols); first <- which(!duplicated(kid)); nk <- length(first)
  out <- d[first, id_cols, drop = FALSE]; ng <- dt_grp(d, names_from); nf <- which(!duplicated(ng) & !is.na(d[[names_from]])); rows <- split(seq_len(nrow(d)), ng)
  if (!fun %in% c("first", "mean", "sum", "count", "min", "max")) stop("unknown summary ", fun, call. = FALSE)
  for (q in nf) { w <- rows[[as.character(ng[q])]]; x <- d[[values_from]][w]; k <- kid[w]; col <- make.names(paste0(prefix, as.character(d[[names_from]][q])))
    out[[col]] <- if (fun == "first") x[match(seq_len(nk), k)] else if (fun == "count") tabulate(k, nk) else {
      xx <- dt_num(x); ok <- !is.na(xx); s <- numeric(nk); if (any(ok)) { rs <- rowsum(xx[ok], k[ok]); s[as.integer(rownames(rs))] <- rs[, 1] }; cnt <- tabulate(k[ok], nk)
      switch(fun, sum = s, mean = ifelse(cnt > 0, s / cnt, NA),
             min = { r <- rep(NA_real_, nk); o <- order(k[ok], xx[ok]); kk <- k[ok][o]; r[kk[!duplicated(kk)]] <- xx[ok][o][!duplicated(kk)]; r },
             max = { r <- rep(NA_real_, nk); o <- order(k[ok], -xx[ok]); kk <- k[ok][o]; r[kk[!duplicated(kk)]] <- xx[ok][o][!duplicated(kk)]; r }) } }
  rownames(out) <- NULL; for (k in names(out)) if (!is.numeric(out[[k]]) && dt_is_num(out[[k]])) out[[k]] <- dt_num(out[[k]]); dt_keep_units(out, d) }
# ---- SPLIT: one dataset per value of the columns by (named <new>_<value>)
dt_split <- function(d, by) { if (!length(by) || !all(by %in% names(d))) stop("choose the column(s) to split by", call. = FALSE)
  g <- do.call(paste, c(lapply(by, function(k) as.character(d[[k]])), sep = "_")); lv <- unique(g)
  stats::setNames(lapply(lv, function(v) { x <- d[g == v, , drop = FALSE]; rownames(x) <- NULL; dt_keep_units(x, d) }), make.names(lv)) }
# ---- ENUMERATE: a number code for every distinct value of col (order "first" = order of appearance, "sorted"); start 0 or 1
dt_enumerate <- function(d, col, new, order = "first", start = 1) {
  if (!col %in% names(d)) stop("no column ", col, call. = FALSE); x <- as.character(d[[col]]); lv <- unique(x[!is.na(x)])
  if (order == "sorted") lv <- if (dt_is_num(lv)) lv[base::order(dt_num(lv))] else sort(lv)
  out <- d; out[[new]] <- match(x, lv) - 1L + as.integer(start); dt_keep_units(out, d) }
# ---- RANK: rank of col within each group (by); ties get the average rank; desc = largest first
dt_rank <- function(d, col, new, by = character(0), desc = FALSE) {
  if (!col %in% names(d)) stop("no column ", col, call. = FALSE); x <- dt_num(d[[col]]); if (desc) x <- -x
  g <- dt_grp(d, by); r <- rep(NA_real_, length(x)); i <- which(!is.na(x)); i <- i[order(g[i], x[i], method = "radix")]
  gi <- g[i]; xi <- x[i]; st <- !duplicated(gi); pos <- seq_along(i) - cummax(ifelse(st, seq_along(i) - 1L, 0L))   # 1, 2, 3 ... within the group
  m <- length(i); tie <- cumsum(c(TRUE, gi[-1] != gi[-m] | xi[-1] != xi[-m])); av <- (rowsum(pos, tie)[, 1] / tabulate(tie))[tie]   # ties: the average position
  r[i] <- av; out <- d; out[[new]] <- r; dt_keep_units(out, d) }
# ---- CROSSPRODUCT: every row of a with every row of b (e.g. every subject x every sampling time)
dt_cross <- function(a, b) { clash <- intersect(names(a), names(b)); bb <- b; names(bb)[names(bb) %in% clash] <- paste0(names(bb)[names(bb) %in% clash], "_2")
  out <- cbind(a[rep(seq_len(nrow(a)), each = nrow(b)), , drop = FALSE], bb[rep(seq_len(nrow(b)), times = nrow(a)), , drop = FALSE]); rownames(out) <- NULL
  ub <- dt_units(b); names(ub) <- ifelse(names(ub) %in% clash, paste0(names(ub), "_2"), names(ub)); dt_set_units(out, c(dt_units(a), ub)) }

# ---- DESCRIPTIVE STATISTICS of the columns vars, per group (by): one row per group and column
#   geometric statistics use the values > 0 only; CI = confidence interval of the mean (t) / of the geometric mean; percentiles: R quantile type 7
DT_STATS <- c("N", "Nmiss", "Mean", "SD", "SE", "CV%", "Min", "Median", "Max", "Range", "Geomean", "GeoCV%", "Harmonic mean", "Mean of logs", "SD of logs",
              "P5", "P10", "P25", "P75", "P90", "P95", "CI low", "CI high", "Geo CI low", "Geo CI high", "Sum")
dt_desc1 <- function(x, stats, level = 0.95) { x0 <- dt_num(x); nm <- sum(!is.finite(x0)); x <- x0[is.finite(x0)]; n <- length(x); lp <- log(x[x > 0]); np <- length(lp)
  m <- if (n) mean(x) else NA; s <- if (n > 1) stats::sd(x) else NA; tq <- if (n > 1) stats::qt(1 - (1 - level) / 2, n - 1) else NA; tl <- if (np > 1) stats::qt(1 - (1 - level) / 2, np - 1) else NA
  q <- function(p) if (n) unname(stats::quantile(x, p)) else NA
  all <- c(N = n, Nmiss = nm, Mean = m, SD = s, SE = s / sqrt(n), "CV%" = 100 * s / m, Min = if (n) min(x) else NA, Median = if (n) stats::median(x) else NA, Max = if (n) max(x) else NA,
    Range = if (n) diff(range(x)) else NA, Geomean = if (np) exp(mean(lp)) else NA, "GeoCV%" = if (np > 1) 100 * sqrt(exp(stats::var(lp)) - 1) else NA,
    "Harmonic mean" = if (n && all(x != 0)) 1 / mean(1 / x) else NA, "Mean of logs" = if (np) mean(lp) else NA, "SD of logs" = if (np > 1) stats::sd(lp) else NA,
    P5 = q(0.05), P10 = q(0.10), P25 = q(0.25), P75 = q(0.75), P90 = q(0.90), P95 = q(0.95), "CI low" = m - tq * s / sqrt(n), "CI high" = m + tq * s / sqrt(n),
    "Geo CI low" = if (np > 1) exp(mean(lp) - tl * stats::sd(lp) / sqrt(np)) else NA, "Geo CI high" = if (np > 1) exp(mean(lp) + tl * stats::sd(lp) / sqrt(np)) else NA, Sum = sum(x))
  all[stats] }
dt_stats <- function(d, vars, by = character(0), stats = c("N", "Mean", "SD", "CV%", "Min", "Median", "Max", "Geomean", "GeoCV%"), level = 0.95) {
  if (!length(vars) || !all(vars %in% names(d))) stop("choose the columns to summarise", call. = FALSE); bad <- setdiff(stats, DT_STATS); if (length(bad)) stop("unknown statistic ", bad[1], call. = FALSE)
  g <- dt_grp(d, by); first <- which(!duplicated(g)); rows <- split(seq_len(nrow(d)), factor(g, levels = g[first]))
  if (length(by)) first <- first[do.call(base::order, c(lapply(by, function(k) { v <- d[[k]][first]; if (dt_is_num(v)) dt_num(v) else as.character(v) }), list(method = "radix")))]
  out <- do.call(rbind, lapply(first, function(i) do.call(rbind, lapply(vars, function(v) { r <- d[i, by, drop = FALSE]; r$Variable <- v
    s <- dt_desc1(d[[v]][rows[[as.character(g[i])]]], stats, level); for (k in names(s)) r[[k]] <- unname(s[k]); r })))); rownames(out) <- NULL; out }
# ---- TABLE: a summary table ready for a report: rows = groups (by), one column per variable, text such as "12.3 (4.5)";
#   format "mean_sd", "mean_cv" (mean (CV%)), "median_range", "geomean_cv", "n_pct" (counts and % of each value: categorical)
dt_table <- function(d, vars, by = character(0), format = "mean_sd", digits = 3) {
  if (!length(vars) || !all(vars %in% names(d))) stop("choose the columns", call. = FALSE); f <- function(z) formatC(signif(z, digits), digits = digits, format = "fg", flag = "#")
  f <- function(z) ifelse(is.finite(z), sub("\\.$", "", formatC(signif(z, digits), digits = digits, format = "fg", flag = "#")), "-")
  g <- if (length(by)) do.call(paste, c(lapply(by, function(k) as.character(d[[k]])), sep = " / ")) else rep("All", nrow(d))
  lv <- unique(g); if (length(by)) { o <- do.call(base::order, c(lapply(by, function(k) { v <- d[[k]][match(lv, g)]; if (dt_is_num(v)) dt_num(v) else as.character(v) }), list(method = "radix"))); lv <- c(lv[o]) }
  if (format == "n_pct") { rows <- list(); for (v in vars) { vals <- sort(unique(as.character(d[[v]][!is.na(d[[v]])])))
      for (u in vals) rows[[length(rows) + 1L]] <- c(Variable = v, Value = u, stats::setNames(vapply(c(lv, "All"), function(l) { w <- if (l == "All") rep(TRUE, length(g)) else g == l; n <- sum(!is.na(d[[v]][w]))
          k <- sum(as.character(d[[v]][w]) == u, na.rm = TRUE); sprintf("%d (%.1f%%)", k, if (n) 100 * k / n else 0) }, ""), c(lv, if (length(by)) "All" else NULL)[seq_len(length(lv) + length(by) > 0)])) }
    out <- as.data.frame(do.call(rbind, lapply(rows, function(r) r[seq_len(2L + length(lv) + (length(by) > 0))])), stringsAsFactors = FALSE, check.names = FALSE)
    names(out) <- c("Variable", "Value", lv, if (length(by)) "All"); return(out) }
  cell <- function(x) { x <- dt_num(x); x <- x[is.finite(x)]; if (!length(x)) return("-"); lp <- log(x[x > 0])
    switch(format, mean_sd = sprintf("%s (%s)", f(mean(x)), f(stats::sd(x))), mean_cv = sprintf("%s (%s%%)", f(mean(x)), f(100 * stats::sd(x) / mean(x))),
      median_range = sprintf("%s [%s - %s]", f(stats::median(x)), f(min(x)), f(max(x))), geomean_cv = sprintf("%s (%s%%)", f(exp(mean(lp))), f(100 * sqrt(exp(stats::var(lp)) - 1))),
      stop("unknown format ", format, call. = FALSE)) }
  out <- data.frame(Group = lv, N = vapply(lv, function(l) sum(g == l), 0L), stringsAsFactors = FALSE, check.names = FALSE)
  for (v in vars) out[[v]] <- vapply(lv, function(l) cell(d[[v]][g == l]), "")
  if (length(by)) { tot <- data.frame(Group = "All", N = nrow(d), stringsAsFactors = FALSE); for (v in vars) tot[[v]] <- cell(d[[v]]); out <- rbind(out, tot) }
  names(out)[1] <- if (length(by)) paste(by, collapse = " / ") else "Group"; rownames(out) <- NULL; out }
# ---- RATIOS AND DIFFERENCES: for each subject (id) and key (e.g. time), the value x of every level of factor vs the reference level
#   ref (e.g. test vs reference formulation): test, ref, difference test - ref, ratio test / ref, % of ref
dt_ratios <- function(d, x, id, factor, ref, keys = character(0)) {
  need <- c(x, id, factor, keys); if (!all(need %in% names(d))) stop("no column ", setdiff(need, names(d))[1], call. = FALSE)
  kk <- do.call(paste, c(lapply(c(id, keys), function(k) as.character(d[[k]])), sep = "\r")); f <- as.character(d[[factor]]); X <- dt_num(d[[x]])
  if (!ref %in% f) stop(sprintf("the reference %s is not a value of %s", ref, factor), call. = FALSE)
  rv <- tapply(X[f == ref], kk[f == ref], function(v) v[1]); w <- which(f != ref & !is.na(f))
  out <- d[w, c(id, keys, factor), drop = FALSE]; out$Test <- X[w]; out$Reference <- as.vector(rv[kk[w]])
  out$Difference <- out$Test - out$Reference; out$Ratio <- ifelse(out$Reference == 0, NA, out$Test / out$Reference); out$`Percent of reference` <- 100 * out$Ratio
  rownames(out) <- NULL; out }

# ---- RECIPE: sources (name -> file) + steps; dt_run gives every dataset and a log line per step
DT_STEP_FUN <- c(filter = "dt_filter", transform = "dt_transform", props = "dt_props", append = "dt_append", join = "dt_join", merge = "dt_merge", bql = "dt_bql",
                 stack = "dt_stack", pivot = "dt_pivot", split = "dt_split", enumerate = "dt_enumerate", rank = "dt_rank", cross = "dt_cross", stats = "dt_stats",
                 table = "dt_table", ratios = "dt_ratios")
dt_step_call <- function(st, D) { a <- st$args
  switch(st$op, append = dt_append(D[st$inputs], source = a$source %||% ""), cross = dt_cross(D[[st$inputs[1]]], D[[st$inputs[2]]]),
         join = dt_join(D[[st$inputs[1]]], D[[st$inputs[2]]], a$key_a, a$key_b, a$how %||% "left", a$cols_b %||% character(0)),
         merge = dt_merge(D[[st$inputs[1]]], D[[st$inputs[2]]], a$key_a, a$key_b, a$cols_a %||% character(0), a$cols_b %||% character(0), isTRUE(a$carry)),
         do.call(DT_STEP_FUN[[st$op]], c(list(D[[st$inputs[1]]]), a))) }
dt_run <- function(recipe, read = dt_read, memo = NULL) {
  K <- list(); used <- character(0); on.exit(if (!is.null(memo)) rm(list = setdiff(ls(memo, all.names = TRUE), used), envir = memo))   # memory: only the results of the current steps are kept
  hk <- function(x) unname(tools::md5sum(bytes = serialize(x, NULL)))
  D <- list(); log <- character(0)
  for (s in recipe$sources) { D[[s$name]] <- dt_set_units(read(s$path), unlist(s$units %||% list())); K[[s$name]] <- hk(list(s, file.mtime(s$path), file.size(s$path))); log <- c(log, sprintf("%s: read %s (%d rows, %d columns)", s$name, basename(s$path), nrow(D[[s$name]]), ncol(D[[s$name]]))) }
  for (st in recipe$steps) { miss <- setdiff(st$inputs, names(D)); if (length(miss)) stop(sprintf("step %s: no dataset %s", st$out, miss[1]), call. = FALSE)
    key <- hk(list(st$op, st$args, K[st$inputs])); used <- c(used, key); x <- if (!is.null(memo)) memo[[key]]
    if (is.null(x)) { x <- tryCatch(dt_step_call(st, D), error = function(e) stop(sprintf("step %s (%s): %s", st$out, st$op, conditionMessage(e)), call. = FALSE)); if (!is.null(memo)) memo[[key]] <- x }
    if (!is.data.frame(x)) for (k in names(x)) K[[paste0(st$out, "_", k)]] <- hk(list(key, k)) else K[[st$out]] <- key
    if (!is.data.frame(x)) { for (k in names(x)) D[[paste0(st$out, "_", k)]] <- x[[k]]   # split: one dataset per value
      log <- c(log, sprintf("%s = split(%s): %d datasets %s", st$out, st$inputs[1], length(x), paste(paste0(st$out, "_", names(x)), collapse = ", "))); next }
    D[[st$out]] <- x
    log <- c(log, sprintf("%s = %s(%s): %d rows, %d columns", st$out, st$op, paste(st$inputs, collapse = ", "), nrow(D[[st$out]]), ncol(D[[st$out]]))) }
  list(data = D, log = log) }
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1L && is.na(a))) b else a
#<<< DT CORE

# the R script of a recipe: the functions above, then the same steps one by one, then the datasets written
dt_script <- function(recipe, core_file, out_dir = ".") {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); a <- grep("^#>>> DT CORE", L); b <- grep("^#<<< DT CORE", L); core <- L[(a + 1L):(b - 1L)]
  q <- function(x) if (is.data.frame(x)) sprintf("data.frame(%s, stringsAsFactors = FALSE)", paste(sprintf("%s = %s", names(x), vapply(x, function(v) q(unname(v)), "")), collapse = ", "))
                   else paste(deparse(x, width.cutoff = 500L, control = c("keepNA", "niceNames")), collapse = " ")
  st <- unlist(lapply(recipe$steps, function(s) {
    call <- switch(s$op, cross = sprintf("dt_cross(%s, %s)", s$inputs[1], s$inputs[2]), append = sprintf("dt_append(list(%s), source = %s)", paste(sprintf("%s = %s", s$inputs, s$inputs), collapse = ", "), q(s$args$source %||% "")),
      join = sprintf("dt_join(%s, %s, %s, %s, %s, %s)", s$inputs[1], s$inputs[2], q(s$args$key_a), q(s$args$key_b), q(s$args$how %||% "left"), q(s$args$cols_b %||% character(0))),
      merge = sprintf("dt_merge(%s, %s, %s, %s, %s, %s, %s)", s$inputs[1], s$inputs[2], q(s$args$key_a), q(s$args$key_b), q(s$args$cols_a %||% character(0)), q(s$args$cols_b %||% character(0)), q(isTRUE(s$args$carry))),
      sprintf("%s(%s%s)", DT_STEP_FUN[[s$op]], s$inputs[1], paste0(vapply(names(s$args), function(k) sprintf(", %s = %s", k, q(s$args[[k]])), ""), collapse = "")))
    if (s$op == "split") return(c(sprintf("# %s", s$note %||% s$op), sprintf("parts <- %s", call),
      sprintf("for (k in names(parts)) { assign(paste0(%s, '_', k), parts[[k]]); cat(sprintf('%%-14s %%6d rows %%3d columns\\n', paste0(%s, '_', k), nrow(parts[[k]]), ncol(parts[[k]]))) }", q(s$out), q(s$out)), ""))
    c(sprintf("# %s", s$note %||% s$op), sprintf("%s <- %s", s$out, call),
      sprintf("cat(sprintf('%%-14s %%6d rows %%3d columns\\n', %s, nrow(%s), ncol(%s)))", q(s$out), s$out, s$out), "") }))
  src <- unlist(lapply(recipe$sources, function(s) c(sprintf("%s <- dt_read(%s)   # the file used when the recipe was saved", s$name, q(s$path)),
    if (length(s$units)) sprintf("%s <- dt_set_units(%s, %s)", s$name, s$name, q(unlist(s$units)))))); ns <- Filter(function(s) s$op != "split", recipe$steps); last <- if (length(ns)) ns[[length(ns)]]$out else recipe$sources[[1]]$name
  c("# ============================================================================",
    sprintf("# Data preparation: recipe %s, written by the PK workflow app (tab 11 Data tools) on %s", recipe$name %||% "", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R (Source): it reads the files, does the same steps as the app, and writes the result.",
    "# The functions are those of the app, word for word (data_tools.R). To check: compare the result with the one of the app.",
    "# ============================================================================", "", core, "", "# ---- the source files", src, "",
    "# ---- the steps, in order", st,
    sprintf("dt_write(%s, file.path(%s, %s))", last, q(out_dir), q(paste0(recipe$name %||% "recipe", "_", last, ".csv"))), sprintf("cat('Written: %s\\n')", paste0(recipe$name %||% "recipe", "_", last, ".csv"))) }
dt_save <- function(recipe, dir) { dir.create(dir, recursive = TRUE, showWarnings = FALSE); f <- file.path(dir, paste0(recipe$name, ".json"))
  writeLines(jsonlite::toJSON(recipe, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "string"), f, useBytes = TRUE); f }
dt_load <- function(f) { r <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  fix <- function(x) if (is.list(x) && !is.null(names(x)) && !length(setdiff(names(x), c("action", "col", "op", "value", "repl")))) x else x
  for (i in seq_along(r$steps)) { a <- r$steps[[i]]$args; r$steps[[i]]$inputs <- unlist(r$steps[[i]]$inputs)
    for (k in names(a)) { v <- a[[k]]
      if (k %in% c("rules", "cols") && is.list(v) && (!length(v) || all(vapply(v, is.list, TRUE))) && !identical(r$steps[[i]]$op, "stack")) a[[k]] <- if (length(v)) do.call(rbind, lapply(v, function(z) as.data.frame(lapply(z, function(q) q %||% ""), stringsAsFactors = FALSE))) else NULL
      else if (is.list(v)) a[[k]] <- unlist(v) %||% character(0) }
    r$steps[[i]]$args <- a }
  r }

# =============================================================================
# THE TAB (11 Data tools)
# =============================================================================
DT_OPS_LAB <- c("Filter: keep / remove rows, replace values" = "filter", "Transformation: a new column (formula, ln, change from baseline ...)" = "transform",
                "Properties: rename, type, units, delete, order, sort" = "props", "Append: rows of several datasets one under the other" = "append",
                "Join: add the columns of a second dataset on matching keys" = "join", "Merge: chosen columns of two datasets on keys (+ carry along)" = "merge",
                "BQL: values below the LLOQ (before / after Tmax, M3 flag, M6)" = "bql", "Stack: columns -> rows (wide to long)" = "stack",
                "Pivot: rows -> columns (long to wide)" = "pivot", "Split: one dataset per value of a column" = "split",
                "Enumerate: a number code for each text value" = "enumerate", "Rank: rank of a value within groups" = "rank",
                "Crossproduct: every row of one dataset with every row of another" = "cross", "Descriptive statistics (N, mean, SD, CV, geometric, percentiles, CI ...)" = "stats",
                "Table: a summary table for a report (mean (SD), median [range], n (%) ...)" = "table", "Ratios and differences: test vs reference per subject" = "ratios")
dt_row <- function(...) div(class = "d-flex gap-2 align-items-end flex-wrap", lapply(list(...), function(x) div(style = "flex: 1 1 150px; min-width: 0;", x)))
dt_note <- function(...) div(class = "small text-muted mb-2", ...)
dt_ui <- function(id) { ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 470, title = "Data tools: from raw files to the dataset of the model",
      dt_note("As the data objects of Phoenix: each step makes a new dataset from the previous ones. The recipe is saved with the project, ",
              "can be run again on new files, and writes the R script that does the same (for QC)."),
      bslib::accordion(id = ns("acc"), open = c("1 Files", "2 Add a step"),
        bslib::accordion_panel("1 Files",
          dt_row(textInput(ns("path"), "File (.csv, .txt, .xlsx, .xpt, .sas7bdat)", "", placeholder = "full path, or Browse"), textInput(ns("sname"), "Name in the recipe", "", placeholder = "e.g. pk")),
          div(class = "pk-btns", actionButton(ns("browse"), "Browse ...", class = "btn-outline-primary btn-sm", icon = icon("folder-open")),
              actionButton(ns("add_src"), "Add the file", class = "btn-primary btn-sm", icon = icon("plus"))),
          uiOutput(ns("ds_list"))),
        bslib::accordion_panel("2 Add a step",
          selectInput(ns("op"), "What to do", DT_OPS_LAB, width = "100%"),
          uiOutput(ns("op_ui")),
          dt_row(textInput(ns("out"), "Name of the new dataset", ""), textInput(ns("note"), "Note (optional, kept in the R script)", "")),
          div(class = "pk-btns", actionButton(ns("preview"), "Preview", class = "btn-outline-primary btn-sm", icon = icon("eye")),
              actionButton(ns("add_step"), "Add the step", class = "btn-primary btn-sm", icon = icon("plus")))),
        bslib::accordion_panel("3 The steps", uiOutput(ns("steps")), verbatimTextOutput(ns("log"))),
        bslib::accordion_panel("4 Save, R script, use",
          textInput(ns("rname"), "Name of the recipe", "my_data"),
          div(class = "pk-btns", actionButton(ns("save"), "Save the recipe, its R script and the datasets", class = "btn-primary btn-sm", icon = icon("floppy-disk"))),
          uiOutput(ns("saved")),
          selectInput(ns("open_r"), "Open a saved recipe", NULL, width = "100%"),
          div(class = "pk-btns", actionButton(ns("open_go"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open")),
              actionButton(ns("clear"), "New recipe", class = "btn-outline-secondary btn-sm", icon = icon("file"))),
          tags$hr(), selectInput(ns("use_ds"), "Dataset to use in the Model builder", NULL, width = "100%"),
          div(class = "pk-btns", actionButton(ns("use_mb"), "Use it in the Model builder", class = "btn-success btn-sm", icon = icon("diagram-project")))))),
    div(selectInput(ns("view"), "Show the dataset", NULL, width = "420px"), uiOutput(ns("view_head")),
        bslib::navset_card_tab(id = ns("vtab"), bslib::nav_panel("Rows", DT::DTOutput(ns("tbl"))), bslib::nav_panel("Columns", DT::DTOutput(ns("cols"))))))
}
dt_server <- function(id, project_dir = function() NULL, data_req = NULL) moduleServer(id, function(input, output, session) { ns <- session$ns
  rv <- reactiveValues(recipe = list(name = "my_data", sources = list(), steps = list()), rules = NULL, pcols = NULL, preview = NULL, msg = "")
  folder <- reactive({ p <- project_dir(); file.path(if (is.null(p) || !nzchar(p)) file.path(Sys.getenv("PKWF_HOME", tempdir()), "data_tools_no_project") else p, "data_tools") })
  cache <- new.env(); memo <- new.env()   # files read and step results kept in memory (a change redoes only what depends on it)
  read_c <- function(p) { k <- paste(p, file.mtime(p)); if (is.null(cache[[k]])) cache[[k]] <- dt_read(p); cache[[k]] }
  res <- reactive({ r <- rv$recipe; if (!length(r$sources)) return(list(data = list(), log = character(0)))
    tryCatch(dt_run(r, read_c, memo), error = function(e) list(data = list(), log = paste("ERROR:", conditionMessage(e)), err = conditionMessage(e))) })
  dsn <- reactive(names(res()$data))
  cols_of <- function(k) { D <- res()$data; if (length(k) && !is.null(k) && k %in% names(D)) names(D[[k]]) else character(0) }
  observe({ n <- dsn(); cur <- isolate(input$view); sel <- if (!is.null(rv$preview)) ".preview" else if (isTRUE(cur %in% n)) cur else utils::tail(n, 1)
    updateSelectInput(session, "view", choices = c(if (!is.null(rv$preview)) c("Preview of the step (not added yet)" = ".preview"), stats::setNames(n, n)), selected = sel)
    cu <- isolate(input$use_ds); updateSelectInput(session, "use_ds", choices = n, selected = if (isTRUE(cu %in% n)) cu else utils::tail(n, 1)) })
  # ---- files
  observeEvent(input$browse, { if (!exists("native_pick")) { showNotification("Type or paste the full path.", type = "message"); return() }
    later::later(function() withReactiveDomain(session, { p <- native_pick("file", isolate(input$path) %||% "", "Select a data file")
      if (!is.na(p) && nzchar(p)) updateTextInput(session, "path", value = p) }), delay = 0.3) })
  observeEvent(input$add_src, { p <- gsub('^"|"$', "", trimws(input$path %||% "")); if (!file.exists(p)) { showNotification("No such file.", type = "error"); return() }
    d <- tryCatch(read_c(p), error = function(e) conditionMessage(e)); if (is.character(d)) { showNotification(d, type = "error", duration = 8); return() }
    nm <- trimws(input$sname %||% ""); if (!nzchar(nm)) nm <- make.names(tolower(sub("\\.[^.]*$", "", basename(p))))
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) { showNotification("The name: letters, digits, _ or . (starting with a letter).", type = "error"); return() }
    if (nm %in% dsn()) { showNotification(paste(nm, "is already a dataset of the recipe."), type = "error"); return() }
    r <- rv$recipe; r$sources[[length(r$sources) + 1L]] <- list(name = nm, path = normalizePath(p, winslash = "/")); rv$recipe <- r
    updateTextInput(session, "sname", value = ""); updateSelectInput(session, "view", selected = nm)
    showNotification(sprintf("%s: %d rows, %d columns.", nm, nrow(d), ncol(d)), type = "message") })
  output$ds_list <- renderUI({ D <- res()$data; if (!length(D)) return(dt_note("No file yet."))
    src <- vapply(rv$recipe$sources, `[[`, "", "name")
    tags$table(class = "table table-sm small mt-2", tags$tr(tags$th("Dataset"), tags$th("From"), tags$th("Rows"), tags$th("Columns"), tags$th("")),
      lapply(names(D), function(k) tags$tr(tags$td(tags$b(k)), tags$td(if (k %in% src) "file" else "step"), tags$td(nrow(D[[k]])), tags$td(ncol(D[[k]])),
        tags$td(if (k %in% src) tags$a(href = "#", title = "remove the file (and the steps that use it)", onclick = sprintf("Shiny.setInputValue('%s', '%s', {priority: 'event'}); return false;", ns("rm_src"), k), icon("xmark")))))) })
  observeEvent(input$rm_src, { r <- rv$recipe; k <- input$rm_src; r$sources <- Filter(function(s) s$name != k, r$sources)
    gone <- k; keep <- list(); for (st in r$steps) if (any(st$inputs %in% gone)) gone <- c(gone, st$out) else keep[[length(keep) + 1L]] <- st
    r$steps <- keep; rv$recipe <- r; if (length(gone) > 1) showNotification(paste("Also removed the steps:", paste(gone[-1], collapse = ", ")), type = "warning") })
  # ---- the options of each operation
  dsel <- function(id, lab, sel = NULL, multiple = FALSE) { n <- dsn(); selectInput(ns(id), lab, n, if (multiple) (sel %||% n) else (sel %||% utils::tail(n, 1)), multiple = multiple, width = "100%") }
  output$op_ui <- renderUI({ op <- input$op; n <- dsn(); if (!length(n)) return(dt_note("Add a file first (panel 1)."))
    switch(op,
      filter = tagList(dsel("in1", "Dataset"),
        radioButtons(ns("f_mode"), NULL, c("Rules" = "rules", "My own condition" = "custom"), "rules", inline = TRUE),
        conditionalPanel("input.f_mode == 'rules'", ns = ns, uiOutput(ns("f_rule_ui")), uiOutput(ns("f_rules"))),
        conditionalPanel("input.f_mode == 'custom'", ns = ns,
          textAreaInput(ns("f_expr"), "Condition (R), e.g.  TIME >= 0 & !is.na(DV)    or    SEX == \"F\" & WT > 60", "", rows = 2, width = "100%"),
          radioButtons(ns("f_cact"), NULL, c("Keep the rows where it is true" = "include", "Remove them" = "exclude"), "include", inline = TRUE)),
        checkboxInput(ns("f_case"), "Text: upper / lower case matters", FALSE)),
      transform = tagList(dsel("in1", "Dataset"),
        radioButtons(ns("t_type"), "Kind", c("Arithmetic" = "arith", "Function" = "fun", "From baseline" = "baseline", "My own formula" = "custom"), "arith", inline = TRUE),
        uiOutput(ns("t_ui")),
        dt_row(textInput(ns("t_new"), "New column", ""), textInput(ns("t_unit"), "Its unit (optional)", "")),
        radioButtons(ns("t_where"), NULL, c("At the end" = "end", "Next to the column x" = "after"), "end", inline = TRUE)),
      props = tagList(dsel("in1", "Dataset"), uiOutput(ns("p_ui")), uiOutput(ns("p_list"))),
      append = tagList(dsel("ins", "Datasets (in this order)", multiple = TRUE), textInput(ns("a_src"), "Column with the name of the source dataset (blank = none)", "SOURCE")),
      join = tagList(dt_row(dsel("in1", "First dataset (all its rows)", n[1]), dsel("in2", "Second dataset", utils::tail(n, 1))), uiOutput(ns("j_ui")),
        radioButtons(ns("j_how"), "Rows", c("Every row of the first dataset" = "left", "Only the rows found in both" = "inner", "Every row of both" = "outer"), "left")),
      merge = tagList(dt_row(dsel("in1", "First dataset", n[1]), dsel("in2", "Second dataset", utils::tail(n, 1))), uiOutput(ns("j_ui")),
        checkboxInput(ns("m_carry"), "Carry along: copy a value to the other rows of the same first key where it is missing (e.g. the dose on every time)", TRUE)),
      bql = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), stack = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), pivot = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))),
      split = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), enumerate = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), rank = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))),
      stats = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), table = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))), ratios = tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui"))),
      cross = tagList(dt_row(dsel("in1", "First dataset", n[1]), dsel("in2", "Second dataset", utils::tail(n, 1))), dt_note("Every row of the first with every row of the second (e.g. subjects x sampling times)."))) })
  output$g_ui <- renderUI({ cl <- cols_of(input$in1); op <- input$op; idc <- intersect(c("ID", "Subject", "SUBJ", "USUBJID"), cl)[1]; tc <- intersect(c("TIME", "Time", "TAFD", "NTIME", "TAD"), cl)[1]
    pick <- function(id, lab, sel = NULL, multiple = FALSE, ch = cl) selectInput(ns(id), lab, ch, sel, multiple = multiple, width = "100%")
    switch(op,
      bql = tagList(dt_row(pick("b_conc", "Concentration column", intersect(c("DV", "CONC", "Conc", "CObs", "C"), cl)[1]), pick("b_id", "Subject", idc), pick("b_time", "Time", tc)),
        dt_row(numericInput(ns("b_lloq"), "LLOQ", NA), pick("b_lcol", "or a column with the LLOQ", "", ch = c("(none)" = "", cl))),
        radioButtons(ns("b_where"), NULL, c("Different rules before and after Tmax (per subject)" = "tmax", "One rule at any time" = "all"), "tmax"),
        dt_row(selectInput(ns("b_before"), "Before Tmax (or at any time)", c("0" = "0", "LLOQ / 2" = "half", "LLOQ" = "lloq", "missing" = "missing", "remove the row" = "drop", "keep" = "keep"), "0"),
               selectInput(ns("b_after"), "After Tmax", c("missing" = "missing", "LLOQ / 2" = "half", "LLOQ" = "lloq", "0" = "0", "remove the row" = "drop", "keep" = "keep",
                                                          "first one LLOQ / 2, next ones removed (M6)" = "first_half"), "missing")),
        textInput(ns("b_flag"), "BQL flag column for censoring (M3 in RsNLME, e.g. CObsBQL; blank = none)", ""),
        dt_note("BQL = a text value (BQL, BLQ, <0.5 ...) or a number below the LLOQ. With a flag, the flagged rows keep the LLOQ as value (what RsNLME needs).")),
      stack = tagList(pick("s_cols", "Columns to put one under the other", NULL, TRUE), dt_row(textInput(ns("s_name"), "Column of their names", "VARIABLE"), textInput(ns("s_val"), "Column of the values", "VALUE"))),
      pivot = tagList(pick("v_id", "One row per (keys)", idc, TRUE), dt_row(pick("v_names", "One column per value of", tc), pick("v_vals", "Filled with", intersect(c("DV", "CONC"), cl)[1])),
        dt_row(selectInput(ns("v_fun"), "Several values in one cell", c("the first" = "first", "mean" = "mean", "sum" = "sum", "count" = "count", "min" = "min", "max" = "max")), textInput(ns("v_pre"), "Prefix of the new names", ""))),
      split = tagList(pick("sp_by", "One dataset per value of", NULL, TRUE), dt_note("The new datasets are named <new name>_<value>.")),
      enumerate = tagList(dt_row(pick("e_col", "Column", NULL), textInput(ns("e_new"), "New column", "")),
        dt_row(radioButtons(ns("e_ord"), "Order", c("Order of appearance" = "first", "Sorted" = "sorted"), "first", inline = TRUE), radioButtons(ns("e_start"), "First code", c("1" = 1, "0" = 0), 1, inline = TRUE))),
      rank = tagList(dt_row(pick("k_col", "Column", NULL), textInput(ns("k_new"), "New column", "RANK")), dt_row(pick("k_by", "Within each", idc, TRUE), checkboxInput(ns("k_desc"), "largest first", FALSE)),
        dt_note("Ties get the average rank.")),
      stats = tagList(pick("st_vars", "Columns to summarise", NULL, TRUE), pick("st_by", "Per group of", NULL, TRUE),
        selectizeInput(ns("st_stats"), "Statistics", DT_STATS, c("N", "Mean", "SD", "CV%", "Min", "Median", "Max", "Geomean", "GeoCV%"), multiple = TRUE, width = "100%"),
        numericInput(ns("st_level"), "Confidence level of the CI", 0.95, min = 0.5, max = 0.999, step = 0.01),
        dt_note("Geometric statistics use the values > 0; percentiles: the usual R definition (type 7).")),
      table = tagList(pick("tb_vars", "Columns", NULL, TRUE), pick("tb_by", "Rows: one per group of", NULL, TRUE),
        dt_row(selectInput(ns("tb_fmt"), "Each cell", c("mean (SD)" = "mean_sd", "mean (CV%)" = "mean_cv", "median [min - max]" = "median_range", "geometric mean (CV%)" = "geomean_cv", "n (%) of each value: categories" = "n_pct")),
               numericInput(ns("tb_dig"), "Significant digits", 3, min = 1, max = 8))),
      ratios = tagList(dt_row(pick("ra_x", "Value", intersect(c("AUC", "AUClast", "AUCINF", "Cmax", "CMAX"), cl)[1]), pick("ra_id", "Subject", idc)),
        dt_row(pick("ra_f", "Treatment column", intersect(c("TRT", "FORM", "Treatment", "PERIOD"), cl)[1]), textInput(ns("ra_ref"), "Reference value of it", "")),
        pick("ra_keys", "Also matched on (optional)", NULL, TRUE)), NULL) })
  observeEvent(list(input$op, input$in1, input$in2, input$ins), { n <- length(rv$recipe$steps) + 1L
    updateTextInput(session, "out", value = paste0(c(filter = "filtered", transform = "transformed", props = "props", append = "appended", join = "joined", merge = "merged", bql = "bql",
      stack = "stacked", pivot = "pivoted", split = "part", enumerate = "coded", rank = "ranked", cross = "crossed", stats = "stats", table = "table", ratios = "ratios")[[input$op %||% "filter"]], n)) })
  # filter rules
  output$f_rule_ui <- renderUI({ cl <- cols_of(input$in1); tagList(
    dt_row(selectInput(ns("r_act"), "Action", c("Remove the rows" = "exclude", "Keep only the rows" = "include", "Replace the value" = "replace")),
           selectInput(ns("r_col"), "where column", c("(any column)" = "(any)", cl), cl[1])),
    dt_row(selectInput(ns("r_op"), "is", DT_OPS, "="), textInput(ns("r_val"), "value", ""),
           conditionalPanel("input.r_act == 'replace'", ns = ns, textInput(ns("r_rep"), "by (blank = missing)", ""))),
    div(class = "pk-btns", actionButton(ns("r_add"), "Add the rule", class = "btn-outline-primary btn-sm", icon = icon("plus")))) })
  observeEvent(input$r_add, { rv$rules <- rbind(rv$rules, data.frame(action = input$r_act, col = input$r_col, op = input$r_op, value = input$r_val %||% "", repl = input$r_rep %||% "", stringsAsFactors = FALSE)) })
  rule_txt <- function(R) sprintf("%s %s %s %s%s", c(exclude = "remove rows where", include = "keep rows where", replace = "replace")[[R$action]], if (R$col == "(any)") "any column" else R$col,
                                  R$op, if (R$op %in% c("is missing", "is not missing")) "" else sQuote(R$value, FALSE), if (R$action == "replace") paste(" by", if (nzchar(R$repl)) sQuote(R$repl, FALSE) else "missing") else "")
  output$f_rules <- renderUI({ R <- rv$rules; if (is.null(R) || !nrow(R)) return(dt_note("No rule yet (applied in this order)."))
    tags$ol(class = "small", lapply(seq_len(nrow(R)), function(i) tags$li(rule_txt(R[i, ]), " ", tags$a(href = "#", onclick = sprintf("Shiny.setInputValue('%s', %d, {priority: 'event'}); return false;", ns("r_rm"), i), icon("xmark"))))) })
  observeEvent(input$r_rm, { R <- rv$rules; rv$rules <- R[-input$r_rm, , drop = FALSE] })
  # transformation
  output$t_ui <- renderUI({ cl <- cols_of(input$in1); nu <- cl; ty <- input$t_type %||% "arith"
    switch(ty,
      arith = tagList(selectInput(ns("t_op"), "Operation", DT_ARITH, "x - y"), dt_row(selectInput(ns("t_x"), "x", nu), selectInput(ns("t_y"), "y", nu, nu[min(2, length(nu))]), numericInput(ns("t_n"), "n", 1))),
      fun = dt_row(selectInput(ns("t_fun"), "Function", DT_FUNS1), selectInput(ns("t_x"), "x", nu), numericInput(ns("t_n"), "n (digits of round / signif)", 3)),
      baseline = tagList(dt_row(selectInput(ns("t_base"), "Result", c("Change from baseline (x - baseline)" = "change", "% change from baseline" = "pctchange", "Ratio to baseline (x / baseline)" = "ratio")),
                                selectInput(ns("t_x"), "x", nu)),
        dt_row(selectInput(ns("t_by"), "One baseline per", nu, intersect(c("ID", "Subject", "SUBJ", "USUBJID"), nu)[1], multiple = TRUE), selectInput(ns("t_time"), "Time column", nu, intersect(c("TIME", "Time", "TAFD", "NTIME"), nu)[1])),
        dt_row(radioButtons(ns("t_start"), "Baseline", c("First time with a value" = "min", "At a fixed time" = "fixed"), "min", inline = TRUE), numericInput(ns("t_t0"), "fixed time", 0))),
      custom = tagList(textAreaInput(ns("t_expr"), "Formula (R)", "", rows = 2, width = "100%"),
        dt_note(HTML("Examples: <code>DV * 1000</code>, <code>ifelse(SEX == \"F\", 1, 0)</code>, <code>log(DV)</code>, <code>by(DV, ID, max)</code> (per subject), ",
                     "<code>TIME - first(TIME, ID)</code>, <code>by(AMT, ID, cumsum)</code>, <code>lag(TIME, ID)</code>. Functions: ", paste(setdiff(DT_FUNS, c("+", "-", "*", "/", "^", "(", "TRUE", "FALSE", "NA", "T", "F")), collapse = " "))))) })
  # properties
  output$p_ui <- renderUI({ cl <- cols_of(input$in1); tagList(
    div(class = "small fw-bold", "One column"),
    dt_row(selectInput(ns("p_col"), "Column", cl), textInput(ns("p_new"), "New name", ""), selectInput(ns("p_type"), "Type", c("unchanged" = "", "number" = "num", "text" = "text"))),
    dt_row(textInput(ns("p_unit"), "Unit (e.g. ng/mL, h, mg)", ""), radioButtons(ns("p_act"), NULL, c("Label only" = "label", "Convert the values" = "convert"), "label"), numericInput(ns("p_mw"), "Molecular weight (mol <-> g)", NA)),
    div(class = "pk-btns", actionButton(ns("p_add"), "Add to the changes", class = "btn-outline-primary btn-sm", icon = icon("plus"))),
    div(class = "small fw-bold mt-2", "All the columns"),
    selectizeInput(ns("p_drop"), "Delete the columns", cl, multiple = TRUE, width = "100%"),
    selectizeInput(ns("p_order"), "Put first, in this order", cl, multiple = TRUE, width = "100%"),
    dt_row(selectizeInput(ns("p_sort"), "Sort the rows by", cl, multiple = TRUE), checkboxInput(ns("p_desc"), "descending", FALSE))) })
  observeEvent(input$p_add, { if (!nzchar(input$p_new %||% "") && !nzchar(input$p_type %||% "") && !nzchar(input$p_unit %||% "")) { showNotification("Nothing to change for this column.", type = "warning"); return() }
    rv$pcols <- rbind(rv$pcols, data.frame(col = input$p_col, new = trimws(input$p_new %||% ""), type = input$p_type %||% "", unit = trimws(input$p_unit %||% ""), action = input$p_act %||% "label", stringsAsFactors = FALSE)) })
  output$p_list <- renderUI({ P <- rv$pcols; if (is.null(P) || !nrow(P)) return(NULL)
    tags$ol(class = "small", lapply(seq_len(nrow(P)), function(i) tags$li(sprintf("%s%s%s%s", P$col[i], if (nzchar(P$new[i])) paste(" -> renamed", P$new[i]) else "",
      if (nzchar(P$type[i])) paste(", type", P$type[i]) else "", if (nzchar(P$unit[i])) sprintf(", unit %s (%s)", P$unit[i], if (P$action[i] == "convert") "values converted" else "label only") else ""), " ",
      tags$a(href = "#", onclick = sprintf("Shiny.setInputValue('%s', %d, {priority: 'event'}); return false;", ns("p_rm"), i), icon("xmark"))))) })
  observeEvent(input$p_rm, { P <- rv$pcols; rv$pcols <- P[-input$p_rm, , drop = FALSE] })
  # join / merge keys
  output$j_ui <- renderUI({ a <- cols_of(input$in1); b <- cols_of(input$in2); k <- intersect(a, b); mg <- identical(input$op, "merge")
    tagList(dt_row(selectInput(ns("j_ka"), "Keys of the first", a, intersect(c("ID", "Subject", "SUBJ"), k)[1] %||% k[1], multiple = TRUE),
                   selectInput(ns("j_kb"), "Matching keys of the second (same order)", b, intersect(c("ID", "Subject", "SUBJ"), k)[1] %||% k[1], multiple = TRUE)),
      if (mg) selectizeInput(ns("m_ca"), "Columns of the first (blank = all)", a, multiple = TRUE, width = "100%"),
      selectizeInput(ns("j_cb"), "Columns of the second to add (blank = all)", b, multiple = TRUE, width = "100%")) })
  # ---- the step from the form
  form_step <- function() { op <- input$op; out <- trimws(input$out %||% "")
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", out)) stop("the new dataset needs a simple name (letters, digits, _ or .)", call. = FALSE)
    if (out %in% dsn()) stop(out, " is already a dataset: give another name", call. = FALSE)
    nz <- function(x) if (is.null(x)) character(0) else x
    st <- switch(op,
      filter = { if (identical(input$f_mode, "custom")) list(inputs = input$in1, args = list(custom = input$f_expr %||% "", custom_action = input$f_cact %||% "include", case = isTRUE(input$f_case)))
                 else { if (is.null(rv$rules) || !nrow(rv$rules)) stop("add at least one rule", call. = FALSE); list(inputs = input$in1, args = list(rules = rv$rules, case = isTRUE(input$f_case))) } },
      transform = { ty <- input$t_type; a <- list(type = ty, new = trimws(input$t_new %||% ""), where = input$t_where %||% "end", unit = trimws(input$t_unit %||% ""))
        a <- c(a, switch(ty, arith = list(x = input$t_x, y = input$t_y, n = input$t_n %||% 0, op = input$t_op), fun = list(x = input$t_x, fun = input$t_fun, n = input$t_n %||% 0),
                         baseline = list(x = input$t_x, base = input$t_base, by = nz(input$t_by), time = input$t_time, start = input$t_start, t0 = input$t_t0 %||% 0), custom = list(expr = input$t_expr %||% "")))
        list(inputs = input$in1, args = a) },
      props = list(inputs = input$in1, args = list(cols = rv$pcols, drop = nz(input$p_drop), order = nz(input$p_order), sort = nz(input$p_sort), desc = isTRUE(input$p_desc), mw = input$p_mw %||% NA)),
      append = { if (length(input$ins) < 2) stop("choose at least 2 datasets", call. = FALSE); list(inputs = input$ins, args = list(source = trimws(input$a_src %||% ""))) },
      join = list(inputs = c(input$in1, input$in2), args = list(key_a = nz(input$j_ka), key_b = nz(input$j_kb), how = input$j_how %||% "left", cols_b = nz(input$j_cb))),
      merge = list(inputs = c(input$in1, input$in2), args = list(key_a = nz(input$j_ka), key_b = nz(input$j_kb), cols_a = nz(input$m_ca), cols_b = nz(input$j_cb), carry = isTRUE(input$m_carry))),
      bql = list(inputs = input$in1, args = list(conc = input$b_conc, id = input$b_id %||% "", time = input$b_time %||% "", lloq = input$b_lloq %||% NA, lloq_col = input$b_lcol %||% "",
                                                 before = input$b_before, after = input$b_after, flag = trimws(input$b_flag %||% ""), where = input$b_where %||% "tmax")),
      stack = list(inputs = input$in1, args = list(cols = nz(input$s_cols), name_col = trimws(input$s_name), value_col = trimws(input$s_val))),
      pivot = list(inputs = input$in1, args = list(id_cols = nz(input$v_id), names_from = input$v_names, values_from = input$v_vals, fun = input$v_fun, prefix = trimws(input$v_pre %||% ""))),
      split = list(inputs = input$in1, args = list(by = nz(input$sp_by))),
      enumerate = list(inputs = input$in1, args = list(col = input$e_col, new = trimws(input$e_new), order = input$e_ord, start = as.numeric(input$e_start))),
      rank = list(inputs = input$in1, args = list(col = input$k_col, new = trimws(input$k_new), by = nz(input$k_by), desc = isTRUE(input$k_desc))),
      cross = list(inputs = c(input$in1, input$in2), args = list()),
      stats = list(inputs = input$in1, args = list(vars = nz(input$st_vars), by = nz(input$st_by), stats = nz(input$st_stats), level = input$st_level %||% 0.95)),
      table = list(inputs = input$in1, args = list(vars = nz(input$tb_vars), by = nz(input$tb_by), format = input$tb_fmt, digits = input$tb_dig %||% 3)),
      ratios = list(inputs = input$in1, args = list(x = input$ra_x, id = input$ra_id, factor = input$ra_f, ref = trimws(input$ra_ref %||% ""), keys = nz(input$ra_keys))))
    c(list(op = op, out = out, note = trimws(input$note %||% "")), st) }
  try_step <- function() tryCatch({ st <- form_step(); list(st = st, d = dt_step_call(st, res()$data)) }, error = function(e) conditionMessage(e))
  observeEvent(input$preview, { r <- try_step(); if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
    rv$preview <- if (is.data.frame(r$d)) r$d else r$d[[1]]; updateSelectInput(session, "view", selected = ".preview") })
  observeEvent(input$add_step, { r <- try_step(); if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
    rc <- rv$recipe; rc$steps[[length(rc$steps) + 1L]] <- r$st; rv$recipe <- rc; rv$preview <- NULL
    if (r$st$op == "filter") rv$rules <- NULL; if (r$st$op == "props") rv$pcols <- NULL
    updateTextInput(session, "note", value = ""); later::later(function() withReactiveDomain(session, updateSelectInput(session, "view", selected = if (is.data.frame(r$d)) r$st$out else paste0(r$st$out, "_", names(r$d)[1]))), 0.3)
    showNotification(if (is.data.frame(r$d)) sprintf("Step added: %s (%d rows, %d columns).", r$st$out, nrow(r$d), ncol(r$d)) else sprintf("Step added: %d datasets %s_...", length(r$d), r$st$out), type = "message") })
  observeEvent(input$op, rv$preview <- NULL, ignoreInit = TRUE)
  # ---- the list of steps
  step_txt <- function(st) { a <- st$args
    det <- switch(st$op, filter = if (nzchar(a$custom %||% "")) paste(if (identical(a$custom_action, "exclude")) "remove rows where" else "keep rows where", a$custom) else paste(vapply(seq_len(nrow(a$rules)), function(i) rule_txt(a$rules[i, ]), ""), collapse = "; "),
      transform = paste(a$new, "=", switch(a$type, arith = sub("n", a$n, sub("y", a$y, sub("x", a$x, a$op, fixed = TRUE), fixed = TRUE), fixed = TRUE), fun = paste0(a$fun, "(", a$x, ")"),
                                           baseline = paste(a$base, "of", a$x, "per", paste(a$by, collapse = "+")), custom = a$expr)),
      props = paste(c(if (!is.null(a$cols) && nrow(a$cols)) paste(nrow(a$cols), "column(s) changed"), if (length(a$drop)) paste("delete", paste(a$drop, collapse = ", ")),
                      if (length(a$sort)) paste("sort by", paste(a$sort, collapse = ", "))), collapse = "; "),
      append = paste(st$inputs, collapse = " + "), join = sprintf("%s by %s", a$how, paste(a$key_a, collapse = ", ")), merge = paste("by", paste(a$key_a, collapse = ", "), if (isTRUE(a$carry)) "(carry along)" else ""),
      bql = sprintf("%s: before Tmax %s, after %s%s", a$conc, a$before, a$after, if (nzchar(a$flag %||% "")) paste(", flag", a$flag) else ""), stack = paste(paste(a$cols, collapse = ", "), "->", a$name_col, "/", a$value_col),
      pivot = sprintf("one row per %s, one column per %s", paste(a$id_cols, collapse = "+"), a$names_from), split = paste("by", paste(a$by, collapse = ", ")),
      enumerate = paste(a$new, "= code of", a$col), rank = paste(a$new, "= rank of", a$col, if (length(a$by)) paste("within", paste(a$by, collapse = "+")) else ""),
      cross = paste(st$inputs, collapse = " x "), stats = paste(paste(a$vars, collapse = ", "), if (length(a$by)) paste("per", paste(a$by, collapse = "+")) else ""),
      table = paste(a$format, "of", paste(a$vars, collapse = ", ")), ratios = sprintf("%s: each %s vs %s", a$x, a$factor, a$ref))
    sprintf("%s = %s(%s): %s", st$out, st$op, paste(st$inputs, collapse = ", "), det) }
  output$steps <- renderUI({ S <- rv$recipe$steps; if (!length(S)) return(dt_note("No step yet."))
    btn <- function(i, act, ic, ti) tags$a(href = "#", title = ti, class = "ms-1", onclick = sprintf("Shiny.setInputValue('%s', {i: %d, a: '%s'}, {priority: 'event'}); return false;", ns("st_act"), i, act), icon(ic))
    tags$ol(class = "small", lapply(seq_along(S), function(i) tags$li(step_txt(S[[i]]), if (nzchar(S[[i]]$note %||% "")) tags$em(paste0(" (", S[[i]]$note, ")")),
      btn(i, "up", "arrow-up", "move up"), btn(i, "down", "arrow-down", "move down"), btn(i, "del", "xmark", "delete this step (and the steps that use it)")))) })
  observeEvent(input$st_act, { a <- input$st_act; r <- rv$recipe; S <- r$steps; i <- a$i
    if (a$a == "del") { gone <- S[[i]]$out; keep <- list(); for (j in seq_along(S)) { if (j == i) next; if (any(S[[j]]$inputs %in% gone)) gone <- c(gone, S[[j]]$out) else keep[[length(keep) + 1L]] <- S[[j]] }
      S <- keep; if (length(gone) > 1) showNotification(paste("Also removed:", paste(gone[-1], collapse = ", ")), type = "warning") }
    else { j <- if (a$a == "up") i - 1L else i + 1L; if (j < 1 || j > length(S)) return(); S[c(i, j)] <- S[c(j, i)]
      if (inherits(tryCatch(dt_run(modifyList(r, list(steps = S)), read_c, memo), error = function(e) e), "error")) { showNotification("Cannot move it there: a step would use a dataset not made yet.", type = "error"); return() } }
    r$steps <- S; rv$recipe <- r })
  output$log <- renderText(paste(res()$log, collapse = "\n"))
  # ---- the dataset shown
  shown <- reactive({ v <- input$view; if (identical(v, ".preview")) rv$preview else res()$data[[v %||% ""]] })
  output$view_head <- renderUI({ d <- shown(); if (is.null(d)) return(dt_note("Add a file (panel 1)."))
    div(class = "small mb-2", sprintf("%d rows, %d columns", nrow(d), ncol(d)), if (identical(input$view, ".preview")) tags$b(class = "text-warning", " - preview: click 'Add the step' to keep it")) })
  output$tbl <- DT::renderDT({ d <- shown(); req(d); u <- dt_units(d); for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 6)   # shown rounded, kept in full names(d) <- ifelse(names(d) %in% names(u), sprintf("%s (%s)", names(d), u[names(d)]), names(d))
    DT::datatable(d, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$cols <- DT::renderDT({ d <- shown(); req(d); u <- dt_units(d)
    x <- data.frame(Column = names(d), Type = vapply(d, function(v) if (dt_is_num(v)) "number" else "text", ""), Unit = unname(ifelse(names(d) %in% names(u), u[names(d)], "")),
                    Missing = vapply(d, function(v) sum(is.na(v) | (is.character(v) & !nzchar(trimws(v)))), 0L), Values = vapply(d, function(v) length(unique(v[!is.na(v)])), 0L),
                    Range = vapply(d, function(v) if (dt_is_num(v) && any(is.finite(dt_num(v)))) paste(signif(range(dt_num(v), na.rm = TRUE), 4), collapse = " to ") else paste(utils::head(sort(unique(as.character(v[!is.na(v)]))), 4), collapse = ", "), ""),
                    check.names = FALSE)
    DT::datatable(x, rownames = FALSE, options = list(pageLength = 50, dom = "t")) })
  # ---- save / open
  observe({ f <- list.files(folder(), "\\.json$", full.names = TRUE); rv$saved_n
    updateSelectInput(session, "open_r", choices = stats::setNames(f, sub("\\.json$", "", basename(f)))) })
  observeEvent(input$save, { r <- rv$recipe; nm <- trimws(input$rname %||% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { showNotification("The recipe name: letters, digits, _ . -", type = "error"); return() }
    if (!length(r$steps) && !length(r$sources)) { showNotification("Nothing to save yet.", type = "warning"); return() }
    if (!is.null(res()$err)) { showNotification(paste("The recipe has an error:", res()$err), type = "error"); return() }
    r$name <- nm; fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); jf <- dt_save(r, fd)
    sf <- file.path(fd, paste0(nm, ".R")); writeLines(dt_script(r, DT_FILE, fd), sf, useBytes = TRUE)
    D <- res()$data; outs <- setdiff(names(D), vapply(r$sources, `[[`, "", "name")); for (k in outs) dt_write(D[[k]], file.path(fd, paste0(nm, "_", k, ".csv")))
    rv$recipe <- r; rv$saved_n <- (rv$saved_n %||% 0) + 1
    output$saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(jf), " (the recipe)"), tags$li(basename(sf), " (the R script: Source it to redo every step)"),
                                                                                  lapply(outs, function(k) tags$li(paste0(nm, "_", k, ".csv")))))) })
  observeEvent(input$open_go, { f <- input$open_r; if (!length(f) || !file.exists(f)) return()
    r <- tryCatch(dt_load(f), error = function(e) conditionMessage(e)); if (is.character(r)) { showNotification(r, type = "error"); return() }
    miss <- Filter(function(s) !file.exists(s$path), r$sources); rv$recipe <- r; rv$rules <- NULL; rv$pcols <- NULL; rv$preview <- NULL; updateTextInput(session, "rname", value = r$name)
    if (length(miss)) showNotification(paste("File not found:", paste(vapply(miss, `[[`, "", "path"), collapse = ", "), "- remove it and add the new file under the same name."), type = "warning", duration = 12) })
  observeEvent(input$clear, { rv$recipe <- list(name = "my_data", sources = list(), steps = list()); rv$rules <- NULL; rv$pcols <- NULL; rv$preview <- NULL })
  observeEvent(input$use_mb, { k <- input$use_ds; D <- res()$data; if (is.null(D[[k %||% ""]])) return()
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); f <- file.path(fd, paste0(rv$recipe$name %||% "my_data", "_", k, ".csv")); dt_write(D[[k]], f)
    if (is.null(data_req)) { showNotification(paste("Written:", f), type = "message"); return() }
    data_req(normalizePath(f, winslash = "/")); showNotification(paste("Written and loaded in the Model builder:", basename(f)), type = "message") })
})
DT_FILE <- if (exists("APP_DIR")) file.path(APP_DIR, "data_tools.R") else "data_tools.R"
#<<< QC whole file
