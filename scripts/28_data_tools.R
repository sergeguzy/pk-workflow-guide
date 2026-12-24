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
#             dt_stats, dt_table, dt_ratios, dt_dupl, dt_gmin, dt_gndist,
#             dt_parse_datetime, dt_datetime, dt_nlmeds, dt_fill_vec, dt_fill, dt_derive,
#             dt_recode, dt_bin, dt_exclude, dt_distinct, dt_checks, dt_step_call, dt_run,
#             %dt_or%, dt_script, dt_save, dt_load, dt_define_file, dt_define_read,
#             dt_define_write, dt_unit_check, dt_pk_cols, dt_unit_warn, dt_source,
#             dt_renamed, dt_descriptions, dt_keep_original, dt_finish, dt_facts,
#             dt_facts_txt, dt_new, dt_snap_table, dt_news_ui, dt_read_u, fd_file, fd_get,
#             fd_set, fd_clear, fd_same, fd_num, fd_cols, fd_addl, fd_follow, fd_server,
#             dt_row, dt_note, dt_ui, dt_server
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
#   Data management (raw files -> the dataset of the model): nlmeds (doses + observations -> NONMEM / RsNLME dataset with EVID, MDV,
#   CMT, TAFD, TAD), checks (a report of the problems), exclude (flag with a reason, or remove), distinct (duplicates), datetime
#   (dates and clock times -> elapsed time), fill (carry covariates in a subject), derive (BMI, BSA, CrCL, eGFR ...), recode, bin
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
  if (nzchar(trimws(custom %dt_or% ""))) { r <- dt_eval(d, custom, "condition"); r <- !is.na(r) & as.logical(r)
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
    if (nzchar(R$unit %dt_or% "")) { if (identical(R$action, "convert")) { if (!nzchar(u[k] %dt_or% "") || is.na(u[k])) stop(k, " has no unit yet: give it one first ('label only')", call. = FALSE)
        out[[k]] <- dt_num(out[[k]]) * dt_unit_factor(u[[k]], R$unit, mw) }
      u[k] <- R$unit }
    if (nzchar(R$new %dt_or% "") && R$new != k) { if (!grepl("^[A-Za-z_.][A-Za-z0-9_.]*$", R$new)) stop("not a simple name: ", R$new, call. = FALSE)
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
  if (length(ds) < 2L) stop("choose at least 2 datasets", call. = FALSE); nm <- names(ds) %dt_or% paste0("d", seq_along(ds))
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

# ---- DATA MANAGEMENT (raw files -> the dataset of the model). All vectorised (millions of rows).
# duplicated rows on columns cols (the first one is not a duplicate): sorts on the columns and compares each row with the previous
#   one (no text key: fast on millions of rows); missing values equal each other
dt_dupl <- function(d, cols = names(d)) { n <- nrow(d); if (n < 2L) return(rep(FALSE, n)); X <- lapply(cols, function(k) d[[k]])
  o <- do.call(order, c(unname(X), list(method = "radix", na.last = TRUE))); same <- rep(TRUE, n - 1L)
  for (x in X) { a <- x[o][-1]; b <- x[o][-n]; e <- a == b; e[is.na(e)] <- FALSE; same <- same & (e | (is.na(a) & is.na(b))) }
  r <- rep(FALSE, n); r[o[-1][same]] <- TRUE; r }
# per-row minimum of v in its group g (missing values left out; NA if none) and number of distinct values per group: sorts, no loop
dt_gmin <- function(v, g) { v[is.na(v)] <- Inf; o <- order(g, v, method = "radix"); f <- o[!duplicated(g[o])]; m <- v[f][match(g, g[f])]; m[!is.finite(m)] <- NA; m }
dt_gndist <- function(x, g) { n <- length(x); if (!n) return(integer(0)); o <- order(g, x, method = "radix", na.last = TRUE); go <- g[o]; xo <- x[o]
  nw <- c(TRUE, go[-1] != go[-n] | xo[-1] != xo[-n] | xor(is.na(xo[-1]), is.na(xo[-n]))); nw[is.na(nw)] <- FALSE; nw[1] <- TRUE; k <- nw & !is.na(xo); tabulate(go[k], max(g)) }
# DATES AND CLOCK TIMES -> elapsed time. date (and an optional separate clock time) columns; formats found by themselves
# (2024-01-31, 31/01/2024, 01/31/2024, 31JAN2024, 2024-01-31T08:30, with or without seconds; "day first" when ambiguous)
DT_DT_FMT <- c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%dT%H:%M", "%Y-%m-%d", "%Y/%m/%d %H:%M:%S", "%Y/%m/%d %H:%M", "%Y/%m/%d",
               "%d/%m/%Y %H:%M:%S", "%d/%m/%Y %H:%M", "%d/%m/%Y", "%m/%d/%Y %H:%M:%S", "%m/%d/%Y %H:%M", "%m/%d/%Y", "%d-%m-%Y %H:%M", "%d-%m-%Y",
               "%d%b%Y:%H:%M:%S", "%d%b%Y %H:%M:%S", "%d%b%Y %H:%M", "%d%b%Y", "%d-%b-%Y %H:%M", "%d-%b-%Y", "%d.%m.%Y %H:%M", "%d.%m.%Y")
dt_parse_datetime <- function(x, day_first = TRUE) {
  s <- trimws(as.character(x)); s[s %in% c("", ".", "NA")] <- NA; u <- unique(s[!is.na(s)]); if (!length(u)) return(rep(NA_real_, length(s)))
  p <- rep(NA_real_, length(u)); xl <- grepl("^[0-9]+(\\.[0-9]+)?$", u)            # numbers: Excel day numbers (days since 1899-12-30), also mixed with text dates
  p[xl] <- as.numeric(as.POSIXct("1899-12-30", tz = "UTC")) + as.numeric(u[xl]) * 86400
  fm <- if (day_first) DT_DT_FMT else DT_DT_FMT[c(1:8, 12:14, 9:11, 15:24)]
  old <- Sys.getlocale("LC_TIME"); on.exit(Sys.setlocale("LC_TIME", old)); suppressWarnings(Sys.setlocale("LC_TIME", "C"))   # JAN, FEB ... in English
  for (f in fm) { k <- is.na(p); if (!any(k)) break
    rx <- paste0("^", gsub("%Y", "[0-9]{4}", gsub("%[mdHMS]", "[0-9]{1,2}", gsub("%b", "[A-Za-z]{3}", gsub(".", "\\.", f, fixed = TRUE)))), "$")   # the whole value must match (R ignores the end)
    q <- as.numeric(as.POSIXct(u[k], format = f, tz = "UTC")); ok <- !is.na(q) & grepl(rx, u[k])
    p[which(k)[ok]] <- q[ok] }
  p[match(s, u)] }
dt_datetime <- function(d, date, time = "", new = "ELAPSED", by = character(0), origin = "first", unit = "h", day_first = TRUE, ref = "") {
  if (!date %in% names(d)) stop("no column ", date, call. = FALSE); if (nzchar(time) && !time %in% names(d)) stop("no column ", time, call. = FALSE)
  s <- as.character(d[[date]]); if (nzchar(time)) { tt <- trimws(as.character(d[[time]])); tt[is.na(tt) | tt %in% c(".", "")] <- "00:00"
    s <- ifelse(is.na(s) | s %in% c("", "."), NA, paste(sub("[ T].*$", "", s), tt)) }
  p <- dt_parse_datetime(s, day_first); bad <- !is.na(s) & !(s %in% c("", ".")) & is.na(p)
  if (any(bad)) stop(sprintf("%d value(s) not read as a date / time, e.g. '%s'", sum(bad), s[which(bad)[1]]), call. = FALSE)
  f <- c(h = 3600, min = 60, d = 86400, s = 1)[[unit]]
  o <- if (origin == "first") { g <- dt_grp(d, by); m <- tapply(p, g, function(v) if (all(is.na(v))) NA else min(v, na.rm = TRUE)); as.numeric(m[g]) }
       else if (origin == "fixed") { r <- dt_parse_datetime(ref, day_first); if (is.na(r)) stop("the reference date / time is not read: ", ref, call. = FALSE); r }
       else 0
  d[[new]] <- if (origin == "none") format(as.POSIXct(p, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d %H:%M:%S") else (p - o) / f
  dt_keep_units(d, d, if (origin != "none") stats::setNames(c(h = "h", min = "min", d = "d", s = "s")[[unit]], new)) }

# ---- BUILD THE DATASET OF THE MODEL from a dose dataset and an observation dataset (same subject and time scale)
#   layout "nonmem": ID TIME AMT DV EVID MDV CMT (+ ADDL II RATE ...); "rsnlme": one column per dosepoint (its amounts) and one per
#   response (its values), MDV. dose_by / obs_by: a column naming the dosepoint / response of each row (several routes, analytes);
#   otherwise dose_name / obs_name. NONMEM CMT: the value if it is a number, else cmt_map ("ORAL=1; IV=2; PARENT=2; METAB=3").
#   TAFD = time after the first dose, TAD = time after the last dose (ADDL / II counted). At the same time: the dose first (ties = "dose").
#   Other columns are kept (dose rows from the dose dataset, observation rows from the other); fill = columns carried to the
#   rows where they are missing in each subject (last value, then next: covariates on the dose rows).
dt_nlmeds <- function(dose, obs, id = "ID", time = "TIME", amt = "AMT", dv = "DV", layout = "nonmem", dose_by = "", obs_by = "",
                      dose_name = "1", obs_name = "2", cmt_map = "", addl = "", ii = "", ties = "dose", fill = character(0), tafd = TRUE, tad = TRUE) {
  for (k in c(id, time, amt, if (nzchar(dose_by)) dose_by, if (nzchar(addl)) addl, if (nzchar(ii)) ii)) if (!k %in% names(dose)) stop("the dose dataset has no column ", k, call. = FALSE)
  for (k in c(id, time, dv, if (nzchar(obs_by)) obs_by)) if (!k %in% names(obs)) stop("the observation dataset has no column ", k, call. = FALSE)
  nd <- nrow(dose); no <- nrow(obs)
  lab_d <- if (nzchar(dose_by)) as.character(dose[[dose_by]]) else rep(dose_name, nd); lab_o <- if (nzchar(obs_by)) as.character(obs[[obs_by]]) else rep(obs_name, no)
  ID <- c(as.character(dose[[id]]), as.character(obs[[id]])); TM <- c(dt_num(dose[[time]]), dt_num(obs[[time]])); EV <- rep(1:0, c(nd, no))
  if (anyNA(TM)) stop(sprintf("%d row(s) without a time", sum(is.na(TM))), call. = FALSE)
  idn <- if (dt_is_num(ID)) dt_num(ID) else ID
  o <- order(match(idn, sort(unique(idn))), TM, if (ties == "dose") -EV else EV, c(seq_len(nd), seq_len(no)), method = "radix")
  out <- data.frame(ID = idn[o], TIME = TM[o], stringsAsFactors = FALSE)
  A <- c(dt_num(dose[[amt]]), rep(NA_real_, no))[o]; Y <- c(rep(NA_real_, nd), dt_num(obs[[dv]]))[o]; E <- EV[o]; L <- c(lab_d, lab_o)[o]
  g <- match(out$ID, out$ID); st <- seq_along(g); st <- st[g]                 # first row of each subject (sorted)
  if (tafd || tad) { dtm <- ifelse(E == 1L, out$TIME, NA)
    fd <- dt_gmin(dtm, g); if (tafd) out$TAFD <- out$TIME - fd
    if (tad) { j <- ifelse(E == 1L, seq_along(E), 0L); j <- cummax(j); j[j < st] <- NA         # last dose row of the subject at or before the row
      tl <- out$TIME[j]; r <- out$TIME - tl
      if (nzchar(addl) && nzchar(ii)) { AD <- c(dt_num(dose[[addl]]), rep(NA, no))[o][j]; II <- c(dt_num(dose[[ii]]), rep(NA, no))[o][j]
        k <- !is.na(r) & !is.na(II) & II > 0 & !is.na(AD) & AD > 0; n <- pmin(floor(r[k] / II[k] + 1e-9), AD[k]); r[k] <- r[k] - n * II[k] }
      out$TAD <- r } }
  if (layout == "nonmem") {
    cm <- if (nzchar(cmt_map)) { p <- trimws(strsplit(cmt_map, "[;,]")[[1]]); p <- p[nzchar(p)]; kv <- do.call(rbind, strsplit(p, "="))
      stats::setNames(trimws(kv[, 2]), trimws(kv[, 1])) } else character(0)
    cmt <- ifelse(L %in% names(cm), cm[L], L); if (!dt_is_num(cmt)) stop(sprintf("CMT must be a number: give the CMT of %s (e.g. %s=1)", paste(unique(cmt[is.na(dt_num(cmt))]), collapse = ", "), unique(cmt[is.na(dt_num(cmt))])[1]), call. = FALSE)
    out$AMT <- A; out$DV <- Y; out$EVID <- E; out$MDV <- as.integer(E == 1L | is.na(Y)); out$CMT <- dt_num(cmt)
  } else {
    for (k in unique(lab_d)) { v <- rep(NA_real_, length(E)); w <- E == 1L & L == k; v[w] <- A[w]; out[[k]] <- v }
    for (k in unique(lab_o)) { if (k %in% names(out)) stop(sprintf("the response name %s is also a dosepoint", k), call. = FALSE)
      v <- rep(NA_real_, length(E)); w <- E == 0L & L == k; v[w] <- Y[w]; out[[k]] <- v }
    out$MDV <- as.integer(E == 1L | is.na(Y)) }
  if (nzchar(addl)) out$ADDL <- c(dt_num(dose[[addl]]), rep(NA_real_, no))[o]; if (nzchar(ii)) out$II <- c(dt_num(dose[[ii]]), rep(NA_real_, no))[o]
  used <- c(id, time, amt, dv, dose_by, obs_by, addl, ii)
  for (k in setdiff(union(names(dose), names(obs)), c(used, names(out)))) {
    a <- if (k %in% names(dose)) dose[[k]] else rep(NA, nd); b <- if (k %in% names(obs)) obs[[k]] else rep(NA, no)
    v <- if (is.numeric(a) && is.numeric(b) || is.numeric(a) && all(is.na(b)) || all(is.na(a)) && is.numeric(b)) c(dt_num(a), dt_num(b)) else c(as.character(a), as.character(b))
    out[[k]] <- v[o] }
  for (k in intersect(fill, names(out))) out[[k]] <- dt_fill_vec(out[[k]], g, "locf_nocb")
  rownames(out) <- NULL
  u <- c(dt_units(dose), dt_units(obs)); u <- u[!duplicated(names(u))]
  if (!is.na(u[time])) u[c("TIME", if (tafd) "TAFD", if (tad) "TAD")] <- u[time]
  if (layout == "nonmem") { if (!is.na(u[amt])) u["AMT"] <- u[amt]; if (!is.na(u[dv])) u["DV"] <- u[dv] }
  dt_set_units(out, u) }

# ---- CARRY VALUES within a subject (rows already in time order): last value forward (locf), next value back (nocb), both, or
#   the baseline (the first value) on every row
dt_fill_vec <- function(x, g, how) { n <- length(x); if (!n) return(x); st <- match(g, g)
  fw <- function(x) { j <- ifelse(is.na(x), 0L, seq_len(n)); j <- cummax(j); j[j < st] <- NA; x[j] }
  if (how == "baseline") { k <- !is.na(x); f <- match(g, g[k]); return(x[which(k)[f]]) }
  if (how == "locf") return(fw(x)); r <- rev(seq_len(n)); en <- n + 1L - match(rev(g), rev(g))   # last row of each subject
  bw <- function(x) { xr <- x[r]; gr <- g[r]; s2 <- match(gr, gr); j <- ifelse(is.na(xr), 0L, seq_len(n)); j <- cummax(j); j[j < s2] <- NA; xr[j][r] }
  if (how == "nocb") return(bw(x)); y <- fw(x); y[is.na(y)] <- bw(x)[is.na(y)]; y }
dt_fill <- function(d, cols, by = character(0), how = "locf_nocb", time = "") {
  if (!length(cols)) stop("choose the columns to fill", call. = FALSE); miss <- setdiff(c(cols, by, if (nzchar(time)) time), names(d)); if (length(miss)) stop("no column ", miss[1], call. = FALSE)
  o <- if (nzchar(time)) order(dt_grp(d, by), dt_num(d[[time]]), seq_len(nrow(d)), method = "radix") else seq_len(nrow(d))
  g <- dt_grp(d, by)[o]; for (k in cols) { v <- d[[k]][o]; v[v %in% c("", ".")] <- NA; d[[k]][o] <- dt_fill_vec(v, g, how) }; d }

# ---- DERIVED COVARIATES: BMI, BSA (Mosteller, DuBois), creatinine clearance (Cockcroft-Gault), eGFR (CKD-EPI 2021, without race)
#   WT kg, HT cm; SCR in mg/dL (or umol/L: scr_unit); female = the value of the SEX column that means female
dt_derive <- function(d, what, wt = "WT", ht = "HT", age = "AGE", sex = "SEX", scr = "SCR", female = "F", scr_unit = "mg/dL", new = "") {
  need <- switch(what, BMI = c(wt, ht), BSA = c(wt, ht), BSA_DUBOIS = c(wt, ht), CRCL = c(wt, age, sex, scr), EGFR = c(age, sex, scr), IBW = c(ht, sex), stop("unknown: ", what, call. = FALSE))
  lab <- c(stats::setNames("weight", wt), stats::setNames("height", ht), stats::setNames("age", age), stats::setNames("sex", sex), stats::setNames("serum creatinine", scr))
  miss <- need[!nzchar(need) | !need %in% names(d)]; if (length(miss)) stop(sprintf("%s needs a column for: %s (%s)", what, paste(unique(lab[match(need, names(lab))][!nzchar(need) | !need %in% names(d)]), collapse = ", "),
    paste(sprintf("%s: %s", unname(lab[match(need, names(lab))]), ifelse(nzchar(need), ifelse(need %in% names(d), need, paste(need, "not found")), "none chosen")), collapse = "; ")), call. = FALSE)
  W <- if (wt %in% names(d)) dt_num(d[[wt]]); H <- if (ht %in% names(d)) dt_num(d[[ht]]); A <- if (age %in% names(d)) dt_num(d[[age]])
  Fm <- if (sex %in% names(d)) toupper(trimws(as.character(d[[sex]]))) == toupper(female); S <- if (scr %in% names(d)) dt_num(d[[scr]]) / (if (scr_unit == "umol/L") 88.42 else 1)
  v <- switch(what, BMI = W / (H / 100)^2, BSA = sqrt(H * W / 3600), BSA_DUBOIS = 0.007184 * W^0.425 * H^0.725,
              CRCL = (140 - A) * W / (72 * S) * ifelse(Fm, 0.85, 1),
              EGFR = { k <- ifelse(Fm, 0.7, 0.9); a <- ifelse(Fm, -0.241, -0.302); 142 * pmin(S / k, 1)^a * pmax(S / k, 1)^-1.2 * 0.9938^A * ifelse(Fm, 1.012, 1) },
              IBW = ifelse(Fm, 45.5, 50) + 2.3 * (H / 2.54 - 60))
  nm <- if (nzchar(new)) new else what; d[[nm]] <- v
  dt_keep_units(d, d, stats::setNames(c(BMI = "kg/m2", BSA = "m2", BSA_DUBOIS = "m2", CRCL = "mL/min", EGFR = "mL/min/1.73m2", IBW = "kg")[[what]], nm)) }

# ---- RECODE through a lookup table (from -> to), or CUT a number into classes
dt_recode <- function(d, col, from, to, new = "", other = "keep", num = TRUE) {
  if (!col %in% names(d)) stop("no column ", col, call. = FALSE); if (length(from) != length(to)) stop("the lookup table needs as many 'to' as 'from'", call. = FALSE)
  x <- trimws(as.character(d[[col]])); m <- match(x, trimws(as.character(from))); v <- as.character(to)[m]
  if (other == "keep") v[is.na(m)] <- x[is.na(m)] else if (other != "missing") v[is.na(m) & !is.na(x)] <- other
  nm <- if (nzchar(new)) new else col; d[[nm]] <- if (num && dt_is_num(v)) dt_num(v) else v; d }
dt_bin <- function(d, col, breaks, labels = character(0), new = "", right = FALSE) {
  if (!col %in% names(d)) stop("no column ", col, call. = FALSE); b <- sort(unique(c(-Inf, dt_num(breaks), Inf))); if (anyNA(b)) stop("the limits must be numbers", call. = FALSE)
  if (length(labels) && length(labels) != length(b) - 1L) stop(sprintf("%d limits give %d classes: give %d labels (or none)", length(b) - 2L, length(b) - 1L, length(b) - 1L), call. = FALSE)
  k <- findInterval(dt_num(d[[col]]), b, left.open = right, rightmost.closed = FALSE)
  nm <- if (nzchar(new)) new else paste0(col, "_CLASS"); d[[nm]] <- if (length(labels)) { l <- as.character(labels)[k]; if (dt_is_num(l)) dt_num(l) else l } else k; d }

# ---- EXCLUSIONS with a reason: the rows that match are flagged (kept) or removed; reasons add up ("; ")
dt_exclude <- function(d, cond, reason, action = "flag", flag = "EXCL", rcol = "EXCL_REASON") {
  if (!nzchar(trimws(reason))) stop("give the reason of the exclusion", call. = FALSE)
  w <- dt_eval(d, cond, "condition"); w <- !is.na(w) & as.logical(w)
  if (action == "remove") { r <- d[!w, , drop = FALSE]; rownames(r) <- NULL; return(dt_keep_units(r, d)) }
  f <- if (flag %in% names(d)) dt_num(d[[flag]]) else rep(0, nrow(d)); f[is.na(f)] <- 0; f[w] <- 1; d[[flag]] <- f
  r <- if (rcol %in% names(d)) as.character(d[[rcol]]) else rep(NA_character_, nrow(d)); r[w] <- ifelse(is.na(r[w]) | !nzchar(r[w]), reason, paste(r[w], reason, sep = "; ")); d[[rcol]] <- r; d }
# ---- REMOVE DUPLICATES: rows equal on the chosen columns (all columns: blank); the first is kept
dt_distinct <- function(d, cols = character(0)) { k <- if (length(cols)) cols else names(d); miss <- setdiff(k, names(d)); if (length(miss)) stop("no column ", miss[1], call. = FALSE)
  r <- d[!dt_dupl(d, k), , drop = FALSE]; rownames(r) <- NULL; dt_keep_units(r, d) }

# ---- DATA CHECKS: one row per finding (CHECK, LEVEL, ID, ROW, COLUMN, VALUE, MESSAGE); at most `most` rows per check
#   ranges: allowed values, as text "WT 40 150; AGE 18 90" (column, lowest, highest)
dt_checks <- function(d, id = "", time = "", dv = "", evid = "", amt = "", ranges = "", most = 200L) {
  lo <- list(); for (p in trimws(strsplit(ranges %dt_or% "", ";")[[1]])) { if (!nzchar(p)) next; w <- strsplit(p, "[[:space:]]+")[[1]]
    if (length(w) != 3L || anyNA(suppressWarnings(as.numeric(w[2:3])))) stop("a range is: column lowest highest (e.g. WT 40 150), not: ", p, call. = FALSE)
    if (!w[1] %in% names(d)) stop("no column ", w[1], call. = FALSE); lo[[w[1]]] <- as.numeric(w[2:3]) }
  R <- list(); n <- nrow(d); add <- function(check, level, rows, col, msg) { if (!length(rows)) return(); tot <- length(rows); rows <- utils::head(rows, most)
    R[[length(R) + 1L]] <<- data.frame(CHECK = check, LEVEL = level, ID = if (nzchar(id)) as.character(d[[id]][rows]) else NA, ROW = rows, COLUMN = col,
      VALUE = if (nzchar(col) && col %in% names(d)) as.character(d[[col]][rows]) else NA, MESSAGE = if (tot > most) sprintf("%s (%d rows; the first %d shown)", msg, tot, most) else msg, stringsAsFactors = FALSE) }
  for (k in c(id, time, dv, evid, amt)) if (nzchar(k) && !k %in% names(d)) stop("no column ", k, call. = FALSE)
  g <- if (nzchar(id)) dt_grp(d, id) else rep(1L, n)
  dup <- which(dt_dupl(d)); add("duplicate row", "warning", dup, "", "the same as an earlier row (all columns)")
  txt_na <- function(x) if (is.numeric(x)) is.na(x) else is.na(x) | trimws(as.character(x)) %in% c("", ".")       # numbers: no text test (fast)
  for (k in intersect(c(id, time), names(d))) { m <- which(txt_na(d[[k]])); if (length(m) && length(m) < n) add("missing value", "error", m, k, "no value in a key column") }
  if (nzchar(time)) { t <- dt_num(d[[time]])
    if (!is.numeric(d[[time]])) add("time not a number", "error", which(is.na(t) & !txt_na(d[[time]])), time, "the time is not a number")
    add("negative time", "warning", which(!is.na(t) & t < 0), time, "time below 0 (before the first dose?)")
    if (n > 1L) { b <- which(g[-1] == g[-n] & !is.na(t[-1]) & !is.na(t[-n]) & t[-1] < t[-n]) + 1L; add("time order", "error", b, time, "time decreases within the subject: sort by subject and time") }
    if (nzchar(id) && n > 1L) { back <- which(c(FALSE, g[-1] != g[-n]) & duplicated(g)); add("subject split", "warning", back, id, "this subject appears again after other subjects") } }
  if (nzchar(dv)) { y <- dt_num(d[[dv]]); txt <- if (is.numeric(d[[dv]])) integer(0) else which(is.na(y) & !txt_na(d[[dv]]))
    add("response not a number", "warning", txt, dv, "text in the response (BQL? use the BQL tool)"); add("negative response", "warning", which(!is.na(y) & y < 0), dv, "a response below 0") }
  ev <- if (nzchar(evid)) dt_num(d[[evid]]) else if (nzchar(amt)) ifelse(!is.na(dt_num(d[[amt]])) & dt_num(d[[amt]]) > 0, 1, 0) else NULL
  if (!is.null(ev) && nzchar(id)) { nd <- tabulate(g[ev %in% c(1, 4)], max(g)); ny <- if (nzchar(dv)) tabulate(g[ev %in% 0 & !is.na(dt_num(d[[dv]]))], max(g)) else NULL
    f <- !duplicated(g); add("no dose", "error", which(f & nd[g] == 0), id, "a subject without any dose")
    if (!is.null(ny)) add("no observation", "warning", which(f & ny[g] == 0), id, "a subject without any observation")
    if (nzchar(time)) { t <- dt_num(d[[time]]); fd <- dt_gmin(ifelse(ev %in% c(1, 4), t, NA), g)
      add("observation before the first dose", "info", which(ev %in% 0 & !is.na(t) & !is.na(fd) & t < fd), time, "an observation before the first dose (pre-dose sample?)") } }
  for (k in names(lo)) if (k %in% names(d)) { v <- dt_num(d[[k]]); r <- lo[[k]]; add("out of range", "warning", which(!is.na(v) & (v < r[1] | v > r[2])), k, sprintf("outside %g - %g", r[1], r[2])) }
  if (nzchar(id)) for (k in setdiff(names(d), c(id, time, dv, evid, amt))) { x <- d[[k]]; if (!length(x)) next
    nu <- dt_gndist(x, g); if (all(nu <= 1)) next
    if (mean(nu > 1) < 0.2) add("value changes in a subject", "info", which(!duplicated(g) & nu[g] > 1), k, "a covariate with several values in this subject (time-varying, or an error?)") }
  if (!length(R)) return(data.frame(CHECK = "no problem found", LEVEL = "info", ID = NA, ROW = NA, COLUMN = "", VALUE = NA, MESSAGE = sprintf("%d rows checked", n), stringsAsFactors = FALSE))
  r <- do.call(rbind, R); r[order(match(r$LEVEL, c("error", "warning", "info")), r$ROW), , drop = FALSE] -> r; rownames(r) <- NULL; r }

# ---- RECIPE: sources (name -> file) + steps; dt_run gives every dataset and a log line per step
DT_STEP_FUN <- c(filter = "dt_filter", transform = "dt_transform", props = "dt_props", append = "dt_append", join = "dt_join", merge = "dt_merge", bql = "dt_bql",
                 stack = "dt_stack", pivot = "dt_pivot", split = "dt_split", enumerate = "dt_enumerate", rank = "dt_rank", cross = "dt_cross", stats = "dt_stats",
                 table = "dt_table", ratios = "dt_ratios", datetime = "dt_datetime", nlmeds = "dt_nlmeds", fill = "dt_fill", derive = "dt_derive", recode = "dt_recode",
                 bin = "dt_bin", exclude = "dt_exclude", distinct = "dt_distinct", checks = "dt_checks")
dt_step_call <- function(st, D) { a <- st$args
  switch(st$op, append = dt_append(D[st$inputs], source = a$source %dt_or% ""), cross = dt_cross(D[[st$inputs[1]]], D[[st$inputs[2]]]), nlmeds = do.call(dt_nlmeds, c(list(D[[st$inputs[1]]], D[[st$inputs[2]]]), a)),
         join = dt_join(D[[st$inputs[1]]], D[[st$inputs[2]]], a$key_a, a$key_b, a$how %dt_or% "left", a$cols_b %dt_or% character(0)),
         merge = dt_merge(D[[st$inputs[1]]], D[[st$inputs[2]]], a$key_a, a$key_b, a$cols_a %dt_or% character(0), a$cols_b %dt_or% character(0), isTRUE(a$carry)),
         do.call(DT_STEP_FUN[[st$op]], c(list(D[[st$inputs[1]]]), a))) }
dt_run <- function(recipe, read = dt_read, memo = NULL) {
  K <- list(); used <- character(0); on.exit(if (!is.null(memo)) rm(list = setdiff(ls(memo, all.names = TRUE), used), envir = memo))   # memory: only the results of the current steps are kept
  hk <- function(x) unname(tools::md5sum(bytes = serialize(x, NULL)))
  D <- list(); log <- character(0)
  for (s in recipe$sources) { D[[s$name]] <- dt_set_units(read(s$path), unlist(s$units %dt_or% list())); K[[s$name]] <- hk(list(s, file.mtime(s$path), file.size(s$path))); log <- c(log, sprintf("%s: read %s (%d rows, %d columns)", s$name, basename(s$path), nrow(D[[s$name]]), ncol(D[[s$name]]))) }
  for (st in recipe$steps) { miss <- setdiff(st$inputs, names(D)); if (length(miss)) stop(sprintf("step %s: no dataset %s", st$out, miss[1]), call. = FALSE)
    key <- hk(list(st$op, st$args, K[st$inputs])); used <- c(used, key); x <- if (!is.null(memo)) memo[[key]]
    if (is.null(x)) { x <- tryCatch(dt_step_call(st, D), error = function(e) stop(sprintf("step %s (%s): %s", st$out, st$op, conditionMessage(e)), call. = FALSE)); if (!is.null(memo)) memo[[key]] <- x }
    if (!is.data.frame(x)) for (k in names(x)) K[[paste0(st$out, "_", k)]] <- hk(list(key, k)) else K[[st$out]] <- key
    if (!is.data.frame(x)) { for (k in names(x)) D[[paste0(st$out, "_", k)]] <- x[[k]]   # split: one dataset per value
      log <- c(log, sprintf("%s = split(%s): %d datasets %s", st$out, st$inputs[1], length(x), paste(paste0(st$out, "_", names(x)), collapse = ", "))); next }
    D[[st$out]] <- x
    log <- c(log, sprintf("%s = %s(%s): %d rows, %d columns", st$out, st$op, paste(st$inputs, collapse = ", "), nrow(D[[st$out]]), ncol(D[[st$out]]))) }
  list(data = D, log = log) }
`%dt_or%` <- function(a, b) if (is.null(a) || (length(a) == 1L && is.na(a))) b else a
#<<< DT CORE

# the R script of a recipe: the functions above, then the same steps one by one, then the datasets written
dt_script <- function(recipe, core_file, out_dir = ".") {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); a <- grep("^#>>> DT CORE", L); b <- grep("^#<<< DT CORE", L); core <- L[(a + 1L):(b - 1L)]
  q <- function(x) if (is.data.frame(x)) sprintf("data.frame(%s, stringsAsFactors = FALSE)", paste(sprintf("%s = %s", names(x), vapply(x, function(v) q(unname(v)), "")), collapse = ", "))
                   else paste(deparse(x, width.cutoff = 500L, control = c("keepNA", "niceNames")), collapse = " ")
  st <- unlist(lapply(recipe$steps, function(s) {
    call <- switch(s$op, cross = sprintf("dt_cross(%s, %s)", s$inputs[1], s$inputs[2]),
      nlmeds = sprintf("dt_nlmeds(%s, %s%s)", s$inputs[1], s$inputs[2], paste0(vapply(names(s$args), function(k) sprintf(", %s = %s", k, q(s$args[[k]])), ""), collapse = "")), append = sprintf("dt_append(list(%s), source = %s)", paste(sprintf("%s = %s", s$inputs, s$inputs), collapse = ", "), q(s$args$source %dt_or% "")),
      join = sprintf("dt_join(%s, %s, %s, %s, %s, %s)", s$inputs[1], s$inputs[2], q(s$args$key_a), q(s$args$key_b), q(s$args$how %dt_or% "left"), q(s$args$cols_b %dt_or% character(0))),
      merge = sprintf("dt_merge(%s, %s, %s, %s, %s, %s, %s)", s$inputs[1], s$inputs[2], q(s$args$key_a), q(s$args$key_b), q(s$args$cols_a %dt_or% character(0)), q(s$args$cols_b %dt_or% character(0)), q(isTRUE(s$args$carry))),
      sprintf("%s(%s%s)", DT_STEP_FUN[[s$op]], s$inputs[1], paste0(vapply(names(s$args), function(k) sprintf(", %s = %s", k, q(s$args[[k]])), ""), collapse = "")))
    if (s$op == "split") return(c(sprintf("# %s", s$note %dt_or% s$op), sprintf("parts <- %s", call),
      sprintf("for (k in names(parts)) { assign(paste0(%s, '_', k), parts[[k]]); cat(sprintf('%%-14s %%6d rows %%3d columns\\n', paste0(%s, '_', k), nrow(parts[[k]]), ncol(parts[[k]]))) }", q(s$out), q(s$out)), ""))
    c(sprintf("# %s", s$note %dt_or% s$op), sprintf("%s <- %s", s$out, call),
      sprintf("cat(sprintf('%%-14s %%6d rows %%3d columns\\n', %s, nrow(%s), ncol(%s)))", q(s$out), s$out, s$out), "") }))
  src <- unlist(lapply(recipe$sources, function(s) c(sprintf("%s <- dt_read(%s)   # the file used when the recipe was saved", s$name, q(s$path)),
    if (length(s$units)) sprintf("%s <- dt_set_units(%s, %s)", s$name, s$name, q(unlist(s$units)))))); ns <- Filter(function(s) s$op != "split", recipe$steps); last <- if (length(ns)) ns[[length(ns)]]$out else recipe$sources[[1]]$name
  c("# ============================================================================",
    sprintf("# Data preparation: recipe %s, written by the PK workflow app (tab 11 Data tools) on %s", recipe$name %dt_or% "", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R (Source): it reads the files, does the same steps as the app, and writes the result.",
    "# The functions are those of the app, word for word (data_tools.R). To check: compare the result with the one of the app.",
    "# ============================================================================", "", core, "", "# ---- the source files", src, "",
    "# ---- the steps, in order", st,
    sprintf("dt_write(%s, file.path(%s, %s))", last, q(out_dir), q(paste0(recipe$name %dt_or% "recipe", "_", last, ".csv"))), sprintf("cat('Written: %s\\n')", paste0(recipe$name %dt_or% "recipe", "_", last, ".csv"))) }
dt_save <- function(recipe, dir) { dir.create(dir, recursive = TRUE, showWarnings = FALSE); f <- file.path(dir, paste0(recipe$name, ".json"))
  writeLines(jsonlite::toJSON(recipe, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "string"), f, useBytes = TRUE); f }
dt_load <- function(f) { r <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  fix <- function(x) if (is.list(x) && !is.null(names(x)) && !length(setdiff(names(x), c("action", "col", "op", "value", "repl")))) x else x
  for (i in seq_along(r$steps)) { a <- r$steps[[i]]$args; r$steps[[i]]$inputs <- unlist(r$steps[[i]]$inputs)
    for (k in names(a)) { v <- a[[k]]
      if (k %in% c("rules", "cols") && is.list(v) && (!length(v) || all(vapply(v, is.list, TRUE))) && !identical(r$steps[[i]]$op, "stack")) a[[k]] <- if (length(v)) do.call(rbind, lapply(v, function(z) as.data.frame(lapply(z, function(q) q %dt_or% ""), stringsAsFactors = FALSE))) else NULL
      else if (is.list(v)) a[[k]] <- unlist(v) %dt_or% character(0) }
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
DT_OPS_LAB <- list("Phoenix data tools" = DT_OPS_LAB, "Data management: raw files -> the dataset of the model (most used first)" = c(
  "Build the dataset of the model: doses + observations -> NONMEM / RsNLME (EVID, MDV, CMT, TAFD, TAD)" = "nlmeds",
  "Data checks: duplicates, missing keys, time order, no dose, out of range ... (a report)" = "checks",
  "Exclusions: flag the rows with a reason (or remove them)" = "exclude", "Remove duplicates" = "distinct",
  "Dates and clock times -> elapsed time (h, min, days)" = "datetime", "Covariates: carry the values in a subject (last / next / baseline)" = "fill",
  "Derived covariates: BMI, BSA, creatinine clearance, eGFR, ideal weight" = "derive", "Recode: values through a lookup table (e.g. M = 0, F = 1)" = "recode",
  "Classes: cut a number into classes (e.g. weight < 50, 50-80, >= 80)" = "bin"))

# ---- the define file of a dataset (<dataset>_define.csv next to it: name, description, units; written by step 2 or by the user)
dt_define_file <- function(path) paste0(sub("\\.[^.\\/]*$", "", path), "_define.csv")
dt_define_read <- function(path) { if (!file.exists(path)) return(NULL)
  d <- tryCatch(dt_read(path), error = function(e) NULL); if (is.null(d) || ncol(d) < 2L || !nrow(d)) return(NULL)
  g <- function(i) { v <- if (i <= ncol(d)) as.character(d[[i]]) else rep("", nrow(d)); v[is.na(v)] <- ""; b <- !validUTF8(v); v[b] <- iconv(v[b], "latin1", "UTF-8"); trimws(v) }
  r <- data.frame(name = sub("^#", "", g(1L)), description = g(2L), units = g(3L), stringsAsFactors = FALSE); r[nzchar(r$name) & !duplicated(r$name), , drop = FALSE] }
dt_define_write <- function(def, path) { l <- c("name,description,units", apply(def[c("name", "description", "units")], 1, function(v) paste0("\"", gsub("\"", "\"\"", v), "\"", collapse = ",")))
  con <- file(path, "wb"); on.exit(close(con)); writeLines(enc2utf8(l), con, sep = "\r\n", useBytes = TRUE); invisible(path) }
# dose units against concentration units (the functions of step 2, same code): a warning only when they do not match
dt_unit_check <- function(dose, conc) {
  m <- c(kg = 1e3, g = 1, mg = 1e-3, ug = 1e-6, mcg = 1e-6, ng = 1e-9, pg = 1e-12, mol = 1, mmol = 1e-3, umol = 1e-6, nmol = 1e-9, pmol = 1e-12)
  v <- c(l = 1, dl = 0.1, ml = 1e-3, ul = 1e-6); cl <- function(u) gsub("\\s", "", gsub("\u00b5|\u03bc", "u", tolower(u)))
  a <- cl(dose); perkg <- grepl("/kg$", a); a <- sub("/kg$", "", a); b <- strsplit(cl(conc), "/", fixed = TRUE)[[1]]
  if (length(b) == 1L && b %in% c("nm", "um", "mm", "pm")) b <- c(paste0(substr(b, 1, 1), "mol"), "l")
  if (length(b) != 2L || !a %in% names(m) || !b[1] %in% names(m) || !b[2] %in% names(v)) return(NULL)
  if (grepl("mol", a) != grepl("mol", b[1])) return(list(ok = FALSE, text = sprintf("the dose is in %s and the concentration in %s: one is in moles, the other in grams. They can be converted with the molecular weight (Data tools, Properties, Convert).", dose, conc)))
  k <- unname(m[a] / (m[b[1]] / v[b[2]])); kg <- if (perkg) " per kg" else ""
  if (abs(k - 1) < 1e-9) return(list(ok = TRUE, text = sprintf("the units agree: dose in %s and concentration in %s give a volume in L%s.", dose, conc, kg)))
  list(ok = FALSE, text = sprintf("the dose is in %s and the concentration in %s, so the volume would be in units of %s L%s, not in L. To have L, the concentration can be converted to %s/L (Data tools, Properties, Convert).", dose, conc, format(k, scientific = FALSE, big.mark = ""), kg, a))
}
dt_pk_cols <- function(n, desc = rep("", length(n))) { x <- grepl("_NM$|_Rate$|_Duration$", n); dose <- grepl("^(AMT|Aa|A1)", n) & !x
  list(dose = n[dose], conc = n[!x & !dose & (toupper(n) %in% c("DV", "COBS", "C1OBS", "CONC", "CP") | grepl("concentration", desc, ignore.case = TRUE))]) }
dt_unit_warn <- function(doses, concs) { z <- list(); for (a in unique(doses[nzchar(doses)])) for (b in unique(concs[nzchar(concs)])) z[[length(z) + 1L]] <- dt_unit_check(a, b)
  unlist(lapply(z, function(k) if (!is.null(k) && !k$ok) k$text)) }
# a source of a recipe with the units and descriptions of its define file
dt_source <- function(name, path, def = dt_define_read(dt_define_file(path))) { s <- list(name = name, path = normalizePath(path, winslash = "/")); if (is.null(def)) return(s)
  cn <- names(dt_read(path)); def <- def[def$name %in% cn, , drop = FALSE]; u <- def[nzchar(def$units), ]; x <- def[nzchar(def$description), ]
  if (nrow(u)) s$units <- as.list(stats::setNames(u$units, u$name)); if (nrow(x)) s$desc <- as.list(stats::setNames(x$description, x$name)); s }
# old name -> new name of the columns renamed by the Properties steps of a recipe
dt_renamed <- function(recipe) { r <- character(0); for (s in recipe$steps) if (identical(s$op, "props") && is.data.frame(s$args$cols)) { C <- s$args$cols; k <- nzchar(C$new) & C$new != C$col
    for (i in which(k)) { h <- r == C$col[i]; if (any(h)) r[h] <- C$new[i] else r[C$col[i]] <- C$new[i] } }; r }
# descriptions of the columns of the datasets of a recipe (those of the sources, also under the new names)
dt_descriptions <- function(recipe) { d <- character(0); for (s in recipe$sources) { x <- unlist(s$desc); d <- c(d, x[setdiff(names(x), names(d))]) }
  r <- dt_renamed(recipe); r <- r[names(r) %in% names(d)]; if (length(r)) d <- c(d, stats::setNames(d[names(r)], r)); d[!duplicated(names(d))] }
# THE ORIGINAL IS KEPT: a copy of the RsNLME dataset (+ its define file) in <folder>/original/, never written again. The same content
# is not copied twice; another content under the same name gets the next number. Returns the path of the copy.
dt_keep_original <- function(path, folder, define = "") { od <- file.path(folder, "original"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  st <- tools::file_path_sans_ext(basename(path)); md <- unname(tools::md5sum(path)); i <- 1L
  repeat { f <- file.path(od, paste0(st, "_original", if (i > 1L) paste0("_", i), ".csv")); if (!file.exists(f)) break
    if (identical(unname(tools::md5sum(f)), md)) break; i <- i + 1L }
  if (!file.exists(f) && !(file.copy(path, f) && identical(unname(tools::md5sum(f)), md))) stop("the original dataset could not be copied to ", od, call. = FALSE)
  if (!nzchar(define) || !file.exists(define)) define <- dt_define_file(path)
  if (file.exists(define)) file.copy(define, dt_define_file(f), overwrite = TRUE)          # (a description corrected later is taken)
  normalizePath(f, winslash = "/") }
# writes the changed dataset as a NEW file <name>_changed[_n].csv in out_dir, with its define file, its mapping (step 3 proposes it) and one
# line in dataset_changes.csv (when, original and changed file with their md5 and size, the steps, the R script)
dt_finish <- function(recipe, D, ds, ho, out_dir, folder, steps_txt = "") { d <- D[[ds]]; if (!is.data.frame(d) || !nrow(d)) stop("the dataset is empty", call. = FALSE)
  if (!identical(unname(tools::md5sum(ho$original)), ho$md5)) stop("the original dataset was changed on the disk since it was kept: ", ho$original, call. = FALSE)
  st <- tools::file_path_sans_ext(basename(ho$path)); st <- sub("_changed(_[0-9]+)?$", "", st); i <- 1L
  repeat { f <- file.path(out_dir, paste0(st, "_changed", if (i > 1L) paste0("_", i), ".csv")); if (!file.exists(f)) break; i <- i + 1L }
  u <- dt_units(d); ds0 <- dt_descriptions(recipe); mp <- ho$mapping; ren <- dt_renamed(recipe); nn <- function(k) { if (!length(k) || is.null(k)) return(k); if (k %in% names(d)) k else if (k %in% names(ren)) unname(ren[k]) else k }
  dt_write(dt_set_units(d, character(0)), f)
  def <- data.frame(name = names(d), description = unname(ifelse(names(d) %in% names(ds0), ds0[names(d)], "Made in the Data tools")), units = unname(ifelse(names(d) %in% names(u), u[names(d)], "")), stringsAsFactors = FALSE)
  dt_define_write(def, dt_define_file(f))
  has <- function(k) length(k) == 1L && k %in% names(d); g <- function(x) intersect(x, names(d))[1]
  id <- nn(mp$id_col); if (!has(id)) id <- g(c("ID", "USUBJID", "SUBJ")); tm <- nn(mp$time_col); if (!has(tm)) tm <- g(c("TIME", "TAFD")); mv <- nn(mp$mdv_col); if (!has(mv)) mv <- g("MDV")
  dos <- lapply(mp$dosing, function(z) { for (k in c("dosepoint", "rate_col", "dur_col")) if (length(z[[k]]) && nzchar(z[[k]])) z[[k]] <- nn(z[[k]]); z }); dos <- Filter(function(z) has(z$dosepoint), dos)
  rsp <- lapply(mp$responses, function(z) { z$name <- nn(z$name); z }); rsp <- Filter(function(z) has(z$name), rsp)
  lost <- setdiff(c(vapply(mp$dosing, `[[`, "", "dosepoint"), vapply(mp$responses, `[[`, "", "name")), c(vapply(dos, `[[`, "", "dosepoint"), vapply(rsp, `[[`, "", "name"), names(ren)))
  saveRDS(list(created = format(Sys.time()), start_type = "changed in the Data tools", input_file = ho$original, output_file = normalizePath(f, winslash = "/"), define = def,
               id_col = if (is.na(id)) NULL else id, time_col = if (is.na(tm)) NULL else tm, mdv_col = if (is.na(mv)) NULL else mv, dosing = dos, responses = rsp),
          paste0(tools::file_path_sans_ext(f), "_mapping.rds"))
  o <- dt_read(ho$original); lg <- file.path(folder, "dataset_changes.csv")
  L <- data.frame(when = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), original_file = ho$original, original_md5 = ho$md5, original_rows = nrow(o), original_columns = ncol(o),
                  changed_file = normalizePath(f, winslash = "/"), changed_md5 = unname(tools::md5sum(f)), changed_rows = nrow(d), changed_columns = ncol(d),
                  steps = paste(steps_txt, collapse = " | "), r_script = file.path(folder, paste0(recipe$name, ".R")), stringsAsFactors = FALSE)
  utils::write.table(L, lg, sep = ",", row.names = FALSE, col.names = !file.exists(lg), append = file.exists(lg), qmethod = "double")
  list(file = normalizePath(f, winslash = "/"), log = lg, lost = lost, rows = c(nrow(o), nrow(d)), cols = c(ncol(o), ncol(d))) }

# =============================================================================
# SNAPSHOTS AND THE FINAL DATASET (tabs 2, 11 and the top bar)
# dt_new: what is new in a dataset compared with the one before. fd_*: the dataset the user declared final ("to use for fitting or
# simulating"), kept in <project>/final_dataset.json; tabs 3, 4, 7 and 12 use it without asking again.
# =============================================================================
dt_facts <- function(d) { id <- intersect(c("ID", "USUBJID", "SUBJ", "SUBJECT"), names(d))[1]
  list(rows = nrow(d), cols = ncol(d), subjects = if (is.na(id)) NA_integer_ else length(unique(d[[id]][!is.na(d[[id]])]))) }
dt_facts_txt <- function(d) { f <- dt_facts(d); paste0(f$rows, " rows, ", f$cols, " columns", if (!is.na(f$subjects)) paste0(", ", f$subjects, " subjects")) }
# old -> new. ren: old name -> new name (columns renamed by the step). Returns text (one line per kind of change), added and changed (columns)
dt_new <- function(old, new, ren = character(0)) { ren <- ren[names(ren) %in% names(old) & ren %in% names(new) & !names(ren) %in% names(new) & !ren %in% names(old)]
  uo <- dt_units(old); un <- dt_units(new); o2 <- old; i <- match(names(ren), names(o2)); if (length(i)) names(o2)[i] <- unname(ren)
  if (length(uo)) { j <- names(uo) %in% names(ren); names(uo)[j] <- ren[names(uo)[j]] }
  add <- setdiff(names(new), names(o2)); gone <- setdiff(names(o2), names(new)); com <- intersect(names(new), names(o2)); tx <- character(0); lst <- function(x) if (length(x) > 12) paste0(paste(x[1:12], collapse = ", "), " ... (", length(x), ")") else paste(x, collapse = ", ")
  fo <- dt_facts(old); fn <- dt_facts(new); dr <- fn$rows - fo$rows
  if (dr != 0) tx <- c(tx, sprintf("%d rows %s (%d -> %d)", abs(dr), if (dr > 0) "more" else "fewer", fo$rows, fn$rows))
  if (!is.na(fo$subjects) && !is.na(fn$subjects) && fo$subjects != fn$subjects) tx <- c(tx, sprintf("%d subjects %s (%d -> %d)", abs(fn$subjects - fo$subjects), if (fn$subjects > fo$subjects) "more" else "fewer", fo$subjects, fn$subjects))
  if (length(add)) tx <- c(tx, paste("new columns:", lst(add))); if (length(gone)) tx <- c(tx, paste("columns removed:", lst(gone)))
  if (length(ren)) tx <- c(tx, paste("renamed:", lst(paste(names(ren), "->", ren))))
  # the values: the rows are compared one by one when they can be matched (same number of rows, or a row number kept by step 2)
  ix <- if (dr == 0) seq_len(nrow(new)) else if (all(c("ORIG_ROW") %in% com) && !anyDuplicated(o2$ORIG_ROW) && !anyDuplicated(new$ORIG_ROW)) match(new$ORIG_ROW, o2$ORIG_ROW) else NULL
  key <- intersect(c("ID", "TIME", "TAFD"), com); sorted <- FALSE; chg <- character(0); same <- function(a, b) { x <- if (is.numeric(a) && is.numeric(b)) abs(a - b) <= 1e-9 * pmax(abs(a), abs(b)) else as.character(a) == as.character(b); (is.na(a) & is.na(b)) | (!is.na(x) & x) }
  if (!is.null(ix) && nrow(new) && !anyNA(ix)) {
    n <- vapply(com, function(k) sum(!same(o2[[k]][ix], new[[k]])), 0L)
    if (dr == 0 && length(key) && any(n[key] > 0)) { oo <- do.call(order, unname(as.list(o2[key]))); on <- do.call(order, unname(as.list(new[key])))      # the rows were only sorted?
      n2 <- vapply(com, function(k) sum(!same(o2[[k]][oo], new[[k]][on])), 0L); if (sum(n2) < sum(n)) { n <- n2; sorted <- TRUE } }
    chg <- com[n > 0]; if (sorted) tx <- c(tx, "the rows are in another order"); if (length(chg)) tx <- c(tx, paste("values changed:", lst(sprintf("%s (%d rows)", chg, n[chg])))) }
  g <- function(u, k) { v <- unname(u[k]); ifelse(is.na(v), "", v) }; k <- com[g(uo, com) != g(un, com)]
  if (length(k)) tx <- c(tx, paste("units:", lst(sprintf("%s %s -> %s", k, ifelse(nzchar(g(uo, k)), g(uo, k), "(none)"), ifelse(nzchar(g(un, k)), g(un, k), "(none)")))))
  list(text = if (length(tx)) tx else "no difference", added = add, changed = unique(c(chg, unname(ren), k))) }
# the table of a snapshot: units in the headers; new columns green, changed columns yellow
dt_snap_table <- function(d, new = NULL, n = 15) { u <- dt_units(d); nm <- names(d); for (k in nm) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 6)
  names(d) <- ifelse(nm %in% names(u), sprintf("%s (%s)", nm, u[nm]), nm); w <- DT::datatable(d, rownames = FALSE, filter = "top", options = list(pageLength = n, scrollX = TRUE))
  a <- which(nm %in% new$added); b <- which(nm %in% new$changed); if (length(a)) w <- DT::formatStyle(w, a, backgroundColor = "#e3f5e6"); if (length(b)) w <- DT::formatStyle(w, b, backgroundColor = "#fff6d6"); w }
dt_news_ui <- function(z, before) div(class = "alert alert-success py-2 px-3 small mb-2", tags$b(paste0("What is new compared with ", before, ":")), tags$ul(class = "mb-0", lapply(z$text, tags$li)),
  if (length(z$added) || length(z$changed)) div(class = "text-muted", "In the table: new columns in green, changed columns in yellow."))
# a dataset with the units of its define file (for the display)
dt_read_u <- function(p) { d <- dt_read(p); f <- tryCatch(dt_define_read(dt_define_file(p)), error = function(e) NULL); if (is.null(f)) d else dt_set_units(d, stats::setNames(f$units, f$name)) }

fd_file <- function(home) file.path(home, "final_dataset.json")
fd_get <- function(home) { if (!length(home) || !nzchar(home) || !file.exists(fd_file(home))) return(NULL)
  f <- tryCatch(jsonlite::fromJSON(fd_file(home), simplifyVector = TRUE), error = function(e) NULL); if (is.null(f$path)) return(NULL)
  f$missing <- !file.exists(f$path); f$changed <- !f$missing && !identical(unname(tools::md5sum(f$path)), f$md5); f }
fd_set <- function(home, path) { if (!file.exists(path)) stop("no file ", path, call. = FALSE); d <- dt_read(path); if (!nrow(d)) stop("the dataset is empty", call. = FALSE); x <- dt_facts(d); path <- normalizePath(path, winslash = "/")
  old <- fd_get(home); f <- list(path = path, md5 = unname(tools::md5sum(path)), rows = x$rows, columns = x$cols, subjects = x$subjects, chosen = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  dir.create(home, recursive = TRUE, showWarnings = FALSE); jsonlite::write_json(f, fd_file(home), auto_unbox = TRUE, pretty = TRUE, na = "null")
  lg <- file.path(home, "final_dataset_history.csv"); utils::write.table(data.frame(when = f$chosen, dataset = path, md5 = f$md5, rows = x$rows, columns = x$cols, replaces = old$path %dt_or% ""), lg, sep = ",", row.names = FALSE, col.names = !file.exists(lg), append = file.exists(lg), qmethod = "double")
  fd_get(home) }
fd_clear <- function(home) { f <- fd_file(home); if (file.exists(f)) unlink(f); NULL }
fd_same <- function(a, b) length(a) == 1L && length(b) == 1L && identical(tolower(normalizePath(a, winslash = "/", mustWork = FALSE)), tolower(normalizePath(b, winslash = "/", mustWork = FALSE)))

# the columns of a dataset, NONMEM (AMT, DV) or RsNLME (Aa, A1, CObs) names. The dose column is one with amounts on the DOSE records only:
# a column like DOSE (the dose group, repeated on every row) is never taken. doses: all the dose columns found (several = several routes)
fd_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
fd_cols <- function(d) { nm <- names(d); f <- function(...) { for (p in c(...)) { x <- nm[grepl(p, nm, ignore.case = TRUE)]; if (length(x)) return(x[1]) }; NA_character_ }
  g <- list(id = f("^(id|subj|subject|usubjid)$"), time = f("^time$", "^(tafd|tad)$"), dv = f("^dv$", "^cobs$", "^conc$", "^(cpobs|cp|c)$", "^c[a-z0-9_]*obs$"), mdv = f("^mdv$"),
            addl = f("^addl$"), ii = f("^ii$"), ss = f("^ss$"))
  ob <- if (is.na(g$dv)) rep(FALSE, nrow(d)) else !is.na(fd_num(d[[g$dv]])) & (if (is.na(g$mdv)) TRUE else fd_num(d[[g$mdv]]) %in% 0)
  isd <- function(k) { v <- fd_num(d[[k]]); p <- !is.na(v) & v > 0; any(p) && (!any(ob) || mean(p[ob]) < 0.5) }
  a <- nm[grepl("^(amt|aa|a1)", nm, ignore.case = TRUE) & !grepl("(rate|duration|_nm)$", nm, ignore.case = TRUE)]; if (!length(a)) a <- nm[grepl("^dose$", nm, ignore.case = TRUE)]
  a <- a[order(!grepl("^amt$", a, ignore.case = TRUE))]; a <- a[vapply(a, isd, NA)]; g$amt <- if (length(a)) a[1] else NA_character_; g$doses <- a
  esc <- function(x) gsub("([.])", "\\\\\\1", x); g$rate <- f(paste0("^(rate|", esc(g$amt), "_rate)$")); g$dur <- f(paste0("^(dur|duration|", esc(g$amt), "_duration)$")); g }
# repeated doses written as ADDL / II become one row per dose (up to the last record of the subject): for the tabs in pure R
fd_addl <- function(d, id, time, amt, dv = NULL, mdv = NULL) { g <- fd_cols(d); if (is.na(g$addl) || is.na(g$ii) || !length(amt) || !amt %in% names(d)) return(d)
  t <- fd_num(d[[time]]); n <- fd_num(d[[g$addl]]); ii <- fd_num(d[[g$ii]]); a <- fd_num(d[[amt]]); n[is.na(n) | is.na(ii) | ii <= 0 | is.na(a) | a <= 0 | is.na(t)] <- 0
  last <- stats::ave(ifelse(is.na(t), -Inf, t), as.character(d[[id]]), FUN = max); k <- pmin(n, ifelse(n > 0, floor((last - t) / ii), 0)); k[!is.finite(k) | k < 0] <- 0
  if (!any(k > 0)) return(d); w <- rep(seq_len(nrow(d)), k); e <- d[w, , drop = FALSE]; e[[time]] <- t[w] + sequence(k[k > 0]) * ii[w]
  if (length(dv) && dv %in% names(e)) e[[dv]] <- NA; if (length(mdv) && mdv %in% names(e)) e[[mdv]] <- 1
  d[[time]] <- t; e[[g$addl]] <- 0; d[[g$addl]][k > 0] <- 0; z <- rbind(d, e); z <- z[order(match(z[[id]], unique(d[[id]])), z[[time]]), , drop = FALSE]; rownames(z) <- NULL; z }
# a tab that loads its own file (8, 9): the final dataset is loaded there, another file can still be taken; a line says which one is used
fd_follow <- function(input, output, session, final, src, path_id) { last <- NULL; if (is.null(final)) return(invisible())
  observe({ f <- final(); p <- f$path; s <- isolate(src()); if (length(p) && file.exists(p)) { if (is.null(s) || identical(s, last)) { last <<- p; src(p); updateTextInput(session, path_id, value = p) } }
    else if (is.null(p) && !is.null(last) && identical(s, last)) { last <<- NULL; src(NULL); updateTextInput(session, path_id, value = "") } })
  output$fd_note <- renderUI({ p <- final()$path; s <- src(); if (!length(p) || is.null(s)) return(NULL)
    if (fd_same(p, s)) div(class = "alert alert-success py-1 px-2 small", icon("check"), " The final dataset of the project: ", tags$b(basename(p)))
    else div(class = "alert alert-warning py-1 px-2 small", "This is not the final dataset of the project (", tags$b(basename(p)), "). ", actionLink(session$ns("fd_use"), "Use the final dataset")) })
  observeEvent(input$fd_use, { p <- final()$path; if (length(p) && file.exists(p)) { last <<- p; src(p); updateTextInput(session, path_id, value = p) } }) }

# the top bar (every tab): the final dataset, its snapshot, and the question. final: reactiveVal(the record or NULL); ask: reactiveVal(path):
# asks "Is this the final dataset, to use for fitting or simulating?"; set_now: reactiveVal(path): already answered Yes (tab 2)
fd_server <- function(input, output, session, home, final, ask, set_now, current = function() NULL) {
  cand <- reactiveVal(NULL); snap <- reactive({ p <- cand(); req(p, file.exists(p)); dt_read_u(p) })
  observeEvent(input$fd_pick, cand(input$fd_pick))        # the list only changes the candidate (an old pick never answers a later question)
  put <- function(p) { f <- tryCatch(fd_set(home(), p), error = function(e) conditionMessage(e)); if (is.character(f)) { showNotification(f, type = "error", duration = NULL); return(FALSE) }
    final(f); showNotification(paste0("Final dataset: ", basename(f$path), ". The Model builder, tab 3, the automatic route and the tabs 7, 8, 9 and 12 now use it; tab 10 can take its doses and sampling times."), type = "message", duration = 10); TRUE }
  output$fd_badge <- renderUI({ f <- final(); bad <- isTRUE(f$missing) || isTRUE(f$changed)
    actionLink("fd_show", tagList(icon("table"), " Final dataset: ", if (is.null(f)) "not chosen yet" else tags$b(basename(f$path)), if (bad) tags$span(class = "text-danger", if (isTRUE(f$missing)) " (file not found)" else " (changed on the disk)")), class = "small") })
  output$fd_tbl <- DT::renderDT({ d <- snap(); dt_snap_table(d, n = 8) }); output$fd_facts <- renderUI(tags$b(dt_facts_txt(snap())))
  observeEvent(ask(), { p <- ask()$path; if (!length(p) || !file.exists(p)) return(); f <- final(); cand(p)
    showModal(modalDialog(size = "xl", title = "Is this the final dataset, to use for fitting or simulating?", div(class = "mb-2", tags$code(p), " - ", uiOutput("fd_facts", inline = TRUE)),
      if (!is.null(f) && !fd_same(f$path, p)) div(class = "alert alert-warning py-1 px-2 small", "It will replace the final dataset chosen before: ", tags$b(basename(f$path)), " (its file and its fits are kept)."),
      DT::DTOutput("fd_tbl"), div(class = "small text-muted mt-2", "Yes: every model you try, the automatic route and the simulations use this dataset, without asking again. You can change it at any time: 'Final dataset' at the top."),
      footer = tagList(actionButton("fd_yes", "Yes, this is the final dataset", class = "btn-success", icon = icon("check")), modalButton("Not yet")))) }, ignoreInit = TRUE)
  observeEvent(input$fd_yes, { p <- cand(); removeModal(); if (length(p)) put(p) })
  observeEvent(set_now(), { p <- set_now()$path; if (length(p)) put(p) }, ignoreInit = TRUE)
  observeEvent(input$fd_show, { f <- fd_get(home()); final(f); if (!is.null(f) && !f$missing) { cand(f$path)
      showModal(modalDialog(size = "xl", title = "The final dataset of this project", div(class = "mb-2", tags$code(f$path), " - ", uiOutput("fd_facts", inline = TRUE)), div(class = "small text-muted mb-2", paste("Chosen on", f$chosen)),
        if (f$changed) div(class = "alert alert-danger py-1 px-2 small", "This file was changed on the disk after you chose it. Look at it, then confirm it again, or choose another one."), DT::DTOutput("fd_tbl"), easyClose = TRUE,
        footer = tagList(if (f$changed) actionButton("fd_yes", "Confirm the file as it is now", class = "btn-success"), actionButton("fd_other", "Choose another dataset", class = "btn-outline-primary"), actionButton("fd_no", "No final dataset any more", class = "btn-outline-danger"), modalButton("Close")))) } else choose() })
  choose <- function() { h <- home(); s <- list.files(h, "_mapping\\.rds$", full.names = TRUE); s <- sub("_mapping\\.rds$", ".csv", s); p <- c(current(), s[file.exists(s)][order(file.mtime(s[file.exists(s)]), decreasing = TRUE)]); p <- unique(normalizePath(p[file.exists(p)], winslash = "/"))
    if (!length(p)) { showModal(modalDialog(title = "No final dataset yet", "First get a dataset: tab 2 (from NONMEM or RsNLME), tab 11 (Data tools), or load one in the Data tab of the Model builder.", easyClose = TRUE, footer = modalButton("Close"))); return() }
    cand(p[1]); showModal(modalDialog(size = "xl", title = "Which dataset is final, to use for fitting or simulating?", selectInput("fd_pick", "Datasets of this project", stats::setNames(p, paste0(basename(p), "   (", basename(dirname(p)), ")")), width = "100%"), uiOutput("fd_facts"), DT::DTOutput("fd_tbl"),
      footer = tagList(actionButton("fd_yes", "This is the final dataset", class = "btn-success", icon = icon("check")), modalButton("Not yet")))) }
  observeEvent(input$fd_other, choose())
  observeEvent(input$fd_no, { removeModal(); final(fd_clear(home())); showNotification("No final dataset: each tab asks for its dataset again. The file itself is kept.", type = "message") }) }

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
    div(uiOutput(ns("ho")), uiOutput(ns("ho_warn")), uiOutput(ns("stages")), selectInput(ns("view"), "Show the dataset", NULL, width = "420px"), uiOutput(ns("view_head")), uiOutput(ns("news")),
        bslib::navset_card_tab(id = ns("vtab"), bslib::nav_panel("Rows", DT::DTOutput(ns("tbl"))), bslib::nav_panel("Columns", DT::DTOutput(ns("cols"))))))
}
# from_step2: reactiveVal(list(path, define)) - the RsNLME dataset of tab 2 to change here; its original is kept
dt_server <- function(id, project_dir = function() NULL, data_req = NULL, from_step2 = NULL, ask_final = NULL) moduleServer(id, function(input, output, session) { ns <- session$ns
  rv <- reactiveValues(recipe = list(name = "my_data", sources = list(), steps = list()), rules = NULL, pcols = NULL, preview = NULL, msg = "", ho = NULL, done = NULL)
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
  # ---- the RsNLME dataset of tab 2: its original is kept, the changes make a new dataset
  save_recipe <- function(r) { fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); jf <- dt_save(r, fd); sf <- file.path(fd, paste0(r$name, ".R")); writeLines(dt_script(r, DT_FILE, fd), sf, useBytes = TRUE); c(jf, sf) }
  if (!is.null(from_step2)) observeEvent(from_step2(), { h <- from_step2(); p <- h$path; if (!length(p) || !file.exists(p)) { showNotification("The dataset of tab 2 was not found.", type = "error"); return() }
    old <- rv$recipe; if (length(old$steps)) { old$name <- paste0(old$name, "_", format(Sys.time(), "%H%M%S")); save_recipe(old); rv$saved_n <- (rv$saved_n %dt_or% 0) + 1
      showNotification(paste("The recipe that was open here is saved as", old$name), type = "message", duration = 10) }
    of <- tryCatch(dt_keep_original(p, folder(), h$define %dt_or% ""), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = NULL); NULL }); if (is.null(of)) return()
    mf <- paste0(tools::file_path_sans_ext(p), "_mapping.rds"); mp <- if (file.exists(mf)) tryCatch(readRDS(mf), error = function(e) NULL)
    st <- make.names(tools::file_path_sans_ext(basename(p))); used <- sub("\\.json$", "", list.files(folder(), "\\.json$")); nm <- paste0(st, "_changes"); i <- 1L; while (nm %in% used) { i <- i + 1L; nm <- paste0(st, "_changes_", i) }
    rv$ho <- list(path = p, original = of, md5 = unname(tools::md5sum(of)), mapping = mp); rv$done <- NULL; rv$rules <- NULL; rv$pcols <- NULL; rv$preview <- NULL
    rv$recipe <- list(name = nm, step2 = rv$ho[c("path", "original", "md5")], sources = list(dt_source("rsnlme", of)), steps = list()); updateTextInput(session, "rname", value = nm) }, ignoreInit = TRUE)
  ho_warn <- reactive({ h <- rv$ho; D <- res()$data; if (is.null(h) || !length(D)) return(NULL); k <- input$fin_ds; d <- if (length(rv$recipe$steps) && isTRUE(k %in% names(D))) D[[k]] else D[[length(D)]]
    u <- dt_units(d); n <- names(d); ds0 <- dt_descriptions(rv$recipe); ds <- unname(ifelse(n %in% names(ds0), ds0[n], "")); P <- dt_pk_cols(n, ds); rn <- dt_renamed(rv$recipe)
    ck <- c(vapply(h$mapping$dosing, function(z) z$dosepoint, ""), character(0)); ck <- intersect(c(ck, rn[names(rn) %in% ck]), n); if (length(ck)) P$dose <- ck
    r1 <- if (length(h$mapping$responses)) h$mapping$responses[[1]]$name; r1 <- intersect(c(r1, rn[names(rn) %in% r1]), n); P$conc <- unique(c(r1, P$conc)); g <- function(x) unname(u[intersect(x, names(u))]); dt_unit_warn(g(P$dose), g(P$conc)) })
  output$ho_warn <- renderUI({ w <- ho_warn(); if (!length(w)) return(NULL)
    div(class = "alert alert-warning py-2 px-3 small mb-3", lapply(w, function(t) div(tags$b("Warning - the units do not match: "), t)),
      div("To convert: 2 Add a step, Properties, the column of the concentration, the new unit, Convert the values. It is not mandatory.")) })
  output$ho <- renderUI({ h <- rv$ho; if (is.null(h)) return(NULL); n <- length(rv$recipe$steps); z <- rv$done
    div(class = "alert alert-info py-2 px-3 small mb-3",
      div(tags$b("The RsNLME dataset of tab 2: "), tags$code(basename(h$path)), ". Its original is kept and never changed: ", tags$code(file.path("data_tools", "original", basename(h$original))), "."),
      div("Add your changes on the left (2 Add a step), then keep the result as a new dataset. ", if (n) tags$b(sprintf("%d step(s) so far.", n)) else "No change yet."),
      if (!n && !is.null(ask_final)) div(class = "pk-btns mt-2", actionButton(ns("fin_asis"), "No change needed: use it as it is", class = "btn-outline-primary btn-sm", icon = icon("check"))),
      if (n) div(class = "d-flex gap-2 align-items-end flex-wrap mt-2", div(style = "width: 260px;", selectInput(ns("fin_ds"), "Dataset to keep", rev(dsn()), width = "100%")),
          div(class = "pk-btns mb-3", actionButton(ns("fin_go"), "Keep the changed dataset", class = "btn-success btn-sm", icon = icon("check")))),
      if (!is.null(z)) div(class = "mt-1", tags$b("Written: "), tags$code(basename(z$file)), sprintf(" (%d rows, %d columns; the original has %d rows, %d columns). ", z$rows[2], z$cols[2], z$rows[1], z$cols[1]),
          "Tab 3 now proposes this dataset. The changes are listed in ", tags$code("data_tools/dataset_changes.csv"), ".", if (length(z$lost)) tags$b(class = "text-danger", paste(" No longer in the dataset:", paste(z$lost, collapse = ", "), "- map it again in tab 3 or 4.")),
          if (!is.null(data_req)) div(class = "pk-btns mt-1", actionButton(ns("fin_mb"), "Use it in the Model builder", class = "btn-outline-primary btn-sm", icon = icon("diagram-project"))))) })
  observeEvent(input$fin_go, { h <- rv$ho; r <- rv$recipe; if (is.null(h) || !length(r$steps)) return()
    if (!is.null(res()$err)) { showNotification(paste("The recipe has an error:", res()$err), type = "error"); return() }
    if (!any(vapply(r$sources, function(s) identical(s$path, h$original), TRUE))) { showNotification("The dataset of tab 2 is no longer in this recipe: use panel 4 to save this one.", type = "error", duration = 10); return() }
    nm <- trimws(input$rname %dt_or% ""); if (grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) r$name <- nm
    pd <- project_dir(); od <- if (length(pd) && nzchar(pd)) pd else dirname(h$path)
    z <- tryCatch({ save_recipe(r); dt_finish(r, res()$data, input$fin_ds, h, od, folder(), vapply(r$steps, step_txt, "")) }, error = function(e) conditionMessage(e))
    if (is.character(z)) { showNotification(z, type = "error", duration = NULL); return() }
    rv$recipe <- r; rv$saved_n <- (rv$saved_n %dt_or% 0) + 1; rv$done <- z; showNotification(paste("Written:", basename(z$file), "- the original is unchanged."), type = "message", duration = 8)
    if (!is.null(ask_final)) ask_final(list(path = z$file, t = Sys.time())) })
  if (!is.null(ask_final)) observeEvent(input$fin_asis, { h <- rv$ho; if (!is.null(h)) ask_final(list(path = h$path, t = Sys.time())) })
  observeEvent(input$fin_mb, { z <- rv$done; if (!is.null(z) && !is.null(data_req)) data_req(z$file) })
  # ---- files
  observeEvent(input$browse, { if (!exists("native_pick")) { showNotification("Type or paste the full path.", type = "message"); return() }
    later::later(function() withReactiveDomain(session, { p <- native_pick("file", isolate(input$path) %dt_or% "", "Select a data file")
      if (!is.na(p) && nzchar(p)) updateTextInput(session, "path", value = p) }), delay = 0.3) })
  observeEvent(input$add_src, { p <- gsub('^"|"$', "", trimws(input$path %dt_or% "")); if (!file.exists(p)) { showNotification("No such file.", type = "error"); return() }
    d <- tryCatch(read_c(p), error = function(e) conditionMessage(e)); if (is.character(d)) { showNotification(d, type = "error", duration = 8); return() }
    nm <- trimws(input$sname %dt_or% ""); if (!nzchar(nm)) nm <- make.names(tolower(sub("\\.[^.]*$", "", basename(p))))
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) { showNotification("The name: letters, digits, _ or . (starting with a letter).", type = "error"); return() }
    if (nm %in% dsn()) { showNotification(paste(nm, "is already a dataset of the recipe."), type = "error"); return() }
    r <- rv$recipe; r$sources[[length(r$sources) + 1L]] <- dt_source(nm, p); rv$recipe <- r      # units and descriptions of its define file, when there is one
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
  dsel <- function(id, lab, sel = NULL, multiple = FALSE) { n <- dsn(); selectInput(ns(id), lab, n, if (multiple) (sel %dt_or% n) else (sel %dt_or% utils::tail(n, 1)), multiple = multiple, width = "100%") }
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
      cross = tagList(dt_row(dsel("in1", "First dataset", n[1]), dsel("in2", "Second dataset", utils::tail(n, 1))), dt_note("Every row of the first with every row of the second (e.g. subjects x sampling times).")),
      nlmeds = tagList(dt_row(dsel("in1", "Doses", n[1]), dsel("in2", "Observations", utils::tail(n, 1))), uiOutput(ns("n_ui"))),
      tagList(dsel("in1", "Dataset"), uiOutput(ns("g_ui")))) })
  output$n_ui <- renderUI({ a <- cols_of(input$in1); b <- cols_of(input$in2); k <- intersect(a, b); fz <- function(x, ch) intersect(x, ch)[1]
    pk <- function(id, lab, ch, sel = NULL, none = FALSE, multiple = FALSE) selectInput(ns(id), lab, if (none) c("(none)" = "", ch) else ch, sel %dt_or% (if (none) "" else NULL), multiple = multiple, width = "100%")
    tagList(dt_row(pk("n_id", "Subject (in both)", k, fz(c("ID", "SUBJ", "USUBJID", "Subject"), k)), pk("n_time", "Time (in both, same scale)", k, fz(c("TIME", "Time", "TAFD", "ELAPSED"), k))),
      dt_row(pk("n_amt", "Dose amount", a, fz(c("AMT", "DOSE", "Amount"), a)), pk("n_dv", "Observed value", b, fz(c("DV", "CONC", "Conc", "CObs", "VALUE"), b))),
      radioButtons(ns("n_layout"), "Layout", c("NONMEM: ID TIME AMT DV EVID MDV CMT" = "nonmem", "RsNLME: one column per dosepoint and per response" = "rsnlme"), "nonmem"),
      dt_row(pk("n_dby", "Route / dosepoint column (several)", a, none = TRUE), textInput(ns("n_dname"), "or one dosepoint for all", "1")),
      dt_row(pk("n_oby", "Analyte / response column (several)", b, none = TRUE), textInput(ns("n_oname"), "or one response for all", "2")),
      conditionalPanel("input.n_layout == 'nonmem'", ns = ns, textInput(ns("n_map"), "CMT of each route / analyte (text values), e.g. ORAL=1; IV=2; PARENT=2; METAB=3", "", width = "100%")),
      dt_row(pk("n_addl", "ADDL (additional doses)", a, fz(c("ADDL"), a) %dt_or% "", none = TRUE), pk("n_ii", "II (dosing interval)", a, fz(c("II"), a) %dt_or% "", none = TRUE)),
      radioButtons(ns("n_ties"), "A dose and a sample at the same time", c("Dose first" = "dose", "Sample first (trough)" = "obs"), "dose", inline = TRUE),
      pk("n_fill", "Covariates to carry to every row of the subject (last value, then next)", setdiff(union(a, b), k), multiple = TRUE),
      dt_row(checkboxInput(ns("n_tafd"), "TAFD (time after the first dose)", TRUE), checkboxInput(ns("n_tad"), "TAD (time after the last dose)", TRUE)),
      dt_note("NONMEM: CMT = the number of the route / analyte (a text value needs its CMT above). RsNLME: the names are the columns (e.g. Aa, A1 / CObs).")) })
  observeEvent(input$n_layout, { r <- identical(input$n_layout, "rsnlme")
    if (r && identical(input$n_dname, "1")) updateTextInput(session, "n_dname", value = "Aa"); if (r && identical(input$n_oname, "2")) updateTextInput(session, "n_oname", value = "CObs")
    if (!r && identical(input$n_dname, "Aa")) updateTextInput(session, "n_dname", value = "1"); if (!r && identical(input$n_oname, "CObs")) updateTextInput(session, "n_oname", value = "2") })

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
        pick("ra_keys", "Also matched on (optional)", NULL, TRUE)),
      checks = tagList(dt_row(pick("ck_id", "Subject", idc %dt_or% "", ch = c("(none)" = "", cl)), pick("ck_time", "Time", tc %dt_or% "", ch = c("(none)" = "", cl)), pick("ck_dv", "Observed value", intersect(c("DV", "CONC", "CObs"), cl)[1] %dt_or% "", ch = c("(none)" = "", cl))),
        dt_row(pick("ck_evid", "EVID", intersect("EVID", cl)[1] %dt_or% "", ch = c("(none)" = "", cl)), pick("ck_amt", "or the dose amount", intersect(c("AMT", "DOSE"), cl)[1] %dt_or% "", ch = c("(none)" = "", cl))),
        textInput(ns("ck_ranges"), "Allowed values (optional): column lowest highest; ... e.g. WT 30 200; AGE 18 90", "", width = "100%"),
        numericInput(ns("ck_most"), "At most this many rows per kind of problem", 200, min = 1),
        dt_note("The result is a dataset: one row per problem (errors first), with the row number in the dataset checked. Use it with Exclusions or Filter.")),
      exclude = tagList(textAreaInput(ns("ex_cond"), "Rows to exclude: a condition (R), e.g.  DV < 0    or    ID %in% c(12, 15) & TIME > 48", "", rows = 2, width = "100%"),
        textInput(ns("ex_reason"), "Reason (kept with each row, e.g. 'vomited within 2 h')", "", width = "100%"),
        radioButtons(ns("ex_act"), NULL, c("Flag them (kept, the model can skip them)" = "flag", "Remove them" = "remove"), "flag", inline = TRUE),
        dt_row(textInput(ns("ex_flag"), "Flag column", "EXCL"), textInput(ns("ex_rcol"), "Reason column", "EXCL_REASON")),
        dt_note("Several exclusion steps add their reasons. The list of the excluded rows: Filter EXCL = 1.")),
      distinct = tagList(pick("ds_cols", "Rows are duplicates when these columns are equal (blank = all columns)", NULL, TRUE), dt_note("The first row is kept.")),
      datetime = tagList(dt_row(pick("dtm_date", "Date (or date and time)", intersect(c("DATE", "DATETIME", "DTM", "ADTM", "SAMPDATE", "DOSEDATE"), cl)[1]), pick("dtm_clock", "Clock time (if separate)", intersect(c("TIME", "CLOCK", "HOUR"), cl)[1] %dt_or% "", ch = c("(none)" = "", cl))),
        radioButtons(ns("dtm_origin"), "Result", c("Time from the first value of each subject" = "first", "Time from a fixed date and time" = "fixed", "The date and time as text (yyyy-mm-dd hh:mm:ss)" = "none"), "first"),
        dt_row(pick("dtm_by", "Subject", idc, multiple = TRUE), textInput(ns("dtm_ref"), "Fixed date and time", "", placeholder = "2024-01-31 08:00"), selectInput(ns("dtm_unit"), "Unit", c("hours" = "h", "minutes" = "min", "days" = "d"))),
        dt_row(textInput(ns("dtm_new"), "New column", "ELAPSED"), checkboxInput(ns("dtm_day"), "01/02/2024 = 1 February (day first)", TRUE)),
        dt_note("Read by themselves: 2024-01-31 08:30, 31/01/2024, 31JAN2024:08:30:00, Excel day numbers ... Time from the first dose: make the dataset of the model (it computes TAFD and TAD).")),
      fill = tagList(pick("fl_cols", "Columns to fill", NULL, TRUE), dt_row(pick("fl_by", "Within each", idc, TRUE), pick("fl_time", "In the order of", tc %dt_or% "", ch = c("(row order)" = "", cl))),
        selectInput(ns("fl_how"), "How", c("Last value, then the next one for the first rows" = "locf_nocb", "Last value forward only (LOCF)" = "locf", "Next value back only (NOCB)" = "nocb", "The first value (baseline) on every row" = "baseline"), width = "100%")),
      derive = { o <- function(x) intersect(x, cl)[1] %dt_or% ""; tagList(
        selectInput(ns("dv_what"), "Covariate", c("BMI = WT / (HT/100)^2" = "BMI", "BSA (Mosteller) = sqrt(HT x WT / 3600)" = "BSA", "BSA (DuBois)" = "BSA_DUBOIS",
                                                  "Creatinine clearance (Cockcroft-Gault, mL/min)" = "CRCL", "eGFR (CKD-EPI 2021, mL/min/1.73m2)" = "EGFR", "Ideal body weight (Devine)" = "IBW"), width = "100%"),
        dt_row(pick("dv_wt", "Weight (kg)", o(c("WT", "WEIGHT", "BW")), ch = c("(none)" = "", cl)), pick("dv_ht", "Height (cm)", o(c("HT", "HEIGHT")), ch = c("(none)" = "", cl)), pick("dv_age", "Age (y)", o(c("AGE")), ch = c("(none)" = "", cl))),
        dt_row(pick("dv_sex", "Sex", o(c("SEX", "GENDER")), ch = c("(none)" = "", cl)), textInput(ns("dv_fem"), "Value meaning female", "F"), pick("dv_scr", "Serum creatinine", o(c("SCR", "CREAT", "SCREAT")), ch = c("(none)" = "", cl)),
               selectInput(ns("dv_scru"), "Its unit", c("mg/dL", "umol/L"))),
        textInput(ns("dv_new"), "New column (blank = BMI, BSA, CRCL ...)", "")) },
      recode = tagList(dt_row(pick("rc_col", "Column", intersect(c("SEX", "RACE", "FORM", "TRT"), cl)[1]), textInput(ns("rc_new"), "New column (blank = replace it)", "")),
        textAreaInput(ns("rc_map"), "Lookup table: one 'from = to' per line", "", rows = 4, width = "100%", placeholder = "M = 0\nF = 1"),
        dt_row(selectInput(ns("rc_other"), "Values not in the table", c("kept as they are" = "keep", "missing" = "missing", "this value:" = "value")), textInput(ns("rc_oval"), "value", ""))),
      bin = tagList(dt_row(pick("bn_col", "Column", intersect(c("WT", "AGE", "CRCL", "EGFR", "BMI"), cl)[1]), textInput(ns("bn_new"), "New column (blank = <column>_CLASS)", "")),
        dt_row(textInput(ns("bn_br"), "Limits, e.g. 50, 80", ""), textInput(ns("bn_lab"), "Labels (optional), e.g. <50, 50-80, >=80", "")),
        radioButtons(ns("bn_right"), "A value equal to a limit goes", c("to the class above (50 -> 50-80)" = "FALSE", "to the class below (50 -> <50)" = "TRUE"), "FALSE", inline = TRUE),
        dt_note("Without labels, the classes are numbered 1, 2, 3 ...")), NULL) })

  observeEvent(list(input$op, input$in1, input$in2, input$ins), { n <- length(rv$recipe$steps) + 1L
    updateTextInput(session, "out", value = paste0(c(filter = "filtered", transform = "transformed", props = "props", append = "appended", join = "joined", merge = "merged", bql = "bql",
      stack = "stacked", pivot = "pivoted", split = "part", enumerate = "coded", rank = "ranked", cross = "crossed", stats = "stats", table = "table", ratios = "ratios",
      nlmeds = "model_data", checks = "checks", exclude = "excl", distinct = "distinct", datetime = "timed", fill = "filled", derive = "derived", recode = "recoded", bin = "classes")[[input$op %dt_or% "filter"]], n)) })
  # filter rules
  output$f_rule_ui <- renderUI({ cl <- cols_of(input$in1); tagList(
    dt_row(selectInput(ns("r_act"), "Action", c("Remove the rows" = "exclude", "Keep only the rows" = "include", "Replace the value" = "replace")),
           selectInput(ns("r_col"), "where column", c("(any column)" = "(any)", cl), cl[1])),
    dt_row(selectInput(ns("r_op"), "is", DT_OPS, "="), textInput(ns("r_val"), "value", ""),
           conditionalPanel("input.r_act == 'replace'", ns = ns, textInput(ns("r_rep"), "by (blank = missing)", ""))),
    div(class = "pk-btns", actionButton(ns("r_add"), "Add the rule", class = "btn-outline-primary btn-sm", icon = icon("plus")))) })
  observeEvent(input$r_add, { rv$rules <- rbind(rv$rules, data.frame(action = input$r_act, col = input$r_col, op = input$r_op, value = input$r_val %dt_or% "", repl = input$r_rep %dt_or% "", stringsAsFactors = FALSE)) })
  rule_txt <- function(R) sprintf("%s %s %s %s%s", c(exclude = "remove rows where", include = "keep rows where", replace = "replace")[[R$action]], if (R$col == "(any)") "any column" else R$col,
                                  R$op, if (R$op %in% c("is missing", "is not missing")) "" else sQuote(R$value, FALSE), if (R$action == "replace") paste(" by", if (nzchar(R$repl)) sQuote(R$repl, FALSE) else "missing") else "")
  output$f_rules <- renderUI({ R <- rv$rules; if (is.null(R) || !nrow(R)) return(dt_note("No rule yet (applied in this order)."))
    tags$ol(class = "small", lapply(seq_len(nrow(R)), function(i) tags$li(rule_txt(R[i, ]), " ", tags$a(href = "#", onclick = sprintf("Shiny.setInputValue('%s', %d, {priority: 'event'}); return false;", ns("r_rm"), i), icon("xmark"))))) })
  observeEvent(input$r_rm, { R <- rv$rules; rv$rules <- R[-input$r_rm, , drop = FALSE] })
  # transformation
  output$t_ui <- renderUI({ cl <- cols_of(input$in1); nu <- cl; ty <- input$t_type %dt_or% "arith"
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
  observeEvent(input$p_add, { if (!nzchar(input$p_new %dt_or% "") && !nzchar(input$p_type %dt_or% "") && !nzchar(input$p_unit %dt_or% "")) { showNotification("Nothing to change for this column.", type = "warning"); return() }
    rv$pcols <- rbind(rv$pcols, data.frame(col = input$p_col, new = trimws(input$p_new %dt_or% ""), type = input$p_type %dt_or% "", unit = trimws(input$p_unit %dt_or% ""), action = input$p_act %dt_or% "label", stringsAsFactors = FALSE)) })
  output$p_list <- renderUI({ P <- rv$pcols; if (is.null(P) || !nrow(P)) return(NULL)
    tags$ol(class = "small", lapply(seq_len(nrow(P)), function(i) tags$li(sprintf("%s%s%s%s", P$col[i], if (nzchar(P$new[i])) paste(" -> renamed", P$new[i]) else "",
      if (nzchar(P$type[i])) paste(", type", P$type[i]) else "", if (nzchar(P$unit[i])) sprintf(", unit %s (%s)", P$unit[i], if (P$action[i] == "convert") "values converted" else "label only") else ""), " ",
      tags$a(href = "#", onclick = sprintf("Shiny.setInputValue('%s', %d, {priority: 'event'}); return false;", ns("p_rm"), i), icon("xmark"))))) })
  observeEvent(input$p_rm, { P <- rv$pcols; rv$pcols <- P[-input$p_rm, , drop = FALSE] })
  # join / merge keys
  output$j_ui <- renderUI({ a <- cols_of(input$in1); b <- cols_of(input$in2); k <- intersect(a, b); mg <- identical(input$op, "merge")
    tagList(dt_row(selectInput(ns("j_ka"), "Keys of the first", a, intersect(c("ID", "Subject", "SUBJ"), k)[1] %dt_or% k[1], multiple = TRUE),
                   selectInput(ns("j_kb"), "Matching keys of the second (same order)", b, intersect(c("ID", "Subject", "SUBJ"), k)[1] %dt_or% k[1], multiple = TRUE)),
      if (mg) selectizeInput(ns("m_ca"), "Columns of the first (blank = all)", a, multiple = TRUE, width = "100%"),
      selectizeInput(ns("j_cb"), "Columns of the second to add (blank = all)", b, multiple = TRUE, width = "100%")) })
  # ---- the step from the form
  form_step <- function() { op <- input$op; out <- trimws(input$out %dt_or% "")
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", out)) stop("the new dataset needs a simple name (letters, digits, _ or .)", call. = FALSE)
    if (out %in% dsn()) stop(out, " is already a dataset: give another name", call. = FALSE)
    nz <- function(x) if (is.null(x)) character(0) else x
    st <- switch(op,
      filter = { if (identical(input$f_mode, "custom")) list(inputs = input$in1, args = list(custom = input$f_expr %dt_or% "", custom_action = input$f_cact %dt_or% "include", case = isTRUE(input$f_case)))
                 else { if (is.null(rv$rules) || !nrow(rv$rules)) stop("add at least one rule", call. = FALSE); list(inputs = input$in1, args = list(rules = rv$rules, case = isTRUE(input$f_case))) } },
      transform = { ty <- input$t_type; a <- list(type = ty, new = trimws(input$t_new %dt_or% ""), where = input$t_where %dt_or% "end", unit = trimws(input$t_unit %dt_or% ""))
        a <- c(a, switch(ty, arith = list(x = input$t_x, y = input$t_y, n = input$t_n %dt_or% 0, op = input$t_op), fun = list(x = input$t_x, fun = input$t_fun, n = input$t_n %dt_or% 0),
                         baseline = list(x = input$t_x, base = input$t_base, by = nz(input$t_by), time = input$t_time, start = input$t_start, t0 = input$t_t0 %dt_or% 0), custom = list(expr = input$t_expr %dt_or% "")))
        list(inputs = input$in1, args = a) },
      props = list(inputs = input$in1, args = list(cols = rv$pcols, drop = nz(input$p_drop), order = nz(input$p_order), sort = nz(input$p_sort), desc = isTRUE(input$p_desc), mw = input$p_mw %dt_or% NA)),
      append = { if (length(input$ins) < 2) stop("choose at least 2 datasets", call. = FALSE); list(inputs = input$ins, args = list(source = trimws(input$a_src %dt_or% ""))) },
      join = list(inputs = c(input$in1, input$in2), args = list(key_a = nz(input$j_ka), key_b = nz(input$j_kb), how = input$j_how %dt_or% "left", cols_b = nz(input$j_cb))),
      merge = list(inputs = c(input$in1, input$in2), args = list(key_a = nz(input$j_ka), key_b = nz(input$j_kb), cols_a = nz(input$m_ca), cols_b = nz(input$j_cb), carry = isTRUE(input$m_carry))),
      bql = list(inputs = input$in1, args = list(conc = input$b_conc, id = input$b_id %dt_or% "", time = input$b_time %dt_or% "", lloq = input$b_lloq %dt_or% NA, lloq_col = input$b_lcol %dt_or% "",
                                                 before = input$b_before, after = input$b_after, flag = trimws(input$b_flag %dt_or% ""), where = input$b_where %dt_or% "tmax")),
      stack = list(inputs = input$in1, args = list(cols = nz(input$s_cols), name_col = trimws(input$s_name), value_col = trimws(input$s_val))),
      pivot = list(inputs = input$in1, args = list(id_cols = nz(input$v_id), names_from = input$v_names, values_from = input$v_vals, fun = input$v_fun, prefix = trimws(input$v_pre %dt_or% ""))),
      split = list(inputs = input$in1, args = list(by = nz(input$sp_by))),
      enumerate = list(inputs = input$in1, args = list(col = input$e_col, new = trimws(input$e_new), order = input$e_ord, start = as.numeric(input$e_start))),
      rank = list(inputs = input$in1, args = list(col = input$k_col, new = trimws(input$k_new), by = nz(input$k_by), desc = isTRUE(input$k_desc))),
      cross = list(inputs = c(input$in1, input$in2), args = list()),
      stats = list(inputs = input$in1, args = list(vars = nz(input$st_vars), by = nz(input$st_by), stats = nz(input$st_stats), level = input$st_level %dt_or% 0.95)),
      table = list(inputs = input$in1, args = list(vars = nz(input$tb_vars), by = nz(input$tb_by), format = input$tb_fmt, digits = input$tb_dig %dt_or% 3)),
      ratios = list(inputs = input$in1, args = list(x = input$ra_x, id = input$ra_id, factor = input$ra_f, ref = trimws(input$ra_ref %dt_or% ""), keys = nz(input$ra_keys))),
      nlmeds = list(inputs = c(input$in1, input$in2), args = list(id = input$n_id, time = input$n_time, amt = input$n_amt, dv = input$n_dv, layout = input$n_layout %dt_or% "nonmem",
        dose_by = input$n_dby %dt_or% "", obs_by = input$n_oby %dt_or% "", dose_name = trimws(input$n_dname %dt_or% "1"), obs_name = trimws(input$n_oname %dt_or% "2"),
        cmt_map = if (identical(input$n_layout, "rsnlme")) "" else trimws(input$n_map %dt_or% ""), addl = input$n_addl %dt_or% "", ii = input$n_ii %dt_or% "", ties = input$n_ties %dt_or% "dose",
        fill = nz(input$n_fill), tafd = isTRUE(input$n_tafd), tad = isTRUE(input$n_tad))),
      checks = list(inputs = input$in1, args = list(id = input$ck_id %dt_or% "", time = input$ck_time %dt_or% "", dv = input$ck_dv %dt_or% "", evid = input$ck_evid %dt_or% "", amt = input$ck_amt %dt_or% "",
        ranges = trimws(input$ck_ranges %dt_or% ""), most = as.integer(input$ck_most %dt_or% 200))),
      exclude = list(inputs = input$in1, args = list(cond = input$ex_cond %dt_or% "", reason = trimws(input$ex_reason %dt_or% ""), action = input$ex_act %dt_or% "flag",
        flag = trimws(input$ex_flag %dt_or% "EXCL"), rcol = trimws(input$ex_rcol %dt_or% "EXCL_REASON"))),
      distinct = list(inputs = input$in1, args = list(cols = nz(input$ds_cols))),
      datetime = list(inputs = input$in1, args = list(date = input$dtm_date, time = input$dtm_clock %dt_or% "", new = trimws(input$dtm_new %dt_or% "ELAPSED"), by = nz(input$dtm_by),
        origin = input$dtm_origin %dt_or% "first", unit = input$dtm_unit %dt_or% "h", day_first = isTRUE(input$dtm_day), ref = trimws(input$dtm_ref %dt_or% ""))),
      fill = list(inputs = input$in1, args = list(cols = nz(input$fl_cols), by = nz(input$fl_by), how = input$fl_how %dt_or% "locf_nocb", time = input$fl_time %dt_or% "")),
      derive = list(inputs = input$in1, args = list(what = input$dv_what, wt = input$dv_wt %dt_or% "", ht = input$dv_ht %dt_or% "", age = input$dv_age %dt_or% "", sex = input$dv_sex %dt_or% "",
        scr = input$dv_scr %dt_or% "", female = trimws(input$dv_fem %dt_or% "F"), scr_unit = input$dv_scru %dt_or% "mg/dL", new = trimws(input$dv_new %dt_or% ""))),
      recode = { l <- trimws(strsplit(input$rc_map %dt_or% "", "\n")[[1]]); l <- l[nzchar(l)]; if (!length(l) || !all(grepl("=", l, fixed = TRUE))) stop("the lookup table: one 'from = to' per line", call. = FALSE)
        list(inputs = input$in1, args = list(col = input$rc_col, from = trimws(sub("=.*$", "", l)), to = trimws(sub("^[^=]*=", "", l)), new = trimws(input$rc_new %dt_or% ""),
          other = if (identical(input$rc_other, "value")) trimws(input$rc_oval %dt_or% "") else input$rc_other %dt_or% "keep")) },
      bin = { br <- trimws(strsplit(input$bn_br %dt_or% "", "[,;[:space:]]+")[[1]]); br <- br[nzchar(br)]; if (!length(br)) stop("give the limits of the classes", call. = FALSE)
        lb <- trimws(strsplit(input$bn_lab %dt_or% "", ",")[[1]]); lb <- lb[nzchar(lb)]
        list(inputs = input$in1, args = list(col = input$bn_col, breaks = br, labels = lb, new = trimws(input$bn_new %dt_or% ""), right = identical(input$bn_right, "TRUE"))) })

    c(list(op = op, out = out, note = trimws(input$note %dt_or% "")), st) }
  try_step <- function() tryCatch({ st <- form_step(); list(st = st, d = dt_step_call(st, res()$data)) }, error = function(e) conditionMessage(e))
  observeEvent(input$preview, { r <- try_step(); if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
    rv$preview <- if (is.data.frame(r$d)) r$d else r$d[[1]]; rv$pstep <- r$st; updateSelectInput(session, "view", selected = ".preview") })
  observeEvent(input$add_step, { r <- try_step(); if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
    rc <- rv$recipe; rc$steps[[length(rc$steps) + 1L]] <- r$st; rv$recipe <- rc; rv$preview <- NULL
    if (r$st$op == "filter") rv$rules <- NULL; if (r$st$op == "props") rv$pcols <- NULL
    updateTextInput(session, "note", value = ""); later::later(function() withReactiveDomain(session, updateSelectInput(session, "view", selected = if (is.data.frame(r$d)) r$st$out else paste0(r$st$out, "_", names(r$d)[1]))), 0.3)
    showNotification(if (is.data.frame(r$d)) sprintf("Step added: %s (%d rows, %d columns).", r$st$out, nrow(r$d), ncol(r$d)) else sprintf("Step added: %d datasets %s_...", length(r$d), r$st$out), type = "message") })
  observeEvent(input$op, rv$preview <- NULL, ignoreInit = TRUE)
  # ---- the list of steps
  step_txt <- function(st) { a <- st$args
    det <- switch(st$op, filter = if (nzchar(a$custom %dt_or% "")) paste(if (identical(a$custom_action, "exclude")) "remove rows where" else "keep rows where", a$custom) else paste(vapply(seq_len(nrow(a$rules)), function(i) rule_txt(a$rules[i, ]), ""), collapse = "; "),
      transform = paste(a$new, "=", switch(a$type, arith = sub("n", a$n, sub("y", a$y, sub("x", a$x, a$op, fixed = TRUE), fixed = TRUE), fixed = TRUE), fun = paste0(a$fun, "(", a$x, ")"),
                                           baseline = paste(a$base, "of", a$x, "per", paste(a$by, collapse = "+")), custom = a$expr)),
      props = paste(c(if (!is.null(a$cols) && nrow(a$cols)) paste(nrow(a$cols), "column(s) changed"), if (length(a$drop)) paste("delete", paste(a$drop, collapse = ", ")),
                      if (length(a$sort)) paste("sort by", paste(a$sort, collapse = ", "))), collapse = "; "),
      append = paste(st$inputs, collapse = " + "), join = sprintf("%s by %s", a$how, paste(a$key_a, collapse = ", ")), merge = paste("by", paste(a$key_a, collapse = ", "), if (isTRUE(a$carry)) "(carry along)" else ""),
      bql = sprintf("%s: before Tmax %s, after %s%s", a$conc, a$before, a$after, if (nzchar(a$flag %dt_or% "")) paste(", flag", a$flag) else ""), stack = paste(paste(a$cols, collapse = ", "), "->", a$name_col, "/", a$value_col),
      pivot = sprintf("one row per %s, one column per %s", paste(a$id_cols, collapse = "+"), a$names_from), split = paste("by", paste(a$by, collapse = ", ")),
      enumerate = paste(a$new, "= code of", a$col), rank = paste(a$new, "= rank of", a$col, if (length(a$by)) paste("within", paste(a$by, collapse = "+")) else ""),
      cross = paste(st$inputs, collapse = " x "), stats = paste(paste(a$vars, collapse = ", "), if (length(a$by)) paste("per", paste(a$by, collapse = "+")) else ""),
      table = paste(a$format, "of", paste(a$vars, collapse = ", ")), ratios = sprintf("%s: each %s vs %s", a$x, a$factor, a$ref),
      nlmeds = sprintf("%s layout, doses %s + observations %s", toupper(a$layout), st$inputs[1], st$inputs[2]), checks = "data checks",
      exclude = sprintf("%s rows where %s (%s)", if (identical(a$action, "remove")) "remove" else "flag", a$cond, a$reason), distinct = paste("remove duplicates", if (length(a$cols)) paste("on", paste(a$cols, collapse = ", ")) else ""),
      datetime = sprintf("%s from %s%s", a$new, a$date, if (nzchar(a$time %dt_or% "")) paste(" +", a$time) else ""), fill = sprintf("%s: %s", paste(a$cols, collapse = ", "), a$how),
      derive = paste(a$new %dt_or% "", a$what), recode = sprintf("%s: %d values recoded", a$col, length(a$from)), bin = sprintf("%s in classes at %s", a$col, paste(a$breaks, collapse = ", ")))

    sprintf("%s = %s(%s): %s", st$out, st$op, paste(st$inputs, collapse = ", "), det) }
  output$steps <- renderUI({ S <- rv$recipe$steps; if (!length(S)) return(dt_note("No step yet."))
    btn <- function(i, act, ic, ti) tags$a(href = "#", title = ti, class = "ms-1", onclick = sprintf("Shiny.setInputValue('%s', {i: %d, a: '%s'}, {priority: 'event'}); return false;", ns("st_act"), i, act), icon(ic))
    tags$ol(class = "small", lapply(seq_along(S), function(i) tags$li(step_txt(S[[i]]), if (nzchar(S[[i]]$note %dt_or% "")) tags$em(paste0(" (", S[[i]]$note, ")")),
      btn(i, "up", "arrow-up", "move up"), btn(i, "down", "arrow-down", "move down"), btn(i, "del", "xmark", "delete this step (and the steps that use it)")))) })
  observeEvent(input$st_act, { a <- input$st_act; r <- rv$recipe; S <- r$steps; i <- a$i
    if (a$a == "del") { gone <- S[[i]]$out; keep <- list(); for (j in seq_along(S)) { if (j == i) next; if (any(S[[j]]$inputs %in% gone)) gone <- c(gone, S[[j]]$out) else keep[[length(keep) + 1L]] <- S[[j]] }
      S <- keep; if (length(gone) > 1) showNotification(paste("Also removed:", paste(gone[-1], collapse = ", ")), type = "warning") }
    else { j <- if (a$a == "up") i - 1L else i + 1L; if (j < 1 || j > length(S)) return(); S[c(i, j)] <- S[c(j, i)]
      if (inherits(tryCatch(dt_run(modifyList(r, list(steps = S)), read_c, memo), error = function(e) e), "error")) { showNotification("Cannot move it there: a step would use a dataset not made yet.", type = "error"); return() } }
    r$steps <- S; rv$recipe <- r })
  output$log <- renderText(paste(res()$log, collapse = "\n"))
  # ---- the dataset shown
  shown <- reactive({ v <- input$view; if (identical(v, ".preview")) rv$preview else res()$data[[v %dt_or% ""]] })
  output$view_head <- renderUI({ d <- shown(); if (is.null(d)) return(dt_note("Add a file (panel 1)."))
    div(class = "small mb-2", sprintf("%d rows, %d columns", nrow(d), ncol(d)), if (identical(input$view, ".preview")) tags$b(class = "text-warning", " - preview: click 'Add the step' to keep it")) })
  # the snapshot after each step: what is new compared with the dataset the step started from
  step_of <- function(v) { if (identical(v, ".preview")) return(rv$pstep); for (s in rv$recipe$steps) if (identical(s$out, v) || (identical(s$op, "split") && startsWith(v, paste0(s$out, "_")))) return(s); NULL }
  news <- reactive({ v <- input$view %dt_or% ""; d <- shown(); s <- step_of(v); if (is.null(d) || is.null(s) || !length(s$inputs)) return(NULL); o <- res()$data[[s$inputs[1]]]; if (is.null(o)) return(NULL)
    if (s$op %in% c("stats", "table", "checks", "ratios")) return(NULL)                          # a report, not another version of the dataset
    list(from = s$inputs[1], z = tryCatch(dt_new(o, d, dt_renamed(list(steps = list(s)))), error = function(e) NULL)) })
  output$news <- renderUI({ n <- news(); if (is.null(n$z)) return(NULL); dt_news_ui(n$z, n$from) })
  output$stages <- renderUI({ D <- res()$data; if (length(D) < 2L) return(NULL); v <- input$view %dt_or% ""
    div(class = "small mb-2", tags$b("The dataset at each stage (click one): "), lapply(seq_along(D), function(i) { k <- names(D)[i]
      tagList(if (i > 1L) " ", tags$a(href = "#", class = paste("badge", if (k == v) "text-bg-primary" else "text-bg-light border"), style = "text-decoration: none;", onclick = sprintf("Shiny.setInputValue('%s', '%s', {priority: 'event'}); return false;", ns("stage"), k),
        sprintf("%d. %s: %d rows, %d columns", i, k, nrow(D[[i]]), ncol(D[[i]])))) })) })
  observeEvent(input$stage, updateSelectInput(session, "view", selected = input$stage))
  output$tbl <- DT::renderDT({ d <- shown(); req(d); dt_snap_table(d, news()$z) })
  output$cols <- DT::renderDT({ d <- shown(); req(d); u <- dt_units(d)
    ds0 <- dt_descriptions(rv$recipe)
    x <- data.frame(Column = names(d), Description = unname(ifelse(names(d) %in% names(ds0), ds0[names(d)], "")), Type = vapply(d, function(v) if (dt_is_num(v)) "number" else "text", ""), Unit = unname(ifelse(names(d) %in% names(u), u[names(d)], "")),
                    Missing = vapply(d, function(v) sum(is.na(v) | (is.character(v) & !nzchar(trimws(v)))), 0L), Values = vapply(d, function(v) length(unique(v[!is.na(v)])), 0L),
                    Range = vapply(d, function(v) if (dt_is_num(v) && any(is.finite(dt_num(v)))) paste(signif(range(dt_num(v), na.rm = TRUE), 4), collapse = " to ") else paste(utils::head(sort(unique(as.character(v[!is.na(v)]))), 4), collapse = ", "), ""),
                    check.names = FALSE)
    DT::datatable(x, rownames = FALSE, options = list(pageLength = 50, dom = "t")) })
  # ---- save / open
  observe({ f <- list.files(folder(), "\\.json$", full.names = TRUE); rv$saved_n
    updateSelectInput(session, "open_r", choices = stats::setNames(f, sub("\\.json$", "", basename(f)))) })
  observeEvent(input$save, { r <- rv$recipe; nm <- trimws(input$rname %dt_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { showNotification("The recipe name: letters, digits, _ . -", type = "error"); return() }
    if (!length(r$steps) && !length(r$sources)) { showNotification("Nothing to save yet.", type = "warning"); return() }
    if (!is.null(res()$err)) { showNotification(paste("The recipe has an error:", res()$err), type = "error"); return() }
    r$name <- nm; fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); jf <- dt_save(r, fd)
    sf <- file.path(fd, paste0(nm, ".R")); writeLines(dt_script(r, DT_FILE, fd), sf, useBytes = TRUE)
    D <- res()$data; outs <- setdiff(names(D), vapply(r$sources, `[[`, "", "name")); for (k in outs) dt_write(D[[k]], file.path(fd, paste0(nm, "_", k, ".csv")))
    rv$recipe <- r; rv$saved_n <- (rv$saved_n %dt_or% 0) + 1
    output$saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(jf), " (the recipe)"), tags$li(basename(sf), " (the R script: Source it to redo every step)"),
                                                                                  lapply(outs, function(k) tags$li(paste0(nm, "_", k, ".csv")))))) })
  observeEvent(input$open_go, { f <- input$open_r; if (!length(f) || !file.exists(f)) return()
    r <- tryCatch(dt_load(f), error = function(e) conditionMessage(e)); if (is.character(r)) { showNotification(r, type = "error"); return() }
    miss <- Filter(function(s) !file.exists(s$path), r$sources); rv$recipe <- r; rv$rules <- NULL; rv$pcols <- NULL; rv$preview <- NULL; updateTextInput(session, "rname", value = r$name)
    rv$done <- NULL; h <- r$step2; rv$ho <- if (!is.null(h) && file.exists(h$original %dt_or% "")) { mf <- paste0(tools::file_path_sans_ext(h$path), "_mapping.rds")   # the changes of a dataset of tab 2: go on with them
      c(h, list(mapping = if (file.exists(mf)) tryCatch(readRDS(mf), error = function(e) NULL))) }
    if (length(miss)) showNotification(paste("File not found:", paste(vapply(miss, `[[`, "", "path"), collapse = ", "), "- remove it and add the new file under the same name."), type = "warning", duration = 12) })
  observeEvent(input$clear, { rv$ho <- NULL; rv$done <- NULL; rv$recipe <- list(name = "my_data", sources = list(), steps = list()); rv$rules <- NULL; rv$pcols <- NULL; rv$preview <- NULL })
  observeEvent(input$use_mb, { k <- input$use_ds; D <- res()$data; if (is.null(D[[k %dt_or% ""]])) return()
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); f <- file.path(fd, paste0(rv$recipe$name %dt_or% "my_data", "_", k, ".csv")); dt_write(D[[k]], f)
    if (is.null(data_req)) { showNotification(paste("Written:", f), type = "message"); return() }
    data_req(normalizePath(f, winslash = "/")); showNotification(paste("Written and loaded in the Model builder:", basename(f)), type = "message")
    if (!is.null(ask_final)) ask_final(list(path = normalizePath(f, winslash = "/"), t = Sys.time())) })
})
DT_FILE <- if (exists("APP_DIR")) file.path(APP_DIR, "data_tools.R") else "data_tools.R"
#<<< QC whole file
