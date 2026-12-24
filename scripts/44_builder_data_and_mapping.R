###############################################################################################
#  QC STEP 44 - Model builder: files, dataset, mapping, results of a fit
#
#  Does:      Reads the dataset, proposes the mapping, reads the estimates of a fit, draws
#             the curve over the data.
#  Input:     Dataset (.csv), fit folders
#  Output:    The ##MAP line, the curve on the screen
#  Check:     The mapping proposed for each column (function mb_auto_map)
#
#  Source:    06_shiny_app/model_builder.R (copied word for word; do not edit here)
#
#  Functions: mb_slug, mb_long_path, mb_init_library, mb_is_owner, mb_sync_shared,
#             mb_share, mb_model_files, mb_model_text, mb_read_mmdl, mb_put_model,
#             mb_cores_desc, mb_write_host, mb_uniq, mb_word, mb_table, mb_add_dly,
#             mb_del_dly, mb_add_trans, mb_del_trans, mb_cov_guess, mb_nm_wide,
#             mb_pml_covs, mb_pml_io, mb_map_model, mb_dose_lead, mb_auto_map,
#             mb_dosing_problem, mb_get, mb_pred_choices, mb_strata_cols, mb_strata_cand,
#             mb_last_fit, mb_fit_ntransit, mb_take_est, mb_add_cat, mb_drop_cat,
#             mb_cat_recode, mb_has_cat, mb_curve_win, mb_curve_plot
###############################################################################################

#>>> QC piece B01: lines 1-620 of model_builder.R
###############################################################################
#  model_builder.R - GRAPHICAL MODEL BUILDER (Phoenix-style) for the app, on the generic core
#  model_graph.R (source that file first).
#
#  Library -> graphical -> code:
#    1. open a model from the LIBRARY (built-in models + your own) or start empty
#    2. change it graphically: compartments (any number, any name), flows (clearance, first-order,
#       Michaelis-Menten, distribution, your own rate expression; to a compartment or elimination;
#       arrival factor), dose points (infusion, lag, bioavailability, dose clock, dataset column),
#       responses (observed variable = dataset column, PREDICTED value = any expression), derived
#       variables, parameters (initial value, random effect, bounds, freeze). Drag the boxes; click
#       a box to edit it.
#    3. last fine tuning: edit the PML by hand
#  Save -> ~/PK_workflow/model_builder ("my models") or ~/PK_workflow/model_library; step 3 fits it
#  ("Use a model from the library / the Model builder"): mapping, sliders, fit, GOF, VPC.
#  No extra package (shiny + jsonlite, which comes with shiny).
###############################################################################

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a
MB_HOME <- if (exists("pkwf_root", mode = "function")) pkwf_root() else file.path(normalizePath("~", winslash = "/", mustWork = FALSE), "PK_workflow")
MB_DIR  <- file.path(MB_HOME, "model_builder")
MB_LIB  <- file.path(MB_HOME, "model_library")

MB_FLOW_TYPES <- c("Clearance  (Cl x C)" = "cl", "First-order rate  (k x A)" = "k",
                   "Michaelis-Menten  (Vmax x C / (Km + C))" = "mm", "Distribution, both ways  (Q x (C1 - C2))" = "dist",
                   "Your own rate expression" = "expr")
MB_ERR <- c("Additive + proportional" = "comb", "Proportional" = "prop", "Additive" = "add", "Log-additive (exponential)" = "log",
            "Power: SD = sigma x prediction^power" = "pow")
MB_BQL <- c("None (all observations used as values)" = "", "BQL flag column (M3): <Obs>BQL = 1 below the LLOQ" = "flag", "One fixed LLOQ (M3)" = "fixed")
MB_ROLE <- c(volume = "volume", ka = "absorption rate", k = "rate constant", cle = "elimination clearance", clf = "formation clearance",
             dist = "distribution clearance", mm = "Michaelis-Menten", custom = "used in your expressions")

mb_slug <- function(x) { s <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^A-Za-z0-9]+", "_", x))); if (nzchar(s)) s else "my_model" }

# the longest path of a fit (the model name is in it 3 times: run folder, fit folder, fit file; or 2 times + the engine folder):
# Windows stops at 260 characters, then the fit file is not saved. NULL = fine, else the message
mb_long_path <- function(runs, stem, max = 255L) { if (.Platform$OS.type != "windows") return(NULL)
  b <- nchar(normalizePath(runs, winslash = "/", mustWork = FALSE)); n <- nchar(stem); len <- max(b + 3L * n + 44L, b + 2L * n + 70L); if (len <= max) return(NULL)
  sprintf("The model name is too long for Windows (%d characters): the fit file could not be saved. Give a name of at most %d characters (Model name, above).",
          n, max(1L, min((max - b - 44L) %/% 3L, (max - b - 70L) %/% 2L))) }

# the library starts with the built-in models (written once; delete or change them as you like)
mb_init_library <- function() {
  dir.create(MB_LIB, recursive = TRUE, showWarnings = FALSE)
  try(mb_sync_shared(), silent = TRUE)
  mk <- file.path(MB_LIB, ".builtin_models_v9")             # new version -> the NEW built-ins are added (existing files kept)
  if (file.exists(mk)) return(invisible())
  # v5: PK/PD combinations are built on demand (PK model + PD model): remove the old fixed combinations IF unchanged
  # v6: the first-order + zero-order split renamed (ONE dose split) + its 2-compartment version: the old copy removed IF unchanged
  # v7: the continuous-time Markov models (MG_MKV_TEMPLATES); a built-in you deleted before is not written again
  # v8: the Markov models with the corrected first visit (mg_mkv_pml): the old copy is written again IF unchanged
  # v9: the gamma / inverse Gaussian delay absorption models (delayInfCpt): new entries, nothing else touched
  # (unchanged = not modified after the library was last written, or same text as the old built-in)
  old_mk <- list.files(MB_LIB, "^\\.builtin_models_v", all.files = TRUE, full.names = TRUE)
  t_mk <- if (length(old_mk)) max(file.mtime(old_mk)) else NA
  for (nm in names(MG_OLD_COMBOS)) { f <- file.path(MB_LIB, paste0(mb_slug(nm), ".mdl")); if (!file.exists(f)) next
    same <- !is.na(t_mk) && file.mtime(f) <= t_mk + 5
    if (!same) { tf <- tempfile(fileext = ".mdl")
      same <- !inherits(try(mg_write(MG_OLD_COMBOS[[nm]](), tf), silent = TRUE), "try-error") &&
              identical(readLines(f, warn = FALSE), readLines(tf, warn = FALSE)); unlink(tf) }
    if (same) unlink(f) }
  had <- if (length(old_mk)) unlist(lapply(old_mk[which.max(file.mtime(old_mk))], readLines, warn = FALSE)) else character(0)
  for (nm in intersect(names(MG_MKV_TEMPLATES), had)) { f <- file.path(MB_LIB, paste0(mb_slug(nm), ".mdl"))
    if (file.exists(f) && !is.na(t_mk) && file.mtime(f) <= t_mk + 5) { unlink(f); had <- setdiff(had, nm) } }
  B <- c(MG_TEMPLATES, MG_MKV_TEMPLATES)
  for (nm in setdiff(names(B), had)) { f <- file.path(MB_LIB, paste0(mb_slug(nm), ".mdl")); if (file.exists(f)) next
    try({ m <- B[[nm]](); mg_write(m, f, if (nm %in% names(MG_MKV_TEMPLATES)) mg_mkv_pos(m)) }, silent = TRUE) }
  writeLines(names(B), mk)
}
# ---- MODELS SHARED WITH THE CONSULTANTS: the owner of the app puts a graphical model (drawing, names, initial values; no dataset)
# in 06_shiny_app/shared_models/ with the button "Share with the consultants"; the next build packs it, and it appears in the
# Library of every user. The owner's computer = the one with the workshop folder (MB_DEV, written by the build).
MB_DEV <- Sys.getenv("PKWF_DEV_DIR", "")
mb_is_owner <- function() nzchar(MB_DEV) && dir.exists(file.path(MB_DEV, "06_shiny_app")) && file.exists(file.path(MB_DEV, "06_shiny_app", "build_single_file.R"))
# the shared models of this version -> the Library. A copy you changed or deleted is left alone; an unchanged copy follows the shared
# model; your own model of the same name is kept (the shared one is then <name>_shared). What was installed: .shared_models.csv
mb_sync_shared <- function(src = file.path(get0("APP_DIR", ifnotfound = getwd()), "shared_models"), lib = MB_LIB, owner = mb_is_owner()) {
  if (owner || !dir.exists(src)) return(invisible(character(0)))
  li <- file.path(src, "LIST.txt"); fl <- if (file.exists(li)) readLines(li, warn = FALSE) else list.files(src, "[.]mdl$")
  fl <- fl[nzchar(fl) & file.exists(file.path(src, fl))]; if (!length(fl)) return(invisible(character(0)))
  md5 <- function(f) unname(tools::md5sum(f)); rf <- file.path(lib, ".shared_models.csv")
  R <- if (file.exists(rf)) utils::read.csv(rf, colClasses = "character") else data.frame(shared = character(0), file = character(0), md5 = character(0))
  new <- character(0)
  for (f in fl) { s <- md5(file.path(src, f)); k <- match(f, R$shared)
    if (is.na(k)) { to <- f; st <- sub("[.]mdl$", "", f); j <- 1L
      while (file.exists(file.path(lib, to)) && md5(file.path(lib, to)) != s) { to <- paste0(st, "_shared", if (j > 1L) j, ".mdl"); j <- j + 1L }
      if (file.exists(file.path(lib, to)) || file.copy(file.path(src, f), file.path(lib, to))) { R[nrow(R) + 1L, ] <- c(f, to, s); new <- c(new, to) }
    } else { d <- file.path(lib, R$file[k]); if (!file.exists(d) || md5(d) != R$md5[k] || R$md5[k] == s) next
      if (file.copy(file.path(src, f), d, overwrite = TRUE)) { R$md5[k] <- s; new <- c(new, R$file[k]) } } }
  if (length(new)) utils::write.csv(R, rf, row.names = FALSE)
  invisible(new) }
# the owner shares model m: written in the app folder, numbers rounded to one digit when asked (values fitted on a client's data)
mb_share <- function(m, pos, name, round1 = TRUE, dev = MB_DEV) {
  if (round1) { s1 <- function(v) ifelse(is.finite(v), signif(v, 1), v); m$pars$value <- s1(m$pars$value); m$pars$omega <- s1(m$pars$omega)
    m$obs$sd <- s1(m$obs$sd); m$obs$psd <- s1(m$obs$psd); if (NROW(m$covrel)) m$covrel$init <- s1(m$covrel$init); if (NROW(m$ocov)) m$ocov$value <- 0 }
  d <- file.path(dev, "06_shiny_app", "shared_models"); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(d, paste0(mb_slug(name), ".mdl")); mg_write(m, f, pos); f }
# models you can open: list(Library = c(label = file), "My models" = ...)
mb_model_files <- function() {
  one <- function(d) { f <- list.files(d, "\\.(mdl|mmdl)$", full.names = TRUE); if (!length(f)) return(character(0))
    f <- f[order(file.mtime(f), decreasing = TRUE)]
    stats::setNames(f, paste0(gsub("_", " ", sub("\\.(mdl|mmdl)$", "", basename(f))),
                              ifelse(grepl("\\.mmdl$", f), "  (.mmdl = model + dataset + mapping)", ""))) }
  lib <- one(MB_LIB); if (length(lib)) lib <- lib[order(ifelse(grepl("^PK", names(lib)), 1, ifelse(grepl("^Markov", names(lib)), 3, 2)), names(lib))]      # PK first, Markov last     # empty library folder: no names (order(NULL) failed)
  out <- list(); if (length(lib)) out[["Library"]] <- lib; mine <- one(MB_DIR); if (length(mine)) out[["My models"]] <- mine
  out
}
# the PML lines of a model file (.mdl whole, .mmdl: its ##MODEL block)
mb_model_text <- function(f) { txt <- tryCatch(readLines(f, warn = FALSE), error = function(e) NULL)
  if (grepl("\\.mmdl$", f) && length(txt)) { a <- grep("^##MODEL", txt); b <- grep("^##", txt)
    if (length(a)) txt <- txt[seq_len((if (length(b <- b[b > a[1]])) b[1] - 1L else length(txt)) - a[1]) + a[1]] }
  txt }
# a .mmdl: dataset (##DATA, relative to the .mmdl folder or absolute) and mapping (##MAP model=column ...)
mb_read_mmdl <- function(f) { l <- readLines(f, warn = FALSE)
  dl <- grep("^##DATA", l, value = TRUE); data <- NULL
  if (length(dl)) { p <- gsub('^"|"$', "", trimws(sub("^##DATA", "", dl[1])))
    if (nzchar(p)) data <- if (grepl("^([A-Za-z]:|/|\\\\)", p)) p else file.path(dirname(f), p) }
  i <- grep("^##MAP", l); map <- character(0)
  if (length(i)) { j <- i[1]; txt <- sub("^##MAP", "", l[j])     # the mapping may go on over the next lines until the next ##
    while (j < length(l) && !grepl("^##", l[j + 1L])) { j <- j + 1L; txt <- paste(txt, l[j]) }
    m <- regmatches(txt, gregexpr("[A-Za-z_][A-Za-z0-9_]*\\s*=\\s*[^ =\t]+", txt))[[1]]
    if (length(m)) map <- stats::setNames(gsub('"', "", trimws(sub("^[^=]*=", "", m))), trimws(sub("=.*$", "", m))) }
  # ##COLDEF reset("COL", c(low, high)) -> the reset column (the mapping item RESET; the range is proposed again from the data)
  rl <- grep("^\\s*reset\\s*\\(", l, value = TRUE)
  if (length(rl)) { rc <- sub("^\\s*reset\\s*\\(\\s*[\"']?([^\"',]+)[\"']?.*$", "\\1", rl[1]); map["RESET"] <- trimws(rc) }
  # cores: the .mmdl format has no cores block -> we keep them in the header ("##Description: ... cores: 4 ...")
  cl <- grep("^##Description:.*\\bcores:\\s*[0-9]+", l, value = TRUE, ignore.case = TRUE)
  cores <- if (length(cl)) as.integer(sub(".*\\bcores:\\s*([0-9]+).*", "\\1", cl[1], ignore.case = TRUE)) else NA_integer_
  list(data = if (!is.null(data)) normalizePath(data, winslash = "/", mustWork = FALSE), map = map, cores = cores) }
# the lines of a .mmdl with another model (## blocks kept). Its mapping: what the new model still uses, plus the new names;
# map = its mapping before, mp = the mapping of the builder, words = the names used by the model before
mb_put_model <- function(l, model, map, mp, words) {
  i <- grep("^##MODEL", l)[1]; if (is.na(i)) stop("no ##MODEL block in this file"); e <- grep("^##", l); e <- e[e > i][1]; if (is.na(e)) e <- length(l) + 1L
  now <- mg_ids(sub("#.*$", "", model)); gone <- setdiff(words, now)
  base <- function(n) sub("(_Rate|_Duration|BQL)$", "", n); keep <- map[!base(names(map)) %in% gone]
  mp <- mp[names(mp) != "RESET"]; new <- c(keep[names(keep) != "RESET"], mp[!names(mp) %in% names(map)])
  l <- c(l[seq_len(i)], model, "", if (e <= length(l)) l[e:length(l)])
  if (!identical(new, map[names(map) != "RESET"])) { j <- grep("^##MAP", l)[1]; if (is.na(j)) stop("no ##MAP line in this file"); k <- j
    while (k < length(l) && nzchar(trimws(l[k + 1L])) && !grepl("^##", l[k + 1L])) k <- k + 1L        # a mapping over several lines
    l <- c(l[seq_len(j - 1L)], paste0("##MAP  ", paste(paste0(names(new), "=", new), collapse = " ")), l[seq_len(length(l) - k) + k]) }
  l }
# the cores in the .mmdl header (the format has no cores block; read back by mb_read_mmdl)
mb_cores_desc <- function(stem, what, RS) sprintf("##Description: %s - %s %s - cores: %d (%s; engine/Pirana: %s_nlme_host.json, Pirana NLME host cores_number = %d)",
  stem, what, format(Sys.time(), "%Y-%m-%d %H:%M"), RS$cores, if (RS$cores > 1L) "MPI" else "no parallelization", stem, RS$cores)
# <stem>_nlme_host.json (the cores, as RsNLME run_metamodel(nlme_hostPath = ...) reads them) + RUN_<stem>.bat next to the .mmdl
mb_write_host <- function(dir, stem, RS) {
  json <- file.path(dir, paste0(stem, "_nlme_host.json"))
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', '  "os": "Windows",',
               sprintf('  "parallel_mode": "%s",', RS$mode), sprintf('  "cores_number": "%d"', RS$cores), "}"), json)
  rs <- normalizePath(file.path(R.home("bin"), "Rscript.exe"), winslash = "\\", mustWork = FALSE)
  writeLines(c("@echo off", sprintf("REM  Runs %s.mmdl with %d core(s) (cores_number in %s_nlme_host.json).", stem, RS$cores, stem),
               "cd /d \"%~dp0\"",
               sprintf("\"%s\" -e \"Certara.RsNLME::run_metamodel('%s.mmdl', directoryToRun = file.path(getwd(), 'run_%s'), nlme_hostPath = file.path(getwd(), '%s_nlme_host.json'))\"",
                       rs, stem, stem, stem), "pause"), file.path(dir, paste0("RUN_", stem, ".bat")))
  invisible(json) }
mb_uniq <- function(base, have, plain = TRUE) { if (plain && !base %in% have) return(base); k <- 2L
  while (paste0(base, k) %in% have) k <- k + 1L; paste0(base, k) }
mb_word <- function(x, old, new) if (!length(x)) x else gsub(sprintf("(?<![A-Za-z0-9_])%s(?![A-Za-z0-9_])", old), new, x, perl = TRUE)

# a table of rows with edit / remove links (they send input$rowact = list(what, i, act))
mb_table <- function(ns, what, head, rows) {
  if (!length(rows)) return(div(class = "text-muted small mb-2", "None yet."))
  act <- function(i, a) sprintf("Shiny.setInputValue('%s', {what:'%s', i:%d, act:'%s', n:Math.random()}, {priority:'event'}); return false;",
                                ns("rowact"), what, i, a)
  tags$table(class = "table table-sm small mb-2", style = "vertical-align: middle;",
    tags$thead(tags$tr(lapply(c(head, ""), tags$th))),
    tags$tbody(lapply(seq_along(rows), function(i) tags$tr(lapply(rows[[i]], tags$td),
      tags$td(style = "white-space: nowrap; text-align: right;",
              tags$a(href = "#", onclick = act(i, "edit"), title = "Edit", icon("pen")), HTML("&nbsp;&nbsp;"),
              tags$a(href = "#", onclick = act(i, "del"), title = MB_DEL_TIP[[what]], style = "color:#c0392b", icon("xmark")))))))
}
MB_DEL_TIP <- c(cmts = "Remove this compartment WITH its flows, dose point and the responses that use it",
                flows = "Remove this flow (arrow) only - the compartments stay", doses = "Remove this dose point only",
                obs = "Remove this response only", defs = "Remove this variable only", tabs = "Remove this output table",
                covs = "Remove this covariate WITH its relationships", covrel = "Remove this relationship only",
                trans = "Remove this transit statement (the compartment and its dose point stay)",
                dly = "Remove this distributed delay (the compartment and its dose point stay)")
# add a PML distributed delay (delayInfCpt) on compartment cmt: the dose arrives there after a delay drawn from
# dist (Gamma / InverseGaussian / Weibull). Parameters MDT<sfx> (mean delay time) and Ntr<sfx> (Gamma / Weibull:
# shape - 1; inverse Gaussian: the shape is written Dn<sfx> = Ntr<sfx> + 1, so the spread is the same as a chain
# of Ntr + 1 transit stages in every distribution). Returns the model or a message.
mb_add_dly <- function(m, cmt, dist = "Gamma", mdt0 = 1, ntr0 = 1, sfx = "1") {
  if (nzchar(sfx) && !grepl("^[A-Za-z0-9_]+$", sfx)) return("The name suffix: letters, digits or _ only.")
  if (!dist %in% MG_DIST) return("Choose Gamma, InverseGaussian or Weibull.")
  dl <- mg_dly(m); if (cmt %in% dl$cmt) return(paste(cmt, "already has a distributed delay (remove it first)."))
  if (cmt %in% mg_trans(m)$cmt) return(paste(cmt, "already has a transit statement (remove it first)."))
  mdt <- paste0("MDT", sfx); ntr <- paste0("Ntr", sfx); dn <- paste0("Dn", sfx)
  taken <- c(m$cmts$name, m$cmts$conc[nzchar(m$cmts$conc)], m$obs$name, m$defs$name)
  if (any(c(mdt, ntr, if (dist == "InverseGaussian") dn) %in% taken))
    return(sprintf("%s / %s already used in the model: give another name suffix.", mdt, ntr))
  mdt0 <- suppressWarnings(as.numeric(mdt0)); if (!is.finite(mdt0) || mdt0 <= 0) mdt0 <- 1
  ntr0 <- suppressWarnings(as.numeric(ntr0)); if (!is.finite(ntr0) || ntr0 < 0) ntr0 <- 1
  if (dist == "InverseGaussian") m <- mg_add_def(m, dn, sprintf("%s + 1", ntr))
  m <- mg_add_dly(m, cmt, mdt, if (dist == "InverseGaussian") dn else ntr, dist)
  m <- mg_set_par(m, mdt, value = mdt0, lower = 0, eta = TRUE, omega = 0.1)
  m <- mg_set_par(m, ntr, value = ntr0, lower = 0, upper = 49, eta = FALSE)
  m
}
# remove distributed delay i (and its Dn = Ntr + 1 expression if nothing else uses it)
mb_del_dly <- function(m, i) {
  dl <- mg_dly(m); r <- dl[i, ]; m$dly <- dl[-i, , drop = FALSE]; rownames(m$dly) <- NULL
  k <- which(m$defs$name == r$shape)
  if (length(k)) { rest <- c(m$flows$expr, m$doses$lag, m$doses$bio, m$obs$pred, m$defs$expr[-k], m$trans$mtt, m$trans$ntr, mg_dly(m)$mdt, mg_dly(m)$shape)
    if (!r$shape %in% mg_ids(rest)) m$defs <- m$defs[-k, , drop = FALSE] }
  m
}
# add a PML transit statement on compartment cmt: par = "ktr" -> parameters Ntr, Ktr and MTT = (Ntr + 1) / Ktr (derived);
# "mtt" -> parameters Ntr, MTT. sfx = name suffix (a second transit statement: Ntr2, Ktr2, MTT2). Returns the model or a message.
mb_add_trans <- function(m, cmt, par = "ktr", ntr0 = 3, rate0 = 1, sfx = "") {
  if (nzchar(sfx) && !grepl("^[A-Za-z0-9_]+$", sfx)) return("The name suffix: letters, digits or _ only.")
  tr <- mg_trans(m); if (cmt %in% tr$cmt) return(paste(cmt, "already has a transit statement (remove it first)."))
  ntr <- paste0("Ntr", sfx); mtt <- paste0("MTT", sfx); ktr <- paste0("Ktr", sfx)
  taken <- c(m$cmts$name, m$cmts$conc[nzchar(m$cmts$conc)], m$obs$name, setdiff(m$defs$name, mtt))
  if (any(c(ntr, mtt, if (par == "ktr") ktr) %in% c(taken, tr$ntr, tr$mtt)))
    return(sprintf("%s / %s already used in the model: give a name suffix (e.g. 2 -> %s2, %s2).", ntr, mtt, "Ntr", "MTT"))
  ntr0 <- suppressWarnings(as.numeric(ntr0)); if (!is.finite(ntr0) || ntr0 < 0) ntr0 <- 3
  rate0 <- suppressWarnings(as.numeric(rate0)); if (!is.finite(rate0) || rate0 <= 0) rate0 <- 1
  if (par == "ktr") {
    m$defs <- m$defs[m$defs$name != mtt, , drop = FALSE]
    m <- mg_add_def(m, mtt, sprintf("(%s + 1) / %s", ntr, ktr))
    m <- mg_set_par(m, ktr, value = rate0, lower = 0, eta = TRUE, omega = 0.1)
  } else m <- mg_set_par(m, mtt, value = rate0, lower = 0, eta = TRUE, omega = 0.1)
  m <- mg_set_par(m, ntr, value = ntr0, lower = 0, upper = 49, eta = FALSE)
  m$trans <- rbind(tr, mg_df(cmt = cmt, mtt = mtt, ntr = ntr)); rownames(m$trans) <- NULL
  m
}
# PD models (MB_PD_DIRECT, MB_PD_INDIRECT, mb_add_pd): in model_graph.R (the automatic PK/PD route of tab 3 uses them too)
# the Library's two lists: every PK built-in x every PD model (value "kind:model"), combined on demand
MB_LIB_PK <- names(MG_TEMPLATES)
MB_LIB_PD <- list("No PD (PK only)" = c("No PD (PK only)" = "none"),
                  "Direct effect" = stats::setNames(paste0("direct:", MB_PD_DIRECT), names(MB_PD_DIRECT)),
                  "Indirect response" = stats::setNames(paste0("indirect:", MB_PD_INDIRECT), paste("Indirect response", names(MB_PD_INDIRECT))),
                  "Growth, tolerance, feedback" = stats::setNames(paste0("dyn:", MG_PD_DYN), names(MG_PD_DYN)))
# remove transit statement i (and its derived MTT = (Ntr + 1) / Ktr if nothing else uses it)
mb_del_trans <- function(m, i) {
  tr <- mg_trans(m); r <- tr[i, ]; m$trans <- tr[-i, , drop = FALSE]; rownames(m$trans) <- NULL
  k <- which(m$defs$name == r$mtt)
  if (length(k) && grepl(sprintf("\\b%s\\b", r$ntr), m$defs$expr[k[1]])) {
    rest <- c(m$flows$expr, m$doses$lag, m$doses$bio, m$obs$pred, m$defs$expr[-k], m$trans$mtt, m$trans$ntr)
    if (!r$mtt %in% mg_ids(rest)) m$defs <- m$defs[-k, , drop = FALSE] }
  m
}
# a first guess for a covariate column: occasion (OCC / VISIT / PERIOD ...), categorical (few integer values) or
# continuous; center = median of the subjects' values; levels from the data; reference = the most frequent level
mb_cov_guess <- function(name, x = NULL, id = NULL) {
  g <- list(type = "cont", center = "", levels = "", ref = "")
  if (grepl("^(OCC|OCCASION|VISIT|PERIOD|PER|CYCLE)", toupper(name))) g$type <- "occ"
  if (is.null(x)) return(g)
  v <- suppressWarnings(as.numeric(as.character(x))); u <- sort(unique(v[is.finite(v)]))
  if (g$type == "cont" && length(u) && length(u) <= 6 && all(u == round(u))) g$type <- "cat"
  if (g$type == "cont") { s <- if (!is.null(id)) v[!duplicated(id)] else v                  # one value per subject
    g$center <- format(signif(stats::median(s, na.rm = TRUE), 4), scientific = FALSE, trim = TRUE) }
  else { g$levels <- paste(u, collapse = ","); tb <- table(v[is.finite(v)]); g$ref <- if (g$type == "cat") names(tb)[which.max(tb)] else "" }
  g
}

MB_JS <- "
(function(){ if (window.mgDragInit) return; window.mgDragInit = true; var st = null;
  function pt(svg, e){ var p = svg.createSVGPoint(); p.x = e.clientX; p.y = e.clientY; return p.matrixTransform(svg.getScreenCTM().inverse()); }
  document.addEventListener('mousedown', function(e){ var g = e.target.closest ? e.target.closest('.mg-node') : null; if (!g) return;
    st = {g: g, svg: g.ownerSVGElement, p0: pt(g.ownerSVGElement, e), dx: 0, dy: 0}; e.preventDefault(); });
  document.addEventListener('mousemove', function(e){ if (!st) return; var p = pt(st.svg, e); st.dx = p.x - st.p0.x; st.dy = p.y - st.p0.y;
    st.g.setAttribute('transform', 'translate(' + st.dx + ',' + st.dy + ')'); });
  document.addEventListener('mouseup', function(e){ if (!st) return; var s = st; st = null; var moved = Math.abs(s.dx) + Math.abs(s.dy) > 3;
    Shiny.setInputValue(s.g.getAttribute('data-drag'), {name: s.g.getAttribute('data-name'), dx: moved ? s.dx : 0, dy: moved ? s.dy : 0,
                        click: !moved, n: Math.random()}, {priority: 'event'}); });
  if (window.Shiny && Shiny.addCustomMessageHandler) Shiny.addCustomMessageHandler('mb_scroll', function(id){
    setTimeout(function(){ var e = document.getElementById(id); if (e) e.scrollIntoView({behavior: 'smooth', block: 'start'}); }, 900); });
})();"

# ---------------------------------------------------------------------------- DATA helpers
# a NONMEM file (ID TIME AMT DV CMT, EVID or MDV) -> RsNLME format: one dose column per dose compartment (AMT_CMT<k>)
# and one observation column per response (DV_DVID<k>, else DV_CMT<k>); the other columns (covariates) are kept.
# NULL when the file is already in RsNLME format.
mb_nm_wide <- function(d) {
  u <- toupper(names(d)); col <- function(x) names(d)[match(x, u)]
  if (!all(c("AMT", "DV", "CMT") %in% u) || !any(c("EVID", "MDV") %in% u)) return(NULL)
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  amt <- num(d[[col("AMT")]]); cmt <- num(d[[col("CMT")]]); dv <- num(d[[col("DV")]])
  ev <- if ("EVID" %in% u) num(d[[col("EVID")]]) else ifelse(num(d[[col("MDV")]]) == 1 & is.finite(amt) & amt > 0, 1, 0)
  mdv <- if ("MDV" %in% u) num(d[[col("MDV")]]) else as.numeric(ev != 0)
  isd <- ev %in% c(1, 4) & is.finite(amt) & amt > 0; iso <- ev == 0 & mdv %in% 0
  key <- if ("DVID" %in% u && any(num(d[[col("DVID")]])[iso] > 0, na.rm = TRUE)) paste0("DV_DVID", num(d[[col("DVID")]])) else paste0("DV_CMT", cmt)
  drop <- c(col(c("AMT", "DV", "CMT", "EVID", "MDV")), if ("DVID" %in% u) col("DVID")); drop <- drop[!is.na(drop)]
  w <- d[, setdiff(names(d), drop), drop = FALSE]
  for (k in sort(unique(cmt[isd]))) { v <- rep(NA_real_, nrow(d)); i <- isd & cmt == k; v[i] <- amt[i]; w[[paste0("AMT_CMT", k)]] <- v }
  ks <- unique(key[iso]); ks <- ks[order(suppressWarnings(as.numeric(sub("^DV_(DVID|CMT)", "", ks))))]   # DV_CMT2 before DV_CMT3 (not the order met)
  for (k in ks) { v <- rep(NA_real_, nrow(d)); i <- iso & key == k; v[i] <- dv[i]; w[[k]] <- v }
  w$MDV <- as.integer(!iso)
  w[isd | iso, , drop = FALSE]
}
# covariates the PML reads from the dataset: covariate(X), fcovariate(X), covariate(X())
mb_pml_covs <- function(txt) {
  m <- unlist(regmatches(txt, gregexpr("\\b(f?covariate)\\s*\\(([^)]*\\)?)\\)", txt)))
  v <- unlist(lapply(sub("^f?covariate\\s*\\((.*)\\)$", "\\1", m), function(x) strsplit(gsub("\\(\\)", "", x), ",")[[1]]))
  unique(trimws(v[nzchar(trimws(v))]))
}
# automatic mapping: model name -> dataset column (same name first; NONMEM-converted columns in order)
# hints: the columns identified in step 3 (id, time, mdv, doses, resps) - used before the name rules
# dose points and responses of ANY PML text (a model written by hand, Phoenix or textual): dosepoint(A, ...) /
# dosepoint1 / dosepoint2; observe(X = ...), multi(X, ...), count(X, ...), LL(X, ...), event(X, ...)
mb_pml_io <- function(txt) { x <- gsub("(#|//)[^\n]*", "", paste(txt, collapse = "\n")); x <- gsub("/\\*.*?\\*/", " ", x, perl = TRUE)
  g <- function(re) unique(unlist(lapply(regmatches(x, gregexpr(re, x, perl = TRUE))[[1]], function(s) sub(re, "\\2", s, perl = TRUE))))
  list(doses = g("\\b(dosepoint[12]?)\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)"),
       obs = unique(c(g("\\b(observe)\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*="), g("\\b(multi|count|LL|event|ordinal)\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*,")))) }
# the model whose names are mapped: the graphical model, or - when the PML is edited by hand - the dose points and
# responses of the text (the graphical model's own dosing columns kept for the dose points it shares)
mb_map_model <- function(m, txt = NULL) { if (is.null(txt)) return(m); io <- mb_pml_io(txt)
  if (!length(io$doses) && !length(io$obs)) return(m)
  d <- mg_empty()$doses; for (a in io$doses) { k <- match(a, m$doses$cmt)
    d <- rbind(d, if (!is.na(k)) m$doses[k, , drop = FALSE] else mg_df(cmt = a, inf = FALSE, lag = "", bio = "", clock = FALSE, col = "", dur = "")) }
  o <- mg_empty()$obs; for (b in io$obs) { k <- match(b, m$obs$name)
    o <- rbind(o, if (!is.na(k)) m$obs[k, , drop = FALSE] else mg_df(name = b, pred = "", err = "add", sd = NA_real_, psd = NA_real_)) }
  m$doses <- d; m$obs <- o
  # hand-written observe(Obs = ..., bql) (flag form, no fixed LLOQ): the <Obs>BQL column must be mapped too
  for (s in grep("^\\s*observe\\s*\\(.*,\\s*bql\\s*\\)", unlist(strsplit(paste(txt, collapse = "\n"), "\n")), value = TRUE)) {
    b <- sub("^\\s*observe\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", s); if (b %in% m$obs$name) m <- mg_set_oopt(m, b, bql = "flag") }
  m }
# dose points that read the column of ANOTHER dose point (the parts of a split dose): part -> first part
mb_dose_lead <- function(m) { d <- m$doses; if (is.null(d) || !NROW(d) || is.null(d$col)) return(character(0))
  k <- which(!is.na(d$col) & nzchar(d$col) & d$col != d$cmt & d$col %in% d$cmt); k <- k[!d$col[k] %in% d$cmt[k]]; stats::setNames(d$col[k], d$cmt[k]) }
mb_auto_map <- function(m, cols, covs = character(0), hints = NULL) {
  ci <- function(x) { j <- match(tolower(x), tolower(cols)); if (is.na(j)) "" else cols[j] }
  f1 <- function(c) { for (x in c) { h <- ci(x); if (nzchar(h)) return(h) }; "" }   # first candidate found, any upper / lower case
  # time: only a first guess (the user picks any column in the Mapping). Never TAD: it restarts at each dose.
  out <- c(id = f1(c(hints$id, "ID", "SUBJ", "SUBJECT", "USUBJID")), time = f1(c(hints$time, "TIME", "TAFD", "ATFD", "TSFD", "ATIME")))
  ac <- unique(c(intersect(hints$doses, cols), grep("^AMT_CMT", cols, value = TRUE)))
  oc <- unique(c(intersect(hints$resps, cols), grep("^DV_(DVID|CMT)", cols, value = TRUE)))
  ld <- mb_dose_lead(m); nk <- 0L                               # parts of a split dose: the column of their first part (after the loop)
  # one extravascular dose in the model and one in the dataset, written differently (Aa1 of a Guided model, Aa of the dataset): the same doses
  xm <- unique(grep("^Aa[0-9]*$", m$doses$col, value = TRUE)); xd <- grep("^Aa([0-9]+|_.*)?$", cols, value = TRUE); same_ev <- length(xm) == 1L && length(xd) == 1L
  for (k in seq_len(nrow(m$doses))) { d <- m$doses$cmt[k]; h <- m$doses$col[k]; if (same_ev && h == xm) h <- xd; if (d %in% names(ld)) { out[d] <- if (h %in% cols) h else ""; next }
    nk <- nk + 1L
    v <- if (h %in% cols) h else if (d %in% cols) d else if (nzchar(ci(d))) ci(d) else if (length(ac) >= nk) ac[nk] else if (length(ac)) ac[1] else ""
    # the usual dose column (AMT ...) for the FIRST dose point when nothing else was found (a second dose point = another
    # route usually reads another column: left to the user)
    if (!nzchar(v) && nk == 1L) for (nm in c("AMT", "AMOUNT", "DOSEAMT", "DOSE_AMT")) { v <- ci(nm); if (nzchar(v)) break }
    out[d] <- v }
  for (d in names(ld)) if (!nzchar(out[[d]])) out[d] <- out[[ld[[d]]]]
  for (k in seq_len(nrow(m$obs))) { o <- m$obs$name[k]
    left <- setdiff(oc, out); v <- if (o %in% cols) o else if (nzchar(ci(o))) ci(o) else if (length(left)) left[1] else ""
    # the concentration of the model (CObs, C1Obs, CpObs ...): the usual concentration columns when no column has its name
    if (!nzchar(v) && grepl("^C[A-Za-z0-9]*Obs$", o) && !any(grepl("^C[A-Za-z0-9]*Obs$", names(out))))
      for (nm in c("CONC", "CP", "CONCENTRATION", "PLASMA", "DV", "OBS", "Y")) { x <- ci(nm); if (nzchar(x) && !x %in% out) { v <- x; break } }
    out[o] <- v }
  for (o in mg_bql_flag_obs(m)) { v <- ""                       # BQL flag column of a response: <Obs>BQL, <column>BQL, BQL, BLQ, CENS ...
    for (nm in c(paste0(o, "BQL"), paste0(out[[o]] %||% "", "BQL"), paste0(out[[o]] %||% "", "_BQL"), "BQL", "BLQ", "CENS", "CENSOR", "BQLFLAG", "BLQFLAG")) { v <- ci(nm); if (nzchar(v)) break }
    out[paste0(o, "BQL")] <- v }
  for (cv in covs) out[cv] <- if (cv %in% cols) cv else ci(cv)
  if ("MDV" %in% cols) out["MDV"] <- "MDV" else if (length(hints$mdv) && nzchar(hints$mdv[1]) && hints$mdv[1] %in% cols) out["MDV"] <- hints$mdv[1]
  # optional dosing columns (engine directives, not model variables): additional doses, dosing interval, steady state
  for (k in names(MB_DOSING)) { v <- ""; for (nm in MB_DOSING[[k]]$names) { v <- ci(nm); if (nzchar(v)) break }
    if (nzchar(v)) out[k] <- v }
  out
}
# ADDL / II / SS: written in ##MAP as ADDL=col II=col SS=col (= Phoenix addlcol(col) / iicol(col) / sscol(col));
# engine-checked 2026-12-06: same -2LL with explicit dose rows and with ADDL + II
MB_DOSING <- list(
  ADDL = list(label = "ADDL - number of additional doses (optional)", names = c("ADDL", "ADDDOSE", "ADDDOSES", "NADDL", "NADD", "ADD_DOSES")),
  II   = list(label = "II - dosing interval (optional, needed with ADDL or SS)", names = c("II", "TAU", "INTERVAL", "DOSINT", "DOSE_INT", "DOSING_INTERVAL")),
  SS   = list(label = "SS - steady state flag (optional)", names = c("SS", "STEADYSTATE", "STEADY_STATE")),
  # Phoenix reset: when the column value is in [low, high] the subject restarts (every state back to its initial value, time
  # restarts at that record's TIME); written as ##COLDEF reset("COL", c(low, high)), not in ##MAP; needs sort = FALSE
  RESET = list(label = "Reset - restart the subject (optional, like Phoenix reset())", names = c("RESET", "RST", "RESETFLAG")))
MB_OPTIONAL <- c("MDV", names(MB_DOSING))
# ADDL or SS needs II (NULL = fine)
mb_dosing_problem <- function(mp) {
  if (!is.na(mp["ADDL"]) && is.na(mp["II"])) return("ADDL is mapped but II (dosing interval) is not: II is needed with ADDL")
  if (!is.na(mp["SS"]) && is.na(mp["II"])) return("SS is mapped but II (dosing interval) is not: II is needed with SS")
  NULL }

mb_get <- function(v, k) if (k %in% names(v)) v[[k]] else ""

# ---- QUICK NCA for initial estimates (the automatic route started from the builder without the step 3 NCA) --------
# strata: columns whose NAME says dose / dosing / arm / treatment / cohort / group (one value per subject, few levels);
# an arm-like and a dose-like column -> by both; none -> by the dose amount (few values) else all subjects together
# choices of a response's predicted value, in groups: concentrations, expressions (Expressions tab, e.g. Ctotal = C + Cmet), amounts
mb_pred_choices <- function(m, cur = NULL) {
  cc <- m$cmts$conc[nzchar(m$cmts$conc)]; ex <- m$defs$name; am <- setdiff(m$cmts$name, c(cc, ex))
  cur <- setdiff(cur[nzchar(cur %||% "")], c(cc, ex, am))
  g <- list(Concentrations = as.list(cc), "Expressions (Expressions tab)" = as.list(stats::setNames(ex, sprintf("%s = %s", ex, m$defs$expr))),
            Amounts = as.list(am), "Typed" = as.list(cur))
  g[lengths(g) > 0] }
mb_strata_cols <- function(d, idc, skip = character(0)) {
  cand <- setdiff(names(d), c(idc, skip)); cand <- cand[!grepl("^(AMT|DV)_", cand)]
  is_lv <- function(n) { x <- d[[n]]; ok <- !is.na(x) & nzchar(trimws(as.character(x))) & !trimws(as.character(x)) %in% c(".", "NA"); if (!any(ok)) return(FALSE)
    per <- tapply(as.character(x[ok]), d[[idc]][ok], function(v) length(unique(v))); u <- unique(as.character(x[ok]))
    all(per == 1) && length(u) >= 2 && length(u) <= 12 }
  dose <- cand[grepl("^(dose|dosing|dose_?(grp|group|level|lvl|mg)|dlevel|dosegrp|dosegroup|dosemg)$", tolower(cand)) | grepl("dose", tolower(cand))]
  arm  <- cand[grepl("^(arm|trt|treat|treatment|cohort|group|grp|regimen|part|panel)$", tolower(cand)) | grepl("arm|treat|cohort", tolower(cand))]
  dose <- Filter(is_lv, dose)[1]; arm <- Filter(is_lv, setdiff(arm, dose))[1]
  stats::na.omit(c(arm, dose))
}
# every column that can be a stratum: one value per subject, 2 to 12 values (the choices of the strata question)
mb_strata_cand <- function(d, idc, skip = character(0)) {
  cand <- setdiff(names(d), c(idc, skip)); cand <- cand[!grepl("^(AMT|DV)_", cand)]
  Filter(function(n) { x <- d[[n]]; ok <- !is.na(x) & nzchar(trimws(as.character(x))) & !trimws(as.character(x)) %in% c(".", "NA"); if (!any(ok)) return(FALSE)
    per <- tapply(as.character(x[ok]), d[[idc]][ok], function(v) length(unique(v))); u <- unique(as.character(x[ok]))
    all(per == 1) && length(u) >= 2 && length(u) <= 12 }, cand) }
# mb_quick_nca() / mb_quick_nca_ivpo(): in model_graph.R (the automatic routes of tab 3 use them too)

# ---- Run from the builder: the newest fit folder of a run, and its estimates back into the model
MB_RUNS <- file.path(MB_HOME, "builder_runs")
mb_last_fit <- function(run_dir, stem) {
  fd <- list.dirs(run_dir, recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", stem, "_[0-9]+$"), basename(fd))]
  fd <- fd[file.exists(file.path(fd, "theta.csv"))]
  if (length(fd)) fd[order(file.info(fd)$mtime, decreasing = TRUE)][1] else NA_character_ }
# number of transit compartments (loss = Ktr x amount) of the model of a fit; NA = unknown
mb_fit_ntransit <- function(fit_dir) { f <- file.path(fit_dir, "fitted_model.mmdl"); if (!file.exists(f)) return(NA_integer_)
  l <- grep("deriv\\(", readLines(f, warn = FALSE), value = TRUE); nm <- sub("^.*deriv\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=.*$", "\\1", l)
  sum(mapply(function(x, n) grepl(sprintf("-\\s*\\(?\\s*Ktr\\s*\\*\\s*%s\\b", n), x), l, nm)) }
# theta.csv / omega.csv of a fit -> initial values of the drawn model (typical values, covariate effects,
# residual SDs, omegas, IOV variances); returns list(m, done)
# tv = named values instead of a fit (e.g. the NCA: c(tvCl = , tvV = , tvKa = 1)) -> fit_dir = NULL, no omegas
# strip = the curve stripping of the data (mg_strip_of()$strip): V2, Cl2, V3, Cl3 of compartments the earlier model did not have
mb_take_est <- function(m, fit_dir, tv = NULL, strip = NULL) {
  if (is.null(tv)) { th <- utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
    tv <- stats::setNames(suppressWarnings(as.numeric(th$Estimate)), th$Parameter) }
  tv <- tv[is.finite(tv)]
  pv <- mg_params(m); cfx <- mg_cov_model(m, pv)$fx$name; done <- character(0)
  for (n in names(tv)) { b <- sub("^tv", "", n); v <- unname(tv[n])
    if (n %in% cfx) { m <- mg_set_par(m, n, value = v); done <- c(done, n) }
    else if (startsWith(n, "tv") && b %in% pv$name) { m <- mg_set_par(m, b, value = v); done <- c(done, b) }
    # residual SDs enter squared (their sign is not identified: an unbounded fit can end at -0.13 for 0.13) -> abs()
    else if (length(o <- which(mg_msd(m$obs$name) == b))) { m$obs$psd[o] <- abs(v); done <- c(done, b) }
    else if (length(o <- which(mg_pow_name(m$obs$name) == b))) { m <- mg_set_oopt(m, m$obs$name[o], pow = signif(v, 6)); done <- c(done, b) }
    else if (length(o <- which(mg_eps(m$obs$name) == n))) {
      if (m$obs$err[o] %in% c("prop", "log", "pow")) m$obs$psd[o] <- abs(v) else m$obs$sd[o] <- abs(v); done <- c(done, n) } }
  # parameters the earlier model did not have: proposals as in step 3 - a new peripheral compartment k gets
  # Vk and Clk from the curve stripping; when that is not possible (negative values ...) the backup rule:
  # V2 = V3 = V and Cl2 = Cl3 = Cl (also Q, Q3);
  # the others (e.g. Tlag) keep their value -> sliders
  pv <- mg_params(m); known <- intersect(pv$name, sub("^tv", "", names(tv)))
  new <- which(!pv$name %in% known & ((pv$role == "volume" & grepl("^V[0-9]+$", pv$name)) | (pv$role == "dist" & grepl("^(Cl|Q)[0-9]*$", pv$name))))
  kk <- suppressWarnings(as.integer(sub("^\\D+", "", pv$name[new]))); kk[!is.finite(kk)] <- 2L
  kn0 <- known
  for (j in order(kk)) { i <- new[j]; n <- pv$name[i]; k <- kk[j]
    if (!is.null(sv <- mg_strip_val(strip, pv, new, i, k, kn0))) { m <- mg_set_par(m, n, value = sv); known <- c(known, n)
      done <- c(done, paste0(n, " = ", sv, " (curve stripping)")); next }
    src <- intersect(if (pv$role[i] == "volume") "V" else c("Cl", "Clo"), known)[1]; src <- src[!is.na(src)]
    if (!length(src)) next
    cur <- mg_params(m); v <- cur$value[match(src, cur$name)]
    m <- mg_set_par(m, n, value = signif(v, 4)); known <- c(known, n)
    done <- c(done, paste0(n, " = ", src, " (curve stripping not possible)")) }
  # transit chain: Ktr = N x Ka (N = number of transit compartments), also when the earlier model had another N;
  # transit statement: the Ktr of the earlier model (a chain) stays, without one Ktr = (Ntr + 1) x Ka
  pv <- mg_params(m)
  if ("Ktr" %in% pv$name && "Ka" %in% known) { ka <- pv$value[pv$name == "Ka"]; N <- sum(m$flows$par == "Ktr"); had <- "Ktr" %in% known
    n0 <- if (had && N > 0 && !is.null(fit_dir)) mb_fit_ntransit(fit_dir) else N; nt <- pv$value[pv$name == "Ntr"]
    v <- if (N > 0) { if (!had || (is.finite(n0) && n0 != N)) N * ka else NA_real_ } else if (!had && length(nt) == 1L) (nt + 1) * ka else NA_real_
    if (is.finite(v) && v > 0) { m <- mg_set_par(m, "Ktr", value = signif(v, 4))
      done <- c(setdiff(done, "Ktr"), sprintf("Ktr = %s x Ka = %s", if (N > 0) N else signif(nt + 1, 3), signif(v, 4))) } }
  om <- if (is.null(fit_dir) || !file.exists(file.path(fit_dir, "omega.csv"))) NULL else
    tryCatch(utils::read.csv(file.path(fit_dir, "omega.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(om) && "Label" %in% names(om)) {
    a <- which(om$Label == "Omega")[1]; z <- which(om$Label %in% c("Correlation", "Shrinkage")); z <- if (length(z)) min(z[z > a]) else nrow(om) + 1L
    if (is.finite(a)) for (r in seq.int(a + 1L, z - 1L)) { e <- om$Label[r]; if (!e %in% names(om)) next
      v <- suppressWarnings(as.numeric(om[r, e])); if (!is.finite(v) || v <= 0) next
      if (grepl("IOV[0-9]+$", e)) { p <- sub("^n", "", sub("IOV[0-9]+$", "", e)); k <- which(m$covrel$par == p & m$covrel$form == "iov")
        if (length(k) && !paste0("IOV ", p) %in% done) { m$covrel$init[k] <- v; done <- c(done, paste0("IOV ", p)) } }
      else { p <- sub("^n", "", e); if (p %in% pv$name) { m <- mg_set_par(m, p, omega = v); done <- c(done, paste0("omega ", p)) } } }
    # covariances of etas of the same block (omega structure) -> initial covariances
    ob <- m$oblk %||% mg_empty()$oblk; oc <- m$ocov %||% mg_empty()$ocov; nc <- 0L
    if (is.finite(a) && nrow(ob)) for (r in seq.int(a + 1L, z - 1L)) { ei <- om$Label[r]; pi <- sub("^n", "", ei)
      for (ej in setdiff(names(om), c("Scenario", "Label", ei))) { pj <- sub("^n", "", ej)
        bi <- ob$block[match(pi, ob$par)]; bj <- ob$block[match(pj, ob$par)]
        if (is.na(bi) || is.na(bj) || bi == 0 || bi != bj) next
        v <- suppressWarnings(as.numeric(om[r, ej])); if (!is.finite(v)) next
        k <- which((oc$a == pi & oc$b == pj) | (oc$a == pj & oc$b == pi))
        if (length(k)) oc$value[k[1]] <- v else oc <- rbind(oc, mg_df(a = pi, b = pj, value = v)); nc <- nc + 1L } }
    m$ocov <- oc; if (nc) done <- c(done, "omega covariances") }
  list(m = m, done = done) }

# the step 3 engine functions used by the builder (live curve, fixef parsing, engine check) - read from the
# step 3 script itself (single engine, nothing duplicated); loaded once
MB_E3_FUNS <- c("fm_strip_peel", "fm_strip", "fm_strip_all", "fm_strip_get", "fm_strip_row", "fm_transit_curve", "fm_transit_dist", "fm_transit_prefit", "fm_transit_qc", "fm_transit_say", "fm_fast_sim", "fm_pml_to_r","fm_ranef_items", "fm_ranef_omega", "fm_set_omegas", "fm_fixefs", "fm_set_fixefs", "fm_fmt", "fm_slider_spec", "fm_engine_preview",
                # sequential fit (Run tab): the responses of the PML and the model of each stage
                "strip_pml_comments", ".seq_rx_id", "seq_ids", "seq_args", ".seq_lhs", ".SEQ_OBS_KW", "seq_parse", "fm_seq_obs", "fm_seq_stage")
mb_e3 <- local({ env <- NULL; function() {
  if (!is.null(env)) return(env)
  f <- if (exists("find_script")) find_script("03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R") else NA_character_
  if (is.na(f)) { f <- file.path(dirname(getwd()), "03_mdl_to_mmdl", "step3_make_mmdl_from_mdl.R"); if (!file.exists(f)) stop("step 3 script not found") }
  e <- new.env(parent = globalenv()); ex <- parse(f, keep.source = FALSE)
  for (x in ex) if (is.call(x) && identical(x[[1]], as.name("<-")) && is.name(x[[2]]) && as.character(x[[2]]) %in% MB_E3_FUNS) eval(x, e)
  env <<- e; e } })

# categorical response (multi): see mg_add_cat (latent: adds the R compartment of the indirect response)
mb_add_cat <- function(m, col, drv, lv, eff, logits = NULL, form = "multi") mg_add_cat(m, col, if (eff == "none") "0" else drv, lv, eff, logits, form)
# remove a categorical response (to update it): its obs and cat rows, and the latent compartment R it brought (if any)
mb_drop_cat <- function(m, o) { if (!o %in% m$obs$name[m$obs$err == "cat"]) return(m)
  C <- mg_cat(m); k <- match(o, C$obs); P <- m$obs$pred[m$obs$name == o]
  if (!is.na(k) && identical(C$eff[k], "latent") && P %in% m$cmts$name && sum(m$obs$pred == P) == 1L) {
    m$cmts <- m$cmts[m$cmts$name != P, , drop = FALSE]; m$flows <- m$flows[m$flows$from != P & m$flows$to != P, , drop = FALSE] }
  m$obs <- m$obs[m$obs$name != o, , drop = FALSE]; if (is.data.frame(m$cat)) m$cat <- m$cat[m$cat$obs != o, , drop = FALSE]
  m }
# the dataset written for a run: every categorical response column recoded to 0, 1, 2 ... (multi needs it);
# returns list(d, maps = data.frame(response, original, code)) - the map is written next to the run and reported
mb_cat_recode <- function(m, d, mp) { maps <- NULL; coded <- TRUE
  for (o in m$obs$name[m$obs$err == "cat"]) { col <- mp[o]; if (is.na(col) || !col %in% names(d)) next
    cm <- mg_cat_map(m, o); if (is.null(cm)) next
    v <- suppressWarnings(as.numeric(as.character(d[[col]]))); bad <- unique(v[is.finite(v) & !v %in% cm$original])
    # the recoded copy (<data>_cat.csv, e.g. after reopening a saved model) is already in codes 0, 1, 2 ...: kept as it is
    already <- length(bad) > 0 && all(v[is.finite(v)] %in% cm$code)
    if (length(bad) && !already) stop(sprintf("column %s has levels not declared in the model (%s): add the response again to read its levels", col, paste(bad, collapse = ", ")), call. = FALSE)
    if (!already) { d[[col]] <- mg_cat_recode(d[[col]], cm); coded <- FALSE }
    maps <- rbind(maps, data.frame(response = unname(o), column = unname(col), original = cm$original, code = cm$code)) }
  list(d = d, maps = maps, coded = coded && !is.null(maps)) }
mb_has_cat <- function(m) any(m$obs$err == "cat")
# the live curve: cu = data.frame(resp, dose (= stratum label), t, p) + attr "obs" (id, dose, t, y, resp)
# pan: grid (response x stratum) / resp (one panel per response) / strat (one per stratum) / one
# win: NULL = all times; list(mode = "first", ends = named vector id -> time of the 2nd dose since the 1st (Inf = one dose))
#   = each subject's data until ITS 2nd dose, the curve / band until the median 2nd dose of the stratum;
#   list(mode = "range", t0, t1) = only the times from t0 to t1 (time since the first dose)
mb_curve_win <- function(cu, o, bd, win) {
  if (is.null(win) || is.null(win$mode) || win$mode == "all") return(list(cu = cu, o = o, bd = bd))
  if (win$mode == "range") { a <- win$t0 %||% -Inf; b <- win$t1 %||% Inf; if (!is.finite(a)) a <- -Inf; if (!is.finite(b)) b <- Inf
    k <- function(z) if (is.null(z)) z else z[z$t >= a - 1e-9 & z$t <= b + 1e-9, , drop = FALSE]
    return(list(cu = k(cu), o = k(o), bd = k(bd))) }
  en <- win$ends; e <- unname(en[as.character(o$id)]); e[is.na(e)] <- Inf
  o <- o[o$t <= e + 1e-9, , drop = FALSE]        # a sample AT the 2nd dose time (trough, the count of the 1st interval) is kept
  ids_by <- split(as.character(attr(cu, "obs")$id %||% character(0)), attr(cu, "obs")$dose %||% character(0))
  lim <- vapply(ids_by, function(ii) { x <- unname(en[unique(ii)]); x <- x[is.finite(x)]; if (length(x)) stats::median(x) else Inf }, 0)
  k <- function(z) { if (is.null(z) || !nrow(z)) return(z); L <- lim[z$dose]; L[is.na(L)] <- Inf; z[z$t <= L + 1e-9, , drop = FALSE] }
  list(cu = k(cu), o = o, bd = k(bd)) }
mb_curve_plot <- function(cu, pan = "grid", sel = NULL, lg = TRUE, show = "both", xlab = "Time since the first dose (of the stratum)", win = NULL, xfit = FALSE, yfit = "row", yunit = character(0)) {      # yunit: response -> unit (define file)
  o <- attr(cu, "obs"); if (is.null(o)) o <- data.frame(id = character(0), dose = character(0), t = numeric(0), y = numeric(0), resp = character(0))
  bd <- attr(cu, "band")                        # simulated subjects: data.frame(resp, dose, t, lo, hi)
  W <- mb_curve_win(cu, o, bd, win); oa <- attributes(bd)[c("q", "n")]
  cu <- W$cu; o <- W$o; bd <- W$bd; if (!is.null(bd)) { attr(bd, "q") <- oa$q; attr(bd, "n") <- oa$n }
  if (!is.null(win) && identical(win$mode, "first")) xlab <- "Time since the first dose - FIRST DOSE ONLY (each subject until its 2nd dose)"
  if (lg && any(grepl("logit P\\(", c(cu$resp, o$resp)))) lg <- FALSE          # logits (categorical) are negative too: linear axis
  # time to event: the Kaplan-Meier (already a step curve in o) drawn as a black step line, survival on a linear 0 - 1 axis
  sv <- grepl("survival S\\(t\\)", o$resp); km <- o[sv, , drop = FALSE]; o <- o[!sv, , drop = FALSE]
  tev <- attr(cu, "tte_ev") %||% 1L
  km_txt <- if (nrow(km)) { nk <- tapply(km$n, km$dose, max)
    paste0(if (tev == 1L) "\nsurvival: black step = observed Kaplan-Meier of the FIRST event (time since the first dose)"
           else sprintf("\nsurvival of EVENT %d: time since each subject's event %d (clock reset to 0); black step = observed Kaplan-Meier", tev, tev - 1L),
           "\ncoloured line = predicted population survival (mean over subjects drawn from the omegas",
           if (tev > 1L) ",\neach restarted at its own previous event time" else "", ")\nsubjects at risk: ",
           paste(sprintf("%s %d", names(nk), nk), collapse = ", ")) } else ""
  if (lg && (nrow(km) || any(grepl("survival S\\(t\\)", cu$resp)))) lg <- FALSE
  bq <- attr(bd, "q") %||% c(.05, .95); bn <- attr(bd, "n") %||% 200L
  sel <- intersect(sel, unique(c(cu$dose, o$dose)))          # typed values not (yet) turned into strata names: ignored
  if (length(sel)) { cu <- cu[cu$dose %in% sel, , drop = FALSE]; o <- o[o$dose %in% sel, , drop = FALSE]; if (!is.null(bd)) bd <- bd[bd$dose %in% sel, , drop = FALSE]
    km <- km[km$dose %in% sel, , drop = FALSE] }
  if (lg) { cu <- cu[is.finite(cu$p) & cu$p > 0, , drop = FALSE]; o <- o[o$y > 0, , drop = FALSE]
    if (!is.null(bd)) { bd <- bd[is.finite(bd$hi) & bd$hi > 0, , drop = FALSE]; bd$lo <- pmax(bd$lo, bd$hi / 1e3, na.rm = TRUE) } }
  if (!is.null(bd)) bd <- bd[is.finite(bd$lo) & is.finite(bd$hi), , drop = FALSE]
  # x axis fitted to the DATA of each stratum: the curve / band cut at the last observation (+5 %), free x scale per panel
  if (xfit && nrow(o)) { lim <- tapply(o$t, o$dose, max); lim <- lim + pmax(0.05 * lim, 1e-6)
    k <- function(z) { if (is.null(z) || !nrow(z)) return(z); L <- lim[z$dose]; L[is.na(L)] <- Inf; z[z$t <= L, , drop = FALSE] }
    cu <- k(cu); if (!is.null(bd)) { a <- attributes(bd)[c("q", "n")]; bd <- k(bd); attr(bd, "q") <- a$q; attr(bd, "n") <- a$n } }
  sx <- if (xfit) "free" else "free_y"
  # y axis: "row" = shared by the panels of a response (default); "panel" = best for each panel (data + curve);
  # "data" = each panel fitted to its OBSERVATIONS (the curve / band outside are cut: a curve far from the data disappears)
  yfit <- yfit %||% "row"
  if (yfit == "data" && nrow(o)) { ky <- paste(o$resp, o$dose); lo <- tapply(o$y, ky, min, na.rm = TRUE); hi <- tapply(o$y, ky, max, na.rm = TRUE)
    if (lg) { lo <- lo / 2; hi <- hi * 2 } else { r <- pmax(hi - lo, abs(hi) * 0.1, 1e-9); lo <- lo - 0.1 * r; hi <- hi + 0.1 * r }
    k <- paste(cu$resp, cu$dose); L <- lo[k]; H <- hi[k]; out <- !is.na(L) & (cu$p < L | cu$p > H); cu$p[out] <- NA
    if (!is.null(bd) && nrow(bd)) { k <- paste(bd$resp, bd$dose); L <- lo[k]; H <- hi[k]; w <- !is.na(L)
      bd$lo[w] <- pmin(pmax(bd$lo[w], L[w]), H[w]); bd$hi[w] <- pmin(pmax(bd$hi[w], L[w]), H[w]) } }
  ypan <- yfit %in% c("panel", "data")
  if (ypan) sx <- if (xfit) "free" else "free_y"
  rl <- unique(c(cu$resp, o$resp, km$resp)); dl <- unique(c(cu$dose, o$dose, km$dose)); multi <- length(rl) > 1
  if (!multi && pan %in% c("grid", "resp")) pan <- if (pan == "grid") "strat" else "one"
  # time bins for the mean: times within 15 % of the time elapsed since the start of their DOSING INTERVAL are pooled
  # (a gap longer than the elapsed interval = a new dose; the interval start is put the first-sample offset before it),
  # so later doses keep one mean point per sampling time (relative to the first dose, 168.25 ... 216 h would merge)
  tb <- function(x) { u <- sort(unique(x)); if (length(u) < 2L) return(x)
    off <- max(u[1], 0); bs <- 0; g <- integer(length(u)); g[1] <- 1L
    for (i in 2:length(u)) { d <- u[i] - u[i - 1L]
      if (d > (u[i - 1L] - bs) + 1e-9) { bs <- u[i] - off; g[i] <- g[i - 1L] + 1L; next }
      g[i] <- g[i - 1L] + (d > max(0.15 * (u[i] - bs), 1e-6)) }
    stats::ave(x, g[match(x, u)], FUN = stats::median) }
  # the mean: times binned per response (a count at 24 h stays at 24 h, not pooled with a sample at 23.9 h)
  mn <- if (nrow(o)) { o$tn <- stats::ave(o$t, o$resp, FUN = tb); do.call(rbind, lapply(split(o, list(o$resp, o$dose, o$tn), drop = TRUE), function(z)
    data.frame(resp = z$resp[1], dose = z$dose[1], t = z$tn[1], m = mean(z$y), s = stats::sd(z$y)))) } else NULL
  if (is.null(mn)) mn <- data.frame(resp = character(0), dose = character(0), t = numeric(0), m = numeric(0), s = numeric(0))
  fx <- function(z) { z$rs <- factor(z$resp, rl); z$dg <- factor(z$dose, dl); z$cg <- if (pan == "strat" && multi) z$rs else z$dg; z }
  cu <- fx(cu); o <- fx(o); mn <- fx(mn); if (nrow(km)) km <- fx(km)
  g <- ggplot2::ggplot()
  if (nrow(km)) g <- g + ggplot2::geom_path(data = km, ggplot2::aes(t, y, group = paste(resp, dose)), colour = "black", linewidth = 0.8)
  hb <- !is.null(bd) && nrow(bd) > 0
  if (hb) { bd <- fx(bd)
    g <- g + if (pan == "grid") ggplot2::geom_ribbon(data = bd, ggplot2::aes(t, ymin = lo, ymax = hi, group = paste(resp, dose)), fill = "#3a7bd5", alpha = 0.18) else
      ggplot2::geom_ribbon(data = bd, ggplot2::aes(t, ymin = lo, ymax = hi, fill = cg, group = paste(resp, dose)), alpha = 0.15, show.legend = FALSE) }
  if (show == "both") g <- g + ggplot2::geom_line(data = o, ggplot2::aes(t, y, group = paste(resp, dose, id)), colour = "grey70", alpha = 0.5)
  if (show == "ind") g <- g +                       # individuals only: every observation visible (points) + its subject's line
    ggplot2::geom_line(data = o, ggplot2::aes(t, y, group = paste(resp, dose, id)), colour = "grey45", alpha = 0.6, linewidth = 0.4) +
    ggplot2::geom_point(data = o, ggplot2::aes(t, y), colour = "grey25", size = 1.1, alpha = 0.7)
  if (show %in% c("both", "mean")) g <- g + if (pan == "grid") ggplot2::geom_point(data = mn, ggplot2::aes(t, m), size = 2) else
    ggplot2::geom_point(data = mn, ggplot2::aes(t, m, colour = cg), size = 1.8, alpha = 0.85)
  if (show == "mean") g <- g + ggplot2::geom_errorbar(data = mn, ggplot2::aes(t, ymin = pmax(m - s, if (lg) m / 10 else -Inf), ymax = m + s), width = 0)
  np <- stats::ave(rep(1, nrow(cu)), paste(cu$resp, cu$dose), FUN = length); cs <- cu[np < 4 & is.finite(cu$p), , drop = FALSE]
  if (nrow(cs)) g <- g + ggplot2::geom_point(data = cs, ggplot2::aes(t, p, colour = cg), shape = 4, size = 3.5, stroke = 1.4)   # few predictions (counts): crosses
  g <- g + ggplot2::geom_line(data = cu, ggplot2::aes(t, p, colour = cg, group = paste(resp, dose)), linewidth = 1.1) +
    ggplot2::labs(x = xlab, y = if (multi) "Observed / predicted" else if (isTRUE(nzchar(yunit[rl[1]]))) sprintf("%s (%s)", rl[1], yunit[rl[1]]) else rl[1], colour = if (pan == "strat" && multi) "Response" else "Stratum",
                  caption = paste0(switch(show, ind = "grey points + lines = observations of each subject, coloured line = predicted typical profile (eta = 0)",
                                   mean = "points = observed mean +/- SD, line = predicted typical profile (eta = 0)",
                                   "grey = individuals, points = observed mean, line = predicted typical profile (eta = 0)"),
                                   km_txt),
                  subtitle = if (hb) sprintf("shaded = %g-%g %% of %d simulated subjects (etas drawn from the omegas; no residual error)",
                                             100 * bq[1], 100 * bq[2], bn)) +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "bottom", legend.direction = "vertical")
  nr <- 1
  # panel titles: big and bold; in the grid the RESPONSE name is on the LEFT of each row (where the y axis is read)
  g <- g + ggplot2::theme(strip.text = ggplot2::element_text(size = 12, face = "bold"),
                          strip.background = ggplot2::element_rect(fill = "#e8eef5"))
  if (pan == "grid" && ypan) {      # own y axis in every panel: a wrap with the panels in the grid order (one row per response)
    g <- g + ggplot2::facet_wrap(ggplot2::vars(rs, dg), scales = sx, ncol = length(dl), labeller = ggplot2::label_wrap_gen(multi_line = FALSE)) +
      ggplot2::guides(colour = "none") + ggplot2::labs(y = NULL); nr <- length(rl) }
  else if (pan == "grid") { g <- g + ggplot2::facet_grid(rs ~ dg, scales = sx, switch = "y") + ggplot2::guides(colour = "none") +
      ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(size = 13, face = "bold", angle = 90),
                     strip.background.y = ggplot2::element_rect(fill = "#d6e4f0")) +
      ggplot2::labs(y = NULL); nr <- length(rl) }
  else if (pan %in% c("resp", "strat")) { v <- if (pan == "resp") "rs" else "dg"; n <- if (pan == "resp") length(rl) else length(dl)
    g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", v)), scales = sx); nr <- ceiling(n / max(1, ceiling(sqrt(n)))) }
  if (lg) g <- g + ggplot2::scale_y_log10()
  list(g = g, h = max(420, min(1600, 90 + 230 * nr + if (pan != "grid") 18 * length(dl) else 0)))
}
#<<< QC piece B01
