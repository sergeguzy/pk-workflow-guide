# CHECK 46 - Model builder: what the buttons do (QC step script 46_builder_actions.R)
# Data: none (the server part is read, not started).
# Proves: the server part of the Model builder is a valid R function with the expected arguments; every input it reads
#         (input$...) is a control of the screen (script 45) or a control the server itself creates (ns("...") in scripts
#         44 - 46); every output it fills that the screen shows exists; the lists of inputs read and outputs filled are recorded,
#         so that any change shows up. The app is NOT started (no server, no browser): these are static checks of the code.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("46_builder_actions", "the builder server reads only controls that exist; static checks, no app started")
qc_needs("shiny"); qc_needs("bslib")
suppressPackageStartupMessages({ library(shiny); library(bslib) })
pkwf_root <- function() qc_tmp("pkwf_home")          # library folders in a temporary folder, never the user's PK_workflow
scripts <- c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
             "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
             "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
             "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R", "44_builder_data_and_mapping.R", "45_builder_screen.R", "46_builder_actions.R", "47_builder_starting_value_search.R")
for (f in scripts) qc_step(f)

qc_truth("mb_server is a function with arguments id, run_req, handoff, open_req, s3_state, cat_start, t3_req, t3_back, data_in, tools_out, final, ask_final, cur_ds",
         as.numeric(c(is.function(mb_server), identical(names(formals(mb_server)), c("id", "run_req", "handoff", "open_req", "s3_state", "cat_start", "t3_req", "t3_back", "data_in", "tools_out", "final", "ask_final", "cur_ds")))), c(1, 1), 0)
b <- paste(deparse(body(mb_server), width.cutoff = 500L), collapse = "\n")
qc_truth("hand: the server is a module (moduleServer) - started only by the app, never here", as.numeric(grepl("moduleServer(id", b, fixed = TRUE)), 1, 0)
h <- as.character(mb_ui("mb")); ids <- sub("^mb-", "", gsub('^id="|"$', "", regmatches(h, gregexpr('id="mb-[A-Za-z0-9_.-]+"', h))[[1]]))
inp <- sort(unique(sub("^input\\$", "", regmatches(b, gregexpr("input\\$[A-Za-z0-9_.]+", b))[[1]])))
src <- paste(unlist(lapply(c("44_builder_data_and_mapping.R", "45_builder_screen.R", "46_builder_actions.R"), function(f) readLines(file.path(QC$steps, f), warn = FALSE))), collapse = "\n")
made <- vapply(inp, function(x) x %in% ids || grepl(sprintf("\"%s\"", x), src, fixed = FALSE), TRUE)
qc_truth("every input read by the server is a control of the screen or one the server creates", sum(!made), 0, 0,
         note = sprintf("%d inputs, %d on the static screen, %d created by the server; missing: %s", length(inp), sum(inp %in% ids), sum(!inp %in% ids & made), paste(inp[!made], collapse = " ")))
qc_expect_text("inputs read by the server (sorted)", inp)
outs <- sort(unique(sub("^output\\$", "", regmatches(b, gregexpr("output\\$[A-Za-z0-9_.]+", b))[[1]])))
ph <- sub("^mb-", "", gsub('^id="|"$', "", regmatches(h, gregexpr('id="mb-[A-Za-z0-9_.-]+" class="[^"]*shiny-(html|plot|text|image|datatables)?-?output', h))[[1]]))
ph <- unique(sub('" class=.*$', "", ph))
qc_truth("hand: the main outputs of the screen are filled by the server (guide, pml, mmdl, eqs, checks)", as.numeric(c("guide", "pml", "mmdl", "eqs", "checks") %in% outs), rep(1, 5), 0)
qc_truth("every output placeholder of the screen is filled by the server", sum(!ph %in% outs), 0, 0,
         note = sprintf("%d placeholders; not filled: %s", length(ph), paste(setdiff(ph, outs), collapse = " ")))
qc_expect_text("outputs filled by the server (sorted)", outs)
qc_end()
