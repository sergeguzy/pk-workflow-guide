# CHECK 45 - Model builder: the screen (QC step script 45_builder_screen.R)
# Data: none (the screen is built without a dataset).
# Proves: the screen of the Model builder is built without error (no app started: the page is only built as HTML in memory);
#         every control sits inside the module (its id starts with "mb-"), the key controls are there (dataset path, load,
#         mapping, PML, .mmdl, compartments, responses, automatic routes, bootstrap, Markov ...), no id is used twice, and the
#         list of controls is recorded so that any control added or removed shows up as a difference.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("45_builder_screen", "the builder screen is built; key controls present inside the module; no duplicate ids")
qc_needs("shiny"); qc_needs("bslib")
suppressPackageStartupMessages({ library(shiny); library(bslib) })
pkwf_root <- function() qc_tmp("pkwf_home")          # library folders in a temporary folder, never the user's PK_workflow
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R", "44_builder_data_and_mapping.R", "45_builder_screen.R")) qc_step(f)

u <- mb_ui("mb"); h <- as.character(u)
qc_truth("the screen is built (a shiny tag list of HTML, more than 100 000 characters)", as.numeric(c(inherits(u, "shiny.tag.list"), nchar(h) > 1e5)), c(1, 1), 0, note = sprintf("%d characters", nchar(h)))
ids <- gsub('^id="|"$', "", regmatches(h, gregexpr('id="[A-Za-z0-9_.-]+"', h))[[1]])
mine <- ids[startsWith(ids, "mb-")]
key <- c("dat_path", "dat_browse", "dat_load", "dat_map", "dat_strat", "pml", "mmdl", "code", "mname", "c_add", "f_add", "d_add", "o_add",
         "cv_add", "cr_add", "pd_add", "mk_add", "oc_add", "cn_add", "auto_go", "auto_what", "boot_go", "prof_go", "open_go", "eqs", "guide")
qc_truth("hand: the key controls are on the screen inside the module (mb-dat_path, mb-dat_load, mb-pml, mb-mmdl ...)", as.numeric(paste0("mb-", key) %in% mine), rep(1, length(key)), 0,
         note = paste(key[!paste0("mb-", key) %in% mine], collapse = " "))
qc_truth("no control id used twice", sum(duplicated(mine)), 0, 0, note = paste(unique(mine[duplicated(mine)]), collapse = " "))
qc_expect_text("every control id of the screen (sorted)", sort(unique(mine)))
qc_expect("number of controls", list(ids = length(unique(mine)), labels = sum(grepl("-label$", unique(mine)))))
u2 <- as.character(mb_ui("other")); ids2 <- gsub('^id="|"$', "", regmatches(u2, gregexpr('id="other-[A-Za-z0-9_.-]+"', u2))[[1]])
qc_truth("hand: another module name gives the same controls with its own prefix (other-...)", as.numeric(setequal(sub("^other-", "", ids2), sub("^mb-", "", mine))), 1, 0)
tb <- as.character(mb_table(NS("mb"), "cmts", c("Name", "Kind"), list(c("A1", "central"), c("A2", "peripheral"))))
qc_truth("hand: a table of 2 rows has 2 edit and 2 remove links sending mb-rowact", c(lengths(regmatches(tb, gregexpr('title="Edit"', tb))), lengths(regmatches(tb, gregexpr("mb-rowact", tb)))), c(2, 4), 0)
qc_end()