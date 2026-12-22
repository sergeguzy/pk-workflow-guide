# CHECK 02 - Column mapping (QC step script 02_column_mapping.R; it uses the question helpers of 00)
# Data: expected models of testing_shiny (written by the Model builder, with their ##MAP line and their simulated data):
#       data/expected_builder_2cmt_iv_infusion.mmdl + data/iv_infusion_2cmt.csv      (example 33, infusion duration covariate)
#       data/expected_builder_parent_metabolite.mmdl + data/parent_metabolite.csv   (example 26, 2 dose points, 2 responses)
#       data/expected_builder_1cmt_oral.mmdl + data/tutorial_pk.csv                 (example 00, tutorial)
#       data/expected_builder_output_tables.mmdl + data/output_tables_urine.csv     (example 09, output tables)
# Proves: parse_pml finds the dose points, infusion duration, covariates, observations and parameters of each model;
#         build_mapping, answered with Enter (or the column names a user types when the names differ), links every model
#         term to the SAME dataset column as the ##MAP line of the expected .mmdl (an independent truth: written by the
#         Model builder); ask_table writes the 5 output tables of example 09 exactly as its expected ##TABLES lines.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("02_column_mapping", "PML parsing, column mapping and output tables, compared with the ##MAP / ##TABLES of expected models")
qc_step("00_shared_questions_and_files.R")
qc_step("02_column_mapping.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
options(mmdl.tools_dir = qc_tmp("tools"))                     # saved answers: temp folder
.QA <- character(0)                                            # typed answers (replace the console)
.read_line_raw <- function(prompt) { if (!length(.QA)) stop("no typed answer left for: ", prompt, call. = FALSE)
  x <- .QA[1]; .QA <<- .QA[-1]; x }
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }
# the model block and the ##MAP / ##TABLES of an expected .mmdl
mmdl <- function(f) { l <- readLines(qc_data_path(f), warn = FALSE); i <- grep("^##", l)
  blk <- function(k) { a <- which(l == k); if (!length(a)) return(character(0)); b <- i[i > a][1]; if (is.na(b)) b <- length(l) + 1L
    x <- l[(a + 1L):(b - 1L)]; x[nzchar(trimws(x))] }
  mp <- strsplit(trimws(sub("^##MAP", "", grep("^##MAP", l, value = TRUE))), "\\s+")[[1]]
  list(model = paste(blk("##MODEL"), collapse = "\n"), map = stats::setNames(sub("^.*=", "", mp), sub("=.*$", "", mp)), tables = blk("##TABLES")) }
pml_tab <- function(p) data.frame(item = c("model_name", "covariates", "cov_categorical", "doses", "doses2", "inf_free", "observations",
    "bql_obs", "obs_pred", "has_time", "stparms", "derivs", "assigned"),
  value = vapply(c("model_name", "covariates", "cov_categorical", "doses", "doses2", "inf_free", "observations", "bql_obs", "obs_pred",
                   "has_time", "stparms", "derivs", "assigned"), function(k) paste(p[[k]], collapse = ", "), ""))
# mapping of model terms vs the ##MAP line of the expected model (terms of the model only; MDV is added by step 3)
same_map <- function(map, ref) { m <- stats::setNames(map$column, map$term); t <- intersect(names(ref), names(m))
  c(n_terms = length(t), n_same = sum(m[t] == ref[t]), n_model_terms_missing = sum(!setdiff(map$term, c("MDV")) %in% names(ref))) }

# 1. example 33: 2 compartments, IV infusion with the duration as a covariate (Dur)
x33 <- mmdl("expected_builder_2cmt_iv_infusion.mmdl"); p33 <- parse_pml(x33$model)
qc_truthL("ex.33 parse: dose A1 with duration = covariate Dur", c(p33$doses == "A1", p33$dose_info$kind == "duration", p33$dose_info$source == "covariate",
          identical(p33$covariates, "Dur"), identical(p33$observations, "CObs")), c(1, 1, 1, 1, 1))
qc_expect("ex.33 parse_pml", pml_tab(p33)); qc_expect("ex.33 dose_info", p33$dose_info)
.QA <- ""                                                       # 'Accept this mapping?' Enter
m33 <- quiet(build_mapping(p33, qc_data("iv_infusion_2cmt.csv")))
qc_truthL("ex.33 mapping = ##MAP of the expected model (id, time, A1, Dur, CObs)", same_map(m33, x33$map), c(5, 5, 0))
qc_expect("ex.33 mapping", m33)

# 2. example 26: parent + metabolite (dose points Aa and M1, responses CpObs and CmObs)
x26 <- mmdl("expected_builder_parent_metabolite.mmdl"); p26 <- parse_pml(x26$model)
qc_truthL("ex.26 parse: 2 dose points, 2 observations, 2 states + depot", c(length(p26$doses), length(p26$observations), length(p26$derivs)), c(2, 2, 3))
qc_expect("ex.26 parse_pml", pml_tab(p26))
.QA <- ""
m26 <- quiet(build_mapping(p26, qc_data("parent_metabolite.csv")))
qc_truthL("ex.26 mapping = ##MAP of the expected model", same_map(m26, x26$map), c(6, 6, 0))
qc_expect("ex.26 mapping", m26)

# 3. example 00 (tutorial): 1 compartment oral
x00 <- mmdl("expected_builder_1cmt_oral.mmdl"); p00 <- parse_pml(x00$model)
.QA <- ""
m00 <- quiet(build_mapping(p00, qc_data("tutorial_pk.csv")))
qc_truthL("ex.00 mapping = ##MAP of the expected model (id, time, Aa, CObs)", same_map(m00, x00$map), c(4, 4, 0))
qc_expect("ex.00 mapping", m00)

# 4. example 09: column names differ from the model names (Aa = AMT, CObs = CONC, AeObs = UAE): the user types them
x09 <- mmdl("expected_builder_output_tables.mmdl"); p09 <- parse_pml(x09$model)
qc_expect("ex.09 parse_pml", pml_tab(p09))
d09 <- qc_data("output_tables_urine.csv")
.QA <- c("", "", "", "", "CONC", "UAE", "", "", "", "",       # rows id time Aa WT CObs AeObs MDV ADDL II SS (CObs, AeObs typed)
         "")                                                    # then 'Accept this mapping?' Enter
m09 <- quiet(build_mapping(p09, d09))
qc_truthL("ex.09 mapping = ##MAP of the expected model (Aa=AMT, CObs=CONC, AeObs=UAE, WT)", same_map(m09, x09$map), c(6, 6, 0))
qc_expect("ex.09 mapping", m09)
qc_truthL("every typed answer used once", length(.QA), 0)

# 5. example 09: the 5 output tables, typed as in its steps, = the expected ##TABLES lines
tb <- character(0)
.QA <- c("T_times.csv", "n", "0, 12, 24, 36, 48, 60, 72", "", "", "", "C, Ae, nDose, Clnr", "n", "n", "n", "n")
tb[1] <- quiet(ask_table(1, p09, m09, FALSE, names(d09)))
.QA <- c("T_obs.csv", "n", "", "", "", "CObs, AeObs", "C, Ae", "y", "y", "n", "y")
tb[2] <- quiet(ask_table(2, p09, m09, FALSE, names(d09)))
.QA <- c("T_dose.csv", "n", "", "", "Aa", "", "nDose, A1", "y", "n", "n", "n")
tb[3] <- quiet(ask_table(3, p09, m09, FALSE, names(d09)))
.QA <- c("T_covr.csv", "n", "", "WT", "", "", "V, Clr", "n", "n", "n", "n")
tb[4] <- quiet(ask_table(4, p09, m09, FALSE, names(d09)))
.QA <- c("T_keep.csv", "y", "C, Ae", "n", "n", "n", "n")
tb[5] <- quiet(ask_table(5, p09, m09, FALSE, names(d09)))
for (i in 1:5) qc_truthL(sprintf("ex.09 table %d = expected ##TABLES line", i), identical(tb[i], x09$tables[i]), 1)
qc_expect_text("ex.09 output tables", tb)

# 6. time lists (Phoenix style)
qc_truthL("split_top_level keeps seq(...) whole", identical(split_top_level("0, 0.5, seq(1,24,1), 48"), c("0", "0.5", "seq(1,24,1)", "48")), 1)
.QA <- c("0, abc", "0, 0.5, seq(1, 24, 1)")
qc_truthL("ask_times: invalid entry asked again", identical(quiet(ask_times("Times", "")), "0, 0.5, seq(1,24,1)"), 1)
qc_end()