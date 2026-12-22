# CHECK 00 - Shared tools: questions, answers, files (QC step script 00_shared_questions_and_files.R)
# Data: none (the answers are typed by this check through a queue that replaces the console; all files go to a temp folder)
# Proves: every question helper (ask, ask_yn, ask_choice, ask_number) returns the answer given, or the default on Enter,
#         and asks again after an invalid answer; every answer is recorded WITH its question; a saved session is replayed
#         without asking while the questions are unchanged, and asked live again from the first changed question; the
#         answers file (.rds) and the re-run script (step3_rerun_all_answers.R) hold exactly the answers given; the results
#         index (RESULTS_INDEX.txt) lists and describes the result files; the app bridge returns the app's answer.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("00_shared_questions_and_files", "question helpers, answer recording / replay, re-run script and results index")
qc_step("00_shared_questions_and_files.R")
# qc_truth reads numbers: TRUE / FALSE are given to it as 1 / 0
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)

# saved answers go to a temp folder (never to the user's own mmdl_tools folder)
options(mmdl.tools_dir = qc_tmp("tools"))

# 1. the app bridge (before the console is replaced): the answer written by the app (a.txt) is returned, q.json removed
bd <- qc_tmp("bridge"); writeLines("my answer", file.path(bd, "a.txt"))
options(pkwf.bridge_dir = bd)
x <- utils::capture.output(a_br <- .bridge_ask("Dose of the first period [50]: "))
options(pkwf.bridge_dir = NULL)
qc_truthL("bridge: the app's answer is returned", a_br == "my answer", 1, 0)
qc_truthL("bridge: question and answer files removed", file.exists(file.path(bd, "a.txt")) + file.exists(file.path(bd, "q.json")), 0, 0)

# the console is replaced by a queue of typed answers (.QA); a question with no answer left = error
.QA <- character(0)
.read_line_raw <- function(prompt) { if (!length(.QA)) stop("no typed answer left for: ", prompt, call. = FALSE)
  x <- .QA[1]; .QA <<- .QA[-1]; x }
say <- function(...) { .QA <<- c(...); invisible(NULL) }
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }

# 2. question helpers (answer typed -> value returned)
say("", "Theophylline", "", "n", "maybe", "y", "2", "", "beta", "abc", "20", "3", "")
r <- list(
  ask_default   = quiet(ask("Name of the run", "run1")),
  ask_typed     = quiet(ask("Drug name", "")),
  ask_yn_enter  = quiet(ask_yn("Fit now?", TRUE)),
  ask_yn_n      = quiet(ask_yn("Fit now?", TRUE)),
  ask_yn_retry  = quiet(ask_yn("Plot the data?", FALSE)),
  choice_number = quiet(ask_choice("Error model:", c("alpha", "beta", "gamma"))),
  choice_enter  = quiet(ask_choice("Error model 2:", c("alpha", "beta", "gamma"), "gamma")),
  choice_text   = quiet(ask_choice("Error model 3:", c("alpha", "beta", "gamma"))),
  number_retry  = quiet(ask_number("Number of compartments", 1, integer = TRUE, min = 1, max = 10)),
  number_enter  = quiet(ask_number("Number of cores", 4, integer = TRUE, min = 1, max = 64)))
qc_truthL("ask: Enter = default, typed = typed", c(r$ask_default == "run1", r$ask_typed == "Theophylline"), c(1, 1), 0)
qc_truthL("ask_yn: Enter / n / invalid then y", c(r$ask_yn_enter, r$ask_yn_n, r$ask_yn_retry), c(TRUE, FALSE, TRUE), 0)
qc_truthL("ask_choice: by number / Enter / by text", c(r$choice_number == "beta", r$choice_enter == "gamma", r$choice_text == "beta"), c(1, 1, 1), 0)
qc_truthL("ask_number: invalid, out of range, then 3; Enter = 4", c(r$number_retry, r$number_enter), c(3, 4), 0)
qc_truthL("every typed answer used once", length(.QA), 0, 0)
qc_expect("answers returned", lapply(r, as.character))

# 3. every answer is recorded with its question
hist <- .S3$hist; qs <- .S3$qs
qc_truthL("recorded answers = answers typed", all(hist == c("", "Theophylline", "", "n", "maybe", "y", "2", "", "beta", "abc", "20", "3", "")), 1, 0)
qc_expect("recorded answers and questions", data.frame(answer = hist, question = qs))

# 4. replay: the same questions are answered from the record (nothing typed)
.S3$pos <- 0L; .QA <- character(0)
r2 <- list(quiet(ask("Name of the run", "run1")), quiet(ask("Drug name", "")), quiet(ask_yn("Fit now?", TRUE)))
qc_truthL("replay: same answers, nothing asked", c(r2[[1]] == "run1", r2[[2]] == "Theophylline", r2[[3]] == TRUE, .S3$pos == 3L), c(1, 1, 1, 1), 0)
# a CHANGED question: the replay stops there and the question is asked live; the later answers are dropped
say("Caffeine")
r3 <- quiet(ask("Drug name (changed question)", ""))
.s3_close()
qc_truthL("changed question: asked live, record cut after it", c(r3 == "Caffeine", length(.S3$hist) == 4L, .S3$hist[4] == "Caffeine"), c(1, 1, 1), 0)

# 5. the answers file (continue where I stopped)
sv <- readRDS(.s3_file())
qc_truthL("answers file = recorded answers", identical(sv$hist, .S3$hist) && identical(sv$qs, .S3$qs), 1, 0)

# 6. back: typing b signals 'back'
qc_truthL("typing b goes back", identical(tryCatch({ .s3_back_if("b"); "no" }, s3_back = function(c) "back"), "back"), 1, 0)
qc_truthL("%||%", c(NULL %||% 2, 1 %||% 2), c(2, 1), 0)

# 7. the re-run script holds exactly the answers (it re-runs the session without questions)
md <- qc_tmp("models"); unlink(list.files(md, full.names = TRUE, recursive = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE)
.S3$dirs$models <- normalizePath(md, winslash = "/")
invisible(quiet(.s3_write_rerun()))
rr <- readLines(file.path(md, "step3_rerun_all_answers.R"))
e <- new.env(); eval(parse(text = rr[seq(grep("^answers <- c\\(", rr), grep("^\\)$", rr)[1])]), e)
qc_truthL("re-run script: answers = recorded answers", identical(unname(e$answers), .S3$hist), 1, 0)
qc_expect_text("re-run script (without date and script paths)", rr[!grepl("^#  Written by|^  \".*\\.R\",$|^step3 <- c\\(|^  file.path", rr)])

# 8. .s3_dir: a result folder is made once; after Back to another place the empty old one is removed
d1 <- .s3_dir("eda|A", function() file.path(md, "eda_A")); d1b <- .s3_dir("eda|A", function() file.path(md, "eda_other"))
d2 <- .s3_dir("eda|B", function() file.path(md, "eda_B"))
qc_truthL("result folder made once, empty old one removed", c(identical(d1, d1b), dir.exists(d2), dir.exists(d1)), c(1, 1, 0), 0)

# 9. results index: every file listed with its description, latest fit per response at the top
unlink(d2, recursive = TRUE)
writeLines(c("##MAP  id=ID time=TIME Aa=Aa CObs=CONC", "##MODEL"), file.path(md, "m1.mmdl")); writeLines("test(){}", file.path(md, "m1.mdl"))
fd <- file.path(md, "fitmodel_m1_01"); dir.create(fd); writeLines("theta", file.path(fd, "theta.csv"))
utils::write.csv(data.frame(ID = 1, ObsName = "CObs"), file.path(fd, "residuals.csv"), row.names = FALSE)
dir.create(file.path(md, "GOF_fitmodel_m1_01")); dir.create(file.path(md, "VPC_fitmodel_m1_01"))
writeLines("x", file.path(md, "preview_1cmt.png")); writeLines("x", file.path(md, "eda_log.txt"))
writeLines("x", file.path(md, "final_parameter_estimates.csv"))
.S3$t0 <- Sys.time() - 3600
f <- quiet(.s3_write_index(quiet = TRUE))
ix <- readLines(f); ix <- ix[!grepl("^Written:", ix)]; ix <- gsub(normalizePath(md, winslash = "/"), "<FOLDER>", ix, fixed = TRUE)
qc_expect_text("RESULTS_INDEX.txt (folder replaced by <FOLDER>)", ix)
qc_truthL("index: response CONC found from the ##MAP of the fit's model", any(grepl("^  CONC   \\(model m1, most recent fit\\)", ix)), 1, 0)
qc_end()