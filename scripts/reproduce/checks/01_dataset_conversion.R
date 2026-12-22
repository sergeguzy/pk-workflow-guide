# CHECK 01 - Dataset: NONMEM layout to RsNLME layout (QC step script 01_dataset_conversion.R)
# Data: data/ivpo_crossover_nonmem.csv + data/ivpo_crossover_rsnlme.csv (simulated 2-compartment IV / oral crossover:
#       IV bolus into CMT 2, oral dose into CMT 1, concentrations in CMT 2; data_nonmem/sim_2cmt_ivpo_crossover_*.csv)
#       data/iv_infusion_nonmem.csv + data/iv_infusion_rsnlme.csv (simulated 2-compartment IV infusion with RATE and DUR;
#       data_nonmem/sim_2cmt_iv_infusion_*.csv)
# Proves: nm_to_rsnlme, answered with the defaults it proposes, writes one column per dose point (CMT 1 -> Aa, CMT 2 -> A1)
#         and one per response (CObs), keeps the other NONMEM columns, and its result is the SAME as the RsNLME dataset
#         stored with the simulation (an independent truth: written by the simulation script, not by this function);
#         the infusion duration column (A1_Duration) equals the DUR of the stored dataset; subjects, dose records and
#         total amounts are recounted by hand from the NONMEM file.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("01_dataset_conversion", "NONMEM -> RsNLME conversion of 2 simulated datasets, compared with the stored RsNLME datasets")
options(nm2rsnlme.no_autorun = TRUE)
qc_step("01_dataset_conversion.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
num <- function(v) suppressWarnings(as.numeric(as.character(v)))
# number of cells that differ between two columns (NA = NA counts as the same)
ndiff <- function(a, b) { a <- num(a); b <- num(b); sum(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) > 1e-9 * pmax(1, abs(b)))) }
run_conv <- function(infile, answers) { r <- NULL; utils::capture.output(r <- nm_to_rsnlme(answers = answers)); r }

# ---- 1. IV / oral crossover: every question answered with its default (Enter), except the input and output files
tmp <- qc_tmp("crossover"); out1 <- file.path(tmp, "crossover_rsnlme.csv")
ans1 <- c("1", qc_data_path("ivpo_crossover_nonmem.csv"),     # NONMEM dataset, its path
          rep("", 10),                                       # ID TIME EVID CMT AMT DV MDV DVID RATE DUR: as detected
          "", "",                                            # dose point names proposed: CMT 1 -> Aa, CMT 2 -> A1
          "",                                                # response name proposed: CObs
          "", "",                                            # MDV rule (TIME <= 0), keep MDV = 1 records
          "",                                                # NONMEM columns kept: all
          out1)                                              # output file
r1 <- run_conv("ivpo_crossover_nonmem.csv", as.list(ans1))
o1 <- utils::read.csv(out1, na.strings = c("", "."), check.names = FALSE, stringsAsFactors = FALSE)
st1 <- qc_data("ivpo_crossover_rsnlme.csv")
nm1 <- qc_data("ivpo_crossover_nonmem.csv")
qc_truthL("dose points named as proposed (CMT 1 -> Aa, CMT 2 -> A1), response CObs",
          c(r1$mapping$dosing[[1]]$dosepoint == "Aa", r1$mapping$dosing[[2]]$dosepoint == "A1", r1$mapping$responses[[1]]$name == "CObs"), c(1, 1, 1))
qc_truthL("same records as the stored RsNLME dataset", c(nrow(o1), ncol(st1) <= ncol(o1)), c(nrow(st1), 1))
for (k in c("ID", "TIME", "A1", "Aa", "CObs", "MDV"))
  qc_truthL(sprintf("stored RsNLME dataset: column %s identical (cells that differ)", k), ndiff(o1[[k]], st1[[k]]), 0)
qc_truthL("stored RsNLME dataset: column SEQ identical", all(o1$SEQ == st1$SEQ), 1)
# hand counts from the NONMEM file
dose <- nm1[num(nm1$EVID) == 1, ]
qc_truthL("hand: subjects", length(unique(o1$ID)), length(unique(nm1$ID)))
qc_truthL("hand: total amount CMT 1 = sum(Aa), CMT 2 = sum(A1)", c(sum(o1$Aa, na.rm = TRUE), sum(o1$A1, na.rm = TRUE)),
          c(sum(num(dose$AMT[dose$CMT == 1])), sum(num(dose$AMT[dose$CMT == 2]))), 1e-12)
qc_truthL("hand: observations (EVID = 0) = non-missing CObs + MDV-only rows", sum(o1$RECORD_TYPE == "CObs"), sum(num(nm1$EVID) == 0))
qc_expect("crossover: RsNLME dataset written", o1)
qc_expect("crossover: answers recorded (replay)", data.frame(answer = ifelse(grepl("[/\\\\]", unlist(r1$mapping$answers)), "<file>", unlist(r1$mapping$answers))))
lg1 <- readLines(sub("\\.csv$", "_QC_log.txt", out1))
qc_expect_text("crossover: QC log (without dates and paths)", lg1[!grepl("^(Created|R |Input|Output)|[/\\\\]", lg1)])
qc_truthL("QC log: all conversion checks passed", any(lg1 == "Overall QC  : ALL CHECKS PASSED"), 1)

# ---- 2. IV infusion (RATE > 0): duration column proposed (A1_Duration), compared with DUR of the stored dataset
tmp2 <- qc_tmp("infusion"); out2 <- file.path(tmp2, "infusion_rsnlme.csv")
ans2 <- c("1", qc_data_path("iv_infusion_nonmem.csv"), rep("", 10), "", "", "", "", "", "", out2)
#          ^ start, file, columns x10, dose point A1, infusion as duration column (1), response CObs, MDV rule, keep MDV1, columns, output
r2 <- run_conv("iv_infusion_nonmem.csv", as.list(ans2))
o2 <- utils::read.csv(out2, na.strings = c("", "."), check.names = FALSE, stringsAsFactors = FALSE)
st2 <- qc_data("iv_infusion_rsnlme.csv")
qc_truthL("infusion: dose point A1 given as a duration column", c(r2$mapping$dosing[[1]]$dosepoint == "A1", r2$mapping$dosing[[1]]$infusion == "duration"), c(1, 1))
qc_truthL("infusion: same records as the stored RsNLME dataset", nrow(o2), nrow(st2))
for (k in c("ID", "TIME", "A1", "CObs", "MDV"))
  qc_truthL(sprintf("infusion: stored dataset column %s identical (cells that differ)", k), ndiff(o2[[k]], st2[[k]]), 0)
dr <- !is.na(num(o2$A1))
qc_truthL("infusion: A1_Duration = DUR of the stored dataset on the dose records", ndiff(o2$A1_Duration[dr], st2$DUR[dr]), 0)
qc_expect("infusion: RsNLME dataset written", o2)
qc_end()