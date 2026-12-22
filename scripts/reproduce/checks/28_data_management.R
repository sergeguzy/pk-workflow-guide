# CHECK 28 (part 2) - Data management: raw files -> the dataset of the model (QC step script 28_data_tools.R)
# Data: 3 small SIMULATED raw files, written by this check (2 subjects): a dosing log with dates and clock times and a
#   duplicated record; a laboratory file with dates, a "BQL" text and a negative value; demographics with SEX as text.
# Proves: (1) dates and clock times -> hours (ISO, day-first, SAS 31JAN2024:08:30:00, Excel day numbers) by hand;
#         (2) the NONMEM and RsNLME datasets built from doses + samples: order, EVID, MDV, CMT, TAFD, TAD (with ADDL / II)
#         by hand; (3) covariates carried (LOCF / NOCB / baseline), BMI, BSA, Cockcroft-Gault, CKD-EPI 2021, ideal weight by
#         hand; recode and classes; (4) exclusions with reasons, duplicates, the data checks find each planted problem;
#         (5) a 14-step recipe from the raw files, its R script re-run in a FRESH R process writes the same csv, and the
#         recipe saved as json gives the same datasets.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("28_data_management", "raw dosing / lab / demography files -> NONMEM and RsNLME datasets; hand checks; the R script in a fresh R process")
step_file <- qc_step("28_data_tools.R")
H <- function(x) as.POSIXct(x, tz = "UTC")

# ---- 1. dates and clock times
p <- dt_parse_datetime(c("2024-01-31 08:30", "31/01/2024 10:30", "31JAN2024:12:30:00", "2024-02-01", "45322"))
qc_truth("hand: hours between 2024-01-31 08:30, 31/01/2024 10:30, 31JAN2024:12:30:00, 2024-02-01 00:00", diff(p[1:4]) / 3600, c(2, 2, 11.5), 1e-12)
qc_truth("hand: Excel day 45322 = 2024-01-31", p[5], as.numeric(H("2024-01-31")), 0)
qc_truth("hand: 02/03/2024 day first = 2 March, month first = 3 February",
         c(dt_parse_datetime("02/03/2024", TRUE), dt_parse_datetime("02/03/2024", FALSE)), as.numeric(H(c("2024-03-02", "2024-02-03"))), 0)
d <- data.frame(ID = c(1, 1, 2), D = c("31/01/2024", "01/02/2024", "05/02/2024"), C = c("08:00", "10:30", "21:00"))
qc_truth("hand: hours from the first record of each subject", dt_datetime(d, "D", "C", "T", by = "ID")$T, c(0, 26.5, 0), 1e-12)

# ---- 2. the dataset of the model
dose <- data.frame(ID = c(2, 1, 1), TIME = c(0, 0, 24), AMT = c(50, 100, 100), WT = c(80, 70, 70), ROUTE = c("IV", "ORAL", "ORAL"))
obs <- data.frame(ID = c(1, 1, 1, 2, 2, 1), TIME = c(1, 24, 26, 2, 0, -0.5), DV = c(5, 1, 6, 3, 9, NA), ANALYTE = "P")
nm <- dt_nlmeds(dose, obs, dose_by = "ROUTE", obs_by = "ANALYTE", cmt_map = "ORAL=1; IV=2; P=2", fill = "WT")
qc_truth("hand: sorted by subject and time, the dose before the sample at 24 h (TIME)", nm$TIME, c(-0.5, 0, 1, 24, 24, 26, 0, 0, 2), 0)
qc_truth("hand: EVID", nm$EVID, c(0, 1, 0, 1, 0, 0, 1, 0, 0), 0)
qc_truth("hand: MDV (doses and the missing value)", nm$MDV, c(1, 1, 0, 1, 0, 0, 1, 0, 0), 0)
qc_truth("hand: CMT from ORAL=1; IV=2; P=2", nm$CMT, c(2, 1, 2, 1, 2, 2, 2, 2, 2), 0)
qc_truth("hand: TAFD", nm$TAFD, c(-0.5, 0, 1, 24, 24, 26, 0, 0, 2), 1e-12)
qc_truth("hand: TAD (missing before the first dose)", ifelse(is.na(nm$TAD), -99, nm$TAD), c(-99, 0, 1, 0, 0, 2, 0, 0, 2), 1e-12)
qc_truth("hand: WT carried to the samples", nm$WT, c(70, 70, 70, 70, 70, 70, 80, 80, 80), 0)
a <- dt_nlmeds(data.frame(ID = 1, TIME = 0, AMT = 10, ADDL = 3, II = 12), data.frame(ID = 1, TIME = c(5, 30, 50), DV = 1), addl = "ADDL", ii = "II")
qc_truth("hand: TAD with ADDL 3 / II 12 at 5, 30, 50 h = 5, 6, 14", a$TAD[-1], c(5, 6, 14), 1e-12)
rs <- dt_nlmeds(dose, obs, layout = "rsnlme", dose_by = "ROUTE", obs_name = "CObs")
qc_truth("hand: RsNLME columns ORAL, IV, CObs and no AMT / EVID / CMT", as.numeric(c(all(c("ORAL", "IV", "CObs", "MDV") %in% names(rs)), !any(c("AMT", "EVID", "CMT") %in% names(rs)))), c(1, 1), 0)
qc_truth("hand: RsNLME amounts of subject 1 in ORAL", ifelse(is.na(rs$ORAL[rs$ID == 1]), -99, rs$ORAL[rs$ID == 1]), c(-99, 100, -99, 100, -99, -99), 0)
qc_expect("NONMEM dataset of the small example", nm)
qc_expect("RsNLME dataset of the small example", rs)

# ---- 3. covariates
f <- data.frame(ID = c(1, 1, 1, 2, 2), T = c(2, 0, 1, 0, 1), WT = c(NA, NA, 70, 80, NA))
qc_truth("hand: carry WT, last then next, in time order", dt_fill(f, "WT", "ID", "locf_nocb", "T")$WT, c(70, 70, 70, 80, 80), 0)
qc_truth("hand: carry WT, last value only (row 2 = first time stays missing)", ifelse(is.na(x <- dt_fill(f, "WT", "ID", "locf", "T")$WT), -99, x), c(70, -99, 70, 80, 80), 0)
cv <- data.frame(WT = 70, HT = 175, AGE = 40, SEX = c("M", "F"), SCR = c(1, 0.6))
qc_truth("hand: BMI 70 kg 175 cm", dt_derive(cv, "BMI")$BMI[1], 70 / 1.75^2, 1e-12)
qc_truth("hand: BSA Mosteller and DuBois", c(dt_derive(cv, "BSA")$BSA[1], dt_derive(cv, "BSA_DUBOIS")$BSA_DUBOIS[1]), c(sqrt(175 * 70 / 3600), 0.007184 * 70^0.425 * 175^0.725), 1e-12)
qc_truth("hand: Cockcroft-Gault (140 - 40) x 70 / (72 x SCR), x 0.85 for the woman", dt_derive(cv, "CRCL")$CRCL, c(100 * 70 / 72, 100 * 70 / (72 * 0.6) * 0.85), 1e-12)
qc_truth("hand: Cockcroft-Gault with SCR 88.42 umol/L = 1 mg/dL", dt_derive(data.frame(WT = 70, AGE = 40, SEX = "M", SCR = 88.42), "CRCL", scr_unit = "umol/L")$CRCL, 100 * 70 / 72, 1e-12)
qc_truth("hand: CKD-EPI 2021 (man SCR 1, woman SCR 0.6, 40 y)", dt_derive(cv, "EGFR")$EGFR,
         c(142 * (1 / 0.9)^-1.2 * 0.9938^40, 142 * (0.6 / 0.7)^-0.241 * 0.9938^40 * 1.012), 1e-12)
qc_truth("hand: ideal body weight 175 cm", dt_derive(cv, "IBW")$IBW, c(50, 45.5) + 2.3 * (175 / 2.54 - 60), 1e-12)
qc_truth("hand: recode M = 0, F = 1, the others missing", ifelse(is.na(x <- dt_recode(data.frame(S = c("M", "F", "U")), "S", c("M", "F"), c("0", "1"), "SN", "missing")$SN), -99, x), c(0, 1, -99), 0)
qc_truth("hand: classes at 50, 80 (45, 50, 70, 100 -> 1, 2, 2, 3)", dt_bin(data.frame(W = c(45, 50, 70, 100)), "W", c(50, 80))$W_CLASS, c(1, 2, 2, 3), 0)

# ---- 4. exclusions, duplicates, checks
e <- dt_exclude(dt_exclude(data.frame(ID = 1:4, DV = c(1, -1, 500, 2)), "DV < 0", "negative"), "DV > 100 | DV < 0", "outlier")
qc_truth("hand: EXCL flags", e$EXCL, c(0, 1, 1, 0), 0)
qc_truth("hand: the reasons add up", as.numeric(identical(e$EXCL_REASON, c(NA, "negative; outlier", "outlier", NA))), 1, 0)
qc_truth("hand: duplicates on ID and T, the first kept", dt_distinct(data.frame(ID = c(1, 1, 2, 2), T = c(0, 0, 1, 1), V = 1:4), c("ID", "T"))$V, c(1, 3), 0)
k <- data.frame(ID = c(1, 1, 1, 2, 2, 1, 3, 1), TIME = c(0, 2, 1, 0, -1, 3, 0, 2), DV = c(NA, "5", "BQL", NA, "-2", "4", NA, "5"), EVID = c(1, 0, 0, 1, 0, 0, 0, 0), WT = c(70, 70, 71, 80, 80, 70, 60, 70))
ck <- dt_checks(k, "ID", "TIME", "DV", "EVID", ranges = "WT 65 100")
planted <- list("duplicate row" = 8, "time order" = 3, "negative time" = 5, "subject split" = 6, "response not a number" = 3, "negative response" = 5,
                "no dose" = 7, "out of range" = 7, "observation before the first dose" = 5)
qc_truth("hand: each planted problem found at its row (9 problems)", vapply(names(planted), function(w) as.numeric(any(ck$CHECK == w & ck$ROW == planted[[w]])), 0), rep(1, 9), 0)
qc_expect("data checks of the planted problems", ck)

# ---- 5. a recipe from raw files; its R script in a fresh R; json
td <- qc_tmp("raw")
writeLines(c("SUBJ,DOSEDATE,DOSETIME,DOSE_MG,ROUTE", "101,31/01/2024,08:00,100,ORAL", "101,01/02/2024,08:00,100,ORAL", "102,31/01/2024,09:00,50,IV", "102,31/01/2024,09:00,50,IV"), file.path(td, "dosing.csv"))
writeLines(c("SUBJ,SAMPDATE,SAMPTIME,CONC,ANALYTE", "101,31/01/2024,07:45,BQL,PARENT", "101,31/01/2024,09:00,5.2,PARENT", "101,01/02/2024,07:55,1.1,PARENT", "101,01/02/2024,10:00,6.3,PARENT",
             "102,31/01/2024,09:30,12,PARENT", "102,31/01/2024,13:00,-3,PARENT", "102,31/01/2024,21:00,2.2,PARENT"), file.path(td, "pk.csv"))
writeLines(c("SUBJ,SEX,AGE,WT,HT,SCR", "101,M,40,70,175,1.0", "102,F,55,62,160,0.8"), file.path(td, "demog.csv"))
src <- function(n, f) list(name = n, path = file.path(td, f)); st <- function(op, out, inputs, args) list(op = op, out = out, note = "", inputs = inputs, args = args)
R <- list(name = "dm_check", sources = list(src("dosing", "dosing.csv"), src("pk", "pk.csv"), src("demog", "demog.csv")), steps = list(
  st("distinct", "doses1", "dosing", list(cols = character(0))),
  st("datetime", "doses2", "doses1", list(date = "DOSEDATE", time = "DOSETIME", new = "TIME", by = character(0), origin = "fixed", unit = "h", day_first = TRUE, ref = "2024-01-31 00:00")),
  st("datetime", "pk2", "pk", list(date = "SAMPDATE", time = "SAMPTIME", new = "TIME", by = character(0), origin = "fixed", unit = "h", day_first = TRUE, ref = "2024-01-31 00:00")),
  st("filter", "pk3", "pk2", list(rules = data.frame(action = "replace", col = "CONC", op = "=", value = "BQL", repl = "", stringsAsFactors = FALSE), case = FALSE)),
  st("derive", "dem2", "demog", list(what = "CRCL", wt = "WT", ht = "", age = "AGE", sex = "SEX", scr = "SCR", female = "F", scr_unit = "mg/dL", new = "")),
  st("derive", "dem3", "dem2", list(what = "BMI", wt = "WT", ht = "HT", age = "", sex = "", scr = "", female = "F", scr_unit = "mg/dL", new = "")),
  st("recode", "dem4", "dem3", list(col = "SEX", from = c("M", "F"), to = c("0", "1"), new = "SEXN", other = "keep")),
  st("bin", "dem5", "dem4", list(col = "AGE", breaks = c("50"), labels = c("<50", ">=50"), new = "AGEC", right = FALSE)),
  st("join", "pk4", c("pk3", "dem5"), list(key_a = "SUBJ", key_b = "SUBJ", how = "left", cols_b = character(0))),
  st("nlmeds", "nm", c("doses2", "pk4"), list(id = "SUBJ", time = "TIME", amt = "DOSE_MG", dv = "CONC", layout = "nonmem", dose_by = "ROUTE", obs_by = "ANALYTE", dose_name = "1", obs_name = "2",
     cmt_map = "ORAL=1; IV=2; PARENT=2", addl = "", ii = "", ties = "dose", fill = c("SEXN", "AGE", "WT", "CRCL", "BMI", "AGEC"), tafd = TRUE, tad = TRUE)),
  st("checks", "chk", "nm", list(id = "ID", time = "TIME", dv = "DV", evid = "EVID", amt = "", ranges = "WT 40 150", most = 200L)),
  st("exclude", "nm2", "nm", list(cond = "DV < 0", reason = "negative concentration", action = "flag", flag = "EXCL", rcol = "EXCL_REASON")),
  st("fill", "nm3", "nm2", list(cols = c("SEX"), by = c("ID"), how = "locf_nocb", time = "TIME")),
  st("nlmeds", "rs", c("doses2", "pk4"), list(id = "SUBJ", time = "TIME", amt = "DOSE_MG", dv = "CONC", layout = "rsnlme", dose_by = "", obs_by = "", dose_name = "Aa", obs_name = "CObs",
     cmt_map = "", addl = "", ii = "", ties = "dose", fill = c("WT"), tafd = TRUE, tad = TRUE))))
x <- dt_run(R); D <- x$data; nm <- D$nm3
qc_truth("hand: 3 doses (the duplicated record removed) + 7 samples", c(nrow(D$doses1), nrow(nm)), c(3, 10), 0)
qc_truth("hand: sample times of 101 in h from 2024-01-31 00:00", nm$TIME[nm$ID == 101 & nm$EVID == 0], c(7.75, 9, 31 + 55 / 60, 34), 1e-12)
qc_truth("hand: TAD of the 101 sample at 10:00 on day 2 = 2 h", nm$TAD[nm$ID == 101 & nm$TIME == 34], 2, 1e-12)
qc_truth("hand: CrCL of 102 on its dose row = (140 - 55) x 62 / (72 x 0.8) x 0.85", nm$CRCL[nm$ID == 102 & nm$EVID == 1], (140 - 55) * 62 / (72 * 0.8) * 0.85, 1e-12)
qc_truth("hand: the negative value flagged with its reason", c(sum(nm$EXCL), as.numeric(nm$EXCL_REASON[nm$EXCL == 1] == "negative concentration")), c(1, 1), 0)
for (k in c("nm3", "rs", "chk")) qc_expect(paste("recipe dataset", k), D[[k]])
qc_expect_text("recipe log", x$log)
app_csv <- file.path(td, "app_rs.csv"); dt_write(D$rs, app_csv); out <- qc_tmp("script"); sf <- file.path(out, "dm_check.R")
writeLines(dt_script(R, step_file, out), sf); system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(sf)), stdout = FALSE, stderr = FALSE)
sc_csv <- file.path(out, "dm_check_rs.csv")
qc_truth("the recipe's R script (fresh R process) writes the file", as.numeric(file.exists(sc_csv)), 1, 0)
if (file.exists(sc_csv)) qc_truth("script csv = app csv (byte for byte)", as.numeric(identical(readLines(sc_csv), readLines(app_csv))), 1, 0)
if (qc_needs("jsonlite")) { r2 <- dt_load(dt_save(R, qc_tmp("json"))); y <- dt_run(r2)$data
  qc_truth("json round trip: same datasets", as.numeric(all(vapply(names(D), function(k) isTRUE(all.equal(D[[k]], y[[k]], check.attributes = FALSE)), TRUE))), 1, 0) }
qc_end()
