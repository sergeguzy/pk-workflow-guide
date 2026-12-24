# CHECK 28 - Data tools: from raw files to the dataset of the model (QC step script 28_data_tools.R)
# Data: 3 small SIMULATED files (1-compartment oral model, 6 subjects, crossover R / T, 100 mg per period):
#   data/dt_conc.csv  ID FORM TIME CONC (ng/mL, as text: "BQL", "<0.5") MET (metabolite, nmol/L) PD (a response with a baseline)
#   data/dt_dose.csv  ID FORM TIME AMT;   data/dt_demog.csv  ID WT SEX AGE
# Proves: (1) a recipe of 14 steps (filter, custom formula, BQL rules around Tmax with Beal M6, properties with unit
#         conversions, change from baseline, join, merge with carry-along, arithmetic, pivot, stack, statistics, table,
#         ratios T / R, final order and sort) gives the recorded datasets; (2) hand checks of unit factors (ng/mL -> ug/L,
#         ng/mL -> mg/L, nmol/L -> ng/mL with MW 300, h -> min), BQL values, change from baseline, join and carry,
#         geometric mean, a T / R ratio, stack(pivot(x)) = x; (3) the R script that the recipe writes (dt_script), run in a
#         FRESH R process, writes the same csv as the app (dt_run + dt_write); (4) the recipe saved as json and read back
#         gives the same result.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("28_data_tools", "a 14-step data recipe on small simulated files; hand checks; its R script re-run in a fresh R process")
step_file <- qc_step("28_data_tools.R")

# ---- 1. unit factors by hand
qc_truth("hand: ng/mL -> ug/L = 1", dt_unit_factor("ng/mL", "ug/L"), 1, 1e-12)
qc_truth("hand: ng/mL -> mg/L = 0.001", dt_unit_factor("ng/mL", "mg/L"), 1e-3, 1e-12)
qc_truth("hand: nmol/L -> ng/mL, MW 300 = 0.3", dt_unit_factor("nmol/L", "ng/mL", mw = 300), 1e-9 * 300 / 1e-9 / 1e3, 1e-12)
qc_truth("hand: h -> min = 60; mg/L*h -> ng*h/mL = 1000", c(dt_unit_factor("h", "min"), dt_unit_factor("mg*h/L", "ng*h/mL")), c(60, 1000), 1e-12)

# ---- 2. the recipe
rules_excl <- data.frame(action = "exclude", col = "ID", op = "=", value = "6", repl = "", stringsAsFactors = FALSE)
pcols <- data.frame(col = c("CONC", "MET"), new = c("", ""), type = c("num", "num"), unit = c("ug/L", "ng/mL"), action = c("convert", "convert"), stringsAsFactors = FALSE)
tt <- c(0, 0.5, 1, 2, 4, 8, 12, 24); wcols <- make.names(paste0("C_", tt))
st <- function(op, inputs, out, args, note) list(op = op, inputs = inputs, out = out, args = args, note = note)
recipe <- list(name = "qc28",
  sources = list(list(name = "conc", path = qc_data_path("dt_conc.csv"), units = list(CONC = "ng/mL", MET = "nmol/L")),
                 list(name = "dose", path = qc_data_path("dt_dose.csv")), list(name = "demog", path = qc_data_path("dt_demog.csv"))),
  steps = list(
    st("filter", "conc", "c1", list(rules = rules_excl), "subject 6 left out"),
    st("transform", "c1", "c2", list(type = "custom", new = "PROF", expr = "paste(ID, FORM)"), "one profile = subject x formulation"),
    st("bql", "c2", "c3", list(conc = "CONC", id = "PROF", time = "TIME", lloq = 50, before = "0", after = "first_half"), "BQL: 0 before Tmax, M6 after"),
    st("props", "c3", "c4", list(cols = pcols, mw = 300), "units: CONC ng/mL -> ug/L, MET nmol/L -> ng/mL (MW 300)"),
    st("transform", "c4", "c5", list(type = "baseline", new = "CFB", x = "PD", by = c("ID", "FORM"), time = "TIME", start = "min", base = "change"), "change from baseline of PD"),
    st("join", c("c5", "demog"), "c6", list(key_a = "ID", key_b = "ID", how = "left"), "covariates"),
    st("merge", c("c6", "dose"), "c7", list(key_a = c("ID", "FORM", "TIME"), key_b = c("ID", "FORM", "TIME"), cols_b = "AMT", carry = TRUE), "doses, carried along"),
    st("transform", "c7", "c8", list(type = "arith", new = "DN", x = "CONC", y = "AMT", op = "x / y"), "dose-normalised concentration"),
    st("pivot", "c8", "wide", list(id_cols = c("ID", "FORM"), names_from = "TIME", values_from = "CONC", prefix = "C_"), "one column per time"),
    st("stack", "wide", "long", list(cols = wcols, name_col = "TCOL", value_col = "CONC"), "back to one row per time"),
    st("stats", "demog", "stw", list(vars = c("WT", "AGE"), by = "SEX", stats = c("N", "Mean", "SD", "CV%", "Median", "Geomean", "GeoCV%", "CI low", "CI high")), "statistics"),
    st("table", "demog", "tab", list(vars = c("WT", "AGE"), by = "SEX", format = "mean_sd"), "table for a report"),
    st("ratios", "c8", "rat", list(x = "CONC", id = "ID", factor = "FORM", ref = "R", keys = "TIME"), "T / R"),
    st("props", "c8", "final", list(drop = "PROF", order = c("ID", "FORM", "TIME", "AMT", "CONC"), sort = c("ID", "FORM", "TIME")), "the dataset of the model")))
R <- dt_run(recipe); D <- R$data
qc_expect_text("log of the recipe (dt_run)", R$log)
for (k in c("c3", "c4", "c5", "c7", "wide", "long", "stw", "tab", "rat", "final")) qc_expect(paste("dataset", k), D[[k]])
qc_expect("units of the final dataset", as.list(dt_units(D$final)))

# ---- 3. hand checks on the raw files
raw <- utils::read.csv(qc_data_path("dt_conc.csv"), na.strings = ".", stringsAsFactors = FALSE); dm <- qc_data("dt_demog.csv")
row <- function(x, id, f, t) x[x$ID == id & x$FORM == f & x$TIME == t, ]
qc_truth("hand: filter left out subject 6", c(nrow(D$c1), sum(D$c1$ID == 6)), c(sum(raw$ID != 6), 0), 0)
qc_truth("hand: BQL at time 0 (before Tmax) -> 0", unique(D$c3$CONC[D$c3$TIME == 0]), 0, 0)
qc_truth("hand: 46.42 < LLOQ 50 after Tmax (2 R 24 h) -> LLOQ/2", row(D$c3, 2, "R", 24)$CONC, 25, 0)
qc_truth("hand: '<0.5' after Tmax (2 T 24 h) -> LLOQ/2", row(D$c3, 2, "T", 24)$CONC, 25, 0)
qc_truth("hand: quantified value unchanged (1 R 4 h)", row(D$c3, 1, "R", 4)$CONC, 1651, 0)
qc_truth("hand: MET nmol/L x 0.3 = ng/mL (1 R 4 h)", row(D$c4, 1, "R", 4)$MET, row(raw, 1, "R", 4)$MET * 0.3, 1e-12)
qc_truth("hand: units after conversion", as.numeric(identical(unname(dt_units(D$c4)[c("CONC", "MET")]), c("ug/L", "ng/mL"))), 1, 0)
qc_truth("hand: change from baseline PD (1 R 4 h) = 66.4 - 51.5", row(D$c5, 1, "R", 4)$CFB, 66.4 - 51.5, 1e-12)
qc_truth("hand: join WT of subject 3 on all its rows", unique(D$c6$WT[D$c6$ID == 3]), dm$WT[dm$ID == 3], 0)
qc_truth("hand: merge outer (+ 2 dose rows of subject 6), AMT carried to every row", c(nrow(D$c7), sum(D$c7$AMT == 100, na.rm = TRUE)), c(nrow(D$c6) + 2, nrow(D$c6) + 2), 0)
qc_truth("hand: DN = CONC / AMT (1 T 2 h)", row(D$c8, 1, "T", 2)$DN, 1285 / 100, 1e-12)
f <- D$stw[D$stw$SEX == "F" & D$stw$Variable == "WT", ]
qc_truth("hand: geometric mean and mean of WT, women", c(f$Geomean, f$Mean), c(exp(mean(log(dm$WT[dm$SEX == "F"]))), mean(dm$WT[dm$SEX == "F"])), 1e-12)
x <- dm$WT[dm$SEX == "F"]; qc_truth("hand: 95 % CI of the mean (t), GeoCV%", c(f[["CI low"]], f[["GeoCV%"]]), c(mean(x) - stats::qt(0.975, 2) * stats::sd(x) / sqrt(3), 100 * sqrt(exp(stats::var(log(x))) - 1)), 1e-12)
qc_truth("hand: ratio T / R (1, 4 h) = 1593 / 1651", D$rat$Ratio[D$rat$ID == 1 & D$rat$TIME == 4], 1593 / 1651, 1e-12)
lg <- D$long; lg$TIME <- tt[match(lg$TCOL, wcols)]; c8 <- D$c8[!is.na(D$c8$FORM), ]
mm <- merge(c8[, c("ID", "FORM", "TIME", "CONC")], lg[, c("ID", "FORM", "TIME", "CONC")], by = c("ID", "FORM", "TIME"))
# (stack passes the values through text: 15 significant digits, hence relative differences ~1e-16, rounded away here)
qc_truth("hand: stack(pivot(x)) gives back every concentration", c(nrow(mm), round(max(abs(mm$CONC.x - mm$CONC.y) / pmax(abs(mm$CONC.x), 1e-300), na.rm = TRUE), 12), sum(is.na(mm$CONC.x) != is.na(mm$CONC.y))), c(nrow(c8), 0, 0), 0)

# ---- 4. the R script of the recipe, run in a fresh R process: same csv as the app
o1 <- qc_tmp("app"); o2 <- normalizePath(qc_tmp("script"), winslash = "/"); app_csv <- file.path(o1, "qc28_final.csv"); dt_write(D$final, app_csv)
scr <- dt_script(recipe, step_file, out_dir = o2); sf <- file.path(o2, "qc28_recipe.R"); writeLines(scr, sf, useBytes = TRUE)
mask <- function(x) { x <- gsub(normalizePath(file.path(QC$root, "data"), winslash = "/"), "<data>", x, fixed = TRUE); x <- gsub(o2, "<out>", x, fixed = TRUE)
  sub("on [0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}$", "on <date>", x) }
qc_expect_text("R script of the recipe (paths and date masked)", mask(scr))
rs <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(sf)), stdout = TRUE, stderr = TRUE)
sc_csv <- file.path(o2, "qc28_final.csv")
qc_truth("script in a fresh R process: ran and wrote qc28_final.csv", as.numeric(file.exists(sc_csv) && is.null(attr(rs, "status"))), 1, 0)
if (file.exists(sc_csv)) {
  qc_truth("script csv = app csv (byte for byte)", as.numeric(identical(readLines(sc_csv), readLines(app_csv))), 1, 0)
  qc_truth("script units csv = app units csv", as.numeric(identical(readLines(sub("\\.csv$", "_units.csv", sc_csv)), readLines(sub("\\.csv$", "_units.csv", app_csv)))), 1, 0) }

# ---- 5. the recipe saved (json) and read back
if (qc_needs("jsonlite")) { r2 <- dt_load(dt_save(recipe, qc_tmp("json")))
  qc_truth("json round trip: same final dataset", as.numeric(isTRUE(all.equal(dt_run(r2)$data$final, D$final, check.attributes = FALSE))), 1, 0) }
# ---- 6. "What is new" after a step (dt_new) and the record of the final dataset (fd_set / fd_get)
a <- data.frame(ID = rep(1:3, each = 4), TIME = rep(0:3, 3), C = c(NA, 3, 2, 1, NA, 6, 4, 2, NA, 9, 6, 3), WT = rep(c(60, 70, 80), each = 4))
b <- a[a$ID != 2, ]; b$C <- b$C / 1000; b$LWT <- log(b$WT); b$WT <- NULL; z <- dt_new(a, b)
qc_truth("what is new: 4 rows fewer, 1 subject fewer, LWT new, WT removed", as.numeric(c("4 rows fewer (12 -> 8)", "1 subjects fewer (3 -> 2)", "new columns: LWT", "columns removed: WT") %in% z$text), rep(1, 4), 0)
b <- a; b$C <- b$C / 1000; qc_truth("what is new: 9 values of C changed, the 3 missing ones not", as.numeric("values changed: C (9 rows)" %in% dt_new(a, b)$text), 1, 0)
if (qc_needs("jsonlite")) { h <- qc_tmp("final"); f <- file.path(h, "d.csv"); utils::write.csv(a, f, row.names = FALSE); x <- fd_set(h, f)
  qc_truth("final dataset: rows, columns, subjects; file unchanged", c(x$rows, x$columns, x$subjects, x$changed), c(12, 4, 3, 0), 0)
  cat("9,9,9,9\n", file = f, append = TRUE); qc_truth("final dataset: a file changed on the disk is noticed", as.numeric(fd_get(h)$changed), 1, 0) }
qc_end()
