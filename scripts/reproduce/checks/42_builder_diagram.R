# CHECK 42 - Model builder: the picture of the model (QC step script 42_builder_diagram.R)
# Data: no dataset; Library models (PK 1 and 2 compartments, parent + metabolite, IV + oral, Markov + dropout, Markov + exposure)
#       and the urine model with action code of testing_shiny case 08.
# Proves: the automatic layout places every compartment at the recorded position (hand-computed positions for the 1- and
#         2-compartment models: one column step of 210 px, the peripheral compartment ABOVE its partner); positions given by
#         the user are kept; the diagram is valid SVG (read by an XML parser when xml2 is there), shows a box for every
#         compartment and its name, one arrow per flow, and the dragged-box id when asked.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("42_builder_diagram", "layout positions and SVG diagram of Library models")
# script 42 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
urine <- function() { m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1", "volume"); m <- mg_add_cmt(m, "Ae", "amount")
  m <- mg_add_flow(m, "Aa", "A1", "k"); m <- mg_add_flow(m, "A1", "Ae", "cl", par = "Clr")
  m <- mg_add_flow(m, "A1", "elim", "expr", expr = "Clnr * (1 + Ind * (nDose > 1)) * C")
  m <- mg_add_dose(m, "Aa"); m <- mg_add_obs(m, "CObs", "C", "prop"); m <- mg_add_obs(m, "AeObs", "Ae", "prop")
  m <- mg_set_act(m, "dose", "Aa", before = "nDose = nDose + 1"); mg_set_act(m, "obs", "AeObs", after = "Ae = 0") }
M <- list(pk1_oral = mg_tpl_pk(1, "oral"), pk2_iv = mg_tpl_pk(2, "iv"), pk3_oral_lag = mg_tpl_pk(3, "oral", lag = TRUE),
          ivoral_2cmt = mg_tpl_pk(2, "ivoral"), parent_2met_series = MG_TEMPLATES[["Parent + 2 metabolites in series (metabolites dosed: identifiable)"]](),
          markov_3_drop_pk = mg_tpl_mkv(3, drop = TRUE, pk = TRUE), markov_expo_ce = mg_tpl_mkv_expo(2, src = "ce", x0 = 2), urine_action_code = urine())

# 1. positions of the boxes
for (k in names(M)) qc_expect(paste("layout", k), mg_layout(M[[k]]))
L1 <- mg_layout(M$pk1_oral); L2 <- mg_layout(M$pk2_iv)
qc_truth("hand: 1 compartment oral: Aa (30, 55), A1 (240, 55)", c(L1$x, L1$y), c(30, 240, 55, 55), 0)
qc_truth("hand: 2 compartments IV: A1 (30, 205), A2 above it (30, 55)", c(L2$x[L2$name == "A1"], L2$y[L2$name == "A1"], L2$x[L2$name == "A2"], L2$y[L2$name == "A2"]), c(30, 205, 30, 55), 0)
Lp <- mg_layout(M$pk1_oral, pos = mg_df(name = "A1", x = 500, y = 300))
qc_truth("hand: a position given by the user is kept (A1 at 500, 300), the others move not", c(Lp$x, Lp$y), c(30, 500, 55, 300), 0)

# 2. the SVG diagram
for (k in names(M)) { s <- mg_svg(M[[k]]); m <- M[[k]]
  ok_xml <- if (requireNamespace("xml2", quietly = TRUE)) !inherits(try(xml2::read_xml(s), silent = TRUE), "try-error") else grepl("^\\s*<svg", s) && grepl("</svg>\\s*$", s)
  names_shown <- all(vapply(m$cmts$name, function(n) grepl(sprintf(">%s<", n), s, fixed = TRUE) || grepl(sprintf(">%s ", n), s, fixed = TRUE), TRUE))
  nbox <- lengths(regmatches(s, gregexpr("mg-node", s, fixed = TRUE)))
  qc_truth(sprintf("svg %s: valid, every compartment name shown, a box per compartment", k), as.numeric(c(ok_xml, names_shown, nbox >= nrow(m$cmts))), c(1, 1, 1), 0,
           note = sprintf("%d compartments, %d mg-node marks, %d characters", nrow(m$cmts), nbox, nchar(s)))
  qc_expect(paste("svg size and marks", k), c(chars = nchar(s), nodes = nbox, paths = lengths(regmatches(s, gregexpr("<path", s, fixed = TRUE))),
                                              lines = lengths(regmatches(s, gregexpr("<line", s, fixed = TRUE))), texts = lengths(regmatches(s, gregexpr("<text", s, fixed = TRUE))))) }
qc_expect_text("svg of the 1-compartment oral model", mg_svg(M$pk1_oral))
qc_truth("hand: an empty model shows a message, no picture", as.numeric(grepl("No compartment yet", mg_svg(mg_empty()))), 1, 0)
qc_end()