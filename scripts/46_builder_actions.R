###############################################################################################
#  QC STEP 46 - Model builder: what each button does
#
#  Does:      One single function (mb_server), so it is not cut: it reacts to the screen,
#             writes the .mdl and .mmdl and starts the runs. Its sections are listed below.
#  Input:     The choices on the screen
#  Output:    .mdl, .mmdl, run settings
#  Check:     The .mmdl written for a run: ##DATA, ##MAP, ##MODEL, ##ESTARGS
#
#  Source:    06_shiny_app/model_builder.R (copied word for word; do not edit here)
#
#  Functions: mb_server
#
#  Sections (search for the text in this script):
#    - library
#    - GUIDED (model_spec.R): the model described by its components, question by question
#    - PK/PD from two lists: the PK built-in + the PD model, combined here (no fixed combinatio
#    - MARKOV + EXPOSURE from the Library (mg_tpl_mkv_expo in model_graph.R)
#    - My work tab: reopen a saved / run model (+ the final estimates of one of its fits)
#    - DATA: dataset + mapping (model names -> dataset columns) + stratification
#    - output tables (Run tab)
#    - closed form (model option "closed")
#    - parameters (inputs carry rv$gen so an opened model gets fresh inputs)
#    - omega structure: ids, initial type of a model, pairs of the same block
#    - choices that follow the model
#    - count response: the count column (whole numbers >= 0), the settings, the hazard window
#    - time-to-event response: the event column (1 / 0 / 2 / -n), the settings, the hazard wind
#    - continuous-time Markov response: the state column, one state compartment per code, start
#    - KIND OF MODEL (Standard / Markov / Both): follows the model opened; a change is stored i
#    - a Markov process drawn graphically (no dataset needed) and one more state
#    - ITEM RESPONSE THEORY: items (categorical columns) + one or several disease progressions 
#    - rows: edit / remove
#    - cores: one value, shown in the Run tab AND the Automatic tab (each box updates the other
#    - PD: traditional direct effect / indirect response on top of the model
#    - covariates: declare (guessed from the data), relationships
#    - quick add (Phoenix-like building blocks)
#    - tables
#    - diagram: drag = move, click = edit the compartment
#    - PML, hand edit, save
#    - the owner shares a drawn model with every consultant (next build)
#    - the .mmdl = what RsNLME runs: ##DATA (dataset), ##MAP (model name = dataset column), ##M
#    - LIVE CURVE + SLIDERS: the current PML (drawn, or edited by hand) computed in R (step 3 f
#    - RUN FROM HERE: .mdl + .mmdl + dataset in <PK_workflow>/builder_runs/<model name>; step 3
#    - VPC OF A FINISHED FIT (no new fit): step 3 fm_vpc_existing simulates the fit's final est
#    - COVARIATE SEARCH (SCM): candidates = parameter x covariate (continuous / categorical); r
#    - COVARIATE SCENARIOS: named sets of parameter|covariate keys; saved in <run folder>/scena
#    - BOOTSTRAP of a finished fit (mg_boot_run, tab 3): folder <run folder>/boot_<fit folder>
#    - LIKELIHOOD PROFILE of a finished fit (mg_prof_run -> fm_profile, tab 3): folder <run fol
#    - SIMULATION OF NEW DOSING REGIMENS with a finished fit (mg_sim_run -> fm_simulate, tab 3)
#    - AUTOMATIC ROUTE: structural models in order -> ETA-covariate tests -> SCM -> final run -
#    - models from the components (Guided panel) as candidates of the structural search
#    - AUTOMATIC CATEGORICAL SCORE (mg_auto_cat_run): the score column, what drives it, the sha
#    - AUTOMATIC COUNT DATA (mg_auto_cnt_run): empirical rates -> continuous fit of the rate ->
#    - AUTOMATIC CONTINUOUS-TIME MARKOV (mg_auto_mkv_run): states from the data -> transition-p
#    - AUTOMATIC TIME TO EVENT (mg_auto_tte_run): hazard model -> Kaplan-Meier search of the in
#    - AUTOMATIC PK/PD (mg_auto_pkpd_run): the PK model of the builder + Emax / indirect respon
#    - MY LIST WITH ANY RESPONSES (mg_auto_list_run): the models of the Guided list (and the on
#    - EVERYTHING IN ONE RUN (mg_auto_chain_run): the PK models to test (those of the app for t
#    - SEARCH OF THE STARTING VALUES in the builder (mg_scout): a proposal; nothing changes bef
#    - initial estimates before the automatic route: from the step 3 NCA or a fit if there is o
#    - GUIDED STEPS (Back / Next): the whole model made in the builder, in order
#    - HANDOFF from step 3 ("Use the Model builder?" = Yes): dataset loaded and mapped with the
###############################################################################################

#>>> QC piece B03: lines 1429-4981 of model_builder.R

# ---------------------------------------------------------------------------- server
mb_server <- function(id, run_req = NULL, handoff = NULL, open_req = NULL, s3_state = NULL, cat_start = NULL, t3_req = NULL, t3_back = NULL, data_in = NULL, tools_out = NULL, final = NULL, ask_final = NULL, cur_ds = NULL) {   # final: the final dataset of the project (used for every model); cur_ds: the dataset loaded here   # t3_req / t3_back: the "edit the code" question of tab 3, answered with the drawing (list(file, graph, t))   # cat_start: starting values from tab 7 (categorical EDA)   # run_req: reactiveVal shared with step 3 ("Run from here");
                                                               # open_req: My work tab -> open this model (list(file, fit = fit folder or NULL))
                                                               # handoff: dataset + columns identified in step 3 ("Use the Model builder?")
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    try(mb_init_library(), silent = TRUE)
    start <- "PK - 1 compartment, oral"
    rv <- reactiveValues(m = MG_TEMPLATES[[start]](), pos = NULL, gen = 1L, msg = NULL, files = mb_model_files(),
                         ed = list(cmts = NULL, flows = NULL, doses = NULL, obs = NULL, defs = NULL, covs = NULL, covrel = NULL), name = mb_slug(start))
    setm <- function(m) rv$m <- m
    # ---- library
    MB_LAST_MODEL <- file.path(MB_HOME, "builder_last_model.txt")   # the model opened or saved last -> opened again at the next start
    last_sel <- reactiveVal(if (file.exists(MB_LAST_MODEL)) readLines(MB_LAST_MODEL, warn = FALSE)[1] else "")
    cur_file <- reactiveVal("")          # the file of the model in the builder ("" = not saved yet): Save writes over it without a question
    fkey <- function(f) tolower(normalizePath(sub("\\.(mdl|mmdl)$", "", f), winslash = "/", mustWork = FALSE))
    remember <- function(f) { last_sel(f); cur_file(fkey(f)); dir.create(MB_HOME, recursive = TRUE, showWarnings = FALSE); try(writeLines(f, MB_LAST_MODEL), silent = TRUE) }
    observe({ fl <- rv$files; s <- last_sel(); updateSelectInput(session, "open_f", choices = fl, selected = if (s %in% unlist(fl)) s else NULL) })
    observeEvent(input$lib_refresh, rv$files <- mb_model_files())
    load_model <- function(m, pos, name) { rv$m <- m; rv$pos <- pos; rv$gen <- rv$gen + 1L; rv$name <- name; cur_file("")
      updateTextInput(session, "mname", value = name); if (isTRUE(isolate(input$hand))) hand_going_back(TRUE); updateCheckboxInput(session, "hand", value = FALSE)
      for (k in names(rv$ed)) rv$ed[[k]] <- NULL; lineage(list(opened = "", base = "")) }
    # ---- GUIDED (model_spec.R): the model described by its components, question by question --------------------
    # The questions come from mspec_questions(spec) and GROW with the answers, so the form is drawn again only when
    # an answer changes WHICH questions exist; every other answer just goes into the spec. "Build" hands the model
    # to load_model(), the same call the Library and the PK/PD builder use, so the diagram appears and everything
    # downstream (sliders, mapping, fit) works on it unchanged.
    # the spec the Guided panel currently describes, for the Automatic tab: it offers those models as candidates of
    # the structural search too, so a structure the built-in ladder cannot express (3 routes, a split dose, a
    # saturable peripheral) can be tested at any point of the model development. Defined unconditionally: the
    # Automatic tab reads it whether or not model_spec.R is there.
    mspec_cur <- reactiveVal(NULL)
    # MY LIST OF MODELS (a file of the project): the combinations the user keeps, opened in the builder one by one or tested
    # all together by the automatic search
    MB_MYLIST <- file.path(MB_HOME, "my_models.rds")
    mspec_mine <- reactiveVal(if (exists("mspec_list_read", mode = "function")) mspec_list_read(MB_MYLIST) else list())
    mine_keep <- function(L) { mspec_mine(L)
      tryCatch(mspec_list_write(L, MB_MYLIST), error = function(e) showNotification(paste("The list could not be saved in the project:", conditionMessage(e)), type = "error", duration = 10)) }
    if (exists("mspec_questions")) {
      gq <- reactiveValues(spec = mspec_default(), ver = 0L, msg = "")
      # Every redraw of the form gives its inputs a NEW id (gq<ver>_<question>), the same trick as mapid() for the
      # mapping selectors. Without it "Start again" loses: the form is drawn again with the defaults, but the
      # observer can still read the PREVIOUS inputs and write the old answers straight back into the fresh spec.
      gqid <- function(v, id) paste0("gq", v, "_", id)
      gq_input <- function(q, v) {
        lab <- tags$span(q$label, if (nzchar(q$help)) tags$span(class = "text-muted fw-normal", HTML(paste0("<br>", q$help))))
        if (identical(q$type, "check")) checkboxInput(ns(gqid(v, q$id)), lab, isTRUE(q$default))
        else if (identical(q$type, "count"))
          radioButtons(ns(gqid(v, q$id)), lab, stats::setNames(as.character(q$choices), as.character(q$choices)), as.character(q$default), inline = TRUE)
        else if (identical(q$type, "text")) textInput(ns(gqid(v, q$id)), lab, q$default)
        else radioButtons(ns(gqid(v, q$id)), lab, q$choices, q$default)
      }
      output$gq_ui <- renderUI({ v <- gq$ver
        Q <- isolate(mspec_questions(gq$spec)); secs <- unique(vapply(Q, function(q) q$section, ""))
        lapply(secs, function(sc) div(class = "border rounded px-2 pt-1 mb-2", style = "background:#fffdf5;",
          div(class = "fw-bold small mb-1", sc),
          lapply(Filter(function(q) identical(q$section, sc), Q), gq_input, v = v))) })
      observe({
        v <- gq$ver                  # run again after the form changed, to depend on the NEW questions' inputs too
        Q <- isolate(mspec_questions(gq$spec)); s <- isolate(gq$spec); ch <- FALSE
        for (q in Q) { a <- input[[gqid(v, q$id)]]
          if (is.null(a) || identical(as.character(a), as.character(q$default))) next
          # an answer the spec refuses (out of range) leaves it unchanged: not a change, or this would never settle
          s2 <- mspec_set(s, q$id, if (identical(q$type, "count")) as.integer(a) else a)
          if (!identical(s2, s)) { s <- s2; ch <- TRUE } }
        if (!ch) return()
        was <- vapply(Q, function(q) q$id, ""); now <- vapply(mspec_questions(s), function(q) q$id, "")
        gq$spec <- s; if (!identical(was, now)) gq$ver <- isolate(gq$ver) + 1L })
      output$gq_sum <- renderText(mspec_label(gq$spec))
      observe(mspec_cur(gq$spec))                      # keep the Automatic tab's candidate list in step
      observeEvent(input$gq_reset, { gq$spec <- mspec_default(); gq$ver <- gq$ver + 1L; gq$msg <- "" })
      observeEvent(input$gq_go, { m <- mspec_build(gq$spec)
        if (is.character(m)) { showNotification(m, type = "error", duration = 10); return() }
        load_model(m, tryCatch(mg_layout(m), error = function(e) NULL),
                   mb_slug(paste("Guided", mspec_short(gq$spec))))
        showNotification("Model built: the diagram is on the right. Change anything as usual.", type = "message", duration = 6) })
      observeEvent(input$gq_add, { L <- mspec_list_add(mspec_mine(), gq$spec)
        if (is.character(L)) { showNotification(L, type = "warning", duration = 8); return() }
        mine_keep(L); showNotification(sprintf("Added: %s. Your list has %d model(s).", L[[length(L)]]$label, length(L)), type = "message", duration = 6) })
      output$gq_list <- renderUI({ L <- mspec_mine()
        if (!length(L)) return(div(class = "small text-muted mt-2", "Your list of models is empty. Answer the questions, click \"Add to my list of models\", change the answers and add the next one: as many combinations as you want."))
        lk <- function(id, what, txt, ic) tags$a(href = "#", class = "me-2", onclick = sprintf("Shiny.setInputValue('%s', {id: '%s', t: Date.now()}, {priority: 'event'}); return false;", ns(what), id), icon(ic), txt)
        div(class = "border rounded px-2 py-1 mt-2", style = "background:#f4f9f4;", div(class = "small fw-bold", sprintf("My list of models (%d)", length(L))),
          tags$table(class = "table table-sm small mb-1", tags$tbody(lapply(seq_along(L), function(i) tags$tr(tags$td(i), tags$td(L[[i]]$label),
            tags$td(style = "white-space:nowrap;", lk(L[[i]]$id, "gq_open", "Open", "diagram-project"), lk(L[[i]]$id, "gq_drop", "Remove", "xmark")))))),
          div(class = "small text-muted", "Open = the model comes into the builder (diagram, sliders, fit). The Automatic tab tests the whole list in one search: The PK model (PK only, with the covariate search) or My list of models (any responses).")) })
      observeEvent(input$gq_open, { e <- Filter(function(z) identical(z$id, input$gq_open$id), mspec_mine()); if (!length(e)) return(); s <- e[[1]]$spec
        m <- mspec_build(s); if (is.character(m)) { showNotification(m, type = "error", duration = 10); return() }
        gq$spec <- s; gq$ver <- gq$ver + 1L                  # the questions show its answers: change one and add the variant
        load_model(m, tryCatch(mg_layout(m), error = function(e) NULL), mb_slug(paste("Guided", mspec_short(s))))
        showNotification(paste("Opened in the builder:", e[[1]]$label), type = "message", duration = 6) })
      observeEvent(input$gq_drop, mine_keep(Filter(function(z) !identical(z$id, input$gq_drop$id), mspec_mine())))
      observeEvent(input$gq_save, { nm <- trimws(input$gq_name %||% ""); if (!nzchar(nm)) nm <- mspec_label(gq$spec)
        f <- mspec_save(gq$spec, nm, overwrite = isTRUE(input$gq_over))
        if (is.character(f) && !file.exists(f)) { gq$msg <- f; showNotification(f, type = "error", duration = 10); return() }
        rv$files <- mb_model_files()                       # the new model appears in the Library list at once
        gq$msg <- paste("Saved in the Library as", basename(f))
        showNotification(gq$msg, type = "message", duration = 6) })
      output$gq_msg <- renderUI(if (nzchar(gq$msg)) div(class = "small text-success", gq$msg))
    }
    # a text into the PML editor (hand mode on)
    show_text <- function(txt) { hand_going_back(FALSE); hand_pending(paste(txt, collapse = "\n")); updateCheckboxInput(session, "hand", value = TRUE)
      if (isTRUE(isolate(input$hand))) { updateTextAreaInput(session, "code", value = hand_pending()); hand_pending(NULL) } }   # already in the editor: no toggle event
    # model lineage for the report: the model this one was made from (##Based on: of the .mmdl).
    # Opened model X saved / run as Y -> Y is based on X; saved again as X -> X keeps its own "based on".
    lineage <- reactiveVal(list(opened = "", base = ""))
    parent_of <- function(stem) { L <- lineage(); if (!nzchar(L$opened)) "" else if (identical(stem, L$opened)) L$base else L$opened }
    lineage_commit <- function(stem) { p <- parent_of(stem); lineage(list(opened = stem, base = if (identical(p, stem)) "" else p)) }
    based_on_line <- function(stem) { p <- parent_of(stem)
      paste0("##Based on: ", if (nzchar(p) && !identical(p, stem)) paste0(p, ".mdl  (model ", stem, " was made from model ", p, ")") else paste0(stem, ".mdl")) }
    open_file <- function(f, start = FALSE) {
      r <- tryCatch(mg_read(f), error = function(e) NULL)
      ed <- if (is.null(r)) tryCatch(mg_read_edited(f), error = function(e) NULL) else NULL
      if (!is.null(ed)) {            # edited by hand: the edited text in the editor, the last graphical model behind it
        load_model(ed$model, ed$pos, sub("\\.(mdl|mmdl)$", "", basename(f))); remember(f)
        txt <- ed$text; if (grepl("\\.mmdl$", f)) { a <- grep("^##MODEL", txt); b <- grep("^##ESTARGS|^##TABLES|^##DOSING", txt)
          if (length(a)) txt <- txt[(a[1] + 1):(if (length(b[b > a[1]])) min(b[b > a[1]]) - 1 else length(txt))] }
        show_text(txt)
        if (grepl("\\.mmdl$", f)) use_ds(mb_read_mmdl(f))
        showNotification(paste0(if (start) "Reopened your last model: " else "Opened ", basename(f),
                                " - edited by hand: your text is in the editor; the diagram shows the last graphical model (untick 'Edit the PML by hand' to go back to it)."),
                         type = "message", duration = 10)
        return(invisible(TRUE)) }
      # (use_ds: the dataset of the .mmdl, or the final dataset of the project when there is one)
      # no drawing in the file (step 3, a text model): the drawing is made from its PML when the text can be drawn exactly (mg_from_pml)
      from_txt <- FALSE
      if (is.null(r)) { tx <- mb_model_text(f); md <- if (length(tx)) tryCatch(mg_from_pml(tx), error = function(e) NULL)
        if (!is.null(md)) { r <- list(model = md, pos = NULL); from_txt <- TRUE } }
      if (is.null(r)) {             # written outside the builder (by hand, Phoenix, textual model): opened as TEXT in the editor;
        txt <- mb_model_text(f)       # its dose points and responses are mapped from the text
        if (!length(txt) || !any(grepl("\\{", txt))) { if (!start) showNotification("Cannot read a PML model in this file.", type = "error", duration = 8); return(invisible(FALSE)) }
        remember(f); show_text(txt)
        io <- mb_pml_io(txt)
        if (grepl("\\.mmdl$", f)) use_ds(mb_read_mmdl(f))
        showNotification(paste0(if (start) "Reopened your last model: " else "Opened ", basename(f), " - written outside the builder: it is in the PML editor (text). ",
                                "Mapping (Data tab) from the text: dose point(s) ", paste(io$doses, collapse = ", "), "; response(s) ", paste(io$obs, collapse = ", "),
                                ". The diagram is not drawn for a text model."), type = "message", duration = 12)
        return(invisible(TRUE)) }
      load_model(r$model, r$pos, sub("\\.(mdl|mmdl)$", "", basename(f))); remember(f)
      local({ x <- sub("\\.(mdl|mmdl)$", "", basename(f)); b <- ""
        mf <- if (grepl("\\.mmdl$", f)) f else sub("\\.mdl$", ".mmdl", f)
        if (file.exists(mf)) { bl <- grep("^##Based on:", readLines(mf, warn = FALSE), value = TRUE)[1]
          if (!is.na(bl)) { b <- sub("\\.mdl$", "", strsplit(trimws(sub("^##Based on:", "", bl)), "\\s+")[[1]][1]); if (identical(b, x)) b <- "" } }
        lineage(list(opened = x, base = b)) })
      what <- if (start) "Reopened your last model: " else "Opened "
      if (from_txt) showNotification(paste0(basename(f), " had no drawing: it was drawn from its PML (same equations and initial values)."), type = "message", duration = 10)
      # a .mmdl also carries the dataset (##DATA) and the mapping (##MAP): both are restored
      if (grepl("\\.mmdl$", f)) { mm <- mb_read_mmdl(f)
        if (is.finite(mm$cores)) updateNumericInput(session, "run_cores", value = mm$cores)
        if (use_ds(mm)) { du <- isolate(dat())$path; own <- length(mm$data) && file.exists(mm$data) && (fd_eq(du, mm$data) || identical(unname(tools::md5sum(du)), unname(tools::md5sum(mm$data))))
          showNotification(paste0(what, basename(f), if (own) " with its dataset " else " on the final dataset ", basename(du), " and its mapping (Data tab).", if (!own && length(mm$data)) paste0(" It was saved with ", basename(mm$data), ".")), type = "message", duration = 8)
          return(invisible(TRUE)) }
        if (length(mm$map)) map_pref(mm$map)
        showNotification(paste0(what, basename(f), " - its dataset was not found (", mm$data %||% "no ##DATA", "): choose it in the Data tab."), type = "warning", duration = 8)
        return(invisible(TRUE)) }
      showNotification(paste0(what, basename(f)), type = "message", duration = 8); invisible(TRUE) }
    observeEvent(input$open_go, { f <- input$open_f; if (!length(f) || !nzchar(f)) return()
      old <- isolate(rv$m$covs)
      if (isTRUE(open_file(f))) {
        # a library / .mdl model on the SAME dataset: the covariates declared before (e.g. by step 3) stay declared
        # (declarations only, no relation); a model that declares its own covariates keeps them
        D <- isolate(dat()); nm <- isolate(rv$m)
        if (!grepl("\\.mmdl$", f) && !is.null(D) && length(old$name) && !length(nm$covs$name)) {
          k <- old$name %in% names(D$d)
          if (any(k)) { for (i in which(k)) nm <- mg_add_cov(nm, old$name[i], old$type[i], old$center[i], old$levels[i], old$ref[i])
            rv$m <- nm; rv$gen <- rv$gen + 1L
            showNotification(paste0("Covariates kept from the previous model (Covariates tab, no relation): ", paste(old$name[k], collapse = ", ")),
                             type = "message", duration = 8) } }
        if (mg_has_markov(isolate(rv$m)) && !isTRUE(isolate(input$hand)))
          showNotification(HTML(paste0("<b>Markov model.</b> Flows tab: delete or add transitions. Drug effect: Parameters tab, replace a rate by an expression of the same name, ",
            "e.g. <code>kS0S1 = kS0S1_0 * (1 + Emax*C/(EC50 + C))</code>. Data tab: map State to its column. 'VPC (simulation)' above the PML shows the PML of the VPC.")),
            type = "message", duration = 15)
        offer_est(sub("\\.(mdl|mmdl)$", "", basename(f))) } })
    # a model opened from the library -> offer the final estimates of the latest fit of ANOTHER model as initial values
    # (same parameters taken; new ones proposed: V2, Cl2, V3, Cl3 from the curve stripping, else V2 = V3 = V, Cl2 = Cl3 = Cl; Ktr = N x Ka; others e.g. Tlag keep their value)
    offer_fd <- reactiveVal("")
    # curve stripping of the loaded dataset with the present mapping (V2, Cl2, V3, Cl3); NULL = not possible -> the backup rule
    strip_now <- function() isolate(tryCatch({ m <- rv$m; mp <- bmap(); mg_strip_of(m, dat()$d, mp, m$obs$name[1])$strip }, error = function(e) NULL))
    nca_tv <- reactiveVal(NULL)      # NCA of step 3 (list(tv = c(tvCl, tvV, tvKa = 1), txt)): used while no model of this dataset is fitted yet
    offer_est <- function(stem) {
      dd <- list.dirs(MB_RUNS, recursive = TRUE); dd <- dd[grepl("^fitmodel_", basename(dd)) & file.exists(file.path(dd, "theta.csv"))]
      src <- sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(dd))); dd <- dd[src != stem & !grepl("^scm_", src)]
      nc <- isolate(nca_tv())
      # fits made after the NCA hand-over (or any fit when there is no NCA)
      if (length(dd) && !is.null(nc$time)) dd <- dd[file.info(dd)$mtime > nc$time]
      if (!length(dd) && is.null(nc)) return(invisible())
      fd <- if (length(dd)) dd[order(file.info(dd)$mtime, decreasing = TRUE)][1] else "NCA"
      r <- tryCatch(if (fd == "NCA") mb_take_est(isolate(rv$m), NULL, nc$tv, strip_now()) else mb_take_est(isolate(rv$m), fd, strip = strip_now()), error = function(e) NULL)
      if (is.null(r) || !length(r$done)) return(invisible())
      pv <- mg_params(isolate(rv$m)); hit <- sub(" .*$", "", sub("^omega ", "", r$done)); keep <- setdiff(pv$name, hit)
      offer_fd(fd)
      showModal(modalDialog(title = if (fd == "NCA") "Start from the NCA?" else "Start from the final estimates of the previous model?", easyClose = TRUE,
        if (fd == "NCA") tags$p(nc$txt, ": Cl = ", nc$tv[["tvCl"]], ", V = ", nc$tv[["tvV"]], ", Ka = ", nc$tv[["tvKa"]], " (no model fitted yet).", nc$ff %||% "") else
        tags$p("Latest fit: ", tags$code(basename(fd)), " (", format(file.info(fd)$mtime, "%Y-%m-%d %H:%M"), ")"),
        tags$p(tags$b("Taken / proposed: "), paste(r$done, collapse = ", ")),
        if (length(keep)) tags$p(tags$b("Keep their default value (adjust with the sliders): "), paste(keep, collapse = ", ")),
        tags$p(class = "small text-muted", "Give the model its own name before running. The previous model is written as '##Based on' of this one, so the report links them. ",
               "Another run can be chosen later: Run tab > 'Final estimates of an earlier run'."),
        footer = tagList(modalButton("No, keep the default values"), actionButton(ns("offer_yes"), "Yes, take them", class = "btn-primary"))))
    }
    observeEvent(input$offer_yes, { removeModal(); fd <- offer_fd()
      if (identical(fd, "NCA")) { nc <- nca_tv(); r <- tryCatch(mb_take_est(rv$m, NULL, nc$tv, strip_now()), error = function(e) NULL); if (is.null(r)) return()
        rv$m <- r$m; rv$gen <- rv$gen + 1L
        showNotification(paste0("Initial values from the ", nc$txt, ": ", paste(r$done, collapse = ", ")), type = "message", duration = 8); return() }
      if (!nzchar(fd) || !dir.exists(fd)) return()
      r <- tryCatch(mb_take_est(rv$m, fd, strip = strip_now()), error = function(e) NULL); if (is.null(r)) return()
      lineage(list(opened = sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(fd))), base = ""))
      rv$m <- r$m; rv$gen <- rv$gen + 1L; updateSelectInput(session, "run_from", selected = fd)
      showNotification(paste0("Initial values from ", basename(fd), ": ", paste(r$done, collapse = ", ")), type = "message", duration = 8) })
    observeEvent(input$new_go, { load_model(mg_empty(), NULL, "my_model"); updateTabsetPanel(session, "tabs", "cmts") })
    # ---- PK/PD from two lists: the PK built-in + the PD model, combined here (no fixed combinations in the library)
    observeEvent(input$lp_pk, { f <- MG_TEMPLATES[[input$lp_pk]]; if (is.null(f)) return()
      m <- tryCatch(f(), error = function(e) NULL); if (is.null(m)) return()
      ch <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name))
      updateSelectInput(session, "lp_drv", choices = ch, selected = if ("C" %in% ch) "C" else ch[1]) })
    observeEvent(input$lp_go, { f <- MG_TEMPLATES[[input$lp_pk]]; if (is.null(f)) return()
      m <- f(); pd <- input$lp_pd %||% "none"; nm <- sub("^PK - ", "", input$lp_pk)
      if (pd != "none") {
        kind <- sub(":.*", "", pd); model <- sub("^[^:]*:", "", pd); drv <- input$lp_drv %||% "C"
        if (!drv %in% c(m$cmts$conc, m$defs$name)) drv <- "C"
        add <- function(sfx) mb_add_pd(m, kind, model, drv, inhib = isTRUE(input$lp_inh), sigmoid = isTRUE(input$lp_sig), start = input$lp_start %||% "ss",
                                       c50 = input$lp_c50 %||% 1, ecomp = identical(input$lp_ecomp, "yes"), sfx = sfx)
        r <- add("")
        if (is.character(r) && grepl("already used", r)) { r <- add("_pd")      # a PD name clashes with a PK name (e.g. Ktr): suffix the PD names
          if (!is.character(r)) showNotification("Some PD names were already used by the PK model: the PD names got the suffix _pd.", type = "warning", duration = 8) }
        if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
        m <- r; lab <- names(unlist(MB_LIB_PD))[unlist(MB_LIB_PD) == pd]; lab <- sub("^[^.]*\\.", "", lab[1])
        nm <- trimws(paste(nm, if (identical(input$lp_ecomp, "yes")) "+ effect compartment" else "", "+", sub(":.*", "", lab),
                           if (drv != "C") paste0("(driven by ", drv, ")") else ""))
        nm <- gsub("\\s+", " ", nm)
      }
      # the covariates declared before (e.g. by step 3) on the same dataset stay declared (declarations only, no relation)
      old <- isolate(rv$m$covs); D <- isolate(dat()); kept <- character(0)
      if (!is.null(D) && length(old$name) && !length(m$covs$name)) for (i in which(old$name %in% names(D$d))) {
        r <- tryCatch(mg_add_cov(m, old$name[i], old$type[i], old$center[i], old$levels[i], old$ref[i]), error = function(e) NULL)
        if (!is.null(r)) { m <- r; kept <- c(kept, old$name[i]) } }
      slug <- substr(mb_slug(paste(if (pd != "none") "PKPD" else "PK", nm)), 1, 80)
      load_model(m, NULL, slug)
      offer_est(slug)          # the NCA (no fit yet) or the final estimates of the latest fit of another model
      showNotification(sprintf("Built: %s. The PML is on the right; map the responses (%s) in the Data tab.%s", nm, paste(m$obs$name, collapse = ", "),
                               if (length(kept)) paste0(" Covariates kept (Covariates tab, no relation): ", paste(kept, collapse = ", "), ".") else ""),
                       type = "message", duration = 8) })
    # ---- MARKOV + EXPOSURE from the Library (mg_tpl_mkv_expo in model_graph.R)
    lm_pk <- reactive({ f <- MG_TEMPLATES[[input$lm_pk %||% ""]]; if (is.null(f)) NULL else tryCatch(f(), error = function(e) NULL) })
    observe({ m <- lm_pk(); if (is.null(m)) return(); ch <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)); cur <- isolate(input$lm_drv)
      updateSelectInput(session, "lm_drv", choices = ch, selected = if (isTRUE(cur %in% ch)) cur else if ("C" %in% ch) "C" else ch[1]) })
    observe({ n <- as.integer(input$lm_n %||% 2); s <- paste0("S", seq_len(n) - 1L); g <- expand.grid(to = c(s, if (isTRUE(input$lm_drop)) "Drop"), from = s, stringsAsFactors = FALSE)
      g <- g[g$from != g$to, ]; ch <- stats::setNames(paste(g$from, g$to, sep = ">"), paste(g$from, "->", g$to)); cur <- intersect(isolate(input$lm_tr), ch)
      updateSelectizeInput(session, "lm_tr", choices = ch, selected = if (length(cur)) cur else ch[1]) })
    observe({ D <- dat(); if (is.null(D)) return(); mp <- isolate(bmap()); ch <- setdiff(names(D$d)[vapply(D$d, is.numeric, TRUE)], unname(mp)); if (!length(ch)) return()
      cur <- isolate(input$lm_col); updateSelectizeInput(session, "lm_col", choices = unique(c(cur, ch)), selected = if (isTRUE(cur %in% ch)) cur else c(grep("AUC|CAVG|CMAX|CMIN|EXPO|DOSE", ch, ignore.case = TRUE, value = TRUE), cur)[1], options = list(create = TRUE)) })
    lm_build <- reactive({ src <- input$lm_src %||% "conc"; tr <- input$lm_tr; n <- as.integer(input$lm_n %||% 2)
      tryCatch(mg_tpl_mkv_expo(n, isTRUE(input$lm_drop), src, lm_pk(), input$lm_drv %||% "C", input$lm_col %||% "", input$lm_form %||% "lin", tr,
                               !identical(input$lm_sh, "no"), suppressWarnings(as.numeric(input$lm_x0 %||% NA))), error = function(e) conditionMessage(e)) })
    output$lm_eq <- renderUI({ m <- lm_build(); if (is.character(m)) return(div(class = "small text-danger mb-2", m))
      r <- mg_csv(mg_opt(m, "repl")); if (!length(r)) return(NULL)
      div(class = "small mb-2", lapply(r, function(p) div(tags$code(paste(p, "=", m$defs$expr[m$defs$name == p][1])))),
          if (identical(input$lm_form, "lin") || identical(input$lm_form, "loglin")) div(class = "text-muted", "A negative slope means a decrease: the rate must stay above 0 at the highest exposure. If it may not, choose Exponential."),
          if (identical(input$lm_src, "col")) div(class = "text-muted", "The column is a covariate of the model: map it in the Data tab. Give one value per subject, or one per record.")) })
    observeEvent(input$lm_go, { m <- lm_build(); if (is.character(m)) { showNotification(m, type = "error", duration = 8); return() }
      src <- input$lm_src; fm <- c(emax = "Emax", imax = "inhibition", expo = "exponential", lin = "linear", emaxh = "sigmoid Emax", imaxh = "sigmoid inhibition", loglin = "log-linear", inv = "full inhibition")[[input$lm_form %||% "lin"]]
      nm <- paste("Markov", input$lm_n, "states", if (isTRUE(input$lm_drop)) "dropout", if (src != "none") paste(switch(src, conc = input$lm_drv, ce = "Ce", auc = "AUCcum", col = input$lm_col), fm))
      load_model(m, mg_mkv_pos(m), substr(mb_slug(nm), 1, 80))
      showNotification(paste0("Built: ", nm, ". Data tab: map State", if (src %in% c("conc", "ce", "auc")) ", the doses and the concentrations" else if (src == "col") " and the exposure column", ". Change it as you wish: Flows, Expressions, Parameters."), type = "message", duration = 10) })
    # ---- My work tab: reopen a saved / run model (+ the final estimates of one of its fits)
    if (!is.null(open_req)) observeEvent(open_req(), { r <- open_req(); if (is.null(r$file) || !file.exists(r$file)) return()
      rv$files <- mb_model_files()
      if (!isTRUE(open_file(r$file))) return()
      fd <- r$fit %||% ""
      if (nzchar(fd) && dir.exists(fd)) {
        e <- tryCatch(mb_take_est(isolate(rv$m), fd), error = function(e) NULL)
        if (is.null(e) || !length(e$done)) { showNotification(paste("Could not read the estimates of", basename(fd)), type = "warning"); return() }
        rv$m <- e$m; rv$gen <- rv$gen + 1L
        later::later(function() withReactiveDomain(session, updateSelectInput(session, "run_from", selected = fd)), delay = 0.5)
        showNotification(paste0("Final estimates of ", basename(fd), " are the initial values: ", paste(e$done, collapse = ", ")), type = "message", duration = 10) }
      updateTabsetPanel(session, "tabs", "data") }, ignoreInit = TRUE)

    # ---- DATA: dataset + mapping (model names -> dataset columns) + stratification
    MB_LAST <- file.path(MB_HOME, "builder_last_dataset.txt")
    dat <- reactiveVal(NULL)                      # list(path, d = data in RsNLME format, conv = converted from NONMEM, hints = step 3 columns)
    map_gen <- reactiveVal(0L)                    # a new dataset -> fresh mapping selectors (automatic mapping again)
    map_pref <- reactiveVal(character(0))         # mapping read from an opened .mmdl (##MAP): used before the automatic mapping
    mapid <- function(k) paste0("map", map_gen(), "_", k)
    # the text that will run: the hand-edited PML, else the PML of the graphical model; its names are what is mapped
    run_txt <- reactive({ cd <- code_d()                     # debounced: the mapping does not redraw at every key stroke
      if (isTRUE(input$hand) && nzchar(trimws(cd %||% ""))) cd else pml_txt() })
    map_m <- reactive(mb_map_model(rv$m, if (isTRUE(input$hand)) run_txt() else NULL))
    auto_map <- function(cols) { am <- mb_auto_map(map_m(), cols, pml_covs(), isolate(dat())$hints)
      pf <- map_pref(); pf <- pf[pf %in% cols]; am[names(pf)] <- pf; am }
    load_data <- function(p, quiet = FALSE, hints = NULL) { p <- gsub('^"|"$', "", trimws(p %||% ""))
      if (!nzchar(p) || !file.exists(p)) { if (!quiet) showNotification("File not found - give the full path of the .csv.", type = "error"); return(FALSE) }
      d <- tryCatch(utils::read.csv(p, na.strings = c(".", "NA", ""), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
      if (is.null(d) || !nrow(d)) { if (!quiet) showNotification("Cannot read this file as a .csv table.", type = "error"); return(FALSE) }
      w <- tryCatch(mb_nm_wide(d), error = function(e) NULL)
      if (is.null(hints)) {     # a dataset of step 2: its _mapping.rds says which column is the time (e.g. TAFD with TIME also present)
        mf <- file.path(dirname(p), paste0(tools::file_path_sans_ext(basename(p)), "_mapping.rds"))
        mp2 <- if (file.exists(mf)) tryCatch(readRDS(mf), error = function(e) NULL)
        if (is.list(mp2) && length(mp2$time_col) == 1) hints <- list(id = mp2$id_col, time = mp2$time_col) }
      map_gen(isolate(map_gen()) + 1L); map_pref(character(0))
      dat(list(path = normalizePath(p, winslash = "/"), d = if (is.null(w)) d else w, conv = !is.null(w), hints = hints))
      dir.create(MB_HOME, recursive = TRUE, showWarnings = FALSE); try(writeLines(p, MB_LAST), silent = TRUE)
      updateTextInput(session, "dat_path", value = normalizePath(p, winslash = "/")); TRUE }
    # THE FINAL DATASET of the project: loaded at the start and whenever it is chosen; a model opened later is used with it
    fd_eq <- function(a, b) length(a) == 1L && length(b) == 1L && identical(tolower(normalizePath(a, winslash = "/", mustWork = FALSE)), tolower(normalizePath(b, winslash = "/", mustWork = FALSE)))
    fd_path <- function() { f <- if (is.null(final)) NULL else isolate(final()); if (is.null(f$path) || !file.exists(f$path)) NULL else f$path }
    use_ds <- function(mm) { p <- fd_path() %||% (if (length(mm$data) && file.exists(mm$data)) mm$data else NULL); if (is.null(p)) return(FALSE)
      own_ds(if (length(mm$data) && file.exists(mm$data) && !fd_eq(p, mm$data) && !identical(unname(tools::md5sum(p)), unname(tools::md5sum(mm$data)))) mm$data else NULL)
      ok <- isTRUE(load_data(p, quiet = TRUE)); if (ok) map_pref(mm$map); ok }
    own_ds <- reactiveVal(NULL)                   # the dataset the opened model was saved with, when the final one is used instead
    if (!is.null(cur_ds)) observe(cur_ds(dat()$path))
    if (!is.null(final)) observeEvent(final(), { p <- fd_path(); if (is.null(p) || fd_eq(p, dat()$path)) return(); mp <- tryCatch(bmap(), error = function(e) NULL); load_data(p, quiet = TRUE); if (length(mp)) map_pref(mp) }, ignoreInit = TRUE)
    output$fd_ui <- renderUI({ f <- if (is.null(final)) NULL else final(); D <- dat(); if (is.null(f$path) || is.null(D)) return(NULL)
      if (fd_eq(f$path, D$path)) div(class = "alert alert-success py-1 px-2 small mb-2", icon("check"), " This is the ", tags$b("final dataset"), " of the project: every model you open or change here uses it.",
        if (!is.null(own_ds())) div("The model opened was saved with another dataset. ", actionLink(ns("fd_own"), paste("Use", basename(own_ds()), "for now"))))
      else div(class = "alert alert-warning py-1 px-2 small mb-2", "This is not the final dataset of the project (", tags$b(basename(f$path)), "). ",
        actionLink(ns("fd_back"), "Go back to the final dataset"), if (!is.null(ask_final)) tagList(" | ", actionLink(ns("fd_make"), "Make this one the final dataset"))) })
    observeEvent(input$fd_back, { p <- fd_path(); if (!is.null(p)) { mp <- bmap(); load_data(p); if (length(mp)) map_pref(mp) } })
    observeEvent(input$fd_own, { p <- own_ds(); if (!is.null(p)) { mp <- bmap(); load_data(p); if (length(mp)) map_pref(mp) } })
    if (!is.null(ask_final)) observeEvent(input$fd_make, { D <- dat(); req(D); ask_final(list(path = D$path, t = Sys.time())) })
    if (!is.null(fd_path())) isolate(load_data(fd_path(), quiet = TRUE)) else if (file.exists(MB_LAST)) isolate(load_data(readLines(MB_LAST, warn = FALSE)[1], quiet = TRUE))   # else the last dataset again
    # ... and the last model (a .mmdl: its own dataset + mapping). Run ONCE after the whole server is set up: a model edited by
    # hand needs the editor state (hand_pending, defined further down) - called here directly it failed silently and the
    # builder showed the graph saved behind the text instead of the text
    local({ done <- FALSE
      observe({ if (done) return(); done <<- TRUE
        isolate({ lm <- last_sel(); if (nzchar(lm %||% "") && file.exists(lm)) {
          r <- try(open_file(lm, start = TRUE), silent = TRUE)
          if (inherits(r, "try-error")) showNotification(paste("Could not reopen your last model", basename(lm), ":", conditionMessage(attr(r, "condition"))),
                                                         type = "warning", duration = 12) } }) }) })
    root0 <- get0("ROOT", ifnotfound = dirname(getwd()))
    ex_files <- local({ f <- unlist(lapply(file.path(root0, c("data_nonmem", "example_data")), list.files, pattern = "\\.csv$", full.names = TRUE))
      f <- f[!grepl("true_param|_define[.]csv$", basename(f))]; stats::setNames(normalizePath(f, winslash = "/"), basename(f)) })
    # the app file carries no datasets: the practice datasets are on the online user guide (datasets/list.txt), downloaded
    # into PK_workflow/example_data when picked (the list is kept there too, so it also shows without internet)
    # one folder for all projects: <the unpacked PK_workflow folder>/example_data, also listed above (= on the disk next time)
    ex_dir <- file.path(root0, "example_data")
    gurl <- get0("PKWF_GUIDE_URL", ifnotfound = "")
    if (nzchar(gurl) && !dir.exists(file.path(root0, "data_nonmem"))) local({   # (the workshop folder has them all)
      lf <- file.path(ex_dir, "list.txt"); dir.create(ex_dir, recursive = TRUE, showWarnings = FALSE)
      nm <- tryCatch({ op <- options(timeout = 8); on.exit(options(op)); con <- url(paste0(sub("/?$", "/", gurl), "datasets/list.txt"))
                       on.exit(close(con), add = TRUE); readLines(con, warn = FALSE) }, error = function(e) character(0))
      nm <- grep("^sim_[A-Za-z0-9_.-]+\\.csv$", nm, value = TRUE)
      if (length(nm)) writeLines(nm, lf) else if (file.exists(lf)) nm <- readLines(lf, warn = FALSE)
      nm <- setdiff(nm[!grepl("true_param|_define[.]csv$", nm)], names(ex_files))
      here <- file.exists(file.path(ex_dir, nm))   # downloaded before: opened from the disk
      if (length(nm)) ex_files <<- c(ex_files, stats::setNames(ifelse(here, normalizePath(file.path(ex_dir, nm), winslash = "/", mustWork = FALSE),
                                                                      paste0("online:", nm)), nm))
      ex_files <<- ex_files[order(names(ex_files))] })
    updateSelectInput(session, "dat_ex", choices = c("(choose)" = "", ex_files))
    observeEvent(input$dat_ex, { p <- input$dat_ex %||% ""; if (!nzchar(p)) return()
      if (startsWith(p, "online:")) { nm <- sub("^online:", "", p); dest <- file.path(ex_dir, nm)
        showNotification(paste("Downloading", nm, "from the online user guide ..."), id = "dlex", duration = NULL)
        ok <- tryCatch({ op <- options(timeout = 60); on.exit(options(op))
          # the dataset, and its true values when there are some
          for (g in unique(c(nm, sub("_(nonmem|rsnlme)\\.csv$", "_true_parameters.csv", nm), if (any(readLines(file.path(ex_dir, "list.txt"), warn = FALSE) == sub("[.]csv$", "_define.csv", nm))) sub("[.]csv$", "_define.csv", nm)))) {
            gf <- file.path(ex_dir, g)
            r <- try(utils::download.file(paste0(sub("/?$", "/", gurl), "datasets/", g), gf, mode = "wb", quiet = TRUE), silent = TRUE)
            if (inherits(r, "try-error") && file.exists(gf)) unlink(gf) }
          file.exists(dest) && file.size(dest) > 0 }, error = function(e) FALSE)
        removeNotification("dlex")
        if (!ok) { showNotification("Could not download the dataset (no internet?). It is also on the online user guide, page Practice datasets.", type = "error", duration = 12); return() }
        p <- dest }
      load_data(p) }, ignoreInit = TRUE)
    observeEvent(input$dat_load, load_data(input$dat_path))
    observeEvent(input$dat_browse, {
      if (!exists("native_pick")) { showNotification("Type or paste the full path, then Load.", type = "message"); return() }
      showNotification("A Windows window is open to choose the dataset (check the taskbar if you do not see it).", id = "mbpick", duration = NULL)
      later::later(function() withReactiveDomain(session, {
        p <- native_pick("file", isolate(input$dat_path) %||% "", "Select the dataset"); removeNotification("mbpick", session = session)
        if (is.na(p)) showNotification("The Windows window could not open - type or paste the full path, then Load.", type = "warning", session = session)
        else if (nzchar(p)) load_data(p) }), delay = 0.3) })
    if (!is.null(data_in)) observeEvent(data_in(), { p <- data_in(); if (length(p) && nzchar(p)) { updateTextInput(session, "dat_path", value = p); load_data(p) } }, ignoreInit = TRUE)   # tab 11 Data tools
    pml_covs <- reactive(mb_pml_covs(run_txt()))
    # the mapping rows: id, time, every dose point, every response, the covariates the PML reads, MDV
    map_items <- reactive({ m <- map_m()
      nl <- function(lab, x) if (length(x)) stats::setNames(paste(lab, x), x) else character(0)   # paste() of nothing is not nothing
      bq <- mg_bql_flag_obs(m)                                   # BQL flag column of a response: ##MAP <Obs>BQL=column
      c(id = "Subject ID", time = "Time", nl("dose point", m$doses$cmt), nl("response", m$obs$name),
        if (length(bq)) stats::setNames(paste0("BQL flag of ", bq, " (1 = below the LLOQ)"), paste0(bq, "BQL")),
        nl("covariate", pml_covs()), MDV = "MDV (optional)",
        vapply(MB_DOSING, `[[`, "", "label")) })
    # the define file of the dataset (<dataset>_define.csv next to it): what each column is, shown over the mapping
    dat_def <- reactive({ D <- dat(); if (is.null(D) || !exists("dt_define_read")) return(NULL); tryCatch(dt_define_read(dt_define_file(D$path)), error = function(e) NULL) })
    # units of the dataset columns (a NONMEM file: AMT_CMT<k> has the unit of AMT, DV_CMT<k> / DV_DVID<k> the one of DV)
    dat_units <- reactive({ D <- dat(); f <- dat_def(); if (is.null(f)) return(character(0)); n <- names(D$d); o <- if (isTRUE(D$conv)) sub("^(AMT)_CMT.*$|^(DV)_(CMT|DVID).*$", "\\1\\2", n) else n
      u <- f$units[match(o, f$name)]; stats::setNames(ifelse(is.na(u), "", u), n) })
    with_u <- function(k) { u <- dat_units()[k]; ifelse(is.na(u) | !nzchar(u), k, sprintf("%s (%s)", k, u)) }      # "CObs (mg/L)", as in Phoenix
    # dose and concentration units that do not match: a warning only
    output$unit_ui <- renderUI({ mp <- bmap(); u <- dat_units(); if (is.null(mp) || !length(u)) return(NULL); m <- map_m(); f <- dat_def(); g <- function(k) unname(u[intersect(unname(mp[intersect(k, names(mp))]), names(u))])
      o <- m$obs$name; de <- f$description[match(mp[o], f$name)]; o <- o[seq_along(o) == 1L | grepl("concentration", de, ignore.case = TRUE)]
      w <- dt_unit_warn(g(m$doses$cmt), g(o)); if (!length(w)) return(NULL)
      div(class = "alert alert-warning py-1 px-2 small mt-1", lapply(w, function(t) div(tags$b("Warning - the units do not match: "), t)), div("It is not mandatory to change them."),
        if (!is.null(tools_out)) actionButton(ns("unit_go"), "Change them in the Data tools (the original is kept)", class = "btn-outline-primary btn-sm mt-1", icon = icon("table"))) })
    if (!is.null(tools_out)) observeEvent(input$unit_go, { D <- dat(); req(D); tools_out(list(path = D$path, define = "", t = Sys.time())) })
    def_tab <- function(D) { f <- dat_def(); if (is.null(f)) return(NULL)
      f <- f[f$name %in% names(utils::read.csv(D$path, nrows = 1, check.names = FALSE)) & nzchar(paste0(f$description, f$units)), , drop = FALSE]; if (!nrow(f)) return(NULL)
      tags$details(class = "small mt-2", open = NA, tags$summary(tags$b("What each column is"), " (define file)"),
        div(style = "max-height: 220px; overflow: auto;", tags$table(class = "table table-sm mb-1", tags$thead(tags$tr(tags$th("Column"), tags$th("Description"), tags$th("Units"))),
          tags$tbody(lapply(seq_len(nrow(f)), function(i) tags$tr(tags$td(tags$code(f$name[i])), tags$td(f$description[i]), tags$td(f$units[i]))))))) }
    output$dat_map <- renderUI({ D <- dat(); req(D); it <- map_items(); cols <- names(D$d)
      am <- auto_map(cols)
      tagList(def_tab(D), div(class = "small fw-bold mt-2", "Mapping: model -> dataset column"),
        div(class = "d-flex flex-wrap gap-2", lapply(names(it), function(k) {
          cur <- isolate(input[[mapid(k)]]); sel <- if (!is.null(cur) && cur %in% c("", cols)) cur else mb_get(am, k)
          mo <- mk_cov_obs()[k]; if (!is.na(mo) && !nzchar(sel %||% "")) sel <- isolate(input[[mapid(mo)]]) %||% mb_get(am, mo)    # Markov copy covariate = the column of its response
          le <- mb_dose_lead(map_m())[k]; if (!is.na(le) && !nzchar(sel %||% "")) sel <- isolate(input[[mapid(le)]]) %||% mb_get(am, le)
          div(style = "flex: 1 1 170px; min-width: 150px;", selectInput(ns(mapid(k)), it[[k]], c("(none)" = "", stats::setNames(cols, with_u(cols))), sel)) })),
        div(class = "small text-muted", "Same names are mapped automatically: a first guess, change any of them. Time = any column you choose (e.g. TAFD even when the file also has TIME); ",
            "the first guess is TIME, then TAFD (never TAD: it restarts at each dose). NONMEM files: AMT_CMT<k> = doses into CMT k, DV_DVID<k> / DV_CMT<k> = observations. ",
            "ADDL / II / SS = repeated doses written on one row (like Phoenix addlcol() / iicol() / sscol()); e.g. ADDL = your 'adddose' column, II = your 'tau' column.")) })
    # negative times (pre-dose samples, e.g. TAFD = -0.5): the engine starts its clock at the first record - say so, with how many
    output$neg_time_ui <- renderUI({ D <- dat(); mp <- bmap(); if (is.null(D) || is.null(mp) || is.na(mp["time"])) return(NULL)
      t <- suppressWarnings(as.numeric(D$d[[mp[["time"]]]])); k <- is.finite(t) & t < 0; if (!any(k)) return(NULL)
      div(class = "alert alert-warning py-1 px-2 small mt-1",
        tags$b("Negative times: "), sprintf("%d record(s) of %s are below 0 (lowest %s; before the first dose). ", sum(k), mp[["time"]], format(min(t[k]))),
        "The NLME engine starts its clock at the first record, so all times of the subject are shifted by the same amount (the fit is not changed: only time differences count). ",
        "Pre-dose samples are usually left out of the fit: an empty response, or MDV = 1 on them (or remove them from the file).") })
    bmap <- reactive({ D <- dat(); if (is.null(D)) return(NULL); it <- map_items(); am <- auto_map(names(D$d))
      v <- vapply(names(it), function(k) { x <- input[[mapid(k)]]; if (is.null(x)) mb_get(am, k) else x }, "")
      mo <- mk_cov_obs(); for (k in intersect(names(mo), names(v))) if (!nzchar(v[[k]]) && mo[[k]] %in% names(v)) v[[k]] <- v[[mo[[k]]]]   # Markov copy covariate
      le <- mb_dose_lead(map_m()); for (k in intersect(names(le), names(v))) if (!nzchar(v[[k]]) && le[[k]] %in% names(v)) v[[k]] <- v[[le[[k]]]]   # part of a split dose
      v[nzchar(v)] })
    # the first part of a split dose is mapped -> its other parts show the same column (one you set differently yourself is kept)
    lead_was <- new.env()
    observe({ if (is.null(dat())) return(); le <- mb_dose_lead(map_m())
      for (k in names(le)) { v <- input[[mapid(le[[k]])]]; if (is.null(v) || !nzchar(v)) next
        id <- mapid(k); cur <- isolate(input[[id]])
        if (!is.null(cur) && !identical(cur, v) && (!nzchar(cur) || identical(cur, lead_was[[id]]))) updateSelectInput(session, id, selected = v)
        assign(id, v, envir = lead_was) } })
    # Markov: the copy covariate of each Markov response (name -> response), mapped to the SAME column as the response
    mk_cov_obs <- reactive({ m <- map_m(); X <- mg_mkv(m); if (!nrow(X)) return(character(0))
      stats::setNames(X$obs, vapply(X$obs, function(o) mg_mkv_of(m, o)$cov, "")) })
    # reset column: the range [low, high] of values that restart the subject, proposed from the data (the non-zero values)
    rs_default <- reactive({ D <- dat(); mp <- bmap(); if (is.null(D) || is.null(mp) || is.na(mp["RESET"])) return(NULL)
      v <- suppressWarnings(as.numeric(D$d[[mp[["RESET"]]]])); v <- v[is.finite(v) & v != 0]
      if (!length(v)) c(1, 1) else c(min(v), max(v)) })
    output$rs_ui <- renderUI({ r <- rs_default(); if (is.null(r)) return(NULL); mp <- bmap()
      div(class = "alert alert-info py-1 px-2 small mb-2",
        tags$b("Reset: "), sprintf("a record of %s with a value from low to high restarts the subject (every compartment back to its initial value). ", mp[["RESET"]]),
        "Written in the .mmdl as ", tags$code(sprintf('##COLDEF reset("%s", c(low, high))', mp[["RESET"]])), "; sort is switched off.",
        div(class = "d-flex gap-2 mt-1", div(style = "width: 110px;", numericInput(ns("rs_lo"), "low", r[1])), div(style = "width: 110px;", numericInput(ns("rs_hi"), "high", r[2])))) })
    rs_range <- reactive({ r <- rs_default(); if (is.null(r)) return(NULL)
      lo <- input$rs_lo; hi <- input$rs_hi; c(if (is.numeric(lo) && is.finite(lo)) lo else r[1], if (is.numeric(hi) && is.finite(hi)) hi else r[2]) })
    # the ##MAP line (+ ##COLDEF reset(...) when a reset column is mapped: not a ##MAP item)
    map_block <- function(mp) { rc <- if (!is.na(mp["RESET"])) mp[["RESET"]] else NA; mp <- mp[names(mp) != "RESET"]; r <- rs_range()
      c(paste0("##MAP  ", paste(paste0(names(mp), "=", mp), collapse = " ")),
        if (!is.na(rc) && !is.null(r)) c("", "##COLDEF", sprintf('reset("%s", c(%s, %s))', rc, format(r[1]), format(r[2])))) }
    # ---- output tables (Run tab)
    # ---- closed form (model option "closed")
    observe({ v <- identical(mg_opt(rv$m, "closed"), "yes"); if (!identical(isolate(input$run_cf), v)) updateCheckboxInput(session, "run_cf", value = v) })
    observeEvent(input$run_cf, { v <- if (isTRUE(input$run_cf)) "yes" else ""
      if (!identical(mg_opt(rv$m, "closed"), v)) setm(mg_set_opt(rv$m, "closed", v)) }, ignoreInit = TRUE)
    output$run_cf_info <- renderUI({ m <- rv$m; if (!nrow(m$cmts) || !nrow(m$doses)) return(NULL)
      CF <- tryCatch(mg_cf(m), error = function(e) list(ok = FALSE, why = conditionMessage(e)))
      if (isTRUE(input$hand)) return(div(class = "small text-muted mb-2", "PML edited by hand: write cfMicro() yourself if you want it."))
      if (CF$ok) div(class = "small mb-2", style = "color:#1e7e34", icon("check"), " Possible: ", tags$code(trimws(sub("#.*$", "", CF$line))),
                     if (!isTRUE(input$run_cf)) " (tick the box to use it)" else ". The live curve of the initial estimates still uses the differential equations (the same model).")
      else div(class = "small text-muted mb-2", icon("circle-info"), " Not possible for this model: ", sub("^closed form: ", "", CF$why), ".") })
    tb_cleared <- reactiveVal(FALSE)            # the form was just cleared: the choices update must not put the old selection back
    observe({ m <- rv$m; clr <- isolate(tb_cleared()); if (clr) tb_cleared(FALSE)
      keep <- function(id, ch) { if (clr) return(character(0)); cur <- isolate(input[[id]]); intersect(cur %||% character(0), ch) }
      updateSelectInput(session, "tb_dose", choices = m$doses$cmt, selected = keep("tb_dose", m$doses$cmt))
      updateSelectInput(session, "tb_obs", choices = m$obs$name, selected = keep("tb_obs", m$obs$name))
      cv <- (m$covs %||% mg_empty()$covs)$name; updateSelectInput(session, "tb_covr", choices = cv, selected = keep("tb_covr", cv))
      tv <- tryCatch(mg_tab_vars(m), error = function(e) character(0)); cur <- if (clr) character(0) else isolate(input$tb_vars)
      updateSelectizeInput(session, "tb_vars", choices = unique(c(cur, tv)), selected = cur, options = list(create = TRUE)) })
    output$tb_count <- renderText({ n <- nrow(mg_tabs(rv$m)); if (n) sprintf(" - %d table%s", n, if (n > 1) "s" else "") else "" })
    output$tb_mode <- renderText(if (is.null(rv$ed$tabs)) "New table" else sprintf("Editing table %d (then Update)", rv$ed$tabs))
    observeEvent(input$tb_add, { m <- rv$m; m$tabs <- mg_tabs(m)
      f <- trimws(input$tb_file %||% ""); if (nzchar(f) && !grepl("\\.csv$", f, ignore.case = TRUE)) f <- paste0(f, ".csv")
      if (!nzchar(f)) f <- sprintf("table%d.csv", nrow(m$tabs) + 1L)
      row <- mg_df(file = f, times = paste(mg_csv(input$tb_times), collapse = ", "), covr = paste(input$tb_covr %||% character(0), collapse = ", "),
                   dose = paste(input$tb_dose %||% character(0), collapse = ", "), obs = paste(input$tb_obs %||% character(0), collapse = ", "),
                   vars = paste(input$tb_vars %||% character(0), collapse = ", "), spec = paste(input$tb_spec %||% character(0), collapse = ", "),
                   keep = if (isTRUE(input$tb_keep)) "yes" else "")
      if (is.null(rv$ed$tabs) && f %in% m$tabs$file) { showNotification(paste("A table", f, "exists already: edit it or give another name."), type = "error"); return() }
      if (try_set(put_row(m, "tabs", row), "tabs")) showNotification(paste("Output table", f, "- written into the fit folder at the next run."), type = "message") })
    output$t_tabs <- renderUI({ x <- mg_tabs(rv$m)
      mb_table(ns, "tabs", c("File", "Rows", "Columns"), lapply(seq_len(nrow(x)), function(i) { r <- x[i, ]
        list(tags$code(r$file),
             paste(c(if (identical(r$keep, "yes")) "every record", if (nzchar(r$times)) paste("times", r$times), if (nzchar(r$dose)) paste("doses", r$dose),
                     if (nzchar(r$obs)) paste("observations", r$obs), if (nzchar(r$covr)) paste("covariate changes", r$covr)), collapse = "; "),
             paste(c(r$vars[nzchar(r$vars)], r$spec[nzchar(r$spec)]), collapse = ", ")) })) })
    # the tables of the last fit of this model
    output$tb_view <- renderUI({ invalidateLater(5000); x <- mg_tabs(rv$m); if (!nrow(x)) return(NULL)
      fd <- mb_last_fit(run_dir(), fname()); if (is.na(fd)) return(div(class = "text-muted mt-1", "No fit yet: the tables are written at the next run."))
      have <- x$file[file.exists(file.path(fd, x$file))]
      if (!length(have)) return(div(class = "text-muted mt-1", "The last fit (", basename(fd), ") has none of these tables: run again."))
      cur <- isolate(input$tb_show)
      tagList(div(class = "fw-bold mt-2", "Tables of the last fit: ", tags$code(fd)),
        selectInput(ns("tb_show"), NULL, have, if (!is.null(cur) && cur %in% have) cur else have[1], width = "250px"),
        tableOutput(ns("tb_head"))) })
    output$tb_head <- renderTable({ req(input$tb_show); fd <- mb_last_fit(run_dir(), fname()); req(!is.na(fd))
      f <- file.path(fd, input$tb_show); req(file.exists(f)); d <- utils::read.csv(f, check.names = FALSE)
      d$Scenario <- NULL; utils::head(d, 30) }, digits = 4, striped = TRUE, spacing = "xs", caption = "first 30 rows")
    # ##TABLES block of the .mmdl (empty when no output table)
    tables_block <- function() { tl <- mg_table_lines(rv$m); if (length(tl)) c("##TABLES", tl, "") else character(0) }
    observe({ mp <- bmap(); if (is.null(mp) || is.na(mp["RESET"]) || !isTRUE(isolate(input$run_sort))) return()
      updateCheckboxInput(session, "run_sort", value = FALSE)
      showNotification("Reset column mapped: sort switched off (the engine needs the records in the order of your file).", type = "message", duration = 8) })
    observe({ D <- dat(); cols <- if (is.null(D)) character(0) else names(D$d)
      cur <- isolate(input$dat_strat); ch <- c("Dose pattern (automatic: amounts x number of doses)" = ".dose", "First dose amount (dose escalation: 20, 40 ...)" = ".first",
              "None (one panel per response)" = ".none", stats::setNames(cols, cols))
      updateSelectInput(session, "dat_strat", choices = ch, selected = if (!is.null(cur) && cur %in% ch) cur else ".dose") })
    output$dat_info <- renderUI({ D <- dat()
      if (is.null(D)) return(div(class = "text-muted small mb-2", "No dataset yet."))
      d <- D$d; mp <- bmap(); it <- map_items()
      nid <- if (!is.na(mp["id"])) length(unique(d[[mp[["id"]]]])) else NA
      cnt <- function(k) if (is.na(mp[k])) NA else sum(is.finite(suppressWarnings(as.numeric(d[[mp[[k]]]]))))
      dz <- vapply(rv$m$doses$cmt, cnt, 0); ob <- vapply(rv$m$obs$name, cnt, 0)
      miss <- setdiff(names(it)[!names(it) %in% MB_OPTIONAL], names(mp)); dp <- mb_dosing_problem(mp)
      tagList(if (!is.null(dp)) div(class = "alert alert-danger py-1 px-2 small mb-2", dp),
              if (!is.na(mp["ADDL"]) && !is.na(mp["II"])) div(class = "alert alert-success py-1 px-2 small mb-2",
                sprintf("Repeated doses: ADDL = %s, II = %s%s -> in the .mmdl: ##MAP ADDL=%s II=%s (Phoenix: addlcol(%s) iicol(%s)).",
                        mp[["ADDL"]], mp[["II"]], if (!is.na(mp["SS"])) paste0(", SS = ", mp[["SS"]]) else "",
                        mp[["ADDL"]], mp[["II"]], mp[["ADDL"]], mp[["II"]])),div(class = "alert alert-info py-1 px-2 small mb-2", tags$b(basename(D$path)), if (D$conv) " (NONMEM format, converted)", ": ",
                  nrow(d), " rows, ", nid, " subjects", tags$br(),
                  if (length(dz)) paste0("doses: ", paste(sprintf("%s %s", names(dz), dz), collapse = ", ")), if (length(dz) && length(ob)) ";  ",
                  if (length(ob)) paste0("observations: ", paste(sprintf("%s %s", names(ob), ob), collapse = ", "))),
              if (length(miss)) div(class = "alert alert-warning py-1 px-2 small mb-2", "Not mapped yet: ", paste(it[miss], collapse = ", "))) })

    # ---- parameters (inputs carry rv$gen so an opened model gets fresh inputs)
    pid <- function(f, n) paste0("p", rv$gen, "_", f, "_", n)
    pars_now <- reactive({ m <- rv$m; p <- mg_params(m)
      # mg_params has applied the defaults: NA there = "no bound"; kept as +-Inf, otherwise the default (0) comes back when re-read
      p$lower[is.na(p$lower)] <- -Inf; p$upper[is.na(p$upper)] <- Inf
      for (i in seq_len(nrow(p))) { n <- p$name[i]
        v <- input[[pid("value", n)]]; if (!is.null(v) && is.finite(v)) p$value[i] <- v
        e <- input[[pid("eta", n)]]; if (!is.null(e)) p$eta[i] <- isTRUE(e)
        o <- input[[pid("omega", n)]]; if (!is.null(o) && is.finite(o) && o > 0) p$omega[i] <- o
        z <- input[[pid("freeze", n)]]; if (!is.null(z)) p$freeze[i] <- isTRUE(z)
        lo <- input[[pid("lower", n)]]; if (!is.null(lo)) p$lower[i] <- if (is.finite(lo)) lo else -Inf
        up <- input[[pid("upper", n)]]; if (!is.null(up)) p$upper[i] <- if (is.finite(up)) up else Inf }
      p[, c("name", "value", "eta", "lower", "upper", "freeze", "omega")] })
    model <- reactive({ m <- rv$m; p <- pars_now()
      ex <- m$pars[!m$pars$name %in% p$name, names(p), drop = FALSE]          # values of covariate effects (rows of their own in the table)
      m$pars <- rbind(p, ex); rownames(m$pars) <- NULL
      cf <- tryCatch(mg_cov_model(m)$fx$name, error = function(e) character(0))
      for (n in cf) { v <- input[[pid("value", n)]]; z <- input[[pid("freeze", n)]]
        if (!is.null(v) && is.finite(v)) m <- mg_set_par(m, n, value = v)
        if (!is.null(z)) m <- mg_set_par(m, n, freeze = isTRUE(z)) }
      # omega structure (Parameters tab): diagonal / full / blocks + initial covariances
      e <- p$name[p$eta]; ty <- input[[omid("type")]] %||% om_type0(m, e)
      ob <- if (ty == "full") mg_df(par = e, block = rep(1L, length(e)))
            else if (ty == "block") mg_df(par = e, block = vapply(e, function(n) { b <- input[[pid("blk", n)]]
              if (is.null(b)) { k <- match(n, m$oblk$par); if (is.na(k)) 0L else as.integer(m$oblk$block[k]) } else as.integer(b) }, 1L))
            else mg_empty()$oblk
      m$oblk <- ob
      oc <- m$ocov %||% mg_empty()$ocov
      for (pr in om_pairs(e, ob)) { v <- input[[pid("cov", paste(pr, collapse = "__"))]]
        if (!is.null(v) && is.finite(v)) { i <- which((oc$a == pr[1] & oc$b == pr[2]) | (oc$a == pr[2] & oc$b == pr[1]))
          if (length(i)) oc$value[i[1]] <- v else oc <- rbind(oc, mg_df(a = pr[1], b = pr[2], value = v)) } }
      m$ocov <- oc
      m })
    # ---- omega structure: ids, initial type of a model, pairs of the same block
    omid <- function(k) paste0("om", rv$gen, "_", k)
    om_type0 <- function(m, e) { ob <- m$oblk %||% mg_empty()$oblk; ob <- ob[ob$par %in% e & ob$block > 0, , drop = FALSE]
      if (!nrow(ob)) "diag" else if (length(e) >= 2 && all(e %in% ob$par) && length(unique(ob$block)) == 1L) "full" else "block" }
    om_pairs <- function(e, ob) { bl <- stats::setNames(ob$block[match(e, ob$par)], e); bl[is.na(bl)] <- 0L; out <- list()
      for (b in unique(bl[bl > 0])) { p <- e[bl == b]; if (length(p) >= 2) for (i in 2:length(p)) for (j in 1:(i - 1)) out[[length(out) + 1L]] <- c(p[i], p[j]) }
      out }
    eta_set <- reactiveVal(NULL)                 # the parameters with an eta (+ model generation): the omega selector is redrawn only then
    observe({ p <- pars_now(); x <- list(e = p$name[p$eta], g = rv$gen); if (!identical(x, isolate(eta_set()))) eta_set(x) })
    output$t_omega <- renderUI({ s <- eta_set(); req(s); e <- s$e
      if (length(e) < 2) return(div(class = "small text-muted mb-2", "Omega structure: diagonal (fewer than 2 random effects)."))
      m0 <- isolate(model()); t0 <- isolate(input[[omid("type")]]) %||% om_type0(isolate(rv$m), e)
      tagList(div(class = "small fw-bold mt-2", "Random effects (omega matrix)"),
        div(class = "small text-muted", "Diagonal = no covariance between the etas; Full = one block with all covariances; Blocks = choose which etas share a block ",
            "(same number = same block, 0 = alone on the diagonal). The initial covariances are below (0 = start without correlation)."),
        radioButtons(ns(omid("type")), NULL, c("Diagonal" = "diag", "Full (all covariances)" = "full", "Blocks" = "block"), selected = t0, inline = TRUE),
        conditionalPanel(sprintf("input['%s'] == 'block'", ns(omid("type"))),
          div(class = "d-flex flex-wrap gap-2", lapply(e, function(n) { k <- match(n, m0$oblk$par)
            div(style = "flex: 0 0 110px;", selectInput(ns(pid("blk", n)), paste0("n", n), c("0 (alone)" = 0, 1:4),
                                                        isolate(input[[pid("blk", n)]]) %||% (if (is.na(k)) 0 else m0$oblk$block[k]))) }))),
        uiOutput(ns("t_ocov"))) })
    om_struct <- reactiveVal(NULL)               # list(pairs, omega): changes only when the block structure / variances change
    observe({ m <- model(); p <- pars_now(); e <- p$name[p$eta]; x <- list(pr = om_pairs(e, m$oblk), om = stats::setNames(p$omega[p$eta], e), g = rv$gen)
      if (!identical(x, isolate(om_struct()))) om_struct(x) })
    output$t_ocov <- renderUI({ s <- om_struct(); req(s); pr <- s$pr
      if (!length(pr)) return(NULL); m0 <- isolate(model()); om <- s$om
      tagList(div(class = "small fw-bold mt-1", "Initial covariances"),
        div(class = "d-flex flex-wrap gap-3", lapply(pr, function(x) { oc <- m0$ocov %||% mg_empty()$ocov
          i <- which((oc$a == x[1] & oc$b == x[2]) | (oc$a == x[2] & oc$b == x[1])); v0 <- if (length(i)) oc$value[i[1]] else 0
          v <- isolate(input[[pid("cov", paste(x, collapse = "__"))]]) %||% v0
          r <- v / sqrt(om[[x[1]]] * om[[x[2]]])
          div(style = "flex: 0 0 150px;", numericInput(ns(pid("cov", paste(x, collapse = "__"))), sprintf("cov(n%s, n%s)", x[1], x[2]), v, step = 0.01),
              div(class = "small text-muted", style = "margin-top: -0.8rem;", sprintf("correlation %s", if (is.finite(r)) signif(r, 2) else "?"))) }))) })
    output$t_pars <- renderUI({ m <- rv$m; g <- rv$gen; p <- isolate(mg_params(model()))
      if (!nrow(p)) return(div(class = "text-muted small", "No parameter yet."))
      num <- function(f, n, v, wd = "92px") numericInput(ns(paste0("p", g, "_", f, "_", n)), NULL, v, width = wd)
      chk <- function(f, n, v) div(style = "margin-bottom: -1rem;", checkboxInput(ns(paste0("p", g, "_", f, "_", n)), NULL, isTRUE(v)))
      tags$table(class = "table table-sm small", style = "vertical-align: middle;",
        tags$thead(tags$tr(lapply(c("Parameter", "Initial value", "Random effect", "Omega", "Lower", "Upper", "Freeze"), tags$th))),
        tags$tbody(lapply(seq_len(nrow(p)), function(i) { n <- p$name[i]
          tags$tr(tags$td(tags$code(n), tags$br(), tags$span(class = "text-muted", style = "font-size: 10px;", MB_ROLE[[p$role[i]]])),
                  tags$td(num("value", n, p$value[i])), tags$td(chk("eta", n, p$eta[i])), tags$td(num("omega", n, p$omega[i], "72px")),
                  tags$td(num("lower", n, p$lower[i], "72px")), tags$td(num("upper", n, p$upper[i], "72px")), tags$td(chk("freeze", n, p$freeze[i]))) }),
          # covariate effects (Covariates tab): initial value + freeze (frozen at 0 = no effect, e.g. the base model)
          { cf <- tryCatch(mg_cov_model(isolate(model()))$fx, error = function(e) NULL)
            if (!is.null(cf) && nrow(cf)) tagList(
              tags$tr(tags$td(colspan = 7, class = "fw-bold pt-3", "Covariate effects",
                              tags$span(class = "text-muted fw-normal", " - tick Freeze to keep an effect fixed (0 = no effect; the switch on the Covariates tab freezes all at 0)"))),
              lapply(seq_len(nrow(cf)), function(i) { n <- cf$name[i]
                tags$tr(tags$td(tags$code(n), tags$br(), tags$span(class = "text-muted", style = "font-size: 10px;",
                                                                   sprintf("covariate effect (default %s)", signif(cf$default[i], 3)))),
                        tags$td(num("value", n, cf$value[i])), tags$td(), tags$td(), tags$td(), tags$td(), tags$td(chk("freeze", n, cf$freeze[i]))) })) })) })

    # ---- choices that follow the model
    observe({ m <- rv$m; cm <- m$cmts$name
      keep <- function(x, ch, d) { x <- isolate(input[[x]]); if (!is.null(x) && x %in% ch) x else d }
      fch <- c("(input: no source)" = "__in__", stats::setNames(cm, cm)); tch <- c(stats::setNames(cm, cm), "elimination" = "elim")
      updateSelectInput(session, "f_from", choices = fch, selected = keep("f_from", fch, if (length(cm)) cm[1] else "__in__"))
      updateSelectInput(session, "f_to", choices = tch, selected = keep("f_to", tch, "elim"))
      updateSelectInput(session, "d_cmt", choices = cm, selected = keep("d_cmt", cm, if (length(cm)) cm[1] else ""))
      tc <- setdiff(unique(c(m$doses$cmt, cm)), mg_trans(m)$cmt)          # transit: dosed compartments first, not one that has one already
      updateSelectInput(session, "tr_cmt", choices = tc, selected = keep("tr_cmt", tc, if (length(tc)) tc[1] else ""))
      dc2 <- setdiff(tc, mg_dly(m)$cmt)                                   # delay: not one that has a delay already either
      updateSelectInput(session, "dl_cmt", choices = dc2, selected = keep("dl_cmt", dc2, if (length(dc2)) dc2[1] else ""))
      vc <- m$cmts$name[m$cmts$kind == "volume"]; c0 <- if ("A1" %in% vc) "A1" else if (length(vc)) vc[1] else ""
      updateSelectInput(session, "q_from", choices = vc, selected = c0)      # back to the central compartment after each change
      pc <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name, cm))
      cur <- isolate(input$o_pred); updateSelectizeInput(session, "o_pred", choices = mb_pred_choices(m, cur), selected = cur %||% pc[1],
                                                         options = list(create = TRUE))
      dch <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name))                 # PD driver: concentrations, then expressions
      updateSelectInput(session, "pd_drv", choices = dch, selected = keep("pd_drv", dch, if ("C" %in% dch) "C" else if (length(dch)) dch[1] else ""))
      cur2 <- isolate(input$oc_drv); ch2 <- unique(c(dch, cm, m$covs$name))    # + declared covariates (exposure / treatment columns)
      updateSelectizeInput(session, "oc_drv", choices = unique(c(cur2[nzchar(cur2 %||% "")], ch2)), selected = if (nzchar(cur2 %||% "")) cur2 else if ("C" %in% ch2) "C" else ch2[1],
                           options = list(create = TRUE))
      cur3 <- isolate(input$cn_drv)
      updateSelectizeInput(session, "cn_drv", choices = unique(c(cur3[nzchar(cur3 %||% "")], ch2)), selected = if (nzchar(cur3 %||% "")) cur3 else if ("C" %in% ch2) "C" else ch2[1],
                           options = list(create = TRUE))
      cur4 <- isolate(input$te_drv)
      updateSelectizeInput(session, "te_drv", choices = unique(c(cur4[nzchar(cur4 %||% "")], ch2)), selected = if (nzchar(cur4 %||% "")) cur4 else if ("C" %in% ch2) "C" else ch2[1],
                           options = list(create = TRUE)) })
    # a covariate chosen as X of a drug effect is used as a NUMBER (e.g. DRUG 0/1 in h0 * exp(Beta * DRUG)): declared continuous
    lapply(c("oc_drv", "cn_drv", "te_drv"), function(id) observeEvent(input[[id]], { x <- trimws(input[[id]] %||% ""); m <- rv$m
      k <- which(m$covs$name == x & m$covs$type == "cat"); if (!length(k)) return()
      m$covs$type[k] <- "cont"; m$covs$levels[k] <- ""; m$covs$ref[k] <- ""; m$covs$center[k] <- ""   # X = the column itself, not centered
      rv$m <- m; rv$gen <- rv$gen + 1L
      showNotification(paste0(x, " drives the drug effect: declared continuous (Covariates tab)."), type = "message", duration = 6) }, ignoreInit = TRUE))
    # categorical response: the level column of the dataset (columns with few whole numbers first) and its levels
    observe({ D <- dat(); if (is.null(D)) { updateSelectInput(session, "oc_col", choices = character(0)); return() }
      nm <- names(D$d); lv <- vapply(nm, function(n) { x <- suppressWarnings(as.numeric(as.character(D$d[[n]]))); x <- x[is.finite(x)]
        length(x) > 5 && all(x == round(x)) && length(unique(x)) %in% 2:15 }, TRUE)
      cand <- c(nm[lv & grepl("obs|cat|score|level|grade|^dv", nm, ignore.case = TRUE)], nm[lv], nm)
      cur <- isolate(input$oc_col); cand <- unique(cand)
      updateSelectInput(session, "oc_col", choices = cand, selected = if (!is.null(cur) && cur %in% cand) cur else cand[1]) })
    oc_levels <- reactive({ D <- dat(); col <- input$oc_col; if (is.null(D) || !length(col) || !col %in% names(D$d)) return(NULL)
      x <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); if ("MDV" %in% names(D$d)) x[suppressWarnings(as.numeric(D$d$MDV)) %in% 1] <- NA
      sort(unique(x[is.finite(x)])) })
    output$oc_info <- renderUI({ lv <- oc_levels()
      if (is.null(dat())) return(div(class = "alert alert-warning small py-1 px-2", "Choose the dataset first (Data tab): the levels are read from it."))
      if (!length(lv)) return(div(class = "alert alert-warning small py-1 px-2", "No numeric level in this column."))
      ok <- all(lv == round(lv)); rec <- !identical(as.numeric(lv), as.numeric(seq_along(lv) - 1L))
      div(class = paste("small py-1 px-2 alert", if (!ok || length(lv) > 15) "alert-warning" else if (rec) "alert-info" else "alert-success"),
          sprintf("%d levels: %s. ", length(lv), paste(lv, collapse = ", ")),
          if (!ok) tags$b("Not whole numbers: is this the right column? "),
          if (rec) tagList(tags$b("Recoded for multi(): "), paste(sprintf("%s → %d", lv, seq_along(lv) - 1L), collapse = ",  "),
                           " (the results report the levels of your data).") else "Already coded 0, 1, 2 ...: used as they are.",
          tags$br(), sprintf("Parameters: a, %s%s shifts (%s; each > 0 so the cumulative logits stay ordered and no level gets probability 0; b is free: its sign follows the trend).", switch(input$oc_eff %||% "emax", emax = "b, ec50, ", linear = "b, ", latent = "DE, Kin, ec50, ", ""),
                             length(lv) - 1L - 1L, paste(head(c("d", "e", "f", "g", "h"), max(length(lv) - 2L, 0L)), collapse = ", "))) })
    # one window per cumulative logit (the inside of logit(), as in Phoenix), highest level first; defaults from the effect chosen
    oc_reset_n <- reactiveVal(0L); observeEvent(input$oc_reset, oc_reset_n(oc_reset_n() + 1L))
    oc_default <- reactive({ lv <- oc_levels(); col <- input$oc_col; if (length(lv) < 2 || !length(col) || !nzchar(col)) return(NULL)
      eff <- input$oc_eff %||% "emax"; drv <- trimws(input$oc_drv %||% ""); if (!nzchar(drv)) drv <- "C"
      m0 <- mb_drop_cat(rv$m, col); m2 <- tryCatch(mb_add_cat(m0, col, drv, lv, eff), error = function(e) NULL); if (is.null(m2)) return(NULL)
      ex <- mg_cat(rv$m); k <- match(col, ex$obs)
      cur <- if (!is.na(k) && ex$nlev[k] == length(lv) && identical(ex$eff[k], eff)) mg_cat_logits(rv$m, col, rv$m$obs$pred[rv$m$obs$name == col]) else NULL
      list(def = mg_cat_logits(m2, col, m2$obs$pred[m2$obs$name == col]), cur = cur, lv = lv, col = col) })
    output$oc_logits <- renderUI({ D <- oc_default(); oc_reset_n(); if (is.null(D)) return(NULL); K <- length(D$lv) - 1L
      st <- if (!is.null(D$cur) && isolate(oc_reset_n()) == 0L) D$cur else D$def
      lab <- function(k) if (k == K) sprintf("logit P(%s = %s)  =", D$col, D$lv[k + 1L]) else
        sprintf("logit P(%s ≥ %s)  =  logit P(%s)  =", D$col, D$lv[k + 1L], paste(D$lv[(k + 1L):(K + 1L)], collapse = " or "))
      div(class = "mb-1", div(class = "small fw-bold mt-1", "Cumulative logits (write only the inside of logit; new names become parameters > 0):"),
          lapply(rev(seq_len(K)), function(k) div(class = "mb-1",
            tags$label(class = "small text-muted mb-0", lab(k)),
            textInput(ns(paste0("oc_lg_", k)), NULL, st[k], width = "100%"))),
          div(class = "small text-muted", if (identical(input$oc_form, "LL"))
                sprintf("PML: P_k = ilogit(logit k) = P(%s >= level k); LL(%s, log(probability of the level observed), simulate = {u = unif(); %s = (u < P_1) + ...})", D$col, D$col, D$col)
              else sprintf("PML: multi(%s, ilogit, %s)", D$col,
              paste(vapply(seq_len(K), function(k) sprintf("<logit P(≥ %s)>", D$lv[k + 1L]), ""), collapse = ", ")))) })
    observeEvent(input$oc_add, { m <- rv$m; col <- input$oc_col; lv <- oc_levels(); eff <- input$oc_eff %||% "emax"; drv <- trimws(input$oc_drv %||% "")
      if (!length(col) || !nzchar(col) || length(lv) < 2) { showNotification("Choose the dataset column holding the levels (at least 2 levels).", type = "error"); return() }
      if (!nm_ok(col)) { showNotification("The level column needs a simple name (letters, digits, _) to be used in multi().", type = "error"); return() }
      if (eff != "none" && !nzchar(drv)) { showNotification("Choose what drives the effect (e.g. the concentration C).", type = "error"); return() }
      upd <- col %in% m$obs$name[m$obs$err == "cat"]
      if (!upd && col %in% c(m$obs$name, m$cmts$name, m$defs$name)) { showNotification(paste(col, "is already a name of the model: remove that response first."), type = "error"); return() }
      K <- length(lv) - 1L; lg <- vapply(seq_len(K), function(k) trimws(input[[paste0("oc_lg_", k)]] %||% ""), "")
      if (any(!nzchar(lg))) { showNotification("Every cumulative logit needs an expression.", type = "error"); return() }
      bad <- lg[vapply(lg, function(z) inherits(tryCatch(parse(text = z), error = function(e) e), "error"), TRUE)]
      if (length(bad)) { showNotification(paste("Not a valid expression:", bad[1]), type = "error", duration = 8); return() }
      D <- oc_default(); if (!is.null(D) && identical(unname(lg), unname(D$def))) lg <- NULL       # = the default: kept as "default" (follows the effect)
      r <- tryCatch(mb_add_cat(mb_drop_cat(m, col), col, drv, lv, eff, lg, form = input$oc_form %||% "multi"), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (try_set(r, "obs")) {                       # the response has the column's name: mapped to it automatically (Data tab)
        oc_reset_n(0L)
        showNotification(sprintf("Categorical response %s %s (%s, %d levels%s). Starting values: Parameters tab (tab 7 'Categorical data' gives them from the empirical logits).",
                                 col, if (upd) "updated" else "added", if (identical(input$oc_form, "LL")) "LL() written out" else "multi()", length(lv), if (is.null(lg)) ", default logits" else ", your logits"), type = "message", duration = 10) } })

    # ---- count response: the count column (whole numbers >= 0), the settings, the hazard window
    observe({ D <- dat(); if (is.null(D)) { updateSelectInput(session, "cn_col", choices = character(0)); return() }
      nm <- names(D$d); ok <- vapply(nm, function(n) { x <- suppressWarnings(as.numeric(as.character(D$d[[n]]))); x <- x[is.finite(x)]
        length(x) > 5 && all(x >= 0) && all(x == round(x)) }, TRUE)
      cand <- unique(c(intersect(mg_cnt(rv$m)$obs, nm), nm[ok & grepl("count|cnt|event|n_|num|^dv", nm, ignore.case = TRUE)], nm[ok], nm))
      cur <- isolate(input$cn_col)
      updateSelectInput(session, "cn_col", choices = cand, selected = if (!is.null(cur) && cur %in% cand) cur else cand[1]) })
    cn_vals <- reactive({ D <- dat(); col <- input$cn_col; if (is.null(D) || !length(col) || !col %in% names(D$d)) return(NULL)
      x <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); if ("MDV" %in% names(D$d)) x[suppressWarnings(as.numeric(D$d$MDV)) %in% 1] <- NA
      x[is.finite(x)] })
    output$cn_info <- renderUI({ x <- cn_vals()
      if (is.null(dat())) return(div(class = "alert alert-warning small py-1 px-2", "Choose the dataset first (Data tab): the counts are read from it."))
      if (!length(x)) return(div(class = "alert alert-warning small py-1 px-2", "No numeric value in this column."))
      ok <- all(x >= 0 & x == round(x)); mu <- mean(x); v <- stats::var(x)
      div(class = paste("small py-1 px-2 alert", if (!ok) "alert-warning" else "alert-info"),
          sprintf("%d counts, from %g to %g; mean %.3g, variance %.3g (variance / mean %.2f); zeros %.0f %% (Poisson with that mean: %.0f %%). ",
                  length(x), min(x), max(x), mu, v, v / max(mu, 1e-12), 100 * mean(x == 0), 100 * exp(-mu)),
          if (!ok) tags$b("Not whole numbers >= 0: is this the right column? "),
          tags$br(), "Variance > mean over ALL counts is expected even for Poisson data when the hazard differs between subjects, times or doses: ",
          "it does not prove a negative binomial. Compare the fits (Poisson vs negative binomial, -2LL / AIC) instead.") })
    # cumulative counts (never decreasing within a subject, increasing for most subjects): propose 'noreset'
    cn_cumul <- reactive({ D <- dat(); col <- input$cn_col; if (is.null(D) || !length(col) || !col %in% names(D$d)) return(FALSE)
      if (grepl("^(ID|TIME|TAD|AMT|DOSE|CMT|DVID|EVID|MDV|SS|II|ADDL|RATE|BLQ|CENS|OCC)$", toupper(col))) return(FALSE)   # records, not counts
      mp <- isolate(bmap()); idc <- if (!is.null(mp) && "id" %in% names(mp)) mp[["id"]] else "ID"; tc <- if (!is.null(mp) && "time" %in% names(mp)) mp[["time"]] else "TIME"
      if (!idc %in% names(D$d) || !tc %in% names(D$d)) return(FALSE)
      x <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); k <- is.finite(x); if (sum(k) < 10 || length(unique(x[k])) < 4) return(FALSE)
      s <- split(x[k][order(D$d[[tc]][k])], D$d[[idc]][k][order(D$d[[tc]][k])])
      s <- s[lengths(s) >= 3]; if (length(s) < 3) return(FALSE)
      all(vapply(s, function(z) all(diff(z) >= 0), TRUE)) && mean(vapply(s, function(z) any(diff(z) > 0), TRUE)) > 0.5 })
    observeEvent(cn_cumul(), if (isTRUE(cn_cumul())) {
      updateRadioButtons(session, "cn_rs", selected = "no")
      showNotification(paste0(input$cn_col, " never decreases within a subject: cumulative counts - 'Each observation is' set to the cumulative count (noreset). Change it if not."),
                       type = "message", duration = 10) }, ignoreInit = TRUE)
    cn_reset_n <- reactiveVal(0L); observeEvent(input$cn_reset, cn_reset_n(cn_reset_n() + 1L))
    cn_settings <- reactive({ col <- input$cn_col; if (!length(col) || !nzchar(col)) return(NULL)
      list(col = col, dist = input$cn_dist %||% "pois", form = input$cn_form %||% "count", drug = input$cn_drug %||% "emax",
           time = input$cn_time %||% "none", texpr = trimws(input$cn_texpr %||% ""), reset = !identical(input$cn_rs, "no"), drv = { d <- trimws(input$cn_drv %||% ""); if (nzchar(d)) d else "C" }) })
    cn_default <- reactive({ S <- cn_settings(); if (is.null(S)) return(NULL)
      m2 <- tryCatch(mg_add_count(mg_drop_count(rv$m, S$col), S$col, S$drv, S$dist, S$form, S$drug, S$time, S$texpr, reset = S$reset), error = function(e) NULL)
      if (is.null(m2)) return(NULL)
      def <- mg_cnt_default_hazard(m2, S$col, m2$obs$pred[m2$obs$name == S$col])
      ex <- mg_cnt(rv$m); k <- match(S$col, ex$obs)
      cur <- if (!is.na(k) && nzchar(ex$hazard[k])) ex$hazard[k] else NULL
      list(def = def, cur = cur) })
    output$cn_hazard <- renderUI({ D <- cn_default(); cn_reset_n(); if (is.null(D)) return(NULL)
      st <- if (!is.null(D$cur) && isolate(cn_reset_n()) == 0L) D$cur else D$def
      div(class = "mb-1", tags$label(class = "small fw-bold mb-0 mt-1", "Hazard rate h(t) =  (events per unit of time; t = time, write any expression)"),
          textInput(ns("cn_haz"), NULL, st, width = "100%"),
          div(class = "small text-muted", if (identical(input$cn_form, "LL")) paste0("PML: deriv(cumhaz = hazard), LL(obs, lpois / lnegbin(cumhaz, ...), ",
                                            if (identical(input$cn_rs, "no")) "no doafter reset (cumulative count)" else "doafter = {cumhaz = 0}", ", simulate = {...})")
                                          else paste0("PML: count(obs, hazard [, beta = beta, power = 1] [, zprob = Zp]", if (identical(input$cn_rs, "no")) ", noreset" else "", ")"))) })
    observeEvent(input$cn_add, { m <- rv$m; S <- cn_settings(); x <- cn_vals()
      if (is.null(S) || !length(x)) { showNotification("Choose the dataset column holding the counts.", type = "error"); return() }
      if (!nm_ok(S$col)) { showNotification("The count column needs a simple name (letters, digits, _) to be used in the PML.", type = "error"); return() }
      if (any(x < 0 | x != round(x))) { showNotification("The count column must hold whole numbers >= 0.", type = "error", duration = 8); return() }
      upd <- S$col %in% m$obs$name[m$obs$err == "count"]
      if (!upd && S$col %in% c(m$obs$name, m$cmts$name, m$defs$name)) { showNotification(paste(S$col, "is already a name of the model: remove that response first."), type = "error"); return() }
      if (S$time == "expr" && !nzchar(S$texpr)) { showNotification("Write your time factor (or choose another time factor).", type = "error"); return() }
      h <- trimws(input$cn_haz %||% "")
      if (!nzchar(h)) { showNotification("The hazard needs an expression.", type = "error"); return() }
      if (inherits(tryCatch(parse(text = h), error = function(e) e), "error")) { showNotification(paste("Not a valid expression:", h), type = "error", duration = 8); return() }
      D <- cn_default(); if (!is.null(D) && identical(h, D$def)) h <- ""            # = the default: kept as "default" (follows the factors)
      r <- tryCatch(mg_add_count(mg_drop_count(m, S$col), S$col, S$drv, S$dist, S$form, S$drug, S$time, S$texpr, h, reset = S$reset), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (try_set(r, "obs")) { cn_reset_n(0L)
        showNotification(sprintf("Count response %s %s (%s, %s statement%s). Starting values: Parameters tab. Estimation: Laplacian (random effects) or Naive-Pooled.",
                                 S$col, if (upd) "updated" else "added", names(MG_CNT_DIST)[MG_CNT_DIST == S$dist], S$form,
                                 if (nzchar(h)) ", your hazard" else ", default hazard"), type = "message", duration = 10) } })

    # ---- time-to-event response: the event column (1 / 0 / 2 / -n), the settings, the hazard window
    observe({ D <- dat(); if (is.null(D)) { updateSelectInput(session, "te_col", choices = character(0)); return() }
      nm <- names(D$d); ok <- vapply(nm, function(n) mg_tte_codes_ok(suppressWarnings(as.numeric(as.character(D$d[[n]])))), TRUE)
      cand <- unique(c(intersect(mg_tte(rv$m)$obs, nm), nm[ok & grepl("event|evt|cens|tte|dropout|death|surv", nm, ignore.case = TRUE)], nm[ok], nm))
      cur <- isolate(input$te_col)
      updateSelectInput(session, "te_col", choices = cand, selected = if (!is.null(cur) && cur %in% cand) cur else cand[1]) })
    # first-event data of every subject (time of the first record with a code other than 0, else censored at the last record)
    te_first <- reactive({ D <- dat(); col <- input$te_col; if (is.null(D) || !length(col) || !col %in% names(D$d)) return(NULL)
      mp <- bmap(); idc <- mp[["id"]] %||% "ID"; tc <- mp[["time"]] %||% "TIME"
      if (!idc %in% names(D$d) || !tc %in% names(D$d)) return(NULL)
      y <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); tt <- suppressWarnings(as.numeric(as.character(D$d[[tc]])))
      if ("MDV" %in% names(D$d)) y[suppressWarnings(as.numeric(D$d$MDV)) %in% 1] <- NA
      fe <- lapply(split(seq_along(y), D$d[[idc]]), function(w) mg_tte_first(tt[w], y[w])); fe <- fe[!vapply(fe, is.null, TRUE)]
      if (!length(fe)) return(NULL)
      list(y = y[is.finite(y)], t = vapply(fe, `[[`, 0, "t"), ev = vapply(fe, `[[`, 0, "ev")) })
    output$te_info <- renderUI({ F <- te_first()
      if (is.null(dat())) return(div(class = "alert alert-warning small py-1 px-2", "Choose the dataset first (Data tab): the events are read from it."))
      if (is.null(F)) return(div(class = "alert alert-warning small py-1 px-2", "No numeric value in this column (or id / time not mapped yet, Data tab)."))
      ok <- mg_tte_codes_ok(F$y); tb <- table(factor(ifelse(F$y < 0, "-n", as.character(F$y)), c("1", "0", "2", "-n")))
      rate <- sum(F$ev) / max(sum(F$t), 1e-12)
      div(class = paste("small py-1 px-2 alert", if (!ok) "alert-warning" else "alert-info"),
          sprintf("%d records: code 1 (event) %d, 0 (censored) %d, 2 (at least one) %d, -n (n events) %d. ", length(F$y), tb[["1"]], tb[["0"]], tb[["2"]], tb[["-n"]]),
          sprintf("First event: %d of %d subjects (%.0f %%). Crude hazard = events / follow-up time = %.3g per unit of time (the starting h0).",
                  sum(F$ev), length(F$ev), 100 * mean(F$ev), rate),
          if (!ok) tags$b(" Codes other than 1, 0, 2 or negative whole numbers: is this the right column?"),
          tags$br(), "Initial estimates (Run tab): the observed Kaplan-Meier of the FIRST event per stratum against the predicted population survival.") })
    # severity of each event: candidate columns (whole numbers, few levels), the check that it is missing where there is no event
    observe({ D <- dat(); if (is.null(D)) { updateSelectInput(session, "te_sevcol", choices = character(0)); return() }
      nm <- setdiff(names(D$d), input$te_col %||% ""); ok <- vapply(nm, function(n) { y <- suppressWarnings(as.numeric(as.character(D$d[[n]]))); y <- y[is.finite(y)]
        length(y) > 0 && all(y == round(y)) && length(unique(y)) %in% 2:8 }, TRUE)
      cand <- unique(c(nm[ok & grepl("sev|grade|level|score|intens", nm, ignore.case = TRUE)], nm[ok])); if (!length(cand)) cand <- nm
      cur <- isolate(input$te_sevcol); updateSelectInput(session, "te_sevcol", choices = cand, selected = if (!is.null(cur) && cur %in% cand) cur else cand[1]) })
    te_sev_data <- reactive({ D <- dat(); sc <- input$te_sevcol; ec <- input$te_col
      if (is.null(D) || !length(sc) || !length(ec) || !all(c(sc, ec) %in% names(D$d))) return(NULL)
      s <- suppressWarnings(as.numeric(as.character(D$d[[sc]]))); e <- suppressWarnings(as.numeric(as.character(D$d[[ec]])))
      list(col = sc, lev = sort(unique(s[is.finite(s) & is.finite(e) & e == 1])), bad = mg_sev_bad_rows(s, e),
           miss = sum(is.finite(e) & e == 1 & !is.finite(s)), nev = sum(is.finite(e) & e == 1), tab = table(s[is.finite(s) & is.finite(e) & e == 1])) })
    output$te_sevinfo <- renderUI({ S <- te_sev_data(); if (is.null(S)) return(NULL)
      bad <- S$bad > 0 || length(S$lev) < 2
      div(class = paste("small py-1 px-2 alert", if (bad) "alert-warning" else "alert-info"),
          sprintf("%d events; severity levels on the event rows: %s.", S$nev, paste(sprintf("%s (%d)", names(S$tab), as.integer(S$tab)), collapse = ", ")),
          if (S$miss) sprintf(" %d events without a severity (they count for the time to event only).", S$miss),
          if (S$bad) tags$b(sprintf(" %d rows have a severity but no event (event column not 1): set them to missing in the data.", S$bad)),
          if (length(S$lev) < 2) tags$b(" At least 2 severity levels are needed.")) })
    te_reset_n <- reactiveVal(0L); observeEvent(input$te_reset, te_reset_n(te_reset_n() + 1L))
    te_settings <- reactive({ col <- input$te_col; if (!length(col) || !nzchar(col)) return(NULL)
      list(col = col, form = input$te_form %||% "event", drug = input$te_drug %||% "emax", time = input$te_time %||% "none",
           texpr = trimws(input$te_texpr %||% ""), drv = { d <- trimws(input$te_drv %||% ""); if (nzchar(d)) d else "C" }) })
    te_default <- reactive({ S <- te_settings(); if (is.null(S)) return(NULL)
      m2 <- tryCatch(mg_add_tte(mg_drop_tte(rv$m, S$col), S$col, S$drv, S$form, S$drug, S$time, S$texpr), error = function(e) NULL)
      if (is.null(m2)) return(NULL)
      def <- mg_tte_default_hazard(m2, S$col, m2$obs$pred[m2$obs$name == S$col])
      ex <- mg_tte(rv$m); k <- match(S$col, ex$obs)
      list(def = def, cur = if (!is.na(k) && nzchar(ex$hazard[k])) ex$hazard[k] else NULL) })
    output$te_hazard <- renderUI({ D <- te_default(); te_reset_n(); if (is.null(D)) return(NULL)
      st <- if (!is.null(D$cur) && isolate(te_reset_n()) == 0L) D$cur else D$def
      div(class = "mb-1", tags$label(class = "small fw-bold mb-0 mt-1", "Hazard h(t) =  (events per unit of time; t = time, write any function)"),
          textInput(ns("te_haz"), NULL, st, width = "100%"),
          div(class = "small text-muted", if (identical(input$te_form, "LL")) "PML: deriv(cumhaz = hazard), LL(obs, <1 / 0 / 2 / -n terms>, doafter = {cumhaz = 0})"
                                          else "PML: event(obs, hazard)")) })
    observeEvent(input$te_add, { m <- rv$m; S <- te_settings(); F <- te_first()
      if (is.null(S) || is.null(F)) { showNotification("Choose the dataset column holding the events (and map id / time in the Data tab).", type = "error"); return() }
      if (!nm_ok(S$col)) { showNotification("The event column needs a simple name (letters, digits, _) to be used in the PML.", type = "error"); return() }
      if (!mg_tte_codes_ok(F$y)) { showNotification("The event column must hold 1, 0, 2 or negative whole numbers (-n = n events).", type = "error", duration = 8); return() }
      upd <- S$col %in% m$obs$name[m$obs$err == "tte"]
      if (!upd && S$col %in% c(m$obs$name, m$cmts$name, m$defs$name)) { showNotification(paste(S$col, "is already a name of the model: remove that response first."), type = "error"); return() }
      if (S$time == "expr" && !nzchar(S$texpr)) { showNotification("Write your time factor (or choose another time factor).", type = "error"); return() }
      h <- trimws(input$te_haz %||% "")
      if (!nzchar(h)) { showNotification("The hazard needs an expression.", type = "error"); return() }
      if (inherits(tryCatch(parse(text = h), error = function(e) e), "error")) { showNotification(paste("Not a valid expression:", h), type = "error", duration = 8); return() }
      D <- te_default(); if (!is.null(D) && identical(h, D$def)) h <- ""            # = the default: kept as "default" (follows the factors)
      r <- tryCatch(mg_add_tte(mg_drop_tte(m, S$col), S$col, S$drv, S$form, S$drug, S$time, S$texpr, h, h0 = sum(F$ev) / max(sum(F$t), 1e-12), tmax = max(F$t)),
                    error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      SV <- if (isTRUE(input$te_sev)) te_sev_data() else NULL
      if (isTRUE(input$te_sev)) {
        if (is.null(SV) || !nm_ok(SV$col)) { showNotification("Choose the severity column (a simple name: letters, digits, _).", type = "error"); return() }
        if (SV$bad > 0) { showNotification(sprintf("%d rows have a severity but no event: the severity must be missing where the event column is not 1.", SV$bad), type = "error", duration = 10); return() }
        if (length(SV$lev) < 2) { showNotification("The severity needs at least 2 levels on the event rows.", type = "error"); return() }
        if (SV$col %in% setdiff(c(r$obs$name, r$cmts$name, r$defs$name), mg_cat(r)$obs[mg_cat(r)$given == S$col])) {
          showNotification(paste(SV$col, "is already a name of the model: remove that response first."), type = "error"); return() }
        r$obs <- r$obs[r$obs$name != SV$col, , drop = FALSE]; if (is.data.frame(r$cat)) r$cat <- r$cat[r$cat$obs != SV$col, , drop = FALSE]
        r <- tryCatch(mg_add_tte_severity(r, SV$col, S$col, S$drv, SV$lev, eff = input$te_seveff %||% "none",
                                          time_trend = isTRUE(input$te_sevtime), link = isTRUE(input$te_sevlink)), error = function(e) conditionMessage(e))
        if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() } }
      if (try_set(r, "obs")) { te_reset_n(0L)
        showNotification(paste0(sprintf("Time-to-event response %s %s (%s statement%s). h0 starts at the crude event rate. Initial estimates: Kaplan-Meier per stratum. Estimation: Laplacian or Naive-Pooled.",
                                 S$col, if (upd) "updated" else "added", S$form, if (nzchar(h)) ", your hazard" else ", default hazard"),
                                 if (!is.null(SV)) sprintf(" Severity %s (levels %s) added as P(level | event): its logits are in the categorical response %s.", SV$col, paste(SV$lev, collapse = ", "), SV$col) else ""),
                         type = "message", duration = 12) } })

    # ---- continuous-time Markov response: the state column, one state compartment per code, start state, dropout, initial estimates
    mk_tag <- function(cd) paste0("mk_s_", mg_levtag(cd))
    observe({ D <- dat(); if (is.null(D)) { updateSelectInput(session, "mk_col", choices = character(0)); return() }
      nm <- names(D$d); ok <- vapply(nm, function(n) { y <- suppressWarnings(as.numeric(as.character(D$d[[n]]))); y <- y[is.finite(y)]
        length(y) > 0 && all(y == round(y)) && length(unique(y)) %in% 2:8 }, TRUE)
      cand <- unique(c(intersect(mg_mkv(rv$m)$obs, nm), nm[ok & grepl("state|score|sleep|resp|status", nm, ignore.case = TRUE)], nm[ok]))
      if (!length(cand)) cand <- nm
      cur <- isolate(input$mk_col); updateSelectInput(session, "mk_col", choices = cand, selected = if (!is.null(cur) && cur %in% cand) cur else cand[1]) })
    mk_data <- reactive({ D <- dat(); col <- input$mk_col; if (is.null(D) || !length(col) || !col %in% names(D$d)) return(NULL)
      mp <- bmap(); idc <- mp[["id"]] %||% "ID"; tc <- mp[["time"]] %||% "TIME"; if (!idc %in% names(D$d) || !tc %in% names(D$d)) return(NULL)
      y <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); if ("MDV" %in% names(D$d)) y[suppressWarnings(as.numeric(D$d$MDV)) %in% 1] <- NA
      d <- data.frame(id = D$d[[idc]], time = suppressWarnings(as.numeric(as.character(D$d[[tc]]))), y = y)
      d <- d[is.finite(d$y) & is.finite(d$time), , drop = FALSE]; if (!nrow(d)) NULL else d[order(d$id, d$time), , drop = FALSE] })
    mk_codes <- reactive({ d <- mk_data(); X <- mg_mkv_of(rv$m, input$mk_col %||% "")
      u <- if (is.null(d)) character(0) else format(sort(unique(d$y)), trim = TRUE); if (!is.null(X)) u <- union(X$codes, u); u })
    observe({ cd <- mk_codes(); X <- mg_mkv_of(rv$m, input$mk_col %||% ""); d <- mk_data()
      # everybody seen in the same state at time 0: that state; otherwise each subject starts in its own observed first state
      first <- if (!is.null(d)) mg_mkv_start(d$id, d$time, d$y) else cd[1]
      updateSelectInput(session, "mk_start", choices = c("Observed at the first record of each subject" = "obs", stats::setNames(cd, cd)),
                        selected = if (!is.null(X)) X$start else first)
      updateCheckboxGroupInput(session, "mk_dfrom", choices = if (is.null(X)) character(0) else setdiff(X$states, X$absorbing),
                               selected = if (is.null(X)) character(0) else setdiff(X$states, X$absorbing), inline = TRUE) })
    output$mk_states <- renderUI({ cd <- mk_codes(); if (!length(cd)) return(NULL); m <- rv$m; X <- mg_mkv_of(m, input$mk_col %||% "")
      am <- m$cmts$name[m$cmts$kind == "amount"]
      div(class = "mb-1", div(class = "small fw-bold", "State compartment of each value in the data"),
        div(class = "d-flex flex-wrap gap-2", lapply(seq_along(cd), function(i) { c0 <- cd[i]
          sel <- if (!is.null(X) && c0 %in% X$codes) X$states[match(c0, X$codes)] else { g <- paste0("S", mg_levtag(c0)); if (g %in% am) g else "" }
          div(style = "flex: 0 0 150px;", selectInput(ns(mk_tag(c0)), sprintf("value %s", c0), c("(choose)" = "", am), sel)) })),
        if (!length(am)) div(class = "small text-muted", "No amount compartment yet: click 'Create the state compartments' (or draw them in the Compartments tab).")) })
    # matrix exponential (scaling and squaring + Taylor series) for the predicted transition probabilities
    mk_expm <- function(A) { s <- max(0L, ceiling(log2(max(1, norm(A, "I")))) + 1L); B <- A / 2^s; E <- diag(nrow(A)); T <- E
      for (k in 1:14) { T <- T %*% B / k; E <- E + T }; for (i in seq_len(s)) E <- E %*% E; E }
    output$mk_info <- renderUI({ d <- mk_data()
      if (is.null(dat())) return(div(class = "alert alert-warning small py-1 px-2", "Choose the dataset first (Data tab): the states are read from it."))
      if (is.null(d)) return(div(class = "alert alert-warning small py-1 px-2", "No numeric value in this column (or id / time not mapped yet, Data tab)."))
      n <- nrow(d); o <- c(d$id[-1] == d$id[-n], FALSE); a <- d$y[o]; b <- c(d$y[-1], NA)[o]; dt <- c(diff(d$time), NA)[o]
      cd <- format(sort(unique(d$y)), trim = TRUE); N <- table(factor(format(a, trim = TRUE), cd), factor(format(b, trim = TRUE), cd))
      h <- if (length(dt)) stats::median(dt[dt > 0]) else NA
      m <- rv$m; X <- mg_mkv_of(m, input$mk_col %||% ""); pred <- NULL
      if (!is.null(X) && is.finite(h)) { f <- m$flows; fp <- mg_flow_pars(m); pv <- mg_params(m); K <- length(X$states); Q <- matrix(0, K, K); okq <- TRUE
        for (i in which(f$from %in% X$states & f$to %in% X$states)) { if (f$type[i] != "k") { okq <- FALSE; next }
          Q[match(f$from[i], X$states), match(f$to[i], X$states)] <- pv$value[match(fp[[i]][1], pv$name)] }
        if (okq && all(is.finite(Q))) { diag(Q) <- -rowSums(Q); pred <- mk_expm(Q * h); dimnames(pred) <- list(X$codes, X$codes) } }
      cell <- function(i, j) { r <- N[i, ]; p <- if (sum(r)) N[i, j] / sum(r) else NA
        pp <- if (!is.null(pred) && cd[i] %in% rownames(pred) && cd[j] %in% colnames(pred)) pred[cd[i], cd[j]] else NA
        HTML(sprintf("%d%s%s", N[i, j], if (is.finite(p)) sprintf(" <span class='text-muted'>(%.2f)</span>", p) else "",
                     if (is.finite(pp)) sprintf(" <b style='color:#3a7bd5'>%.2f</b>", pp) else "")) }
      div(class = "small py-1 px-2 alert alert-info",
          sprintf("%d records of %d subjects, values %s; typical time between two records %s. ", n, length(unique(d$id)), paste(cd, collapse = ", "), format(signif(h, 3))),
          tags$table(class = "table table-sm table-bordered mb-1 mt-1", style = "width:auto; background:white;",
            tags$tr(tags$th("from \\ to"), lapply(cd, tags$th)),
            lapply(seq_along(cd), function(i) tags$tr(tags$th(cd[i]), lapply(seq_along(cd), function(j) tags$td(cell(i, j)))))),
          "Observed transitions between consecutive records: count (proportion)",
          if (!is.null(pred)) tagList(", ", tags$b(style = "color:#3a7bd5", "blue"), sprintf(" = predicted with the current rate values over %s (initial estimates: they should be close).", format(signif(h, 3))))
          else if (!is.null(X)) " - the prediction needs first-order transitions (your own rate expressions: check after a fit)."
          else ". Add the Markov response: the initial rates come from these transitions (matrix logarithm of the observed transition matrix).") })
    observeEvent(input$mk_make, { cd <- mk_codes(); if (length(cd) < 2) { showNotification("Choose the data column with the states (at least 2 values).", type = "error"); return() }
      m <- rv$m; nmz <- paste0("S", mg_levtag(cd)); X <- mg_mkv_of(m, input$mk_col %||% "")
      if (!is.null(X)) nmz <- ifelse(cd %in% X$codes, X$states[match(cd, X$codes)], nmz)
      for (s in nmz) if (!s %in% m$cmts$name) m <- mg_add_cmt(m, s, kind = "amount")
      # a value that no record ever leaves (no transition out of it in the data, e.g. dropout) = ABSORBING: one-way flows into it only
      d <- mk_data(); ab <- character(0)
      if (!is.null(d)) { n <- nrow(d); o <- c(d$id[-1] == d$id[-n], FALSE); fr <- format(d$y[o], trim = TRUE); to <- format(c(d$y[-1], NA)[o], trim = TRUE)
        ab <- nmz[vapply(cd, function(c0) any(to == c0 & fr != c0) && !any(fr == c0 & to != c0), TRUE)] }
      for (a in setdiff(nmz, ab)) for (b in nmz) if (a != b && !any(m$flows$from == a & m$flows$to == b)) m <- mg_add_flow(m, a, b, "k")
      setm(m); showNotification(sprintf("State compartments %s with transitions both ways%s. Remove the transitions that cannot happen (Flows tab), then 'Add / update the Markov response'.",
                                        paste(nmz, collapse = ", "), if (length(ab)) sprintf("; %s is absorbing (dropout: nobody leaves it in the data, one-way flows into it)", paste(ab, collapse = ", ")) else ""),
                       type = "message", duration = 12) })
    mk_set_init <- function(m, o) { d <- mk_data(); if (is.null(d)) return(m)
      I <- tryCatch(mg_mkv_init(m, o, d), error = function(e) NULL); if (is.null(I) || !length(I$values)) return(m)
      for (p in names(I$values)) m <- mg_set_par(m, p, value = I$values[[p]], lower = 0)
      attr(m, "mk_init") <- I; m }
    observeEvent(input$mk_add, { m <- rv$m; col <- input$mk_col; cd <- mk_codes()
      if (!length(col) || !nzchar(col) || length(cd) < 2) { showNotification("Choose the data column with the states (at least 2 values).", type = "error"); return() }
      if (!nm_ok(col)) { showNotification("The state column needs a simple name (letters, digits, _) to be used in the PML.", type = "error"); return() }
      st <- vapply(cd, function(c0) input[[mk_tag(c0)]] %||% "", "")
      if (any(!nzchar(st))) { showNotification(sprintf("Choose the state compartment of value %s (or 'Create the state compartments').", paste(cd[!nzchar(st)], collapse = ", ")), type = "error", duration = 8); return() }
      if (anyDuplicated(st)) { showNotification("Each value needs its own state compartment.", type = "error"); return() }
      upd <- col %in% m$obs$name[m$obs$err == "markov"]
      if (!upd && col %in% c(m$obs$name, m$cmts$name, m$defs$name)) { showNotification(paste(col, "is already a name of the model: remove that response first."), type = "error"); return() }
      r <- tryCatch(mg_add_markov(mg_drop_markov(m, col), col, unname(st), cd, input$mk_start), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      pv <- mg_params(r); rp <- unlist(mg_flow_pars(r)[which(r$flows$from %in% st & r$flows$to %in% st)])
      for (p in intersect(rp, pv$name[pv$eta])) if (!p %in% m$pars$name) r <- mg_set_par(r, p, eta = FALSE)     # new rates: no random effect to start
      r <- mk_set_init(r, col); I <- attr(r, "mk_init"); attr(r, "mk_init") <- NULL
      if (try_set(r, "obs"))
        showNotification(HTML(sprintf("Markov response %s %s: states %s, start %s. %s Fit and simulation PML are written automatically. Estimation: Naive-Pooled (no random effect) or Laplacian.",
          col, if (upd) "updated" else "added", paste(sprintf("%s = %s", st, cd), collapse = ", "),
          if (identical(input$mk_start, "obs")) "= the state observed at the first record of each subject (the likelihood is conditional on it)" else paste("state", input$mk_start),
          if (!is.null(I)) sprintf("Initial rates (%s): %s.", I$method, paste(names(I$values), I$values, collapse = ", ")) else "")), type = "message", duration = 14) })
    # ---- KIND OF MODEL (Standard / Markov / Both): follows the model opened; a change is stored in the model (opts "kind")
    observeEvent(rv$m, { k <- mg_kind(rv$m); if (!identical(isolate(input$kind), k)) updateRadioButtons(session, "kind", selected = k) })
    observeEvent(input$kind, { m <- rv$m; k <- input$kind; if (identical(k, mg_kind(m))) return()
      if (k == "std" && mg_has_markov(m)) {
        showNotification("This model has a Markov process: remove its Markov response first (Responses tab), or keep 'Markov' / 'Both'.", type = "error", duration = 8)
        updateRadioButtons(session, "kind", selected = mg_kind(m)); return() }
      if (k == "mkv" && length(setdiff(m$cmts$name, mg_mkv_states(m))))
        showNotification("Kind 'Markov process': the compartments that are not states stay, but a Markov-only model has none ('Both' keeps a standard model next to the process).",
                         type = "warning", duration = 8)
      setm(mg_set_opt(m, "kind", k)) }, ignoreInit = TRUE)
    observe({ k <- input$kind %||% "std"; cur <- isolate(input$f_type)
      ch <- if (k == "mkv") c("Transition rate  (k x P(from))" = "k", "Your own rate expression" = "expr") else MB_FLOW_TYPES
      updateSelectInput(session, "f_type", choices = ch, selected = if (!is.null(cur) && cur %in% ch) cur else ch[1]) })
    # ---- a Markov process drawn graphically (no dataset needed) and one more state
    output$mkd_info <- renderUI({ X <- mg_mkv(rv$m); if (!nrow(X)) return(NULL)
      div(class = "small mb-1", lapply(X$obs, function(o) { P <- mg_mkv_of(rv$m, o)
        div(tags$b(style = "color:#00897b", o), ": ", paste(sprintf("%s = %s", P$states, P$codes), collapse = ", "),
            if (length(P$absorbing)) paste0(" (absorbing: ", paste(P$absorbing, collapse = ", "), ")"), "; start ", P$start) })) })
    observe({ o <- mg_mkv(rv$m)$obs; updateSelectInput(session, "mks_obs", choices = o, selected = if (isolate(input$mks_obs) %in% o) isolate(input$mks_obs) else o[1]) })
    observeEvent(input$mkd_go, { m <- rv$m; st <- mg_csv(input$mkd_states)
      cd <- mg_csv(input$mkd_codes); sta <- trimws(input$mkd_start %||% "")
      r <- tryCatch(mg_new_markov(m, trimws(input$mkd_obs %||% ""), st, if (length(cd)) cd else NULL, if (nzchar(sta)) sta else NULL, mg_csv(input$mkd_abs)),
                    error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (!identical(mg_opt(r, "kind"), input$kind)) r <- mg_set_opt(r, "kind", input$kind)
      if (try_set(r, "cmts")) { X <- mg_mkv_of(r, trimws(input$mkd_obs))
        showNotification(HTML(sprintf("Markov process <b>%s</b>: states %s; %d transitions (first-order rates, start 0.1). Remove the impossible ones in the Flows tab; map %s to its data column (Data tab).",
                                      X$obs, paste(sprintf("%s = %s", X$states, X$codes), collapse = ", "), sum(r$flows$from %in% X$states & r$flows$to %in% X$states), X$obs)),
                         type = "message", duration = 12)
        for (x in c("mkd_states", "mkd_codes", "mkd_abs", "mkd_start")) updateTextInput(session, x, value = "") } })
    observeEvent(input$mks_go, { o <- input$mks_obs %||% ""
      r <- tryCatch(mg_add_state(rv$m, o, input$mks_name, input$mks_code, isTRUE(input$mks_abs)), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (try_set(r, "cmts")) { showNotification(sprintf("State %s added to %s.", trimws(input$mks_name), o), type = "message")
        updateTextInput(session, "mks_name", value = ""); updateTextInput(session, "mks_code", value = "") } })
    observeEvent(input$mk_drop, { m <- rv$m; col <- input$mk_col %||% ""; X <- mg_mkv_of(m, col)
      if (is.null(X)) { showNotification("Add the Markov response first (then its dropout).", type = "error"); return() }
      nm <- trimws(input$mk_dname %||% ""); cdv <- trimws(input$mk_dcode %||% ""); fr <- input$mk_dfrom
      if (!nm_ok(nm)) { showNotification("The dropout state needs a simple name.", type = "error"); return() }
      if (!length(fr)) { showNotification("Tick the states from which patients drop out.", type = "error"); return() }
      if (nzchar(cdv) && !is.finite(suppressWarnings(as.numeric(cdv)))) { showNotification("The code must be a number (its value in the data).", type = "error"); return() }
      if (nzchar(cdv) && cdv %in% X$codes && X$states[match(cdv, X$codes)] != nm) { showNotification(sprintf("Code %s is already the state %s.", cdv, X$states[match(cdv, X$codes)]), type = "error"); return() }
      if (nm %in% setdiff(c(m$cmts$name, m$obs$name, m$defs$name), X$states)) { showNotification(paste(nm, "is already a name of the model."), type = "error"); return() }
      r <- tryCatch(mg_add_dropout(m, col, fr, nm, if (nzchar(cdv)) cdv else NULL), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      r <- mk_set_init(r, col); attr(r, "mk_init") <- NULL
      if (try_set(r, "obs")) showNotification(sprintf("Dropout %s (code %s): one-way flows from %s; nothing leaves %s (absorbing).", nm,
                                                      mg_mkv_of(r, col)$codes[match(nm, mg_mkv_of(r, col)$states)], paste(fr, collapse = ", "), nm), type = "message", duration = 10) })
    observeEvent(input$mk_sim, { m <- rv$m
      if (isTRUE(input$hand) || !mg_has_markov(m)) { showNotification("The simulation PML is written from the graphical model with a Markov response.", type = "warning", duration = 8); return() }
      showModal(modalDialog(title = "PML of the simulation (Markov)", size = "l", easyClose = TRUE,
        div(class = "small text-muted mb-2", HTML(paste0("The fitted model reads the observed state from the data (covariate = the same column); in a simulation the previous state is ",
            "not known in advance: <code>simulate = {...}</code> draws u = unif() and picks the state from the probabilities, and the reset (doafter) uses the ",
            "<b>drawn</b> state. Use it with the estimates of the fit (write them into the model first). Engine: <code>##SIMARGS</code> + <code>simtbl(..., obs(", mg_mkv(m)$obs[1], "), ...)</code>."))),
        tags$pre(style = "white-space: pre-wrap; font-size: 12px;", paste(mg_pml(m, sim = TRUE), collapse = "\n")), footer = modalButton("Close"))) })
    # Markov: drug effect on a transition, random effects on the rates
    mk_trans <- reactive({ m <- rv$m; X <- mg_mkv_of(m, input$mk_col %||% ""); if (is.null(X)) return(character(0))
      f <- m$flows; i <- which(f$from %in% X$states & f$to %in% X$states); stats::setNames(paste(f$from[i], f$to[i], sep = ">"), sprintf("%s -> %s", f$from[i], f$to[i])) })
    mk_rate_pars <- reactive({ m <- rv$m; X <- mg_mkv_of(m, input$mk_col %||% ""); if (is.null(X)) return(character(0)); pv <- mg_params(m)
      f <- m$flows; fp <- mg_flow_pars(m); i <- which(f$from %in% X$states & f$to %in% X$states)
      p <- unlist(lapply(i, function(j) if (f$type[j] == "k") fp[[j]][1] else intersect(mg_ids(f$expr[j]), pv$name)))
      intersect(unique(p), pv$name) })
    observe({ tr <- mk_trans(); cur <- isolate(input$mk_dtr); updateSelectInput(session, "mk_dtr", choices = tr, selected = if (!is.null(cur) && cur %in% tr) cur else tr[1])
      p <- mk_rate_pars(); pv <- mg_params(rv$m); updateCheckboxGroupInput(session, "mk_eta", choices = p, selected = intersect(p, pv$name[pv$eta]), inline = TRUE)
      dc <- unique(unname(unlist(mb_pred_choices(rv$m, "")))); cd <- isolate(input$mk_ddrv); updateSelectizeInput(session, "mk_ddrv", choices = unique(c(cd[nzchar(cd %||% "")], dc)),
        selected = if (nzchar(cd %||% "")) cd else if ("C" %in% dc) "C" else dc[1], options = list(create = TRUE)) })
    observeEvent(input$mk_dtr, { tr <- strsplit(input$mk_dtr %||% "", ">")[[1]]; if (length(tr) != 2) return()
      D0 <- mg_mkv_drug_of(rv$m, tr[1], tr[2]); if (D0$form %in% setdiff(MG_MKV_DRUG, "none")) updateSelectInput(session, "mk_dform", selected = D0$form)   # a plain rate: keep the choice
      if (D0$form != "none") updateSelectizeInput(session, "mk_ddrv", selected = D0$drv) })
    observeEvent(input$mk_dgo, { tr <- strsplit(input$mk_dtr %||% "", ">")[[1]]
      if (length(tr) != 2) { showNotification("Add the Markov response first, then choose a transition.", type = "error"); return() }
      drv <- trimws(input$mk_ddrv %||% ""); fm <- input$mk_dform %||% "emax"
      if (fm != "none" && (!nzchar(drv) || inherits(tryCatch(parse(text = drv), error = function(e) e), "error"))) { showNotification("X needs a name or a valid expression (e.g. C).", type = "error"); return() }
      # EC50 / IC50 start: the median of the observed values of the response predicted by X (e.g. CObs = C), else 1
      x0 <- NULL; m <- rv$m; D <- dat(); mp <- bmap(); k <- which(m$obs$pred == drv & !m$obs$err %in% c("cat", "count", "tte", "markov"))
      if (length(k) && !is.null(D) && !is.na(mp[m$obs$name[k[1]]])) { y <- suppressWarnings(as.numeric(as.character(D$d[[mp[[m$obs$name[k[1]]]]]]))); y <- y[is.finite(y) & y > 0]; if (length(y)) x0 <- stats::median(y) }
      r <- tryCatch(mg_mkv_drug(m, tr[1], tr[2], drv, fm, init = x0), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (try_set(r, "obs")) showNotification(HTML(if (fm == "none") sprintf("%s -> %s: plain first-order rate again.", tr[1], tr[2])
        else sprintf("%s -> %s: rate = <code>%s</code>. Starting values: Parameters tab%s.", tr[1], tr[2], r$flows$expr[r$flows$from == tr[1] & r$flows$to == tr[2]],
                     if (!is.null(x0)) sprintf(" (EC50 / IC50 = median observed %s, %s)", m$obs$name[k[1]], signif(x0, 2)) else "")), type = "message", duration = 12) })
    observeEvent(input$mk_etago, { p <- mk_rate_pars(); if (!length(p)) { showNotification("Add the Markov response first.", type = "error"); return() }
      m <- rv$m; on <- input$mk_eta %||% character(0)
      for (n in p) m <- mg_set_par(m, n, eta = n %in% on)
      if (try_set(m, "obs")) showNotification(if (length(on)) sprintf("Random effect on %s (initial omega^2 0.1, Parameters tab). Estimation: Laplacian.", paste(on, collapse = ", "))
                                              else "No random effect on the rates (Naive-Pooled if the model has no other random effect).", type = "message", duration = 8) })
    # ---- ITEM RESPONSE THEORY: items (categorical columns) + one or several disease progressions D1 ... DK ----
    irt_cands <- reactive({ D <- dat(); if (is.null(D)) return(character(0)); d <- D$d; mp <- bmap()
      used <- unique(c(mp[c("id", "time", "MDV", "ADDL", "II", "SS", "RESET")], mp[names(mp) %in% rv$m$doses$cmt])); nm <- setdiff(names(d), used)
      ok <- vapply(nm, function(n) { v <- suppressWarnings(as.numeric(as.character(d[[n]]))); v <- v[is.finite(v)]
        length(v) > 0 && all(v == round(v)) && length(unique(v)) >= 2 && length(unique(v)) <= 11 }, TRUE)
      nm <- nm[ok]; tot <- irt_totals(d, nm); nm <- setdiff(nm, tot)
      c(nm[grepl("item|^q[0-9]|score", nm, ignore.case = TRUE) & !grepl("total", nm, ignore.case = TRUE)], nm[!(grepl("item|^q[0-9]|score", nm, ignore.case = TRUE) & !grepl("total", nm, ignore.case = TRUE))], tot) })
    # columns that are the SUM of other candidate columns (a total or a subscore such as MOTOR = M1 + M2 + M3): not items
    irt_totals <- function(d, nm) { if (length(nm) < 3) return(character(0))
      v <- lapply(stats::setNames(nm, nm), function(n) suppressWarnings(as.numeric(as.character(d[[n]]))))
      ok <- Reduce(`&`, lapply(v, is.finite)); if (sum(ok) < 2) return(character(0)); v <- lapply(v, `[`, ok)
      nm[vapply(nm, function(n) { o <- setdiff(nm, n); o <- o[vapply(o, function(z) all(v[[z]] <= v[[n]]) && any(v[[z]] > 0), NA)]
        length(o) >= 2 && isTRUE(all(Reduce(`+`, v[o]) == v[[n]])) }, NA)] }
    irt_total_cols <- reactive({ D <- dat(); if (is.null(D)) return(character(0)); cd <- irt_cands(); d <- D$d
      intersect(cd, irt_totals(d, cd)) })
    observe({ cd <- irt_cands(); X <- mg_irt(rv$m); cur <- isolate(input$irt_items)
      sel <- if (nrow(X)) mg_irt_items(rv$m) else intersect(cur, cd)
      if (!length(sel)) sel <- cd[grepl("item|^q[0-9]", cd, ignore.case = TRUE)]       # a new dataset: the item-like columns
      updateSelectizeInput(session, "irt_items", choices = cd, selected = sel)
      dc <- unique(unname(unlist(mb_pred_choices(rv$m, "")))); cdv <- isolate(input$irt_drv)
      updateSelectizeInput(session, "irt_drv", choices = dc, selected = if (nrow(X) && nzchar(X$drv[1])) X$drv[1] else if (length(cdv) && nzchar(cdv)) cdv else if ("C" %in% dc) "C" else dc[1])
      if (nrow(X)) { updateSelectInput(session, "irt_time", selected = X$time[1]); updateSelectInput(session, "irt_drug", selected = X$drug[1])
        if (nzchar(X$texpr[1])) updateTextInput(session, "irt_texpr", value = X$texpr[1])
        updateNumericInput(session, "irt_nd", value = nrow(X)) } })
    irt_levels <- function(items) { d <- dat()$d
      lapply(items, function(o) { v <- suppressWarnings(as.numeric(as.character(d[[o]]))); sort(unique(v[is.finite(v)])) }) }
    irt_K <- reactive({ k <- suppressWarnings(as.integer(input$irt_nd %||% 1)); if (is.na(k) || k < 1L) 1L else min(k, MG_IRT_MAXD) })
    # the number of items (read from the data) and of functions
    output$irt_count <- renderUI({ it <- input$irt_items; cd <- irt_cands(); K <- irt_K()
      if (is.null(dat())) return(NULL)
      tc <- irt_total_cols()
      div(class = "small mb-1", HTML(sprintf("<b>%d item(s)</b> chosen (%d column(s) of the data look like items%s). %s", length(it), length(cd) - length(tc),
        if (length(tc)) sprintf("; %s = sums of other columns (totals), not items", paste(tc, collapse = ", ")) else "",
        if (K == 1L) "One disease progression D for all the items: no mapping needed."
        else if (K > length(it)) sprintf("<span class='text-danger'>%d functions for %d items: each function needs at least one item.</span>", K, length(it))
        else sprintf("%d disease progressions D1 ... D%d: choose the form of each, then map each item below.", K, K)))) })
    # functions D2 ... DK (D1 uses the controls above) and the mapping item -> function
    output$irt_more <- renderUI({ K <- irt_K(); if (K < 2L) return(NULL); it <- input$irt_items; X <- isolate(mg_irt(rv$m))
      w <- function(px, x) div(style = sprintf("flex: 1 1 %dpx; min-width: %dpx;", px, min(px, 120)), x)    # (as in the UI)
      row <- function(...) div(class = "d-flex gap-2 align-items-end flex-wrap", ...)
      dc <- unique(unname(unlist(mb_pred_choices(rv$m, "")))); Dn <- mg_irt_dnames(K)
      fun_ui <- lapply(2:K, function(k) { cur <- if (nrow(X) >= k) X[k, ] else NULL
        val <- function(id, col, d) { v <- isolate(input[[id]]); if (!is.null(v)) v else if (!is.null(cur)) cur[[col]] else d }
        tagList(div(class = "fw-bold small mt-2", Dn[k]),
          row(w(300, selectInput(ns(paste0("irt_time_", k)), "Disease progression in time", MG_IRT_TIME, selected = val(paste0("irt_time_", k), "time", "linear"))),
              w(300, selectInput(ns(paste0("irt_drug_", k)), sprintf("Drug effect on %s", Dn[k]), MG_IRT_DRUG, selected = val(paste0("irt_drug_", k), "drug", "none")))),
          conditionalPanel(sprintf("input['%s'] == 'expr'", ns(paste0("irt_time_", k))),
            row(w(330, textInput(ns(paste0("irt_texpr_", k)), sprintf("Your time term (added to %sint)", Dn[k]), val(paste0("irt_texpr_", k), "texpr", ""), placeholder = sprintf("e.g. %sslope*t + %sq*t^2", Dn[k], Dn[k]))))),
          conditionalPanel(sprintf("input['%s'] != 'none'", ns(paste0("irt_drug_", k))),
            row(w(200, selectizeInput(ns(paste0("irt_drv_", k)), "X = what drives it", dc, selected = val(paste0("irt_drv_", k), "drv", if ("C" %in% dc) "C" else dc[1]), options = list(create = TRUE)))))) })
      # mapping: the current model's map, else the items split in order into K groups
      cur_map <- vapply(it, function(o) { k <- which(vapply(seq_len(nrow(X)), function(j) o %in% mg_csv(X$items[j]), NA)); if (length(k) && k[1] <= K) k[1] else NA_integer_ }, 1L)
      dflt <- if (length(it)) pmin(K, ceiling(seq_along(it) * K / length(it))) else integer(0)
      map_ui <- if (length(it)) lapply(seq_along(it), function(j) { id <- paste0("irt_map_", j); v <- isolate(input[[id]])
        sel <- if (!is.null(v) && v %in% Dn) v else if (!is.na(cur_map[j])) Dn[cur_map[j]] else Dn[dflt[j]]
        w(170, selectInput(ns(id), it[j], Dn, selected = sel)) }) else list(div(class = "small text-muted", "Choose the item columns first."))
      tagList(fun_ui, div(class = "fw-bold small mt-2", "Map each item to its disease progression"), do.call(row, map_ui)) })
    # the K functions and the map from the controls
    irt_funs <- function() { K <- irt_K()
      f1 <- list(time = input$irt_time %||% "linear", drug = input$irt_drug %||% "none", drv = input$irt_drv %||% "C", texpr = input$irt_texpr %||% "")
      c(list(f1), if (K > 1L) lapply(2:K, function(k) list(time = input[[paste0("irt_time_", k)]] %||% "linear", drug = input[[paste0("irt_drug_", k)]] %||% "none",
                                                        drv = input[[paste0("irt_drv_", k)]] %||% "C", texpr = input[[paste0("irt_texpr_", k)]] %||% ""))) }
    irt_map <- function(it) { K <- irt_K(); if (K < 2L) return(rep(1L, length(it))); Dn <- mg_irt_dnames(K)
      vapply(seq_along(it), function(j) { v <- input[[paste0("irt_map_", j)]]; k <- match(v, Dn); if (is.na(k)) NA_integer_ else k }, 1L) }
    output$irt_info <- renderUI({ D <- dat(); it <- input$irt_items; X <- mg_irt(rv$m)
      cur <- if (nrow(X)) div(class = "small mb-1", HTML(paste0("Current IRT model: ", paste(vapply(seq_len(nrow(X)), function(k) sprintf("<code>%s = %s</code> (items %s)", X$D[k],
               htmltools::htmlEscape(rv$m$defs$expr[rv$m$defs$name == X$D[k]][1] %||% ""), paste(intersect(mg_csv(X$items[k]), mg_irt_items(rv$m)), collapse = ", ")), ""), collapse = "; "), ".")))
      if (is.null(D) || !length(it)) return(tagList(cur, div(class = "small text-muted", "Choose the dataset (Data tab) and the item columns.")))
      lv <- irt_levels(it); d <- D$d
      tagList(cur, div(class = "small", tags$b("Items: "), HTML(paste(vapply(seq_along(it), function(k) { v <- suppressWarnings(as.numeric(as.character(d[[it[k]]])))
        tb <- table(factor(v, lv[[k]])); sprintf("%s: %d levels (%s)", it[k], length(lv[[k]]), paste(sprintf("%s: %d", names(tb), as.integer(tb)), collapse = ", ")) }, ""), collapse = "<br>")))) })
    irt_ec50 <- function(m, drv) { mp <- bmap(); d <- dat()$d; k <- which(m$obs$pred == drv & !m$obs$err %in% c("cat", "count", "tte", "markov"))
      for (i in k) { col <- mp[m$obs$name[i]]; if (!is.na(col) && col %in% names(d)) { y <- suppressWarnings(as.numeric(as.character(d[[col]]))); y <- y[is.finite(y) & y > 0]
        if (length(y)) return(stats::median(y)) } }; 1 }
    observeEvent(input$irt_make, { it <- input$irt_items
      if (is.null(dat())) { showNotification("Choose the dataset first (Data tab).", type = "warning"); return() }
      if (!length(it)) { showNotification("Choose the item columns.", type = "warning"); return() }
      m <- rv$m; fs <- irt_funs(); K <- length(fs); mp <- irt_map(it)
      if (anyNA(mp)) { showNotification("Map every item to a disease progression (D1, D2 ...).", type = "warning"); return() }
      for (k in seq_len(K)) fs[[k]]$ec50 <- if (fs[[k]]$drug != "none") irt_ec50(m, fs[[k]]$drv) else 1
      r <- tryCatch(mg_add_irt(m, it, irt_levels(it), funs = fs, map = mp), error = function(e) conditionMessage(e))
      if (is.character(r)) { showNotification(r, type = "error", duration = 10); return() }
      X <- mg_irt(r); P <- vapply(X$D, function(Dk) paste(mg_irt_pn(Dk)[c("int", "slope")], collapse = " / "), "")
      desc <- paste(vapply(seq_len(nrow(X)), function(k) sprintf("<code>%s = %s</code> (%s)", X$D[k], r$defs$expr[r$defs$name == X$D[k]], gsub(",", ", ", X$items[k])), ""), collapse = "<br>")
      if (try_set(r, "obs")) showNotification(HTML(sprintf(paste0("IRT model: %d items, %d disease progression(s):<br>%s<br>%s frozen at 0 / 0.1, &omega;&sup2; 0.3 on each D; ",
        "items a = 0, b = 1, shifts 0.2. <b>Next</b>: Parameters tab, choose the strata (Data tab: e.g. the dose group), 'B. Fit the logits' = initial estimates of each item, ",
        "write them into the model, then Run (Laplacian)."), length(it), K, desc, paste(P, collapse = ", "))), type = "message", duration = 25) })
    observeEvent(input$irt_setd, { m <- rv$m; if (!mg_has_irt(m)) { showNotification("Build the IRT model first.", type = "warning"); return() }
      fs <- irt_funs(); X <- mg_irt(m)
      if (length(fs) != nrow(X)) { showNotification(sprintf("The model has %d disease progression(s), not %d: to change their number or the mapping, Build / rebuild the IRT model.", nrow(X), length(fs)), type = "warning", duration = 10); return() }
      r <- m
      for (k in seq_len(nrow(X))) { f <- fs[[k]]
        r <- tryCatch(mg_irt_set_d(r, time = f$time, drug = f$drug, drv = f$drv, texpr = f$texpr, ec50 = if (f$drug != "none") irt_ec50(r, f$drv) else 1, k = k), error = function(e) conditionMessage(e))
        if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() } }
      if (try_set(r, "obs")) showNotification(HTML(paste0("Disease progression(s), items kept:<br>", paste(vapply(X$D, function(Dk) sprintf("<code>%s = %s</code>", Dk, r$defs$expr[r$defs$name == Dk]), ""), collapse = "<br>"))), type = "message", duration = 10) })
    observeEvent(input$irt_drop, { m <- rv$m; if (!mg_has_irt(m)) return()
      if (try_set(mg_drop_irt(m), "obs")) showNotification("IRT model removed (items and disease progressions).", type = "message") })
    # Markov VPC: the simulation PML run by the engine on the design of the data, nrep replicates
    mk_vpc_res <- reactiveVal(NULL)
    observeEvent(input$mk_vpc, { m <- rv$m; D <- dat(); mp <- bmap(); o <- input$mk_col %||% ""; X <- mg_mkv_of(m, o)
      if (isTRUE(input$hand) || is.null(X)) { showNotification("Add the Markov response first (graphical model).", type = "warning"); return() }
      if (is.null(D)) { showNotification("Choose the dataset first (Data tab).", type = "warning"); return() }
      if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) { showNotification("Certara.RsNLME is not installed.", type = "error"); return() }
      ck <- mg_check(m)$errors; if (length(ck)) { showNotification(paste("Fix the model first:", ck[1]), type = "error", duration = 8); return() }
      df <- D$path
      if (D$conv) { df <- file.path(tempdir(), paste0(sub("\\.csv$", "", basename(D$path)), "_rsnlme.csv")); utils::write.csv(D$d, df, row.names = FALSE, na = ".", quote = FALSE) }
      nr <- max(10L, min(1000L, as.integer(input$mk_nrep %||% 100)))
      wroot <- file.path(Sys.getenv("TEMP", tempdir()), sprintf("mbmkv_%d", Sys.getpid()))
      S <- withProgress(message = sprintf("NLME engine: %d simulated replicates with the simulation PML (about 20 s) ...", nr), value = 0.5,
                        tryCatch(mg_mkv_sim_run(m, o, normalizePath(df, winslash = "/"), map_block(mp)[1], wroot, nrep = nr), error = function(e) e))
      if (inherits(S, "error")) { showNotification(conditionMessage(S), type = "error", duration = 15); return() }
      d <- mk_data(); ab <- suppressWarnings(as.numeric(X$codes[match(X$absorbing, X$states)]))
      d2 <- mg_mkv_extend(d, "id", "time", "y", ab)
      V <- mg_mkv_vpc_sum(d2, S, X$codes); V$states <- stats::setNames(X$states, X$codes); V$nrep <- nr; V$dir <- attr(S, "dir"); V$o <- o
      mk_vpc_res(V); mk_vpc_modal() })
    mk_vpc_modal <- function() showModal(modalDialog(title = "Markov VPC: proportion of subjects in each state", size = "xl", easyClose = TRUE,
      plotOutput(ns("mk_vpc_plot"), height = "auto"), uiOutput(ns("mk_vpc_tr")), footer = modalButton("Close")))
    output$mk_vpc_plot <- renderPlot({ V <- mk_vpc_res(); req(V); P <- V$prop
      P$lab <- factor(sprintf("%s = %s", V$states[as.character(P$state)], P$state), sprintf("%s = %s", V$states, names(V$states)))
      ggplot2::ggplot(P, ggplot2::aes(t)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#3a7bd5", alpha = 0.25) +
        ggplot2::geom_line(ggplot2::aes(y = md), colour = "#3a7bd5", linewidth = 0.8) +
        ggplot2::geom_line(ggplot2::aes(y = obs), colour = "black", linewidth = 0.7) + ggplot2::geom_point(ggplot2::aes(y = obs), size = 1.6) +
        ggplot2::facet_wrap(~lab, nrow = 1) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 12) +
        ggplot2::labs(x = "Time", y = "Proportion of subjects in the state", title = sprintf("Markov VPC of %s - %d replicates (simulation PML)", V$o, V$nrep),
                      subtitle = "black = observed; blue = simulated median and 5-95 % of the replicates; after an absorbing state (dropout) the subject stays in it") },
      height = function() 330)
    output$mk_vpc_tr <- renderUI({ V <- mk_vpc_res(); req(V); cd <- colnames(V$tobs)
      po <- prop.table(V$tobs, 1); ps <- prop.table(V$tsim, 1)
      tagList(tags$table(class = "table table-sm table-bordered mt-2", style = "width:auto;",
        tags$tr(tags$th("from \\ to"), lapply(cd, function(c0) tags$th(sprintf("%s = %s", V$states[c0], c0)))),
        lapply(cd, function(a) tags$tr(tags$th(sprintf("%s = %s", V$states[a], a)), lapply(cd, function(b)
          tags$td(HTML(sprintf("%s <b style='color:#3a7bd5'>%s</b>", if (is.finite(po[a, b])) sprintf("%.3f", po[a, b]) else "-",
                               if (is.finite(ps[a, b])) sprintf("%.3f", ps[a, b]) else "-"))))))),
        div(class = "small text-muted", "Transition proportions between consecutive records: observed (black) vs simulated (blue). Files: ", tags$code(V$dir))) })
    # ---- rows: edit / remove
    clear_form <- function(what) { rv$ed[[what]] <- NULL
      switch(what,
        cmts = { updateTextInput(session, "c_name", value = ""); updateTextInput(session, "c_vol", value = ""); updateTextInput(session, "c_conc", value = "")
                 updateTextInput(session, "c_init", value = "") },
        flows = { updateTextInput(session, "f_par", value = ""); updateTextInput(session, "f_expr", value = ""); updateTextInput(session, "f_fac", value = "") },
        doses = { updateTextInput(session, "d_lag", value = ""); updateTextInput(session, "d_bio", value = ""); updateTextInput(session, "d_col", value = "")
                  updateTextInput(session, "d_dur", value = "")
                  updateCheckboxInput(session, "d_inf", value = FALSE); updateCheckboxInput(session, "d_clock", value = FALSE)
                  updateTextAreaInput(session, "d_before", value = ""); updateTextAreaInput(session, "d_after", value = "") },
        obs = { updateTextInput(session, "o_name", value = ""); updateSelectInput(session, "o_bql", selected = ""); updateCheckboxInput(session, "o_powest", value = FALSE)
                updateTextAreaInput(session, "o_before", value = ""); updateTextAreaInput(session, "o_after", value = "") },
        defs = { updateTextInput(session, "v_name", value = ""); updateTextInput(session, "v_expr", value = "") },
        tabs = { tb_cleared(TRUE); updateTextInput(session, "tb_file", value = ""); updateTextInput(session, "tb_times", value = "")
                 for (id in c("tb_dose", "tb_obs", "tb_covr")) updateSelectInput(session, id, selected = character(0))
                 updateSelectizeInput(session, "tb_vars", selected = character(0)); updateCheckboxGroupInput(session, "tb_spec", selected = character(0))
                 updateCheckboxInput(session, "tb_keep", value = FALSE) },
        covs = NULL, covrel = updateTextInput(session, "cr_expr", value = ""), trans = updateTextInput(session, "tr_sfx", value = ""), NULL) }
    BTN <- c(c_add = "cmts", f_add = "flows", d_add = "doses", o_add = "obs", v_add = "defs", cv_add = "covs", cr_add = "covrel", tb_add = "tabs")
    for (b in names(BTN)) local({ bb <- b; observeEvent(input[[paste0(bb, "_new")]], clear_form(BTN[[bb]])) })
    mode_txt <- function(what, lab) renderText(if (is.null(rv$ed[[what]])) paste("New", lab) else sprintf("Editing %s %d (then Update)", lab, rv$ed[[what]]))
    output$c_mode <- mode_txt("cmts", "compartment"); output$f_mode <- mode_txt("flows", "flow"); output$d_mode <- mode_txt("doses", "dose point")
    output$o_mode <- mode_txt("obs", "response"); output$v_mode <- mode_txt("defs", "variable")
    output$cv_mode <- mode_txt("covs", "covariate"); output$cr_mode <- mode_txt("covrel", "relationship")
    observe({ for (b in names(BTN)) updateActionButton(session, b, label = if (is.null(rv$ed[[BTN[[b]]]])) "Add" else "Update") })
    edit_row <- function(what, i) { m <- rv$m; rv$ed[[what]] <- i
      switch(what,
        cmts = { r <- m$cmts[i, ]; updateTextInput(session, "c_name", value = r$name); updateSelectInput(session, "c_kind", selected = r$kind)
                 updateTextInput(session, "c_vol", value = r$vol); updateTextInput(session, "c_conc", value = r$conc); updateTextInput(session, "c_init", value = r$init) },
        flows = { r <- m$flows[i, ]; updateSelectInput(session, "f_from", selected = if (nzchar(r$from)) r$from else "__in__")
                  updateSelectInput(session, "f_to", selected = r$to); updateSelectInput(session, "f_type", selected = r$type)
                  updateTextInput(session, "f_par", value = r$par); updateTextInput(session, "f_expr", value = r$expr); updateTextInput(session, "f_fac", value = r$factor) },
        doses = { r <- m$doses[i, ]; updateSelectInput(session, "d_cmt", selected = r$cmt); updateTextInput(session, "d_col", value = if (r$col == r$cmt) "" else r$col)
                  updateCheckboxInput(session, "d_inf", value = isTRUE(r$inf)); updateTextInput(session, "d_lag", value = r$lag)
                  updateTextInput(session, "d_bio", value = r$bio); updateCheckboxInput(session, "d_clock", value = isTRUE(r$clock))
                  updateTextInput(session, "d_dur", value = r$dur %||% "")
                  updateTextAreaInput(session, "d_before", value = gsub("; ", "\n", mg_act_of(m, "dose", r$cmt, "before")))
                  updateTextAreaInput(session, "d_after", value = gsub("; ", "\n", mg_act_of(m, "dose", r$cmt, "after"))) },
        obs = { r <- m$obs[i, ]
                if (r$err == "count") { C <- mg_cnt(m); k <- match(r$name, C$obs); rv$ed$obs <- NULL     # count: its own form (Add / update)
                  updateRadioButtons(session, "o_type", selected = "count"); updateSelectInput(session, "cn_col", selected = r$name)
                  if (!is.na(k)) { updateSelectInput(session, "cn_dist", selected = C$dist[k]); updateRadioButtons(session, "cn_form", selected = C$form[k]); updateRadioButtons(session, "cn_rs", selected = if (identical(C$reset[k], "no")) "no" else "yes")
                    updateSelectInput(session, "cn_drug", selected = C$drug[k]); updateSelectInput(session, "cn_time", selected = C$time[k])
                    updateTextInput(session, "cn_texpr", value = C$texpr[k])
                    if (r$pred != "0") updateSelectizeInput(session, "cn_drv", choices = unique(c(r$pred, mb_pred_choices(m, r$pred))), selected = r$pred, options = list(create = TRUE)) }
                  cn_reset_n(0L); return(updateTabsetPanel(session, "tabs", "obs")) }
                if (r$err == "tte") { T <- mg_tte(m); k <- match(r$name, T$obs); rv$ed$obs <- NULL     # time to event: its own form
                  updateRadioButtons(session, "o_type", selected = "tte"); updateSelectInput(session, "te_col", selected = r$name)
                  if (!is.na(k)) { updateRadioButtons(session, "te_form", selected = T$form[k]); updateSelectInput(session, "te_drug", selected = T$drug[k])
                    updateSelectInput(session, "te_time", selected = T$time[k]); updateTextInput(session, "te_texpr", value = T$texpr[k])
                    if (r$pred != "0") updateSelectizeInput(session, "te_drv", choices = unique(c(r$pred, mb_pred_choices(m, r$pred))), selected = r$pred, options = list(create = TRUE)) }
                  te_reset_n(0L); return(updateTabsetPanel(session, "tabs", "obs")) }
                if (r$err == "markov") { rv$ed$obs <- NULL; updateRadioButtons(session, "o_type", selected = "markov"); updateSelectInput(session, "mk_col", selected = r$name)
                  return(updateTabsetPanel(session, "tabs", "obs")) }
                if (r$err == "cat") { rv$ed$obs <- NULL; updateRadioButtons(session, "o_type", selected = "cat"); updateSelectInput(session, "oc_col", selected = r$name)
                  CT <- mg_cat(m); k <- match(r$name, CT$obs); if (!is.na(k)) updateRadioButtons(session, "oc_form", selected = CT$form[k])
                  return(updateTabsetPanel(session, "tabs", "obs")) }
                updateRadioButtons(session, "o_type", selected = "cont"); updateTextInput(session, "o_name", value = r$name)
                updateSelectizeInput(session, "o_pred", choices = mb_pred_choices(m, r$pred), selected = r$pred,
                                     options = list(create = TRUE))
                updateSelectInput(session, "o_err", selected = r$err); updateNumericInput(session, "o_sd", value = r$sd); updateNumericInput(session, "o_psd", value = r$psd)
                op <- mg_oopt_of(m, r$name); pv <- suppressWarnings(as.numeric(op$pow))
                if (is.finite(pv)) updateNumericInput(session, "o_pow", value = pv); updateCheckboxInput(session, "o_powest", value = identical(op$powest, "yes"))
                updateSelectInput(session, "o_bql", selected = if (identical(op$bql, "flag")) "flag" else if (nzchar(op$bql)) "fixed" else "")
                if (nzchar(op$bql) && op$bql != "flag") updateNumericInput(session, "o_lloq", value = as.numeric(op$bql))
                updateTextAreaInput(session, "o_before", value = gsub("; ", "\n", mg_act_of(m, "obs", r$name, "before")))
                updateTextAreaInput(session, "o_after", value = gsub("; ", "\n", mg_act_of(m, "obs", r$name, "after"))) },
        defs = { r <- m$defs[i, ]; updateTextInput(session, "v_name", value = r$name); updateTextInput(session, "v_expr", value = r$expr) },
        tabs = { r <- mg_tabs(m)[i, ]; updateTextInput(session, "tb_file", value = r$file); updateTextInput(session, "tb_times", value = r$times)
                 updateSelectInput(session, "tb_dose", selected = mg_csv(r$dose)); updateSelectInput(session, "tb_obs", selected = mg_csv(r$obs))
                 updateSelectInput(session, "tb_covr", selected = mg_csv(r$covr))
                 updateSelectizeInput(session, "tb_vars", choices = unique(c(mg_csv(r$vars), mg_tab_vars(m))), selected = mg_csv(r$vars), options = list(create = TRUE))
                 updateCheckboxGroupInput(session, "tb_spec", selected = mg_csv(r$spec)); updateCheckboxInput(session, "tb_keep", value = identical(r$keep, "yes")) },
        covs = { r <- m$covs[i, ]; cv_guess_off(!identical(r$name, input$cv_name))   # same name selected: no change event would clear it
                 updateSelectizeInput(session, "cv_name", choices = unique(c(r$name, cv_cols())), selected = r$name, options = list(create = TRUE))
                 updateSelectInput(session, "cv_type", selected = r$type); updateTextInput(session, "cv_center", value = r$center)
                 updateTextInput(session, "cv_levels", value = r$levels); updateTextInput(session, "cv_ref", value = r$ref) },
        covrel = { r <- m$covrel[i, ]; updateSelectInput(session, "cr_par", selected = r$par); updateSelectInput(session, "cr_cov", selected = r$cov)
                   cr_form_sel(r$form); updateTextInput(session, "cr_expr", value = r$expr); updateNumericInput(session, "cr_init", value = r$init) })
      updateTabsetPanel(session, "tabs", if (what == "covrel") "covs" else what) }
    del_cmt <- function(m, n) { cr <- m$cmts[m$cmts$name == n, ]
      m$cmts <- m$cmts[m$cmts$name != n, , drop = FALSE]; m$flows <- m$flows[m$flows$from != n & m$flows$to != n, , drop = FALSE]
      m$doses <- m$doses[m$doses$cmt != n, , drop = FALSE]
      tr <- mg_trans(m); if (nrow(tr)) m$trans <- tr[tr$cmt != n, , drop = FALSE]          # its transit statement goes too
      dl <- mg_dly(m); if (nrow(dl)) for (i in rev(which(dl$cmt == n))) m <- mb_del_dly(m, i)   # its distributed delay too
      ids <- c(n, if (nzchar(cr$conc)) cr$conc)
      gone <- vapply(m$obs$pred, function(p) any(mg_ids(p) %in% ids), TRUE)
      if (any(gone)) { showNotification(paste("Removed the response(s) using", n, ":", paste(m$obs$name[gone], collapse = ", ")), type = "warning")
        m$obs <- m$obs[!gone, , drop = FALSE] }
      m }
    observeEvent(input$rowact, { a <- input$rowact; what <- a$what; i <- as.integer(a$i); m <- rv$m
      if (what == "trans") { tr <- mg_trans(m); if (i > nrow(tr)) return()
        if (identical(a$act, "edit")) { showNotification("To change a transit statement: remove it (x) and add it again with the new settings.", type = "message"); return() }
        m <- mb_del_trans(m, i); setm(m); return() }
      if (what == "dly") { dl <- mg_dly(m); if (i > nrow(dl)) return()
        if (identical(a$act, "edit")) { showNotification("To change a distributed delay: remove it (x) and add it again with the new settings.", type = "message"); return() }
        m <- mb_del_dly(m, i); setm(m); return() }
      if (i > nrow(m[[what]])) return()
      if (identical(a$act, "edit")) return(edit_row(what, i))
      if (what == "covs") m$covrel <- m$covrel[m$covrel$cov != m$covs$name[i], , drop = FALSE]      # its relationships go too
      m <- if (what == "cmts") del_cmt(m, m$cmts$name[i]) else { m[[what]] <- m[[what]][-i, , drop = FALSE]; m }
      rownames(m[[what]]) <- NULL; rv$ed[[what]] <- NULL; setm(m) })

    # apply a change only if it adds no error
    try_set <- function(m2, what) { e0 <- mg_check(rv$m)$errors; e1 <- tryCatch(mg_check(m2)$errors, error = function(e) conditionMessage(e))
      new <- setdiff(e1, c(e0, "no dose point", "no response (observation)"))
      if (length(new)) { showNotification(paste("Not applied:", new[1]), type = "error", duration = 8); return(FALSE) }
      setm(m2); clear_form(what); TRUE }
    put_row <- function(m, what, row) { i <- rv$ed[[what]]
      if (is.null(i)) m[[what]] <- rbind(m[[what]], row) else m[[what]][i, ] <- row; rownames(m[[what]]) <- NULL; m }
    nm_ok <- function(x) grepl("^[A-Za-z_][A-Za-z0-9_]*$", x)

    observeEvent(input$c_add, { m <- rv$m; n <- trimws(input$c_name); kind <- input$c_kind
      if (!nm_ok(n)) { showNotification("Give a valid name (letters, digits, _), e.g. A2, M1, Ce.", type = "error"); return() }
      i <- rv$ed$cmts; old <- if (!is.null(i)) m$cmts[i, ] else NULL
      if (n %in% m$cmts$name[-(i %||% 0)]) { showNotification(paste(n, "already exists."), type = "error"); return() }
      tmp <- mg_add_cmt(mg_empty(), n, kind)$cmts
      vol <- if (kind == "volume") (if (nzchar(trimws(input$c_vol))) trimws(input$c_vol) else tmp$vol) else ""
      conc <- if (kind == "volume") (if (nzchar(trimws(input$c_conc))) trimws(input$c_conc) else tmp$conc) else ""
      row <- mg_df(name = n, kind = kind, vol = vol, conc = conc, init = trimws(input$c_init))
      if (!is.null(old)) {          # rename everywhere
        if (old$name != n) { f <- m$flows; f$from[f$from == old$name] <- n; f$to[f$to == old$name] <- n; m$flows <- f
          m$doses$col[m$doses$col == old$name] <- n; m$doses$cmt[m$doses$cmt == old$name] <- n
          tr <- mg_trans(m); if (nrow(tr)) { tr$cmt[tr$cmt == old$name] <- n; m$trans <- tr }
      dl <- mg_dly(m); if (nrow(dl)) { dl$cmt[dl$cmt == old$name] <- n; m$dly <- dl } }
        for (pr in list(c(old$name, n), c(old$conc, conc), c(old$vol, vol))) if (nzchar(pr[1]) && nzchar(pr[2]) && pr[1] != pr[2]) {
          m$obs$pred <- mb_word(m$obs$pred, pr[1], pr[2]); m$defs$expr <- mb_word(m$defs$expr, pr[1], pr[2]); m$flows$expr <- mb_word(m$flows$expr, pr[1], pr[2])
          m$doses$lag <- mb_word(m$doses$lag, pr[1], pr[2]); m$doses$bio <- mb_word(m$doses$bio, pr[1], pr[2]); m$cmts$init <- mb_word(m$cmts$init, pr[1], pr[2]) } }
      try_set(put_row(m, "cmts", row), "cmts") })
    observeEvent(input$f_add, { m <- rv$m; fr <- input$f_from; if (identical(fr, "__in__")) fr <- ""
      ty <- input$f_type
      row <- mg_df(from = fr, to = input$f_to, type = if (!nzchar(fr)) "expr" else ty, par = if (ty == "expr") "" else trimws(input$f_par),
                   expr = if (ty == "expr" || !nzchar(fr)) trimws(input$f_expr) else "", factor = trimws(input$f_fac))
      if (is.null(rv$ed$flows) && any(m$flows$from == row$from & m$flows$to == row$to & m$flows$type == row$type & row$type != "expr"))
        showNotification("A flow of this type already links these compartments: added anyway (parallel pathway).", type = "warning")
      try_set(put_row(m, "flows", row), "flows") })
    observeEvent(input$d_add, { m <- rv$m; cm <- input$d_cmt; if (!length(cm) || !nzchar(cm)) return()
      col <- trimws(input$d_col); if (!nzchar(col)) col <- cm
      if (is.null(rv$ed$doses) && cm %in% m$doses$cmt) { showNotification(paste(cm, "already has a dose point: edit it."), type = "error"); return() }
      row <- mg_df(cmt = cm, inf = isTRUE(input$d_inf), lag = trimws(input$d_lag), bio = trimws(input$d_bio), clock = isTRUE(input$d_clock), col = col,
                   dur = trimws(input$d_dur %||% ""))
      old <- if (!is.null(rv$ed$doses)) m$doses$cmt[rv$ed$doses] else NA
      m2 <- put_row(m, "doses", row)
      if (!is.na(old) && old != cm) m2 <- mg_set_act(m2, "dose", old, before = "", after = "")       # the dose point moved: its code follows it
      m2 <- mg_set_act(m2, "dose", cm, before = input$d_before %||% "", after = input$d_after %||% "")
      try_set(m2, "doses") })
    # transit statement: where (the compartment the dose goes into), Ntr + Ktr (MTT derived) or Ntr + MTT
    observeEvent(input$tr_add, { m <- rv$m; cm <- input$tr_cmt %||% ""
      if (!nzchar(cm) || !cm %in% m$cmts$name) { showNotification("Choose the compartment the dose goes into.", type = "error"); return() }
      r <- mb_add_trans(m, cm, input$tr_par %||% "ktr", input$tr_ntr, input$tr_rate, trimws(input$tr_sfx %||% ""))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (!cm %in% m$doses$cmt) showNotification(sprintf("No dose goes into %s yet: the transit stages act on the doses - add a dose point into %s (Doses tab).", cm, cm),
                                                 type = "warning", duration = 10)
      if (try_set(r, "trans")) showNotification(sprintf("Transit statement added on %s: %s", cm, paste(utils::tail(mg_trans(r), 1)[, c("mtt", "ntr")], collapse = ", ")), type = "message") })
    output$t_trans <- renderUI({ tr <- mg_trans(rv$m)
      if (!nrow(tr)) return(div(class = "text-muted small mb-1", "No transit statement."))
      mb_table(ns, "trans", c("Dose into", "Mean transit time", "Ntr (stages - 1)"),
               lapply(seq_len(nrow(tr)), function(i) { d <- rv$m$defs$expr[rv$m$defs$name == tr$mtt[i]]
                 list(tags$code(tr$cmt[i]), if (length(d)) paste(tr$mtt[i], "=", d[1]) else tr$mtt[i], tr$ntr[i]) })) })
    observeEvent(input$dl_add, { m <- rv$m; cm <- input$dl_cmt %||% ""
      if (!nzchar(cm) || !cm %in% m$cmts$name) { showNotification("Choose the compartment the dose goes into.", type = "error"); return() }
      r <- mb_add_dly(m, cm, input$dl_dist %||% "Gamma", input$dl_mdt, input$dl_ntr, trimws(input$dl_sfx %||% "1"))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (!cm %in% m$doses$cmt) showNotification(sprintf("No dose goes into %s yet: the delay acts on the doses - add a dose point into %s (Doses tab).", cm, cm),
                                                 type = "warning", duration = 10)
      if (try_set(r, "dly")) showNotification(sprintf("%s delay added on %s (mean %s, shape %s)", input$dl_dist %||% "Gamma", cm,
                                                      utils::tail(mg_dly(r), 1)$mdt, utils::tail(mg_dly(r), 1)$shape), type = "message") })
    output$t_dly <- renderUI({ dl <- mg_dly(rv$m)
      if (!nrow(dl)) return(div(class = "text-muted small mb-1", "No distributed delay."))
      mb_table(ns, "dly", c("Dose into", "Distribution", "Mean delay time", "Shape"),
               lapply(seq_len(nrow(dl)), function(i) { d <- rv$m$defs$expr[rv$m$defs$name == dl$shape[i]]
                 list(tags$code(dl$cmt[i]), dl$dist[i], dl$mdt[i], if (length(d)) paste(dl$shape[i], "=", d[1]) else dl$shape[i]) })) })
    # ---- cores: one value, shown in the Run tab AND the Automatic tab (each box updates the other)
    observeEvent(input$auto_cores, { v <- max(1L, as.integer(input$auto_cores %||% 1))
      if (!identical(as.integer(input$run_cores %||% 1), v)) updateNumericInput(session, "run_cores", value = v) }, ignoreInit = TRUE)
    observeEvent(input$run_cores, { v <- max(1L, as.integer(input$run_cores %||% 1))
      if (!identical(as.integer(input$auto_cores %||% 1), v)) updateNumericInput(session, "auto_cores", value = v) })
    # ---- PD: traditional direct effect / indirect response on top of the model
    pd_args <- reactive({ k <- input$pd_kind %||% "direct"
      list(kind = k, model = switch(k, direct = input$pd_dmod %||% "emax", dyn = input$pd_ymod %||% "logis_kill", input$pd_imod %||% "1"), drv = input$pd_drv %||% "",
           inhib = isTRUE(input$pd_inh), sigmoid = isTRUE(input$pd_sig), start = input$pd_start %||% "ss",
           sfx = trimws(input$pd_sfx %||% ""), c50 = input$pd_c50 %||% 1, ecomp = isTRUE(input$pd_ecomp)) })
    output$pd_prev <- renderText({ a <- pd_args(); if (!nzchar(a$drv)) return("Choose the driving concentration.")
      b0 <- mg_add_cmt(mg_empty(), "C_A", kind = "volume", vol = "V_", conc = "C_")                 # preview on a one-compartment stub
      r <- do.call(mb_add_pd, c(list(m = b0), utils::modifyList(a, list(drv = "C_"))))
      if (is.character(r)) return(r)
      r$cmts <- r$cmts[r$cmts$name != "C_A", , drop = FALSE]
      sw <- function(x) gsub("\\bC_\\b", a$drv, x)
      der <- vapply(r$cmts$name, function(n) { f <- r$flows
        ins <- sw(f$expr[f$to == n]); outs <- sw(f$expr[f$from == n])
        sprintf("d%s/dt = %s%s,   %s(0) = %s", n, if (length(ins)) paste(ins, collapse = " + ") else "0",
                if (length(outs)) paste0(" - ", paste(sprintf("(%s)", outs), collapse = " - ")) else "", n, sw(r$cmts$init[r$cmts$name == n])) }, "")
      paste(c(if (nrow(r$defs)) sprintf("%s = %s", r$defs$name, sw(r$defs$expr)), der,
              sprintf("response %s = %s", r$obs$name, r$obs$pred)), collapse = "\n") })
    observeEvent(input$pd_add, { a <- pd_args()
      if (!nzchar(a$drv)) { showNotification("Choose the concentration (or expression) that drives the effect.", type = "error"); return() }
      r <- do.call(mb_add_pd, c(list(m = rv$m), a))
      if (is.character(r)) { showNotification(r, type = "error", duration = 8); return() }
      if (try_set(r, "pd")) showNotification(sprintf("PD model added (%s). Set the initial values in the Parameters tab; map the response %s to its dataset column in the Data tab.",
                                                     switch(a$kind, direct = names(MB_PD_DIRECT)[MB_PD_DIRECT == a$model], dyn = sub(":.*", "", names(MG_PD_DYN)[MG_PD_DYN == a$model]),
                                                            paste("indirect response", names(MB_PD_INDIRECT)[MB_PD_INDIRECT == a$model])),
                                                     utils::tail(r$obs$name, 1)), type = "message", duration = 10) })
    observeEvent(input$o_add, { m <- rv$m; n <- trimws(input$o_name); p <- trimws(input$o_pred %||% "")
      if (!nm_ok(n)) { showNotification("Give the observed variable a valid name, e.g. CpObs.", type = "error"); return() }
      if (!nzchar(p)) { showNotification("Choose or type the predicted value.", type = "error"); return() }
      row <- mg_df(name = n, pred = p, err = input$o_err, sd = input$o_sd %||% 0.1, psd = input$o_psd %||% 0.2)
      bq <- switch(input$o_bql %||% "", flag = "flag", fixed = as.character(input$o_lloq %||% ""), "")
      if (identical(input$o_bql, "fixed") && !isTRUE(suppressWarnings(as.numeric(bq)) > 0)) { showNotification("Give the LLOQ (a number > 0).", type = "error"); return() }
      old <- if (!is.null(rv$ed$obs)) m$obs$name[rv$ed$obs] else NA
      m2 <- put_row(m, "obs", row)
      m2 <- mg_set_oopt(m2, n, pow = if (input$o_err == "pow") input$o_pow %||% 1 else "", powest = isTRUE(input$o_err == "pow" && input$o_powest), bql = bq)
      if (!is.na(old) && old != n) m2 <- mg_set_act(m2, "obs", old, before = "", after = "")         # renamed: the code follows the response
      m2 <- mg_set_act(m2, "obs", n, before = input$o_before %||% "", after = input$o_after %||% "")
      try_set(m2, "obs") })
    observeEvent(input$v_add, { m <- rv$m; n <- trimws(input$v_name); e <- trimws(input$v_expr)
      if (!nm_ok(n) || !nzchar(e)) { showNotification("Give a valid name and an expression.", type = "error"); return() }
      # same name as a parameter of the model (new expression) = REPLACE that parameter (same rule as the Parameters tab button)
      if (is.null(rv$ed$defs) && n %in% mg_params(m)$name) {
        m2 <- tryCatch(mg_replace_par(m, n, e), error = function(x) { showNotification(conditionMessage(x), type = "error"); NULL })
        if (!is.null(m2) && try_set(m2, "defs")) showNotification(sprintf("%s is now replaced by the expression (no longer estimated).", n), type = "message")
        return() }
      try_set(put_row(m, "defs", mg_df(name = n, expr = e)), "defs") })
    # replace a parameter by an expression / back to an estimated parameter
    observe({ m <- rv$m; pn <- tryCatch(mg_params(m)$name, error = function(e) character(0))
      cur <- isolate(input$rp_par); updateSelectInput(session, "rp_par", choices = pn, selected = if (!is.null(cur) && cur %in% pn) cur else pn[1]) })
    observeEvent(input$rp_go, { m <- rv$m; p <- input$rp_par %||% ""; if (!nzchar(p)) return()
      m2 <- tryCatch(mg_replace_par(m, p, input$rp_expr), error = function(x) { showNotification(conditionMessage(x), type = "error"); NULL })
      if (is.null(m2)) return()
      if (try_set(m2, "defs")) { updateTextInput(session, "rp_expr", value = "")
        showNotification(HTML(sprintf("<code>%s = %s</code> replaces the parameter %s. Edit it in the Expressions tab.", p,
                                      htmltools::htmlEscape(m2$defs$expr[m2$defs$name == p]), p)), type = "message", duration = 8) } })
    output$rp_list <- renderUI({ RP <- mg_replaced(rv$m); if (!length(RP)) return(NULL)
      div(class = "mt-1", lapply(names(RP), function(p) div(class = "d-flex align-items-center gap-2 mb-1",
        tags$code(sprintf("%s = %s", p, RP[[p]])),
        actionLink(ns(paste0("rp_back_", p)), "back to estimated", onclick = sprintf("Shiny.setInputValue('%s', '%s', {priority: 'event'}); return false;", ns("rp_back"), p))))) })
    # secondary parameters: the text box follows the model (opened / changed) unless the user is editing it
    sec_text <- function(S) if (is.null(S) || !nrow(S)) "" else paste(sprintf("%s = %s", S$name, S$expr), collapse = "\n")
    observe({ S <- rv$m$secs; tx <- sec_text(S); if (!identical(trimws(isolate(input$sec_txt) %||% ""), tx)) updateTextAreaInput(session, "sec_txt", value = tx) })
    sec_parse <- function(txt) { l <- trimws(unlist(strsplit(txt %||% "", "\n"))); l <- l[nzchar(l) & !grepl("^#", l)]
      if (!length(l)) return(mg_empty()$secs)
      bad <- l[!grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=\\s*\\S", l)]
      if (length(bad)) stop("not 'name = expression': ", paste(bad, collapse = " | "), call. = FALSE)
      mg_df(name = trimws(sub("=.*$", "", l)), expr = trimws(sub("^[^=]*=", "", l))) }
    observeEvent(input$sec_suggest, { m <- rv$m; D <- NA_real_
      d <- tryCatch(dat()$d, error = function(e) NULL); mp <- tryCatch(bmap(), error = function(e) NULL)
      if (!is.null(d) && length(mp)) { dc <- unname(mp[names(mp) %in% m$doses$cmt])
        a <- suppressWarnings(as.numeric(unlist(d[intersect(dc, names(d))]))); a <- a[is.finite(a) & a > 0]
        if (length(a)) D <- as.numeric(names(sort(table(a), decreasing = TRUE))[1]) }
      S <- tryCatch(mg_sec_suggest(m, D), error = function(e) mg_empty()$secs)
      if (!nrow(S)) { showNotification("No usual secondary parameter for this structure: write your own (name = expression of the fixed effects).", type = "warning", duration = 8); return() }
      old <- tryCatch(sec_parse(input$sec_txt), error = function(e) mg_empty()$secs)
      updateTextAreaInput(session, "sec_txt", value = sec_text(rbind(old, S[!S$name %in% old$name, , drop = FALSE])))
      showNotification(sprintf("%d suggestion(s)%s. Check them, then 'Apply to the model'.", nrow(S), if (is.finite(D)) sprintf(" (dose D = %s)", format(D)) else " (no dose found: no AUC / Cmax)"), type = "message", duration = 8) })
    observeEvent(input$sec_go, { S <- tryCatch(sec_parse(input$sec_txt), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL })
      if (is.null(S)) return(); m2 <- rv$m; m2$secs <- S
      if (try_set(m2, "pars")) showNotification(if (nrow(S)) sprintf("%d secondary parameter(s) in the model (secondary() lines of the PML).", nrow(S)) else "No secondary parameter.", type = "message") })
    output$sec_info <- renderUI({ l <- tryCatch(mg_pml(rv$m), error = function(e) character(0)); k <- grep("^\\s*# secondary\\(", l, value = TRUE)
      if (length(k)) div(class = "text-danger", "Left out of the PML: ", lapply(trimws(sub("^\\s*#\\s*", "", k)), function(x) div(tags$code(x)))) })
    observeEvent(input$rp_back, { p <- input$rp_back
      if (try_set(mg_unreplace_par(rv$m, p), "defs")) showNotification(sprintf("%s is an estimated parameter again.", p), type = "message") })

    # ---- covariates: declare (guessed from the data), relationships
    cv_cols <- reactive({ D <- dat(); if (is.null(D)) return(character(0)); mp <- bmap()
      core <- mp[names(mp) %in% c("id", "time", MB_OPTIONAL, rv$m$doses$cmt, rv$m$obs$name)]
      cc <- setdiff(names(D$d), c(core, grep("^(AMT_CMT|DV_DVID|DV_CMT)", names(D$d), value = TRUE)))
      # only NUMERIC columns can be covariates of the NLME engine (a text column such as ARM = A/B/C is left out)
      cc[vapply(cc, function(n) { x <- D$d[[n]]; v <- suppressWarnings(as.numeric(as.character(x)))
        any(is.finite(v)) && !any(!is.finite(v) & !is.na(x) & nzchar(trimws(as.character(x))) & !trimws(as.character(x)) %in% c(".", "NA")) }, logical(1))] })
    cv_guess_off <- reactiveVal(FALSE)          # TRUE while a row is being edited (no guess over your values)
    observe({ ch <- setdiff(cv_cols(), rv$m$covs$name); cur <- isolate(input$cv_name)
      updateSelectizeInput(session, "cv_name", choices = ch, selected = if (!is.null(cur) && cur %in% ch) cur else if (length(ch)) ch[1] else "",
                           options = list(create = TRUE)) })
    # also on the FIRST value and on a new dataset: the preselected column (e.g. WT) got no guess before (centre blank -> "center 1")
    observeEvent(list(input$cv_name, dat()), { n <- input$cv_name; if (!nzchar(n %||% "") || isTRUE(cv_guess_off())) { cv_guess_off(FALSE); return() }
      D <- dat(); x <- if (!is.null(D) && n %in% names(D$d)) D$d[[n]] else NULL; mp <- bmap()
      g <- mb_cov_guess(n, x, if (!is.null(x) && !is.na(mp["id"])) D$d[[mp[["id"]]]] else NULL)
      updateSelectInput(session, "cv_type", selected = g$type); updateTextInput(session, "cv_center", value = g$center)
      updateTextInput(session, "cv_levels", value = g$levels); updateTextInput(session, "cv_ref", value = g$ref) }, ignoreNULL = FALSE)
    # base model switch: every covariate effect frozen at 0 / back to estimated (default initial value)
    observeEvent(input$cv_base, { m <- model(); cf <- tryCatch(mg_cov_model(m)$fx, error = function(e) NULL)
      if (is.null(cf) || !nrow(cf)) { if (isTRUE(input$cv_base)) showNotification("No covariate relationship yet: nothing to freeze.", type = "message"); return() }
      chg <- FALSE
      for (i in seq_len(nrow(cf))) {
        if (isTRUE(input$cv_base) && !(cf$freeze[i] && cf$value[i] == 0)) { m <- mg_set_par(m, cf$name[i], value = 0, freeze = TRUE); chg <- TRUE }
        else if (!isTRUE(input$cv_base) && cf$freeze[i]) { m <- mg_set_par(m, cf$name[i], value = cf$default[i], freeze = FALSE); chg <- TRUE } }
      if (!chg) return()
      rv$m <- m; rv$gen <- rv$gen + 1L
      showNotification(if (isTRUE(input$cv_base)) sprintf("Base model: %d covariate effect(s) frozen at 0.", nrow(cf))
                       else sprintf("%d covariate effect(s) estimated again (default initial values).", nrow(cf)), type = "message") }, ignoreInit = TRUE)
    # the switch shows the state of an opened model (all effects frozen at 0 = ticked)
    observeEvent(rv$gen, { cf <- tryCatch(mg_cov_model(rv$m)$fx, error = function(e) NULL)
      st <- !is.null(cf) && nrow(cf) > 0 && all(cf$freeze & cf$value == 0)
      if (!identical(isTRUE(isolate(input$cv_base)), st)) updateCheckboxInput(session, "cv_base", value = st) })
    observeEvent(input$cv_add, { m <- rv$m; n <- trimws(input$cv_name %||% "")
      if (!nm_ok(n)) { showNotification("Choose or type a valid covariate name (a dataset column).", type = "error"); return() }
      i <- rv$ed$covs; if (n %in% m$covs$name[-(i %||% 0)]) { showNotification(paste(n, "is already declared."), type = "error"); return() }
      ty <- input$cv_type; lv <- paste(mg_lev(input$cv_levels), collapse = ",")
      row <- mg_df(name = n, type = ty, center = if (ty == "cont") trimws(input$cv_center) else "", levels = if (ty == "cont") "" else lv,
                   ref = if (ty == "cat") (if (nzchar(trimws(input$cv_ref))) trimws(input$cv_ref) else mg_lev(lv)[1] %||% "") else "")
      if (!is.null(i)) { old <- m$covs$name[i]; m$covrel$cov[m$covrel$cov == old] <- n
        ok <- if (ty == "cont") c("power", "exp", "lin", "expr") else if (ty == "cat") "cat" else "iov"
        bad <- m$covrel$cov == n & !m$covrel$form %in% ok
        if (any(bad)) { m$covrel <- m$covrel[!bad, , drop = FALSE]; showNotification("Relationships that do not fit the new kind were removed.", type = "warning") } }
      try_set(put_row(m, "covs", row), "covs") })
    observe({ m <- rv$m; pn <- mg_params(m)$name; cn <- m$covs$name
      keep <- function(x, ch) { x <- isolate(input[[x]]); if (!is.null(x) && x %in% ch) x else if (length(ch)) ch[1] else "" }
      updateSelectInput(session, "cr_par", choices = pn, selected = keep("cr_par", pn))
      updateSelectInput(session, "cr_cov", choices = cn, selected = keep("cr_cov", cn)) })
    cr_form_pending <- reactiveVal(NULL)
    cr_form_sel <- function(f) cr_form_pending(f)
    observe({ cn <- input$cr_cov; m <- rv$m; ty <- m$covs$type[match(cn, m$covs$name)]
      fs <- if (is.na(ty %||% NA)) character(0) else if (ty == "cont") c("power", "exp", "lin", "expr") else if (ty == "cat") "cat" else "iov"
      want <- cr_form_pending(); cur <- isolate(input$cr_form)
      sel <- if (!is.null(want) && want %in% fs) want else if (!is.null(cur) && cur %in% fs) cur else if (length(fs)) fs[1] else ""
      updateSelectInput(session, "cr_form", choices = stats::setNames(fs, MG_COVFORM[fs]), selected = sel); if (!is.null(want)) cr_form_pending(NULL) })
    observeEvent(input$cr_add, { m <- rv$m; p <- input$cr_par %||% ""; cv <- input$cr_cov %||% ""; f <- input$cr_form %||% ""
      if (!nzchar(p) || !nzchar(cv) || !nzchar(f)) { showNotification("Declare a covariate first, then choose the parameter, the covariate and the relationship.", type = "error"); return() }
      if (f == "expr" && !nzchar(trimws(input$cr_expr))) { showNotification("Type the factor (expression).", type = "error"); return() }
      i <- rv$ed$covrel; dup <- which(m$covrel$par == p & m$covrel$cov == cv); dup <- setdiff(dup, i %||% 0)
      if (length(dup)) { showNotification(sprintf("%s is already on %s: edit that row.", cv, p), type = "error"); return() }
      row <- mg_df(par = p, cov = cv, form = f, expr = if (f == "expr") trimws(input$cr_expr) else "", init = if (f == "iov") (input$cr_init %||% 0.04) else NA_real_)
      try_set(put_row(m, "covrel", row), "covrel") })
    output$t_covs <- renderUI({ cv <- rv$m$covs %||% mg_empty()$covs
      mb_table(ns, "covs", c("Covariate", "Kind", "Center / levels"), lapply(seq_len(nrow(cv)), function(i)
        list(tags$code(cv$name[i]), c(cont = "continuous", cat = "categorical", occ = "occasion")[[cv$type[i]]],
             if (cv$type[i] == "cont") paste("center", if (nzchar(cv$center[i])) cv$center[i] else "1") else
               paste0("levels ", cv$levels[i], if (cv$type[i] == "cat") paste0(" (reference ", cv$ref[i], ")") else "")))) })
    output$t_covrel <- renderUI({ m <- rv$m; cr <- m$covrel %||% mg_empty()$covrel; cv <- m$covs
      mb_table(ns, "covrel", c("Parameter", "Covariate", "Relationship"), lapply(seq_len(nrow(cr)), function(i) { k <- match(cr$cov[i], cv$name)
        c0 <- if (is.na(k) || !nzchar(cv$center[k])) "center" else cv$center[k]
        list(tags$code(cr$par[i]), tags$code(cr$cov[i]),
             tags$code(switch(cr$form[i], power = sprintf("x (%s/%s)^d%sd%s", cr$cov[i], c0, cr$par[i], cr$cov[i]),
                              exp = sprintf("x exp(d%sd%s (%s - %s))", cr$par[i], cr$cov[i], cr$cov[i], c0),
                              lin = sprintf("x (1 + d%sd%s (%s - %s))", cr$par[i], cr$cov[i], cr$cov[i], c0), expr = paste("x", cr$expr[i]),
                              cat = sprintf("x exp(d%sd%s<level>) per level", cr$par[i], cr$cov[i]),
                              iov = sprintf("IOV: one eta per occasion, variance %s", cr$init[i])))) })) })

    # ---- quick add (Phoenix-like building blocks)
    central <- function(m) { v <- m$cmts$name[m$cmts$kind == "volume"]; if ("A1" %in% v) "A1" else if (length(v)) v[1] else NA }
    need_central <- function(m) { if (!is.na(central(m))) return(TRUE); showNotification("Add a compartment with a volume first (e.g. A1).", type = "warning"); FALSE }
    # the compartment chosen in "Formed from / linked to" (default: central)
    src <- function(m) { s <- input$q_from; if (!is.null(s) && s %in% m$cmts$name[m$cmts$kind == "volume"]) s else central(m) }
    observeEvent(input$q_depot, { m <- rv$m; if (!need_central(m)) return(); n <- mb_uniq("Aa", m$cmts$name)
      m <- mg_add_cmt(m, n, "amount"); m <- mg_add_flow(m, n, central(m), "k"); m <- mg_add_dose(m, n); setm(m) })
    observeEvent(input$q_peri, { m <- rv$m; if (!need_central(m)) return(); k <- 2L; while (paste0("A", k) %in% m$cmts$name) k <- k + 1L
      n <- paste0("A", k); m <- mg_add_cmt(m, n); m <- mg_add_flow(m, src(m), n, "dist"); setm(m) })
    observeEvent(input$q_met, { m <- rv$m; if (!need_central(m)) return(); k <- 1L; while (paste0("M", k) %in% m$cmts$name) k <- k + 1L
      n <- paste0("M", k); par <- src(m)          # parallel: keep "A1"; series: choose M1 before clicking
      m <- mg_add_cmt(m, n); m <- mg_add_flow(m, par, n, "cl"); m <- mg_add_flow(m, n, "elim", "cl")
      m <- mg_add_obs(m, mb_uniq(paste0("C", n, "Obs"), m$obs$name), m$cmts$conc[m$cmts$name == n], "comb")
      setm(m); showNotification(sprintf("Metabolite %s formed from %s. Never dosed? Freeze its volume or dose it (Doses tab): see the checks.", n, par), type = "message", duration = 7) })
    observeEvent(input$q_eff, { m <- rv$m; if (!need_central(m)) return(); n <- mb_uniq("Ce", m$cmts$name)
      cc <- m$cmts$conc[m$cmts$name == src(m)]
      m <- mg_add_cmt(m, n, "amount"); m <- mg_add_flow(m, "", n, "expr", expr = sprintf("ke0 * (%s - %s)", cc, n))
      m <- mg_add_obs(m, mb_uniq("EObs", m$obs$name), sprintf("E0 + Emax * %s / (EC50 + %s)", n, n), "add"); setm(m) })
    observeEvent(input$q_urine, { m <- rv$m; if (!need_central(m)) return(); n <- mb_uniq("Aurine", m$cmts$name)
      m <- mg_add_cmt(m, n, "amount"); m <- mg_add_flow(m, src(m), n, "cl", par = mb_uniq("Clr", m$flows$par))
      m <- mg_add_obs(m, mb_uniq("UrObs", m$obs$name), n, "comb"); setm(m) })
    observeEvent(input$q_turn, { m <- rv$m; if (!need_central(m)) return(); n <- mb_uniq("R", m$cmts$name)
      cc <- m$cmts$conc[m$cmts$name == src(m)]
      m <- mg_add_cmt(m, n, "amount", init = "kin / kout")
      m <- mg_add_flow(m, "", n, "expr", expr = sprintf("kin * (1 - Imax * %s / (IC50 + %s))", cc, cc)); m <- mg_add_flow(m, n, "elim", "k", par = "kout")
      m <- mg_add_obs(m, mb_uniq("RObs", m$obs$name), n, "add"); m <- mg_set_par(m, "kin", value = 10); m <- mg_set_par(m, "kout", value = 0.5)
      setm(m); showNotification("Turnover (indirect response I): change the production / loss expressions in the Flows tab for types II - IV.", type = "message", duration = 7) })

    # ---- tables
    output$t_cmts <- renderUI({ cm <- rv$m$cmts
      mb_table(ns, "cmts", c("Name", "Kind", "Concentration", "Initial"), lapply(seq_len(nrow(cm)), function(i)
        list(tags$code(cm$name[i]), if (cm$kind[i] == "volume") paste("volume", cm$vol[i]) else "amount",
             if (nzchar(cm$conc[i])) sprintf("%s = %s / %s", cm$conc[i], cm$name[i], cm$vol[i]) else "", cm$init[i]))) })
    output$t_flows <- renderUI({ m <- rv$m; f <- m$flows; fp <- mg_flow_pars(m)
      mb_table(ns, "flows", c("Flow", "Type", "Parameters / rate", "Factor"), lapply(seq_len(nrow(f)), function(i)
        list(sprintf("%s → %s", if (nzchar(f$from[i])) f$from[i] else "(input)", if (f$to[i] == "elim") "elimination" else f$to[i]),
             sub("  .*$", "", names(MB_FLOW_TYPES)[MB_FLOW_TYPES == f$type[i]]),
             tags$code(if (f$type[i] == "expr") f$expr[i] else paste(fp[[i]], collapse = ", ")), f$factor[i]))) })
    output$t_doses <- renderUI({ d <- rv$m$doses
      mb_table(ns, "doses", c("Into", "Options", "Dataset column"), lapply(seq_len(nrow(d)), function(i)
        list(tags$code(d$cmt[i]), paste(c(if (nzchar(d$dur[i] %||% "")) paste("zero-order, duration", d$dur[i]) else if (isTRUE(d$inf[i])) "infusion (Dur)" else "bolus", if (nzchar(d$lag[i])) paste("lag", d$lag[i]),
                                          if (nzchar(d$bio[i])) paste("F =", d$bio[i]), if (isTRUE(d$clock[i])) paste0("clock tad_", d$cmt[i]),
                                          if (nzchar(a <- mg_act_of(rv$m, "dose", d$cmt[i], "before"))) paste0("dobefore {", a, "}"),
                                          if (nzchar(a <- mg_act_of(rv$m, "dose", d$cmt[i], "after"))) paste0("doafter {", a, "}")), collapse = ", "),
             tags$code(d$col[i])))) })
    output$t_obs <- renderUI({ o <- rv$m$obs; m <- rv$m
      mb_table(ns, "obs", c("Observed", "Predicted", "Error", "SD (add / prop)"), lapply(seq_len(nrow(o)), function(i) {
        if (o$err[i] == "cat") { mp <- mg_cat_map(m, o$name[i]); N <- mg_cat_names(m, o$name[i])
          lg <- mg_cat_logits(m, o$name[i], o$pred[i]); K <- length(lg)
          return(list(tags$code(o$name[i]), tagList(lapply(rev(seq_len(K)), function(k) div(class = "small", style = "white-space: nowrap;",
                        sprintf("logit P(%s %s %s) = ", o$name[i], if (k == K) "=" else "≥", if (is.null(mp)) k else mp$original[k + 1L]), tags$code(lg[k])))),
                      paste0("categorical, ", if (identical(mg_cat(m)$form[match(o$name[i], mg_cat(m)$obs)], "LL")) "LL() written out" else "multi()", " - ", switch(N$eff, emax = "Emax", linear = "linear", latent = "latent variable", expr = "your expression", none = "baseline only")),
                      if (is.null(mp)) "" else paste(sprintf("%s→%d", mp$original, mp$code), collapse = " "))) }
        if (o$err[i] == "count") { N <- mg_cnt_names(m, o$name[i])
          return(list(tags$code(o$name[i]), tagList(div(class = "small", "hazard = ", tags$code(mg_cnt_hazard(m, o$name[i], o$pred[i])))),
                      paste0("count - ", names(MG_CNT_DIST)[MG_CNT_DIST == N$dist], ", ", if (N$form == "LL") "LL() written out" else "count()", if (!N$reset) ", cumulative (noreset)" else ""), "no residual error")) }
        if (o$err[i] == "tte") { N <- mg_tte_names(m, o$name[i])
          return(list(tags$code(o$name[i]), tagList(div(class = "small", "hazard = ", tags$code(mg_tte_hazard(m, o$name[i], o$pred[i])))),
                      paste0("time to event - ", if (N$form == "LL") "LL() written out" else "event()", "; codes 1 / 0 / 2 / -n"), "no residual error")) }
        op <- mg_oopt_of(m, o$name[i])
        el <- paste0(if (o$err[i] == "pow") sprintf("power %s", if (identical(op$powest, "yes")) paste0("estimated (start ", op$pow, ")") else op$pow) else names(MB_ERR)[MB_ERR == o$err[i]],
                     if (identical(op$bql, "flag")) paste0("; BQL flag ", o$name[i], "BQL") else if (nzchar(op$bql)) paste0("; BQL, LLOQ ", op$bql) else "",
                     if (nzchar(a <- mg_act_of(m, "obs", o$name[i], "before"))) paste0("; dobefore {", a, "}") else "",
                     if (nzchar(a <- mg_act_of(m, "obs", o$name[i], "after"))) paste0("; doafter {", a, "}") else "")
        list(tags$code(o$name[i]), tags$code(o$pred[i]), el, sprintf("%g / %g", o$sd[i], o$psd[i])) })) })
    # variables set by the dobefore / doafter code: real(x) + initial value (sequence block)
    output$avar_ui <- renderUI({ av <- mg_avar(rv$m); av <- av[av$name %in% mg_avar_names(rv$m), , drop = FALSE]
      if (!nrow(av)) return(NULL)
      tagList(tags$hr(class = "my-2"), div(class = "small fw-bold", style = "color:#7b4fa0", "Variables of the action code (dobefore / doafter)"),
        div(class = "small text-muted mb-1", "Declared real() and given their initial value in sequence { }; usable in any expression (flows, doses, responses)."),
        div(class = "d-flex flex-wrap gap-2", lapply(seq_len(nrow(av)), function(i)
          div(style = "width: 150px;", textInput(ns(paste0("avar_", av$name[i])), paste(av$name[i], "starts at"), av$init[i])))),
        div(class = "pk-btns mt-1", actionButton(ns("avar_set"), "Set the initial values", class = "btn-sm btn-primary"))) })
    # procedure blocks: pick one to edit (or a new one), save / remove
    output$proc_pick_ui <- renderUI({ pr <- mg_proc(rv$m); if (!nrow(pr)) return(NULL)
      selectInput(ns("proc_pick"), "Edit a procedure", c("(a new procedure)" = "", stats::setNames(pr$name, sprintf("%s: %s", pr$name, substr(gsub("\n", "; ", pr$code), 1, 50)))),
                  isolate(input$proc_pick) %||% "") })
    observeEvent(input$proc_pick, { pr <- mg_proc(rv$m); k <- match(input$proc_pick, pr$name)
      updateTextInput(session, "proc_name", value = if (is.na(k)) "" else pr$name[k])
      updateTextAreaInput(session, "proc_code", value = if (is.na(k)) "" else pr$code[k]) }, ignoreInit = TRUE)
    observeEvent(input$proc_save, { nm <- trimws(input$proc_name %||% ""); cd <- input$proc_code %||% ""
      if (!nzchar(nm)) { pr <- mg_proc(rv$m); k <- 1L; while (paste0("proc", k) %in% pr$name) k <- k + 1L; nm <- paste0("proc", k) }
      if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", nm)) { showNotification("The name: letters, digits and _ (e.g. meals).", type = "error"); return() }
      if (!nzchar(trimws(cd))) { showNotification("Write the code first.", type = "error"); return() }
      old <- input$proc_pick %||% ""; m <- rv$m; if (nzchar(old) && old != nm) m <- mg_set_proc(m, old, "")
      if (try_set(mg_set_proc(m, nm, cd), "proc")) { updateTextInput(session, "proc_name", value = nm)
        showNotification(sprintf("Procedure %s saved: its sequence { } block is in the PML.", nm), type = "message") } })
    observeEvent(input$proc_del, { nm <- input$proc_pick %||% ""; if (!nzchar(nm)) nm <- trimws(input$proc_name %||% "")
      if (!nm %in% mg_proc(rv$m)$name) { showNotification("Pick the procedure to remove.", type = "warning"); return() }
      if (try_set(mg_set_proc(rv$m, nm, ""), "proc")) { updateTextInput(session, "proc_name", value = ""); updateTextAreaInput(session, "proc_code", value = "") } })
    observeEvent(input$avar_set, { m <- rv$m
      for (n in mg_avar_names(m)) { v <- trimws(input[[paste0("avar_", n)]] %||% ""); if (nzchar(v)) m <- mg_set_avar(m, n, v) }
      try_set(m, "avar") })
    output$t_defs <- renderUI({ d <- rv$m$defs; rp <- names(mg_replaced(rv$m))
      mb_table(ns, "defs", c("Name", "Expression"), lapply(seq_len(nrow(d)), function(i) list(
        tagList(tags$code(d$name[i]), if (d$name[i] %in% rp) tags$span(class = "badge bg-warning text-dark ms-1", title = "replaces the structural parameter of the same name", "replaces parameter")),
        tags$code(d$expr[i])))) })

    # ---- diagram: drag = move, click = edit the compartment
    observeEvent(input$drag, { a <- input$drag; m <- rv$m
      if (isTRUE(a$click)) { i <- match(a$name, m$cmts$name); if (!is.na(i)) edit_row("cmts", i); return() }
      L <- mg_layout(m, rv$pos); i <- match(a$name, L$name); if (is.na(i)) return()
      L$x[i] <- max(5, L$x[i] + as.numeric(a$dx)); L$y[i] <- max(30, L$y[i] + as.numeric(a$dy)); rv$pos <- L })
    observeEvent(input$relayout, rv$pos <- NULL)
    output$svg <- renderUI(HTML(tryCatch(mg_svg(rv$m, rv$pos, drag_id = ns("drag")),
                                         error = function(e) sprintf("<div class='text-danger small'>Cannot draw: %s</div>", htmltools::htmlEscape(conditionMessage(e))))))
    chk <- reactive(tryCatch(mg_check(model()), error = function(e) list(errors = conditionMessage(e), warnings = character(0))))
    output$checks <- renderUI({ ck <- chk()
      tagList(if (length(ck$errors)) div(class = "alert alert-danger py-1 px-2 small mb-2", tags$b("To fix: "), tags$ul(class = "mb-0", lapply(ck$errors, tags$li))),
              if (length(ck$warnings)) div(class = "alert alert-warning py-1 px-2 small mb-2", tags$b("Check: "), tags$ul(class = "mb-0", lapply(ck$warnings, tags$li))),
              if (!length(ck$errors) && !length(ck$warnings)) div(class = "text-success small mb-1", icon("check"), " The model is complete."),
              # mapping status, always visible: complete = the .mmdl can be written (Save) and run
              { mm <- mmdl_state(); D <- dat()
                if (is.null(mm$problem)) div(class = "text-success small mb-1", icon("check"),
                                             sprintf(" Everything is mapped to %s: the .mmdl is ready (Save writes it).", basename(D$path)))
                else div(class = "text-warning small mb-1", style = "color:#b26a00 !important;", icon("triangle-exclamation"),
                         " Mapping: ", mm$problem, " - ", actionLink(ns("go_data"), "open the Data tab")) }) })
    observeEvent(input$go_data, updateTabsetPanel(session, "tabs", "data"))

    # ---- PML, hand edit, save
    pml_txt <- reactive(paste(tryCatch(mg_pml(model()), error = function(e) paste("# cannot write the PML:", conditionMessage(e))), collapse = "\n"))
    # what your LAST graphical change wrote: the new or changed PML lines are shown in green (a whole new model opened = no
    # highlight), so every click shows its code
    pml_prev <- reactiveVal(NULL); pml_new <- reactiveVal(character(0))
    observeEvent(pml_txt(), { cur <- strsplit(pml_txt(), "\n", fixed = TRUE)[[1]]; old <- pml_prev()
      nw <- if (is.null(old)) character(0) else setdiff(cur, old)
      pml_new(if (length(nw) > 0.6 * length(cur)) character(0) else nw); pml_prev(cur) })
    output$pml <- renderUI({ cur <- strsplit(pml_txt(), "\n", fixed = TRUE)[[1]]; nw <- pml_new()
      tagList(if (length(nw)) div(class = "small mb-1", tags$span(style = "background:#d4f5d4; padding:0 4px; border-radius:3px;", "green"),
                                  sprintf(" = the %d line(s) written by your last change", length(nw))),
              tags$pre(class = "pk-code", style = "max-height: 480px; overflow: auto; flex-shrink: 0;",
                       HTML(paste(vapply(cur, function(x) { e <- htmltools::htmlEscape(x)            # one string: no extra blank lines
                         if (x %in% nw) paste0("<span style='background:#d4f5d4; display:inline-block; width:100%;'>", e, "</span>") else e }, ""), collapse = "\n")))) })
    # hand edit <-> graphical, like Phoenix: the graph stays behind the editor; going back drops the text edits (asked first)
    hand_pending <- reactiveVal(NULL); hand_going_back <- reactiveVal(FALSE)
    observeEvent(input$hand, {
      if (isTRUE(input$hand)) { v <- hand_pending() %||% pml_txt(); hand_pending(NULL)
        updateTextAreaInput(session, "code", value = v); return() }
      if (isTRUE(hand_going_back())) { hand_going_back(FALSE); return() }
      ed <- trimws(input$code %||% ""); if (!nzchar(ed) || identical(ed, trimws(pml_txt()))) return()     # nothing edited: just go back
      hand_pending(input$code); updateCheckboxInput(session, "hand", value = TRUE)     # stays in the editor (text kept) until confirmed
      # the text can be drawn (same equations, checked) -> keep it as a drawing
      md <- tryCatch(mg_from_text(strsplit(input$code, "\n", fixed = TRUE)[[1]], model()), error = function(e) conditionMessage(e))
      if (!is.character(md)) { hand_md(md)
        showModal(modalDialog(title = "Back to the graphical model", easyClose = FALSE,
          tags$p(HTML("Your text can be drawn: <b>the diagram takes your edits</b> (same equations, same initial values; your comments are not kept).")),
          footer = tagList(modalButton("Stay in the text"), actionButton(ns("hand_back"), "Drop my edits", class = "btn-outline-danger"),
                           actionButton(ns("hand_draw"), "Draw my text", class = "btn-primary"))))
        return() }
      showModal(modalDialog(title = "Back to the graphical model?", easyClose = FALSE,
        tags$p(HTML("The diagram and its PML are the <b>last graphical model</b>. Your edits cannot be drawn and will be dropped.")),
        tags$p(class = "small text-muted", "Why it cannot be drawn: ", md, "."),
        tags$p("To keep them, Save first (with a new model name): the saved file keeps your text AND this diagram, and opens again as both."),
        footer = tagList(modalButton("Stay in the editor"), actionButton(ns("hand_back"), "Back to the graphical model", class = "btn-warning")))) }, ignoreInit = TRUE)
    observeEvent(input$hand_back, { removeModal(); hand_going_back(TRUE); updateCheckboxInput(session, "hand", value = FALSE) })
    hand_md <- reactiveVal(NULL)
    observeEvent(input$hand_draw, { removeModal(); m <- hand_md(); if (is.null(m)) return(); hand_md(NULL)
      rv$m <- m; rv$gen <- rv$gen + 1L; hand_going_back(TRUE); updateCheckboxInput(session, "hand", value = FALSE)
      showNotification("Your text is now the drawing.", type = "message", duration = 6) })
    # "Edit this model": the drawing, the text or the sliders (which follow the one in use)
    observeEvent(input$ed_graph, { if (isTRUE(input$hand)) updateCheckboxInput(session, "hand", value = FALSE); updateTabsetPanel(session, "tabs", "cmts") })
    observeEvent(input$ed_text, { updateRadioButtons(session, "view", selected = "mdl"); updateTabsetPanel(session, "tabs", "pars")
      if (!isTRUE(input$hand)) updateCheckboxInput(session, "hand", value = TRUE) })
    observeEvent(input$ed_sl, updateTabsetPanel(session, "tabs", "pars"))
    output$ed_info <- renderUI(tags$span(class = "small text-muted ms-2", if (isTRUE(input$hand)) "now: the PML text (right); the sliders change the text" else "now: the drawing; the sliders change its values"))
    # a Markov model has two PML: the one that is fitted, and the one of the VPC (states drawn)
    had_mk <- FALSE
    observe({ mk <- mg_has_markov(rv$m); if (identical(mk, had_mk)) return(); had_mk <<- mk; v <- isolate(input$view) %||% "mdl"
      ch <- c("Model (.mdl)" = "mdl", if (mk) c("VPC (simulation)" = "sim"), "Model + dataset + mapping (.mmdl, what RsNLME runs)" = "mmdl")
      updateRadioButtons(session, "view", choices = ch, selected = if (v %in% ch) v else "mdl", inline = TRUE) })
    sim_txt <- function() mg_pml(model(), sim = TRUE)
    output$pml_sim <- renderUI(tagList(div(class = "small text-muted mb-1", "Used for the VPC: the state is drawn from the probabilities instead of read from the data. The app runs it (Responses tab, Markov, 'Simulate: Markov VPC'). ",
        if (isTRUE(input$hand)) "It is written from the drawing, not from your text."),
      tags$pre(class = "pk-code", style = "max-height: 480px; overflow: auto; flex-shrink: 0;", paste(tryCatch(sim_txt(), error = function(e) conditionMessage(e)), collapse = "\n"))))
    fname <- reactive(mb_slug(trimws(input$mname)))
    out_lines <- function() {
      if (isTRUE(input$hand)) { l <- strsplit(input$code %||% "", "\n", fixed = TRUE)[[1]]
        l <- l[!grepl("^\\s*# (mg_model|mg_graph_before_edit) |^\\s*# edited by hand in the Model builder", l)]
        # the LAST GRAPHICAL model travels along on its own comment line (never read as the model itself): reopening shows
        # the edited text with this diagram behind it, and "back to graphical" returns to it (like Phoenix)
        if (length(l)) l <- c(l[1], "\t# edited by hand in the Model builder",
                              paste0("\t# mg_graph_before_edit ", mg_to_json(rv$m, mg_layout(rv$m, rv$pos))), l[-1]); l }
      else strsplit(paste(mg_pml(model(), header = paste0("\t# mg_model ", mg_to_json(model(), mg_layout(rv$m, rv$pos)))), collapse = "\n"), "\n")[[1]] }
    save_dir <- function() if (identical(input$where, "lib")) MB_LIB else MB_DIR
    save_taken <- function(stem, d) any(file.exists(file.path(d, paste0(stem, c(".mdl", ".mmdl")))))
    save_free <- function(stem, d) { b <- sub("_[0-9]+$", "", stem); k <- 2L; while (save_taken(paste0(b, "_", k), d)) k <- k + 1L; paste0(b, "_", k) }
    observeEvent(input$save, {
      if (!isTRUE(input$hand)) { ck <- chk(); if (length(ck$errors)) { showNotification(paste("Fix first:", ck$errors[1]), type = "error"); return() } }
      d <- save_dir(); s <- fname(); lib <- identical(d, MB_LIB)
      # the model you opened (or saved) in My models is saved again without a question; anything else asks first
      if (save_taken(s, d) && (lib || !identical(cur_file(), fkey(file.path(d, paste0(s, ".mdl")))))) {
        showModal(modalDialog(title = "This name is already used", easyClose = TRUE,
          tags$p("A model named ", tags$b(s), " is already in ", if (lib) "the Library" else "My models", " (saved ",
                 format(max(file.mtime(file.path(d, paste0(s, c(".mdl", ".mmdl")))), na.rm = TRUE), "%Y-%m-%d %H:%M"), ")."),
          tags$p("Keep both, or replace the old one? A replaced model cannot be recovered."),
          footer = tagList(modalButton("Cancel"), actionButton(ns("save_over"), "Replace it", class = "btn-outline-danger"),
                           actionButton(ns("save_as"), paste("Save as", save_free(s, d)), class = "btn-primary"))))
        return() }
      do_save(s) })
    observeEvent(input$save_over, { removeModal(); do_save(fname(), over = TRUE) })
    observeEvent(input$save_as, { removeModal(); s <- save_free(fname(), save_dir()); updateTextInput(session, "mname", value = s); do_save(s) })
    do_save <- function(stem, over = FALSE) { fname <- function() stem           # the name chosen (the text box follows a moment later)
      d <- save_dir(); dir.create(d, recursive = TRUE, showWarnings = FALSE)
      f <- file.path(d, paste0(fname(), ".mdl"))
      l <- out_lines(); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
      writeLines(l, f)
      # the .mmdl next to it (dataset + mapping), when the dataset is chosen and everything is mapped
      mm <- mmdl_state(); fm <- NULL
      if (is.null(mm$problem)) { D <- dat(); df <- D$path
        if (D$conv) { df <- file.path(d, paste0(sub("\\.csv$", "", basename(D$path)), "_rsnlme.csv")); utils::write.csv(D$d, df, row.names = FALSE, na = ".", quote = FALSE) }
        df <- tryCatch(cat_data(df, d), error = function(e) { showNotification(conditionMessage(e), type = "error"); df })   # categorical: levels 0, 1, 2 ...
        fm <- file.path(d, paste0(fname(), ".mmdl")); writeLines(mmdl_lines(normalizePath(df, winslash = "/"), stem), fm)
        mb_write_host(d, fname(), run_settings()) }
      else if (over && file.exists(old <- file.path(d, paste0(stem, ".mmdl")))) {       # an older .mmdl of this name would hold another model
        file.rename(old, file.path(d, paste0(stem, "_old_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".mmdl.txt"))) }
      # Markov: the PML of the VPC next to it (not a .mdl: it is not a model to open)
      fs <- NULL; if (mg_has_markov(rv$m) && !isTRUE(input$hand)) { fs <- file.path(d, paste0(stem, "_SIMULATION.pml")); writeLines(sim_txt(), fs) }
      rv$msg <- c(f, fm, fs); rv$files <- mb_model_files(); remember(if (!is.null(fm)) fm else f); lineage_commit(fname())
      showNotification(paste("Saved:", paste(basename(c(f, fm)), collapse = " + "), if (!is.null(mm$problem)) paste0("(no .mmdl: ", mm$problem, ")")), type = "message", duration = 8) }
    # ---- the owner shares a drawn model with every consultant (next build)
    observeEvent(input$share, { if (!mb_is_owner()) return()
      if (isTRUE(input$hand)) { showNotification("Only a drawn model can be shared: click 'Graphically' first.", type = "warning", duration = 8); return() }
      ck <- chk(); if (length(ck$errors)) { showNotification(paste("Fix first:", ck$errors[1]), type = "error"); return() }
      m <- model(); there <- file.exists(file.path(MB_DEV, "06_shiny_app", "shared_models", paste0(fname(), ".mdl")))
      showModal(modalDialog(title = paste("Share", fname(), "with the consultants"), easyClose = TRUE,
        if (there) div(class = "alert alert-warning py-1 px-2 small", "A shared model has this name already: it will be replaced."),
        tags$p("It appears in the Library of every user after the next build. Shared: the drawing, the names and the initial values. No dataset."),
        tags$p("Everyone will read these names: ", tags$code(paste(unique(c(fname(), m$cmts$name, m$obs$name, m$covs$name, m$doses$col[nzchar(m$doses$col)])), collapse = ", "))),
        checkboxInput(ns("share_round"), "Round the initial values to one digit (recommended when they come from a real study)", TRUE),
        footer = tagList(modalButton("Cancel"), actionButton(ns("share_go"), "Share it", class = "btn-success")))) })
    observeEvent(input$share_go, { removeModal(); if (!mb_is_owner()) return()
      f <- tryCatch(mb_share(model(), mg_layout(rv$m, rv$pos), fname(), isTRUE(input$share_round)), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
      if (!is.null(f)) showNotification(paste("Shared:", basename(f), "- the consultants get it with the next build."), type = "message", duration = 10) })
    # ---- the .mmdl = what RsNLME runs: ##DATA (dataset), ##MAP (model name = dataset column), ##MODEL (the PML), ##ESTARGS (Run tab settings)
    mmdl_state <- reactive({ D <- dat(); if (is.null(D)) return(list(problem = "choose the dataset in the Data tab"))
      it <- map_items(); mp <- bmap(); miss <- setdiff(names(it)[!names(it) %in% MB_OPTIONAL], names(mp))
      if (length(miss)) return(list(problem = paste("not mapped yet (Data tab):", paste(it[miss], collapse = ", "))))
      dp <- mb_dosing_problem(mp); if (!is.null(dp)) return(list(problem = dp))
      list(problem = NULL) })
    mmdl_lines <- function(data_ref, stem = fname()) { mp <- bmap(); fname <- function() stem
      l <- out_lines(); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
      c(paste0("##Author: ", Sys.getenv("USERNAME", "consultant")),
        mb_cores_desc(fname(), "drawn in the Model builder", run_settings()),
        based_on_line(fname()), "", paste0("##DATA ", data_ref), "",
        map_block(mp), "", "##MODEL", l, "", tables_block(), "##ESTARGS", run_settings(np = TRUE)$est, "") }
    # snapshot of the model equations under the diagram: always shown (mapped or not), from the current PML
    output$eqs <- renderUI({ L <- strsplit(pml_txt(), "\n", fixed = TRUE)[[1]]; L <- trimws(sub("#.*$", "", L)); L <- L[nzchar(L)]
      inseq <- FALSE; keep <- character(0)
      for (x in L) {
        if (grepl("^sequence\\s*\\{", x)) { inseq <- TRUE; next }
        if (inseq) { if (x == "}") inseq <- FALSE else keep <- c(keep, sub("^([A-Za-z0-9_]+)\\s*=\\s*", "\\1(0) = ", x)); next }
        if (grepl("^(stparm|fixef|ranef|error|\\}|[A-Za-z_]+\\(\\)\\s*\\{)", x)) next
        x <- sub("^deriv\\(\\s*([A-Za-z0-9_]+)\\s*=\\s*(.*)\\)$", "d\\1/dt = \\2", x)
        keep <- c(keep, sub("^observe\\(\\s*(.*)\\)$", "observed: \\1", x)) }
      mm <- tryCatch(mmdl_state()$problem, error = function(e) NULL)
      tags$details(open = NA, class = "mt-2", tags$summary(class = "small fw-bold", "Model equations (snapshot of the PML)"),
        if (!is.null(mm)) div(class = "alert alert-warning py-1 px-2 small my-1", icon("triangle-exclamation"), paste0(" Not runnable yet: ", mm,
                              ". The equations below show what the model IS; map the dataset (Data tab) to run it.")),
        tags$pre(class = "pk-code small mb-0", style = "max-height: 260px; overflow: auto; white-space: pre-wrap;",
                 paste(keep, collapse = "\n"))) })
    output$mmdl <- renderUI({ mm <- mmdl_state()
      if (!is.null(mm$problem)) return(tagList(                                  # not complete yet: the warning AND the model itself
        div(class = "alert alert-warning py-1 px-2 small mb-1", icon("triangle-exclamation"), paste0(" NOT runnable yet: ", mm$problem,
            ". Below is the model part (##MODEL) as it stands; the ##DATA / ##MAP parts are added once the dataset is mapped.")),
        tags$pre(class = "pk-code", style = "max-height: 480px; overflow: auto; flex-shrink: 0;",
                 paste(c("##MODEL", if (isTRUE(input$hand)) input$code else pml_txt()), collapse = "\n"))))
      D <- dat(); ref <- if (D$conv) paste0(sub("\\.csv$", "", basename(D$path)), "_rsnlme.csv  (NONMEM file converted, written at Save)") else D$path
      tags$pre(class = "pk-code", style = "max-height: 480px; overflow: auto; flex-shrink: 0;", paste(mmdl_lines(ref), collapse = "\n")) })
    output$saved <- renderUI({ f <- rv$msg; if (is.null(f)) return(NULL)
      div(class = "alert alert-success py-1 px-2 small mt-2", "Saved: ", lapply(f, function(x) tagList(tags$code(x), tags$br())),
          "Step 3: answer the first questions (dataset, NCA), then choose ", tags$b("Use a model from the library / the Model builder"), ".") })
    output$dl <- downloadHandler(filename = function() paste0(fname(), if (identical(input$view, "sim")) "_SIMULATION.pml" else if (identical(input$view, "mmdl") && is.null(mmdl_state()$problem)) ".mmdl" else ".mdl"),
      content = function(file) writeLines(if (identical(input$view, "sim")) sim_txt() else if (identical(input$view, "mmdl") && is.null(mmdl_state()$problem)) mmdl_lines(dat()$path) else out_lines(), file))

    # ---- LIVE CURVE + SLIDERS: the current PML (drawn, or edited by hand) computed in R (step 3 fast curve),
    # typical values, observed data of the Data tab, one panel per response x stratum
    E3 <- tryCatch(mb_e3(), error = function(e) NULL)
    code_d <- debounce(reactive(input$code), 800)
    cur_lines <- reactive(if (isTRUE(input$hand)) strsplit(code_d() %||% "", "\n", fixed = TRUE)[[1]] else
                            tryCatch(mg_pml(model()), error = function(e) character(0)))
    fx_now <- reactive({ req(E3); fx <- tryCatch(E3$fm_fixefs(cur_lines()), error = function(e) NULL); req(fx)
      fx[!fx$freeze & is.finite(fx$value), , drop = FALSE] })
    sl <- reactiveVal(NULL)                     # list(gen, mgen, fx, sp): the sliders shown
    new_sliders <- function(fx, keep = FALSE, fresh = character(0)) { s <- isolate(sl())
      mv <- stats::setNames(fx$value, fx$name)   # the MODEL's values (to see later which one changed in the model)
      if (keep && !is.null(s)) { cur <- isolate(sl_par()); k <- fx$name %in% setdiff(names(cur), fresh); fx$value[k] <- unlist(cur[fx$name[k]]) }   # moved, not yet written
      sp <- if (nrow(fx)) t(vapply(seq_len(nrow(fx)), function(i) E3$fm_slider_spec(fx$value[i], fx$lower[i], fx$upper[i], fx$name[i]), numeric(4))) else NULL
      sl(list(gen = (s$gen %||% 0L) + 1L, mgen = isolate(rv$gen), fx = fx, sp = sp, mv = mv)) }
    # new sliders when a model is opened or the SET of fixed effects changes (a hand edit adding a fixef, a new flow ...)
    observe({ fx <- fx_now(); g <- rv$gen; s <- isolate(sl())
      if (is.null(s) || !identical(s$mgen, g)) new_sliders(fx)
      else if (!identical(sort(s$fx$name), sort(fx$name))) new_sliders(fx, keep = TRUE)
      else {   # a value changed in the model itself (Parameters table, hand edit, estimates taken): THAT slider follows, the others keep their position
        old <- (s$mv %||% stats::setNames(s$fx$value, s$fx$name))[fx$name]
        ch <- fx$name[abs(fx$value - old) > 1e-9 * pmax(1, abs(old))]
        if (length(ch)) new_sliders(fx, keep = TRUE, fresh = ch) } })
    observeEvent(input$sl_reset, new_sliders(fx_now()))
    sid <- function(s, n) paste0("sl", s$gen, "_", n); vid <- function(s, n) paste0("sv", s$gen, "_", n)
    output$sl_ui <- renderUI({ s <- sl()
      if (is.null(E3)) return(div(class = "text-danger small", "The step 3 script was not found: no live curve."))
      if (is.null(s) || !nrow(s$fx)) return(div(class = "text-muted small", "No fixed effect to tune (all frozen?)."))
      tagList(lapply(seq_len(nrow(s$fx)), function(i) { n <- s$fx$name[i]; v <- s$fx$value[i]; sp <- s$sp[i, ]; lin <- sp[["lin"]] == 1
        div(class = "d-flex align-items-end gap-2",
            div(style = "flex: 1 1 auto; min-width: 0;", class = if (!lin) "pk-logslider" else NULL,
                sliderInput(ns(sid(s, n)), n, min = sp[["min"]], max = sp[["max"]], value = min(max(if (lin) v else log10(v), sp[["min"]]), sp[["max"]]),
                            step = sp[["step"]], ticks = lin, width = "100%")),
            div(style = "flex: 0 0 105px;", numericInput(ns(vid(s, n)), NULL, signif(v, 4), width = "100%"))) }),
        div(class = "pk-btns",
            actionButton(ns("sl_write"), "Write these values into the model", class = "btn-primary btn-sm", icon = icon("check")),
            actionButton(ns("sl_reset"), "Back to the model's values", class = "btn-outline-secondary btn-sm", icon = icon("rotate-left")),
            actionButton(ns("sl_engine"), "Check with the NLME engine", class = "btn-outline-secondary btn-sm", icon = icon("gears"))),
        uiOutput(ns("lf_ui"))) })
    # categorical response: the live curve shows it in the LOGIT domain (predicted logit P(>= k) of the typical subject of each
    # stratum vs the empirical logits of the stratification); this button = the continuous fit of those logits, PK fixed
    output$lf_ui <- renderUI({ f <- fast(); if (inherits(f, "mbfail")) return(NULL)
      # PK only (no categorical / time-to-event / Markov response): the PK pre-fit alone
      if (!length(f$cats) && !length(f$ttes) && is.null(f$mkv)) { if (!length(f$pk_obs) || !length(f$pk_free)) return(NULL)
        return(div(class = "mt-2 p-2 border rounded", style = "background: #f6f8fb;",
          div(class = "small", tags$b("A. Pre-fit the PK"), sprintf(" (in R: about a minute; up to 10 minutes for a large ODE model with many strata, e.g. Michaelis-Menten with IV + oral - the app waits, click once): the typical curve of each stratum fitted to the observed %s (log scale, no random effects). Estimated: %s. ",
                                                                  paste(f$pk_obs, collapse = ", "), paste(f$pk_free, collapse = ", ")),
              "Good starting values for the fit; then Write these values into the model."),
          actionButton(ns("pf_pk"), "A. Pre-fit the PK", class = "btn-outline-primary btn-sm mt-1", icon = icon("capsules")))) }
      if (!is.null(f$mkv)) return(div(class = "mt-2 p-2 border rounded", style = "background: #f6fbf7;",
        div(class = "small", tags$b("Markov process: transition proportions P(state j | state i at the previous record). "),
            "For every stratum and every pair of consecutive records: the subjects in state i at the first record, and the fraction of them in each ",
            "state j at the next one (points, size = number of subjects), against the probability predicted by the model with the slider values ",
            "(lines): the typical subject of the stratum (its doses -> its PK), started in i and carried over the interval with the rates of each ",
            "time (a drug effect makes them change with C). Every combination i -> j, on the proportion scale. Move the sliders until the lines ",
            "follow the points, or pre-fit them: good starting values keep the fit away from a local minimum."),
        tags$ol(class = "small mb-1 ps-3",
          if (length(f$pk_obs)) tags$li(tags$b("A. Pre-fit the PK"), sprintf(" (fast, in R): the typical curve of each stratum fitted to the observed %s. Estimated: %s.",
                                             paste(f$pk_obs, collapse = ", "), paste(f$pk_free, collapse = ", "))),
          tags$li(tags$b("B. Fit the transition proportions"), ", PK fixed at the slider values. First the model rates (averaged over time) are brought to ",
                  "the time scale of the data (rates of the pooled observed transitions), then the proportions are fitted by their multinomial deviance ",
                  "(weights n / predicted, like the chi-square, but robust far from the optimum), with a small pull toward the start for what the data ",
                  "cannot separate (e.g. Emax and EC50 with one dose level). Estimated: ", paste(f$mk_free, collapse = ", "), "."),
          tags$li(tags$b("Write these values into the model"), ", then Run.")),
        div(class = "small text-muted", "Strata: Data tab, 'Stratify the curves by'. Absorbing states (dropout) have no panel: nobody leaves them.",
            if (length(input$lc_sel)) " Only the strata shown are used."),
        div(class = "pk-btns mt-1",
          if (length(f$pk_obs)) actionButton(ns("lm_ab"), "A then B", class = "btn-primary btn-sm", icon = icon("forward")),
          if (length(f$pk_obs)) actionButton(ns("lm_pk"), "A. Pre-fit the PK", class = "btn-outline-primary btn-sm", icon = icon("capsules")),
          actionButton(ns("lm_go"), "B. Fit the transition proportions (PK fixed)", class = if (length(f$pk_obs)) "btn-outline-primary btn-sm" else "btn-primary btn-sm", icon = icon("chart-line"))),
        uiOutput(ns("mk_tp_note")), plotOutput(ns("mk_tp_plot"), height = "auto")))
      tte_box <- if (length(f$ttes)) div(class = "mt-2 p-2 border rounded", style = "background: #f7f6fc;",
        div(class = "small", tags$b("Time-to-event response: survival per stratum. "),
            "The live curve shows the observed Kaplan-Meier of the FIRST event of each stratum (black step) and the predicted POPULATION survival ",
            "(coloured line: the mean of exp(-cumulative hazard) over subjects drawn from the omegas, so the PK variability is included). ",
            "Move the sliders to see the effect of each parameter (simulation only), or fit the hazard to the Kaplan-Meier."),
        tags$ol(class = "small mb-1 ps-3",
          if (length(f$pk_obs)) tags$li(tags$b("A. Pre-fit the PK"), sprintf(" (fast, in R): the typical curve of each stratum fitted to the observed %s (log scale). Estimated: %s.",
                                             paste(f$pk_obs, collapse = ", "), paste(f$pk_free, collapse = ", "))),
          tags$li(tags$b("Fit the hazard to the Kaplan-Meier"), ", PK fixed at the slider values (least squares on S(t) at the KM steps; one to a few minutes). Estimated: ",
                  paste(f$tte_free, collapse = ", "), ". It first SEARCHES the good region: each parameter tried at its value x 0.001 ... x 1000 (2 sweeps), ",
                  "the best kept, then the local fit. If the predicted survival still does not follow the Kaplan-Meier, it says so: then move the sliders yourself."),
          tags$li(tags$b("Write these values into the model"), ", then Run (Laplacian) = the time-to-event model with these initial estimates.")),
        div(class = "small text-muted", "Strata: Data tab, 'Stratify the curves by' (DOSE, regimen, any column).", if (length(input$lc_sel)) " Only the strata shown are used."),
        div(class = "pk-btns mt-1",
          if (length(f$pk_obs)) actionButton(ns("lt_ab"), "A then the hazard", class = "btn-primary btn-sm", icon = icon("forward")),
          if (length(f$pk_obs)) actionButton(ns("lt_pk"), "A. Pre-fit the PK", class = "btn-outline-primary btn-sm", icon = icon("capsules")),
          actionButton(ns("lt_go"), "Fit the hazard to the Kaplan-Meier (PK fixed)", class = "btn-outline-primary btn-sm", icon = icon("chart-line"))),
        # simulation (VPC) of the time to event: settings that exist ONLY for the simulation (never in the fitted model)
        div(class = "mt-2 pt-2 border-top",
          div(class = "small", tags$b("Simulation: Kaplan-Meier VPC"), " (slider values = the parameters; after a fit, write its estimates first). ",
              "Every subject of the data with its own doses and follow-up, new etas per replicate. On a time grid every ", tags$b("precision"),
              " time units: a uniform random number U, an event at the first grid time where the survival since the previous event falls below U, ",
              "then the survival restarts with a new U. The event number is the one chosen under the live curve."),
          div(class = "d-flex gap-2 flex-wrap align-items-end",
            div(style = "width: 110px;", numericInput(ns("ts_nrep"), "Replicates", isolate(input$ts_nrep) %||% 100, min = 10, max = 1000, step = 10)),
            div(style = "width: 150px;", numericInput(ns("ts_dt"), "Precision (time step)", isolate(input$ts_dt) %||% 1, min = 0, step = 0.5)),
            div(style = "width: 240px;", checkboxInput(ns("ts_drop"), "Dropout after the first event (simulation only)", isTRUE(isolate(input$ts_drop))))),
          div(class = "pk-btns",
            actionButton(ns("ts_go"), "Simulate: Kaplan-Meier VPC", class = "btn-primary btn-sm", icon = icon("dice")),
            actionButton(ns("ts_pml"), "PML of the simulation copy", class = "btn-outline-secondary btn-sm", icon = icon("code")),
            actionButton(ns("ts_show"), "Show the last VPC", class = "btn-outline-secondary btn-sm", icon = icon("chart-area")))))
      if (!length(f$cats)) return(tte_box)
      tagList(div(class = "mt-2 p-2 border rounded", style = "background: #f6f9fc;",
        div(class = "small", tags$b("Categorical response: continuous fit of the logits. "),
            "The live curve shows each cumulative logit of the typical subject of every stratum (lines) against the empirical logits ",
            "ln((y + 0.5) / (n - y + 0.5)) of that stratum x time (points). Move the sliders to see the effect (simulation only), or fit them: ",
            "weighted least squares (weight = 1 / variance of each logit), the PK parameters fixed at their slider values (fit the PK first)."),
        tags$ol(class = "small mb-1 ps-3",
          if (length(f$pk_obs)) tags$li(tags$b("A. Pre-fit the PK"), sprintf(" (%s): the typical curve of each stratum fitted to the observed %s (log scale), categorical part left out. Estimated: %s.",
                                             "fast, in R", paste(f$pk_obs, collapse = ", "), paste(f$pk_free, collapse = ", "))),
          if (!isTRUE(input$hand) && mg_has_irt(rv$m)) tags$li(tags$b("B. Continuous fit of the logits, item by item"), " (IRT): the disease progression D frozen at its slider values (Dint, Dslope, DEC50 ...), PK fixed; for each item its a, b and shifts.")
          else tags$li(tags$b("B. Continuous fit of the logits"), ", PK fixed at the slider values. Estimated: ", paste(f$cat_free, collapse = ", "), "."),
          tags$li(tags$b("Write these values into the model"), ", then Run (Laplacian) = the categorical model with these initial estimates.")),
        div(class = "small text-muted", "For a full NLME PK pre-fit instead of A: run the PK model alone first (Run tab), then 'Final estimates of an earlier run'.",
            if (length(input$lc_sel)) " Only the strata shown are used."),
        div(class = "pk-btns mt-1",
          if (length(f$pk_obs)) actionButton(ns("lf_ab"), "A then B", class = "btn-primary btn-sm", icon = icon("forward")),
          if (length(f$pk_obs)) actionButton(ns("lf_pk"), "A. Pre-fit the PK", class = "btn-outline-primary btn-sm", icon = icon("capsules")),
          actionButton(ns("lf_go"), "B. Fit the logits (PK fixed)", class = "btn-outline-primary btn-sm", icon = icon("chart-line")))), tte_box) })
    lf_run <- function(steps) { f <- fast(); req(!inherits(f, "mbfail")); s <- sl(); par <- sl_par(); msg <- character(0); ok <- TRUE
      lab <- c(pk = "A. PK", cat = "B. Logits", tte = "Hazard (Kaplan-Meier)", mkv = "B. Transition proportions (multinomial deviance)")
      # IRT: the continuous fit of the logits ITEM BY ITEM, the disease progression D frozen (only a_j, b_j and the shifts of item j)
      irt <- if (!isTRUE(input$hand) && mg_has_irt(rv$m)) mg_irt_items(rv$m) else character(0)
      if (length(irt) && "cat" %in% steps) { steps <- unlist(lapply(steps, function(s) if (s == "cat") paste0("irt:", irt) else s))
        for (o in irt) lab[[paste0("irt:", o)]] <- sprintf("B. Logits of item %s (D frozen)", o) }
      for (st in steps) { io <- if (startsWith(st, "irt:")) sub("^irt:", "", st) else ""
        ifree <- if (nzchar(io)) { N <- mg_cat_names(rv$m, io); paste0("tv", c(N$a, N$b, N$sh)) } else NULL
        r <- withProgress(message = if (nzchar(io)) sprintf("B. Fitting the logits of item %s (D frozen) ...", io) else switch(st, pk = "A. Pre-fitting the PK (typical curve) ...", cat = "B. Fitting the logits (PK fixed) ...",
                                           tte = "Fitting the hazard to the Kaplan-Meier (PK fixed, about a minute) ...", mkv = "B. Fitting the transition proportions (PK fixed, up to a minute) ..."), value = 0.5,
                          tryCatch(if (nzchar(io)) f$logit_fit(par, only = lc_sel_d(), free = ifree) else switch(st, pk = f$pk_fit(par, only = lc_sel_d()), cat = f$logit_fit(par, only = lc_sel_d()), tte = f$tte_fit(par, only = lc_sel_d()),
                                                                                                             mkv = f$mk_fit(par, only = lc_sel_d())),
                                   error = function(e) e))
        if (inherits(r, "error")) { showNotification(paste(if (nzchar(io)) sprintf("Fit of the logits of item %s:", io) else switch(st, pk = "PK pre-fit:", cat = "Fit of the logits:", tte = "Fit of the hazard:", mkv = "Fit of the transition proportions:"), conditionMessage(r)), type = "error", duration = 10); return() }
        par[names(r$par)] <- as.list(unname(r$par)); ok <- ok && (r$conv == 0 || isTRUE(r$good))
        msg <- c(msg, sprintf("<b>%s</b> (%d points): %s %s -> %s. %s", lab[[st]], r$n, if (st == "mkv") "deviance" else "SSE", signif(r$wsse0, 4), signif(r$wsse, 4),
                              paste(sprintf("%s = %s", names(r$par), signif(r$par, 4)), collapse = ", ")))
        # time to event: the search of the good region (scan + local fit); not found -> the user tries values with the sliders
        if (st == "tte" && !is.null(r$good)) {
          msg <- c(msg, if (isTRUE(r$good)) sprintf("Search of the starting values: %d trials; distance between the predicted and the observed Kaplan-Meier %.3f (good region found).", r$evals, r$rmse)
                        else sprintf(paste0("<b>No good region found</b> (%d trials; distance to the Kaplan-Meier %.3f, should be below 0.08). <b>Play yourself with the initial estimates</b>: ",
                                            "move the sliders of the hazard until the lines follow the Kaplan-Meier (h0 first: the overall fall of the curve; then the drug and time effects), ",
                                            "then 'Fit the hazard' again from there, or Write these values."), r$evals, r$rmse))
          if (!isTRUE(r$good)) ok <- FALSE } }
      for (n in names(par)) if (n %in% s$fx$name) updateNumericInput(session, vid(s, n), value = signif(as.numeric(par[[n]]), 4))
      showNotification(HTML(paste0(paste(msg, collapse = "<br>"), "<br>The sliders show them: <b>Write these values into the model</b> to keep them as initial estimates.")),
                       type = if (ok) "message" else "warning", duration = 20) }
    observeEvent(input$lf_pk, lf_run("pk"))
    observeEvent(input$pf_pk, lf_run("pk"))
    observeEvent(input$lf_go, lf_run("cat"))
    observeEvent(input$lf_ab, lf_run(c("pk", "cat")))
    observeEvent(input$lt_pk, lf_run("pk"))
    observeEvent(input$lt_go, lf_run("tte"))
    observeEvent(input$lt_ab, lf_run(c("pk", "tte")))
    observeEvent(input$lm_pk, lf_run("pk"))
    observeEvent(input$lm_go, lf_run("mkv"))
    observeEvent(input$lm_ab, lf_run(c("pk", "mkv")))
    # Markov: observed vs predicted transition proportions with the slider values (one panel per stratum x from-state)
    mk_tp_cells <- reactive({ f <- fast(); if (inherits(f, "mbfail") || is.null(f$mkv)) return(NULL)
      tryCatch(f$mk_cells(sl_par_d(), only = lc_sel_d()), error = function(e) structure(list(msg = conditionMessage(e)), class = "mbfail")) })
    output$mk_tp_note <- renderUI({ C <- mk_tp_cells(); if (is.null(C)) return(NULL)
      if (inherits(C, "mbfail")) return(div(class = "small text-danger mt-1", "Transition proportions: ", C$msg))
      E <- C$n * pmax(C$pred, 1e-6); x2 <- sum((C$nto - E)^2 / E)
      ins <- abs(C$obs - C$pred) <= 2 * sqrt(pmax(C$pred * (1 - C$pred), 1e-4) / C$n)
      div(class = "small text-muted mt-1", sprintf("%d cells (stratum x from-state x interval) x %d states; chi-square %.4g; observed within 2 binomial SE of the prediction in %.0f %% of them.",
                                              nrow(C) / length(unique(C$to)), length(unique(C$to)), x2, 100 * mean(ins))) })
    output$mk_tp_plot <- renderPlot({ C <- mk_tp_cells(); req(!is.null(C), !inherits(C, "mbfail"), nrow(C))
      X <- mg_mkv_of(rv$m, fast()$mkv$o); nm <- if (!is.null(X)) stats::setNames(sprintf("%s (%s)", X$states, X$codes), X$codes) else NULL
      lab <- function(cd) if (!is.null(nm) && cd %in% names(nm)) nm[[cd]] else cd
      C$panel <- sprintf("%sfrom %s", ifelse(nzchar(C$dose) & C$dose != "no dose", paste0(C$dose, " | "), ""), vapply(C$from, lab, ""))
      C$to <- factor(vapply(C$to, lab, ""), unique(vapply(fast()$mkv$codes, lab, "")))
      ggplot2::ggplot(C, ggplot2::aes(t, colour = to)) + ggplot2::geom_line(ggplot2::aes(y = pred), linewidth = 0.8) +
        ggplot2::geom_point(ggplot2::aes(y = obs, size = n), alpha = 0.7) + ggplot2::scale_size_area(max_size = 3.5) +
        ggplot2::facet_wrap(~panel, ncol = 2, labeller = ggplot2::label_wrap_gen(28)) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 12) +
        ggplot2::theme(legend.position = "bottom", legend.box = "vertical") +
        ggplot2::labs(x = "Time at the end of the interval (since the first dose)", y = "P(state j | state i at the previous record)", colour = "to state j", size = "subjects in i",
                      subtitle = "points = observed proportion; lines = predicted with the slider values") },
      height = function() { C <- mk_tp_cells(); if (is.null(C) || inherits(C, "mbfail")) 1 else 240 * ceiling(length(unique(paste(C$dose, C$from))) / 2) + 150 })
    # time to event: Kaplan-Meier VPC in R (fm_fast_sim$tte_vpc) with the slider values and the omegas of the boxes
    ts_res <- reactiveVal(NULL)
    observeEvent(list(cur_lines(), dat()), ts_res(NULL), ignoreInit = TRUE)
    observeEvent(input$ts_go, { f <- fast(); req(!inherits(f, "mbfail"), length(f$ttes))
      ev <- as.integer(input$lc_ev %||% 1L); nr <- max(10L, min(1000L, as.integer(input$ts_nrep %||% 100L))); dt <- input$ts_dt
      r <- withProgress(message = sprintf("Simulating %d replicates (event %d) ...", nr, ev), value = 0.5,
                        tryCatch(f$tte_vpc(sl_par(), o = f$ttes[1], ev = ev, nrep = nr, dt = if (is.numeric(dt) && dt > 0) dt else NULL,
                                           dropout = isTRUE(input$ts_drop), only = lc_sel_d(), omd = om_par()), error = function(e) e))
      if (inherits(r, "error")) { showNotification(paste("Simulation:", conditionMessage(r)), type = "error", duration = 10); return() }
      ts_res(r); ts_modal() })
    ts_modal <- function() showModal(modalDialog(title = "Time to event: Kaplan-Meier VPC", size = "xl", easyClose = TRUE,
      plotOutput(ns("ts_plot"), height = "auto"), tableOutput(ns("ts_nev")), footer = modalButton("Close")))
    observeEvent(input$ts_show, { if (is.null(ts_res())) showNotification("No VPC yet: click 'Simulate: Kaplan-Meier VPC'.", type = "warning") else ts_modal() })
    output$ts_plot <- renderPlot({ r <- ts_res(); req(r); B <- r$band; O <- r$obs; req(nrow(B))
      ev <- attr(r, "ev"); lv <- unique(B$dose); B$dose <- factor(B$dose, lv); O$dose <- factor(O$dose, lv)
      ggplot2::ggplot() + ggplot2::geom_ribbon(data = B, ggplot2::aes(t, ymin = lo, ymax = hi), fill = "#3a7bd5", alpha = 0.25) +
        ggplot2::geom_line(data = B, ggplot2::aes(t, md), colour = "#3a7bd5", linewidth = 0.8) +
        ggplot2::geom_path(data = O, ggplot2::aes(t, y), colour = "black", linewidth = 0.8) +
        ggplot2::facet_wrap(~dose, ncol = min(5L, length(lv))) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 12) +
        ggplot2::labs(x = if (ev == 1L) "Time since the first dose" else sprintf("Time since the subject's event %d", ev - 1L), y = "Survival (no event)",
                      title = sprintf("Kaplan-Meier VPC, event %d - %d replicates%s%s", ev, attr(r, "nrep"),
                                      if (!is.null(attr(r, "dt"))) sprintf(", precision %s", attr(r, "dt")) else "", if (isTRUE(attr(r, "dropout"))) ", dropout after the first event" else ""),
                      subtitle = "black = observed Kaplan-Meier; blue = simulated median and 5-95 % of the replicates' Kaplan-Meier") },
      height = function() { r <- ts_res(); if (is.null(r)) 1 else 260 * ceiling(length(unique(r$band$dose)) / 5) + 90 })
    output$ts_nev <- renderTable({ r <- ts_res(); req(r); N <- r$nev
      data.frame(Stratum = N$dose, `Events per subject` = N$events, Observed = sprintf("%.0f %%", 100 * N$observed),
                 `Simulated median (5-95 %)` = sprintf("%.0f %% (%.0f - %.0f)", 100 * N$md, 100 * N$lo, 100 * N$hi), check.names = FALSE) },
      striped = TRUE, spacing = "xs", caption = "Number of events per subject: observed fraction of the subjects vs simulated")
    observeEvent(input$ts_pml, { m <- rv$m
      if (isTRUE(input$hand) || !mg_has_tte(m)) { showNotification("The simulation copy is written from the graphical model (time-to-event response needed; a model edited by hand: add the dropout option yourself).", type = "warning", duration = 10); return() }
      txt <- paste(mg_pml(m, sim_dropout = isTRUE(input$ts_drop)), collapse = "\n")
      showModal(modalDialog(title = "PML of the simulation copy", size = "l", easyClose = TRUE,
        div(class = "small text-muted mb-2", HTML(paste0("Fit model + simulation settings", if (isTRUE(input$ts_drop)) ": <code>dropout</code> (no event after the first one)" else "",
            ". event(): the engine simulates the events itself; LL(): its <code>simulate = {...}</code> statement draws u = unif() at each record ",
            "and gives an event when u &lt; 1 - exp(-cumhaz): the records are the time grid (precision). Edit it freely (e.g. another algorithm)."))),
        tags$pre(style = "white-space: pre-wrap; font-size: 12px;", txt), footer = modalButton("Close"))) })
    # residual error start values (one row per response: additive SD and/or proportional SD), next to the sliders
    output$sg_ui <- renderUI({ o <- rv$m$obs; if (!nrow(o)) return(NULL)
      g <- rv$gen
      tagList(div(class = "small fw-bold mt-3", "Residual error (start values)"),
        div(class = "small text-muted mb-1", "Additive SD in the units of the response (e.g. about 10 % of its typical value); proportional SD as a fraction (0.1 = 10 %)."),
        lapply(seq_len(nrow(o)), function(i) { e <- o$err[i]; if (e %in% c("cat", "count", "tte", "markov")) return(NULL)      # categorical / count / time to event / Markov: no residual error
          div(class = "d-flex gap-2 align-items-end flex-wrap",
              div(style = "flex: 0 0 160px;", class = "small pb-2", tags$b(o$name[i]), " ", tags$span(class = "text-muted", names(MB_ERR)[MB_ERR == e])),
              if (e %in% c("add", "comb")) div(style = "flex: 0 0 140px;", numericInput(ns(paste0("sg", g, "_a_", i)), "Additive SD", o$sd[i], min = 0)),
              if (e %in% c("prop", "log", "comb", "pow")) div(style = "flex: 0 0 140px;", numericInput(ns(paste0("sg", g, "_p_", i)), if (e == "pow") "sigma (power error)" else "Proportional SD", o$psd[i], min = 0))) }),
        div(class = "pk-btns", actionButton(ns("sg_write"), "Write the residual SDs into the model", class = "btn-outline-primary btn-sm", icon = icon("check")))) })
    observeEvent(input$sg_write, { m <- rv$m; g <- rv$gen; ch <- 0L
      for (i in seq_len(nrow(m$obs))) {
        a <- input[[paste0("sg", g, "_a_", i)]]; p <- input[[paste0("sg", g, "_p_", i)]]
        if (!is.null(a) && is.finite(a) && a > 0 && a != m$obs$sd[i]) { m$obs$sd[i] <- a; ch <- ch + 1L }
        if (!is.null(p) && is.finite(p) && p > 0 && p != m$obs$psd[i]) { m$obs$psd[i] <- p; ch <- ch + 1L } }
      if (ch) { rv$m <- m; showNotification(sprintf("%d residual SD(s) written into the model (see error(...) in the PML).", ch), type = "message") } })
    # a response with an ADDITIVE error still at the default SD 0.1 while its data are much larger (e.g. a PD response around 100):
    # the start SD becomes about 10 % of its typical observed value (else the fit starts far off and can crawl)
    observe({ D <- dat(); mp <- bmap(); m <- rv$m; if (is.null(D) || !nrow(m$obs)) return()   # also when a response is added later (PD)
      ch <- character(0)
      for (i in seq_len(nrow(m$obs))) { o <- m$obs$name[i]; col <- mp[o]
        if (is.na(col) || !col %in% names(D$d) || m$obs$err[i] != "add" || !isTRUE(abs(m$obs$sd[i] - 0.1) < 1e-12)) next
        y <- suppressWarnings(as.numeric(as.character(D$d[[col]]))); y <- abs(y[is.finite(y) & y != 0])
        if (length(y) < 5) next; md <- stats::median(y); if (md < 5) next
        m$obs$sd[i] <- signif(0.1 * md, 2); ch <- c(ch, sprintf("%s: %s", o, m$obs$sd[i])) }
      if (length(ch)) { isolate(rv$m <- m)
        showNotification(paste0("Residual additive SD started from the data (10 % of the typical value): ", paste(ch, collapse = ", "),
                                ". Change it in Parameters > Residual error or the Responses tab."), type = "message", duration = 10) } })
    # slider <-> value box (the box is the value; small differences = the other side's own move -> no loop)
    sl_obs <- list()
    observeEvent(sl(), { for (o in sl_obs) o$destroy(); sl_obs <<- list(); s <- sl(); if (is.null(s) || !nrow(s$fx)) return()
      for (i in seq_len(nrow(s$fx))) local({ n <- s$fx$name[i]; sp <- s$sp[i, ]; lin <- sp[["lin"]] == 1; st <- sp[["step"]]
        pos <- function(v) if (lin) v else log10(v); S <- sid(s, n); V <- vid(s, n)
        sl_obs[[length(sl_obs) + 1L]] <<- observeEvent(input[[S]], { p <- input[[S]]; v <- input[[V]]; if (is.null(p)) return()
          okv <- !is.null(v) && is.finite(v) && (lin || v > 0)
          if (okv && ((p >= sp[["max"]] - st && pos(v) > sp[["max"]]) || (p <= sp[["min"]] + st && pos(v) < sp[["min"]]))) return()   # typed beyond the range
          if (!okv || abs(pos(v) - p) > 1.5 * st) updateNumericInput(session, V, value = signif(if (lin) p else 10^p, 4)) }, ignoreInit = TRUE)
        sl_obs[[length(sl_obs) + 1L]] <<- observeEvent(input[[V]], { v <- input[[V]]; p <- input[[S]]
          if (is.null(v) || !is.finite(v) || (!lin && v <= 0)) return()
          if (is.null(p) || abs(pos(v) - p) > 1.5 * st) updateSliderInput(session, S, value = min(max(pos(v), sp[["min"]]), sp[["max"]])) }, ignoreInit = TRUE) }) })
    sl_par <- reactive({ s <- sl(); if (is.null(s) || !nrow(s$fx)) return(list())
      v <- vapply(seq_len(nrow(s$fx)), function(i) { x <- input[[vid(s, s$fx$name[i])]]; if (is.null(x) || !is.finite(x)) s$fx$value[i] else x }, 0)
      as.list(stats::setNames(v, s$fx$name)) })
    sl_par_d <- debounce(sl_par, 250)
    strat_col <- reactive({ st <- input$dat_strat; if (is.null(st) || st %in% c(".dose", ".none")) NULL else st })   # ".first" passed on
    fast <- reactive({ req(E3); D <- dat(); mp <- bmap(); if (is.null(D)) return(structure(list(msg = "Choose the dataset in the Data tab."), class = "mbfail"))
      # closed form: the live curve from the differential-equation version of the same model (the fast R curve has no cfMicro)
      l <- if (!isTRUE(input$hand) && identical(mg_opt(rv$m, "closed"), "yes")) tryCatch(mg_pml(mg_set_opt(model(), "closed", "")), error = function(e) character(0)) else cur_lines()
      if (!length(l)) return(structure(list(msg = "No model yet."), class = "mbfail"))
      tryCatch(E3$fm_fast_sim(l, paste0(names(mp), "=", mp), D$d, max_groups = 40L, strat = strat_col()),
               error = function(e) structure(list(msg = conditionMessage(e)), class = "mbfail")) })
    eng <- reactiveVal(NULL)                    # engine curve (when the R curve is not possible) / check result
    observeEvent(list(cur_lines(), dat(), bmap()), eng(NULL), ignoreInit = TRUE)
    lc <- reactive({ f <- fast()
      if (inherits(f, "mbfail")) { e <- eng(); if (!is.null(e$curve)) return(e$curve); return(f) }
      tryCatch(f$curve(sl_par_d(), only = lc_sel_d(), ev = if (length(f$ttes)) as.integer(input$lc_ev %||% 1L) else 1L),
               error = function(e) structure(list(msg = conditionMessage(e)), class = "mbfail")) })
    lc_sel_d <- debounce(reactive(input$lc_sel), 600)
    # time to event: which event number the Kaplan-Meier shows (1 = first event; k = time since each subject's event k - 1)
    output$lc_ev_ui <- renderUI({ f <- fast(); if (inherits(f, "mbfail") || !length(f$ttes)) return(NULL)
      N <- tryCatch(f$tte_n(f$ttes[1]), error = function(e) NULL)
      ch <- if (is.null(N)) c("1" = 1L) else stats::setNames(N$k, sprintf("event %d: %d subjects at risk, %d had it", N$k, N$at_risk, N$events))
      cur <- isolate(input$lc_ev); if (is.null(cur) || !cur %in% ch) cur <- 1L
      tagList(div(class = "d-flex gap-2 align-items-end",
          div(style = "width: 330px;", selectInput(ns("lc_ev"), "Time to event: which event number to check", ch, cur)),
          div(class = "small text-muted mb-3", "1 = first event; 2, 3 ... = the time from each subject's previous event (clock reset to 0), ",
              "only the subjects who had it. A hazard that changes with time or exposure shows as a misfit at later events.")),
        if (!is.null(N)) div(class = "small text-muted mb-2", sprintf("At most %d events per subject (%d subject%s). A stratum with nobody at risk for the chosen event shows no curve.",
                                                                      max(N$k), N$events[nrow(N)], if (N$events[nrow(N)] == 1) "" else "s"))) })
    # first-dose window: per subject, the time from its 1st dose to its 2nd dose (ADDL > 0 on the 1st dose row -> II;
    # one dose only -> Inf); names = subject id (as in the curve's observed data)
    lc_ends <- reactive({ D <- dat(); mp <- bmap(); if (is.null(D) || is.na(mp["id"]) || is.na(mp["time"])) return(NULL)
      d <- D$d; num <- function(v) suppressWarnings(as.numeric(as.character(v)))
      dn <- intersect(map_m()$doses$cmt, names(mp)); dc <- unique(stats::na.omit(unname(mp[dn]))); dc <- dc[dc %in% names(d)]
      if (!length(dc)) return(NULL)
      id <- as.character(d[[mp[["id"]]]]); tt <- num(d[[mp[["time"]]]])
      am <- Reduce(`+`, lapply(dc, function(k) { a <- num(d[[k]]); ifelse(is.na(a) | a <= 0, 0, 1) }))
      ad <- if (!is.na(mp["ADDL"]) && mp[["ADDL"]] %in% names(d)) num(d[[mp[["ADDL"]]]]) else rep(0, nrow(d))
      ii <- if (!is.na(mp["II"]) && mp[["II"]] %in% names(d)) num(d[[mp[["II"]]]]) else rep(0, nrow(d))
      w <- which(am > 0 & !is.na(tt)); if (!length(w)) return(NULL)
      sp <- split(w, id[w])
      vapply(sp, function(r) { r <- r[order(tt[r])]; t1 <- tt[r[1]]
        e2 <- if (isTRUE(ad[r[1]] > 0) && isTRUE(ii[r[1]] > 0)) ii[r[1]] else Inf
        u <- unique(tt[r]); if (length(u) > 1) e2 <- min(e2, u[2] - t1); e2 }, 0) })
    lc_win <- reactive({ m <- input$lc_win %||% "all"
      list(mode = m, ends = if (m == "first") lc_ends() else NULL, t0 = input$lc_t0, t1 = input$lc_t1) })
    observe({ f <- fast(); ch <- if (!inherits(f, "mbfail")) f$groups else { cu <- lc(); if (inherits(cu, "mbfail")) return(); unique(c(cu$dose, attr(cu, "obs")$dose)) }
      cur <- isolate(input$lc_sel); if (!identical(sort(ch), sort(isolate(lc_choices())))) { lc_choices(ch)
        updateSelectizeInput(session, "lc_sel", choices = ch, selected = intersect(cur, ch)) } })
    lc_choices <- reactiveVal(character(0))
    # typed strata ("DOSE=20,40,60,80", "20, 40", "dose 20") -> the strata names ("DOSE 20" ...): matched on the whole name,
    # on the value after the column name, or numerically (20 = 20.0)
    observeEvent(input$lc_sel, { s <- input$lc_sel; g <- lc_choices(); if (!length(s) || !length(g) || all(s %in% g)) return()
      x <- trimws(unlist(strsplit(s, "[,;]"))); x <- trimws(sub("^[^=]*=", "", x)); x <- x[nzchar(x)]
      gv <- sub("^\\S+\\s+", "", g); num <- function(v) suppressWarnings(as.numeric(v))
      gn <- num(sub("^[^0-9.]*([0-9]+(\\.[0-9]+)?).*$", "\\1", gv))        # first number of the stratum ("Aa 30 x14" -> 30)
      hit <- unique(unlist(lapply(x, function(z) { k <- which(toupper(g) == toupper(z) | toupper(gv) == toupper(z))
        if (!length(k) && !is.na(num(z))) k <- which(!is.na(gn) & abs(gn - num(z)) < 1e-9); g[k] })))
      bad <- x[!vapply(x, function(z) any(toupper(c(g, gv)) == toupper(z)) || any(abs(gn - num(z)) < 1e-9, na.rm = TRUE), TRUE)]
      if (length(bad)) showNotification(paste0("Not a stratum: ", paste(bad, collapse = ", "), ". Strata: ", paste(utils::head(g, 15), collapse = ", "),
                                               if (length(g) > 15) " ..." else ""), type = "warning", duration = 8)
      updateSelectizeInput(session, "lc_sel", choices = g, selected = hit) }, ignoreNULL = FALSE)
    # between-subject variability: one box per eta (omega = its variance), from the ranef(...) of the PML (also hand-edited);
    # the band = 5 - 95 % of 200 simulated subjects (etas drawn from these omegas) around the typical curve
    om_now <- reactive({ f <- fast(); if (inherits(f, "mbfail") || !length(f$omega)) NULL else diag(f$omega) })
    om_g <- reactiveVal(0L)
    output$om_ui <- renderUI({ o <- om_now(); if (is.null(o)) return(NULL); g <- isolate(om_g()) + 1L; isolate(om_g(g))
      tagList(div(class = "small fw-bold mt-3", "Between-subject variability (omega = variance of each eta)"),
        div(class = "small text-muted mb-1", HTML(paste0("Tick <b>5-95 % band of simulated subjects</b> under the live curve to see the effect of these values. ",
            "For a parameter = tv &times; exp(eta), omega 0.1 is about 32 % CV; for a parameter on the logit scale (e.g. logitImax) the eta is added to the logit."))),
        div(class = "d-flex gap-2 flex-wrap", lapply(names(o), function(n)
          div(style = "flex: 0 0 125px;", numericInput(ns(paste0("om", g, "_", n)), n, signif(o[[n]], 4), min = 0, step = 0.01)))),
        div(class = "pk-btns", actionButton(ns("om_write"), "Write the omegas into the model", class = "btn-outline-primary btn-sm", icon = icon("check")))) })
    om_par <- reactive({ o <- om_now(); if (is.null(o)) return(NULL); g <- om_g()
      vapply(names(o), function(n) { x <- input[[paste0("om", g, "_", n)]]; if (is.null(x) || !is.finite(x) || x < 0) o[[n]] else x }, 0) })
    om_par_d <- debounce(om_par, 300)
    bandr <- reactive({ if (!isTRUE(input$lc_band)) return(NULL); f <- fast(); if (inherits(f, "mbfail")) return(NULL)
      tryCatch(f$band(sl_par_d(), om_par_d(), only = lc_sel_d()), error = function(e) structure(list(msg = conditionMessage(e)), class = "mbfail")) })
    # tab 7 "Use these starting values in the Model builder": a, b (DE), ec50, Kin, shifts d, e ... -> the parameters of the
    # categorical response (the one on the same data column, else the only / first one); names of the deck = names of the builder
    if (!is.null(cat_start)) observeEvent(cat_start(), { S <- cat_start(); if (is.null(S$vals)) return()
      if (isTRUE(input$hand)) { showNotification("The model is edited by hand: set the starting values in its fixef() lines (or go back to the graphical model and send them again).", type = "warning", duration = 10); return() }
      m <- rv$m; co <- m$obs$name[m$obs$err == "cat"]
      if (!length(co)) { showNotification("No categorical response in the model yet: add it (Responses > Ordered categorical), then click the button of tab 7 again.", type = "warning", duration = 10); return() }
      o <- if (!is.null(S$lev) && S$lev %in% co) S$lev else co[1]; N <- mg_cat_names(m, o)
      if (N$K != S$K) { showNotification(sprintf("Tab 7 has %d levels, the response %s of the model has %d: not applied.", S$K + 1L, o, N$K + 1L), type = "error", duration = 10); return() }
      v <- S$vals; nm <- c(a = N$a, b = N$b, DE = N$b, ec50 = N$ec50, Kin = N$kin)
      sh <- c("d", "e", "f", "g", "h", "j", "k", "l", "m", "n", "o"); sh <- if (N$K - 1L > length(sh)) paste0("s", seq_len(N$K - 1L)) else sh[seq_len(max(N$K - 1L, 0L))]
      nm <- c(nm, stats::setNames(N$sh, sh))   # tab 7 shift names (d, e ...) -> the builder's (d, e ... + response suffix)
      pv <- mg_params(m)$name; done <- character(0)
      for (p in names(v)) { tg <- nm[p]; if (is.na(tg) || !tg %in% pv || !is.finite(v[[p]])) next
        m <- mg_set_par(m, tg, value = signif(v[[p]], 4)); done <- c(done, sprintf("%s = %s", tg, signif(v[[p]], 4))) }
      if (!length(done)) { showNotification("None of the parameters of tab 7 is in the model (check the drug effect of the categorical response).", type = "warning", duration = 10); return() }
      rv$m <- m; rv$gen <- rv$gen + 1L
      fe <- if (identical(S$form, "latent") && !identical(N$eff, "latent")) " Note: tab 7 used the LATENT model but the response uses a direct effect (Kin not used)." else
            if (!identical(S$form, "latent") && identical(N$eff, "latent")) " Note: tab 7 used a DIRECT effect but the response is latent." else ""
      showNotification(paste0("Starting values of ", o, " set from tab 7: ", paste(done, collapse = ", "), ".", fe), type = "message", duration = 12) }, ignoreInit = TRUE)
    observeEvent(input$om_write, { o <- om_par(); if (!length(o)) return()
      if (isTRUE(input$hand)) { l <- strsplit(input$code %||% "", "\n", fixed = TRUE)[[1]]
        updateTextAreaInput(session, "code", value = paste(E3$fm_set_omegas(l, o), collapse = "\n"))
        showNotification("Omegas written into ranef(...) (hand-edited code).", type = "message"); return() }
      m <- model(); pv <- mg_params(m); done <- character(0)
      for (n in names(o)) { p <- sub("^n", "", n); i <- match(p, pv$name); if (is.na(i) || !isTRUE(pv$eta[i])) next
        old <- pv$omega[i]; v <- o[[n]]; if (isTRUE(abs(v - old) < 1e-12)) next
        if (nrow(m$ocov %||% mg_empty()$ocov) && is.finite(old) && old > 0) {       # a block: the correlations are kept
          k <- m$ocov$a == p | m$ocov$b == p; m$ocov$value[k] <- m$ocov$value[k] * sqrt(v / old) }
        m <- mg_set_par(m, p, omega = v); done <- c(done, n) }
      if (!length(done)) { showNotification("No omega changed.", type = "message"); return() }
      rv$m <- m; rv$gen <- rv$gen + 1L
      showNotification(paste("Omegas set:", paste(done, collapse = ", ")), type = "message") })
    lc_pd <- reactive({ cu <- lc(); req(!inherits(cu, "mbfail"), NROW(cu) > 0 || NROW(attr(cu, "obs")) > 0)      # Markov alone: no curve, the transition plot follows the sliders
      b <- bandr(); if (!is.null(b) && !inherits(b, "mbfail")) attr(cu, "band") <- b
      pan <- input$lc_pan %||% "grid"; if (identical(input$dat_strat, ".none") && pan == "grid") pan <- "resp"
      mb_curve_plot(cu, pan, input$lc_sel, isTRUE(input$lc_log), input$lc_show %||% "both", win = lc_win(), xfit = isTRUE(input$lc_xfit), yfit = input$lc_yfit %||% "row",
        xlab = local({ u <- dat_units()[bmap()["time"]]; paste0("Time since the first dose (of the stratum)", if (isTRUE(nzchar(u))) paste0(", ", u)) }),
        yunit = local({ b <- bmap(); o <- intersect(map_m()$obs$name, names(b)); stats::setNames(dat_units()[b[o]], o) })) })
    output$lc_plot <- renderPlot(lc_pd()$g, height = function() tryCatch(lc_pd()$h, error = function(e) 1))
    output$lc_msg <- renderUI({ f <- fast(); e <- eng()
      if (!isTRUE(input$hand) && mg_has_markov(rv$m) && inherits(f, "mbfail"))     # Markov: the check is the transition table, not a curve
        return(div(class = "alert alert-info py-1 px-2 small mb-2", tags$b("Markov process: "),
                   "the initial rates come from the observed transitions (matrix logarithm of the transition matrix). Check them in Responses > Markov: ",
                   "observed transition proportions vs predicted with the current values (blue), and 'Simulate: Markov VPC' (the simulation PML)."))
      if (inherits(f, "mbfail") && is.null(e$curve))
        return(div(class = "alert alert-warning py-1 px-2 small mb-2", tags$b("No live curve: "), f$msg,
                   if (!is.null(dat())) tagList(tags$br(), "Click ", tags$b("Check with the NLME engine"), " (Parameters tab) to draw the curve with the engine.")))
      b <- bandr()
      tagList(if (inherits(f, "mbfail")) div(class = "alert alert-info py-1 px-2 small mb-2", "Curve drawn by the NLME engine (the R curve cannot compute: ", f$msg, ")"),
              if (isTRUE(input$lc_band) && (inherits(f, "mbfail") || inherits(b, "mbfail")))
                div(class = "alert alert-warning py-1 px-2 small mb-2", tags$b("No band: "), if (inherits(b, "mbfail")) b$msg else "it needs the live R curve."),
              if (!is.null(e$msg)) div(class = paste("alert py-1 px-2 small mb-2", if (isTRUE(e$ok)) "alert-success" else "alert-warning"), e$msg)) })
    # the NLME engine (about 10 s): checks the R curve, or draws the curve when R cannot
    observeEvent(input$sl_engine, { D <- dat(); mp <- bmap()
      if (is.null(D)) { showNotification("Choose the dataset first (Data tab).", type = "warning"); return() }
      if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) { showNotification("Certara.RsNLME is not installed.", type = "error"); return() }
      df <- D$path
      if (D$conv) { df <- file.path(tempdir(), paste0(sub("\\.csv$", "", basename(D$path)), "_rsnlme.csv")); utils::write.csv(D$d, df, row.names = FALSE, na = ".", quote = FALSE) }
      tmpl <- c(paste0("##DATA ", basename(df)), "", map_block(mp), "", "##MODEL", cur_lines(), "",
                "##ESTARGS", "sort=FALSE method=FOCE-ELS ODE=DVERK", "")
      wroot <- file.path(Sys.getenv("TEMP", tempdir()), sprintf("mbprev_%d", Sys.getpid()))
      par <- sl_par(); f <- fast()
      r <- withProgress(message = "NLME engine: computing the curve (about 10 s) ...", value = 0.5,
                        tryCatch(E3$fm_engine_preview(par, tmpl, normalizePath(df, winslash = "/"), wroot), error = function(e) e))
      if (inherits(r, "error")) { eng(list(msg = paste("Engine:", conditionMessage(r)), ok = FALSE)); return() }
      if (inherits(f, "mbfail")) { attr(r, "obs")$dose <- as.character(attr(r, "obs")$dose); r$dose <- as.character(r$dose)
        eng(list(curve = r, msg = "Engine curve at the current values (x = time after dose; panels = dose). Change values, then check again.", ok = TRUE)); return() }
      dif <- tryCatch(f$check(attr(r, "rows"), par), error = function(e) NA)
      eng(list(msg = if (is.finite(dif) && dif <= 2) sprintf("The live R curve = the NLME engine (max difference %s %%).", signif(dif, 2))
                     else sprintf("The live R curve differs from the NLME engine (%s %%): trust the engine (check the model / mapping).", signif(dif, 3)),
               ok = is.finite(dif) && dif <= 2)) })
    # the slider values become the initial values (fixef) of the model: parameter table / proportional SDs, or the hand-edited PML
    observeEvent(input$sl_write, { par <- sl_par(); if (!length(par)) return()
      if (isTRUE(input$hand)) { l <- strsplit(input$code %||% "", "\n", fixed = TRUE)[[1]]
        updateTextAreaInput(session, "code", value = paste(E3$fm_set_fixefs(l, par), collapse = "\n"))
        showNotification("Values written into the PML (hand-edited code).", type = "message"); return() }
      m <- model(); pv <- mg_params(m); done <- character(0); cfx <- mg_cov_model(m, pv)$fx$name
      for (n in names(par)) { b <- sub("^tv", "", n); v <- as.numeric(par[[n]])
        if (n %in% cfx) { m <- mg_set_par(m, n, value = v); done <- c(done, n) }                     # covariate effect
        else if (b %in% pv$name) { m <- mg_set_par(m, b, value = v); done <- c(done, b) }
        else { o <- which(mg_msd(m$obs$name) == b); if (length(o)) { m$obs$psd[o] <- v; done <- c(done, b) } } }
      rv$m <- m; rv$gen <- rv$gen + 1L
      showNotification(paste("Initial values set:", paste(done, collapse = ", ")), type = "message") })

    # ---- RUN FROM HERE: .mdl + .mmdl + dataset in <PK_workflow>/builder_runs/<model name>; step 3 (tab 3) fits it with
    # fm_run_existing (the same engine as "run it now" in step 3: estimates + SE, GOF, VPC, FINAL folder)
    run_dir <- reactive(file.path(MB_RUNS, fname()))
    run_problems <- reactive({ D <- dat(); if (is.null(D)) return("Choose the dataset in the Data tab.")
      mp <- bmap(); it <- map_items(); p <- character(0)
      if (!isTRUE(input$hand)) p <- c(p, chk()$errors)
      miss <- setdiff(names(it)[!names(it) %in% MB_OPTIONAL], names(mp))
      if (length(miss)) p <- c(p, paste("Not mapped yet (Data tab):", paste(it[miss], collapse = ", ")))
      p <- c(p, mb_dosing_problem(mp))
      if (mb_has_cat(rv$m) && !(input$run_method %||% "FOCE-ELS") %in% c("Laplacian", "Naive-Pooled"))
        p <- c(p, "A categorical response (multi) needs the Laplacian method (random effects) or Naive-Pooled (no random effect): FOCE is refused by the engine and QRPEM / IT2S-EM do not honour the bounds (shifts > 0). Run tab, Estimation method.")
      if ((mg_has_hazard(rv$m) || mg_has_bql(rv$m)) && (input$run_method %||% "FOCE-ELS") %in% c("FOCE-ELS", "FOCE-LB", "FO"))
        p <- c(p, "A count, time-to-event, Markov or BQL (censored) response is not Gaussian: FOCE-ELS / FOCE-LB / FO are not used. Use Laplacian (random effects), QRPEM, or Naive-Pooled (no random effect). Run tab, Estimation method.")
      p <- c(p, mb_long_path(MB_RUNS, fname()))
      if (is.null(run_req)) p <- c(p, "Running needs the whole app (step 3 tab).")
      if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) p <- c(p, "Certara.RsNLME is not installed.")
      p })
    # step 3 (tab 3) waits for an answer (standard errors, GOF, VPC ... after a fit): say it here, the run does not go on by itself
    output$s3_wait <- renderUI({ if (is.null(s3_state) || !identical(s3_state(), "waiting")) return(NULL)
      div(class = "alert alert-warning py-1 px-2 small mb-2", icon("circle-question"), tags$b(" Tab 3 is waiting for your answer: "),
          "the run goes on only after you answer there (3 Model, bottom left: standard errors, GOF, VPC ...). The defaults are fine.") })
    output$run_check <- renderUI({ p <- run_problems()
      if (length(p)) div(class = "alert alert-warning py-1 px-2 small mb-2", tags$b("Before running: "), tags$ul(class = "mb-0", lapply(p, tags$li)))
      else div(class = "text-success small mb-2", icon("check"), sprintf(" Ready: model '%s' with %s.", fname(), basename(dat()$path))) })
    put_data <- function(rd) { D <- dat()          # the dataset next to the .mmdl (a NONMEM file: converted)
      df <- file.path(rd, if (D$conv) paste0(sub("\\.csv$", "", basename(D$path)), "_rsnlme.csv") else basename(D$path))
      if (D$conv) utils::write.csv(D$d, df, row.names = FALSE, na = ".", quote = FALSE)
      else if (!identical(normalizePath(df, winslash = "/", mustWork = FALSE), D$path)) file.copy(D$path, df, overwrite = TRUE)
      cat_data(df, rd) }
    # categorical responses: a copy of the dataset with the level columns recoded 0, 1, 2 ... (<data>_cat.csv) and the map
    # (CATEGORY_MAP.csv + READ_ME_CATEGORIES.txt: code used by the model -> level of your data) next to it; the original is not touched
    cat_data <- function(df, rd) { m <- rv$m; if (isTRUE(input$hand) || !mb_has_cat(m)) return(df)
      d0 <- utils::read.csv(df, check.names = FALSE, na.strings = c(".", "NA", ""), stringsAsFactors = FALSE)
      R <- mb_cat_recode(m, d0, bmap()); if (is.null(R$maps)) return(df)
      if (all(R$maps$original == R$maps$code)) return(df)                     # already 0, 1, 2 ...
      out <- if (isTRUE(R$coded)) df else file.path(rd, paste0(sub("\\.csv$", "", basename(df)), "_cat.csv"))   # the recoded copy itself: used as it is
      if (!isTRUE(R$coded)) utils::write.csv(R$d, out, row.names = FALSE, na = ".", quote = FALSE)
      utils::write.csv(R$maps, file.path(rd, "CATEGORY_MAP.csv"), row.names = FALSE)
      writeLines(c("CATEGORICAL RESPONSES - levels recoded for the PML multi() statement (it needs 0, 1, 2 ...)",
                   if (isTRUE(R$coded)) sprintf("Dataset used by the model: %s (already recoded)", basename(out))
                   else sprintf("Dataset used by the model: %s (a copy of %s with the level columns recoded; your file is unchanged)", basename(out), basename(df)), "",
                   "code in the model  ->  level in your data", unlist(lapply(split(R$maps, R$maps$response), function(z)
                     c(paste0("  ", z$response[1], " (column ", z$column[1], "):"), sprintf("    %d  ->  %s", z$code, format(z$original))))), "",
                   "P(level >= k) in the model output means P(your level >= the level coded k); predicted categories / VPC levels are codes: read them with this table."),
                 file.path(rd, "READ_ME_CATEGORIES.txt"))
      showNotification(HTML(paste0("Levels recoded for multi(): ", paste(sprintf("%s %s&rarr;%d", R$maps$response, R$maps$original, R$maps$code), collapse = ", "),
                                   ". Map saved as CATEGORY_MAP.csv next to the run.")), type = "message", duration = 12)
      out }
    # a categorical response (multi): Laplacian when the model has random effects, Naive-Pooled when it has none.
    # FOCE-ELS / FOCE-LB / FO are refused by the engine; QRPEM / IT2S-EM do not honour parameter bounds (the shifts d, e > 0) -> crashes
    observe({ m <- rv$m; if (isTRUE(input$hand) || !mb_has_cat(m)) return(); me <- input$run_method %||% "FOCE-ELS"
      new <- if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled"
      if (me == new) return()
      updateSelectInput(session, "run_method", selected = new)
      showNotification(sprintf("Categorical response: estimation method set to %s (%s). %s is not used with multi().", new,
                               if (new == "Laplacian") "the model has random effects" else "no random effect", me), type = "message", duration = 8) })
    # a count response: FOCE-ELS / FOCE-LB / FO are refused by the engine (not Gaussian) -> Laplacian (random effects) or Naive-Pooled (none);
    # QRPEM is allowed (chosen by the user)
    observe({ m <- rv$m; if (isTRUE(input$hand) || !(mg_has_hazard(m) || mg_has_bql(m)) || mb_has_cat(m)) return(); me <- input$run_method %||% "FOCE-ELS"
      new <- if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled"
      if (!me %in% c("FOCE-ELS", "FOCE-LB", "FO") && !(me == "Laplacian" && new == "Naive-Pooled") && !(me == "Naive-Pooled" && new == "Laplacian")) return()   # Laplacian needs random effects; Naive-Pooled ignores them
      updateSelectInput(session, "run_method", selected = new)
      showNotification(sprintf("Count / time-to-event / Markov / BQL response: estimation method set to %s (%s). %s is not used for these data.", new,
                               if (new == "Laplacian") "the model has random effects" else "no random effect", me), type = "message", duration = 8) })
    # np = TRUE: the nonparametric step of the Run tab is added (only for the fit of the Run tab and its saved .mmdl;
    # the covariate search, scenarios and automatic routes fit many models and do not need it)
    run_settings <- function(np = FALSE) { cores <- max(1L, as.integer(input$run_cores %||% 1))
      est <- paste0(c("sort", "method", "numIterations", "ODE", "stdErr", "fastOptimization"), "=",
                    c(if (isTRUE(input$run_sort) && (is.null(bmap()) || is.na(bmap()["RESET"]))) "TRUE" else "FALSE", input$run_method %||% "FOCE-ELS", max(0L, as.integer(input$run_iter %||% 1000)), input$run_ode %||% "DVERK",
                      input$run_se %||% "Fisher-Score", if (isTRUE(input$run_fast)) "TRUE" else "FALSE"), collapse = " ")
      npi <- max(0L, suppressWarnings(as.integer(input$run_np %||% 0)), na.rm = TRUE)          # nonparametric step after the fit
      if (np && npi > 0L && !identical(input$run_method, "Naive-Pooled")) est <- paste0(est, " numIterNonParametric=", npi)
      list(cores = cores, mode = if (cores > 1L) "LOCAL_MPI" else "None", est = est) }
    # SEQUENTIAL FIT: the stages of the responses (read from the PML, so a model edited by hand works too)
    seq_obs <- reactive({ l <- tryCatch(out_lines(), error = function(e) NULL); if (is.null(l)) return(NULL)
      tryCatch(E3$fm_seq_obs(l), error = function(e) NULL) })
    seq_id <- function(o) paste0("seq_st_", gsub("[^A-Za-z0-9_]", "_", o))
    output$run_seq_stages <- renderUI({ O <- seq_obs()
      if (is.null(O) || nrow(O) < 2L) return(div(class = "small text-danger", "The model has fewer than 2 responses: nothing to fit sequentially."))
      n <- nrow(O); lab <- c(observe = "continuous", multi = "categorical", count = "count", event = "time to event", LL = "own likelihood", ordinal = "ordinal")
      div(class = "d-flex flex-wrap gap-2", lapply(seq_len(n), function(i) { id <- seq_id(O$name[i]); cur <- isolate(input[[id]])
        div(style = "width: 150px;", selectInput(ns(id), sprintf("%s (%s)", O$name[i], lab[[O$kind[i]]] %||% O$kind[i]), stats::setNames(seq_len(n), paste("stage", seq_len(n))),
                                                 if (!is.null(cur) && cur %in% seq_len(n)) cur else if (i == 1L) 1L else 2L)) })) })
    seq_stages <- reactive({ O <- seq_obs(); if (is.null(O) || nrow(O) < 2L) return(NULL)
      k <- vapply(O$name, function(o) as.integer(input[[seq_id(o)]] %||% NA), 1L); if (anyNA(k)) return(NULL)
      unname(lapply(sort(unique(k)), function(s) O$name[k == s])) })
    seq_state <- reactive({ if (!identical(input$run_pkpd, "seq")) return(NULL)
      st <- seq_stages(); if (is.null(st)) return("Give each response its stage (the model needs at least 2 responses).")
      if (length(st) < 2L) return("All the responses are in the same stage = the simultaneous fit: give at least one response another stage.")
      ff <- if (isTRUE(input$run_seq_first)) input$run_pkfit %||% "" else ""
      if (isTRUE(input$run_seq_first) && (!nzchar(ff) || !file.exists(file.path(ff, "posthoc.csv")))) return("Choose the finished fit of stage 1 (a fit folder with posthoc.csv).")
      list(stages = st, first_fit = ff) })
    output$run_seq_info <- renderUI({ S <- seq_state(); if (is.null(S)) return(NULL)
      if (is.character(S)) return(div(class = "alert alert-warning py-1 px-2 small", S))
      l <- tryCatch(out_lines(), error = function(e) NULL); if (is.null(l)) return(NULL)
      ipp <- character(0)
      if (nzchar(S$first_fit)) { ph <- tryCatch(names(utils::read.csv(file.path(S$first_fit, "posthoc.csv"), nrows = 1, check.names = FALSE)), error = function(e) character(0))
        g1 <- tryCatch(E3$fm_seq_stage(l, S$stages[[1]]), error = function(e) NULL); ipp <- intersect(g1$stparms, ph) }
      rows <- lapply(seq_along(S$stages), function(k) { ob <- S$stages[[k]]
        G <- tryCatch(E3$fm_seq_stage(l, ob, ipp), error = function(e) e)
        if (inherits(G, "error")) return(tags$li(sprintf("Stage %d (%s): cannot cut the model - %s", k, paste(ob, collapse = " + "), conditionMessage(G))))
        meth <- if (!G$has_eta) "Naive-Pooled" else if (G$nongauss) "Laplacian" else input$run_method %||% "FOCE-ELS"
        it <- tags$li(tags$b(sprintf("Stage %d: %s", k, paste(ob, collapse = " + "))),
                      if (k == 1L && nzchar(S$first_fit)) sprintf(" - taken from %s (not run again): post hoc of %s", basename(S$first_fit), paste(ipp, collapse = ", "))
                      else tagList(sprintf(" - estimated: %s", if (length(G$stparms)) paste(G$stparms, collapse = ", ") else "(no structural parameter)"),
                                   if (length(G$ipp)) sprintf("; fixed per subject (post hoc): %s", paste(G$ipp, collapse = ", ")),
                                   sprintf("; method %s", meth)))
        if (!(k == 1L && nzchar(S$first_fit))) ipp <<- union(ipp, G$stparms)
        it })
      div(class = "alert alert-info py-1 px-2 small", tags$b("Sequential fit, in this order:"), tags$ol(class = "mb-1", rows),
          "Each stage gets its own .mmdl + dataset (the post hoc values as columns) in the run folder <model>_seq, runs in tab 3 one after the other ",
          "(GOF, SE and VPC asked for each stage). The -2LL of a stage counts only its own responses (not comparable with the simultaneous fit).") })
    observeEvent(input$run_go, { pr <- run_problems(); if (length(pr)) { showNotification(pr[1], type = "error", duration = 8); return() }
      S <- seq_state(); if (is.character(S)) { showNotification(S, type = "error", duration = 10); return() }
      mp <- bmap(); stem <- fname(); rd <- run_dir()
      if (!is.null(S)) { stem <- paste0(stem, "_seq"); rd <- file.path(MB_RUNS, stem) }
      dir.create(rd, recursive = TRUE, showWarnings = FALSE)
      rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return()
      l <- out_lines(); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
      # sequential: the FULL model is written as <model>_seq.mmdl; step 3 fm_seq_run cuts and runs one stage after the other
      RS <- run_settings(np = is.null(S)); cores <- RS$cores; mode <- RS$mode; est <- RS$est
      mmdl <- file.path(rd, paste0(stem, ".mmdl")); json <- file.path(rd, paste0(stem, "_nlme_host.json"))
      writeLines(l, file.path(rd, paste0(stem, ".mdl")))
      writeLines(c(paste0("##Author: ", Sys.getenv("USERNAME", "consultant")),
                   mb_cores_desc(stem, "drawn in the Model builder, run", RS),
                   based_on_line(stem), "", paste0("##DATA ", basename(df)), "",
                   map_block(mp), "", "##MODEL", l, "", tables_block(), "##ESTARGS", est, ""), mmdl)
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      # dose points / observations are never VPC strata; a model edited as TEXT: read them from the text (the graph behind it
      # does not have them - ITEM1..3 of an IRT model were offered as strata)
      io <- if (isTRUE(input$hand)) tryCatch(mb_pml_io(strsplit(input$code %||% "", "\n", fixed = TRUE)[[1]]), error = function(e) NULL) else NULL
      excl <- unname(mp[intersect(names(mp), c(rv$m$doses$cmt, rv$m$obs$name, io$doses, io$obs, MB_OPTIONAL))])
      main <- if (is.null(S)) sprintf(paste0("{ writeLines(host_json_lines(%dL, %s), %s); ",
                             "fm_run_existing(%s, json = %s, host = list(cores = %dL, mode = %s), data_path = %s, idcol = %s, tcol = %s, yscale = 'Both', excl = %s) }"),
                      cores, dq(mode), dq(json), dq(mmdl), dq(json), cores, dq(mode), dq(df), dq(mp[["id"]]), dq(mp[["time"]]), dq(excl))
        else sprintf(paste0("{ writeLines(host_json_lines(%dL, %s), %s); ",
                            "fm_seq_run(%s, json = %s, host = list(cores = %dL, mode = %s), stages = %s, first_fit = %s, data_path = %s, idcol = %s, tcol = %s, ",
                            "yscale = 'Both', excl = %s) }"),
                     cores, dq(mode), dq(json), dq(mmdl), dq(json), cores, dq(mode), dq(S$stages), dq(if (nzchar(S$first_fit)) S$first_fit else NULL),
                     dq(df), dq(mp[["id"]]), dq(mp[["time"]]), dq(excl))
      lineage_commit(stem)
      run_req(list(main = main, label = basename(mmdl), t = Sys.time())) })
    output$run_info <- renderUI({ invalidateLater(4000); rd <- run_dir(); stem <- fname()
      if (!dir.exists(rd)) return(div(class = "small text-muted mt-2", "Run folder: ", tags$code(rd), " (made at the first run)."))
      fd <- mb_last_fit(rd, stem)
      if (!identical(fd, isolate(last_fd()))) { last_fd(fd); run_list(isolate(run_list()) + 1L) }   # a new fit finished: refresh the run lists
      ov <- if (!is.na(fd)) tryCatch(utils::read.csv(file.path(fd, "Overall.csv"), check.names = FALSE), error = function(e) NULL) else NULL
      fin <- file.path(rd, paste0("FINAL_", stem))
      div(class = "small mt-2", "Run folder: ", tags$code(rd), tags$br(),
          if (is.na(fd)) "No finished fit yet." else tagList("Last fit: ", tags$code(basename(fd)), " (", format(file.info(fd)$mtime, "%Y-%m-%d %H:%M"), ")",
            if (!is.null(ov)) sprintf(" - -2LL %s, RetCode %s", format(signif(ov[["-2LL"]][1], 7)), ov$RetCode[1])),
          if (dir.exists(fin)) tagList(tags$br(), "FINAL folder (model, csv, GOF, VPC): ", tags$code(fin), " - also in tab 3 > Results.")) })
    # every finished fit of the builder (all models, covariate-search fits too), newest first
    run_list <- reactiveVal(0L); last_fd <- reactiveVal(NA_character_)
    observeEvent(list(input$run_from_refresh, input$tabs, if (!is.null(run_req)) run_req()), run_list(isolate(run_list()) + 1L), ignoreInit = FALSE)
    observe({ run_list(); stem <- isolate(fname())
      dd <- list.dirs(MB_RUNS, recursive = TRUE); dd <- dd[grepl("^fitmodel_", basename(dd)) & file.exists(file.path(dd, "theta.csv"))]
      if (!length(dd)) { updateSelectInput(session, "run_from", choices = c("(no finished run yet)" = ""))
        updateSelectInput(session, "run_pkfit", choices = c("(no finished fit with post hoc values yet)" = "")); return() }
      dd <- dd[order(file.info(dd)$mtime, decreasing = TRUE)]
      lab <- vapply(dd, function(d) { ov <- tryCatch(utils::read.csv(file.path(d, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
        sprintf("%s  (%s%s)", sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(d))), format(file.info(d)$mtime, "%m-%d %H:%M"),
                if (!is.null(ov)) paste0(", -2LL ", format(signif(ov[["-2LL"]][1], 7))) else "") }, "")
      cur <- isolate(input$run_from); own <- dd[sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(dd))) == stem]
      sel <- if (!is.null(cur) && cur %in% dd) cur else if (length(own)) own[1] else dd[1]
      updateSelectInput(session, "run_from", choices = stats::setNames(dd, lab), selected = sel)
      cb <- isolate(input$boot_fit); bok <- file.exists(file.path(dd, "fitted_model.mmdl"))       # bootstrap: fits with their model file
      if (any(bok)) updateSelectInput(session, "boot_fit", choices = stats::setNames(dd[bok], lab[bok]),
                                      selected = if (!is.null(cb) && cb %in% dd[bok]) cb else if (length(intersect(own, dd[bok]))) intersect(own, dd[bok])[1] else dd[bok][1])
      cp <- isolate(input$prof_fit)                                                              # likelihood profile: same fits
      if (any(bok)) updateSelectInput(session, "prof_fit", choices = stats::setNames(dd[bok], lab[bok]),
                                      selected = if (!is.null(cp) && cp %in% dd[bok]) cp else if (length(intersect(own, dd[bok]))) intersect(own, dd[bok])[1] else dd[bok][1])
      cs <- isolate(input$sim_fit)                                                               # simulation: same fits
      if (any(bok)) updateSelectInput(session, "sim_fit", choices = stats::setNames(dd[bok], lab[bok]),
                                      selected = if (!is.null(cs) && cs %in% dd[bok]) cs else if (length(intersect(own, dd[bok]))) intersect(own, dd[bok])[1] else dd[bok][1])
      # sequential PK/PD: the fits with individual post hoc parameters (newest first; not the sequential runs themselves)
      ph <- file.exists(file.path(dd, "posthoc.csv")) & !grepl("_seq_[0-9]+$", basename(dd))
      cur2 <- isolate(input$run_pkfit)
      if (any(ph)) updateSelectInput(session, "run_pkfit", choices = stats::setNames(dd[ph], lab[ph]),
                                     selected = if (!is.null(cur2) && cur2 %in% dd[ph]) cur2 else dd[ph][1])
      else updateSelectInput(session, "run_pkfit", choices = c("(no finished fit with post hoc values yet)" = "")) })
    observeEvent(input$run_take, { stem <- fname(); fd <- input$run_from %||% ""
      if (!nzchar(fd) || !dir.exists(fd)) { showNotification("No finished run yet (Run from here first).", type = "warning"); return() }
      src <- sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(fd))); if (!identical(src, stem) && !grepl("^scm_", src)) lineage(list(opened = src, base = ""))   # -> this model is based on src (report)
      if (isTRUE(input$hand)) {
        th <- utils::read.csv(file.path(fd, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
        l <- strsplit(input$code %||% "", "\n", fixed = TRUE)[[1]]; fx <- E3$fm_fixefs(l)
        par <- stats::setNames(as.list(suppressWarnings(as.numeric(th$Estimate))), th$Parameter); par <- par[intersect(names(par), fx$name)]
        sdn <- grepl("Stdev$|^CEps|Eps$", names(par)); par[sdn] <- lapply(par[sdn], abs)   # residual SDs: sign not identified
        updateTextAreaInput(session, "code", value = paste(E3$fm_set_fixefs(l, par), collapse = "\n"))
        showNotification(paste("Estimates written into the hand-edited PML:", paste(names(par), collapse = ", ")), type = "message"); return() }
      r <- tryCatch(mb_take_est(model(), fd, strip = strip_now()), error = function(e) e)
      if (inherits(r, "error")) { showNotification(paste("Cannot read the estimates:", conditionMessage(r)), type = "error"); return() }
      rv$m <- r$m; rv$gen <- rv$gen + 1L
      showNotification(paste0("Estimates of ", basename(fd), " are now the initial values: ", paste(r$done, collapse = ", ")), type = "message", duration = 8) })

    # ---- VPC OF A FINISHED FIT (no new fit): step 3 fm_vpc_existing simulates the fit's final estimates; strata asked in tab 3
    vpc_extra <- reactiveVal(character(0))           # fit folders picked with 'Other fit folder' (outside this project)
    vpc_ok <- function(d) length(list.files(d, "^fitmodel_.*\\.rds$")) > 0 && file.exists(file.path(d, "dmp.txt"))
    observe({ run_list(); ex <- vpc_extra()
      dd <- list.dirs(MB_RUNS, recursive = TRUE); dd <- dd[grepl("^fitmodel_", basename(dd))]
      dd <- unique(c(ex, dd[order(file.info(dd)$mtime, decreasing = TRUE)])); dd <- dd[vapply(dd, vpc_ok, TRUE)]
      if (!length(dd)) { updateSelectInput(session, "vpc_fit", choices = c("(no finished fit yet: Run from here, or Other fit folder)" = "")); return() }
      lab <- vapply(dd, function(d) { ov <- tryCatch(utils::read.csv(file.path(d, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
        r <- list.files(d, "^fitmodel_.*\\.rds$")[1]
        sprintf("%s  (%s%s)%s", sub("_[0-9]{8}_[0-9]{6}$", "", sub("^fitmodel_", "", sub("\\.rds$", "", r))), format(file.info(d)$mtime, "%m-%d %H:%M"),
                if (!is.null(ov)) paste0(", -2LL ", format(signif(ov[["-2LL"]][1], 7))) else "", if (d %in% ex) paste0("  - ", d) else "") }, "")
      cur <- isolate(input$vpc_fit)
      updateSelectInput(session, "vpc_fit", choices = stats::setNames(dd, lab), selected = if (!is.null(cur) && cur %in% dd) cur else dd[1]) })
    observeEvent(input$vpc_browse, {
      d <- if (exists("native_pick", mode = "function")) native_pick("dir", isolate(input$vpc_fit) %||% "", "Open the fit folder (with fitmodel_*.rds and dmp.txt), then click Open") else NA_character_
      if (is.na(d)) { showNotification("The folder window is not available here.", type = "warning"); return() }
      if (!nzchar(d)) return()
      d <- normalizePath(d, winslash = "/", mustWork = FALSE)
      if (!vpc_ok(d)) {   # the parent folder of several fits (e.g. the folder of the .mmdl): take its newest finished fit
        sub <- list.dirs(d, recursive = FALSE); sub <- sub[vapply(sub, vpc_ok, TRUE)]
        if (!length(sub)) { showNotification(HTML(paste0("No finished fit in <code>", d, "</code>: a fit folder has a fitmodel_*.rds and dmp.txt ",
                                                         "(dmp.txt is missing when the fit was stopped or failed).")), type = "error", duration = 12); return() }
        d <- sub[order(file.info(sub)$mtime, decreasing = TRUE)][1]
        showNotification(paste("Newest finished fit in that folder:", basename(d)), type = "message", duration = 8) }
      vpc_extra(unique(c(d, vpc_extra()))); updateSelectInput(session, "vpc_fit", selected = d) })
    observeEvent(input$vpc_go, { fd <- input$vpc_fit %||% ""
      if (!nzchar(fd) || !vpc_ok(fd)) { showNotification("Choose a finished fit (Run from here first, or Other fit folder).", type = "error", duration = 8); return() }
      if (is.null(run_req)) { showNotification("The VPC needs the whole app (step 3 tab).", type = "error"); return() }
      cores <- max(1L, as.integer(input$run_cores %||% 1)); nrep <- max(10L, as.integer(input$vpc_nrep %||% 200))
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      main <- sprintf("fm_vpc_existing(%s, host = list(cores = %dL, mode = %s), nrep = %dL, yscale = 'Both')",
                      dq(fd), cores, dq(if (cores > 1L) "LOCAL_MPI" else "None"), nrep)
      run_req(list(main = main, label = paste("the VPC of", basename(fd)), t = Sys.time())) })

    # ---- COVARIATE SEARCH (SCM): candidates = parameter x covariate (continuous / categorical); runs in tab 3 (mg_scm_run)
    scm_dir <- reactive(file.path(run_dir(), "scm"))
    scm_choices <- reactive({ m <- rv$m; cv <- m$covs; cv <- cv[cv$type %in% c("cont", "cat"), , drop = FALSE]
      pv <- mg_params(m); pv <- pv[!grepl("Stdev$|Eps$", pv$name), , drop = FALSE]
      if (!nrow(cv) || !nrow(pv)) return(NULL)
      g <- expand.grid(p = pv$name, c = cv$name, stringsAsFactors = FALSE)
      lab <- sprintf("%s - %s (%s)", g$p, g$c, ifelse(cv$type[match(g$c, cv$name)] == "cat", "categorical", "power"))
      inm <- paste(g$p, g$c, sep = "|") %in% paste(m$covrel$par, m$covrel$cov, sep = "|")
      list(ch = stats::setNames(paste(g$p, g$c, sep = "|"), ifelse(inm, paste(lab, "- in the model"), lab)),
           def = paste(g$p, g$c, sep = "|")[g$p %in% pv$name[pv$eta] | inm]) })
    output$scm_cands <- renderUI({ s <- scm_choices()
      if (is.null(s)) return(div(class = "text-muted small mb-2", "Declare continuous / categorical covariates in the Covariates tab first."))
      cur <- isolate(input$scm_rel); sel <- if (!is.null(cur)) intersect(cur, s$ch) else s$def
      div(style = "max-height: 220px; overflow-y: auto; columns: 2;", checkboxGroupInput(ns("scm_rel"), NULL, s$ch, sel)) })
    observeEvent(input$scm_go, { pr <- run_problems(); if (isTRUE(input$hand)) pr <- c(pr, "The covariate search needs the drawn model (not the hand-edited PML).")
      tk <- input$scm_rel; if (!length(tk)) pr <- c(pr, "Tick at least one relation to test.")
      if (length(pr)) { showNotification(pr[1], type = "error", duration = 8); return() }
      m <- model(); cv <- m$covs; key <- paste(m$covrel$par, m$covrel$cov, sep = "|")
      pc <- do.call(rbind, strsplit(tk, "|", fixed = TRUE))
      cands <- mg_df(par = pc[, 1], cov = pc[, 2], form = ifelse(cv$type[match(pc[, 2], cv$name)] == "cat", "cat", "power"), expr = "", init = NA_real_)
      old <- match(tk, key); keepf <- !is.na(old) & m$covrel$form[pmax(old, 1)] %in% c("power", "exp", "lin", "expr")    # a tested relation keeps its own form
      cands$form[keepf] <- m$covrel$form[old[keepf]]; cands$expr[keepf] <- m$covrel$expr[old[keepf]]
      base <- m; base$covrel <- m$covrel[!(key %in% tk & m$covrel$form != "iov"), , drop = FALSE]
      rd <- scm_dir(); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      unlink(file.path(rd, "scm_result.rds")); df <- put_data(rd); RS <- run_settings(); mp <- bmap()
      sf <- file.path(rd, "scm_spec.rds")
      saveRDS(list(m = base, cands = cands, map = paste0(names(mp), "=", mp), data_file = df, estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode),
                   rd = rd, afwd = input$scm_fwd %||% 0.05, abwd = input$scm_bwd %||% 0.01, stem = fname()), sf)
      mgf <- normalizePath(file.path(get0("APP_DIR", ifnotfound = getwd()), "model_graph.R"), winslash = "/")
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_scm_run(%s) }", dq(mgf), dq(sf)), label = paste("the covariate search of", fname()), t = Sys.time())) })
    output$scm_info <- renderUI({ invalidateLater(5000); f <- file.path(scm_dir(), "scm_result.rds")
      if (!file.exists(f)) return(div(class = "small text-muted mt-2", "SCM folder: ", tags$code(scm_dir()), " (made at the first search)."))
      r <- tryCatch(readRDS(f), error = function(e) NULL); if (is.null(r)) return(NULL)
      div(class = "alert alert-success py-1 px-2 small mt-2", tags$b("Last covariate search: "), r$selected,
          sprintf(" (-2LL %s, base %s; %s)", format(signif(r$ofv, 7)), format(signif(r$base_ofv, 7)), format(r$t, "%Y-%m-%d %H:%M")), tags$br(),
          "Log of all fits: ", tags$code(file.path(scm_dir(), "scm_log.csv"))) })
    observeEvent(input$scm_take, { f <- file.path(scm_dir(), "scm_result.rds")
      if (!file.exists(f)) { showNotification("No finished covariate search for this model yet.", type = "warning"); return() }
      r <- readRDS(f); m <- model(); m$covrel <- r$covrel
      e <- tryCatch(mb_take_est(m, r$fit_dir), error = function(e) list(m = m, done = character(0)))
      rv$m <- e$m; rv$gen <- rv$gen + 1L
      showNotification(paste0("Covariate model of the SCM: ", r$selected, ". Its estimates are the initial values. Next: Run from here (VPC, FINAL folder)."),
                       type = "message", duration = 10) })

    # ---- COVARIATE SCENARIOS: named sets of parameter|covariate keys; saved in <run folder>/scenarios/scenarios.rds
    scen_dir <- reactive(file.path(run_dir(), "scenarios"))
    scen <- reactiveVal(list())
    observeEvent(scen_dir(), { f <- file.path(scen_dir(), "scenarios.rds"); scen(if (file.exists(f)) tryCatch(readRDS(f), error = function(e) list()) else list()) })
    scen_save <- function(s) { scen(s); dir.create(scen_dir(), recursive = TRUE, showWarnings = FALSE); saveRDS(s, file.path(scen_dir(), "scenarios.rds")) }
    output$scen_cands <- renderUI({ s <- scm_choices()
      if (is.null(s)) return(div(class = "text-muted small mb-2", "Declare continuous / categorical covariates in the Covariates tab first."))
      div(style = "max-height: 180px; overflow-y: auto; columns: 2;", checkboxGroupInput(ns("scen_rel"), "Relations of this scenario", s$ch, character(0))) })
    observeEvent(input$scen_add, { nm <- trimws(input$scen_name %||% ""); tk <- input$scen_rel %||% character(0); s <- scen()
      if (!nzchar(nm)) nm <- sprintf("S%d", length(s) + 1L)
      if (nm == "(base)") { showNotification("'(base)' is the name of the base model: choose another name.", type = "error"); return() }
      if (!length(tk)) { showNotification("Tick the relations of this scenario first (for the model without relations tick 'Also fit the base model').", type = "warning", duration = 8); return() }
      dup <- names(s)[vapply(s, function(x) setequal(x, tk), TRUE)]
      if (length(dup) && !nm %in% dup) { showNotification(sprintf("Scenario '%s' has the same relations.", dup[1]), type = "warning"); return() }
      s[[nm]] <- tk; scen_save(s); updateTextInput(session, "scen_name", value = ""); updateCheckboxGroupInput(session, "scen_rel", selected = character(0))
      showNotification(sprintf("Scenario '%s': %s", nm, gsub("|", "-", paste(tk, collapse = ", "), fixed = TRUE)), type = "message") })
    observeEvent(input$scen_clear, scen_save(list()))
    observeEvent(input$scen_del, { s <- scen(); s[[input$scen_del]] <- NULL; scen_save(s) })
    output$scen_list <- renderUI({ s <- scen(); if (!length(s)) return(div(class = "small text-muted mb-2", "No scenario yet: name it, tick its relations, Add the scenario."))
      tags$table(class = "table table-sm small mb-2", tags$thead(tags$tr(tags$th("Scenario"), tags$th("Relations"), tags$th(""))),
        tags$tbody(lapply(names(s), function(nm) tags$tr(tags$td(tags$b(nm)), tags$td(gsub("|", "-", paste(s[[nm]], collapse = ", "), fixed = TRUE)),
          tags$td(tags$a(href = "#", icon("xmark"), title = "Remove this scenario",
                         onclick = sprintf("Shiny.setInputValue('%s', %s, {priority: 'event'}); return false;", ns("scen_del"), jsonlite::toJSON(nm, auto_unbox = TRUE)))))))) })
    observeEvent(input$scen_go, { pr <- run_problems(); if (isTRUE(input$hand)) pr <- c(pr, "The scenarios need the drawn model (not the hand-edited PML).")
      s <- scen(); if (!length(s)) pr <- c(pr, "Add at least one scenario.")
      if (length(pr)) { showNotification(pr[1], type = "error", duration = 8); return() }
      m <- model(); key <- paste(m$covrel$par, m$covrel$cov, sep = "|"); used <- unique(unlist(s))
      base <- m; base$covrel <- m$covrel[!(key %in% used & m$covrel$form != "iov"), , drop = FALSE]     # relations of no scenario stay in every model
      rd <- scen_dir(); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- put_data(rd); RS <- run_settings(); mp <- bmap(); sf <- file.path(rd, "scen_spec.rds")
      saveRDS(list(m = base, scen = s, base = isTRUE(input$scen_base), old_key = key, old_form = m$covrel$form, old_expr = m$covrel$expr,
                   map = paste0(names(mp), "=", mp), data_file = df, estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, stem = fname()), sf)
      mgf <- normalizePath(file.path(get0("APP_DIR", ifnotfound = getwd()), "model_graph.R"), winslash = "/")
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_scen_run(%s) }", dq(mgf), dq(sf)), label = paste("the covariate scenarios of", fname()), t = Sys.time())) })
    scen_res <- reactive({ invalidateLater(5000); f <- file.path(scen_dir(), "scen_result.rds"); if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) else NULL })
    output$scen_info <- renderUI({ r <- scen_res()
      if (is.null(r)) return(div(class = "small text-muted mt-2", "Scenarios folder: ", tags$code(scen_dir()), " (made at the first run)."))
      T <- r$table; f2 <- function(x, d = 2) ifelse(is.finite(x), format(round(x, d), nsmall = d), "")
      tagList(div(class = "small mt-2", tags$b("Last run of the scenarios"), sprintf(" (%s), sorted by AIC; dOFV / df / p against the base model:", format(r$t, "%Y-%m-%d %H:%M"))),
        div(style = "overflow-x: auto;", tags$table(class = "table table-sm small mb-1",
          tags$thead(tags$tr(lapply(c("Scenario", "Relations", "-2LL", "NPar", "dOFV", "df", "p", "AIC", "BIC", "RetCode", "Cond."), tags$th))),
          tags$tbody(lapply(seq_len(nrow(T)), function(i) tags$tr(class = if (nzchar(T$`Best AIC`[i])) "table-success" else NULL,
            tags$td(T$Scenario[i]), tags$td(T$Relations[i]), tags$td(f2(T$`-2LL`[i])), tags$td(T$NPar[i]), tags$td(f2(T$dOFV[i])), tags$td(T$df[i]),
            tags$td(ifelse(is.finite(T$p[i]), format(signif(T$p[i], 3)), "")), tags$td(f2(T$AIC[i])), tags$td(f2(T$BIC[i])), tags$td(T$RetCode[i]),
            tags$td(ifelse(is.finite(T$Condition[i]), format(signif(T$Condition[i], 3)), ""))))))),
        div(class = "small text-muted mb-1", "Green = lowest AIC. Table: ", tags$code(file.path(scen_dir(), "SCENARIOS_RESULTS.csv"))),
        div(class = "d-flex gap-2 align-items-end flex-wrap", div(style = "flex: 1 1 260px; min-width: 120px;", selectInput(ns("scen_pick"), NULL, stats::setNames(T$Scenario, T$Scenario), T$Scenario[1], width = "100%")),
            div(class = "pk-btns mb-3", actionButton(ns("scen_take"), "Take this scenario into the model", class = "btn-outline-primary btn-sm", icon = icon("download"))))) })
    observeEvent(input$scen_take, { r <- scen_res(); x <- if (!is.null(r)) r$fits[[input$scen_pick %||% ""]] else NULL
      if (is.null(x) || is.na(x$fit_dir) || !dir.exists(x$fit_dir)) { showNotification("This scenario has no finished fit.", type = "warning"); return() }
      m <- model(); m$covrel <- x$covrel
      e <- tryCatch(mb_take_est(m, x$fit_dir), error = function(e) list(m = m, done = character(0)))
      rv$m <- e$m; rv$gen <- rv$gen + 1L
      showNotification(paste0("Covariate model of scenario '", input$scen_pick, "' with its estimates as initial values. Next: Run from here (VPC, FINAL folder)."),
                       type = "message", duration = 10) })

    # ---- BOOTSTRAP of a finished fit (mg_boot_run, tab 3): folder <run folder>/boot_<fit folder>
    boot_dir <- reactive({ fd <- input$boot_fit %||% ""; if (!nzchar(fd)) return(NULL); file.path(run_dir(), paste0("boot_", basename(fd))) })
    observe({ D <- dat(); if (is.null(D)) return(); d <- D$d
      nu <- vapply(d, function(x) length(unique(x[!is.na(x)])), 1L); ok <- names(d)[nu >= 2 & nu <= 10]
      updateSelectInput(session, "boot_strat", choices = ok, selected = intersect(isolate(input$boot_strat), ok)) })
    observeEvent(input$boot_go, { fd <- input$boot_fit %||% ""
      if (!nzchar(fd) || !file.exists(file.path(fd, "fitted_model.mmdl"))) { showNotification("Choose a finished fit (Run from here first).", type = "error", duration = 8); return() }
      n <- as.integer(input$boot_n %||% 100); if (!is.finite(n) || n < 2) { showNotification("At least 2 replicates.", type = "error"); return() }
      rd <- boot_dir(); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/"); sf <- file.path(rd, "boot_spec.rds")
      saveRDS(list(fit_dir = normalizePath(fd, winslash = "/"), rd = rd, nrep = n, seed = input$boot_seed %||% 1234, ci = input$boot_ci %||% 95,
                   retries = input$boot_retry %||% 2, cores = input$boot_cores %||% 1, strat = input$boot_strat), sf)
      mgf <- normalizePath(file.path(get0("APP_DIR", ifnotfound = getwd()), "model_graph.R"), winslash = "/")
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_boot_run(%s) }", dq(mgf), dq(sf)), label = paste("the bootstrap of", basename(fd)), t = Sys.time())) })
    output$boot_info <- renderUI({ invalidateLater(5000); rd <- boot_dir(); if (is.null(rd)) return(NULL)
      f <- file.path(rd, "boot_result.rds")
      if (!file.exists(f)) return(div(class = "small text-muted mt-2", "Bootstrap folder: ", tags$code(rd), " (made at the first bootstrap of this fit)."))
      r <- tryCatch(readRDS(f), error = function(e) NULL); if (is.null(r) || is.null(r$summary)) return(NULL); S <- r$summary
      fm <- function(x) ifelse(is.finite(suppressWarnings(as.numeric(x))), format(signif(suppressWarnings(as.numeric(x)), 4)), "")
      tagList(div(class = if (isTRUE(r$nok < 0.8 * r$nrep)) "alert alert-warning py-1 px-2 small mt-2" else "small mt-2",
                  tags$b("Last bootstrap: "), sprintf("%s of %d replicates converged (%.1f min, %s).", r$nok, r$nrep, r$mins, format(r$t, "%Y-%m-%d %H:%M")),
                  if (isTRUE(r$nok < 0.8 * r$nrep)) " Fewer than 80 % converged: look at the model (over-parameterised?) before using the intervals."),
        div(style = "overflow-x: auto;", tags$table(class = "table table-sm small mb-1",
          tags$thead(tags$tr(lapply(c("Parameter", "Estimate", "RSE % (fit)", "Bootstrap median", "RSE % (boot)", sprintf("%s %% CI", r$ci)), tags$th))),
          tags$tbody(lapply(seq_len(nrow(S)), function(i) tags$tr(tags$td(S$Parameter[i]), tags$td(fm(S$Estimate[i])),
            tags$td(if (is.finite(suppressWarnings(as.numeric(S[["RSE % (fit)"]][i])))) fm(S[["RSE % (fit)"]][i]) else tags$span(class = "text-muted", "none")),
            tags$td(fm(S[["Bootstrap median"]][i])),
            tags$td(if (isTRUE(suppressWarnings(as.numeric(S[["RSE % (bootstrap)"]][i])) == 0)) tags$span(class = "text-danger", title = "Same value in every replicate: the parameter is on a bound or not estimable (e.g. an additive SD going to 0): remove it or fix it.", "0 - no spread")
                    else fm(S[["RSE % (bootstrap)"]][i])),
            tags$td(sprintf("%s to %s", fm(S[[8]][i]), fm(S[[9]][i])))))))),
        div(class = "small text-muted", "Files: ", tags$code(file.path(rd, "BOOT_SUMMARY.csv")), ", BOOT_HISTOGRAMS.pdf, BootThetaStacked.csv (every replicate).")) })

    # ---- LIKELIHOOD PROFILE of a finished fit (mg_prof_run -> fm_profile, tab 3): folder <run folder>/profile_<fit folder>
    prof_dir <- reactive({ fd <- input$prof_fit %||% ""; if (!nzchar(fd)) return(NULL); file.path(run_dir(), paste0("profile_", basename(fd))) })
    observe({ fd <- input$prof_fit %||% ""; if (!nzchar(fd)) return()
      th <- tryCatch(utils::read.csv(file.path(fd, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
      mm <- tryCatch(readLines(file.path(fd, "fitted_model.mmdl"), warn = FALSE), error = function(e) character(0))
      fl <- grep("fixef\\s*\\(", mm, value = TRUE); fl <- fl[!grepl("\\(\\s*freeze\\s*\\)", fl)]        # estimated fixed effects (not frozen)
      ch <- unique(sub("^.*fixef\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", fl))
      if (!length(ch) && !is.null(th)) ch <- th$Parameter
      if (!is.null(th)) ch <- intersect(ch, th$Parameter)
      updateSelectInput(session, "prof_pars", choices = ch, selected = intersect(isolate(input$prof_pars), ch)) })
    observeEvent(input$prof_go, { fd <- input$prof_fit %||% ""
      if (!nzchar(fd) || !file.exists(file.path(fd, "fitted_model.mmdl"))) { showNotification("Choose a finished fit (Run from here first).", type = "error", duration = 8); return() }
      rd <- prof_dir(); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/"); sf <- file.path(rd, "profile_spec.rds")
      saveRDS(list(fit_dir = normalizePath(fd, winslash = "/"), rd = rd, nse = input$prof_nse %||% 3, npts = input$prof_npts %||% 13,
                   level = input$prof_ci %||% 95, cores = input$prof_cores %||% 1, pars = input$prof_pars), sf)
      mgf <- normalizePath(file.path(get0("APP_DIR", ifnotfound = getwd()), "model_graph.R"), winslash = "/")
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_prof_run(%s) }", dq(mgf), dq(sf)), label = paste("the likelihood profile of", basename(fd)), t = Sys.time())) })
    output$prof_info <- renderUI({ invalidateLater(5000); rd <- prof_dir(); if (is.null(rd)) return(NULL)
      f <- file.path(rd, "profile_result.rds")
      if (!file.exists(f)) return(div(class = "small text-muted mt-2", "Profile folder: ", tags$code(rd), " (made at the first profile of this fit)."))
      r <- tryCatch(readRDS(f), error = function(e) NULL); if (is.null(r) || is.null(r$summary)) return(NULL); S <- r$summary
      fm <- function(x) ifelse(is.finite(suppressWarnings(as.numeric(x))), format(signif(suppressWarnings(as.numeric(x)), 4)), "")
      iv <- function(a, b) if (is.finite(suppressWarnings(as.numeric(a))) || is.finite(suppressWarnings(as.numeric(b))))
        sprintf("%s to %s", if (nzchar(fm(a))) fm(a) else "(open)", if (nzchar(fm(b))) fm(b) else "(open)") else ""
      tagList(div(class = "small mt-2", tags$b("Last profile: "), sprintf("-2LL of the fit %.3f; interval where dOFV reaches %.2f (%s %%), %.1f min, %s.",
                                                                     r$ofv, r$crit, r$level, r$mins, format(r$t, "%Y-%m-%d %H:%M"))),
        div(style = "overflow-x: auto;", tags$table(class = "table table-sm small mb-1",
          tags$thead(tags$tr(lapply(c("Parameter", "Estimate", "Wald interval (SE)", "Profile interval", "Note"), tags$th))),
          tags$tbody(lapply(seq_len(nrow(S)), function(i) tags$tr(tags$td(S$Parameter[i]), tags$td(fm(S$Estimate[i])),
            tags$td(iv(S[["Wald lower"]][i], S[["Wald upper"]][i])), tags$td(tags$b(iv(S[["Profile lower"]][i], S[["Profile upper"]][i]))),
            tags$td(if (nzchar(S$Note[i])) tags$span(class = "text-danger", S$Note[i]) else tags$span(class = "text-success", "well determined"))))))),
        div(class = "small text-muted", "Files: ", tags$code(file.path(rd, "PROFILE_SUMMARY.csv")), ", PROFILE_POINTS.csv, PROFILE_PLOTS.pdf / .png (also in the Plots tab of tab 3).")) })

    # ---- SIMULATION OF NEW DOSING REGIMENS with a finished fit (mg_sim_run -> fm_simulate, tab 3): <run folder>/simulation_<fit folder>
    sim_dir <- reactive({ fd <- input$sim_fit %||% ""; if (!nzchar(fd)) return(NULL); file.path(run_dir(), paste0("simulation_", basename(fd))) })
    observe({ fd <- input$sim_fit %||% ""; if (!nzchar(fd)) return()                            # dose points of the fit + a regimen from its data
      mm <- tryCatch(readLines(file.path(fd, "fitted_model.mmdl"), warn = FALSE), error = function(e) character(0))
      dp <- unique(sub("^\\s*dosepoint2?\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", grep("^\\s*dosepoint2?\\s*\\(", gsub("#.*$", "", mm), value = TRUE)))
      updateSelectInput(session, "sim_dose", choices = c("(most used in the data)" = "", dp), selected = intersect(isolate(input$sim_dose), dp)) })
    observeEvent(input$sim_go, { fd <- input$sim_fit %||% ""
      if (!nzchar(fd) || !file.exists(file.path(fd, "fitted_model.mmdl"))) { showNotification("Choose a finished fit (Run from here first).", type = "error", duration = 8); return() }
      rl <- trimws(unlist(strsplit(input$sim_reg %||% "", "[\n;]"))); rl <- rl[nzchar(rl) & !grepl("^#", rl)]
      bad <- rl[vapply(rl, function(s) { v <- suppressWarnings(as.numeric(strsplit(s, "[,[:space:]]+")[[1]])); length(v) < 3 || any(!is.finite(v[1:3]) | v[1:3] <= 0) }, TRUE)]
      if (!length(rl) || length(bad)) { showNotification(paste("Write each regimen as: amount, interval, number of doses[, infusion duration].", if (length(bad)) paste("Not understood:", paste(bad, collapse = " | "))),
                                                         type = "error", duration = 10); return() }
      if (isTRUE(input$sim_unc) && !file.exists(file.path(fd, "thetaCovariance.csv"))) {
        showNotification("Parameter uncertainty needs the standard errors of the fit (thetaCovariance.csv): this fit has none. Untick it, or use the bootstrap.", type = "error", duration = 10); return() }
      rd <- sim_dir(); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/"); sf <- file.path(rd, "simulation_spec.rds")
      nn <- function(x) if (is.null(x) || !is.finite(suppressWarnings(as.numeric(x)))) NA_real_ else as.numeric(x)
      saveRDS(list(fit_dir = normalizePath(fd, winslash = "/"), rd = rd, regimens = input$sim_reg, dose_to = if (nzchar(input$sim_dose %||% "")) input$sim_dose else NULL,
                   nsub = { v <- nn(input$sim_n); if (is.na(v)) 200L else max(1L, as.integer(v)) }, iiv = isTRUE(input$sim_iiv), unc = isTRUE(input$sim_unc),
                   tend = nn(input$sim_tend), low = nn(input$sim_low), high = nn(input$sim_high), seed = { v <- nn(input$sim_seed); if (is.na(v)) 1234L else as.integer(v) }), sf)
      mgf <- normalizePath(file.path(get0("APP_DIR", ifnotfound = getwd()), "model_graph.R"), winslash = "/")
      dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_sim_run(%s) }", dq(mgf), dq(sf)), label = paste("the simulation of new regimens with", basename(fd)), t = Sys.time())) })
    output$sim_info <- renderUI({ invalidateLater(5000); rd <- sim_dir(); if (is.null(rd)) return(NULL)
      f <- file.path(rd, "sim_result.rds")
      if (!file.exists(f)) return(div(class = "small text-muted mt-2", "Simulation folder: ", tags$code(rd), " (made at the first simulation of this fit)."))
      r <- tryCatch(readRDS(f), error = function(e) NULL); if (is.null(r) || is.null(r$summary)) return(NULL); S <- r$summary
      png <- file.path(rd, "SIM_PLOTS.png")
      tagList(div(class = "small mt-2", tags$b("Last simulation: "), sprintf("%d virtual subjects per regimen, dose into %s, %s%s; %.1f min, %s. Median (5th - 95th percentile) of %s:",
                                                                      r$nsub, r$dose_to, if (isTRUE(r$iiv)) "with between-subject variability" else "typical subjects",
                                                                      if (isTRUE(r$unc)) ", with parameter uncertainty" else "", r$mins, format(r$t, "%Y-%m-%d %H:%M"), r$output)),
        div(style = "overflow-x: auto;", tags$table(class = "table table-sm small mb-1",
          tags$thead(tags$tr(lapply(names(S), tags$th))),
          tags$tbody(lapply(seq_len(nrow(S)), function(i) tags$tr(lapply(S[i, ], function(v) tags$td(as.character(v)))))))),
        if (file.exists(png) && exists("base64enc_png", mode = "function")) div(class = "pk-plot", tags$img(src = base64enc_png(png), style = "max-width:100%")),
        div(class = "small text-muted", "Metrics from the prediction without residual error: first and last dosing interval (last = steady state when there are enough doses). ",
            "Files: ", tags$code(file.path(rd, "SIM_SUMMARY.csv")), ", SIM_SUBJECTS.csv, SIM_PROFILES.csv, SIM_PLOTS.pdf / .png, simulation.mmdl + design.csv (rerun in Pirana).")) })

    # ---- AUTOMATIC ROUTE: structural models in order -> ETA-covariate tests -> SCM -> final run -> report (mg_auto_run, tab 3)
    # route of the model in the builder: IV (dose into a volume compartment), oral (into an amount compartment), or both (IV + oral)
    auto_route <- reactive({ m <- rv$m; d <- m$doses; if (!nrow(d)) return(NULL)
      po <- m$cmts$kind[match(d$cmt, m$cmts$name)] == "amount"
      if (nrow(d) == 2L && sum(po) == 1L) return(list(route = "ivoral", inf = isTRUE(d$inf[!po]), po_inf = isTRUE(d$inf[po])))
      list(route = if (isTRUE(po[1])) "oral" else "iv", inf = isTRUE(d$inf[1]), po_inf = FALSE) })
    rt_code <- function(R) if (is.null(R)) NULL else if (R$route == "ivoral") "ivpo" else if (R$route == "oral") (if (R$inf) "po_inf" else "po") else if (R$inf) "iv_inf" else "iv_bolus"
    rt_label <- function(R) if (is.null(R)) "none" else if (R$route == "ivoral") sprintf("IV %s + oral %s", if (R$inf) "infusion" else "bolus", if (R$po_inf) "infusion" else "bolus") else
      c(po = "oral", po_inf = "oral infusion", iv_inf = "IV infusion", iv_bolus = "IV bolus")[[rt_code(R)]]
    observeEvent(auto_route(), { R <- auto_route(); k <- rt_code(R); if (is.null(k)) return()
      if (!identical(isolate(input$auto_rt), k)) updateRadioButtons(session, "auto_rt", selected = k)
      if (k == "ivpo") { updateRadioButtons(session, "auto_ivk", selected = if (R$inf) "inf" else "bolus"); updateRadioButtons(session, "auto_pok", selected = if (R$po_inf) "inf" else "bolus") } })
    rt_wanted <- reactive({ k <- input$auto_rt %||% "po"
      switch(k, iv_bolus = list(route = "iv", inf = FALSE, po_inf = FALSE), iv_inf = list(route = "iv", inf = TRUE, po_inf = FALSE),
             po = list(route = "oral", inf = FALSE, po_inf = FALSE), po_inf = list(route = "oral", inf = TRUE, po_inf = FALSE),
             ivpo = list(route = "ivoral", inf = identical(input$auto_ivk, "inf"), po_inf = identical(input$auto_pok, "inf"))) })
    output$auto_rt_info <- renderUI({ R <- auto_route(); W <- rt_wanted()
      same <- !is.null(R) && identical(R[c("route", "inf", "po_inf")], W[c("route", "inf", "po_inf")])
      if (same) div(class = "small text-success mb-1", icon("check"), sprintf(" The model in the builder is %s: ready.", rt_label(R)))
      else div(class = "small text-warning mb-1", icon("triangle-exclamation"), sprintf(" The model in the builder is %s. Click 'Use this route' to start from the 1-compartment %s model (it replaces the model in the builder).",
                                                          if (is.null(R)) "empty" else rt_label(R), rt_label(W))) })
    observeEvent(input$auto_setup, { W <- rt_wanted(); old <- rv$m
      m <- mg_tpl_pk(1, W$route, inf = W$inf, po_inf = W$po_inf)
      if (nrow(old$obs) == 1L && nm_ok(old$obs$name[1])) m$obs$name <- old$obs$name[1]   # keep the response name (its data column)
      m <- mg_set_opt(m, "kind", "std")
      load_model(m, NULL, paste0("auto_", gsub("[^A-Za-z0-9]+", "_", rt_label(W))))
      showNotification(sprintf("The builder now holds the 1-compartment %s model: the start of the automatic route. Check the mapping in the Data tab (%s).",
                               rt_label(W), paste(m$doses$cmt, collapse = " and ")), type = "message", duration = 10) })
    output$auto_mod_title <- renderText(if (identical(input$auto_how, "mine")) "1. Your PK model (then covariates, final run and report)" else "1. Structural models the app tests (in this order)")
    auto_cv <- reactive({ D <- dat(); if (is.null(D)) return(NULL); mp <- bmap(); if (is.null(mp) || is.na(mp["id"])) return(NULL)
      ex <- mp[names(mp) %in% c("id", "time", rv$m$doses$cmt, rv$m$obs$name, MB_OPTIONAL)]        # not the covariates of the model
      tryCatch(mg_auto_covs(D$d, mp[["id"]], excl = unname(ex)), error = function(e) NULL) })
    auto_docs <- reactiveVal(list()); auto_dir <- reactiveVal(NULL)
    # ---- models from the components (Guided panel) as candidates of the structural search ------------------------
    # Only models with ONE response can take part. Every candidate of a search must be fitted to the SAME
    # observations: a model with a metabolite or a PD response is fitted to more data than one without, and then
    # neither the likelihood ratio test nor AIC means anything. Such a model is fitted from the Guided panel or the
    # Library instead - whether its extra response belongs in the model is a question about the data, not one this
    # search can answer. Everything else the components can describe IS offered here: 3 routes, a split dose, a
    # saturable peripheral, a one-way peripheral - none of which the built-in ladder can express.
    # why a model of the user's list cannot be in this search ("" = it can)
    auto_mine_why <- function(m, pk = TRUE) { if (is.null(m) || is.character(m)) return("it cannot be built")
      if (pk && length(x <- setdiff(m$obs$name, pk_obs_of(m)))) return(sprintf("it has other responses than the PK (%s): choose My list of models above", paste(x, collapse = ", ")))
      if (!identical(sort(m$obs$name), sort(rv$m$obs$name))) return(sprintf("its responses (%s) are not those of the model in the builder (%s)", paste(m$obs$name, collapse = ", "), paste(rv$m$obs$name, collapse = ", ")))
      if (any(m$doses$inf) && !"Dur" %in% names(bmap())) return("it has an infusion and the Data tab has no column for the duration (Dur)")
      a <- auto_colkey(unique(rv$m$doses$col)); b <- auto_colkey(unique(m$doses$col)); x <- setdiff(a, b)
      if (length(x)) return(sprintf("it leaves out the doses of %s", paste(x, collapse = ", ")))
      "" }
    # the only extravascular dose is Aa in the ladder models and Aa1 in a model made of its components: the same doses
    auto_colkey <- function(x) if (sum(grepl("^Aa[0-9]*$", x)) == 1L) sub("^Aa[0-9]*$", "Aa", x) else x
    auto_spec_cands <- reactive({
      if (!exists("mspec_ladder", mode = "function")) return(list())
      s <- mspec_cur(); if (is.null(s)) return(list())
      nv <- max(0L, as.integer(input$auto_spec_n %||% 0L))
      M <- lapply(mspec_mine(), function(e) { e$mine <- TRUE; e })                 # the user's own list first, in its order
      M <- Filter(function(e) !nzchar(auto_mine_why(tryCatch(mspec_build(e$spec), error = function(err) ""))), M)
      L <- c(M, tryCatch(mspec_ladder(s), error = function(err) NULL) %||% list())
      if (nv > 0L && exists("mspec_variants", mode = "function"))                 # alternatives, compared by AIC
        L <- c(L, lapply(tryCatch(mspec_variants(s, nv + 1L, seed = 7L), error = function(err) NULL) %||% list(),
                         function(e) { e$id <- paste0("v_", e$id); e }))
      if (!length(L)) return(list())
      # the responses the BUILDER model has are the ones the Data tab maps, so a candidate must have exactly those:
      # a model fitted to other observations has a -2LL and an AIC that cannot be compared with the rest. Dropping
      # the chi-square frees the STRUCTURE (no nesting needed), not the data.
      want <- sort(rv$m$obs$name)
      out <- list(); seen <- list()
      for (e in L) { m <- tryCatch(mspec_build(e$spec), error = function(err) "")
        if (is.null(m) || is.character(m)) next
        if (!identical(sort(m$obs$name), want) || length(setdiff(m$obs$name, pk_obs_of(m)))) next
        if (any(vapply(seen, function(x) identical(x, e$spec), TRUE))) next       # the ladder and the draws overlap
        seen[[length(seen) + 1L]] <- e$spec
        out[[length(out) + 1L]] <- list(id = if (isTRUE(e$mine)) e$id else paste0("spec_", e$id), label = paste0(if (isTRUE(e$mine)) "my list: " else "components: ", e$label),
                                        spec = e$spec, model = m, ncmt = sum(m$cmts$kind == "volume"),
                                        dcol = stats::setNames(m$doses$col, m$doses$cmt)) }
      out })
    # the data column of every dose point of a candidate. The dose COMPARTMENT changes from rung to rung (a route
    # with transit compartments doses into AtR1_1 instead of Aa1) but the COLUMN it reads does not, so the builder
    # model's own dose points give the lookup: its column name -> the column the Data tab mapped to it. Parts of a
    # split route share one column, which is how a split dose is meant to read.
    auto_dmap <- function(e) { mp <- bmap(); cur <- rv$m
      key <- stats::setNames(as.character(mp[cur$doses$cmt]), cur$doses$col)
      key <- key[!is.na(key) & nzchar(key)]
      if (!any(names(key) %in% e$dcol[grepl("^Aa", e$dcol)]) && sum(grepl("^Aa[0-9]*$", names(key))) == 1L && length(unique(e$dcol[grepl("^Aa", e$dcol)])) == 1L)
        names(key)[grepl("^Aa[0-9]*$", names(key))] <- unique(e$dcol[grepl("^Aa", e$dcol)])                  # Aa and Aa1: the same doses
      v <- unname(key[e$dcol]); stats::setNames(v, names(e$dcol))[!is.na(v)] }
    # the whole candidate list of the tab: the built-in ladder of the route, then the models from the components
    auto_rows <- reactive({ R <- auto_route(); if (is.null(R)) return(NULL)
      L <- mg_auto_ladder(R$route, R$inf); SC <- auto_spec_cands()
      if (length(SC)) L <- rbind(L, mg_df(id = vapply(SC, function(e) e$id, ""), kind = "spec",
                                          ncmt = vapply(SC, function(e) as.integer(e$ncmt), 1L), lag = FALSE,
                                          abs = "spec", label = vapply(SC, function(e) e$label, "")))
      L })
    auto_spec_sel <- reactive({ C <- auto_spec_cands(); if (!length(C)) return(list())
      ids <- input$auto_mod %||% character(0); C[vapply(C, function(e) e$id %in% ids, TRUE)] })
    auto_problems <- reactive({ p <- setdiff(run_problems(), chk()$errors); m <- rv$m
      R <- auto_route(); W <- rt_wanted(); SP <- auto_spec_sel()
      # the route questions describe the BUILT-IN ladder; with models from the components in the list the builder
      # model is allowed to be one of them (3 routes, a split dose ...), so those two checks do not apply
      if (!length(SP)) {
        if (is.null(R) || !identical(R[c("route", "inf", "po_inf")], W[c("route", "inf", "po_inf")]))
          p <- c(p, "The model in the builder does not match how the drug is given: click 'Use this route'.")
        else if (nrow(m$doses) != (if (R$route == "ivoral") 2L else 1L)) p <- c(p, "The automatic route needs a standard PK model: one dose point (IV + oral: one IV and one oral).")
      } else {
        # every dose point of every candidate needs its OWN column: without one, mapof() would read the first dose
        # column for all of them and the routes would silently become the same route
        miss <- unique(unlist(lapply(SP, function(e) {
          d <- auto_dmap(e); setdiff(names(e$dcol), names(d)) })))
        if (length(miss)) p <- c(p, sprintf(paste("The models from the components dose into %s and the Data tab has no column for that yet.",
                                                  "Build that model (Guided tab) so the builder holds it, then give every dose point its own column in the Data tab",
                                                  "- with several routes each one needs its own, or they would all read the same doses."),
                                            paste(miss, collapse = ", ")))
      }
      if (nrow(m$obs) != 1L) p <- c(p, "The automatic route needs ONE response (standard PK model).")
      if (!length(input$auto_mod)) p <- c(p, "Tick at least one structural model.")
      p })
    output$auto_check <- renderUI({ p <- auto_problems(); R <- auto_route()
      if (length(p)) return(div(class = "alert alert-warning py-1 px-2 small mb-2", tags$b("Before running: "), tags$ul(class = "mb-0", lapply(p, tags$li))))
      nc <- max(1L, as.integer(input$run_cores %||% 1)); na <- tryCatch(parallel::detectCores(), error = function(e) NA)
      tagList(div(class = "text-success small mb-1", icon("check"), sprintf(" Ready: %s, dataset %s.", rt_label(R), basename(dat()$path))),
        div(class = if (nc == 1L && isTRUE(na > 2)) "alert alert-warning py-1 px-2 small mb-2" else "small text-muted mb-2", icon("microchip"),
            sprintf(" Cores for every fit: %d%s (this computer: %s). Change it in the Run tab (Cores) before starting; more than 1 = MPI, the subjects split over the cores.",
                    nc, if (nc == 1L) " = no parallelization" else "", if (is.na(na)) "unknown" else na))) })
    MINE_SEEN <- new.env(); MINE_SEEN$id <- character(0)
    auto_mine_left <- reactive({ L <- mspec_mine(); w <- vapply(L, function(e) auto_mine_why(tryCatch(mspec_build(e$spec), error = function(err) "")), "")
      sprintf("%s: %s", vapply(L, function(e) e$label, ""), w)[nzchar(w)] })
    observeEvent(input$auto_only_mine, { L <- auto_rows(); updateSelectizeInput(session, "auto_mod", selected = grep("^mine_", L$id, value = TRUE)) })
    output$auto_models <- renderUI({ R <- auto_route(); if (is.null(R)) return(div(class = "small text-muted", "Choose how the drug is given (above), then 'Use this route'."))
      L <- auto_rows(); cur <- isolate(input$auto_mod)
      if (identical(input$auto_how, "mine")) {             # one model, chosen by the user: no structural search
        sel <- if (length(intersect(cur, L$id))) intersect(cur, L$id)[1] else L$id[1]
        return(tagList(div(class = "small text-muted mb-1", sprintf("The structural models of the %s route. The app fits this one, then tests the covariates, runs the final model and writes the report.", rt_label(R))),
                       selectInput(ns("auto_mod"), NULL, stats::setNames(L$id, L$label), sel, width = "100%"))) }
      mine <- grep("^mine_", L$id, value = TRUE)          # a model just added to the user's list is ticked by itself, once
      sel <- if (length(intersect(cur, L$id))) c(intersect(cur, L$id), setdiff(mine, c(cur, MINE_SEEN$id))) else c(L$id[L$kind == "cmt"], mine)
      MINE_SEEN$id <- union(MINE_SEEN$id, mine); left <- auto_mine_left()
      tagList(div(class = "small text-muted mb-1", "Pick the models in the order you want them tested (click them one after the other; x removes one; ",
                  "to change the order remove and pick again). Nested models: e.g. 1 compartment, 1 compartment + lag time, 2 compartments ...",
                  if (any(L$kind == "abs")) paste(" Absorption models (oral bolus): click in the box to add them (1, 2 or 3 transit compartments, transit statement,",
                                                  "Weibull, double or triple Weibull, gamma delay and inverse Gaussian delay - single, double or triple - as in Phoenix).")
                  else if (R$route == "ivoral") " (IV + oral: the traditional models; the lag time is on the oral dose; F estimated.)"
                  else if (R$route == "oral") " (Infusion into the depot: the traditional models only.)" else " (IV: the traditional models.)"),
              if (any(L$kind == "spec")) div(class = "small mb-1", style = "color:#5b3b8c;",
                  icon("diagram-project"), tags$b(" From the components: "),
                  sprintf("%d model(s) of the Guided tab are in the list (\"my list: ...\", \"components: ...\"). ", sum(L$kind == "spec")),
                  "They are tested like any other candidate, so a structure the built-in ladder cannot express - 3 routes, a split dose, ",
                  "a saturable or one-way peripheral - can be compared at any point of the model development. Two of them are compared by ",
                  "the likelihood ratio test when one is the other with something switched off, otherwise by AIC; a component model against ",
                  "a built-in rung is always AIC. Only models with ONE response are offered: a metabolite or PD response would be fitted to ",
                  "more data than the others, and then neither test means anything."),
              if (length(mine) || length(left)) div(class = "border rounded px-2 py-1 mb-1 small", style = "background:#f4f9f4;",
                  if (length(mine)) tagList(tags$b(sprintf("My list of models: %d in this search. ", length(mine))),
                    actionLink(ns("auto_only_mine"), "Test only my list"), " (the first one is the starting model)."),
                  if (length(left)) tagList(div(class = "text-warning", "Not in this search:"), tags$ul(class = "mb-0", lapply(left, tags$li))))
              else div(class = "small text-muted mb-1", "Your own combinations: Guided tab, \"Add to my list of models\"; they then appear here."),
              selectizeInput(ns("auto_mod"), NULL, stats::setNames(L$id, L$label), sel, multiple = TRUE, width = "100%",
                             options = list(plugins = list("remove_button"))),
              uiOutput(ns("auto_order"))) })
    output$auto_order <- renderUI({ R <- auto_route(); req(R); L <- auto_rows(); s <- input$auto_mod
      if (!length(s) || identical(input$auto_how, "mine")) return(NULL)
      div(class = "small mb-2", tags$b("Order of the test: "), paste(sprintf("%d) %s", seq_along(s), L$label[match(s, L$id)]), collapse = "   "),
          div(class = "text-muted", "Rule: each model is compared with the best one so far (likelihood ratio test when nested, else AIC). For each number of compartments the lag time ",
              "choice of the best model is used first, then the other variant is tested; more compartments not significant = no more compartments.",
              if (any(L$kind[match(s, L$id)] == "abs", na.rm = TRUE)) paste(" Absorption models go on the number of compartments of the best model so far (initial Ktr = N x Ka for N transit compartments; transit statement:",
                "the Ktr of the last chain tested and Ntr = N - 1, else Ntr = 1 and Ktr = 2 x Ka); one rejected by the likelihood ratio test (nested) stops its family",
                "(transit / Weibull / gamma delay / inverse Gaussian delay),",
                "one that only loses on AIC does not. Once one is kept,",
                "later compartment models keep that absorption."))) })
    output$auto_covs <- renderUI({ cv <- auto_cv()
      if (is.null(cv)) return(div(class = "small text-muted mb-2", "Choose the dataset and map the subject ID (Data tab)."))
      if (!nrow(cv)) return(div(class = "small text-muted mb-2", "No subject covariate found in the dataset (numeric column, one value per subject): only the structural models will be tested."))
      cur <- isolate(input$auto_cov); sel <- if (!is.null(cur)) intersect(cur, cv$name) else cv$name[!cv$design]
      cats <- isolate(input$auto_cat); cats <- if (!is.null(cats)) intersect(cats, cv$name) else cv$name[cv$type == "cat"]
      tagList(div(style = "max-height: 160px; overflow-y: auto;",
                  checkboxGroupInput(ns("auto_cov"), NULL, stats::setNames(cv$name, sprintf("%s - %s%s", cv$name, cv$summary, ifelse(cv$design, " (design variable)", ""))), sel)),
              selectizeInput(ns("auto_cat"), "Categorical (the others are continuous)", cv$name, cats, multiple = TRUE, width = "100%",
                             options = list(plugins = list("remove_button")))) })
    observeEvent(input$auto_docs, { up <- input$auto_docs; if (is.null(up) || !nrow(up)) return()
      dd <- file.path(get0("PKR_HOME", ifnotfound = MB_HOME), "report_documents"); dir.create(dd, recursive = TRUE, showWarnings = FALSE)
      D <- auto_docs()
      for (k in seq_len(nrow(up))) { dst <- file.path(dd, up$name[k]); file.copy(up$datapath[k], dst, overwrite = TRUE)
        D[[up$name[k]]] <- list(name = up$name[k], path = normalizePath(dst, winslash = "/"),
                                role = if (exists("pkr_doc_role", mode = "function")) pkr_doc_role(up$name[k]) else "Other") }
      auto_docs(D) })
    output$auto_docs_list <- renderUI({ D <- auto_docs(); if (!length(D)) return(NULL)
      tagList(div(class = "small mb-1", tags$b("Documents: "), paste(vapply(D, function(d) paste0(d$name, " (", d$role, ")"), ""), collapse = ", ")),
              actionButton(ns("auto_docs_clear"), "Remove the documents", class = "btn-sm btn-outline-secondary mb-2", icon = icon("xmark"))) })
    observeEvent(input$auto_docs_clear, auto_docs(list()))
    # ---- AUTOMATIC CATEGORICAL SCORE (mg_auto_cat_run): the score column, what drives it, the shape of the drug effect,
    # the strata of the empirical logits, the random effect on the baseline; then logits -> multi() -> VPC -> report
    acat_cols <- reactive({ D <- dat(); mp <- bmap(); if (is.null(D) || is.null(mp) || is.na(mp["id"]) || is.na(mp["time"])) return(NULL)
      d <- D$d; used <- unname(mp[c("id", "time", rv$m$doses$cmt, rv$m$obs$name[rv$m$obs$err != "cat"])]); used <- used[!is.na(used)]
      isnum <- vapply(d, function(x) sum(is.finite(suppressWarnings(as.numeric(as.character(x))))) > 0, TRUE)
      sc <- names(d)[isnum & !names(d) %in% used & vapply(d, function(x) { v <- suppressWarnings(as.numeric(as.character(x))); v <- v[is.finite(v)]
        length(v) > 0 && all(v == round(v)) && length(unique(v)) %in% 2:10 }, TRUE)]
      cn <- names(d)[isnum & !names(d) %in% used & vapply(d, function(x) { v <- suppressWarnings(as.numeric(as.character(x))); v <- v[is.finite(v)]
        length(v) > 0 && all(v == round(v)) && all(v >= 0) && length(unique(v)) >= 2 }, TRUE)]
      list(d = d, mp = mp, score = sc, cnt = cn, num = names(d)[isnum & !names(d) %in% c(mp[["id"]], mp[["time"]])], used = used) })
    output$auto_cat_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      m <- rv$m; mv <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)); has_pk <- length(mv) > 0
      pref <- c(X$score[grepl("SCORE|CAT|GRADE|SEV|LEVEL|RESP", toupper(X$score))], X$score)
      skp <- unique(c(X$used, input$auto_c_col %||% ""))
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      div(class = "border rounded p-2 mb-2", style = "background:#f4f6fb;",
        div(class = "small text-muted mb-2", "The app follows the method of the multi-level course: ", tags$b("(1)"), " the proportion of each level and above, per stratum and time, ",
            "is turned into an empirical logit ln((y + 0.5) / (n - y + 0.5)) - an approximate continuous response; ", tags$b("(2)"), " a continuous model of these logits is fitted ",
            "(weighted least squares; the PK fitted first, then fixed); ", tags$b("(3)"), " its estimates are the initial values of the true categorical model (multi()), fitted in NLME; ",
            tags$b("(4)"), " categorical VPC by stratum, then the report. It runs in tab 3."),
        if (!length(X$score)) div(class = "alert alert-warning py-1 px-2 small", "No column with 2 - 10 whole-number levels (other than those already mapped)."),
        selectInput(ns("auto_c_col"), tags$span(class = "fw-bold", "1. Which column holds the score?"), X$score, iso("auto_c_col", pref[1])),
        radioButtons(ns("auto_c_kind"), tags$span(class = "fw-bold", "2. What drives the score?"),
                     c(if (has_pk) c("The concentration of the PK model in the builder" = "model"), "A column of the dataset (dose, AUC ...)" = "column",
                       "Nothing: time and baseline only (placebo, disease)" = "none"), iso("auto_c_kind", if (has_pk) "model" else "column"), inline = TRUE),
        conditionalPanel("input.auto_c_kind == 'model'", ns = ns,
          div(class = "d-flex gap-2 align-items-end", div(style = "width:200px;", selectInput(ns("auto_c_drv"), "Exposure (model variable)", mv, iso("auto_c_drv", mv[1]))),
              div(class = "small text-muted mb-3", "The PK model of the builder is kept; its PK observations (if mapped) are fitted with the score. ",
                  "Tip: find the PK model first (PK automatic route), open its final model here, then come back."))),
        conditionalPanel("input.auto_c_kind == 'column'", ns = ns,
          selectInput(ns("auto_c_dcol"), "Exposure column", setdiff(X$num, input$auto_c_col), iso("auto_c_dcol", c(X$num[grepl("DOSE|AUC|CAVG|EXPO", toupper(X$num))], X$num)[1]))),
        conditionalPanel("input.auto_c_kind != 'none'", ns = ns,
          radioButtons(ns("auto_c_eff"), tags$span(class = "fw-bold", "3. Shape of the drug effect (on the logit)"), MG_CAT_EFF[!MG_CAT_EFF %in% c("emax", "none")], iso("auto_c_eff", "emax_inc")),
          div(class = "small text-muted mb-2", "Starting values: Emax = 1, EC50 = the middle (median) of the exposure in the data, Hill coefficient = 1. ",
              "'Raises' = more of the higher levels with more drug.")),
        selectizeInput(ns("auto_c_strata"), tags$span(class = "fw-bold", "4. Strata (one set of empirical logits per value; none = all subjects together)"), cand,
                       iso("auto_c_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        div(class = "small text-muted mb-2", "Time: the nominal times when they are shared, else automatic bins (at most 25 per stratum). The same strata split the VPC."),
        checkboxInput(ns("auto_c_eta"), "Subjects differ in their baseline (random effect on a): Laplacian. Untick: no random effect, Naive-Pooled.", iso("auto_c_eta", TRUE)),
        checkboxInput(ns("auto_c_ask"), "When the model is fitted, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_c_ask", TRUE))) })
    # ---- AUTOMATIC COUNT DATA (mg_auto_cnt_run): empirical rates -> continuous fit of the rate -> count models (Poisson / NB / ZI, LRT) -> VPC
    output$auto_cnt_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      m <- rv$m; mv <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)); has_pk <- length(mv) > 0
      pref <- c(X$cnt[grepl("COUNT|CNT|EVENT|SEIZ|EPIS|NUM", toupper(X$cnt))], X$cnt)
      skp <- unique(c(X$used, input$auto_n_col %||% ""))
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      div(class = "border rounded p-2 mb-2", style = "background:#f7f4fb;",
        div(class = "small text-muted mb-2", "The app follows the rate method of the count-data course: ", tags$b("(1)"), " for every count, the rate = count / time since the ",
            "previous count of the subject, placed at the middle of that interval, pooled per stratum and time - an approximate continuous response; ",
            tags$b("(2)"), " a continuous model of these rates (hazard = h0 x time factor x drug factor) is fitted (the PK fitted first, then fixed); ",
            tags$b("(3)"), " its estimates start the count models in NLME: Poisson and, when the data suggest it, negative binomial (variance > mean) and zero-inflated ",
            "(extra zeros), compared by the likelihood ratio test; the time factor is tested (k = 0); ", tags$b("(4)"), " count VPC by stratum, then the report. It runs in tab 3."),
        if (!length(X$cnt)) div(class = "alert alert-warning py-1 px-2 small", "No column with whole numbers >= 0 (other than those already mapped)."),
        selectInput(ns("auto_n_col"), tags$span(class = "fw-bold", "1. Which column holds the counts?"), X$cnt, iso("auto_n_col", pref[1])),
        div(class = "small text-muted mb-2", "Each count = the number of events since the previous count of the same subject (the first one: since its first dose, or time 0)."),
        radioButtons(ns("auto_n_kind"), tags$span(class = "fw-bold", "2. What drives the rate of events?"),
                     c(if (has_pk) c("The concentration of the PK model in the builder" = "model"), "A column of the dataset (dose, AUC ...)" = "column",
                       "Nothing: no drug effect" = "none"), iso("auto_n_kind", if (has_pk) "model" else "column"), inline = TRUE),
        conditionalPanel("input.auto_n_kind == 'model'", ns = ns,
          div(class = "d-flex gap-2 align-items-end", div(style = "width:200px;", selectInput(ns("auto_n_drv"), "Exposure (model variable)", mv, iso("auto_n_drv", mv[1]))),
              div(class = "small text-muted mb-3", "The PK model of the builder is kept; its PK observations (mapped) are fitted with the counts."))),
        conditionalPanel("input.auto_n_kind == 'column'", ns = ns,
          selectInput(ns("auto_n_dcol"), "Exposure column", setdiff(X$num, input$auto_n_col), iso("auto_n_dcol", c(X$num[grepl("DOSE|AUC|CAVG|EXPO", toupper(X$num))], X$num)[1]))),
        conditionalPanel("input.auto_n_kind != 'none'", ns = ns,
          radioButtons(ns("auto_n_drug"), tags$span(class = "fw-bold", "3. Drug effect on the rate"), MG_CNT_DRUG[MG_CNT_DRUG %in% c("emax", "emax0", "imax", "lin")], iso("auto_n_drug", "emax")),
          div(class = "small text-muted mb-2", "Starting values: Emax = 1, EC50 / IC50 = the middle (median) of the exposure, Imax = 0.5 - then fitted to the rates.")),
        radioButtons(ns("auto_n_time"), tags$span(class = "fw-bold", "4. Does the rate change with time (disease, placebo, tolerance)?"),
                     MG_CNT_TIME[MG_CNT_TIME %in% c("none", "exp", "plac")], iso("auto_n_time", "none")),
        checkboxInput(ns("auto_n_ttest"), "Test the time factor at the end (likelihood ratio test: k = 0 / Pmax = 0)", iso("auto_n_ttest", TRUE)),
        radioButtons(ns("auto_n_dist"), tags$span(class = "fw-bold", "5. Distribution of the counts"),
                     c("Let the app decide (Poisson, then negative binomial / zero-inflated if the data suggest it, LRT)" = "auto", MG_CNT_DIST), iso("auto_n_dist", "auto")),
        selectizeInput(ns("auto_n_strata"), tags$span(class = "fw-bold", "6. Strata (one set of rates per value; none = all subjects together)"), cand,
                       iso("auto_n_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        div(class = "small text-muted mb-2", "Time: the interval midpoints, in automatic bins when they differ between subjects (at most 25 per stratum). The same strata split the VPC."),
        checkboxInput(ns("auto_n_eta"), "Subjects differ in their rate (random effect on h0): Laplacian. Untick: no random effect, Naive-Pooled.", iso("auto_n_eta", TRUE)),
        checkboxInput(ns("auto_n_ask"), "When the model is found, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_n_ask", TRUE))) })
    observeEvent(input$auto_cnt_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      col <- input$auto_n_col %||% ""; if (!nzchar(col)) { showNotification("Choose the count column.", type = "error"); return() }
      kind <- input$auto_n_kind %||% "column"; m <- rv$m
      if (kind == "model") {
        if (!nrow(m$doses)) { showNotification("The model in the builder has no dose: build or open the PK model first.", type = "error", duration = 8); return() }
        miss <- setdiff(m$doses$cmt, names(X$mp)); if (length(miss)) { showNotification(paste("Map the dose column of", paste(miss, collapse = ", "), "(Data tab)."), type = "error", duration = 8); return() } }
      if (kind != "model") m <- mg_empty()
      m$obs <- m$obs[!m$obs$err %in% c("cat", "count", "tte", "markov"), , drop = FALSE]
      nm <- if (grepl("^[A-Za-z][A-Za-z0-9_]*$", col) && !col %in% c(m$cmts$name, m$defs$name, mg_params(m)$name, MG_RESERVED)) col else "Count"
      rd <- file.path(MB_RUNS, paste0("auto_cnt_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      mp <- X$mp; if (kind != "model") mp <- mp[names(mp) %in% c("id", "time")]
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      saveRDS(list(what = "count", m = m, map = as.list(mp), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_n_ask), seq = identical(input$auto_seq, 'seq'), a_str = 0.05,
                   cnt = list(col = col, name = nm, drv_kind = kind, drv = if (kind == "model") input$auto_n_drv else if (kind == "column") input$auto_n_dcol else "",
                              drug = input$auto_n_drug %||% "emax", time = input$auto_n_time %||% "none", time_test = isTRUE(input$auto_n_ttest),
                              dist = input$auto_n_dist %||% "auto", strata = input$auto_n_strata %||% character(0), eta = isTRUE(input$auto_n_eta)),
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic count route", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic count route sent to tab 3: counts %s, %s.", col, if (kind == "none") "no drug effect" else paste("driven by", if (kind == "model") input$auto_n_drv else input$auto_n_dcol)),
                       type = "message", duration = 10) })
    # ---- AUTOMATIC CONTINUOUS-TIME MARKOV (mg_auto_mkv_run): states from the data -> transition-proportion fit -> CTMC in NLME -> VPC
    mkv_tr_choices <- function(d, col) { y <- suppressWarnings(as.numeric(as.character(d[[col]]))); cd <- sort(unique(y[is.finite(y)]))
      if (length(cd) < 2) return(character(0)); cds <- format(cd, trim = TRUE)
      unlist(lapply(cds, function(a) paste0(a, "->", setdiff(cds, a)))) }          # 0->1, 0->2, 1->0 ...: the first = the first one up
    output$auto_mkv_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      m <- rv$m; mv <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)); has_pk <- length(mv) > 0
      pref <- c(X$score[grepl("STATE|STAT|RESP|STAGE|SEV", toupper(X$score))], X$score)
      skp <- unique(c(X$used, input$auto_m_col %||% ""))
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      col <- input$auto_m_col %||% pref[1]; trc <- if (length(col) && !is.na(col) && col %in% names(X$d)) mkv_tr_choices(X$d, col) else character(0)
      div(class = "border rounded p-2 mb-2", style = "background:#f2f8f7;",
        div(class = "small text-muted mb-2", "The app follows the transition-proportion method of the builder: ", tags$b("(1)"), " one state per value of the column, ",
            "transitions both ways between the states and one way into a state nobody leaves (dropout); the starting rates from the observed transition matrix; ",
            tags$b("(2)"), " for every stratum and state, the fraction of the subjects in each state at the next record (observed) against the prediction of the model; ",
            "the transition rates (and the drug effect) fitted to these proportions, the PK fitted first and then fixed; ",
            tags$b("(3)"), " these values start the Markov model in NLME; the very small rates are removed and the drug effect is tested (likelihood ratio test); ",
            tags$b("(4)"), " Markov VPC by stratum, then the report. It runs in tab 3."),
        if (!length(X$score)) div(class = "alert alert-warning py-1 px-2 small", "No column with 2 - 10 whole-number values (other than those already mapped)."),
        selectInput(ns("auto_m_col"), tags$span(class = "fw-bold", "1. Which column holds the state?"), X$score, iso("auto_m_col", pref[1])),
        div(class = "small text-muted mb-2", "One state per value (0, 1, 2 ...). A value that nobody leaves in the data (dropout) becomes an absorbing state. ",
            "If the subjects start in different states, the likelihood starts from the first observed state of each subject."),
        radioButtons(ns("auto_m_kind"), tags$span(class = "fw-bold", "2. What drives the transitions?"),
                     c(if (has_pk) c("The concentration of the PK model in the builder" = "model"), "A column of the dataset (dose, AUC ...)" = "column",
                       "Nothing: no drug effect" = "none"), iso("auto_m_kind", if (has_pk) "model" else "none"), inline = TRUE),
        conditionalPanel("input.auto_m_kind == 'model'", ns = ns,
          div(style = "width:220px;", selectInput(ns("auto_m_drv"), "Exposure (model variable)", mv, iso("auto_m_drv", mv[1])))),
        conditionalPanel("input.auto_m_kind == 'column'", ns = ns,
          selectInput(ns("auto_m_dcol"), "Exposure column", setdiff(X$num, input$auto_m_col), iso("auto_m_dcol", c(X$num[grepl("DOSE|AUC|CAVG|EXPO", toupper(X$num))], X$num)[1]))),
        conditionalPanel("input.auto_m_kind != 'none'", ns = ns,
          radioButtons(ns("auto_m_drug"), tags$span(class = "fw-bold", "3. Drug effect on the transition rate"), MG_MKV_DRUG[MG_MKV_DRUG %in% c("emax", "imax", "expo", "lin")], iso("auto_m_drug", "emax")),
          selectizeInput(ns("auto_m_tr"), "On which transitions (from -> to)?", trc, iso("auto_m_tr", trc[1]), multiple = TRUE, width = "100%",
                         options = list(plugins = list("remove_button"))),
          div(class = "small text-muted mb-2", "Rate = baseline x drug factor. Starting values: Emax 1, Imax 0.5, EC50 / IC50 = the median exposure."),
          checkboxInput(ns("auto_m_dtest"), "Test the drug effect at the end (likelihood ratio test)", iso("auto_m_dtest", TRUE))),
        checkboxInput(ns("auto_m_prune"), "Remove the very small rates (below 5 % of the largest rate out of the same state) if the likelihood ratio test allows it", iso("auto_m_prune", TRUE)),
        selectizeInput(ns("auto_m_strata"), tags$span(class = "fw-bold", "4. Strata (one set of proportions per value; none = all subjects together)"), cand,
                       iso("auto_m_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        checkboxInput(ns("auto_m_eta"), "Subjects differ (random effect on the rate with the drug effect, else the first rate out of the start state): Laplacian. Untick: Naive-Pooled.", iso("auto_m_eta", TRUE)),
        checkboxInput(ns("auto_m_ask"), "When the model is found, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_m_ask", TRUE))) })
    observeEvent(input$auto_mkv_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      col <- input$auto_m_col %||% ""; if (!nzchar(col)) { showNotification("Choose the state column.", type = "error"); return() }
      if (!grepl("^[A-Za-z][A-Za-z0-9_]*$", col)) { showNotification("The state column needs a simple name (letters, digits, _).", type = "error"); return() }
      kind <- input$auto_m_kind %||% "none"; m <- rv$m
      if (kind == "model") {
        if (!nrow(m$doses)) { showNotification("The model in the builder has no dose: build or open the PK model first.", type = "error", duration = 8); return() }
        miss <- setdiff(m$doses$cmt, names(X$mp)); if (length(miss)) { showNotification(paste("Map the dose column of", paste(miss, collapse = ", "), "(Data tab)."), type = "error", duration = 8); return() } }
      if (kind != "model") m <- mg_empty()
      m$obs <- m$obs[!m$obs$err %in% c("cat", "count", "tte", "markov"), , drop = FALSE]
      if (is.data.frame(m$mkv)) m$mkv <- m$mkv[0, , drop = FALSE]
      rd <- file.path(MB_RUNS, paste0("auto_mkv_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      mp <- X$mp; if (kind != "model") mp <- mp[names(mp) %in% c("id", "time")]
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      saveRDS(list(what = "markov", m = m, map = as.list(mp), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_m_ask), seq = identical(input$auto_seq, 'seq'), a_str = 0.05,
                   mkv = list(col = col, name = col, drv_kind = kind, drv = if (kind == "model") input$auto_m_drv else if (kind == "column") input$auto_m_dcol else "",
                              drug = input$auto_m_drug %||% "emax", drug_tr = input$auto_m_tr %||% character(0), drug_test = isTRUE(input$auto_m_dtest),
                              prune = isTRUE(input$auto_m_prune), strata = input$auto_m_strata %||% character(0), eta = isTRUE(input$auto_m_eta)),
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic Markov route", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic Markov route sent to tab 3: states in %s, %s.", col, if (kind == "none") "no drug effect" else paste("driven by", if (kind == "model") input$auto_m_drv else input$auto_m_dcol)),
                       type = "message", duration = 10) })
    # ---- AUTOMATIC TIME TO EVENT (mg_auto_tte_run): hazard model -> Kaplan-Meier search of the initial values -> NLME -> KM VPC
    tte_cols <- function(X) Filter(function(n) { y <- suppressWarnings(as.numeric(as.character(X$d[[n]])))
      mg_tte_codes_ok(y) && any(y[is.finite(y)] != 0) && !n %in% X$used }, names(X$d))
    output$auto_tte_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      m <- rv$m; mv <- unique(c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)); has_pk <- length(mv) > 0
      ec <- tte_cols(X); pref <- c(ec[grepl("EVENT|EVT|DEATH|RELAPSE|TTE|DV", toupper(ec))], ec)
      skp <- unique(c(X$used, input$auto_t_col %||% ""))
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      div(class = "border rounded p-2 mb-2", style = "background:#f7f4fa;",
        div(class = "small text-muted mb-2", "The app replaces the trial and error with the sliders: ", tags$b("(1)"), " hazard = h0 x time factor x drug factor, ",
            "h0 starting at the crude event rate (events / follow-up), EC50 / IC50 at the median exposure; with a PK model: ", tags$b("the average PK"),
            " first (quick NCA, then the typical curve of each stratum fitted to the concentrations and fixed); ",
            tags$b("(2)"), " a search of the hazard parameters (each one x 0.001 ... x 1000, then a local fit) so that the predicted survival follows the ",
            "observed Kaplan-Meier of each stratum; if no good region is found the log says so (then play yourself with the initial estimates); ",
            tags$b("(3)"), " these values start the time-to-event model in NLME; the time factor and the drug effect are tested (likelihood ratio test); ",
            tags$b("(4)"), " Kaplan-Meier VPC by stratum, then the report. It runs in tab 3."),
        if (!length(ec)) div(class = "alert alert-warning py-1 px-2 small", "No event column found: a column with 0 (censored), 1 (event), 2 (interval) or -n (n events), not already mapped."),
        selectInput(ns("auto_t_col"), tags$span(class = "fw-bold", "1. Which column holds the events?"), ec, iso("auto_t_col", pref[1])),
        div(class = "small text-muted mb-2", "1 = event at that time, 0 = no event (censored) at that time, 2 = an event since the previous record, -n = n events since the previous record. ",
            "First event only or repeated events: the app sees it in the data."),
        radioButtons(ns("auto_t_kind"), tags$span(class = "fw-bold", "2. What drives the hazard?"),
                     c(if (has_pk) c("The concentration of the PK model in the builder" = "model"), "A column of the dataset (dose, AUC ...)" = "column",
                       "Nothing: no drug effect" = "none"), iso("auto_t_kind", if (has_pk) "model" else "column"), inline = TRUE),
        conditionalPanel("input.auto_t_kind == 'model'", ns = ns,
          div(style = "width:220px;", selectInput(ns("auto_t_drv"), "Exposure (model variable)", mv, iso("auto_t_drv", mv[1])))),
        conditionalPanel("input.auto_t_kind == 'column'", ns = ns,
          selectInput(ns("auto_t_dcol"), "Exposure column", setdiff(X$num, input$auto_t_col), iso("auto_t_dcol", c(X$num[grepl("DOSE|AUC|CAVG|EXPO", toupper(X$num))], X$num)[1]))),
        conditionalPanel("input.auto_t_kind != 'none'", ns = ns,
          radioButtons(ns("auto_t_drug"), tags$span(class = "fw-bold", "3. Drug effect on the hazard"), MG_TTE_DRUG[!MG_TTE_DRUG %in% c("none", "expr")], iso("auto_t_drug", "emax")),
          checkboxInput(ns("auto_t_dtest"), "Test the drug effect at the end (likelihood ratio test)", iso("auto_t_dtest", TRUE))),
        radioButtons(ns("auto_t_time"), tags$span(class = "fw-bold", "4. Does the hazard change with time?"), MG_TTE_TIME, iso("auto_t_time", "none")),
        conditionalPanel("input.auto_t_time == 'expr'", ns = ns,
          textInput(ns("auto_t_texpr"), "Time factor (t = time; new names become parameters)", iso("auto_t_texpr", "exp(-kt * t)"))),
        conditionalPanel("input.auto_t_time != 'none'", ns = ns,
          checkboxInput(ns("auto_t_ttest"), "Test the time factor at the end (likelihood ratio test against a constant hazard)", iso("auto_t_ttest", TRUE))),
        selectizeInput(ns("auto_t_strata"), tags$span(class = "fw-bold", "5. Strata (one Kaplan-Meier per value; none = all subjects together)"), cand,
                       iso("auto_t_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        radioButtons(ns("auto_t_eta"), tags$span(class = "fw-bold", "6. Random effect on h0 (subjects differ: frailty)"),
                     c("Let the app decide: yes with repeated events, no with one event per subject" = "auto", "Yes (Laplacian)" = "yes", "No (Naive-Pooled)" = "no"), iso("auto_t_eta", "auto")),
        checkboxInput(ns("auto_t_ask"), "When the model is found, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_t_ask", TRUE))) })
    observeEvent(input$auto_tte_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      col <- input$auto_t_col %||% ""; if (!nzchar(col)) { showNotification("Choose the event column.", type = "error"); return() }
      if (!grepl("^[A-Za-z][A-Za-z0-9_]*$", col)) { showNotification("The event column needs a simple name (letters, digits, _).", type = "error"); return() }
      kind <- input$auto_t_kind %||% "column"; m <- rv$m
      if (kind == "model") {
        if (!nrow(m$doses)) { showNotification("The model in the builder has no dose: build or open the PK model first.", type = "error", duration = 8); return() }
        miss <- setdiff(m$doses$cmt, names(X$mp)); if (length(miss)) { showNotification(paste("Map the dose column of", paste(miss, collapse = ", "), "(Data tab)."), type = "error", duration = 8); return() } }
      if (kind != "model") m <- mg_empty()
      m$obs <- m$obs[!m$obs$err %in% c("cat", "count", "tte", "markov"), , drop = FALSE]
      nm <- if (!col %in% c(m$cmts$name, m$defs$name, mg_params(m)$name, MG_RESERVED)) col else "Event"
      rd <- file.path(MB_RUNS, paste0("auto_tte_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      mp <- X$mp; if (kind != "model") mp <- mp[names(mp) %in% c("id", "time")]
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      ev <- input$auto_t_eta %||% "auto"
      saveRDS(list(what = "tte", m = m, map = as.list(mp), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_t_ask), seq = identical(input$auto_seq, 'seq'), a_str = 0.05,
                   tte = list(col = col, name = nm, drv_kind = kind, drv = if (kind == "model") input$auto_t_drv else if (kind == "column") input$auto_t_dcol else "",
                              drug = input$auto_t_drug %||% "emax", drug_test = isTRUE(input$auto_t_dtest), time = input$auto_t_time %||% "none",
                              texpr = input$auto_t_texpr %||% "", time_test = isTRUE(input$auto_t_ttest), strata = input$auto_t_strata %||% character(0),
                              eta = if (ev == "auto") "auto" else ev == "yes"),
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic time-to-event route", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic time-to-event route sent to tab 3: events in %s, %s.", col, if (kind == "none") "no drug effect" else paste("driven by", if (kind == "model") input$auto_t_drv else input$auto_t_dcol)),
                       type = "message", duration = 10) })
    # ---- AUTOMATIC PK/PD (mg_auto_pkpd_run): the PK model of the builder + Emax / indirect response -> the average PK ->
    # PD starting values from the data -> PD fitted with the PK fixed -> PK and PD in NLME (the user helps when it fails) -> VPC
    pk_obs_of <- function(m) { cn <- m$cmts$conc[nzchar(m$cmts$conc)]; m$obs$name[m$obs$pred %in% cn & !m$obs$err %in% c("cat", "count", "tte", "markov")] }
    output$auto_pkpd_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      m <- rv$m; mv <- unique(m$cmts$conc[nzchar(m$cmts$conc)]); po <- pk_obs_of(m)
      pkc <- unname(unlist(X$mp[intersect(c(m$doses$cmt, po, "ADDL", "II", "SS"), names(X$mp))]))
      pc <- setdiff(X$num, pkc); pref <- c(pc[grepl("EFF|RESP|^R|PD|EOBS|ROBS|SCORE|BIOM", toupper(pc))], pc)
      skp <- unique(c(X$used, input$auto_p_col %||% ""))
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = skp), error = function(e) character(0))
      iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      div(class = "border rounded p-2 mb-2", style = "background:#f4f6fb;",
        div(class = "small text-muted mb-2", "The app starts from the PK model in the builder (any PK model of the PK route: IV, oral, IV + oral, infusions, 1 - 3 compartments) and adds the PD: ",
            tags$b("(1)"), " the average PK: quick NCA starting values, then the typical curve of each stratum fitted to the concentrations and fixed; ",
            tags$b("(2)"), " PD starting values from the data: E0 / R0 = the first observed PD value, Emax (or Imax) = the maximum effect seen, EC50 (IC50) = from the average PK: the concentration ",
            "at half the maximum effect (direct effect) or the median concentration (indirect response, effect compartment), Kout = ln 2 / the delay between the peak concentration and the peak effect, Gam = 1; then the PD fitted with the PK fixed; ",
            tags$b("(3)"), " PK and PD estimated together in NLME from these values; ", tags$b("(4)"), " if something fails the app asks you for other initial values (tab 3); ",
            tags$b("(5)"), " VPC of the PK and the PD, then the report."),
        if (!length(po)) div(class = "alert alert-warning py-1 px-2 small", "The model in the builder has no PK observation (a response predicted by a concentration): build or open the PK model first and map its concentrations."),
        selectInput(ns("auto_p_col"), tags$span(class = "fw-bold", "1. Which column holds the PD response?"), pc, iso("auto_p_col", pref[1])),
        div(style = "width:260px;", selectInput(ns("auto_p_drv"), "Driving concentration (model variable)", mv, iso("auto_p_drv", mv[1]))),
        radioButtons(ns("auto_p_kind"), tags$span(class = "fw-bold", "2. Direct or indirect effect?"),
                     c("Direct effect (Emax): the effect follows the concentration" = "direct", "Indirect response: the drug changes the production or the loss of the response" = "indirect"),
                     iso("auto_p_kind", "direct")),
        radioButtons(ns("auto_p_dir"), tags$span(class = "fw-bold", "3. Does the drug enhance or inhibit?"),
                     c("Enhance (stimulation: Emax, EC50)" = "enhance", "Inhibit (Imax between 0 and 1, IC50)" = "inhibit"), iso("auto_p_dir", "enhance"), inline = TRUE),
        conditionalPanel("input.auto_p_kind == 'indirect'", ns = ns,
          radioButtons(ns("auto_p_where"), tags$span(class = "fw-bold", "4. On the production (Kin) or on the loss (Kout) of the response?"),
                       c("Production Kin (models I inhibit, III stimulate)" = "prod", "Loss Kout (models II inhibit, IV stimulate)" = "loss"), iso("auto_p_where", "prod"), inline = TRUE),
          div(class = "small text-muted mb-2", "Baseline at steady state: dR/dt = Kin x (drug on Kin) - Kout x (drug on Kout) x R, R(0) = R0, Kin = R0 x Kout.")),
        conditionalPanel("input.auto_p_kind == 'direct'", ns = ns,
          checkboxInput(ns("auto_p_ecomp"), "4. Through an effect compartment (the effect lags behind the concentration: dCe/dt = ke0 x (C - Ce))", iso("auto_p_ecomp", FALSE))),
        radioButtons(ns("auto_p_shape"), tags$span(class = "fw-bold", "5. Shape of the Emax curve"), MG_PKPD_SHAPE, iso("auto_p_shape", "test")),
        selectizeInput(ns("auto_p_strata"), tags$span(class = "fw-bold", "6. Strata (one average PK and one mean PD per value; none = all subjects together)"), cand,
                       iso("auto_p_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        checkboxInput(ns("auto_p_help"), "If the automatic search finds no good region or the fit fails, ask me (tab 3) for other initial values", iso("auto_p_help", TRUE)),
        checkboxInput(ns("auto_p_ask"), "When the model is found, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_p_ask", TRUE))) })
    observeEvent(input$auto_pkpd_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      col <- input$auto_p_col %||% ""; if (!nzchar(col)) { showNotification("Choose the PD column.", type = "error"); return() }
      m <- rv$m; po <- pk_obs_of(m)
      if (!nrow(m$doses)) { showNotification("The model in the builder has no dose: build or open the PK model first.", type = "error", duration = 8); return() }
      miss <- setdiff(c(m$doses$cmt, po), names(X$mp)); if (length(miss)) { showNotification(paste("Map", paste(miss, collapse = ", "), "to their dataset columns (Data tab)."), type = "error", duration = 8); return() }
      if (!length(po)) { showNotification("The model has no PK observation (a response predicted by a concentration).", type = "error", duration = 8); return() }
      extra <- setdiff(m$obs$name, po)
      m$obs <- m$obs[m$obs$name %in% po, , drop = FALSE]
      rd <- file.path(MB_RUNS, paste0("auto_pkpd_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      mp <- X$mp[!names(X$mp) %in% extra]
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      saveRDS(list(what = "pkpd", m = m, map = as.list(mp), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_p_ask), seq = identical(input$auto_seq, 'seq'), ask_help = isTRUE(input$auto_p_help), a_str = 0.05,
                   pkpd = list(col = col, kind = input$auto_p_kind %||% "direct", dir = input$auto_p_dir %||% "enhance", where = input$auto_p_where %||% "prod",
                               ecomp = isTRUE(input$auto_p_ecomp) && identical(input$auto_p_kind, "direct"), shape = input$auto_p_shape %||% "test",
                               drv = input$auto_p_drv %||% "", strata = input$auto_p_strata %||% character(0)),
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic PK/PD route", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic PK/PD route sent to tab 3: PD column %s, %s%s.", col, if (identical(input$auto_p_kind, "indirect")) "indirect response" else "direct effect",
                               if (length(extra)) sprintf(" (the other responses of the model, %s, are left out: only its PK part is used)", paste(extra, collapse = ", ")) else ""),
                       type = "message", duration = 10) })
    # ---- MY LIST WITH ANY RESPONSES (mg_auto_list_run): the models of the Guided list (and the one in the builder), each complete,
    # with its own columns; the search of the starting values, NLME, comparison, VPC of every response, report
    alist_cands <- reactive({ mp <- bmap(); if (is.null(mp)) return(list()); L <- list()
      add <- function(id, label, spec, m) { w <- auto_mine_why(m, pk = FALSE); if (!nzchar(w) && !length(pk_obs_of(m))) w <- "it has no concentration response"
        if (!nzchar(w) && (!length(setdiff(m$obs$name, pk_obs_of(m))) || !nrow(m$doses))) w <- if (nrow(m$doses)) "" else "it has no dose"
        dm <- if (nzchar(w)) NULL else auto_dmap(list(dcol = stats::setNames(m$doses$col, m$doses$cmt))); if (!nzchar(w) && length(x <- setdiff(m$doses$cmt, names(dm)))) w <- sprintf("the dose column of %s is not mapped (Data tab)", paste(x, collapse = ", "))
        if (!nzchar(w)) { o <- m$obs$name; if (length(x <- o[!o %in% names(mp) | is.na(mp[o])])) w <- sprintf("%s is not mapped to a column (Data tab)", paste(x, collapse = ", ")) }
        map <- NULL; if (!nzchar(w)) { map <- mp[!names(mp) %in% c(rv$m$doses$cmt, rv$m$obs$name, rv$m$covs$name, names(mk_cov_obs())) & !is.na(mp)]; map[names(dm)] <- dm; map[m$obs$name] <- mp[m$obs$name]
          for (o in mg_mkv(m)$obs) map[mg_mkv_of(m, o)$cov] <- mp[[o]]; cv <- names(mg_cov_model(m)$decl); for (k in cv) map[k] <- if (k %in% names(mp) && !is.na(mp[[k]])) mp[[k]] else k
          p <- mg_scout_levels(m, dat()$d, map); if (length(p)) w <- p[1] }
        L[[length(L) + 1L]] <<- list(id = id, label = label, spec = spec, m = m, map = map, why = w) }
      for (e in mspec_mine()) add(e$id, e$label, e$spec, tryCatch(mspec_build(e$spec), error = function(err) NULL))
      if (!isTRUE(input$hand) && nrow(rv$m$cmts)) { now <- mg_pml(rv$m)
        if (!any(vapply(L, function(e) !is.null(e$m) && !is.character(e$m) && identical(mg_pml(e$m)[-1], now[-1]), TRUE))) add("builder", paste("the model in the builder:", rv$name), NULL, rv$m) }
      L })
    output$auto_list_ui <- renderUI({ X <- acat_cols()
      if (is.null(X)) return(div(class = "alert alert-warning py-1 px-2 small", "Load the dataset and map the subject ID and the time (Data tab) first."))
      L <- alist_cands(); ok <- Filter(function(e) !nzchar(e$why), L); no <- Filter(function(e) nzchar(e$why), L); iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      cand <- tryCatch(mb_strata_cand(X$d, X$mp[["id"]], skip = X$used), error = function(e) character(0)); st0 <- tryCatch(mb_strata_cols(X$d, X$mp[["id"]], skip = X$used), error = function(e) character(0))
      ids <- vapply(ok, `[[`, "", "id"); was <- isolate(input$auto_l_sel); mine <- ids[ids != "builder"]
      div(class = "border rounded p-2 mb-2", style = "background:#f4f6fb;",
        div(class = "small text-muted mb-2", "Each model of the list is complete: its PK and all its responses. ", tags$b("(1)"), " the average PK (quick NCA, curve stripping, the starting values of the transit and delay models), then fixed; ",
          tags$b("(2)"), " the search of the starting values of every other response in plain R; ", tags$b("(3)"), " the complete model in NLME; ", tags$b("(4)"), " compared with the best so far (likelihood ratio test when one contains the other, else AIC); ",
          tags$b("(5)"), " VPC of every response and the report.", if (identical(input$auto_what, "chain")) " In one run, the PK part of these models is replaced by the PK model found in stage 1." else " No covariate search here: choose Everything in one run above for that, or do it afterwards on the final model."),
        if (!length(ok)) div(class = "alert alert-warning py-1 px-2 small", "No model ready. Make the models in the Guided tab (Add to my list of models), open one of them in the builder and map its responses in the Data tab.")
        else checkboxGroupInput(ns("auto_l_sel"), tags$span(class = "fw-bold", "1. The models, in this order"), stats::setNames(ids, vapply(ok, `[[`, "", "label")), if (is.null(was) || !length(intersect(was, ids))) (if (length(mine)) mine else ids) else intersect(was, ids), width = "100%"),
        if (length(no)) div(class = "small text-muted mb-2", tags$b("Not possible now: "), tags$ul(class = "mb-0", lapply(no, function(e) tags$li(e$label, ": ", e$why, ".")))),
        checkboxInput(ns("auto_l_shapes"), "2. Let the search choose the best shape of each response (drug effect, time effect, PD model). Off = my shapes, only their starting values", iso("auto_l_shapes", FALSE), width = "100%"),
        selectizeInput(ns("auto_l_strata"), tags$span(class = "fw-bold", "3. Strata (average PK and VPC; none = all subjects together)"), cand, iso("auto_l_strata", st0), multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"), placeholder = "none: all subjects together")),
        if (!identical(input$auto_what, "chain")) checkboxInput(ns("auto_l_ask"), "When the model is found, ask me (tab 3) how to stratify the VPC and how many replicates", iso("auto_l_ask", TRUE))) })
    observeEvent(input$auto_list_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      L <- Filter(function(e) !nzchar(e$why) && e$id %in% input$auto_l_sel, alist_cands()); if (!length(L)) { showNotification("Choose at least one model of the list.", type = "error"); return() }
      rd <- file.path(MB_RUNS, paste0("auto_list_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings(); sh <- isTRUE(input$auto_l_shapes)
      C <- lapply(L, function(e) { e$map <- as.list(e$map); e$pk <- if (is.null(e$spec)) "builder" else mspec_label(mspec_part(e$spec))
        if (sh && !is.null(e$spec) && e$spec$pd$kind != "none") { A <- mspec_resp_alts(e$spec, "pd"); e$pdm <- stats::setNames(lapply(A, mspec_build), vapply(A, mspec_label, "")) }; e })
      N <- outer(seq_along(C), seq_along(C), Vectorize(function(a, b) a != b && !is.null(C[[a]]$spec) && !is.null(C[[b]]$spec) && isTRUE(mspec_nested(C[[a]]$spec, C[[b]]$spec))))
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd()); mp <- X$mp
      saveRDS(list(what = "list", m = rv$m, map = as.list(mp), cands = C, nest = N, shapes = sh, strata = input$auto_l_strata %||% character(0), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_l_ask), seq = identical(input$auto_seq, "seq"), a_str = 0.05,
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""), pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd); mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic route of my list of models", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic route sent to tab 3: %d model(s) of the list%s.", length(C), if (sh) ", the shapes chosen by the search" else ""), type = "message", duration = 10) })
    # ---- EVERYTHING IN ONE RUN (mg_auto_chain_run): the PK models to test (those of the app for this route + the PK of the models of the
    # list the app does not have), the covariates, then the responses of the list on the PK model found
    chain_std <- function(s) !length(s$mets) && identical(s$elim, "linear") && all(vapply(s$routes, function(r) r$split == 1L && r$delay == "none" && !nzchar(r$expr), TRUE)) && all(vapply(s$peri, function(p) p$ways == 2L && p$kinetics == "linear" && !nzchar(p$expr), TRUE))
    chain_pk <- reactive({ R <- auto_route(); mp <- bmap(); if (is.null(R) || is.null(mp)) return(list(why = "Choose the dataset and map it (Data tab) first.")); m <- rv$m; d <- m$doses; po <- pk_obs_of(m)
      if (length(po) != 1L) return(list(why = "The model in the builder needs ONE concentration response (no metabolite) for this run: open a model of your list."))
      am <- m$cmts$kind[match(d$cmt, m$cmts$name)] == "amount"; std <- nrow(d) == 1L || identical(R$route, "ivoral") || length(unique(d$col)) == 1L; L <- NULL; k <- mp[!names(mp) %in% c(d$cmt, m$obs$name, m$covs$name, names(mk_cov_obs()))]; k <- k[!is.na(k)]
      if (std) { m0 <- mg_tpl_pk(1, R$route, "cl", isTRUE(R$inf), FALSE, po_inf = isTRUE(R$po_inf)); L <- mg_auto_ladder(R$route, R$inf); iv <- m0$cmts$kind[match(m0$doses$cmt, m0$cmts$name)] != "amount"
        for (j in seq_len(nrow(m0$doses))) k[m0$doses$cmt[j]] <- mp[[d$cmt[if (identical(R$route, "ivoral")) which(am != iv[j])[1] else 1L]]] }
      else { m0 <- mg_scout_core(m, po); for (x in d$cmt) k[x] <- mp[[x]] }
      o <- m$obs[m$obs$name == po, , drop = FALSE]; o$pred <- "C"; m0$obs <- o; k[po] <- mp[[po]]; SM <- list(); seen <- list()
      for (e in alist_cands()) { if (nzchar(e$why) || is.null(e$spec)) next; s <- mspec_part(e$spec); if ((std && chain_std(s)) || any(vapply(seen, identical, TRUE, s))) next; seen[[length(seen) + 1L]] <- s; z <- mspec_build(s); id <- paste0("pk_", e$id)
        SM[[id]] <- list(id = id, label = paste("my list:", mspec_label(s)), spec = s, model = z, ncmt = sum(z$cmts$kind == "volume"), dcol = stats::setNames(z$doses$col, z$doses$cmt), dmap = e$map[z$doses$cmt]) }
      if (length(SM)) L <- rbind(L, mg_df(id = names(SM), kind = "spec", ncmt = vapply(SM, function(e) as.integer(e$ncmt), 1L), lag = FALSE, abs = "spec", label = vapply(SM, function(e) e$label, "")))
      if (!NROW(L)) return(list(why = "No PK model to test: add models to your list in the Guided tab.")); rownames(L) <- NULL; list(why = "", m = m0, map = k, L = L, SM = SM, R = R) })
    output$auto_chain_ui <- renderUI({ X <- chain_pk(); iso <- function(k, d) { v <- isolate(input[[k]]); if (is.null(v)) d else v }
      div(class = "border rounded p-2 mb-2", style = "background:#f4f9f4;",
        div(class = "small text-muted mb-2", "One click, no question on the way: ", tags$b("Stage 1"), " the PK models below, fitted to the concentrations alone, then the covariates of the PK; ", tags$b("Stage 2"), " the PK model found is put under the responses of your list, ",
          "the starting values are searched and the complete models are fitted; ", tags$b("Stage 3"), " the covariates of the responses; then the VPC of every response and one report. The covariates and the limits p are chosen lower on this page."),
        if (nzchar(X$why)) div(class = "alert alert-warning py-1 px-2 small", X$why) else tagList(
          selectizeInput(ns("auto_ch_mod"), tags$span(class = "fw-bold", sprintf("The PK models to test, in this order (%s)", rt_label(X$R))), stats::setNames(X$L$id, X$L$label), { w <- iso("auto_ch_mod", NULL); if (length(intersect(w, X$L$id))) intersect(w, X$L$id) else X$L$id[X$L$kind != "abs"] },
                         multiple = TRUE, width = "100%", options = list(plugins = list("remove_button"))),
          div(class = "small text-muted mb-1", "Every model is one fit. Click in the box to add the absorption models (transit compartments, Weibull, gamma, inverse Gaussian). \"my list\" = a PK of your list that is not among the models of the app.")),
        checkboxInput(ns("auto_ch_rc"), "Test the covariates on the parameters of the responses too (those with a random effect: the baselines)", iso("auto_ch_rc", TRUE), width = "100%")) })
    observeEvent(input$auto_chain_go, { X <- acat_cols(); K <- chain_pk(); no <- function(x) showNotification(x, type = "error", duration = 10)
      if (is.null(X)) return(no("Load the dataset and map ID and time first (Data tab).")); if (nzchar(K$why)) return(no(K$why))
      L <- Filter(function(e) !nzchar(e$why) && e$id %in% input$auto_l_sel, alist_cands()); if (!length(L)) return(no("Choose at least one model of the list (the responses)."))
      po <- K$m$obs$name; if (!all(vapply(L, function(e) length(setdiff(e$m$obs$name, po)) > 0, TRUE))) return(no("These models have no response besides the concentration: choose The PK model above."))
      lad <- K$L[stats::na.omit(match(input$auto_ch_mod, K$L$id)), , drop = FALSE]; if (!nrow(lad)) return(no("Choose at least one PK model."))
      cv <- auto_cv(); if (is.null(cv)) cv <- mg_auto_covs(data.frame(), "", character(0)); cv <- cv[cv$name %in% (input$auto_cov %||% character(0)), , drop = FALSE]; cv$type <- ifelse(cv$name %in% (input$auto_cat %||% character(0)) & nzchar(cv$levels), "cat", "cont")
      rd <- file.path(MB_RUNS, paste0("auto_all_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { no(conditionMessage(e)); NULL }); if (is.null(df)) return(); RS <- run_settings(); sh <- isTRUE(input$auto_l_shapes); s1 <- Filter(Negate(is.null), lapply(L, `[[`, "spec"))[1][[1]]
      C <- lapply(L, function(e) { e$map <- as.list(e$map); e$resp_label <- e$label
        if (is.null(e$spec)) e$pk <- "builder" else { p <- mspec_label(mspec_part(e$spec)); e$pk <- p; if (startsWith(e$label, p)) e$resp_label <- paste0("PK found", substring(e$label, nchar(p) + 1L)) }
        if (sh && !is.null(e$spec) && e$spec$pd$kind != "none") { A <- mspec_resp_alts(e$spec, "pd"); e$pdm <- stats::setNames(lapply(A, mspec_build), vapply(A, mspec_label, "")) }; e })
      nst <- function(f) outer(seq_along(C), seq_along(C), Vectorize(function(a, b) a != b && !is.null(C[[a]]$spec) && !is.null(C[[b]]$spec) && isTRUE(mspec_nested(f(C[[a]]$spec), f(C[[b]]$spec)))))
      onepk <- function(s) { for (k in setdiff(names(s), c("pd", "aes"))) s[[k]] <- s1[[k]]; s }          # the same PK for all: only the responses are compared
      SM <- K$SM[lad$id[lad$kind == "spec"]]; NS <- if (length(SM)) { M <- outer(seq_along(SM), seq_along(SM), Vectorize(function(a, b) a != b && isTRUE(mspec_nested(SM[[a]]$spec, SM[[b]]$spec)))); M <- matrix(M, length(SM)); dimnames(M) <- list(names(SM), names(SM)); M }
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd()); mp <- X$mp
      saveRDS(list(what = "chain", m = rv$m, map = as.list(mp), cands = C, nest_own = nst(identity), nest_resp = nst(onepk), shapes = sh, strata = input$auto_l_strata %||% character(0), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   pk = list(m = K$m, map = K$map, route = K$R$route, inf = K$R$inf, po_inf = isTRUE(K$R$po_inf), ladder = lad, spec_models = SM, nest = NS), covs = cv, covdecl = cv[, c("name", "type", "center", "levels", "ref"), drop = FALSE], resp_cov = isTRUE(input$auto_ch_rc),
                   a_eta = input$auto_aeta %||% 0.01, afwd = input$auto_fwd %||% 0.05, abwd = input$auto_bwd %||% 0.01,
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = FALSE, seq = identical(input$auto_seq, "seq"), a_str = 0.05,
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""), pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd); mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "everything in one run", t = Sys.time(), rd = rd))
      showNotification(sprintf("Everything in one run sent to tab 3: %d PK model(s), %d covariate(s), %d model(s) of the responses.", nrow(lad), nrow(cv), length(C)), type = "message", duration = 10) })
    # ---- SEARCH OF THE STARTING VALUES in the builder (mg_scout): a proposal; nothing changes before "Use these"
    sc_res <- reactiveVal(NULL)
    observeEvent(input$sc_go, { m <- rv$m; D <- dat(); mp <- bmap(); no <- function(x) showNotification(x, type = "error", duration = 10)
      if (isTRUE(input$hand)) return(no("The PML was edited by hand: the search works on the drawn model."))
      if (is.null(D) || is.null(mp)) return(no("Choose the dataset in the Data tab first.")); W <- mg_scout_split(m)
      if (!length(c(W$pd, W$ae))) return(no("The model has only the PK: its starting values come from the quick NCA and the sliders. Add a PD, a score, a count, an event or a Markov response first."))
      if (length(p <- mg_check(m)$errors)) return(no(p[1])); miss <- setdiff(c("id", "time", m$doses$cmt, m$obs$name), names(mp)[!is.na(mp)]); if (length(miss)) return(no(paste("Map", paste(miss, collapse = ", "), "to a column of the dataset (Data tab).")))
      mp <- mp[!is.na(mp)]; if (length(p <- mg_scout_levels(m, D$d, mp))) return(no(p[1])); all <- !identical(input$sc_what, "own"); pdm <- NULL
      # the other PD models: when the model in the builder is the one the Guided questions describe
      s <- mspec_cur(); if (all && length(W$pd) == 1L && !is.null(s) && s$pd$kind != "none") { g <- mspec_build(s); if (!is.character(g) && identical(g$cmts$name, m$cmts$name) && identical(g$flows$expr, m$flows$expr) && identical(g$obs$name, m$obs$name) && identical(g$obs$pred, m$obs$pred)) { A <- mspec_resp_alts(s, "pd"); pdm <- stats::setNames(lapply(A, mspec_build), vapply(A, mspec_label, "")) } }
      st <- tryCatch(mb_strata_cols(D$d, mp[["id"]], skip = unname(mp)), error = function(e) character(0)); st <- if (length(st)) st[1] else NULL
      r <- withProgress(message = "Search of the starting values", value = 0.05, tryCatch(mg_scout(m, D$d, as.list(mp), shapes = all, keep = FALSE, pd_models = pdm, strata = st, say = function(...) incProgress(0.02, detail = paste(..., sep = ": "))), error = function(e) conditionMessage(e)))
      if (is.character(r)) return(no(paste("Search of the starting values:", r))); r$pml <- mg_pml(m); r$gen <- (sc_res()$gen %||% 0L) + 1L; sc_res(r) })
    sc_id <- function(r, o) paste0("sc", r$gen, "_", gsub("[^A-Za-z0-9_]", "_", o)); sc_pick <- function(r) { P <- list(); for (o in names(r$res)) P[[o]] <- input[[sc_id(r, o)]]; P }
    output$sc_out <- renderUI({ r <- sc_res(); if (is.null(r)) return(NULL); col <- c(good = "#2e7d32", doubtful = "#b26a00", poor = "#c62828")
      div(class = "mt-2", if (!identical(r$pml, tryCatch(mg_pml(rv$m), error = function(e) ""))) div(class = "alert alert-warning py-1 px-2 small mb-1", "The model changed after this search: search again before using it."),
        div(class = "small text-muted", r$pk), if (nzchar(r$note)) div(class = "small text-muted", r$note),
        lapply(names(r$res), function(o) { S <- r$res[[o]]; if (is.null(S$tab)) return(div(class = "alert alert-warning py-1 px-2 small my-1", tags$b(o), ": ", S$err)); t <- S$tab[S$tab$Quality != "not computed", ]
          div(class = "border rounded p-2 my-2", style = "background:white;",
            selectInput(ns(sc_id(r, o)), tags$span(class = "fw-bold", paste0(o, ": the shape to use")), stats::setNames(t$Shape, sprintf("%s%s  (AIC +%.1f, %s)", t$Shape, ifelse(t$Present, " [my model]", ""), t$dAIC, t$Quality)), S$best, width = "100%"),
            plotOutput(ns(paste0(sc_id(r, o), "_p")), height = "260px"),
            tags$details(tags$summary(class = "small", sprintf("All the shapes tried (%d) and their values", nrow(S$tab))), div(style = "overflow-x:auto; max-height:320px;", tags$table(class = "table table-sm small mb-1", tags$thead(tags$tr(lapply(c("Shape", "-2LL", "Parameters", "AIC difference", "Quality", "Values", "Comparison with the data"), tags$th))),
              tags$tbody(lapply(seq_len(nrow(S$tab)), function(i) { z <- S$tab[i, ]; tags$tr(tags$td(z$Shape, if (z$Present) tags$b(" (my model)")), tags$td(z[["-2LL"]]), tags$td(z$NPar), tags$td(z$dAIC), tags$td(style = paste0("color:", if (z$Quality %in% names(col)) col[[z$Quality]] else "#666", ";font-weight:bold;"), z$Quality), tags$td(z$Values), tags$td(z$Note)) }))))) ) }),
        div(class = "small text-muted mb-1", "All the subjects are pooled here: differences between subjects are not seen, so the AIC is a guide to the shape, not the final test (the NLME fit decides). A count keeps its distribution unless you choose another one."),
        div(class = "pk-btns", actionButton(ns("sc_use"), "Use these shapes and values", class = "btn-primary btn-sm", icon = icon("check")), actionButton(ns("sc_drop"), "Close", class = "btn-outline-secondary btn-sm"))) })
    observe({ r <- sc_res(); if (is.null(r)) return(); for (o in names(r$res)) if (!is.null(r$res[[o]]$tab)) local({ S <- r$res[[o]]; k <- sc_id(r, o); output[[paste0(k, "_p")]] <- renderPlot({ sh <- input[[k]] %||% S$best; req(!is.null(S$fits[[sh]]$cells)); mg_scout_plot(S, sh) }) }) })
    observeEvent(input$sc_drop, sc_res(NULL))
    observeEvent(input$sc_use, { r <- sc_res(); if (is.null(r)) return(); if (!identical(r$pml, mg_pml(rv$m))) { showNotification("The model changed after the search: search again first.", type = "error"); return() }
      m <- tryCatch(mg_scout_use(r, sc_pick(r)), error = function(e) conditionMessage(e)); if (is.character(m)) { showNotification(m, type = "error", duration = 10); return() }
      same <- identical(m$cmts$name, rv$m$cmts$name); load_model(m, if (same) rv$pos else tryCatch(mg_layout(m), error = function(e) NULL), rv$name); sc_res(NULL)
      showNotification("The shapes and the starting values are in the model: look at the curves, then Run.", type = "message", duration = 8) })
    observeEvent(input$auto_cat_go, { X <- acat_cols()
      if (is.null(X)) { showNotification("Load the dataset and map ID and time first (Data tab).", type = "error"); return() }
      col <- input$auto_c_col %||% ""; if (!nzchar(col)) { showNotification("Choose the score column.", type = "error"); return() }
      kind <- input$auto_c_kind %||% "column"; m <- rv$m
      if (kind == "model") { pr <- setdiff(run_problems(), chk()$errors); pr <- pr[!grepl(col, pr, fixed = TRUE)]
        if (!nrow(m$doses)) { showNotification("The model in the builder has no dose: build or open the PK model first.", type = "error", duration = 8); return() }
        miss <- setdiff(m$doses$cmt, names(X$mp)); if (length(miss)) { showNotification(paste("Map the dose column of", paste(miss, collapse = ", "), "(Data tab)."), type = "error", duration = 8); return() } }
      if (kind != "model") m <- mg_empty()
      nm <- if (grepl("^[A-Za-z][A-Za-z0-9_]*$", col) && !col %in% c(m$cmts$name, m$defs$name, mg_params(m)$name, MG_RESERVED)) col else "Score"
      rd <- file.path(MB_RUNS, paste0("auto_cat_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      mp <- X$mp; if (kind != "model") mp <- mp[names(mp) %in% c("id", "time")]
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      saveRDS(list(what = "cat", m = m, map = as.list(mp), idcol = mp[["id"]], tcol = mp[["time"]], data_file = normalizePath(df, winslash = "/"),
                   estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd, ask_final = isTRUE(input$auto_c_ask), seq = identical(input$auto_seq, 'seq'), a_str = 0.05,
                   cat = list(col = col, name = nm, drv_kind = kind, drv = if (kind == "model") input$auto_c_drv else if (kind == "column") input$auto_c_dcol else "",
                              eff = input$auto_c_eff %||% "emax_inc", strata = input$auto_c_strata %||% character(0), eta = isTRUE(input$auto_c_eta)),
                   docs = unname(auto_docs()), drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic categorical route", t = Sys.time(), rd = rd))
      showNotification(sprintf("Automatic categorical route sent to tab 3: score %s, %s.", col,
                               if (kind == "none") "no drug effect" else sprintf("%s driven by %s", names(MG_CAT_EFF)[match(input$auto_c_eff, MG_CAT_EFF)], if (kind == "model") input$auto_c_drv else input$auto_c_dcol)),
                       type = "message", duration = 10) })
    # ---- initial estimates before the automatic route: from the step 3 NCA or a fit if there is one, else a QUICK NCA of the data
    init_known <- function() { if (!is.null(nca_tv())) return(TRUE)
      m <- rv$m; pv <- mg_params(m); p <- m$pars
      any(p$name %in% pv$name[pv$role %in% c("volume", "cle")] & is.finite(p$value)) }
    qn_res <- reactiveVal(NULL)
    qn_tab3_txt <- tagList(tags$p("Recommended order for a new dataset:"),
      tags$ol(tags$li("Tab ", tags$b("3 Model"), ": Start, choose the dataset, answer the NCA questions (profiles averaged by dose / arm, IV and oral apart)."),
              tags$li("At the first model, choose ", tags$b("Use a model from the library / the Model builder"), ": the builder opens with the NCA values."),
              tags$li("Back here: ", tags$b("Run everything automatically"), " starts from those values.")))
    observeEvent(input$auto_go, { pr <- auto_problems(); kn <- init_known()
      if (!kn) {                     # only the dose column missing: the quick NCA below asks for it instead of refusing
        it <- map_items(); miss <- setdiff(names(it)[!names(it) %in% MB_OPTIONAL], names(bmap()))
        if (length(miss) && all(miss %in% rv$m$doses$cmt)) pr <- pr[!startsWith(pr, "Not mapped yet") & !pr %in% mb_dosing_problem(bmap())] }
      if (length(pr)) { showNotification(pr[1], type = "error", duration = 8); return() }
      if (kn) start_auto() else quick_init() })
    qn_dc <- reactiveVal(NULL)
    quick_init <- function(dosecol = NULL, strata = NULL) {
      D <- dat(); mp <- bmap(); m <- rv$m; dp <- m$doses$cmt[1]; oc <- mp[m$obs$name[1]]; qn_dc(dosecol)
      R <- auto_route()
      if (identical(R$route, "ivoral")) {                         # IV + oral: both dose columns must be mapped (Data tab)
        cc <- c(iv = mp["A1"][[1]], po = mp["Aa"][[1]])
        if (anyNA(cc) || !all(cc %in% names(D$d))) {
          showNotification("IV + oral: map the IV dose column (A1) and the oral dose column (Aa) in the Data tab first.", type = "error", duration = 10); return(invisible()) }
        dc <- paste(cc, collapse = " / ") } else
      dc <- dosecol %||% (if (dp %in% names(mp)) mp[[dp]] else NA_character_)
      if (is.na(dc) || (!identical(R$route, "ivoral") && !dc %in% names(D$d))) {                     # the dose column is not known -> ask for it
        nc <- names(D$d)[vapply(D$d, function(x) any(is.finite(suppressWarnings(as.numeric(as.character(x))))), logical(1))]
        showModal(modalDialog(title = "Finding initial estimates for you", easyClose = FALSE,
          tags$p("No NCA or earlier fit gives the initial estimates of this dataset, so the app computes them from the data (quick NCA). ",
                 "It does not know which column holds the ", tags$b("doses"), " (dose point ", tags$code(dp), "):"),
          selectInput(ns("qn_dose"), "Dose amounts are in the column", nc, selected = c(nc[grepl("AMT", toupper(nc))], nc[grepl("DOSE|DOSING", toupper(nc))], nc)[1]),
          tags$p(class = "small text-muted", "The column with the amount on the dosing rows only (e.g. AMT). A column like DOSE or ARM, the same on every row of a subject, ",
                 "is the dose group: the app finds it itself and averages the profiles by it."),
          footer = tagList(actionButton(ns("qn_tab3"), "Do the NCA in tab 3 first"), modalButton("Cancel"),
                           actionButton(ns("qn_dose_go"), "Continue", class = "btn-primary"))))
        return(invisible()) }
      showNotification("The app is trying to find initial estimates for you (quick NCA of the data) ...", id = "qnca", duration = NULL)
      on.exit(removeNotification("qnca"), add = TRUE)
      skp <- unique(c(unname(mp), strsplit(dc, " / ", fixed = TRUE)[[1]]))
      cand <- tryCatch(mb_strata_cand(D$d, mp[["id"]], skip = skp), error = function(e) character(0))
      # the strata: the user's choice (dialog), else the dose / arm columns found; none = all subjects together
      st <- if (!is.null(strata)) intersect(strata, cand) else tryCatch(mb_strata_cols(D$d, mp[["id"]], skip = skp), error = function(e) character(0))
      po <- R$route != "iv"
      r <- tryCatch(if (R$route == "ivoral") mb_quick_nca_ivpo(D$d, mp[["id"]], mp[["time"]], mp[["A1"]], mp[["Aa"]], oc, mp["ADDL"], mp["II"], st, inf = isTRUE(R$inf))
                    else mb_quick_nca(D$d, mp[["id"]], mp[["time"]], dc, oc, mp["ADDL"], mp["II"], st, R$route, inf = isTRUE(R$inf)), error = function(e) list(ok = FALSE, notes = conditionMessage(e)))
      r$strat <- st; qn_res(r)
      if (!isTRUE(r$ok)) {
        showModal(modalDialog(title = "Initial estimates could not be found automatically", easyClose = FALSE,
          tags$p("The quick NCA of the data did not work: ", tags$b(paste(r$notes, collapse = "; ")), "."),
          tags$p("The structure of this dataset is not clear to the app. Better do the NCA first:"), qn_tab3_txt,
          footer = tagList(actionButton(ns("qn_plain"), "Run with the values of the builder anyway"), modalButton("Cancel"),
                           actionButton(ns("qn_tab3"), "Do the NCA in tab 3 first", class = "btn-primary"))))
        return(invisible()) }
      tb <- r$tab; if (!po) tb$Ka <- tb$Tlag <- NULL
      showModal(modalDialog(title = "Initial estimates found for you (quick NCA of the data)", size = "l", easyClose = FALSE,
        tags$p(sprintf("%s dosing; profiles averaged %s; dose column %s, response %s%s.", rt_label(R), r$how, dc, oc,
                       if (!is.na(mp["ADDL"])) sprintf(", repeated doses (columns %s and %s)", mp[["ADDL"]], mp[["II"]]) else "")),
        fluidRow(column(8, selectizeInput(ns("qn_strata"), "Strata: one profile per value (none = all subjects together)", cand, st, multiple = TRUE, width = "100%",
                                          options = list(plugins = list("remove_button"), placeholder = "none: all subjects together"))),
                 column(4, div(style = "padding-top:1.9rem;", actionButton(ns("qn_restrat"), "Recompute with these strata", class = "btn-sm btn-outline-primary", icon = icon("rotate"))))),
        div(style = "overflow-x:auto", tags$table(class = "table table-sm small", tags$tr(lapply(names(tb), tags$th)),
                                                 lapply(seq_len(nrow(tb)), function(i) tags$tr(lapply(tb[i, ], function(v) tags$td(as.character(v))))))),
        tags$p(class = "small text-muted", "Descriptive statistics per stratum: concentrations of the FIRST dose (single or multiple dosing), dose-normalised to the median dose of the stratum, ",
               "mean per time point - at the nominal times when most subjects share them, otherwise in automatic bins (as many as the typical number of samples per profile). ",
               "CL = dose / AUCinf of the first dose (the last dosing interval at steady state only when AUCinf is more than 30 % extrapolated); ",
               "V = CL / lambda_z; Ka from Tmax and lambda_z. Proposed = median over the strata. ",
               "V2, Cl2, V3, Cl3: curve stripping (method of residuals) of the same mean profiles, used when a model gets a 2nd or 3rd compartment; ",
               "NA = not possible (a negative value or too few points): the model then starts from V2 = V3 = V, Cl2 = Cl3 = Cl. Rough values are fine: every later model starts from the estimates of the best model so far."),
        if (length(r$notes)) tags$p(class = "small", icon("circle-info"), paste(r$notes, collapse = "; ")),
        fluidRow(column(4, numericInput(ns("qn_cl"), "CL (clearance)", r$tv[["tvCl"]], min = 0)),
                 column(4, numericInput(ns("qn_v"), "V (central volume)", r$tv[["tvV"]], min = 0)),
                 if (po) column(4, numericInput(ns("qn_ka"), "Ka (absorption rate)", r$tv[["tvKa"]], min = 0))),
        if (R$route == "ivoral") fluidRow(column(4, numericInput(ns("qn_f"), "F (absolute bioavailability, 0 - 1)", r$tv[["F"]], min = 0.01, max = 0.99, step = 0.05)),
                                          column(8, div(class = "small text-muted", style = "padding-top:1.6rem;", "CL and V from the IV profiles (the reference); F = CL(IV) / CL/F(oral). The model starts from logitF = log(F / (1 - F))."))),
        footer = tagList(actionButton(ns("qn_tab3"), "Do the NCA in tab 3 first"), modalButton("Cancel"),
                         actionButton(ns("qn_go"), "Use these values and run", class = "btn-success", icon = icon("wand-magic-sparkles")))))
    }
    observeEvent(input$qn_dose_go, { dc <- input$qn_dose; removeModal()
      dp <- rv$m$doses$cmt[1]; if (!is.null(dc) && nzchar(dc)) updateSelectInput(session, mapid(dp), selected = dc)   # the Data tab mapping too
      quick_init(dc) })
    observeEvent(input$qn_restrat, { s <- input$qn_strata %||% character(0); removeModal(); quick_init(qn_dc(), s) })
    observeEvent(input$qn_plain, { removeModal(); start_auto() })
    observeEvent(input$qn_tab3, { removeModal()
      showModal(modalDialog(title = "Do the NCA first", qn_tab3_txt, easyClose = TRUE, footer = modalButton("OK"))) })
    observeEvent(input$qn_go, { r <- qn_res(); removeModal(); if (is.null(r)) return()
      tv <- c(tvCl = input$qn_cl, tvV = input$qn_v, tvKa = if (!is.null(input$qn_ka)) input$qn_ka else NA_real_); if ("Ka1" %in% mg_params(rv$m)$name) tv["tvKa1"] <- tv[["tvKa"]]   # the name of a Guided model
      e <- tryCatch(mb_take_est(rv$m, NULL, tv[is.finite(tv) & tv > 0], r$strip), error = function(e) NULL)
      if (is.null(e)) { showNotification("Could not set the initial values.", type = "error"); return() }
      m <- e$m; tl <- r$tv[["tvTlag"]]; if (is.finite(tl) && tl > 0) m <- mg_set_par(m, "Tlag", value = tl)     # for the lag-time models of the route
      f <- input$qn_f; if (!is.null(f) && is.finite(f) && f > 0 && f < 1 && "logitF" %in% mg_params(m)$name) m <- mg_set_par(m, "logitF", value = signif(log(f / (1 - f)), 4))
      rv$m <- m; rv$gen <- rv$gen + 1L
      showNotification(paste0("Initial values from the quick NCA: ", paste(e$done, collapse = ", "), if (is.finite(tl) && tl > 0) paste0(", Tlag = ", tl) else ""),
                       type = "message", duration = 8)
      start_auto(c(e$done, "Tlag")) })
    start_auto <- function(nca = NULL) {     # nca: the parameters set by the quick NCA (for the table of the starting values)
      m <- rv$m; R <- auto_route(); L <- auto_rows(); L <- L[stats::na.omit(match(input$auto_mod, L$id)), , drop = FALSE]   # the user's order
      # the candidates from the components travel READY TO FIT: mg_auto_run() runs in its own R process that sources
      # model_graph.R only, so it has no model_spec.R to build them with, and no mspec_nested() to ask which of them
      # restricts which. Both are worked out here and go into the spec file as plain data (SM: the models, NST: the
      # nesting over their ids). A spec candidate against a built-in rung is left FALSE on purpose: they are
      # compared by AIC.
      SM <- list(); NST <- NULL
      if (any(L$kind == "spec")) { C <- auto_spec_cands(); names(C) <- vapply(C, function(e) e$id, "")
        sid <- L$id[L$kind == "spec"]; SM <- C[sid]
        SM <- lapply(SM, function(e) { e$dmap <- auto_dmap(e); e })     # the column of each of its dose points
        NST <- matrix(FALSE, length(sid), length(sid), dimnames = list(sid, sid))
        for (a in sid) for (b in sid) if (!identical(a, b))
          NST[a, b] <- isTRUE(tryCatch(mspec_nested(C[[a]]$spec, C[[b]]$spec), error = function(err) FALSE)) }
      mp <- bmap(); cv <- auto_cv(); if (is.null(cv)) cv <- mg_auto_covs(data.frame(), "", character(0))
      cv <- cv[cv$name %in% (input$auto_cov %||% character(0)), , drop = FALSE]
      cv$type <- ifelse(cv$name %in% (input$auto_cat %||% character(0)), "cat", "cont")
      bad <- cv$name[cv$type == "cat" & !nzchar(cv$levels)]
      if (length(bad)) { showNotification(paste("Too many values to be categorical:", paste(bad, collapse = ", "), "- treated as continuous."), type = "warning", duration = 8)
        cv$type[cv$name %in% bad] <- "cont" }
      rd <- file.path(MB_RUNS, paste0("auto_", format(Sys.time(), "%m%d_%H%M"))); dir.create(rd, recursive = TRUE, showWarnings = FALSE)
      rd <- normalizePath(rd, winslash = "/")
      df <- tryCatch(put_data(rd), error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); NULL }); if (is.null(df)) return(); RS <- run_settings()
      sf <- file.path(rd, "auto_spec.rds"); ad <- get0("APP_DIR", ifnotfound = getwd())
      saveRDS(list(m = m, route = R$route, inf = R$inf, po_inf = isTRUE(R$po_inf), ladder = L, spec_models = SM, nest = NST,
                   map = mp, idcol = mp[["id"]], tcol = mp[["time"]],
                   data_file = normalizePath(df, winslash = "/"), estargs = RS$est, host = list(cores = RS$cores, mode = RS$mode), rd = rd,
                   a_str = input$auto_astr %||% 0.05, rse_on = isTRUE(input$auto_rse) && !identical(input$auto_how, "mine"), rse_max = input$auto_rse_max %||% 50,
                   ask_final = isTRUE(input$auto_ask), a_eta = input$auto_aeta %||% 0.01, afwd = input$auto_fwd %||% 0.05, abwd = input$auto_bwd %||% 0.01,
                   covs = cv, covdecl = cv[, c("name", "type", "center", "levels", "ref"), drop = FALSE], est0 = mg_est_of(m), nca = nca, strata = qn_res()$strat, docs = unname(auto_docs()),
                   drug = trimws(input$auto_drug %||% ""), study = trimws(input$auto_study %||% ""), title = "", author = Sys.getenv("USERNAME", ""),
                   pkr_file = normalizePath(file.path(ad, "pk_report.R"), winslash = "/")), sf)
      auto_dir(rd)
      mgf <- normalizePath(file.path(ad, "model_graph.R"), winslash = "/"); dq <- function(x) paste(deparse(unname(x)), collapse = "")
      run_req(list(main = sprintf("{ source(%s, encoding = 'UTF-8'); mg_auto_run(%s) }", dq(mgf), dq(sf)), label = "the automatic route", t = Sys.time(), rd = rd))
      showNotification(paste0("Automatic route sent to tab 3 (", nrow(L), " structural model(s), ", nrow(cv), " covariate(s)). The status is shown here."),
                       type = "message", duration = 10) }
    # the run shown: the one started here, else the newest automatic run of the project
    auto_shown <- reactive({ invalidateLater(4000); rd <- auto_dir()
      if (is.null(rd)) { have <- list.dirs(MB_RUNS, recursive = FALSE); have <- have[grepl("^auto_", basename(have))]
        if (length(have)) rd <- normalizePath(have[order(file.info(have)$mtime, decreasing = TRUE)][1], winslash = "/") }
      rd })
    auto_res <- function(rd) { f <- file.path(rd %||% "", "auto_result.rds"); if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) else NULL }
    # at the TOP of the tab: where the results and the report of the last run are
    output$auto_top <- renderUI({ rd <- auto_shown(); if (is.null(rd)) return(NULL); R <- auto_res(rd)
      st <- file.path(rd, "auto_status.txt"); s <- if (file.exists(st)) readLines(st, warn = FALSE) else c("", "")
      if (is.null(R$report) && !grepl("^DONE", s[2] %||% "")) return(div(class = "alert alert-info py-1 px-2 small mb-2", tags$b("Automatic run in progress: "), s[2] %||% "",
                                                                       " (details at the bottom of this tab and in tab 3)"))
      div(class = "alert alert-success py-1 px-2 small mb-2",
          tags$b("Last automatic run (", basename(rd), "): "), "all its results are in the folder ", tags$code(rd),
          if (!is.null(R$report)) tagList(tags$br(), "Report (Word): ", tags$code(R$report$docx)),
          tags$br(), "Inside: REPORT_* (Word + HTML report), FINAL_MODEL (final model, data, parameter table), fitmodel_* (every fit), GOF_* / VPC_* (plots), scm (covariate search), ",
          "auto_structural_models.csv, auto_eta_covariate_screening.csv, READ_ME_RESULTS.txt.",
          div(class = "pk-btns mt-1", if (!is.null(R$report)) actionButton(ns("auto_open_doc"), "Open the report", class = "btn-sm btn-success", icon = icon("file-word")),
              actionButton(ns("auto_open_rep"), "Open the report folder", class = "btn-sm btn-outline-success", icon = icon("folder-open")),
              actionButton(ns("auto_open_dir"), "Open the run folder (all results)", class = "btn-sm btn-outline-success", icon = icon("folder-tree")))) })
    observeEvent(input$auto_open_doc, { R <- auto_res(auto_shown()); if (!is.null(R$report$docx) && file.exists(R$report$docx)) utils::browseURL(R$report$docx) })
    observeEvent(input$auto_open_dir, { rd <- auto_shown(); if (is.null(rd)) return()
      if (exists("pk_open_folder", mode = "function")) pk_open_folder(rd) else utils::browseURL(rd) })
    output$auto_info <- renderUI({ rd <- auto_shown()
      if (is.null(rd)) return(div(class = "small text-muted mt-2", "Each automatic run gets its own folder: ", tags$code(file.path(MB_RUNS, "auto_<date>")), "."))
      st <- file.path(rd, "auto_status.txt"); s <- if (file.exists(st)) readLines(st, warn = FALSE) else c("", "starting ...")
      res <- file.path(rd, "auto_result.rds"); R <- if (file.exists(res)) tryCatch(readRDS(res), error = function(e) NULL) else NULL
      lad <- file.path(rd, "auto_structural_models.csv"); lg <- if (file.exists(lad)) tryCatch(utils::read.csv(lad, check.names = FALSE), error = function(e) NULL) else NULL
      done <- grepl("^DONE", s[2])
      div(class = paste("alert py-1 px-2 small mt-2", if (done) "alert-success" else "alert-info"),
          tags$b(if (done) "Automatic route finished: " else "Automatic route: "), s[2], tags$br(), "Folder: ", tags$code(rd), " (", s[1], ")",
          if (!is.null(lg)) tags$table(class = "table table-sm small mt-1 mb-1", tags$tr(lapply(c("Model", "Compared with", "-2LL", "p", "Decision"), tags$th)),
                                     lapply(seq_len(nrow(lg)), function(i) tags$tr(tags$td(lg$Model[i]), tags$td(lg[["Compared with"]][i]), tags$td(lg[["-2LL"]][i]),
                                                                                    tags$td(if (is.na(lg$p[i])) "" else format(signif(lg$p[i], 3))), tags$td(lg$Decision[i])))),
          if (!is.null(R)) tagList("Base model: ", tags$b(R$base_label), " - covariates kept: ", tags$b(if (length(R$kept)) paste(unique(R$kept), collapse = ", ") else "none"),
                                   tags$br(), "FINAL folder: ", tags$code(R$final_dir)),
          if (!is.null(R$report)) tagList(tags$br(), "Report: ", tags$code(R$report$docx), tags$br(),
                                          "(buttons to open it at the top of this tab)")) })
    observeEvent(input$auto_open_rep, { R <- auto_res(auto_shown()); if (is.null(R$report)) return()
      if (exists("pk_open_folder", mode = "function")) pk_open_folder(R$report$dir, select = R$report$docx) else utils::browseURL(R$report$dir) })

    # ---- GUIDED STEPS (Back / Next): the whole model made in the builder, in order
    G <- list(
      list(t = "Dataset", tab = "data", txt = paste("Check the dataset and the mapping (model name -> dataset column); from step 3 both are filled in already.",
                                                     "'Stratify by' sets the panels of the live curve.")),
      list(t = "Structure", tab = "lib", txt = paste("Open a model of the Library (or Start empty), then adapt it in the Compartments, Flows, Doses, Responses and Expressions tabs.",
                                                      "The diagram and the PML (right) follow live; the green line says when the model is complete. The Data tab shows what is not mapped yet.")),
      list(t = "Initial estimates", tab = "pars", txt = paste("Move the sliders until the curves (right) follow the data - one panel per response x stratum - then",
                                                              "'Write these values into the model'. 'Check with the NLME engine' confirms the curve.")),
      list(t = "Covariates", tab = "covs", txt = paste("Optional: declare covariates (continuous, categorical, occasion = IOV) and put them on parameters,",
                                                       "or leave the choice to the covariate search (step 6). Covariates found in step 3 are declared already.")),
      list(t = "Fit, GOF, VPC", tab = "run", txt = paste("Choose the estimation settings, then 'Run from here'. Tab 3 shows the fit, GOF, SE and the VPC (answer its questions there);",
                                                         "come back here and 'Take the estimates' to make them the initial values.")),
      list(t = "Covariate search", tab = "run", scroll = "scm_head", txt = paste("Tick the relations to test, set the p-values and 'Run the covariate search' (it runs in tab 3),",
                                                                                 "then 'Take the SCM result into the model'.")),
      list(t = "Final model", tab = "run", txt = paste("'Run from here' once more with the final model: tab 3 > Results shows the FINAL folder (model, estimates, GOF, VPC).",
                                                       "Save the model (right) to keep it in My models.")))
    g_step <- reactiveVal(1L)
    go_step <- function(k) { k <- max(1L, min(length(G), as.integer(k))); g_step(k); updateTabsetPanel(session, "tabs", G[[k]]$tab)
      if (!is.null(G[[k]]$scroll)) session$sendCustomMessage("mb_scroll", ns(G[[k]]$scroll)) }
    observeEvent(input$g_next, go_step(g_step() + 1L)); observeEvent(input$g_back, go_step(g_step() - 1L))
    observeEvent(input$g_jump, go_step(input$g_jump))
    observeEvent(input$tabs, { tb <- input$tabs; k <- g_step()              # a tab clicked by hand -> the step follows
      w <- if (tb %in% c("lib", "cmts", "flows", "doses", "obs", "defs")) 2L else if (tb == "run") (if (k >= 5L) k else 5L) else
        c(data = 1L, pars = 3L, covs = 4L)[tb]
      if (!is.na(w) && w != k) g_step(unname(w)) }, ignoreInit = TRUE)
    observeEvent(input$g_tab3, nav_select("main_nav", "3  Model", session = session$rootScope()))
    output$guide <- renderUI({ k <- g_step(); s <- G[[k]]
      div(class = "border rounded p-2 mb-2", style = "background: #f4f8fb;",
        div(class = "d-flex flex-wrap gap-1 mb-1", lapply(seq_along(G), function(i)
          tags$button(type = "button", class = paste("btn btn-sm", if (i == k) "btn-primary" else if (i < k) "btn-outline-primary" else "btn-outline-secondary"),
                      style = "padding: 1px 8px; font-size: .8em;", onclick = sprintf("Shiny.setInputValue('%s', %d, {priority: 'event'})", ns("g_jump"), i),
                      sprintf("%d %s", i, G[[i]]$t)))),
        div(class = "small", tags$b(sprintf("Step %d of %d - %s: ", k, length(G), s$t)), s$txt),
        div(class = "pk-btns mt-1",
            actionButton(ns("g_back"), "Back", class = "btn-outline-secondary btn-sm", icon = icon("arrow-left")),
            if (k < length(G)) actionButton(ns("g_next"), paste("Next:", G[[k + 1L]]$t), class = "btn-primary btn-sm", icon = icon("arrow-right")),
            if (k >= 5L) actionButton(ns("g_tab3"), "Show the run / results (tab 3)", class = "btn-outline-primary btn-sm", icon = icon("eye")))) })

    # ---- "Edit the code of this model" in tab 3 -> edited here (drawing, text, sliders) -> sent back to tab 3, which fits it
    t3 <- reactiveVal(NULL)
    if (!is.null(t3_req)) observeEvent(t3_req(), { q <- t3_req(); f <- q$file; txt <- mb_model_text(f); if (!length(txt)) return()
      old <- if (nzchar(q$graph %||% "") && file.exists(q$graph)) (tryCatch(mg_read(q$graph), error = function(e) NULL) %||% tryCatch(mg_read_edited(q$graph), error = function(e) NULL))
      md <- tryCatch(mg_from_text(txt, old$model), error = function(e) conditionMessage(e)); nm <- sub("\\.mmdl$", "", basename(f))
      mm <- mb_read_mmdl(f)
      if (!is.character(md)) load_model(md, old$pos, nm) else {
        load_model(old$model %||% mg_empty(), old$pos, nm); show_text(txt)
        showNotification(paste0("This code cannot be drawn (", md, "): it is open as text. The sliders work with the text."), type = "warning", duration = 12) }
      if (!is.null(mm$data) && file.exists(mm$data)) load_data(mm$data, quiet = TRUE)      # (tab 3 waits for this model: its own dataset)
      map_pref(mm$map); updateRadioButtons(session, "view", selected = "mdl"); updateTabsetPanel(session, "tabs", if (is.character(md)) "pars" else "cmts")
      t3(list(file = f, name = nm, map = mm$map, words = mg_ids(sub("#.*$", "", txt)))) }, ignoreInit = TRUE)
    output$t3_bar <- renderUI({ q <- t3(); if (is.null(q)) return(NULL)
      div(class = "alert alert-info py-2 px-2 small mb-2", tags$b("Tab 3 waits for this model: "), tags$code(q$name), ". Change the drawing, the text or the sliders, then:",
        div(class = "pk-btns mt-1", actionButton(ns("t3_send"), "Send it back to tab 3 and fit", class = "btn-primary btn-sm", icon = icon("play")),
            actionButton(ns("t3_quit"), "Back to tab 3 without my changes", class = "btn-outline-secondary btn-sm"))) })
    observeEvent(input$t3_quit, { q <- t3(); t3(NULL); if (!is.null(t3_back)) t3_back(list(file = q$file, send = FALSE, t = Sys.time())) })
    observeEvent(input$t3_send, { q <- t3(); if (is.null(q)) return()
      if (!isTRUE(input$hand)) { ck <- chk(); if (length(ck$errors)) { showNotification(paste("Fix first:", ck$errors[1]), type = "error", duration = 8); return() } }
      # the mapping of tab 3 stays; only the NEW names (a new response, dose point or covariate) need a column
      it <- map_items(); p <- setdiff(names(it), c(MB_OPTIONAL, names(q$map), names(bmap())))
      if (length(p)) { showNotification(paste("Map first (Data tab):", paste(it[p], collapse = ", ")), type = "error", duration = 8); return() }
      l <- out_lines(); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1]); drw <- l
      l <- l[!grepl("^\\s*# (mg_model|mg_graph_before_edit) ", l)]
      r <- tryCatch({ writeLines(mb_put_model(readLines(q$file, warn = FALSE), l, q$map, bmap() %||% character(0), q$words), q$file)
        writeLines(drw, sub("\\.mmdl$", ".drawing", q$file)); TRUE }, error = function(e) { showNotification(conditionMessage(e), type = "error", duration = 10); FALSE })
      if (!r) return(); t3(NULL); if (!is.null(t3_back)) t3_back(list(file = q$file, send = TRUE, t = Sys.time())) })

    # ---- HANDOFF from step 3 ("Use the Model builder?" = Yes): dataset loaded and mapped with the columns identified there,
    # covariates found there declared (no relation yet), guided steps from the start
    if (!is.null(handoff)) observeEvent(handoff(), { h <- handoff(); if (is.null(h$path) || !length(h$path)) return()
      # order of the workflow: dataset -> NCA (step 3) -> first model = 1 compartment (oral if a non-A1 dosepoint, else IV bolus)
      # with the NCA values proposed
      dp <- as.character(h$doses %||% character(0))
      t1 <- if (any(dp != "A1")) "PK - 1 compartment, oral" else "PK - 1 compartment, IV bolus"
      if (length(dp) && !is.null(MG_TEMPLATES[[t1]])) load_model(MG_TEMPLATES[[t1]](), NULL, mb_slug(t1))
      if (!load_data(h$path[1], hints = h)) return()
      d <- isolate(dat())$d; idv <- if (length(h$id) && h$id[1] %in% names(d)) d[[h$id[1]]] else NULL; m <- rv$m; added <- character(0)
      for (cn in unique(c(h$conts, h$cats, h$occs))) { if (!cn %in% names(d) || cn %in% m$covs$name) next
        v <- suppressWarnings(as.numeric(as.character(d[[cn]]))); if (!any(is.finite(v))) next           # categorical levels must be numeric
        g <- mb_cov_guess(cn, d[[cn]], idv); want <- if (cn %in% h$occs) "occ" else if (cn %in% h$cats) "cat" else "cont"
        if (want != g$type) { u <- sort(unique(v[is.finite(v)]))
          if (want == "cont") { g$center <- format(signif(stats::median(if (!is.null(idv)) v[!duplicated(idv)] else v, na.rm = TRUE), 4), scientific = FALSE, trim = TRUE)
                                g$levels <- ""; g$ref <- "" }
          else { tb <- table(v[is.finite(v)]); g$levels <- paste(u, collapse = ","); g$center <- ""; g$ref <- if (want == "cat") names(tb)[which.max(tb)] else "" }
          g$type <- want }
        m <- mg_add_cov(m, cn, g$type, g$center, g$levels, g$ref); added <- c(added, cn) }
      # NCA done in step 3 right after the dataset: CL and V of the first response + Ka = 1 -> initial values
      ncl <- suppressWarnings(as.numeric(h$nca_cl)); nv <- suppressWarnings(as.numeric(h$nca_v)); ntxt <- ""
      if (length(ncl) && is.finite(ncl[1]) && ncl[1] > 0 && length(nv) && is.finite(nv[1]) && nv[1] > 0) {
        nka <- suppressWarnings(as.numeric(h$nca_ka))[1]; ka_nca <- is.finite(nka) && nka > 0
        tv <- c(tvCl = ncl[1], tvV = nv[1], tvKa = if (ka_nca) nka else 1)
        ff <- c(suppressWarnings(as.numeric(h$nca_ka_ff))[1], suppressWarnings(as.numeric(h$nca_v_ff))[1])
        fft <- if (ka_nca && all(is.finite(ff) & ff > 0)) sprintf(" Flip-flop alternative (absorption slower than elimination; not identifiable without IV data): Ka = %s, V = %s", ff[1], ff[2]) else ""
        nca_tv(list(tv = tv, time = Sys.time(), ff = fft,
                    txt = sprintf("NCA of %s (%s, %s)", h$nca_resp[1] %||% "", h$nca_route[1] %||% "", h$nca_type[1] %||% "")))
        r <- tryCatch(mb_take_est(m, NULL, tv, strip_now()), error = function(e) NULL)
        if (!is.null(r)) { m <- r$m; ntxt <- paste0("; initial values from the NCA: Cl ", ncl[1], ", V ", nv[1], ", Ka ", tv[["tvKa"]],
                                                     if (ka_nca) " (from Tmax and lambda_z)" else " (default)", ".", fft) } }
      rv$m <- m; rv$gen <- rv$gen + 1L; go_step(1L)
      showNotification(paste0("Dataset from step 3: ", basename(h$path[1]), if (length(added)) paste0("; covariates declared: ", paste(added, collapse = ", ")), ntxt,
                              ". Check the mapping, then Next: Structure."), type = "message", duration = 10) }, ignoreInit = TRUE)
  })
}
#<<< QC piece B03
