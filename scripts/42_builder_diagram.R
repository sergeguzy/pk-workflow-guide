###############################################################################################
#  QC STEP 42 - Model builder: the picture of the model
#
#  Does:      Places the boxes and draws the diagram. No calculation.
#  Input:     The model description of script 30
#  Output:    The diagram
#  Check:     The diagram shows every compartment and flow of the PML
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_layout, mg_svg
###############################################################################################

#>>> QC piece G17: lines 4383-4588 of model_graph.R

# ---- automatic layout (drag the boxes to change it) --------------------------------------------------
MG_BW <- 140; MG_BH <- 70
mg_layout <- function(m, pos = NULL) {
  cm <- m$cmts$name; if (!length(cm)) return(mg_df(name = character(0), x = numeric(0), y = numeric(0)))
  f <- m$flows; nd <- f[f$type != "dist" & nzchar(f$from) & f$to != "elim", , drop = FALSE]
  lev <- stats::setNames(rep(NA_real_, length(cm)), cm)
  src <- cm[!cm %in% nd$to]; lev[src] <- 0
  for (it in seq_along(cm)) for (i in seq_len(nrow(nd))) { a <- nd$from[i]; b <- nd$to[i]
    if (!is.na(lev[a]) && (is.na(lev[b]) || lev[b] < lev[a] + 1) && lev[a] + 1 < length(cm)) lev[b] <- lev[a] + 1 }
  # compartments linked only by distribution: placed ABOVE their partner
  peri <- character(0); dd <- f[f$type == "dist", , drop = FALSE]
  for (n in cm) if (!n %in% nd$to && !n %in% nd$from && !n %in% m$doses$cmt && n %in% c(dd$from, dd$to)) {
    pt <- c(dd$to[dd$from == n], dd$from[dd$to == n])[1]; if (!is.na(pt)) { peri <- c(peri, n); lev[n] <- NA } }
  lev[is.na(lev) & !names(lev) %in% peri] <- 0
  out <- mg_df(name = cm, x = 0, y = 0); rowc <- list()
  # rows further apart when a compartment carries a distributed delay: its dose arrow and the density above it need the room
  dyr <- if (nrow(mg_dly(m))) 250 else 190
  for (n in cm[!cm %in% peri]) { L <- lev[[n]]; k <- (rowc[[as.character(L)]] %||% 0); rowc[[as.character(L)]] <- k + 1
    out$x[out$name == n] <- 40 + L * 210; out$y[out$name == n] <- 190 + k * dyr }
  pk <- list(); for (n in peri) { pt <- c(dd$to[dd$from == n], dd$from[dd$to == n])[1]; k <- (pk[[pt]] %||% 0); pk[[pt]] <- k + 1
    out$x[out$name == n] <- out$x[out$name == pt] + (k - 0) * 150 - (if (k == 0) 0 else 75); out$y[out$name == n] <- 40 }
  out$y <- out$y - min(out$y) + if (nrow(mg_trans(m)) || nrow(mg_dly(m))) 85 else 55   # room for the dose arrows (transit chains, delays) above
  out$x <- out$x - min(out$x) + if (any(!nzchar(f$from))) 110 else 30      # room for the input markers on the left
  if (!is.null(pos) && nrow(pos)) for (i in seq_len(nrow(out))) { j <- match(out$name[i], pos$name)
    if (!is.na(j)) { out$x[i] <- pos$x[j]; out$y[i] <- pos$y[j] } }
  out
}

# ---- the diagram: plain SVG; boxes carry class mg-node (dragged with the mouse in the app) -----------
MG_COL <- c(k = "#2b7bba", cl = "#2e7d32", mm = "#c0392b", dist = "#7b4fa0", expr = "#c77700")
MG_MKV_COL <- "#00897b"                                    # Markov states and their transitions (teal)
mg_svg <- function(m, pos = NULL, drag_id = "") {
  cm <- m$cmts; f <- m$flows; fp <- mg_flow_pars(m); L <- mg_layout(m, pos); bw <- MG_BW; bh <- MG_BH; trs <- mg_trans(m); RPL <- mg_replaced(m)
  dls <- mg_dly(m)
  # MARKOV states (Responses > Markov): teal pill-shaped boxes holding P(state), teal transition arrows, a dashed teal frame per process
  MKX <- lapply(mg_mkv(m)$obs, function(o) mg_mkv_of(m, o)); mks <- unique(unlist(lapply(MKX, `[[`, "states")))
  mk_of <- function(n) { for (X in MKX) { k <- match(n, X$states); if (!is.na(k)) return(list(o = X$obs, code = X$codes[k], abs = n %in% X$absorbing)) }; NULL }
  if (!nrow(cm)) return("<div class='text-muted small p-3'>No compartment yet: start from a template or add one.</div>")
  P <- function(n) { i <- match(n, L$name); c(L$x[i], L$y[i]) }
  ctr <- function(n) P(n) + c(bw / 2, bh / 2)
  clip <- function(p, q) { d <- q - p; s <- min(abs((bw / 2 + 5) / d[1]), abs((bh / 2 + 5) / d[2]), na.rm = TRUE); p + d * min(s, 1) }
  seg <- function(p, q, n = 30) { u <- seq(0, 1, length.out = n); cbind(p[1] + u * (q[1] - p[1]), p[2] + u * (q[2] - p[2])) }
  bez <- function(p, c0, q, n = 40) { u <- seq(0, 1, length.out = n)
    cbind((1 - u)^2 * p[1] + 2 * (1 - u) * u * c0[1] + u^2 * q[1], (1 - u)^2 * p[2] + 2 * (1 - u) * u * c0[2] + u^2 * q[2]) }
  hit_box <- function(pts, skip, pad = 8) { for (o in setdiff(cm$name, skip)) { q <- P(o)
      if (any(pts[, 1] > q[1] - pad & pts[, 1] < q[1] + bw + pad & pts[, 2] > q[2] - pad & pts[, 2] < q[2] + bh + pad, na.rm = TRUE)) return(TRUE) }; FALSE }
  ext <- matrix(numeric(0), ncol = 2)                       # extent of the curved arrows (the picture grows to show them)
  ends <- matrix(numeric(0), ncol = 2)                      # arrow end points: the dose arrow keeps away from them
  # zones a curved arrow should avoid: the elimination arrows below a box and the dose arrow above it
  zn <- do.call(rbind, c(lapply(unique(f$from[f$to == "elim" & nzchar(f$from)]), function(n) { q <- P(n); c(q[1] - 30, q[2] + bh, q[1] + bw + 30, q[2] + bh + 95) }),
                         lapply(unique(c(m$doses$cmt, trs$cmt, dls$cmt)), function(n) { q <- P(n); c(q[1], q[2] - if (n %in% c(trs$cmt, dls$cmt)) 75 else 45, q[1] + bw, q[2]) }), list(matrix(numeric(0), ncol = 4))))
  hit_zone <- function(pts) { if (is.null(zn) || !nrow(zn)) return(0)
    sum(vapply(seq_len(nrow(zn)), function(j) sum(pts[, 1] > zn[j, 1] & pts[, 1] < zn[j, 3] & pts[, 2] > zn[j, 2] & pts[, 2] < zn[j, 4], na.rm = TRUE), 0)) }
  el <- character(0); lab <- character(0); pairs <- list(); elimk <- list(); ink <- list()
  crl <- m$covrel %||% mg_empty()$covrel; covof <- function(p) unique(crl$cov[crl$par == p])
  pk <- vapply(seq_len(nrow(f)), function(i) if (nzchar(f$from[i]) && f$to[i] != "elim") paste(sort(c(f$from[i], f$to[i])), collapse = "|") else paste0("x", i), "")
  for (i in seq_len(nrow(f))) {
    a <- f$from[i]; b <- f$to[i]; ty <- f$type[i]; col <- MG_COL[[ty]]; mkid <- ty
    if (a %in% mks && b %in% mks) { col <- MG_MKV_COL; mkid <- "mkv" }        # a transition between two Markov states
    if (!nzchar(a)) { kk <- (ink[[b]] %||% 0); ink[[b]] <- kk + 1; p0 <- ctr(b) + c(-bw / 2 - 70, -bh / 2 - 40 - 26 * kk)
      el <- c(el, sprintf("<circle cx='%.0f' cy='%.0f' r='9' fill='#fff' stroke='%s' stroke-width='2'/><text x='%.0f' y='%.0f' font-size='10' text-anchor='middle' fill='%s'>in</text>", p0[1], p0[2], col, p0[1], p0[2] + 3.5, col))
      p1 <- p0 + c(9, 0); p2 <- clip(ctr(b), p0) }
    else if (b == "elim") { kk <- (elimk[[a]] %||% 0); elimk[[a]] <- kk + 1
      dx <- c(-38, 38, 0, -76, 76)[(kk %% 5) + 1]; p1 <- c(ctr(a)[1] + dx, P(a)[2] + bh + 2)
      p2 <- p1 + c(0, if (hit_box(seg(p1, p1 + c(0, 100)), a, 4)) 42 else 78)     # shorter when a box sits just below
      el <- c(el, sprintf("<text x='%.0f' y='%.0f' font-size='10' fill='#666' text-anchor='middle'>elimination</text>", p2[1], p2[2] + 14)) }
    cpt <- NULL; side <- NULL
    if (nzchar(a) && b != "elim") { n <- sum(pk == pk[i]); k <- sum(pk[seq_len(i)] == pk[i]) - 1
      off <- (k - (n - 1) / 2) * 16; d <- ctr(b) - ctr(a); nv <- c(-d[2], d[1]) / sqrt(sum(d^2)); s <- if (a < b) 1 else -1
      if (n > 1) side <- nv * sign(off * s)                    # two arrows between the same boxes: each label on its own side
      pa <- ctr(a) + nv * off * s; pb <- ctr(b) + nv * off * s; p1 <- clip(pa, pb); p2 <- clip(pb, pa)
      # an arrow that would cross another box goes AROUND it (curve bent to the free side)
      if (hit_box(seg(p1, p2), c(a, b))) { best <- Inf
        for (dd in c(1, -1, 2, -2, 3, -3) * (bh + 30)) { cc <- (pa + pb) / 2 + nv * dd
          q1 <- clip(ctr(a), cc); q2 <- clip(ctr(b), cc); bz <- bez(q1, cc, q2)
          sc <- if (hit_box(bz, c(a, b))) 1000 else 0; sc <- sc + hit_zone(bz) + abs(dd) / 1000
          if (sc < best) { best <- sc; cpt <- cc; p1 <- q1; p2 <- q2 } }
        cb <- bez(p1, cpt, p2); ext <- rbind(ext, apply(cb, 2, min), apply(cb, 2, max)) } }
    ends <- rbind(ends, p1, p2)
    dash <- switch(ty, mm = " stroke-dasharray='7 4'", expr = " stroke-dasharray='2 3'", "")
    mrk <- sprintf(" stroke='%s' stroke-width='2.4' fill='none'%s marker-end='url(#mga_%s)'%s", col, dash, mkid, if (ty == "dist") sprintf(" marker-start='url(#mgs_%s)'", ty) else "")
    el <- c(el, if (is.null(cpt)) sprintf("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f'%s/>", p1[1], p1[2], p2[1], p2[2], mrk) else
                  sprintf("<path d='M %.1f %.1f Q %.1f %.1f %.1f %.1f'%s/>", p1[1], p1[2], cpt[1], cpt[2], p2[1], p2[2], mrk))
    txt <- if (ty == "expr") { e <- f$expr[i]; if (nchar(e) > 22) paste0(substr(e, 1, 20), "..") else e }
           else paste(ifelse(fp[[i]] %in% names(RPL), paste0(fp[[i]], " = f(x)"), fp[[i]]), collapse = ", ")   # replaced by an expression
    if (nzchar(trimws(f$factor[i])) && ty != "dist") txt <- paste0(txt, "  x", f$factor[i])
    cs <- unique(unlist(lapply(fp[[i]], covof))); if (length(cs)) txt <- paste0(txt, " [", paste(cs, collapse = ","), "]")   # covariate badge
    mid <- if (is.null(cpt)) (p1 + p2) / 2 else 0.25 * p1 + 0.5 * cpt + 0.25 * p2
    anc <- "middle"; lx <- mid[1]; ly <- mid[2] - 7
    if (b == "elim") { anc <- if (p1[1] < ctr(a)[1]) "end" else "start"; lx <- mid[1] + if (anc == "end") -7 else 7; ly <- mid[2] + 4 }
    else if (!nzchar(a)) { anc <- "start"; lx <- p1[1] - 18; ly <- p1[2] - 16       # input: label above its "in" marker, off the arrow
      w <- 7 * nchar(txt) + 6
      for (tr in c(0, -14, -28, 30)) if (!hit_box(rbind(c(lx, ly + tr - 12), c(lx + w, ly + tr + 3), c(lx + w / 2, ly + tr - 5)), character(0), 2)) { ly <- ly + tr; break } }
    else if (!is.null(side) && is.null(cpt) && any(side != 0)) {                      # paired arrows: label beside its own arrow
      lx <- mid[1] + side[1] * 10; ly <- mid[2] + side[2] * 12 + 4
      anc <- if (abs(side[1]) < 0.3) "middle" else if (side[1] > 0) "start" else "end" }
    else for (tr in c(0, -14, 14, -28, 28)) { w <- 7 * nchar(txt) + 6                 # label: never on top of a box
      if (!hit_box(rbind(c(lx - w / 2, ly + tr - 12), c(lx + w / 2, ly + tr + 3), c(lx - w / 2, ly + tr + 3), c(lx + w / 2, ly + tr - 12), c(lx, ly + tr - 5)), character(0), 2)) { ly <- ly + tr; break } }
    lab <- c(lab, sprintf("<text x='%.0f' y='%.0f' font-size='12' font-weight='bold' fill='%s' text-anchor='%s' paint-order='stroke' stroke='white' stroke-width='4'>%s</text>",
                          lx, ly, col, anc, htmltools::htmlEscape(txt)))
  }
  # responses attached to the compartments their prediction uses (through derived variables too)
  dep <- function(e) { ids <- mg_ids(e); for (k in 1:3) { dd <- m$defs$expr[m$defs$name %in% ids]; ids <- unique(c(ids, mg_ids(dd))) }; ids }
  obs_at <- list(); loose <- character(0)
  for (i in seq_len(nrow(m$obs))) { if (m$obs$err[i] == "markov") next; ids <- dep(m$obs$pred[i]); hit <- cm$name[cm$name %in% ids | (nzchar(cm$conc) & cm$conc %in% ids)]
    if (length(hit)) for (h in hit) obs_at[[h]] <- c(obs_at[[h]], m$obs$name[i]) else loose <- c(loose, sprintf("%s = %s", m$obs$name[i], m$obs$pred[i])) }
  nodes <- vapply(seq_len(nrow(cm)), function(i) { n <- cm$name[i]; p <- P(n)
    fill <- if (cm$kind[i] == "volume") "#e8f1fb" else "#fff6e0"
    sub2 <- if (cm$kind[i] == "volume") sprintf("%s = %s / %s", cm$conc[i], n, cm$vol[i]) else "amount"
    if (nzchar(cm$init[i])) sub2 <- paste0(sub2, ", ", n, "(0) = ", cm$init[i])
    MS <- mk_of(n); rx <- 10; stc <- NULL
    if (!is.null(MS)) { fill <- "#e0f2f1"; rx <- bh / 2; stc <- MG_MKV_COL                  # Markov state: probability, pill shape
      sub2 <- sprintf("P(%s = %s)%s", MS$o, MS$code, if (MS$abs) ", absorbing" else "") }
    dz <- m$doses[m$doses$cmt == n, , drop = FALSE]
    tk <- match(n, trs$cmt); dk2 <- match(n, dls$cmt)
    dose <- if (!is.na(dk2)) {
      # DISTRIBUTED DELAY (delayInfCpt): the dose arrives here after a delay drawn from a distribution -
      # a teal bell-shaped density on the dose arrow (+ a dashed teal frame)
      d1 <- if (nrow(dz)) dz[1, ] else NULL
      tg <- c(if (is.null(d1)) "(no dose yet)" else "dose", if (!is.null(d1) && nzchar(d1$lag)) "lag", if (!is.null(d1) && nzchar(d1$bio)) "F")
      cx <- p[1] + bw / 2; yc <- p[2] - 40; wb <- 64; hb <- 20
      xs <- seq(-2.2, 2.6, length.out = 24); yb <- exp(-0.5 * xs^2)        # a density curve (drawn, not computed)
      pts <- paste(sprintf("%.1f,%.1f", cx - wb / 2 + (xs + 2.2) / 4.8 * wb, yc + hb / 2 - yb * hb), collapse = " ")
      paste0(sprintf("<rect x='%.0f' y='%.0f' width='%d' height='%d' rx='13' fill='none' stroke='#00897b' stroke-width='1.8' stroke-dasharray='5 3'/>", p[1] - 5, p[2] - 5, bw + 10, bh + 10),
             sprintf("<text x='%.0f' y='%.0f' font-size='10' fill='#333' text-anchor='middle' paint-order='stroke' stroke='white' stroke-width='3'>%s <tspan fill='#00897b' font-weight='bold'>&#8594; %s delay (%s)</tspan></text>",
                     cx, p[2] - 70, paste(tg, collapse = " + "), htmltools::htmlEscape(dls$dist[dk2]), htmltools::htmlEscape(dls$mdt[dk2])),
             sprintf("<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='#333' stroke-width='2' marker-end='url(#mga_dose)'/>", cx, p[2] - 66, cx, yc - hb / 2 - 2),
             sprintf("<polyline points='%s' fill='none' stroke='#00897b' stroke-width='1.8'/>", pts),
             sprintf("<title>delayInfCpt(%s, %s, %s, dist = %s): the dose into %s arrives after a delay with mean %s</title>",
                     n, htmltools::htmlEscape(dls$mdt[dk2]), htmltools::htmlEscape(dls$shape[dk2]), dls$dist[dk2], n, htmltools::htmlEscape(dls$mdt[dk2])),
             sprintf("<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='#00897b' stroke-width='2.4' marker-end='url(#mga_dist)'/>", cx, yc + hb / 2 + 1, cx, p[2] - 7))
    } else if (!is.na(tk)) {
      # TRANSIT STATEMENT: dose -> purple chain of transit stages -> the compartment (+ dashed purple frame)
      d1 <- if (nrow(dz)) dz[1, ] else NULL
      tg <- c(if (is.null(d1)) "(no dose yet)" else if (nzchar(d1$dur %||% "")) "zero-order" else if (isTRUE(d1$inf)) "infusion" else "dose",
              if (!is.null(d1) && nzchar(d1$lag)) "lag", if (!is.null(d1) && nzchar(d1$bio)) "F")
      cx <- p[1] + bw / 2; yc <- p[2] - 40; s <- 13; g <- 4
      xs0 <- cx - (5 * s + 4 * g + 12) / 2                                   # 4 stages, '...', 1 stage
      st <- vapply(0:4, function(j) { x <- xs0 + j * (s + g) + if (j == 4) 12 else 0
        sprintf("<rect x='%.1f' y='%.1f' width='%d' height='%d' rx='3' fill='#efe6f7' stroke='#7b4fa0' stroke-width='1.6'/>", x, yc - s / 2, s, s) }, "")
      dots <- sprintf("<text x='%.1f' y='%.1f' font-size='13' font-weight='bold' fill='#7b4fa0' text-anchor='middle'>&#8230;</text>", xs0 + 4 * (s + g) + 4, yc + 4)
      paste0(sprintf("<rect x='%.0f' y='%.0f' width='%d' height='%d' rx='13' fill='none' stroke='#7b4fa0' stroke-width='1.8' stroke-dasharray='5 3'/>", p[1] - 5, p[2] - 5, bw + 10, bh + 10),
             sprintf("<text x='%.0f' y='%.0f' font-size='10' fill='#333' text-anchor='middle' paint-order='stroke' stroke='white' stroke-width='3'>%s <tspan fill='#7b4fa0' font-weight='bold'>&#8594; transit(%s, %s)</tspan></text>",
                     cx, p[2] - 70, paste(tg, collapse = " + "), htmltools::htmlEscape(trs$mtt[tk]), htmltools::htmlEscape(trs$ntr[tk])),
             sprintf("<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='#333' stroke-width='2' marker-end='url(#mga_dose)'/>", cx, p[2] - 66, cx, yc - s / 2 - 2),
             paste(st, collapse = ""), dots,
             sprintf("<title>transit statement: the dose into %s passes %s + 1 transit stages (mean transit time %s)</title>", n, htmltools::htmlEscape(trs$ntr[tk]), htmltools::htmlEscape(trs$mtt[tk])),
             sprintf("<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='#7b4fa0' stroke-width='2.4' marker-end='url(#mga_dist)'/>", cx, yc + s / 2 + 1, cx, p[2] - 7))
    } else if (nrow(dz)) { d1 <- dz[1, ]; tg <- c(if (nzchar(d1$dur %||% "")) "zero-order" else if (isTRUE(d1$inf)) "infusion" else "dose", if (nzchar(d1$lag)) "lag", if (nzchar(d1$bio)) "F", if (isTRUE(d1$clock)) "clock")
      # dose arrow on the top edge, at the spot farthest from the other arrows' ends (no overlap with arrowheads)
      xs <- p[1] + c(14, bw / 2, bw - 14); sc <- vapply(xs, function(x) { if (!nrow(ends)) return(Inf)
        min(sqrt((ends[, 1] - x)^2 + (ends[, 2] - (p[2] - 15))^2)) }, 0); dx <- xs[if (all(sc > 45)) 1 else which.max(sc)]
      sprintf("<line x1='%.0f' y1='%.0f' x2='%.0f' y2='%.0f' stroke='#333' stroke-width='2' marker-end='url(#mga_dose)'/><text x='%.0f' y='%.0f' font-size='10' fill='#333' text-anchor='middle'>%s</text>",
              dx, p[2] - 34, dx, p[2] - 3, dx, p[2] - 38, paste(tg, collapse = " + ")) } else ""
    ob <- obs_at[[n]]
    # the response(s) observed here: INSIDE the box (third line), so nothing else can cover them
    ot <- if (length(ob)) { s <- paste(ob, collapse = ", "); if (nchar(s) > 22) paste0(substr(s, 1, 20), "..") else s } else ""
    obt <- if (length(ob)) sprintf("<text x='%.0f' y='%.0f' font-size='10.5' fill='#1a5fa0' font-weight='bold' text-anchor='middle'>%s</text>",
                                   p[1] + bw / 2, p[2] + 60, htmltools::htmlEscape(paste("obs:", ot))) else ""
    vc <- if (cm$kind[i] == "volume") covof(cm$vol[i]) else character(0)       # covariates on the volume: badge on the box corner
    if (cm$kind[i] == "volume" && cm$vol[i] %in% names(RPL)) vc <- "f(x)"    # the volume is replaced by an expression
    if (length(vc)) { bt <- paste0(cm$vol[i], if (identical(vc, "f(x)")) " = " else ": ", paste(vc, collapse = ",")); bwid <- 6.3 * nchar(bt) + 10
      obt <- paste0(obt, sprintf("<rect x='%.0f' y='%.0f' width='%.0f' height='16' rx='8' fill='#c77700'/><text x='%.0f' y='%.0f' font-size='10' fill='white' text-anchor='middle'>%s</text>",
                                 p[1] + bw - bwid + 6, p[2] - 8, bwid, p[1] + bw - bwid / 2 + 6, p[2] + 3.5, htmltools::htmlEscape(bt))) }
    sprintf("<g class='mg-node' data-name='%s' data-drag='%s' style='cursor:move'><rect x='%.0f' y='%.0f' width='%d' height='%d' rx='%.0f' fill='%s' stroke='%s' stroke-width='%s'/><text x='%.0f' y='%.0f' font-size='15' font-weight='bold' text-anchor='middle'>%s</text><text x='%.0f' y='%.0f' font-size='10' fill='#444' text-anchor='middle'>%s</text>%s</g>%s",
            n, drag_id, p[1], p[2], bw, bh, rx, fill, stc %||% (if (length(ob)) "#1a5fa0" else "#444"), if (!is.null(stc)) "2" else if (length(ob)) "2.2" else "1.4",
            p[1] + bw / 2, p[2] + 22, n, p[1] + bw / 2, p[2] + 40, htmltools::htmlEscape(sub2), obt, dose) }, "")
  # expressions (Phoenix-like, e.g. Ctotal = C + Cmet): orange dotted boxes under the diagram, with the responses linked to them
  exl <- if (nrow(m$defs)) vapply(seq_len(nrow(m$defs)), function(k) { nm <- m$defs$name[k]
    ob <- m$obs$name[vapply(m$obs$pred, function(e) nm %in% mg_ids(e), logical(1))]
    paste0(nm, " = ", m$defs$expr[k], if (length(ob)) paste0("   → obs: ", paste(ob, collapse = ", ")) else "",
           if (nm %in% names(RPL)) paste0("   (replaces the parameter ", nm, ")") else "") }, "") else character(0)
  # procedure blocks: green dashed boxes after the expressions ("{ }" = code; what it sets; its first lines)
  PRC <- mg_proc(m); exk <- rep("f(x)", length(exl))
  if (nrow(PRC)) { pl <- vapply(seq_len(nrow(PRC)), function(k) { cd <- unlist(strsplit(PRC$code[k], "\n")); st <- mg_proc_lhs(PRC$code[k])
      s <- paste(trimws(cd), collapse = "; "); if (nchar(s) > 70) s <- paste0(substr(s, 1, 67), "...")
      sprintf("procedure %s%s:  %s", PRC$name[k], if (length(st)) paste0(" (sets ", paste(st, collapse = ", "), ")") else "", s) }, "")
    exl <- c(exl, pl); exk <- c(exk, rep("{ }", length(pl))) }
  W <- max(L$x) + bw + 140; H <- max(L$y) + bh + (if (length(exl) || length(loose)) 114 else 100) + 16 * length(loose) + 26 * length(exl)   # below the elimination labels
  X0 <- 0; Y0 <- 0
  if (nrow(ext)) { X0 <- min(0, min(ext[, 1]) - 20); Y0 <- min(0, min(ext[, 2]) - 25)
    W <- max(W, max(ext[, 1]) + 30); H <- max(H, max(ext[, 2]) + 30) }
  for (n in intersect(c(trs$cmt, dls$cmt), cm$name)) { q <- P(n); Y0 <- min(Y0, q[2] - 82); W <- max(W, q[1] + bw / 2 + 260) }   # transit chain / delay + its label
  lo <- if (length(loose)) paste(vapply(seq_along(loose), function(k) sprintf("<text x='10' y='%.0f' font-size='11' fill='#1a5fa0'>observed: %s</text>", H - 12 - 16 * (length(loose) - k), htmltools::htmlEscape(loose[k])), ""), collapse = "") else ""
  if (length(exl)) { W <- max(W, max(7 * nchar(exl)) + 50); y1 <-H - 16 * length(loose) - 26 * length(exl) - 8
    lo <- paste0(lo, paste(vapply(seq_along(exl), function(k) { y <- y1 + 26 * (k - 1); w <- 7 * nchar(exl[k]) + 24
      if (exk[k] == "{ }") return(sprintf("<g><title>procedure block (sequence code, from time 0; sleep() waits): %s</title><rect x='10' y='%.0f' width='%.0f' height='20' rx='6' fill='#eef8ee' stroke='#2e7d32' stroke-width='1.5' stroke-dasharray='6 3'/><text x='20' y='%.0f' font-size='12' fill='#1b5e20'><tspan font-weight='bold'>{ }</tspan>  %s</text></g>",
              htmltools::htmlEscape(gsub("\n", "; ", PRC$code[match(sub("^procedure ([A-Za-z0-9_]+).*$", "\\1", exl[k]), PRC$name)])), y, w, y + 14, htmltools::htmlEscape(exl[k])))
      sprintf("<g><title>expression: %s</title><rect x='10' y='%.0f' width='%.0f' height='20' rx='6' fill='#fff8ee' stroke='#c77700' stroke-width='1.5' stroke-dasharray='3 2'/><text x='20' y='%.0f' font-size='12' fill='#8a5200'><tspan font-weight='bold'>f(x)</tspan>  %s</text></g>",
              htmltools::htmlEscape(exl[k]), y, w, y + 14, htmltools::htmlEscape(exl[k])) }, ""), collapse = "")) }
  # one dashed teal frame around the states of each Markov process, its name above (drawn under the boxes)
  frm <- character(0)
  for (X in MKX) { q <- L[L$name %in% X$states, , drop = FALSE]; if (!nrow(q)) next
    x0 <- min(q$x) - 16; y0 <- min(q$y) - 34; x1 <- max(q$x) + bw + 16; y1 <- max(q$y) + bh + 16
    ttl <- sprintf("Markov process %s: %s", X$obs, paste(sprintf("%s = %s", X$states, X$codes), collapse = ", "))
    frm <- c(frm, sprintf("<g><title>continuous-time Markov process %s: the boxes hold the state probabilities (sum = 1), the arrows are transition rates</title><rect x='%.0f' y='%.0f' width='%.0f' height='%.0f' rx='16' fill='#f3faf9' stroke='%s' stroke-width='1.6' stroke-dasharray='6 4'/><text x='%.0f' y='%.0f' font-size='11' font-weight='bold' fill='%s'>%s</text></g>",
                          X$obs, x0, y0, x1 - x0, y1 - y0, MG_MKV_COL, x0 + 10, y0 + 15, MG_MKV_COL, htmltools::htmlEscape(ttl)))
    ext <- rbind(ext, c(x0, y0), c(max(x1, x0 + 7 * nchar(ttl) + 20), y1)) }
  if (nrow(ext)) { X0 <- min(X0, min(ext[, 1]) - 20); Y0 <- min(Y0, min(ext[, 2]) - 25); W <- max(W, max(ext[, 1]) + 30); H <- max(H, max(ext[, 2]) + 30) }
  el <- c(frm, el)
  mk <-c(MG_COL, mkv = MG_MKV_COL, dose = "#333")
  defs <- paste(vapply(names(mk), function(t) sprintf("<marker id='mga_%1$s' markerWidth='10' markerHeight='10' refX='9' refY='5' orient='auto'><path d='M0,0 L10,5 L0,10 z' fill='%2$s'/></marker><marker id='mgs_%1$s' markerWidth='10' markerHeight='10' refX='1' refY='5' orient='auto'><path d='M10,0 L0,5 L10,10 z' fill='%2$s'/></marker>", t, mk[[t]]), ""), collapse = "")
  sprintf("<svg class='mg-svg' viewBox='%.0f %.0f %.0f %.0f' style='display:block; width:100%%; height:auto; aspect-ratio:%.0f / %.0f; max-height:70vh; flex-shrink:0; font-family: Segoe UI, Arial; user-select:none'><defs>%s</defs>%s%s%s%s</svg>",
          X0, Y0, W - X0, H - Y0, W - X0, H - Y0, defs, paste(el, collapse = ""), paste(nodes, collapse = ""), paste(lab, collapse = ""), lo)
}
#<<< QC piece G17
