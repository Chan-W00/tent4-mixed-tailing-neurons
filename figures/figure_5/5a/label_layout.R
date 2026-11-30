# Gene-label layout, copied from Figure_3_claude/label_layout.R (used there by volcano_40mm.R and
# ctx_hip_scatter_40mm.R). Change here: label text size is LABEL_PT when the caller defines it.
#
# Labels are placed from a hand-set table (LABEL_SPEC-style data.frame: Gene, dir, gap, or
# Gene, dx, dy = label centre offset from the dot in mm):
# each label sits in one of 8 directions from its dot (r, l, u, d, ur, ul, dr, dl), `gap` mm
# from the dot edge, joined to the dot by a leader line. Every layout is checked (label inside
# the panel, not on a dot, no label overlap, no line through a label, no crossing lines) and
# problems are reported as a warning.
# suggest_label_spec() searches such a table automatically (simulated annealing, fixed seeds)
# and prints it, so it can be pasted into the script and fine-tuned by hand.
#
# All geometry is in mm at the final print size. Inputs:
#   d    all dots, columns x, y (data units); optional logical column `soft`: dots that a
#        label may cover at a cost (e.g. a dense background of non-significant genes)
#   lab  labelled dots, columns Gene, x, y, outward (-1 = label prefers the left, 1 = right)
#   xr, yr  plotted data range (including scale expansion); panel = c(w, h) in mm
# Needs FONT, FONT_PT and SIZE_MM defined by the calling script.

DOT_R_MM      <- 0.4   # dot radius + clearance
LINE_CLEAR_MM <- 0.8   # min distance between a leader line and another dot centre
DIR_VEC <- list(r = c(1, 0), l = c(-1, 0), u = c(0, 1), d = c(0, -1),
                ur = c(1, 1), ul = c(-1, 1), dr = c(1, -1), dl = c(-1, -1))

# measured with ragg, the device ggsave uses for PNG (text metrics as in PNG / SVG output)
text_size_mm <- function(labels) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 72); on.exit(dev.off())
  lp <- if (exists("LABEL_PT")) LABEL_PT else FONT_PT
  par(family = FONT, ps = lp, font = 3)                      # italic, as drawn
  cbind(w = strwidth(labels, units = "inches") * 25.4,
        h = lp * 25.4 / 72 * 0.8)                       # cap height + descender approx.
}

# plot panel size in mm (figure size minus axes, titles, legend and margins)
panel_size_mm <- function(p, width = SIZE_MM, height = SIZE_MM) {
  ragg::agg_png(tempfile(fileext = ".png"), width = width, height = height, units = "mm", res = 72); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p))
  fixed <- function(u) sum(grid::convertUnit(u[grid::unitType(u) != "null"], "mm", valueOnly = TRUE))
  c(w = width - fixed(g$widths), h = height - fixed(g$heights))
}

# distance from points (px, py) to the segment a-b
seg_dist <- function(px, py, a, b) {
  v <- b - a; L2 <- sum(v^2)
  t <- pmin(1, pmax(0, ((px - a[1]) * v[1] + (py - a[2]) * v[2]) / L2))
  sqrt((px - a[1] - t * v[1])^2 + (py - a[2] - t * v[2])^2)
}
seg_cross <- function(a, b, c, d) {          # proper intersection of segments a-b and c-d
  o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
  o(a, b, c) * o(a, b, d) < 0 && o(c, d, a) * o(c, d, b) < 0
}

# label box and leader-line end (mm) for a label in direction v, gap g from the dot at (x0, y0)
label_box <- function(x0, y0, w, h, v, g) {
  x0 <- unname(x0); y0 <- unname(y0); w <- unname(w); h <- unname(h)
  cx <- x0 + v[1] * (DOT_R_MM + g + w / 2); cy <- y0 + v[2] * (DOT_R_MM + g + h / 2)
  box <- c(cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2)
  c(cx = cx, cy = cy, b1 = box[1], b2 = box[2], b3 = box[3], b4 = box[4],
    ex = min(max(x0, box[1]), box[2]), ey = min(max(y0, box[3]), box[4]))
}

# label centred at (x0 + dx, y0 + dy) mm, i.e. a free position relative to the dot
label_box_at <- function(x0, y0, w, h, dx, dy) {
  x0 <- unname(x0); y0 <- unname(y0); w <- unname(w); h <- unname(h)
  cx <- x0 + dx; cy <- y0 + dy
  box <- c(cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2)
  c(cx = cx, cy = cy, b1 = box[1], b2 = box[2], b3 = box[3], b4 = box[4],
    ex = min(max(x0, box[1]), box[2]), ey = min(max(y0, box[3]), box[4]))
}

# data frame for drawing: label centre + leader line from the dot edge to just before the box
label_draw_df <- function(gene, r, x0, y0, xr, yr, sx, sy) {
  ex <- r[["ex"]]; ey <- r[["ey"]]; dist <- sqrt((ex - x0)^2 + (ey - y0)^2)
  data.frame(Gene = gene, x = xr[1] + r[["cx"]] / sx, y = yr[1] + r[["cy"]] / sy,
    x0 = xr[1] + (x0 + (ex - x0) * DOT_R_MM / dist) / sx, y0 = yr[1] + (y0 + (ey - y0) * DOT_R_MM / dist) / sy,
    x1 = xr[1] + (ex - (ex - x0) * 0.2 / dist) / sx,     y1 = yr[1] + (ey - (ey - y0) * 0.2 / dist) / sy)
}

place_labels_manual <- function(d, lab, spec, xr, yr, panel, edge_pad = 0) {
  sx <- panel[["w"]] / diff(xr); sy <- panel[["h"]] / diff(yr)
  soft <- if (is.null(d$soft)) rep(FALSE, nrow(d)) else d$soft
  qx <- (d$x[soft] - xr[1]) * sx; qy <- (d$y[soft] - yr[1]) * sy; n_soft <- 0
  d <- d[!soft, ]
  px <- (d$x - xr[1]) * sx; py <- (d$y - yr[1]) * sy
  lab <- lab[match(spec$Gene, lab$Gene), ]
  if (anyNA(lab$Gene)) stop("LABEL_SPEC gene not among the labelled genes: ",
                            paste(spec$Gene[is.na(lab$Gene)], collapse = ", "))
  sz <- text_size_mm(lab$Gene)
  out <- NULL; boxes <- NULL; segs <- list(); problems <- character(0)
  for (i in seq_len(nrow(lab))) {
    x0 <- (lab$x[i] - xr[1]) * sx; y0 <- (lab$y[i] - yr[1]) * sy
    r <- if (!is.null(spec$dx)) label_box_at(x0, y0, sz[i, "w"], sz[i, "h"], spec$dx[i], spec$dy[i]) else
      label_box(x0, y0, sz[i, "w"], sz[i, "h"], DIR_VEC[[spec$dir[i]]], spec$gap[i])
    box <- unname(r[c("b1", "b2", "b3", "b4")]); ex <- r[["ex"]]; ey <- r[["ey"]]
    g_i <- lab$Gene[i]
    if (box[1] < 0 || box[2] > panel[["w"]] || box[3] < 0 || box[4] > panel[["h"]]) problems <- c(problems, paste(g_i, "outside panel"))
    else if (box[1] < edge_pad - 1e-6 || box[2] > panel[["w"]] - edge_pad + 1e-6 ||
             box[3] < edge_pad - 1e-6 || box[4] > panel[["h"]] - edge_pad + 1e-6)
      problems <- c(problems, paste(g_i, "closer than", edge_pad, "mm to an axis"))
    if (any(px > box[1] - 0.3 & px < box[2] + 0.3 & py > box[3] - 0.3 & py < box[4] + 0.3)) problems <- c(problems, paste(g_i, "on a dot"))
    n_soft <- n_soft + sum(qx > box[1] - 0.3 & qx < box[2] + 0.3 & qy > box[3] - 0.3 & qy < box[4] + 0.3)
    if (!is.null(boxes)) for (j in seq_len(nrow(boxes))) {
      bj <- boxes[j, ]
      if (bj[1] < box[2] + 0.2 && bj[2] > box[1] - 0.2 && bj[3] < box[4] + 0.2 && bj[4] > box[3] - 0.2)
        problems <- c(problems, paste(g_i, "overlaps", out$Gene[j]))
    }
    for (j in seq_along(segs)) if (seg_cross(c(x0, y0), c(ex, ey), segs[[j]][1:2], segs[[j]][3:4]))
      problems <- c(problems, paste(g_i, "line crosses", out$Gene[j]))
    boxes <- rbind(boxes, box); segs[[i]] <- c(x0, y0, ex, ey)
    out <- rbind(out, label_draw_df(g_i, r, x0, y0, xr, yr, sx, sy))
  }
  # a line must not run through any label
  for (i in seq_along(segs)) for (j in seq_len(nrow(boxes))) if (i != j) {
    sg <- segs[[i]]; bx <- boxes[j, ]; tt <- seq(0, 1, length.out = 20)
    lx <- sg[1] + tt * (sg[3] - sg[1]); ly <- sg[2] + tt * (sg[4] - sg[2])
    if (any(lx > bx[1] & lx < bx[2] & ly > bx[3] & ly < bx[4])) problems <- c(problems, paste(out$Gene[i], "line runs through", out$Gene[j]))
  }
  if (length(problems)) warning("label layout: ", paste(unique(problems), collapse = "; "))
  if (any(soft)) message(sprintf("labels cover %d background (soft) dot(s)", n_soft))
  out
}

# Automatic search for a spec table. Hard rules (large penalty): label inside the panel and
# not on a dot, labels do not overlap, no line through a label, no crossing lines, no line
# passing near another labelled dot. Soft: few dots near a line, label not nearer to another
# labelled dot than to its own, short lines, outward side. Prints the table and returns it.
suggest_label_spec <- function(d, lab, xr, yr, panel, gaps = c(1, 1.5, 2.5, 3.5),
                               pad_lab = 0.2, pad_dot = 0.3, iters = 100000, soft_cost = 300) {
  sx <- panel[["w"]] / diff(xr); sy <- panel[["h"]] / diff(yr)
  soft <- if (is.null(d$soft)) rep(FALSE, nrow(d)) else d$soft
  qx <- (d$x[soft] - xr[1]) * sx; qy <- (d$y[soft] - yr[1]) * sy    # soft dots
  d <- d[!soft, ]
  px <- (d$x - xr[1]) * sx; py <- (d$y - yr[1]) * sy
  sz <- text_size_mm(lab$Gene)
  lx0 <- (lab$x - xr[1]) * sx; ly0 <- (lab$y - yr[1]) * sy
  box_dist <- function(bx, x, y) sqrt(pmax(bx[1] - x, 0, x - bx[2])^2 + pmax(bx[3] - y, 0, y - bx[4])^2)
  n <- nrow(lab); cand <- vector("list", n)
  for (i in seq_len(n)) {
    x0 <- lx0[i]; y0 <- ly0[i]
    others <- sqrt((px - x0)^2 + (py - y0)^2) > 0.5
    far <- sqrt((lx0 - x0)^2 + (ly0 - y0)^2) > 1
    rows <- list()
    for (g in gaps) for (k in seq_along(DIR_VEC)) {
      v <- DIR_VEC[[k]]; r <- label_box(x0, y0, sz[i, "w"], sz[i, "h"], v, g)
      box <- unname(r[c("b1", "b2", "b3", "b4")])
      if (box[1] < 0 || box[2] > panel[["w"]] || box[3] < 0 || box[4] > panel[["h"]]) next
      if (any(px > box[1] - pad_dot & px < box[2] + pad_dot & py > box[3] - pad_dot & py < box[4] + pad_dot)) next
      e <- c(r[["ex"]], r[["ey"]])
      n_soft   <- sum(qx > box[1] - pad_dot & qx < box[2] + pad_dot & qy > box[3] - pad_dot & qy < box[4] + pad_dot)
      n_near   <- sum(seg_dist(px[others], py[others], c(x0, y0), e) < LINE_CLEAR_MM)
      near_lab <- any(seg_dist(lx0[far], ly0[far], c(x0, y0), e) < LINE_CLEAR_MM)
      ambig    <- any(box_dist(box, lx0[far], ly0[far]) < box_dist(box, x0, y0) - 0.3)
      len <- sqrt(sum((e - c(x0, y0))^2))
      cost <- n_near * 1000 + ambig * 3000 + near_lab * 1e5 + n_soft * soft_cost + len * 40 +
              (1 - lab$outward[i] * v[1]) * 5
      rows[[length(rows) + 1]] <- c(r, x0 = x0, y0 = y0, cost = cost, dir = k, gap = g)
    }
    if (!length(rows)) stop("no candidate spot at all for ", lab$Gene[i])
    cand[[i]] <- do.call(rbind, rows)
  }
  line_hits_box <- function(r, bx) {
    tt <- seq(0, 1, length.out = 20)
    lx <- r["x0"] + tt * (r["ex"] - r["x0"]); ly <- r["y0"] + tt * (r["ey"] - r["y0"])
    any(lx > bx[1] & lx < bx[2] & ly > bx[3] & ly < bx[4])
  }
  conflict <- function(ri, rj) {
    bi <- ri[c("b1", "b2", "b3", "b4")]; bj <- rj[c("b1", "b2", "b3", "b4")]
    (bi[1] < bj[2] + pad_lab && bi[2] > bj[1] - pad_lab && bi[3] < bj[4] + pad_lab && bi[4] > bj[3] - pad_lab) ||
      line_hits_box(ri, bj) || line_hits_box(rj, bi) ||
      seg_cross(ri[c("x0", "y0")], ri[c("ex", "ey")], rj[c("x0", "y0")], rj[c("ex", "ey")])
  }
  cm <- list()                                   # pairwise conflicts, computed once
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    m <- matrix(FALSE, nrow(cand[[i]]), nrow(cand[[j]]))
    for (a in seq_len(nrow(m))) for (b in seq_len(ncol(m))) m[a, b] <- conflict(cand[[i]][a, ], cand[[j]][b, ])
    cm[[paste(i, j)]] <- m; cm[[paste(j, i)]] <- t(m)
  }
  local_e <- function(sel, i, ci) {
    e <- cand[[i]][ci, "cost"]
    for (j in setdiff(seq_len(n), i)) if (cm[[paste(i, j)]][ci, sel[j]]) e <- e + 1e6
    e
  }
  total_e <- function(sel) sum(sapply(seq_len(n), function(i) local_e(sel, i, sel[i]) + cand[[i]][sel[i], "cost"])) / 2
  best <- NULL; best_e <- Inf
  for (seed in 1:4) {                            # several annealing runs, best kept
    set.seed(seed)
    sel <- if (seed == 1) sapply(cand, function(cx) which.min(cx[, "cost"])) else sapply(cand, function(cx) sample.int(nrow(cx), 1))
    e <- total_e(sel)
    for (it in seq_len(iters)) {
      i <- sample.int(n, 1); ci <- sample.int(nrow(cand[[i]]), 1)
      delta <- local_e(sel, i, ci) - local_e(sel, i, sel[i])
      temp <- 3000 * (1 - it / iters) + 1
      if (delta <= 0 || runif(1) < exp(-delta / temp)) { sel[i] <- ci; e <- e + delta }
      if (e < best_e - 1e-9) { best <- sel; best_e <- e }
    }
  }
  ch <- t(sapply(seq_len(n), function(i) cand[[i]][best[i], c("dir", "gap")]))
  spec <- data.frame(Gene = lab$Gene, dir = names(DIR_VEC)[ch[, 1]], gap = ch[, 2])
  message(sprintf("suggested label spec (energy %.0f%s):", best_e, if (best_e >= 1e5) ", HAS CONFLICTS" else ""))
  message("    Gene = c(", paste0('"', spec$Gene, '"', collapse = ", "), "),\n",
          "    dir  = c(", paste0('"', spec$dir, '"', collapse = ", "), "),\n",
          "    gap  = c(", paste(spec$gap, collapse = ", "), ")")
  invisible(spec)
}


# Free-position search for crowded panels: candidate label centres on a grid (step mm) over
# the whole panel, up to max_len mm of leader line; same hard rules and costs as
# suggest_label_spec(). Conflicts between candidates are computed vectorised. Prints the
# result as a Gene / dx / dy table (label centre offset from the dot, mm) and returns it.
# `d$noline` (optional): obstacles a label may not cover but a leader line may cross freely
# (e.g. a threshold line). `len_cost`: cost per mm of leader line (lower = labels may travel).
# `left_bias`: cost per mm of label centre x, i.e. how strongly labels are pulled to empty space
# on the left of the panel. `vert_cost`: penalty for upright leader lines (0 for a horizontal
# leader, vert_cost for a vertical one). `diag_cost`: penalty for leader lines along an axis
# (0 at 45 degrees, diag_cost for an exactly horizontal or vertical one), which keeps the layout
# from looking rigid. `par_cost`: penalty for two leader lines (both longer than 2 mm) running in
# nearly the same direction, which is what makes a group of labels look like a fan.
suggest_label_positions <- function(d, lab, xr, yr, panel, step = 1, max_len = 12, keep = 150,
                                    pad_lab = 0.2, pad_dot = 0.3, iters = 100000, soft_cost = 300,
                                    near_exempt = 1, edge_pad = 0.1, line_gap = 0, line_cost = 5000,
                                    sectors = NULL, near_lab_cost = 1e5, len_cost = 40,
                                    left_bias = 0, vert_cost = 0, diag_cost = 0, par_cost = 0) {
  sx <- panel[["w"]] / diff(xr); sy <- panel[["h"]] / diff(yr)
  soft <- if (is.null(d$soft)) rep(FALSE, nrow(d)) else d$soft
  noline <- if (is.null(d$noline)) rep(FALSE, nrow(d)) else d$noline
  qx <- (d$x[soft] - xr[1]) * sx; qy <- (d$y[soft] - yr[1]) * sy
  px <- (d$x[!soft] - xr[1]) * sx; py <- (d$y[!soft] - yr[1]) * sy
  # dots a leader line has to keep clear of (the noline obstacles are not among them)
  bx <- (d$x[!soft & !noline] - xr[1]) * sx; by <- (d$y[!soft & !noline] - yr[1]) * sy
  sz <- text_size_mm(lab$Gene)
  lx0 <- (lab$x - xr[1]) * sx; ly0 <- (lab$y - yr[1]) * sy
  n <- nrow(lab); cand <- vector("list", n)
  for (i in seq_len(n)) {
    x0 <- lx0[i]; y0 <- ly0[i]; w <- unname(sz[i, "w"]); h <- unname(sz[i, "h"])
    # candidate centres keep edge_pad mm between the label and the panel edges (axes)
    g <- expand.grid(cx = seq(w / 2 + edge_pad, panel[["w"]] - w / 2 - edge_pad, by = step),
                     cy = seq(h / 2 + edge_pad, panel[["h"]] - h / 2 - edge_pad, by = step))
    b1 <- g$cx - w / 2; b2 <- g$cx + w / 2; b3 <- g$cy - h / 2; b4 <- g$cy + h / 2
    ex <- pmin(pmax(x0, b1), b2); ey <- pmin(pmax(y0, b3), b4)
    len <- sqrt((ex - x0)^2 + (ey - y0)^2)
    ok <- len >= DOT_R_MM + 0.5 & len <= max_len
    # optional direction range per gene (degrees, 0 = right, 90 = up): label centre must lie in it
    sec <- sectors[[lab$Gene[i]]]
    if (!is.null(sec)) {
      ang <- atan2(g$cy - y0, g$cx - x0) * 180 / pi
      ok <- ok & ((ang - sec[1]) %% 360) <= ((sec[2] - sec[1]) %% 360)
    }
    g <- g[ok, ]; b1 <- b1[ok]; b2 <- b2[ok]; b3 <- b3[ok]; b4 <- b4[ok]; ex <- ex[ok]; ey <- ey[ok]; len <- len[ok]
    # hard: no coloured dot under the label
    hit <- vapply(seq_len(nrow(g)), function(k)
      any(px > b1[k] - pad_dot & px < b2[k] + pad_dot & py > b3[k] - pad_dot & py < b4[k] + pad_dot), logical(1))
    kk <- which(!hit)
    if (!length(kk)) stop("no candidate spot at all for ", lab$Gene[i])
    others <- sqrt((bx - x0)^2 + (by - y0)^2) > 0.5
    far <- sqrt((lx0 - x0)^2 + (ly0 - y0)^2) > near_exempt
    cost <- vapply(kk, function(k) {
      e <- c(ex[k], ey[k]); box <- c(b1[k], b2[k], b3[k], b4[k])
      n_soft   <- sum(qx > box[1] - pad_dot & qx < box[2] + pad_dot & qy > box[3] - pad_dot & qy < box[4] + pad_dot)
      n_near   <- sum(seg_dist(bx[others], by[others], c(x0, y0), e) < LINE_CLEAR_MM)
      near_lab <- any(seg_dist(lx0[far], ly0[far], c(x0, y0), e) < LINE_CLEAR_MM)
      bd <- function(x, y) sqrt(pmax(box[1] - x, 0, x - box[2])^2 + pmax(box[3] - y, 0, y - box[4])^2)
      ambig <- any(bd(lx0[far], ly0[far]) < bd(x0, y0) - 0.3)
      vert <- if (len[k] > 0) abs(ey[k] - y0) / len[k] else 0          # 1 = upright leader
      axis_al <- abs(1 - 2 * vert^2)                                    # 0 at 45 deg, 1 on an axis
      n_near * 1000 + ambig * 3000 + near_lab * near_lab_cost + n_soft * soft_cost +
        len[k] * len_cost + g$cx[k] * left_bias + vert^3 * vert_cost + axis_al^2 * diag_cost
    }, numeric(1))
    o <- order(cost)[seq_len(min(keep, length(kk)))]
    k <- kk[o]
    cand[[i]] <- cbind(cx = g$cx[k], cy = g$cy[k], b1 = b1[k], b2 = b2[k], b3 = b3[k], b4 = b4[k],
                       ex = ex[k], ey = ey[k], x0 = x0, y0 = y0, cost = cost[o])
  }
  seg_hits_box <- function(ax, ay, bx, by, r1, r2, r3, r4) {   # sampled segment vs box
    hit <- rep(FALSE, length(ax))
    for (t in seq(0, 1, length.out = 20)) {
      x <- ax + t * (bx - ax); y <- ay + t * (by - ay)
      hit <- hit | (x > r1 & x < r2 & y > r3 & y < r4)
    }
    hit
  }
  orient <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  cm <- list(); pc <- list()
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    A <- cand[[i]][rep(seq_len(nrow(cand[[i]])), times = nrow(cand[[j]])), , drop = FALSE]
    B <- cand[[j]][rep(seq_len(nrow(cand[[j]])), each = nrow(cand[[i]])), , drop = FALSE]
    ov <- A[, "b1"] < B[, "b2"] + pad_lab & A[, "b2"] > B[, "b1"] - pad_lab &
          A[, "b3"] < B[, "b4"] + pad_lab & A[, "b4"] > B[, "b3"] - pad_lab
    lb <- seg_hits_box(A[, "x0"], A[, "y0"], A[, "ex"], A[, "ey"], B[, "b1"], B[, "b2"], B[, "b3"], B[, "b4"]) |
          seg_hits_box(B[, "x0"], B[, "y0"], B[, "ex"], B[, "ey"], A[, "b1"], A[, "b2"], A[, "b3"], A[, "b4"])
    cr <- orient(A[, "x0"], A[, "y0"], A[, "ex"], A[, "ey"], B[, "x0"], B[, "y0"]) *
          orient(A[, "x0"], A[, "y0"], A[, "ex"], A[, "ey"], B[, "ex"], B[, "ey"]) < 0 &
          orient(B[, "x0"], B[, "y0"], B[, "ex"], B[, "ey"], A[, "x0"], A[, "y0"]) *
          orient(B[, "x0"], B[, "y0"], B[, "ex"], B[, "ey"], A[, "ex"], A[, "ey"]) < 0
    m <- matrix(ov | lb | cr, nrow(cand[[i]]), nrow(cand[[j]]))
    cm[[paste(i, j)]] <- m; cm[[paste(j, i)]] <- t(m)
    # soft: leader lines running closer than line_gap mm to each other (parts more than 1 mm
    # away from both dots), hard to follow
    if (line_gap > 0) {
      close <- rep(FALSE, nrow(A))
      for (t in seq(0, 1, length.out = 12)) {
        ax <- A[, "x0"] + t * (A[, "ex"] - A[, "x0"]); ay <- A[, "y0"] + t * (A[, "ey"] - A[, "y0"])
        vx <- B[, "ex"] - B[, "x0"]; vy <- B[, "ey"] - B[, "y0"]; L2 <- pmax(vx^2 + vy^2, 1e-9)
        u <- pmin(1, pmax(0, ((ax - B[, "x0"]) * vx + (ay - B[, "y0"]) * vy) / L2))
        dd <- sqrt((ax - B[, "x0"] - u * vx)^2 + (ay - B[, "y0"] - u * vy)^2)
        away <- sqrt((ax - A[, "x0"])^2 + (ay - A[, "y0"])^2) > 1 & sqrt((ax - B[, "x0"])^2 + (ay - B[, "y0"])^2) > 1
        close <- close | (dd < line_gap & away)
      }
      pm <- matrix(close * line_cost, nrow(cand[[i]]), nrow(cand[[j]]))
    } else pm <- matrix(0, nrow(cand[[i]]), nrow(cand[[j]]))
    if (par_cost > 0) {                     # soft: two long leaders pointing the same way
      ax <- A[, "ex"] - A[, "x0"]; ay <- A[, "ey"] - A[, "y0"]; la <- sqrt(ax^2 + ay^2)
      bx2 <- B[, "ex"] - B[, "x0"]; by2 <- B[, "ey"] - B[, "y0"]; lb <- sqrt(bx2^2 + by2^2)
      cosd <- abs((ax * bx2 + ay * by2) / pmax(la * lb, 1e-9))
      pm <- pm + matrix((la > 2 & lb > 2 & cosd > 0.93) * par_cost,
                        nrow(cand[[i]]), nrow(cand[[j]]))
    }
    pc[[paste(i, j)]] <- pm; pc[[paste(j, i)]] <- t(pm)
  }
  local_e <- function(sel, i, ci) {
    e <- cand[[i]][ci, "cost"]
    for (j in setdiff(seq_len(n), i)) {
      if (cm[[paste(i, j)]][ci, sel[j]]) e <- e + 1e6
      e <- e + pc[[paste(i, j)]][ci, sel[j]]
    }
    e
  }
  total_e <- function(sel) sum(sapply(seq_len(n), function(i) local_e(sel, i, sel[i]) + cand[[i]][sel[i], "cost"])) / 2
  best <- NULL; best_e <- Inf
  for (seed in 1:4) {
    set.seed(seed)
    sel <- if (seed == 1) rep(1L, n) else sapply(cand, function(cx) sample.int(nrow(cx), 1))
    e <- total_e(sel)
    for (it in seq_len(iters)) {
      i <- sample.int(n, 1); ci <- sample.int(nrow(cand[[i]]), 1)
      delta <- local_e(sel, i, ci) - local_e(sel, i, sel[i])
      temp <- 3000 * (1 - it / iters) + 1
      if (delta <= 0 || runif(1) < exp(-delta / temp)) { sel[i] <- ci; e <- e + delta }
      if (e < best_e - 1e-9) { best <- sel; best_e <- e }
    }
  }
  spec <- data.frame(Gene = lab$Gene,
                     dx = round(sapply(seq_len(n), function(i) cand[[i]][best[i], "cx"]) - lx0, 2),
                     dy = round(sapply(seq_len(n), function(i) cand[[i]][best[i], "cy"]) - ly0, 2))
  message(sprintf("suggested label positions (energy %.0f%s):", best_e, if (best_e >= 1e5) ", HAS CONFLICTS" else ""))
  message("    Gene = c(", paste0('"', spec$Gene, '"', collapse = ", "), "),\n",
          "    dx   = c(", paste(spec$dx, collapse = ", "), "),\n",
          "    dy   = c(", paste(spec$dy, collapse = ", "), ")")
  invisible(spec)
}
