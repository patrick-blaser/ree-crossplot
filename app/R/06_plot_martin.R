# ---------------------------------------------------------------------------
# The MREE/MREE* vs HREE/LREE cross-plot (and its lambda-space variant)
# ---------------------------------------------------------------------------

FIELD_COLOURS <- c(forams = "#7B2D8E", `pore water` = "#4C9A2A", seawater = "#2166AC")
FIELD_NAMES   <- c(forams = "foraminifera", `pore water` = "pore water", seawater = "seawater")
# categorical accents for the user's groups (amber, teal, plum, red, lime, slate, deep blue, orange)
USER_COLOURS <- c("#eaa31c", "#028c91", "#a1467e", "#bf2424", "#a2cc38", "#43546a", "#313695", "#f46d43")
USER_SHAPES  <- c(21, 23, 24, 22, 25)
# continuous scale (deep blue - light blue - pale yellow - orange - red; RdYlBu, reversed)
FILL_COLOURS <- c("#313695", "#4575b4", "#74add1", "#abd9e9", "#fee090", "#fdae61", "#f46d43", "#d73027")
HIGHLIGHT_COLOUR <- "#0b2a43"
FIELD_LABELS <- c(forams = "Foraminifera", `pore water` = "Pore water", seawater = "Seawater")

#' Colour of numeric values on the continuous scale (as drawn by scale_*_gradientn)
#' @param range limits of the scale (data units); @param log log10 scale
value_colours <- function(v, range = NULL, log = FALSE) {
  tr <- if (isTRUE(log)) function(z) log10(pmax(z, .Machine$double.xmin)) else identity
  r <- tr(if (is.null(range)) range(v, na.rm = TRUE) else range)
  x <- if (diff(r) > 0) (tr(v) - r[1]) / diff(r) else rep(0.5, length(v))
  out <- scales::gradient_n_pal(FILL_COLOURS)(pmin(pmax(x, 0), 1))
  out[!is.finite(v)] <- "grey80"
  out
}

.cont_scale <- function(aesthetics, name, log = FALSE, limits = NULL) {
  args <- list(colours = FILL_COLOURS, na.value = "grey80", name = name, aesthetics = aesthetics, limits = limits)
  if (isTRUE(log)) args$transform <- "log10"
  do.call(ggplot2::scale_colour_gradientn, args)
}

#' Entries of the reference legend (shown as clickable chips in the app and drawn below exported figures)
#' @param o list with fields, ref_points, field_types, authigenic, detrital, types_present
#' @return data.frame(key, label, kind, colour, on)
ref_legend_items <- function(o) {
  tp <- o$types_present %||% names(FIELD_COLOURS)
  shown <- o$field_types %||% names(FIELD_COLOURS)
  out <- data.frame(key = paste0("field:", tp), label = unname(FIELD_LABELS[tp]),
                    kind = if (isTRUE(o$fields)) "field" else "points", colour = unname(FIELD_COLOURS[tp]),
                    on = tp %in% shown, stringsAsFactors = FALSE)
  out <- out[isTRUE(o$fields) | isTRUE(o$ref_points) | rep(FALSE, nrow(out)), , drop = FALSE]
  rbind(out, data.frame(key = c("auth", "detr"), label = c("Authigenic array", "Detrital array (GAC-MORB-CPS)"),
                        kind = c("dashed", "detrital"), colour = c("black", "grey55"),
                        on = c(isTRUE(o$authigenic), isTRUE(o$detrital)), stringsAsFactors = FALSE))
}

#' The reference legend as a one-row ggplot strip (for exported figures; only the entries that are on)
plot_ref_legend <- function(items, base_size = 11) {
  it <- items[items$on, , drop = FALSE]
  if (!nrow(it)) return(NULL)
  w <- 0.85 + nchar(it$label) * 0.092                      # width of each entry (swatch + text + gap)
  x0 <- c(0, cumsum(w)[-nrow(it)]); sw <- 0.42
  p <- ggplot2::ggplot() + ggplot2::coord_cartesian(xlim = c(-0.05, max(sum(w), 6)), ylim = c(0, 1), expand = FALSE)
  for (i in seq_len(nrow(it))) {
    k <- it$kind[i]; xa <- x0[i]
    if (k %in% c("field", "detrital"))
      p <- p + ggplot2::annotate("rect", xmin = xa, xmax = xa + sw, ymin = 0.25, ymax = 0.75,
                                 fill = it$colour[i], alpha = if (k == "field") 0.22 else 0.30,
                                 colour = if (k == "field") it$colour[i] else NA, linewidth = 0.5)
    if (k == "points") p <- p + ggplot2::annotate("point", x = xa + sw / 2, y = 0.5, colour = it$colour[i], size = 2.2)
    if (k == "detrital") p <- p + ggplot2::annotate("segment", x = xa, xend = xa + sw, y = 0.5, yend = 0.5, linewidth = 0.6)
    if (k == "dashed") p <- p + ggplot2::annotate("segment", x = xa, xend = xa + sw, y = 0.5, yend = 0.5,
                                                 linewidth = 1.1, linetype = "22")
    p <- p + ggplot2::annotate("text", x = xa + sw + 0.08, y = 0.5, label = it$label[i], hjust = 0,
                               size = base_size / ggplot2::.pt)
  }
  p + ggplot2::theme_void()
}

#' Write a figure, with the reference legend below it, as PDF or PNG
#' @param legend NULL or a ggplot from plot_ref_legend()
save_figure <- function(file, plot, legend = NULL, type = c("pdf", "png"), width = 9, height = 6.6, res = 300) {
  type <- match.arg(type)
  draw <- function() {
    grid::grid.newpage()
    if (is.null(legend)) { print(plot); return(invisible()) }
    lay <- grid::grid.layout(2, 1, heights = grid::unit(c(1, 0.42), c("null", "inches")))
    grid::pushViewport(grid::viewport(layout = lay))
    print(plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(legend, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
    grid::popViewport()
  }
  if (type == "pdf") {
    grDevices::pdf(file, width = width, height = height + if (is.null(legend)) 0 else 0.42, useDingbats = FALSE)
    on.exit(grDevices::dev.off())
    draw()
  } else {
    # the PNG device that renderPlot() uses (works in webR, where png() may be unavailable)
    shiny::plotPNG(draw, filename = file, width = width * res,
                   height = (height + if (is.null(legend)) 0 else 0.42) * res, res = res)
  }
  invisible(file)
}

DEFAULT_XLIM <- c(0.3, 6.7)
DEFAULT_YLIM <- c(0.55, 2.08)

load_reference <- function(path = "data/reference_data.csv") {
  read.csv(path, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}

#' Add ratio-space coordinates (x, y) and the other derived quantities to the reference data
#' for a given configuration (normalisation, LREE definition, gap handling, Gd handling).
reference_ratios <- function(ref, cfg = default_cfg()) {
  if (is.null(cfg$rough_els)) cfg$rough_els <- ROUGH_ELEMENTS     # full roughness unless the user data need fewer
  r <- ree_ratios(ref[, REE], ref$basis, cfg)
  ref$x <- r$HREE_LREE
  ref$y <- r$MREE_MREEstar
  ref$n_estimated <- r$n_estimated
  ref$REE_rough <- r$REE_rough
  ref
}

.space_cols <- function(space) if (identical(space, "lambda")) c("lx", "ly") else c("x", "y")
.array_cols <- function(space) if (identical(space, "lambda")) c("lx", "ly") else c("HREE_LREE", "MREE_MREEstar")

# plot window -------------------------------------------------------------------------------
# Robust extent of user data: the 0.5-99.5 % range once there are at least 200 points, so a few
# extreme outliers do not squash the rest (they stay off-scale; the status line counts them).
.robust_range <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) >= 200) stats::quantile(v, c(0.005, 0.995), names = FALSE) else range(v)
}

#' Axis limits (in data units, before any log transform).
#' @param window "auto" (window holds the arrays, the field outlines and the bulk of the user
#'   data), "user" (zoom to the user data) or "arrays" (range of the two arrays only)
#' @param ext extent of the drawn field outlines, list(x = range, y = range), or NULL
#' @param log log10 axes (padding is applied in log space; ratio space only)
plot_limits <- function(ref, arrays, user = NULL, space = "ratio", window = "auto", ext = NULL, log = FALSE) {
  ac <- .array_cols(space); uc <- .space_cols(space)
  lam <- identical(space, "lambda"); lg <- isTRUE(log) && !lam
  tr <- if (lg) log10 else identity; inv <- if (lg) function(v) 10^v else identity
  arr <- rbind(setNames(arrays$authigenic[, ac], c("x", "y")),
               setNames(arrays$detrital$curves[, ac], c("x", "y")))
  arr <- arr[is.finite(arr$x) & is.finite(arr$y), ]
  pad <- function(r, f, top = f) r + c(-diff(r) * f, diff(r) * top)
  ax <- tr(range(arr$x)); ay <- tr(range(arr$y))
  if (identical(window, "arrays")) return(list(xlim = inv(pad(ax, 0.06)), ylim = inv(pad(ay, 0.06))))

  # base window: arrays + field outlines (or reference points when no outlines are drawn)
  bx <- ax; by <- ay
  if (!is.null(ext)) { bx <- range(bx, tr(ext$x)); by <- range(by, tr(ext$y)) }
  else if (!is.null(ref) && nrow(ref)) {
    rx <- ref[[uc[1]]]; ry <- ref[[uc[2]]]; ok <- is.finite(rx) & is.finite(ry)
    if (any(ok)) { bx <- range(bx, tr(.robust_range(rx[ok]))); by <- range(by, tr(.robust_range(ry[ok]))) }
  }
  bx <- pad(bx, 0.04); by <- pad(by, 0.04, top = 0.12)          # headroom for the legend
  if (!lam && !lg) {                                             # keep the layout of the published figure
    bx <- range(bx, DEFAULT_XLIM); by <- range(by, DEFAULT_YLIM)
  }
  xlim <- bx; ylim <- by
  if (!is.null(user)) {
    ux <- user[[uc[1]]]; uy <- user[[uc[2]]]
    ok <- is.finite(ux) & is.finite(uy) & (!lg | (ux > 0 & uy > 0))
    if (any(ok)) {
      ur <- .robust_range(tr(ux[ok])); vr <- .robust_range(tr(uy[ok]))
      if (identical(window, "user")) {
        px <- max(diff(ur) * 0.1, 0.02 * diff(bx)); py <- max(diff(vr) * 0.1, 0.02 * diff(by))
        xlim <- ur + c(-px, px); ylim <- vr + c(-py, py)
      } else {
        sx <- 0.01 * diff(bx); sy <- 0.01 * diff(by)
        xlim <- c(min(xlim[1], ur[1] - sx), max(xlim[2], ur[2] + sx))
        ylim <- c(min(ylim[1], vr[1] - sy), max(ylim[2], vr[2] + sy))
      }
    }
  }
  list(xlim = inv(xlim), ylim = inv(ylim))
}

.log_breaks <- function(lim, cand) cand[cand >= lim[1] & cand <= lim[2]]

#' Build the figure.
#' @param ref reference compilation with x, y (and lx, ly), already filtered
#' @param arrays list(authigenic, detrital) from authigenic_array()/detrital_array()
#' @param user NULL or data.frame(sample, group, x, y[, lx, ly, .fill])
#' @param opts list: space ("ratio"/"lambda"), log, window, fields, ref_points, authigenic,
#'   detrital, labels (end-member labels), coverage, adjust, point_size, alpha, user_fields, base_size,
#'   group_levels (fixes colours/shapes when groups are hidden), fill_label (when `.fill` is used),
#'   fill_log, fill_range, field_types (reference types shown), zoom (list(xlim, ylim), data units),
#'   selected (row number(s) of the user data to highlight), profile (connect samples in the order of
#'   `.prof`), profile_label, profile_by_group, profile_same (profile variable = fill variable), profile_log
plot_martin <- function(ref, arrays, user = NULL, opts = list()) {
  o <- modifyList(list(space = "ratio", log = FALSE, window = "auto", fields = TRUE, ref_points = TRUE,
                       authigenic = TRUE, detrital = TRUE, labels = TRUE, coverage = 0.95, adjust = 1.0,
                       point_size = 3.2, alpha = 0.9, user_fields = FALSE, zoom_user = FALSE,
                       base_size = 14, group_levels = NULL, fill_label = NULL, legend = TRUE,
                       field_types = names(FIELD_COLOURS), zoom = NULL, selected = NULL, fill_log = FALSE,
                       fill_range = NULL, profile = FALSE, profile_label = NULL, profile_by_group = TRUE,
                       profile_same = FALSE, profile_log = FALSE, profile_lw = 1.1), opts)
  if (isTRUE(o$zoom_user) && identical(o$window, "auto")) o$window <- "user"   # old option name
  lam <- identical(o$space, "lambda")
  lg <- isTRUE(o$log) && !lam
  tr <- if (lg) log10 else identity
  uc <- .space_cols(o$space); ac <- .array_cols(o$space)
  ext <- list(x = numeric(), y = numeric())     # extent of the drawn field outlines
  p <- ggplot2::ggplot()

  # --- reference fields and points -----------------------------------------
  ref_x <- ref[[uc[1]]]; ref_y <- ref[[uc[2]]]
  field_centre <- list()
  for (tp in intersect(names(FIELD_COLOURS), o$field_types %||% names(FIELD_COLOURS))) {
    sel <- ref$type == tp & is.finite(ref_x) & is.finite(ref_y)
    if (!any(sel)) next
    s <- data.frame(x = ref_x[sel], y = ref_y[sel])
    col <- FIELD_COLOURS[[tp]]
    field_centre[[tp]] <- c(stats::median(s$x), stats::median(s$y))
    if (o$fields) {
      poly <- hdr_polygons(s$x, s$y, o$coverage, o$adjust)
      if (!is.null(poly)) {
        ext$x <- range(ext$x, poly$x); ext$y <- range(ext$y, poly$y)
        poly$x <- tr(poly$x); poly$y <- tr(poly$y)
        p <- p +
          ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = piece), fill = col,
                                alpha = 0.22, colour = NA) +
          ggplot2::geom_path(data = poly, ggplot2::aes(x, y, group = piece), colour = col,
                             linewidth = 0.6)
      }
    }
    if (o$ref_points) {
      shp <- c(forams = 2, `pore water` = 0, seawater = 16)[[tp]]
      s$x <- tr(s$x); s$y <- tr(s$y)
      p <- p + ggplot2::geom_point(data = s, ggplot2::aes(x, y), colour = col, shape = shp,
                                   size = 1.1, alpha = if (nrow(s) > 1000) 0.35 else 0.55, stroke = 0.4)
    }
  }

  # --- arrays ---------------------------------------------------------------
  have_det <- !is.null(arrays$detrital) && all(ac %in% names(arrays$detrital$curves))
  have_aut <- !is.null(arrays$authigenic) && all(ac %in% names(arrays$authigenic))
  if (o$detrital && have_det) {
    dp <- data.frame(x = tr(arrays$detrital$polygon[[ac[1]]]), y = tr(arrays$detrital$polygon[[ac[2]]]))
    cv <- data.frame(x = tr(arrays$detrital$curves[[ac[1]]]), y = tr(arrays$detrital$curves[[ac[2]]]),
                     curve = arrays$detrital$curves$curve)
    p <- p +
      ggplot2::geom_polygon(data = dp, ggplot2::aes(x, y), fill = "grey55", alpha = 0.30, colour = NA) +
      ggplot2::geom_path(data = cv, ggplot2::aes(x, y, group = curve), colour = "black", linewidth = 0.6)
    if (o$labels) {
      first <- function(nm, which) { d <- cv[cv$curve == nm, ]; d[if (which == "first") 1 else nrow(d), ] }
      lab <- rbind(cbind(first("GAC-MORB", "first")[, 1:2], label = "GAC"),
                   cbind(first("GAC-MORB", "last")[, 1:2], label = "MORB"),
                   cbind(first("MORB-CPS", "last")[, 1:2], label = "CPS"))
      if (!lam) lab$x[lab$label == "MORB"] <- lab$x[lab$label == "MORB"] + if (lg) 0.045 else 0.25
      # end-member labels only; array and field names are in the legend (app: chips; export: strip below)
      p <- p +
        ggplot2::geom_label(data = lab, ggplot2::aes(x, y, label = label), fill = "grey85",
                            size = o$base_size * 0.28, label.padding = grid::unit(0.15, "lines"),
                            linewidth = 0.3)
    }
  }

  # --- user data ------------------------------------------------------------
  if (!is.null(user) && nrow(user) > 0) {
    u <- user[is.finite(user[[uc[1]]]) & is.finite(user[[uc[2]]]), , drop = FALSE]
    u$X <- tr(u[[uc[1]]]); u$Y <- tr(u[[uc[2]]])
    lv <- if (is.null(o$group_levels)) unique(user$group) else o$group_levels
    lv <- union(lv, unique(u$group))
    ng <- length(lv)
    cols <- setNames(rep_len(USER_COLOURS, ng), lv)
    shps <- setNames(rep_len(USER_SHAPES, ng), lv)
    fill_num <- ".fill" %in% names(u) && any(is.finite(u$.fill))
    flog <- isTRUE(o$fill_log) && fill_num && all(u$.fill[is.finite(u$.fill)] > 0)
    # a numeric fill that is constant within each group (e.g. the group column itself, used as categories):
    # one legend, the group symbols filled with the colour of their value
    merged <- FALSE
    if (fill_num && length(unique(u$group)) >= 2) {
      per <- vapply(split(u$.fill, as.character(u$group)), function(v) {
        v <- unique(v[is.finite(v)]); if (length(v) == 1) v else NA_real_ }, numeric(1))
      if (all(is.finite(per))) {
        merged <- TRUE
        lvm <- names(sort(per))
        cols <- setNames(value_colours(per[lvm], o$fill_range, flog), lvm)
        lv <- lvm
      }
    }
    u$group <- factor(u$group, levels = lv)
    leg_name <- if (merged && !is.null(o$fill_label)) o$fill_label else NULL
    if (o$user_fields) {
      for (g in levels(droplevels(u$group))) {
        sg <- u[u$group == g, ]
        poly <- hdr_polygons(sg[[uc[1]]], sg[[uc[2]]], o$coverage, o$adjust)
        if (!is.null(poly)) {
          poly$x <- tr(poly$x); poly$y <- tr(poly$y)
          p <- p +
            ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = piece), fill = cols[[g]],
                                  alpha = 0.25, colour = NA) +
            ggplot2::geom_path(data = poly, ggplot2::aes(x, y, group = piece), colour = "grey20",
                               linewidth = 0.6)
        }
      }
    }
    # profiles (e.g. depth transects): samples connected in the order of a variable, line coloured by it
    prof_on <- isTRUE(o$profile) && ".prof" %in% names(u) && sum(is.finite(u$.prof)) >= 2
    shared <- prof_on && fill_num && !merged && isTRUE(o$profile_same)
    if (prof_on) {
      pd <- u[is.finite(u$.prof), , drop = FALSE]
      pd$.pg <- if (isTRUE(o$profile_by_group)) as.character(pd$group) else "all"
      pd <- pd[order(pd$.pg, pd$.prof), , drop = FALSE]
      plog <- isTRUE(o$profile_log) && all(pd$.prof > 0)
      p <- p + ggplot2::geom_path(data = pd, ggplot2::aes(X, Y, group = .pg, colour = .prof),
                                  linewidth = o$profile_lw %||% 1.1, lineend = "round", linejoin = "round")
      if (!shared) p <- p + .cont_scale("colour", o$profile_label %||% "order", plog) +
        ggplot2::guides(colour = ggplot2::guide_colourbar(order = 3))
    }
    if (fill_num && !merged) {
      p <- p +
        ggplot2::geom_point(data = u, ggplot2::aes(X, Y, fill = .fill, shape = group),
                            colour = "black", size = o$point_size, alpha = o$alpha, stroke = 0.7) +
        .cont_scale(if (shared) c("colour", "fill") else "fill", if (is.null(o$fill_label)) "value" else o$fill_label,
                    flog, limits = if (shared) range(c(u$.fill, u$.prof), na.rm = TRUE) else NULL) +
        ggplot2::scale_shape_manual(values = shps, name = NULL, drop = TRUE) +
        ggplot2::guides(shape = ggplot2::guide_legend(override.aes = list(fill = "grey75"), order = 1),
                        fill = ggplot2::guide_colourbar(order = 2))
      if (shared) p <- p + ggplot2::guides(colour = "none")
    } else {
      p <- p +
        ggplot2::geom_point(data = u, ggplot2::aes(X, Y, fill = group, shape = group),
                            colour = "black", size = o$point_size, alpha = o$alpha, stroke = 0.7) +
        ggplot2::scale_fill_manual(values = cols, name = leg_name, drop = TRUE) +
        ggplot2::scale_shape_manual(values = shps, name = leg_name, drop = TRUE) +
        ggplot2::guides(fill = ggplot2::guide_legend(order = 1), shape = ggplot2::guide_legend(order = 1))
    }
  }

  # the authigenic array is drawn last, on top of everything else
  if (o$authigenic && have_aut) {
    au <- data.frame(x = tr(arrays$authigenic[[ac[1]]]), y = tr(arrays$authigenic[[ac[2]]]))
    p <- p + ggplot2::geom_path(data = au, ggplot2::aes(x, y), colour = "black", linewidth = 1.3,
                                linetype = "dashed")
  }
  lims <- plot_limits(ref, arrays, user, o$space, o$window,
                      ext = if (o$fields && length(ext$x)) ext else NULL, log = lg)
  full_lims <- lims
  if (!is.null(o$zoom)) lims <- o$zoom                # rectangle zoom (data units)
  xl <- tr(lims$xlim); yl <- tr(lims$ylim)
  p <- p +
    ggplot2::coord_cartesian(xlim = xl, ylim = yl, expand = FALSE) +
    ggplot2::labs(x = if (lam) expression(-lambda[1]) else "HREE/LREE",
                  y = if (lam) expression(-lambda[2]) else "MREE/MREE*") +
    ggplot2::theme_classic(base_size = o$base_size) +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
                   axis.line = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(colour = "black"),
                   legend.position = "inside", legend.position.inside = c(0.995, 0.995),
                   legend.justification = c(1, 1),
                   legend.background = ggplot2::element_rect(fill = "white", colour = "black", linewidth = 0.4),
                   legend.key.size = grid::unit(1.1, "lines"))
  if (!isTRUE(o$legend)) p <- p + ggplot2::theme(legend.position = "none")
  if (lg) {
    bx <- .log_breaks(lims$xlim, c(0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20))
    by <- .log_breaks(lims$ylim, c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.2, 1.4, 1.6, 1.8, 2, 2.5, 3, 4))
    p <- p + ggplot2::scale_x_continuous(breaks = log10(bx), labels = bx) +
      ggplot2::scale_y_continuous(breaks = log10(by), labels = by)
  } else {
    p <- p + ggplot2::scale_x_continuous(breaks = function(l) pretty(l, 7))
  }
  attr(p, "limits") <- lims            # (data units) lets the app count samples that lie off-scale
  attr(p, "full_limits") <- full_lims
  if (!is.null(o$selected)) p <- martin_view(p, user, list(selected = o$selected, space = o$space, log = lg, point_size = o$point_size, base_size = o$base_size))
  p
}

#' Add the view to a finished cross-plot: zoom (list(xlim, ylim), data units) and the highlighted sample
#' (ring and name). Kept apart from plot_martin() so that the app does not recompute the fields on a click.
#' @param o list: space, log, zoom, selected (row number), point_size, base_size
martin_view <- function(p, user, o) {
  lims <- attr(p, "limits"); full <- attr(p, "full_limits")
  lam <- identical(o$space, "lambda"); lg <- isTRUE(o$log) && !lam
  tr <- if (lg) log10 else identity; uc <- .space_cols(o$space)
  if (!is.null(o$zoom)) {
    lims <- o$zoom
    p <- suppressMessages(p + ggplot2::coord_cartesian(xlim = tr(lims$xlim), ylim = tr(lims$ylim), expand = FALSE))
  }
  if (!is.null(o$selected) && !is.null(user) && "row" %in% names(user)) {
    sl <- user[user$row %in% o$selected & is.finite(user[[uc[1]]]) & is.finite(user[[uc[2]]]), , drop = FALSE]
    if (nrow(sl)) {
      sl$X <- tr(sl[[uc[1]]]); sl$Y <- tr(sl[[uc[2]]])
      ps <- o$point_size %||% 3.2; bs <- o$base_size %||% 14
      p <- p +
        ggplot2::geom_point(data = sl, ggplot2::aes(X, Y), shape = 21, fill = NA, colour = "white",
                            size = ps + 3.2, stroke = 2.6, inherit.aes = FALSE) +
        ggplot2::geom_point(data = sl, ggplot2::aes(X, Y), shape = 21, fill = NA, colour = HIGHLIGHT_COLOUR,
                            size = ps + 3.2, stroke = 1.4, inherit.aes = FALSE) +
        ggplot2::geom_label(data = sl, ggplot2::aes(X, Y, label = sample), vjust = -1.1, size = bs * 0.25,
                            fill = "white", alpha = 0.9, label.padding = grid::unit(0.12, "lines"), linewidth = 0.25,
                            inherit.aes = FALSE)
    }
  }
  attr(p, "limits") <- lims; attr(p, "full_limits") <- full
  p
}
