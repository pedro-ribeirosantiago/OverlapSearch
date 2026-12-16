# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Figure1.R")
  hit <- paths[basename(paths) == "Figure1.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "Figure1.png")
message("Rendering ",target)
###############################################################
### FIGURE 1: a factor cross-loading and the network edge   ###
###   Row 1: F1-F2 correlation .80, X3 cross-loading .05    ###
###   Row 2: F1-F2 correlation .55, X5 cross-loads on F1;   ###
###          X3 cross-loading where its network loading = 0 ###
### Columns: factor model | partial-correlation network |   ###
###          edge X3-X4 as X3's cross-loading on F2 grows   ###
###############################################################

if (!requireNamespace("qgraph", quietly = TRUE)) {
  stop("Install qgraph with install.packages('qgraph') before running this script.")
}
if (!requireNamespace("EGAnet", quietly = TRUE)) {
  stop("Install EGAnet with install.packages('EGAnet') before running this script.")
}

###############################################################
### Model                                                    ###
###############################################################

loadings_at <- function(cross_loading, x5_cross_loading = 0) {
  rbind(X1 = c(0.84, 0, 0), X2 = c(0.84, 0, 0),
        X3 = c(0.84, cross_loading, 0), X4 = c(0, 0.60, 0),
        X5 = c(x5_cross_loading, 0.60, 0), X6 = c(0, 0.60, 0),
        X7 = c(0, 0, 0.94), X8 = c(0, 0, 0.94), X9 = c(0, 0, 0.94))
}

covariance_at <- function(cross_loading, Phi, x5_cross_loading = 0) {
  # Fix residual variances using the model with X3's cross-loading set to zero.
  baseline <- loadings_at(0, x5_cross_loading)
  residual_covariance <- diag(1 - diag(baseline %*% Phi %*% t(baseline)))
  loadings <- loadings_at(cross_loading, x5_cross_loading)
  loadings %*% Phi %*% t(loadings) + residual_covariance
}

network_at <- function(cross_loading, Phi, x5_cross_loading = 0) {
  partial <- -cov2cor(solve(covariance_at(cross_loading, Phi, x5_cross_loading)))
  diag(partial) <- 0
  partial
}

primary_community <- c(X1 = 1L, X2 = 1L, X3 = 1L,
                       X4 = 2L, X5 = 2L, X6 = 2L,
                       X7 = 3L, X8 = 3L, X9 = 3L)

network_cross_loading <- function(W) {
  loadings <- suppressMessages(EGAnet::net.loads(
    A = W, wc = primary_community, loading.method = "revised", ordered = "variable"
  ))
  loadings$std["X3", "2"]
}

###############################################################
### Style                                                    ###
###############################################################

ink <- "#243748"          # text
muted <- "#5B6E7E"        # paths, axes, guides
grid_col <- "#E6ECF1"
positive <- "#186B7B"     # positive edge / cross-loading
negative <- "#B1472D"     # negative edge
community_colors <- c("#CFE3F7", "#F5DFAB", "#CEE7D7")
community_borders <- c("#4F7FAF", "#B88A2A", "#4E8F68")
dash_style <- 2
dash_width <- 1.2

# Same node positions in both rows: F1 items left, F2 items right, F3 items
# on top, with X3 and X4 facing each other so the focal edge is easy to see.
network_layout <- rbind(
  X1 = c(-1.30, 0.05), X2 = c(-1.00, -0.85), X3 = c(-0.55, -0.30),
  X4 = c(0.55, -0.30), X5 = c(1.00, -0.85), X6 = c(1.30, 0.05),
  X7 = c(-0.62, 0.95), X8 = c(0, 1.30), X9 = c(0.62, 0.95))

# White box behind a label so that lines do not run through it.
boxed_text <- function(x, y, labels, cex, col, pad = 0.35, font = 1) {
  w <- strwidth(labels, cex = cex, font = font) / 2 + pad * strwidth("0", cex = cex)
  h <- strheight(labels, cex = cex, font = font) / 2 + pad * strheight("0", cex = cex)
  rect(x - w, y - h, x + w, y + h, col = "white", border = NA)
  text(x, y, labels, cex = cex, col = col, font = font)
}

# Letter in the top-left corner of the current panel (figure region).
panel_letter <- function(letter) {
  text(grconvertX(0.03, "nfc", "user"), grconvertY(0.97, "nfc", "user"), letter,
       font = 2, cex = 1.1, col = ink, adj = c(0, 1), xpd = NA)
}

###############################################################
### Panels                                                   ###
###############################################################

factor_plot <- function(Phi, Lambda) {
  item_x <- seq(0.5, by = 1, length.out = nrow(Lambda))
  factor_x <- item_x[c(2, 5, 8)]
  factor_y <- 2.75
  factor_radius <- 0.52
  item_top <- 0.72
  arc_base <- factor_y + factor_radius
  start_y <- factor_y - factor_radius
  plot.new()
  plot.window(xlim = c(0, 9), ylim = c(0, 4.6), asp = 1)

  # Factor correlations: dashed two-headed arcs, value on a white box.
  t <- seq(0, 1, length.out = 61)
  for (k in 1:2) for (l in (k + 1):3) {
    arc_x <- factor_x[k] + (factor_x[l] - factor_x[k]) * t
    peak <- if (l - k == 2) 1.25 else 0.50
    arc_y <- arc_base + 4 * peak * t * (1 - t)
    lines(arc_x, arc_y, lty = dash_style, lwd = 1, col = muted)
    arrows(arc_x[4], arc_y[4], arc_x[1], arc_y[1], length = 0.04, col = muted)
    arrows(arc_x[58], arc_y[58], arc_x[61], arc_y[61], length = 0.04, col = muted)
    boxed_text(mean(factor_x[c(k, l)]), arc_base + peak, sub("^0", "", sprintf("%.2f", Phi[k, l])),
               cex = 0.8, col = ink)
  }

  # Loadings: primary paths in grey, cross-loadings in colour and thicker.
  paths <- which(Lambda != 0, arr.ind = TRUE)
  from_x <- factor_x[paths[, "col"]]
  to_x <- item_x[paths[, "row"]]
  cross <- paths[, "col"] != primary_community[rownames(Lambda)[paths[, "row"]]]
  path_color <- ifelse(cross, positive, muted)
  arrows(from_x, start_y, to_x, item_top + 0.02, length = 0.045, col = path_color,
         lwd = ifelse(cross, 2, 1))

  # Labels are staggered: centre paths higher, side paths lower, cross-loadings
  # near their factor, so that neighbouring numbers do not touch.
  fraction <- ifelse(cross, 0.30, ifelse(from_x == to_x, 0.38, 0.66))
  label_x <- from_x + fraction * (to_x - from_x)
  label_y <- start_y + fraction * (item_top - start_y)
  labels <- sub("^0", "", sprintf("%.2f", Lambda[paths]))
  boxed_text(label_x, label_y, labels, cex = 0.8, col = path_color, pad = 0.15,
             font = ifelse(cross, 2, 1))

  symbols(factor_x, rep(factor_y, 3), circles = rep(factor_radius, 3), inches = FALSE,
          add = TRUE, fg = community_borders, bg = community_colors, lwd = 1.3)
  text(factor_x, rep(factor_y, 3), paste0("F", 1:3), col = ink, font = 2, cex = 1.2)
  rect(item_x - 0.45, 0.10, item_x + 0.45, item_top, col = "white",
       border = community_borders[primary_community], lwd = 1)
  text(item_x, (0.10 + item_top) / 2, rownames(Lambda), col = ink, cex = 0.95)
}

network_plot <- function(W) {
  graph <- qgraph::qgraph(
    W, layout = network_layout[rownames(W), ], labels = rownames(W), DoNotPlot = TRUE,
    color = community_colors[primary_community[rownames(W)]],
    border.color = community_borders[primary_community[rownames(W)]], border.width = 1.6,
    label.color = ink, label.cex = 1.4, label.scale.equal = TRUE,
    vsize = 20, minimum = 0, cut = 0, fade = FALSE, esize = 9, legend = FALSE,
    mar = c(4, 4, 4, 4)
  )
  edges <- graph$Edgelist
  focal <- (edges$from == 3 & edges$to == 4) | (edges$from == 4 & edges$to == 3)
  stopifnot(sum(focal) == 1L)
  # Other edges in lighter tones than the X3-X4 edge.
  colors <- ifelse(edges$weight < 0, "#D08C7A", "#5F929A")
  colors[focal] <- if (W["X3", "X4"] < 0) negative else positive
  graph$graphAttributes$Edges$color <- colors
  graph$graphAttributes$Edges$width[focal] <- 3.2
  plot(graph)
  # The X3-X4 value is drawn at the exact midpoint between the two nodes
  # (qgraph's own edge labels sit off-centre on short edges).
  xy <- graph$layout[match(c("X3", "X4"), rownames(W)), ]
  label <- sub("^(-?)0", "\\1", sprintf("%.3f", W["X3", "X4"]))
  boxed_text(mean(xy[, 1]), mean(xy[, 2]), label, cex = 1.05, col = colors[focal], pad = 0.2, font = 2)
}

# Third column, as in the original version of this figure.
edge_plot <- function(Phi, x5_cross_loading, shown_loading, max_loading) {
  make_network <- function(loading) network_at(loading, Phi, x5_cross_loading)
  edge <- function(loading) make_network(loading)["X3", "X4"]
  network_loading <- function(loading) network_cross_loading(make_network(loading))
  W <- make_network(shown_loading)
  network_value <- W["X3", "X4"]
  network_color <- if (network_value < 0) negative else positive
  guide_color <- "#475B6C"

  zero_crossing <- edge(0) < 0 && edge(max_loading) > 0
  if (zero_crossing) {
    feature_x <- uniroot(edge, c(0, max_loading), tol = 1e-12)$root
    feature_y <- 0
    x_ticks <- c(0, shown_loading, 0.12, 0.17, max_loading)
    y_ticks <- seq(-0.02, 0.04, by = 0.02)
    y_limits <- c(-0.025, 0.052)
  } else {
    feature_x <- feature_y <- numeric(0)
    x_ticks <- c(0, 0.02, 0.05, 0.08, 0.10, 0.12)
    y_ticks <- seq(0.04, 0.08, by = 0.01)
    y_limits <- c(0.038, 0.082)
  }
  loading_grid <- sort(c(seq(0, max_loading, length.out = 331), feature_x))
  edge_grid <- vapply(loading_grid, edge, numeric(1))
  # F2 has unit variance, so full standardisation divides by X3's total SD.
  standardise_loading <- function(loadings) {
    vapply(loadings, function(loading) {
      loading / sqrt(covariance_at(loading, Phi, x5_cross_loading)["X3", "X3"])
    }, numeric(1))
  }
  standardised_grid <- standardise_loading(loading_grid)
  x_limits <- c(0, 1.04 * max(standardised_grid))
  guide_loadings <- c(shown_loading, feature_x)
  guide_x <- standardise_loading(guide_loadings)
  x_axis_loadings <- sort(unique(c(x_ticks, guide_loadings)))

  par(mar = c(5.55, 5.25, 4.1, 0.85), col.axis = "#475B6C", col.lab = ink)
  plot(standardised_grid, edge_grid, type = "n", xaxs = "i", yaxs = "i", axes = FALSE,
       xlim = x_limits, ylim = y_limits, xlab = "", ylab = "")
  # Both axis titles share one size, 90% of the column heading. mtext() sizes
  # are absolute, so the heading size (1.2 x the panel's cex) is used directly.
  axis_title_cex <- 0.9 * 1.2 * par("cex")
  mtext("X3 factor cross-loading on F2", side = 1, line = 2.2, cex = axis_title_cex, col = ink)
  guide_y <- c(network_value, feature_y)
  nearby_grid <- outer(y_ticks, guide_y, function(tick, guide) {
    abs(tick - guide) < 0.04 * diff(y_limits)
  })
  abline(h = y_ticks[rowSums(nearby_grid) == 0], col = "#E4EBF0")
  # Draw each guide from its marker down or left, just past the corresponding axis.
  segments(guide_x, guide_y, guide_x, y_limits[1] - 0.012 * diff(y_limits),
           col = guide_color, lty = dash_style, lwd = dash_width, xpd = TRUE)
  segments(guide_x, guide_y, x_limits[1] - 0.012 * diff(x_limits), guide_y,
           col = guide_color, lty = dash_style, lwd = dash_width, xpd = TRUE)
  regular_x_ticks <- standardise_loading(setdiff(x_axis_loadings, guide_loadings))
  tick_cex <- 0.85
  axis(1, at = standardise_loading(range(x_axis_loadings)), labels = FALSE,
       lwd.ticks = 0, col = "#9EADBA")
  axis(1, at = regular_x_ticks, labels = sprintf("%.2f", regular_x_ticks),
       cex.axis = tick_cex, gap.axis = 0.25, lwd = 0, lwd.ticks = 1, col.ticks = "#9EADBA")
  axis(1, at = guide_x, labels = sprintf("%.2f", guide_x), cex.axis = tick_cex,
       gap.axis = 0.25, lwd = 0, lwd.ticks = 1, col.ticks = guide_color, col.axis = guide_color)

  # Pair each top tick with the network from the same model as the bottom tick.
  network_ticks <- vapply(x_axis_loadings, network_loading, numeric(1))
  network_ticks[abs(network_ticks) < 0.005] <- 0
  network_axis_color <- "#714692"
  axis(3, at = standardise_loading(x_axis_loadings), labels = sprintf("%.2f", network_ticks),
       cex.axis = tick_cex, gap.axis = 0.25, col = network_axis_color, col.axis = network_axis_color)
  mtext("X3 network cross-loading on F2", side = 3, line = 1.95, cex = axis_title_cex,
        col = network_axis_color)

  # Leave room for the y-axis value of the highlighted network edge.
  y_ticks <- y_ticks[abs(y_ticks - network_value) > 0.085 * diff(y_limits)]
  axis(2, at = y_ticks, labels = sprintf("%.3f", y_ticks),
       las = 1, cex.axis = tick_cex, col = "#9EADBA")
  axis(2, at = network_value, labels = sprintf("%.3f", network_value), las = 1,
       cex.axis = tick_cex, col = guide_color, col.axis = guide_color)
  mtext(expression(italic("w")[X[3] * X[4]]), side = 2, line = 3.5,
        cex = 1.25, family = "serif", col = ink)

  if (zero_crossing) {
    before <- loading_grid <= feature_x
    after <- loading_grid >= feature_x
    lines(standardised_grid[before], edge_grid[before], col = negative, lwd = 2.7)
    lines(standardised_grid[after], edge_grid[after], col = positive, lwd = 2.7)
  } else {
    lines(standardised_grid, edge_grid, col = network_color, lwd = 2.7)
  }
  endpoints <- c(1, length(edge_grid))
  end_values <- edge_grid[endpoints]
  points(standardised_grid[endpoints], end_values, pch = 19,
         col = ifelse(end_values < 0, negative, positive), cex = 1.1, xpd = TRUE)
  points(guide_x, guide_y, pch = 21,
         bg = "white", col = guide_color, cex = 1.1, lwd = 1.5)
  if (zero_crossing) {
    text(guide_x[1] - 0.012 * diff(x_limits), mean(guide_y),
         "Network", adj = c(1, 0.5), cex = 0.84, col = guide_color)
  } else {
    text(guide_x[1] - 0.012 * diff(x_limits), network_value + 0.07 * diff(y_limits),
         "Network", adj = c(1, 0.5), cex = 0.84, col = guide_color)
  }
}

draw_row <- function(factor_correlation, max_loading, shown_loading = NULL, x5_cross_loading = 0,
                     letters) {
  Phi <- matrix(c(1.00, factor_correlation, 0.80,
                  factor_correlation, 1.00, 0.80,
                  0.80, 0.80, 1.00), nrow = 3, byrow = TRUE)
  if (is.null(shown_loading)) {
    shown_loading <- uniroot(function(l) network_cross_loading(network_at(l, Phi, x5_cross_loading)),
                             c(0, max_loading), tol = 1e-12)$root
  }
  par(mar = c(0.6, 0.4, 1.2, 0.4))
  factor_plot(Phi, loadings_at(shown_loading, x5_cross_loading))
  panel_letter(letters[1])
  par(mar = c(0, 0, 0, 0))
  network_plot(network_at(shown_loading, Phi, x5_cross_loading))
  panel_letter(letters[2])
  edge_plot(Phi, x5_cross_loading, shown_loading, max_loading)
  panel_letter(letters[3])
}

draw_figure <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit({ layout(1); par(old_par) })
  # Row 0: column headings. Rows 1-2: the two models.
  layout(rbind(c(1, 2, 0, 3), c(4, 5, 0, 6), c(7, 8, 0, 9)),
         widths = c(1.25, 0.95, 0.10, 1.48), heights = c(0.08, 1, 1))
  par(oma = c(0.6, 0.3, 0.3, 0.3), family = "sans")
  headings <- c("Factor model", "Partial-correlation network",
                "Edge X3-X4 as X3's cross-loading increases")
  for (h in headings) {
    par(mar = c(0, 0, 0, 0)); plot.new()
    text(0.5, 0.45, h, font = 2, cex = 1.2, col = ink)
  }
  draw_row(factor_correlation = 0.80, shown_loading = 0.05, max_loading = 0.12, letters = c("A", "B", "C"))
  draw_row(factor_correlation = 0.55, max_loading = 0.22, x5_cross_loading = 0.12, letters = c("D", "E", "F"))
}

if (interactive()) draw_figure()

png(target, width = 183, height = 125, units = "mm", res = 600, pointsize = 9,
    bg = "white", type = "cairo")
tryCatch(draw_figure(), finally = invisible(dev.off()))
