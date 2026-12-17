#' Plot a network with overlapping communities
#'
#' @description
#' Plots a partial correlation network with the nodes coloured by their
#' community assignment, in which overlapping nodes are divided into equal
#' slices, one for each of their communities.
#'
#' @details
#' Non-overlapping nodes are coloured by their community and nodes in no
#' community are white. Edge width increases with the absolute partial
#' correlation; positive edges are blue and negative edges are red by default.
#' Node labels are reduced only when they do not fit inside the node. The plot is a
#' \pkg{ggplot2} object, which can be modified with \pkg{ggplot2} functions
#' (for example, \code{+ ggplot2::theme(legend.position = "right")} adds a
#' legend).
#'
#' @param W Matrix. Partial correlation network, with the item names as row
#'   and column names
#' @param communities List. Community assignment, with one character vector of
#'   item names per community (for example, \code{communities} returned by
#'   \code{\link{WOS}} or \code{\link{WalkOv}})
#' @param layout Matrix. Node coordinates, with two columns and one row per
#'   node in the order of \code{rownames(W)}. Defaults to the qgraph spring
#'   layout (or the igraph Fruchterman-Reingold layout if qgraph is not
#'   installed)
#' @param labels Character. Node labels. Defaults to \code{rownames(W)}
#' @param colors Character. One colour per community. Defaults to the
#'   colour-blind safe Okabe-Ito palette (as in qgraph's \code{"colorblind"}
#'   palette) for up to seven communities, and evenly spaced HCL hues otherwise
#' @param node.size Numeric (length = 1). Node radius as a proportion of the
#'   plot width. Defaults to a size based on the number of nodes
#' @param label.cex Numeric (length = 1). Size of the node labels. Defaults to
#'   \code{1}
#' @param edge.width Numeric (length = 1). Width of the strongest edge.
#'   Defaults to \code{5}
#' @param positive,negative Character (length = 1). Colours of the positive and
#'   negative edges. Default to \code{"#2E6FAD"} (blue) and \code{"#C0392B"}
#'   (red)
#' @param fade Boolean (length = 1). Whether weaker edges are more transparent.
#'   Defaults to \code{TRUE}
#' @param edge.labels Boolean (length = 1). Whether to show the edge weights
#'   (partial correlations) on the edges. Defaults to \code{FALSE}
#' @param edge.label.cex Numeric (length = 1). Size of the edge labels.
#'   Defaults to \code{0.7}
#' @param separator Boolean (length = 1). Whether to draw dark lines
#'   separating the slices of overlapping nodes, with node borders of the same
#'   width. Defaults to \code{FALSE}
#' @param main Character (length = 1). Plot title. Defaults to \code{NULL}
#'   (no title)
#'
#' @return Returns a \pkg{ggplot2} object. Its \code{data} contains the node
#'   coordinates (\code{x}, \code{y}), which can be passed to \code{layout} to
#'   plot another community assignment of the same network
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @examples
#' # Simulate data from a two-factor model (V4 overlapping)
#' Lambda <- cbind(F1 = c(.6, .6, .6, .6, 0, 0, 0, 0),
#'                 F2 = c(0, 0, 0, .5, .6, .6, .6, .6))
#' R <- Lambda %*% t(Lambda); diag(R) <- 1
#' set.seed(1)
#' X <- matrix(rnorm(500 * 8), 500) %*% chol(R)
#' colnames(X) <- paste0("V", 1:8)
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot with edge weights
#' plotOverlap(fit$network, fit$communities, edge.labels = TRUE)
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Load data
#' X <- lavaan::HolzingerSwineford1939[, paste0("x", 1:9)]
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot the WOS community assignment
#' p <- plotOverlap(fit$network, fit$communities)
#' p
#'
#' # Plot the Walktrap community assignment with the same layout
#' plotOverlap(fit$network, fit$walktrap, layout = p$data[, c("x", "y")])
#'
#' @examplesIf requireNamespace("psychTools", quietly = TRUE)
#' # Load data (mood adjectives)
#' items <- c("active", "alert", "aroused", "energetic", "wakeful", "vigorous",
#'            "sleepy", "tired", "drowsy", "idle", "anxious", "jittery",
#'            "nervous", "tense", "fearful", "calm", "relaxed", "at.ease",
#'            "quiet", "still", "happy", "content", "sad", "blue")
#' X <- psychTools::msq[, items]
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot the WOS community assignment
#' plotOverlap(fit$network, fit$communities)
#' @export
plotOverlap <- function(W, communities, layout = NULL, labels = rownames(W), colors = NULL,
                        node.size = NULL, label.cex = 1, edge.width = 5,
                        positive = "#2E6FAD", negative = "#C0392B", fade = TRUE,
                        edge.labels = FALSE, edge.label.cex = 0.7, separator = FALSE,
                        main = NULL) {
  for (arg in c("fade", "edge.labels", "separator")) {
    value <- get(arg)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(arg, " must be TRUE or FALSE.")
    }
  }
  W <- as.matrix(W)
  if (!is.numeric(W) || nrow(W) != ncol(W) || is.null(rownames(W))) {
    stop("W must be a square, named numeric matrix.")
  }
  nodes <- rownames(W)
  p <- length(nodes)
  diag(W) <- 0
  if (!is.list(communities) || !all(unlist(communities) %in% nodes)) {
    stop("communities must be a list of node names from rownames(W).")
  }
  K <- length(communities)
  community_names <- if (is.null(names(communities))) as.character(seq_len(K)) else names(communities)
  if (is.null(colors)) colors <- community_colors(K)
  if (length(colors) < K) stop("Supply at least one colour per community.")
  colors <- stats::setNames(colors[seq_len(K)], community_names)
  if (is.null(layout)) layout <- network_layout(W)
  layout <- as.matrix(layout)
  if (nrow(layout) != p || ncol(layout) != 2L) stop("layout must have one row per node and two columns.")
  if (is.null(node.size)) node.size <- min(.075, .32 / sqrt(p))
  radius <- node.size

  # Scale the layout to the unit square.
  span <- apply(layout, 2, function(x) diff(range(x)))
  span[span == 0] <- 1
  xy <- sweep(sweep(layout, 2, apply(layout, 2, min)), 2, span, "/")
  spaced <- separate_nodes(xy, radius)
  xy <- spaced$xy
  radius <- spaced$radius
  rownames(xy) <- nodes
  node_data <- data.frame(node = nodes, x = xy[, 1], y = xy[, 2], label = labels)

  # Edges: weakest first so that strong edges are drawn on top.
  pairs <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  edge_data <- NULL
  if (nrow(pairs)) {
    weight <- W[pairs]
    strength <- abs(weight) / max(abs(weight))
    o <- order(strength)
    pairs <- pairs[o, , drop = FALSE]
    weight <- weight[o]
    strength <- strength[o]
    alpha <- if (fade) pmax(.15, strength) else rep(1, length(strength))
    colour <- grDevices::adjustcolor(ifelse(weight > 0, positive, negative))
    colour <- vapply(seq_along(colour), function(e) grDevices::adjustcolor(colour[e], alpha.f = alpha[e]), "")
    edge_data <- data.frame(
      x = xy[pairs[, 1], 1], y = xy[pairs[, 1], 2],
      xend = xy[pairs[, 2], 1], yend = xy[pairs[, 2], 2],
      weight = weight, colour = colour,
      linewidth = pmax(.7, edge.width * strength) / 1.9,
      label = sub("^(-?)0[.]", "\\1.", formatC(weight, format = "f", digits = 2))
    )
  }

  # Nodes: circles for one community, equal slices for several (starting at
  # the top and going clockwise, so two communities give left and right halves).
  membership <- vapply(communities, function(g) nodes %in% g, logical(p))
  if (!is.matrix(membership)) membership <- matrix(membership, nrow = p)
  theta <- seq(0, 2 * pi, length.out = 121)
  slices <- list()
  lines <- list()
  empty <- list()
  for (i in seq_len(p)) {
    groups <- which(membership[i, ])
    x <- unname(xy[i, 1])
    y <- unname(xy[i, 2])
    if (!length(groups)) {
      empty[[i]] <- data.frame(id = i, x = x + radius * cos(theta), y = y + radius * sin(theta))
    } else if (length(groups) == 1L) {
      slices[[length(slices) + 1L]] <- data.frame(
        id = paste(i, 1), community = community_names[groups],
        x = x + radius * cos(theta), y = y + radius * sin(theta))
    } else {
      cuts <- pi / 2 - 2 * pi * (0:length(groups)) / length(groups)
      for (s in seq_along(groups)) {
        a <- seq(cuts[s], cuts[s + 1], length.out = 61)
        slices[[length(slices) + 1L]] <- data.frame(
          id = paste(i, s), community = community_names[groups[s]],
          x = c(x, x + radius * cos(a)), y = c(y, y + radius * sin(a)))
      }
      lines[[i]] <- data.frame(x = x, y = y, xend = x + radius * cos(cuts[-1L]),
                               yend = y + radius * sin(cuts[-1L]))
    }
  }
  slice_data <- do.call(rbind, slices)
  if (!is.null(slice_data)) slice_data$community <- factor(slice_data$community, community_names)
  outline <- do.call(rbind, lapply(seq_len(p), function(i) {
    data.frame(id = i, x = xy[i, 1] + radius * cos(theta), y = xy[i, 2] + radius * sin(theta))
  }))

  # Labels are sized when the plot is drawn, so that each label is drawn at
  # label.cex and reduced only if it is wider than 85% of the node.
  span <- 1 + 2 * radius
  label_grob <- grid::gTree(
    labels = as.character(labels), x = (xy[, 1] + radius) / span,
    y = (xy[, 2] + radius) / span, diameter = 2 * radius / span,
    fontsize = 11 * label.cex, cl = "overlap_labels")

  plot <- ggplot2::ggplot(node_data, ggplot2::aes(x = .data$x, y = .data$y))
  if (!is.null(edge_data)) {
    plot <- plot + ggplot2::geom_segment(
      data = edge_data,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                   colour = .data$colour, linewidth = .data$linewidth),
      lineend = "butt") +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_linewidth_identity()
    if (edge.labels) {
      plot <- plot + ggplot2::geom_label(
        data = edge_data,
        ggplot2::aes(x = (.data$x + .data$xend) / 2, y = (.data$y + .data$yend) / 2,
                     label = .data$label),
        size = 3.88 * edge.label.cex, fill = "white", linewidth = 0,
        label.padding = ggplot2::unit(.1, "lines"))
    }
  }
  if (length(empty)) {
    plot <- plot + ggplot2::geom_polygon(data = do.call(rbind, empty),
                                         ggplot2::aes(group = .data$id), fill = "white")
  }
  if (!is.null(slice_data)) {
    plot <- plot +
      ggplot2::geom_polygon(data = slice_data,
                            ggplot2::aes(group = .data$id, fill = .data$community)) +
      ggplot2::scale_fill_manual(values = colors, name = "Community", drop = FALSE)
  }
  if (separator && length(lines)) {
    plot <- plot + ggplot2::geom_segment(
      data = do.call(rbind, lines),
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      colour = "black", linewidth = .5)
  }
  plot +
    ggplot2::geom_path(data = outline, ggplot2::aes(group = .data$id), colour = "black",
                       linewidth = if (separator) .5 else .3) +
    ggplot2::annotation_custom(label_grob, xmin = -radius, xmax = 1 + radius,
                               ymin = -radius, ymax = 1 + radius) +
    ggplot2::coord_equal(xlim = c(-radius, 1 + radius), ylim = c(-radius, 1 + radius),
                         expand = FALSE) +
    ggplot2::labs(title = main) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5), legend.position = "none",
                   plot.margin = ggplot2::margin(5, 5, 5, 5))
}

# Pushes apart nodes closer than 2.2 radii (a small gap between nodes), keeping
# the layout in the unit square; nodes that are not too close do not move. If
# the nodes cannot be separated, the radius is reduced instead.
separate_nodes <- function(xy, radius, gap = 2.2, iterations = 500L) {
  p <- nrow(xy)
  if (p < 2L) return(list(xy = xy, radius = radius))
  target <- gap * radius
  for (iteration in seq_len(iterations)) {
    dx <- outer(xy[, 1], xy[, 1], "-")
    dy <- outer(xy[, 2], xy[, 2], "-")
    d <- sqrt(dx^2 + dy^2)
    diag(d) <- Inf
    if (min(d) >= target * .999) break
    # Coincident nodes are separated along a fixed direction.
    same <- d < 1e-9
    dx[same] <- outer(seq_len(p), seq_len(p), "-")[same]
    dy[same] <- 0
    d[same] <- abs(dx[same])
    push <- (target - d) / 2
    push[push < 0] <- 0
    xy[, 1] <- xy[, 1] + rowSums(push * dx / d)
    xy[, 2] <- xy[, 2] + rowSums(push * dy / d)
    span <- apply(xy, 2, function(x) diff(range(x)))
    span[span == 0] <- 1
    xy <- sweep(sweep(xy, 2, apply(xy, 2, min)), 2, span, "/")
  }
  d <- as.matrix(stats::dist(xy))
  diag(d) <- Inf
  list(xy = xy, radius = min(radius, min(d) / gap))
}

# Draws the node labels, reducing each label that is wider than 85% of the
# node diameter (measured on the device when the plot is drawn).
#' @exportS3Method grid::makeContent
makeContent.overlap_labels <- function(x) {
  diameter <- grid::convertWidth(grid::unit(x$diameter, "npc"), "mm", valueOnly = TRUE)
  width <- vapply(x$labels, function(label) {
    grid::convertWidth(grid::stringWidth(label), "mm", valueOnly = TRUE)
  }, numeric(1), USE.NAMES = FALSE)
  width <- width * x$fontsize / grid::get.gpar("fontsize")$fontsize
  size <- x$fontsize * pmin(1, .85 * diameter / pmax(width, 1e-8))
  grid::setChildren(x, grid::gList(grid::textGrob(
    x$labels, x = grid::unit(x$x, "npc"), y = grid::unit(x$y, "npc"),
    gp = grid::gpar(fontsize = size))))
}

# Colour-blind safe Okabe-Ito colours (qgraph's "colorblind" palette) for up to
# seven communities; evenly spaced HCL hues for more.
community_colors <- function(K) {
  if (K < 1L) return(character())
  okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#CC79A7", "#D55E00", "#0072B2")
  if (K <= length(okabe_ito)) return(okabe_ito[seq_len(K)])
  grDevices::hcl(h = seq(0, 360 * (K - 1) / K, length.out = K), c = 80, l = 60)
}

network_layout <- function(W) {
  if (requireNamespace("qgraph", quietly = TRUE)) {
    return(qgraph::qgraph(W, layout = "spring", DoNotPlot = TRUE)$layout)
  }
  A <- abs(W)
  g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected", weighted = TRUE, diag = FALSE)
  igraph::layout_with_fr(g, weights = igraph::E(g)$weight)
}
