#' Plot a network with (overlapping) communities
#'
#' Draws a partial-correlation network with nodes coloured by community.
#' A node in one community is a filled circle in that community's colour. A
#' node in two or more communities is split into equal slices, one per
#' community. Nodes in no community are white. Edge width (and, with
#' \code{fade = TRUE}, opacity) grows with the absolute partial correlation;
#' positive edges are blue and negative edges red by default. Each label is drawn at \code{label.cex}, shrunk only if it would
#' not fit inside its node.
#'
#' @param W Symmetric, named partial-correlation matrix (the diagonal is
#'   ignored).
#' @param communities List of character vectors of node names, for example the
#'   \code{communities} returned by \code{\link{WOS}} or \code{\link{WalkOv}}.
#'   Nodes may appear in several communities.
#' @param layout Two-column matrix of node coordinates in the order of
#'   \code{rownames(W)}. By default the qgraph spring layout (requires the
#'   qgraph package) or, without qgraph, the igraph Fruchterman-Reingold layout.
#'   Pass the same layout to compare covers of one network.
#' @param labels Node labels (default \code{rownames(W)}).
#' @param colors Community colours. By default evenly spaced HCL hues.
#' @param node.size Node radius as a fraction of the plot width (default
#'   depends on the number of nodes).
#' @param label.cex Label size before any shrinking to fit the node.
#' @param edge.width Width of the strongest edge.
#' @param positive,negative Colours of positive and negative edges.
#' @param fade If \code{TRUE} (default), weaker edges are drawn more
#'   transparent; if \code{FALSE}, all edges are opaque.
#' @param main Optional title.
#'
#' @return The layout, invisibly (scaled to the unit square, with rows named
#'   by node), so that edge labels or other annotations can be added.
#'
#' @examples
#' W <- matrix(0, 6, 6, dimnames = list(paste0("V", 1:6), paste0("V", 1:6)))
#' W[1, 2] <- W[2, 3] <- W[1, 3] <- .3
#' W[4, 5] <- W[5, 6] <- W[4, 6] <- .3
#' W[3, 4] <- .2
#' W <- W + t(W)
#' plotOverlap(W, list(c("V1", "V2", "V3", "V4"), c("V4", "V5", "V6")))
#'
#' \donttest{
#' # Big Five personality traits (psych::bfi, 25 items, N = 2,800)
#' if (requireNamespace("psych", quietly = TRUE)) {
#'   fit <- WOS(psych::bfi[, 1:25], plot = FALSE)
#'   plotOverlap(fit$network, fit$communities)
#' }
#'
#' # Attitudes toward a researcher (psychonetrics::Jonas, 10 yes/no items, N = 215)
#' if (requireNamespace("psychonetrics", quietly = TRUE)) {
#'   data("Jonas", package = "psychonetrics")
#'   X <- (Jonas[, 1:10] + 1) / 2   # recode -1/1 as 0/1
#'   fit <- WOS(X, plot = FALSE)
#'   plotOverlap(fit$network, fit$communities)
#' }
#'
#' # Star Wars fandom (psychonetrics::StarWars, items Q1-Q10, N = 271)
#' if (requireNamespace("psychonetrics", quietly = TRUE)) {
#'   data("StarWars", package = "psychonetrics")
#'   fit <- WOS(StarWars[, paste0("Q", 1:10)], plot = FALSE)
#'   plotOverlap(fit$network, fit$communities)
#' }
#' }
#' @export
plotOverlap <- function(W, communities, layout = NULL, labels = rownames(W), colors = NULL,
                      node.size = NULL, label.cex = 1, edge.width = 5,
                      positive = "#2E6FAD", negative = "#C0392B", fade = TRUE, main = NULL) {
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
  if (is.null(colors)) colors <- cover_colors(K)
  if (length(colors) < K) stop("Supply at least one colour per community.")
  if (is.null(layout)) layout <- cover_layout(W)
  layout <- as.matrix(layout)
  if (nrow(layout) != p || ncol(layout) != 2L) stop("layout must have one row per node and two columns.")
  if (is.null(node.size)) node.size <- min(.075, .32 / sqrt(p))

  # Scale the layout to the unit square, leaving room for the nodes.
  span <- apply(layout, 2, function(x) diff(range(x)))
  span[span == 0] <- 1
  xy <- sweep(sweep(layout, 2, apply(layout, 2, min)), 2, span, "/")
  rownames(xy) <- nodes
  radius <- node.size

  old <- graphics::par(mar = c(0, 0, if (is.null(main)) 0 else 2, 0))
  on.exit(graphics::par(old))
  graphics::plot.new()
  graphics::plot.window(xlim = c(-radius, 1 + radius), ylim = c(-radius, 1 + radius), asp = 1)
  if (!is.null(main)) graphics::title(main)

  # Edges: weakest first so that strong edges are drawn on top.
  edges <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  if (nrow(edges)) {
    strength <- abs(W[edges]) / max(abs(W[edges]))
    edges <- edges[order(strength), , drop = FALSE]
    strength <- sort(strength)
    sign <- W[edges] > 0
    alpha <- if (fade) pmax(.15, strength) else rep(1, length(strength))
    col <- ifelse(sign, positive, negative)
    col <- vapply(seq_along(col), function(e) grDevices::adjustcolor(col[e], alpha.f = alpha[e]), "")
    graphics::segments(xy[edges[, 1], 1], xy[edges[, 1], 2], xy[edges[, 2], 1], xy[edges[, 2], 2],
                       col = col, lwd = pmax(.7, edge.width * strength), lend = 1)
  }

  # Nodes: plain circles for one community, equal slices for several.
  membership <- vapply(communities, function(g) nodes %in% g, logical(p))
  if (!is.matrix(membership)) membership <- matrix(membership, nrow = p)
  theta <- seq(0, 2 * pi, length.out = 121)
  for (i in seq_len(p)) {
    groups <- which(membership[i, ])
    x <- xy[i, 1]
    y <- xy[i, 2]
    if (length(groups) <= 1L) {
      fill <- if (length(groups)) colors[groups] else "white"
      graphics::polygon(x + radius * cos(theta), y + radius * sin(theta), col = fill, border = NA)
    } else {
      # Slices start at the top and go clockwise, so two communities split the
      # node into left and right halves.
      cuts <- pi / 2 - 2 * pi * (0:length(groups)) / length(groups)
      for (s in seq_along(groups)) {
        a <- seq(cuts[s], cuts[s + 1], length.out = 61)
        graphics::polygon(c(x, x + radius * cos(a)), c(y, y + radius * sin(a)),
                          col = colors[groups[s]], border = NA)
      }
    }
    graphics::polygon(x + radius * cos(theta), y + radius * sin(theta), border = "black", lwd = 1)
  }

  # Labels at label.cex, shrunk only when wider than 85% of the node.
  for (i in seq_len(p)) {
    width <- graphics::strwidth(labels[i], cex = label.cex)
    cex <- if (width > 1.7 * radius) label.cex * 1.7 * radius / width else label.cex
    graphics::text(xy[i, 1], xy[i, 2], labels[i], cex = cex)
  }
  invisible(xy)
}

# Evenly spaced HCL hues, as in CliquePercolation::cpColoredGraph.
cover_colors <- function(K) {
  if (K < 1L) return(character())
  grDevices::hcl(h = seq(0, 360 * (K - 1) / K, length.out = K), c = 80, l = 60)
}

cover_layout <- function(W) {
  if (requireNamespace("qgraph", quietly = TRUE)) {
    return(qgraph::qgraph(W, layout = "spring", DoNotPlot = TRUE)$layout)
  }
  A <- abs(W)
  g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected", weighted = TRUE, diag = FALSE)
  igraph::layout_with_fr(g, weights = igraph::E(g)$weight)
}
