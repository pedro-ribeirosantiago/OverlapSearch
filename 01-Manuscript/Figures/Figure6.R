# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Figure6.R")
  hit <- paths[basename(paths) == "Figure6.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "Figure6.png")
message("Rendering ",target)
source(file.path(here,"../../02-Algorithms/plotOverlap.R"),local=TRUE)
results <- local({
  old <- options(study3.figure.only=TRUE)
  tryCatch(source(file.path(here,"../../05-Empirical-Study-3/Study3.R"),local=TRUE),
           finally=options(old))
  results
})
# Push apart nodes that would overlap at the drawn size (strongly linked pairs
# sit close in the spring layout). Works in the unit square plotOverlap uses.
separate_nodes <- function(layout, radius, gap = .012, iterations = 500) {
  # Same per-axis scaling as plotOverlap; positions stay inside the unit
  # square, so plotOverlap's rescaling can only widen the gaps.
  xy <- sweep(layout, 2, apply(layout, 2, min))
  xy <- sweep(xy, 2, apply(xy, 2, max), "/")
  min.dist <- 2 * radius + gap
  for (it in seq_len(iterations)) {
    moved <- FALSE
    for (i in seq_len(nrow(xy) - 1)) for (j in (i + 1):nrow(xy)) {
      d <- xy[j, ] - xy[i, ]
      dist <- sqrt(sum(d^2))
      if (dist < min.dist) {
        u <- if (dist > 0) d / dist else c(1, 0)
        shift <- (min.dist - dist) / 2 * u
        xy[i, ] <- xy[i, ] - shift
        xy[j, ] <- xy[j, ] + shift
        moved <- TRUE
      }
    }
    xy <- pmin(pmax(xy, 0), 1)
    if (!moved) break
  }
  xy
}

draw_header <- function(method, qorm, best, modularity = NULL) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(.5, .84, method, cex = 1.15, font = 2)
  # The arrow marks the single highest Qorm in the row, as in the Shiny app;
  # a tie gets no arrow.
  text(.5, .5, paste0(sprintf("Qorm = %.3f", qorm), if (best) " \u2191" else ""), cex = .95)
  if (!is.null(modularity)) text(.5, .16, sprintf("Q = %.3f", modularity), cex = .95)
}

# Original (Newman) modularity Q of the Walktrap partition on |W|; nodes that
# Walktrap leaves unassigned count as singletons.
modularity_Q <- function(W, cover) {
  membership <- rep(NA_integer_, nrow(W))
  for (g in seq_along(cover)) membership[match(cover[[g]], rownames(W))] <- g
  singles <- which(is.na(membership))
  membership[singles] <- length(cover) + seq_along(singles)
  g <- igraph::graph_from_adjacency_matrix(abs(W), mode = "undirected", weighted = TRUE, diag = FALSE)
  igraph::modularity(g, membership, weights = igraph::E(g)$weight)
}

row_palette <- function(covers) {
  K <- max(lengths(covers))
  grDevices::hcl(h = seq(0, 360 * (K - 1) / K, length.out = K), c = 80, l = 60)
}

draw_network <- function(W, cover, xy, labels, colors, radius, label_cex) {
  plotOverlap(W, cover, layout=xy, labels=labels, node.size=radius,
              label.cex=label_cex, edge.width=5, colors=colors)
}
render_figure <- function(results, output) {
  png(output, width = 159, height = 224, units = "mm", res = 400,
      pointsize = 12 * 159 / 210, bg = "white", type = "cairo")
  on.exit(dev.off())
  panels <- unlist(lapply(0:2, function(k) {
    first <- 7 * k
    c(rep(first + 1L, 3L), first + 2:4, first + 5:7)
  }))
  layout(matrix(panels, ncol = 3, byrow = TRUE), heights = rep(c(.15, .16, 1), 3))
  par(oma = rep(.3, 4), family = "Arial")
  radii <- c(.038, .050, .050)
  label_sizes <- c(.62, .67, .67)
  for (i in seq_along(results)) {
    result <- results[[i]]
    par(mar = rep(0, 4))
    plot.new()
    title_size <- min(1.6, 1.52 / strwidth(result$title, cex = 1.6, font = 2))
    text(.5, .62, result$title, cex = title_size, font = 2)
    rounded <- round(result$qorm, 3)
    best <- rounded == max(rounded) & sum(rounded == max(rounded)) == 1L
    for (method in names(result$covers)) {
      draw_header(method, result$qorm[[method]], best[[method]],
                  if (method == "Walktrap") modularity_Q(result$W, result$covers$Walktrap))
    }
    set.seed(123L)
    xy <- qgraph::qgraph(result$W, layout = "spring", DoNotPlot = TRUE)$layout
    xy <- separate_nodes(xy, radii[i])
    palette <- row_palette(result$covers)
    for (method in names(result$covers)) {
      draw_network(result$W, result$covers[[method]], xy, result$labels, palette,
                   radii[i], label_sizes[i])
    }
  }
}

render_figure(results,target)
