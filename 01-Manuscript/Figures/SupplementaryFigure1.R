# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "SupplementaryFigure1.R")
  hit <- paths[basename(paths) == "SupplementaryFigure1.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "SupplementaryFigure1.png")
message("Rendering ",target)
source(file.path(here,"../../02-Algorithms/plotOverlap.R"), local=TRUE)
draw_example <- function() {
  nodes <- c("A1", "A2", "B1", "B2", "X")
  A <- c("A1", "A2")
  B <- c("B1", "B2")
  cover_A <- c(A, "X")
  cover_B <- c(B, "X")
  edges <- data.frame(
    from = c("A1", "B1", "A1", "A2", "X", "X", "X", "X"),
    to = c("A2", "B2", "B1", "B2", "A1", "A2", "B1", "B2"),
    weight = c(0.50, 0.49, 0.01, 0.015, 0.42, 0.38, 0.245, 0.215)
  )
  W <- matrix(0, 5, 5, dimnames = list(nodes, nodes))
  W[cbind(edges$from, edges$to)] <- edges$weight
  W <- W + t(W)

  # List B first: plotOverlap splits an overlapping node clockwise from the
  # top, so the first community takes the right half (B on the right).
  layout <- cbind(x = c(-1, -1, 1, 1, 0), y = c(.65, -.65, .65, -.65, 0))
  op <- par(mar = c(0, 0, 0, 0))  # same margins plotOverlap uses, so labels align
  xy <- plotOverlap(
    W, communities = list(B = cover_B, A = cover_A),
    layout = layout, colors = c("#E69F00", "#56B4E9"),
    node.size = .06, label.cex = .7, edge.width = 6,
    positive = "#009900", negative = "#C0392B", fade = FALSE
  )
  # Edge weights at the midpoint of each edge, on a white box.
  for (e in seq_len(nrow(edges))) {
    mid <- (xy[edges$from[e], ] + xy[edges$to[e], ]) / 2
    label <- sprintf("%.3f", edges$weight[e])
    half_w <- strwidth(label, cex = .42) / 2 * 1.1
    half_h <- strheight(label, cex = .42) / 2 * 1.4
    rect(mid[1] - half_w, mid[2] - half_h, mid[1] + half_w, mid[2] + half_h, col = "white", border = NA)
    text(mid[1], mid[2], label, cex = .42)
  }
  par(op)
}
png(target, width=1200, height=1200, res=600)
tryCatch(draw_example(),finally=dev.off())
