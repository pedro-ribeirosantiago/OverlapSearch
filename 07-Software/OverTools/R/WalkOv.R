#' Walktrap with overlapping symptoms (Walk-Ov)
#'
#' @description
#' Detects overlapping communities in psychological networks with the Walk-Ov
#' algorithm (Santiago et al., 2024). The Walktrap algorithm first identifies
#' the community assignment, and nodes whose network loadings on one or more
#' other communities are above 0.20 are then considered overlapping in
#' those communities.
#'
#' @details
#' The Pearson correlation is used as input for continuous data, and the
#' polychoric correlation for ordinal and binary data, estimated using the
#' function \code{auto.correlate()} from the EGAnet package. The network is estimated with the graphical LASSO
#' (Friedman et al., 2008; Epskamp & Fried, 2018) using the function
#' \code{EBICglasso()} from the qgraph package. Prior
#' to community detection, a unidimensionality check is conducted with the
#' Louvain algorithm (Blondel et al., 2008) on the zero-order correlation
#' matrix, using the function \code{community.unidimensional()} from the EGAnet
#' package. If unidimensionality is detected, a single community is returned
#' (Christensen, 2024). Otherwise, the communities are identified with the
#' Walktrap algorithm (Pons & Latapy, 2006) using the function
#' \code{cluster_walktrap()} from the igraph package. The network loadings are estimated with the revised network
#' loadings (Christensen et al., 2025) using the function \code{net.loads()}
#' from the EGAnet package. Nodes are considered overlapping when their
#' absolute standardised network loading on a secondary community is at least
#' 0.20 (Santiago et al., 2026). This is an update to the original algorithm,
#' which used a cut-off of 0.15 for the original network loadings (Santiago et
#' al., 2024).
#'
#' @param X Matrix or data frame. Item responses (continuous, ordinal or
#'   binary), with one column per item and the item names as column names
#' @param cutoff Numeric (length = 1). Minimum absolute standardised network
#'   loading for a node to be considered overlapping in a secondary community.
#'   Defaults to \code{0.20}
#' @param plot Boolean (length = 1). Whether to plot the network coloured by
#'   the Walk-Ov community assignment with \code{\link{plotOverlap}}. Defaults
#'   to \code{TRUE}
#'
#' @return Returns a list (printed as a summary) containing:
#' \item{communities}{Walk-Ov community assignment, with one character vector
#'   of item names per community}
#' \item{walktrap}{Walktrap community assignment}
#' \item{network}{Partial correlation network estimated with EBICglasso}
#' \item{loadings}{Standardised revised network loadings}
#' \item{Qorm}{Overlap-Reward Modularity \eqn{Q_{ORM}} of the Walk-Ov community
#'   assignment}
#' \item{unidimensional}{Whether the unidimensionality check detected a single
#'   community}
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @references
#' \emph{Walk-Ov algorithm} \cr
#' Santiago, P. H. R., Soares, G. H., Quintero, A., & Jamieson, L. (2024).
#' Comparing the Clique Percolation algorithm to other overlapping community
#' detection algorithms in psychological networks: A Monte Carlo simulation
#' study. \emph{Behavior Research Methods}, \emph{56}(7), 7219--7240.
#' \doi{10.3758/s13428-024-02415-2}
#'
#' \emph{Updated Walk-Ov with revised network loadings} \cr
#' Santiago, P. H. R., Sawyer, A., Quintero, A., & Jamieson, L. (2026).
#' Development of the Walktrap-Guided Overlap Search for overlapping community
#' detection in psychological networks: a Monte Carlo simulation study.
#' \emph{PsyArXiv}.
#'
#' \emph{Partial correlation networks} \cr
#' Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
#' correlation networks. \emph{Psychological Methods}, \emph{23}(4), 617--634.
#'
#' \emph{Graphical lasso} \cr
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse covariance
#' estimation with the graphical lasso. \emph{Biostatistics}, \emph{9}(3),
#' 432--441. \doi{10.1093/biostatistics/kxm045}
#'
#' \emph{Walktrap algorithm} \cr
#' Pons, P., & Latapy, M. (2006). Computing communities in large networks using
#' random walks. \emph{Journal of Graph Algorithms and Applications},
#' \emph{10}(2), 191--218.
#'
#' \emph{Louvain algorithm} \cr
#' Blondel, V. D., Guillaume, J.-L., Lambiotte, R., & Lefebvre, E. (2008). Fast
#' unfolding of communities in large networks. \emph{Journal of Statistical
#' Mechanics: Theory and Experiment}, \emph{2008}(10), P10008.
#' \doi{10.1088/1742-5468/2008/10/P10008}
#'
#' \emph{Unidimensionality check with the Louvain algorithm} \cr
#' Christensen, A. P. (2024). Unidimensional community detection: A Monte
#' Carlo simulation, grid search, and comparison. \emph{Psychological Methods}.
#'
#' \emph{Revised network loadings} \cr
#' Christensen, A. P., Golino, H., Abad, F. J., & Garrido, L. E. (2025).
#' Revised network loadings. \emph{Behavior Research Methods}, \emph{57}(4),
#' 114.
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Load data
#' X <- lavaan::HolzingerSwineford1939[, paste0("x", 1:9)]
#'
#' # Estimate Walk-Ov
#' fit <- WalkOv(X)
#'
#' # Community assignment
#' fit$communities
#'
#' @examplesIf requireNamespace("psychTools", quietly = TRUE)
#' # Load data (mood adjectives)
#' items <- c("active", "alert", "aroused", "energetic", "wakeful", "vigorous",
#'            "sleepy", "tired", "drowsy", "idle", "anxious", "jittery",
#'            "nervous", "tense", "fearful", "calm", "relaxed", "at.ease",
#'            "quiet", "still", "happy", "content", "sad", "blue")
#' X <- psychTools::msq[, items]
#'
#' # Estimate Walk-Ov
#' fit <- WalkOv(X)
#'
#' # Community assignment
#' fit$communities
#' @export
WalkOv <- function(X, cutoff = 0.20, plot = TRUE) {
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) || cutoff < 0) {
    stop("cutoff must be a finite, nonnegative number.")
  }
  if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) stop("plot must be TRUE or FALSE.")
  fit <- estimate_network(X)
  W <- fit$network
  if (!any(W != 0)) {
    return(structure(list(communities = list(), walktrap = list(), network = W, loadings = NULL,
                          Qorm = NA_real_, unidimensional = NA),
                     class = "WalkOv", cutoff = cutoff))
  }
  loads <- suppressMessages(EGAnet::net.loads(W, fit$membership, loading.method = "revised"))$std
  result <- list(communities = walkov_assignment(loads, fit$walktrap, cutoff), walktrap = fit$walktrap,
                 network = W, loadings = loads)
  result$Qorm <- Qorm(W, result$communities)$Qorm
  result$unidimensional <- fit$unidimensional
  if (plot) print(plotOverlap(W, result$communities))
  structure(result, class = "WalkOv", cutoff = cutoff)
}

#' @export
print.WalkOv <- function(x, ...) {
  print_overlap(x, "Walktrap with overlapping symptoms (Walk-Ov)",
                sprintf("Cut-off: %.2f", attr(x, "cutoff")))
}

# Summary shared by the WOS and Walk-Ov print methods (as in EGAnet's
# print.EGA).
print_overlap <- function(x, algorithm, setting) {
  cat("Model: EBICglasso\n\n----\n\n")
  cat("Algorithm:", algorithm, "\n")
  cat(setting, "\n\n")
  print_communities(x$communities)
  cat("\n----\n\n")
  cat("Unidimensional:", if (isTRUE(x$unidimensional)) "Yes" else "No", "\n\n")
  cat("----\n\n")
  cat(sprintf("Qorm: %.3f\n", x$Qorm))
  invisible(x)
}

# Lists the nodes of each community and the overlapping nodes.
print_communities <- function(communities, primary = NULL) {
  K <- length(communities)
  cat("Number of communities:", K, "\n")
  if (!K) return(invisible())
  names <- if (is.null(names(communities))) seq_len(K) else names(communities)
  counts <- table(unlist(communities))
  overlapping <- names(counts)[counts > 1L]
  cat("Overlapping nodes:", if (length(overlapping)) length(overlapping) else "None", "\n\n")
  for (k in seq_len(K)) {
    cat(strwrap(paste(communities[[k]], collapse = ", "), width = getOption("width") - 2,
                prefix = "  ", initial = sprintf("Community %s: ", names[k])), sep = "\n")
  }
  if (length(overlapping)) {
    cat("\n")
    for (item in overlapping) {
      held <- names[vapply(communities, function(g) item %in% g, logical(1))]
      cat(sprintf("  %s: communities %s%s\n", item, paste(held, collapse = ", "),
                  if (item %in% names(primary)) sprintf(" (primary: %s)", primary[[item]]) else ""))
    }
  }
}

walkov_assignment <- function(loads, reference, cutoff) {
  if (length(reference) < 2L) return(reference)
  # EGAnet labels communities "01", "02", ... once there are ten or more.
  colnames(loads) <- as.character(suppressWarnings(as.integer(colnames(loads))))
  columns <- intersect(colnames(loads), names(reference))
  eligible <- abs(loads[, columns, drop = FALSE]) >= cutoff
  eligible[is.na(eligible)] <- FALSE
  eligible[!rownames(eligible) %in% unlist(reference, use.names = FALSE), ] <- FALSE
  overlaps <- rowSums(eligible) >= 2L
  for (g in columns) {
    reference[[g]] <- union(reference[[g]], rownames(eligible)[eligible[, g] & overlaps])
  }
  reference
}
