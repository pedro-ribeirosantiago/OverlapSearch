#' OverTools-package
#'
#' @description
#' Implements overlapping community detection for psychological networks.
#' Psychological items (e.g., symptoms) are often associated with more than
#' one construct, but traditional community detection algorithms assign each
#' item to a single community. The Overlap-Reward Modularity (\eqn{Q_{ORM}})
#' extends the traditional modularity with a reward given when items that are
#' strongly (conditionally) associated with one or more secondary communities
#' are considered overlapping. The Walktrap-Guided Overlap Search (WOS) detects
#' overlapping communities by searching for the community assignment that
#' maximises \eqn{Q_{ORM}} from an initial Walktrap community assignment. The
#' Walktrap with overlapping symptoms (Walk-Ov) algorithm considers items
#' overlapping when their network loadings on secondary communities are above
#' a cut-off. Networks with overlapping communities can be plotted with the
#' overlapping items divided into slices, one for each of their communities.
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @references
#' Santiago, P. H. R., Soares, G. H., Quintero, A., & Jamieson, L. (2024).
#' Comparing the Clique Percolation algorithm to other overlapping community
#' detection algorithms in psychological networks: A Monte Carlo simulation
#' study. \emph{Behavior Research Methods}, \emph{56}(7), 7219--7240.
#' \doi{10.3758/s13428-024-02415-2} \cr
#' # Related functions: \code{\link{WalkOv}}
#'
#' Santiago, P. H. R., Sawyer, A., Quintero, A., & Jamieson, L. (2026).
#' Development of the Walktrap-Guided Overlap Search for overlapping community
#' detection in psychological networks: a Monte Carlo simulation study.
#' \emph{PsyArXiv}. \cr
#' # Related functions: \code{\link{Qorm}}, \code{\link{WalkOv}}, and
#' \code{\link{WOS}}
#'
#' @useDynLib OverTools, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom ggplot2 .data
#' @keywords internal
"_PACKAGE"
