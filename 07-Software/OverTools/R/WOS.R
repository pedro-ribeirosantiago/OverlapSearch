#' Walktrap-Guided Overlap Search (WOS)
#'
#' @description
#' Detects overlapping communities in psychological networks by searching for
#' the community assignment that maximises the Overlap-Reward Modularity
#' (\eqn{Q_{ORM}}; \code{\link{Qorm}}) from an initial Walktrap community
#' assignment (Santiago et al., 2026).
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
#' \code{cluster_walktrap()} from the igraph package.
#'
#' Starting from the Walktrap community assignment, the WOS
#' searches for the community assignment that maximises \eqn{Q_{ORM}} with a
#' variable neighbourhood search. The search alternates between a greedy local
#' modularity search (which only accepts increases in \eqn{Q_{ORM}}) and a
#' random perturbation phase (which also temporarily accepts decreases). It is
#' followed by a split-and-search approach, which splits large communities and
#' searches again from the split.
#'
#' @param X Matrix or data frame. Item responses (continuous, ordinal or
#'   binary), with one column per item and the item names as column names
#' @param max_communities Numeric (length = 1). Maximum number of communities
#'   per item. Defaults to \code{3}
#' @param budget Numeric (length = 1). Maximum number of \eqn{Q_{ORM}}
#'   evaluations per search. Defaults to \code{2500}
#' @param seed Numeric (length = 1). Seed for the random perturbations, so
#'   results are reproducible. Defaults to \code{1}
#' @param plot Boolean (length = 1). Whether to plot the network coloured by
#'   the WOS community assignment with \code{\link{plotOverlap}}. Defaults to
#'   \code{TRUE}
#'
#' @return Returns a list (printed as a summary) containing:
#' \item{communities}{WOS community assignment, with one character vector of
#'   item names per community}
#' \item{walktrap}{Initial Walktrap community assignment}
#' \item{network}{Partial correlation network estimated with EBICglasso}
#' \item{Qorm}{Overlap-Reward Modularity \eqn{Q_{ORM}} of the WOS community
#'   assignment}
#' \item{unidimensional}{Whether the unidimensionality check detected a single
#'   community}
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @references
#' \emph{Walktrap-Guided Overlap Search} \cr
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
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Load data
#' X <- lavaan::HolzingerSwineford1939[, paste0("x", 1:9)]
#'
#' # Estimate WOS
#' fit <- WOS(X)
#'
#' # Community assignment
#' fit$communities
#'
#' # Qorm
#' fit$Qorm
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
#' fit <- WOS(X)
#'
#' # Community assignment
#' fit$communities
#' @export
WOS <- function(X, max_communities = 3, budget = 2500, seed = 1, plot = TRUE) {
  if (!is.numeric(max_communities) || length(max_communities) != 1L || max_communities < 1) {
    stop("max_communities must be a number of at least 1.")
  }
  max_extra <- max_communities - 1L
  if (!is.numeric(budget) || length(budget) != 1L || budget < 1) {
    stop("budget must be a positive number.")
  }
  if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) stop("plot must be TRUE or FALSE.")
  if (!is.null(seed)) {
    # EGAnet's unidimensionality check also draws random numbers: restore the
    # caller's stream afterwards.
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
            else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
              rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  fit <- estimate_network(X)
  W <- fit$network
  if (!any(W != 0)) {
    return(structure(list(communities = list(), walktrap = list(), network = W,
                          Qorm = NA_real_, unidimensional = NA), class = "WOS",
                     max_communities = max_communities))
  }
  score <- prepare_wos_score(W)
  unidimensional <- fit$unidimensional
  assignment <- if (unidimensional) list(rownames(W)) else
    wos_search(rownames(W), fit$walktrap, score, W, max_extra, budget, seed = seed)
  assignment <- stats::setNames(unname(assignment), as.character(seq_along(assignment)))
  result <- list(communities = assignment, walktrap = fit$walktrap, network = W,
                 Qorm = score(assignment) / (2 * nrow(W)), unidimensional = unidimensional)
  if (plot) print(plotOverlap(W, assignment))
  structure(result, class = "WOS", max_communities = max_communities)
}

#' @export
print.WOS <- function(x, ...) {
  print_overlap(x, "Walktrap-Guided Overlap Search (WOS)",
                sprintf("Maximum communities per item: %d", as.integer(attr(x, "max_communities"))))
}

# Network, unidimensionality check and Walktrap community assignment, as in
# EGA (EGAnet::EGA() with the glasso model and the Walktrap algorithm):
# correlations from EGAnet (polychoric or tetrachoric for items with up to seven
# categories, pairwise missing data), EBICglasso from qgraph (gamma lowered from
# 0.5 to 0.25 and 0 while an item has no edges), EGAnet's unidimensionality
# check (Louvain consensus on the correlation matrix), and the Walktrap
# algorithm from igraph on the absolute network.
estimate_network <- function(X) {
  X <- as.data.frame(X)
  if (is.null(colnames(X)) || anyDuplicated(colnames(X))) {
    stop("X needs unique column names.")
  }
  n <- nrow(X)
  R <- suppressMessages(EGAnet::auto.correlate(X))
  for (gamma in c(0.5, 0.25, 0)) {
    W <- suppressWarnings(qgraph::EBICglasso(R, n, gamma = gamma, lambda.min.ratio = 0.1, verbose = FALSE))
    if (all(colSums(abs(W)) > 0)) break
  }
  W <- as.matrix(W)
  diag(W) <- 0
  dimnames(W) <- list(colnames(X), colnames(X))
  if (any(!is.finite(W))) stop("The estimated network is not finite.")
  unidimensional <- length(unique(suppressMessages(EGAnet::community.unidimensional(R, n = n)))) == 1L
  membership <- if (unidimensional) rep(1, ncol(W)) else walktrap_membership(W)
  names(membership) <- colnames(W)
  keep <- !is.na(membership)
  list(network = W, membership = membership, unidimensional = unidimensional,
       walktrap = split(colnames(W)[keep], membership[keep]))
}

# Walktrap community assignment as a membership vector. As in EGA, items with
# no edges and single-item communities are left in no community (NA), and the
# communities are numbered in order of appearance.
walktrap_membership <- function(W) {
  g <- igraph::graph_from_adjacency_matrix(abs(W), mode = "undirected", weighted = TRUE, diag = FALSE)
  membership <- as.numeric(igraph::membership(igraph::cluster_walktrap(g)))
  membership[colSums(abs(W)) == 0] <- NA
  size <- table(membership)
  membership[membership %in% as.numeric(names(size)[size == 1L])] <- NA
  match(membership, unique(membership[!is.na(membership)]))
}

# WOS: overlapping communities that maximise Qorm.
#
# WOS first applies EGAnet's unidimensionality check (Louvain algorithm on the
# zero-order correlation matrix; Christensen, 2024). If unidimensionality is
# detected, WOS returns a single community and does not search. Otherwise, it
# starts from the Walktrap community assignment of the EBICglasso network and
# conducts a variable neighbourhood search (VNS) on Qorm:
#   1. Greedy local modularity search. Repeat until no change increases Qorm,
#      exploring in turn the neighbourhoods
#      (a) adding a node to an additional community or removing an
#          overlapping node from one of its communities,
#      (b) replacing one of a node's community memberships with another,
#      (c) splitting one community into two or merging two communities,
#      and selecting the assignment with the highest increase in the first
#      neighbourhood that increases Qorm.
#   2. Random perturbation. Apply k = 2, 3, 4 random changes of membership to
#      the best community assignment and repeat the greedy local modularity
#      search; a higher Qorm keeps the new assignment and resets k to 2.
#   The search stops when k exceeds 4 or after `budget` Qorm evaluations.
#   3. Split-and-search. For each community of 4 to 12 nodes, take the
#      bipartition with the highest modularity contribution (both halves with
#      at least two nodes) and repeat steps 1-2 from the community assignment
#      with that community split. The first split that increases Qorm is kept
#      and the step is repeated, until no split increases Qorm.
# Each node can belong to at most 1 + `max_extra` communities (default three).
# Nodes without edges are left out of the search (Qorm treats them as
# single-node communities); nodes with edges that Walktrap leaves unassigned
# start as single-node communities.
# Qorm is defined for every community assignment of a network with edges
# (loadings on a community with fewer than two primary members are 0). A
# community assignment whose Qorm is NA would get a very low score
# (wos_not_computed) and never be kept.

wos_budget <- 2500L        # maximum number of Qorm evaluations per search
wos_perturbations <- 4L    # largest random perturbation (changes of membership)
wos_tolerance <- 1e-12
wos_max_extra <- 2L        # secondary communities per node: at most three in all
wos_not_computed <- -1e6   # search score of a community assignment whose Qorm is NA
wos_split_sizes <- c(4L, 12L)  # community sizes split in step 3 (all bipartitions are tried)

# During the search, community assignments are logical membership matrices
# (nodes x communities). The canonical form drops empty communities and sorts
# them by their member set read as a binary number (node 1 = lowest bit), which
# fixes the order in which changes are tried.
wos_canonical <- function(M) {
  M <- M[, colSums(M) > 0L, drop = FALSE]
  dimnames(M) <- NULL
  if (ncol(M) < 2L) return(M)
  keys <- apply(M, 2L, function(x) paste(as.integer(rev(x)), collapse = ""))
  M[, order(keys, method = "radix"), drop = FALSE]
}

wos_key <- function(M) {
  paste(apply(M, 2L, function(x) paste(which(x), collapse = ",")), collapse = "|")
}

# Split a community in two: seed the halves with the two members joined by the
# weakest modularity-matrix entry, then add the other members in turn to the
# half with the larger summed modularity-matrix entry (ties to the first half).
wos_split <- function(members, B) {
  members <- which(members)
  if (length(members) < 2L) return(integer())
  seeds <- members[1:2]
  weakest <- B[seeds[1L], seeds[2L]]
  for (i in members) for (j in members) {
    if (i < j && B[i, j] < weakest) {
      weakest <- B[i, j]
      seeds <- c(i, j)
    }
  }
  left <- seeds[1L]; right <- seeds[2L]
  for (i in setdiff(members, seeds)) {
    if (sum(B[i, left]) >= sum(B[i, right])) left <- c(left, i) else right <- c(right, i)
  }
  left
}

# Best modularity bipartition of a community (member positions), both halves
# with at least two members; returns one half, or NULL outside wos_split_sizes.
wos_best_bipartition <- function(members, B) {
  m <- length(members)
  if (m < wos_split_sizes[1L] || m > wos_split_sizes[2L]) return(NULL)
  best <- -Inf; half <- NULL
  for (code in seq_len(2^(m - 1) - 1)) {
    right <- members[-1L][bitwAnd(code, 2^(0:(m - 2))) > 0]
    left <- setdiff(members, right)
    if (length(left) < 2L || length(right) < 2L) next
    value <- sum(B[left, left]) + sum(B[right, right])
    if (value > best) { best <- value; half <- right }
  }
  half
}

# WOS search on the scaled Qorm `score` (2n x Qorm, a function of a community
# assignment given as a list) from the `reference` Walktrap community
# assignment (list of node names): the variable neighbourhood search (steps
# 1-2), then split-and-search (step 3). W is the network the score was built on
# (used to split communities and to find nodes without edges). `seed` fixes the
# random perturbations of every search; the caller's random number stream is
# restored afterwards.
wos_search <- function(nodes, reference, score, W, max_extra = wos_max_extra,
                       budget = wos_budget, perturbations = wos_perturbations, seed = 1L) {
  search <- function(assignment) { value <- score(assignment); if (is.na(value)) wos_not_computed else value }
  assignment <- wos_vns(nodes, reference, search, W, max_extra, budget, perturbations, seed)
  A <- abs(as.matrix(W)[nodes, nodes]); diag(A) <- 0
  strength <- rowSums(A)
  if (!length(assignment) || sum(strength) <= 0) return(assignment)
  B <- A - outer(strength, strength) / sum(strength)
  value <- search(assignment)
  repeat {
    improved <- FALSE
    for (k in seq_along(assignment)) {
      half <- wos_best_bipartition(match(assignment[[k]], nodes), B)
      if (is.null(half)) next
      start <- c(assignment[-k], list(setdiff(assignment[[k]], nodes[half]), nodes[half]))
      candidate <- wos_vns(nodes, start, search, W, max_extra, budget, perturbations, seed)
      candidate_value <- search(candidate)
      if (candidate_value > value + wos_tolerance) {
        assignment <- candidate; value <- candidate_value; improved <- TRUE
        break
      }
    }
    if (!improved) break
  }
  align_to_reference(assignment, reference)
}

# Variable neighbourhood search (steps 1-2) from `reference`, a community
# assignment given as a list.
wos_vns <- function(nodes, reference, score, W, max_extra = wos_max_extra,
                    budget = wos_budget, perturbations = wos_perturbations, seed = 1L) {
  n <- length(nodes)
  W <- abs(as.matrix(W)[nodes, nodes])
  diag(W) <- 0
  strength <- rowSums(W)
  B <- W - outer(strength, strength) / sum(strength)
  active <- unname(strength > 0)
  if (!any(active)) return(list())
  max_groups <- 1L + max_extra

  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
            else rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(seed)
  }

  cache <- new.env(hash = TRUE, parent = emptyenv())
  used <- 0L
  as_list <- function(M) lapply(seq_len(ncol(M)), function(k) nodes[M[, k]])
  value_of <- function(M) {
    M <- wos_canonical(M)
    key <- wos_key(M)
    value <- cache[[key]]
    if (is.null(value)) {
      value <- score(as_list(M))
      if (!is.finite(value)) stop("Nonfinite Qorm score.")
      cache[[key]] <- value
    }
    value
  }
  valid <- function(M) {
    assigned <- rowSums(M)
    if (!identical(assigned > 0L, active) || any(assigned > max_groups)) return(FALSE)
    M <- M[, colSums(M) > 0L, drop = FALSE]
    !anyDuplicated(apply(M, 2L, function(x) paste(which(x), collapse = ",")))
  }
  # Keeps the first proposal with the highest value; each valid proposal
  # counts toward the budget.
  best <- NULL
  consider <- function(M) {
    if (used >= budget || !valid(M)) return(invisible())
    used <<- used + 1L
    value <- value_of(M)
    if (value > best$value + wos_tolerance) best <<- list(M = M, value = value)
  }
  finish <- function() list(M = wos_canonical(best$M), value = best$value)

  descend <- function(current) {
    while (used < budget) {
      best <<- current
      M <- current$M
      K <- ncol(M)
      for (k in seq_len(K)) for (i in which(active)) {          # (a) add or remove a membership
        P <- M; P[i, k] <- !P[i, k]; consider(P)
      }
      if (best$value > current$value + wos_tolerance) { current <- finish(); next }
      for (from in seq_len(K)) {                                # (b) replace a membership
        if (used >= budget) break
        for (to in seq_len(K)) for (i in which(M[, from] & !M[, to])) {
          P <- M; P[i, from] <- FALSE; P[i, to] <- TRUE; consider(P)
        }
      }
      if (best$value > current$value + wos_tolerance) { current <- finish(); next }
      for (k in seq_len(K)) {                                   # (c) split or merge
        if (used >= budget) break
        half <- wos_split(M[, k], B)
        if (length(half)) {
          P <- cbind(M, FALSE); P[half, k] <- FALSE; P[half, K + 1L] <- TRUE; consider(P)
        }
        for (j in seq_len(K)[-seq_len(k)]) {
          P <- M; P[, k] <- P[, k] | P[, j]; P[, j] <- FALSE; consider(P)
        }
      }
      if (best$value <= current$value + wos_tolerance) return(current)
      current <- finish()
    }
    current
  }
  # One random change of membership, uniformly among the valid ones.
  random_step <- function(M) {
    proposals <- list()
    for (k in seq_len(ncol(M))) for (i in which(active)) {
      P <- M; P[i, k] <- !P[i, k]
      if (valid(P)) proposals[[length(proposals) + 1L]] <- wos_canonical(P)
    }
    if (!length(proposals)) return(M)
    proposals[[sample.int(length(proposals), 1L)]]
  }

  # Start: the Walktrap community assignment restricted to nodes with edges,
  # plus single-node communities for nodes with edges that Walktrap left
  # unassigned.
  start <- matrix(vapply(reference, function(g) nodes %in% g, logical(n)), nrow = n)
  start <- start & active
  missing <- which(active & rowSums(start) == 0L)
  if (length(missing)) start <- cbind(start, vapply(missing, function(i) seq_len(n) == i, logical(n)))
  start <- wos_canonical(start)

  incumbent <- descend(list(M = start, value = value_of(start)))
  k <- 2L
  while (used < budget && k <= perturbations) {
    perturbed <- incumbent$M
    for (step in seq_len(k)) {
      stepped <- random_step(perturbed)
      if (identical(stepped, perturbed)) break
      perturbed <- stepped
    }
    if (!identical(perturbed, incumbent$M)) {
      used <- used + 1L
      local <- descend(list(M = perturbed, value = value_of(perturbed)))
      if (local$value > incumbent$value + wos_tolerance) {
        incumbent <- local
        k <- 2L
        next
      }
    }
    k <- k + 1L
  }
  align_to_reference(as_list(incumbent$M), reference)
}

# Orders communities like the Walktrap community assignment (each takes the
# position of the Walktrap community it shares most nodes with), so colours
# and labels match Walktrap; communities without a match come last.
align_to_reference <- function(assignment, reference) {
  if (!length(assignment) || !length(reference)) return(assignment)
  shared <- matrix(vapply(reference, function(r) vapply(assignment, function(g) length(intersect(g, r)), numeric(1)),
                          numeric(length(assignment))), nrow = length(assignment))
  position <- rep(Inf, length(assignment))
  taken <- logical(length(reference))
  repeat {
    open <- shared
    open[is.finite(position), ] <- -1
    open[, taken] <- -1
    if (max(open) <= 0) break
    hit <- which(open == max(open), arr.ind = TRUE)[1L, ]
    position[hit[1L]] <- hit[2L]
    taken[hit[2L]] <- TRUE
  }
  assignment[order(position, seq_along(assignment))]
}
