# WOS: overlapping communities that maximize Qorm. Source Qorm.R first.
#
# WOS first applies EGA's unidimensionality check (Louvain on the zero-order
# correlation matrix; Christensen, 2023). If the data are unidimensional, WOS
# returns that single community and does not search. Otherwise it starts from
# the EGA Walktrap partition of the EBICglasso network and runs a variable
# neighbourhood search (VNS) on Qorm:
#   1. Local search. Repeat until no move raises Qorm, trying in turn
#      (a) adding or removing one membership,
#      (b) moving one item from one community to another,
#      (c) splitting one community in two or merging two communities,
#      and applying the best move of the first kind that raises Qorm.
#   2. Shake. Apply k = 2, 3, 4 random single-membership changes to the best
#      cover and run the local search again; a better cover resets k to 2.
# The search stops when k exceeds 4 or after `budget` Qorm evaluations.
#   3. Split and search. For each community of 4 to 12 members, take its best
#      modularity bipartition (both halves with at least two members) and run
#      steps 1-2 again from the cover with that community split. The first
#      restart that raises Qorm is kept and the step is repeated; it stops
#      when no split raises Qorm.
# Each item can belong to at most 1 + `max_extra` communities (default three).
# Items without edges are left out of the search (Qorm treats them as
# singletons); Walktrap-unassigned items with edges start as singletons.
# Qorm is defined for every cover of a network with edges (loadings on a
# community with fewer than two primary members are 0). A cover whose Qorm is
# NA would get a very low score (wos_not_computed) and never be kept.

wos_budget <- 2500L   # maximum number of Qorm evaluations per search
wos_shakes <- 4L      # largest shake (number of random single-membership changes)
wos_tolerance <- 1e-12
wos_max_extra <- 2L    # extra communities per item: at most three communities in all
wos_not_computed <- -1e6  # search score of a cover whose Qorm is NA
wos_split_sizes <- c(4L, 12L)  # communities split in step 3 (all bipartitions are tried)

walktrap_reference <- function(ega) {
  nodes <- rownames(ega$network)
  labels <- ega$wc[nodes]
  split(nodes[!is.na(labels)], labels[!is.na(labels)])
}

# Covers are logical membership matrices (items x communities). The canonical
# form drops empty communities and sorts them by their member set read as a
# binary number (item 1 = lowest bit), which fixes the order moves are tried in.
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

# WOS search on the scaled Qorm `score` (2n x Qorm, a function of a list cover)
# from the `reference` partition (list of item names): the variable
# neighbourhood search (steps 1-2), then split and search (step 3). W is the
# network the score was built on (used for the split moves and to find items
# without edges). `seed` fixes the random shakes of every search; the caller's
# random number stream is restored afterwards.
optimize_orm_cover <- function(nodes, reference, score, W, max_extra = wos_max_extra,
                               budget = wos_budget, shakes = wos_shakes, seed = 1L) {
  search <- function(cover) { value <- score(cover); if (is.na(value)) wos_not_computed else value }
  cover <- wos_vns(nodes, reference, search, W, max_extra, budget, shakes, seed)
  A <- abs(as.matrix(W)[nodes, nodes]); diag(A) <- 0
  strength <- rowSums(A)
  if (!length(cover) || sum(strength) <= 0) return(cover)
  B <- A - outer(strength, strength) / sum(strength)
  value <- search(cover)
  repeat {
    improved <- FALSE
    for (k in seq_along(cover)) {
      half <- wos_best_bipartition(match(cover[[k]], nodes), B)
      if (is.null(half)) next
      start <- c(cover[-k], list(setdiff(cover[[k]], nodes[half]), nodes[half]))
      candidate <- wos_vns(nodes, start, search, W, max_extra, budget, shakes, seed)
      candidate_value <- search(candidate)
      if (candidate_value > value + wos_tolerance) {
        cover <- candidate; value <- candidate_value; improved <- TRUE
        break
      }
    }
    if (!improved) break
  }
  align_to_reference(cover, reference)
}

# Variable neighbourhood search (steps 1-2) from `reference`, a list cover.
wos_vns <- function(nodes, reference, score, W, max_extra = wos_max_extra,
                    budget = wos_budget, shakes = wos_shakes, seed = 1L) {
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
    covered <- rowSums(M)
    if (!identical(covered > 0L, active) || any(covered > max_groups)) return(FALSE)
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
      for (k in seq_len(K)) for (i in which(active)) {          # (a) one membership
        P <- M; P[i, k] <- !P[i, k]; consider(P)
      }
      if (best$value > current$value + wos_tolerance) { current <- finish(); next }
      for (from in seq_len(K)) {                                # (b) move one item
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
  # One random single-membership change, uniformly among the valid ones.
  random_step <- function(M) {
    proposals <- list()
    for (k in seq_len(ncol(M))) for (i in which(active)) {
      P <- M; P[i, k] <- !P[i, k]
      if (valid(P)) proposals[[length(proposals) + 1L]] <- wos_canonical(P)
    }
    if (!length(proposals)) return(M)
    proposals[[sample.int(length(proposals), 1L)]]
  }

  # Start: the reference cover restricted to items with edges, plus
  # singletons for items with edges that Walktrap left unassigned.
  start <- matrix(vapply(reference, function(g) nodes %in% g, logical(n)), nrow = n)
  start <- start & active
  missing <- which(active & rowSums(start) == 0L)
  if (length(missing)) start <- cbind(start, vapply(missing, function(i) seq_len(n) == i, logical(n)))
  start <- wos_canonical(start)

  incumbent <- descend(list(M = start, value = value_of(start)))
  k <- 2L
  while (used < budget && k <= shakes) {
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

# Orders communities like the reference partition (each takes the position of
# the reference community it shares most items with), so colours and labels
# match the Walktrap partition; communities without a match come last.
align_to_reference <- function(cover, reference) {
  if (!length(cover) || !length(reference)) return(cover)
  shared <- matrix(vapply(reference, function(r) vapply(cover, function(g) length(intersect(g, r)), numeric(1)),
                          numeric(length(cover))), nrow = length(cover))
  position <- rep(Inf, length(cover))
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
  cover[order(position, seq_along(cover))]
}

# EGA's unidimensionality check (EGA's default: Louvain on the zero-order
# correlation matrix; Christensen, 2023). TRUE when EGA found the data
# unidimensional.
wos_unidimensional <- function(ega) {
  check <- attr(ega, "unidimensional")
  if (!is.null(check$unidimensional)) isTRUE(check$unidimensional) else isTRUE(ega$n.dim == 1L)
}
# The same check from a correlation matrix R of a sample of size n.
wos_unidimensional_matrix <- function(R, n) {
  found <- suppressMessages(EGAnet::community.unidimensional(R, n = n, uni.method = "louvain"))
  length(unique(as.vector(found[!is.na(found)]))) == 1L
}

# Returns the community cover, the network used for scoring, its Qorm and
# whether the data were unidimensional (then the cover is that single
# community and no search is run).
WOS <- function(X, max_extra = wos_max_extra, budget = wos_budget, seed = 1L) {
  ega <- EGAnet::EGA(X, model = "glasso", algorithm = "walktrap", plot.EGA = FALSE)
  W <- ega$network
  diag(W) <- 0
  if (any(!is.finite(W))) stop("EGA returned a nonfinite network.")
  if (!any(W != 0)) {
    return(list(communities = list(), network = W, score = NA_real_, unidimensional = NA))
  }
  score <- prepare_scaled_orm_score(W)
  if (wos_unidimensional(ega)) {
    cover <- list(rownames(W))
    return(list(communities = cover, network = W, score = score(cover) / (2 * nrow(W)), unidimensional = TRUE))
  }
  reference <- walktrap_reference(ega)
  cover <- optimize_orm_cover(rownames(W), reference, score, W, max_extra, budget, seed = seed)
  list(communities = cover, network = W, score = score(cover) / (2 * nrow(W)), unidimensional = FALSE)
}
