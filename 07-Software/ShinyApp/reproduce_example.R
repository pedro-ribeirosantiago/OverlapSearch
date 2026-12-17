###############################################################
### Development of the Walktrap-Guided Overlap Search for   ###
### overlapping community detection in psychological        ###
### networks: A Monte Carlo simulation study                ###
### Example from the Shiny app                              ###
### Pedro Henrique Ribeiro Santiago                         ###
### Alyssa Sawyer                                           ###
### Adrian Quintero                                         ###
### Lisa Jamieson                                           ###
###############################################################

#@SETTINGS@

#Required library
library(EGAnet)

########################
### POPULATION MODEL ###
########################

#@POPULATION@

########################
### MODULARITY SCORE ###
########################

qorm_c <- .246 #Network loading cutoff
qorm_beta <- 1 #Weight of the expected loading
qorm_lambda <- 4 #Weight of the overlap reward
qorm_mu <- 1 #Weight of the misplacement penalty
qorm_floor <- "all" #Floor for the loadings on weak communities

# Membership matrix (items x communities)
qorm_membership <- function(cover, nodes) {
  if (is.matrix(cover)) return(cover)
  unassigned <- setdiff(nodes, unlist(cover, use.names = FALSE))
  complete <- c(cover, as.list(unassigned))
  vapply(complete, function(g) nodes %in% g, logical(length(nodes)))
}

# Overlap-reward modularity (Qorm)
prepare_qorm <- function(W, c = qorm_c, beta = qorm_beta, lambda = qorm_lambda,
                           mu = qorm_mu) {
  W <- unname(as.matrix(W))
  diag(W) <- 0
  n <- nrow(W)
  A <- abs(W)
  strength <- rowSums(A)
  total <- sum(strength)
  if (total <= 0) stop("Qorm requires a network with at least one edge.")
  B <- A - outer(strength, strength) / total
  labels <- paste0("V", seq_len(n))
  named <- W
  dimnames(named) <- list(labels, labels)
  saved <- new.env(hash = TRUE, parent = emptyenv())
  loadings <- function(primary, K, floored = FALSE) {
    key <- paste0(K, ":", paste(primary, collapse = ","))
    if (is.null(saved[[key]])) {
      L <- raw <- matrix(0, n, K)
      found <- tryCatch(suppressMessages(EGAnet::net.loads(named, setNames(primary, labels),
                                                           loading.method = "revised")),
                        error = function(e) NULL)
      if (!is.null(found)) {
        index <- suppressWarnings(as.integer(colnames(found$std)))
        keep <- !is.na(index) & index >= 1L & index <= K
        L[, index[keep]] <- abs(found$std[labels, keep, drop = FALSE])
        raw[, index[keep]] <- abs(found$unstd[labels, keep, drop = FALSE])
      }
      L[!is.finite(L)] <- 0
      # Floor for communities with summed loadings below 1
      f <- rep(1, K)
      for (h in seq_len(K)) {
        m <- which(primary == h)
        if (length(m) < 2L) next
        T <- sum(raw[m, h])
        if (is.finite(T)) f[h] <- min(1, T)^(1 / log(2 * length(m)))
      }
      saved[[key]] <- list(L = L, f = f)
    }
    if (floored) sweep(saved[[key]]$L, 2L, saved[[key]]$f, "*") else saved[[key]]$L
  }

  function(membership, details = FALSE) {
    cover <- 1 * (unname(as.matrix(membership)) > 0)
    if (nrow(cover) != n) stop("The membership matrix needs one row per item.")
    if (any(rowSums(cover) == 0)) stop("Every item needs at least one community.")
    K <- ncol(cover)
    memberships <- rowSums(cover)
    overlaps <- which(memberships > 1)
    primary <- max.col(cover, ties.method = "first")
    if (length(overlaps)) {
      # Primary community of the overlapping items: the one that adds the most modularity
      contribution <- B %*% cover
      first <- apply(cover > 0, 2L, function(x) which(x)[1L])
      for (i in overlaps) {
        held <- which(cover[i, ] > 0)
        top <- held[contribution[i, held] >= max(contribution[i, held]) - 1e-12]
        primary[i] <- top[which.min(first[top])]
      }
    }
    # Modularity of the primary communities
    modularity <- sum(B * outer(primary, primary, "==")) / total
    # Loadings on communities with fewer than two primary items are 0
    coreless <- tabulate(primary, K) < 2L
    loading <- expected <- misplaced <- 0
    extra <- sum(memberships) - n
    if (length(overlaps)) {
      L <- loadings(primary, K, floored = qorm_floor == "all")
      L[, coreless] <- 0
      own <- numeric(K)
      back <- matrix(0, K, K)
      for (g in seq_len(K)) {
        reference <- which(primary == g & memberships == 1)
        if (!length(reference)) reference <- which(primary == g)
        if (!length(reference)) next
        own[g] <- mean(L[reference, g])
        back[g, ] <- colMeans(L[reference, , drop = FALSE])
        back[g, g] <- 0
      }
      for (i in overlaps) {
        held <- which(cover[i, ] > 0)
        for (h in setdiff(held, primary[i])) {
          # Loading of the item as a member of the other community
          moved <- primary; moved[i] <- h
          if (!coreless[h]) loading <- loading + loadings(moved, K, floored = qorm_floor != "none")[i, h]
          others <- setdiff(held, h)
          expected <- expected + sum(ifelse(own[others] > 0, L[i, others] / own[others], 0) * back[others, h])
        }
      }
      pure <- which(memberships == 1)
      if (K > 1L && length(pure)) {
        home <- L[cbind(pure, primary[pure])]
        elsewhere <- L[pure, , drop = FALSE]
        elsewhere[cbind(seq_along(pure), primary[pure])] <- -Inf
        misplaced <- sum(pmax(0, apply(elsewhere, 1L, max) - home))
      }
    }
    overlap <- lambda * (loading - c * extra - beta * expected - mu * misplaced) / (2 * n)
    value <- modularity + overlap
    if (!details) return(value)
    list(Qorm = value, Modularity = modularity, Overlap = overlap,
         Loadings = lambda * loading / (2 * n), Cutoff = lambda * c * extra / (2 * n),
         Leakage = lambda * beta * expected / (2 * n), Misplacement = lambda * mu * misplaced / (2 * n),
         primary = primary)
  }
}

# Qorm of a list of communities, multiplied by 2 x number of items
prepare_scaled_orm_score <- function(W, c = qorm_c, beta = qorm_beta,
                                        lambda = qorm_lambda, mu = qorm_mu) {
  nodes <- rownames(W)
  score <- prepare_qorm(W, c, beta, lambda, mu)
  function(cover) 2 * length(nodes) * score(qorm_membership(cover, nodes))
}

############################################
### WALKTRAP-GUIDED OVERLAP SEARCH (WOS) ###
############################################

wos_budget <- 2500L #Maximum number of Qorm evaluations
wos_shakes <- 4L #Maximum number of random changes
wos_tolerance <- 1e-12 #Differences below this value are ties
wos_max_extra <- 2L #Maximum number of additional communities per item
wos_not_computed <- -1e6 #Score when Qorm cannot be computed
wos_split_sizes <- c(4L, 12L) #Size of the communities that can be split

# Walktrap communities
walktrap_reference <- function(ega) {
  nodes <- rownames(ega$network)
  labels <- ega$wc[nodes]
  split(nodes[!is.na(labels)], labels[!is.na(labels)])
}

# Standard order of the communities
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

# Split a community in two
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

# Split a community in the two parts with the highest modularity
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

# WOS: search from the Walktrap communities, then split each community and search again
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

# Variable neighbourhood search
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
  # Keep the change with the highest Qorm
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
      for (k in seq_len(K)) for (i in which(active)) { #Add or remove one membership
        P <- M; P[i, k] <- !P[i, k]; consider(P)
      }
      if (best$value > current$value + wos_tolerance) { current <- finish(); next }
      for (from in seq_len(K)) { #Move one item
        if (used >= budget) break
        for (to in seq_len(K)) for (i in which(M[, from] & !M[, to])) {
          P <- M; P[i, from] <- FALSE; P[i, to] <- TRUE; consider(P)
        }
      }
      if (best$value > current$value + wos_tolerance) { current <- finish(); next }
      for (k in seq_len(K)) { #Split or merge communities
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
  # Random change of one membership
  random_step <- function(M) {
    proposals <- list()
    for (k in seq_len(ncol(M))) for (i in which(active)) {
      P <- M; P[i, k] <- !P[i, k]
      if (valid(P)) proposals[[length(proposals) + 1L]] <- wos_canonical(P)
    }
    if (!length(proposals)) return(M)
    proposals[[sample.int(length(proposals), 1L)]]
  }

  # Start from the Walktrap communities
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

# Order the communities as in Walktrap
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

# One dimension according to EGA (then WOS does not search)
wos_unidimensional <- function(ega) {
  check <- attr(ega, "unidimensional")
  if (!is.null(check$unidimensional)) isTRUE(check$unidimensional) else isTRUE(ega$n.dim == 1L)
}

###############
### WALK-OV ###
###############

# Overlap with network loadings >= .20 on two or more communities
walkov_cover <- function(W, wc) {
  loads <- suppressMessages(EGAnet::net.loads(A=W, wc=wc, loading.method='revised', ordered='variable'))$std
  placeholder <- is.na(colnames(loads)) | colnames(loads) == 'NA'
  if (any(placeholder)) {
    if (any(is.finite(loads[, placeholder, drop=FALSE])))
      stop('Unassigned-node loading column unexpectedly contains finite values.')
    loads <- loads[, !placeholder, drop=FALSE]
  }
  ids <- sort(unique(wc[!is.na(wc)]))
  cover <- setNames(lapply(ids, function(g) names(wc)[!is.na(wc) & wc == g]), as.character(ids))
  if (length(ids) > 1L) {
    high <- abs(loads) >= .20
    high[is.na(high)] <- FALSE
    high[!rownames(high) %in% names(wc)[!is.na(wc)], ] <- FALSE
    high <- high[rowSums(high) > 1L, , drop=FALSE]
    if (!all(colnames(high) %in% names(cover))) stop('Network-loading columns do not match community labels.')
    for (g in colnames(high)) cover[[g]] <- union(cover[[g]], rownames(high)[high[, g]])
  }
  cover
}

#############
### OMEGA ###
#############

omega_index <- function(truth, estimated, nodes) {
  shared <- function(cover) {
    membership <- vapply(cover, function(x) nodes %in% x, logical(length(nodes)))
    if (!length(cover)) return(rep(0, choose(length(nodes), 2)))
    counts <- tcrossprod(1L * membership)
    counts[lower.tri(counts)]
  }
  a <- shared(truth)
  b <- shared(estimated)
  expected <- sum(vapply(0:max(c(a, b)), function(k) mean(a == k) * mean(b == k), numeric(1)))
  if (expected == 1) return(if (all(a == b)) 1 else NA_real_)
  (mean(a == b) - expected) / (1 - expected)
}

####################
### NETWORK PLOT ###
####################

bright_colors <- c('#FF6B6B', '#4ECB71', '#4DA3FF', '#FFC93C', '#B983FF',
                   '#FF9F43', '#2ED8C3', '#FF7EB6', '#A3D95B', '#7FD1FF')
community_palette <- function(k, avoid=character()) {
  pool <- setdiff(bright_colors, avoid)
  if (length(pool) < k) {
    extra <- grDevices::hcl(seq(10, 370, length.out=k + 1L)[-(k + 1L)], c=70, l=78)
    pool <- c(pool, setdiff(extra, avoid))
  }
  pool[seq_len(k)]
}

# Each community takes the color of the true community it shares most items with
cover_colors <- function(cover, truth) {
  population <- community_palette(length(truth))
  shared <- outer(seq_along(truth), seq_along(cover), Vectorize(function(i, j) length(intersect(truth[[i]], cover[[j]]))))
  colors <- rep(NA_character_, length(cover))
  if (any(shared > 0)) {
    graph <- igraph::graph_from_biadjacency_matrix(shared, weighted=TRUE)
    matched <- igraph::max_bipartite_match(graph, weights=igraph::E(graph)$weight)$matching
    colors <- population[matched[length(truth) + seq_along(cover)]]
  }
  fill_missing_colors(colors, population)
}

fill_missing_colors <- function(colors, avoid=character()) {
  missing <- which(is.na(colors))
  if (!length(missing)) return(colors)
  colors[missing] <- community_palette(length(missing), avoid=c(colors[!is.na(colors)], avoid))
  colors
}

# Plot a network; overlapping items have one slice per community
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
  if (is.null(colors)) colors <- community_palette(K)
  if (length(colors) < K) stop("Supply at least one colour per community.")
  if (is.null(layout)) layout <- qgraph::qgraph(W, layout = "spring", DoNotPlot = TRUE)$layout
  layout <- as.matrix(layout)
  if (nrow(layout) != p || ncol(layout) != 2L) stop("layout must have one row per node and two columns.")
  if (is.null(node.size)) node.size <- min(.075, .32 / sqrt(p))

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

  # Edges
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

  # Nodes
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
      cuts <- pi / 2 - 2 * pi * (0:length(groups)) / length(groups)
      for (s in seq_along(groups)) {
        a <- seq(cuts[s], cuts[s + 1], length.out = 61)
        graphics::polygon(c(x, x + radius * cos(a)), c(y, y + radius * sin(a)),
                          col = colors[groups[s]], border = NA)
      }
    }
    graphics::polygon(x + radius * cos(theta), y + radius * sin(theta), border = "black", lwd = 1)
  }

  # Labels
  for (i in seq_len(p)) {
    width <- graphics::strwidth(labels[i], cex = label.cex)
    cex <- if (width > 1.7 * radius) label.cex * 1.7 * radius / width else label.cex
    graphics::text(xy[i, 1], xy[i, 2], labels[i], cex = cex)
  }
  invisible(xy)
}

######################
### SIMULATED DATA ###
######################

#@DATA@

###############
### RESULTS ###
###############

items <- colnames(data)

# Population network
population_correlation <- loadings %*% factor_correlations %*% t(loadings)
diag(population_correlation) <- 1
population_network <- -cov2cor(solve(population_correlation))
diag(population_network) <- 0
dimnames(population_network) <- list(items, items)

# Sample network (EBICglasso) and Walktrap communities
ega <- suppressMessages(EGA(data, model = "glasso", algorithm = "walktrap", plot.EGA = FALSE))
sample_network <- ega$network
diag(sample_network) <- 0
walktrap <- walktrap_reference(list(network = sample_network, wc = ega$wc[items]))

# Walk-Ov
network_loadings <- suppressMessages(net.loads(A = sample_network, wc = ega$wc[items], loading.method = "revised", ordered = "variable"))$std
walkov <- walkov_cover(sample_network, ega$wc[items])

# WOS
score <- prepare_scaled_orm_score(sample_network)
wos <- if (wos_unidimensional(ega)) list(items) else optimize_orm_cover(items, walktrap, score, sample_network)
names(wos) <- seq_along(wos)

# Number of communities, overlapping items, Omega and Qorm
communities <- list(WOS = wos, "Walk-Ov" = walkov, Walktrap = walktrap)
overlapping_items <- function(cover) {
  overlap <- items[vapply(items, function(x) sum(vapply(cover, function(g) x %in% g, logical(1))) > 1, logical(1))]
  if (length(overlap)) paste(overlap, collapse = ", ") else "None"
}
results <- data.frame(
  Method = names(communities),
  Communities = lengths(communities),
  OverlappingItems = vapply(communities, overlapping_items, character(1)),
  Omega = vapply(communities, function(cover) omega_index(true_communities, cover, items), numeric(1)),
  Qorm = vapply(communities, function(cover) score(cover) / (2 * length(items)), numeric(1)),
  row.names = NULL)

cat("\nTrue overlapping items:", overlapping_items(true_communities), "\n\n")
print(transform(results, Omega = sprintf("%.3f", Omega), Qorm = sprintf("%.5f", Qorm)), row.names = FALSE)

# Plot the networks
layout <- qgraph::qgraph(sample_network, layout = "spring", DoNotPlot = TRUE)$layout
plot_network <- function(network, cover, colors, title) {
  plotOverlap(network, unname(cover), layout = layout, colors = colors, edge.width = 4,
              positive = '#57788F', negative = '#B24E61', main = title)
}
par(mfrow = c(2, 2))
plot_network(population_network, true_communities, community_palette(length(true_communities)), "Population (true communities)")
for (method in names(communities)) {
  plot_network(sample_network, communities[[method]], cover_colors(communities[[method]], true_communities), method)
}
par(mfrow = c(1, 1))
