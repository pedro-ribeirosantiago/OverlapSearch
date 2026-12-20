# Faster WOS search: C++ copies of wos_vns() and wos_best_bipartition() from WOS.R.
# WOS.R stays the definition of the search; WOS-search.cpp repeats its moves, order, ties,
# budget and random numbers, and is compiled together with Qorm.cpp (it uses the same Qorm
# scorer, with the merger cap). Source after Qorm.R and WOS.R, then call
# wos_enable_cpp(folder): it checks the C++ search against WOS.R on random networks and only
# then replaces wos_vns() and wos_best_bipartition(). The R versions are kept as
# wos_vns_r() and wos_best_bipartition_r(). A cover whose C++ value differs from `score`,
# or a network with more than 64 items, is searched in R. Source this file into the same
# environment as Qorm.R and WOS.R.

wos_enable_cpp <- function(folder = getwd(), cache = file.path(tempdir(), "wos-cpp"),
                           check = TRUE, envir = parent.frame()) {
  if (exists("wos_vns_r", envir = envir, inherits = FALSE)) return(invisible(TRUE))
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(folder, c("Qorm.cpp", "WOS-search.cpp"))
  code <- file.path(cache, paste0("Qorm-", substr(paste(tools::md5sum(files), collapse = ""), 1, 12)))
  dir.create(code, showWarnings = FALSE)
  writeLines(unlist(lapply(files, readLines, warn = FALSE)), file.path(code, "Qorm.cpp"))
  qorm_enable_cpp(code, cache)             # compiles and checks Qorm against prepare_qorm_r()
  slow_vns <- get("wos_vns", envir = envir)
  slow_split <- get("wos_best_bipartition", envir = envir)
  state <- new.env()

  fast_vns <- function(nodes, reference, score, W, max_extra = wos_max_extra, budget = wos_budget,
                       shakes = wos_shakes, seed = 1L) {
    n <- length(nodes)
    net <- unname(as.matrix(W)[nodes, nodes])
    diag(net) <- 0
    A <- abs(net)
    strength <- rowSums(A)
    active <- strength > 0
    if (n > 64L || !any(active)) return(wos_vns_r(nodes, reference, score, W, max_extra, budget, shakes, seed))
    if (!is.null(seed)) {
      had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
      on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
              else rm(".Random.seed", envir = globalenv()), add = TRUE)
      set.seed(seed)
    }
    start <- matrix(vapply(reference, function(g) nodes %in% g, logical(n)), nrow = n) & active
    missing <- which(active & rowSums(start) == 0L)
    if (length(missing)) start <- cbind(start, vapply(missing, function(i) seq_len(n) == i, logical(n)))
    # One scorer per network: it remembers the loadings of partitions already seen
    if (!identical(state$net, net)) {
      state$scorer <- qorm_cpp_env$qorm_cpp_new(net)
      state$net <- net
    }
    found <- qorm_cpp_env$wos_cpp_vns(state$scorer, start, A - outer(strength, strength) / sum(strength),
      active, 1L + max_extra, budget, shakes, qorm_c, qorm_beta, qorm_lambda, qorm_mu,
      wos_tolerance, wos_not_computed)
    cover <- lapply(seq_len(ncol(found$M)), function(k) nodes[found$M[, k]])
    if (!isTRUE(all.equal(score(cover), found$value, tolerance = 1e-10)))
      return(wos_vns_r(nodes, reference, score, W, max_extra, budget, shakes, seed))
    align_to_reference(cover, reference)
  }
  fast_split <- function(members, B) {
    m <- length(members)
    if (m < wos_split_sizes[1L] || m > wos_split_sizes[2L]) return(NULL)
    qorm_cpp_env$wos_cpp_bipartition(members, B)
  }

  if (check) {
    # Same cover and random-number state as WOS.R on networks like those of the studies
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    set.seed(7)
    for (trial in 1:6) {
      n <- c(8L, 12L, 16L)[(trial - 1L) %% 3L + 1L]
      W <- matrix(runif(n * n, -.08, .1), n)
      groups <- rep(1:2, length.out = n)
      W[outer(groups, groups, "==")] <- W[outer(groups, groups, "==")] + .2
      W <- (W + t(W)) / 2; diag(W) <- 0
      nodes <- paste0("x", seq_len(n)); dimnames(W) <- list(nodes, nodes)
      reference <- split(nodes, groups)
      score <- prepare_scaled_orm_score(W)
      assign("wos_vns_r", slow_vns, envir = envir)
      slow <- optimize_orm_cover(nodes, reference, score, W, seed = trial)
      assign("wos_vns", fast_vns, envir = envir); assign("wos_best_bipartition", fast_split, envir = envir)
      fast <- optimize_orm_cover(nodes, reference, score, W, seed = trial)
      assign("wos_vns", slow_vns, envir = envir); assign("wos_best_bipartition", slow_split, envir = envir)
      rm("wos_vns_r", envir = envir)
      if (!identical(slow, fast)) stop("WOS-search.cpp does not match WOS.R.")
    }
  }
  assign("wos_vns_r", slow_vns, envir = envir)
  assign("wos_best_bipartition_r", slow_split, envir = envir)
  assign("wos_vns", fast_vns, envir = envir)
  assign("wos_best_bipartition", fast_split, envir = envir)
  invisible(TRUE)
}
