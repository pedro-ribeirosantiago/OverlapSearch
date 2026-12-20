# WOS search and Qorm in C++ for the app. Source after Qorm.R and WOS.R.
# Compiles Qorm.cpp and WOS-search.cpp together; qorm_enable_cpp() checks the scores against Qorm.R. Without Rcpp,
# a compiler or the .cpp files, the app uses Qorm.R and WOS.R, with the same results (about 20 times slower).
wos_vns_r <- wos_vns
wos_best_bipartition_r <- wos_best_bipartition
qorm_cpp_ready <- local({
  files <- c(model_dependency('Qorm.cpp'), 'WOS-search.cpp')
  all(file.exists(files)) && requireNamespace('Rcpp', quietly=TRUE) && isTRUE(tryCatch({
    # One folder per version of the code: opening the app again in the same R session reuses the compiled code
    # (compiling it again would unload the copy still in use, which crashes R).
    folder <- file.path(tempdir(), paste0('app-cpp-', paste(tools::md5sum(files), collapse='-')))
    if (!dir.exists(folder)) {
      dir.create(folder)
      writeLines(unlist(lapply(files, readLines, warn=FALSE)), file.path(folder, 'Qorm.cpp'))
    }
    qorm_enable_cpp(folder)
  }, error=function(e) FALSE))
})
message('WOS search and Qorm: ', if (qorm_cpp_ready) 'C++' else 'R (C++ not available)')

if (qorm_cpp_ready) {
  # Same arguments and result as wos_vns() in WOS.R. The C++ search scores covers itself, on W with the Qorm
  # settings; if `score` gives the final cover another value, the R search is used.
  wos_vns <- function(nodes, reference, score, W, max_extra=wos_max_extra, budget=wos_budget,
                      shakes=wos_shakes, seed=1L) {
    n <- length(nodes)
    net <- unname(as.matrix(W)[nodes, nodes])
    diag(net) <- 0
    A <- abs(net)
    strength <- rowSums(A)
    active <- strength > 0
    if (n > 64L || !any(active)) return(wos_vns_r(nodes, reference, score, W, max_extra, budget, shakes, seed))
    if (!is.null(seed)) {
      had_seed <- exists('.Random.seed', envir=globalenv(), inherits=FALSE)
      if (had_seed) old_seed <- get('.Random.seed', envir=globalenv())
      on.exit(if (had_seed) assign('.Random.seed', old_seed, envir=globalenv())
              else rm('.Random.seed', envir=globalenv()), add=TRUE)
      set.seed(seed)
    }
    start <- matrix(vapply(reference, function(g) nodes %in% g, logical(n)), nrow=n) & active
    missing <- which(active & rowSums(start) == 0L)
    if (length(missing)) start <- cbind(start, vapply(missing, function(i) seq_len(n) == i, logical(n)))
    # One scorer per network: it remembers the loadings of partitions already seen.
    if (!identical(fast_search_state$net, net)) {
      fast_search_state$scorer <- qorm_cpp_env$qorm_cpp_new(net)
      fast_search_state$net <- net
    }
    found <- qorm_cpp_env$wos_cpp_vns(fast_search_state$scorer, start, A - outer(strength, strength) / sum(strength),
      active, 1L + max_extra, budget, shakes, qorm_c, qorm_beta, qorm_lambda, qorm_mu, wos_tolerance, wos_not_computed)
    cover <- lapply(seq_len(ncol(found$M)), function(k) nodes[found$M[, k]])
    if (!isTRUE(all.equal(score(cover), found$value, tolerance=1e-10)))
      return(wos_vns_r(nodes, reference, score, W, max_extra, budget, shakes, seed))
    align_to_reference(cover, reference)
  }
  fast_search_state <- new.env()
  wos_best_bipartition <- function(members, B) {
    m <- length(members)
    if (m < wos_split_sizes[1L] || m > wos_split_sizes[2L]) return(NULL)
    qorm_cpp_env$wos_cpp_bipartition(members, B)
  }
}
