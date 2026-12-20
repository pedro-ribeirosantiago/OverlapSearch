### Overlap-reward modularity

# Substantive factor cross-loading threshold of .32 (Costello & Osborne, 2005).
# The corresponding median network loading in the Study 1 pilot defines tau.
qorm_c <- .246
qorm_beta <- 1
qorm_lambda <- 4
qorm_mu <- 1
# The minimum divisor is 1 for all loadings.
qorm_floor <- "all"

qorm_settings <- function() list(c = qorm_c, beta = qorm_beta, lambda = qorm_lambda, mu = qorm_mu)

# Community membership matrix
qorm_membership <- function(cover, nodes) {
  if (is.matrix(cover)) return(cover)
  unassigned <- setdiff(nodes, unlist(cover, use.names = FALSE))
  complete <- c(cover, as.list(unassigned))
  vapply(complete, function(g) nodes %in% g, logical(length(nodes)))
}

# Prepare the network for repeated scoring.
prepare_qorm <- function(W, c = qorm_c, beta = qorm_beta, lambda = qorm_lambda,
                           mu = qorm_mu) {
  slow <- prepare_qorm_r(W, c, beta, lambda, mu)
  if (!exists("qorm_cpp_new", envir = qorm_cpp_env, inherits = FALSE)) return(slow)
  net <- unname(as.matrix(W))
  diag(net) <- 0
  scorer <- qorm_cpp_env$qorm_cpp_new(net)
  score_cpp <- qorm_cpp_env$qorm_cpp_score
  function(membership, details = FALSE) {
    if (details) return(slow(membership, details = TRUE))
    score_cpp(scorer, 1 * (unname(as.matrix(membership)) > 0), c, beta, lambda, mu)[1L]
  }
}

prepare_qorm_r <- function(W, c = qorm_c, beta = qorm_beta, lambda = qorm_lambda,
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
    key <- paste0(K, ":", paste(primary, collapse = ","))  # same primaries can come with different K
    if (is.null(saved[[key]])) {
      L <- raw <- matrix(0, n, K)
      found <- tryCatch(suppressMessages(EGAnet::net.loads(named, setNames(primary, labels),
                                                           loading.method = "revised")),
                        error = function(e) NULL)
      if (!is.null(found)) {
      # EGAnet pads community labels with zeros.
        index <- suppressWarnings(as.integer(colnames(found$std)))
        keep <- !is.na(index) & index >= 1L & index <= K
        L[, index[keep]] <- abs(found$std[labels, keep, drop = FALSE])
        raw[, index[keep]] <- abs(found$unstd[labels, keep, drop = FALSE])
      }
      L[!is.finite(L)] <- 0
      # Apply the floor after standardisation.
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
    # Select the primary community by its modularity contribution.
      contribution <- B %*% cover
      first <- apply(cover > 0, 2L, function(x) which(x)[1L])
      for (i in overlaps) {
        held <- which(cover[i, ] > 0)
        top <- held[contribution[i, held] >= max(contribution[i, held]) - 1e-12]
        primary[i] <- top[which.min(first[top])]
      }
    }
    modularity <- sum(B * outer(primary, primary, "==")) / total
    # Set loadings to zero for communities with fewer than two primary members.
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
      # Modularity change (times 2w / 2) from merging communities h and g:
      # cross[h, g] is the sum of B between their primary members.
      size <- tabulate(primary, K)
      P <- 1 * outer(primary, seq_len(K), "==")
      cross <- crossprod(P, B %*% P)
      for (i in overlaps) {
        held <- which(cover[i, ] > 0)
        for (h in setdiff(held, primary[i])) {
      # Temporarily assign the node exclusively to the secondary community.
          moved <- primary; moved[i] <- h
          if (!coreless[h]) {
            guest <- loadings(moved, K, floored = qorm_floor != "none")[i, h]
      # Merger cap: the loading on h is capped at its value after h is merged with
      # any community the node does not belong to, when that merger raises modularity.
            for (g in which(cover[i, ] == 0 & size > 0)) {
              if (2 * cross[h, g] <= 1e-12 * total) next
              merged <- moved; merged[primary == g] <- h
              guest <- min(guest, loadings(merged, K, floored = qorm_floor != "none")[i, h])
            }
            loading <- loading + guest
          }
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

# WOS uses 2n times Qorm.
prepare_scaled_orm_score <- function(W, c = qorm_c, beta = qorm_beta,
                                        lambda = qorm_lambda, mu = qorm_mu) {
  nodes <- rownames(W)
  score <- prepare_qorm(W, c, beta, lambda, mu)
  function(cover) 2 * length(nodes) * score(qorm_membership(cover, nodes))
}

# Check the C++ scores against the R implementation.
qorm_cpp_env <- new.env()
qorm_enable_cpp <- function(folder = getwd(), cache = file.path(tempdir(), "qorm-cpp")) {
  tools <- "/Library/Developer/CommandLineTools"
  if (Sys.info()[["sysname"]] == "Darwin" && !nzchar(Sys.getenv("DEVELOPER_DIR")) && dir.exists(tools)) {
    Sys.setenv(DEVELOPER_DIR = tools)
    on.exit(Sys.unsetenv("DEVELOPER_DIR"), add = TRUE)
  }
  compiled <- new.env()
  Rcpp::sourceCpp(file.path(folder, "Qorm.cpp"), cacheDir = cache, env = compiled)
  set.seed_state <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (!is.null(set.seed_state)) assign(".Random.seed", set.seed_state, envir = .GlobalEnv), add = TRUE)
  set.seed(1)
  n <- 16L
  W <- matrix(runif(n * n, -.1, .35), n)
  W <- (W + t(W)) / 2
  diag(W) <- 0
  scorer <- compiled$qorm_cpp_new(W)
  slow <- prepare_qorm_r(W)
  for (k in 1:50) {
    M <- matrix(0, n, 4)
    M[cbind(seq_len(n), rep(1:4, length.out = n))] <- 1
    M[cbind(sample(n, 4), sample(4, 4, replace = TRUE))] <- 1
    fast <- compiled$qorm_cpp_score(scorer, M, qorm_c, qorm_beta, qorm_lambda, qorm_mu)[1L]
    if (!isTRUE(all.equal(fast, slow(M), tolerance = 1e-10)))
      stop("Qorm.cpp does not match the R Qorm.")
  }
  list2env(as.list(compiled), envir = qorm_cpp_env)
  invisible(TRUE)
}

# Nodes omitted from the assignment form singleton communities.
Qorm <- function(W, C, c = qorm_c, beta = qorm_beta, lambda = qorm_lambda,
                   mu = qorm_mu, details = FALSE) {
  if (!is.matrix(W) || !is.numeric(W) || nrow(W) != ncol(W) ||
      nrow(W) == 0L || any(!is.finite(W)) || any(diag(W) != 0) ||
      !isSymmetric(unname(W), tol = 1e-12)) {
    stop("W must be a finite, symmetric partial-correlation matrix with zero diagonal.")
  }
  nodes <- rownames(W)
  if (is.null(nodes) || !identical(nodes, colnames(W)) ||
      anyNA(nodes) || any(!nzchar(nodes)) || anyDuplicated(nodes)) {
    stop("W must have matching, unique row and column names.")
  }
  if (!is.list(C) || !all(vapply(C, function(group) {
    is.character(group) && length(group) > 0L && all(group %in% nodes) &&
      !anyDuplicated(group)
  }, logical(1)))) {
    stop("C must be a list of nonempty communities containing distinct node names from W.")
  }
  if (!any(W != 0)) return(NA_real_)
  prepare_qorm(W, c, beta, lambda, mu)(qorm_membership(C, nodes), details = details)
}
