###############################################################
### Qorm: quality of an overlapping cover of a network      ###
### Modularity + standardized network loadings              ###
###############################################################

# Shared by WOS, the Shiny app and the simulation studies (R only).
#
# Qorm(cover) = Q(P) + lambda / (2n) x [ sum over extra memberships of
#                 (|L_ih| - c - beta x E_ih)
#               - mu x sum over pure items j of max(0, L_j,other - L_j,own) ]
#
# P      Primary partition. An item with one membership keeps it; an
#        overlapping item is placed in the community, among its own, where it
#        adds the most modularity (sum of B_ij over that community's members);
#        ties go to the community whose first member comes first, so P does not
#        depend on the order of the communities. Q(P) is the modularity of |W|
#        on P.
# L_ih   Revised standardized network loading of item i on community h
#        (EGAnet::net.loads), computed on P, as in Walk-Ov, then floored:
#        multiplied by min(1, T_h)^(1/ln 2m_h), where T_h is the sum of h's
#        members' unstandardized within loadings and m_h its size. EGAnet
#        divides by T_h^(1/ln 2m_h); the floor makes that divisor 1 when
#        T_h < 1, so a weak community cannot give strong loadings. The floor
#        is applied after EGAnet, whose loadings are not changed.
# |L_ih| in the reward is the guest-as-member loading: i's loading on h
#        computed on P with i moved into h (i counted in h's total), so an
#        item's own ties enter the divisor and the reward cannot exceed a
#        member's loading. E_ih and the misplacement term use L on P.
# c      Loading cutoff for an extra membership: the net loading a secondary
#        factor loading of .32 (Tabachnick & Fidell, 2007) produces in population
#        networks (median over factor correlations 0, .40, .70 and primary
#        loadings .40-.70).
# E_ih   Expected leakage: the loading on h that i's other communities g
#        already produce through the correlation between g and h,
#        sum over g of (L_ig / own_g) x back_gh, where own_g is the mean own
#        loading of g's pure items and back_gh their mean loading on h.
# mu     Misplacement penalty: a pure item that loads more on another
#        community than on its own costs the difference (it stops a cover
#        from thinning a community to inflate the loadings onto it).
#
# The overlap term (and so the misplacement penalty) is counted only when the
# cover has an overlap: for every non-overlapping partition Qorm equals the
# modularity Q. A community with fewer than two primary members has no core
# for network loadings, so every loading on it is 0: a membership in it earns
# no reward and still pays c (and any leakage), so Qorm is defined for every
# cover of a network with edges. Values
# chosen in the Study 1 pilot (all alternatives, tuned on replications 1-5 and
# checked on 6-10).

qorm_c <- .246
qorm_beta <- 1
qorm_lambda <- 4
qorm_mu <- 1
# Floor on every loading Qorm uses ("all"; "guest" floors only the reward,
# "none" turns it off). Qorm.cpp floors every loading.
qorm_floor <- "all"

# The settings as one list (recorded with simulation results).
qorm_settings <- function() list(c = qorm_c, beta = qorm_beta, lambda = qorm_lambda, mu = qorm_mu)

# Membership matrix from a list cover; unassigned items become singletons.
qorm_membership <- function(cover, nodes) {
  if (is.matrix(cover)) return(cover)
  unassigned <- setdiff(nodes, unlist(cover, use.names = FALSE))
  complete <- c(cover, as.list(unassigned))
  vapply(complete, function(g) nodes %in% g, logical(length(nodes)))
}

# Returns a function that scores an n x K membership matrix (logical or 0/1).
# W is a symmetric partial-correlation network; its diagonal is ignored.
# After qorm_enable_cpp() (Simulation Studies 1 and 2) it scores with Qorm.cpp
# (same values); details = TRUE always uses the R version.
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
        # EGAnet labels communities "01", "02", ... once there are ten or more.
        index <- suppressWarnings(as.integer(colnames(found$std)))
        keep <- !is.na(index) & index >= 1L & index <= K
        L[, index[keep]] <- abs(found$std[labels, keep, drop = FALSE])
        raw[, index[keep]] <- abs(found$unstd[labels, keep, drop = FALSE])
      }
      L[!is.finite(L)] <- 0
      # Floor factor per community (outside EGAnet's formula): min(1, T_h)^(1/ln 2m_h).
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
      # Home: the held community where i adds the most modularity with the
      # community's members; ties go to the community whose first member comes
      # first (independent of the order of the communities).
      contribution <- B %*% cover
      first <- apply(cover > 0, 2L, function(x) which(x)[1L])
      for (i in overlaps) {
        held <- which(cover[i, ] > 0)
        top <- held[contribution[i, held] >= max(contribution[i, held]) - 1e-12]
        primary[i] <- top[which.min(first[top])]
      }
    }
    modularity <- sum(B * outer(primary, primary, "==")) / total
    # A community with fewer than two primary members has no core for network
    # loadings: loadings on it are 0 (same in Qorm.cpp).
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
          # Guest as a member: i's loading on h on the primary partition with
          # i moved into h (same revised loadings, i counted in h's total).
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

# 2n x Qorm for list covers: the scale WOS searches on (C++ after qorm_enable_cpp()).
prepare_scaled_orm_score <- function(W, c = qorm_c, beta = qorm_beta,
                                        lambda = qorm_lambda, mu = qorm_mu) {
  nodes <- rownames(W)
  score <- prepare_qorm(W, c, beta, lambda, mu)
  function(cover) 2 * length(nodes) * score(qorm_membership(cover, nodes))
}

# C++ scoring (Qorm.cpp) for Simulation Studies 1 and 2 (the app and OverTools use R). Compiles Qorm.cpp with Rcpp,
# then checks it against the R version on random covers before using it.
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

# W is a named partial-correlation matrix with zero diagonal.
# C is a list of communities, each a character vector of node names.
# Nodes omitted from C are treated as singletons.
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
