### Overlap-Reward Modularity

# Overlap penalty tau: the median network loading, in the Study 1 pilot, of a
# factor cross-loading of .32 (Costello & Osborne, 2005).
qorm_tau <- .246
# Reward contribution lambda (Study 1 pilot).
qorm_lambda <- 4
# Floor of 1 in the radicand of the network loading denominator, applied to
# all loadings.
qorm_floor <- "all"

qorm_settings <- function() list(tau = qorm_tau, lambda = qorm_lambda)

#' Overlap-Reward Modularity (Qorm)
#'
#' @description
#' Computes the Overlap-Reward Modularity (\eqn{Q_{ORM}}) of a community
#' assignment in a partial correlation network (Epskamp & Fried, 2018).
#' \eqn{Q_{ORM} = Q_p + R_{over}}, where \eqn{Q_p} is the traditional
#' modularity computed from the primary community assignments, in which each overlapping
#' node is assigned to the community to which it provides the most
#' node-specific modularity contribution. \eqn{R_{over}} is a reward given when
#' nodes that are strongly (conditionally) associated with one or more
#' secondary communities are considered overlapping (Santiago et al., 2026).
#'
#' @details
#' For each secondary community, the reward is the overlapping-as-member loading (the network
#' loading of the node if it were assigned exclusively to that community)
#' minus the overlap penalty \eqn{\tau} and the expected leakage (the loading
#' expected solely from the associations between the node's communities),
#' weighted by the reward contribution \eqn{\lambda}. The misplacement penalty
#' \eqn{\mu} penalises assignments in which a non-overlapping node loads more
#' strongly on another community than on its own. Without overlapping nodes,
#' \eqn{Q_{ORM}} equals the traditional modularity.
#'
#' @param W Matrix. Partial correlation network, with the item names as row
#'   and column names and zeros on the diagonal
#' @param C List. Community assignment, with one character vector of item
#'   names per community. Items in no community are treated as single-item
#'   communities
#' @param tau Numeric (length = 1). Overlap penalty \eqn{\tau}.
#'   Defaults to \code{0.246}
#' @param lambda Numeric (length = 1). Reward contribution \eqn{\lambda}.
#'   Defaults to \code{4}
#'
#' @return Returns a list (printed as the \eqn{Q_{ORM}} value only) containing:
#' \item{Qorm}{Overlap-Reward Modularity \eqn{Q_{ORM}}}
#' \item{Qp}{Modularity of the primary community assignments \eqn{Q_p}}
#' \item{Rover}{Overlap reward \eqn{R_{over}}}
#' \item{overlapping_as_member}{Overlapping-as-member loadings term of \eqn{R_{over}}}
#' \item{overlap_penalty}{Overlap penalty term of \eqn{R_{over}}}
#' \item{expected_leakage}{Expected leakage term of \eqn{R_{over}}}
#' \item{misplacement_penalty}{Misplacement penalty term of \eqn{R_{over}}}
#' \item{primary}{Primary community of each node}
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @references
#' \emph{Overlap-Reward Modularity} \cr
#' Santiago, P. H. R., Sawyer, A., Quintero, A., & Jamieson, L. (2026).
#' Development of the Walktrap-Guided Overlap Search for overlapping community
#' detection in psychological networks: a Monte Carlo simulation study.
#' \emph{PsyArXiv}.
#'
#' \emph{Partial correlation networks} \cr
#' Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
#' correlation networks. \emph{Psychological Methods}, \emph{23}(4), 617--634.
#'
#' @examples
#' # Population network of a two-factor model (V4 overlapping)
#' Lambda <- cbind(F1 = c(.6, .6, .6, .6, 0, 0, 0, 0),
#'                 F2 = c(0, 0, 0, .4, .6, .6, .6, .6))
#' R <- Lambda %*% t(Lambda); diag(R) <- 1
#' W <- -cov2cor(solve(R)); diag(W) <- 0
#' dimnames(W) <- list(paste0("V", 1:8), paste0("V", 1:8))
#'
#' # Qorm without overlap
#' Qorm(W, list(paste0("V", 1:4), paste0("V", 5:8)))
#'
#' # Qorm with V4 overlapping
#' fit <- Qorm(W, list(paste0("V", 1:4), paste0("V", 4:8)))
#' fit
#'
#' # Overlap reward
#' fit$Rover
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Load data
#' X <- lavaan::HolzingerSwineford1939[, paste0("x", 1:9)]
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Qorm of the WOS community assignment
#' Qorm(fit$network, fit$communities)
#' @export
Qorm <- function(W, C, tau = 0.246, lambda = 4) {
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
  for (value in list(tau = tau, lambda = lambda)) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0) {
      stop("tau and lambda must be finite, nonnegative numbers.")
    }
  }
  result <- if (!any(W != 0)) list(Qorm = NA_real_) else
    prepare_qorm_r(W, tau, lambda)(qorm_membership(C, nodes), details = TRUE)
  structure(result, class = "Qorm")
}

#' @export
print.Qorm <- function(x, ...) {
  print(x$Qorm, ...)
  invisible(x)
}

# Community membership matrix (nodes x communities); nodes in no community
# become single-node communities.
qorm_membership <- function(assignment, nodes) {
  if (is.matrix(assignment)) return(assignment)
  unassigned <- setdiff(nodes, unlist(assignment, use.names = FALSE))
  complete <- c(assignment, as.list(unassigned))
  vapply(complete, function(g) nodes %in% g, logical(length(nodes)))
}

# Prepare the network for repeated scoring during the WOS search, with the C++
# scorer (src/Qorm.cpp). Qorm() uses the R version, prepare_qorm_r(), which
# also returns the terms of Qorm; both give the same value (checked in the
# tests).
prepare_qorm <- function(W, tau = qorm_tau, lambda = qorm_lambda) {
  net <- unname(as.matrix(W))
  diag(net) <- 0
  scorer <- qorm_cpp_new(net)
  function(membership) {
    qorm_cpp_score(scorer, 1 * (unname(as.matrix(membership)) > 0), tau, lambda)[1L]
  }
}

prepare_qorm_r <- function(W, tau = qorm_tau, lambda = qorm_lambda) {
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
      found <- tryCatch(suppressMessages(EGAnet::net.loads(named, stats::setNames(primary, labels),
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
    assignment <- 1 * (unname(as.matrix(membership)) > 0)
    if (nrow(assignment) != n) stop("The membership matrix needs one row per item.")
    if (any(rowSums(assignment) == 0)) stop("Every item needs at least one community.")
    K <- ncol(assignment)
    memberships <- rowSums(assignment)
    overlaps <- which(memberships > 1)
    primary <- max.col(assignment, ties.method = "first")
    if (length(overlaps)) {
      # Primary community assignment: each overlapping node is assigned to the
      # community to which it provides the most node-specific modularity
      # contribution.
      contribution <- B %*% assignment
      first <- apply(assignment > 0, 2L, function(x) which(x)[1L])
      for (i in overlaps) {
        held <- which(assignment[i, ] > 0)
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
      for (i in overlaps) {
        held <- which(assignment[i, ] > 0)
        for (h in setdiff(held, primary[i])) {
          # Overlapping-as-member loading: the node is temporarily assigned
          # exclusively to the secondary community.
          moved <- primary; moved[i] <- h
          if (!coreless[h]) loading <- loading + loadings(moved, K, floored = qorm_floor != "none")[i, h]
          others <- setdiff(held, h)
          # Expected leakage.
          expected <- expected + sum(ifelse(own[others] > 0, L[i, others] / own[others], 0) * back[others, h])
        }
      }
      # Misplacement penalty: non-overlapping nodes with a higher loading on
      # another community than on their own.
      single <- which(memberships == 1)
      if (K > 1L && length(single)) {
        primary_loading <- L[cbind(single, primary[single])]
        elsewhere <- L[single, , drop = FALSE]
        elsewhere[cbind(seq_along(single), primary[single])] <- -Inf
        misplaced <- sum(pmax(0, apply(elsewhere, 1L, max) - primary_loading))
      }
    }
    # Q_ORM = Q_p + R_over, with R_over = lambda / 2J x [sum (eta' - tau - epsilon) - mu]
    overlap <- lambda * (loading - tau * extra - expected - misplaced) / (2 * n)
    value <- modularity + overlap
    if (!details) return(value)
    list(Qorm = value, Qp = modularity, Rover = overlap,
         overlapping_as_member = lambda * loading / (2 * n),
         overlap_penalty = lambda * tau * extra / (2 * n),
         expected_leakage = lambda * expected / (2 * n),
         misplacement_penalty = lambda * misplaced / (2 * n),
         primary = primary)
  }
}

# WOS uses 2n times Qorm.
prepare_wos_score <- function(W, tau = qorm_tau, lambda = qorm_lambda) {
  nodes <- rownames(W)
  score <- prepare_qorm(W, tau, lambda)
  function(assignment) 2 * length(nodes) * score(qorm_membership(assignment, nodes))
}
