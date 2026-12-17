###############################################################
### Data generation shared by the Shiny app, Study 1 and    ###
### Study 2                                                 ###
###############################################################

# Design adapted from Christensen et al. (2021) and Santiago et al. (2022), with
# one change: each overlapping item has its primary loading and exactly ONE
# secondary loading of .40 on a randomly chosen other factor (at most one
# overlapping community per item). Items and secondary factors are chosen by
# position, never by matching loading values, so a .40 secondary loading is
# also correct when the primary loading is .40.

# Simulation design shared by Study 1, Study 2 and the app (Santiago et al.,
# 2022, with primary loadings .40/.50/.60 and N = 5,000 added).
design.data.types <- c("Continuous", "Ordinal", "Dichotomous")
design.primary.loadings <- c(.40, .50, .60)
design.overlap <- c(0, .125, .25)          # nominal proportion of overlapping items
design.items.per.factor <- c(4L, 8L)
design.sample.sizes <- c(300L, 500L, 1000L, 5000L)
design.factors <- c(2L, 4L)
design.factor.correlations <- c(0, .50, .70)

generator.cross <- .40          # secondary (cross-) loading of overlapping items
generator.crosssd <- .05        # SD of the noise loadings on all other factors
generator.max.communality <- .90  # communality limit for every item, overlapping or not
generator.max.redraws <- 100L   # samples redrawn when the estimated network is empty

# Santiago et al. (2022): with 2 factors and 8 items per factor, 25% overlap is
# reduced to 12.5%.
actual.overlap <- function(nfac, nvar, ncross) {
  ifelse(nfac == 2 & nvar == 8 & ncross == .25, .125, ncross)
}

# Substantive communality of an overlapping item (primary + one secondary).
overlap.communality <- function(load, corf, cross = generator.cross) {
  load^2 + cross^2 + 2 * corf * load * cross
}

# A design is feasible if overlapping items stay within the communality limit.
feasible.design <- function(load, corf, ncross, cross = generator.cross) {
  ncross == 0 | overlap.communality(load, corf, cross) <= generator.max.communality
}

# Population factor model, correlation matrix and partial-correlation network.
population.model <- function(nvar, nfac, load, ncross, corf, cross = generator.cross,
                             crosssd = generator.crosssd,
                             max.communality = generator.max.communality) {
  ncross <- actual.overlap(nfac, nvar, ncross)
  if (!feasible.design(load, corf, ncross, cross)) {
    stop(sprintf("Infeasible design: an item loading %.2f and %.2f on factors correlated %.2f has communality %.3f.",
                 load, cross, corf, overlap.communality(load, corf, cross)), call. = FALSE)
  }
  J <- nvar * nfac
  items <- paste0("V", seq_len(J))
  primary <- rep(seq_len(nfac), each = nvar)
  FCOR <- matrix(corf, nfac, nfac)
  diag(FCOR) <- 1
  repeat {
    membership <- matrix(FALSE, J, nfac, dimnames = list(items, NULL))
    membership[cbind(seq_len(J), primary)] <- TRUE
    SATF <- load * membership
    # Spread overlapping items across primary factors in rotation from a random
    # starting factor; pick each item and its one secondary factor at random.
    available <- split(seq_len(J), primary)
    totcross <- as.integer(round(ncross * J))
    if (totcross > 0L && nfac > 1L) {
      first <- sample.int(nfac, 1L)
      for (g in rep(c(seq.int(first, nfac), seq_len(first - 1L)), length.out = totcross)) {
        position <- sample.int(length(available[[g]]), 1L)
        item <- available[[g]][position]
        available[[g]] <- available[[g]][-position]
        other <- setdiff(seq_len(nfac), g)
        secondary <- other[sample.int(length(other), 1L)]
        membership[item, secondary] <- TRUE
        SATF[item, secondary] <- cross
      }
    }
    overlapping <- rowSums(membership) > 1L
    # Noise loadings on all other factors, redrawn per item until its
    # communality is within the limit.
    for (i in seq_len(J)) {
      noise <- which(!membership[i, ])
      repeat {
        SATF[i, noise] <- rnorm(length(noise), 0, crosssd)
        loading <- SATF[i, ]
        if (sum(loading * (FCOR %*% loading)) <= max.communality) break
      }
    }
    R <- SATF %*% FCOR %*% t(SATF)
    diag(R) <- 1
    if (all(eigen(R, symmetric = TRUE, only.values = TRUE)$values > 0)) break
  }
  dimnames(R) <- list(items, items)
  dimnames(SATF) <- list(items, paste0("F", seq_len(nfac)))
  W <- -cov2cor(chol2inv(chol(R)))
  diag(W) <- 0
  dimnames(W) <- list(items, items)
  list(W = W, R = R, membership = membership, primary = primary,
       loadings = SATF, factor.correlation = FCOR,
       overlap.items = items[overlapping],
       communities = lapply(seq_len(nfac), function(z) items[membership[, z]]))
}

# Sample of n rows from the population correlation matrix R. Rows are drawn one
# after another, so the first n rows of a larger draw equal a smaller draw.
simulate.sample <- function(R, n, type = "Continuous") {
  J <- ncol(R)
  Z <- matrix(rnorm(n * J), nrow = n, byrow = TRUE)
  X <- as.data.frame(Z %*% chol(R))
  colnames(X) <- colnames(R)
  ordmat <- NA
  if (type != "Continuous") {
    cuts <- if (type == "Dichotomous") .5 else c(.2, .4, .6, .8)
    marginal <- replicate(J, cuts, simplify = FALSE)
    # GenOrd 2.1.0 tests as.integer(Inf) for the normal copula. Ignore
    # only this contord warning and check both outputs for invalid values.
    withCallingHandlers({
      ordmat <- GenOrd::contord(marginal, R)
      if (any(!is.finite(ordmat))) stop("Invalid discrete correlation matrix.")
      X <- as.data.frame(GenOrd::ordsample(n = n, marginal = marginal, Sigma = ordmat,
                                          support = list(), Spearman = FALSE))
      if (any(!is.finite(as.matrix(X)))) stop("Invalid discrete sample.")
    }, warning = function(w) {
      if (identical(conditionMessage(w), "NAs introduced by coercion to integer range") &&
          deparse1(conditionCall(w)[[1L]]) %in% c("contord", "GenOrd::contord")) {
        invokeRestart("muffleWarning")
      }
    })
    colnames(X) <- colnames(R)
  }
  list(data = X, ordmat = ordmat)
}

# Seed of the k-th redraw of a sample (k = 0 is the first draw).
redraw.seed <- function(seed, k) (seed + 104729 * k) %% .Machine$integer.max

# One simulated data set. The population model is drawn from `seed`; the
# sample follows it in the same stream (redraw = 0) or, for redraw k > 0, from
# redraw.seed(seed, k) with the same population.
# Returns list(data, loadings, factor correlations, overlapping items,
#              communities, population correlation matrix, ordinal matrix).
data.gen <- function(nvar, nfac, n, load, ncross, crosssd = generator.crosssd, corf,
                     seed, type = "Continuous", cross = generator.cross, redraw = 0L) {
  set.seed(seed)
  model <- population.model(nvar, nfac, load, ncross, corf, cross, crosssd)
  if (redraw > 0L) set.seed(redraw.seed(seed, redraw))
  s <- simulate.sample(model$R, n, type)
  list(s$data, model$loadings, model$factor.correlation, model$overlap.items,
       model$communities, model$R, s$ordmat)
}

# Rule for every simulation: if the estimated network has no edges, the sample
# is simulated again (same population, next redraw seed). `estimate` maps a
# data set to a fit whose $network is the estimated network.
# Returns the data set, the fit and the number of redraws.
data.gen.nonempty <- function(..., estimate, max.redraws = generator.max.redraws) {
  for (k in 0:max.redraws) {
    d <- data.gen(..., redraw = k)
    fit <- estimate(d[[1L]])
    network <- fit$network
    diag(network) <- 0
    if (all(is.finite(network)) && any(network != 0)) {
      return(list(generated = d, fit = fit, redraws = k))
    }
  }
  stop("The estimated network was empty in ", max.redraws + 1L, " samples.", call. = FALSE)
}
