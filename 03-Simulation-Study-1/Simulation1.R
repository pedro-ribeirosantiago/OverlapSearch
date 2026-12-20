###############################################################
### Development of the Walktrap-Guided Overlap Search for   ###
### overlapping community detection in psychological        ###
### networks: A Monte Carlo simulation study                ###
### Study 1                                                 ###
### Pedro Henrique Ribeiro Santiago                         ###
### Alyssa Sawyer                                           ###
### Adrian Quintero                                         ###
### Lisa Jamieson                                           ###
###############################################################

# Compares overlap-reward modularity (Qorm) and fuzzy modularity (FuzzyMod).
# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Simulation1.R")
  hit <- paths[basename(paths) == "Simulation1.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
algorithm_dir <- normalizePath(if (file.exists(file.path(here,"Qorm.R"))) here else
  file.path(here, "../02-Algorithms"), winslash="/", mustWork=TRUE)
if (!isTRUE(getOption("study1.define.only"))) {
  dir.create(file.path(here, "Rerun"),showWarnings=FALSE)
  setwd(file.path(here, "Rerun"))
}
source(file.path(algorithm_dir,"Qorm.R"), local = TRUE) #Overlap-reward modularity (Qorm)
if (!isTRUE(getOption("study1.define.only"))) qorm_enable_cpp(algorithm_dir) #Faster C++ version
source(file.path(algorithm_dir,"Ordinal.R"), local = TRUE) #Faster GenOrd for ordinal data, same results

# C++ version of score.alternatives.r() (Simulation1.cpp, compiled together with
# Qorm.cpp); with check = TRUE it must reproduce the R version exactly
study1_cpp <- new.env()
study1_enable_cpp <- function(folder = here, algorithms = algorithm_dir, check = TRUE,
                              cache = file.path(tempdir(), "study1-cpp")) {
  tools <- "/Library/Developer/CommandLineTools"
  if (Sys.info()[["sysname"]] == "Darwin" && !nzchar(Sys.getenv("DEVELOPER_DIR")) && dir.exists(tools)) {
    Sys.setenv(DEVELOPER_DIR = tools)
    on.exit(Sys.unsetenv("DEVELOPER_DIR"), add = TRUE)
  }
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  code <- c(readLines(file.path(algorithms, "Qorm.cpp")), readLines(file.path(folder, "Simulation1.cpp")))
  target <- file.path(cache, "Study1Scores.cpp")
  if (!file.exists(target) || !identical(code, readLines(target))) writeLines(code, target)
  compiled <- new.env()
  Rcpp::sourceCpp(target, cacheDir = cache, env = compiled)
  if (check) {
    saved <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv)
    on.exit(if (is.null(saved)) rm(".Random.seed", envir = .GlobalEnv) else
      assign(".Random.seed", saved, envir = .GlobalEnv), add = TRUE)
    set.seed(1)
    z <- data.gen.population(4L, 2L, .5, .25, .5, cross, crosssd, max.communality)
    edits <- unlist(lapply(make_alternatives(z$membership, 1L, 20L), `[[`, "edits"), recursive = FALSE)
    net <- unname(z$W)
    diag(net) <- 0
    fast <- compiled$study1_score_alternatives(net, z$W, z$membership, edits, max.memberships,
                                               qorm_c, qorm_beta, qorm_lambda, qorm_mu)
    if (!identical(fast, score.alternatives.r(z$W, z$membership, edits)))
      stop("The C++ scores differ from score.alternatives.r(). Scoring stays in R.", call. = FALSE)
  }
  study1_cpp$study1_score_alternatives <- compiled$study1_score_alternatives
  invisible(TRUE)
}

################################
### DATA GENERATION FUNCTION ###
################################

# Adapted from Christensen et al. (2021) and Santiago et al. (2022)

design.data.types <- c("Continuous", "Ordinal", "Dichotomous") #Variable type
design.primary.loadings <- c(.40, .50, .60) #Primary factor loading
design.overlap <- c(0, .125, .25) #Proportion of overlapping items
design.items.per.factor <- c(4L, 8L) #Number of variables per factor
design.sample.sizes <- c(300L, 500L, 1000L, 5000L) #Sample size
design.factors <- c(2L, 4L) #Number of factors
design.factor.correlations <- c(0, .50, .70) #Factor correlation

generator.cross <- .40 #Cross-loading of overlapping items
generator.crosssd <- .05 #SD of the remaining loadings
generator.max.communality <- .90 #Maximum communality
generator.max.redraws <- 100L #Maximum redraws when the estimated network is empty

# With 2 factors and 8 items per factor, 25% overlap is reduced to 12.5%
actual.overlap <- function(nfac, nvar, ncross) {
  ifelse(nfac == 2 & nvar == 8 & ncross == .25, .125, ncross)
}

# Communality of an overlapping item
overlap.communality <- function(load, corf, cross = generator.cross) {
  load^2 + cross^2 + 2 * corf * load * cross
}

# Check that overlapping items stay within the maximum communality
feasible.design <- function(load, corf, ncross, cross = generator.cross) {
  ncross == 0 | overlap.communality(load, corf, cross) <= generator.max.communality
}

# Population factor model, correlation matrix and network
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
    # Each overlapping item has one cross-loading; factors take turns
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
    # Small random loadings on the remaining factors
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

# Sample of size n from the population correlation matrix
simulate.sample <- function(R, n, type = "Continuous") {
  J <- ncol(R)
  Z <- matrix(rnorm(n * J), nrow = n, byrow = TRUE)
  X <- as.data.frame(Z %*% chol(R))
  colnames(X) <- colnames(R)
  ordmat <- NA
  if (type != "Continuous") {
    cuts <- if (type == "Dichotomous") .5 else c(.2, .4, .6, .8)
    marginal <- replicate(J, cuts, simplify = FALSE)
    ordmat <- GenOrd::contord(marginal, R)
    X <- as.data.frame(GenOrd::ordsample(n = n, marginal = marginal, Sigma = ordmat,
                                         support = list(), Spearman = FALSE))
    colnames(X) <- colnames(R)
  }
  list(data = X, ordmat = ordmat)
}

# Seed of the k-th redraw
redraw.seed <- function(seed, k) (seed + 104729 * k) %% .Machine$integer.max

# Returns the data, loadings, factor correlations, overlapping items,
# communities, population correlation matrix and ordinal matrix
data.gen <- function(nvar, nfac, n, load, ncross, crosssd = generator.crosssd, corf,
                     seed, type = "Continuous", cross = generator.cross, redraw = 0L) {
  set.seed(seed)
  model <- population.model(nvar, nfac, load, ncross, corf, cross, crosssd)
  if (redraw > 0L) set.seed(redraw.seed(seed, redraw))
  s <- simulate.sample(model$R, n, type)
  list(s$data, model$loadings, model$factor.correlation, model$overlap.items,
       model$communities, model$R, s$ordmat)
}

# If the estimated network is empty, the sample is drawn again from the same population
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

data.generator.names <- c(
  "design.data.types", "design.primary.loadings", "design.overlap", "design.items.per.factor",
  "design.sample.sizes", "design.factors", "design.factor.correlations", "generator.cross",
  "generator.crosssd", "generator.max.communality", "generator.max.redraws",
  "actual.overlap", "overlap.communality", "feasible.design", "population.model",
  "simulate.sample", "redraw.seed", "data.gen", "data.gen.nonempty")

###########################
### SIMULATION SETTINGS ###
###########################

iter <- 100L #Number of replications
sample.sizes <- design.sample.sizes #Sample size; integer(0) for the population networks only
discrete.sample.types <- setdiff(design.data.types, "Continuous") #Ordinal and dichotomous data
edit.counts <- 1:4 #Number of edits in the alternative assignments
alternatives.per.edit.count <- 100L #Number of alternatives with 3 and with 4 edits (all are used for 1 and 2)
workers <- 12L #Number of parallel workers
progress.seconds <- 15 #Seconds between progress messages
cross <- generator.cross #Cross-loading
crosssd <- generator.crosssd #SD of the remaining loadings
max.communality <- generator.max.communality #Maximum communality
max.memberships <- 3L #Maximum number of communities per item
tolerance <- 1e-12 #Differences below this value are ties
validation.seed <- 62311497 #Seed
archive.dir <- "simulation-study1-final" #Folder of the saved networks and results

# Population network of one replication
data.gen.population <- function(nvar, nfac, load, ncross, corf,
                     cross, crosssd, max.communality) {
  model <- population.model(nvar, nfac, load, ncross, corf, cross, crosssd, max.communality)
  dimnames(model$membership) <- NULL
  model[c("W", "membership", "primary", "R", "loadings", "factor.correlation")]
}

#########################
### MODULARITY SCORES ###
#########################

# Fuzzy modularity, as in CliquePercolation::FuzzyMod (absolute edge weights,
# belonging coefficients rounded to two decimals)
prepare_fuzzy_cover_score <- function(W) {
  A <- abs(W)
  n <- nrow(A)
  strength <- rowSums(A)
  total <- sum(strength)
  B <- A - outer(strength, strength) / total
  function(cover) {
    membership <- vapply(cover, function(group) seq_len(n) %in% group, logical(n))
    affinity <- vapply(cover, function(group) colSums(A[group, , drop=FALSE]), numeric(n))
    weights <- affinity * membership
    totals <- rowSums(weights)
    has_affinity <- totals > 0
    weights[has_affinity, ] <- weights[has_affinity, , drop=FALSE] / totals[has_affinity]
    # Items without edges to their communities, as in FuzzyMod
    fallback <- which(!has_affinity & seq_len(n) <= ncol(weights))
    weights[fallback, ] <- membership[fallback, , drop=FALSE]
    sum(B * tcrossprod(round(weights, digits=2L))) / total
  }
}

#############################
### ALTERNATIVE EDIT SETS ###
#############################

# All combinations of k items
combinations <- function(items, k) {
  if (k == 0L) return(list(integer()))
  combn(seq_along(items), k, function(indices) items[indices], simplify = FALSE)
}

# Alternatives with nr memberships removed and na memberships added. Each item
# keeps 1 to max_memberships communities, no community is empty and no two
# communities are identical. All are listed if few, otherwise drawn at random.
edit_sets <- function(truth, nr, na, want, max_memberships,
                      enumerate_limit = 1e5, batch = 20000L, max_draws = 2e6) {
  n <- nrow(truth)
  removable <- which(truth)
  addable <- which(!truth)
  if (nr > length(removable) || na > length(addable)) return(list())
  item <- function(cells) (cells - 1L) %% n + 1L
  community <- function(cells) (cells - 1L) %/% n + 1L
  row.sums <- rowSums(truth)
  col.sums <- colSums(truth)
  # Check the number of communities per item and items per community
  check <- function(S) {
    rows <- item(S)
    cols <- community(S)
    change <- ifelse(truth[c(S)], -1L, 1L)
    dim(change) <- dim(S)
    ok <- rep(TRUE, nrow(S))
    for (j in seq_len(ncol(S))) {
      dr <- dc <- 0L
      for (k in seq_len(ncol(S))) {
        dr <- dr + change[, k] * (rows[, k] == rows[, j])
        dc <- dc + change[, k] * (cols[, k] == cols[, j])
      }
      memberships <- row.sums[rows[, j]] + dr
      ok <- ok & memberships >= 1L & memberships <= max_memberships & col.sums[cols[, j]] + dc >= 1L
    }
    ok
  }
  # Check that no two communities are identical
  distances <- as.matrix(dist(t(1 * truth), "manhattan"))
  identical.possible <- min(distances[upper.tri(distances)]) <= nr + na
  distinct <- function(S) {
    if (!identical.possible || !nrow(S)) return(rep(TRUE, nrow(S)))
    apply(S, 1L, function(edits) {
      alternative <- truth
      alternative[edits] <- !alternative[edits]
      !anyDuplicated(asplit(alternative, 2L))
    })
  }
  # Combinations of memberships to remove
  R <- if (nr) matrix(removable[combn(length(removable), nr)], ncol = nr, byrow = TRUE) else
    matrix(0L, 1L, 0L)
  if (nr) {
    keep <- rep(TRUE, nrow(R))
    for (unit in list(list(item, row.sums), list(community, col.sums))) {
      u <- unit[[1]](R)
      emptied <- 0
      for (j in seq_len(nr)) {
        same <- 0L
        for (k in seq_len(nr)) same <- same + (u[, k] == u[, j])
        emptied <- emptied + (unit[[2]][u[, j]] == same) / same
      }
      keep <- keep & emptied <= na + 1e-9
    }
    R <- R[keep, , drop = FALSE]
  }
  if (!nrow(R)) return(list())
  # List all the alternatives
  total <- nrow(R) * choose(length(addable), na)
  if (total <= enumerate_limit || !is.finite(want)) {
    A <- if (na) matrix(addable[combn(length(addable), na)], ncol = na, byrow = TRUE) else
      matrix(0L, 1L, 0L)
    S <- cbind(R[rep(seq_len(nrow(R)), each = nrow(A)), , drop = FALSE],
               A[rep(seq_len(nrow(A)), times = nrow(R)), , drop = FALSE])
    S <- S[check(S), , drop = FALSE]
    S <- S[distinct(S), , drop = FALSE]
    S <- S[sample.int(nrow(S), min(nrow(S), want)), , drop = FALSE]
    return(lapply(seq_len(nrow(S)), function(i) sort(S[i, ])))
  }
  # Draw the alternatives at random
  found <- matrix(0L, 0L, nr + na)
  keys <- character()
  draws <- 0
  while (nrow(found) < want && draws < max_draws) {
    A <- matrix(sample.int(length(addable), batch * na, replace = TRUE), ncol = na)
    for (pass in seq_len(na - 1L)) for (j in seq_len(na - pass)) {
      low <- pmin(A[, j], A[, j + 1L])
      A[, j + 1L] <- pmax(A[, j], A[, j + 1L])
      A[, j] <- low
    }
    if (na > 1L) A <- A[rowSums(A[, -1L, drop = FALSE] == A[, -na, drop = FALSE]) == 0L, , drop = FALSE]
    S <- cbind(R[sample.int(nrow(R), nrow(A), replace = TRUE), , drop = FALSE],
               matrix(addable[A], ncol = na))
    draws <- draws + batch
    S <- S[check(S), , drop = FALSE]
    key <- do.call(paste, c(as.data.frame(S), sep = ","))
    new <- !duplicated(key) & !key %in% keys
    S <- S[new, , drop = FALSE]
    key <- key[new]
    ok <- distinct(S)
    found <- rbind(found, S[ok, , drop = FALSE])
    keys <- c(keys, key[ok])
  }
  found <- found[seq_len(min(nrow(found), want)), , drop = FALSE]
  lapply(seq_len(nrow(found)), function(i) sort(found[i, ]))
}

# Alternative assignments: all with 1 and 2 edits; for 3 and 4 edits,
# max_per_distance at random, balanced between removals and additions
make_alternatives <- function(truth, seed, max_per_distance = NULL, edit_counts = 1:4,
                              max_memberships = max.memberships) {
  prior_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else NULL
  set.seed(seed + 4000000L)
  on.exit({
    if (is.null(prior_seed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", prior_seed, envir = .GlobalEnv)
  })
  strata <- unlist(lapply(edit_counts, function(distance) {
    sampled <- distance >= 3L && !is.null(max_per_distance)
    pools <- lapply(0:distance, function(nr)
      edit_sets(truth, nr, distance - nr, if (sampled) max_per_distance else Inf, max_memberships))
    if (sampled) {
      available <- lengths(pools)
      caps <- available
      if (sum(available) > max_per_distance) {
        caps[] <- 0L
        order <- sample.int(length(caps))
        for (slot in seq_len(max_per_distance)) {
          eligible <- order[caps[order] < available[order]]
          mix <- eligible[which.min(caps[eligible])]
          caps[mix] <- caps[mix] + 1L
        }
      }
      pools <- Map(function(sets, cap) sets[seq_len(cap)], pools, caps)
    }
    lapply(0:distance, function(nr) {
      sets <- pools[[nr + 1L]]
      if (!length(sets)) return(NULL)
      list(distance = distance, size_change = distance - 2L * nr, edits = sets)
    })
  }), recursive = FALSE)
  Filter(Negate(is.null), strata)
}

##############################
### ASSIGNMENT COMPARISONS ###
##############################

# Any membership can be removed, including the primary community
assignment.alternatives <- function(membership, primary, edit.seed) {
  make_alternatives(membership, edit.seed, max_per_distance = alternatives.per.edit.count,
                    edit_counts = edit.counts, max_memberships = max.memberships)
}

# Number of communities shared by each pair of items
shared.pairs <- function(cover) {
  counts <- tcrossprod(1L * cover)
  counts[lower.tri(counts)]
}

# Omega
adjusted.omega <- function(planted.pairs, candidate.pairs) {
  n <- length(planted.pairs)
  bins <- 1L + max(planted.pairs, candidate.pairs)
  expected <- sum(tabulate(planted.pairs + 1L, bins) *
                    tabulate(candidate.pairs + 1L, bins)) / n^2
  observed <- mean(planted.pairs == candidate.pairs)
  if (expected == 1) return(as.numeric(observed == 1))
  (observed - expected) / (1 - expected)
}

# Qorm and FuzzyMod scores of the true assignment and of each alternative. An
# alternative is scored only if every item keeps 1 to max.memberships communities,
# no community is empty and no two communities are identical (NA otherwise).
score.alternatives.r <- function(W, membership, edits) {
  orm <- prepare_qorm(W)
  fuzzy <- prepare_fuzzy_cover_score(W)
  as.cover <- function(M) lapply(seq_len(ncol(M)), function(g) which(M[, g]))
  score <- function(M) c(orm(M), fuzzy(as.cover(M)))
  valid <- logical(length(edits))
  scores <- matrix(NA_real_, length(edits), 2L)
  for (a in seq_along(edits)) {
    alternative <- membership
    alternative[edits[[a]]] <- !alternative[edits[[a]]]
    valid[a] <- !(anyDuplicated(asplit(alternative, 2L)) || any(rowSums(alternative) > max.memberships) ||
                  any(rowSums(alternative) == 0L) || any(colSums(alternative) == 0L))
    if (valid[a]) scores[a, ] <- score(alternative)
  }
  list(planted = score(membership), valid = valid, ORM = scores[, 1L], FuzzyMod = scores[, 2L])
}

# The same scores from the C++ version (Simulation1.cpp) once study1_enable_cpp()
# has run; it gives identical values and is checked against score.alternatives.r
score.alternatives <- function(W, membership, edits) {
  if (!exists("study1_score_alternatives", envir = study1_cpp, inherits = FALSE))
    return(score.alternatives.r(W, membership, edits))
  net <- unname(as.matrix(W))
  diag(net) <- 0
  study1_cpp$study1_score_alternatives(net, unname(as.matrix(W)), membership, edits, max.memberships,
                                       qorm_c, qorm_beta, qorm_lambda, qorm_mu)
}

# Compare the true assignment with the alternatives using Qorm (ORM) and FuzzyMod
compare.assignments <- function(W, membership, primary, tolerance, edit.seed,
                                strata = assignment.alternatives(membership, primary, edit.seed)) {
  J <- nrow(membership)
  methods <- c("ORM", "FuzzyMod")
  overlap <- rowSums(membership) > 1L
  edits <- unlist(lapply(strata, `[[`, "edits"), recursive = FALSE)
  distance <- rep(vapply(strata, function(s) s$distance, numeric(1)),
                  vapply(strata, function(s) length(s$edits), integer(1)))
  batch <- score.alternatives(W, membership, edits)
  true.scores <- setNames(batch$planted, methods)
  valid <- batch$valid
  edits <- edits[valid]
  distance <- distance[valid]
  scores <- cbind(ORM = batch$ORM[valid], FuzzyMod = batch$FuzzyMod[valid])
  scores[is.na(scores)] <- -Inf
  delta <- scores - rep(true.scores, each = nrow(scores))
  # The true assignment scores higher than the alternative by more than the tolerance
  true.preferred <- delta < -tolerance

  # Each changed item counts as one comparison
  changed <- lapply(edits, function(e) unique((e - 1L) %% J + 1L))  # items changed by each alternative
  size <- lengths(changed)
  alternative <- rep(seq_along(changed), size)  # alternative of each changed item
  item <- unlist(changed, use.names = FALSE)
  tested.items <- logical(J)
  tested.items[item] <- TRUE
  # An item "ever wins" if the true assignment beats every alternative that changes it
  ever.wins <- matrix(TRUE, J, length(methods), dimnames = list(NULL, methods))
  for (method in methods) ever.wins[item[!true.preferred[alternative, method]], method] <- FALSE
  # Changed items that are overlapping (sensitivity) or not (specificity)
  overlapping.changed <- tabulate(alternative[overlap[item]], length(changed))
  nonoverlapping.changed <- size - overlapping.changed
  sensitivity.tested <- sum(overlapping.changed)
  specificity.tested <- sum(nonoverlapping.changed)
  sensitivity.wins <- colSums(overlapping.changed * true.preferred)
  specificity.wins <- colSums(nonoverlapping.changed * true.preferred)
  # Alternatives with 2 or more edits, and those among them that change 2 or more
  # items, where the alternative scores higher than the true assignment
  multi.edit <- distance >= 2L
  multi.node <- multi.edit & size > 1L
  multi.edit.tested <- sum(multi.edit)
  multi.edit.wins <- colSums(delta[multi.edit, , drop = FALSE] > tolerance)
  multi.node.tested <- sum(multi.node)
  multi.node.wins <- colSums(delta[multi.node, , drop = FALSE] > tolerance)

  # Highest score, and the assignments within the tolerance of it (the true
  # assignment first, then the alternatives in the order they were tested)
  best.scores <- vapply(methods, function(method) max(true.scores[[method]], scores[, method]),
                        numeric(1))

  # Mean Omega of the assignments with the highest score
  planted.pairs <- shared.pairs(membership)
  omega <- vapply(methods, function(method) {
    candidates <- c(list(integer()), edits)
    values <- c(true.scores[[method]], scores[, method])
    mean(vapply(candidates[values >= best.scores[[method]] - tolerance], function(edits) {
      candidate <- membership
      candidate[edits] <- !candidate[edits]
      adjusted.omega(planted.pairs, shared.pairs(candidate))
    }, numeric(1)))
  }, numeric(1))
  tested.overlap <- tested.items & overlap
  tested.exclusive <- tested.items & !overlap
  sensitivity.ever <- colSums(ever.wins[tested.overlap, , drop = FALSE])
  specificity.ever <- colSums(ever.wins[tested.exclusive, , drop = FALSE])

  c(SensitivityComparisons = sensitivity.tested,
    SensitivityEverItems = sum(tested.overlap),
    SpecificityEverItems = sum(tested.exclusive),
    ORM_SensitivityEverWins = sensitivity.ever[["ORM"]],
    ORM_SpecificityEverWins = specificity.ever[["ORM"]],
    FuzzyMod_SensitivityEverWins = sensitivity.ever[["FuzzyMod"]],
    FuzzyMod_SpecificityEverWins = specificity.ever[["FuzzyMod"]],
    OmegaNetworks = 1L,
    ORM_OmegaSum = omega[["ORM"]],
    FuzzyMod_OmegaSum = omega[["FuzzyMod"]],
    # Perfect recovery requires Omega = 1 after averaging across tied winners.
    ORM_PerfectSum = as.numeric(omega[["ORM"]] == 1),
    FuzzyMod_PerfectSum = as.numeric(omega[["FuzzyMod"]] == 1),
    ORM_PlantedScore = true.scores[["ORM"]],
    ORM_BestScore = best.scores[["ORM"]],
    FuzzyMod_PlantedScore = true.scores[["FuzzyMod"]],
    FuzzyMod_BestScore = best.scores[["FuzzyMod"]],
    SpecificityComparisons = specificity.tested,
    ORM_SensitivityWins = unname(sensitivity.wins["ORM"]),
    ORM_SpecificityWins = unname(specificity.wins["ORM"]),
    FuzzyMod_SensitivityWins = unname(sensitivity.wins["FuzzyMod"]),
    FuzzyMod_SpecificityWins = unname(specificity.wins["FuzzyMod"]),
    MultiEdit_Alternatives = multi.edit.tested,
    ORM_MultiEdit_WrongWinners = unname(multi.edit.wins["ORM"]),
    FuzzyMod_MultiEdit_WrongWinners = unname(multi.edit.wins["FuzzyMod"]),
    MultiNode_Alternatives = multi.node.tested,
    ORM_MultiNode_WrongWinners = unname(multi.node.wins["ORM"]),
    FuzzyMod_MultiNode_WrongWinners = unname(multi.node.wins["FuzzyMod"]))
}

#########################
### SIMULATION DESIGN ###
#########################

# Simulation conditions
conditions <- expand.grid(
  Factors = design.factors, ItemsPerFactor = design.items.per.factor,
  PrimaryLoading = design.primary.loadings, FactorCorrelation = design.factor.correlations,
  NominalOverlap = design.overlap
)

# Skip designs with communality above the maximum
conditions <- subset(conditions, feasible.design(PrimaryLoading, FactorCorrelation, NominalOverlap, cross))

# Actual proportion of overlapping items
conditions$ActualOverlap <- with(conditions, actual.overlap(Factors, ItemsPerFactor, NominalOverlap))
conditions$SecondaryLoadings <- as.integer(conditions$NominalOverlap > 0)
conditions <- conditions[c("Factors", "ItemsPerFactor", "PrimaryLoading", "FactorCorrelation",
                           "NominalOverlap", "SecondaryLoadings", "ActualOverlap")]

# Population networks of one condition
generate.networks <- function(condition) {
  replicate(iter, with(condition, data.gen.population(ItemsPerFactor, Factors, PrimaryLoading,
    ActualOverlap, FactorCorrelation, cross, crosssd, max.communality)),
    simplify = FALSE)
}

# Sensitivity and specificity: proportion of comparisons won by the true
# assignment for overlapping and non-overlapping items. Balanced accuracy is
# their mean (Brodersen et al., 2010).
summarize.counts <- function(condition, replications, totals) {
  totals <- as.list(totals)
  results <- cbind(condition, Replications = replications,
                   QormC = qorm_c, QormBeta = qorm_beta, QormLambda = qorm_lambda, QormMu = qorm_mu,
                   EditCounts = paste(edit.counts, collapse = ","),
                   AlternativesPerSampledEditCount = if (is.null(alternatives.per.edit.count)) {
                     NA_integer_
                   } else alternatives.per.edit.count)
  results$ORM_Sensitivity <- with(totals, ORM_SensitivityWins / SensitivityComparisons)
  results$ORM_Specificity <- with(totals, ORM_SpecificityWins / SpecificityComparisons)
  results$ORM_BalancedAccuracy <- with(results, (ORM_Sensitivity + ORM_Specificity) / 2)
  results$FuzzyMod_Sensitivity <- with(totals, FuzzyMod_SensitivityWins / SensitivityComparisons)
  results$FuzzyMod_Specificity <- with(totals, FuzzyMod_SpecificityWins / SpecificityComparisons)
  results$FuzzyMod_BalancedAccuracy <- with(results, (FuzzyMod_Sensitivity + FuzzyMod_Specificity) / 2)
  for (method in c("ORM", "FuzzyMod")) {
    sensitivity <- totals[[paste0(method, "_SensitivityEverWins")]] / totals$SensitivityEverItems
    specificity <- totals[[paste0(method, "_SpecificityEverWins")]] / totals$SpecificityEverItems
    results[[paste0(method, "_SensitivityEver")]] <- sensitivity
    results[[paste0(method, "_SpecificityEver")]] <- specificity
    results[[paste0(method, "_BalancedAccuracyEver")]] <- (sensitivity + specificity) / 2
    results[[paste0(method, "_Omega")]] <- totals[[paste0(method, "_OmegaSum")]] / totals$OmegaNetworks
    results[[paste0(method, "_Perfect")]] <- totals[[paste0(method, "_PerfectSum")]] / totals$OmegaNetworks
  }
  count.columns <- grep("Comparisons$|SensitivityWins$|SpecificityWins$|Ever(Items|Wins)$|^OmegaNetworks$|Multi(Edit|Node)_",
                        names(totals))
  results <- cbind(results, as.data.frame(totals[count.columns]))
  results$ORM_MultiEdit_WrongWinRate <- with(totals, ORM_MultiEdit_WrongWinners / MultiEdit_Alternatives)
  results$FuzzyMod_MultiEdit_WrongWinRate <- with(totals, FuzzyMod_MultiEdit_WrongWinners / MultiEdit_Alternatives)
  results$ORM_MultiNode_WrongWinRate <- with(totals, ORM_MultiNode_WrongWinners / MultiNode_Alternatives)
  results$FuzzyMod_MultiNode_WrongWinRate <- with(totals, FuzzyMod_MultiNode_WrongWinners / MultiNode_Alternatives)
  results
}

# Save and read results
write.study1.rds <- function(value, path) {
  pending <- tempfile(".pending-", tmpdir = dirname(path))
  on.exit(unlink(pending))
  saveRDS(value, pending, compress = FALSE, version = 2)
  if (!file.rename(pending, path)) stop("Could not save ", path)
}

read.study1.rds <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

# Estimate the network at each sample size (first n rows of the largest sample);
# if the network is empty, the sample is drawn again from the same population
estimate.sample.sizes <- function(condition, sample.seed, type, data, estimate) {
  items <- colnames(data)
  out <- lapply(sample.sizes, function(n) {
    for (k in 0:generator.max.redraws) {
      x <- if (k == 0L) data[seq_len(n), , drop = FALSE] else with(condition, data.gen(
        nvar = ItemsPerFactor, nfac = Factors, n = n, load = PrimaryLoading,
        ncross = ActualOverlap, crosssd = crosssd, corf = FactorCorrelation,
        seed = sample.seed, type = type, redraw = k))[[1L]]
      W <- tryCatch(estimate(x), error = identity)
      if (inherits(W, "error")) return(list(status = "error", reason = conditionMessage(W), W = NULL))
      if (!is.matrix(W) || any(!is.finite(W)) ||
          !all(items %in% rownames(W)) || !all(items %in% colnames(W))) {
        return(list(status = "error", reason = "Incomplete or nonfinite estimated network.", W = NULL))
      }
      W <- W[items, items, drop = FALSE]
      diag(W) <- 0
      if (any(W != 0)) return(list(status = "scored", W = W, redraws = k))
    }
    list(status = "empty", W = W, redraws = k)
  })
  setNames(out, as.character(sample.sizes))
}

# Generate continuous data and estimate the networks (EBICglasso)
generate.sample.bundle <- function(condition, edit.seed) {
  sample.seed <- edit.seed + 8000000L
  d <- with(condition, data.gen(
    nvar = ItemsPerFactor, nfac = Factors, n = max(sample.sizes),
    load = PrimaryLoading, ncross = ActualOverlap, crosssd = crosssd,
    corf = FactorCorrelation, seed = sample.seed, type = "Continuous"))
  data <- d[[1L]]
  population <- -cov2cor(chol2inv(chol(d[[6L]])))
  dimnames(population) <- list(colnames(data), colnames(data))
  diag(population) <- 0
  primary <- rep(seq_len(condition$Factors), each = condition$ItemsPerFactor)
  membership <- vapply(d[[5L]], function(group) colnames(data) %in% group,
                       logical(ncol(data)))
  estimates <- estimate.sample.sizes(condition, sample.seed, "Continuous", data, function(x)
    EGAnet::network.estimation(x, model = "glasso", corr = "pearson"))
  # The data are not saved, but can be generated again with sample.seed
  list(data = NULL, population = population, membership = membership, primary = primary,
       R = d[[6L]], loadings = d[[2L]], factor.correlation = d[[3L]],
       sample.seed = sample.seed, edit.seed = edit.seed, estimates = estimates)
}

# Compare the assignments in the population and estimated networks
score.sample.bundle <- function(bundle, edit.seed) {
  strata <- assignment.alternatives(bundle$membership, bundle$primary, edit.seed)
  score <- function(W) compare.assignments(W, bundle$membership, bundle$primary,
                                           tolerance, edit.seed, strata = strata)
  estimates <- lapply(bundle$estimates, function(estimate) {
    list(status = estimate$status,
         counts = if (estimate$status == "scored") score(estimate$W))
  })
  list(population = score(bundle$population), estimates = estimates)
}

# Generate ordinal or dichotomous data and estimate the networks (EBICglasso)
generate.discrete.sample.bundle <- function(condition, edit.seed, type) {
  generate <- data.gen
  sample.seed <- edit.seed + 8000000L
  draw <- function(data.type) with(condition, generate(
    nvar = ItemsPerFactor, nfac = Factors, n = max(sample.sizes),
    load = PrimaryLoading, ncross = ActualOverlap, crosssd = crosssd,
    corf = FactorCorrelation, seed = sample.seed, type = data.type))
  d <- tryCatch(withCallingHandlers(draw(type), warning = function(w) {
    # Ignore a harmless GenOrd warning
    call <- conditionCall(w)
    if (identical(conditionMessage(w), "NAs introduced by coercion to integer range") &&
        is.call(call) && identical(call[[1L]], quote(contord))) invokeRestart("muffleWarning")
  }), error = identity)
  failure <- if (inherits(d, "error")) {
    conditionMessage(d)
  } else if (any(!is.finite(as.matrix(d[[1L]])))) {
    "Nonfinite simulated observations."
  }
  data <- if (is.null(failure)) d[[1L]]
  if (!is.null(failure)) d <- draw("Continuous")

  items <- colnames(d[[1L]])
  R <- d[[6L]]
  population <- -cov2cor(chol2inv(chol(R)))
  dimnames(population) <- list(items, items)
  diag(population) <- 0
  membership <- vapply(d[[5L]], function(group) items %in% group, logical(length(items)))
  primary <- rep(seq_len(condition$Factors), each = condition$ItemsPerFactor)
  estimates <- if (!is.null(failure)) {
    setNames(lapply(sample.sizes, function(n) list(status = "data_error", reason = failure, W = NULL)),
             as.character(sample.sizes))
  } else estimate.sample.sizes(condition, sample.seed, type, data, function(x)
    EGAnet::network.estimation(x, model = "glasso", corr = "auto"))
  list(data.type = type, data = NULL, population = population, membership = membership,
       primary = primary, R = R, observed.target.correlation = if (is.null(failure)) d[[7L]],
       loadings = d[[2L]], factor.correlation = d[[3L]], sample.seed = sample.seed,
       edit.seed = edit.seed, estimates = estimates)
}

# Population network and true communities of a Study 2 sample
coordinated.population <- function(d, condition) {
  items <- colnames(d[[1L]])
  W.pop <- -cov2cor(chol2inv(chol(d[[6L]])))
  dimnames(W.pop) <- list(items, items)
  diag(W.pop) <- 0
  membership <- vapply(d[[5L]], function(group) items %in% group, logical(length(items)))
  primary <- rep(seq_len(condition$Factors), each = condition$ItemsPerFactor)
  list(population = W.pop, membership = membership, primary = primary)
}

# Compare the assignments in a Study 2 network
score.coordinated.sample <- function(input, condition, edit.seed) {
  data.failed <- inherits(input$data, "error")
  items <- rownames(input$population$population)
  efa <- input$ega
  W <- efa$network
  valid <- is.matrix(W) && all(items %in% rownames(W)) &&
    all(items %in% colnames(W)) && all(is.finite(W))
  if (valid) W <- W[items, items, drop = FALSE]
  if (valid) diag(W) <- 0
  status <- if (data.failed) "data_error" else if (!valid) "error" else
    if (any(W != 0)) "scored" else "empty"
  bundle <- input$population
  bundle$estimates <- setNames(list(list(status = status, W = W)), condition$SampleSize)
  score.sample.bundle(bundle, edit.seed)
}

# Results of the estimated networks and their population networks
summarize.pairs <- function(pairs, condition, replications,
                            sample.sizes = environment(summarize.pairs)$sample.sizes) {
  zero <- 0L * pairs[[1L]]$population
  population <- lapply(pairs, `[[`, "population")
  do.call(rbind, lapply(seq_along(sample.sizes), function(j) {
    estimated <- lapply(pairs, function(pair) pair$estimates[[j]])
    status <- vapply(estimated, `[[`, character(1), "status")
    scored <- status == "scored"
    # Use the same replications for the population and estimated networks
    paired.condition <- cbind(condition, SampleSize = sample.sizes[j],
                              ScoredReplications = sum(scored),
                              EmptyNetworks = sum(status == "empty"),
                              EstimationErrors = sum(status == "error"))
    pop.totals <- Reduce("+", population[scored], init = zero)
    est.totals <- Reduce("+", lapply(estimated[scored], `[[`, "counts"), init = zero)
    rbind(
      summarize.counts(cbind(paired.condition, Network = "Population"), replications, pop.totals),
      summarize.counts(cbind(paired.condition, Network = "Estimated"), replications, est.totals)
    )
  }))
}

# Results of each replication
network.score.details <- function(scored, condition, edit.seed) {
  do.call(rbind, lapply(seq_along(scored), function(i) {
    row <- scored[[i]]
    metrics <- function(counts, network, status = "scored", n = NA_integer_) {
      methods <- c("ORM", "FuzzyMod")
      value <- function(suffix) {
        if (is.null(counts)) return(rep(NA_real_, length(methods)))
        unname(counts[paste0(methods, suffix)])
      }
      planted <- value("_PlantedScore")
      best <- value("_BestScore")
      cbind(condition[rep(1L, length(methods)), , drop = FALSE],
            Replication = i, EditSeed = edit.seed + i,
            Network = network, SampleSize = n, Status = status, Method = methods,
            PlantedScore = planted, BestScore = best, ScoreGap = best - planted,
            Omega = value("_OmegaSum"))
    }
    population <- metrics(row$population, "Population")
    if (is.null(row$pair)) return(population)
    estimates <- row$pair$estimates
    sampled <- lapply(names(estimates), function(n) {
      estimate <- estimates[[n]]
      metrics(estimate$counts, "Estimated", estimate$status, as.integer(n))
    })
    rbind(population, metrics(row$pair$population, "MatchedPopulation"), do.call(rbind, sampled))
  }))
}

# Run a condition with the population networks and continuous data
score.condition <- function(networks, condition, edit.seed, input.path = NULL, score.path = NULL) {
  has.samples <- length(sample.sizes) > 0L
  replications <- length(networks)
  scored <- lapply(seq_len(replications), function(i) {
    seed <- edit.seed + i
    score.file <- if (!is.null(score.path)) file.path(score.path, sprintf("rep-%03d.rds", i))
    saved <- read.study1.rds(score.file)
    data.file <- if (has.samples && !is.null(input.path)) {
      file.path(input.path, sprintf("sample-%03d.rds", i))
    }
    if (!is.null(saved) && (is.null(data.file) || file.exists(data.file))) return(saved)
    d <- networks[[i]]
    pair <- if (has.samples) {
      bundle <- read.study1.rds(data.file)
      if (is.null(bundle)) {
        bundle <- generate.sample.bundle(condition, seed)
        if (!is.null(data.file)) write.study1.rds(bundle, data.file)
      }
      if (is.null(saved)) score.sample.bundle(bundle, seed)
    }
    if (!is.null(saved)) return(saved)
    counts <- compare.assignments(d$W, d$membership, d$primary, tolerance, seed)
    result <- list(population = counts, pair = pair)
    if (!is.null(score.file)) write.study1.rds(result, score.file)
    result
  })
  totals <- Reduce("+", lapply(scored, `[[`, "population"))
  list(population = summarize.counts(condition, replications, totals),
       samples = if (has.samples) summarize.pairs(lapply(scored, `[[`, "pair"),
                                                   condition, replications),
       network.scores = network.score.details(scored, condition, edit.seed))
}

# Run a condition, or load it if completed
score.saved.condition <- function(job) {
  final.path <- file.path(job$score.path, "summary.rds")
  saved <- read.study1.rds(final.path)
  if (!is.null(saved) && job$complete.inputs) return(saved)
  d <- read.study1.rds(file.path(job$input.path, "population.rds"))
  if (is.null(d)) stop("Could not read archived population networks for condition ", job$index)
  result <- score.condition(d$networks, job$condition, job$edit.seed, job$input.path, job$score.path)
  write.study1.rds(result, final.path)
  result
}

# Run a condition with ordinal or dichotomous data
score.discrete.condition <- function(job, storage) {
  complete <- read.study1.rds(file.path(storage$score.path, "summary.rds"))
  if (!is.null(complete) && storage$complete.inputs) return(complete)
  pairs <- lapply(seq_len(job$replications), function(i) {
    seed <- job$edit.seed + i
    data.file <- file.path(storage$input.path, sprintf("sample-%03d.rds", i))
    score.file <- file.path(storage$score.path, sprintf("rep-%03d.rds", i))
    saved <- read.study1.rds(score.file)
    if (!is.null(saved) && file.exists(data.file)) return(saved)
    bundle <- read.study1.rds(data.file)
    if (is.null(bundle)) {
      bundle <- generate.discrete.sample.bundle(job$condition, seed, storage$type)
      write.study1.rds(bundle, data.file)
    }
    if (!is.null(saved)) return(saved)
    pair <- score.sample.bundle(bundle, seed)
    write.study1.rds(pair, score.file)
    pair
  })
  samples <- summarize.pairs(pairs, job$condition, job$replications)
  samples$DataType <- storage$type
  failures <- vapply(seq_along(sample.sizes), function(j) {
    sum(vapply(pairs, function(pair) pair$estimates[[j]]$status == "data_error", logical(1)))
  }, integer(1))
  samples$DataGenerationErrors <- rep(failures, each = 2L)
  detailed <- network.score.details(lapply(pairs, function(pair) {
    list(population = pair$population, pair = pair)
  }), job$condition, job$edit.seed)
  detailed <- detailed[detailed$Network != "Population", , drop = FALSE]
  detailed$DataType <- storage$type
  complete <- list(samples = samples, network.scores = detailed)
  write.study1.rds(complete, file.path(storage$score.path, "summary.rds"))
  complete
}

# Combine the continuous, ordinal and dichotomous results
combine.study1.types <- function(base, discrete) {
  if (!is.null(base$samples)) {
    base$samples$DataType <- "Continuous"
    base$samples$DataGenerationErrors <- 0L
  }
  base$network.scores$DataType <- ifelse(base$network.scores$Network == "Population",
                                        NA_character_, "Continuous")
  base$samples <- do.call(rbind, c(list(base$samples), lapply(discrete, `[[`, "samples")))
  base$network.scores <- do.call(rbind, c(list(base$network.scores),
                                         lapply(discrete, `[[`, "network.scores")))
  base
}

# Run a condition for all the data types
score.all.types <- function(job) {
  combine.study1.types(score.saved.condition(job),
                       lapply(job$discrete, function(storage) score.discrete.condition(job, storage)))
}

# Load a completed condition
load.completed.condition <- function(job) {
  if (!job$complete.inputs) return(NULL)
  base <- read.study1.rds(file.path(job$score.path, "summary.rds"))
  if (is.null(base)) return(NULL)
  discrete <- lapply(job$discrete, function(storage) {
    if (storage$complete.inputs) read.study1.rds(file.path(storage$score.path, "summary.rds"))
  })
  if (any(vapply(discrete, is.null, logical(1)))) return(NULL)
  combine.study1.types(base, discrete)
}

# Description of a condition for the progress messages
condition.label <- function(job) {
  with(job$condition, sprintf(paste0(
    "condition %d/%d | factors=%d | items/factor=%d | loading=%.2f | ",
    "overlap=%.1f%% | secondary loadings=%d | correlation=%.2f"),
    job$index, job$total, Factors, ItemsPerFactor, PrimaryLoading,
    100 * ActualOverlap, SecondaryLoadings, FactorCorrelation))
}

# Run a condition and print the progress
score.job <- function(job) {
  label <- condition.label(job)
  started <- proc.time()[["elapsed"]]
  cat(sprintf("START [PID %d] %s\n", Sys.getpid(), label))
  flush(stdout())
  result <- score.all.types(job)
  cat(sprintf("DONE  [PID %d] %s | %d replications | %.1f seconds\n",
              Sys.getpid(), label, result$population$Replications, proc.time()[["elapsed"]] - started))
  flush(stdout())
  result
}

# Run the conditions in parallel and print the progress
score.jobs.with.progress <- function(cluster, jobs, progress.seconds, worker.log) {
  send <- getFromNamespace("sendCall", "parallel")
  receive <- getFromNamespace("recvResult", "parallel")
  active <- rep(NA_integer_, length(cluster))
  job.started <- numeric(length(cluster))
  results <- vector("list", length(jobs))
  next.job <- 1L
  completed <- 0L
  started <- proc.time()[["elapsed"]]
  last.report <- -Inf

  dispatch <- function(worker) {
    if (next.job > length(jobs)) return(invisible(NULL))
    job <- jobs[[next.job]]
    label <- condition.label(job)
    cat(sprintf("START [Worker %d] %s\n", worker, label), file = worker.log)
    job.started[worker] <<- proc.time()[["elapsed"]]
    send(cluster[[worker]], score.all.types, list(job), tag = next.job)
    active[worker] <<- next.job
    next.job <<- next.job + 1L
  }

  report <- function(force = FALSE) {
    elapsed <- proc.time()[["elapsed"]] - started
    if (!force && elapsed - last.report < progress.seconds) return(invisible(NULL))
    last.report <<- elapsed
    running <- which(!is.na(active))
    clock <- sprintf("%02d:%02d:%02d", as.integer(elapsed %/% 3600),
                     as.integer(elapsed %/% 60 %% 60), as.integer(elapsed %% 60))
    cat(sprintf("Completed: %d/%d (%.1f%%) | Running: %d | Elapsed: %s\n",
                completed, length(jobs), 100 * completed / length(jobs),
                length(running), clock))
    for (worker in running) {
      cat(sprintf("  Worker %d: %s\n", worker, condition.label(jobs[[active[worker]]])))
    }
    flush(worker.log)
    flush.console()
  }

  for (worker in seq_along(cluster)) dispatch(worker)
  report(force = TRUE)
  while (completed < length(jobs)) {
    busy <- which(!is.na(active))
    ready <- socketSelect(lapply(cluster[busy], function(node) node$con),
                          timeout = min(1, progress.seconds))
    for (worker in busy[ready]) {
      id <- active[worker]
      job <- jobs[[id]]
      value <- receive(cluster[[worker]])
      if (inherits(value, "try-error")) {
        failure <- paste0(condition.label(job), " failed: ", as.character(value))
        cat(sprintf("ERROR [Worker %d] %s\n", worker, failure), file = worker.log)
        stop(failure, call. = FALSE)
      }
      cat(sprintf("DONE  [Worker %d] %s | %d replications | %.1f seconds\n",
                  worker, condition.label(job), value$population$Replications,
                  proc.time()[["elapsed"]] - job.started[worker]), file = worker.log)
      results[[id]] <- value
      active[worker] <- NA_integer_
      completed <- completed + 1L
      dispatch(worker)
    }
    if (completed < length(jobs)) report()
  }
  report(force = TRUE)
  results
}

# Identify the settings and code, so saved results are only reused if both are the same
fingerprint.study1 <- function(value) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(value, path, version = 2)
  unname(tools::md5sum(path))
}

# Folders of the saved networks and results
prepare.study1.archive <- function(seed, archive) {
  definitions <- function(names) {
    lapply(mget(names, envir = environment(run.study)), function(f) deparse(body(f)))
  }
  inputs <- list(
    format = 1L, seed = seed, iterations = iter, design = conditions, sample.sizes = sample.sizes,
    cross = cross, crosssd = crosssd, max.communality = max.communality,
    rng = RNGkind(), R = R.version.string,
    EGAnet = if (length(sample.sizes)) as.character(utils::packageVersion("EGAnet")),
    code = definitions(c("data.gen.population", "data.gen", "population.model", "simulate.sample",
      "generate.networks", "generate.sample.bundle", "estimate.sample.sizes"))
  )
  input.key <- fingerprint.study1(inputs)
  scoring <- list(
    format = 1L, inputs = input.key, qorm = qorm_settings(), tolerance = tolerance,
    edit.counts = edit.counts, alternatives.per.edit.count = alternatives.per.edit.count,
    max.memberships = max.memberships,
    code = definitions(c("assignment.alternatives", "make_alternatives", "edit_sets", "combinations",
      "compare.assignments", "shared.pairs", "adjusted.omega", "prepare_qorm", "prepare_qorm_r", "qorm_membership",
      "prepare_fuzzy_cover_score", "summarize.counts", "score.condition",
      "score.sample.bundle", "summarize.pairs", "network.score.details"))
  )
  dir.create(archive, showWarnings = FALSE, recursive = TRUE)
  archive <- normalizePath(archive, mustWork = TRUE)
  input.path <- file.path(archive, "inputs", input.key)
  score.path <- file.path(archive, "scores", paste(input.key, fingerprint.study1(scoring), sep = "-"))
  dir.create(input.path, showWarnings = FALSE, recursive = TRUE)
  dir.create(score.path, showWarnings = FALSE, recursive = TRUE)
  write.study1.rds(inputs, file.path(input.path, "manifest.rds"))
  write.study1.rds(scoring, file.path(score.path, "manifest.rds"))
  list(inputs = input.path, scores = score.path)
}

# Folders for the ordinal and dichotomous data
prepare.discrete.archives <- function(storage) {
  if (!length(sample.sizes)) return(list())
  lapply(discrete.sample.types, function(type) {
    input <- list(format = 1L, continuous.inputs = basename(storage$inputs), type = type,
                  GenOrd = as.character(utils::packageVersion("GenOrd")),
                  mvtnorm = as.character(utils::packageVersion("mvtnorm")),
                  generator = deparse(body(generate.discrete.sample.bundle)))
    input.key <- fingerprint.study1(input)
    score <- list(format = 1L, inputs = input.key, base.scores = basename(storage$scores),
                  code = deparse(body(score.discrete.condition)))
    score.key <- fingerprint.study1(score)
    input.path <- file.path(dirname(storage$inputs), input.key)
    score.path <- file.path(dirname(storage$scores), paste(input.key, score.key, sep = "-"))
    dir.create(input.path, showWarnings = FALSE, recursive = TRUE)
    dir.create(score.path, showWarnings = FALSE, recursive = TRUE)
    write.study1.rds(input, file.path(input.path, "manifest.rds"))
    write.study1.rds(score, file.path(score.path, "manifest.rds"))
    message("Study 1 ", type, " input archive: ", input.path, "\nScore checkpoints: ", score.path)
    list(type = type, input.path = input.path, score.path = score.path)
  })
}

# Generate or load the population networks of a condition
archive.population.condition <- function(condition, edit.seed, path) {
  population <- read.study1.rds(path)
  if (is.null(population)) {
    networks <- generate.networks(condition)
    population <- list(condition = condition, networks = networks,
                       edit.seeds = edit.seed + seq_len(iter), next.seed = .Random.seed)
    write.study1.rds(population, path)
  }
  assign(".Random.seed", population$next.seed, envir = .GlobalEnv)
  population
}

# Run all the conditions
run.study <- function(seed, workers, progress.seconds = 15, archive = archive.dir) {
  # Check the settings
  if (length(progress.seconds) != 1L || !is.finite(progress.seconds) || progress.seconds <= 0)
    stop("progress.seconds must be positive.")
  if (!length(edit.counts) || any(!edit.counts %in% 1:4) || anyDuplicated(edit.counts))
    stop("edit.counts must contain distinct edit counts from 1 to 4.")
  cap <- alternatives.per.edit.count
  if (!is.null(cap) && (length(cap) != 1L || !is.finite(cap) || cap < 1 || cap != floor(cap)))
    stop("alternatives.per.edit.count must be a positive integer or NULL.")
  if (!is.numeric(sample.sizes) || any(!is.finite(sample.sizes)) ||
      any(sample.sizes <= max(conditions$Factors * conditions$ItemsPerFactor)) ||
      any(sample.sizes != floor(sample.sizes)) || anyDuplicated(sample.sizes))
    stop("sample.sizes must contain distinct integers larger than the maximum number of items.")
  if (length(sample.sizes) && !requireNamespace("EGAnet", quietly = TRUE))
    stop("Install EGAnet to score estimated networks.")
  if (any(!discrete.sample.types %in% c("Ordinal", "Dichotomous")) ||
      anyDuplicated(discrete.sample.types))
    stop("discrete.sample.types must contain distinct Ordinal or Dichotomous values.")
  if (length(sample.sizes) && length(discrete.sample.types)) {
    local.library <- file.path(getwd(), "simulation-study2-qorm-search", ".r-library")
    if (dir.exists(local.library)) .libPaths(c(local.library, .libPaths()))
    if (!requireNamespace("GenOrd", quietly = TRUE))
      stop("Install GenOrd to generate ordinal and dichotomous data.")
    # Check that the loaded and installed versions of GenOrd are the same
    installed <- as.character(utils::packageVersion("GenOrd", lib.loc = .libPaths()))
    loaded <- as.character(getNamespaceVersion("GenOrd"))
    if (!identical(installed, loaded)) {
      message("Reloading GenOrd ", installed, " in place of the loaded GenOrd ", loaded, ".")
      if ("package:GenOrd" %in% search()) detach("package:GenOrd", character.only = TRUE)
      try(unloadNamespace("GenOrd"), silent = TRUE)
      loadNamespace("GenOrd", lib.loc = .libPaths())
      loaded <- as.character(getNamespaceVersion("GenOrd"))
    }
    if (!identical(installed, loaded))
      stop("GenOrd ", loaded, " is loaded from ", dirname(getNamespaceInfo("GenOrd", "path")),
           ", but the library path provides GenOrd ", installed, " from ",
           dirname(find.package("GenOrd", lib.loc = .libPaths())),
           ". Restart R and run the study before anything loads GenOrd.", call. = FALSE)
    # C++ contord and ordcont in place of GenOrd's, checked to give identical data
    ordinal_enable_cpp(algorithm_dir)
  }
  study1_enable_cpp()  # C++ scores of the alternatives, checked against score.alternatives.r
  storage <- prepare.study1.archive(seed, archive)
  discrete.storage <- prepare.discrete.archives(storage)
  set.seed(seed)
  message("Study 1 input archive: ", storage$inputs, "\nScore checkpoints: ", storage$scores)
  # Generate or load the networks of each condition
  jobs <- lapply(seq_len(nrow(conditions)), function(i) {
    condition <- conditions[i, , drop = FALSE]
    edit.seed <- seed + (i - 1L) * iter
    directory <- sprintf("condition-%03d", i)
    input.path <- file.path(storage$inputs, directory)
    score.path <- file.path(storage$scores, directory)
    dir.create(input.path, showWarnings = FALSE)
    dir.create(score.path, showWarnings = FALSE)
    population.path <- file.path(input.path, "population.rds")
    archive.population.condition(condition, edit.seed, population.path)
    has.samples <- length(sample.sizes) > 0L
    complete.inputs <- !has.samples || all(file.exists(file.path(input.path,
      sprintf("sample-%03d.rds", seq_len(iter)))))
    discrete <- if (has.samples) lapply(discrete.storage, function(paths) {
      paths$input.path <- file.path(paths$input.path, directory)
      paths$score.path <- file.path(paths$score.path, directory)
      dir.create(paths$input.path, showWarnings = FALSE)
      dir.create(paths$score.path, showWarnings = FALSE)
      paths$complete.inputs <- all(file.exists(file.path(paths$input.path,
        sprintf("sample-%03d.rds", seq_len(iter)))))
      paths
    })
    list(index = i, total = nrow(conditions), condition = condition, edit.seed = edit.seed,
         replications = iter, input.path = input.path, score.path = score.path,
         complete.inputs = complete.inputs, discrete = discrete)
  })
  # Load the completed conditions and run the remaining ones
  results <- lapply(jobs, load.completed.condition)
  pending <- which(vapply(results, is.null, logical(1)))
  message("Study 1 loaded ", length(jobs) - length(pending), " of ", length(jobs),
          " completed conditions.")
  if (!length(pending)) return(results)
  if (workers == 1L) {
    results[pending] <- lapply(jobs[pending], score.job)
    return(results)
  }

  log.path <- file.path(getwd(), "Simulation1.log")
  message("Study 1 scoring ", length(pending), " remaining conditions on ", workers,
          " workers. Console progress every ", progress.seconds, " seconds.\n",
          "Condition start and finish log: ", log.path)
  worker.log <- file(log.path, open = "at")
  on.exit(close(worker.log), add = TRUE)
  cluster <- parallel::makePSOCKcluster(workers, setup_timeout = 60, outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, function(paths) .libPaths(paths), .libPaths())
  parallel::clusterCall(cluster, function(folder, discrete, study, enable) {
    source(file.path(folder, "Qorm.R"))
    qorm_enable_cpp(folder)
    assign("study1_cpp", new.env(), envir = globalenv())
    enable(study, folder, check = FALSE)  # checked once in the main process
    if (discrete) {
      source(file.path(folder, "Ordinal.R"))
      ordinal_enable_cpp(folder)
    }
    NULL
  }, algorithm_dir, length(sample.sizes) > 0L && length(discrete.sample.types) > 0L,
  here, study1_enable_cpp)
  parallel::clusterExport(cluster, c("score.all.types", "combine.study1.types", "estimate.sample.sizes",
    "max.memberships",
    "score.discrete.condition", "generate.discrete.sample.bundle",
    "score.saved.condition", "score.condition", "compare.assignments",
    "score.alternatives", "score.alternatives.r",
    "assignment.alternatives", "shared.pairs", "adjusted.omega",
    "prepare_fuzzy_cover_score", "make_alternatives", "edit_sets", "combinations",
    "read.study1.rds", "write.study1.rds", "generate.sample.bundle", "score.sample.bundle",
    "summarize.counts", "summarize.pairs", "network.score.details", "data.gen", "tolerance",
    "alternatives.per.edit.count", "edit.counts", "sample.sizes", "crosssd", data.generator.names),
    envir = environment(run.study))
  results[pending] <- score.jobs.with.progress(cluster, jobs[pending], progress.seconds, worker.log)
  results
}

# Mean results by number of items per factor (identical designs are counted once)
mean.performance <- function(results, metrics) {
  design <- c("Factors", "ItemsPerFactor", "PrimaryLoading", "FactorCorrelation",
    "ActualOverlap", "SecondaryLoadings")
  summary.columns <- metrics
  actual <- aggregate(results[summary.columns], results[design], mean)
  aggregate(actual[summary.columns], actual["ItemsPerFactor"], mean, na.rm = TRUE)
}

######################
### RUN SIMULATION ###
######################

if (!isTRUE(getOption("study1.define.only"))) {
  condition.results <- run.study(validation.seed, workers, progress.seconds)
  results <- do.call(rbind, lapply(condition.results, `[[`, "population"))
  sample.results <- do.call(rbind, lapply(condition.results, `[[`, "samples"))
  network.scores <- do.call(rbind, lapply(seq_along(condition.results), function(i) {
    cbind(ConditionID = i, condition.results[[i]]$network.scores)
  }))
  # Save the results
  if (!is.null(sample.results)) {
    write.csv(sample.results, "Simulation1-Sample.csv",
              row.names = FALSE, na = "")
  }
  write.csv(results, "Simulation1-Population.csv",
            row.names = FALSE, na = "")

  metrics <- c("ORM_Sensitivity", "ORM_Specificity", "ORM_BalancedAccuracy",
               "FuzzyMod_Sensitivity", "FuzzyMod_Specificity", "FuzzyMod_BalancedAccuracy",
               "ORM_SensitivityEver", "ORM_SpecificityEver", "ORM_BalancedAccuracyEver", "ORM_Omega",
               "FuzzyMod_SensitivityEver", "FuzzyMod_SpecificityEver", "FuzzyMod_BalancedAccuracyEver",
               "FuzzyMod_Omega", "ORM_Perfect", "FuzzyMod_Perfect")
  # Mean results in the conditions with overlapping items
  summary <- mean.performance(subset(results, ActualOverlap > 0), metrics)
  message("Mean recovery by items per factor")
  print(round(summary[c("ItemsPerFactor", metrics)], 4), row.names = FALSE)
  save.image(file = "Simulation1.RData")
}
