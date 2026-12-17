###############################################################
### Development of the Walktrap-Guided Overlap Search for   ###
### overlapping community detection in psychological        ###
### networks: A Monte Carlo simulation study                ###
### Study 2                                                 ###
### Pedro Henrique Ribeiro Santiago                         ###
### Alyssa Sawyer                                           ###
### Adrian Quintero                                         ###
### Lisa Jamieson                                           ###
###############################################################

# Compares WOS, Walk-Ov and the top 20% bridge method.
# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Simulation2.R")
  hit <- paths[basename(paths) == "Simulation2.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
algorithm_dir <- normalizePath(if (file.exists(file.path(here,"Qorm.R"))) here else
  file.path(here, "../02-Algorithms"), winslash="/", mustWork=TRUE)
#Required libraries
library(EGAnet)
library(GenOrd)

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


#########################
### MODULARITY SCORES ###
#########################

source(file.path(algorithm_dir,"Qorm.R"), local = TRUE) #Overlap-reward modularity (Qorm)
source(file.path(algorithm_dir,"WOS.R"), local = TRUE) #Walktrap-guided overlap search (WOS)
# Faster C++ version of Qorm
qorm_enable_cpp(algorithm_dir, Sys.getenv("QORM_CPP_CACHE", file.path(tempdir(), "qorm-cpp")))

########################
### RECOVERY METRICS ###
########################

# Omega, sensitivity and specificity (item detected as overlapping), bias and absolute error
recovery_metrics <- function(truth, estimated, nodes, true_overlap, true_dimensions) {
  shared <- function(cover) {
    membership <- vapply(cover, function(x) nodes %in% x, logical(length(nodes)))
    if (!length(cover)) return(rep(0, choose(length(nodes),2)))
    counts <- tcrossprod(1L*membership)
    counts[lower.tri(counts)]
  }
  a <- shared(truth); b <- shared(estimated)
  levels <- 0:max(c(a,b))
  expected <- sum(vapply(levels, function(k) mean(a==k)*mean(b==k), numeric(1)))
  omega <- if (expected==1) if (all(a==b)) 1 else NA_real_ else (mean(a==b)-expected)/(1-expected)
  predicted <- nodes[vapply(nodes, function(x) sum(vapply(estimated, function(y) x %in% y, logical(1)))>1, logical(1))]
  true_overlap <- intersect(nodes, true_overlap)
  sensitivity <- specificity <- NA_real_
  if (length(true_overlap)) {
    sensitivity <- 100*length(intersect(predicted,true_overlap))/length(true_overlap)
    negatives <- setdiff(nodes,true_overlap)
    if (length(negatives)) specificity <- 100*(1-length(intersect(predicted,negatives))/length(negatives))
  }
  bias <- sum(lengths(estimated)>0)-true_dimensions
  c(Omega=omega, Sensitivity=sensitivity, Specificity=specificity, BiasError=bias, AbsError=abs(bias))
}

# All recovery metrics; without overlapping items, specificity uses all items
cover_recovery <- function(truth, estimated, nodes, true_overlap, true_dimensions) {
  result <- recovery_metrics(truth, estimated, nodes, true_overlap, true_dimensions)
  if (!length(intersect(nodes, true_overlap))) {
    predicted_overlap <- vapply(nodes, function(node)
      sum(vapply(estimated, function(g) node %in% g, logical(1))) > 1L, logical(1))
    result["Specificity"] <- 100 * mean(!predicted_overlap)
  }
  c(result, placement_recovery(truth, estimated, nodes, true_overlap))
}

# Strict sensitivity and specificity: % of overlapping and non-overlapping items
# placed in exactly their true communities. Estimated communities are matched
# one-to-one to the factors by number of shared items.
placement_recovery <- function(truth, estimated, nodes, true_overlap) {
  estimated <- Filter(length, estimated)
  label <- rep(NA_integer_, length(estimated))
  if (length(estimated) && length(truth)) {
    shared <- matrix(vapply(truth, function(f) vapply(estimated, function(g) length(intersect(g, f)), numeric(1)),
                            numeric(length(estimated))), nrow = length(estimated))
    repeat {
      open <- shared
      open[!is.na(label), ] <- -1
      open[, label[!is.na(label)]] <- -1
      if (max(open) <= 0) break
      hit <- which(open == max(open), arr.ind = TRUE)
      hit <- hit[order(hit[, 1L], hit[, 2L]), , drop = FALSE][1L, ]
      label[hit[1L]] <- hit[2L]
    }
  }
  correct <- vapply(nodes, function(x) {
    true_set <- which(vapply(truth, function(f) x %in% f, logical(1)))
    held <- which(vapply(estimated, function(g) x %in% g, logical(1)))
    length(held) > 0L && !anyNA(label[held]) && length(held) == length(true_set) &&
      setequal(label[held], true_set)
  }, logical(1))
  overlapping <- nodes %in% true_overlap
  c(StrictSensitivity = if (any(overlapping)) 100 * mean(correct[overlapping]) else NA_real_,
    StrictSpecificity = if (any(!overlapping)) 100 * mean(correct[!overlapping]) else NA_real_)
}

# Fit the three methods (ORM = WOS) to the same network
fit_methods <- function(network, ega, unidimensional, truth, overlap, nodes, true_dimensions, seed) {
  out <- list(scores = setNames(rep(NA_real_, length(methods)), methods),
              status = setNames(rep("not_run", length(methods)), methods),
              recovery = NULL, covers = setNames(vector("list", length(methods)), methods))
  score <- tryCatch(prepare_scaled_orm_score(network), error=identity)
  if (inherits(score, "error")) {
    out$status[] <- paste("score_error:", conditionMessage(score))
    return(out)
  }
  reference <- walktrap_reference(ega)
  recovery <- NULL
  for (method in methods) {
    result <- tryCatch({
      cover <- if (method == "ORM") {
        if (unidimensional) list(rownames(network)) else
          optimize_orm_cover(rownames(network), reference, score, network, seed=seed)
      } else if (method == "WalkOV")
        walkov_cover(ega, reference, walkov_cutoff) else
        bridge_cover(network, reference)
      recovered <- cover_recovery(truth, cover, nodes, overlap, true_dimensions)
      value <- score(cover) / (2 * nrow(network))
      if (!is.finite(value)) stop("Nonfinite ORM score.")
      list(cover=cover, score=value, recovery=recovered)
    }, error=identity)
    if (inherits(result, "error")) {
      out$status[method] <- paste("error:", conditionMessage(result))
      next
    }
    out$covers[[method]] <- result$cover
    out$scores[method] <- result$score
    out$status[method] <- "completed"
    if (is.null(recovery)) recovery <- matrix(NA_real_, length(methods), length(result$recovery),
                                              dimnames=list(methods, names(result$recovery)))
    recovery[method, ] <- result$recovery
  }
  out$recovery <- recovery
  out
}

# Rebuild the network and Walktrap communities of a saved sample
saved_network <- function(s) {
  p <- length(s$nodes)
  W <- matrix(0, p, p, dimnames=list(s$nodes, s$nodes))
  W[lower.tri(W)] <- s$weights
  list(network=W + t(W), wc=setNames(s$walktrap, s$nodes))
}

###########################
### OVERLAP ASSIGNMENTS ###
###########################

# Walk-Ov: overlap with network loadings >= cutoff on two or more communities
walkov_cover <- function(ega, reference, cutoff) {
  if (length(reference) < 2L) return(reference)
  loads <- suppressMessages(net.loads(A = ega$network, wc = ega$wc, loading.method = "revised"))$std
  columns <- intersect(colnames(loads), names(reference))
  eligible <- abs(loads[, columns, drop = FALSE]) >= cutoff
  eligible[is.na(eligible)] <- FALSE
  eligible[!rownames(eligible) %in% unlist(reference, use.names = FALSE), ] <- FALSE
  overlaps <- rowSums(eligible) >= 2L
  for (g in columns) {
    reference[[g]] <- union(reference[[g]], rownames(eligible)[eligible[, g] & overlaps])
  }
  reference
}

# Top 20% bridge symptoms (Jones et al., 2021): nodes above the 80th percentile
# of bridge strength also join the other community with the strongest ties
bridge_cover <- function(network, reference, top = .20) {
  if (length(reference) < 2L) return(reference)
  nodes <- unlist(reference, use.names = FALSE)
  community <- setNames(rep(names(reference), lengths(reference)), nodes)
  ties <- sapply(names(reference), function(g)
    rowSums(abs(network[nodes, reference[[g]], drop = FALSE])))
  ties <- matrix(ties, length(nodes), dimnames = list(nodes, names(reference)))
  own <- ties[cbind(nodes, community[nodes])]
  strength <- rowSums(ties) - own
  bridges <- nodes[strength > quantile(strength, 1 - top)]
  for (x in bridges) {
    other <- ties[x, ]; other[community[[x]]] <- -Inf
    g <- names(which.max(other))
    reference[[g]] <- union(reference[[g]], x)
  }
  reference
}

###############################
### CHECKPOINTS AND WORKERS ###
###############################

# Each condition is saved when completed, so the simulation can be resumed

# Run the conditions in parallel and print the progress
parallel_conditions_progress <- function(start_worker, workers, jobs, pending, results, context,
                                         progress_seconds=15) {
  if (length(progress_seconds) != 1L || !is.finite(progress_seconds) || progress_seconds <= 0)
    stop("progress_seconds must be positive.")
  send <- getFromNamespace("sendCall", "parallel")
  receive <- getFromNamespace("recvResult", "parallel")
  task <- get("checkpoint_run_condition", envir=context, inherits=TRUE)
  # A new worker for each condition avoids accumulating memory
  cl <- vector("list", min(workers, length(pending)))
  on.exit(for (node in cl) if (!is.null(node)) try(parallel::stopCluster(node), silent=TRUE), add=TRUE)
  active <- rep(NA_integer_, length(cl))
  next_job <- 1L
  completed <- length(jobs) - length(pending)
  resumed <- completed
  started <- proc.time()[["elapsed"]]
  last_report <- -Inf
  settings <- mget(c("vartype", "primload", "ncrosst", "nvart", "sampt", "nfact", "corft"),
                   envir=context, inherits=TRUE)
  dispatch <- function(worker) {
    if (next_job > length(pending)) return(invisible(NULL))
    id <- pending[next_job]
    cl[[worker]] <<- start_worker()
    send(cl[[worker]][[1L]], task, list(jobs[[id]]), tag=id)
    active[worker] <<- id
    next_job <<- next_job + 1L
    invisible(NULL)
  }
  report <- function(force=FALSE) {
    elapsed <- proc.time()[["elapsed"]] - started
    if (!force && elapsed - last_report < progress_seconds) return(invisible(NULL))
    last_report <<- elapsed
    clock <- sprintf("%02d:%02d:%02d", as.integer(elapsed %/% 3600),
                     as.integer(elapsed %/% 60 %% 60), as.integer(elapsed %% 60))
    cat(sprintf("Completed: %d/%d (%.1f%%) | Running: %d | Resumed: %d | Elapsed this run: %s\n",
                completed, length(jobs), 100 * completed / length(jobs),
                sum(!is.na(active)), resumed, clock))
    for (worker in which(!is.na(active))) {
      id <- active[worker]
      job <- jobs[[id]]
      cat(sprintf("  Worker %d: condition %d | %s | N=%d | factors=%d | items/factor=%d | loading=%.2f | cross=%.3f | correlation=%.2f\n",
          worker, id, settings$vartype[job$u], settings$sampt[job$j],
          settings$nfact[job$i], settings$nvart[job$k], settings$primload[job$h],
          settings$ncrosst[job$q], settings$corft[job$t]))
    }
    flush.console()
    invisible(NULL)
  }
  for (worker in seq_along(cl)) dispatch(worker)
  report(TRUE)
  while (any(!is.na(active))) {
    busy <- which(!is.na(active))
    ready <- socketSelect(lapply(cl[busy], function(node) node[[1L]]$con),
                          timeout=min(1, progress_seconds))
    for (worker in busy[ready]) {
      id <- active[worker]
      value <- receive(cl[[worker]][[1L]])
      try(parallel::stopCluster(cl[[worker]]), silent=TRUE)
      cl[worker] <- list(NULL)
      if (inherits(value, "try-error"))
        stop("Condition ", id, " failed: ", as.character(value),
             "\nCompleted-condition checkpoints remain available for restart.")
      results[[id]] <- value
      active[worker] <- NA_integer_
      completed <- completed + 1L
      dispatch(worker)
    }
    report()
  }
  report(TRUE)
  results
}

# Check that a saved condition is complete
checkpoint_valid <- function(saved, job, signature, repetitions, methods) {
  expected_dim <- c(length(methods), as.integer(repetitions))
  is.list(saved) && identical(saved$signature, signature) &&
    identical(saved$condition, job) && is.list(saved$result) &&
    is.list(saved$result$detres) &&
    is.matrix(saved$result$detres[[1]]) &&
    identical(dim(saved$result$detres[[1]]), expected_dim) &&
    is.matrix(saved$result$detres$status) &&
    identical(dim(saved$result$detres$status), expected_dim) &&
    !anyNA(saved$result$detres$status) &&
    !any(saved$result$detres$status == "not_run") &&
    length(saved$result$detres$unassignedEGA) == repetitions &&
    is.numeric(saved$result$specres) && length(saved$result$specres) == 1L + 8L * length(methods) &&
    identical(rownames(saved$result$detres[[1]]), methods) &&
    identical(rownames(saved$result$detres$status), methods) &&
    identical(dim(saved$result$detres$recovery), c(expected_dim, 7L))
}

# Save the results of a condition
checkpoint_write <- function(result, job) {
  target <- job$.checkpoint_file
  if (is.null(target)) return(invisible(NULL))
  condition <- job[!startsWith(names(job), ".")]
  saved <- list(signature=job$.checkpoint_signature, condition=condition,
                result=result, saved_at=Sys.time())
  tmp <- tempfile(pattern=".pending-", tmpdir=dirname(target))
  on.exit(if (file.exists(tmp)) unlink(tmp), add=TRUE)
  saveRDS(saved, tmp, compress=FALSE, version=2)
  if (!file.rename(tmp, target)) stop("Could not save checkpoint: ", target)
  invisible(NULL)
}

# Run a condition and save its networks and results
checkpoint_run_condition <- function(job) {
  result <- run_condition(job)
  if (!is.null(job$.checkpoint_file)) {
    target <- sub("condition-", "networks-", job$.checkpoint_file, fixed=TRUE)
    saved <- list(signature=job$.checkpoint_signature, condition=job[!startsWith(names(job), ".")],
                  samples=result$networks, saved_at=Sys.time())
    tmp <- tempfile(pattern=".pending-", tmpdir=dirname(target))
    saveRDS(saved, tmp, version=2)
    if (!file.rename(tmp, target)) stop("Could not save networks: ", target)
  }
  result$networks <- NULL
  checkpoint_write(result, job)
  if (!is.null(job$.checkpoint_file)) {
    cat(sprintf("SAVED condition %d/%d\n", job$.progress_id, job$.progress_total))
    flush.console()
  }
  result
}

# Load the completed conditions
checkpoint_prepare <- function(jobs, directory, context) {
  results <- vector("list", length(jobs))
  if (is.null(directory)) return(list(jobs=jobs, results=results, pending=seq_along(jobs)))
  raw_jobs <- lapply(jobs, function(job) job[!startsWith(names(job), ".")])
  signature <- checkpoint_signature(raw_jobs, context)
  directory <- file.path(directory, signature$key)
  if (!dir.exists(directory) && !dir.create(directory, recursive=TRUE))
    stop("Cannot create checkpoint folder: ", directory)
  directory <- normalizePath(directory, winslash="/", mustWork=TRUE)
  manifest_file <- file.path(directory, "manifest.rds")
  if (!file.exists(manifest_file)) saveRDS(signature$manifest, manifest_file)
  repetitions <- get("iter", envir=context, inherits=TRUE)
  for (id in seq_along(jobs)) {
    target <- file.path(directory, sprintf("condition-%04d.rds", id))
    jobs[[id]]$.checkpoint_file <- target
    jobs[[id]]$.checkpoint_signature <- signature$key
    if (!file.exists(target)) next
    saved <- tryCatch(readRDS(target), error=function(e) NULL)
    valid <- tryCatch(checkpoint_valid(saved, raw_jobs[[id]], signature$key, repetitions,
                                      signature$manifest$settings$methods),
                      error=function(e) FALSE)
    networks_file <- sub("condition-", "networks-", target, fixed=TRUE)
    if (isTRUE(valid) && file.exists(networks_file)) {
      results[[id]] <- saved$result
    } else {
      invalid <- tempfile(pattern=paste0(basename(target), ".invalid-"), tmpdir=directory)
      if (!file.rename(target, invalid)) stop("Cannot move invalid checkpoint: ", target)
      message("Checkpoint ", id, " is invalid; this condition will be rerun.")
    }
  }
  pending <- which(vapply(results, is.null, logical(1)))
  message("Checkpoints: ", length(jobs)-length(pending), "/", length(jobs),
          " loaded; ", length(pending), " remaining.\nFolder: ", directory)
  list(jobs=jobs, results=results, pending=pending)
}

######################
### RUN SIMULATION ###
######################

  iter <- 100 #Number of replications
  workers <- 5L #Number of parallel workers
  output_dir <- file.path(here,"Rerun")
  checkpoint_dir <- file.path(output_dir, "checkpoints")
  walkov_cutoff <- 0.20 #Walk-Ov network loading cutoff
  methods <- c("ORM", "WalkOV", "Bridge20")
  sapply(c("detres", "detres2", "detres3", "detres4", "detres5", "detres6", "detres7",
           "specres", "specres2", "specres3", "specres4", "specres5", "specres6", "specres7"), function(n) {
             assign(n, list(), envir = .GlobalEnv)})

  vartype <- design.data.types #Variable type
  primload <- design.primary.loadings #Primary factor loading
  ncrosst <- design.overlap #Proportion of overlapping items
  nvart <- design.items.per.factor #Number of variables per factor
  sampt <- design.sample.sizes #Sample size
  nfact <- design.factors #Number of factors
  corft <- design.factor.correlations #Factor correlation

  # Run one condition
  run_condition <- function(condition) {
    u <- condition$u
    h <- condition$h
    q <- condition$q
    k <- condition$k
    j <- condition$j
    i <- condition$i
    t <- condition$t
    condition_started <- proc.time()[["elapsed"]]
    condition_label <- sprintf(
      "condition %d/%d | %s | loading=%.2f | cross=%.3f | items/factor=%d | N=%d | factors=%d | correlation=%.2f",
      condition$.progress_id, condition$.progress_total, vartype[u], primload[h],
      ncrosst[q], nvart[k], sampt[j], nfact[i], corft[t])
    cat(sprintf("START [worker %d] %s\n", Sys.getpid(), condition_label))
    flush.console()

    scores <- matrix(NA_real_, length(methods), iter, dimnames=list(methods, NULL))
    status <- matrix("not_run", length(methods), iter, dimnames=list(methods, NULL))
    unassignedEGA <- rep(NA_integer_, iter)
    recovery_names <- c("Omega", "Sensitivity", "Specificity", "BiasError", "AbsError",
                        "StrictSensitivity", "StrictSpecificity")
    recovery <- array(NA_real_, c(length(methods), iter, length(recovery_names)),
                      dimnames=list(methods, NULL, recovery_names))

    redraws <- rep(NA_integer_, iter)
    networks <- vector("list", iter)
    # Skip designs with communality above the maximum
    if (!feasible.design(primload[h], corft[t], ncrosst[q])) {
      status[, ] <- "infeasible_design"
      iter_seq <- integer(0)
    } else iter_seq <- seq_len(iter)
    for (w in iter_seq) {
      # Seed shared across primary loadings and data types (common random numbers)
      replication_seed <- 20000 + (((((q - 1) * length(nvart) + k - 1) * length(sampt) + j - 1) *
                                    length(nfact) + i - 1) * length(corft) + t - 1) * iter + w
      # Generate the data and estimate the network (EBICglasso, Walktrap)
      drawn <- tryCatch(data.gen.nonempty(ncross=ncrosst[q], nvar=nvart[k], n=sampt[j], nfac=nfact[i],
                          load=primload[h], crosssd=generator.crosssd, corf=corft[t], type=vartype[u],
                          seed=replication_seed,
                          estimate=function(x) EGA(x, model="glasso", algorithm="walktrap", plot.EGA=FALSE)),
                          error=identity)
      if (inherits(drawn, "error")) {
        status[, w] <- paste("data_error:", conditionMessage(drawn))
        next
      }
      datatot <- drawn$generated
      data <- datatot[[1L]]
      ndimEGA <- drawn$fit
      redraws[w] <- drawn$redraws
      network <- ndimEGA$network
      diag(network) <- 0
      ndimEGA$network <- network
      nodes <- colnames(data)
      unassignedEGA[w] <- sum(is.na(ndimEGA$wc[nodes]))
      # Save the network, Walktrap communities and true communities
      networks[[w]] <- list(seed=replication_seed, redraws=drawn$redraws, nodes=nodes,
                            weights=network[lower.tri(network)], walktrap=unname(ndimEGA$wc[nodes]),
                            truth=datatot[[5L]], overlap=datatot[[4L]])
      if (any(!is.finite(network))) {
        status[, w] <- "nonfinite_network"
        next
      }
      if (sum(abs(network)) == 0) {
        status[, w] <- "empty_network"
        unassignedEGA[w] <- length(nodes)
        recovery[, w, ] <- rep(cover_recovery(datatot[[5L]], list(), nodes, datatot[[4L]], nfact[i]),
                               each = length(methods))
        next
      }

      # Fit the methods (no WOS search if EGA finds one dimension)
      unidimensional <- wos_unidimensional(ndimEGA)
      networks[[w]]$unidimensional <- unidimensional
      fitted <- fit_methods(network, ndimEGA, unidimensional, datatot[[5L]], datatot[[4L]],
                            nodes, nfact[i], replication_seed)
      networks[[w]]$covers <- fitted$covers
      scores[, w] <- fitted$scores
      status[, w] <- fitted$status
      if (!is.null(fitted$recovery)) recovery[, w, ] <- fitted$recovery[, recovery_names]
    }

    # Means across replications completed by all methods
    paired <- colSums(status == "completed" | status == "empty_network") == length(methods)
    scored <- paired & colSums(is.finite(scores)) == length(methods)
    mean_score <- function(x) if (any(scored)) mean(x[scored]) else NA_real_
    specres <- c(setNames(apply(scores, 1L, mean_score), paste0("MeanScore", methods)),
               NPaired=sum(paired))
    for (metric in recovery_names) {
      available <- colSums(is.finite(recovery[, , metric, drop=FALSE]), dims=1L)
      valid <- paired & as.vector(available) == length(methods)
      specres[paste0("Mean", metric, methods)] <-
        if (any(valid)) rowMeans(recovery[, valid, metric, drop=FALSE], dims=1L) else NA_real_
    }
    detres <- list(scores, status=status, unassignedEGA=unassignedEGA, recovery=recovery, redraws=redraws)
    cat(sprintf("DONE  [worker %d] %s | %d/%d paired runs | %.1f seconds\n",
                Sys.getpid(), condition_label, sum(paired), iter,
                proc.time()[["elapsed"]] - condition_started))
    flush.console()
    list(detres=detres, specres=specres, networks=networks)
  }

  # Simulation conditions
  conditions <- expand.grid(t=seq_along(corft), i=seq_along(nfact),
                            j=seq_along(sampt), k=seq_along(nvart),
                            q=seq_along(ncrosst), h=seq_along(primload),
                            u=seq_along(vartype))
  condition_jobs <- lapply(seq_len(nrow(conditions)), function(r) as.list(conditions[r, ]))

  # Identify the settings and code, so saved results are only reused if both are the same
  checkpoint_signature <- function(jobs, context) {
    settings <- mget(c("iter", "qorm_c", "qorm_beta", "qorm_lambda", "qorm_mu", "walkov_cutoff", "wos_budget", "wos_shakes", "wos_tolerance", "wos_max_extra", "wos_not_computed", "wos_split_sizes",
      "methods", "vartype", "primload", "ncrosst", "nvart", "sampt", "nfact", "corft"),
      envir=context, inherits=TRUE)
    definitions <- c("data.gen", "data.gen.nonempty", "population.model", "simulate.sample",
      "prepare_qorm", "qorm_membership", "prepare_scaled_orm_score",
      "walktrap_reference", "wos_unidimensional", "walkov_cover", "bridge_cover", "optimize_orm_cover", "wos_vns", "wos_best_bipartition",
      "wos_canonical", "wos_key", "wos_split", "align_to_reference",
      "recovery_metrics", "cover_recovery", "placement_recovery", "fit_methods", "run_condition")
    code <- lapply(mget(definitions, envir=context, inherits=TRUE), function(f) {
      list(formals=formals(f), body=deparse(body(f)))
    })
    packages <- c("EGAnet", "GenOrd")
    versions <- setNames(vapply(packages, function(p) as.character(getNamespaceVersion(p)),
                               character(1)), packages)
    manifest <- list(format=1L, jobs=jobs, settings=settings, code=code,
                     packages=versions, R=as.character(getRversion()), RNG=RNGkind())
    path <- tempfile(fileext=".rds")
    on.exit(unlink(path), add=TRUE)
    saveRDS(manifest, path, compress=FALSE, version=2)
    list(key=unname(tools::md5sum(path)), manifest=manifest)
  }

  # Run all the conditions
  run_conditions <- function(jobs, workers=4L, checkpoint_dir=NULL, progress_seconds=15) {
    if (length(workers) != 1L || !is.finite(workers) || workers < 1 || workers != floor(workers))
      stop("workers must be a positive integer.")
    jobs <- lapply(seq_along(jobs), function(id) {
      job <- jobs[[id]]
      job$.progress_id <- id
      job$.progress_total <- length(jobs)
      job
    })
    state <- checkpoint_prepare(jobs, checkpoint_dir, environment(run_condition))
    jobs <- state$jobs
    results <- state$results
    pending <- state$pending
    if (!length(pending)) return(results)
    if (workers == 1L) {
      results[pending] <- lapply(jobs[pending], checkpoint_run_condition)
      return(results)
    }
    dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
    worker_log <- file.path(output_dir, "Simulation2-workers.log")
    # Workers use a copy of the code, so it can be edited during the simulation
    code_dir <- tempfile("study2-code-")
    dir.create(code_dir)
    if (!all(file.copy(file.path(algorithm_dir,c("Qorm.R", "WOS.R", "Qorm.cpp")), code_dir))) stop("Could not copy the worker code.")
    cpp_cache <- file.path(code_dir, "cpp")
    qorm_enable_cpp(code_dir, cpp_cache)
    launch_worker <- function() {
      cl <- parallel::makePSOCKcluster(1L, setup_timeout=60, outfile=worker_log)
      ready <- FALSE
      on.exit(if (!ready) try(parallel::stopCluster(cl), silent=TRUE), add=TRUE)
      parallel::clusterCall(cl, function(path) {
        assign(".simulation_message_log", file(path, open="a"), envir=.GlobalEnv)
        sink(get(".simulation_message_log", envir=.GlobalEnv), type="message")
        NULL
      }, worker_log)
      parallel::clusterEvalQ(cl, {library(EGAnet); library(GenOrd); NULL})
      parallel::clusterCall(cl, function(folder, cache) {
        for (file in c("Qorm.R", "WOS.R")) source(file.path(folder, file))
        qorm_enable_cpp(folder, cache)
        NULL
      }, code_dir, cpp_cache)
      parallel::clusterExport(cl, c("run_condition", "checkpoint_run_condition", "checkpoint_write",
        "walkov_cover", "bridge_cover", "cover_recovery", "recovery_metrics", "placement_recovery", "fit_methods",
        "vartype", "primload", "ncrosst", "nvart", "sampt", "nfact", "corft",
        "iter", "methods", "walkov_cutoff", data.generator.names),
        envir=environment(run_condition))
      ready <- TRUE
      cl
    }
    start_worker <- function() {
      for (attempt in 1:5) {
        cl <- tryCatch(launch_worker(), error=identity)
        if (!inherits(cl, "error")) return(cl)
        message("Worker did not start (attempt ", attempt, "): ", conditionMessage(cl))
        Sys.sleep(5)
      }
      stop("Could not start a worker: ", conditionMessage(cl))
    }
    message("Running ", length(pending), " remaining conditions of ", length(jobs), " on ", workers,
            " workers. Console progress every ", progress_seconds, " seconds.\n",
            "Detailed worker output and warnings: ", worker_log)
    parallel_conditions_progress(start_worker, workers, jobs, pending, results,
                                 environment(run_condition), progress_seconds)
  }
  # Not run when only the functions are loaded (COVER_SIM_DEFINE_ONLY = 1)
  if (!identical(Sys.getenv("COVER_SIM_DEFINE_ONLY"), "1")) {
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  condition_results <- run_conditions(condition_jobs, workers, checkpoint_dir)

  # Organise the results by condition
  condition_index <- 0L
  for (u in seq_along(vartype)) {
  for (h in seq_along(primload)) {
  for (q in seq_along(ncrosst)) {
  for (k in seq_along(nvart)) {
  for (j in seq_along(sampt)) {
  for (i in seq_along(nfact)) {
  for (t in seq_along(corft)) {
    condition_index <- condition_index + 1L
    detres[[t]] <- condition_results[[condition_index]]$detres
    specres[[t]] <- condition_results[[condition_index]]$specres
  }
    detres2[[i]] <- detres
    specres2[[i]] <- specres
  }
    detres3[[j]] <- detres2
    specres3[[j]] <- specres2
  }
    detres4[[k]] <- detres3
    specres4[[k]] <- specres3
  }
    detres5[[q]] <- detres4
    specres5[[q]] <- specres4
  }
    detres6[[h]] <- detres5
    specres6[[h]] <- specres5
  }
    detres7[[u]] <- detres6
    specres7[[u]] <- specres6
  }

###########################
### FORMATTING THE DATA ###
###########################

vartypes <- unname(c(Continuous="Cont", Ordinal="Ord", Dichotomous="Dich")[vartype])
primloads <- paste0(sprintf("%.2f", primload), "Load")
crosses <- unname(c("0"="000Cross", "0.125"="125Cross", "0.25"="Cross250")[as.character(ncrosst)])
vars <- paste0(nvart, "Var")
sizes <- paste0(sampt, "Size")
factors <- paste0(nfact, "Fac")
cors <- paste0(sprintf("%.2f", corft), "Fcor")

SimuResFinal <- data.frame()
long_data <- data.frame()
counter <- 1L
for (u in seq_along(vartype)) {
for (h in seq_along(primload)) {
for (q in seq_along(ncrosst)) {
for (k in seq_along(nvart)) {
for (j in seq_along(sampt)) {
for (i in seq_along(nfact)) {
for (t in seq_along(corft)) {
  condition <- data.frame(counter=counter, datacat=vartypes[u], priml=primloads[h],
                          cross=crosses[q], itperfac=vars[k], size=sizes[j],
                          fc=factors[i], cor=cors[t])
  summary <- specres7[[u]][[h]][[q]][[k]][[j]][[i]][[t]]
  SimuResFinal <- rbind(SimuResFinal, cbind(condition, as.data.frame(as.list(summary))))
  detailed <- detres7[[u]][[h]][[q]][[k]][[j]][[i]][[t]]
  for (method in seq_along(methods)) {
    long_data <- rbind(long_data, cbind(condition[rep(1L, iter), ],
      data.frame(Method=methods[method],
                 V=seq_len(iter), Value=as.numeric(detailed[[1]][method, ]),
                 Status=detailed$status[method, ],
                 UnassignedEGA=detailed$unassignedEGA),
      as.data.frame(matrix(detailed$recovery[method, , ], nrow=iter,
                           dimnames=list(NULL, dimnames(detailed$recovery)[[3]])))))
  }
  counter <- counter + 1L
}}}}}}}
rownames(SimuResFinal) <- rownames(long_data) <- NULL

# Preserve the simulation checkpoint format. Export only exact placement measures.
strict_names <- c("StrictSensitivity", "StrictSpecificity")
stopifnot(all(strict_names %in% names(long_data)),
          all(as.vector(outer(paste0("Mean", strict_names), methods, paste0)) %in% names(SimuResFinal)))
long_data <- long_data[, !names(long_data) %in% c("Sensitivity", "Specificity"), drop = FALSE]
SimuResFinal <- SimuResFinal[, !grepl("^Mean(Sensitivity|Specificity)", names(SimuResFinal)), drop = FALSE]

# Save the results (V = replication)
prefix <- file.path(output_dir, "Simulation2")
write.csv(SimuResFinal, paste0(prefix, "-Summary.csv"), row.names=FALSE)
write.csv(long_data, paste0(prefix, "-Detailed.csv"), row.names=FALSE)
detail <- long_data
save(detail, SimuResFinal, file=paste0(prefix,".RData"))
message("Results written to ",output_dir)
}
