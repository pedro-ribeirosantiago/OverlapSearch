two_factor_data <- function(n = 600, seed = 1) {
  set.seed(seed)
  f <- matrix(rnorm(n * 2), n)
  X <- cbind(f[, 1] %o% rep(.7, 4), f[, 2] %o% rep(.7, 4)) + matrix(rnorm(n * 8, 0, .7), n)
  X[, 4] <- X[, 4] + .6 * f[, 2]  # V4 also loads on the second factor
  colnames(X) <- paste0("V", 1:8)
  X
}

population_network <- function() {
  L <- cbind(c(.6, .6, .6, .6, 0, 0, 0, 0), c(0, 0, 0, .4, .6, .6, .6, .6))
  R <- L %*% t(L); diag(R) <- 1
  W <- -cov2cor(solve(R)); diag(W) <- 0
  dimnames(W) <- list(paste0("V", 1:8), paste0("V", 1:8))
  W
}

test_that("Qorm equals modularity of |W| without overlap", {
  W <- population_network()
  C <- list(paste0("V", 1:4), paste0("V", 5:8))
  d <- Qorm(W, C)
  expect_equal(d$Qorm, d$Qp)
  expect_equal(d$Rover, 0)
  expect_s3_class(d, "Qorm")
  A <- abs(W); k <- rowSums(A); m <- sum(k)
  same <- outer(rep(1:2, each = 4), rep(1:2, each = 4), "==")
  expect_equal(Qorm(W, C)$Qorm, sum((A - outer(k, k) / m) * same) / m)
})

test_that("Qorm rewards the true overlap and does not depend on order", {
  W <- population_network()
  truth <- list(paste0("V", 1:4), paste0("V", 4:8))
  expect_gt(Qorm(W, truth)$Qorm, Qorm(W, list(paste0("V", 1:4), paste0("V", 5:8)))$Qorm)
  expect_gt(Qorm(W, truth)$Qorm, Qorm(W, list(paste0("V", 1:4), c("V3", paste0("V", 5:8))))$Qorm)
  p <- c(5, 2, 8, 1, 7, 3, 6, 4)
  expect_equal(Qorm(W[p, p], rev(truth))$Qorm, Qorm(W, truth)$Qorm, tolerance = 1e-12)
})

test_that("Qorm validates its inputs", {
  W <- population_network()
  expect_error(Qorm(unname(W), list("V1")), "names")
  expect_error(Qorm(W, list("V99")), "communities")
  expect_error(Qorm(W, list("V1"), tau = -1), "nonnegative")
  expect_true(is.na(Qorm(W * 0, list(paste0("V", 1:8)))$Qorm))
})

test_that("WOS finds the overlapping item, with at most two extra memberships", {
  X <- two_factor_data()
  fit <- WOS(X, plot = FALSE)
  counts <- table(unlist(fit$communities))
  expect_true(all(counts <= 3L))
  expect_equal(names(counts)[counts == 2L], "V4")
  expect_equal(fit$Qorm, Qorm(fit$network, fit$communities)$Qorm, tolerance = 1e-12)
  expect_gte(fit$Qorm, Qorm(fit$network, unname(fit$walktrap))$Qorm - 1e-12)
})

test_that("WOS plots by default and returns the same results", {
  X <- two_factor_data()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(WOS(X)$communities, WOS(X, plot = FALSE)$communities)
  expect_error(WOS(X, plot = NA), "plot")
})

test_that("WOS is reproducible and leaves the random number stream unchanged", {
  X <- two_factor_data()
  set.seed(42); before <- runif(1)
  set.seed(42); fit <- WOS(X, plot = FALSE); after <- runif(1)
  expect_identical(before, after)
  expect_identical(WOS(X, plot = FALSE)$communities, fit$communities)
})

test_that("The WOS search can split a community that Walktrap merged", {
  W <- population_network()
  nodes <- rownames(W)
  score <- prepare_wos_score(W)
  assignment <- wos_search(nodes, list(nodes), score, W)
  expect_gte(length(assignment), 2L)
  expect_gt(score(assignment), score(list(nodes)))
})

test_that("WalkOv returns the Walktrap community assignment plus loading-based overlaps", {
  X <- two_factor_data()
  fit <- WalkOv(X, plot = FALSE)
  expect_error(WalkOv(X, plot = NA), "plot")
  expect_true(all(unlist(fit$walktrap) %in% unlist(fit$communities)))
  # Every overlapping item loads at least .20 on each community it is in.
  for (item in names(which(table(unlist(fit$communities)) > 1L))) {
    held <- names(fit$communities)[vapply(fit$communities, function(g) item %in% g, logical(1))]
    expect_true(all(abs(fit$loadings[item, held]) >= .20))
  }
  expect_equal(sort(unique(unlist(fit$communities))), sort(colnames(X)))
})

test_that("plotOverlap draws community assignments with and without overlap", {
  W <- population_network()
  layout <- cbind(c(0, 0, 1, 1, 2, 2, 3, 3), rep(0:1, 4))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  out <- plotOverlap(W, list(paste0("V", 1:4), paste0("V", 4:8)), layout = layout,
                     edge.labels = TRUE, separator = TRUE)
  expect_s3_class(out, "ggplot")
  expect_silent(print(out))
  xy <- as.matrix(out$data[, c("x", "y")])
  expect_equal(dim(xy), c(8L, 2L))
  expect_true(all(xy >= 0 & xy <= 1))
  again <- plotOverlap(W, list(paste0("V", 1:4), paste0("V", 5:8)), layout = xy)
  expect_equal(again$data[, c("x", "y")], out$data[, c("x", "y")])
  expect_error(plotOverlap(W, list("V1"), edge.labels = NA), "edge.labels")
  expect_error(plotOverlap(W, list("V1"), separator = "yes"), "separator")
  expect_silent(print(plotOverlap(W, list(paste0("V", 1:3)), layout = layout, label.cex = 3)))
  expect_error(plotOverlap(W, list("V9")), "communities")
  expect_error(plotOverlap(W, list(paste0("V", 1:4)), layout = layout[1:3, ]), "layout")
})

test_that("The C++ Qorm equals the R Qorm", {
  set.seed(1)
  n <- 16L
  W <- matrix(runif(n * n, -.1, .35), n)
  W <- (W + t(W)) / 2
  diag(W) <- 0
  scorer <- qorm_cpp_new(W)
  slow <- prepare_qorm_r(W)
  for (k in 1:50) {
    M <- matrix(0, n, 4)
    M[cbind(seq_len(n), rep(1:4, length.out = n))] <- 1
    M[cbind(sample(n, 4), sample(4, 4, replace = TRUE))] <- 1
    expect_equal(qorm_cpp_score(scorer, M, qorm_tau, qorm_lambda)[1L],
                 slow(M), tolerance = 1e-10)
  }
  W <- population_network()
  truth <- list(paste0("V", 1:4), paste0("V", 4:8))
  expect_equal(prepare_qorm(W)(qorm_membership(truth, rownames(W))), Qorm(W, truth)$Qorm,
               tolerance = 1e-10)
  expect_output(print(Qorm(W, truth)), "^\\[1\\] [0-9.]+$")
})

test_that("The Qorm object holds the manuscript terms", {
  W <- population_network()
  d <- Qorm(W, list(paste0("V", 1:4), paste0("V", 4:8)))
  expect_named(d, c("Qorm", "Qp", "Rover", "overlapping_as_member", "overlap_penalty",
                    "expected_leakage", "misplacement_penalty", "primary"))
  expect_equal(d$Qorm, d$Qp + d$Rover)
  expect_equal(d$Rover, d$overlapping_as_member - d$overlap_penalty -
                 d$expected_leakage - d$misplacement_penalty)
})

test_that("WOS and Walk-Ov print summaries", {
  X <- two_factor_data()
  fit <- WOS(X, plot = FALSE)
  expect_s3_class(fit, "WOS")
  expect_output(print(fit), "Walktrap-Guided Overlap Search")
  expect_output(print(fit), "V4: communities 1, 2")
  wo <- WalkOv(X, plot = FALSE)
  expect_s3_class(wo, "WalkOv")
  expect_output(print(wo), "Cut-off: 0.20")
})

test_that("WOS respects the maximum number of communities per item", {
  X <- two_factor_data()
  fit <- WOS(X, max_communities = 1, plot = FALSE)
  expect_true(all(table(unlist(fit$communities)) == 1L))
  expect_error(WOS(X, max_communities = 0, plot = FALSE), "max_communities")
})
