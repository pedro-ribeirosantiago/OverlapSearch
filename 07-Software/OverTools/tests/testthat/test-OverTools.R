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

# V4 belongs to V1-V4 and is linked to V5 and V6 only, within community V5-V10.
thinning_network <- function() {
  W <- matrix(0, 10, 10, dimnames = list(paste0("V", 1:10), paste0("V", 1:10)))
  W[1:4, 1:4] <- .3; W[5:10, 5:10] <- .25
  W[4, 5:6] <- W[5:6, 4] <- .25
  W[4, 7:10] <- W[7:10, 4] <- .02
  diag(W) <- 0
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

test_that("Splitting the secondary community does not inflate the overlapping-as-member loading", {
  W <- thinning_network()
  whole <- list(paste0("V", 1:4), paste0("V", 4:10))
  split <- list(paste0("V", 1:4), c("V4", "V5", "V6"), paste0("V", 7:10))
  # V4's loading on V4-V6 is limited at its loading with V7-V10 merged back in.
  expect_equal(Qorm(W, split)$overlapping_as_member, Qorm(W, whole)$overlapping_as_member,
               tolerance = 1e-12)
  expect_gt(Qorm(W, whole)$Qorm, Qorm(W, split)$Qorm)
  expect_equal(prepare_qorm(W)(qorm_membership(split, rownames(W))), Qorm(W, split)$Qorm,
               tolerance = 1e-10)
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
  expect_output(print(Qorm(W, truth)), "^Qorm: [0-9.]+$")
  expect_output(print(summary(Qorm(W, truth))), "V4: communities 1, 2 \\(primary: 1\\)")
})

test_that("The Qorm object holds the manuscript terms", {
  W <- population_network()
  d <- Qorm(W, list(paste0("V", 1:4), paste0("V", 4:8)))
  expect_named(d, c("Qorm", "Qp", "Rover", "overlapping_as_member", "overlap_penalty",
                    "expected_leakage", "misplacement_penalty", "primary", "communities",
                    "overlapping", "misplaced"))
  expect_equal(d$Qorm, d$Qp + d$Rover)
  expect_equal(d$Rover, d$overlapping_as_member - d$overlap_penalty -
                 d$expected_leakage - d$misplacement_penalty)
})

test_that("The Qorm summary adds up to the overlap reward", {
  W <- population_network()
  J <- nrow(W)
  for (C in list(list(paste0("V", 1:4), paste0("V", 4:8)),
                 list(A = paste0("V", 1:4), B = paste0("V", c(4:5, 7:8)), C = c("V4", "V6")),
                 list(paste0("V", c(1:3, 5)), paste0("V", c(4, 6:8)), c("V2", "V7")))) {
    d <- Qorm(W, C)
    o <- d$overlapping
    expect_equal(nrow(o), sum(lengths(C)) - length(unique(unlist(C))))
    expect_equal(4 * sum(o$overlapping_as_member) / (2 * J), d$overlapping_as_member)
    expect_equal(4 * sum(o$expected_leakage) / (2 * J), d$expected_leakage)
    expect_equal(4 * sum(d$misplaced$penalty) / (2 * J), d$misplacement_penalty)
    expect_equal(4 * (sum(o$contribution) - sum(d$misplaced$penalty)) / (2 * J), d$Rover)
  }
  s <- summary(Qorm(W, list(A = paste0("V", 1:4), B = paste0("V", 4:8))))
  expect_s3_class(s, "summary.Qorm")
  expect_output(print(s), "Overlap penalty \\(tau\\): 0.246")
  expect_output(print(s), "V4: communities A, B \\(primary: A\\)")
  expect_output(print(s), "Overlapping-as-member loadings")
  expect_false(any(grepl("Misplaced", capture.output(print(s)))))
  misplaced <- summary(Qorm(W, list(A = paste0("V", 1:3), B = paste0("V", 4:8), C = c("V2", "V6"))))
  expect_gt(nrow(misplaced$misplaced), 0)
  expect_output(print(misplaced), "Misplaced nodes")
  expect_output(print(summary(Qorm(W, list(paste0("V", 1:4), paste0("V", 5:8))))),
                "Overlapping nodes: None")
  expect_output(print(summary(Qorm(W, list(paste0("V", 1:3), paste0("V", 5:8))))),
                "Nodes in no community: V4")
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

test_that("plotOverlap shortens labels to five letters and draws them at one size", {
  W <- population_network()
  C <- list(paste0("V", 1:4), paste0("V", 4:8))
  labels <- c("energetic", "at.ease", "Loss of interest", "x9", "item.01", "item.02",
              "calm", "Depressed mood")
  p <- plotOverlap(W, C, labels = labels)
  expect_equal(p$data$label, c("energ", "ease", "LosIn", "x9", "item.01", "item.02",
                               "calm", "DepMo"))
  expect_equal(plotOverlap(W, C, labels = labels, label.length = NULL)$data$label, labels)
  expect_equal(plotOverlap(W, C, labels = labels, label.length = 3)$data$label,
               c("ene", "eas", "LoI", "x9", "item.01", "item.02", "cal", "DeM"))
  expect_error(plotOverlap(W, C, label.length = 0), "label.length")
  expect_error(plotOverlap(W, C, label.equal = NA), "label.equal")
  sizes <- function(plot) {
    layer <- Filter(function(l) inherits(l$geom_params$grob, "overlap_labels"), plot$layers)[[1]]
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grid::grid.newpage()
    grid::makeContent(layer$geom_params$grob)$children[[1]]$gp$fontsize
  }
  long <- plotOverlap(W, C, labels = labels, label.length = NULL)
  expect_length(unique(sizes(long)), 1L)
  expect_gt(length(unique(sizes(plotOverlap(W, C, labels = labels, label.length = NULL,
                                            label.equal = FALSE)))), 1L)
})
