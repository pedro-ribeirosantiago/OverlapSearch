### Faster ordinal data generation

# GenOrd's contord and ordcont with their pair loops in C++ (Ordinal.cpp).
# Each cell probability is the same mvtnorm call that pmvt makes, and the moments
# follow R's order of operations, so the ordinal matrices and data are identical
# to GenOrd's. Covers the settings used here: df = Inf, Spearman = FALSE and the
# default support; other settings stop with an error.

ordinal_cpp_functions <- function(folder = getwd(), cache = file.path(tempdir(), "ordinal-cpp")) {
  tools <- "/Library/Developer/CommandLineTools"
  if (Sys.info()[["sysname"]] == "Darwin" && !nzchar(Sys.getenv("DEVELOPER_DIR")) && dir.exists(tools)) {
    Sys.setenv(DEVELOPER_DIR = tools)
    on.exit(Sys.unsetenv("DEVELOPER_DIR"), add = TRUE)
  }
  compiled <- new.env()
  Rcpp::sourceCpp(file.path(folder, "Ordinal.cpp"), cacheDir = cache, env = compiled)
  check <- function(marginal, Sigma) {
    if (!all(unlist(lapply(marginal, function(x) (sort(x) == x & min(x) > 0 & max(x) < 1)))))
      stop("Error in assigning marginal distributions!")
    if (!isSymmetric(Sigma) | min(eigen(Sigma)$values) < 0 | !all(diag(Sigma) == 1))
      stop("Correlation matrix not valid!")
  }
  setup <- function(marginal, support, Spearman, df) {
    if (Spearman || !is.infinite(df)) stop("The C++ GenOrd covers Spearman = FALSE and df = Inf only.")
    if (length(support) == 0L) support <- lapply(marginal, function(m) seq_len(length(m) + 1L))
    list(L = lapply(marginal, function(m) c(-Inf, qt(m, df = df), Inf)),
         support = lapply(support, as.double))
  }
  contord <- function(marginal, Sigma, support = list(), Spearman = FALSE, df = Inf,
                      integerdf = TRUE, prob = FALSE) {
    if (prob) stop("The C++ GenOrd does not return cell probabilities.")
    check(marginal, Sigma)
    s <- setup(marginal, support, Spearman, df)
    compiled$contord_cpp(s$L, s$support, Sigma)
  }
  ordcont <- function(marginal, Sigma, support = list(), Spearman = FALSE,
                      epsilon = 1e-06, maxit = 100, df = Inf) {
    check(marginal, Sigma)
    k <- length(marginal)
    s <- setup(marginal, support, Spearman, df)
    for (g in 2:k) if (det(Sigma[1:g, 1:g]) <= 0) stop("Main minor number ", g, " is not positive!", "\n")
    bounds <- GenOrd::corrcheck(marginal, s$support, Spearman)
    if (sum(bounds[[1]] <= Sigma & Sigma <= bounds[[2]]) != k^2)
      stop("Some correlation coefficients are not feasible!", "\n",
           "Please use function corrcheck to get lower and upper bounds!", "\n")
    fit <- compiled$ordcont_cpp(s$L, s$support, Sigma, epsilon, as.integer(maxit))
    S <- fit$SigmaC
    if (eigen(S)$values[k] <= 0) {
      message("The Sigma matrix is not coherent with the given margins or\nit is impossible to find a feasible correlation matrix for MVN\nensuring Sigma for the given margins")
      S <- matrix(NA, k, k)
      diag(S) <- 1
    }
    storage.mode(fit$niter) <- "double"
    list(SigmaC = S, SigmaO = fit$SigmaO, Sigma = Sigma, niter = fit$niter,
         maxerr = max(abs(fit$SigmaO - Sigma)))
  }
  list(contord = contord, ordcont = ordcont)
}

# Put the C++ contord and ordcont in place of GenOrd's after checking that they
# give identical ordinal matrices and data. GenOrd::ordsample then uses them.
ordinal_enable_cpp <- function(folder = getwd(), cache = file.path(tempdir(), "ordinal-cpp")) {
  ns <- asNamespace("GenOrd")
  if (!is.null(attr(get("contord", envir = ns), "genord"))) return(invisible(TRUE))  # already in place
  original <- list(contord = get("contord", envir = ns), ordcont = get("ordcont", envir = ns))
  fast <- ordinal_cpp_functions(folder, cache)
  ordsample <- function(using) {
    f <- get("ordsample", envir = ns)
    kernel <- new.env(parent = ns)
    kernel$ordcont <- using$ordcont
    environment(f) <- kernel
    f
  }
  saved <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (is.null(saved)) rm(".Random.seed", envir = .GlobalEnv) else
    assign(".Random.seed", saved, envir = .GlobalEnv), add = TRUE)
  set.seed(1)
  J <- 6L
  L <- matrix(runif(J * 2L, .2, .7), J)
  R <- tcrossprod(L) + diag(1 - rowSums(L^2) / 2, J)
  R <- cov2cor(R)
  for (cuts in list(.5, c(.2, .4, .6, .8))) {
    marginal <- replicate(J, cuts, simplify = FALSE)
    a <- suppressWarnings(original$contord(marginal, R))
    if (!identical(a, fast$contord(marginal, R)))
      stop("The C++ contord does not reproduce GenOrd. GenOrd is unchanged.", call. = FALSE)
    set.seed(2); x <- suppressWarnings(ordsample(original)(300, marginal, a)); s1 <- .Random.seed
    set.seed(2); y <- ordsample(fast)(300, marginal, a); s2 <- .Random.seed
    if (!identical(x, y) || !identical(s1, s2))
      stop("The C++ ordcont does not reproduce GenOrd. GenOrd is unchanged.", call. = FALSE)
  }
  attr(fast$contord, "genord") <- original
  utils::assignInNamespace("contord", fast$contord, "GenOrd")
  utils::assignInNamespace("ordcont", fast$ordcont, "GenOrd")
  invisible(TRUE)
}
