here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "SupplementaryNote1.R")
  hit <- paths[basename(paths) == "SupplementaryNote1.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
### Supplementary Note 1. Calculating Qorm
# Example network and cover
nodes <- c("A1", "A2", "B1", "B2", "X")
W <- matrix(0, 5, 5, dimnames = list(nodes, nodes))
W["A1", "A2"] <- W["A2", "A1"] <- 0.500
W["B1", "B2"] <- W["B2", "B1"] <- 0.490
W["A1", "B1"] <- W["B1", "A1"] <- 0.010
W["A2", "B2"] <- W["B2", "A2"] <- 0.015
W["X", "A1"]  <- W["A1", "X"]  <- 0.420
W["X", "A2"]  <- W["A2", "X"]  <- 0.380
W["X", "B1"]  <- W["B1", "X"]  <- 0.245
W["X", "B2"]  <- W["B2", "X"]  <- 0.215
absW <- abs(W)

membership <- matrix(c(1, 1, 0, 0, 1,
                       0, 0, 1, 1, 1), nrow = 5,
                     dimnames = list(nodes, c("C1", "C2")))

n <- 5          # number of nodes
# Substantive factor cross-loading threshold of .32 (Costello & Osborne, 2005).
# The corresponding median network loading in the Study 1 pilot defines tau.
c_cut <- 0.246  # overlap penalty (tau)
beta <- 1       # weight of the expected leakage
lambda <- 4     # weight of the overlap term
mu <- 1         # weight of the misplacement penalty
strength <- rowSums(absW)
two_w <- sum(strength)                     # 2w = sum of all node strengths
cat("Network:\n"); print(W)
cat("\nCover:\n"); print(membership)
cat(sprintf("\nn = %d, 2w = %.3f\n", n, two_w))

# 1. Modularity matrix
B <- absW - outer(strength, strength) / two_w
cat("\nStep 1. Strengths:\n"); print(round(strength, 3))
cat("Modularity matrix B:\n"); print(round(B, 4))

# 2. Primary community of the overlapping node X
to_C1 <- B["X", "A1"] + B["X", "A2"]
to_C2 <- B["X", "B1"] + B["X", "B2"]
cat(sprintf("\nStep 2. B to C1 = %.4f, B to C2 = %.4f\n", to_C1, to_C2))
primary <- c(A1 = "C1", A2 = "C1", B1 = "C2", B2 = "C2", X = if (to_C1 >= to_C2) "C1" else "C2")
secondary <- setdiff(c("C1", "C2"), primary[["X"]])
cat("Primary partition P:\n"); print(primary)

# 3. Modularity of the primary partition, Q(P)
same <- outer(primary, primary, "==")
Q <- sum(B[same]) / two_w
cat(sprintf("\nStep 3. Q(P) = sum of B_ij within communities / 2w = %.4f\n", Q))

# 4. Standardized network loadings on P (revised loadings, EGAnet)
# All edges are positive, so no signs need to be reversed.
P1 <- names(primary)[primary == "C1"]
P2 <- names(primary)[primary == "C2"]
unstd <- matrix(0, 5, 2, dimnames = list(nodes, c("C1", "C2")))
for (i in P1) {
  unstd[i, "C1"] <- sum(absW[i, setdiff(P1, i)]) * length(P1) / (length(P1) - 1)
  unstd[i, "C2"] <- sum(absW[i, P2])
}
for (i in P2) {
  unstd[i, "C2"] <- sum(absW[i, setdiff(P2, i)]) * length(P2) / (length(P2) - 1)
  unstd[i, "C1"] <- sum(absW[i, P1])
}
S <- c(C1 = sum(unstd[P1, "C1"]), C2 = sum(unstd[P2, "C2"]))
scale <- pmax(1, S)^(1 / log(2 * c(C1 = length(P1), C2 = length(P2))))
L <- sweep(unstd, 2, scale, "/")
cat("\nStep 4. Unstandardized loadings:\n"); print(round(unstd, 4))
cat("S_h:", round(S, 4), "  divisors max(1, S_h)^(1/ln(2 n_h)):", round(scale, 4), "\n")
cat("Standardized loadings L:\n"); print(round(L, 4))

# 4b. Overlapping-as-member loading of X on its secondary community
h_members <- c(names(primary)[primary == secondary], "X")
unstd_h <- sapply(h_members, function(i) sum(absW[i, setdiff(h_members, i)]) * length(h_members) / (length(h_members) - 1))
S_h <- sum(unstd_h)
divisor_h <- max(1, S_h)^(1 / log(2 * length(h_members)))
L_overlapping_as_member <- unstd_h[["X"]] / divisor_h
cat(sprintf("\nStep 4b. With X moved into %s: S_h = %.4f, X's overlapping-as-member loading = %.4f / %.4f = %.4f\n",
            secondary, S_h, unstd_h[["X"]], divisor_h, L_overlapping_as_member))

# 5. Expected leakage of X onto its secondary community
g <- primary[["X"]]
pure_g <- setdiff(names(primary)[primary == g], "X")
own_g <- mean(L[pure_g, g])
back_gh <- mean(L[pure_g, secondary])
E <- L["X", g] / own_g * back_gh
cat(sprintf("\nStep 5. own_%s = %.4f, back_%s%s = %.4f, E = %.4f x %.4f / %.4f = %.4f\n",
            g, own_g, g, secondary, back_gh, L["X", g], back_gh, own_g, E))

# 6. Misplacement penalty
pure <- c("A1", "A2", "B1", "B2")
misplaced <- sum(sapply(pure, function(j) max(0, L[j, setdiff(c("C1", "C2"), primary[[j]])] - L[j, primary[[j]]])))
cat(sprintf("\nStep 6. Misplacement = %.4f\n", misplaced))

# 7. Qorm
extra <- sum(membership) - n                 # one extra membership (X)
L_extra <- L_overlapping_as_member          # overlapping-as-member loading (Step 4b)
overlap_term <- lambda / (2 * n) * (L_extra - c_cut * extra - beta * E - mu * misplaced)
Q_ORM <- Q + overlap_term
cat(sprintf("\nStep 7. Overlap term = %d / (2 x %d) x (%.4f - %.3f - %.0f x %.4f - %.0f x %.4f) = %.4f\n",
            lambda, n, L_extra, c_cut, beta, E, mu, misplaced, overlap_term))
cat(sprintf("Qorm = Q(P) + overlap term = %.4f + %.4f = %.4f\n", Q, overlap_term, Q_ORM))

source(file.path(here,"../02-Algorithms/Qorm.R"), local=TRUE)
cover <- list(C1 = c("A1", "A2", "X"), C2 = c("B1", "B2", "X"))
Q_function <- Qorm(W, cover)
cat(sprintf("Qorm() from Qorm.R           = %.4f\n", Q_function))
stopifnot(abs(Q_function - Q_ORM) < 1e-10)
cat("The step-by-step value matches Qorm().\n")

# 8. Comparison with fuzzy modularity
assignments <- list(
  "X in C1 only" = list(C1 = c("A1", "A2", "X"), C2 = c("B1", "B2")),
  "X in C2 only" = list(C1 = c("A1", "A2"), C2 = c("B1", "B2", "X")),
  "X in both" = cover
)
comparison <- data.frame(
  Q_ORM = vapply(assignments, Qorm, numeric(1), W = W),
  Q_OV = vapply(assignments, CliquePercolation::FuzzyMod, numeric(1), graph = absW)
)
cat("\nStep 8. Modularity scores for the three assignments of X\n")
print(format(comparison, digits = 4, nsmall = 4))
cat("\nHighest Q_ORM:", rownames(comparison)[which.max(comparison$Q_ORM)],
    "\nHighest Q_OV: ", rownames(comparison)[which.max(comparison$Q_OV)], "\n")
