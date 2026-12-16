# Adjusted Omega and item-level overlap recovery; percentages match the original.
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
