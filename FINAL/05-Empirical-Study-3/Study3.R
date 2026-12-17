# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Study3.R")
  hit <- paths[basename(paths) == "Study3.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
study3_dir <- here
# Keep empirical inputs and generated results outside the manuscript archive.
study3_local <- Sys.getenv("STUDY3_DIR", file.path(here, "..", "..", "Study3-Local"))
data_dir <- file.path(study3_local, "Data")
missing_files <- c("BigFive.zip", "Duek.csv")
missing_files <- missing_files[!file.exists(file.path(data_dir, missing_files))]
if (length(missing_files)) {
  stop("Missing ", paste(missing_files, collapse = ", "), " in ", data_dir,
       ". See FINAL/README.md for the sources and STUDY3_DIR setting.", call. = FALSE)
}
source(file.path(study3_dir,"../02-Algorithms/Qorm.R"),local=TRUE)
source(file.path(study3_dir,"../02-Algorithms/WOS.R"),local=TRUE)
walkov.cutoff <- .20

# EGA's community step with its default Walktrap settings (steps = 4).
# Isolated nodes stay unassigned (NA), as in EGA.
walktrap_partition <- function(W) {
  wc <- EGAnet::community.detection(W, algorithm = "walktrap")
  names(wc) <- rownames(W)
  wc
}

# Walk-OV, as walkov_cover() in SimulationStudy2.R: an item joins every
# community on which its revised standardized network loading is at least the
# cutoff, when that holds for two or more communities.
walkov_cover <- function(W, wc, reference, cutoff = walkov.cutoff) {
  if (length(reference) < 2L) return(reference)
  loads <- suppressMessages(EGAnet::net.loads(W, wc, loading.method = "revised"))$std
  # EGAnet labels communities "01", "02", ... once there are ten or more.
  colnames(loads) <- as.character(suppressWarnings(as.integer(colnames(loads))))
  columns <- intersect(colnames(loads), names(reference))
  eligible <- abs(loads[rownames(W), columns, drop = FALSE]) >= cutoff
  eligible[is.na(eligible)] <- FALSE
  eligible[!rownames(eligible) %in% unlist(reference, use.names = FALSE), ] <- FALSE
  overlaps <- rowSums(eligible) >= 2L
  for (g in columns) {
    reference[[g]] <- union(reference[[g]], rownames(eligible)[eligible[, g] & overlaps])
  }
  reference
}

analyse <- function(net) {
  W <- net$W
  wc <- walktrap_partition(W)
  reference <- split(rownames(W)[!is.na(wc)], wc[!is.na(wc)])
  walkov <- walkov_cover(W, wc, reference)
  wos <- optimize_orm_cover(rownames(W), reference, prepare_scaled_orm_score(W), W)
  covers <- list(Walktrap = unname(reference), `Walk-OV` = unname(walkov), WOS = unname(wos))
  qorm <- vapply(covers, function(C) Qorm(W, C), numeric(1))
  c(net, list(covers = covers, qorm = qorm,
              overlapping = lapply(covers, function(C) names(which(table(unlist(C)) > 1)))))
}

# Big Five release. Zero denotes a missed response.
big5_file <- unz(file.path(data_dir, "BigFive.zip"), "BIG5/data.csv")
big5_items <- paste0(rep(c("E", "N", "A", "C", "O"), each = 10L), 1:10)
big5 <- read.delim(big5_file)[, big5_items]
big5 <- big5[rowSums(big5 < 1 | big5 > 5 | is.na(big5)) == 0L, ]

set.seed(1L)
big5_fit <- EGAnet::EGA(big5, model = "glasso", algorithm = "walktrap", plot.EGA = FALSE)
diag(big5_fit$network) <- 0

# McNally et al. (2017). Keep the full names for scoring.
data("Rogers", package = "MPsychoR")
stopifnot(nrow(Rogers) == 408L, ncol(Rogers) == 26L, !anyNA(Rogers))
set.seed(1L)
ocd_fit <- EGAnet::EGA(Rogers, model = "glasso", algorithm = "walktrap", plot.EGA = FALSE)
diag(ocd_fit$network) <- 0
ocd_labels <- c("onset","mid","late","hyper","sad","decap","incap","wtlos",
                "wtgai","conc","guilt","suic","anhed","fatig","retard","agit",
                "obtim","obint","obdis","obres","obcon","cotim","coint","codis","cores","cocon")
names(ocd_labels) <- names(Rogers)
stopifnot(setequal(names(ocd_labels), rownames(ocd_fit$network)))

# Duek et al. (2021), combined PCL and PHQ-9 network from OSF 48m2t.
duek_W <- as.matrix(read.csv(file.path(data_dir, "Duek.csv"),
                            row.names = 1L, check.names = FALSE))
stopifnot(isSymmetric(duek_W), all(diag(duek_W) == 0))

networks <- list(
  list(title = "Big Five personality traits (Goldberg, 1992)",
       W = big5_fit$network, labels = rownames(big5_fit$network)),
  list(title = "Posttraumatic stress and depression (Duek et al., 2021)",
       W = duek_W, labels = rownames(duek_W)),
  list(title = "OCD and depression (McNally et al., 2017)",
       W = ocd_fit$network, labels = unname(ocd_labels[rownames(ocd_fit$network)]))
)
results <- lapply(networks, function(net) {
  set.seed(1L)
  analyse(net)
})
for (result in results) {
  message(result$title, " | WOS overlap: ",
          paste(result$overlapping$WOS, collapse = ", "))
}
summary_table <- do.call(rbind, lapply(results, function(r) {
  data.frame(Dataset = r$title, Method = names(r$covers), Communities = lengths(r$covers),
             Overlapping = lengths(r$overlapping),
             Items = vapply(r$overlapping, paste, character(1), collapse = ", "),
             Qorm = unname(r$qorm), row.names = NULL)
}))
print(summary_table, row.names = FALSE)

if (!isTRUE(getOption("study3.figure.only")))
  write.csv(summary_table, file.path(study3_local, "Study3-Results.csv"), row.names=FALSE)
