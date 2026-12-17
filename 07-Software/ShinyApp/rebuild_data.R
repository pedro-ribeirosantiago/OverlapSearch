# Run from the ShinyApp folder. Rebuild either file independently.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) args <- c("study2", "examples")
stopifnot(all(args %in% c("study2", "examples")))

if ("study2" %in% args) {
  d <- read.csv("../../04-Simulation-Study-2/Simulation2-Detailed.csv")
  stopifnot(all(c("StrictSensitivity", "StrictSpecificity", "Omega") %in% names(d)),
            setequal(d$Method, c("ORM", "WalkOV", "Bridge20")),
            !anyDuplicated(d[c("counter", "V", "Method")]),
            all(table(paste(d$counter, d$V)) == 3L))
  saveRDS(d, "study2_results.rds", compress="xz")
}

if ("examples" %in% args) {
  grDevices::pdf(NULL)
  source("original_server.R", local=TRUE)
  case <- list(nfac=2L, nvar=4L, load=.60, corf=.50, ncross=.125,
               n=300L, seed=123L, type="Continuous")
  perturbation <- list(factors=2L, items=4L, primary=.60, rho=.50, overlap=.125,
                       type="Continuous", n=500L, seed=123L)
  saved <- list(case=list(settings=case, result=case_example(case)),
                perturbation=list(settings=perturbation, result=np_examples(perturbation)))
  stopifnot(!anyNA(saved$case$result$summary$Omega))
  saveRDS(saved, "default_examples.rds", compress="xz")
  invisible(grDevices::dev.off())
}
