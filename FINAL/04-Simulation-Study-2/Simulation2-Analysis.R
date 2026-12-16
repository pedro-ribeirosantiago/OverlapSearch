# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Simulation2-Analysis.R")
  hit <- paths[basename(paths) == "Simulation2-Analysis.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Strict placement measures from the archived app run. This run is distinct
# from the archived Omega analysis in Simulation2.RData. Do not pool them.
archive <- Sys.getenv("STUDY2_DETAIL",file.path(here,"../07-Software/ShinyApp/study2_results.rds"))
x <- if (grepl("[.]rds$",archive)) readRDS(archive) else read.csv(archive)
measures <- c("Omega","StrictSensitivity","StrictSpecificity","AbsError","BiasError")
conditions <- c("counter","datacat","priml","cross","itperfac","size","fc","cor")
stopifnot(all(c(conditions, measures, "V","Status","Method") %in% names(x)))
x <- x[setdiff(names(x),c("Sensitivity","Specificity"))]
x$Method <- as.character(x$Method)
methods <- c("ORM","WalkOV","Bridge20")
id <- with(x, paste(counter,V))
stopifnot(setequal(unique(x$Method),methods), !anyDuplicated(paste(x$Method,id)),
          all(table(id)==3L))
valid <- x$Status %in% c("completed","empty_network") & is.finite(x$Omega)
x <- x[!id %in% id[!valid],]
x$StrictSensitivity[x$cross=="000Cross"] <- NA_real_
check_percent <- function(v) stopifnot(all(is.finite(v) & v>=0 & v<=100))
check_percent(x$StrictSpecificity)
check_percent(x$StrictSensitivity[x$cross!="000Cross"])
avg <- function(v) if(all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
overall <- aggregate(x[measures],x["Method"],avg)
summary_by_condition <- aggregate(x[measures],x[c(conditions,"Method")],avg)
if (!isTRUE(getOption("study2.plot.only"))) {
  print(overall)
  dest <- if (nzchar(Sys.getenv("STUDY2_DETAIL"))) file.path(here,"Rerun") else here
  dir.create(dest, showWarnings=FALSE)
  write.csv(x,file.path(dest,"Simulation2-Detailed.csv"),row.names=FALSE)
  write.csv(summary_by_condition,file.path(dest,"Simulation2-Summary.csv"),row.names=FALSE)
}

# Figures use the same paired rows as the overall means, averaged over replications.
plot_values <- function(by) {
  number <- function(x) as.numeric(sub("[A-Za-z]+$", "", as.character(x)))
  groups <- data.frame(Method=x$Method, SampleSize=number(x$size), Loading=number(x$priml),
          FactorCor=number(x$cor), ItemsPerFactor=number(x$itperfac), Factors=number(x$fc),
          CrossProp=unname(c("000Cross"=0,"125Cross"=.125,"Cross250"=.25)[as.character(x$cross)]))
  stopifnot(!anyNA(groups))
  d <- aggregate(x[measures[1:3]], groups[c("Method","SampleSize",by)], avg)
  result <- do.call(rbind,lapply(1:3,function(j) {
    z <- d[c("Method","SampleSize",by)]
    z$Metric <- c("Omega","Sensitivity","Specificity")[j]
    z$Value <- d[[measures[j]]] / if(j==1) 1 else 100
    z[is.finite(z$Value),]
  }))
  result
}
