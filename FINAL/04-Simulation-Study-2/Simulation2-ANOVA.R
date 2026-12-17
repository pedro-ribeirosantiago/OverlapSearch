# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Simulation2-ANOVA.R")
  hit <- paths[basename(paths) == "Simulation2-ANOVA.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Omega is the outcome. Method is not a predictor.
# Use the same paired observations as the Study 2 summaries and figures.
d <- local({
  old <- options(study2.plot.only = TRUE)
  tryCatch(source(file.path(here, "Simulation2-Analysis.R"), local = TRUE),
           finally = options(old))
  print(overall)
  x
})
names(d)[match(c("datacat","priml","cross","itperfac","size","fc","cor"), names(d))] <-
  c("DataType","Loading","CrossProp","ItemsPerFactor","SampleSize","Factors","FactorCor")
form <- Omega ~ (DataType + Loading + CrossProp + ItemsPerFactor +
                   SampleSize + Factors + FactorCor)^3
vars <- all.vars(form)[-1]
d[vars] <- lapply(d[vars], factor)
# Sequential sums of squares in the original order. Fit the model on cell
# means, restoring within-cell residuals for exact replication-level SS.
analyse <- function(dat,label) {
  z <- aggregate(cbind(Omega=dat$Omega,ss=dat$Omega^2,n=rep(1,nrow(dat))),dat[vars],sum)
  within_ss <- sum(z$ss-z$Omega^2/z$n)
  z$Omega <- z$Omega/z$n
  fit <- lm(form,data=z,weights=n)
  tab <- anova(fit)
  tab <- tab[-nrow(tab),]
  err <- within_ss + deviance(fit)
  ss <- tab[['Sum Sq']]
  stopifnot(isTRUE(all.equal(sum(ss)+err,sum((dat$Omega-mean(dat$Omega))^2))))
  eta <- ss/(ss+err)
  out <- data.frame(Analysis=label,Observations=nrow(dat),Effect=rownames(tab),
                    df=tab$Df,df_error=nrow(dat)-fit$rank,SumSq=ss,
                    ResidualSS=err,partial_eta2=eta,
                    Size=cut(eta,c(-Inf,.01,.06,.14,Inf),right=FALSE,
                    labels=c("negligible","small","medium","large")))
  out[order(-eta),]
}
pooled <- analyse(d,"Pooled scores")
print(subset(pooled, !grepl(":",Effect) | partial_eta2>=.06, select=c(Effect,partial_eta2,Size)))
write.csv(pooled,file.path(here,"Simulation2-ANOVA.csv"),row.names=FALSE)
