# Resolve the app folder before loading the server's relative files.
app_dir <- local({
  sourced <- unlist(lapply(rev(sys.frames()), function(frame) frame$ofile))
  invoked <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  editor <- if (requireNamespace("rstudioapi", quietly=TRUE) && rstudioapi::isAvailable()) {
    tryCatch(rstudioapi::getSourceEditorContext()$path, error=function(e) NULL)
  }
  paths <- c(sourced, invoked, editor)
  paths <- paths[basename(paths) == "app.R" & file.exists(paths)]
  folders <- c(dirname(paths), getwd(), file.path(getwd(), "ShinyApp"))
  folders <- folders[file.exists(file.path(folders, "original_server.R")) &
                     file.exists(file.path(folders, "model.R"))]
  if (!length(folders)) {
    stop("Open ShinyApp/app.R in RStudio or source it by its full path.",
         call.=FALSE)
  }
  normalizePath(folders[[1L]], winslash="/")
})
setwd(app_dir)
source('original_server.R', local=TRUE)$value

