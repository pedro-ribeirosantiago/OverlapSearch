# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Figure2.R")
  hit <- paths[basename(paths) == "Figure2.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "Figure2.png")
message("Rendering ",target)
source(file.path(here, "../../07-Software/ShinyApp/fuzzy_crossing.R"), local=TRUE)
left <- figure2_panels$left
right <- figure2_panels$right
output_file <- target
panel_pixels <- c(1400, 1400)
dpi <- 600

# Keep text and line sizes fixed as the output dimensions change.
canvas_scale <- min(c(2000, 2000) / c(850, 560))

make_plot <- function(settings) {
  curves <- do.call(fuzzy_crossing_curves, c(settings, list(
    figure2 = TRUE
  )))
  fuzzy_crossing_plot(
    curves,
    tick_label_spacing = 0.049 * 850 * canvas_scale / panel_pixels[1],
    show_preferences = TRUE,
    base_size = 14,
    style_scale = canvas_scale * 96 / dpi,
    solid_curves = TRUE
  )
}

left_plot <- make_plot(left) + ggplot2::theme(legend.position = "none")
right_plot <- make_plot(right) + ggplot2::theme(
  axis.title.y = ggplot2::element_blank(),
  legend.position = "right"
)

left_grob <- ggplot2::ggplotGrob(left_plot)
right_with_legend <- ggplot2::ggplotGrob(right_plot)
legend <- right_with_legend$grobs[[
  match("guide-box-right", right_with_legend$layout$name)
]]
right_grob <- ggplot2::ggplotGrob(right_plot + ggplot2::theme(legend.position = "none"))

# Match the space around both panels so their plotting areas are the same size.
left_grob$widths <- right_grob$widths <- grid::unit.pmax(left_grob$widths, right_grob$widths)
left_grob$heights <- right_grob$heights <- grid::unit.pmax(left_grob$heights, right_grob$heights)

grDevices::png(output_file, width = 2 * panel_pixels[1], height = panel_pixels[2],
               res = dpi, bg = "white")
tryCatch({
  grid::grid.newpage()
  widths <- grid::unit.c(
    grid::unit(c(1, 1), "null"),
    grid::grobWidth(legend) + grid::unit(3, "mm")
  )
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3, widths = widths)))
  grobs <- list(left_grob, right_grob, legend)
  for (column in seq_along(grobs)) {
    grid::pushViewport(grid::viewport(layout.pos.col = column))
    grid::grid.draw(grobs[[column]])
    grid::popViewport()
  }
}, finally = grDevices::dev.off())
