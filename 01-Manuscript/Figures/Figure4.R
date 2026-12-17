# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Figure4.R")
  hit <- paths[basename(paths) == "Figure4.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "Figure4.png")
message("Rendering ",target)
library(ggplot2)
library(ggh4x)
analysis <- local({
  old <- options(study2.plot.only=TRUE)
  tryCatch(source(file.path(here,"../../04-Simulation-Study-2/Simulation2-Analysis.R"), local=TRUE),
           finally=options(old))
  environment()
})
s <- list(methods=analysis$methods, sampt=c(300,500,1000,5000),ncrosst=c(0,.125,.25),
          nfact=c(2,4),nvart=c(4,8),primload=c(.4,.5,.6),corft=c(0,.5,.7))
figure_metrics <- c(Omega="Omega",Sensitivity="StrictSensitivity",Specificity="StrictSpecificity")
dec <- function(x) sub("^0","",sprintf("%.2f",x))
method_colours <- c(ORM = "#E45716", WalkOV = "#527A18", Bridge20 = "#7B3FA0", Walktrap = "#3A6EA5")  # Figure 3 colours
method_shapes  <- c(ORM = 16, WalkOV = 16, Bridge20 = 15, Walktrap = 17)
method_lines   <- c(ORM = "solid", WalkOV = "solid", Bridge20 = "solid", Walktrap = "dashed")
method_labels  <- c(ORM = "WOS", WalkOV = "Walk-Ov", Bridge20 = "Top 20% bridge",
                    Walktrap = "Walktrap (0% cross-loading)")

# Shared layers and style (same as Figure 3)
figure_style <- list(
  geom_line(linewidth = .65),
  geom_point(size = 2.2),
  scale_y_continuous(position = "right", limits = c(0, 1), breaks = seq(0, 1, .20),
                     labels = function(x) sprintf("%.2f", x), expand = expansion(add = .04)),
  scale_colour_manual(values = method_colours, labels = method_labels),
  scale_shape_manual(values = method_shapes, labels = method_labels),
  labs(x = "Sample size", y = NULL, colour = NULL, shape = NULL, linetype = NULL),
  theme_bw(base_size = 11),
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = .3),
    panel.border = element_rect(colour = "grey35", linewidth = .4),
    panel.spacing.x = grid::unit(5, "pt"),
    panel.spacing.y = grid::unit(5, "pt"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "white", colour = "grey35", linewidth = .4),
    strip.text = element_text(size = 9, colour = "black"),
    strip.text.y.left = element_text(angle = 90, face = "bold"),
    axis.text = element_text(size = 9, colour = "grey20"),
    axis.title.x = element_text(margin = margin(t = 10)),
    legend.position = "bottom",
    plot.margin = margin(10, 12, 10, 12)
  )
)

# Common factor labels for aggregated plot data
label_plot_data <- function(d) {
  d$Method <- factor(d$Method, levels = union(s$methods, "Walktrap"))
  d$Metric <- factor(d$Metric, levels = names(figure_metrics))
  d$SampleSize <- factor(d$SampleSize, levels = s$sampt)
  if ("CrossProp" %in% names(d))
    d$Overlap <- factor(d$CrossProp, levels = s$ncrosst,
                        labels = sprintf("%.1f%% with substantive cross-loadings", 100 * s$ncrosst))
  if ("Factors" %in% names(d))
    d$Factors <- factor(d$Factors, levels = s$nfact, labels = paste(s$nfact, "Factors"))
  if ("ItemsPerFactor" %in% names(d))
    d$ItemsPerFactor <- factor(d$ItemsPerFactor, levels = s$nvart,
                               labels = paste(s$nvart, "items per factor"))
  if ("Loading" %in% names(d))
    d$LoadingLab <- factor(d$Loading, levels = s$primload,
                           labels = paste("Primary loading =", dec(s$primload)))
  if ("FactorCor" %in% names(d))
    d$Correlation <- factor(d$FactorCor, levels = s$corft,
                            labels = paste0("Factor correlation\n= ", dec(s$corft)))
  d
}
plot_a <- label_plot_data(analysis$plot_values(c("CrossProp","Factors","ItemsPerFactor")))
figure_a <- ggplot(plot_a, aes(SampleSize, Value, colour = Method, shape = Method, group = Method)) +
  facet_nested(rows = vars(ItemsPerFactor, Metric), cols = vars(Overlap, Factors), switch = "y") +
  figure_style +
  # Angled sample sizes with thousands separators, as in the other figures
  scale_x_discrete(labels = function(x) format(as.numeric(x), big.mark = ",")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(target,plot=figure_a,width=3060,height=2800,units="px",dpi=300,bg="white")
