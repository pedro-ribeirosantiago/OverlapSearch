# Locate this script whether run with Rscript, source() or the RStudio Source button.
here <- local({
  paths <- unlist(lapply(rev(sys.frames()),function(f) f$ofile),use.names=FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)))
  if (interactive() && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable())
    paths <- c(paths, rstudioapi::getSourceEditorContext()$path)
  paths <- c(paths, "Figure3.R")
  hit <- paths[basename(paths) == "Figure3.R" & file.exists(paths)]
  if (!length(hit)) stop("Run this file with Rscript or Source.")
  dirname(normalizePath(hit[1L], winslash="/"))
})
# Preserve the archived image. A fresh render goes to a separate directory.
output <- Sys.getenv("FIGURE_DIR", file.path(here, "Rebuilt"))
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output, winslash="/")
target <- file.path(output, "Figure3.png")
message("Rendering ",target)
###############################################################
### FIGURE 3 (Omega): Study 1 average Omega by sample size   ###
###   Each replication's adjusted Omega is averaged across   ###
###   all top-scoring covers. The rows show mean Omega and   ###
###   the proportion of replications with that Omega = 1.    ###
###   Omega is defined without overlap too, so the 0%        ###
###   cross-loading conditions are included.                 ###
###   Colour hue = method; full colour = population network, ###
###   faint shade = EBICglasso network estimated from samples ###
###   (point shape and line type = data type)                 ###
###############################################################

library(ggplot2)

results.dir <- file.path(here,"../../03-Simulation-Study-1")
# The summary CSVs count a tie for the highest score as perfect even
# when the tied covers disagree. Recompute both rows from the same scores.
scores <- local({
  study <- new.env()
  load(file.path(results.dir, "Simulation1.RData"), envir = study)
  study$network.scores
})
data.types <- c("Continuous", "Ordinal", "Dichotomous")
scores <- subset(scores, Status == "scored" &
                   (Network == "Population" | (Network == "Estimated" & DataType %in% data.types)))
stopifnot(all(c("Population", "Estimated") %in% scores$Network), all(is.finite(scores$Omega)))
scores$Perfect <- as.integer(scores$Omega == 1)
scores$DataType[scores$Network == "Population"] <- "Population"
data.types <- intersect(data.types, unique(scores$DataType))
sample.sizes <- sort(unique(scores$SampleSize[scores$Network == "Estimated"]))
scores$SampleSize <- ifelse(scores$Network == "Population", "Population",
                            paste("N =", scores$SampleSize))

# Average within each nominal condition first, then combine repeated
# nominal conditions with the same realised design, as in the original figure.
metrics <- c("Omega", "Perfect")
design <- c("PrimaryLoading", "ActualOverlap", "SecondaryLoadings",
            "Factors", "ItemsPerFactor", "FactorCorrelation", "SampleSize", "DataType", "Method")
results <- aggregate(scores[metrics], scores[c("ConditionID", design)], mean)
conditions <- aggregate(results[metrics], results[design], mean)

# Columns are stratified by primary loading. Give each available design
# condition equal weight, pooling over factor correlation, factor count, items
# per factor, and number of substantive secondary loadings.
panel <- c("ActualOverlap", "PrimaryLoading", "SampleSize", "DataType", "Method")
means <- aggregate(conditions[metrics], conditions[panel], mean)

# Manuscript summaries. Overall values give each scored replication equal
# weight. Figure values use the condition averaging above and match the
# plotted points and population lines.
method.labels <- c(ORM = "Qorm", FuzzyMod = "Qov")
overall.summary <- aggregate(
  cbind(AverageOmega = Omega, ProportionPerfect = Perfect) ~ Network + Method,
  data = scores, FUN = mean
)
overall.counts <- aggregate(
  cbind(Replications = rep(1L, nrow(scores)), PerfectReplications = Perfect) ~ Network + Method,
  data = scores, FUN = sum
)
overall.summary <- merge(overall.summary, overall.counts, by = c("Network", "Method"))
overall.summary$Method <- unname(method.labels[overall.summary$Method])
overall.summary$Network <- factor(overall.summary$Network, levels = c("Population", "Estimated"))
overall.summary <- overall.summary[order(overall.summary$Network, overall.summary$Method), ]

figure.summary <- means
names(figure.summary)[match(metrics, names(figure.summary))] <- c("AverageOmega", "ProportionPerfect")
figure.summary$Method <- unname(method.labels[figure.summary$Method])
figure.summary$SampleSize <- factor(figure.summary$SampleSize,
                                   levels = c("Population", paste("N =", sample.sizes)))
figure.summary <- figure.summary[with(figure.summary, order(
  ActualOverlap, PrimaryLoading, SampleSize, DataType, Method
)), ]

cat("\nOverall Study 1 results by network type and method\n")
print(overall.summary, row.names = FALSE)
cat("\nStudy 1 results at each point or population line in Figure 3\n")
print(figure.summary, row.names = FALSE)

plot.data <- do.call(rbind, lapply(metrics, function(metric) {
  data.frame(means[panel], Metric = metric, Rate = means[[metric]])
}))

# The population network has no sample size, so it is drawn as a flat line
# across the sample sizes.
population <- plot.data[plot.data$SampleSize == "Population", , drop = FALSE]
plot.data <- plot.data[plot.data$SampleSize != "Population", , drop = FALSE]
plot.data$N <- as.integer(sub("^N = ", "", plot.data$SampleSize))
population <- do.call(rbind, lapply(sample.sizes, function(N) transform(population, N = N)))
plot.data <- rbind(plot.data, population)
plot.data$Network <- ifelse(plot.data$DataType == "Population", "Population", "EBICglasso")

plot.data$Method <- factor(plot.data$Method, levels = c("ORM", "FuzzyMod"))
plot.data$Metric <- factor(plot.data$Metric, levels = c("Omega", "Perfect"),
                           labels = c("Average Omega", "Proportion of perfect Omega"))
loadings <- sort(unique(plot.data$PrimaryLoading))
plot.data$Overlap <- factor(plot.data$ActualOverlap, levels = c(0, .125, .25),
                            labels = paste(c("0%", "12.5%", "25%"), "with substantive cross-loadings"))
plot.data$Loading <- factor(plot.data$PrimaryLoading, levels = loadings,
                            labels = paste0("Primary loading\n= ", sub("^0", "", sprintf("%.2f", loadings))))
# Equal spacing between sample sizes; the labels give the actual N.
plot.data$Position <- match(plot.data$N, sample.sizes)

###############################################################
### Series definition: Method x (Population or data type)   ###
###############################################################

networks <- c("Population", data.types)
series <- c(paste("ORM", networks, sep = "|"), paste("FuzzyMod", networks, sep = "|"))
plot.data$Series <- factor(paste(plot.data$Method, plot.data$DataType, sep = "|"), levels = series)

# Full colour for the Population, a faint shade of the same hue for EBICglasso.
faint <- function(base) colorRampPalette(c("white", base))(10)[7]
network.cols <- function(base) c(base, rep(faint(base), length(data.types)))
cols <- setNames(c(network.cols("#E45716"), network.cols("#527A18")), series)
# EBICglasso data types: circle/solid = continuous, triangle/dashed = ordinal,
# square/dotted = dichotomous. The population line has no points.
type.shapes <- c(Continuous = 16, Ordinal = 17, Dichotomous = 15)[data.types]
type.lines <- c(Continuous = "solid", Ordinal = "dashed", Dichotomous = "dotted")[data.types]
shapes <- setNames(rep(c(NA, type.shapes), 2), series)
linetypes <- setNames(rep(c("solid", type.lines), 2), series)
# Thicker line for the Population so it anchors the eye.
plot.data$LineWidth <- ifelse(plot.data$Network == "Population", 1, .55)

# Legend labels: Q_ORM / Q_OV with the network in plain text
series.labels <- as.expression(lapply(series, function(s) {
  p <- strsplit(s, "|", fixed = TRUE)[[1]]
  m <- if (p[1] == "ORM") "ORM" else "OV"
  bquote(Q[.(m)] * ", " * .(p[2]))
}))

###############################################################
### Plot                                                    ###
###############################################################

# Drawing order, bottom to top: Q_OV EBICglasso, Q_ORM EBICglasso, Q_OV
# Population, Q_ORM Population. Population lines are always above the sample
# lines, and Q_ORM is above Q_OV within each network.
layer <- function(method, network) {
  rows <- function(d) d[d$Method == method & d$Network == network, , drop = FALSE]
  list(geom_line(aes(linewidth = LineWidth), data = rows, na.rm = TRUE),
       geom_point(size = 1.9, data = rows, na.rm = TRUE))
}

figure3 <- ggplot(plot.data, aes(Position, Rate, colour = Series, shape = Series,
                                 linetype = Series, group = Series)) +
  layer("FuzzyMod", "EBICglasso") +
  layer("ORM", "EBICglasso") +
  layer("FuzzyMod", "Population") +
  layer("ORM", "Population") +
  ggh4x::facet_nested(rows = vars(Metric), cols = vars(Overlap, Loading), switch = "y") +
  scale_x_continuous(breaks = seq_along(sample.sizes),
                     labels = format(sample.sizes, big.mark = ",", trim = TRUE),
                     expand = expansion(add = .5)) +
  scale_y_continuous(position = "right", limits = c(0, 1), breaks = seq(0, 1, .20),
                     labels = function(x) sub("^0", "", sprintf("%.2f", x)), expand = expansion(add = .04)) +
  scale_colour_manual(values = cols, breaks = series, labels = series.labels) +
  scale_shape_manual(values = shapes, breaks = series, labels = series.labels) +
  scale_linetype_manual(values = linetypes, breaks = series, labels = series.labels) +
  scale_linewidth_identity() +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2),
         linetype = guide_legend(nrow = 2)) +
  labs(x = "Sample size", y = NULL, colour = NULL, shape = NULL, linetype = NULL) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = .3),
    panel.border = element_rect(colour = "grey35", linewidth = .4),
    panel.spacing.x = grid::unit(4, "pt"),
    panel.spacing.y = grid::unit(6, "pt"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "white", colour = "grey35", linewidth = .4),
    strip.text = element_text(size = 11.5, colour = "black", lineheight = .95,
                              margin = margin(4, 2, 4, 2)),
    strip.text.y.left = element_text(size = 10, angle = 90, face = "bold"),
    axis.text = element_text(size = 13, colour = "grey20"),
    axis.text.x = element_text(size = 11.5, angle = 55, hjust = 1, vjust = 1),
    axis.title.x = element_text(size = 15, margin = margin(t = 12)),
    legend.position = "bottom",
    legend.byrow = TRUE,
    legend.key.width = grid::unit(1.2, "cm"),
    legend.key.height = grid::unit(17, "pt"),
    legend.key.spacing.x = grid::unit(14, "pt"),
    legend.key.spacing.y = grid::unit(2, "pt"),
    legend.box.spacing = grid::unit(5, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    legend.text = element_text(size = 14, margin = margin(l = 3)),
    plot.margin = margin(7, 8, 7, 8)
  )

# Keep the original landscape dimensions for placement in the manuscript.
ggsave(target, plot = figure3,
       width = 3600, height = 2000, units = "px", dpi = 300, bg = "white")
