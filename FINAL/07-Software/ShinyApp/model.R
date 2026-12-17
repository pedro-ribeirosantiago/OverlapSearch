# Data generation and app helpers live here. The algorithms are shared with the studies.
model_dependency <- function(file) {
  if (file.exists(file)) return(file)
  folder <- if (file == "Simulation2.R") "04-Simulation-Study-2" else "02-Algorithms"
  file.path("..","..",folder,file)
}
source(model_dependency('Qorm.R'), local=TRUE)
source(model_dependency('WOS.R'), local=TRUE)
source('fast_search.R', local=TRUE)  # WOS search and Qorm in C++ when available
source(model_dependency('SimulationDataGeneration.R'), local=TRUE)
# Fast overlapping-community plots (base graphics), shared with the manuscript.
source(model_dependency('plotOverlap.R'), local=TRUE)
source('simulation_recovery.R', local=TRUE)
# 2n x Qorm for list covers (the scale WOS searches on). Loadings on a community with fewer than two
# primary members are 0, so Qorm is defined for every cover of a network with edges.
app_qorm_score <- function(W) prepare_scaled_orm_score(W)
# Simulation findings tab (Study 2, study2_results.rds): FALSE shows "Not available yet".
simulation_findings_available <- TRUE

walkov_cover <- function(W, wc) {
  loads <- suppressMessages(EGAnet::net.loads(A=W, wc=wc, loading.method='revised', ordered='variable'))$std
  placeholder <- is.na(colnames(loads)) | colnames(loads) == 'NA'
  if (any(placeholder)) {
    if (any(is.finite(loads[, placeholder, drop=FALSE])))
      stop('Unassigned-node loading column unexpectedly contains finite values.')
    loads <- loads[, !placeholder, drop=FALSE]
  }
  ids <- sort(unique(wc[!is.na(wc)]))
  cover <- setNames(lapply(ids, function(g) names(wc)[!is.na(wc) & wc == g]), as.character(ids))
  if (length(ids) > 1L) {
    high <- abs(loads) >= .20
    high[is.na(high)] <- FALSE
    high[!rownames(high) %in% names(wc)[!is.na(wc)], ] <- FALSE
    high <- high[rowSums(high) > 1L, , drop=FALSE]
    if (!all(colnames(high) %in% names(cover))) stop('Network-loading columns do not match community labels.')
    for (g in colnames(high)) cover[[g]] <- union(cover[[g]], rownames(high)[high[, g]])
  }
  cover
}

# Bright community colours (light enough for black node labels), in a fixed
# order; more than ten communities continue with light HCL hues.
bright_colors <- c('#FF6B6B', '#4ECB71', '#4DA3FF', '#FFC93C', '#B983FF',
                   '#FF9F43', '#2ED8C3', '#FF7EB6', '#A3D95B', '#7FD1FF')
community_palette <- function(k, avoid=character()) {
  pool <- setdiff(bright_colors, avoid)
  if (length(pool) < k) {
    extra <- grDevices::hcl(seq(10, 370, length.out=k + 1L)[-(k + 1L)], c=70, l=78)
    pool <- c(pool, setdiff(extra, avoid))
  }
  pool[seq_len(k)]
}

# Colours for the communities found in the sample network. Each one takes the
# colour of the true community it shares most items with (one-to-one maximum
# matching), so a correct solution always has the population's colours.
# Communities left over get colours not used yet, so no community has an NA
# colour (drawn transparent).
cover_colors <- function(cover, truth) {
  population <- community_palette(length(truth))
  shared <- outer(seq_along(truth), seq_along(cover), Vectorize(function(i, j) length(intersect(truth[[i]], cover[[j]]))))
  colors <- rep(NA_character_, length(cover))
  if (any(shared > 0)) {
    graph <- igraph::graph_from_biadjacency_matrix(shared, weighted=TRUE)
    matched <- igraph::max_bipartite_match(graph, weights=igraph::E(graph)$weight)$matching
    colors <- population[matched[length(truth) + seq_along(cover)]]
  }
  fill_missing_colors(colors, population)
}

fill_missing_colors <- function(colors, avoid=character()) {
  missing <- which(is.na(colors))
  if (!length(missing)) return(colors)
  colors[missing] <- community_palette(length(missing), avoid=c(colors[!is.na(colors)], avoid))
  colors
}

# Primary factor of each item: the population models list the items in equal blocks,
# one per factor. The largest loading would not do: a primary loading of .40 ties
# with the .40 cross-loading.
primary_factor <- function(loadings) rep(seq_len(ncol(loadings)), each=nrow(loadings) / ncol(loadings))

# Path diagram of the population factor model, radial: factors in the middle
# (2 factors left and right; 4 factors left, top, right and bottom), each
# factor's items fanned out around it. Primary loadings solid, cross-loadings
# of at least `cut` in absolute value dashed (smaller ones are not drawn),
# factor correlations as lines between the factors (zero ones included).
# `colors` has one colour per factor: each item is filled with that of its primary
# factor, as in the network plots. Overlap shows only as the dashed cross-loading.
draw_factor_model <- function(loadings, phi, cut=.20, colors='white') {
  L <- as.matrix(loadings)
  p <- nrow(L); k <- ncol(L)
  items <- if (is.null(rownames(L))) paste0('V', seq_len(p)) else rownames(L)
  factors <- if (is.null(colnames(L))) paste0('F', seq_len(k)) else colnames(L)
  primary <- primary_factor(L)
  par(mar=c(0, 0, 0, 0))
  plot.new()
  plot.window(c(-1.12, 1.12), c(-1.12, 1.12), asp=1)
  angle <- pi - 2 * pi * (seq_len(k) - 1) / k
  r_fac <- if (k == 1) 0 else .36
  x_fac <- r_fac * cos(angle); y_fac <- r_fac * sin(angle)
  r_circle <- if (k > 2) .13 else .15
  item_angle <- numeric(p)
  for (f in seq_len(k)) {
    members <- which(primary == f)
    spread <- min(.8 * 2 * pi / k, .45 * length(members))
    item_angle[members] <- angle[f] + if (length(members) > 1)
      seq(spread / 2, -spread / 2, length.out=length(members)) else 0
  }
  r_item <- .98
  x_item <- r_item * cos(item_angle); y_item <- r_item * sin(item_angle)
  item_cex <- if (p > 16) .7 else .85
  box_w <- max(strwidth(items, cex=item_cex)) / 2 + .03
  box_h <- strheight('V', cex=item_cex) / 2 + .03
  label_cex <- if (p > 16) .65 else .8
  label <- function(x, y, value) {
    txt <- sub('^(-?)0\\.', '\\1.', sprintf('%.2f', value))
    w <- strwidth(txt, cex=label_cex) * .6; h <- strheight(txt, cex=label_cex) * .8
    rect(x - w, y - h, x + w, y + h, col='white', border=NA)
    text(x, y, txt, cex=label_cex)
  }
  # Point where the segment from (x0, y0) towards (x1, y1) leaves a box.
  box_edge <- function(x1, y1, x0, y0) {
    dx <- x0 - x1; dy <- y0 - y1
    s <- min(if (dx != 0) box_w / abs(dx) else Inf, if (dy != 0) box_h / abs(dy) else Inf)
    c(x1 + s * dx, y1 + s * dy)
  }
  if (k > 1) for (f in 1:(k - 1)) for (g in (f + 1):k) {
    u <- c(x_fac[g] - x_fac[f], y_fac[g] - y_fac[f]); u <- u / sqrt(sum(u^2))
    segments(x_fac[f] + r_circle * u[1], y_fac[f] + r_circle * u[2],
             x_fac[g] - r_circle * u[1], y_fac[g] - r_circle * u[2], col='grey45')
    # Opposite factors (lines crossing in the middle) get their label off-centre.
    at <- if (k > 3 && (g - f) == k / 2) .3 else .5
    label(x_fac[f] + at * (x_fac[g] - x_fac[f]), y_fac[f] + at * (y_fac[g] - y_fac[f]), phi[f, g])
  }
  for (i in seq_len(p)) for (f in seq_len(k)) {
    is_primary <- f == primary[i]
    if (!is_primary && abs(L[i, f]) < cut) next
    u <- c(x_item[i] - x_fac[f], y_item[i] - y_fac[f]); u <- u / sqrt(sum(u^2))
    x0 <- x_fac[f] + r_circle * u[1]; y0 <- y_fac[f] + r_circle * u[2]
    end <- box_edge(x_item[i], y_item[i], x0, y0)
    arrows(x0, y0, end[1], end[2], length=.06, lty=if (is_primary) 1 else 2,
           col=if (is_primary) '#57788F' else '#B24E61', lwd=if (is_primary) 1.2 else 1.4)
    # Primary labels near the item; cross-loading labels halfway, so the two
    # labels of an overlapping item do not meet.
    at <- if (is_primary) .28 else .5
    label(end[1] + at * (x0 - end[1]), end[2] + at * (y0 - end[2]), L[i, f])
  }
  t <- seq(0, 2 * pi, length.out=80)
  for (f in seq_len(k)) {
    polygon(x_fac[f] + r_circle * cos(t), y_fac[f] + r_circle * sin(t), col='white', border='grey20')
    text(x_fac[f], y_fac[f], factors[f], font=2, cex=.95)
  }
  rect(x_item - box_w, y_item - box_h, x_item + box_w, y_item + box_h,
       col=rep_len(unname(colors), k)[primary], border='grey20')
  text(x_item, y_item, items, cex=item_cex)
}

example_result <- function(nfac=2, nvar=4, loading=.70, rho=.50, overlap=.125,
                           n=500, seed=123, mode='Sample',
                           report_progress=function(detail) NULL, type='Continuous') {
  type <- match.arg(type, design.data.types)
  if (!feasible.design(loading, rho, overlap)) {
    stop(sprintf(paste('This design is not possible: an item loading %.2f on its factor and %.2f on a',
                       'second factor correlated %.2f would have communality %.2f (above the limit of %.2f).'),
                 loading, generator.cross, rho, overlap.communality(loading, rho), generator.max.communality), call.=FALSE)
  }
  report_progress('Estimating the network and detecting communities')
  redraws <- 0L
  if (mode == 'Sample') {
    # An empty estimated network means the sample is simulated again.
    drawn <- data.gen.nonempty(nvar, nfac, n, loading, overlap, generator.crosssd, rho, seed, type,
      estimate=function(x) suppressMessages(EGAnet::EGA(x, model='glasso', algorithm='walktrap', plot.EGA=FALSE)))
    d <- drawn$generated
    ega <- drawn$fit
    redraws <- drawn$redraws
    W <- ega$network
    wc <- ega$wc
    nodes <- colnames(d[[1]])
  } else {
    d <- data.gen(nvar, nfac, n, loading, overlap, generator.crosssd, rho, seed, type)
    nodes <- colnames(d[[1]])
    W <- -cov2cor(solve(d[[6]]))
    diag(W) <- 0
    dimnames(W) <- list(nodes, nodes)
    wc <- suppressMessages(EGAnet::community.detection(W, algorithm='walktrap'))
  }
  diag(W) <- 0
  if (is.null(names(wc))) names(wc) <- nodes
  wc <- wc[nodes]
  population_W <- -cov2cor(solve(d[[6]]))
  diag(population_W) <- 0
  dimnames(population_W) <- list(nodes,nodes)
  report_progress('Identifying overlapping items with Walk-Ov and WOS')
  reference <- walktrap_reference(list(network=W, wc=wc))
  metric <- app_qorm_score(W)
  # WOS searches only when EGA's unidimensionality check (Louvain on the
  # zero-order correlation matrix) does not find the data unidimensional; the
  # population check uses the population correlation matrix with n = N.
  unidimensional <- if (mode == 'Sample') wos_unidimensional(ega) else wos_unidimensional_matrix(d[[6]], n)
  covers <- list(WalkOV=tryCatch(walkov_cover(W, wc), error=identity),
                 WOS=tryCatch({cover <- if (unidimensional) list(rownames(W)) else optimize_orm_cover(rownames(W), reference, metric, W)
                               setNames(cover, seq_along(cover))}, error=identity),
                 EGA=reference)
  report_progress('Preparing plots and summaries')
  rows <- lapply(names(covers), function(method) {
    cover <- covers[[method]]
    if (inherits(cover, 'error')) return(data.frame(Method=method, Status=conditionMessage(cover),
      Communities=NA, Overlap=NA, Unassigned=NA, Qorm=NA, Omega=NA,
      Sensitivity=NA, Specificity=NA, BiasError=NA, AbsError=NA))
    recovery <- recovery_metrics(d[[5]], cover, nodes, d[[4]], nfac)
    counts <- vapply(nodes, function(x) sum(vapply(cover, function(g) x %in% g, logical(1))), integer(1))
    if (!length(d[[4]])) recovery['Specificity'] <- 100*mean(counts <= 1L)
    data.frame(Method=method, Status='completed', Communities=length(cover), Overlap=sum(counts>1),
      Unassigned=sum(counts==0), Qorm=metric(cover)/(2*nrow(W)), as.list(recovery), row.names=NULL)
  })
  # EGAnet's correlations (as used by Walktrap here): Pearson for continuous, polychoric for ordinal and
  # dichotomous data.
  list(data=d[[1]], type=type, sample_correlation=suppressMessages(EGAnet::auto.correlate(d[[1]])), network_loadings=suppressMessages(EGAnet::net.loads(A=W,wc=wc,loading.method='revised',ordered='variable'))$std,
       W=W, population_W=population_W, truth=d[[5]], covers=covers, summary=do.call(rbind, rows),
       loadings=d[[2]], phi=d[[3]], correlation=d[[6]],
       actual_overlap=length(d[[4]]), overlap_items=d[[4]], requested_overlap=overlap, redraws=redraws,
       unidimensional=unidimensional,
       layout=qgraph::qgraph(W, layout='spring', DoNotPlot=TRUE)$layout)
}

draw_cover <- function(W, cover, layout, minimum=.02, colors=NULL) {
  if (inherits(cover, 'error')) { plot.new(); text(.5,.5,conditionMessage(cover), cex=.8); return(invisible(NULL)) }
  if (is.null(colors)) colors <- community_palette(length(cover))
  if (!is.null(names(colors))) colors <- unname(colors[names(cover)])
  colors <- fill_missing_colors(rep_len(colors, length(cover)), colors)
  # plotOverlap draws pie nodes about 15 times faster than qgraph.
  plotOverlap(W, unname(cover), layout=layout, colors=colors, edge.width=4,
              positive='#57788F', negative='#B24E61')
}

read_results <- function(path=Sys.getenv('STUDY2_RESULTS_CSV')) {
  # The final Study 2 results, saved in the app's folder by make_study2_results.R.
  if (!nzchar(path)) path <- 'study2_results.rds'
  if (!file.exists(path)) stop('Study 2 results file not found: ', path)
  d <- if (grepl('[.]rds$', path)) readRDS(path) else read.csv(path, stringsAsFactors=FALSE)
  d$Method <- as.character(d$Method)
  required <- c('counter','V','Method','Status','Value','Omega','StrictSensitivity','StrictSpecificity','BiasError','AbsError',
                'datacat','priml','cross','itperfac','size','fc','cor')
  if (!all(required %in% names(d))) stop('Results file is missing required detailed-export columns.')
  if ('ORM' %in% d$Method) {
    d$Method[d$Method=='ORM'] <- 'WOS'
    # The Top 20% bridge method is optional: older exports do not have it.
    methods <- c('WOS','WalkOV',if ('Bridge20' %in% d$Method) 'Bridge20')
    d$Qorm <- d$Value
  } else {
    # The bundled historical export mislabeled ScreenedCover as WalkTsung.
    d$Method[d$Method=='WalkTsung'] <- 'ScreenedCover'
    methods <- c('WalkOV','ScreenedCover')
    d$CoverModularity <- d$Value
  }
  if (!all(methods %in% d$Method)) stop('Results file is missing a comparison method.')
  d <- d[d$Method %in% methods, ]
  d$Method <- factor(d$Method, levels=methods)
  d$key <- paste(d$counter, d$V, sep=':')
  if (anyDuplicated(paste(d$key,d$Method))) stop('Duplicate method/replication keys in results.')
  d
}

# Numeric value of a condition label in the results, e.g. '0.40Load' -> .40,
# '300Size' -> 300, '125Cross' or 'Cross250' -> .125 or .25.
findings_value <- function(labels, column) {
  if (is.factor(labels)) return(findings_value(levels(labels), column)[as.integer(labels)])
  value <- as.numeric(gsub('[^0-9.]', '', labels))
  if (column == 'cross') value / 1000 else value
}

# Levels of a condition present in the results, as select-input choices.
findings_choices <- function(results, column, digits=0L) {
  values <- sort(unique(findings_value(results[[column]], column)))
  formatC(values, format='f', digits=digits)
}

# Outcomes of the findings tab. Sensitivity and Specificity are the placement-based (strict) measures of the
# manuscript's figures.
findings_outcomes <- c(Omega='Omega', Sensitivity='StrictSensitivity', Specificity='StrictSpecificity',
  `Mean Bias Error`='BiasError', `Mean Absolute Error`='AbsError')
findings_label <- function(metric) names(findings_outcomes)[match(metric, findings_outcomes)]

# Names, colours and markers of the methods, as in the manuscript's Study 2 figures (Simulation2-Analysis.R).
findings_methods <- c(WOS='WOS', WalkOV='Walk-Ov', Bridge20='Top 20% bridge', ScreenedCover='ScreenedCover')
findings_colours <- c(WOS='#E45716', WalkOV='#527A18', Bridge20='#7B3FA0', ScreenedCover='#E45716')
findings_shapes <- c(WOS=16, WalkOV=16, Bridge20=15, ScreenedCover=16)

# Results as downloaded: only the strict sensitivity and specificity, under the names the app shows.
# Left out: key (counter and replication, used here to match the methods) and Value (a copy of Qorm).
findings_export <- function(d) {
  d <- d[setdiff(names(d), c('key', 'Value'))]
  names(d)[names(d) == 'V'] <- 'Replication'
  strict <- c(Sensitivity='StrictSensitivity', Specificity='StrictSpecificity')
  stopifnot(all(strict %in% names(d)))
  d <- d[setdiff(names(d), names(strict))]
  names(d)[match(strict, names(d))] <- names(strict)
  d
}

# Decimals shown in the findings table: 1 for percentages, 3 for the other outcomes.
findings_digits <- function(metric) if (grepl('Sensitivity|Specificity', metric)) 1L else 3L

# Preferred choice if present, otherwise the first one.
findings_default <- function(choices, preferred) {
  hit <- choices[abs(as.numeric(choices) - preferred) < 1e-9]
  if (length(hit)) hit[[1L]] else choices[[1L]]
}

metric_summary <- function(d, metric, paired=TRUE) {
  good <- grepl('^completed',d$Status) & is.finite(d[[metric]])
  methods <- levels(d$Method)
  ids <- Reduce(intersect, lapply(methods, function(m) d$key[good & d$Method==m]))
  do.call(rbind, lapply(methods, function(m) {
    rows <- good & d$Method==m & (!paired | d$key %in% ids)
    x <- d[[metric]][rows]
    # Monte Carlo error of a mean over conditions: only the variation between replications of the same condition.
    groups <- split(x, d$counter[rows], drop=TRUE)
    error <- sqrt(sum(vapply(groups, function(g) length(g) * var(g), numeric(1)))) / length(x)
    data.frame(Method=m, N=length(x), Mean=if(length(x)) mean(x) else NA_real_,
      SD=if(length(x)>1) sd(x) else NA_real_, MCSE=if(length(x)>1) error else NA_real_)
  }))
}

cumulative_findings <- function(d, metric) {
  good <- grepl('^completed',d$Status) & is.finite(d[[metric]])
  ids <- Reduce(intersect, lapply(levels(d$Method), function(m) d$key[good & d$Method==m]))
  d <- d[good & d$key %in% ids,]
  if (!nrow(d)) return(data.frame(Method=character(),Iteration=numeric(),N=integer(),CumulativeMean=numeric()))
  do.call(rbind,lapply(split(d,d$Method,drop=TRUE),function(x) {
    # With several conditions, each iteration has one replication of each of them.
    sums<-tapply(x[[metric]],x$V,sum); n<-cumsum(tapply(x[[metric]],x$V,length))
    data.frame(Method=x$Method[[1L]],Iteration=as.numeric(names(sums)),N=as.integer(n),
      CumulativeMean=as.numeric(cumsum(sums)/n))
  }))
}

condition_summary <- function(d, metric, paired=TRUE) {
  if (!nrow(d)) return(data.frame())
  do.call(rbind,lapply(split(d,d$counter),function(x) {
    cbind(x[rep(1,nlevels(x$Method)),c('counter','priml','cross','itperfac','size','fc','cor')],metric_summary(x,metric,paired))
  }))
}
