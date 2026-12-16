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
# Use a local copy of FuzzyMod with its coefficient rounding step removed.
fuzzy_mod_unrounded <- CliquePercolation::FuzzyMod
rounding_step <- quote(indfac <- round(indfac, digits = 2))
steps <- as.list(body(fuzzy_mod_unrounded))
rounding_index <- which(vapply(steps, identical, logical(1), rounding_step))
stopifnot(length(rounding_index) == 1L)
body(fuzzy_mod_unrounded) <- as.call(steps[-rounding_index])

# Build the population network and calculate revised network loadings.
fuzzy_population_model <- function(n_factors, items_per_factor, primary_loading,
                                   factor_correlation, secondary_loading) {
  stopifnot(n_factors>=2,items_per_factor>=3,primary_loading>0,primary_loading<1,
            factor_correlation>=0,factor_correlation<1,secondary_loading>=0)
  n <- n_factors*items_per_factor
  nodes <- paste0('S',seq_len(n))
  factors <- paste0('F',seq_len(n_factors))
  primary <- setNames(rep(seq_len(n_factors),each=items_per_factor),nodes)
  target <- items_per_factor
  loadings <- matrix(0,n,n_factors,dimnames=list(nodes,factors))
  loadings[cbind(seq_len(n),primary)] <- primary_loading
  # Vary only the target item's loading on F2. All other secondary loadings stay at zero.
  loadings[target,2] <- secondary_loading
  phi <- matrix(factor_correlation,n_factors,n_factors,dimnames=list(factors,factors))
  diag(phi) <- 1
  correlation <- loadings %*% phi %*% t(loadings)
  residual <- 1-diag(correlation)
  if(any(residual<=1e-10)) stop('The selected loadings require positive residual variance.')
  diag(correlation) <- 1
  network <- -cov2cor(solve(correlation))
  diag(network) <- 0
  dimnames(network) <- list(nodes,nodes)
  network_loadings <- suppressMessages(EGAnet::net.loads(
    A=network,wc=primary,loading.method='revised',scaling=2,ordered='variable'
  ))$std
  network_loadings <- network_loadings[nodes,as.character(seq_len(n_factors)),drop=FALSE]
  colnames(network_loadings) <- factors
  list(loadings=loadings,phi=phi,residual=residual,correlation=correlation,
       network=network,network_loadings=network_loadings,
       primary=primary,target=target)
}

# Compare the overlapping assignment with the best single-community assignment.
fuzzy_crossing_curves <- function(n_factors=2L, items_per_factor=4L, primary_loading=.50,
                                 factor_correlations=c(0,.30,.50), secondary_max=.70) {
  tolerance <- 1e-10
  factor_correlations <- sort(unique(factor_correlations))
  grid <- sort(unique(c(seq(0,secondary_max,by=.002),secondary_max)))
  results <- lapply(factor_correlations,function(rho) {
    tested <- grid[1-primary_loading^2-grid^2-2*rho*primary_loading*grid>tolerance]
    scores <- do.call(rbind,lapply(tested,function(secondary) {
      model <- fuzzy_population_model(n_factors,items_per_factor,primary_loading,rho,secondary)
      cover <- split(seq_along(model$primary),model$primary)
      overlap <- switched <- cover
      overlap[[2]] <- c(cover[[2]],model$target)
      switched[[1]] <- setdiff(cover[[1]],model$target)
      switched[[2]] <- overlap[[2]]
      fm_names <- unname(abbreviate(rownames(model$network),minlength=3))
      score <- function(assignment) as.numeric(fuzzy_mod_unrounded(
        graph=model$network,membership=lapply(assignment,function(group) fm_names[group]),abs=TRUE
      ))
      primary <- score(cover)
      switched <- score(switched)
      overlap <- score(overlap)
      best <- max(primary,switched)
      data.frame(FactorCorrelation=rho,PrimaryLoading=primary_loading,
                 SecondaryFactorLoading=secondary,
                 SecondaryNetworkLoading=abs(model$network_loadings[model$target,2]),
                 PrimaryNetworkLoading=abs(model$network_loadings[model$target,1]),
                 CrispPrimary=primary,CrispSecondary=switched,BestCrisp=best,Overlap=overlap,
                 Gain=overlap-best,GainOverPrimary=overlap-primary)
    }))
    positive <- scores$Gain>tolerance
    first <- match(TRUE,positive)
    next_side <- which(diff(positive)!=0)+1L
    previous <- next_side-1L
    fraction <- (tolerance-scores$Gain[previous])/(scores$Gain[next_side]-scores$Gain[previous])
    interpolate <- function(x) x[previous]+fraction*(x[next_side]-x[previous])
    crossings <- data.frame(FactorCorrelation=rep(rho,length(next_side)),
                            FactorLoading=interpolate(scores$SecondaryFactorLoading),
                            NetworkLoading=interpolate(scores$SecondaryNetworkLoading))
    thresholds <- data.frame(FactorCorrelation=rho,PrimaryLoading=primary_loading,
      FirstFactorLoading=tested[first],
      FirstNetworkLoading=scores$SecondaryNetworkLoading[first],
      PreviousNetworkLoading=if(is.na(first)||first==1L) NA_real_ else scores$SecondaryNetworkLoading[first-1L],
      PositiveGridPoints=sum(positive),TestedGridPoints=length(tested),
      PreferenceReverses=!is.na(first) && any(!positive[first:length(positive)]),
      Status=if(is.na(first)) 'Overlap never preferred on tested grid' else 'First strictly positive gain on tested grid')
    list(scores=scores,crossings=crossings,thresholds=thresholds)
  })
  tables <- lapply(c('scores','crossings','thresholds'),function(field) {
    do.call(rbind,lapply(results,`[[`,field))
  })
  names(tables) <- c('scores','crossings','thresholds')
  c(tables,list(secondary_max=secondary_max))
}

# Draw the fuzzy modularity curves and mark the preference crossings.
stagger_fuzzy_ticks <- function(positions, labels, spacing) {
  base_rows <- ncol(labels)
  laid_out <- matrix('&nbsp;',nrow(labels),base_rows)
  last_position <- rep(-Inf,base_rows)
  for(i in seq_along(positions)) {
    for(row in which(!is.na(labels[i,]))) {
      slot <- row
      if(positions[i]-last_position[slot]<spacing) {
        free <- which(seq_along(last_position)>base_rows & positions[i]-last_position>=spacing)
        if(length(free)) {
          slot <- free[1]
        } else {
          laid_out <- cbind(laid_out,'&nbsp;')
          last_position <- c(last_position,-Inf)
          slot <- length(last_position)
        }
      }
      laid_out[i,slot] <- labels[i,row]
      last_position[slot] <- positions[i]
    }
  }
  apply(laid_out,1,paste,collapse='<br>')
}

fuzzy_crossing_plot <- function(curves,tick_label_spacing=.025,show_preferences=FALSE,
                                base_size=12,style_scale=1,solid_curves=FALSE) {
  scores <- curves$scores
  crossings <- curves$crossings
  scores$Correlation <- factor(sprintf('%.2f',scores$FactorCorrelation))
  correlations <- levels(scores$Correlation)
  crossings$Correlation <- factor(sprintf('%.2f',crossings$FactorCorrelation),levels=correlations)
  colours <- setNames(c('#0072B2','#C44800','#007B5A')[seq_along(correlations)],correlations)
  styles <- setNames(c('solid','longdash','dotdash')[seq_along(correlations)],correlations)
  if(solid_curves) styles[] <- 'solid'
  factor_ticks <- seq(0,curves$secondary_max,by=.05)
  near_crossing <- vapply(factor_ticks,function(x) {
    any(abs(x-crossings$FactorLoading)<tick_label_spacing)
  },logical(1))
  x_ticks <- sort(unique(c(factor_ticks[!near_crossing],crossings$FactorLoading)))
  at_crossing <- x_ticks %in% crossings$FactorLoading
  factor_labels <- vapply(seq_along(x_ticks),function(i) {
    if(!at_crossing[i]) return(sprintf('%.3f',x_ticks[i]))
    rows <- crossings$FactorLoading==x_ticks[i]
    colour <- if(sum(rows)==1L) colours[as.character(crossings$Correlation[rows])] else '#26313A'
    sprintf('<span style="color:%s">%.3f</span>',colour,x_ticks[i])
  },character(1))
  network_ticks <- do.call(cbind,lapply(split(scores,scores$Correlation),function(d) {
    approx(d$SecondaryFactorLoading,d$SecondaryNetworkLoading,xout=x_ticks)$y
  }))
  network_labels <- do.call(rbind,lapply(seq_along(x_ticks),function(i) {
    values <- setNames(as.numeric(network_ticks[i,]),correlations)
    if(at_crossing[i]) {
      rows <- crossings[crossings$FactorLoading==x_ticks[i],]
      values[] <- NA_real_
      values[as.character(rows$Correlation)] <- rows$NetworkLoading
    }
    labels <- sprintf('%.3f',values)
    ifelse(is.na(values),NA_character_,sprintf('<span style="color:%s">%s</span>',colours,labels))
  }))
  factor_labels <- stagger_fuzzy_ticks(x_ticks,matrix(factor_labels,ncol=1),tick_label_spacing)
  # Keep each correlation on a fixed row of the upper axis as the canvas shrinks.
  top_indices <- which(at_crossing)
  top_spacing <- 1.6*tick_label_spacing
  last_regular <- -Inf
  for(i in which(!at_crossing)) {
    near_top_crossing <- any(abs(x_ticks[i]-x_ticks[at_crossing])<top_spacing)
    if(!near_top_crossing && x_ticks[i]-last_regular>=top_spacing) {
      top_indices <- c(top_indices,i)
      last_regular <- x_ticks[i]
    }
  }
  top_indices <- sort(top_indices)
  network_labels <- apply(network_labels[top_indices,,drop=FALSE],1,function(labels) {
    paste(ifelse(is.na(labels),'&nbsp;',labels),collapse='<br>')
  })

  plot <- ggplot2::ggplot(scores,ggplot2::aes(SecondaryFactorLoading,Gain,colour=Correlation,linetype=Correlation)) +
    ggplot2::geom_hline(yintercept=0,colour='#757C85',linetype='dashed',linewidth=.4*style_scale) +
    ggplot2::geom_vline(data=crossings,ggplot2::aes(xintercept=FactorLoading,colour=Correlation),
                       linetype='dashed',linewidth=.45*style_scale,alpha=.65,show.legend=FALSE) +
    ggplot2::geom_line(linewidth=.9*style_scale) +
    ggplot2::geom_point(data=crossings,ggplot2::aes(FactorLoading,0,colour=Correlation),
                       inherit.aes=FALSE,shape=21,fill='white',size=2.4*style_scale,
                       stroke=.9*style_scale,show.legend=FALSE) +
    ggplot2::scale_colour_manual(values=colours) +
    ggplot2::scale_linetype_manual(values=styles) +
    ggplot2::scale_x_continuous(limits=c(0,curves$secondary_max),breaks=x_ticks,labels=factor_labels,
      sec.axis=ggplot2::dup_axis(name='Secondary network loading',breaks=x_ticks[top_indices],labels=network_labels)) +
    ggplot2::scale_y_continuous(labels=function(x) sprintf('%.3f',x)) +
    ggplot2::labs(x='Secondary factor loading',
                  y='Fuzzy Modularity \u0394',
                  colour='Factor correlation',linetype='Factor correlation') +
    ggplot2::theme_bw(base_size=base_size*style_scale) +
    ggplot2::theme(panel.border=ggplot2::element_rect(colour='#26313A',fill=NA,linewidth=.65*style_scale),
      panel.grid.minor=ggplot2::element_blank(),panel.grid.major.x=ggplot2::element_blank(),
      axis.title.y=ggplot2::element_text(margin=ggplot2::margin(r=18*style_scale)),
      axis.title.x.bottom=ggplot2::element_text(margin=ggplot2::margin(t=16*style_scale)),
      axis.title.x.top=ggplot2::element_text(margin=ggplot2::margin(b=12*style_scale)),
      axis.text.x.bottom=ggtext::element_markdown(margin=ggplot2::margin(t=4*style_scale)),
      axis.text.x.top=ggtext::element_markdown(hjust=.5,vjust=0,halign=.5,valign=0,
        align_heights=TRUE,lineheight=1.22,margin=ggplot2::margin(b=7*style_scale)),
      legend.key.width=grid::unit(1.1*style_scale,'cm'),
      legend.key.height=grid::unit(.55*style_scale,'cm'),
      plot.margin=ggplot2::margin(15*style_scale,18*style_scale,12*style_scale,16*style_scale))
  if(show_preferences) {
    offset <- .04*diff(range(0,scores$Gain))
    plot <- plot + ggplot2::annotate('text',x=.02*curves$secondary_max,y=c(offset,-offset),
      label=c('Favors overlap \u2191','Favors non-overlap \u2193'),hjust=0,colour='#444B54',
      fontface='italic',size=3.4*base_size/12*style_scale)
  }
  plot
}

# Set the population model for each fuzzy modularity panel.
left <- list(
  n_factors = 2L,
  items_per_factor = 6L,
  primary_loading = 0.55
)
right <- list(
  n_factors = 2L,
  items_per_factor = 6L,
  primary_loading = 0.40
)

# Both panels use the same correlation curves for the shared legend.
factor_correlations <- c(0, 0.30, 0.60)
output_file <- target
panel_pixels <- c(1400, 1400)
dpi <- 600

# Keep text and line sizes fixed as the output dimensions change.
canvas_scale <- min(c(2000, 2000) / c(850, 560))

make_plot <- function(settings) {
  curves <- do.call(fuzzy_crossing_curves, c(settings, list(
    factor_correlations = factor_correlations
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
