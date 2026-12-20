figure2_correlations <- c(0, .30, .60)
figure2_panels <- list(
  left = list(n_factors=2L, items_per_factor=6L, primary_loading=.55),
  right = list(n_factors=2L, items_per_factor=6L, primary_loading=.40)
)

# Figure 2 uses unrounded belonging coefficients.
figure2_modularity <- function() {
  f <- CliquePercolation::FuzzyMod
  steps <- as.list(body(f))
  rounding <- which(vapply(steps, identical, logical(1), quote(indfac <- round(indfac, digits = 2))))
  if (length(rounding) != 1L) stop("Check the rounding step in CliquePercolation::FuzzyMod.")
  body(f) <- as.call(steps[-rounding])
  f
}

# Largest secondary loading for which the cross-loading item's communality
# (primary^2 + secondary^2 + 2 x correlation x primary x secondary) stays at or
# below max_communality (1 = positive residual variance only).
fuzzy_secondary_limit <- function(primary_loading, factor_correlation, max_communality=1) {
  sqrt(max(0,max_communality-primary_loading^2*(1-factor_correlation^2)))-primary_loading*factor_correlation
}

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

fuzzy_crossing_curves <- function(n_factors=2L, items_per_factor=4L, primary_loading=.50,
                                 factor_correlations=design.factor.correlations, secondary_max=.70,
                                 metric=c('Fuzzy modularity','Qorm'),
                                 max_communality=generator.max.communality, figure2=FALSE) {
  metric <- match.arg(metric)
  if (figure2) {
    factor_correlations <- figure2_correlations
    max_communality <- 1
  }
  if (metric == 'Fuzzy modularity')
    fuzzy_score <- if (figure2) figure2_modularity() else CliquePercolation::FuzzyMod
  tolerance <- 1e-10
  factor_correlations <- sort(unique(factor_correlations))
  grid <- sort(unique(c(seq(0,secondary_max,by=.002),secondary_max)))
  results <- lapply(factor_correlations,function(rho) {
    communality <- primary_loading^2+grid^2+2*rho*primary_loading*grid
    # max_communality = 1: positive residual variance only; otherwise the communality
    # may not exceed max_communality (the simulations' rule is .90).
    tested <- grid[if(max_communality>=1) 1-communality>tolerance else communality<=max_communality+1e-12]
    scores <- do.call(rbind,lapply(tested,function(secondary) {
      model <- fuzzy_population_model(n_factors,items_per_factor,primary_loading,rho,secondary)
      cover <- split(seq_along(model$primary),model$primary)
      overlap <- switched <- cover
      overlap[[2]] <- c(cover[[2]],model$target)
      switched[[1]] <- setdiff(cover[[1]],model$target)
      switched[[2]] <- overlap[[2]]
      if(metric=='Fuzzy modularity') {
        fm_names <- unname(abbreviate(rownames(model$network),minlength=3))
        score <- function(assignment) as.numeric(fuzzy_score(
          graph=model$network,membership=lapply(assignment,function(group) fm_names[group]),abs=TRUE
        ))
      } else {
        cover_score <- app_qorm_score(model$network)
        nodes <- rownames(model$network)
        score <- function(assignment) cover_score(lapply(assignment,function(group) nodes[group])) /
          (2 * length(nodes))
      }
      primary <- score(cover)
      switched <- score(switched)
      overlap <- score(overlap)
      best <- max(primary,switched)
      data.frame(FactorCorrelation=rho,PrimaryLoading=primary_loading,Metric=metric,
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
      Metric=metric,FirstFactorLoading=tested[first],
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
  c(tables,list(secondary_max=secondary_max,metric=metric,max_communality=max_communality))
}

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
      sec.axis=ggplot2::dup_axis(name='Network cross-loading',breaks=x_ticks[top_indices],labels=network_labels)) +
    ggplot2::scale_y_continuous(labels=function(x) sprintf('%.3f',x)) +
    ggplot2::labs(x='Factor cross-loading',
                  y=if(curves$metric=='Fuzzy modularity') 'Fuzzy Modularity \u0394' else 'Qorm \u0394',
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
