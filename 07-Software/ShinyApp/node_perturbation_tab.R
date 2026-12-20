# Population design from SimulationDataGeneration.R; covers scored with the network-loading Qorm (Qorm.R).

# Each overlapping item has one secondary loading; returns 1 if the design is possible.
node_secondary_choices <- function(factors, primary_loading, factor_correlation) {
  if (feasible.design(primary_loading, factor_correlation, 1)) 1L else integer(0)
}

node_perturbation_population <- function(factors, items_per_factor, primary_loading,
                                        factor_correlation, overlap) {
  population.model(items_per_factor, factors, primary_loading, overlap, factor_correlation)
}

# Newman modularity of |W| for a partition (list of communities covering all nodes).
original_modularity <- function(W, partition) {
  A <- abs(W)
  diag(A) <- 0
  strength <- rowSums(A)
  total <- sum(strength)
  together <- outer(rownames(W), rownames(W), Vectorize(function(a, b) {
    any(vapply(partition, function(g) a %in% g && b %in% g, logical(1)))
  }))
  sum((A - outer(strength, strength) / total) * together) / total
}

# EBICglasso partial-correlation network of a data set (EGAnet chooses Pearson
# or polychoric correlations from the data, as in the simulations).
ebicglasso_network <- function(data) {
  W <- estimate_sample(data)$network
  diag(W) <- 0
  dimnames(W) <- list(colnames(data), colnames(data))
  W
}

# Sample of n observations from a population correlation matrix R. As in the
# simulations, an empty estimated network means the sample is simulated again.
node_perturbation_sample <- function(R, n, seed, type='Continuous', max_redraws=generator.max.redraws) {
  for (k in 0:max_redraws) {
    set.seed(redraw.seed(seed, k))
    data <- simulate.sample(R, n, type)$data
    W <- ebicglasso_network(data)
    if (all(is.finite(W)) && any(W != 0)) return(list(data=data, W=W, redraws=k))
  }
  stop('The estimated network was empty in ', max_redraws + 1L, ' samples.', call.=FALSE)
}

node_perturbation_example <- function(factors, items_per_factor, primary_loading,
                                      factor_correlation, overlap, secondary_loadings, seed) {
  validate(need(secondary_loadings %in% node_secondary_choices(factors, primary_loading, factor_correlation),
    sprintf('This design is not possible: an item loading %.2f and %.2f on factors correlated %.2f has communality above %.2f.',
            primary_loading, generator.cross, factor_correlation, generator.max.communality)))
  set.seed(seed)
  with_overlap <- node_perturbation_population(factors, items_per_factor, primary_loading,
    factor_correlation, overlap)
  without_overlap <- node_perturbation_population(factors, items_per_factor, primary_loading,
    factor_correlation, 0)

  membership <- with_overlap$membership
  nodes <- rownames(with_overlap$W)
  overlapping <- rowSums(membership) > 1L
  focal <- which(overlapping)[1L]
  decoy <- which(!overlapping & with_overlap$primary == with_overlap$primary[focal])[1L]
  secondary <- setdiff(which(membership[focal, ]), with_overlap$primary[focal])
  removed <- membership
  removed[focal, secondary] <- FALSE
  transferred <- removed
  transferred[decoy, secondary] <- TRUE
  false_addition <- without_overlap$membership
  false_addition[decoy, secondary[1L]] <- TRUE
  destinations <- paste(paste0('F', secondary), collapse=', ')

  overlap_score <- app_qorm_score(with_overlap$W)
  no_overlap_score <- app_qorm_score(without_overlap$W)
  panel <- function(W, score, membership, detail) {
    cover <- lapply(seq_len(ncol(membership)), function(g) nodes[membership[, g]])
    list(W=W, cover=cover, qorm=score(cover)/(2*nrow(W)), detail=detail)
  }
  panels <- list(
    true_overlap=panel(with_overlap$W, overlap_score, membership, sprintf('%s belongs to F%d and %s.',
      nodes[focal], with_overlap$primary[focal], destinations)),
    removed=panel(with_overlap$W, overlap_score, removed, sprintf('%s loses its membership in %s.',
      nodes[focal], destinations)),
    transferred=panel(with_overlap$W, overlap_score, transferred, sprintf('%s replaces %s in %s.',
      nodes[decoy], nodes[focal], destinations)),
    no_overlap=panel(without_overlap$W, no_overlap_score, without_overlap$membership,
      'All items belong to one community.'),
    false_overlap=panel(without_overlap$W, no_overlap_score, false_addition,
      sprintf('%s is incorrectly given an extra membership in F%d.',
      nodes[decoy], secondary[1L]))
  )
  panels$no_overlap$modularity <- original_modularity(without_overlap$W, panels$no_overlap$cover)
  list(panels=panels, highest=node_perturbation_highest(panels), population=without_overlap,
       population_overlap=with_overlap, seed=seed,
       memberships=list(true_overlap=membership, removed=removed, transferred=transferred,
                        no_overlap=without_overlap$membership, false_overlap=false_addition),
       layout=qgraph::qgraph(with_overlap$W, layout='spring', DoNotPlot=TRUE)$layout)
}

# Highest Qorm within each row (population with overlap, population without overlap).
node_perturbation_highest <- function(panels) {
  scores <- vapply(panels, function(panel) panel$qorm, numeric(1))
  overlap_scores <- scores[c('true_overlap', 'removed', 'transferred')]
  no_overlap_scores <- scores[c('no_overlap', 'false_overlap')]
  c(names(overlap_scores)[which.max(overlap_scores)],
    names(no_overlap_scores)[which.max(no_overlap_scores)])
}

# The same five covers scored on EBICglasso networks estimated from one sample
# of each population (with and without overlap).
node_perturbation_estimated <- function(result, type, n) {
  samples <- list(
    overlap=node_perturbation_sample(result$population_overlap$R, n, result$seed + 15485L, type),
    no_overlap=node_perturbation_sample(result$population$R, n, result$seed + 7919L, type))
  nodes <- rownames(result$population$W)
  scorers <- lapply(samples, function(sample) app_qorm_score(sample$W))
  panels <- lapply(names(result$memberships), function(key) {
    population <- if (key %in% c('true_overlap', 'removed', 'transferred')) 'overlap' else 'no_overlap'
    W <- samples[[population]]$W
    membership <- result$memberships[[key]]
    cover <- lapply(seq_len(ncol(membership)), function(g) nodes[membership[, g]])
    list(W=W, cover=cover, qorm=scorers[[population]](cover)/(2*nrow(W)),
         detail=result$panels[[key]]$detail)
  })
  names(panels) <- names(result$memberships)
  panels$no_overlap$modularity <- original_modularity(panels$no_overlap$W, panels$no_overlap$cover)
  list(panels=panels, highest=node_perturbation_highest(panels), samples=samples, layout=result$layout,
       type=type, n=n)
}

# Tables of the Display menu, offered for each population: the population with
# overlap and the one without. The sample network weights go last.
np_populations <- c(overlap='with overlap', no_overlap='without overlap')
np_tables <- list(
  loadings=list(title='Population model (factor loadings)', file='Population-factor-loadings', button='Download factor loadings'),
  phi=list(title='Population model (factor correlations)', file='Population-factor-correlations', button='Download factor correlations'),
  popcor=list(title='Population model (population correlation matrix)', file='Population-correlation-matrix', button='Download population correlation matrix'),
  pop_weights=list(title='Population network weights', file='Population-network', button='Download network weights'),
  data=list(title='Simulated data', file='Simulated-data', button='Download data'),
  correlation=list(title='Correlation matrix', file='Correlation-matrix', button='Download correlation matrix'),
  est_weights=list(title='Sample network weights', file='Sample-network', button='Download network weights'))

# Cross-loading of the overlapping items and the meaning of the arrow colours.
cross_loading_note <- function() p(sprintf('The factor cross-loading of the overlapping items is %.2f.', generator.cross),
  '↑ marks the highest Qorm in each row:', span('green', style='color: #2E7D32;'),
  'if the highest Qorm is associated with the true community assignment;', span('red', style='color: #C62828;'),
  'if the highest Qorm is not associated with the true community assignment.')

# The true community assignment of each row (population with overlap, population without overlap).
np_true_keys <- c('true_overlap', 'no_overlap')

node_perturbation_tab <- function() {
  panel <- function(key, title, offset=0, prefix='np', width=4) {
    column(width, offset=offset, h4(title), plotOutput(paste0(prefix, '_plot_', key), height='250px'),
           uiOutput(paste0(prefix, '_score_', key)))
  }
  # The true population network beside each estimated row, highlighted.
  population_panel <- function(key) {
    column(3, div(class='np-population', h4('True population network'),
      plotOutput(paste0('np_pop_plot_', key), height='250px'),
      p('The population network and its true communities, for comparison.')))
  }
  checks <- function(population) tagList(
    div(style=sprintf('font-weight: bold; margin-top: %dpx;', if (population == names(np_populations)[1L]) 15L else 35L), paste('Population', np_populations[[population]])),
    lapply(names(np_tables), function(key)
      checkboxInput(paste('np_show', key, population, sep='_'), np_tables[[key]]$title, value=FALSE)))
  table_panel <- function(key, population) {
    id <- paste('np', key, population, sep='_')
    content <- list(DT::dataTableOutput(id), csv_button(paste0(id, '_csv'), np_tables[[key]]$button))
    if (key == 'loadings') content <- list(fluidRow(
      column(6, plotOutput(paste0('np_model_plot_', population), height='420px')), do.call(column, c(6, content))))
    if (key == 'correlation') content <- c(list(p(em('Pearson correlations for continuous data, polychoric for ordinal and dichotomous data.'))), content)
    conditionalPanel(sprintf('input.np_show_%s_%s == true', key, population),
      do.call(table_section, c(sprintf('%s: population %s', np_tables[[key]]$title, np_populations[[population]]), content)))
  }

  tabPanel('Node perturbation examples', value='node-perturbation',
    tags$head(tags$style(HTML("
      .np-population { background: #FFF6DB; border: 2px solid #E0A800; border-radius: 6px; padding: 0 8px; }
      "))),
    sidebarLayout(
      sidebarPanel(
        h4('Population model'),
        selectInput('np_factors', 'Number of factors', choices=c(2, 4), selected=2),
        selectInput('np_items', 'Number of variables per factor', choices=c(4, 8), selected=4),
        selectInput('np_primary', 'Primary factor loadings', choices=c('0.40', '0.50', '0.60'), selected='0.60'),
        selectInput('np_rho', 'Factor correlation', choices=c('0.00', '0.50', '0.70'), selected='0.50'),
        selectInput('np_overlap', 'Nominal proportion of overlapping items', choices=c('0.125', '0.250')),
        h4('Estimated networks (samples)'),
        selectInput('np_type', 'Data type', choices=design.data.types),
        selectInput('np_n', 'Number of observations', choices=design.sample.sizes, selected=500L),
        actionButton('np_generate', 'Generate new examples'),
        h4('Display', style='margin-top: 20px;'),
        checks('overlap'),
        checks('no_overlap')
      ),
      mainPanel(
        h3('Population with overlap'),
        fluidRow(panel('true_overlap', 'True overlap'), panel('removed', 'Overlap removed'),
                 panel('transferred', 'Overlap reassigned')),
        cross_loading_note(),
        tags$hr(),
        h3('Population without overlap'),
        fluidRow(panel('no_overlap', 'True assignment', offset=2), panel('false_overlap', 'False overlap added')),
        tags$hr(),
        h3('Estimated network: sample from the population with overlap'),
        fluidRow(population_panel('overlap'),
                 panel('true_overlap', 'True overlap', prefix='np_est', width=3),
                 panel('removed', 'Overlap removed', prefix='np_est', width=3),
                 panel('transferred', 'Overlap reassigned', prefix='np_est', width=3)),
        tags$hr(),
        h3('Estimated network: sample from the population without overlap'),
        fluidRow(population_panel('no_overlap'),
                 panel('no_overlap', 'True assignment', prefix='np_est', width=3),
                 panel('false_overlap', 'False overlap added', prefix='np_est', width=3)),
        lapply(names(np_populations), function(population)
          lapply(names(np_tables), table_panel, population=population)),
        uiOutput('np_redraw_note')
      )
    )
  )
}

np_settings <- function(input) list(factors=as.integer(input$np_factors), items=as.integer(input$np_items),
  primary=as.numeric(input$np_primary), rho=as.numeric(input$np_rho), overlap=as.numeric(input$np_overlap),
  type=input$np_type, n=as.integer(input$np_n), seed=123L + as.integer(input$np_generate))
np_examples <- function(s) {
  example <- with(s, node_perturbation_example(factors, items, primary, rho, overlap, 1L, seed=seed))
  list(example=example, estimated=node_perturbation_estimated(example, s$type, s$n))
}

node_perturbation_server <- function(input, output, session) {
  examples <- eventReactive(input$np_generate, {
    req(input$np_items, input$np_overlap)
    settings <- np_settings(input)
    cached <- if (exists('default_example')) default_example('perturbation', settings)
    if (!is.null(cached)) return(cached)
    withProgress(message='Generating new examples', value=.5, np_examples(settings))
  }, ignoreNULL=FALSE)
  example <- reactive(examples()$example)
  estimated <- reactive(examples()$estimated)

  keys <- c('true_overlap', 'removed', 'transferred', 'no_overlap', 'false_overlap')
  draw_panels <- function(prefix, source) invisible(lapply(keys, function(key) {
    output[[paste0(prefix, '_plot_', key)]] <- renderPlot({
      panel <- source()$panels[[key]]
      draw_cover(panel$W, panel$cover, source()$layout)
    })
    output[[paste0(prefix, '_score_', key)]] <- renderUI({
      result <- source()
      panel <- result$panels[[key]]
      score <- sprintf('Qorm = %.5f', panel$qorm)
      # Green arrow when the highest Qorm of the row is the true community assignment, red otherwise.
      if (key %in% result$highest) score <- tagList(score, span('↑',
        style=if (key %in% np_true_keys) 'color: #2E7D32;' else 'color: #C62828;',
        title=if (key %in% np_true_keys) 'Highest Qorm: true community assignment' else 'Highest Qorm: not the true community assignment'))
      # Q needs communities without overlap, where it equals Qorm.
      q <- if (!is.null(panel$modularity))
        p(strong(sprintf('Q = %.5f', panel$modularity)), style='font-size: 20px;')
      tagList(p(strong(score), style='font-size: 20px;'), q, p(panel$detail))
    })
  }))
  draw_panels('np', example)
  draw_panels('np_est', estimated)
  # True population networks beside the estimated rows.
  output$np_pop_plot_overlap <- renderPlot({
    panel <- example()$panels$true_overlap
    draw_cover(panel$W, panel$cover, example()$layout)
  })
  output$np_pop_plot_no_overlap <- renderPlot({
    panel <- example()$panels$no_overlap
    draw_cover(panel$W, panel$cover, example()$layout)
  })

  table <- function(x, scroll_x=TRUE) {
    data <- as.data.frame(x)
    DT::datatable(data, options=list(scrollX=scroll_x)) |> DT::formatRound(names(data), 3)
  }
  # The Display menu's tables and their CSV files, for each population and its sample.
  np_table <- function(key, population) {
    model <- example()[[if (population == 'overlap') 'population_overlap' else 'population']]
    sample <- estimated()$samples[[population]]
    switch(key, loadings=model$loadings, popcor=model$R, pop_weights=model$W, data=sample$data, est_weights=sample$W,
      phi={ phi <- model$factor.correlation; dimnames(phi) <- rep(list(colnames(model$loadings)), 2); phi },
      correlation=suppressMessages(EGAnet::auto.correlate(sample$data)))
  }
  for (population in names(np_populations)) local({
    population <- population
    output[[paste0('np_model_plot_', population)]] <- renderPlot({
      loadings <- np_table('loadings', population)
      draw_factor_model(loadings, np_table('phi', population), colors=community_palette(ncol(loadings)))
    })
    for (key in names(np_tables)) local({
      key <- key
      id <- paste('np', key, population, sep='_')
      values <- reactive(np_table(key, population))
      output[[id]] <- DT::renderDataTable(
        if (key == 'data' && estimated()$type != 'Continuous') DT::datatable(values(), options=list(scrollX=TRUE)) else table(values()))
      csv_download(output, paste0(id, '_csv'), sprintf('%s-%s.csv', np_tables[[key]]$file, sub(' ', '-', np_populations[[population]])), values)
    })
  })
  output$np_redraw_note <- renderUI({
    redraws <- vapply(estimated()$samples, `[[`, integer(1), 'redraws')
    if (any(redraws > 0L)) p(em(sprintf('An estimated network was empty, so its sample was simulated again (%d redraw%s).',
      sum(redraws), if (sum(redraws) == 1L) '' else 's')))
  })
}
