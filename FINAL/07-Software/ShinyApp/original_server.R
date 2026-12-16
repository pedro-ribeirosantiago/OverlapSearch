library(shiny)
library(shinyjs)
# Every table shows all its rows in a box that scrolls up and down (no page
# buttons or "Show entries" menu), so the page keeps its size.
options(DT.options=list(searching=FALSE, paging=FALSE, lengthChange=FALSE, info=FALSE,
                        scrollY='320px', scrollCollapse=TRUE, deferRender=TRUE))  # tables without search boxes
source('model.R',local=TRUE)
# A table's CSV download (full precision): the button, and its handler.
csv_button <- function(id, label) div(style='margin-top: 10px;', downloadButton(id, label))
csv_download <- function(output, id, file, table) {
  output[[id]] <- downloadHandler(function() file, function(f) write.csv(table(), f))
}
source('fuzzy_crossing.R',local=TRUE)
source('fuzzy_crossing_tab.R',local=TRUE)
source('node_perturbation_tab.R',local=TRUE)
results <- read_results()
current_findings <- 'WOS' %in% levels(results$Method)
source('original_ui.R',local=TRUE)

# One factor (unidimensional model): no factor correlation and no cross-loadings.
case_settings <- function(input) list(nfac=as.integer(input$nfac), nvar=as.integer(input$nvar),
  load=as.numeric(input$load), corf=if (input$nfac == '1') 0 else as.numeric(input$corf),
  ncross=if (input$nfac == '1') 0 else as.numeric(input$ncross),
  n=as.integer(input$n), seed=123L+as.integer(input$new_seed), type=input$datatype)
case_example <- function(s, report_progress=function(detail) NULL) {
  with(s, example_result(nfac, nvar, load, corf, ncross, n, seed, 'Sample',
                         report_progress=report_progress, type=type))
}
# One R script that runs on its own (needs only EGAnet) and gives the example on screen: reproduce_example.R with
# the example's settings, population model, true communities and data written into it.
reproduce_script <- function(x) {
  # One matrix row per line, with 15 digits.
  matrix_code <- function(name, M) {
    rows <- apply(M, 1L, function(v) paste(vapply(v, format, '', digits=15L), collapse=', '))
    c(sprintf('%s <- matrix(c(', name), paste0('  ', rows, c(rep(',', length(rows) - 1L), '')), sprintf('), ncol = %d, byrow = TRUE)', ncol(M)))
  }
  L <- unname(as.matrix(x$loadings)); phi <- unname(as.matrix(x$phi))
  settings <- c(sprintf('# %s data, %d factor%s, %d variables per factor, N = %s', x$type, ncol(L), if (ncol(L) == 1L) '' else 's',
                        nrow(L) / ncol(L), format(nrow(x$data), big.mark=',')),
                paste0('# Primary factor loading = ', sprintf('%.2f', L[1L, 1L]),
                       if (ncol(L) > 1L) sprintf(', factor correlation = %.2f, proportion of overlapping items = %.3f', phi[1L, 2L], x$actual_overlap / nrow(L))))
  population <- c('# Factor loadings (items x factors)', matrix_code('loadings', L), '',
                  '# Factor correlations', matrix_code('factor_correlations', phi), '',
                  '# True communities', 'true_communities <- list(', paste0('  ', vapply(x$truth, function(g) paste(deparse(g, width.cutoff=500L), collapse=''), ''), c(rep(',', length(x$truth) - 1L), '')), ')')
  rows <- do.call(paste, c(lapply(x$data, function(v) if (is.numeric(v)) format(v, digits=15L, trim=TRUE, scientific=FALSE) else as.character(v)), sep=','))
  data <- c('data <- read.csv(text = "', paste(names(x$data), collapse=','), rows, '")')
  template <- readLines('reproduce_example.R')
  for (part in list(list('#@SETTINGS@', settings), list('#@POPULATION@', population), list('#@DATA@', data))) {
    at <- which(template == part[[1L]])
    stopifnot(length(at) == 1L)
    template <- append(template[-at], part[[2L]], at - 1L)
  }
  template
}
# Saved opening examples, used only when the settings are exactly the defaults.
default_examples <- if (file.exists('default_examples.rds')) readRDS('default_examples.rds')
default_example <- function(tab, settings) {
  saved <- default_examples[[tab]]
  if (!is.null(saved) && identical(saved$settings, settings)) saved$result
}
server <- function(input,output,session) {
  fuzzy_crossing_server(input,output,session)
  node_perturbation_server(input,output,session)
  # The opening example is read from default_examples.rds (see
  # make_default_examples.R); new examples are computed only on request.
  e <- eventReactive(input$new_seed, {
    settings <- case_settings(input)
    cached <- default_example('case', settings)
    if (!is.null(cached)) return(cached)
    withProgress(message='Generating new data', detail='Simulating data from the population model', value=0, {
      ans <- tryCatch(case_example(settings, report_progress=function(detail) incProgress(0.25,detail=detail)),
                      error=identity)
      validate(need(!inherits(ans,'error'),if (inherits(ans,'error')) conditionMessage(ans)))
      setProgress(1)
      ans
    })
  },ignoreNULL=FALSE)
  output$view <- DT::renderDataTable({
    table <- DT::datatable(e()$data,options=list(scrollX=TRUE))
    if (e()$type=='Continuous') DT::formatRound(table,colnames(e()$data),3) else table
  })
  output$correlation_note <- renderUI(if (e()$type!='Continuous') p(em(
    sprintf('%s data (%s): polychoric correlations, as used to estimate the sample partial correlation network.', e()$type,
      if (e()$type=='Ordinal') 'five categories' else 'two categories'))))
  output$correlation <- DT::renderDataTable(round(e()$sample_correlation,3),options=list(scrollX=TRUE))
  population_table <- function(x, scroll_x=FALSE) {
    data <- as.data.frame(x)
    DT::datatable(data,options=list(scrollX=scroll_x)) |> DT::formatRound(names(data),3)
  }
  output$popmodel <- DT::renderDataTable(population_table(e()$loadings))
  output$popmodel_plot <- renderPlot(draw_factor_model(e()$loadings, e()$phi, colors=community_palette(length(e()$truth))))
  population_phi <- reactive({
    phi <- as.matrix(e()$phi); dimnames(phi) <- list(colnames(e()$loadings), colnames(e()$loadings)); phi
  })
  output$popfac <- DT::renderDataTable(population_table(population_phi()))
  output$popcor <- DT::renderDataTable(population_table(e()$correlation,scroll_x=TRUE))
  csv_download(output, 'downloadPopLoadings', 'Population-factor-loadings.csv', function() e()$loadings)
  csv_download(output, 'downloadPopFactorCor', 'Population-factor-correlations.csv', function() population_phi())
  csv_download(output, 'downloadPopCor', 'Population-correlation-matrix.csv', function() e()$correlation)
  csv_download(output, 'downloadWalkOvLoadings', 'Walk-Ov-network-loadings.csv', function() as.data.frame(e()$network_loadings))
  # Qorm of each panel. Values are comparable only within one network, so the arrow marks the highest Qorm among
  # the three methods, which share the sample network (every tied value gets one; rounded as shown). The population
  # panel shows no Qorm: it is another network. The arrow is red when another method has a higher Omega than the one
  # it marks.
  qorm_values <- reactive(setNames(e()$summary$Qorm, e()$summary$Method))
  qorm_line <- function(method) {
    v <- round(qorm_values(), 5)
    if (is.na(v[[method]])) return(p('Qorm: not computed'))
    s <- e()$summary
    arrow <- if (v[[method]] == max(v, na.rm=TRUE)) {
      worse <- isTRUE(s$Omega[s$Method == method] < max(s$Omega, na.rm=TRUE) - 1e-9)
      tags$span('\u2191', style=if (worse) 'color: #C62828; font-weight: bold;' else 'font-weight: bold;',
                title=if (worse) 'Highest Qorm, but another method has a higher Omega' else 'Highest Qorm')
    }
    p('Qorm:', sprintf('%.5f', v[[method]]), arrow)
  }
  omega_line <- function(omega) p('Omega:', if (is.na(omega)) 'not computed' else sprintf('%.3f', omega))
  output$population_overlap <- renderUI({
    items <- e()$overlap_items
    tagList(p(strong('Overlapping items (population) ='), if (length(items)) paste(items, collapse=', ') else 'None'),
      if (e()$redraws > 0L) p(em(sprintf('The estimated network was empty, so the sample was simulated again (%d redraw%s).',
        e()$redraws, if (e()$redraws == 1L) '' else 's'))))
  })
  output$networkloadings <- DT::renderDataTable({
    x <- as.data.frame(e()$network_loadings)
    DT::datatable(x, options=list(scrollX=TRUE, paging=FALSE, searching=FALSE,
                                 lengthChange=FALSE, info=FALSE)) |>
      DT::formatRound(names(x),3) |>
      DT::formatStyle(names(x),fontWeight=DT::styleInterval(c(-.20000001,.19999999),c('bold','normal','bold')))
  }, server=FALSE)
  draw_estimated_cover <- function(method) {
    x <- e()
    cover <- x$covers[[method]]
    colors <- if (!inherits(cover, 'error')) cover_colors(cover, x$truth)
    draw_cover(x$W,cover,x$layout,0,colors=colors)
  }
  output$plotOverWalk <- renderPlot(draw_estimated_cover('WalkOV'))
  output$population_network <- renderPlot({
    x <- e()
    draw_cover(x$population_W,x$truth,x$layout,0,colors=community_palette(length(x$truth)))
  })
  output$ega_network <- renderPlot(draw_estimated_cover('EGA'))
  output$ebic_network <- DT::renderDataTable(round(e()$W,3),options=list(scrollX=TRUE))
  output$downloadNetwork<-downloadHandler(function() 'Sample-partial-correlation-network.csv',function(f) write.csv(e()$W,f))
  output$ega_scores <- renderUI({r<-e()$summary[e()$summary$Method=='EGA',]
    tagList(p('Number of communities:',r$Communities),
      omega_line(r$Omega),qorm_line('EGA'))})
  output$plotFuzzyMod <- renderPlot(draw_estimated_cover('WOS'))
  for(m in c('WalkOV','WOS')) local({method<-m
    suffix<-switch(m, WalkOV='OverWalk', WOS='FuzzyMod')
    output[[paste0('ncom',suffix)]]<-renderUI({r<-e()$summary[e()$summary$Method==method,]
      p('Number of communities:',r$Communities)})
    output[[switch(m, WalkOV='OmegaWalkOver', WOS='OmegaFuzzyMod')]]<-renderUI({r<-e()$summary[e()$summary$Method==method,];tagList(omega_line(r$Omega),qorm_line(method))})
  })
  output$downloadData<-downloadHandler(function() 'Simulated-data.csv',function(f) write.csv(e()$data,f,row.names=FALSE))
  output$downloadCorrelation<-downloadHandler(function() 'Correlation-matrix.csv',function(f) write.csv(e()$sample_correlation,f))
  output$downloadCode<-downloadHandler(function() 'Reproduce-example.R',function(f) writeLines(reproduce_script(e()),f))
  # Every replication of the conditions chosen on the left panel; a condition with its checkbox ticked is not
  # used to select the results, so they are averaged over all its levels.
  averaged<-function(id) isTRUE(input[[paste0(id,'_average')]])
  lapply(c('datatypeSimu','nfacSimu','corfSimu','nvarSimu','loadSimu','ncrossSimu'),function(id)
    observeEvent(input[[paste0(id,'_average')]],toggleState(id,condition=!averaged(id))))
  condition_results<-reactive({
    d<-results
    category<-input$datatypeSimu
    if (is.null(category) || !category %in% results$datacat) category<-results$datacat[[1L]]
    if (!averaged('datatypeSimu')) d<-d[d$datacat==category,]
    ids<-c(priml='loadSimu',cross='ncrossSimu',itperfac='nvarSimu',size='nSimu',fc='nfacSimu',cor='corfSimu')
    for(k in names(ids)) if (!averaged(ids[[k]])) d<-d[abs(findings_value(d[[k]],k)-as.numeric(input[[ids[[k]]]]))<1e-9,]
    d
  })
  findings<-eventReactive(input$display_simu,{
    d<-condition_results()
    list(data=d,metric=input$outcomeSimu,table=metric_summary(d,input$outcomeSimu,TRUE),
      curves=cumulative_findings(d,input$outcomeSimu))
  },ignoreNULL=FALSE)
  # The findings inputs exist only when simulation_findings_available is TRUE
  # (model.R); otherwise the tab shows "Not available yet" and nothing runs.
  if (simulation_findings_available) observeEvent(findings(),{
    maximum<-max(c(1,findings()$data$V),na.rm=TRUE)
    updateSliderInput(session,'iteration_reveal',min=1,max=maximum,value=maximum,step=1)
  })
  output$simutable<-DT::renderDataTable({f<-findings()
    shown<-f$table; shown$Method<-unname(findings_methods[as.character(shown$Method)])
    DT::datatable(shown) |> DT::formatRound(c('Mean','SD','MCSE'),findings_digits(f$metric))})
  output$plotSimuFin<-renderPlot({
    f<-findings();curves<-f$curves
    validate(need(nrow(curves)>0,'No results for this outcome. Sensitivity is undefined with no true overlap.'))
    cutoff<-if(is.null(input$iteration_reveal)) max(f$data$V) else input$iteration_reveal
    shown<-curves[curves$Iteration<=cutoff,]
    yrange<-range(curves$CumulativeMean)
    if(f$metric=='Omega') yrange<-range(c(0,1,yrange))
    if(grepl('Sensitivity|Specificity',f$metric)) yrange<-c(0,100)
    if(diff(yrange)==0) yrange<-yrange+c(-.05,.05)
    ggplot2::ggplot(shown,ggplot2::aes(Iteration,CumulativeMean,color=Method,shape=Method,group=Method))+
      ggplot2::geom_line(linewidth=1)+ggplot2::geom_point(size=1.5)+
      ggplot2::theme_bw(base_size=13)+
      ggplot2::scale_color_manual(values=findings_colours,labels=findings_methods)+
      ggplot2::scale_shape_manual(values=findings_shapes,labels=findings_methods)+
      ggplot2::scale_x_continuous(limits=c(0,max(f$data$V)))+
      ggplot2::coord_cartesian(ylim=yrange)+
      ggplot2::labs(x='Iteration',y=paste(findings_label(f$metric),'(Cumulative Mean)'),color='Method',shape='Method',
        subtitle=paste('Showing through iteration',cutoff))
  })
  # Both files have one row per method and replication, with the same columns.
  output$downloadSimu<-downloadHandler(function() 'Simulation-condition.csv',function(f) write.csv(findings_export(condition_results()),f,row.names=FALSE))
  output$downloadSimugen<-downloadHandler(function() 'Simulation-all.csv',function(f) write.csv(findings_export(results),f,row.names=FALSE))
  output$downloadSimuCode<-downloadHandler(function() 'Simulation-code.zip',function(f) {
    if (current_findings) {
      zip::zipr(f,normalizePath(vapply(c('Simulation2.R','Qorm.R','Qorm.cpp','WOS.R'),model_dependency,character(1))))
    } else {
      zip::zipr(f,c('SimulationOverlapOSF-EGA-WalkOV-ScreenedCover.R','screened_cover_optimizer.R',
                   'cover_modularity_metric.R','simulation_recovery.R','simulation_checkpoints.R',
                   'simulation_exports.R'))
    }
  })
}
shinyApp(ui,server)
