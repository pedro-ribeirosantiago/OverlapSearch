fuzzy_crossing_tab <- function() {
  correlations <- sprintf('%.2f',design.factor.correlations)
  tabPanel('Modularity behaviour',value='fuzzy-crossing',
    sidebarLayout(
      sidebarPanel(
        selectInput('fc_preset','Model', choices=c('Custom'='custom',
          'Figure 2, left (loading 0.55)'='left','Figure 2, right (loading 0.40)'='right')),
        conditionalPanel("input.fc_preset !== 'custom'",
          helpText('Two factors, six items each. Correlations of 0, 0.30 and 0.60. Positive residual variances and unrounded fuzzy membership coefficients.')),
        conditionalPanel("input.fc_preset === 'custom'",
        selectInput('fc_metric','Modularity measure',
                    choices=c('Fuzzy Modularity (Qov)'='Fuzzy modularity','Overlap-Reward Modularity (Qorm)'='Qorm')),
        selectInput('fc_factors','Number of factors',choices=design.factors,selected=2),
        selectInput('fc_items','Items per factor',choices=sort(unique(c(design.items.per.factor,6L))),selected=8),
        sliderInput('fc_primary','Primary factor loading',min=.40,max=.90,value=.40,step=.05),
        actionButton('fc_generate','Generate',class='btn-primary'))
      ),
      mainPanel(
        div(style='overflow-x:auto;',
            div(style='min-width:850px;',plotOutput('fc_plot',height='560px'))),
        tags$hr(),
        h3('Population models'),
        fluidRow(
          column(4,selectInput('fc_model_rho','Factor correlation',choices=correlations,selected='0.50')),
          column(6,sliderInput('fc_model_secondary','Secondary factor loading',
                               min=0,max=.70,value=.30,step=.05))
        ),
        uiOutput('fc_model_status'),
        table_section('Population model (factor loadings)',DT::dataTableOutput('fc_loadings'),
          csv_button('fc_loadings_csv','Download factor loadings')),
        table_section('Population model (factor correlations)',DT::dataTableOutput('fc_phi'),
          csv_button('fc_phi_csv','Download factor correlations')),
        table_section('Population model (population correlation matrix)',DT::dataTableOutput('fc_correlation_matrix'),
          csv_button('fc_correlation_matrix_csv','Download population correlation matrix')),
        table_section('Population network (partial correlations)',DT::dataTableOutput('fc_network'),
          csv_button('fc_network_csv','Download population network')),
        table_section('Population network (network loadings)',DT::dataTableOutput('fc_network_loadings'),
          csv_button('fc_network_loadings_csv','Download network loadings')),
        br(),br()
      )
    )
  )
}

fuzzy_crossing_server <- function(input,output,session) {
  custom <- reactiveVal(list(n_factors=2L,items_per_factor=8L,primary_loading=.40))
  metric <- reactiveVal('Fuzzy modularity')
  observeEvent(input$fc_generate,{
    req(input$fc_factors,input$fc_items,input$fc_primary,input$fc_metric)
    custom(list(n_factors=as.integer(input$fc_factors),items_per_factor=as.integer(input$fc_items),
                  primary_loading=input$fc_primary))
    metric(input$fc_metric)
  })
  figure2 <- reactive(isTRUE(input$fc_preset %in% names(figure2_panels)))
  settings <- reactive(if (figure2()) figure2_panels[[input$fc_preset]] else custom())
  observeEvent(figure2(), {
    rho <- if (figure2()) figure2_correlations else design.factor.correlations
    updateSelectInput(session, 'fc_model_rho', choices=sprintf('%.2f',rho), selected=sprintf('%.2f',rho[2]))
  })
  curves <- reactive(do.call(fuzzy_crossing_curves,c(settings(),list(
    metric=if (figure2()) 'Fuzzy modularity' else metric(), figure2=figure2()))))
  output$fc_plot <- renderPlot(
    fuzzy_crossing_plot(curves(),tick_label_spacing=.045,show_preferences=TRUE,solid_curves=figure2()),res=96
  )
  maximum_loading <- reactive({
    req(input$fc_model_rho)
    limit <- fuzzy_secondary_limit(settings()$primary_loading,as.numeric(input$fc_model_rho),
                                   if (figure2()) 1 else generator.max.communality)
    min(.70,floor((limit + if (figure2()) -1e-9 else 1e-12)*20)/20)
  })
  observeEvent(maximum_loading(),{
    limit <- maximum_loading()
    current <- input$fc_model_secondary
    updateSliderInput(session,'fc_model_secondary',max=limit,
                      value=if(length(current)) min(current,limit) else NULL)
  })
  secondary <- reactive({
    req(input$fc_model_secondary)
    min(input$fc_model_secondary,maximum_loading())
  })
  model <- reactive({
    do.call(fuzzy_population_model,c(settings(),list(
      factor_correlation=as.numeric(input$fc_model_rho),secondary_loading=secondary()
    )))
  })
  output$fc_model_status <- renderUI({
    p(sprintf('Item S%d cross-loads on Factor 2.',settings()$items_per_factor))
  })
  matrix_table <- function(x) {
    d <- as.data.frame(x)
    DT::datatable(d,options=list(scrollX=TRUE,pageLength=8,lengthChange=FALSE,searching=FALSE)) |>
      DT::formatRound(names(d),3)
  }
  output$fc_loadings <- DT::renderDataTable({
    m <- model()
    matrix_table(cbind(as.data.frame(m$loadings),'Residual variance'=m$residual))
  })
  output$fc_phi <- DT::renderDataTable(matrix_table(model()$phi))
  output$fc_correlation_matrix <- DT::renderDataTable(matrix_table(model()$correlation))
  output$fc_network <- DT::renderDataTable(matrix_table(model()$network))
  output$fc_network_loadings <- DT::renderDataTable(matrix_table(model()$network_loadings))
  csv_download(output,'fc_loadings_csv','Population-factor-loadings.csv',function() {m <- model(); cbind(as.data.frame(m$loadings),'Residual variance'=m$residual)})
  csv_download(output,'fc_phi_csv','Population-factor-correlations.csv',function() model()$phi)
  csv_download(output,'fc_correlation_matrix_csv','Population-correlation-matrix.csv',function() model()$correlation)
  csv_download(output,'fc_network_csv','Population-network.csv',function() model()$network)
  csv_download(output,'fc_network_loadings_csv','Population-network-loadings.csv',function() model()$network_loadings)
}
