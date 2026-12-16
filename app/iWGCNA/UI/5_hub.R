# ui
tabItem(
  tabName = 'hub',
  tags$head(tags$style(HTML(paste(
    readLines("www/analysis_style.txt", warn = FALSE, encoding = "UTF-8"), collapse = "\n"
  )))),
  div(
    id = "iw-hub", class = "analysis-page",
    div(class = "analysis-page-heading",
        tags$h2("5. Hub Gene Identification"),
        tags$p("Explore module membership, trait significance and hub gene networks.")),
    fluidRow(
      box(
        id = 'identify_hub_gene',
        height = "auto",
        width = 12,
        elevation = 1,
        title = "Hub Gene Identification",
        collapsible = TRUE,
        solidHeader = TRUE,
        maximizable = TRUE,
        status = "info",
        fluidRow(
          # ---- left: every setting ------------------------------------------------
          column(
            width = 4,
            div(class = "analysis-settings",
                div(
                  class = "analysis-step",
                  div(class = "analysis-step-heading",
                      span(class = "analysis-step-number", "1"),
                      div(tags$h3("Module and trait"), tags$p("Choose the module and trait to explore."))),
                  selectInput("hub_module", "Module", choices = NULL, multiple = FALSE, width = "100%"),
                  selectInput("hub_trait", "Trait", choices = NULL, multiple = FALSE, width = "100%")
                ),
                # MM-GS tab settings
                conditionalPanel(
                  condition = "input.hub_choose === 'mm_gs'",
                  div(
                    class = "analysis-step",
                    div(class = "analysis-step-heading",
                        span(class = "analysis-step-number", "2"),
                        div(tags$h3("Gene selection thresholds"),
                            tags$p("Highlight genes meeting both |MM| and |GS| thresholds."))),
                    sliderInput(
                      "hub_MMcut",
                      label = tags$span("|MM| threshold \u2265 ",
                                        actionButton("kmecut", label = "", icon = icon("info"), class = "btn-info btn-xs")),
                      min = 0, max = 1, step = 0.01, value = 0.5, width = "100%"
                    ),
                    sliderInput(
                      "hub_GScut",
                      label = tags$span("|GS| threshold \u2265 ",
                                        actionButton("gscut", label = "", icon = icon("info"), class = "btn-info btn-xs")),
                      min = 0, max = 1, step = 0.01, value = 0.2, width = "100%"
                    )
                  )
                ),
                # Hub network tab settings
                conditionalPanel(
                  condition = "input.hub_choose === 'hub'",
                  div(
                    class = "analysis-step",
                    div(class = "analysis-step-heading",
                        span(class = "analysis-step-number", "2"),
                        div(tags$h3("Connectivity-based selection"),
                            tags$p("Top fraction of module genes by intramodular connectivity."))),
                    sliderInput("hub_top_cut", label = NULL, min = 1, max = 100, step = 0.5,
                                value = 10.0, post = "%", width = "100%")
                  ),
                  div(
                    class = "analysis-step",
                    div(class = "analysis-step-heading",
                        span(class = "analysis-step-number", "3"),
                        div(tags$h3("PPI settings"),
                            tags$p("STRING database, interaction confidence and PPI degree selection."))),
                    div(
                      id = "hub_db_type_ui",
                      selectInput("hub_string_version", "STRING database version:",
                                  choices = c("11.5", "12.0", "12.5"), selected = "12.5", width = "100%")
                    ),
                    selectInput(
                      "hub_ppi_level", "PPI network confidence level:",
                      choices = c("Medium (STRING score \u2265 400)" = "400",
                                  "High (STRING score \u2265 700)" = "700",
                                  "Highest (STRING score \u2265 900)" = "900"),
                      selected = "900", width = "100%"
                    ),
                    sliderInput("hub_ppi_degree_percent", "Top genes by PPI degree:",
                                min = 1, max = 100, value = 10, step = 0.5, post = "%", width = "100%")
                  ),
                  tags$p(class = "analysis-hint",
                         "After generating, the plots update as you change these settings.")
                ),
                uiOutput("hub_sidebar_summary"),
                shinyjs::hidden(div(
                  id = "hub_step6_ui", class = "analysis-next",
                  bs4Dash::actionButton("hub_step6", "STEP 6. Functional Enrichment Analysis",
                                        status = "info", icon = icon("arrow-right"),
                                        class = "analysis-button analysis-next-button")
                ))
            )
          ),
          # ---- right: results -------------------------------------------------------
          column(
            width = 8,
            div(
              id = "hub_choose_ui",
              tabsetPanel(
                id = "hub_choose",
                selected = "mm_gs",
                tabPanel(
                  title = "Module Membership vs Gene Significance",
                  value = "mm_gs",
                  div(
                    id = "hub_gsmm_run_ui", class = "analysis-empty-state",
                    icon("chart-line", class = "analysis-empty-icon"),
                    tags$h3("Module membership vs. gene significance"),
                    tags$p("Choose the module, trait and thresholds on the left, then generate the plot."),
                    bs4Dash::actionButton("hub_gsmm_run", "Generate MM\u2013GS Plot", status = "info",
                                          class = "analysis-button analysis-run analysis-cta", icon = icon("play"))
                  ),
                  div(style = "margin-top: 12px;", uiOutput("hub_gsmm_text")),
                  shinyjs::hidden(div(
                    id = "hub_gs2mm_plot_all_ui",
                    plot_export_box("gsmm", "hub_gs2mmplot", "Module membership vs. gene significance")
                  )),
                  shinyjs::hidden(div(
                    id = "hub_gs2mmdt_ui",
                    tags$h4(class = "analysis-table-title", "Selected genes"),
                    div(class = "analysis-plot-scroll", DTOutput("hub_kMEhub")),
                    div(style = "margin: 10px 0;", downloadButton("hub_download2", "Download Data"))
                  ))
                ),
                tabPanel(
                  title = "Hub Gene Networks",
                  value = "hub",
                  shinyjs::hidden(div(
                    id = "hub_network_choose_ui",
                    div(
                      style = "margin-top: 12px;",
                      prettyRadioButtons(
                        inputId = "hub_network_choose", label = NULL, inline = TRUE, status = "info", fill = TRUE,
                        choices = c("Connectivity vs MM" = "connect_mm",
                                    "WGCNA network" = "wgcna_network",
                                    "Connectivity vs PPI degree" = "connect_ppidegree"),
                        selected = "connect_mm"
                      )
                    )
                  )),
                  div(
                    id = "hub_run_ui", class = "analysis-empty-state",
                    icon("diagram-project", class = "analysis-empty-icon"),
                    tags$h3("Hub gene networks"),
                    tags$p("Set the connectivity and PPI criteria on the left, then generate the hub gene network."),
                    bs4Dash::actionButton("hub_run", "Generate Hub Gene Network", status = "info",
                                          class = "analysis-button analysis-run analysis-cta", icon = icon("play"))
                  ),
                  conditionalPanel(
                    condition = "input.hub_network_choose === 'connect_mm'",
                    shinyjs::hidden(div(
                      id = "hub_connect_mm_plot_all_ui",
                      plot_export_box("connect_mm", "hub_connect_mm_plot",
                                      "Intramodular connectivity vs. module membership")
                    )),
                    shinyjs::hidden(div(
                      id = "hub_connect_mm_dt_ui",
                      tags$h4(class = "analysis-table-title", "Gene details"),
                      div(class = "analysis-plot-scroll", DTOutput("hub_connect_mm_dt")),
                      div(style = "margin: 10px 0;", downloadButton("hub_download7", "Download Data"))
                    ))
                  ),
                  conditionalPanel(
                    condition = "input.hub_network_choose === 'wgcna_network'",
                    shinyjs::hidden(div(
                      id = "hub_wgcna_plot_ui",
                      plot_export_box(
                        "wgcna_net", "hub_wgcna_network_plot", "WGCNA network of module genes",
                        options = tagList(
                          sliderInput("hub_wgcna_tex_size", "Label size:", min = 1, max = 8, value = 4, step = 0.1),
                          sliderInput("hub_wgcna_hub_num", "Top hub genes to label:", min = 1, max = 50, value = 10, step = 1)
                        )
                      )
                    ))
                  ),
                  conditionalPanel(
                    condition = "input.hub_network_choose === 'connect_ppidegree'",
                    shinyjs::hidden(div(
                      id = "hub_connect_ppi_plot_all_ui",
                      plot_export_box(
                        "connect_ppi", "hub_connect_ppi_plot", "Intramodular connectivity vs. PPI degree",
                        options = sliderInput("hub_connect_ppi_text", "Label size:", min = 1, max = 10, value = 4, step = 1)
                      )
                    )),
                    shinyjs::hidden(div(
                      id = "hub_connect_ppi_dt_ui",
                      tags$h4(class = "analysis-table-title", "Connectivity and PPI degree"),
                      div(class = "analysis-plot-scroll", DTOutput("hub_connect_ppi_dt")),
                      div(style = "margin: 10px 0;", downloadButton("hub_download8", "Download Data"))
                    ))
                  )
                )
              )
            )
          )
        )
      )
    )
  )
)
