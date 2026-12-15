# UI
tabItem(
  tabName = 'create',
  tags$head(tags$style(HTML(paste(
    readLines("www/analysis_style.txt", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
  )))),
  div(
    id = "iw-create", class = "analysis-page",
    div(class = "analysis-page-heading",
        tags$h2("3. Network Construction and Gene Module Detection"),
        tags$p("Evaluate soft-threshold power, then construct the network and detect gene modules.")),
    fluidRow(
      box(
        id = 'create_network',
        height = "auto",
        width = 12,
        elevation = 1,
        title = "Network Construction and Gene Module Detection",
        collapsible = TRUE,
        solidHeader = TRUE,
        maximizable = TRUE,
        status = "info",
        fluidRow(
          column(
            width = 4,
            div(class = "analysis-settings",
                tags$div(class = "analysis-phase-label", "Soft-threshold power evaluation"),
                    div(class = "analysis-step analysis-collapsible is-open", id = "cre_step1",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "cre_step1_body",
                            span(class = "analysis-step-number", "1"),
                            div(class = "analysis-heading-text",
                                tags$h3("Network type"),
                                tags$p("Choose how positive and negative correlations contribute to the network.", actionButton("network", label = "", icon = icon("info"), class = "btn-info btn-xs", `aria-label` = "Network type information"))),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "cre_step1_body",
                            div(
                              class = "analysis-choice-cards",
                              shinyWidgets::prettyRadioButtons(
                                inputId = "Networktype", label = NULL,
                                choiceNames = list(
                                  tags$span(tags$strong("Unsigned"), tags$small("Treat positive and negative correlations equally.")),
                                  tags$span(tags$strong("Signed"), tags$small("Emphasize positive correlations.")),
                                  tags$span(tags$strong("Signed hybrid"), tags$small("Set negative correlations to zero."))
                                ),
                                choiceValues = c("unsigned", "signed", "signed hybrid"),
                                selected = "signed", inline = FALSE, status = "info", shape = "round", fill = TRUE, width = "100%"
                              )
                            ))
                    ),
                    div(class = "analysis-step analysis-collapsible is-open", id = "cre_step2",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "cre_step2_body",
                            span(class = "analysis-step-number", "2"),
                            div(class = "analysis-heading-text",
                                tags$h3("R² cutoff"),
                                tags$p("Set the target scale-free topology fit for power evaluation.", actionButton("Cutoff", label = "", icon = icon("info"), class = "btn-info btn-xs", `aria-label` = "R squared cutoff information"))),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "cre_step2_body",
                            sliderInput(
                              inputId = "cutoff", label = NULL,
                              min = 0, max = 1, value = 0.9, step = 0.05, width = "100%"
                            ),
                            uiOutput("recommend"))
                    ),
                    bs4Dash::actionButton("cre_run", "Evaluate Soft-Threshold Power", status = "info",
                                          icon = icon("calculator"), class = "analysis-button analysis-run"),
                    shinyjs::hidden(div(
                      id = "cre_net_settings", class = "analysis-next",
                      tags$div(class = "analysis-phase-label", "Network construction"),
                    div(class = "analysis-step analysis-collapsible is-open", id = "cre_step3",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "cre_step3_body",
                            span(class = "analysis-step-number", "3"),
                            div(class = "analysis-heading-text",
                                tags$h3("Soft-threshold power (β)"),
                                tags$p("Use the recommended power or select a value based on the evaluation results.")),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "cre_step3_body",
                            uiOutput("powerselect_ui"), uiOutput("powerselect_hint"))
                    ),
                    div(class = "analysis-step analysis-collapsible is-open", id = "cre_step4",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "cre_step4_body",
                            span(class = "analysis-step-number", "4"),
                            div(class = "analysis-heading-text",
                                tags$h3("Minimum gene module size"),
                                tags$p("Set the minimum number of genes required to form a module.", actionButton("mms2", label = "", icon = icon("info"), class = "btn-info btn-xs", `aria-label` = "Minimum gene module size information"))),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "cre_step4_body",
                            sliderInput(
                              inputId = "minMsize", label = NULL,
                              min = 0, max = 200, value = 30, width = "100%"
                            ))
                    ),
                    div(class = "analysis-step analysis-collapsible is-open", id = "cre_step5",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "cre_step5_body",
                            span(class = "analysis-step-number", "5"),
                            div(class = "analysis-heading-text",
                                tags$h3("Gene module merge cut height"),
                                tags$p("Set the threshold for merging modules with similar expression profiles.", actionButton("mch2", label = "", icon = icon("info"), class = "btn-info btn-xs", `aria-label` = "Merge cut height information"))),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "cre_step5_body",
                            sliderInput(
                              inputId = "mch", label = NULL,
                              min = 0, max = 1, value = 0.25, width = "100%"
                            ))
                    ),
                      bs4Dash::actionButton(
                        "cre_run2", "Construct Network", status = "info", icon = icon("project-diagram"),
                        class = "analysis-button analysis-run"
                      )
                    )),
                    shinyjs::hidden(div(
                      id = "step4_ui", class = "analysis-next",
                      bs4Dash::actionButton("step4", "STEP 4. Gene Module-Trait Association",
                                            status = "info", icon = icon("arrow-right"),
                                            class = "analysis-button analysis-next-button")
                    )),
                    shinyjs::hidden(div(
                      id = "step6_ui", class = "analysis-next",
                      bs4Dash::actionButton("step6", "STEP 6. Functional Enrichment Analysis",
                                            status = "info", icon = icon("arrow-right"),
                                            class = "analysis-button analysis-next-button")
                    ))
            )
          ),
          column(
            width = 8,
            div(class = "analysis-results",
                div(id = "cre_empty_ui", class = "analysis-empty-state",
                    div(class = "analysis-empty-icon", icon("chart-line")),
                    tags$h3("No results yet"),
                    tags$p("Choose the network type and R² cutoff, then click Evaluate Soft-Threshold Power.")),
                conditionalPanel(
                  condition = "input.cre_run > 0",
                  prettyRadioButtons(
                    inputId = "cre_view", label = NULL, inline = TRUE, status = "info", fill = TRUE,
                    choices = c("Soft-threshold plot" = "sft", "Soft-threshold table" = "sft_table"),
                    selected = "sft"
                  ),
                  conditionalPanel(
                    condition = "input.cre_view === 'sft'",
                    plot_export_box("sft", "cre_sftplot", "Soft-threshold power selection")
                  ),
                  conditionalPanel(
                    condition = "input.cre_view === 'sft_table'",
                    reactableOutput("cre_sfttab"),
                    shinyjs::hidden(div(id = "cre_download_2", downloadButton("credownload2", "Download Data")))
                  ),
                  conditionalPanel(
                    condition = "input.cre_view === 'dendro'",
                    plot_export_box("dendro", "cre_clustPlot", "Gene clustering dendrogram and module colors")
                  ),
                  conditionalPanel(
                    condition = "input.cre_view === 'tom'",
                    plot_export_box(
                      "tom", "cre_TOMPlot", "TOM heatmap of co-expression gene modules",
                      options = sliderInput("cre_tom_num", "Genes sampled:", min = 100, max = 10000, value = 600, step = 50)
                    )
                  ),
                  conditionalPanel(
                    condition = "input.cre_view === 'barplot'",
                    plot_export_box("modbar", "cre_module_barplot", "Number of genes per module"),
                    bs4Dash::box(
                      title = "Genes in each module", width = 12, status = "info",
                      solidHeader = FALSE, collapsible = FALSE, elevation = 1,
                      tags$p(class = "analysis-hint cre-gene-intro",
                             "Click a module to list its genes, or search all modules for genes. ",
                             "Genes are ranked within each module by intramodular connectivity (kWithin)."),
                      uiOutput("cre_module_chips"),
                      textInput("cre_gene_search", NULL, width = "100%",
                                placeholder = "Search genes: one name (partial match) or several, separated by commas or spaces"),
                      uiOutput("cre_gene_note"),
                      reactableOutput("module_gene"),
                      shinyjs::hidden(div(
                        id = "cre_download_7", class = "cre-gene-downloads",
                        downloadButton("credownload7_shown", "Download shown genes"),
                        downloadButton("credownload7", "Download all genes")
                      ))
                    )
                  )
                ),
                shinyjs::hidden(div(
                  id = "cre_power_summary_ui", class = "analysis-summary",
                  tags$h3("Soft-threshold evaluation summary"), uiOutput("cre_power_summary")
                )),
                shinyjs::hidden(div(
                  id = "cre_network_summary_ui", class = "analysis-summary",
                  tags$h3("Network construction summary"), uiOutput("cre_network_summary")
                ))
            )
          )
        )
      )
    )
  )
)
