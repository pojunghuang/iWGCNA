# UI
tabItem(
  tabName = "interested",
  tags$head(tags$style(HTML(paste(
    readLines("www/analysis_style.txt", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
  )))),
  div(
    id = "iw-interested", class = "analysis-page",
    div(
      class = "analysis-page-heading",
      tags$h2("4. Module-Trait Association"),
      tags$p("Load trait data, match samples, and explore associations with gene co-expression modules.")
    ),
    box(
      id = "trait_upload", height = "auto", width = 12,
      elevation = 1, maximizable = TRUE, title = "Module-Trait Association",
      collapsible = FALSE, solidHeader = TRUE, status = "info",
      tabsetPanel(
        id = "inter_tabs",
        tabPanel(
          title = "4a. Inspect Trait/Phenotype Data",
          value = "inter_module_trait_tab", icon = icon("upload"),
          fluidRow(
            column(
              width = 4,
              div(
                class = "analysis-settings",
                div(
                  class = "analysis-step",
                  div(
                    class = "analysis-step-heading",
                    span(class = "analysis-step-number", "1"),
                    div(
                      tags$h3("Upload trait data"),
                      tags$p("Load the traits or phenotypes associated with your expression samples.")
                    )
                  ),
                  uiOutput("inter_upload_ui"),
                  tags$p(
                    class = "analysis-hint",
                    "The first column must contain sample names matching the expression matrix. Subsequent columns contain traits. Accepted formats: .txt, .tsv and .csv; maximum file size: 50 MB."
                  ),
                  tags$p(
                    class = "analysis-hint",
                    "For a two-column file, the trait is converted into a 0/1 column for each category. For multiple trait columns, supply numeric values or encode categories as 0/1 columns."
                  )
                ),
                shinyjs::hidden(div(
                  id = "inter_upload_btn_ui",
                  bs4Dash::actionButton(
                    "inter_data_upload", "Load Trait Data", status = "info",
                    icon = icon("upload"), class = "analysis-button analysis-run"
                  )
                )),
                div(
                  id = "inter_demo_ui", class = "analysis-step analysis-next",
                  div(
                    class = "analysis-step-heading",
                    span(class = "analysis-step-number", icon("flask"), `aria-hidden` = "true"),
                    div(
                      tags$h3("Try demo traits"),
                      tags$p("Use the trait dataset for the GSE15459 expression demo.")
                    )
                  ),
                  shinyWidgets::awesomeCheckbox(
                    inputId = "inter_demo", label = "Use demo traits",
                    value = FALSE, status = "info"
                  ),
                  tags$p(class = "analysis-hint", "Use with the matching expression demo and its retained samples."),
                  div(
                    class = "analysis-next",
                    downloadButton("inter_download_demo", "Download demo traits", class = "analysis-button")
                  )
                ),
                shinyjs::hidden(div(
                  id = "step4b_ui", class = "analysis-next",
                  bs4Dash::actionButton(
                    "step4b", "STEP 4b. Association Heatmap", status = "info",
                    icon = icon("arrow-right"), class = "analysis-button analysis-next-button"
                  )
                ))
              )
            ),
            column(
              width = 8,
              div(
                class = "analysis-results",
                tags$h3(tags$strong("Trait data preview")),
                tags$p(class = "analysis-hint", "Loaded traits are arranged in the same sample order as the expression data used for network construction."),
                div(class = "analysis-plot-scroll", DTOutput("inter_upload_check")),
                shinyjs::hidden(div(
                  id = "inter_download4_ui", class = "analysis-next",
                  downloadButton("inter_download4", "Download Processed Traits")
                )),
                shinyjs::hidden(div(
                  id = "inter_trait_summary_ui", class = "analysis-summary",
                  tags$h3("Trait data summary"), uiOutput("inter_trait_summary")
                ))
              )
            )
          )
        ),
        tabPanel(
          title = "4b. Association Heatmap",
          value = "inter_association_tab", icon = icon("code-merge"),
          fluidRow(
            column(
              width = 12,
              div(
                class = "analysis-step",
                tags$h3("Explore association results"),
                tags$p(
                  class = "analysis-hint",
                  "Switch between the module-trait heatmap and gene-level module membership details."
                ),
                div(
                  style = "margin-top: 16px;",
                  prettyRadioButtons(
                    inputId = "inter_choose", label = NULL,
                    inline = TRUE, status = "info", shape = "round", fill = TRUE,
                    choices = c(
                      "Association Heatmap" = "plot", "Module Details" = "table"
                    ),
                    selected = "plot", width = "100%"
                  )
                )
              ),
              div(
                class = "analysis-results",
                conditionalPanel(
                  condition = "input.inter_choose === 'plot'",
                  plot_export_box(
                    "mtplot", "inter_mtplot", "Module-trait correlation heatmap",
                    options = tagList(
                      selectInput("mtplot_label", "Cell labels:",
                                  choices = c("r + significance stars" = "stars",
                                              "r + p-value" = "rp",
                                              "r only" = "r",
                                              "None" = "none"),
                                  selected = "rp"),
                      checkboxInput("mtplot_cluster", "Cluster modules and traits", value = TRUE)
                    )
                  )
                ),
                conditionalPanel(
                  condition = "input.inter_choose === 'table'",
                  bs4Dash::box(
                    title = "Genes in each module", width = 12, status = "info",
                    solidHeader = FALSE, collapsible = FALSE, elevation = 1,
                    tags$p(class = "analysis-hint cre-gene-intro",
                           "Click a module to list its genes, or search all modules for genes. ",
                           "Genes are ranked within each module by module membership (kME)."),
                    uiOutput("inter_module_chips"),
                    textInput("inter_gene_search", NULL, width = "100%",
                              placeholder = "Search genes: one name (partial match) or several, separated by commas or spaces"),
                    uiOutput("inter_gene_note"),
                    reactableOutput("KME"),
                    div(class = "cre-gene-downloads",
                        downloadButton("inter_download_shown", "Download shown genes"),
                        downloadButton("inter_download2", "Download kME of all genes"))
                  )
                ),
                shinyjs::hidden(div(
                  id = "inter_association_summary_ui", class = "analysis-summary",
                  tags$h3("Module-trait association summary"), uiOutput("inter_association_summary")
                )),
                shinyjs::hidden(div(
                  id = "inter_step5_ui", class = "analysis-next",
                  bs4Dash::actionButton(
                    "inter_step5", "STEP 5. Hub Gene Identification", status = "info",
                    icon = icon("arrow-right"), class = "analysis-button analysis-next-button"
                  )
                )),
                shinyjs::hidden(div(
                  id = "inter_step6_ui", class = "analysis-next",
                  bs4Dash::actionButton(
                    "inter_step6", "STEP 6. Functional Enrichment Analysis", status = "info",
                    icon = icon("arrow-right"), class = "analysis-button analysis-next-button"
                  )
                ))
              )
            )
          )
        )
      )
    )
  )
)
