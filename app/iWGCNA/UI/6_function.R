# UI: Step 6. Same layout as pages 2-3: collapsible settings cards on the left,
# results (one radio of views) and the run summary on the right.
func_card <- function(num, id, title, hint, ..., open = TRUE) {
  div(class = paste("analysis-step analysis-collapsible", if (open) "is-open"), id = id,
      div(class = "analysis-step-heading analysis-collapse-toggle",
          role = "button", tabindex = "0", `aria-expanded` = tolower(open),
          `aria-controls` = paste0(id, "_body"),
          span(class = "analysis-step-number", num),
          div(class = "analysis-heading-text", tags$h3(title), tags$p(hint)),
          span(class = "analysis-collapse-icon", icon("chevron-down"))),
      div(class = "analysis-step-body", id = paste0(id, "_body"), ...))
}

tabItem(
  tabName = "function",
  div(
    id = "iw-function", class = "analysis-page",
    div(class = "analysis-page-heading",
        tags$h2("6. Functional Enrichment Analysis"),
        tags$p("Explore the biological functions and pathways of selected modules.")),
    fluidRow(
      box(
        id = "functional_analysis", height = "auto", width = 12,
        elevation = 1, title = "Functional Enrichment Analysis",
        collapsible = TRUE, solidHeader = TRUE, maximizable = TRUE,
        status = "info",
        fluidRow(
          column(
            width = 4,
            div(class = "analysis-settings",
                func_card(
                  "1", "func_step1", "Modules", "Choose the modules to analyze.",
                  selectizeInput("func_module_select", NULL,
                                 choices = NULL, multiple = TRUE, width = "100%",
                                 options = list(plugins = list("remove_button"))),
                  tags$p(class = "analysis-hint",
                         "Select one or more modules, or All to include every module except grey.")
                ),
                func_card(
                  "2", "func_step2", "Gene Ontology (GO)", "Choose a GO category, or None to skip GO.",
                  pickerInput(
                    inputId = "func_go_category", label = "GO category",
                    choices = c("None" = "", "Biological Process" = "BP",
                                "Molecular Function" = "MF", "Cellular Component" = "CC",
                                "All (BP, MF, CC)" = "all"),
                    selected = "BP", multiple = FALSE, width = "100%",
                    options = pickerOptions(style = "btn-outline-info")
                  ),
                  shinyjs::hidden(div(
                    id = "func_go_setting_ui", class = "analysis-fields-row",
                    numericInput("func_go_padj", "Adj. P cutoff",
                                 value = 0.05, min = 0, max = 1, step = 0.01, width = "100%"),
                    numericInput("func_go_topn", "Top terms",
                                 value = 10, min = 1, step = 1, width = "100%")
                  ))
                ),
                func_card(
                  "3", "func_step3", "KEGG pathways", "Optionally add KEGG pathway enrichment.",
                  div(id = "func_kegg_ui",
                      prettyCheckbox("func_kegg", "Run KEGG pathway analysis",
                                     value = FALSE, status = "info", shape = "curve", outline = TRUE)),
                  shinyjs::hidden(div(
                    id = "func_kegg_setting_ui", class = "analysis-fields-row",
                    numericInput("func_kegg_padj", "Adj. P cutoff",
                                 value = 0.05, min = 0, max = 1, step = 0.01, width = "100%"),
                    numericInput("func_kegg_topn", "Top pathways",
                                 value = 20, min = 1, step = 1, width = "100%")
                  ))
                ),
                func_card(
                  "4", "func_step4", "More options", "STRING version, background genes and heatmap gene labels.",
                  open = FALSE,
                  div(id = "func_db_type_ui",
                      selectInput("func_string_version", "STRING database version",
                                  choices = c("11.5", "12.0", "12.5"),
                                  selected = "12.5", multiple = FALSE, width = "100%")),
                  radioButtons(
                    "func_bg_type", "Background genes",
                    choices = c("Whole genome (STRING default)" = "genome",
                                "All analysed genes" = "analysed",
                                "Upload a gene list" = "upload"),
                    selected = "genome", width = "100%"
                  ),
                  conditionalPanel(
                    "input.func_bg_type === 'upload'",
                    fileInput("func_bg_file", NULL, accept = c(".txt", ".csv", ".tsv"),
                              placeholder = "One gene symbol per line", width = "100%"),
                    uiOutput("func_bg_upload_status")
                  ),
                  tags$p(class = "analysis-hint",
                         "Enrichment compares each module with this background. All analysed genes restricts it to the genes in your network."),
                  selectizeInput("func_genelist", "Genes to label on the heatmap", choices = NULL,
                                 selected = NULL, multiple = TRUE, width = "100%",
                                 options = list(plugins = list("remove_button"))),
                  tags$p(class = "analysis-hint",
                         "Labels only change the heatmap; enrichment always uses every gene in the selected modules.")
                ),
                bs4Dash::actionButton("func_update", "Run Enrichment Analysis",
                                      icon = icon("play"), status = "info",
                                      class = "analysis-button analysis-run")
            )
          ),
          column(
            width = 8,
            div(class = "analysis-results",
                div(id = "func_empty_ui", class = "analysis-empty-state",
                    div(class = "analysis-empty-icon", icon("map")),
                    tags$h3("No results yet"),
                    tags$p("Choose modules and databases, then click Run Enrichment Analysis.")),
                conditionalPanel(
                  condition = "input.func_update > 0",
                  shinyjs::hidden(div(
                    id = "func_view_ui",
                    prettyRadioButtons(
                      inputId = "func_view", label = NULL, inline = TRUE, status = "info", fill = TRUE,
                      choices = c("Heatmap with enrichment terms" = "heatmap",
                                  "Enrichment bar plot" = "bar_plot"),
                      selected = "heatmap"
                    )
                  )),
                  conditionalPanel(
                    condition = "input.func_view === 'heatmap'",
                    plot_export_box(
                      "func_heatmap", "func_heatmap", "Module expression heatmap with enrichment terms",
                      options = tagList(
                        sliderInput("func_heatmap_anno_size", "Term text size:", min = 1, max = 20, value = 12, step = 1),
                        radioButtons("func_heatmap_box_style", "Term box style:",
                                     choices = c("Link" = "link", "Block" = "block"),
                                     selected = "block", inline = TRUE),
                        div(id = "func_heatmap_show_mode_ui",
                            radioButtons(
                              "func_heatmap_show_mode", "GO and KEGG terms:",
                              choices = c("Together" = "together", "Separate" = "separate"),
                              selected = "separate", inline = TRUE
                            )),
                        awesomeCheckbox("func_heatmap_module_color", "Use black term text", value = FALSE),
                        awesomeCheckbox("func_heatmap_sample_anno", "Show sample color bar and legend", value = FALSE)
                      )
                    )
                  ),
                  conditionalPanel(
                    condition = "input.func_view === 'bar_plot'",
                    plot_export_box(
                      "func_bar", "func_bar_plot", "Enrichment bar plot",
                      options = tagList(
                        radioButtons("func_bar_metric", "Bar length:",
                                     choices = c("-log10(adjusted P)" = "padj", "Gene ratio (%)" = "ratio"),
                                     selected = "padj", inline = TRUE),
                        sliderInput("func_bar_text_size", "Text size:", min = 7, max = 16, value = 11, step = 1),
                        numericInput("func_bar_ncol", "Modules per row:", value = 1, min = 1, max = 4, step = 1)
                      )
                    ),
                    div(
                      class = "analysis-table-download",
                      downloadButton("func_detail_download", "Download enrichment table"),
                      tags$p(class = "analysis-summary-note",
                             "CSV of every term that passed the adjusted P-value cutoff, with term ID, P-values ",
                             "and the module genes in each term. Shown_in_plot marks the terms drawn above.")
                    )
                  )
                ),
                uiOutput("func_summary")
            )
          )
        )
      )
    )
  )
)
