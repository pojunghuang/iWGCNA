# UI
bs4Dash::tabItem(
  tabName = "preprocessing",
  tags$head(tags$style(HTML(paste(
    readLines("www/analysis_style.txt", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
  )))),
  # Collapsible step cards (.analysis-collapsible): click/Enter/Space on the
  # heading toggles; the low-expression switch opens card 2 instead of toggling.
  tags$script(HTML("
    $(document).on('click keydown', '.analysis-collapse-toggle', function(e) {
      if (e.type === 'keydown' && e.key !== 'Enter' && e.key !== ' ') return;
      if ($(e.target).closest('.analysis-switch, .btn').length) return;
      e.preventDefault();
      var card = $(this).closest('.analysis-collapsible').toggleClass('is-open');
      $(this).attr('aria-expanded', card.hasClass('is-open'));
      if (card.hasClass('is-open')) $(window).trigger('resize');
    });
    $(document).on('change', '#low_expression_filter', function() {
      if (this.checked) {
        $('#pre_step2').addClass('is-open')
          .find('.analysis-collapse-toggle').attr('aria-expanded', true);
      }
    });
  ")),
  div(
    id = "iw-preprocessing", class = "analysis-page",
    div(class = "analysis-page-heading",
        tags$h2("2. Preprocessing"),
        tags$p("Prepare expression data for network analysis.")),
    fluidRow(
      bs4Dash::box(
        id = "data_preprocessing", width = 12, height = "auto",
        status = "info", solidHeader = TRUE, elevation = 1,
        title = "Preprocessing", collapsible = TRUE, maximizable = TRUE,
            fluidRow(
              column(
                width = 4,
                div(class = "analysis-settings",
                    div(class = "analysis-step analysis-collapsible is-open", id = "pre_step1",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "true", `aria-controls` = "pre_step1_body",
                            span(class = "analysis-step-number", "1"),
                            div(class = "analysis-heading-text",
                                tags$h3("Expression transformation"),
                                tags$p("Choose how to transform the uploaded expression values.")),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "pre_step1_body",
                            div(class = "analysis-choice-cards", uiOutput("method_ui")),
                            uiOutput("transformation_hint"))
                    ),
                    div(class = "analysis-step analysis-collapsible", id = "pre_step2",
                        div(class = "analysis-step-heading analysis-heading-with-switch analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "false", `aria-controls` = "pre_step2_body",
                            span(class = "analysis-step-number", "2"),
                            div(class = "analysis-heading-text",
                                tags$h3("Low-expression filtering"),
                                tags$p("Remove genes with low expression across samples.")),
                            span(class = "analysis-collapse-icon", icon("chevron-down")),
                            div(class = "analysis-switch",
                                shinyWidgets::switchInput(
                                  "low_expression_filter", label = NULL,
                                  value = FALSE, onLabel = "On", offLabel = "Off",
                                  onStatus = "info", offStatus = "default", size = "small"
                                ))),
                        div(class = "analysis-step-body", id = "pre_step2_body",
                        shinyjs::hidden(div(
                            id = "pre-low-controls",
                            class = "analysis-fields-stack",
                            fluidRow(
                              column(
                                width = 6, uiOutput("cutoff_ui")
                              ),
                              column(
                                width = 6,
                                numericInput(
                                  "sample_percentage", "Maximum low-expression samples (%)",
                                  value = 90, min = 0, max = 100, step = 1, width = "100%"
                                )
                              )
                            )
                        )),
                        uiOutput("low_filter_hint"))
                    ),
                    div(class = "analysis-step analysis-collapsible", id = "pre_step3",
                        div(class = "analysis-step-heading analysis-collapse-toggle",
                            role = "button", tabindex = "0", `aria-expanded` = "false", `aria-controls` = "pre_step3_body",
                            span(class = "analysis-step-number", "3"),
                            div(class = "analysis-heading-text",
                                tags$h3("Variable gene selection"),
                                tags$p("Rank genes by variability and choose how many to retain.")),
                            span(class = "analysis-collapse-icon", icon("chevron-down"))),
                        div(class = "analysis-step-body", id = "pre_step3_body",
                        shinyWidgets::pickerInput(
                          "cutMethod", "Ranking method",
                          choices = c("Median absolute deviation (MAD)" = "MAD",
                                      "Variance (VAR)" = "Var"),
                          selected = "MAD", width = "100%",
                          options = shinyWidgets::pickerOptions(style = "btn-outline-info")
                        ),
                        div(
                          class = "analysis-radio-list",
                          shinyWidgets::prettyRadioButtons(
                            "gene_selection", label = NULL,
                            choiceNames = list(
                              tags$span(tags$strong("Keep all available genes"),
                                        tags$small(textOutput("available_gene_count", inline = TRUE))),
                              tags$strong("Keep top N genes")
                            ),
                            choiceValues = c("all", "top"), selected = "top",
                            status = "info", shape = "round", fill = TRUE, width = "100%"
                          )
                        ),
                        conditionalPanel(
                          "input.gene_selection === 'top'",
                          div(class = "analysis-indented-input", numericInput(
                            "reserved_gene_num", "Number of genes to retain",
                            min = 1, max = 100000, value = 10000, step = 100,
                            width = "100%"
                          ))))
                    ),
                    bs4Dash::actionButton(
                      "pre_filter", "Apply Preprocessing", status = "info",
                      class = "analysis-button analysis-run", icon = icon("check")
                    ),
                    shinyjs::hidden(
                      div(
                        id = "step3_1_ui", class = "analysis-next",
                        bs4Dash::actionButton(
                          "step3_1", "STEP 3. Network Construction",
                          status = "info", icon = icon("arrow-right"), 
                          class = "analysis-button analysis-next-button"
                        )
                      )
                    )                
                )
              ),
              column(
                width = 8,
                div(class = "analysis-results",
                    fluidRow(infoBoxOutput("infobox1"), infoBoxOutput("infobox2"), infoBoxOutput("infobox3")),
                    uiOutput("pre_choose_ui"),
                    conditionalPanel(
                      "input.pre_choose === 'plot'",
                      plot_export_box("preplot", "pre_clustPlot1",
                                      "Sample clustering for outlier detection"),
                      shinyjs::hidden(div(
                        id = "pre_outlier_ui", class = "analysis-outlier-panel",
                        div(class = "analysis-outlier-head",
                            icon("scissors"),
                            tags$h3("Outlier sample removal"),
                            tags$span(class = "analysis-optional", "Optional")),
                        div(class = "analysis-outlier-row",
                            div(class = "analysis-outlier-select",
                                selectizeInput("outlier", "Samples to remove", choices = NULL,
                                               multiple = TRUE, width = "100%",
                                               options = list(plugins = list("remove_button")))),
                            bs4Dash::actionButton(
                              inputId = "remove", label = "Apply Removal", status = "danger",
                              icon = icon("trash"), class = "analysis-remove-button"
                            )),
                        tags$p(class = "analysis-hint",
                               "Selected samples are shown in red in the clustering tree above."),
                        uiOutput("outlier_status")
                      ))
                    ),
                    conditionalPanel(
                      "input.pre_choose === 'table'", DTOutput("pre_table"),
                      shinyjs::hidden(div(id = "predownload2_ui", downloadButton("predownload2", "Download Data")))
                    ),
                    shinyjs::hidden(
                      div(
                        id = "pre_summary_ui", class = "analysis-summary", style = "margin-top: 20px;",
                        tags$h3("Preprocessing summary"), uiOutput("preprocessing_summary")
                      )
                    )                
                )
              )
            )
      )
    )
  )
)
