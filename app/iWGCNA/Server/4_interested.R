# Server

inter_trait_summary_saved <- reactiveVal(NULL)
inter_association_summary_saved <- reactiveVal(NULL)
inter_trait_source <- reactiveVal(NULL)
output$inter_trait_summary <- renderUI({ inter_trait_summary_saved() })
output$inter_association_summary <- renderUI({ inter_association_summary_saved() })

inter_invalidate_association <- function() {
  inter_association_summary_saved(NULL)
  shinyjs::hide("inter_association_summary_ui")
  shinyjs::hide("inter_step5_ui")
  shinyjs::hide("inter_step6_ui")
  shiny::hideTab(inputId = "inter_tabs", target = "inter_association_tab")
}

inter_reset_loaded_traits <- function() {
  inter_invalidate_association()
  inter_trait_summary_saved(NULL)
  inter_trait_source(NULL)
  phen(NULL)
  exp.ds$phen <- NULL
  exp.ds$show_trait_df <- FALSE
  shinyjs::hide("step4b_ui")
  shinyjs::hide("inter_trait_summary_ui")
  shinyjs::hide("inter_download4_ui")
}

inter_save_trait_summary <- function(source, name, path) {
  inter_trait_source(list(source = source, name = name, path = path))
  inter_trait_summary_saved(tagList(
    tags$p(tags$strong("Data source: "), source),
    tags$p(tags$strong("Trait file: "), name),
    tags$p(tags$strong("Matched samples: "), nrow(exp.ds$phen)),
    tags$p(tags$strong("Trait columns after processing: "), ncol(exp.ds$phen)),
    tags$p(class = "analysis-summary-note", "Loaded traits are aligned to the samples retained for network construction.")
  ))
  shinyjs::show("inter_trait_summary_ui")
}

# server
shiny::hideTab(inputId = "inter_tabs", target = "inter_association_tab")

##################################################################
# step 4a : upload trait ####
phen <- reactiveVal(NULL)

processTraitData <- function() {
  req(phen(), exp.ds$table2)
  x <- phen()
  if (ncol(x) < 2L || nrow(x) == 0L) {
    stop("Trait data must contain sample names and at least one trait column.")
  }
  sample_ids <- as.character(x[[1]])
  # Preserve the original two-column categorical encoding.
  if (ncol(x) == 2L) {
    categories <- unique(x[[2]])
    if (anyNA(categories)) stop("The categorical trait column contains missing values.")
    processed <- as.data.frame(
      lapply(categories, function(category) as.integer(x[[2]] == category)),
      check.names = FALSE
    )
    colnames(processed) <- as.character(categories)
    rownames(processed) <- sample_ids
  } else {
    processed <- x[, -1, drop = FALSE]
    rownames(processed) <- sample_ids
  }
  sample_order <- match(rownames(exp.ds$table2), rownames(processed))
  if (anyNA(sample_order)) {
    stop("Some expression samples are missing from the trait file. Check the sample names.")
  }
  exp.ds$phen <- processed[sample_order, , drop = FALSE]
}

output$inter_upload_ui <- renderUI({
  fileInput(
    "trait_file",
    buttonLabel = tags$i(class = "fa-solid fa-upload", style = "font-size: 12px"),
    label = "Trait/phenotype file", width = "100%",
    placeholder = "No file selected",
    accept = c(".txt",".tsv", ".csv")
  )
})

# Demo run: tick "Use demo traits" automatically on entering 4a (once per network).
inter_demo_autoticked <- reactiveVal(FALSE)
observeEvent(exp.ds$net, inter_demo_autoticked(FALSE), ignoreNULL = FALSE)
observeEvent(input$steps, {
  if (identical(input$steps, "interested") && isTRUE(input$demo_on) &&
      !is.null(exp.ds$net) && is.null(inter_trait_source()) &&
      !isTRUE(input$inter_demo) && !inter_demo_autoticked()) {
    inter_demo_autoticked(TRUE)
    updateAwesomeCheckbox(session, "inter_demo", value = TRUE)
  }
})

observeEvent(input$inter_demo, {
  if (input$inter_demo) {
    shinyjs::hide("inter_upload_btn_ui")
    
    if(is.null(exp.ds$net)){
      shinyalert("Error", "Please preprocess the gene module detection", type = "warning")
      updateAwesomeCheckbox(session, "inter_demo", value = FALSE)
      updateTabItems(session, "steps", "create")
      return()
    }
    
    inter_reset_loaded_traits()
    output$inter_upload_ui <- renderUI({
      fileInput(
        "trait_file",
        buttonLabel = tags$i(class = "fa-solid fa-upload", style = "font-size: 12px"),
        label = "Trait/phenotype file", width = "100%",
        placeholder = "No file selected",
        accept = c(".txt",".tsv", ".csv")
      )
    })
    
    loaded <- tryCatch({
      df <- read.csv("Demo/GSE15459_trait.csv", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
      phen(df)
      processTraitData()
      TRUE
    }, error = function(e) {
      inter_reset_loaded_traits()
      shinyalert("Unable to load demo traits", conditionMessage(e), type = "error")
      FALSE
    })
    if (!loaded) return()
    inter_save_trait_summary("Demo", "GSE15459_trait.csv", "Demo/GSE15459_trait.csv")
    shinyjs::show("inter_download4_ui")
    
    shinyalert("Success", "Demo trait file has been successfully loaded.", type = "success")
    shinyjs::show("step4b_ui")
    exp.ds$show_trait_df <- TRUE
    
  }else if (!input$inter_demo){
    source <- inter_trait_source()
    if (!is.null(source) && identical(source$source, "Demo")) {
      inter_reset_loaded_traits()
    }
    if (is.null(inter_trait_source())) shinyjs::hide("step4b_ui")
    if (!is.null(input$trait_file)) shinyjs::show("inter_upload_btn_ui")
  }
})


observeEvent(input$trait_file, {
  if (!is.null(input$trait_file)) {
    inter_reset_loaded_traits()
    updateAwesomeCheckbox(session, "inter_demo", value = FALSE)
    shinyjs::show("inter_upload_btn_ui")
  }
})

observeEvent(input$inter_data_upload, {
  if(is.null(exp.ds$net)){
    shinyalert("Error", "Please preprocess the gene module detection", type = "warning")
    updateTabItems(session, "steps", "create")
    return()
  }
  if (is.null(input$trait_file)) {
    shinyalert("Error", "No file selected", type = "error")
    return()
  }
  
  ext <- tolower(tools::file_ext(input$trait_file$name))
  if (ext != "txt" && ext != "tsv" && ext != "csv") {
    shinyalert("Error", "Please upload a .txt, .tsv or .csv file.", type = "error")
    return()
  }
  
  updateAwesomeCheckbox(session = session, inputId = "inter_demo", value = FALSE)
  
  inter_reset_loaded_traits()
  file_path <- input$trait_file$datapath
  loaded <- tryCatch({
    if (ext %in% c("txt", "tsv")) {
      df <- read.delim(file = file_path, sep = "\t", header = TRUE,
                       stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      df <- read.csv(file_path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }
    phen(df)
    processTraitData()
    TRUE
  }, error = function(e) {
    inter_reset_loaded_traits()
    shinyalert("Unable to load trait data", conditionMessage(e), type = "error")
    FALSE
  })
  if (!loaded) return()
  inter_save_trait_summary("Uploaded file", input$trait_file$name, file_path)
  shinyalert("Success", paste(input$trait_file$name, "has been successfully loaded."), type = "success")
  shinyjs::show("inter_download4_ui")
  
  shinyjs::show("step4b_ui")
  exp.ds$show_trait_df <- TRUE
})


output$inter_upload_check <- renderDT({
  req(exp.ds$phen, exp.ds$show_trait_df)
  datatable(
    exp.ds$phen, selection = "none",
    options = list(
      dom = 'lfrtip', paging = TRUE, ordering = FALSE,
      scrollY = "360px", scrollCollapse = TRUE, scrollX = TRUE
    )
  )
})

##################################################################
# 4b correlations
observeEvent(input$step4b, {
  if (is.null(exp.ds$phen)) {
    shinyalert("Error", "Please upload a trait file", type = "error")
    return()
  }
  
  if (is.null(exp.ds$net) || is.null(exp.ds$MEs_col) || is.null(inter_trait_source())) {
    shinyalert("Error", "Please complete network construction and load a trait file first.", type = "warning")
    return()
  }
  if (!all(vapply(exp.ds$phen, is.numeric, logical(1)))) {
    shinyalert("Error", "For multiple traits, provide numeric columns or encode categories as 0/1 columns.", type = "error")
    return()
  }
  if (!identical(rownames(exp.ds$phen), rownames(exp.ds$MEs_col))) {
    shinyalert("Error", "Expression samples have changed. Please reload the trait data before calculating associations.", type = "warning")
    return()
  }
  trait_source_used <- inter_trait_source()
  traits_used <- exp.ds$phen
  inter_invalidate_association()
  showModal(modalDialog(
    title = "Module–trait association", easyClose = FALSE, footer = NULL,
    div(id = "inter_step1", tags$p("Correlating module eigengenes with traits…")),
    div(id = "inter_step2", shinyjs::hidden(tags$p("Drawing the heatmap…")))
  ))
  on.exit(removeModal(), add = TRUE)
  tryCatch({
    shinyjs::show("inter_cor_ui")
    
    # DEBUG
    print(head(exp.ds$phen))
    
    # Save the exact source used for this run, including the matching demo.
    file.copy(trait_source_used$path,
              file.path(data_folder$folder_path, trait_source_used$name))
    
    MEs_order <- WGCNA::orderMEs(exp.ds$MEs_col)
    moduleTraitCor <- cor(MEs_order, exp.ds$phen, use = "p")
    moduleTraitPvalue <- WGCNA::corPvalueStudent(moduleTraitCor, exp.ds$nSamples)
    
    textMatrix <-  paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "");
    
    stars <- matrix(
      "", nrow = nrow(moduleTraitPvalue),
      ncol = ncol(moduleTraitPvalue)
    )
    stars[!is.na(moduleTraitPvalue) & moduleTraitPvalue < 0.05] <- "*"
    stars[!is.na(moduleTraitPvalue) & moduleTraitPvalue < 0.01] <- "**"
    stars[!is.na(moduleTraitPvalue) & moduleTraitPvalue < 0.001] <- "***"
    
    textMatrix <- matrix(
      paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", stars),
      nrow = nrow(moduleTraitCor),
      ncol = ncol(moduleTraitCor),
      dimnames = dimnames(moduleTraitCor)
    )
    
    exp.ds$moduleTraitCor <- moduleTraitCor
    exp.ds$moduleTraitPvalue <- moduleTraitPvalue
    exp.ds$textMatrix <- textMatrix
    
    if (is.null(exp.ds$KME)) {
      print("calculate KME")
      exp.ds$KME <- WGCNA::signedKME(exp.ds$table2, exp.ds$MEs_col, outputColumnName="")
    }
    
    exp.ds$mod_color = gsub(pattern = "^..", replacement = "", rownames(exp.ds$moduleTraitCor))
    exp.ds$mod_color_anno = setNames(exp.ds$mod_color, exp.ds$mod_color)
    exp.ds$Left_anno = rowAnnotation(
      Module = exp.ds$mod_color,
      col = list(Module = exp.ds$mod_color_anno),
      show_legend = FALSE,
      show_annotation_name = FALSE
    )
    
    # 修改 moduleTraitCor 的行名
    rownames(exp.ds$moduleTraitCor) <- exp.ds$mod_color
    
    # 修改 moduleTraitPvalue 的行名
    rownames(exp.ds$moduleTraitPvalue) <- exp.ds$mod_color
    
    # 修改 textMatrix 的行名
    rownames(exp.ds$textMatrix) <- exp.ds$mod_color
    
    file3_path <- file.path(data_folder$folder_path, "trait_textMatrix.rds")
    saveRDS(exp.ds$textMatrix, file3_path)
    
    print("check mod_color:")
    print(head(exp.ds$mod_color))
    
    print("check Module")
    print(head(exp.ds$mod_color_anno))
    
    print("moduleTraitCor:")
    print(exp.ds$moduleTraitCor)
    
    print("moduleTraitPvalue:")
    print(exp.ds$moduleTraitPvalue)
    
    shinyjs::show("inter_step2")
    inter_association_summary_saved(tagList(
      tags$p(tags$strong("Trait file: "), trait_source_used$name),
      tags$p(tags$strong("Samples: "), nrow(traits_used)),
      tags$p(tags$strong("Traits tested: "), ncol(traits_used)),
      # tags$p(tags$strong("Module rows tested: "), nrow(moduleTraitCor)),
      tags$p(tags$strong("Modules excluding grey: "),
             length(setdiff(exp.ds$mod_color, "grey"))),
      tags$p(tags$strong("Correlation method: "), "Pearson; pairwise complete observations"),
      tags$p(tags$strong("Cell labels: "), "Correlation coefficient (p-value), with significance stars"),
      tags$p(class = "analysis-summary-note",
             "Summary of this completed analysis. Module rows tested include grey when present; p-values are unadjusted.")
    ))
    shinyjs::show("inter_association_summary_ui")
    shiny::showTab(inputId = "inter_tabs", target = "inter_association_tab")
    updateTabsetPanel(session = session, inputId = "inter_tabs", selected = "inter_association_tab")
    shinyjs::show("inter_step5_ui")
    shinyjs::show("inter_step6_ui")
  }, error = function(e) {
    inter_invalidate_association()
    shinyalert("Association analysis failed", conditionMessage(e), type = "error")
  })
})

##############################
# 4b Eigengene ####
observeEvent(input$inter_step5,{
  updateTabItems(session, "steps", "hub")
  print("Step 5 button clicked, proceed to 5_Hub Gene Identification.")
})
observeEvent(input$inter_step6,{
  updateTabItems(session, "steps", "function")
  print("Step 6 button clicked, proceed to 6_Functional Enrichment Analysis.")
})
##############################
# download ####
output$inter_download_demo <- downloadHandler(
  filename = function() {
    paste("Demo_GSE15459_trait.csv")
  },
  content = function(file) {
    file.copy("Demo/GSE15459_trait.csv", file)
  }
)

observe({
  req(exp.ds$phen, exp.ds$show_trait_df)
  
  output$inter_download4 <- downloadHandler(
    filename = function() {
      "04_trait.tsv"
    },
    content = function(file) {
      df<- exp.ds$phen
      df$SampleName <- rownames(df)
      df <- df %>%
        dplyr::select(SampleName, everything())
      readr::write_tsv(x = df, file = file)
    }
  )
})

observeEvent(exp.ds$phen, {
  output$inter_download2 <- downloadHandler(
    filename = function() {
      paste("04_kMETable.csv")
    },
    content = function(file) {
      df<- round(exp.ds$KME, digits = 2)
      colnames(df)[1] <- "Gene_ID"
      write.table(x = df, file = file, sep = ",", quote = FALSE, row.names = TRUE)
    }
  )
})
###################################################################

##################################################################
## figure (toolbar export via Server/plot_export.R)
# Suggested height: enough room per module row for the chosen cell labels.
observeEvent(list(exp.ds$moduleTraitCor, input$mtplot_label), {
  req(exp.ds$moduleTraitCor)
  n <- nrow(exp.ds$moduleTraitCor)
  per_row <- switch(if (is.null(input$mtplot_label)) "rp" else input$mtplot_label,
                    rp = 0.34, none = 0.16, 0.2)
  h_in <- min(40, max(5, round(2.8 + n * per_row, 1)))
  f <- if (identical(input$mtplot_unit, "cm")) 2.54 else 1
  updateNumericInput(session, "mtplot_height", value = round(h_in * f, 1))
}, ignoreInit = FALSE)

plot_export_register(
  input, output, session, "mtplot", "inter_mtplot",
  draw = function(o) {
    req(exp.ds$moduleTraitCor, exp.ds$moduleTraitPvalue)
    mat  <- exp.ds$moduleTraitCor
    pval <- exp.ds$moduleTraitPvalue
    mode <- if (is.null(input$mtplot_label)) "rp" else input$mtplot_label
    clus <- !isFALSE(input$mtplot_cluster)
    n <- nrow(mat); m <- ncol(mat)

    stars <- ifelse(is.na(pval), "", ifelse(pval < 0.001, "***", ifelse(pval < 0.01, "**", ifelse(pval < 0.05, "*", ""))))
    r_txt <- matrix(sub("^-(0\\.00)$", "\\1", sprintf("%.2f", mat)), n, m)
    p_txt <- matrix(paste0("(", trimws(formatC(pval, format = "g", digits = 1)), ")"), n, m)
    main_txt <- if (mode %in% c("stars", "rp")) matrix(paste0(r_txt, stars), n, m) else r_txt

    # Size text to the cells: estimate the heatmap body from the figure size.
    col_fs <- 12
    row_lab_in <- max(nchar(rownames(mat))) * 0.085 + 0.4      # names + color strip
    col_lab_in <- max(nchar(colnames(mat))) * col_fs * 0.55 / 72 * 0.71 + 0.15
    body_w_pt <- max(0.5, o$width_in - row_lab_in - 1.2 - (if (clus) 0.55 else 0)) * 72 / m
    body_h_pt <- max(0.5, o$height_in - col_lab_in - 0.45 - 0.3 - (if (clus && m > 2) 0.45 else 0)) * 72 / n
    fs_h <- if (mode == "rp") body_h_pt / 2.25 else body_h_pt / 1.45
    fs_w <- body_w_pt / (max(nchar(main_txt)) * 0.6 + 0.8)
    cell_fs <- max(4, min(11, fs_h, fs_w))
    name_fs <- max(5, min(12, body_h_pt * 0.75))

    col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("#2166AC", "#F7F7F7", "#B2182B"))
    cell_fun <- if (mode == "none") NULL else function(j, i, x, y, width, height, fill) {
      txt_col <- if (abs(mat[i, j]) >= 0.6) "white" else "#1a1a1a"
      if (mode == "rp") {
        grid::grid.text(main_txt[i, j], x, y + grid::unit(cell_fs * 0.5, "points"),
                        gp = grid::gpar(fontsize = cell_fs, col = txt_col, fontface = if (nzchar(stars[i, j])) "bold" else "plain"))
        grid::grid.text(p_txt[i, j], x, y - grid::unit(cell_fs * 0.6, "points"),
                        gp = grid::gpar(fontsize = cell_fs * 0.85, col = txt_col))
      } else {
        grid::grid.text(main_txt[i, j], x, y,
                        gp = grid::gpar(fontsize = cell_fs, col = txt_col,
                                        fontface = if (nzchar(stars[i, j])) "bold" else "plain"))
      }
    }
    mod_col <- setNames(rownames(mat), rownames(mat))
    left_anno <- ComplexHeatmap::rowAnnotation(
      Module = rownames(mat), col = list(Module = mod_col),
      show_legend = FALSE, show_annotation_name = FALSE,
      simple_anno_size = grid::unit(min(0.45, body_h_pt / 72 * 0.9), "cm"),
      gp = grid::gpar(col = "white", lwd = 0.5)
    )
    ht <- ComplexHeatmap::Heatmap(
      mat, name = "Correlation", col = col_fun,
      cluster_rows = clus, cluster_columns = clus && m > 2,
      show_row_dend = clus, show_column_dend = clus && m > 2,
      row_dend_width = grid::unit(0.5, "in"), column_dend_height = grid::unit(0.4, "in"),
      left_annotation = left_anno, row_names_side = "left",
      row_names_gp = grid::gpar(fontsize = name_fs),
      column_names_gp = grid::gpar(fontsize = col_fs),
      column_names_rot = 45,
      rect_gp = grid::gpar(col = "white", lwd = 1),
      cell_fun = cell_fun,
      column_title = "Module-trait correlations",
      column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
      heatmap_legend_param = list(
        at = seq(-1, 1, 0.5), title = "Correlation (r)",
        legend_height = grid::unit(min(6, o$height_in * 2.54 * 0.4), "cm"),
        title_position = "leftcenter-rot"
      )
    )
    note <- if (mode %in% c("stars", "rp")) "* p < 0.05   ** p < 0.01   *** p < 0.001 (Student's t-test on Pearson r)" else NULL
    ComplexHeatmap::draw(ht, heatmap_legend_side = "right",
                         padding = grid::unit(c(if (is.null(note)) 2 else 8, 2, 2, 2), "mm"))
    if (!is.null(note)) grid::grid.text(note, x = grid::unit(2, "mm"), y = grid::unit(3, "mm"),
                                        just = c("left", "bottom"),
                                        gp = grid::gpar(fontsize = 8, col = "grey35"))
  },
  filename = "04_GeneModule2Trait"
)

##################################################################
## Module details: module chips + searchable gene table with kME
## (same layout as Step 3; helpers cre_module_order, cre_search_terms and
## cre_th come from Server/3_create.R)
inter_gene_table_max <- 5000L

inter_kme_df <- reactive({
  req(exp.ds$KME, exp.ds$Gene2module)
  kme <- exp.ds$KME
  g2m <- exp.ds$Gene2module
  g2m <- g2m[g2m$GID %in% rownames(kme), , drop = FALSE]
  col <- match(g2m$Module, colnames(kme))
  own <- rep(NA_real_, nrow(g2m))
  ok <- !is.na(col)
  own[ok] <- as.matrix(kme)[cbind(match(g2m$GID[ok], rownames(kme)), col[ok])]
  d <- data.frame(Gene = g2m$GID, Module = g2m$Module, kME = own, stringsAsFactors = FALSE)
  d$Module_size <- as.vector(table(d$Module)[d$Module])
  d$Rank_in_module <- stats::ave(-d$kME, d$Module, FUN = function(v) rank(v, ties.method = "first", na.last = TRUE))
  d
})

inter_module_filter <- reactiveVal("")
observeEvent(inter_kme_df(), {
  inter_module_filter(cre_module_order(inter_kme_df())[1])
  updateTextInput(session, "inter_gene_search", value = "")
})
observeEvent(input$inter_gene_module, {
  inter_module_filter(input$inter_gene_module)
  updateTextInput(session, "inter_gene_search", value = "")
})

inter_gene_query <- debounce(reactive(input$inter_gene_search), 400)

output$inter_module_chips <- renderUI({
  df <- inter_kme_df()
  searching <- length(cre_search_terms(inter_gene_query())) > 0
  sel <- if (searching) "" else inter_module_filter()
  n <- table(df$Module)
  div(class = "cre-module-chips",
      lapply(cre_module_order(df), function(m) {
        tags$button(
          type = "button",
          class = paste("cre-module-chip", if (identical(sel, m)) "active"),
          onclick = sprintf("Shiny.setInputValue('inter_gene_module', '%s', {priority: 'event'})", m),
          span(class = "cre-chip-dot", style = paste0("background:", m)),
          span(class = "cre-chip-name", if (m == "grey") "grey (unassigned)" else m),
          span(class = "cre-chip-n", format(n[[m]], big.mark = ","))
        )
      }))
})

inter_gene_rows <- reactive({
  df <- inter_kme_df()
  terms <- cre_search_terms(inter_gene_query())
  m <- if (length(terms)) "" else inter_module_filter()
  missing <- character(0)
  if (length(terms) == 1) {
    df <- df[grepl(tolower(terms), tolower(df$Gene), fixed = TRUE), , drop = FALSE]
  } else if (length(terms) > 1) {
    missing <- terms[!toupper(terms) %in% toupper(df$Gene)]
    df <- df[toupper(df$Gene) %in% toupper(terms), , drop = FALSE]
  }
  if (nzchar(m)) df <- df[df$Module == m, , drop = FALSE]
  df <- df[order(match(df$Module, cre_module_order(inter_kme_df())), df$Rank_in_module), , drop = FALSE]
  list(rows = df, terms = terms, missing = missing, module = m)
})

output$inter_gene_note <- renderUI({
  r <- inter_gene_rows()
  n <- format(nrow(r$rows), big.mark = ",")
  msg <- if (length(r$terms) > 1) {
    paste0(n, " of ", length(r$terms), " genes found (all modules).")
  } else if (length(r$terms) == 1) {
    paste0(n, " genes match “", r$terms, "” (all modules).")
  } else if (r$module == "grey") {
    paste0(n, " genes not assigned to any module (grey).")
  } else {
    paste0(n, " genes in the ", r$module, " module.")
  }
  if (nrow(r$rows) > inter_gene_table_max) {
    msg <- paste0(msg, " The table shows the first ", format(inter_gene_table_max, big.mark = ","),
                  "; use Download shown genes for all of them.")
  }
  tagList(
    tags$p(class = "analysis-hint cre-gene-note", msg),
    if (length(r$missing)) tags$p(class = "analysis-hint cre-gene-missing",
                                  "Not in the network: ", paste(r$missing, collapse = ", "))
  )
})

output$KME <- renderReactable({
  df <- utils::head(inter_gene_rows()$rows, inter_gene_table_max)
  tab <- data.frame(Gene = df$Gene, Module = df$Module, kME = df$kME,
                    Rank = df$Rank_in_module, Size = df$Module_size)
  reactable(
    tab, compact = TRUE, striped = TRUE, highlight = TRUE, borderless = TRUE,
    defaultPageSize = 10, showPageSizeOptions = TRUE, pageSizeOptions = c(10, 25, 50, 100),
    paginationType = "jump",
    columns = list(
      Gene = colDef(name = "Gene", minWidth = 130, style = list(fontWeight = 600)),
      Module = colDef(name = "Module", minWidth = 130, cell = function(value) {
        div(class = "cre-module-cell",
            span(class = "cre-chip-dot", style = paste0("background:", value)),
            if (value == "grey") "grey (unassigned)" else value)
      }),
      kME = colDef(header = cre_th("kME", "Module membership: correlation of the gene with its module eigengene"),
                   minWidth = 90, format = colFormat(digits = 2)),
      Rank = colDef(header = cre_th("Rank in module", "Rank by kME within the module (1 = highest)"),
                    minWidth = 110, cell = function(value, index) {
                      paste0(value, " / ", format(tab$Size[index], big.mark = ","))
                    }),
      Size = colDef(show = FALSE)
    ),
    language = reactableLang(noData = "No genes found")
  )
})

output$inter_download_shown <- downloadHandler(
  filename = function() {
    m <- inter_gene_rows()$module
    if (nzchar(m)) paste0("04_kME_", m, "_module.csv") else "04_kME_search_result.csv"
  },
  content = function(file) {
    d <- inter_gene_rows()$rows
    utils::write.csv(data.frame(Gene = d$Gene, Module = d$Module, Module_size = d$Module_size,
                                kME = d$kME, Rank_in_module = d$Rank_in_module),
                     file, row.names = FALSE)
  }
)
