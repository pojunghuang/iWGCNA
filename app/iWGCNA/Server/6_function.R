# server
source("Server/clustergvis_function.R")

# step 6 : Functional Enrichment Analysis
selected_mod <- reactive({
  req(exp.ds$net)
  sorted_mod <- sort(unique(exp.ds$moduleColors))
  sorted_mod <- sorted_mod[sorted_mod != "grey"]
  sorted_mod <- c("All", sorted_mod)
  return(sorted_mod)
})
observe({
  updateSelectInput(session, "func_module_select", choices = selected_mod())
})
observe({
  req(input$func_module_select, exp.ds$Gene2module)
  
  selected_modules <- if ("All" %in% input$func_module_select) {
    setdiff(unique(exp.ds$Gene2module$Module), "grey")
  } else {
    input$func_module_select
  }
  
  genelist <- unique(exp.ds$Gene2module$GID[exp.ds$Gene2module$Module %in% selected_modules])
  
  demo_label_genes <- c(
    "C1QA", "C1QB", "C1QC", "C3AR1", "CD14", "FCER1G", "FCGR1B", "FCGR2A", "FPR3", "HAVCR2",
    "LAIR1", "TYROBP", "FBXL13", "TMED6"
  )
  
  selected_genes <- if (isTRUE(input$demo_on)) {
    intersect(demo_label_genes, genelist)
  } else {
    intersect(isolate(input$func_genelist), genelist)
  }
  
  updateSelectInput(
    session,
    "func_genelist",
    choices = genelist,
    selected = selected_genes
  )
})

observeEvent(input$func_go_category, {
  condition_to_show <- input$func_go_category != ""
  shinyjs::toggle(id = "func_go_setting_ui", condition = condition_to_show)
})

observeEvent(input$func_kegg, {
  shinyjs::toggle(id = "func_kegg_setting_ui", condition = input$func_kegg)
})

observe({
  req(input$demo_on, exp.ds$net)
  if(input$demo_on){
    updateSelectInput(session, "func_module_select", selected = c("salmon", "darkred"))
    updateSelectInput(session, "func_string_version", selected = "11.5")
    updatePickerInput(session, "func_go_category", selected = "all")
    updateNumericInput(session, "func_go_padj", value = 0.05)
    updateNumericInput(session, "func_go_topn", value = 10)
    updatePrettyCheckbox(session, "func_kegg", value = TRUE)
    updateNumericInput(session, "func_kegg_padj", value = 0.05)
    updateNumericInput(session, "func_kegg_topn", value = 25)
  }
})

func_summary_saved <- reactiveVal(NULL)
output$func_summary <- renderUI({
  settings <- func_summary_saved()
  if (is.null(settings)) return(NULL)
  go_names <- c(BP = "Biological Process", MF = "Molecular Function",
                CC = "Cellular Component", all = "All (BP, MF, CC)")
  div(
    class = "analysis-summary", style = "margin-top: 20px;",
    tags$h3("Enrichment analysis summary"),
    tags$p(tags$strong("Modules: "), paste(settings$modules, collapse = ", ")),
    tags$p(tags$strong("STRING version: "), settings$string_version),
    if (!is.null(settings$background)) tags$p(
      tags$strong("Background: "), settings$background$label,
      if (!is.null(settings$background$n_input)) sprintf(
        " (%s of %s genes mapped to STRING)",
        format(settings$background$n_mapped, big.mark = ","),
        format(settings$background$n_input, big.mark = ",")
      )
    ),
    if (nzchar(settings$go_category)) tagList(
      tags$p(tags$strong("GO: "), unname(go_names[settings$go_category])),
      tags$p(tags$strong("GO adjusted P-value cutoff: "), settings$go_padj),
      tags$p(tags$strong("GO terms per module (per category): "), settings$go_topn)
    ) else tags$p(tags$strong("GO: "), "Disabled"),
    if (settings$kegg) tagList(
      tags$p(tags$strong("KEGG adjusted P-value cutoff: "), settings$kegg_padj),
      tags$p(tags$strong("KEGG pathways per module: "), settings$kegg_topn)
    ) else tags$p(tags$strong("KEGG: "), "Disabled"),
    tags$p(tags$strong("Gene labels requested: "), length(settings$gene_labels)),
    if (length(settings$gene_labels)) tags$details(
      tags$summary("Show requested gene labels"),
      tags$p(paste(settings$gene_labels, collapse = ", "))
    ),
    tags$p(class = "analysis-summary-note", "Settings used for the completed enrichment analysis. Run again to apply changes.")
  )
})

go_topn = eventReactive(input$func_update,{ 
  as.integer(input$func_go_topn)
})

kegg_topn = eventReactive(input$func_update,{ 
  as.integer(input$func_kegg_topn)
})

# Background genes for STRING enrichment ####
# Returns NULL (whole genome), "error" (already reported), or a list with the
# gene -> STRING_id map and the STRING IDs to use as background.
func_bg_upload <- reactive({
  f <- input$func_bg_file
  if (is.null(f)) return(NULL)
  txt <- readLines(f$datapath, warn = FALSE, encoding = "UTF-8")
  genes <- unlist(strsplit(txt, "[,;\t\r\n ]+"))
  genes <- unique(trimws(gsub('^"|"$', "", genes)))
  genes[nzchar(genes)]
})
output$func_bg_upload_status <- renderUI({
  g <- func_bg_upload()
  if (is.null(g)) return(NULL)
  tags$p(class = "analysis-hint", sprintf("%s genes read from the file.", format(length(g), big.mark = ",")))
})

func_string_background <- function(type, org, version, modules) {
  if (is.null(type) || identical(type, "genome")) return(NULL)
  genes <- if (identical(type, "upload")) func_bg_upload() else colnames(exp.ds$table2)
  if (!length(genes)) {
    shinyalert("Please upload a background gene list, or choose another background", type = "warning")
    return("error")
  }
  map_path <- paste0("stringdb/", org, "_", version, "_map.RDS")
  if (!file.exists(map_path)) {
    shinyalert(paste("No STRING mapping table for this species and version:", basename(map_path)), type = "warning")
    return("error")
  }
  alias <- readRDS(map_path)
  # Map the background and every module gene with one table, so the module
  # genes are always part of the background.
  module_genes <- colnames(exp.ds$table2)
  map <- dplyr::distinct(alias[alias$gene %in% unique(c(genes, module_genes)), c("gene", "STRING_id")])
  map <- map[!duplicated(map$gene), ]  # one STRING ID per gene, so no gene counts twice
  bg_ids <- unique(map$STRING_id[map$gene %in% genes])
  if (identical(type, "upload")) {
    # Genes of the selected modules missing from an uploaded list are added:
    # the tested genes must be part of the background.
    sel_genes <- exp.ds$Gene2module$GID[exp.ds$Gene2module$Module %in% modules]
    bg_ids <- unique(c(bg_ids, map$STRING_id[map$gene %in% sel_genes]))
  }
  list(
    map = map, ids = bg_ids,
    label = if (identical(type, "upload")) "Uploaded gene list" else "All analysed genes",
    n_input = length(genes), n_mapped = sum(genes %in% map$gene)
  )
}

# functional enrichment analysis ####
observeEvent(input$func_update, {
  if(is.null(exp.ds$table2)){
    shinyalert("Please preprocess the data", type = "warning")
    updateTabItems(session, "steps", "preprocessing")
    return()
  }
  if(is.null(exp.ds$net)){
    shinyalert("Please preprocess the gene module detection", type = "warning")
    updateTabItems(session, "steps", "create")
    return()
  }
  if(input$func_go_category == "" && input$func_kegg == FALSE) {
    shinyalert("Please select at least one analysis option", type = "warning")
    return()
  }
  if(is.null(input$func_module_select)) {
    shinyalert("Please select at least one gene module", type = "warning")
    return()
  }
  func_summary_saved(NULL)
  func_run_settings <- list(
    modules = if ("All" %in% input$func_module_select) {
      sort(setdiff(unique(exp.ds$moduleColors), "grey"))
    } else input$func_module_select,
    string_version = input$func_string_version,
    go_category = input$func_go_category,
    go_padj = input$func_go_padj, go_topn = as.integer(input$func_go_topn),
    kegg = isTRUE(input$func_kegg),
    kegg_padj = input$func_kegg_padj, kegg_topn = as.integer(input$func_kegg_topn),
    gene_labels = input$func_genelist
  )
  print("Func_functional_analysis_btn is clicked!!")
  
  showModal(modalDialog(
    title = "Running enrichment analysis",
    easyClose = FALSE,
    footer = NULL,
    div(id = "func_step1", tags$p("Querying the enrichment databases…"))
  ))
  
  if (!is.null(input$func_genelist)){
    print("There has a genelist")
    exp.ds$genelist <- input$func_genelist
  } else {
    print("There has not a genelist")
    exp.ds$genelist <- NULL
  }
  
  #debug
  if (!is.null(exp.ds$genelist)) print("ok") else print("no")
  
  print(paste0("Functional enrichment analysis method: ", "Stringdb"))
  
  stringdb <- TRUE
  string_org <- exp.ds$orgnum
  string_version <- input$func_string_version
  string_bg <- func_string_background(input$func_bg_type, string_org, string_version,
                                      func_run_settings$modules)
  if (identical(string_bg, "error")) {
    removeModal()
    return()
  }
  func_run_settings$background <- if (is.null(string_bg)) {
    list(label = "Whole genome (STRING default)")
  } else {
    list(label = string_bg$label, n_input = string_bg$n_input, n_mapped = string_bg$n_mapped)
  }
  
  if (input$func_go_category != "" && input$func_kegg){
    exp.ds$enrich_mode <- "GO&KEGG"
  } else if (input$func_go_category != "" && input$func_kegg == FALSE) {
    exp.ds$enrich_mode <- "GO"
  } else if (input$func_go_category == "" && input$func_kegg) {
    exp.ds$enrich_mode <- "KEGG"
  }
  exp.ds$func_go_category <- input$func_go_category
  print(paste0("enrich mode: ", exp.ds$enrich_mode))
  
  # exp.ds$OrgDb <- exp.ds$orgdb
  print(paste0("Organism: ", exp.ds$organism))

  exp.ds$enrich_anno <- FALSE
  shinyjs::hide("func_heatmap_show_mode_ui")
  
  exp.ds$cw <- ClusterGVis::clusterData(obj = exp.ds$table2, cluster.method = "wgcna", object = exp.ds$net)
  
  if ("All" %in% input$func_module_select) {
    print("Select all modules")
    
    # remove grey module
    grey_cluster <- unique(exp.ds$cw$wide.res[exp.ds$cw$wide.re$modulecol == "grey", "cluster"])
    grey_name <- paste0("C", grey_cluster)

    exp.ds$select_modules_cw <- list(type = "wgcna", geneMode = "none", geneType = "none")
    exp.ds$select_modules_cw$wide.res <- exp.ds$cw$wide.res[exp.ds$cw$wide.re$modulecol != "grey", ]
    colnames(exp.ds$select_modules_cw$wide.res) <-
      sub("^X(?=[0-9])", "", colnames(exp.ds$select_modules_cw$wide.res), perl = TRUE)
    exp.ds$select_modules_cw$long.res <- exp.ds$cw$long.res[exp.ds$cw$long.res$cluster != grey_cluster, ]
    
    keep <- exp.ds$cw$wide.res$modulecol != "grey"
    keep_clusters <- unique(exp.ds$cw$wide.res$cluster[keep])
    keep_names <- paste0("C", keep_clusters)
    exp.ds$select_modules_cw$cluster.list = exp.ds$cw$cluster.list[names(exp.ds$cw$cluster.list) %in% keep_names]
  } else {
    select_modules <- input$func_module_select
    print("Select modules:")
    print(select_modules)
    
    select_modules_cluster <- unique(exp.ds$cw$wide.res[exp.ds$cw$wide.re$modulecol %in% select_modules, "cluster"])
    select_modules_name <- paste0("C", select_modules_cluster)
    
    exp.ds$select_modules_cw <- list(type = "wgcna", geneMode = "none", geneType = "none")
    exp.ds$select_modules_cw$wide.res <- exp.ds$cw$wide.res[exp.ds$cw$wide.re$modulecol %in% select_modules, ]
    exp.ds$select_modules_cw$long.res <- exp.ds$cw$long.res[exp.ds$cw$long.res$cluster %in% select_modules_cluster, ]
    exp.ds$select_modules_cw$cluster.list <- exp.ds$cw$cluster.list[names(exp.ds$cw$cluster.list) %in% select_modules_name]
  }
  
  exp.ds$moduel_anno <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  exp.ds$enrich_go <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  exp.ds$enrich_kegg <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  exp.ds$enrich_bp <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  exp.ds$enrich_mf <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  exp.ds$enrich_cc <- data.frame(
    group = character(), Description = character(), p.adjust = numeric(), FoldEnrichment = numeric(), Count = numeric(), ratio = numeric()
  )
  
  if (exp.ds$enrich_mode == "GO&KEGG"){
    print("use orgdb database")
    
    if(exp.ds$func_go_category == "all"){
      exp.ds$enrich_bp <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "BP", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_bp <- exp.ds$enrich_bp %>%
        mutate(Description = paste0("BP: ", Description))
      
      exp.ds$enrich_mf <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "MF", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_mf <- exp.ds$enrich_mf %>%
        mutate(Description = paste0("MF: ", Description))
      
      exp.ds$enrich_cc <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "CC", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_cc <- exp.ds$enrich_cc %>%
        mutate(Description = paste0("CC: ", Description))
      
    } else {
      exp.ds$enrich_go <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = exp.ds$func_go_category, 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      
      exp.ds$enrich_go <- exp.ds$enrich_go %>%
        mutate(Description = paste0(exp.ds$func_go_category, ": ", Description))
    }
    
    exp.ds$enrich_kegg <- myenrichCluster(
      object = exp.ds$select_modules_cw, type = "KEGG",
      padjCutoff = input$func_kegg_padj, topn = kegg_topn(),
      all_genes = colnames(exp.ds$table2), seed = 2025825,
      stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
    )
    exp.ds$enrich_kegg <- exp.ds$enrich_kegg %>%
      mutate(Description = paste0("KEGG: ", Description))
    
    shinyjs::show("func_heatmap_show_mode_ui")
  } else if (exp.ds$enrich_mode == "GO") {
    print(paste0("Run go, category is: ", exp.ds$func_go_category))
    
    print("use orgdb database")
    if(exp.ds$func_go_category == "all"){
      exp.ds$enrich_bp <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "BP", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_bp <- exp.ds$enrich_bp %>%
        mutate(Description = paste0("BP: ", Description))
      
      exp.ds$enrich_mf <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "MF", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_mf <- exp.ds$enrich_mf %>%
        mutate(Description = paste0("MF: ", Description))
      
      exp.ds$enrich_cc <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = "CC", 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      exp.ds$enrich_cc <- exp.ds$enrich_cc %>%
        mutate(Description = paste0("CC: ", Description))
      
    } else {
      exp.ds$enrich_go <- myenrichCluster(
        object = exp.ds$select_modules_cw, type = exp.ds$func_go_category, 
        padjCutoff = input$func_go_padj, 
        topn = go_topn(), all_genes = colnames(exp.ds$table2), seed = 2025825,
        stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
      )
      
      exp.ds$enrich_go <- exp.ds$enrich_go %>%
        mutate(Description = paste0(exp.ds$func_go_category, ": ", Description))
    }
    
    
  } else if (exp.ds$enrich_mode == "KEGG") {
    exp.ds$enrich_kegg <- myenrichCluster(
      object = exp.ds$select_modules_cw, type = "KEGG",
      padjCutoff = input$func_kegg_padj, topn = kegg_topn(),
      all_genes = colnames(exp.ds$table2), seed = 2025825,
      stringdb = stringdb, string_org = string_org, string_version = string_version,
        string_bg = string_bg
    )
    exp.ds$enrich_kegg <- exp.ds$enrich_kegg %>%
      mutate(Description = paste0("KEGG: ", Description))
  }
  
  shinyjs::show("creat_step2")
  
  exp.ds$cluster_info <- exp.ds$select_modules_cw$wide.res %>%
    dplyr::select(cluster, modulecol) %>%
    distinct() %>%
    arrange(cluster) %>%
    mutate(group = paste0("C", cluster))
  
  exp.ds$original_cluster_colors <- exp.ds$cluster_info$modulecol
  
  print(exp.ds$original_cluster_colors)
  
  shinyjs::hide("func_empty_ui")
  shinyjs::show("func_view_ui")
  updatePrettyRadioButtons(session, "func_view", selected = "heatmap")
  exp.ds$enrich_detail <- func_enrich_detail(
    list(exp.ds$enrich_bp, exp.ds$enrich_mf, exp.ds$enrich_cc, exp.ds$enrich_go, exp.ds$enrich_kegg),
    exp.ds$cluster_info
  )
  exp.ds$enrich_anno <- TRUE
  func_summary_saved(func_run_settings)

  removeModal()
})

# modules2changecolor <- reactive({
#   if ("All" %in% input$func_module_select) {
#     modules <- unique(exp.ds$moduleColors)
#     modules <- modules[modules != "grey"]
#   } else {
#     modules <- input$func_module_select
#   }
#   modules
# })
# observe({
#   updateSelectInput(session, "func_heatmap_module_color", choices = modules2changecolor())
# })
# modules2changeblack <- reactive({
#   if (is.null(input$func_heatmap_module_color) || length(input$func_heatmap_module_color) == 0) {
#     return(character(0))
#   }
  
#   if ("All" %in% input$func_heatmap_module_color) {
#     modules <- unique(exp.ds$moduleColors)
#     modules[modules != "grey"]
#     print("All modules present with black")
#   } else {
#     input$func_heatmap_module_color
#     print(input$func_heatmap_module_color)
#     print("present with black")
#   }
# })

box_style <- reactive({
  if (input$func_heatmap_box_style == "link") {
    "anno_link"
  } else {
    "anno_block"
  }
})
anno_size <- reactive({
  as.numeric(input$func_heatmap_anno_size)
})
# plot_type <- reactive({if(input$func_heatmap_plot_type == "heatmap") {"heatmap"} else {"both"}})

generateFuncHeatmap <- function(anno_data, go_col, kegg_data = NULL, kegg_col = NULL) {
  go_col <- go_col
  kegg_col <- kegg_col
  
  if(input$func_heatmap_module_color){
    go_col <- "black" 
    if (!is.null(kegg_data)) {
      kegg_col <- "black" 
    }
  }

  myvisCluster(
    object = exp.ds$select_modules_cw,
    # plot.type = "both",
    column_names_rot = 45,
    show_row_dend = FALSE,
    # The sample bar gives every sample a random colour, and its legend lists
    # every sample name; off by default.
    add.sampleanno = isTRUE(input$func_heatmap_sample_anno),
    annoTerm.data = anno_data,
    go.col = go_col,
    annoKegg.data = kegg_data,
    kegg.col = kegg_col,
    ctAnno.col = exp.ds$original_cluster_colors,
    line.side = "left",
    word_wrap = FALSE,
    add_new_line = TRUE,
    by.go = box_style(),
    by.kegg = if(!is.null(kegg_data)) box_style() else NULL,
    go.size = anno_size(),
    kegg.size = if(!is.null(kegg_data)) anno_size() else NULL,
    markGenes = if (!is.null(exp.ds$genelist)) exp.ds$genelist else NULL
  )
}

# Enrichment bar plot: one panel per module; inside each, terms are grouped
# into BP / MF / CC / KEGG blocks, with term names as y-axis labels (never on
# top of the bars).
func_bar_categories <- c(BP = "Biological Process", MF = "Molecular Function",
                         CC = "Cellular Component", KEGG = "KEGG pathway")
func_bar_colours <- c(BP = "#4C78A8", MF = "#F58518", CC = "#54A24B", KEGG = "#B279A2")

func_bar_data <- function(df) {
  df <- as.data.frame(df)
  df$category <- sub(":.*$", "", df$Description)
  df$category[!df$category %in% names(func_bar_categories)] <- "BP"
  df$term <- sub("^[A-Z]+: ", "", df$Description)
  df$category <- factor(df$category, levels = names(func_bar_categories))
  df$neglog <- -log10(pmax(df$p.adjust, 1e-300))
  df$module <- unname(exp.ds$group_to_color_map[df$group])
  df
}

func_bar_text_colour <- function(module) {
  rgb <- tryCatch(grDevices::col2rgb(module), error = function(e) NULL)
  if (is.null(rgb) || sum(rgb * c(.299, .587, .114)) > 190) "#333333" else module
}

generateFuncBar <- function(df, metric = "padj", ncol = 1, text_size = 11) {
  df <- func_bar_data(df)
  req(nrow(df) > 0)
  df$value <- if (metric == "ratio") df$ratio else df$neglog
  x_lab <- if (metric == "ratio") "Gene ratio (%)" else expression(-log[10]~"(adjusted P-value)")
  wrap <- function(x) stringr::str_wrap(x, width = 55)

  groups <- unique(df$group[order(as.numeric(sub("^C", "", df$group)))])
  present <- levels(droplevels(df$category))
  x_max <- max(df$value, na.rm = TRUE)  # one x scale for every module, so bars compare
  plots <- lapply(groups, function(g) {
    d <- df[df$group == g, , drop = FALSE]
    # one y level per term within each category, most significant on top
    d <- d[order(d$category, -d$value), ]
    d$key <- factor(paste(d$category, d$term, sep = "\r"), levels = rev(paste(d$category, d$term, sep = "\r")))
    module <- d$module[1]
    ggplot(d, aes(x = value, y = key, fill = category)) +
      geom_col(width = 0.72) +
      geom_text(aes(label = Count), hjust = -0.25, size = text_size / 3.6, colour = "#4A4F55") +
      scale_y_discrete(labels = function(k) wrap(sub("^[^\r]*\r", "", k))) +
      scale_x_continuous(limits = c(0, x_max * 1.1), expand = expansion(mult = c(0, 0.02))) +
      scale_fill_manual(values = func_bar_colours[present], labels = func_bar_categories[present],
                        limits = present, drop = FALSE, name = NULL) +
      facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
      labs(title = sprintf("%s module (%s)", module, g), x = x_lab, y = NULL) +
      theme_classic(base_size = text_size) +
      theme(
        plot.title = element_text(face = "bold", colour = func_bar_text_colour(module), size = text_size + 2),
        strip.placement = "outside",
        strip.background = element_rect(fill = "#F1F3F5", colour = NA),
        strip.text.y.left = element_text(angle = 0, face = "bold", colour = "#3D4349"),
        panel.spacing.y = grid::unit(6, "pt"),
        axis.text.y = element_text(colour = "#24292E", lineheight = 0.9),
        axis.ticks.y = element_blank(),
        legend.position = "none",  # the category strips already name each colour
        plot.margin = margin(8, 14, 8, 8)
      )
  })
  # Panel heights follow the number of label lines, so a module with one term
  # does not get stretched to the size of one with twenty.
  lines <- vapply(groups, function(g) {
    d <- df[df$group == g, , drop = FALSE]
    sum(ceiling(nchar(d$term) / 55)) + 0.6 * length(unique(d$category)) + 3
  }, numeric(1))
  ncol <- max(1, min(ncol, length(plots)))
  row_id <- ceiling(seq_along(lines) / ncol)
  row_h <- vapply(split(lines, row_id), max, numeric(1))
  if (ncol > 1) {
    # Side by side: pad the shorter panel with empty space so bars keep one height.
    plots <- lapply(seq_along(plots), function(i) {
      extra <- row_h[row_id[i]] - lines[i]
      if (extra < 0.5) plots[[i]] else
        patchwork::wrap_plots(plots[[i]], patchwork::plot_spacer(), ncol = 1, heights = c(lines[i], extra))
    })
  }
  p <- patchwork::wrap_plots(plots, ncol = ncol, heights = row_h)
  p + patchwork::plot_annotation(
    caption = "Number at the end of each bar: genes in the module annotated to the term.",
    theme = theme(plot.caption = element_text(colour = "#5B6368", size = text_size - 1))
  )
}

# Height that fits every term label (in inches), for the export toolbar.
func_bar_height <- function(df, ncol = 1) {
  d <- func_bar_data(df)
  if (!nrow(d)) return(6)
  per_group <- vapply(split(d, d$group), function(x) {
    lines <- sum(ceiling(nchar(x$term) / 55))
    0.9 + 0.24 * lines + 0.14 * length(unique(x$category))
  }, numeric(1))
  ncol <- max(1, min(ncol, length(per_group)))
  rows <- split(per_group, ceiling(seq_along(per_group) / ncol))
  min(45, max(4, round(1.0 + sum(vapply(rows, max, numeric(1))), 1)))
}

# plot ####
observe({
  req(exp.ds$enrich_anno)
  
  if ((exp.ds$enrich_mode == "GO") ||
      (exp.ds$enrich_mode == "KEGG")) {
    
    if(exp.ds$func_go_category == "all"){
      exp.ds$moduel_anno <- 
        rbind(exp.ds$enrich_bp %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_mf %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_cc %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_kegg %>% group_by(group) %>% slice_head(n = kegg_topn()))
    } else {
      exp.ds$moduel_anno <- 
        rbind(exp.ds$enrich_go %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_kegg %>% group_by(group) %>% slice_head(n = kegg_topn())) 
    }
    exp.ds$group_to_color_map <- setNames(exp.ds$cluster_info$modulecol, exp.ds$cluster_info$group)
    exp.ds$final_color <- exp.ds$group_to_color_map[exp.ds$moduel_anno$group]
    
    
  } else if (exp.ds$enrich_mode == "GO&KEGG") {
    if(input$func_heatmap_show_mode == "separate") {
      if(exp.ds$func_go_category == "all"){
      exp.ds$moduel_anno <- 
        rbind(exp.ds$enrich_bp %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_mf %>% group_by(group) %>% slice_head(n = go_topn()),
              exp.ds$enrich_cc %>% group_by(group) %>% slice_head(n = go_topn()))
      } else {
        exp.ds$moduel_anno <- exp.ds$enrich_go
      }
      exp.ds$group_to_color_map <- setNames(exp.ds$cluster_info$modulecol, exp.ds$cluster_info$group)
      exp.ds$go_final_color <- exp.ds$group_to_color_map[exp.ds$moduel_anno$group]
      exp.ds$kegg_final_color <- exp.ds$group_to_color_map[exp.ds$enrich_kegg$group]
      
    } else {
      if(exp.ds$func_go_category == "all"){
        exp.ds$moduel_anno <- 
          rbind(exp.ds$enrich_bp %>% group_by(group) %>% slice_head(n = go_topn()),
                exp.ds$enrich_mf %>% group_by(group) %>% slice_head(n = go_topn()),
                exp.ds$enrich_cc %>% group_by(group) %>% slice_head(n = go_topn()),
                exp.ds$enrich_kegg %>% group_by(group) %>% slice_head(n = kegg_topn()))
      } else {
        exp.ds$moduel_anno <- 
          rbind(exp.ds$enrich_go %>% group_by(group) %>% slice_head(n = go_topn()),
                exp.ds$enrich_kegg %>% group_by(group) %>% slice_head(n = kegg_topn())) 
      }
      
      exp.ds$group_to_color_map <- setNames(exp.ds$cluster_info$modulecol, exp.ds$cluster_info$group)
      exp.ds$final_color <- exp.ds$group_to_color_map[exp.ds$moduel_anno$group]
      
    }
  } 
  
})









##################################################################
## figures (toolbar export via Server/plot_export.R)
plot_export_register(
  input, output, session, "func_heatmap", "func_heatmap",
  draw = function(o) {
    req(exp.ds$enrich_anno, exp.ds$moduel_anno, exp.ds$enrich_mode)
    func_need_terms(exp.ds$moduel_anno)
    if (exp.ds$enrich_mode == "GO&KEGG" && input$func_heatmap_show_mode == "separate" &&
        NROW(exp.ds$enrich_kegg) == 0) {
      # No KEGG pathway passed the cutoff: draw the GO terms alone.
      return(generateFuncHeatmap(exp.ds$moduel_anno, exp.ds$go_final_color))
    }
    if (exp.ds$enrich_mode %in% c("GO", "KEGG")) {
      generateFuncHeatmap(exp.ds$moduel_anno, exp.ds$final_color)
    } else if (exp.ds$enrich_mode == "GO&KEGG") {
      if (input$func_heatmap_show_mode == "separate") {
        generateFuncHeatmap(exp.ds$moduel_anno, exp.ds$go_final_color,
                            exp.ds$enrich_kegg, exp.ds$kegg_final_color)
      } else {
        generateFuncHeatmap(exp.ds$moduel_anno, exp.ds$final_color)
      }
    }
  },
  filename = "06_FuncHeatmap"
)

# Stop with a readable message (instead of a plotting error) when no term
# passed the adjusted P-value cutoff.
func_need_terms <- function(df) {
  validate(need(NROW(df) > 0,
                "No enriched terms passed the adjusted P-value cutoff. Try a larger cutoff, other modules, or another background."))
}

func_bar_df <- reactive({
  req(exp.ds$enrich_anno, exp.ds$moduel_anno, exp.ds$enrich_mode)
  if (exp.ds$enrich_mode == "GO&KEGG" && identical(input$func_heatmap_show_mode, "separate")) {
    rbind(exp.ds$moduel_anno, exp.ds$enrich_kegg)
  } else {
    exp.ds$moduel_anno
  }
})
observeEvent(list(func_bar_df(), input$func_bar_ncol), {
  h_in <- func_bar_height(func_bar_df(), as.numeric(input$func_bar_ncol))
  f <- if (identical(input$func_bar_unit, "cm")) 2.54 else 1
  updateNumericInput(session, "func_bar_height", value = round(h_in * f, 1))
})

plot_export_register(
  input, output, session, "func_bar", "func_bar_plot",
  draw = function(o) {
    req(exp.ds$enrich_anno, exp.ds$moduel_anno, exp.ds$enrich_mode)
    func_need_terms(func_bar_df())
    generateFuncBar(func_bar_df(), metric = input$func_bar_metric,
                    ncol = as.numeric(input$func_bar_ncol), text_size = as.numeric(input$func_bar_text_size))
  },
  filename = "06_Bar_plot"
)

##################################################################
## download: full enrichment table (all terms passing the cutoff)
func_enrich_detail_cols <- c("Module", "Category", "Term_ID", "Description", "Gene_count",
                             "Background_gene_count", "Gene_ratio_percent", "P_value",
                             "Adjusted_P_value", "Shown_in_plot", "Genes")

func_enrich_detail <- function(results, cluster_info) {
  d <- do.call(rbind, lapply(results, attr, "detail"))
  if (is.null(d) || nrow(d) == 0) {
    return(setNames(data.frame(matrix(nrow = 0, ncol = length(func_enrich_detail_cols))),
                    func_enrich_detail_cols))
  }
  d$Module <- cluster_info$modulecol[match(d$group, cluster_info$group)]
  cat_order <- c("BP", "MF", "CC", "KEGG")
  d <- d[order(as.numeric(sub("^C", "", d$group)), match(d$Category, cat_order),
               d$Adjusted_P_value), ]
  rownames(d) <- NULL
  d[, func_enrich_detail_cols]
}

output$func_detail_download <- downloadHandler(
  filename = function() "06_Enrichment_table.csv",
  content = function(file) {
    req(exp.ds$enrich_detail)
    utils::write.csv(exp.ds$enrich_detail, file, row.names = FALSE)
  }
)
