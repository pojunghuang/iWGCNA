# server
hub.ds <- reactiveValues(
  gs_mm_module = NULL,
  gs_mm_trait = NULL,
  hub_module = NULL,
  hub_trait = NULL,
  hub_gene_info = NULL
)

generate_gsmm_df <- function(exp.ds, trait, module){
  
  selected_df <- as.data.frame(exp.ds$phen[, colnames(exp.ds$phen) == trait])
  names(selected_df) <- trait
  
  modNames = substring(names(exp.ds$MEs_col), 3)
  geneTraitSignificance <- as.data.frame(stats::cor(exp.ds$table2, selected_df, use = "p"))
  GSPvalue <- as.data.frame(WGCNA::corPvalueStudent(as.matrix(geneTraitSignificance), exp.ds$nSamples))
  names(geneTraitSignificance) <- names(selected_df)
  names(GSPvalue) <- names(selected_df)
  
  column <- match(module, modNames)
  if (is.na(column)) {
    stop("Selected module '", module, "' was not found. Available modules: ", paste(modNames, collapse = ", "))
  }
  moduleGenes_name <- exp.ds$Gene2module$GID[exp.ds$Gene2module$Module == module]
  
  moduleGenes_MM <- exp.ds$KME[moduleGenes_name, column, drop = FALSE]
  moduleGenes_GS <- geneTraitSignificance[moduleGenes_name, 1, drop = FALSE]
  
  genes <- rownames(moduleGenes_MM)
  idx <- match(genes, rownames(moduleGenes_GS))
  
  hubgene_df <- cbind(
    moduleGenes_MM,
    moduleGenes_GS[idx, , drop = FALSE]
  )
  rownames(hubgene_df) <- genes
  colnames(hubgene_df) <- c("MM", "GS")
  
  # hubgene_df[] <- abs(hubgene_df)
  hubgene_df$absMM <- abs(hubgene_df$MM)
  hubgene_df$absGS <- abs(hubgene_df$GS)
  
  return(hubgene_df)
}

generate_ppi_network <- function(exp.ds, hub_gene_info, hub_ppi_level) {
  gene_df <- data.frame(gene = hub_gene_info$Gene)
  
  version <- input$hub_string_version
  map_path <- paste0("stringdb/", exp.ds$orgnum, "_", version, "_map.RDS")
  print(paste("map path: ", map_path))
  
  alias <- readRDS(map_path)
  
  mapped_all <- gene_df %>%
    dplyr::inner_join(alias, by = "gene") %>%
    dplyr::distinct(gene, STRING_id)
  
  ambiguous_genes <- mapped_all %>%
    dplyr::count(gene, name = "n_STRING_ids") %>%
    dplyr::filter(n_STRING_ids > 1)
  
  offline_mapped_genes <- mapped_all %>%
    dplyr::anti_join(ambiguous_genes, by = "gene")
  
  unmapped_genes <- gene_df %>%
    dplyr::anti_join(alias, by = "gene")
  
  print(paste("Input genes:", nrow(gene_df)))
  print(paste("Uniquely mapped genes:", nrow(offline_mapped_genes)))
  print(paste("Ambiguous genes:", nrow(ambiguous_genes)))
  print(paste("Unmapped genes:", nrow(unmapped_genes)))
  
  ppi_path <- paste0("stringdb/", exp.ds$orgnum , "_", version, "_", hub_ppi_level, "_ppi.RDS")
  print(paste("map path: ", ppi_path))
  ppi <- readRDS(ppi_path)
  
  hits <- offline_mapped_genes$STRING_id
  
  ppi_sub <- ppi[
    ppi$protein1 %in% hits &
      ppi$protein2 %in% hits,
  ]
  colnames(ppi_sub) <- c("from", "to", "combined_score")

  edges <- as.data.frame(ppi_sub) %>%
    dplyr::transmute(from = as.character(from), to = as.character(to)) %>%
    dplyr::filter(!is.na(from), !is.na(to), from != to) %>%
    dplyr::transmute(protein1 = pmin(from, to), protein2 = pmax(from, to)) %>%
    dplyr::distinct(protein1, protein2)
  
  degree_counts <- data.frame(STRING_id = c(edges$protein1, edges$protein2)) %>%
    dplyr::count(STRING_id, name = "degree")
  
  protein_degree <- data.frame(
    STRING_id = unique(as.character(offline_mapped_genes$STRING_id))
  ) %>%
    dplyr::left_join(degree_counts, by = "STRING_id") %>%
    dplyr::mutate(degree = dplyr::coalesce(degree, 0L))
  
  node_info <- offline_mapped_genes %>%
    dplyr::left_join(protein_degree, by = "STRING_id")
  
  return(list(
    node_info = node_info
  ))
}

hub_mm_summary_saved <- reactiveVal(NULL)
hub_wgcna_summary_saved <- reactiveVal(NULL)
hub_ppi_summary_saved <- reactiveVal(NULL)
#########################
# select module and trait
s_mod <- reactive({
  sorted_mod <- rownames(exp.ds$moduleTraitPvalue)
  sort(sorted_mod)
})

s_trait <- reactive({
  sort(colnames(exp.ds$moduleTraitPvalue))
})

observe({
  updateSelectInput(session, "hub_module", choices = s_mod())
  updateSelectInput(session, "hub_trait", choices = s_trait())
})

observe({
  req(input$demo_on, exp.ds$moduleTraitPvalue)
  if(input$demo_on){
    updateSelectInput(session, "hub_module", selected = "salmon")
    updateSelectInput(session, "hub_trait", choices = "Stage")
    updateSliderInput(session, "hub_MMcut", value = 0.8)
    updateSliderInput(session, "hub_GScut", value = 0.2) 
    updateSelectInput(session, "hub_string_version", selected = "11.5")
  }
})

observeEvent(
  list(input$hub_module, input$hub_trait),
  {
    # 清除物件
    hub.ds$hubgene_df <- NULL
    hub.ds$hubgene_cor <- NULL
    hub.ds$hubgene_corp <- NULL
    hub.ds$hubgene_plot <- NULL
    hub.ds$hubgene_filter <- NULL
    hub.ds$wgcna_hubgene_df <- NULL
    hub.ds$hub_gene_info <- NULL
    hub.ds$modTOM <- NULL
    hub.ds$ppi_hub_gene_info <- NULL
    hub.ds$ppi_list <- NULL
    hub.ds$wgcna_edge_df <- NULL
    hub.ds$wgcna_node_df <- NULL
    hub.ds$wgcna_g <- NULL
    hub.ds$connect_ppi_df <- NULL
    
    # 重設畫圖狀態
    hub.ds$select_hubgene <- FALSE
    hub.ds$plot_connect_mm <- FALSE
    hub.ds$plot_wgcna_network <- FALSE
    hub.ds$plot_connect_ppi <- FALSE
    
    # UI
    shinyjs::hide("hub_gs2mm_plot_all_ui")
    shinyjs::hide("hub_gs2mmdt_ui")
    shinyjs::hide("hub_ppi_update_ui")
    shinyjs::hide("hub_connect_mm_plot_all_ui")
    shinyjs::hide("hub_connect_mm_dt_ui")
    shinyjs::hide("hub_wgcna_plot_ui")
    shinyjs::hide("hub_connect_ppi_plot_all_ui")
    shinyjs::hide("hub_connect_ppi_dt_ui")
    shinyjs::show("hub_gsmm_run_ui")
    shinyjs::show("hub_run_ui")
    shinyjs::hide("hub_network_choose_ui")
    
    hub_mm_summary_saved(NULL)
    hub_wgcna_summary_saved(NULL)
    hub_ppi_summary_saved(NULL)
  },
  ignoreInit = TRUE,
  priority = 100
)

#########################
# GS MM plot ####
observeEvent(input$hub_gsmm_run, {
  if (is.null(exp.ds$phen)) {
    shinyalert("Error", "Please upload a trait file", type = "error")
    updateTabItems(session, "steps", "interested")
    return()
  }
  if(input$hub_module == "") {
    shinyalert("Please select a gene module", type = "warning")
    return()
  }
  if(input$hub_trait == "") {
    shinyalert("Please select a trait", type = "warning")
    return()
  }
  
  showModal(modalDialog(
    title = "Preparing hub gene data",
    easyClose = FALSE,
    footer = NULL
  ))
  shinyjs::show("hub_choose_ui")
  # updateRadioGroupButtons(session, "hub_choose", selected = "mm_gs")
  hub_mm_summary_saved(NULL)
  hub.ds$select_hubgene <- FALSE
  
  if (is.null(exp.ds$KME)) {
    print("calculate KME")
    exp.ds$KME <- WGCNA::signedKME(exp.ds$table2, exp.ds$MEs_col, outputColumnName="")
  }

  hub.ds$gs_mm_module <- as.character(input$hub_module)
  hub.ds$gs_mm_trait <- as.character(input$hub_trait)
  
  # DEBUG
  print(paste("Selected module:", hub.ds$gs_mm_module))
  print(paste("Selected trait:", hub.ds$gs_mm_trait))
  
  hubgene_df <- generate_gsmm_df(exp.ds, hub.ds$gs_mm_trait, hub.ds$gs_mm_module)
  hub.ds$hubgene_df <- hubgene_df
  
  corExpr <- parse(text = paste("stats::cor", "(hub.ds$hubgene_df$absMM, hub.ds$hubgene_df$absGS ", 
                                WGCNA::prepComma("use = 'p'"), ")"))
  hubgene_cor <- signif(eval(corExpr), 2)

  corp <- WGCNA::corPvalueStudent(
    hubgene_cor, sum(is.finite(hub.ds$hubgene_df$absMM) & is.finite(hub.ds$hubgene_df$absGS))
  )
  
  hub.ds$hubgene_cor <- hubgene_cor
  hub.ds$hubgene_corp <- corp
  
  hub.ds$select_hubgene <- TRUE
  shinyjs::show("hub_gs2mm_plot_all_ui")
  shinyjs::show("hub_gs2mmdt_ui")
  shinyjs::hide("hub_gsmm_run_ui")
  
  removeModal()
})

observe({
  req(input$hub_MMcut, input$hub_GScut, hub.ds$select_hubgene)
  
  hub.ds$MMcut <- as.numeric(input$hub_MMcut)
  hub.ds$GScut <- as.numeric(input$hub_GScut)
  
  hub.ds$hubgene_filter <- hub.ds$hubgene_df %>%
    dplyr::filter(absMM >= hub.ds$MMcut & absGS >= hub.ds$GScut)
  
  hubgene_plot <- hub.ds$hubgene_df %>%
    mutate(color = ifelse(absMM >= hub.ds$MMcut & absGS >= hub.ds$GScut, hub.ds$gs_mm_module, "grey"))
  hubgene_plot$Gene <- rownames(hubgene_plot)
  hub.ds$hubgene_plot <- hubgene_plot
  # print(head(hub.ds$hubgene_plot))
  # hub.ds$hubgene_plot$Gene <- rownames(hub.ds$hubgene_plot)
  
  isolate(hub_mm_summary_saved(list(
    kind = "mm_gs", module = hub.ds$gs_mm_module, trait = hub.ds$gs_mm_trait,
    genes = nrow(hub.ds$hubgene_df), mm_cut = hub.ds$MMcut, gs_cut = hub.ds$GScut,
    selected = nrow(hub.ds$hubgene_filter)
  )))
})

output$hub_gsmm_text <- renderUI({
  req(hub.ds$MMcut, hub.ds$GScut, hub.ds$select_hubgene)
  tags$div(
    style = "font-size: 18px; font-weight: bold;padding-top: 10px;",
    "Highlighting genes with |MM| ≥ ",
    tags$span(hub.ds$MMcut, style = "color: red;"),
    " and |GS| ≥ ",
    tags$span(hub.ds$GScut, style = "color: red;")
  )
})

output$hub_kMEhub <- renderDT({
  req(hub.ds$hubgene_filter)
  df <- hub.ds$hubgene_filter
  df$Gene <- rownames(df)
  df <- df %>%
    dplyr::select(Gene, MM, GS) %>%
    dplyr::rename(
      "Module Membership (MM)" = MM,
      "Gene Significance (GS)" = GS
    )
  
  numeric_cols <- sapply(df, is.numeric)
  df[numeric_cols] <- round(df[numeric_cols], 2)
  
  datatable(df, class = 'compact norap', selection = "none", rownames = FALSE, 
            #caption = tags$caption("content", style = "caption-side: bottom; color:grey; font-size:10; text-align:left;"),
            filter = list(position = 'top', clear = FALSE, plain = TRUE), 
            options = list(
              pageLength = 5, lengthMenu = c(5, 10, 25), scrollX = TRUE, search = list(regex = TRUE),
              order = list(list(1, "desc"), list(2, "desc")),
              columnDefs = list(
                list(targets = "_all", className = "dt-left"),
                list(targets = c("Module Membership (MM)", "Gene Significance (GS)"), searchable = FALSE)
              )
            ) 
  )
})

observeEvent(input$hub_step6,{
  updateTabItems(session, "steps", "function")
  print("Step 6 button clicked, proceed to 6_Functional Enrichment Analysis.")
})
#####################
# hub network ####
observeEvent(input$hub_run, {
  if (is.null(exp.ds$phen)) {
    shinyalert("Error", "Please upload a trait file", type = "error")
    updateTabItems(session, "steps", "interested")
    return()
  }
  if(input$hub_module == "") {
    shinyalert("Please select a gene module", type = "warning")
    return()
  }
  if(input$hub_trait == "") {
    shinyalert("Please select a trait", type = "warning")
    return()
  }
  if(is.na(exp.ds$orgnum)) {
    shinyalert("Warning", "The STRINGdb database for this organism has not been created yet.", type = "warning")
    return()
  }
  
  showModal(modalDialog(
    title = "Preparing hub gene data",
    easyClose = FALSE,
    footer = NULL
  ))
  # updateRadioGroupButtons(session, "hub_choose", selected = "hub")
  
  hub_wgcna_summary_saved(NULL)
  hub_ppi_summary_saved(NULL)
  hub.ds$plot_connect_mm <- FALSE
  hub.ds$plot_wgcna_network <- FALSE
  hub.ds$plot_connect_ppi <- FALSE
  shinyjs::hide("hub_ppi_update_ui")

  hub.ds$hub_module <- as.character(input$hub_module)
  hub.ds$hub_trait <- as.character(input$hub_trait)
  
  hubgene_df <- generate_gsmm_df(exp.ds, hub.ds$hub_trait, hub.ds$hub_module)
  hubgene_df$gene <- rownames(hubgene_df)
  hub.ds$wgcna_hubgene_df <- hubgene_df
  
  ## connectivity v.s. MM ####
  # connectivity <- rowSums(modTOM)
  module_connectivity <- exp.ds$connectivity_df %>%
    dplyr::filter(Module == hub.ds$hub_module) %>%
    dplyr::select(Gene, Connectivity = kWithin)
  
  hub_gene_info <- hub.ds$wgcna_hubgene_df %>%
    dplyr::transmute(Gene = gene, AbsMM = absMM, AbsGS = absGS) %>%
    dplyr::inner_join(module_connectivity, by = "Gene") %>%
    dplyr::select(Gene, Connectivity, AbsMM, AbsGS) %>%
    dplyr::arrange(dplyr::desc(Connectivity))
  
  hub.ds$hub_gene_info <- hub_gene_info
  hub.ds$plot_connect_mm <- TRUE
  
  ## WGCNA network ####
  probes = names(exp.ds$table2)
  inModule = is.finite(match(exp.ds$moduleColors, hub.ds$hub_module))
  modProbes = probes[inModule]
  
  modTOM = exp.ds$TOM[inModule, inModule]
  dimnames(modTOM) = list(modProbes, modProbes)
  
  hub.ds$modTOM <- modTOM
  
  ## PPI network ####
  shinyjs::show("hub_step1")
  
  ppi_hub_gene_info <- hub.ds$hub_gene_info
  
  hub.ds$ppi_hub_gene_info <- ppi_hub_gene_info
  # hub.ds$ppi_list <- generate_ppi_network(exp.ds, hub.ds$ppi_hub_gene_info, input$hub_ppi_level)
  
  ## mm vs ppi degree ####
  
  shinyjs::show("hub_connect_mm_plot_all_ui")
  shinyjs::show("hub_connect_mm_dt_ui")
  shinyjs::show("hub_wgcna_plot_ui")
  shinyjs::show("hub_ppi_update_ui")
  shinyjs::show("hub_connect_ppi_plot_all_ui")
  shinyjs::show("hub_connect_ppi_dt_ui")
  shinyjs::hide("hub_run_ui")
  shinyjs::show("hub_network_choose_ui")
  
  removeModal()
})

con_mm_cutoff <- reactive({
  req(hub.ds$hub_gene_info, input$hub_top_cut)
  
  top_n <- as.numeric(input$hub_top_cut)
  
  req(is.finite(top_n), top_n >= 0, top_n <= 100)
  
  quantile(
    hub.ds$hub_gene_info$Connectivity,
    probs = 1 - top_n / 100,
    na.rm = TRUE
  )
})

# Connectivity–MM
connect_mm_data <- reactive({
  req(hub.ds$hub_gene_info)
  
  df <- hub.ds$hub_gene_info
  top_n <- as.numeric(input$hub_top_cut)
  top_lab <- paste0("Top ", top_n, "% by connectivity")
  
  df$Group <- factor(
    ifelse(
      df$Connectivity > con_mm_cutoff(),
      top_lab,
      "Other genes"
    ),
    levels = c(top_lab, "Other genes")
  )
  
  df
})

# wgcna network
observe({
  req(hub.ds$hub_gene_info, hub.ds$modTOM, hub.ds$wgcna_hubgene_df, input$hub_wgcna_hub_num)
  
  showModal(modalDialog(
    title = "Building WGCNA network",
    easyClose = FALSE,
    footer = NULL
  ))
  
  hub.ds$plot_wgcna_network <- FALSE
  hub.ds$wgcna_hub_num <- as.integer(input$hub_wgcna_hub_num)
  
  genes_to_display <- hub.ds$hub_gene_info$Gene[
    hub.ds$hub_gene_info$Connectivity > con_mm_cutoff()
  ]
  genes_to_label <- head(genes_to_display, hub.ds$wgcna_hub_num)
  
  print("WGCNA network node: ")
  print(genes_to_display)
  
  selected_TOM <- hub.ds$modTOM[genes_to_display, genes_to_display, drop = FALSE]
  selected_node_attr <- hub.ds$wgcna_hubgene_df[genes_to_display, , drop = FALSE]
  
  cyt = WGCNA::exportNetworkToCytoscape(selected_TOM, weighted = TRUE, threshold = 0, nodeAttr = selected_node_attr)
  
  hub.ds$wgcna_edge_df <- cyt[[1]]
  hub.ds$wgcna_node_df <- cyt[[2]]
  
  g <- igraph::graph_from_data_frame(
    d = hub.ds$wgcna_edge_df[, c("fromNode", "toNode", "weight")],
    directed = FALSE, vertices = data.frame(name = genes_to_display)
  )
  
  node_info <- data.frame(
    gene = igraph::V(g)$name,
    degree = as.numeric(igraph::degree(g))
  )
  
  wgcna_g <- tidygraph::as_tbl_graph(g) %>%
    tidygraph::activate(nodes) %>%
    dplyr::left_join(node_info, by = c("name" = "gene")) %>%
    dplyr::left_join(selected_node_attr, by = c("name" = "gene")) %>%
    dplyr::left_join(hub.ds$hub_gene_info %>% dplyr::select(Gene, Connectivity), by = c("name" = "Gene")) %>%
    dplyr::mutate(label = ifelse(name %in% genes_to_label, name, ""), MM = absMM, GS = absGS)
  
  hub.ds$wgcna_g <- wgcna_g
  
  isolate(hub_wgcna_summary_saved(list(
    kind = "wgcna", module = hub.ds$hub_module, trait = hub.ds$hub_trait,
    genes = nrow(hub.ds$hub_gene_info), connectivity_percent = as.numeric(input$hub_top_cut),
    connectivity_selected = length(genes_to_display),
    requested_labels = as.integer(input$hub_wgcna_hub_num),
    nodes = igraph::vcount(g), edges = igraph::ecount(g),
    labels = sum(wgcna_g %>% tidygraph::activate(nodes) %>% dplyr::pull(label) != "")
  )))
  
  hub.ds$plot_wgcna_network <- TRUE
  
  removeModal()
})

# mm vs ppi degree
ppi_network <- reactive({
  req(hub.ds$ppi_hub_gene_info, input$hub_ppi_level)
  
  showModal(modalDialog(
    title = "Building PPI network",
    easyClose = FALSE,
    footer = NULL
  ))
  
  on.exit(removeModal(), add = TRUE)
  
  result <- generate_ppi_network(exp.ds, hub.ds$ppi_hub_gene_info, input$hub_ppi_level)
  
  result
})

observe({
  req(hub.ds$ppi_hub_gene_info, input$hub_ppi_degree_percent)
  
  hub.ds$plot_connect_ppi <- FALSE
  
  ppi <- ppi_network()
  node_info <- ppi$node_info
  
  df <- hub.ds$ppi_hub_gene_info %>%
    dplyr::left_join(node_info, by = c("Gene" = "gene"))
  df$degree[is.na(df$degree)] <- 0
  
  top_connect <- df$Gene[df$Connectivity > con_mm_cutoff()]
  
  n_top <- ceiling(nrow(df) * as.numeric(input$hub_ppi_degree_percent) / 100)
  
  top_ppi <- df %>%
    dplyr::filter(degree > 0) %>%
    dplyr::slice_max(order_by = degree, n = n_top, with_ties = TRUE) %>%
    dplyr::pull(Gene)
  
  top_both <- base::intersect(top_connect, top_ppi)
  
  df$type <- "Other"
  df$type[df$Gene %in% top_connect] <- "Top Connectivity"
  df$type[df$Gene %in% top_ppi] <- "Top Degree"
  df$type[df$Gene %in% top_both] <- "Top Connectivity & Degree"
  
  hub.ds$ppi_list <- ppi
  isolate(hub_ppi_summary_saved(list(
    kind = "ppi", module = hub.ds$hub_module, trait = hub.ds$hub_trait,
    genes = nrow(hub.ds$hub_gene_info), connectivity_percent = as.numeric(input$hub_top_cut),
    connectivity_selected = length(unique(top_connect)),
    confidence = as.numeric(input$hub_ppi_level), degree_percent = as.numeric(input$hub_ppi_degree_percent),
    degree_selected = length(unique(top_ppi)), overlap = length(unique(top_both))
  )))
  hub.ds$connect_ppi_df <- df
  hub.ds$connect_ppi_meta <- list(
    module = hub.ds$hub_module,
    conn_cut = unname(con_mm_cutoff()),
    conn_pct = as.numeric(input$hub_top_cut),
    deg_cut = if (length(top_ppi)) min(df$degree[df$Gene %in% top_ppi]) else NA_real_,
    deg_pct = as.numeric(input$hub_ppi_degree_percent),
    score = as.numeric(input$hub_ppi_level),
    version = isolate(input$hub_string_version)
  )
  hub.ds$plot_connect_ppi <- TRUE
})

## plot ####
# Shared look for the hub-gene scatter plots: hub genes in the module colour
# (dark red when that colour is too light to see), everything else in grey.
hub_point_colour <- function(module) {
  rgb <- tryCatch(grDevices::col2rgb(module), error = function(e) NULL)
  if (is.null(rgb) || sum(rgb * c(.299, .587, .114)) > 215) "#B2182B" else module
}
hub_pct <- function(x) paste0(format(x, trim = TRUE, drop0trailing = TRUE), "%")
hub_scatter_theme <- function() {
  theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(colour = "#5B6368", margin = margin(b = 8)),
      legend.title = element_text(face = "bold"),
      legend.key.height = grid::unit(18, "pt"),
      axis.title = element_text(size = 12),
      plot.margin = margin(10, 12, 8, 8)
    )
}

output$hub_connect_mm_dt <- renderDT({
  req(hub.ds$plot_connect_mm)
  
  df <- connect_mm_data()
  rownames(df) <- NULL
  
  df <- df %>%
    dplyr::rename(
      "Intramodular Connectivity (kWithin)" = Connectivity,
      "MM" = AbsMM,
      "GS" = AbsGS,
      "Highlight Status" = Group
    )

  df_update <- sapply(df, is.numeric)
  df[df_update] <- round(df[df_update], 2)
  
  datatable(df, class = 'compact norap', selection = "none", rownames = FALSE, 
            # filter = list(position = 'top', clear = FALSE, plain = TRUE), 
            options = list(
              pageLength = 5, lengthMenu = c(5, 10, 25), scrollX = TRUE, search = list(regex = TRUE),
              order = list(list(2, "desc"), list(3, "desc")),
              columnDefs = list(
                list(targets = "_all", className = "dt-left")
              )    
            )
  )
})

output$hub_connect_ppi_dt <- renderDT({
  req(hub.ds$connect_ppi_df)
  df <- hub.ds$connect_ppi_df

  df <- df %>%
    dplyr::select(Gene, Connectivity, degree, everything()) %>%
    dplyr::rename(
      "Intramodular Connectivity (kWithin)" = Connectivity,
      "MM" = AbsMM,
      "GS" = AbsGS,
      "PPI Degree" = degree,
      "Type" = type
    )
  
  df_update <- sapply(df, is.numeric)
  df[df_update] <- round(df[df_update], 2)
  
  datatable(df, class = 'compact norap', selection = "none", rownames = FALSE, 
            # filter = list(position = 'top', clear = FALSE, plain = TRUE), 
            options = list(
              pageLength = 5, lengthMenu = c(5, 10, 25), scrollX = TRUE, search = list(regex = TRUE),
              order = list(list(1, "desc"), list(2, "desc")),
              columnDefs = list(
                list(targets = "_all", className = "dt-left")
              )    
            )
  )
})

observeEvent(input$hub_step6_2, {
  updateTabItems(session, "steps", "function")
  print("Step 6 button clicked, proceed to 6_Functional Enrichment Analysis.")
})

hub_active_summary <- reactive({
  same_number <- function(a, b) {
    length(a) == 1L &&
      length(b) == 1L &&
      is.finite(a) &&
      is.finite(b) &&
      a == b
  }

  if (identical(input$hub_choose, "mm_gs")) {
    if (!isTRUE(hub.ds$select_hubgene)) return(NULL)

    result <- hub_mm_summary_saved()

    if (is.null(result) ||
        !same_number(result$mm_cut, as.numeric(input$hub_MMcut)) ||
        !same_number(result$gs_cut, as.numeric(input$hub_GScut))) {
      return(NULL)
    }

  } else if (identical(input$hub_choose, "hub")) {

    if (input$hub_network_choose %in% c("connect_mm", "wgcna_network")) {
      if (!isTRUE(hub.ds$plot_wgcna_network)) return(NULL)

      result <- hub_wgcna_summary_saved()

      if (is.null(result) ||
          !same_number(
            result$requested_labels,
            as.numeric(input$hub_wgcna_hub_num)
          )) {
        return(NULL)
      }

    } else {
      if (!isTRUE(hub.ds$plot_connect_ppi)) return(NULL)

      result <- hub_ppi_summary_saved()

      if (is.null(result) ||
          !same_number(result$confidence, as.numeric(input$hub_ppi_level)) ||
          !same_number(
            result$degree_percent,
            as.numeric(input$hub_ppi_degree_percent)
          )) {
        return(NULL)
      }
    }

    if (!same_number(
      result$connectivity_percent,
      as.numeric(input$hub_top_cut)
    )) {
      return(NULL)
    }

  } else {
    return(NULL)
  }

  if (!identical(result$module, input$hub_module) ||
      !identical(result$trait, input$hub_trait)) {
    return(NULL)
  }

  result
})

# Render the selected summary in the left column.
output$hub_sidebar_summary <- renderUI({
  result <- hub_active_summary()
  if (is.null(result)) return(NULL)

  item <- function(label, value) {
    tags$p(tags$strong(paste0(label, ": ")), value)
  }

  content <- tagList(
    item("Module", result$module),
    item("Trait", result$trait),
    item("Genes in module", result$genes)
  )

  if (identical(result$kind, "mm_gs")) {
    title <- "MM–GS summary"

    content <- tagList(
      content,
      item("|MM| threshold", paste0("≥ ", result$mm_cut)),
      item("|GS| threshold", paste0("≥ ", result$gs_cut)),
      item("Selected genes", result$selected)
    )

  } else {
    content <- tagList(
      content,
      item(
        "Connectivity selection",
        paste0("Top ", result$connectivity_percent, "%")
      ),
      item("Selected by connectivity", result$connectivity_selected)
    )

    if (identical(result$kind, "wgcna")) {
      title <- "WGCNA network summary"

      content <- tagList(
        content,
        item("Network nodes", result$nodes),
        item("Network edges", result$edges),
        item("Labeled genes", result$labels)
      )

    } else {
      title <- "Connectivity–PPI summary"

      content <- tagList(
        content,
        item("STRING confidence", paste0("≥ ", result$confidence)),
        item(
          "PPI degree selection",
          paste0("Top ", result$degree_percent, "%")
        ),
        item("Selected by PPI degree", result$degree_selected),
        item("Top connectivity & degree", result$overlap)
      )
    }
  }

  div(
    class = "analysis-summary",
    tags$h3(title),
    content,
    tags$p(
      class = "analysis-summary-note",
      "Settings and counts for the current results."
    )
  )
})

# Show the next-step button after the corresponding results are ready.
observe({
  shinyjs::toggle(
    "hub_step6_ui",
    condition = !is.null(hub_active_summary())
  )
})
#####################
# download ####
observeEvent(input$hub_gsmm_run, {
  output$hub_download2 <- downloadHandler(
    filename = function() {
      paste("05_kMEhub.csv")
    },
    content = function(file) {
      
      df <- hub.ds$hubgene_filter
      df$Gene <- rownames(df)
      df <- df %>%
        dplyr::select(MM, GS, Gene) %>%
        dplyr::rename(
          "Module Membership (MM)" = MM,
          "Gene Significance (GS)" = GS
        )
        
      numeric_cols <- sapply(df, is.numeric)
      df[numeric_cols] <- round(df[numeric_cols], 2)
      write.table(x = df, file = file, sep = ",", quote = FALSE, row.names = FALSE)
    }
  ) 
})

observeEvent(input$hub_run, {
  output$hub_download7 <- downloadHandler(
    filename = function() {
      paste("05_ConnetMM.csv")
    },
    content = function(file) {
      
      df <- connect_mm_data()
      rownames(df) <- NULL
      
      df <- df %>%
        dplyr::rename(
          "Intramodular Connectivity (kWithin)" = Connectivity,
          "MM" = AbsMM,
          "GS" = AbsGS,
          "Highlight Status" = Group
        )

      df_update <- sapply(df, is.numeric)
      df[df_update] <- round(df[df_update], 2)
      
      write.table(x = df, file = file, sep = ",", quote = FALSE, row.names = FALSE)
    }
  ) 
  
  output$hub_download8 <- downloadHandler(
    filename = function() {
      paste("05_ConnetPPI.csv")
    },
    content = function(file) {
      
      df <- hub.ds$connect_ppi_df
      
      df <- df %>%
        dplyr::select(Gene, Connectivity, degree, everything()) %>%
        dplyr::rename(
          "Intramodular Connectivity (kWithin)" = Connectivity,
          "MM" = AbsMM,
          "GS" = AbsGS,
          "PPI Degree" = degree,
          "Type" = type
        )
      
      df_update <- sapply(df, is.numeric)
      df[df_update] <- round(df[df_update], 2)
      
      write.table(x = df, file = file, sep = ",", quote = FALSE, row.names = FALSE)
    }
  ) 
})
###################
## information ####
addPopover(
  id = "kmecut",
  options = list(
    content = paste0(
      "Filters genes by their correlation with the module eigengene. 
      Higher values select genes that better represent the module."
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)

addPopover(
  id = "gscut",
  options = list(
    content = paste0(
      "Filters genes by their association with the selected trait. 
      Higher values select genes more strongly associated with the trait."
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)

addPopover(
  id = "thres",
  options = list(
    content = paste0(
      "Weight refers to the connectivity between all genes in the gene module",br(),
      "you can select the appropriate weight threshold based on the 
      weight of the gene module you are interested in."
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)


##################################################################
## figures (toolbar export via Server/plot_export.R)

plot_export_register(
  input, output, session, "gsmm", "hub_gs2mmplot",
  draw = function(o) {
    req(hub.ds$hubgene_plot, hub.ds$select_hubgene)
    df <- hub.ds$hubgene_plot
    sel <- df[df$color != "grey", , drop = FALSE]
    # label the selected genes (red points); cap at 40, strongest |MM| + |GS| first
    lab <- head(sel[order(-(sel$absMM + sel$absGS)), , drop = FALSE], 40)
    ggplot(df, aes(x = absMM, y = absGS)) +
      geom_vline(xintercept = hub.ds$MMcut, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
      geom_hline(yintercept = hub.ds$GScut, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
      geom_smooth(method = "lm", formula = y ~ x, color = "royalblue", fill = "grey85", linewidth = 0.8) +
      geom_point(data = df[df$color == "grey", , drop = FALSE], fill = "grey80",
                 shape = 21, color = "grey35", size = 2, stroke = 0.3) +
      geom_point(data = sel, aes(fill = color), shape = 21, color = "black", size = 2.4, stroke = 0.4) +
      ggrepel::geom_text_repel(
        data = lab, aes(label = Gene), size = 3.2, fontface = "italic", colour = "black",
        max.overlaps = Inf, seed = 123, box.padding = 0.35, point.padding = 0.2,
        min.segment.length = 0, segment.size = 0.25, segment.colour = "grey40"
      ) +
      labs(
        x = paste0("|MM| in ", hub.ds$gs_mm_module, " module"),
        y = paste0("|GS| for ", hub.ds$gs_mm_trait),
        title = "Module membership vs. gene significance",
        subtitle = paste0("cor = ", signif(hub.ds$hubgene_cor, 2), ", p = ", signif(hub.ds$hubgene_corp, 2),
                          "  |  ", nrow(sel), " genes with |MM| \u2265 ", hub.ds$MMcut,
                          " and |GS| \u2265 ", hub.ds$GScut,
                          if (nrow(sel) > nrow(lab)) paste0(" (top ", nrow(lab), " labeled)") else "")
      ) +
      theme_prism(border = TRUE, base_size = 11) +
      theme(legend.position = "none",
            plot.title = element_text(size = 13, hjust = 0.5),
            plot.subtitle = element_text(size = 9.5, hjust = 0.5, face = "plain", colour = "grey30"),
            plot.margin = margin(8, 12, 8, 8)) +
      scale_fill_identity()
  },
  filename = "05_GSMMPlot"
)

plot_export_register(
  input, output, session, "connect_mm", "hub_connect_mm_plot",
  draw = function(o) {
    req(hub.ds$plot_connect_mm)
    df <- connect_mm_data()
    module <- hub.ds$hub_module
    cut <- unname(con_mm_cutoff())
    top_pct <- as.numeric(input$hub_top_cut)

    lv <- c("High", "Other")
    df$cat <- factor(ifelse(df$Group == levels(df$Group)[1], "High", "Other"), levels = lv)
    n <- c(High = sum(df$cat == "High"), Other = sum(df$cat == "Other"))
    labs_lv <- c(High = sprintf("Top %s connectivity (n = %d)", hub_pct(top_pct), n[["High"]]),
                 Other = sprintf("Other (n = %d)", n[["Other"]]))
    df <- df[order(df$cat, decreasing = TRUE), ]  # grey first, hub genes on top

    ok <- is.finite(df$AbsMM) & is.finite(df$Connectivity)
    r <- if (sum(ok) > 2) stats::cor(df$AbsMM[ok], df$Connectivity[ok]) else NA_real_
    sub <- sprintf("%s module \u00b7 %d genes \u00b7 %d high-connectivity genes%s",
                   module, nrow(df), n[["High"]],
                   if (is.finite(r)) sprintf(" \u00b7 r = %.2f", r) else "")

    top <- df[df$cat == "High", , drop = FALSE]
    top <- head(top[order(-top$Connectivity), , drop = FALSE], 30)  # label at most 30 hub genes

    p <- ggplot(df, aes(x = AbsMM, y = Connectivity))
    if (is.finite(cut)) {
      p <- p + geom_hline(yintercept = cut, linetype = "dashed", colour = "#7A8288", linewidth = 0.5) +
        annotate("text", x = -Inf, y = cut, label = paste0("Top ", hub_pct(top_pct), " connectivity"),
                 hjust = -0.05, vjust = -0.6, size = 3.3, colour = "#5B6368")
    }
    p +
      geom_point(aes(shape = cat, fill = cat, colour = cat, size = cat), stroke = 0.5) +
      ggrepel::geom_text_repel(
        data = top, aes(label = Gene), size = 3.2, fontface = "italic", colour = "black",
        min.segment.length = 0, segment.colour = "#5B6368", segment.size = 0.3,
        box.padding = 0.5, point.padding = 0.3, max.overlaps = Inf, seed = 123, show.legend = FALSE
      ) +
      scale_shape_manual(values = c(High = 23, Other = 21), labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_fill_manual(values = c(High = hub_point_colour(module), Other = "#D3D6D9"),
                        labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_colour_manual(values = c(High = "black", Other = "#BFC3C7"),
                          labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_size_manual(values = c(High = 3.2, Other = 1.9), labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_y_continuous(expand = expansion(mult = c(0.04, 0.12))) +
      scale_x_continuous(expand = expansion(mult = c(0.03, 0.06))) +
      labs(
        title = "Intramodular connectivity vs. module membership",
        subtitle = sub,
        x = sprintf("|MM| in %s module", module),
        y = sprintf("Intramodular connectivity (kWithin), %s module", module)
      ) +
      hub_scatter_theme()
  },
  filename = function() paste0("05_ConnectMMPlot_", hub.ds$hub_module)
)

plot_export_register(
  input, output, session, "wgcna_net", "hub_wgcna_network_plot",
  draw = function(o) {
    req(hub.ds$plot_wgcna_network, hub.ds$wgcna_g)
    if (igraph::gorder(hub.ds$wgcna_g) == 0) {
      return(
        ggplot() +
          annotate("text", x = 0.5, y = 0.5,
                   label = "No nodes left after degree filtering.\nTry lowering Degree Threshold.",
                   size = 6) +
          theme_void()
      )
    }
    num <- sum(hub.ds$wgcna_g %>% tidygraph::activate(nodes) %>% dplyr::pull(label) != "")
    set.seed(123)  # same force-directed layout on screen and in the download
    ggraph(hub.ds$wgcna_g, layout = "fr") +
      geom_edge_link(alpha = 0.3, colour = "grey8") +
      geom_node_point(aes(size = Connectivity, fill = GS, alpha = MM), shape = 21, colour = "black") +
      ggplot2::scale_size_continuous(range = c(4, 12), name = "Connectivity") +
      geom_node_text(aes(label = label), repel = TRUE, size = as.numeric(input$hub_wgcna_tex_size), seed = 123) +
      scale_fill_gradient(low = "grey40", high = "#66C6FF") +
      theme_void(base_size = 14) +
      labs(title = "WGCNA network of module genes", subtitle = paste("Top", num, "hub genes labeled"))
  },
  filename = "05_Hubwgcnanetwork"
)

plot_export_register(
  input, output, session, "connect_ppi", "hub_connect_ppi_plot",
  draw = function(o) {
    req(hub.ds$plot_connect_ppi, hub.ds$connect_ppi_df)
    df <- hub.ds$connect_ppi_df
    meta <- hub.ds$connect_ppi_meta
    module <- if (!is.null(meta$module)) meta$module else hub.ds$hub_module
    pct <- hub_pct

    # Categories: hub genes (both) first, then each single criterion, then the rest.
    lv <- c("Top Connectivity & Degree", "Top Connectivity", "Top Degree", "Other")
    n <- vapply(lv, function(l) sum(df$type == l), integer(1))
    labs_lv <- c(
      sprintf("Hub genes: high in both (n = %d)", n[1]),
      sprintf("High connectivity only (n = %d)", n[2]),
      sprintf("High PPI degree only (n = %d)", n[3]),
      sprintf("Other (n = %d)", n[4])
    )
    names(labs_lv) <- lv
    df$type <- factor(df$type, levels = lv)
    df <- df[order(df$type, decreasing = TRUE), ]  # draw "Other" first, hub genes on top

    # Hub genes use the module colour (fallback when it is too light to see).
    hub_col <- hub_point_colour(module)
    fills <- c("Top Connectivity & Degree" = hub_col, "Top Connectivity" = "#4C78A8",
               "Top Degree" = "#8DB255", "Other" = "#D3D6D9")
    edges <- c("Top Connectivity & Degree" = "black", "Top Connectivity" = "#4C78A8",
               "Top Degree" = "#6E9440", "Other" = "#BFC3C7")
    shapes <- c("Top Connectivity & Degree" = 23, "Top Connectivity" = 25,
                "Top Degree" = 24, "Other" = 21)
    sizes <- c("Top Connectivity & Degree" = 3.6, "Top Connectivity" = 2.4,
               "Top Degree" = 2.4, "Other" = 1.9)

    max_deg <- max(c(df$degree, 1), na.rm = TRUE)
    y_breaks <- unique(round(pretty(c(0, max_deg))))
    y_breaks <- y_breaks[y_breaks == floor(y_breaks)]
    score_txt <- if (!is.null(meta$score) && is.finite(meta$score))
      sprintf("confidence \u2265 %.1f", meta$score / 1000) else NULL
    ver_txt <- if (!is.null(meta$version) && nzchar(meta$version)) paste0("STRING v", meta$version) else "STRING"
    y_lab <- paste0("PPI degree (", paste(c(ver_txt, score_txt), collapse = ", "), ")")

    hub <- df[df$type == "Top Connectivity & Degree", , drop = FALSE]
    p <- ggplot(df, aes(x = Connectivity, y = degree))

    if (!is.null(meta$conn_cut) && is.finite(meta$conn_cut)) {
      p <- p + geom_vline(xintercept = meta$conn_cut, linetype = "dashed", colour = "#7A8288", linewidth = 0.5) +
        annotate("text", x = meta$conn_cut, y = Inf, label = paste0("Top ", pct(meta$conn_pct), " connectivity"),
                 hjust = 1.05, vjust = 1.6, size = 3.3, colour = "#5B6368")
    }
    if (!is.null(meta$deg_cut) && is.finite(meta$deg_cut)) {
      p <- p + geom_hline(yintercept = meta$deg_cut - 0.5, linetype = "dashed", colour = "#7A8288", linewidth = 0.5) +
        annotate("text", x = -Inf, y = meta$deg_cut - 0.5, label = paste0("Top ", pct(meta$deg_pct), " PPI degree"),
                 hjust = -0.05, vjust = -0.6, size = 3.3, colour = "#5B6368")
    }

    p <- p +
      geom_point(aes(shape = type, fill = type, colour = type, size = type), stroke = 0.5) +
      ggrepel::geom_text_repel(
        data = hub, aes(label = Gene), size = as.numeric(input$hub_connect_ppi_text),
        fontface = "italic", colour = "black", min.segment.length = 0, segment.colour = "#5B6368",
        segment.size = 0.3, box.padding = 0.6, point.padding = 0.35, max.overlaps = Inf,
        seed = 123, show.legend = FALSE
      ) +
      scale_shape_manual(values = shapes, labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_fill_manual(values = fills, labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_colour_manual(values = edges, labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_size_manual(values = sizes, labels = labs_lv, drop = FALSE, name = "Gene category") +
      scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.04, 0.12))) +
      scale_x_continuous(expand = expansion(mult = c(0.03, 0.08))) +
      labs(
        title = "Hub genes by co-expression connectivity and PPI degree",
        subtitle = sprintf("%s module \u00b7 %d genes \u00b7 %d hub genes", module, nrow(df), n[1]),
        x = sprintf("Intramodular connectivity (kWithin), %s module", module),
        y = y_lab
      ) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(colour = "#5B6368", margin = margin(b = 8)),
        legend.title = element_text(face = "bold"),
        legend.key.height = grid::unit(18, "pt"),
        axis.title = element_text(size = 12),
        plot.margin = margin(10, 12, 8, 8)
      )
    p
  },
  filename = "05_ConnectPPI_Plot"
)
