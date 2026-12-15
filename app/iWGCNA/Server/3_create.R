# Server
cre_power_summary_saved <- reactiveVal(NULL)
cre_network_summary_saved <- reactiveVal(NULL)
output$cre_power_summary <- renderUI({ cre_power_summary_saved() })
output$cre_network_summary <- renderUI({ cre_network_summary_saved() })
cre_network_name <- function(value) {
  unname(c(unsigned = "Unsigned", signed = "Signed", `signed hybrid` = "Signed hybrid")[value])
}

# 3a and 3b share one page: collapse/expand the step cards from the server.
cre_cards <- function(open = character(), close = character()) {
  js <- c(
    sprintf("$('#%s').addClass('is-open').find('.analysis-collapse-toggle').attr('aria-expanded', true);", open),
    sprintf("$('#%s').removeClass('is-open').find('.analysis-collapse-toggle').attr('aria-expanded', false);", close)
  )
  shinyjs::runjs(paste(js, collapse = "\n"))
}
# Demo data: default to power = 10, the value used in the published study
# (GSE15459, unsigned network), whatever the scale-free fit recommends.
cre_demo_power <- function() {
  isTRUE(input$demo_on) && identical(networktype(), "unsigned")
}
# Demo data with the default settings: load the precomputed results in Demo/
# (demo_sft, demo_net, demo_kwithin, demo_tom) instead of recomputing them.
# They match a fresh run on Linux/OpenBLAS to floating-point precision.
# step = "sft" checks the data and network type; step = "net" also checks the
# network settings (power 10, minimum module size 30, merge height 0.25, one block).
cre_demo_cache <- function(step = c("sft", "net")) {
  step <- match.arg(step)
  if (!isTRUE(input$demo_on) || is.null(exp.ds$table2)) return(FALSE)
  sample_path <- "Demo/demo_sample_ids.RDS"
  ok <- identical(input$normalized_method, "raw") &&
    isFALSE(input$low_expression_filter) &&
    identical(input$gene_selection, "all") &&
    ncol(exp.ds$table2) == 21653L &&
    identical(networktype(), "unsigned") &&
    file.exists(sample_path) &&
    identical(rownames(exp.ds$table2), readRDS(sample_path))
  if (ok && step == "net") {
    ok <- isTRUE(power() == 10) && isTRUE(mms() == 30) && isTRUE(mch() == 0.25) &&
      isTRUE(mbs() >= ncol(exp.ds$table2)) &&
      all(file.exists(file.path("Demo", c("demo_net.RDS", "demo_kwithin.RDS", "demo_tom.RDS"))))
  }
  isTRUE(ok)
}
cre_demo_notice <- function() {
  showNotification(
    tagList(icon("circle-info"), " Demo settings match. Loading precomputed results."),
    type = "message", duration = 10, closeButton = TRUE
  )
}
cre_view_choices <- function(network = FALSE) {
  ch <- c("Soft-threshold plot" = "sft", "Soft-threshold table" = "sft_table")
  if (network) ch <- c(ch, "Dendrogram" = "dendro", "TOM heatmap" = "tom",
                       "Module bar plot and table" = "barplot")
  ch
}

##################################################################
# step 1 : Calculate Soft threshold ####
networktype = eventReactive(input$cre_run,{
  as.character(input$Networktype)
})

rscut = eventReactive(input$cre_run ,{
  as.numeric(input$cutoff)
})

mbs = eventReactive(input$cre_run,{
  as.numeric(input$reserved_gene_num)
})

observeEvent(input$cre_run, {
  
  if (is.null(exp.ds$data) || anyNA(exp.ds$data)){
    shinyalert("Please upload a file", type = "warning")
    updateTabItems(session, "steps", "upload")
    return()
  }
  
  if(is.null(exp.ds$table2)){
    shinyalert("Please preprocess the data", type = "warning")
    updateTabItems(session, "steps", "preprocessing")
    return()
  }
  
  # Hide prior completion controls before evaluating a new set of parameters.
  shinyjs::hide("cre_power_summary_ui")
  shinyjs::hide("cre_network_summary_ui")
  shinyjs::hide("cre_net_settings")
  shinyjs::hide("step4_ui")
  shinyjs::hide("step6_ui")
  cre_power_summary_saved(NULL)
  cre_network_summary_saved(NULL)
  exp.ds$sft = list()
  
  showModal(modalDialog(
    title = "Evaluating soft-threshold powers",
    easyClose = FALSE,
    footer = NULL,
    div(id = "creat_step1", tags$p("Calculating scale-free fit for each power…")),
    div(id = "creat_step2", shinyjs::hidden(tags$p("Drawing plots…")))
  ))
  
  print(networktype())
  
  if (cre_demo_cache("sft")) {
    print("Loading precomputed Demo sft")
    cre_demo_notice()
    exp.ds$sft <- readRDS("Demo/demo_sft.RDS")
  } else {
    power <- c(c(1:10), seq(from = 12, to = 30, by = 2))
    exp.ds$sft <- WGCNA::pickSoftThreshold(
      exp.ds$table2, powerVector = power, networkType = networktype(),
      RsquaredCut = rscut(), verbose = 5, blockSize = mbs())
  }
    
  sft.data <- exp.ds$sft$fitIndices
  sft.data$signed_R2 <- -sign(sft.data$slope) * sft.data$SFT.R.sq
  exp.ds$sft.data <- sft.data
  
  shinyjs::show("creat_step2")
  ## infobox4 for Recommend power
  eligible <- is.finite(sft.data$signed_R2) & sft.data$slope < 0 & sft.data$signed_R2 > rscut()
  
  exp.ds$recommended_power <- if (any(eligible)) {
    min(sft.data$Power[eligible])
  } else {
    NA_real_
  }
  
  output$recommend <- renderUI({
    power <- exp.ds$recommended_power
    summaryBox::summaryBox(
      "Recommended power",
      if (is.na(power)) "No power meets the cutoff" else as.character(power),
      width = 12, icon = "fas fa-clipboard-list", style = if (is.na(power)) "warning" else "success"
    )
  })
  
  
  ## Show sft table 
  output$cre_sfttab = renderReactable({
    if(is.null(exp.ds$table2)){return()}
    if(length(exp.ds$sft) == 0){return()}
    
    df <- exp.ds$sft.data
    power_estimate <- exp.ds$recommended_power
    
    # 確保df的所有row都是num
    numeric_columns <- sapply(df, is.numeric)
    df[numeric_columns] <- lapply(df[numeric_columns], round, digits = 2)    
    
    reactable(
      df, bordered = TRUE, striped = TRUE, paginateSubRows = TRUE, showPageSizeOptions = TRUE, 
      pageSizeOptions = c(5, 10, 20), defaultPageSize = 10, searchable = TRUE, 
      rowClass = function(index) {
        
        if (!is.na(power_estimate) && df[index, "Power"] == power_estimate) {
          "highlight"
        } else if (!is.na(power_estimate) && df[index, "Power"] >= power_estimate) {
          "bold"
        }
      },
      columns = list(
        Power = colDef(
          style = function(value) {
            if (!is.na(power_estimate) && value >= power_estimate) {
              color <- "#17a2b8"
            } else {
              color <- "#000"
            }
            list(color = color)
          }
        )
      )
    )
  })
  
  output$powerselect_ui <- renderUI({
    use_demo_net <- cre_demo_power()
    
    if(use_demo_net){
      power <- 10
    } else if (is.finite(exp.ds$recommended_power)) {
      power <- exp.ds$recommended_power
    } else {
      power <- 1
    }
    sliderInput(
      inputId = "powerselect",
      label = "Soft-threshold power (β)",
      min = 1, max = 33,
      value = power,
      step = 1, width = "100%"
    )
  })
  
  output$powerselect_hint <- renderUI({
    recommended <- exp.ds$recommended_power
    
    use_demo_net <- cre_demo_power()
    
    hint <- if (use_demo_net) {
      paste0(
        if (length(recommended) == 1L && is.finite(recommended))
          paste0("The scale-free fit recommends power = ", recommended, ". ") else "",
        "This demo uses power = 10 to match the published study. ",
        "You may select a different value."
      )
    } else if (
      length(recommended) == 1L && is.finite(recommended)
    ) {
      paste0("Recommended power: ", recommended, ". You may select a different value.")
    } else {
      paste0(
        "No evaluated power meets the cutoff. ",
        "The slider starts at 1 as a placeholder; ",
        "review the evaluation plots and select an appropriate power."
      )
    }
    
    tags$p(class = "analysis-hint", hint)
  })
  
  cre_power_summary_saved(tagList(
    tags$p(tags$strong("Network type: "), cre_network_name(networktype())),
    tags$p(tags$strong("R² cutoff: "), rscut()),
    tags$p(tags$strong("Recommended power: "),
           if (is.finite(exp.ds$recommended_power)) exp.ds$recommended_power else "No power meets the cutoff"),
    tags$p(class = "analysis-summary-note", "Settings used for this completed evaluation.")
  ))
  shinyjs::show("cre_power_summary_ui")
  shinyjs::show("cre_download_2")
  # These outputs sit in collapsible cards; keep them current while collapsed.
  for (id in c("recommend", "powerselect_ui", "powerselect_hint")) {
    outputOptions(output, id, suspendWhenHidden = FALSE)
  }
  shinyjs::hide("cre_empty_ui")
  shinyjs::show("cre_net_settings")
  updatePrettyRadioButtons(session, "cre_view", choices = cre_view_choices(FALSE),
                           selected = "sft", inline = TRUE,
                           prettyOptions = list(status = "info", fill = TRUE))
  cre_cards(open = c("cre_step3", "cre_step4", "cre_step5"), close = c("cre_step1", "cre_step2"))
  removeModal()
})

##################################################################
# step 2 : Module identification ####
power = eventReactive(input$cre_run2,{
  as.numeric(input$powerselect)
})
mms = eventReactive(input$cre_run2,{
  as.numeric(input$minMsize)
})
mch = eventReactive(input$cre_run2,{
  as.numeric(input$mch)
})
tomtype = eventReactive(input$cre_run2,{
  # as.character(input$TOMtype)
  if(networktype() == "unsigned") {
    return("unsigned")  
  } else if (networktype() == "signed" || networktype() == "signed hybrid") {
    return ("signed")
  }
})

observe({
  req(input$reserved_gene_num)
  Max <- as.numeric(input$reserved_gene_num)
  Min <- if (Max < 100) Max else 100
  Value <- if (Max < 600) Max else 600
  updateSliderInput(session, "cre_tom_num", max = Max, min = Min, value = Value)
})

observeEvent(input$cre_run2, {
  if(is.null(exp.ds$table2)){
    shinyalert("Please preprocess the data", type = "warning")
    updateTabItems(session, "steps", "preprocessing")
    return()
  }
  
  if(is.null(power())){
    shinyalert("Please complete the calculate Power step before proceeding", type = "warning")
    updateTabItems(session, "steps", "create")
    return()
  }
  
  if (length(power()) != 1L || !is.finite(power()) || power() < 1) {
    shinyalert("Please select a valid soft-threshold power", type = "warning")
    return()
  }
  shinyjs::hide("cre_network_summary_ui")
  shinyjs::hide("step4_ui")
  shinyjs::hide("step6_ui")
  cre_network_summary_saved(NULL)
  print("Creat_module_btn is clicked!!")
  
  showModal(modalDialog(
    title = "Constructing the network",
    easyClose = FALSE,
    footer = NULL,
    div(id = "creat_step1", tags$p("Building the network and detecting modules…")),
    div(id = "creat_step2", shinyjs::hidden(tags$p("Analyzing results and drawing plots…")))
  ))
  
  exp.ds$plot_tomhm <- FALSE
  
  # 確保所有 datExpr 的列都是數值類型
  datExpr <- as.data.frame(lapply(exp.ds$table2, as.numeric))
  
  print(power())
  print(mms())
  print(mch())
  print(networktype())
  print(tomtype())
  print(mbs())
  
  use_demo_net <- cre_demo_cache("net")
  if (use_demo_net) {
    print("Loading precomputed Demo network")
    cre_demo_notice()
    exp.ds$net <- readRDS("Demo/demo_net.RDS")
  } else {
    print("Building network")
    tom_path <- file.path(data_folder$folder_path, "TOM")
    
    cor <- WGCNA::cor
    exp.ds$net <- WGCNA::blockwiseModules(
      exp.ds$table2, maxBlockSize = mbs(), networkType = networktype(), TOMType = tomtype(), 
      minModuleSize = mms(), power = power(), mergeCutHeight = mch(),
      numericLabels = TRUE, verbose = 3, saveTOMs = TRUE, saveTOMFileBase = tom_path
    )
    cor <- stats::cor
  }
  
  shinyjs::show("creat_step2")
  
  exp.ds$nSamples = nrow(exp.ds$table2)
  print(table(exp.ds$net$colors))
  
  exp.ds$moduleLabels = exp.ds$net$colors
  exp.ds$moduleColors <- WGCNA::labels2colors(exp.ds$net$colors)
  exp.ds$moduleUnColors <- WGCNA::labels2colors(exp.ds$net$unmergedColors)
  
  exp.ds$MEs = exp.ds$net$MEs
  MEs_num <- as.numeric(sub("ME", "", colnames(exp.ds$MEs)))
  num_to_colcor <- paste0("ME", WGCNA::labels2colors(MEs_num))
  exp.ds$MEs_col <- exp.ds$MEs
  colnames(exp.ds$MEs_col) <- num_to_colcor
  
  exp.ds$Gene2module <- data.frame(
    GID = names(exp.ds$net$colors),
    Module = exp.ds$moduleColors
  )
  rownames(exp.ds$Gene2module) <- NULL
  # print("Gene2module: ")
  # print(head(exp.ds$Gene2module$GID[exp.ds$Gene2module$Module %in% "red"]))
  
  # Save RDS files here
  module_numbers <- as.data.frame(table(exp.ds$moduleColors))
  colnames(module_numbers) <- c("Gene_Module_name","Gene_count")  
  print(head(module_numbers))
  
  module_numbers$Gene_count <- sapply(module_numbers$Gene_Module_name, function(name) {
    paste(exp.ds$Gene2module[exp.ds$Gene2module$Module == name, 1], collapse = ", ")
  })
  exp.ds$module_numbers <- module_numbers
  
  file2_path <- file.path(data_folder$folder_path, "gene_mapping.rds")
  saveRDS(module_numbers, file2_path)
  
  # kWithin
  if (use_demo_net) {
    print("Loading precomputed Demo kWithin")
    df <- readRDS("Demo/demo_kwithin.RDS")
  } else {
    df <- WGCNA::intramodularConnectivity.fromExpr(datExpr = exp.ds$table2, colors = exp.ds$moduleColors, 
                                                   power = power(), networkType = networktype())
  }
  
  connectivity_df <- data.frame(
    Gene = colnames(exp.ds$table2),
    Module = exp.ds$moduleColors,
    df, row.names = NULL
  )
  
  # rank of each gene within its module by kWithin (1 = most connected)
  connectivity_df$Module_size <- as.vector(table(connectivity_df$Module)[connectivity_df$Module])
  connectivity_df$Rank_in_module <- stats::ave(-connectivity_df$kWithin, connectivity_df$Module,
                                               FUN = function(v) rank(v, ties.method = "first"))
  exp.ds$connectivity_df <- connectivity_df
  
  # TOM saved by blockwiseModules (single block), or the precomputed Demo TOM
  if (use_demo_net) {
    print("Loading precomputed Demo TOM")
    exp.ds$TOM <- readRDS("Demo/demo_tom.RDS")
  } else {
    e <- new.env()
    load(exp.ds$net$TOMFiles[1], envir = e)
    exp.ds$TOM <- as.matrix(e$TOM)
  }
  probes = names(exp.ds$table2)
  rownames(exp.ds$TOM) <- probes
  colnames(exp.ds$TOM) <- probes
  
  exp.ds$geneTree = exp.ds$net$dendrograms[[1]]
  
  # plot TOM heatmap
  exp.ds$plot_tomhm <- TRUE
  
  ## show module to gene
  tbl <- table(exp.ds$Gene2module$Module)
  exp.ds$module_tb <- data.frame(Module = paste0(names(tbl), " (", as.vector(tbl), " genes", ")"), module = paste0(names(tbl)))
  
  genes_per_module <- tapply(exp.ds$Gene2module$GID, exp.ds$Gene2module$Module, paste, collapse = ",")
  exp.ds$module_tb$Genes <- genes_per_module[exp.ds$module_tb$module]
  
  cre_network_summary_saved(tagList(
    tags$p(tags$strong("Network type: "), cre_network_name(networktype())),
    tags$p(tags$strong("Soft-threshold power (β): "), power()),
    tags$p(tags$strong("Minimum gene module size: "), mms()),
    tags$p(tags$strong("Gene module merge cut height: "), mch()),
    tags$p(
      tags$strong("Number of modules (excluding grey): "), length(unique(exp.ds$moduleColors)) - 1L
    ),
    tags$p(class = "analysis-summary-note", "Settings used for this completed network construction.")
  ))
  shinyjs::show("cre_network_summary_ui")
  exp.ds$KME <- NULL
  shinyjs::show("cre_download_7")
  shinyjs::show("step4_ui")
  shinyjs::show("step6_ui")
  updatePrettyRadioButtons(session, "cre_view", choices = cre_view_choices(TRUE),
                           selected = "dendro", inline = TRUE,
                           prettyOptions = list(status = "info", fill = TRUE))
  cre_cards(close = c("cre_step3", "cre_step4", "cre_step5"))
  removeModal()
})

## call next step btn
observeEvent(input$step4,{
  updateTabItems(session, "steps", "interested")
  print("Step 4 button clicked, proceed to 4_Gene Group-Trait Association.")
})
observeEvent(input$step6,{
  updateTabItems(session, "steps", "function")
  print("Step 6 button clicked, proceed to 6_Functional Enrichment Analysis.")
})

##################################################################
## download

output$credownload2 <- downloadHandler(
  filename = function() {
    paste("03_SftTable.csv")
  },
  content = function(file) {
    df <- round(exp.ds$sft$fitIndices, digits = 2)
    write.table(x = df, file = file, sep = ",", quote = FALSE)
  }
)

output$credownload7 <- downloadHandler(
  filename = function() "03_Gene2GeneModule.csv",
  content = function(file) {
    req(exp.ds$connectivity_df)
    utils::write.csv(cre_gene_table_csv(exp.ds$connectivity_df), file, row.names = FALSE)
  }
)

output$credownload7_shown <- downloadHandler(
  filename = function() {
    m <- cre_gene_rows()$module
    if (nzchar(m)) paste0("03_Genes_", m, "_module.csv") else "03_Genes_search_result.csv"
  },
  content = function(file) {
    utils::write.csv(cre_gene_table_csv(cre_gene_rows()$rows), file, row.names = FALSE)
  }
)

##################################################################
## show icon info.
# choose R2 cutoff
addPopover(
  id = "Cutoff",
  options = list(
    content = paste0("Set the cut-off value for the scale-free topology model fit (default: 0.9)",
                     br(),
                     "Range : 0.0-1.0"),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)

# select power
# addPopover(
#   id = "ps1",
#   options = list(
#     content = paste0("Choose an appropriate or recommended power."),
#     title = "More information",
#     placement = "right",
#     trigger = "hover",
#     html = TRUE  # Ensure HTML content is parsed
#   )
# )

# select minModuleSize
addPopover(
  id = "mms2",
  options = list(
    content = paste0("The gene module minimum size for gene module detection is set to 30 by default",
                     br(),
                     "If there are not enough genes, they cannot be divided into a gene module"
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)
# select mergeCutHeight  
addPopover(
  id = "mch2",
  options = list(
    content = paste0("Dendrogram cut height for gene module merging.",br(),
                     "By default, the value is 0.25."),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE  # Ensure HTML content is parsed
  )
)

# Network type
addPopover(
  id = "network",
  options = list(
    content = paste0(
      "<b>Unsigned</b>: uses the absolute value of correlations (|cor|^β). Both positive and negative correlations are treated equally.",br(),
      "<b>Signed</b>: keeps the sign of correlation ((1 + cor)/2)^β. Only positive correlations are emphasized.", br(),
      "<b>Signed Hybrid</b>: negative correlations are set to zero; positive ones use ((1 + cor)/2)^β."
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE
  )
)

# TOM type
addPopover(
  id = "tom",
  options = list(
    content = paste0(
      "<b>None</b>: uses adjacency only", br(),
      "<b>Unsigned</b>: ignores the sign of correlation", br(),
      "<b>Signed</b>: considers the correlation sign — positive links reinforce, negative links weaken."
    ),
    title = "More information",
    placement = "right",
    trigger = "hover",
    html = TRUE
  )
)












##################################################################
## figures (toolbar export via Server/plot_export.R)

plot_export_register(
  input, output, session, "sft", "cre_sftplot",
  draw = function(o) {
    req(exp.ds$table2, length(exp.ds$sft) > 0, exp.ds$sft.data)
    p1 <- ggplot(exp.ds$sft.data, aes(Power, signed_R2, label = Power)) +
      geom_point(color = "gray10") +
      ggrepel::geom_text_repel(aes(label = Power), seed = 1) +
      geom_hline(yintercept = rscut(), color = "red") +
      labs(
        x = "Soft threshold (power)",
        y = expression(paste("Scale-free topology fit - ", R^{2})),
        title = "Scale independence"
      ) +
      theme_bw()
    p2 <- ggplot(exp.ds$sft.data, aes(Power, mean.k., label = Power)) +
      geom_point(color = "gray10") +
      ggrepel::geom_text_repel(aes(label = Power), seed = 1) +
      labs(x = "Soft threshold (power)", y = "Mean connectivity (k)", title = "Mean connectivity") +
      theme_bw()
    patchwork::wrap_plots(p1, p2)
  },
  filename = "03_SftPlot"
)

plot_export_register(
  input, output, session, "dendro", "cre_clustPlot",
  draw = function(o) {
    req(exp.ds$net, exp.ds$moduleColors, exp.ds$moduleUnColors)
    cluster_color <- exp.ds$moduleColors
    names(cluster_color) <- names(exp.ds$net$colors)
    cluster_uncolor <- exp.ds$moduleUnColors
    names(cluster_uncolor) <- names(exp.ds$net$unmergedColors)
    WGCNA::plotDendroAndColors(
      exp.ds$net$dendrograms[[1]], cbind(cluster_uncolor, cluster_color), c("unmerged", "merged"),
      dendroLabels = FALSE, addGuide = TRUE, hang = 0.03, guideHang = 0.05,
      main = "Gene clustering dendrogram and module colors"
    )
  },
  filename = "03_ClusterDendrogram"
)

plot_export_register(
  input, output, session, "tom", "cre_TOMPlot",
  draw = function(o) {
    req(exp.ds$plot_tomhm, exp.ds$TOM, exp.ds$Gene2module, input$cre_tom_num)
    gene <- names(exp.ds$table2)
    n <- min(as.integer(input$cre_tom_num), length(gene))
    set.seed(123)
    partgene <- sample(gene, size = n)
    partTOM <- 1 - exp.ds$TOM[partgene, partgene]
    selectTree <- hclust(as.dist(partTOM), method = "average")
    selectColors <- exp.ds$Gene2module$Module[match(partgene, exp.ds$Gene2module$GID)]
    plotTOM <- partTOM^7
    diag(plotTOM) <- NA
    WGCNA::TOMplot(plotTOM, selectTree, selectColors,
                   main = paste0("Topological Overlap Matrix heatmap (", n, " genes)"),
                   col = grDevices::heat.colors(50))
  },
  filename = "03_TOMPlot"
)

plot_export_register(
  input, output, session, "modbar", "cre_module_barplot",
  draw = function(o) {
    req(exp.ds$Gene2module)
    module_size <- exp.ds$Gene2module %>%
      dplyr::filter(Module != "grey") %>%
      dplyr::count(Module, name = "Gene_count") %>%
      dplyr::arrange(dplyr::desc(Gene_count))
    module_size$Module <- factor(module_size$Module, levels = module_size$Module)
    ggplot(module_size, aes(x = Module, y = Gene_count, fill = Module)) +
      geom_col(width = 0.8, colour = "grey25", linewidth = 0.2) +
      geom_text(aes(label = Gene_count), vjust = -0.4, size = 3.5) +
      scale_fill_manual(values = setNames(as.character(module_size$Module),
                                          as.character(module_size$Module))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
      labs(x = "Module", y = "Number of genes") +
      theme_classic(base_size = 14) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  },
  filename = "03_Module_bar_plot"
)

##################################################################
## Gene modules: module chips + searchable gene table
cre_module_order <- function(df) {
  n <- table(df$Module)
  m <- names(sort(n, decreasing = TRUE))
  c(setdiff(m, "grey"), intersect(m, "grey"))
}

cre_gene_table_csv <- function(df) {
  data.frame(Gene = df$Gene, Module = df$Module, Module_size = df$Module_size,
             kWithin = df$kWithin, Rank_in_module = df$Rank_in_module,
             kTotal = df$kTotal, kOut = df$kOut, kDiff = df$kDiff, check.names = FALSE)
}

# The table is sent to the browser whole, so it lists one module at a time
# (the largest by default) or the search hits across all modules, capped at
# cre_gene_table_max rows; the downloads always hold every gene.
cre_gene_table_max <- 5000L
cre_module_filter <- reactiveVal("")
observeEvent(exp.ds$connectivity_df, {
  cre_module_filter(cre_module_order(exp.ds$connectivity_df)[1])
  updateTextInput(session, "cre_gene_search", value = "")
})
observeEvent(input$cre_gene_module, {
  cre_module_filter(input$cre_gene_module)
  updateTextInput(session, "cre_gene_search", value = "")
})

cre_gene_query <- debounce(reactive(input$cre_gene_search), 400)

output$cre_module_chips <- renderUI({
  df <- exp.ds$connectivity_df
  req(df)
  searching <- length(cre_search_terms(cre_gene_query())) > 0
  sel <- if (searching) "" else cre_module_filter()
  n <- table(df$Module)
  chip <- function(value, label, count, colour = NULL) {
    tags$button(
      type = "button",
      class = paste("cre-module-chip", if (identical(sel, value)) "active"),
      onclick = sprintf("Shiny.setInputValue('cre_gene_module', '%s', {priority: 'event'})", value),
      if (!is.null(colour)) span(class = "cre-chip-dot", style = paste0("background:", colour)),
      span(class = "cre-chip-name", label),
      span(class = "cre-chip-n", format(count, big.mark = ","))
    )
  }
  div(class = "cre-module-chips",
      lapply(cre_module_order(df), function(m) {
        chip(m, if (m == "grey") "grey (unassigned)" else m, n[[m]], m)
      }))
})

cre_search_terms <- function(q) {
  if (is.null(q) || !nzchar(trimws(q))) return(character(0))
  terms <- unique(strsplit(trimws(q), "[,;[:space:]]+")[[1]])
  terms[nzchar(terms)]
}

cre_gene_rows <- reactive({
  df <- exp.ds$connectivity_df
  req(df)
  terms <- cre_search_terms(cre_gene_query())
  m <- if (length(terms)) "" else cre_module_filter()
  missing <- character(0)
  if (length(terms) == 1) {
    df <- df[grepl(tolower(terms), tolower(df$Gene), fixed = TRUE), , drop = FALSE]
  } else if (length(terms) > 1) {
    hit <- toupper(df$Gene) %in% toupper(terms)
    missing <- terms[!toupper(terms) %in% toupper(df$Gene)]
    df <- df[hit, , drop = FALSE]
  }
  if (nzchar(m)) df <- df[df$Module == m, , drop = FALSE]
  df <- df[order(match(df$Module, cre_module_order(exp.ds$connectivity_df)), df$Rank_in_module), , drop = FALSE]
  list(rows = df, terms = terms, missing = missing, module = m)
})

cre_gene_shown <- reactive(utils::head(cre_gene_rows()$rows, cre_gene_table_max))

output$cre_gene_note <- renderUI({
  r <- cre_gene_rows()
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
  if (nrow(r$rows) > cre_gene_table_max) {
    msg <- paste0(msg, " The table shows the first ", format(cre_gene_table_max, big.mark = ","),
                  "; use Download shown genes for all of them.")
  }
  tagList(
    tags$p(class = "analysis-hint cre-gene-note", msg),
    if (length(r$missing)) tags$p(class = "analysis-hint cre-gene-missing",
                                  "Not in the network: ", paste(r$missing, collapse = ", "))
  )
})

cre_th <- function(label, title) tags$span(title = title, style = "cursor: help;", label)

output$module_gene <- renderReactable({
  df <- cre_gene_shown()
  tab <- data.frame(Gene = df$Gene, Module = df$Module, kWithin = df$kWithin,
                    Rank = df$Rank_in_module, Size = df$Module_size, kTotal = df$kTotal)
  reactable(
    tab, compact = TRUE, striped = TRUE, highlight = TRUE, borderless = TRUE,
    defaultPageSize = 10, showPageSizeOptions = TRUE, pageSizeOptions = c(10, 25, 50, 100),
    paginationType = "jump",
    columns = list(
      Gene = colDef(name = "Gene", minWidth = 130,
                    style = list(fontWeight = 600)),
      Module = colDef(name = "Module", minWidth = 130, cell = function(value) {
        div(class = "cre-module-cell",
            span(class = "cre-chip-dot", style = paste0("background:", value)),
            if (value == "grey") "grey (unassigned)" else value)
      }),
      kWithin = colDef(header = cre_th("kWithin", "Intramodular connectivity"), minWidth = 90,
                       format = colFormat(digits = 2)),
      Rank = colDef(header = cre_th("Rank in module", "Rank by kWithin within the module (1 = most connected)"),
                    minWidth = 110, cell = function(value, index) {
        paste0(value, " / ", format(tab$Size[index], big.mark = ","))
      }),
      Size = colDef(show = FALSE),
      kTotal = colDef(header = cre_th("kTotal", "Total connectivity"), minWidth = 90,
                      format = colFormat(digits = 2))
    ),
    language = reactableLang(noData = "No genes found")
  )
})
