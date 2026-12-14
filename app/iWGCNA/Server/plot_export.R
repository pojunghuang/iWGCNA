# Shared figure export for every static plot in iWGCNA.
#
# UI:     plot_export_box(prefix, plot_id, title, options = NULL)
# Server: plot_export_register(input, output, session, prefix, plot_id, draw, filename)
#
# The toolbar (always visible) sets width / height (inch or cm), resolution
# (150-1200 dpi) and format (PNG, TIFF, PDF, SVG, JPEG). The on-screen preview
# is drawn at the export's physical size (96 px per inch), so text and line
# sizes on screen match the downloaded figure.
#
# `draw(o)` draws the figure on the current device; if it returns a ggplot /
# patchwork object, that is printed. `o` holds the settings (o$width_in,
# o$height_in, ...) so a figure can adapt to its size.
#
# Inputs created per prefix: <prefix>_width, _height, _unit, _dpi, _format;
# outputs: <prefix>_size_hint, <prefix>_download, and the plot itself.

# Default size (inches) of every exported figure, shared by UI and server.
plot_export_defaults <- list(
  preplot      = c(10, 4),    # 2  sample clustering
  sft          = c(9, 4.5),   # 3a soft-threshold
  dendro       = c(10, 5),    # 3b gene dendrogram + module colors
  tom          = c(7, 7),     # 3b TOM heatmap
  modbar       = c(8, 5),     # 3b module size bar plot
  mtplot       = c(8.5, 11.5), # 4  module-trait heatmap
  gsmm         = c(6, 5),     # 5  |MM| vs |GS|
  connect_mm   = c(10, 6),    # 5  connectivity vs MM
  wgcna_net    = c(7, 6),     # 5  WGCNA network
  connect_ppi  = c(10, 6),    # 5  connectivity vs PPI degree
  func_heatmap = c(12.5, 7.5),# 6  enrichment heatmap
  func_bar     = c(10, 6)     # 6  enrichment bar plot
)

plot_export_box <- function(prefix, plot_id, title = NULL, options = NULL, box = TRUE) {
  ns <- function(x) paste0(prefix, "_", x)
  def <- plot_export_defaults[[prefix]]
  if (is.null(def)) stop("No plot_export_defaults entry for '", prefix, "'")
  body <- tagList(
    div(
      class = "analysis-plot-toolbar",
      numericInput(ns("width"), "Width", value = def[1], min = 0.5, max = 80, step = 0.25),
      numericInput(ns("height"), "Height", value = def[2], min = 0.5, max = 60, step = 0.25),
      selectInput(ns("unit"), "Unit", choices = c("inch" = "in", "cm" = "cm")),
      selectInput(ns("dpi"), "Resolution",
                  choices = c("150 dpi" = 150, "300 dpi" = 300, "600 dpi" = 600, "1200 dpi" = 1200),
                  selected = 300),
      selectInput(ns("format"), "Format",
                  choices = c("PNG" = "png", "TIFF" = "tiff", "PDF" = "pdf",
                              "SVG" = "svg", "JPEG" = "jpeg")),
      downloadButton(ns("download"), "Download", class = "btn-info analysis-plot-download")
    ),
    if (!is.null(options)) div(class = "analysis-plot-options", options),
    uiOutput(ns("size_hint")),
    div(class = "analysis-plot-area", plotOutput(plot_id, height = "auto", width = "auto"))
  )
  if (!box) return(div(class = "analysis-plot-box", body))
  bs4Dash::box(
    id = ns("box"), title = title, width = 12, status = "info",
    solidHeader = FALSE, collapsible = FALSE, maximizable = TRUE, elevation = 1,
    class = "analysis-plot-box", body
  )
}

plot_export_num <- function(x, default, lo, hi) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1 || !is.finite(x)) return(default)
  min(max(x, lo), hi)
}

plot_export_settings <- function(input, prefix) {
  g <- function(id) input[[paste0(prefix, "_", id)]]
  def <- plot_export_defaults[[prefix]]
  unit <- if (identical(g("unit"), "cm")) "cm" else "in"
  k <- if (unit == "cm") 2.54 else 1          # display units per inch
  width <- plot_export_num(g("width"), def[1] * k, 1 * k, 40 * k)
  height <- plot_export_num(g("height"), def[2] * k, 1 * k, 40 * k)
  list(
    unit = unit, width = width, height = height,
    width_in = width / k, height_in = height / k,
    dpi = plot_export_num(g("dpi"), 300, 72, 1200),
    format = if (is.null(g("format"))) "png" else g("format")
  )
}

# Draw a figure (see header) on the current device.
plot_export_draw <- function(draw, o) {
  res <- draw(o)
  if (inherits(res, c("ggplot", "patchwork", "gg"))) print(res)
  invisible(NULL)
}

# Write the figure to `file` at the requested physical size / dpi / format.
plot_export_write <- function(draw, file, o) {
  w <- o$width_in; h <- o$height_in; dpi <- o$dpi
  switch(o$format,
    png  = grDevices::png(file, width = w, height = h, units = "in", res = dpi, type = "cairo"),
    tiff = grDevices::tiff(file, width = w, height = h, units = "in", res = dpi,
                           compression = "lzw", type = "cairo"),
    jpeg = grDevices::jpeg(file, width = w, height = h, units = "in", res = dpi,
                           quality = 95, type = "cairo"),
    pdf  = grDevices::cairo_pdf(file, width = w, height = h),
    svg  = grDevices::svg(file, width = w, height = h),
    stop("Unknown format: ", o$format)
  )
  on.exit(grDevices::dev.off())
  plot_export_draw(draw, o)
}

plot_export_register <- function(input, output, session, prefix, plot_id, draw, filename) {
  settings <- function() plot_export_settings(input, prefix)
  px <- function() {
    o <- settings()
    c(w = round(o$width_in * 96), h = round(o$height_in * 96))
  }

  output[[plot_id]] <- renderPlot({
    plot_export_draw(draw, settings())
  }, width = function() px()[["w"]], height = function() px()[["h"]], res = 96)

  # keep the physical size when switching between inches and centimetres
  last_unit <- reactiveVal("in")
  observeEvent(input[[paste0(prefix, "_unit")]], {
    new <- input[[paste0(prefix, "_unit")]]
    old <- last_unit()
    if (!identical(new, old)) {
      f <- if (new == "cm") 2.54 else 1 / 2.54
      for (id in c("width", "height")) {
        v <- suppressWarnings(as.numeric(input[[paste0(prefix, "_", id)]]))
        if (length(v) == 1 && is.finite(v)) {
          updateNumericInput(session, paste0(prefix, "_", id), value = round(v * f, 1),
                             step = if (new == "cm") 0.5 else 0.25)
        }
      }
      last_unit(new)
    }
  }, ignoreInit = TRUE)

  # snap out-of-range sizes back to the allowed range so the box shows what is used
  for (dim in c("width", "height")) local({
    d <- dim  # capture now; `dim` changes before the observer runs
    id <- paste0(prefix, "_", d)
    observeEvent(input[[id]], {
      v <- suppressWarnings(as.numeric(input[[id]]))
      if (length(v) != 1 || !is.finite(v)) return()
      used <- round(settings()[[d]], 2)
      if (abs(v - used) > 1e-6) updateNumericInput(session, id, value = used)
    }, ignoreInit = TRUE)
  })

  output[[paste0(prefix, "_size_hint")]] <- renderUI({
    o <- settings()
    size <- sprintf("%s x %s %s", format(round(o$width, 2)), format(round(o$height, 2)), o$unit)
    txt <- if (o$format %in% c("pdf", "svg")) {
      sprintf("Download: %s, vector (%s)", size, toupper(o$format))
    } else {
      sprintf("Download: %s at %d dpi = %d x %d px (%s)", size, as.integer(o$dpi),
              round(o$width_in * o$dpi), round(o$height_in * o$dpi), toupper(o$format))
    }
    tags$p(class = "analysis-plot-hint", icon("circle-info"), txt)
  })

  output[[paste0(prefix, "_download")]] <- downloadHandler(
    filename = function() {
      o <- settings()
      ext <- c(png = "png", tiff = "tif", jpeg = "jpg", pdf = "pdf", svg = "svg")[[o$format]]
      fn <- if (is.function(filename)) filename() else filename
      paste0(fn, ".", ext)
    },
    content = function(file) plot_export_write(draw, file, settings())
  )
  invisible(NULL)
}
