# Draws Figure 2 (runtime, speedup and peak memory) from the benchmark outputs.
#
# Usage (from the repository root; the images contain ggplot2, ggrepel, patchwork and ragg):
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD:/workspace" -w /workspace \
#     dockerpjhuang/iwgcna:refblas Rscript scripts/plot_figure2.R [results_dir] [output_prefix]
#   defaults: results  results/Figure2   ->  Figure2.tiff (600 dpi, LZW), Figure2.pdf, Figure2.png
#
# Panels (values are means over the completed replicates, as in Supplementary Table S3a):
#   A  total runtime, log2(seconds), labelled in s / min / h
#   B  speedup relative to R WGCNA (mean WGCNA runtime / mean runtime)
#   C  peak memory (GiB; maximum RSS), mean ± SD error bars

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
out_prefix  <- if (length(args) >= 2) args[2] else file.path(results_dir, "Figure2")

# tool label -> name in the figure (legend order)
software <- c(pywgcna = "PyWGCNA", wgcna_refblas = "R WGCNA", iwgcna_openblas = "iWGCNA")
colours  <- c("PyWGCNA" = "#E41A1C", "R WGCNA" = "#2F4B9B", "iWGCNA" = "#13866F")
font     <- "TeX Gyre Heros"   # Helvetica-compatible, installed in the images
gene_breaks <- c(2, 5, 8, 10, 15, 20, 25, 30)

# ---- Data: completed runs only (same rule as scripts/make_table_s3.py) --------------------
read_tool <- function(tool) {
  tf <- file.path(results_dir, tool, "timings.csv")
  mf <- file.path(results_dir, tool, "memory.csv")
  if (!file.exists(tf) || !file.exists(mf)) return(NULL)
  t <- read.csv(tf, stringsAsFactors = FALSE)
  m <- read.csv(mf, stringsAsFactors = FALSE, na.strings = "NA")
  t <- t[!duplicated(t[c("requested_genes", "replicate")], fromLast = TRUE), ]
  m <- m[!duplicated(m[c("genes", "replicate")], fromLast = TRUE), ]
  x <- merge(t, m, by.x = c("requested_genes", "replicate"), by.y = c("genes", "replicate"))
  x <- x[x$status == "completed" & x$exit_status %in% 0, ]
  if (!nrow(x)) return(NULL)
  data.frame(software = software[[tool]], genes = x$requested_genes, replicate = x$replicate,
             runtime = x$total_elapsed, mem_gib = x$peak_rss_kb / 1024^2)
}
runs <- do.call(rbind, lapply(names(software), read_tool))
if (is.null(runs)) stop("No completed runs found in ", results_dir)

sd0 <- function(v) if (length(v) > 1) sd(v) else 0
summ <- do.call(rbind, lapply(split(runs, list(runs$software, runs$genes), drop = TRUE), function(d)
  data.frame(software = d$software[1], genes = d$genes[1], n = nrow(d),
             runtime = mean(d$runtime), mem = mean(d$mem_gib), mem_sd = sd0(d$mem_gib))))
summ$software <- factor(summ$software, levels = software)
summ$k <- summ$genes / 1000

ref <- summ[summ$software == "R WGCNA", c("genes", "runtime")]
names(ref)[2] <- "ref_runtime"
summ <- merge(summ, ref, by = "genes", all.x = TRUE)
summ$speedup <- summ$ref_runtime / summ$runtime

fmt_time <- function(s) {
  ifelse(s < 60, sprintf("%.1f s", s),
  ifelse(s < 3600, sprintf("%.1f min", s / 60),
         sprintf("%d h %02d min", as.integer(s %/% 3600), as.integer(round((s %% 3600) / 60)))))
}
summ$time_label <- fmt_time(summ$runtime)

# ---- Theme -------------------------------------------------------------------------------
base <- theme_classic(base_size = 13, base_family = font) +
  theme(plot.title = element_text(hjust = 0.5, size = 15),
        axis.text = element_text(colour = "black", size = 12.5),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 13),
        legend.position = "inside",
        legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1),
        legend.title = element_blank(),
        legend.background = element_rect(colour = "grey80", linewidth = 0.4),
        legend.key.width = unit(1.4, "lines"),
        plot.tag = element_text(face = "bold", size = 17, family = font),
        plot.margin = margin(8, 12, 8, 8))
x_genes <- scale_x_continuous("Number of genes (×1000)", breaks = gene_breaks,
                              limits = c(1, 33), expand = expansion(0))
col_scale <- scale_colour_manual(values = colours, drop = FALSE)

# Each label is placed above or below its point: at each gene count the highest series goes
# above, the lowest below, and a middle series toward the larger gap. ggrepel then moves labels
# vertically only, away from the points and from points sampled along each line.
# y is the plotted value (already transformed); extra_y are other horizontal lines (baseline).
label_layer <- function(d, y, label, colour_col, extra_y = numeric(0), pad = 0,
                        direction = "y", fixed = NULL, ...) {
  pts <- data.frame(k = d$k, y = d[[y]], label = d[[label]], col = d[[colour_col]])
  step <- 0.07 * diff(range(c(pts$y, extra_y)))
  pts$nudge <- 0
  for (k in unique(pts$k)) {
    i <- which(pts$k == k)
    ys <- c(pts$y[i], extra_y)
    for (j in i) {
      above <- ys[ys > pts$y[j]]; below <- ys[ys < pts$y[j]]
      gap_up <- if (length(above)) min(above) - pts$y[j] else Inf
      gap_dn <- if (length(below)) pts$y[j] - max(below) else Inf
      extra <- if (length(pad) > 1) pad[j] else pad      # e.g. the error bar half-width
      pts$nudge[j] <- if (gap_up >= gap_dn) step + extra else -(step + extra)
    }
  }
  along <- do.call(rbind, lapply(split(pts, pts$col, drop = TRUE), function(g) {
    g <- g[order(g$k), ]
    if (nrow(g) < 2) return(NULL)
    do.call(rbind, lapply(seq_len(nrow(g) - 1), function(i) {
      f <- seq(0.04, 0.96, length.out = 24)
      data.frame(k = g$k[i] + f * (g$k[i + 1] - g$k[i]), y = g$y[i] + f * (g$y[i + 1] - g$y[i]),
                 label = "", col = g$col[i], nudge = 0)
    }))
  }))
  # Labels in `fixed` (columns col, k, dx, dy) are drawn at point + (dx, dy) instead of
  # being repelled; their points stay in the repel layer as obstacles.
  fixed_lab <- NULL
  if (!is.null(fixed)) {
    m <- merge(pts, fixed, by = c("col", "k"))
    if (nrow(m)) {
      fixed_lab <- transform(m, x = k + dx, y = y + dy)
      pts$label[paste(pts$col, pts$k) %in% paste(m$col, m$k)] <- ""
    }
  }
  lab <- rbind(pts, along)
  opts <- modifyList(list(min.segment.length = Inf, box.padding = 0.2, point.padding = 0.2,
                          force = 1), list(...))
  layers <- list(do.call(geom_text_repel, c(list(
    data = lab, mapping = aes(k, y, label = label, colour = col), inherit.aes = FALSE,
    nudge_y = lab$nudge, direction = direction, family = font, size = 4.6, seed = 1241,
    segment.size = 0.3, max.overlaps = Inf, max.iter = 20000, show.legend = FALSE), opts)))
  if (!is.null(fixed_lab))
    layers <- c(layers, list(geom_text(data = fixed_lab, aes(x, y, label = label, colour = col),
                                       inherit.aes = FALSE, family = font, size = 4.6,
                                       show.legend = FALSE)))
  layers
}

# ---- A: runtime ---------------------------------------------------------------------------
# Below 10,000 genes the three curves are close on the log scale; these labels are placed by
# hand (offsets in x = thousands of genes, y = log2 seconds) in the gaps between the lines.
fixed_A <- data.frame(col = c("PyWGCNA", "PyWGCNA", "iWGCNA"),
                      k   = c(5, 8, 2),
                      dx  = c(1.5, -0.15, 0.1),
                      dy  = c(0.3, 0.62, -0.55))
pA <- ggplot(summ, aes(k, log2(runtime), colour = software)) +
  geom_line(linetype = "dashed", linewidth = 0.6) +
  geom_point(size = 2.2) +
  label_layer(transform(summ, ly = log2(runtime)), "ly", "time_label", "software",
              direction = "both", fixed = fixed_A) +
  x_genes + col_scale +
  scale_y_continuous(expression(Execution~time~(log[2]~seconds)), breaks = seq(0, 20, 2)) +
  ggtitle("Runtime of PyWGCNA, R WGCNA and iWGCNA") + base

# ---- B: speedup ---------------------------------------------------------------------------
spd <- summ[summ$software != "R WGCNA" & is.finite(summ$speedup), ]
spd$speedup_label <- sprintf("%.1f×", spd$speedup)
legend_B <- c("PyWGCNA", "R WGCNA (1× baseline)", "iWGCNA")
spd$series <- factor(as.character(spd$software), levels = c("PyWGCNA", "R WGCNA", "iWGCNA"),
                     labels = legend_B[c(1, 2, 3)])
base_line <- data.frame(series = factor(legend_B[2], levels = legend_B))
# PyWGCNA at 5,000 genes sits between the 1x baseline and the iWGCNA line, with no room for a
# repelled label (it would be pushed below 0 and dropped); it is placed by hand below the baseline.
fixed_B <- data.frame(col = "PyWGCNA", k = 5, dx = 0.9, dy = -3.5)
pB <- ggplot(spd, aes(k, speedup, colour = series)) +
  geom_hline(data = base_line, aes(yintercept = 1, colour = series),
             linetype = "dashed", linewidth = 0.6, key_glyph = "path") +
  geom_line(linewidth = 0.7, key_glyph = "path") +
  geom_point(size = 2.2, show.legend = FALSE) +
  label_layer(spd, "speedup", "speedup_label", "series", extra_y = 1, fixed = fixed_B) +
  x_genes +
  scale_colour_manual(values = setNames(unname(colours), legend_B), drop = FALSE,
                      guide = guide_legend(override.aes = list(
                        linetype = c("solid", "dashed", "solid"), shape = c(16, NA, 16)))) +
  scale_y_continuous("Speedup (×)", breaks = seq(0, 100, 5),
                     limits = c(-4, NA), expand = expansion(mult = c(0, 0.08))) +
  ggtitle("Speedup relative to R WGCNA") + base

# ---- C: peak memory -----------------------------------------------------------------------
summ$mem_label <- sprintf("%.1f", summ$mem)
pC <- ggplot(summ, aes(k, mem, colour = software)) +
  geom_line(linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(ymin = mem - mem_sd, ymax = mem + mem_sd), width = 0.35, linewidth = 0.4) +
  geom_point(size = 2.2) +
  label_layer(summ, "mem", "mem_label", "software", pad = summ$mem_sd, direction = "both") +
  x_genes + col_scale +
  scale_y_continuous("Peak memory usage (GiB)", breaks = seq(0, 500, 10),
                     expand = expansion(mult = c(0.05, 0.08))) +
  ggtitle("Peak memory usage of PyWGCNA, R WGCNA and iWGCNA") + base

fig <- (pA / pB / pC) + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)")))

# ---- Output: same size as the submitted figure (4998 x 7938 px at 600 dpi) -----------------
w_in <- 4998 / 600; h_in <- 7938 / 600
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
ragg::agg_tiff(paste0(out_prefix, ".tiff"), width = w_in, height = h_in, units = "in",
               res = 600, compression = "lzw")
print(fig); invisible(dev.off())
ragg::agg_png(paste0(out_prefix, ".png"), width = w_in, height = h_in, units = "in", res = 150)
print(fig); invisible(dev.off())
cairo_pdf(paste0(out_prefix, ".pdf"), width = w_in, height = h_in, family = font)
print(fig); invisible(dev.off())
message("Wrote ", out_prefix, ".tiff/.png/.pdf from ", nrow(runs), " runs")
