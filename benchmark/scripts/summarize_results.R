# Summarizes the benchmark outputs (mean and SD over replicates) for each tool and gene-set size.
#
# Usage (from the repository root; any of the two images has R):
#   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/workspace" -w /workspace \
#     dockerpjhuang/iwgcna:refblas Rscript scripts/summarize_results.R [results_dir]
#
# Reads  <results_dir>/<tool>/timings.csv and memory.csv
# Writes <results_dir>/summary.csv           one row per tool x gene-set size
#        <results_dir>/all_runs.csv          every run, timings joined with memory
#        <results_dir>/gene_set_check.csv    whether all tools selected the same genes (set and order)

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
tools <- c("wgcna_refblas", "iwgcna_openblas", "pywgcna")

read_tool <- function(tool) {
  tf <- file.path(results_dir, tool, "timings.csv")
  mf <- file.path(results_dir, tool, "memory.csv")
  if (!file.exists(tf) || !file.exists(mf)) return(NULL)
  t <- read.csv(tf, stringsAsFactors = FALSE)
  m <- read.csv(mf, stringsAsFactors = FALSE, na.strings = "NA")
  names(m)[names(m) == "genes"] <- "requested_genes"
  # keep the last attempt of each run
  t <- t[!duplicated(t[c("requested_genes", "replicate")], fromLast = TRUE), ]
  m <- m[!duplicated(m[c("requested_genes", "replicate")], fromLast = TRUE), ]
  merge(t, m[c("requested_genes", "replicate", "peak_rss_kb", "cgroup_peak_kb",
               "wall_seconds", "exit_status")],
        by = c("requested_genes", "replicate"), all = TRUE)
}

runs <- do.call(rbind, lapply(tools, function(tl) {
  x <- read_tool(tl); if (is.null(x)) return(NULL); x$tool <- tl; x
}))
if (is.null(runs)) stop("No results found in ", results_dir)
runs$peak_rss_gb    <- runs$peak_rss_kb / 1024^2
runs$cgroup_peak_gb <- runs$cgroup_peak_kb / 1024^2
runs <- runs[order(match(runs$tool, tools), runs$requested_genes, runs$replicate), ]
write.csv(runs, file.path(results_dir, "all_runs.csv"), row.names = FALSE)

ok <- runs[runs$status == "completed" & runs$exit_status %in% 0, ]
metrics <- c("preprocess_elapsed", "sft_elapsed", "network_elapsed", "total_elapsed",
             "peak_rss_gb", "cgroup_peak_gb")
groups <- unique(runs[c("tool", "requested_genes")])
summary <- do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
  g <- ok[ok$tool == groups$tool[i] & ok$requested_genes == groups$requested_genes[i], ]
  all_g <- runs[runs$tool == groups$tool[i] & runs$requested_genes == groups$requested_genes[i], ]
  row <- data.frame(tool = groups$tool[i], genes = groups$requested_genes[i],
                    runs_completed = nrow(g), runs_total = nrow(all_g),
                    selected_power = paste(unique(g$selected_power), collapse = ";"),
                    modules = paste(unique(g$modules), collapse = ";"))
  for (mt in metrics) {
    row[[paste0(mt, "_mean")]] <- if (nrow(g)) mean(g[[mt]]) else NA
    row[[paste0(mt, "_sd")]]   <- if (nrow(g) > 1) sd(g[[mt]]) else NA
  }
  row
}))
write.csv(summary, file.path(results_dir, "summary.csv"), row.names = FALSE)

# Same input genes for every tool? gene_ids_sha256 covers the IDs in the order
# the tool selected them (by decreasing variance). Genes whose variances agree
# to within floating-point error can swap places between R and Python, so the
# set of IDs (order ignored) is checked separately from the audit files.
gene_set_hash <- function(tool, genes, rep) {
  f <- file.path(results_dir, tool, "audit", sprintf("genes_%d_rep_%d.gene_ids.txt", genes, rep))
  if (!file.exists(f)) return(NA_character_)
  paste(sort(readLines(f)), collapse = "\n")
}
ok$gene_set <- mapply(gene_set_hash, ok$tool, ok$requested_genes, ok$replicate)
chk <- do.call(rbind, lapply(split(ok, ok$requested_genes), function(g) {
  data.frame(requested_genes = g$requested_genes[1],
             tools = paste(sort(unique(g$tool)), collapse = ";"),
             distinct_gene_sets = length(unique(g$gene_set)),
             distinct_gene_orders = length(unique(g$gene_ids_sha256)),
             same_genes_across_tools = length(unique(g$gene_set)) == 1 && !anyNA(g$gene_set),
             same_order_across_tools = length(unique(g$gene_ids_sha256)) == 1)
}))
ok$gene_set <- NULL
write.csv(chk, file.path(results_dir, "gene_set_check.csv"), row.names = FALSE)

print(summary[c("tool", "genes", "runs_completed", "selected_power", "modules",
                "total_elapsed_mean", "total_elapsed_sd", "peak_rss_gb_mean")], row.names = FALSE)
print(chk, row.names = FALSE)
