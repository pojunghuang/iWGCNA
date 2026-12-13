# R WGCNA benchmark: one run (one gene-set size, one replicate).
#
# Used for both R images:
#   WGCNA  (reference BLAS/LAPACK)  dockerpjhuang/iwgcna:refblas
#   iWGCNA (WGCNA + OpenBLAS)       dockerpjhuang/iwgcna:openblas_py
# Launched by run/run_benchmark.sh; see README.md.
#
# Usage:
#   Rscript scripts/wgcna_benchmark.R <genes> <replicate> <threads> <input_tsv> <out_dir> <tool_label>
#
# Timed stages (wall clock, system.time()[["elapsed"]]); reading the input file is not timed:
#   preprocess  goodSamplesGenes + keep the <genes> genes with the highest variance
#   sft         pickSoftThreshold (signed network, powers 1-10, 12-30 by 2)
#   network     blockwiseModules (one block: adjacency, TOM, clustering, tree cut, merging)
#
# Writes (appends) one row to <out_dir>/timings.csv, and audit files to <out_dir>/audit/:
# the selected gene and sample IDs, the soft-threshold table and the module sizes.
# The analysis parameters are kept identical to scripts/pywgcna_benchmark.py (see README.md).

suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("usage: Rscript wgcna_benchmark.R <genes> <replicate> <threads> <input_tsv> <out_dir> <tool_label>")
}
gene_num   <- as.integer(args[1])
run_num    <- as.integer(args[2])
thread_num <- as.integer(args[3])
input_file <- args[4]
out_dir    <- args[5]
tool       <- args[6]
stopifnot(!is.na(gene_num), !is.na(run_num), !is.na(thread_num), thread_num >= 2)

# ---- Analysis parameters (shared with scripts/pywgcna_benchmark.py) ----------------
SEED             <- 1241L
POWER_VECTOR     <- c(1:10, seq(12, 30, by = 2))
NETWORK_TYPE     <- "signed"
TOM_TYPE         <- "signed"
RSQUARED_CUT     <- 0.85     # lowest power with signed R^2 = -sign(slope) * SFT.R.sq > 0.85
MIN_MODULE_SIZE  <- 30L
MERGE_CUT_HEIGHT <- 0.25
DEEP_SPLIT       <- 2L
DETECT_CUT_HEIGHT <- 0.995
# FALSE in both R and Python: PyWGCNA 2.2.1 cutreeHybrid fails with pamRespectsDendro = TRUE
# (its PyWGCNA findModules default is FALSE); the WGCNA default would be TRUE.
PAM_RESPECTS_DENDRO <- FALSE

timings_file <- file.path(out_dir, "timings.csv")
audit_dir    <- file.path(out_dir, "audit")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
prefix <- sprintf("genes_%d_rep_%d", gene_num, run_num)

si <- sessionInfo()
result <- data.frame(
  tool = tool, threads = thread_num, requested_genes = gene_num, actual_genes = NA_integer_,
  samples = NA_integer_, replicate = run_num, selected_power = NA_real_, modules = NA_integer_,
  status = "started",
  preprocess_elapsed = NA_real_, sft_elapsed = NA_real_, network_elapsed = NA_real_,
  total_elapsed = NA_real_,
  preprocess_cpu = NA_real_, sft_cpu = NA_real_, network_cpu = NA_real_,
  gene_ids_sha256 = "", sample_ids_sha256 = "",
  language_version = paste0("R ", getRversion()),
  wgcna_version = as.character(packageVersion("WGCNA")),
  blas = basename(si$BLAS), lapack = basename(si$LAPACK),
  input_file = input_file, error = "", timestamp = ""
)

write_result <- function(result) {
  result$timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  exists <- file.exists(timings_file) && file.info(timings_file)$size > 0
  write.table(result, timings_file, sep = ",", row.names = FALSE,
              col.names = !exists, append = exists, quote = TRUE)
}
elapsed <- function(st) unname(st[["elapsed"]])
cpu     <- function(st) unname(st[["user.self"]] + st[["sys.self"]])
sha256_lines <- function(ids) digest::digest(paste0(ids, "\n", collapse = ""),
                                             algo = "sha256", serialize = FALSE)

stage <- "startup"
tryCatch({
  message("========================================")
  message("R WGCNA benchmark: ", tool)
  message("Threads: ", thread_num, "; genes: ", gene_num, "; replicate: ", run_num)
  message("Input: ", input_file, "; output: ", out_dir)
  message(R.version.string, "; WGCNA ", result$wgcna_version)
  message("BLAS: ", si$BLAS)
  message("LAPACK: ", si$LAPACK)
  message("OPENBLAS_NUM_THREADS=", Sys.getenv("OPENBLAS_NUM_THREADS"),
          "; OMP_NUM_THREADS=", Sys.getenv("OMP_NUM_THREADS"))
  message("========================================")

  enableWGCNAThreads(nThreads = thread_num)
  message("WGCNA threads: ", WGCNAnThreads())

  # Reading the file is not timed (same scope as the Python script)
  stage <- "read_input"
  raw <- read.delim(input_file, sep = "\t", header = TRUE, check.names = FALSE,
                    colClasses = c(gene_id = "character"))
  if (anyNA(raw[[1]]) || anyDuplicated(raw[[1]])) stop("Gene IDs must be non-missing and unique.")
  message("Original genes: ", nrow(raw), "; samples: ", ncol(raw) - 1)

  gc()
  stage <- "preprocess"
  st_pre <- system.time({
    datExpr <- as.data.frame(t(as.matrix(raw[, -1])))
    colnames(datExpr) <- raw[[1]]
    gsg <- goodSamplesGenes(datExpr, verbose = 0)
    if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
    gene_score <- vapply(datExpr, var, numeric(1), na.rm = TRUE)
    keep <- is.finite(gene_score)
    datExpr <- datExpr[, keep, drop = FALSE]
    gene_score <- gene_score[keep]
    if (length(gene_score) < gene_num) {
      stop("Only ", length(gene_score), " eligible genes; requested ", gene_num, ".")
    }
    # highest variance first; ties keep the input order (as Python's stable mergesort)
    selected <- head(order(-gene_score, seq_along(gene_score)), gene_num)
    datExpr <- datExpr[, selected, drop = FALSE]
  })
  rm(raw)
  result$actual_genes <- ncol(datExpr)
  result$samples      <- nrow(datExpr)
  result$preprocess_elapsed <- elapsed(st_pre)
  result$preprocess_cpu     <- cpu(st_pre)
  message("Eligible genes: ", length(gene_score), "; final genes: ", ncol(datExpr),
          "; samples: ", nrow(datExpr))

  # Audit files are written outside the timed intervals
  gene_ids   <- colnames(datExpr)
  sample_ids <- rownames(datExpr)
  writeLines(gene_ids,   file.path(audit_dir, paste0(prefix, ".gene_ids.txt")))
  writeLines(sample_ids, file.path(audit_dir, paste0(prefix, ".sample_ids.txt")))
  result$gene_ids_sha256   <- sha256_lines(gene_ids)
  result$sample_ids_sha256 <- sha256_lines(sample_ids)

  gc()
  stage <- "sft"
  st_sft <- system.time({
    sft <- pickSoftThreshold(datExpr, powerVector = POWER_VECTOR, networkType = NETWORK_TYPE,
                             RsquaredCut = RSQUARED_CUT, blockSize = gene_num, verbose = 0)
  })
  result$sft_elapsed <- elapsed(st_sft)
  result$sft_cpu     <- cpu(st_sft)
  fi <- sft$fitIndices
  write.csv(fi, file.path(audit_dir, paste0(prefix, ".sft.csv")), row.names = FALSE)
  signed_r2 <- -sign(fi$slope) * fi$SFT.R.sq
  ok <- is.finite(signed_r2) & signed_r2 > RSQUARED_CUT
  if (!any(ok)) stop("No power reached signed R^2 > ", RSQUARED_CUT, ".")
  power <- min(fi$Power[ok])
  result$selected_power <- power
  message("Selected power: ", power, "; soft-threshold elapsed: ", result$sft_elapsed, " s")

  gc()
  stage <- "network"
  st_net <- system.time({
    net <- blockwiseModules(
      datExpr,
      maxBlockSize      = gene_num,         # one block = whole network, as in PyWGCNA
      power             = power,
      networkType       = NETWORK_TYPE,
      TOMType           = TOM_TYPE,
      TOMDenom          = "min",
      deepSplit         = DEEP_SPLIT,
      detectCutHeight   = DETECT_CUT_HEIGHT,
      minModuleSize     = MIN_MODULE_SIZE,
      pamStage          = TRUE,
      pamRespectsDendro = PAM_RESPECTS_DENDRO,
      mergeCutHeight    = MERGE_CUT_HEIGHT,
      numericLabels     = TRUE,
      saveTOMs          = FALSE,            # no disk I/O inside the timed interval
      randomSeed        = SEED,
      nThreads          = thread_num,
      verbose           = 0
    )
  })
  result$network_elapsed <- elapsed(st_net)
  result$network_cpu     <- cpu(st_net)
  sizes <- table(net$colors)
  write.csv(data.frame(module = names(sizes), genes = as.integer(sizes)),
            file.path(audit_dir, paste0(prefix, ".modules.csv")), row.names = FALSE)
  result$modules <- sum(names(sizes) != "0")   # label 0 = unassigned (grey)

  result$total_elapsed <- result$preprocess_elapsed + result$sft_elapsed + result$network_elapsed
  result$status <- "completed"
  message("Network elapsed: ", result$network_elapsed, " s; modules (non-grey): ", result$modules)
  message("Total elapsed: ", result$total_elapsed, " s")
  message("Benchmark completed successfully")
  write_result(result)
}, error = function(e) {
  result$status <- paste0("failed_", stage)
  result$error  <- conditionMessage(e)
  write_result(result)
  message("ERROR in stage ", stage, ": ", conditionMessage(e))
  quit(status = 1)
})
