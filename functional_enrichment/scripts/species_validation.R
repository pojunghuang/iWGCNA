#!/usr/bin/env Rscript
# Cross-species validation of the iWGCNA functional enrichment step.
#
# For each species in the metadata table, the gene list is mapped to STRING
# and tested for GO (BP, MF, CC) and KEGG enrichment with STRINGdb. The STRING
# version, score threshold, categories and FDR cut-off are the ones used by the
# iWGCNA web application (iWGCNA/Server/clustergvis_function.R).
#
# Usage (inside dockerpjhuang/iwgcna:openblas_py; see run/run_functional_enrichment.sh):
#   Rscript scripts/species_validation.R [out_dir] [metadata_tsv] [gene_list_dir]

suppressPackageStartupMessages({
  library(STRINGdb)
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir       <- if (length(args) >= 1) args[1] else "results"
metadata_file <- if (length(args) >= 2) args[2] else "data/species_metadata.tsv"
gene_list_dir <- if (length(args) >= 3) args[3] else "data/gene_lists"

STRING_VERSION  <- "12.5"
SCORE_THRESHOLD <- 400
FDR_THRESHOLD   <- 0.05
GO_CATEGORIES   <- c(Process = "BP", Function = "MF", Component = "CC")

cache_dir    <- file.path(out_dir, "string_cache")
unmapped_dir <- file.path(out_dir, "unmapped")
for (d in c(out_dir, cache_dir, unmapped_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

species_info <- read_tsv(metadata_file, col_types = cols(.default = "c"))
stopifnot(all(c("species", "taxon_id", "organism_group") %in% names(species_info)))

# Columns returned by STRINGdb get_enrichment(). It returns a zero-column data
# frame when nothing is enriched; an empty table with these columns is written
# instead, so every output file has a header.
ENRICH_COLS <- c("category", "term", "number_of_genes", "number_of_genes_in_background",
                 "ncbiTaxonId", "inputGenes", "preferredNames", "p_value", "fdr", "description")
empty_enrichment <- function() {
  as_tibble(setNames(rep(list(character()), length(ENRICH_COLS)), ENRICH_COLS))
}

significant <- function(res) {
  if (is.null(res) || nrow(res) == 0 || !"fdr" %in% names(res)) return(empty_enrichment())
  as_tibble(res) %>% filter(fdr < FDR_THRESHOLD)
}

count_category <- function(res, cat) {
  sum(res$category == cat)
}

run_species <- function(species, taxon_id, group) {
  genes <- readLines(file.path(gene_list_dir, paste0(species, ".txt")), warn = FALSE)
  genes <- unique(trimws(genes))
  genes <- genes[nzchar(genes)]

  string_db <- STRINGdb$new(
    version         = STRING_VERSION,
    species         = as.integer(taxon_id),
    score_threshold = SCORE_THRESHOLD,
    input_directory = cache_dir
  )

  mapped <- string_db$map(data.frame(gene = genes), "gene", removeUnmappedRows = FALSE)
  is_mapped <- !is.na(mapped$STRING_id)
  writeLines(sort(unique(mapped$gene[!is_mapped])),
             file.path(unmapped_dir, paste0(species, ".txt")))
  string_ids <- unique(mapped$STRING_id[is_mapped])
  n_mapped <- n_distinct(mapped$gene[is_mapped])

  go <- lapply(names(GO_CATEGORIES), function(cat) {
    significant(string_db$get_enrichment(string_ids, category = cat))
  })
  go <- Filter(function(x) nrow(x) > 0, go)
  go <- if (length(go)) bind_rows(go) else empty_enrichment()
  kegg <- significant(string_db$get_enrichment(string_ids, category = "KEGG"))

  # Stable row order so that reruns can be compared with diff.
  go <- arrange(go, category, fdr, term)
  kegg <- arrange(kegg, fdr, term)

  write_tsv(go, file.path(out_dir, paste0(species, "_GO.tsv")), na = "")
  write_tsv(kegg, file.path(out_dir, paste0(species, "_KEGG.tsv")), na = "")

  tibble(
    Species                   = species,
    Taxon_ID                  = taxon_id,
    Organism_group            = group,
    Input_genes               = length(genes),
    Mapped_genes              = n_mapped,
    Mapping_rate              = round(n_mapped / length(genes) * 100, 2),
    STRING_proteins           = length(string_ids),
    Significant_GO_BP         = count_category(go, "Process"),
    Significant_GO_MF         = count_category(go, "Function"),
    Significant_GO_CC         = count_category(go, "Component"),
    Significant_GO_terms      = nrow(go),
    Significant_KEGG_pathways = nrow(kegg),
    Status                    = "ok",
    stable_url                = string_db$stable_url
  )
}

summary_list <- vector("list", nrow(species_info))
for (i in seq_len(nrow(species_info))) {
  sp <- species_info$species[i]
  message("Processing: ", sp)
  summary_list[[i]] <- tryCatch(
    run_species(sp, species_info$taxon_id[i], species_info$organism_group[i]),
    error = function(e) {
      message("FAILED: ", sp, ": ", conditionMessage(e))
      tibble(Species = sp, Taxon_ID = species_info$taxon_id[i],
             Organism_group = species_info$organism_group[i],
             Status = paste("error:", conditionMessage(e)))
    }
  )
  message("\nCompleted: ", sp)
}

summary_df <- bind_rows(summary_list)
stable_url <- unique(na.omit(summary_df$stable_url))
summary_df <- select(summary_df, -any_of("stable_url"))
write_tsv(summary_df, file.path(out_dir, "species_validation_summary.tsv"))

writeLines(c(
  paste("timestamp", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), sep = "\t"),
  paste("string_version", STRING_VERSION, sep = "\t"),
  paste("string_api", paste(stable_url, collapse = ","), sep = "\t"),
  paste("score_threshold", SCORE_THRESHOLD, sep = "\t"),
  paste("fdr_threshold", FDR_THRESHOLD, sep = "\t"),
  paste("stringdb_version", as.character(packageVersion("STRINGdb")), sep = "\t"),
  paste("r_version", R.version.string, sep = "\t")
), file.path(out_dir, "run_info.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))

print(as.data.frame(summary_df), row.names = FALSE)

n_failed <- sum(summary_df$Status != "ok")
if (n_failed > 0) {
  message(n_failed, " species failed")
  quit(status = 1)
}
