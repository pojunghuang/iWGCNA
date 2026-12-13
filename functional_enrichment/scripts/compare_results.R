#!/usr/bin/env Rscript
# Compare a new run with the published results, species by species.
#
# Usage: Rscript scripts/compare_results.R [new_dir] [reference_dir]
# Writes <new_dir>/comparison.tsv and exits 1 if any count or term set differs.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
new_dir <- if (length(args) >= 1) args[1] else "results"
ref_dir <- if (length(args) >= 2) args[2] else "expected_results"

read_summary <- function(dir) {
  read_tsv(file.path(dir, "species_validation_summary.tsv"), show_col_types = FALSE)
}

read_terms <- function(dir, species, type) {
  f <- file.path(dir, paste0(species, "_", type, ".tsv"))
  if (!file.exists(f) || file.size(f) <= 1) return(character())
  res <- read_tsv(f, col_types = cols(.default = "c"))
  if (!"term" %in% names(res)) return(character())
  unique(res$term)
}

new <- read_summary(new_dir)
ref <- read_summary(ref_dir)
keys <- c("Input_genes", "Mapped_genes", "Mapping_rate",
          "Significant_GO_terms", "Significant_KEGG_pathways")

rows <- lapply(union(ref$Species, new$Species), function(sp) {
  n <- filter(new, Species == sp)
  r <- filter(ref, Species == sp)
  out <- tibble(Species = sp)
  for (k in keys) {
    out[[paste0(k, "_new")]] <- if (nrow(n)) n[[k]] else NA
    out[[paste0(k, "_ref")]] <- if (nrow(r)) r[[k]] else NA
  }
  for (type in c("GO", "KEGG")) {
    a <- read_terms(new_dir, sp, type)
    b <- read_terms(ref_dir, sp, type)
    out[[paste0(type, "_shared")]]   <- length(intersect(a, b))
    out[[paste0(type, "_only_new")]] <- length(setdiff(a, b))
    out[[paste0(type, "_only_ref")]] <- length(setdiff(b, a))
  }
  out$identical <- all(vapply(keys, function(k) {
    isTRUE(all.equal(out[[paste0(k, "_new")]], out[[paste0(k, "_ref")]]))
  }, logical(1))) && out$GO_only_new + out$GO_only_ref + out$KEGG_only_new + out$KEGG_only_ref == 0
  out
})

cmp <- bind_rows(rows)
write_tsv(cmp, file.path(new_dir, "comparison.tsv"))
print(as.data.frame(select(cmp, Species, Mapped_genes_new, Mapped_genes_ref,
                           Significant_GO_terms_new, Significant_GO_terms_ref,
                           Significant_KEGG_pathways_new, Significant_KEGG_pathways_ref,
                           GO_only_new, GO_only_ref, KEGG_only_new, KEGG_only_ref, identical)),
      row.names = FALSE)

if (!all(cmp$identical)) {
  message(sum(!cmp$identical), " species differ from ", ref_dir)
  quit(status = 1)
}
message("All species identical to ", ref_dir)
