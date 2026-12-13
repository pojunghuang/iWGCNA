# Checks that every package in renv.lock (plus the local packages) is installed
# with the exact recorded version, and that R uses the reference BLAS/LAPACK
# (no OpenBLAS installed).

lock  <- jsonlite::fromJSON("/opt/iwgcna/renv.lock", simplifyVector = FALSE)
want  <- vapply(lock$Packages, function(p) p$Version, character(1))
want  <- c(want, ClusterGVis = "0.1.4", KEGG.db = "1.0", org.Tvaginalis.eg.db = "0.1")

ip    <- installed.packages()
have  <- ip[match(names(want), ip[, "Package"]), "Version"]
bad   <- is.na(have) | have != want

si <- sessionInfo()
cat(R.version.string, "\n")
cat("BLAS:   ", si$BLAS, "\n")
cat("LAPACK: ", si$LAPACK, "\n")
cat(sprintf("Packages checked: %d, mismatched/missing: %d\n", length(want), sum(bad)))

if (any(bad)) {
  print(data.frame(package = names(want)[bad], expected = want[bad], installed = have[bad]),
        row.names = FALSE)
  quit(status = 1)
}
if (grepl("openblas", paste(si$BLAS, si$LAPACK), ignore.case = TRUE) ||
    length(Sys.glob("/usr/lib/x86_64-linux-gnu/libopenblas*")) > 0) {
  message("OpenBLAS is present, but this image must use the reference BLAS/LAPACK")
  quit(status = 1)
}
cat("Environment OK\n")
