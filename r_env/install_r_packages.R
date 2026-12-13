# Restore every R package recorded in renv.lock into the site library.
# renv::restore() is retried a few times; packages that are already installed
# at the recorded version are skipped, so a retry only installs what is missing
# (protects the long build against transient download/compile failures).

library(renv, lib.loc = "/opt/renv-lib")

# renv's installer has a single deadline for the whole restore (default 1 h).
# Compiling ~360 packages from source takes longer than that, so raise it.
options(renv.install.timeout = 6 * 3600)

for (attempt in 1:3) {
  ok <- tryCatch({
    renv::restore(project  = "/opt/iwgcna",
                  lockfile = "/opt/iwgcna/renv.lock",
                  library  = "/usr/local/lib/R/site-library",
                  clean    = FALSE,
                  prompt   = FALSE)
    TRUE
  }, error = function(e) {
    message(sprintf("restore attempt %d failed: %s", attempt, conditionMessage(e)))
    FALSE
  })
  if (ok) break
}

if (!ok) quit(status = 1)
