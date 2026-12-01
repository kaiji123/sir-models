# Usage: Rscript cli/render-gallery.R <examples-dir> <png-out-dir> <tsv-out>
# Runs every generated model exactly as written and captures the plots it draws as PNGs
# (<id>-1.png, <id>-2.png, ...). Also records the numeric values R actually used, so the
# gallery can show them next to the plots. Called by cli/build-gallery.mjs.
suppressWarnings(suppressMessages(library(deSolve)))
args <- commandArgs(trailingOnly = TRUE)
src <- args[1]; outdir <- args[2]; tsv <- args[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(outdir, pattern = "[.]png$", full.names = TRUE))

fmt <- function(x) formatC(x, digits = 10, format = "g")
rows <- c(
  paste("_", "meta", "R", R.version.string, sep = "\t"),
  paste("_", "meta", "deSolve", as.character(packageVersion("deSolve")), sep = "\t")
)
files <- sort(list.files(src, pattern = "[.]R$", full.names = TRUE))
bad <- 0
for (f in files) {
  id <- sub("[.]R$", "", basename(f))
  png(file.path(outdir, paste0(id, "-%d.png")), width = 960, height = 600, res = 120, type = "cairo")
  ok <- tryCatch({
    env <- new.env()
    suppressWarnings(sys.source(f, envir = env))
    TRUE
  }, error = function(e) { message("FAIL ", id, ": ", conditionMessage(e)); FALSE })
  dev.off()
  if (!ok) { bad <- bad + 1; next }
  p <- env$parameters; s <- env$state; tm <- env$times
  rows <- c(rows,
    if (length(p)) paste(id, "param", names(p), fmt(unname(p)), sep = "\t"),
    paste(id, "init", names(s), fmt(unname(s)), sep = "\t"),
    paste(id, "times", c("from", "to", "n"), fmt(c(min(tm), max(tm), length(tm))), sep = "\t"))
  cat("ok  ", id, "\n")
}
writeLines(rows, tsv)
cat(sprintf("\n%d/%d models rendered\n", length(files) - bad, length(files)))
quit(status = if (bad) 1 else 0)
