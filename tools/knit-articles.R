# Knit every vignettes/articles/*.Rmd against the installed ferx, so the output
# the articles show is what the package prints today (#374).
#
# The articles are .Rbuildignore'd, so R CMD check never sees them, and the
# website does not render them either: before this script nothing ran their
# chunks, and the output pasted into `eval = FALSE` chunks drifted silently.
# They now run their fits live; this knits them and fails on the first chunk
# error. It also refuses `#>` output lines inside an `eval = FALSE` chunk:
# output that is pasted rather than produced is exactly what went stale.
#
# Usage, from the repository root (knitr only, no pandoc):
#   Rscript tools/knit-articles.R [lib]
# `lib`, when given, is put first on the library path (e.g. the check
# directory's installed copy, check/ferx.Rcheck).

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) .libPaths(c(args[[1L]], .libPaths()))

articles <- Sys.glob("vignettes/articles/*.Rmd")
if (!length(articles)) stop("run from the repository root: no vignettes/articles/*.Rmd")

pasted <- character()
for (f in articles) {
  lines <- readLines(f)
  open <- grep("^```\\{r", lines)
  close <- grep("^```\\s*$", lines)
  for (o in open[grepl("eval\\s*=\\s*FALSE", lines[open])]) {
    body <- seq(o + 1L, min(close[close > o]) - 1L)
    hit <- body[grepl("^\\s*#>", lines[body])]
    if (length(hit)) pasted <- c(pasted, sprintf("%s:%d", f, hit[[1L]]))
  }
}
if (length(pasted)) {
  stop("pasted output (`#>`) in an eval = FALSE chunk; let the chunk run instead:\n  ",
       paste(pasted, collapse = "\n  "), call. = FALSE)
}

out <- tempfile("articles-")
dir.create(out)
knitr::opts_chunk$set(error = FALSE, fig.path = file.path(out, "figure", ""))
for (f in articles) {
  message("knitting ", f)
  t0 <- Sys.time()
  knitr::knit(f, output = file.path(out, sub("\\.Rmd$", ".md", basename(f))),
              quiet = TRUE, envir = new.env(parent = globalenv()))
  message(sprintf("  %.1f s", as.numeric(Sys.time() - t0, units = "secs")))
}
