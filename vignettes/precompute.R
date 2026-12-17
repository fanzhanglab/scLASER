# Precompute vignettes so that they build quickly on CRAN and on the
# documentation site without re-running the analyses.
#
# Run from the package root after changing a *.Rmd.orig file:
#   source("vignettes/precompute.R")
#
# Each vignettes/<name>.Rmd.orig is knitted to vignettes/<name>.Rmd, with
# figures written to vignettes/figures/.

local({
  old_wd <- setwd("vignettes")
  on.exit(setwd(old_wd), add = TRUE)
  for (orig in list.files(pattern = "\\.Rmd\\.orig$")) {
    out <- sub("\\.orig$", "", orig)
    message("Knitting ", orig, " -> ", out)
    knitr::knit(orig, output = out, quiet = TRUE, envir = new.env())
  }
})
