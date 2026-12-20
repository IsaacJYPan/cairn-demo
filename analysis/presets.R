# Reuse the same live pipeline and random seed for each saved combination.
for (mt in c(5, 3, 10)) {
 for (resolution in c(0.5, 0.2, 1)) {
  p <- list(minGenes=200, maxGenes=2500, mt=mt, counts=0, scale=10000,
            variable=2000, pcs=30, dims=10, resolution=resolution, neighbors=30, distance=0.3)
  path <- sprintf("presets/%s-%s.json", mt, resolution)
  args <- c("cluster", jsonlite::toJSON(p, auto_unbox=TRUE), path)
  env <- new.env()
  env$commandArgs <- function(...) args
  sys.source("analysis/live.R", envir=env)
 }
}
