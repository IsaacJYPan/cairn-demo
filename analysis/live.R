suppressPackageStartupMessages(library(Seurat))
set.seed(42)
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
p <- jsonlite::fromJSON(args[2])
obj <- readRDS("input.rds")
keep <- with(obj[[]], nFeature_RNA > p$minGenes & nFeature_RNA < p$maxGenes &
                     mt < p$mt & nCount_RNA > p$counts)
stopifnot(sum(keep) >= 60)
obj <- subset(obj, cells = colnames(obj)[keep])
result <- list(cells = ncol(obj))
if (stage != "qc") {
  obj <- NormalizeData(obj, scale.factor = p$scale)
  obj <- FindVariableFeatures(obj, nfeatures = p$variable)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = p$pcs, seed.use = 42)
  result$sd <- Stdev(obj, "pca")
  result$loadings <- apply(Loadings(obj, "pca")[,1:5], 2, function(x) {
    genes <- names(sort(x))
    paste(c(rev(tail(genes, 4)), head(genes, 4)), collapse = ", ")
  })
}
if (stage == "cluster") {
  dims <- seq_len(p$dims)
  obj <- FindNeighbors(obj, dims = dims)
  obj <- FindClusters(obj, resolution = p$resolution, random.seed = 42)
  obj <- RunUMAP(obj, dims = dims, n.neighbors = p$neighbors,
                 min.dist = p$distance, seed.use = 42)
  result$xy <- unname(Embeddings(obj, "umap"))
  result$ids <- as.integer(as.character(Idents(obj)))
  genes <- c("CD3D","MS4A1","LYZ","NKG7","PPBP","CD79A","CD8A","IL7R","FCGR3A","GNLY")
  expr <- LayerData(obj, layer = "data")[genes, , drop = FALSE]
  result$expression <- setNames(lapply(genes, function(g) as.numeric(expr[g,])), genes)
}
writeLines(jsonlite::toJSON(result, digits=5, auto_unbox=TRUE), args[3])
